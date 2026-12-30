//! Joule heating: the steady electric current in a conductor between terminals held at given
//! potentials, and the heat it leaves there.
//!
//! In the conductor (the elements of a [`Load::JouleHeating`]'s set) the potential φ solves
//! ∇·(σ ∇φ) = 0, J = −σ ∇φ, with φ held on the terminals' faces and no current through any other
//! surface (J. D. Jackson, *Classical Electrodynamics*, 3rd ed., Wiley 1999, §5.1 and §5.7). It is
//! the equation of steady heat conduction, so the kernel is [`Conduction`] with σ for k, on the
//! heat step's own mesh. The current dissipates J·E = σ |∇φ|² per volume.
//!
//! **Conservation.** The heat goes to the nodes as ∫ N σ |∇φ|² dV at the points the conductance
//! matrix K is integrated at. The shape functions sum to one, so the nodal heats sum to φᵀ K φ:
//! exactly the power Σ V I the terminals supply, I = Σ (K φ) over a terminal's nodes. What
//! round-off leaves between the two is reported, never corrected.
//!
//! **Thermoelectric conductors.** Where a material has a Seebeck coefficient S, the current also
//! follows the temperature, J = −σ (∇φ + S ∇T), and carries the heat S T J beside −k∇T (Landau &
//! Lifshitz, *Electrodynamics of Continuous Media*, 2nd ed., Pergamon 1984, §26; H. J. Goldsmid,
//! *Introduction to Thermoelectricity*, 2nd ed., Springer 2016, ch. 1 and 2). The temperature and the
//! current then need each other. The unknown of the iteration is the current density itself: a
//! given J makes the heat equation linear, with J²/σ as its source and the symmetric matrix of
//! `Conduction::carried` taken from the conductance, and the temperatures of that give the
//! current again. `crate::mixing` finds the J that comes back unchanged, starting from no current, within
//! [`CURRENT_TOLERANCE`]. A J that pumps heat into a part faster than the part can conduct it away has
//! no steady temperature (the matrix is no longer positive definite) and is cut back; between
//! terminals held at potentials the Seebeck voltage of the hotter part opposes such a current.
//! In the discrete equations Σ (∫N J²/σ + P T) = ∫ −J·∇φ, the terminals' power, as above.
//!
//! S is absolute: the leads at the terminals are taken to have none, so the heat S T J a current
//! carries to a terminal is released there.
//!
//! σ is constant and isotropic, the current is steady, and parts pass current only through shared
//! nodes: a tie between two parts of the conductor is refused (its contact resistance is not
//! modelled). A part no terminal reaches has no potential and is refused by name.

use std::collections::BTreeMap;

use fieldcraft_fem::heat::PointFlux;
use fieldcraft_fem::{DofLayout, DofSet};
use fieldcraft_model::{ElementKind, Load, Model, Resolved, Step, Terminal};

use crate::analysis::{GRAIN, ROUND};
use crate::cholesky::{Factor, FactorError, UpperColumns};
use crate::constraints::{Budget, Reduction};
use crate::heat::{HeatElem, HeatMesh, refuse_transient, temperatures_at};
use crate::mixing::Mixing;
use crate::sparse::{Csr, ElementMatrix, NodeGraph, Scatter};
use crate::system::{BALANCE_TOLERANCE, hold};
use crate::{Error, Limits, Result};

/// The current of a thermoelectric conductor has settled when it and the one its temperatures
/// drive differ by at most this share of the larger of that current and the one its electric field
/// alone would drive, each measured by the root of the sum of J²/σ over the integration points
/// (without their weights), and each load against its own.
pub const CURRENT_TOLERANCE: f64 = 1e-8;

/// Most solves of the temperature of a step with thermoelectric conductors.
pub const MAX_CURRENT_PASSES: usize = 100;

/// What one terminal passes.
#[derive(Debug, Clone, PartialEq)]
pub struct TerminalFlow {
    pub set: String,
    /// The potential it is held at, V.
    pub potential: f64,
    /// The current it feeds into the conductor, A (negative: out of it).
    pub current: f64,
}

impl TerminalFlow {
    /// The electrical power it feeds in, W.
    pub fn power(&self) -> f64 {
        self.potential * self.current
    }
}

/// The current in one element of the conductor.
#[derive(Debug, Clone, PartialEq)]
pub struct ElementCurrent {
    pub label: u32,
    pub kind: ElementKind,
    /// σ, S/m.
    pub conductivity: f64,
    /// S, V/K (0 without one).
    pub seebeck: f64,
    /// J at the integration points, A/m².
    pub points: Vec<PointFlux>,
    /// The electric field −∇φ at the same points, V/m.
    pub field: Vec<[f64; 3]>,
}

impl ElementCurrent {
    /// J²/σ at a point's current density, W/m³: the heat it leaves there.
    pub fn heat_density(&self, j: [f64; 3]) -> f64 {
        // (J/√σ)² rather than J²/σ: the square of a large current density can overflow where the heat does not.
        let root = self.conductivity.sqrt();
        j.iter().map(|c| (c / root) * (c / root)).sum::<f64>()
    }
}

/// The steady current of one `joule_heating` load.
#[derive(Debug, Clone, PartialEq)]
pub struct JouleHeating {
    pub load: String,
    /// The conductor's set.
    pub set: String,
    /// The conductor's node labels, sorted, and their potentials (V).
    pub nodes: Vec<u32>,
    pub potential: Vec<f64>,
    /// In the load's order.
    pub terminals: Vec<TerminalFlow>,
    /// The heat dissipated in the conductor, W: ∫ J²/σ dV.
    pub loss: f64,
    /// ∫ S J·∇T dV, W: the electrical power spent on moving heat from cold to hot (negative: the
    /// power heat flowing from hot to cold supplies). The heat step receives it with the loss.
    pub converted: f64,
    /// The highest and lowest temperature of the conductor, K, when it is thermoelectric.
    pub temperatures: Option<[f64; 2]>,
    /// By label.
    pub elements: Vec<ElementCurrent>,
}

impl JouleHeating {
    /// The electrical power the terminals supply, W.
    pub fn terminal_power(&self) -> f64 {
        self.terminals.iter().map(TerminalFlow::power).sum()
    }

    /// The heat and the converted power against the terminals' power, as a share of the largest of
    /// them; zero but for round-off (and the tolerance of a thermoelectric current).
    pub fn difference(&self) -> f64 {
        let power = self.terminal_power();
        (self.loss + self.converted - power).abs() / self.loss.abs().max(self.converted.abs()).max(power.abs())
    }

    /// The currents' sum, A: zero but for round-off.
    pub fn imbalance(&self) -> f64 {
        self.terminals.iter().map(|t| t.current).sum()
    }
}

/// An element of a conductor.
struct Part {
    /// Its index in [`HeatMesh::elements`].
    index: usize,
    label: u32,
    /// σ and S.
    sigma: f64,
    seebeck: f64,
    /// Its nodes in the conductor's own layout.
    nodes: Vec<usize>,
    /// The number of its integration points.
    points: usize,
}

impl Part {
    fn element<'m>(&self, mesh: &'m HeatMesh) -> Result<&'m HeatElem> {
        mesh.elements.get(self.index).ok_or_else(|| Error::Internal("conductor element".into()))
    }
}

/// The conductor of one load, its conductance factored: ready to be solved for any temperatures.
pub(crate) struct Circuit<'m> {
    name: &'m str,
    set: &'m str,
    terminals: &'m [Terminal],
    layout: DofLayout,
    parts: Vec<Part>,
    /// The terminal that holds each node.
    owner: Vec<Option<usize>>,
    k: Csr,
    eqs: Reduction,
    /// `None` without a free node (one element between two terminals).
    factor: Option<Factor>,
}

/// The potentials and terminal currents of a circuit.
struct Flow {
    potential: Vec<f64>,
    terminals: Vec<TerminalFlow>,
}

/// The conductor's elements with their σ and S, by label.
fn elements(model: &Model, resolved: &Resolved, mesh: &HeatMesh, name: &str, set: &str) -> Result<Vec<(usize, f64, f64)>> {
    let wanted = resolved.sets.get(set).map(|s| s.elements.as_slice()).unwrap_or_default();
    let mut properties: BTreeMap<u32, Option<(f64, f64)>> = wanted.iter().map(|l| (*l, None)).collect();
    for section in model.sections().values() {
        let material = model.material(&section.material);
        let sigma = material.and_then(|m| m.electrical_conductivity);
        let seebeck = material.and_then(|m| m.seebeck_coefficient).unwrap_or(0.0);
        for label in resolved.sets.get(&section.set).map(|s| s.elements.as_slice()).unwrap_or_default() {
            if let Some(slot) = properties.get_mut(label) {
                let sigma = sigma.ok_or_else(|| {
                    Error::Invalid(format!("load `{name}`: material `{}` of element {label} has no electrical conductivity", section.material))
                })?;
                *slot = Some((sigma, seebeck));
            }
        }
    }
    if properties.is_empty() {
        return Err(Error::Invalid(format!("load `{name}`: set `{set}` has no elements to carry the current")));
    }
    properties
        .into_iter()
        .map(|(label, p)| {
            let index = mesh.elements.binary_search_by_key(&label, |e| e.label).ok();
            let (index, (sigma, seebeck)) =
                index.zip(p).ok_or_else(|| Error::Invalid(format!("load `{name}`: element {label} is not a solid element with a section")))?;
            Ok((index, sigma, seebeck))
        })
        .collect()
}

/// Refuse a tie between two parts of the conductor, which would pass current it does not model.
fn refuse_ties(model: &Model, resolved: &Resolved, name: &str, parts: &[Part]) -> Result<()> {
    let touches = |set: &str| {
        let faces = resolved.sets.get(set).map(|s| s.faces.as_slice()).unwrap_or_default();
        faces.iter().any(|f| parts.binary_search_by_key(&f.element, |p| p.label).is_ok())
    };
    match model.ties().iter().find(|(_, t)| touches(&t.main) && touches(&t.secondary)) {
        Some((tie, _)) => Err(Error::NotSupported(format!(
            "load `{name}`: tie `{tie}` joins two parts of the conductor, and a current through a tie is not modelled; mesh them with shared nodes"
        ))),
        None => Ok(()),
    }
}

/// The root of `x` in the forest `parent`, halving the path to it.
fn root(parent: &mut [usize], mut x: usize) -> usize {
    while let Some(&p) = parent.get(x) {
        if p == x {
            break;
        }
        let up = parent.get(p).copied().unwrap_or(p);
        if let Some(slot) = parent.get_mut(x) {
            *slot = up;
        }
        x = up;
    }
    x
}

/// Refuse a part of the conductor that no terminal reaches: its potential is undetermined.
fn refuse_floating(name: &str, parts: &[Part], held: &[Option<f64>], layout: &DofLayout) -> Result<()> {
    let mut parent: Vec<usize> = (0..held.len()).collect();
    for part in parts {
        for w in part.nodes.windows(2) {
            let [a, b] = w else { continue };
            // The lower index is the root, so the outcome does not depend on the order.
            let (a, b) = (root(&mut parent, *a), root(&mut parent, *b));
            if let Some(slot) = parent.get_mut(a.max(b)) {
                *slot = a.min(b);
            }
        }
    }
    let mut reached = vec![false; held.len()];
    for (i, _) in held.iter().enumerate().filter(|(_, v)| v.is_some()) {
        let r = root(&mut parent, i);
        if let Some(slot) = reached.get_mut(r) {
            *slot = true;
        }
    }
    for i in 0..held.len() {
        let r = root(&mut parent, i);
        if !reached.get(r).copied().unwrap_or(false) {
            return Err(Error::Invalid(format!(
                "load `{name}`: the part of the conductor with node {} is floating: no terminal reaches it, so its potential is undetermined",
                layout.label(i).unwrap_or_default()
            )));
        }
    }
    Ok(())
}

/// The terminals' faces as held potentials, and which terminal holds each node.
fn terminals(
    model: &Model,
    resolved: &Resolved,
    name: &str,
    terminals: &[Terminal],
    layout: &DofLayout,
) -> Result<(Vec<Option<f64>>, Vec<Option<usize>>)> {
    let mut held = vec![None; layout.dofs()];
    let mut owner = vec![None; layout.dofs()];
    for (i, t) in terminals.iter().enumerate() {
        let faces = resolved.sets.get(&t.set).map(|s| s.faces.as_slice()).unwrap_or_default();
        if faces.is_empty() {
            return Err(Error::Invalid(format!("load `{name}`: terminal `{}` has no element faces", t.set)));
        }
        for face in faces {
            let labels = model
                .face_nodes(*face)
                .ok_or_else(|| Error::Invalid(format!("load `{name}`: element {} face {} is missing", face.element, face.face)))?;
            for label in labels {
                let n = layout
                    .node(label)
                    .ok_or_else(|| Error::Invalid(format!("load `{name}`: terminal `{}` has node {label}, which is not on the conductor", t.set)))?;
                hold(held.get_mut(n), t.potential, |old| {
                    format!("load `{name}`: node {label} is on two terminals, at {old} V and {} V: a short circuit", t.potential)
                })?;
                if let Some(slot) = owner.get_mut(n) {
                    slot.get_or_insert(i);
                }
            }
        }
    }
    Ok((held, owner))
}

/// K = ∫ ∇Nᵀ σ ∇N dV over the conductor.
fn conductance(mesh: &HeatMesh, parts: &[Part], graph: &NodeGraph, layout: &DofLayout) -> Result<Csr> {
    let mut k = graph.zero_matrix(layout);
    let mut scatter = Scatter::new(layout.slots());
    for round in fieldcraft_parallel::blocks(parts.len(), ROUND) {
        let parts = parts.get(round).unwrap_or_default();
        let computed = each(parts, |part| {
            let kernel = part.element(mesh)?.kernel()?;
            Ok(kernel.conductivity([part.sigma; 3]).map_err(|err| Error::element(part.label, err))?.data)
        })?;
        let entries: Vec<ElementMatrix<'_>> =
            parts.iter().zip(&computed).map(|(part, data)| ElementMatrix::Block { nodes: &part.nodes, kinds: DofSet::TEMPERATURE, data }).collect();
        scatter.add(&mut k, layout, &entries)?;
    }
    Ok(k)
}

/// `f` of every part, in order.
fn each<T: Send>(parts: &[Part], f: impl Fn(&Part) -> Result<T> + Sync + Send) -> Result<Vec<T>> {
    fieldcraft_parallel::map_grained(parts.len(), GRAIN, |i| f(parts.get(i).ok_or_else(|| Error::Internal("element index".into()))?))
        .into_iter()
        .collect()
}

/// The values of an element's nodes.
fn local(values: &[f64], nodes: &[usize]) -> Vec<f64> {
    nodes.iter().map(|n| values.get(*n).copied().unwrap_or(0.0)).collect()
}

impl<'m> Circuit<'m> {
    /// Check and factor the conductor of load `name` between its terminals.
    fn new(
        model: &Model,
        resolved: &Resolved,
        (name, set, held_at): (&'m str, &'m str, &'m [Terminal]),
        mesh: &HeatMesh,
        limits: &Limits,
    ) -> Result<Circuit<'m>> {
        let elements = elements(model, resolved, mesh, name, set)?;
        let label = |n: &usize| mesh.labels.get(*n).copied();
        let nodes_of = move |index: usize| mesh.elements.get(index).into_iter().flat_map(move |e| e.nodes.iter().filter_map(label));
        let layout = DofLayout::uniform(elements.iter().flat_map(|(index, ..)| nodes_of(*index)), DofSet::TEMPERATURE);
        let mut parts = Vec::with_capacity(elements.len());
        for (index, sigma, seebeck) in elements {
            let e = mesh.elements.get(index).ok_or_else(|| Error::Internal("conductor element".into()))?;
            let points = e.kernel()?.ty.full.points().len();
            parts.push(Part { index, label: e.label, sigma, seebeck, nodes: nodes_of(index).filter_map(|l| layout.node(l)).collect(), points });
        }
        refuse_ties(model, resolved, name, &parts)?;
        let (held, owner) = terminals(model, resolved, name, held_at, &layout)?;
        refuse_floating(name, &parts, &held, &layout)?;

        let xyz: Vec<[f64; 3]> = (0..layout.nodes())
            .filter_map(|i| layout.label(i))
            .filter_map(|l| mesh.layout.node(l))
            .filter_map(|n| mesh.xyz.get(n).copied())
            .collect();
        let graph = NodeGraph::new(layout.nodes(), parts.iter().map(|p| p.nodes.as_slice()));
        let k = conductance(mesh, &parts, &graph, &layout)?;
        let budget = Budget { max_bytes: limits.max_store_entries().saturating_mul(8), pattern_entries: graph.entries(&layout), matrices: 1 };
        let eqs = Reduction::ordered(&layout, std::iter::empty(), &graph, &xyz, &[], |_| Ok(held), budget)?;
        // Without a free node (one element between two terminals) the held potentials are the answer.
        let factor = if eqs.neq() > 0 {
            let [reduced] = eqs.reduce([&k])?;
            Some(Factor::new(&UpperColumns::from_symmetric(&reduced), limits.max_factor_entries).map_err(|e| match e {
                FactorError::TooLarge { entries, limit } => Error::factor_limit(entries, limit),
                FactorError::OutOfMemory { entries } => Error::Limit(format!("not enough memory for the factorization ({entries} entries)")),
                FactorError::Internal(what) => Error::Internal(what),
                FactorError::Cancelled => Error::Model(fieldcraft_model::Error::Cancelled),
                FactorError::NotPositiveDefinite { .. } | FactorError::Singular { .. } => {
                    Error::Singular(format!("load `{name}`: the conductor's potential cannot be solved; its elements are too distorted"))
                }
            })?)
        } else {
            None
        };
        Ok(Circuit { name, set, terminals: held_at, layout, parts, owner, k, eqs, factor })
    }

    /// Whether the current follows the temperature.
    pub fn thermoelectric(&self) -> bool {
        self.parts.iter().any(|p| p.seebeck != 0.0)
    }

    /// The temperatures of a part's nodes among those of the heat mesh.
    fn temperatures(part: &Part, mesh: &HeatMesh, t: &[f64]) -> Result<Vec<f64>> {
        Ok(local(t, &part.element(mesh)?.nodes))
    }

    /// The potentials and the terminals' currents: K φ = −∫ ∇N·σ S ∇T dV at the free nodes. `t` are the
    /// temperatures of the heat mesh's nodes, read by a thermoelectric conductor.
    fn solve(&self, mesh: &HeatMesh, t: Option<&[f64]>) -> Result<Flow> {
        // What the temperatures drive, ∫ ∇N·σ S ∇T dV.
        let mut driven = vec![0.0; self.layout.dofs()];
        if let Some(t) = t.filter(|_| self.thermoelectric()) {
            let shares = each(&self.parts, |part| {
                if part.seebeck == 0.0 {
                    return Ok(Vec::new());
                }
                let kernel = part.element(mesh)?.kernel()?;
                let k = kernel.conductivity([part.sigma * part.seebeck; 3]).map_err(|err| Error::element(part.label, err))?;
                Ok(k.mul_vec(&Circuit::temperatures(part, mesh, t)?))
            })?;
            for (part, share) in self.parts.iter().zip(&shares) {
                for (n, v) in part.nodes.iter().zip(share) {
                    if let Some(d) = driven.get_mut(*n) {
                        *d += v;
                    }
                }
            }
        }
        let mut q = Vec::new();
        if let Some(factor) = &self.factor {
            q = self.eqs.rhs(&driven.iter().map(|d| -d).collect::<Vec<_>>(), &self.k);
            factor.solve(&mut q)?;
        }
        let potential = self.eqs.expand(&q, true);
        if potential.iter().any(|v| !v.is_finite()) {
            return Err(Error::Singular(format!("load `{}`: the conductor's potential is not finite", self.name)));
        }
        let mut terminals: Vec<TerminalFlow> =
            self.terminals.iter().map(|t| TerminalFlow { set: t.set.clone(), potential: t.potential, current: 0.0 }).collect();
        let mut current = vec![0.0; self.layout.dofs()];
        self.k.mul(&potential, &mut current);
        for ((i, d), terminal) in current.iter().zip(&driven).zip(&self.owner) {
            if let Some(flow) = terminal.and_then(|t| terminals.get_mut(t)) {
                flow.current += i + d;
            }
        }
        if terminals.iter().any(|f| !f.current.is_finite()) {
            return Err(Error::Singular(format!("load `{}`: the terminal current is not finite", self.name)));
        }
        Ok(Flow { potential, terminals })
    }

    /// The heat σ |∇φ|² leaves at the nodes of `mesh`, for a current the potentials alone drive.
    fn dissipated(&self, mesh: &HeatMesh, potential: &[f64]) -> Result<Vec<(usize, f64)>> {
        let mut heat = Vec::new();
        for part in &self.parts {
            let e = part.element(mesh)?;
            let q = e.kernel()?.dissipation([part.sigma; 3], &local(potential, &part.nodes)).map_err(|err| Error::element(part.label, err))?;
            heat.extend(e.nodes.iter().copied().zip(q));
        }
        if heat.iter().any(|(_, q)| !q.is_finite()) {
            return Err(Error::Singular(format!("load `{}`: the generated heat is not finite", self.name)));
        }
        Ok(heat)
    }

    /// −∇φ of a part at its integration points, and J = −σ (∇φ + S ∇T).
    fn density(part: &Part, mesh: &HeatMesh, potential: &[f64], t: Option<&[f64]>) -> Result<(Vec<[f64; 3]>, Vec<PointFlux>)> {
        let kernel = part.element(mesh)?.kernel()?;
        let at = |err| Error::element(part.label, err);
        let field = kernel.flux([1.0; 3], &local(potential, &part.nodes)).map_err(at)?;
        let mut current: Vec<PointFlux> = field.iter().map(|p| PointFlux { xyz: p.xyz, flux: p.flux.map(|e| part.sigma * e) }).collect();
        if let Some(t) = t.filter(|_| part.seebeck != 0.0) {
            let driven = kernel.flux([part.sigma * part.seebeck; 3], &Circuit::temperatures(part, mesh, t)?).map_err(at)?;
            for (j, d) in current.iter_mut().zip(&driven) {
                for (j, d) in j.flux.iter_mut().zip(d.flux) {
                    *j += d;
                }
            }
        }
        Ok((field.into_iter().map(|p| p.flux).collect(), current))
    }
}

/// The current densities of thermoelectric circuits as the iteration sees them: J/√σ at every
/// integration point, one after another, so that the square of the vector sums J²/σ. Each circuit's are
/// over the root of what its terminals would dissipate without a Seebeck voltage, so that the mixing
/// gives a weak circuit the weight of a strong one.
pub(crate) struct Settling {
    mixing: Mixing,
    density: Vec<f64>,
    /// The root of Σ σ |∇φ|² of each circuit without a temperature difference.
    drives: Vec<f64>,
}

impl Settling {
    /// No current.
    pub fn new(circuits: &[Circuit<'_>], mesh: &HeatMesh) -> Result<Settling> {
        let values = circuits.iter().flat_map(|c| &c.parts).map(|p| 3 * p.points).sum();
        let mut drives = Vec::with_capacity(circuits.len());
        for c in circuits {
            let potential = c.solve(mesh, None)?.potential;
            let mut heat = 0.0;
            for (part, (field, _)) in c.parts.iter().zip(each(&c.parts, |part| Circuit::density(part, mesh, &potential, None))?) {
                // √σ E before the square, which can overflow where σ E² does not.
                let root = part.sigma.sqrt();
                heat += field.iter().flatten().map(|e| (root * e) * (root * e)).sum::<f64>();
            }
            // Never zero but by underflow, as the terminals are not all at one potential.
            if !(heat > 0.0 && heat.is_finite()) {
                return Err(Error::Singular(format!("load `{}`: the heat of its current is not a positive finite number", c.name)));
            }
            drives.push(heat.sqrt());
        }
        Ok(Settling { mixing: Mixing::new(), density: vec![0.0; values], drives })
    }

    /// Put the heat of the present current densities, J²/σ, and the heat they carry per kelvin, S J,
    /// on the heat mesh.
    pub fn install(&self, circuits: &[Circuit<'_>], mesh: &mut HeatMesh) -> Result<()> {
        let mut rest = self.density.as_slice();
        for (c, drive) in circuits.iter().zip(&self.drives) {
            let mut own = Vec::with_capacity(c.parts.len());
            for p in &c.parts {
                let (part, after) = rest.split_at_checked(3 * p.points).ok_or_else(|| Error::Internal("current densities".into()))?;
                own.push(part);
                rest = after;
            }
            let heat = fieldcraft_parallel::map_grained(c.parts.len(), GRAIN, |i| -> Result<Vec<f64>> {
                let (part, x) = c.parts.get(i).zip(own.get(i)).ok_or_else(|| Error::Internal("element index".into()))?;
                let q: Vec<f64> = x.as_chunks::<3>().0.iter().map(|x| x.iter().map(|v| (v * drive) * (v * drive)).sum()).collect();
                part.element(mesh)?.kernel()?.source_at(&q).map_err(|err| Error::element(part.label, err))
            })
            .into_iter()
            .collect::<Result<Vec<_>>>()?;
            let mut heats = Vec::new();
            let mut carried = Vec::new();
            for ((part, x), q) in c.parts.iter().zip(&own).zip(heat) {
                heats.extend(part.element(mesh)?.nodes.iter().copied().zip(q));
                if part.seebeck != 0.0 {
                    let s = part.seebeck * part.sigma.sqrt() * drive;
                    let flux = x.as_chunks::<3>().0.iter().map(|x| x.map(|v| s * v)).collect();
                    carried.push((part.index, flux));
                }
            }
            mesh.joule.insert(c.name.to_string(), heats);
            mesh.carried.insert(c.name.to_string(), carried);
        }
        Ok(())
    }

    /// Take the temperatures the present current densities lead to: true when the current these
    /// drive is the present one within [`CURRENT_TOLERANCE`] in every circuit, else the next densities are set.
    pub fn accept(&mut self, circuits: &[Circuit<'_>], mesh: &HeatMesh, t: &[f64]) -> Result<bool> {
        let mut image = Vec::with_capacity(self.density.len());
        let mut settled = true;
        for (c, drive) in circuits.iter().zip(&self.drives) {
            let potential = c.solve(mesh, Some(t))?.potential;
            let first = image.len();
            // Σ σ |∇φ|²: the current itself vanishes when the Seebeck voltage balances the terminals'.
            let mut scale = 0.0;
            for (part, (field, current)) in c.parts.iter().zip(each(&c.parts, |part| Circuit::density(part, mesh, &potential, Some(t)))?) {
                let root = part.sigma.sqrt();
                image.extend(current.iter().flat_map(|p| p.flux.map(|j| j / root / drive)));
                scale += field.iter().flatten().map(|e| root * e / drive).map(|v| v * v).sum::<f64>();
            }
            let own = image.get(first..).unwrap_or_default();
            let present = self.density.get(first..).unwrap_or_default();
            let change = own.iter().zip(present).map(|(a, b)| (a - b) * (a - b)).sum::<f64>().sqrt();
            let tolerance = CURRENT_TOLERANCE * own.iter().map(|v| v * v).sum::<f64>().max(scale).sqrt();
            // An infinite tolerance settles nothing.
            settled &= tolerance.is_finite() && change <= tolerance;
        }
        if settled {
            return Ok(true);
        }
        match self.mixing.next(std::mem::take(&mut self.density), &image, 0.0) {
            Some(next) => {
                self.density = next;
                Ok(false)
            }
            None => Ok(true),
        }
    }

    /// The present densities have no temperatures: set ones nearer the last that had.
    pub fn reject(&mut self) {
        self.density = self.mixing.back();
    }
}

/// Each active Joule load of `step`: its name, conductor set and terminals.
fn active<'m>(model: &'m Model, step: &'m Step) -> impl Iterator<Item = (&'m str, &'m str, &'m [Terminal])> {
    step.loads.iter().filter_map(|name| match model.load(name)? {
        Load::JouleHeating { set, terminals } => Some((name.as_str(), set.as_str(), terminals.as_slice())),
        _ => None,
    })
}

/// The circuits of the step's Joule loads.
pub(crate) fn circuits<'m>(model: &'m Model, resolved: &Resolved, mesh: &HeatMesh, step: &'m Step, limits: &Limits) -> Result<Vec<Circuit<'m>>> {
    active(model, step).map(|load| Circuit::new(model, resolved, load, mesh, limits)).collect()
}

/// The heat of currents that do not follow the temperature at the nodes of `mesh`, by load. A load
/// whose heat and terminal power differ by more than [`BALANCE_TOLERANCE`] is warned of.
pub(crate) fn heat(circuits: &[Circuit<'_>], mesh: &HeatMesh, warnings: &mut Vec<String>) -> Result<BTreeMap<String, Vec<(usize, f64)>>> {
    let mut out = BTreeMap::new();
    for c in circuits {
        let flow = c.solve(mesh, None)?;
        let heat = c.dissipated(mesh, &flow.potential)?;
        let loss: f64 = heat.iter().map(|(_, q)| q).sum();
        let power: f64 = flow.terminals.iter().map(TerminalFlow::power).sum();
        // The powers of the terminals may cancel but for the loss: measured against their sizes.
        let scale = flow.terminals.iter().map(|t| t.power().abs()).fold(loss.abs(), f64::max);
        if !((loss - power).abs() <= BALANCE_TOLERANCE * scale) {
            warnings.push(format!("load `{}`: the heat of the current, {loss:.6e} W, and the terminals' power, {power:.6e} W, differ", c.name));
        }
        out.insert(c.name.to_string(), heat);
    }
    Ok(out)
}

/// Solve the current of every `joule_heating` load of step `step` (or of the model's only heat
/// transfer or coupled step). The heat is solved with it only where a conductor is thermoelectric,
/// whose current follows the temperature.
pub fn joule_heating(model: &Model, step: Option<&str>, limits: &Limits) -> Result<Vec<JouleHeating>> {
    joule_heating_solved(model, step, None, limits).map(|(loads, _, _)| loads)
}

/// [`joule_heating`] for one load by name (all of the step's when `load` is `None`), with the warnings and table ranges of
/// the heat solve a thermoelectric conductor needs. A load other than the one asked for is not solved unless that heat
/// solve needs it, so its material or terminals cannot make the query fail.
pub fn joule_heating_solved(
    model: &Model,
    step: Option<&str>,
    load: Option<&str>,
    limits: &Limits,
) -> Result<(Vec<JouleHeating>, Vec<String>, Vec<fieldcraft_model::TableRange>)> {
    fieldcraft_model::progress::check()?;
    let resolved = model.resolve()?;
    let step = model.select_step(step, |p| p.is_thermal(), "heat transfer")?;
    if active(model, step).next().is_none() {
        return Err(Error::Invalid(format!("step `{}` has no joule_heating load", step.name)));
    }
    let mesh = HeatMesh::new(model, &resolved, limits.max_dofs)?;
    let asked = active(model, step).filter(|(name, _, _)| load.is_none_or(|l| l == *name));
    let circuits = asked.map(|load| Circuit::new(model, &resolved, load, &mesh, limits)).collect::<Result<Vec<_>>>()?;
    let (mut warnings, mut ranges) = (Vec::new(), Vec::new());
    let temperature: Option<Vec<f64>> = if circuits.iter().any(Circuit::thermoelectric) {
        refuse_transient(step)?;
        let t = temperatures_at(model, &resolved, step, limits, &mesh.labels, &mut warnings, &mut ranges)?;
        Some(t.into_iter().map(|t| t.ok_or_else(|| Error::Internal("conductor temperature".into()))).collect::<Result<_>>()?)
    } else {
        None
    };
    let t = temperature.as_deref();
    let mut out = Vec::new();
    for c in &circuits {
        let flow = c.solve(&mesh, t)?;
        let mut elements = Vec::with_capacity(c.parts.len());
        let (mut loss, mut converted) = (0.0, 0.0);
        let mut range: Option<[f64; 2]> = None;
        if !c.thermoelectric() {
            loss = c.dissipated(&mesh, &flow.potential)?.iter().map(|(_, q)| q).sum();
        }
        for part in &c.parts {
            let e = part.element(&mesh)?;
            let (field, points) = Circuit::density(part, &mesh, &flow.potential, t)?;
            if let Some(t) = t.filter(|_| c.thermoelectric()) {
                let te = Circuit::temperatures(part, &mesh, t)?;
                for t in &te {
                    let [low, high] = range.unwrap_or([*t; 2]);
                    range = Some([low.min(*t), high.max(*t)]);
                }
                let at = |err| Error::element(part.label, err);
                let kernel = e.kernel()?;
                // −S ∇T, so that S J·∇T is less its product with J.
                let thermal = kernel.flux([part.seebeck; 3], &te).map_err(at)?;
                let dot = |a: &[f64; 3], b: &[f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
                // J/√σ before the square, as in [`ElementCurrent::heat_density`].
                let root = part.sigma.sqrt();
                let heat: Vec<f64> = points.iter().map(|p| p.flux.map(|j| j / root)).map(|j| dot(&j, &j)).collect();
                let work: Vec<f64> = points.iter().zip(&thermal).map(|(p, s)| -dot(&p.flux, &s.flux)).collect();
                loss += kernel.source_at(&heat).map_err(at)?.iter().sum::<f64>();
                converted += kernel.source_at(&work).map_err(at)?.iter().sum::<f64>();
            }
            elements.push(ElementCurrent { label: part.label, kind: e.kind, conductivity: part.sigma, seebeck: part.seebeck, points, field });
        }
        out.push(JouleHeating {
            load: c.name.to_string(),
            set: c.set.to_string(),
            nodes: (0..c.layout.nodes()).filter_map(|i| c.layout.label(i)).collect(),
            potential: flow.potential,
            terminals: flow.terminals,
            loss,
            converted,
            temperatures: range,
            elements,
        });
    }
    Ok((out, warnings, ranges))
}
