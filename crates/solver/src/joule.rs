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
use crate::heat::{HeatElem, HeatMesh};
use crate::sparse::{Csr, ElementMatrix, NodeGraph, Scatter};
use crate::system::{BALANCE_TOLERANCE, hold};
use crate::{Error, Limits, Result};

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
    /// J at the integration points, A/m².
    pub points: Vec<PointFlux>,
}

impl ElementCurrent {
    /// E = J/σ at a point's current density, V/m.
    pub fn field(&self, j: [f64; 3]) -> [f64; 3] {
        j.map(|c| c / self.conductivity)
    }

    /// J·E at a point's current density, W/m³.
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
    /// The heat dissipated in the conductor, W: what the heat step receives.
    pub loss: f64,
    /// By label.
    pub elements: Vec<ElementCurrent>,
}

impl JouleHeating {
    /// The electrical power the terminals supply, W.
    pub fn terminal_power(&self) -> f64 {
        self.terminals.iter().map(TerminalFlow::power).sum()
    }

    /// The currents' sum, A: zero but for round-off.
    pub fn imbalance(&self) -> f64 {
        self.terminals.iter().map(|t| t.current).sum()
    }
}

/// A solved conductor and the heat at the heat mesh's nodes.
struct Conductor {
    layout: DofLayout,
    potential: Vec<f64>,
    terminals: Vec<TerminalFlow>,
    /// (heat mesh node index, heat).
    heat: Vec<(usize, f64)>,
}

/// The conductor's elements with their σ, by label.
fn elements<'m>(model: &Model, resolved: &Resolved, mesh: &'m HeatMesh, name: &str, set: &str) -> Result<Vec<(&'m HeatElem, f64)>> {
    let wanted = resolved.sets.get(set).map(|s| s.elements.as_slice()).unwrap_or_default();
    let mut sigma: BTreeMap<u32, Option<f64>> = wanted.iter().map(|l| (*l, None)).collect();
    for section in model.sections().values() {
        let conductivity = model.material(&section.material).and_then(|m| m.electrical_conductivity);
        for label in resolved.sets.get(&section.set).map(|s| s.elements.as_slice()).unwrap_or_default() {
            if let Some(slot) = sigma.get_mut(label) {
                *slot = Some(conductivity.ok_or_else(|| {
                    Error::Invalid(format!("load `{name}`: material `{}` of element {label} has no electrical conductivity", section.material))
                })?);
            }
        }
    }
    if sigma.is_empty() {
        return Err(Error::Invalid(format!("load `{name}`: set `{set}` has no elements to carry the current")));
    }
    sigma
        .into_iter()
        .map(|(label, s)| {
            mesh.element(label).zip(s).ok_or_else(|| Error::Invalid(format!("load `{name}`: element {label} is not a solid element with a section")))
        })
        .collect()
}

/// Refuse a tie between two parts of the conductor, which would pass current it does not model.
fn refuse_ties(model: &Model, resolved: &Resolved, name: &str, elements: &[(&HeatElem, f64)]) -> Result<()> {
    let touches = |set: &str| {
        let faces = resolved.sets.get(set).map(|s| s.faces.as_slice()).unwrap_or_default();
        faces.iter().any(|f| elements.binary_search_by_key(&f.element, |(e, _)| e.label).is_ok())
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
fn refuse_floating(name: &str, nodes: &[Vec<usize>], held: &[Option<f64>], layout: &DofLayout) -> Result<()> {
    let mut parent: Vec<usize> = (0..held.len()).collect();
    for e in nodes {
        for w in e.windows(2) {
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
fn conductance(elements: &[(&HeatElem, f64)], nodes: &[Vec<usize>], graph: &NodeGraph, layout: &DofLayout) -> Result<Csr> {
    let mut k = graph.zero_matrix(layout);
    let mut scatter = Scatter::new(layout.slots());
    for round in fieldcraft_parallel::blocks(elements.len(), ROUND) {
        let (part, idx) = (elements.get(round.clone()).unwrap_or_default(), nodes.get(round).unwrap_or_default());
        let computed: Vec<Vec<f64>> = fieldcraft_parallel::map_grained(part.len(), GRAIN, |i| -> Result<_> {
            let (e, sigma) = part.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
            Ok(e.kernel()?.conductivity([*sigma; 3]).map_err(|err| Error::element(e.label, err))?.data)
        })
        .into_iter()
        .collect::<Result<_>>()?;
        let entries: Vec<ElementMatrix<'_>> =
            idx.iter().zip(&computed).map(|(nodes, data)| ElementMatrix::Block { nodes, kinds: DofSet::TEMPERATURE, data }).collect();
        scatter.add(&mut k, layout, &entries)?;
    }
    Ok(k)
}

/// The nodal potentials of an element.
fn local(potential: &[f64], nodes: &[usize]) -> Vec<f64> {
    nodes.iter().map(|n| potential.get(*n).copied().unwrap_or(0.0)).collect()
}

/// Solve the conductor `elements` of load `name` between its terminals.
fn conduct(
    model: &Model,
    resolved: &Resolved,
    name: &str,
    held_at: &[Terminal],
    elements: &[(&HeatElem, f64)],
    mesh: &HeatMesh,
    limits: &Limits,
) -> Result<Conductor> {
    refuse_ties(model, resolved, name, elements)?;
    let label = |n: &usize| mesh.labels.get(*n).copied();
    let layout = DofLayout::uniform(elements.iter().flat_map(|(e, _)| e.nodes.iter().filter_map(label)), DofSet::TEMPERATURE);
    let nodes: Vec<Vec<usize>> = elements.iter().map(|(e, _)| e.nodes.iter().filter_map(label).filter_map(|l| layout.node(l)).collect()).collect();
    let (held, owner) = terminals(model, resolved, name, held_at, &layout)?;
    refuse_floating(name, &nodes, &held, &layout)?;

    let xyz: Vec<[f64; 3]> =
        (0..layout.nodes()).filter_map(|i| layout.label(i)).filter_map(|l| mesh.layout.node(l)).filter_map(|n| mesh.xyz.get(n).copied()).collect();
    let graph = NodeGraph::new(layout.nodes(), nodes.iter().map(Vec::as_slice));
    let k = conductance(elements, &nodes, &graph, &layout)?;
    let budget = Budget { max_bytes: limits.max_store_entries().saturating_mul(8), pattern_entries: graph.entries(&layout), matrices: 1 };
    let eqs = Reduction::ordered(&layout, std::iter::empty(), &graph, &xyz, &[], |_| Ok(held), budget)?;
    // Without a free node (one element between two terminals) the held potentials are the answer.
    let mut q = Vec::new();
    if eqs.neq() > 0 {
        let [reduced] = eqs.reduce([&k])?;
        let factor = Factor::new(&UpperColumns::from_symmetric(&reduced), limits.max_factor_entries).map_err(|e| match e {
            FactorError::TooLarge { entries, limit } => Error::factor_limit(entries, limit),
            FactorError::OutOfMemory { entries } => Error::Limit(format!("not enough memory for the factorization ({entries} entries)")),
            FactorError::Internal(what) => Error::Internal(what),
            FactorError::Cancelled => Error::Model(fieldcraft_model::Error::Cancelled),
            FactorError::NotPositiveDefinite { .. } | FactorError::Singular { .. } => {
                Error::Singular(format!("load `{name}`: the conductor's potential cannot be solved; its elements are too distorted"))
            }
        })?;
        q = eqs.rhs(&vec![0.0; layout.dofs()], &k);
        factor.solve(&mut q)?;
    }
    let potential = eqs.expand(&q, true);
    if potential.iter().any(|v| !v.is_finite()) {
        return Err(Error::Singular(format!("load `{name}`: the conductor's potential is not finite")));
    }

    let mut flows: Vec<TerminalFlow> = held_at.iter().map(|t| TerminalFlow { set: t.set.clone(), potential: t.potential, current: 0.0 }).collect();
    let mut current = vec![0.0; layout.dofs()];
    k.mul(&potential, &mut current);
    for (i, terminal) in current.iter().zip(&owner) {
        if let Some(flow) = terminal.and_then(|t| flows.get_mut(t)) {
            flow.current += i;
        }
    }
    let mut heat = Vec::new();
    for ((e, sigma), local_nodes) in elements.iter().zip(&nodes) {
        let q = e.kernel()?.dissipation([*sigma; 3], &local(&potential, local_nodes)).map_err(|err| Error::element(e.label, err))?;
        heat.extend(e.nodes.iter().copied().zip(q));
    }
    if heat.iter().any(|(_, q)| !q.is_finite()) || flows.iter().any(|f| !f.current.is_finite()) {
        return Err(Error::Singular(format!("load `{name}`: the generated heat or the terminal current is not finite")));
    }
    Ok(Conductor { layout, potential, terminals: flows, heat })
}

/// Each active Joule load of `step`: its name, conductor set and terminals.
fn active<'m>(model: &'m Model, step: &'m Step) -> impl Iterator<Item = (&'m str, &'m str, &'m [Terminal])> {
    step.loads.iter().filter_map(|name| match model.load(name)? {
        Load::JouleHeating { set, terminals } => Some((name.as_str(), set.as_str(), terminals.as_slice())),
        _ => None,
    })
}

/// The heat of the step's currents at the nodes of `mesh`, by load. A load whose heat and terminal
/// power differ by more than [`BALANCE_TOLERANCE`] is warned of.
pub(crate) fn heat(
    model: &Model,
    resolved: &Resolved,
    mesh: &HeatMesh,
    step: &Step,
    limits: &Limits,
    warnings: &mut Vec<String>,
) -> Result<BTreeMap<String, Vec<(usize, f64)>>> {
    let mut out = BTreeMap::new();
    for (name, set, held) in active(model, step) {
        let c = conduct(model, resolved, name, held, &elements(model, resolved, mesh, name, set)?, mesh, limits)?;
        let loss: f64 = c.heat.iter().map(|(_, q)| q).sum();
        let power: f64 = c.terminals.iter().map(TerminalFlow::power).sum();
        // The powers of the terminals may cancel but for the loss: measured against their sizes.
        let scale = c.terminals.iter().map(|t| t.power().abs()).fold(loss.abs(), f64::max);
        if !((loss - power).abs() <= BALANCE_TOLERANCE * scale) {
            warnings.push(format!("load `{name}`: the heat of the current, {loss:.6e} W, and the terminals' power, {power:.6e} W, differ"));
        }
        out.insert(name.to_string(), c.heat);
    }
    Ok(out)
}

/// Solve the current of every `joule_heating` load of step `step` (or of the model's only heat
/// transfer or coupled step), without solving the heat.
pub fn joule_heating(model: &Model, step: Option<&str>, limits: &Limits) -> Result<Vec<JouleHeating>> {
    joule_heating_of(model, step, None, limits)
}

/// [`joule_heating`] for one load by name (all of the step's when `load` is `None`). A load other
/// than the one asked for is not solved, so its material or terminals cannot make the query fail.
pub fn joule_heating_of(model: &Model, step: Option<&str>, load: Option<&str>, limits: &Limits) -> Result<Vec<JouleHeating>> {
    fieldcraft_model::progress::check()?;
    let resolved = model.resolve()?;
    let step = model.select_step(step, |p| p.is_thermal(), "heat transfer")?;
    if active(model, step).next().is_none() {
        return Err(Error::Invalid(format!("step `{}` has no joule_heating load", step.name)));
    }
    let mesh = HeatMesh::new(model, &resolved, limits.max_dofs)?;
    let mut out = Vec::new();
    for (name, set, held) in active(model, step).filter(|(name, _, _)| load.is_none_or(|l| l == *name)) {
        let conductor = elements(model, &resolved, &mesh, name, set)?;
        let c = conduct(model, &resolved, name, held, &conductor, &mesh, limits)?;
        let mut currents = Vec::with_capacity(conductor.len());
        for (e, sigma) in &conductor {
            let nodes: Vec<usize> = e.nodes.iter().filter_map(|n| mesh.labels.get(*n)).filter_map(|l| c.layout.node(*l)).collect();
            let points = e.kernel()?.flux([*sigma; 3], &local(&c.potential, &nodes)).map_err(|err| Error::element(e.label, err))?;
            currents.push(ElementCurrent { label: e.label, kind: e.kind, conductivity: *sigma, points });
        }
        out.push(JouleHeating {
            load: name.to_string(),
            set: set.to_string(),
            nodes: (0..c.layout.nodes()).filter_map(|i| c.layout.label(i)).collect(),
            potential: c.potential,
            terminals: c.terminals,
            loss: c.heat.iter().map(|(_, q)| q).sum(),
            elements: currents,
        });
    }
    Ok(out)
}
