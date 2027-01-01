//! Brittle fracture of a structure under a static step's loads: where cracks start, the path they
//! take and what the part still carries ([`solve_fracture`]).
//!
//! The crack is a damage field ([`fieldcraft_fem::phase_field`]), so it needs no path and no
//! crack-front mesh. The loads and the prescribed motions grow together from zero by a load factor
//! f, in equal increments. At each one the displacements and the damage are found by alternate
//! minimisation (B. Bourdin, G. A. Francfort, J.-J. Marigo, "Numerical experiments in revisited
//! brittle fracture", *J. Mech. Phys. Solids* 48:797–826, 2000): the energy is minimised for one
//! with the other held, turn by turn, until the damage settles. Each turn is a linear symmetric
//! solve, and none raises the energy, so the method follows a crack that runs through a part at
//! one load; it then takes about a turn per element the crack crosses.
//!
//! With the damage held the structure is linear, so its response at f is f times that at the full
//! load, which is the one solved. Whether a crack is closed is taken from the increment before,
//! so that contact opening and closing within one cannot keep the turns from settling.

use std::collections::BTreeMap;

use fieldcraft_fem::phase_field::{Toughness, damage, kept, surface};
use fieldcraft_fem::{DofKind, DofLayout, DofSet};
use fieldcraft_model::{Load, Model, Procedure, progress};

use crate::analysis::{Setup, Stats, budget, factor_raw, ignored_dashpots, pattern, reduction, split};
use crate::cholesky::FactorError;
use crate::constraints::{Budget, Reduction};
use crate::graded::{Part, Structure, each_part, energies, gather, parts, region_nodes, rest};
use crate::sparse::{ElementMatrix, NodeGraph, Scatter};
use crate::system::{Elem, InitialState, Mesh, inelastic_warnings, loads};
use crate::{Error, Limits, Result};

/// Most regions one analysis takes.
const MAX_REGIONS: usize = 200;
/// Most load increments.
pub const MAX_INCREMENTS: usize = 10_000;
/// Most turns between the displacements and the damage in one increment.
pub const MAX_PASSES: usize = 100_000;

/// The turns stop when no node's damage changes by more than this.
const SETTLED: f64 = 1e-3; // unit-factors: a change of the damage, which has no unit

/// The damage a node counts as cracked from: 1/400 of the stiffness is left.
pub const CRACKED: f64 = 0.95;

/// The increments stop once the energy stored at a given load has changed by this factor from the
/// whole part's: it has come apart, and what is left is the crack's remaining stiffness.
const APART: f64 = 100.0;

/// Elements that can crack.
#[derive(Debug, Clone, PartialEq)]
pub struct FractureRegion {
    /// A set of solid or 2D elements.
    pub set: String,
    /// The energy a crack takes per area, J/m².
    pub toughness: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct FractureInput {
    /// The parts that can crack; everything else stays whole.
    pub regions: Vec<FractureRegion>,
    /// The length a crack is spread over, m.
    pub length: f64,
    /// A set of faces, edges or nodes that is cracked from the start.
    pub crack: Option<String>,
    /// A set whose reaction and mean displacement are wanted at every increment.
    pub watch: Option<String>,
    /// Equal load increments up to the step's loads.
    pub increments: usize,
    /// Most turns per increment.
    pub max_passes: usize,
}

/// The structure at one load factor.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FractureIncrement {
    pub factor: f64,
    /// The strain energy, J.
    pub stored: f64,
    /// The energy the cracks have taken, J.
    pub crack: f64,
    /// The largest damage of a node.
    pub damage: f64,
    pub passes: usize,
    /// Whether the damage settled within the turns allowed.
    pub settled: bool,
    /// The watched set's reaction, N, and mean displacement, m.
    pub reaction: [f64; 3],
    pub displacement: [f64; 3],
}

#[derive(Debug, Clone, PartialEq)]
pub struct FractureResult {
    pub step: String,
    pub increments: Vec<FractureIncrement>,
    /// Whether the part came apart, at the last increment.
    pub apart: bool,
    /// The labels of the mesh's nodes, ascending; the rest is per node, at the last increment.
    pub nodes: Vec<u32>,
    pub displacement: Vec<[f64; 3]>,
    /// 0 in whole material to 1 in a crack; `None` outside the regions.
    pub damage: Vec<Option<f64>>,
    pub stats: Stats,
    pub warnings: Vec<String>,
}

/// What a part of the regions remembers at its integration points.
struct Memory {
    toughness: Toughness,
    /// H, the largest ψ⁺ so far.
    driven: Vec<f64>,
    closed: Vec<bool>,
}

/// The elements of the regions with their toughness.
fn regions<'a>(model: &Model, mesh: &'a Mesh, input: &FractureInput) -> Result<Vec<(&'a Elem, Toughness)>> {
    if input.regions.is_empty() {
        return Err(Error::Invalid("name the regions that can crack, with their toughness".into()));
    }
    if input.regions.len() > MAX_REGIONS {
        return Err(Error::Limit(format!("{} regions; at most {MAX_REGIONS}", input.regions.len())));
    }
    if !(input.length > 0.0 && input.length.is_finite()) {
        return Err(Error::Invalid(format!("the length a crack is spread over must be a positive number, got {} m", input.length)));
    }
    let mut of: BTreeMap<u32, &FractureRegion> = BTreeMap::new();
    for r in &input.regions {
        if !(r.toughness > 0.0 && r.toughness.is_finite()) {
            return Err(Error::Invalid(format!("region `{}`: the toughness must be a positive number, got {} J/m²", r.set, r.toughness)));
        }
        let labels = model.resolve_set(&r.set)?.elements;
        if labels.is_empty() {
            return Err(Error::Invalid(format!("region `{}` has no elements", r.set)));
        }
        for label in labels {
            if let Some(other) = of.insert(label, r) {
                return Err(Error::Invalid(format!("element {label} is in both regions `{}` and `{}`", other.set, r.set)));
            }
        }
    }
    let mut out = Vec::with_capacity(of.len());
    for e in &mesh.elements {
        if let Some(r) = of.remove(&e.label) {
            out.push((e, Toughness { energy: r.toughness, length: input.length }));
        }
    }
    match of.first_key_value() {
        Some((label, r)) => Err(Error::Invalid(format!("element {label} of region `{}` is no solid or 2D element of the analysis", r.set))),
        None => Ok(out),
    }
}

/// The mesh's nodes on a set's faces, edges, elements and nodes, ascending.
fn set_nodes(model: &Model, mesh: &Mesh, name: &str) -> Result<Vec<usize>> {
    let set = model.resolve_set(name)?;
    let faces = set.faces.iter().filter_map(|f| model.face_nodes(*f)).flatten();
    let edges = set.edges.iter().filter_map(|e| model.edge_nodes(*e)).flatten();
    let mut out: Vec<usize> = faces.chain(edges).chain(set.nodes.iter().copied()).filter_map(|n| mesh.node(n)).collect();
    out.sort_unstable();
    out.dedup();
    Ok(out)
}

/// The damage's equations: one unknown per node of the regions, but 1 on the cracks given.
struct Damage {
    /// Mesh nodes, ascending.
    nodes: Vec<usize>,
    layout: DofLayout,
    graph: NodeGraph,
    red: Reduction,
}

impl Damage {
    fn new(model: &Model, mesh: &Mesh, elements: &[&Elem], input: &FractureInput, limits: &Limits) -> Result<Damage> {
        let nodes = region_nodes(elements);
        let label = |n: &usize| mesh.labels.get(*n).copied().ok_or_else(|| Error::Internal("node index".into()));
        let labels = nodes.iter().map(label).collect::<Result<Vec<u32>>>()?;
        let layout = DofLayout::uniform(labels, DofSet::TEMPERATURE);
        let mut fixed = vec![None; nodes.len()];
        if let Some(name) = &input.crack {
            if !model.resolve_set(name)?.elements.is_empty() {
                return Err(Error::Invalid(format!("crack `{name}` is a set of elements: a crack is a set of faces, edges or nodes")));
            }
            for n in set_nodes(model, mesh, name)? {
                if let Some(slot) = nodes.binary_search(&n).ok().and_then(|i| fixed.get_mut(i)) {
                    *slot = Some(1.0);
                }
            }
            if fixed.iter().all(Option::is_none) {
                return Err(Error::Invalid(format!("crack `{name}` has no node in the regions that can crack")));
            }
        }
        let local = elements.iter().map(|e| e.nodes.iter().filter_map(|n| nodes.binary_search(n).ok()).collect::<Vec<usize>>());
        let graph = NodeGraph::new(nodes.len(), local);
        let xyz: Vec<[f64; 3]> = nodes.iter().map(|n| mesh.xyz.get(*n).copied().unwrap_or_default()).collect();
        let budget = Budget { max_bytes: limits.max_store_entries().saturating_mul(8), pattern_entries: graph.entries(&layout), matrices: 1 };
        let red = Reduction::ordered(&layout, std::iter::empty(), &graph, &xyz, &[], |_| Ok(fixed), budget)?;
        if red.neq() == 0 {
            return Err(Error::Invalid("every node of the regions is cracked from the start".into()));
        }
        Ok(Damage { nodes, layout, graph, red })
    }

    /// The damage for the driving energies `driven` of every part.
    fn solve(&self, parts: &[Part<'_>], memory: &[Memory], driven: &[Vec<f64>], limits: &Limits) -> Result<Vec<f64>> {
        let mut k = self.graph.zero_matrix(&self.layout);
        let mut f = vec![0.0; self.nodes.len()];
        let mut scatter = Scatter::new(self.layout.slots());
        each_part(
            parts,
            |i, part| {
                let toughness = memory.get(i).map(|m| m.toughness).ok_or_else(|| fieldcraft_fem::Error::Invalid("no toughness".into()))?;
                damage(&part.kernel, &toughness, driven.get(i).map(Vec::as_slice).unwrap_or_default())
            },
            |some, computed| {
                let entries: Vec<ElementMatrix<'_>> = some
                    .iter()
                    .zip(&computed)
                    .map(|(p, (k, _))| ElementMatrix::Block { nodes: &p.nodes, kinds: DofSet::TEMPERATURE, data: &k.data })
                    .collect();
                scatter.add(&mut k, &self.layout, &entries)?;
                for (p, (_, part)) in some.iter().zip(&computed) {
                    for (n, v) in p.nodes.iter().zip(part) {
                        if let Some(x) = f.get_mut(*n) {
                            *x += v;
                        }
                    }
                }
                Ok(())
            },
        )?;
        let [reduced] = self.red.reduce([&k])?;
        let factor = factor_raw(&reduced, limits).map_err(|e| match e {
            FactorError::TooLarge { entries, limit } => Error::factor_limit(entries, limit),
            FactorError::OutOfMemory { entries } => Error::Limit(format!("not enough memory for the factorization ({entries} entries)")),
            FactorError::Cancelled => Error::Model(fieldcraft_model::Error::Cancelled),
            FactorError::Internal(what) => Error::Internal(what),
            FactorError::NotPositiveDefinite { .. } | FactorError::Singular { .. } => {
                Error::Singular("the damage equation is singular: the toughness or the length is too small or too large for the strain energy".into())
            }
        })?;
        let mut q = self.red.rhs(&f, &k);
        factor.solve(&mut q)?;
        let d = self.red.expand(&q, true);
        if d.iter().any(|v| !v.is_finite()) {
            return Err(Error::Singular("the damage is not finite".into()));
        }
        Ok(d.into_iter().map(|v| v.clamp(0.0, 1.0)).collect())
    }
}

/// The share of the stiffness the damage leaves at every integration point.
fn shares(parts: &[Part<'_>], memory: &[Memory], damage: &[f64]) -> Result<Vec<Vec<f64>>> {
    let mut out = Vec::with_capacity(parts.len());
    each_part(
        parts,
        |i, part| {
            let closed = memory.get(i).map(|m| m.closed.as_slice()).unwrap_or_default();
            let damage = part.kernel.values(&gather(damage, &part.nodes))?;
            Ok(damage.into_iter().zip(closed).map(|(d, closed)| kept(d, *closed)).collect())
        },
        |_, computed| {
            out.extend(computed);
            Ok(())
        },
    )?;
    Ok(out)
}

fn close(memory: &mut [Memory], psi: &[Vec<[f64; 2]>]) {
    for (m, psi) in memory.iter_mut().zip(psi) {
        m.closed = psi.iter().map(|[open, shut]| open < shut).collect();
    }
}

/// How many cracked elements have nodes farther apart along an edge than half the length.
fn coarse(parts: &[Part<'_>], damage: &[f64], length: f64) -> usize {
    let long = |p: &&Part<'_>| {
        let at = |i: usize| p.element.xyz.get(i).copied().unwrap_or_default();
        p.element.kind.edges().iter().any(|edge| {
            let (Some(a), Some(b)) = (edge.first(), edge.get(1)) else { return false };
            let (a, b) = (at(*a), at(*b));
            let apart = [0, 1, 2].iter().map(|k| (a[*k] - b[*k]) * (a[*k] - b[*k])).sum::<f64>().sqrt();
            // A mid-side node halves the distance.
            apart / (edge.len() - 1) as f64 > 0.5 * length * (1.0 + 1e-6) // unit-factors: a round-off margin
        })
    };
    let cracked = |p: &&Part<'_>| gather(damage, &p.nodes).iter().any(|d| *d >= CRACKED);
    parts.iter().filter(cracked).filter(long).count()
}

/// The cracks a static step's loads and prescribed motions make as they grow from zero (the module
/// docs).
pub fn solve_fracture(model: &Model, step: Option<&str>, input: &FractureInput, limits: &Limits) -> Result<FractureResult> {
    progress::check()?;
    for (what, value, most) in [("increments", input.increments, MAX_INCREMENTS), ("turns per increment", input.max_passes, MAX_PASSES)] {
        if value == 0 || value > most {
            return Err(Error::Limit(format!("{value} {what}; from 1 to {most}")));
        }
    }
    let resolved = model.resolve()?;
    let step = model.select_step(step, |p| matches!(p, Procedure::Static {}), "static")?;
    crate::system::refuse_contact(model, "brittle fracture")?;
    if let Some(name) = step.loads.iter().find(|name| model.load(name).is_some_and(Load::is_temperature)) {
        return Err(Error::NotSupported(format!("temperature load `{name}` in a fracture analysis")));
    }
    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    let mut warnings: Vec<String> = resolved.warnings.iter().map(ToString::to_string).chain(mesh.warnings.iter().cloned()).collect();
    warnings.extend(inelastic_warnings(model));
    if !InitialState::new(model, &mesh, step, &mut warnings)?.stress.is_empty() {
        return Err(Error::NotSupported("an initial stress in a fracture analysis".into()));
    }
    ignored_dashpots(&mesh, &mut warnings);

    let (elements, toughness): (Vec<&Elem>, Vec<Toughness>) = regions(model, &mesh, input)?.into_iter().unzip();
    let damage_of = Damage::new(model, &mesh, &elements, input, limits)?;
    let parts = parts(&mesh, &elements, &damage_of.nodes, &mut warnings)?;
    let watched = input.watch.as_ref().map(|name| set_nodes(model, &mesh, name)).transpose()?;
    if watched.as_ref().is_some_and(Vec::is_empty) {
        return Err(Error::Invalid(format!("the watched set `{}` has no node of the analysis", input.watch.as_deref().unwrap_or_default())));
    }

    let graph = pattern(&mesh);
    let setup = Setup { model, resolved: &resolved, mesh: &mesh, step, sector: None };
    let red = reduction(&setup, true, &graph, budget(limits, &mesh, &graph, 1), &mut warnings)?;
    if red.neq() == 0 {
        return Err(Error::Invalid("every degree of freedom is prescribed; there is nothing to solve".into()));
    }
    let f = loads(model, &resolved, &mesh, step, &red.active)?;
    let rest = rest(&mesh, &graph, &parts)?;
    let structure = Structure { mesh: &mesh, red, rest: &rest, f };

    let mut memory: Vec<Memory> = parts
        .iter()
        .zip(toughness)
        .map(|(p, toughness)| Memory { toughness, driven: vec![0.0; p.kernel.points()], closed: vec![false; p.kernel.points()] })
        .collect();
    let driven: Vec<Vec<f64>> = memory.iter().map(|m| m.driven.clone()).collect();
    let mut damage = damage_of.solve(&parts, &memory, &driven, limits)?;
    // The given cracks' faces: which are pressed together.
    let first = structure.solve(&parts, &shares(&parts, &memory, &damage)?, limits)?;
    close(&mut memory, &energies(&parts, &first.u)?);
    let mut entries = first.entries;
    let mut u = first.u;

    let mut increments = Vec::with_capacity(input.increments);
    let mut apart = false;
    // uᵀ K u at the start, once the given cracks' faces meet where they are pressed.
    let mut whole = None;
    progress::stage("Load increment", Some(input.increments as f64), "");
    for i in 1..=input.increments {
        let factor = i as f64 / input.increments as f64;
        let mut passes = 0;
        let (response, psi, settled) = loop {
            progress::check()?;
            passes += 1;
            let response = structure.solve(&parts, &shares(&parts, &memory, &damage)?, limits)?;
            whole.get_or_insert(response.twice);
            let psi = energies(&parts, &response.u)?;
            let driven: Vec<Vec<f64>> = memory
                .iter()
                .zip(&psi)
                .map(|(m, psi)| m.driven.iter().zip(psi).map(|(h, [open, _])| h.max(factor * factor * open)).collect())
                .collect();
            let next = damage_of.solve(&parts, &memory, &driven, limits)?;
            let change = next.iter().zip(&damage).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
            damage = next;
            let settled = change <= SETTLED;
            if settled || passes >= input.max_passes {
                for (m, driven) in memory.iter_mut().zip(driven) {
                    m.driven = driven;
                }
                // The damage moved after this response was solved, and the little stiffness of a crack by a large share even
                // once the damage has settled: the reply is of the final damage.
                let response = structure.solve(&parts, &shares(&parts, &memory, &damage)?, limits)?;
                let psi = energies(&parts, &response.u)?;
                break (response, psi, settled);
            }
        };
        close(&mut memory, &psi);
        let mut crack = 0.0;
        each_part(
            &parts,
            |i, p| {
                let toughness = memory.get(i).map(|m| m.toughness).ok_or_else(|| fieldcraft_fem::Error::Invalid("no toughness".into()))?;
                surface(&p.kernel, &toughness, &gather(&damage, &p.nodes))
            },
            |_, computed| {
                crack += computed.iter().sum::<f64>();
                Ok(())
            },
        )?;
        let (mut reaction, mut displacement) = ([0.0; 3], [0.0; 3]);
        if let Some(nodes) = &watched {
            let reactions = structure.red.reactions(&response.k, &response.u, &structure.f);
            for (c, (r, d)) in reaction.iter_mut().zip(&mut displacement).enumerate() {
                let dofs: Vec<usize> = nodes.iter().filter_map(|n| DofKind::from_direction(c).and_then(|kind| mesh.layout.dof(*n, kind))).collect();
                *r = factor * gather(&reactions, &dofs).iter().sum::<f64>();
                *d = factor * gather(&response.u, &dofs).iter().sum::<f64>() / nodes.len() as f64;
            }
        }
        increments.push(FractureIncrement {
            factor,
            stored: 0.5 * factor * factor * response.twice,
            crack,
            damage: damage.iter().fold(0.0, |m, d| m.max(*d)),
            passes,
            settled,
            reaction,
            displacement,
        });
        entries = entries.max(response.entries);
        apart = whole.is_some_and(|whole| response.twice * APART < whole || response.twice > APART * whole);
        u = response.u.iter().map(|v| factor * v).collect();
        progress::count(i as f64);
        if apart {
            break;
        }
    }

    let unsettled = increments.iter().filter(|i| !i.settled).count();
    if unsettled > 0 {
        warnings.push(format!("the damage had not settled after {} turns in {unsettled} increments: allow more", input.max_passes));
    }
    let coarse = coarse(&parts, &damage, input.length);
    if coarse > 0 {
        warnings.push(format!(
            "{coarse} cracked elements are longer than half the length the crack is spread over: the crack takes more energy than its toughness; refine the mesh there"
        ));
    }
    let mut by_node = vec![None; mesh.labels.len()];
    for (n, d) in damage_of.nodes.iter().zip(&damage) {
        if let Some(slot) = by_node.get_mut(*n) {
            *slot = Some(*d);
        }
    }
    let (displacement, ..) = split(&u, &mesh);
    Ok(FractureResult {
        step: step.name.clone(),
        increments,
        apart,
        nodes: mesh.labels.clone(),
        displacement,
        damage: by_node,
        stats: Stats {
            dofs: mesh.dofs() + damage_of.nodes.len(),
            equations: structure.red.neq() + damage_of.red.neq(),
            factor_entries: entries,
            lanczos_vectors: 0,
        },
        warnings,
    })
}
