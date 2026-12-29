//! Consolidation: a porous elastic solid whose pores are full of fluid settles as the fluid drains
//! out of it, over time, under constant loads.
//!
//! # Theory and references
//! - M. A. Biot, "General theory of three-dimensional consolidation", *J. Appl. Phys.* 12:155–164,
//!   1941.
//! - K. Terzaghi, *Theoretical Soil Mechanics*, Wiley, 1943 (the one-dimensional case).
//! - O. Coussy, *Poromechanics*, Wiley, 2004 (the storage of a porous solid of compressible grains).
//! - R. Alexander, "Diagonally implicit Runge–Kutta methods for stiff O.D.E.'s", *SIAM J. Numer.
//!   Anal.* 14(6):1006–1021, 1977 (the two-stage method of order 2).
//! - R. J. Vanderbei, "Symmetric quasidefinite matrices", *SIAM J. Optim.* 5(1):100–113, 1995.
//!
//! The total stress is the solid's own, σ′ = D ε, less the part α p of the pore pressure that the
//! skeleton feels. With displacements u and pore pressures p at the nodes
//! ([`fieldcraft_fem::poro`]), equilibrium and the conservation of the fluid (Darcy's law) are
//!
//! ```text
//! K u − Q p = f
//! ζ̇ = −H p,   ζ = Qᵀ u + S p
//! ```
//!
//! with Q = ∫ α div(N)ᵀ L dV, H = ∫ κ ∇Lᵀ∇L dV, S = ∫ s LᵀL dV; κ is the mobility, the
//! hydraulic conductivity over the fluid's unit weight, and ζ the fluid taken in. The loads act in
//! full from t = 0 on a body whose fluid has not moved yet, ζ = 0, so the state carried from one
//! increment to the next is ζ alone. An initial stress is the skeleton's own before the loads, and
//! f holds its equivalent nodal forces too. Each of the two stages of Alexander's L-stable method solves
//!
//! ```text
//! |  K        −Q        | |u|   |  f |
//! | −Qᵀ  −(S + γ Δt H)  | |p| = | −ζ*|,   γ = 1 − 1/√2,
//! ```
//!
//! a symmetric quasi-definite matrix, which has an LDLᵀ factor in any order of its unknowns. The
//! increment doubles from stage to stage of the history, one factor each, as the drainage slows.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::poro::{Porous, plane, solid};
use fieldcraft_model::{Load, Model, Procedure};
use fieldcraft_parallel as parallel;

use crate::analysis::{GRAIN, Setup, assemble, budget, factor_symmetric, pattern, reduction, split};
use crate::cholesky::FactorError;
use crate::constraints::Reduction;
use crate::ldlt::Kind;
use crate::sparse::Csr;
use crate::system::{InitialState, Kernel, Mesh, inelastic_warnings, loads};
use crate::{Error, Limits, Result, Stats};

/// Most doublings of the increment.
pub const MAX_STAGES: usize = 40;
/// Most increments between two doublings.
pub const MAX_INCREMENTS: usize = 1000;
/// Most nodes whose histories are kept.
pub const MAX_HISTORY_NODES: usize = 100;
/// Iterative refinement steps of each solve.
const REFINEMENT_STEPS: usize = 2;

/// Inputs of a consolidation analysis (SI).
#[derive(Debug, Clone, PartialEq)]
pub struct ConsolidationInput {
    /// The solid's hydraulic conductivity k, m/s.
    pub conductivity: f64,
    /// The unit weight γ_w of the fluid, N/m³.
    pub fluid_weight: f64,
    /// The bulk modulus of the fluid, Pa; `None` for one that does not compress.
    pub fluid_bulk_modulus: Option<f64>,
    /// The pores' share of the volume, needed with a fluid or grains that compress.
    pub porosity: Option<f64>,
    /// Biot's coefficient α, 1 for grains that do not compress.
    pub biot: f64,
    /// Sets of faces, edges or nodes where the fluid leaves freely, p = 0.
    pub drained: Vec<String>,
    pub duration: f64,
    /// Stages of the history, the increment of each twice that of the one before.
    pub stages: usize,
    /// Increments per stage.
    pub increments: usize,
    /// Nodes whose histories to keep.
    pub nodes: Vec<u32>,
}

/// A node's displacement and pore pressure at each time.
#[derive(Debug, Clone, PartialEq)]
pub struct ConsolidationHistory {
    pub node: u32,
    pub displacement: Vec<[f64; 3]>,
    pub pressure: Vec<f64>,
}

/// The response of [`solve_consolidation`].
#[derive(Debug, Clone, PartialEq)]
pub struct ConsolidationResult {
    pub step: String,
    /// The end of each increment.
    pub times: Vec<f64>,
    /// The average pore pressure over the volume at each time.
    pub mean_pressure: Vec<f64>,
    /// The node of the largest pore pressure, in magnitude, at each time, and the pressure.
    pub peak_pressure: Vec<(u32, f64)>,
    pub nodes: Vec<u32>,
    /// Displacements at the end.
    pub displacement: Vec<[f64; 3]>,
    pub histories: Vec<ConsolidationHistory>,
    pub stats: Stats,
    pub warnings: Vec<String>,
}

/// The pore pressures' nodes and the entries of Q, H and S over the free equations.
struct Fluid {
    /// The pressure unknown of each mesh node that is a corner of a solid element.
    of_node: BTreeMap<usize, usize>,
    /// The mesh node of each pressure unknown.
    nodes: Vec<usize>,
    /// Q's column of each pressure: `(equation, value)`, ascending.
    coupling: Vec<Vec<(usize, f64)>>,
    /// The rows of H and S: `(pressure, H, S)`, ascending.
    rows: Vec<Vec<(usize, f64, f64)>>,
    /// Qᵀ times the prescribed motion.
    prescribed: Vec<f64>,
    /// ∫ L dV of each pressure: weights of the average pressure.
    volume: Vec<f64>,
    /// Per mid-side node, the two corners its pressure is halfway between.
    between: BTreeMap<usize, [usize; 2]>,
}

/// A solid's integrals with its material's part: storage per pressure and volume.
struct Computed {
    porous: Porous,
    storage: f64,
}

fn positive(name: &str, v: f64) -> Result<()> {
    if v.is_finite() && v > 0.0 { Ok(()) } else { Err(Error::Invalid(format!("the {name} must be positive, got {v}"))) }
}

fn check(input: &ConsolidationInput) -> Result<()> {
    positive("hydraulic conductivity", input.conductivity)?;
    positive("fluid's unit weight", input.fluid_weight)?;
    positive("mobility", input.conductivity / input.fluid_weight)?;
    positive("duration", input.duration)?;
    if let Some(k) = input.fluid_bulk_modulus {
        positive("fluid's bulk modulus", k)?;
    }
    if !(input.biot > 0.0 && input.biot <= 1.0) {
        return Err(Error::Invalid(format!("Biot's coefficient is above 0 and at most 1, got {}", input.biot)));
    }
    match input.porosity {
        Some(n) if !(n > 0.0 && n < 1.0) => return Err(Error::Invalid(format!("the porosity is between 0 and 1, got {n}"))),
        Some(n) if n > input.biot => {
            return Err(Error::Invalid(format!("Biot's coefficient, {}, is at least the porosity, {n}", input.biot)));
        }
        None if input.fluid_bulk_modulus.is_some() || input.biot < 1.0 => {
            return Err(Error::Invalid(
                "a fluid or grains that compress (a fluid bulk modulus, or a Biot coefficient below 1) need the porosity".into(),
            ));
        }
        _ => {}
    }
    for (what, v, most) in [("stages", input.stages, MAX_STAGES), ("increments per stage", input.increments, MAX_INCREMENTS)] {
        if !(1..=most).contains(&v) {
            return Err(Error::Invalid(format!("the {what} must be 1 to {most}, got {v}")));
        }
    }
    if input.nodes.len() > MAX_HISTORY_NODES {
        return Err(Error::Limit(format!("{} nodes' histories; at most {MAX_HISTORY_NODES} are kept", input.nodes.len())));
    }
    Ok(())
}

/// 1/M = n/K_f + (α − n)(1 − α)/K, the storage at constant strain of a solid of bulk modulus K
/// whose grains have K/(1 − α) (Coussy 2004).
fn storage(input: &ConsolidationInput, bulk: f64) -> f64 {
    let n = input.porosity.unwrap_or(0.0);
    input.fluid_bulk_modulus.map_or(0.0, |k| n / k) + if input.biot < 1.0 { (input.biot - n) * (1.0 - input.biot) / bulk } else { 0.0 }
}

impl Fluid {
    fn new(mesh: &Mesh, red: &Reduction, input: &ConsolidationInput, drained: &BTreeSet<usize>) -> Result<Fluid> {
        let computed = parallel::map_grained(mesh.elements.len(), GRAIN, |i| -> Result<Computed> {
            let e = mesh.elements.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
            let porous = match e.kernel()? {
                Kernel::Solid(s) => solid(&s),
                Kernel::Plane(p) => plane(&p),
                Kernel::Twist(_) => Err(fieldcraft_fem::Error::NotSupported("pore pressure in axisymmetric elements with twist".into())),
            }
            .map_err(|err| Error::element(e.label, err))?;
            // The mean of the stress that a unit volume strain gives.
            let bulk = e.d.iter().take(3).flat_map(|row| row.iter().take(3)).sum::<f64>() / 9.0;
            Ok(Computed { porous, storage: storage(input, bulk) })
        })
        .into_iter()
        .collect::<Result<Vec<_>>>()?;
        fieldcraft_model::progress::check()?;

        // The corners that hold a pressure, in the mesh's order; a drained one is known, zero.
        let (mut corners, mut between) = (BTreeSet::new(), BTreeMap::new());
        for (e, c) in mesh.elements.iter().zip(&computed) {
            corners.extend(e.nodes.iter().take(c.porous.corners).copied());
            for edge in e.kind.edges() {
                let mut at = edge.iter().filter_map(|k| e.nodes.get(*k).copied());
                if let (Some(a), Some(b), Some(middle)) = (at.next(), at.next(), at.next()) {
                    between.insert(middle, [a, b]);
                }
            }
        }
        let nodes: Vec<usize> = corners.iter().filter(|n| !drained.contains(n)).copied().collect();
        if nodes.len() == corners.len() {
            return Err(Error::Invalid("the drained sets have no corner node of a porous element: the fluid has no way out".into()));
        }
        if nodes.is_empty() {
            return Err(Error::Invalid("every corner node is drained: there is no pore pressure to solve for (refine the mesh)".into()));
        }
        let of_node: BTreeMap<usize, usize> = nodes.iter().enumerate().map(|(i, n)| (*n, i)).collect();

        let count = nodes.len();
        let mut coupling: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); count];
        let mut rows: Vec<BTreeMap<usize, (f64, f64)>> = vec![BTreeMap::new(); count];
        let (mut prescribed, mut volume) = (vec![0.0; count], vec![0.0; count]);
        let mobility = input.conductivity / input.fluid_weight;
        for (e, c) in mesh.elements.iter().zip(&computed) {
            fieldcraft_model::progress::check()?;
            let p = &c.porous;
            let unknown: Vec<Option<usize>> = e.nodes.iter().take(p.corners).map(|n| of_node.get(n).copied()).collect();
            let dofs = mesh
                .layout
                .element_dofs(&e.nodes, mesh.translation_kinds())
                .ok_or_else(|| Error::Internal(format!("element {} degrees of freedom", e.label)))?;
            if dofs.len() != e.nodes.len() * p.components {
                return Err(Error::Internal(format!("element {} has {} translations", e.label, dofs.len())));
            }
            for (dof, row) in dofs.iter().zip(p.coupling.chunks_exact(p.corners)) {
                let motion = red.prescribed_motion(*dof);
                let free: Vec<(usize, f64)> = red.free_row(*dof).collect();
                for (j, q) in unknown.iter().zip(row) {
                    let Some(j) = *j else { continue };
                    let q = input.biot * q;
                    if let Some(x) = prescribed.get_mut(j) {
                        *x += q * motion;
                    }
                    if let Some(column) = coupling.get_mut(j) {
                        for (eq, t) in &free {
                            *column.entry(*eq).or_insert(0.0) += t * q;
                        }
                    }
                }
            }
            for (a, i) in unknown.iter().enumerate() {
                let Some(i) = *i else { continue };
                if let Some(v) = volume.get_mut(i) {
                    *v += (0..p.corners).map(|b| p.storage.get(a, b)).sum::<f64>();
                }
                let Some(row) = rows.get_mut(i) else { continue };
                for (b, j) in unknown.iter().enumerate() {
                    if let Some(j) = j {
                        let x = row.entry(*j).or_insert((0.0, 0.0));
                        x.0 += mobility * p.flow.get(a, b);
                        x.1 += c.storage * p.storage.get(a, b);
                    }
                }
            }
        }
        Ok(Fluid {
            of_node,
            nodes,
            coupling: coupling.into_iter().map(|c| c.into_iter().collect()).collect(),
            rows: rows.into_iter().map(|r| r.into_iter().map(|(j, (h, s))| (j, h, s)).collect()).collect(),
            prescribed,
            volume,
            between,
        })
    }

    /// −H p.
    fn outflow(&self, p: &[f64]) -> Vec<f64> {
        self.rows.iter().map(|row| -row.iter().map(|(j, h, _)| h * p.get(*j).copied().unwrap_or(0.0)).sum::<f64>()).collect()
    }

    /// The pore pressure at a mesh node: a corner's own, zero where drained, halfway between its
    /// edge's corners at a mid-side node.
    fn at(&self, node: usize, p: &[f64]) -> f64 {
        let corner = |n: usize| self.of_node.get(&n).and_then(|j| p.get(*j)).copied().unwrap_or(0.0);
        match self.between.get(&node) {
            Some([a, b]) => 0.5 * (corner(*a) + corner(*b)),
            None => corner(node),
        }
    }
}

/// The matrix of both unknowns: where each stands in it, and the factor `scale` of the pressures
/// that brings their entries to the size of the stiffness.
struct System<'a> {
    k: &'a Csr,
    fluid: &'a Fluid,
    /// The place of each displacement equation, and of each pressure.
    equations: Vec<usize>,
    pressures: Vec<usize>,
    /// What stands at each place: an equation, or a pressure.
    order: Vec<(bool, usize)>,
    scale: f64,
}

impl<'a> System<'a> {
    /// Each pressure goes after the last equation of its column of Q within its own node's
    /// neighbourhood, so the fill-reducing order of the displacements serves both.
    fn new(k: &'a Csr, fluid: &'a Fluid, mesh: &Mesh, red: &Reduction) -> Result<System<'a>> {
        let mut keys: Vec<(usize, bool, usize)> = (0..k.n).map(|e| (e, false, e)).collect();
        for (j, (node, column)) in fluid.nodes.iter().zip(&fluid.coupling).enumerate() {
            let own = mesh.layout.element_dofs(&[*node], mesh.translation_kinds()).unwrap_or_default();
            let last = own.iter().flat_map(|d| red.free_row(*d)).map(|(e, _)| e).max();
            // A node whose motion is held stands with its neighbours.
            keys.push((last.or_else(|| column.last().map(|(e, _)| *e)).unwrap_or(0), true, j));
        }
        keys.sort_unstable();
        let (mut equations, mut pressures) = (vec![0; k.n], vec![0; fluid.nodes.len()]);
        for (place, (_, pressure, i)) in keys.iter().enumerate() {
            let list = if *pressure { &mut pressures } else { &mut equations };
            if let Some(x) = list.get_mut(*i) {
                *x = place;
            }
        }
        let stiffest = k.diagonal().into_iter().fold(0.0, f64::max);
        let coupled = fluid.coupling.iter().flatten().fold(0.0, |m: f64, (_, q)| m.max(q.abs()));
        let scale = stiffest / coupled;
        if !(scale.is_finite() && scale > 0.0) {
            return Err(Error::Invalid("the solid cannot change volume: every displacement around the pore pressures is held".into()));
        }
        Ok(System { k, fluid, equations, pressures, order: keys.into_iter().map(|(_, p, i)| (p, i)).collect(), scale })
    }

    /// The matrix with `dt` the increment's γ Δt.
    fn matrix(&self, dt: f64) -> Csr {
        // Q by rows, from its columns.
        let mut by_row: Vec<Vec<(usize, f64)>> = vec![Vec::new(); self.k.n];
        for (column, place) in self.fluid.coupling.iter().zip(&self.pressures) {
            for (e, q) in column {
                if let Some(row) = by_row.get_mut(*e) {
                    row.push((*place, -q * self.scale));
                }
            }
        }
        let place = |list: &[usize], i: usize| list.get(i).copied().unwrap_or(0);
        let mut out = Csr { n: self.order.len(), ptr: vec![0], idx: Vec::new(), val: Vec::new() };
        let mut row: Vec<(usize, f64)> = Vec::new();
        for (pressure, i) in &self.order {
            row.clear();
            if *pressure {
                row.extend(self.fluid.coupling.get(*i).into_iter().flatten().map(|(e, q)| (place(&self.equations, *e), -q * self.scale)));
                let square = self.scale * self.scale;
                row.extend(self.fluid.rows.get(*i).into_iter().flatten().map(|(j, h, s)| (place(&self.pressures, *j), -(s + dt * h) * square)));
            } else {
                let (cols, vals) = self.k.row(*i);
                row.extend(cols.iter().zip(vals).map(|(c, v)| (place(&self.equations, *c), *v)));
                row.extend(by_row.get(*i).into_iter().flatten().copied());
            }
            row.sort_unstable_by_key(|(c, _)| *c);
            for (c, v) in &row {
                out.idx.push(*c);
                out.val.push(*v);
            }
            out.ptr.push(out.idx.len());
        }
        out
    }

    /// The right side for the loads `f` over the equations and the fluid content `zeta`.
    fn right_side(&self, f: &[f64], zeta: &[f64]) -> Vec<f64> {
        self.order
            .iter()
            .map(|(pressure, i)| {
                let v = |list: &[f64]| list.get(*i).copied().unwrap_or(0.0);
                if *pressure { (v(&self.fluid.prescribed) - v(zeta)) * self.scale } else { v(f) }
            })
            .collect()
    }

    /// The displacement equations' values and the pressures of a solution.
    fn part(&self, x: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let take = |places: &[usize], scale: f64| places.iter().map(|p| x.get(*p).copied().unwrap_or(0.0) * scale).collect();
        (take(&self.equations, 1.0), take(&self.pressures, self.scale))
    }

    fn error(&self, e: FactorError, mesh: &Mesh, red: &Reduction, limits: &Limits) -> Error {
        match e {
            FactorError::TooLarge { entries, .. } => Error::factor_limit(entries, limits.max_factor_entries),
            FactorError::OutOfMemory { entries } => Error::Limit(format!("not enough memory for the factorization ({entries} entries)")),
            FactorError::Cancelled => Error::Model(fieldcraft_model::Error::Cancelled),
            FactorError::Internal(what) => Error::Internal(what),
            FactorError::NotPositiveDefinite { column } | FactorError::Singular { column } => {
                let at = match self.order.get(column) {
                    Some((true, j)) => {
                        let label = self.fluid.nodes.get(*j).and_then(|n| mesh.labels.get(*n)).copied().unwrap_or(0);
                        format!("the pore pressure of node {label}")
                    }
                    Some((false, e)) => red.eq_dof.get(*e).map_or_else(|| "an unknown degree of freedom".into(), |d| mesh.describe_dof(*d)),
                    None => "an unknown degree of freedom".into(),
                };
                Error::Singular(format!(
                    "the consolidation matrix is singular at {at}: the model can move without straining (missing or insufficient boundary conditions, or a part not connected to the rest)"
                ))
            }
        }
    }
}

/// The mesh nodes of the drained sets' faces, edges and nodes.
fn drained_nodes(model: &Model, mesh: &Mesh, sets: &[String]) -> Result<BTreeSet<usize>> {
    if sets.is_empty() {
        return Err(Error::Invalid("name the drained sets, where the fluid leaves: without one nothing consolidates".into()));
    }
    let mut out = BTreeSet::new();
    for name in sets {
        let set = model.resolve_set(name)?;
        let faces = set.faces.iter().filter_map(|f| model.face_nodes(*f)).flatten();
        let edges = set.edges.iter().filter_map(|e| model.edge_nodes(*e)).flatten();
        let mut any = false;
        for n in faces.chain(edges).chain(set.nodes.iter().copied()).filter_map(|n| mesh.node(n)) {
            any = true;
            out.insert(n);
        }
        if !any {
            return Err(Error::Invalid(format!("drained set `{name}` has no face, edge or node on the mesh")));
        }
    }
    Ok(out)
}

/// The consolidation under a static step's loads and boundary conditions (the module docs).
pub fn solve_consolidation(model: &Model, step: Option<&str>, input: &ConsolidationInput, limits: &Limits) -> Result<ConsolidationResult> {
    fieldcraft_model::progress::check()?;
    check(input)?;
    let resolved = model.resolve()?;
    let step = model.select_step(step, |p| matches!(p, Procedure::Static {}), "static")?;
    crate::system::refuse_contact(model, "consolidation")?;
    for name in &step.loads {
        if model.load(name).is_some_and(Load::is_temperature) {
            return Err(Error::NotSupported(format!("temperature load `{name}` in a consolidation analysis")));
        }
        if model.amplitude_of_load(name).is_some() {
            return Err(Error::NotSupported(format!("load `{name}` follows an amplitude: a consolidation analysis takes constant loads")));
        }
    }
    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    if mesh.elements.is_empty() {
        return Err(Error::Invalid("the model has no solid or 2D elements to hold the fluid".into()));
    }
    let mut warnings: Vec<String> = resolved.warnings.iter().map(ToString::to_string).chain(mesh.warnings.iter().cloned()).collect();
    warnings.extend(inelastic_warnings(model));
    if !model.ties().is_empty() {
        warnings.push("no fluid passes through the model's ties: they join displacements, not pore pressures".into());
    }
    let kept = input
        .nodes
        .iter()
        .map(|l| mesh.node(*l).map(|n| (*l, n)).ok_or_else(|| Error::Invalid(format!("node {l} belongs to no element of the analysis"))))
        .collect::<Result<Vec<_>>>()?;
    let drained = drained_nodes(model, &mesh, &input.drained)?;
    let initial = InitialState::new(model, &mesh, step, &mut warnings)?;

    let graph = pattern(&mesh);
    let setup = Setup { model, resolved: &resolved, mesh: &mesh, step, sector: None };
    let red = reduction(&setup, true, &graph, budget(limits, &mesh, &graph, 1), &mut warnings)?;
    if red.neq() == 0 {
        return Err(Error::Invalid("every degree of freedom is prescribed; there is nothing to solve".into()));
    }
    let k = assemble(&mesh, &graph, None)?.k;
    let mut f = loads(model, &resolved, &mesh, step, &red.active)?;
    initial.add_stress_loads(&mut f, &mesh)?;
    let f = red.rhs(&f, &k);
    let [kff] = red.reduce([&k])?;
    drop(k);
    let fluid = Fluid::new(&mesh, &red, input, &drained)?;
    let volume: f64 = {
        // The whole body's, drained corners included: Σ ∫ L dV over every corner is the volume.
        let parts = parallel::map_grained(mesh.elements.len(), GRAIN, |i| -> Result<f64> {
            let e = mesh.elements.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
            match e.kernel()? {
                Kernel::Solid(s) => s.volume(),
                Kernel::Plane(p) => p.volume(),
                Kernel::Twist(t) => t.plane().volume(),
            }
            .map_err(|err| Error::element(e.label, err))
        });
        parts.into_iter().sum::<Result<f64>>()?
    };
    let system = System::new(&kff, &fluid, &mesh, &red)?;

    let gamma = 1.0 - std::f64::consts::FRAC_1_SQRT_2;
    let doublings = i32::try_from(input.stages).unwrap_or(i32::MAX);
    let first = input.duration / (input.increments as f64 * (2.0f64.powi(doublings) - 1.0));
    if !(first > 0.0 && first.is_finite()) {
        return Err(Error::Invalid(format!(
            "the duration {} gives a first time increment that is not a positive number: use a longer duration, or fewer stages and increments",
            input.duration
        )));
    }
    let total = input.stages * input.increments;
    fieldcraft_model::progress::stage("Increment", Some(total as f64), "");
    let mut zeta = vec![0.0; fluid.nodes.len()];
    let (mut times, mut mean_pressure, mut peak_pressure) = (Vec::with_capacity(total), Vec::with_capacity(total), Vec::with_capacity(total));
    let mut histories: Vec<ConsolidationHistory> = kept
        .iter()
        .map(|(node, _)| ConsolidationHistory { node: *node, displacement: Vec::with_capacity(total), pressure: Vec::with_capacity(total) })
        .collect();
    let mut motion = Vec::new();
    let (mut factor_entries, mut time, mut dt) = (0, 0.0, first);
    for _ in 0..input.stages {
        let matrix = system.matrix(gamma * dt);
        let factor = factor_symmetric(&matrix, limits, Kind::Indefinite).map_err(|e| system.error(e, &mesh, &red, limits))?;
        factor_entries = factor.entries();
        let solve = |zeta: &[f64]| -> Result<(Vec<f64>, Vec<f64>)> {
            let mut x = system.right_side(&f, zeta);
            factor.solve_refined(&matrix, &mut x, REFINEMENT_STEPS)?;
            if x.iter().any(|v| !v.is_finite()) {
                return Err(Error::Singular("the solution is not finite; the model is ill-conditioned".into()));
            }
            Ok(system.part(&x))
        };
        for _ in 0..input.increments {
            fieldcraft_model::progress::check()?;
            let (_, p) = solve(&zeta)?;
            for (z, rate) in zeta.iter_mut().zip(fluid.outflow(&p)) {
                *z += dt * (1.0 - gamma) * rate;
            }
            let (q, p) = solve(&zeta)?;
            for (z, rate) in zeta.iter_mut().zip(fluid.outflow(&p)) {
                *z += dt * gamma * rate;
            }
            time += dt;
            times.push(time);
            mean_pressure.push(fluid.volume.iter().zip(&p).map(|(v, x)| v * x).sum::<f64>() / volume);
            let (mut at, mut largest) = (0, 0.0f64);
            for (j, x) in p.iter().enumerate() {
                if x.abs() > largest.abs() {
                    (at, largest) = (j, *x);
                }
            }
            let label = fluid.nodes.get(at).and_then(|n| mesh.labels.get(*n)).copied().unwrap_or(0);
            peak_pressure.push((label, largest));
            for (h, (_, node)) in histories.iter_mut().zip(&kept) {
                let mut u = [0.0; 3];
                for (c, x) in u.iter_mut().enumerate() {
                    if let Some(dof) = fieldcraft_fem::DofKind::translation(c).and_then(|k| mesh.layout.dof(*node, k)) {
                        *x = red.free_dot(dof, &q) + red.prescribed_motion(dof);
                    }
                }
                h.displacement.push(u);
                h.pressure.push(fluid.at(*node, &p));
            }
            motion = q;
            fieldcraft_model::progress::count(times.len() as f64);
        }
        dt *= 2.0;
    }
    let (displacement, ..) = split(&red.expand(&motion, true), &mesh);
    Ok(ConsolidationResult {
        step: step.name.clone(),
        times,
        mean_pressure,
        peak_pressure,
        nodes: mesh.labels.clone(),
        displacement,
        histories,
        stats: Stats { dofs: mesh.dofs() + fluid.nodes.len(), equations: system.order.len(), factor_entries, lanczos_vectors: 0 },
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn input() -> ConsolidationInput {
        ConsolidationInput {
            conductivity: 1e-8,
            fluid_weight: 1e4,
            fluid_bulk_modulus: None,
            porosity: None,
            biot: 1.0,
            drained: vec!["top".into()],
            duration: 10.0,
            stages: 8,
            increments: 10,
            nodes: Vec::new(),
        }
    }

    /// Water in the pores of rigid grains stores n/K_f; grains that compress add their own part,
    /// which vanishes where no pressure can strain them alone, at α = 1.
    #[test]
    fn storage_of_fluid_and_grains() {
        assert_eq!(storage(&input(), 1e7), 0.0);
        let water = ConsolidationInput { fluid_bulk_modulus: Some(2e9), porosity: Some(0.4), ..input() };
        assert!((storage(&water, 1e7) - 2e-10).abs() < 1e-22);
        let rock = ConsolidationInput { biot: 0.8, porosity: Some(0.2), ..input() };
        // Grains of K/(1 − α) = 50 GPa, of which (α − n) feels the pressure: 0.6/50e9.
        assert!((storage(&rock, 10e9) - 1.2e-11).abs() < 1e-24);
    }

    #[test]
    fn bad_input_is_refused() {
        check(&input()).unwrap();
        for bad in [
            ConsolidationInput { conductivity: 0.0, ..input() },
            ConsolidationInput { conductivity: f64::NAN, ..input() },
            ConsolidationInput { fluid_weight: -1.0, ..input() },
            ConsolidationInput { fluid_weight: 1e-320, ..input() },
            ConsolidationInput { fluid_bulk_modulus: Some(2e9), ..input() },
            ConsolidationInput { fluid_bulk_modulus: Some(0.0), porosity: Some(0.3), ..input() },
            ConsolidationInput { biot: 0.8, ..input() },
            ConsolidationInput { biot: 0.0, ..input() },
            ConsolidationInput { biot: 0.2, porosity: Some(0.3), ..input() },
            ConsolidationInput { porosity: Some(1.0), ..input() },
            ConsolidationInput { duration: f64::INFINITY, ..input() },
            ConsolidationInput { stages: 0, ..input() },
            ConsolidationInput { stages: MAX_STAGES + 1, ..input() },
            ConsolidationInput { increments: 0, ..input() },
            ConsolidationInput { increments: MAX_INCREMENTS + 1, ..input() },
        ] {
            assert!(check(&bad).is_err(), "{bad:?}");
        }
    }
}
