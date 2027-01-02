//! Linear electrostatics: the field between conductors in dielectrics, their charges and capacitances.
//!
//! In a medium without free charge ∇·(ε∇φ) = 0, and each conductor is at one potential
//! ([`fieldcraft_fem::electrostatic`]). With φ_i the potential when conductor i is at 1 V and the others
//! at 0, φ = Σ V_i φ_i, and the conductors' charges are Q_i = Σ C_ij V_j with
//!
//! C_ij = ∫ ε ∇φ_i·∇φ_j dV,
//!
//! Maxwell's capacitance matrix (J. D. Jackson, *Classical Electrodynamics*, 3rd ed., Wiley 1999, §1.11):
//! its diagonal positive, the rest not, and symmetric. The matrix of the free nodes is factored once and
//! solved once for each conductor. A conductor given by its charge floats: its potential is what makes
//! Q_i that charge, from the capacitances alone.
//!
//! The capacitances come from the energy, not from the field at the conductor's surface, so their error is
//! the square of the field's, and a diagonal one is never below the exact value (Jackson, §1.12) on a
//! mesh that fills the domain with elements integrated exactly.
//!
//! **The mesh's boundary.** Where no conductor is, no field line crosses it: a symmetry plane, or a
//! boundary far from the conductors, where the field is small. There is no open boundary.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::dense::{Cholesky, Matrix};
use fieldcraft_fem::electrostatic::Electrostatic;
use fieldcraft_fem::element::{Extrapolation, extrapolation};
use fieldcraft_fem::{DofLayout, DofSet};
use fieldcraft_model::{ElementKind, Extent, Model, VACUUM_PERMITTIVITY};
use fieldcraft_parallel as parallel;

use crate::analysis::{GRAIN, ROUND, Stats};
use crate::cavity::factor_error;
use crate::cholesky::{Factor, FactorError, UpperColumns};
use crate::constraints::{Budget, Reduction};
use crate::sparse::{Csr, ElementMatrix, NodeGraph, Scatter};
use crate::{Error, Limits, Result};

/// Most conductors, each of which costs a solve, and most dielectrics.
pub const MAX_CONDUCTORS: usize = 100;
pub const MAX_DIELECTRICS: usize = 1000;

/// A node carries one unknown, the potential; the layout only counts it.
const POTENTIAL: DofSet = DofSet::TEMPERATURE;

/// What is known of a conductor.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Held {
    /// Its potential, V.
    Potential(f64),
    /// Its total charge, C: it floats.
    Charge(f64),
}

#[derive(Debug, Clone, PartialEq)]
pub struct Conductor {
    /// A set of faces, edges, nodes or elements: every node of it is at one potential.
    pub set: String,
    pub held: Held,
}

/// Elements of a material, by its relative permittivity.
#[derive(Debug, Clone, PartialEq)]
pub struct Dielectric {
    pub set: String,
    pub material: String,
}

#[derive(Debug, Clone, PartialEq)]
pub struct ElectrostaticInput {
    pub conductors: Vec<Conductor>,
    /// Every element in none is vacuum.
    pub dielectrics: Vec<Dielectric>,
    /// What the 2D elements are a section of; the solid elements when `None`.
    pub section: Option<Extent>,
    /// The set whose elements are solved; every one of the dimension when `None`.
    pub region: Option<String>,
}

/// What a conductor has.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConductorState {
    /// V.
    pub potential: f64,
    /// C.
    pub charge: f64,
}

/// The field in the elements of one dielectric.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct DielectricState {
    /// ½∫εE² dV, J.
    pub energy: f64,
    /// The largest field at an integration point, V/m, and its element.
    pub largest_field: f64,
    pub element: u32,
}

#[derive(Debug, Clone, PartialEq)]
pub struct ElectrostaticResult {
    pub nodes: Vec<u32>,
    /// V.
    pub potential: Vec<f64>,
    /// The mean of the elements' fields at a node, V/m.
    pub field: Vec<[f64; 3]>,
    /// As the input's conductors.
    pub conductors: Vec<ConductorState>,
    /// Maxwell's capacitance matrix, F, by rows.
    pub capacitance: Vec<Vec<f64>>,
    /// J.
    pub energy: f64,
    /// As the input's dielectrics; `None` for one without an element of the region.
    pub dielectrics: Vec<Option<DielectricState>>,
    /// Of the elements in no dielectric, if there are any.
    pub vacuum: Option<DielectricState>,
    pub stats: Stats,
}

pub(crate) struct Cell {
    pub(crate) label: u32,
    pub(crate) kind: ElementKind,
    pub(crate) nodes: Vec<usize>,
    pub(crate) xyz: Vec<[f64; 3]>,
    permittivity: f64,
    /// The dielectric's index.
    pub(crate) medium: Option<usize>,
}

impl Cell {
    pub(crate) fn kernel(&self, extent: Option<Extent>) -> Result<Electrostatic<'_>> {
        Electrostatic::new(self.kind, &self.xyz, extent).map_err(|e| Error::element(self.label, e))
    }

    pub(crate) fn of(&self, values: &[f64]) -> Vec<f64> {
        self.nodes.iter().map(|n| values.get(*n).copied().unwrap_or(0.0)).collect()
    }
}

pub(crate) struct Mesh {
    pub(crate) cells: Vec<Cell>,
    pub(crate) labels: Vec<u32>,
    xyz: Vec<[f64; 3]>,
}

fn check(input: &ElectrostaticInput) -> Result<()> {
    if input.conductors.len() > MAX_CONDUCTORS || input.dielectrics.len() > MAX_DIELECTRICS {
        return Err(Error::Limit(format!("an electrostatic solve takes at most {MAX_CONDUCTORS} conductors and {MAX_DIELECTRICS} dielectrics")));
    }
    if !input.conductors.iter().any(|c| matches!(c.held, Held::Potential(_))) {
        return Err(Error::Invalid("a potential is only known against another: give at least one conductor's, 0 for the ground".into()));
    }
    for c in &input.conductors {
        let (Held::Potential(v) | Held::Charge(v)) = c.held;
        if !v.is_finite() {
            return Err(Error::Invalid(format!("the potential or the charge of the conductor `{}` must be finite", c.set)));
        }
    }
    if let Some(Extent::Thickness(t)) = input.section
        && !(t.is_finite() && t > 0.0)
    {
        return Err(Error::Invalid(format!("the section's thickness must be positive, got {t} m")));
    }
    Ok(())
}

fn mesh(model: &Model, input: &ElectrostaticInput, limits: &Limits) -> Result<Mesh> {
    let dimension = if input.section.is_some() { 2 } else { 3 };
    let what = if dimension == 2 { "2D" } else { "solid" };
    let fits = |l: &u32| model.element(*l).is_some_and(|e| e.kind.dimension() == dimension);
    let region: BTreeSet<u32> = match &input.region {
        Some(name) => {
            let set: BTreeSet<u32> = model.resolve_set(name)?.elements.into_iter().collect();
            if let Some(l) = set.iter().find(|l| !fits(l)) {
                return Err(Error::Invalid(format!("element {l} of `{name}` is not a {what} element")));
            }
            set
        }
        None => model.elements().keys().copied().filter(fits).collect(),
    };
    if region.is_empty() {
        return Err(Error::Invalid(format!("there are no {what} elements to solve the field in: mesh the space between the conductors")));
    }
    let mut media: BTreeMap<u32, (usize, f64)> = BTreeMap::new();
    for (i, d) in input.dielectrics.iter().enumerate() {
        let material = model.material(&d.material).ok_or_else(|| Error::Invalid(format!("there is no material `{}`", d.material)))?;
        let em = material
            .electromagnetic
            .ok_or_else(|| Error::Invalid(format!("material `{}` has no electromagnetic properties (its relative permittivity)", d.material)))?;
        let elements = model.resolve_set(&d.set)?.elements;
        if elements.is_empty() {
            return Err(Error::Invalid(format!("the dielectric `{}` is not a set of elements", d.set)));
        }
        for l in elements {
            if media.insert(l, (i, em.permittivity)).is_some_and(|(j, _)| j != i) {
                return Err(Error::Invalid(format!("element {l} is in two dielectrics, `{}` and another", d.set)));
            }
        }
    }
    let found: Vec<_> = region.iter().filter_map(|l| model.element(*l).map(|e| (*l, e))).collect();
    let labels: Vec<u32> = found.iter().flat_map(|(_, e)| e.nodes.iter().copied()).collect::<BTreeSet<u32>>().into_iter().collect();
    if labels.len() > limits.max_dofs {
        return Err(Error::Limit(format!("the mesh has {} potentials; the limit is {}", labels.len(), limits.max_dofs)));
    }
    let xyz: Vec<[f64; 3]> =
        labels.iter().map(|n| model.node(*n).map(|n| n.xyz).ok_or_else(|| Error::Invalid(format!("node {n} is missing")))).collect::<Result<_>>()?;
    if dimension == 2 {
        let size = |c: usize| {
            let [a, b] = xyz.iter().filter_map(|x| x.get(c)).fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], x| [a.min(*x), b.max(*x)]);
            b - a
        };
        let width = size(0).max(size(1));
        if size(2) > FLAT * width {
            return Err(Error::Invalid("the section is not in the XY plane".into()));
        }
        if input.section == Some(Extent::Revolved) && xyz.iter().any(|x| x[0] < -FLAT * width) {
            return Err(Error::Invalid("an axisymmetric section revolves about the Y axis: it cannot cross to x < 0".into()));
        }
    }
    let cells = found
        .into_iter()
        .map(|(label, e)| {
            let nodes: Vec<usize> = e.nodes.iter().filter_map(|n| labels.binary_search(n).ok()).collect();
            let xyz = nodes.iter().filter_map(|i| xyz.get(*i).copied()).collect();
            let medium = media.get(&label).copied();
            let permittivity = VACUUM_PERMITTIVITY * medium.map_or(1.0, |m| m.1);
            Cell { label, kind: e.kind, nodes, xyz, permittivity, medium: medium.map(|m| m.0) }
        })
        .collect();
    Ok(Mesh { cells, labels, xyz })
}

/// How far a section may be off its plane, as a share of its size: the rounding of a mesh's coordinates.
const FLAT: f64 = 1e-9; // unit-factors: a relative tolerance, not a conversion

/// Union-find root of `x`, halving the path as it goes.
fn root(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}

/// The conductor held by its charge that no conductor held at a potential reaches through the
/// mesh, if any: joined through the elements and through each conductor's own nodes, the nodes of
/// a component with no potential held have no reference, and their potential is round-off.
fn unreferenced_floating(mesh: &Mesh, on: &[Option<usize>], input: &ElectrostaticInput) -> Option<usize> {
    let n = mesh.labels.len();
    let mut parent: Vec<usize> = (0..n).collect();
    let join = |parent: &mut Vec<usize>, a: usize, b: usize| {
        let (ra, rb) = (root(parent, a), root(parent, b));
        if ra != rb {
            parent[ra] = rb;
        }
    };
    for cell in &mesh.cells {
        if let Some(&first) = cell.nodes.first().filter(|f| **f < n) {
            for &m in cell.nodes.iter().filter(|m| **m < n) {
                join(&mut parent, first, m);
            }
        }
    }
    // The first node of each conductor, and every node of it joined to that one.
    let mut first: Vec<Option<usize>> = vec![None; input.conductors.len()];
    for (k, o) in on.iter().enumerate() {
        if let Some(j) = *o
            && let Some(slot) = first.get_mut(j)
        {
            match *slot {
                Some(f) => join(&mut parent, f, k),
                None => *slot = Some(k),
            }
        }
    }
    let mut anchored = vec![false; n];
    for (c, f) in input.conductors.iter().zip(&first) {
        if let (Held::Potential(_), Some(f)) = (c.held, f) {
            let r = root(&mut parent, *f);
            anchored[r] = true;
        }
    }
    input.conductors.iter().zip(&first).enumerate().find_map(|(j, (c, f))| match (c.held, f) {
        (Held::Charge(_), Some(f)) if !anchored[root(&mut parent, *f)] => Some(j),
        _ => None,
    })
}

/// The conductor each node is on.
fn owners(model: &Model, input: &ElectrostaticInput, labels: &[u32]) -> Result<Vec<Option<usize>>> {
    let mut on: Vec<Option<usize>> = vec![None; labels.len()];
    for (i, c) in input.conductors.iter().enumerate() {
        let mut any = false;
        for n in model.resolve_set(&c.set)?.nodes.iter().filter_map(|n| labels.binary_search(n).ok()) {
            any = true;
            let Some(o) = on.get_mut(n) else { continue };
            if let Some(j) = o.replace(i).filter(|j| *j != i) {
                let other = input.conductors.get(j).map_or("", |c| c.set.as_str());
                let node = labels.get(n).copied().unwrap_or(0);
                return Err(Error::Invalid(format!("the conductors `{other}` and `{}` touch at node {node}: they are one conductor", c.set)));
            }
        }
        if !any {
            return Err(Error::Invalid(format!("the conductor `{}` has no node of the mesh that is solved", c.set)));
        }
    }
    Ok(on)
}

fn assemble(mesh: &Mesh, extent: Option<Extent>, layout: &DofLayout, graph: &NodeGraph) -> Result<Csr> {
    let mut matrix = graph.zero_matrix(layout);
    let mut scatter = Scatter::new(layout.slots());
    for round in parallel::blocks(mesh.cells.len(), ROUND) {
        fieldcraft_model::progress::check()?;
        let batch = mesh.cells.get(round).unwrap_or_default();
        let parts = parallel::map_grained(batch.len(), GRAIN, |i| -> Result<_> {
            let cell = batch.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
            Ok(cell.kernel(extent)?.matrix(cell.permittivity).map_err(|e| Error::element(cell.label, e))?.data)
        })
        .into_iter()
        .collect::<Result<Vec<_>>>()?;
        let blocks: Vec<ElementMatrix<'_>> =
            batch.iter().zip(&parts).map(|(c, data)| ElementMatrix::Block { nodes: &c.nodes, kinds: POTENTIAL, data }).collect();
        scatter.add(&mut matrix, layout, &blocks)?;
    }
    Ok(matrix)
}

/// The conductors' potentials and charges from what is known of each and the charges `drawn` on them, all
/// at 0 V, by what is between them.
fn conductors(input: &ElectrostaticInput, capacitance: &[Vec<f64>], drawn: &[f64]) -> Result<Vec<ConductorState>> {
    let drawn = |i: usize| drawn.get(i).copied().unwrap_or(0.0);
    let c = |i: usize, j: usize| capacitance.get(i).and_then(|r| r.get(j)).copied().unwrap_or(0.0);
    let mut potential: Vec<f64> = input.conductors.iter().map(|c| if let Held::Potential(v) = c.held { v } else { 0.0 }).collect();
    let floating: Vec<(usize, f64)> =
        input.conductors.iter().enumerate().filter_map(|(i, c)| if let Held::Charge(q) = c.held { Some((i, q)) } else { None }).collect();
    if !floating.is_empty() {
        let mut a = Matrix::zeros(floating.len());
        for (i, (p, _)) in floating.iter().enumerate() {
            for (j, (q, _)) in floating.iter().enumerate() {
                a.add(i, j, c(*p, *q));
            }
        }
        let mut b: Vec<f64> =
            floating.iter().map(|(i, q)| q - drawn(*i) - potential.iter().enumerate().map(|(j, v)| c(*i, j) * v).sum::<f64>()).collect();
        let factor = Cholesky::new(&a).map_err(|_| {
            Error::Singular("a conductor given by its charge has no field to one whose potential is known, so its own is undetermined".into())
        })?;
        factor.solve(&mut b);
        for ((i, _), v) in floating.iter().zip(&b) {
            if let Some(p) = potential.get_mut(*i) {
                *p = *v;
            }
        }
    }
    Ok(input
        .conductors
        .iter()
        .enumerate()
        .map(|(i, own)| {
            let charge = match own.held {
                Held::Charge(q) => q,
                Held::Potential(_) => drawn(i) + potential.iter().enumerate().map(|(j, v)| c(i, j) * v).sum::<f64>(),
            };
            ConductorState { potential: potential.get(i).copied().unwrap_or(0.0), charge }
        })
        .collect())
}

/// The mean field at the nodes, and what each medium has: the dielectrics, then the vacuum.
fn fields(mesh: &Mesh, input: &ElectrostaticInput, potential: &[f64]) -> Result<(Vec<[f64; 3]>, Vec<Option<DielectricState>>)> {
    let mut sum = vec![[0.0; 3]; mesh.labels.len()];
    let mut count = vec![0u32; mesh.labels.len()];
    let vacuum = input.dielectrics.len();
    let mut media: Vec<Option<DielectricState>> = vec![None; vacuum + 1];
    let mut rules: Vec<(ElementKind, Extrapolation)> = Vec::new();
    for cell in &mesh.cells {
        let kernel = cell.kernel(input.section)?;
        let points = kernel.field(&cell.of(potential)).map_err(|e| Error::element(cell.label, e))?;
        if let Some(m) = media.get_mut(cell.medium.unwrap_or(vacuum)) {
            let m = m.get_or_insert(DielectricState { element: cell.label, ..DielectricState::default() });
            for p in &points {
                let square: f64 = p.field.iter().map(|e| e * e).sum();
                m.energy += 0.5 * cell.permittivity * square * p.volume;
                if square.sqrt() > m.largest_field {
                    (m.largest_field, m.element) = (square.sqrt(), cell.label);
                }
            }
        }
        let index = match rules.iter().position(|(k, _)| *k == cell.kind) {
            Some(i) => i,
            None => {
                rules.push((cell.kind, extrapolation(kernel.ty, kernel.rule).map_err(|e| Error::element(cell.label, e))?));
                rules.len() - 1
            }
        };
        let padded: Vec<[f64; 6]> = points.iter().map(|p| [p.field[0], p.field[1], p.field[2], 0.0, 0.0, 0.0]).collect();
        let nodal = rules.get(index).map(|(_, x)| x.apply(&padded)).unwrap_or_default();
        for (n, v) in cell.nodes.iter().zip(&nodal) {
            if let (Some(s), Some(c)) = (sum.get_mut(*n), count.get_mut(*n)) {
                s.iter_mut().zip(v).for_each(|(s, v)| *s += v);
                *c += 1;
            }
        }
    }
    let field = sum.iter().zip(&count).map(|(s, c)| s.map(|v| v / f64::from((*c).max(1)))).collect();
    Ok((field, media))
}

/// The field between conductors (the module docs).
pub fn solve_electrostatic(model: &Model, input: &ElectrostaticInput, limits: &Limits) -> Result<ElectrostaticResult> {
    Ok(solve_on_mesh(model, input, limits)?.result)
}

/// A solved field with the mesh it is on.
pub(crate) struct Solved {
    pub(crate) mesh: Mesh,
    /// The conductor each node is on.
    pub(crate) on: Vec<Option<usize>>,
    pub(crate) result: ElectrostaticResult,
    matrix: Csr,
    equations: Reduction,
    /// None where every node is on a conductor.
    factor: Option<Factor>,
    /// The potential of each conductor at 1 V.
    units: Vec<Vec<f64>>,
}

impl Solved {
    /// The conductors and the potential with `charge` at the nodes, C.
    pub(crate) fn with_charge(&mut self, input: &ElectrostaticInput, charge: &[f64]) -> Result<(Vec<ConductorState>, Vec<f64>)> {
        self.equations.set_values(&vec![0.0; charge.len()])?;
        let mut q = self.equations.rhs(charge, &self.matrix);
        if let Some(factor) = &self.factor {
            factor.solve(&mut q)?;
        }
        let own = self.equations.expand(&q, true);
        // What a charge draws to a conductor at 0 V is its unit potential there (Green's reciprocity).
        let drawn: Vec<f64> = self.units.iter().map(|u| -u.iter().zip(charge).map(|(u, c)| u * c).sum::<f64>()).collect();
        let conductors = conductors(input, &self.result.capacitance, &drawn)?;
        let potential = superposed(own, &conductors, &self.units);
        Ok((conductors, potential))
    }

    /// Take those conductors and that potential as the result.
    pub(crate) fn settle(&mut self, input: &ElectrostaticInput, conductors: Vec<ConductorState>, potential: Vec<f64>, charge: &[f64]) -> Result<()> {
        let (field, mut dielectrics) = fields(&self.mesh, input, &potential)?;
        let held: f64 = conductors.iter().map(|c| c.potential * c.charge).sum();
        let r = &mut self.result;
        r.energy = 0.5 * (held + potential.iter().zip(charge).map(|(p, c)| p * c).sum::<f64>());
        r.vacuum = dielectrics.pop().flatten();
        (r.field, r.dielectrics, r.conductors, r.potential) = (field, dielectrics, conductors, potential);
        Ok(())
    }
}

/// `own` and each conductor's potential field.
fn superposed(mut own: Vec<f64>, conductors: &[ConductorState], units: &[Vec<f64>]) -> Vec<f64> {
    for (c, unit) in conductors.iter().zip(units) {
        own.iter_mut().zip(unit).for_each(|(p, u)| *p += c.potential * u);
    }
    own
}

pub(crate) fn solve_on_mesh(model: &Model, input: &ElectrostaticInput, limits: &Limits) -> Result<Solved> {
    fieldcraft_model::progress::check()?;
    check(input)?;
    let mesh = mesh(model, input, limits)?;
    let on = owners(model, input, &mesh.labels)?;
    if let Some(j) = unreferenced_floating(&mesh, &on, input) {
        return Err(Error::Singular(format!(
            "the conductor `{}` is given by its charge, and no conductor held at a potential reaches it through the mesh: its potential is undetermined",
            input.conductors.get(j).map_or("", |c| c.set.as_str())
        )));
    }
    let count = input.conductors.len();
    // The result holds per node the potential, the field (3 values) and one potential field per conductor.
    if mesh.labels.len().saturating_mul(count.saturating_add(4)) > limits.max_result_values {
        return Err(Error::Limit(format!(
            "{count} conductors in a mesh of {} nodes need more than {} values: refine less",
            mesh.labels.len(),
            limits.max_result_values
        )));
    }
    // Bounded while it is built, so an oversized mesh is refused before its node pairs fill memory.
    let rows: Vec<&[usize]> = mesh.cells.iter().map(|c| c.nodes.as_slice()).collect();
    let graph = NodeGraph::bounded(mesh.labels.len(), &rows, limits.max_store_entries())
        .map_err(|_| Error::Limit("the potential's matrix is too large: refine less or raise max_factor_entries".into()))?;
    let layout = DofLayout::uniform(mesh.labels.iter().copied(), POTENTIAL);
    if graph.entries(&layout) > limits.max_store_entries() {
        return Err(Error::Limit("the potential's matrix is too large: refine less or raise max_factor_entries".into()));
    }
    let matrix = assemble(&mesh, input.section, &layout, &graph)?;
    let fixed: Vec<Option<f64>> = on.iter().map(|o| o.map(|_| 0.0)).collect();
    let budget = Budget { max_bytes: limits.max_store_entries().saturating_mul(8), pattern_entries: graph.entries(&layout), matrices: 1 };
    let mut equations = Reduction::ordered(&layout, std::iter::empty(), &graph, &mesh.xyz, &[], |_| Ok(fixed), budget)?;
    // Every node may be on a conductor: one element between two plates.
    let factor = if equations.neq() == 0 {
        None
    } else {
        let [reduced] = equations.reduce([&matrix])?;
        Some(Factor::new(&UpperColumns::from_symmetric(&reduced), limits.max_factor_entries).map_err(|e| match e {
            FactorError::NotPositiveDefinite { column } | FactorError::Singular { column } => {
                let node = equations.eq_dof.get(column).and_then(|d| layout.locate(*d)).and_then(|(slot, _)| mesh.labels.get(slot));
                Error::Singular(format!(
                    "the potential is undetermined at node {}: its part of the mesh touches no conductor",
                    node.copied().unwrap_or(0)
                ))
            }
            e => factor_error(e),
        })?)
    };
    // The potential of each conductor at 1 V, and the charges it draws.
    let none = vec![0.0; mesh.labels.len()];
    let mut units: Vec<Vec<f64>> = Vec::with_capacity(count);
    let mut capacitance = vec![vec![0.0; count]; count];
    let mut charge = vec![0.0; mesh.labels.len()];
    for j in 0..count {
        fieldcraft_model::progress::check()?;
        let held: Vec<f64> = on.iter().map(|o| if *o == Some(j) { 1.0 } else { 0.0 }).collect();
        equations.set_values(&held)?;
        let mut q = equations.rhs(&none, &matrix);
        if let Some(factor) = &factor {
            factor.solve(&mut q)?;
        }
        let unit = equations.expand(&q, true);
        matrix.mul(&unit, &mut charge);
        for (q, i) in charge.iter().zip(&on).filter_map(|(q, o)| Some((q, (*o)?))) {
            if let Some(c) = capacitance.get_mut(i).and_then(|r| r.get_mut(j)) {
                *c += q;
            }
        }
        units.push(unit);
    }
    // Symmetric but for round-off.
    let raw = capacitance.clone();
    for (i, row) in capacitance.iter_mut().enumerate() {
        for (j, c) in row.iter_mut().enumerate() {
            *c = 0.5 * (*c + raw.get(j).and_then(|r| r.get(i)).copied().unwrap_or(0.0));
        }
    }
    let conductors = conductors(input, &capacitance, &[])?;
    let potential = superposed(vec![0.0; mesh.labels.len()], &conductors, &units);
    let (field, mut dielectrics) = fields(&mesh, input, &potential)?;
    // The field energy is the sum of the media's, so adding a common potential cannot change it (the
    // conductors' Σ φ Q would cancel a large common potential against round-off).
    let energy: f64 = dielectrics.iter().flatten().map(|m| m.energy).sum();
    let vacuum = dielectrics.pop().flatten();
    // The derived numbers too: a finite potential can have an infinite energy or field magnitude.
    let magnitude_finite = field.iter().all(|f| libm::hypot(libm::hypot(f[0], f[1]), f[2]).is_finite());
    if !magnitude_finite
        || !energy.is_finite()
        || dielectrics.iter().flatten().chain(vacuum.iter()).any(|m| !m.energy.is_finite() || !m.largest_field.is_finite())
        || potential.iter().chain(field.as_flattened()).chain(conductors.iter().map(|c| &c.charge)).any(|v| !v.is_finite())
        || capacitance.iter().flatten().any(|c| !c.is_finite())
    {
        return Err(Error::Invalid("the potential is not finite: the values or the elements are out of range".into()));
    }
    let stats =
        Stats { dofs: mesh.labels.len(), equations: equations.neq(), factor_entries: factor.as_ref().map_or(0, Factor::entries), lanczos_vectors: 0 };
    let result = ElectrostaticResult { nodes: mesh.labels.clone(), potential, field, energy, conductors, capacitance, dielectrics, vacuum, stats };
    Ok(Solved { mesh, on, result, matrix, equations, factor, units })
}
