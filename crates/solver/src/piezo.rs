//! Piezoelectric statics: a structure with parts of poled ceramic between electrodes, under a
//! static step's loads and the electrodes' voltages and charges together.
//!
//! # Theory and references
//! - ANSI/IEEE Std 176-1987, *IEEE Standard on Piezoelectricity*.
//! - H. Allik, T. J. R. Hughes, "Finite element method for piezoelectric vibration", *Int. J.
//!   Numer. Meth. Engng* 2:151–157, 1970.
//! - R. J. Vanderbei, "Symmetric quasidefinite matrices", *SIAM J. Optim.* 5(1):100–113, 1995.
//!
//! With displacements u over the whole structure and electric potentials φ at the ceramic's nodes
//! ([`fieldcraft_fem::piezo`]), equilibrium and Gauss's law are
//!
//! ```text
//! | K   C | |u|   | f|
//! | Cᵀ −P | |φ| = |−q|
//! ```
//!
//! An electrode is a conductor: its nodes share one potential, which is given, or unknown with the
//! electrode's charge q given (0 when nothing is connected to it). A bare surface holds no charge
//! and lets no field out, which leaves out the field in the air: its permittivity is a thousandth
//! of a ceramic's. K and P are positive definite once the structure is held and every ceramic part
//! has a voltage, so the matrix is symmetric quasi-definite and has an LDLᵀ factor in any order of
//! its unknowns.

mod response;

use std::collections::BTreeMap;

use fieldcraft_fem::piezo::{Ceramic, Constants, Electric, plane, plane_field, solid, solid_field};
use fieldcraft_model::{Load, Model, Procedure};
use fieldcraft_parallel as parallel;

use crate::analysis::{GRAIN, Setup, assemble, budget, factor_symmetric, pattern, reduction, split};
use crate::cavity::{SPEED_OF_LIGHT, VACUUM_PERMEABILITY};
use crate::cholesky::FactorError;
use crate::constraints::Reduction;
use crate::ldlt::Kind;
use crate::scalar::Scalar;
use crate::sparse::Csr;
use crate::system::{Elem, InitialState, Kernel, Mesh, inelastic_warnings, loads};
use crate::{Error, Limits, Result, Stats};

pub use response::{ElectrodeResponse, PiezoFrame, PiezoResponse, PiezoResponseInput, solve_piezoelectric_response};

/// Most regions of ceramic, and most electrodes.
pub const MAX_ROWS: usize = 200;
/// Iterative refinement steps of the solve.
const REFINEMENT_STEPS: usize = 2;

/// A part of the structure that is a poled ceramic.
#[derive(Debug, Clone, PartialEq)]
pub struct PiezoRegion {
    /// The set of its elements.
    pub set: String,
    /// The axis it was poled along.
    pub poling: [f64; 3],
    /// The strain coefficients d₃₁, d₃₃ and d₁₅, m/V (the same number in C/N).
    pub d31: f64,
    pub d33: f64,
    pub d15: f64,
    /// Relative permittivities at constant stress, across the poling axis (ε₁₁ᵀ/ε₀) and along it
    /// (ε₃₃ᵀ/ε₀).
    pub permittivity: [f64; 2],
}

/// What is known of an electrode.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ElectrodeCondition {
    /// Its potential, V.
    Voltage(f64),
    /// Its charge, C: 0 when nothing is connected to it.
    Charge(f64),
}

/// A conductor on the ceramic's surface.
#[derive(Debug, Clone, PartialEq)]
pub struct Electrode {
    /// The set of its faces, edges or nodes.
    pub set: String,
    pub condition: ElectrodeCondition,
}

/// Inputs of a piezoelectric analysis (SI).
#[derive(Debug, Clone, PartialEq)]
pub struct PiezoInput {
    pub regions: Vec<PiezoRegion>,
    pub electrodes: Vec<Electrode>,
}

/// An electrode's potential and charge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElectrodeState {
    pub voltage: f64,
    pub charge: f64,
}

/// The response of [`solve_piezoelectric`].
#[derive(Debug, Clone, PartialEq)]
pub struct PiezoResult {
    pub step: String,
    /// In the order of the input.
    pub electrodes: Vec<ElectrodeState>,
    pub nodes: Vec<u32>,
    pub displacement: Vec<[f64; 3]>,
    /// The potential of each node; `None` outside the ceramic.
    pub potential: Vec<Option<f64>>,
    /// The element with the largest electric field at an integration point, and the field, V/m.
    pub max_field: (u32, f64),
    pub stats: Stats,
    pub warnings: Vec<String>,
}

/// Where a node's potential comes from.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Potential {
    /// Outside the ceramic.
    None,
    Known(f64),
    Unknown(usize),
}

/// The ceramic's elements and their matrices, and the potentials of their nodes.
struct Field<'a> {
    elements: Vec<(&'a Elem, Electric)>,
    /// Per mesh node.
    potential: Vec<Potential>,
    /// Per mesh node, the electrode it is on.
    electrode: Vec<Option<usize>>,
    /// A mesh node of each unknown; an electrode of given charge has one unknown for all its own,
    /// after those of the free nodes.
    nodes: Vec<usize>,
    /// How many unknowns belong to one node each.
    single: usize,
    /// C's column of each unknown over the free equations, `(equation, value)`, ascending.
    coupling: Vec<Vec<(usize, f64)>>,
    /// P's rows, `(unknown, value)`, ascending.
    rows: Vec<Vec<(usize, f64)>>,
    /// The right side of Gauss's law, −q − Cᵀ u with the known u, and P φ with the known φ.
    right_side: Vec<f64>,
    displaced: Vec<f64>,
    /// The known potentials' forces over the free equations, C φ.
    force: Vec<f64>,
}

fn element_dofs(mesh: &Mesh, e: &Elem, components: usize) -> Result<Vec<usize>> {
    let dofs = mesh
        .layout
        .element_dofs(&e.nodes, mesh.translation_kinds())
        .ok_or_else(|| Error::Internal(format!("element {} degrees of freedom", e.label)))?;
    if dofs.len() == e.nodes.len() * components {
        Ok(dofs)
    } else {
        Err(Error::Internal(format!("element {} has {} translations", e.label, dofs.len())))
    }
}

/// The members of a set that the input names. The model's check refuses a stale set only where a definition uses it.
fn current_set(model: &Model, name: &str) -> Result<fieldcraft_model::ResolvedSet> {
    if let Some(why) = model.set(name).and_then(|s| s.stale.as_ref()) {
        return Err(Error::Invalid(format!("set `{name}` is out of date, as {why}: its labels now name other elements, or none; define it again")));
    }
    Ok(model.resolve_set(name)?)
}

/// The ceramic's elements with their laws.
fn ceramics<'a>(model: &Model, mesh: &'a Mesh, regions: &[PiezoRegion]) -> Result<Vec<(&'a Elem, Ceramic)>> {
    if regions.is_empty() {
        return Err(Error::Invalid("name the regions of piezoelectric ceramic".into()));
    }
    if regions.len() > MAX_ROWS {
        return Err(Error::Limit(format!("{} regions; at most {MAX_ROWS}", regions.len())));
    }
    let vacuum = 1.0 / (VACUUM_PERMEABILITY * SPEED_OF_LIGHT * SPEED_OF_LIGHT);
    // The region of each element, by label.
    let mut of: BTreeMap<u32, usize> = BTreeMap::new();
    for (i, r) in regions.iter().enumerate() {
        let labels = current_set(model, &r.set)?.elements;
        if labels.is_empty() {
            return Err(Error::Invalid(format!("piezoelectric region `{}` has no elements", r.set)));
        }
        for label in labels {
            if let Some(other) = of.insert(label, i) {
                let first = regions.get(other).map_or("", |o| o.set.as_str());
                return Err(Error::Invalid(format!("element {label} is in both piezoelectric regions `{first}` and `{}`", r.set)));
            }
        }
    }
    // Elements of a region mostly share one stiffness.
    let mut last: Option<(usize, fieldcraft_fem::material::Elasticity, Ceramic)> = None;
    let mut out = Vec::new();
    for e in &mesh.elements {
        let Some(i) = of.remove(&e.label) else { continue };
        let Some(r) = regions.get(i) else { continue };
        if e.theory.is_some() && r.poling[2] != 0.0 {
            return Err(Error::Invalid(format!("region `{}`: the poling axis of a 2D model is in its plane, z = 0", r.set)));
        }
        let law = match &last {
            Some((j, d, law)) if *j == i && *d == e.d => *law,
            _ => {
                let constants = Constants { d31: r.d31, d33: r.d33, d15: r.d15, permittivity: r.permittivity.map(|v| v * vacuum), poling: r.poling };
                let law = Ceramic::new(&e.d, &constants).map_err(|err| Error::Invalid(format!("region `{}`: {err}", r.set)))?;
                last = Some((i, e.d, law));
                law
            }
        };
        out.push((e, law));
    }
    match of.first_key_value().and_then(|(label, i)| regions.get(*i).map(|r| (label, r))) {
        Some((label, r)) => {
            Err(Error::Invalid(format!("element {label} of piezoelectric region `{}` is no solid or 2D element of the analysis", r.set)))
        }
        None => Ok(out),
    }
}

/// The electrode of each mesh node.
fn electrodes(model: &Model, mesh: &Mesh, input: &PiezoInput, ceramic: &[bool]) -> Result<Vec<Option<usize>>> {
    if input.electrodes.len() > MAX_ROWS {
        return Err(Error::Limit(format!("{} electrodes; at most {MAX_ROWS}", input.electrodes.len())));
    }
    let mut out: Vec<Option<usize>> = vec![None; ceramic.len()];
    for (i, e) in input.electrodes.iter().enumerate() {
        let (ElectrodeCondition::Voltage(v) | ElectrodeCondition::Charge(v)) = e.condition;
        if !v.is_finite() {
            return Err(Error::Invalid(format!("electrode `{}`: the voltage or charge must be a finite number, got {v}", e.set)));
        }
        let set = current_set(model, &e.set)?;
        if !set.elements.is_empty() {
            return Err(Error::Invalid(format!("electrode `{}` is a set of elements: an electrode is a set of faces, edges or nodes", e.set)));
        }
        let faces = set.faces.iter().filter_map(|f| model.face_nodes(*f)).flatten();
        let edges = set.edges.iter().filter_map(|e| model.edge_nodes(*e)).flatten();
        let mut any = false;
        for n in faces.chain(edges).chain(set.nodes.iter().copied()).filter_map(|n| mesh.node(n)) {
            if !ceramic.get(n).copied().unwrap_or(false) {
                continue;
            }
            any = true;
            let Some(slot) = out.get_mut(n) else { continue };
            if let Some(other) = slot.replace(i)
                && other != i
            {
                let first = input.electrodes.get(other).map_or("", |o| o.set.as_str());
                let label = mesh.labels.get(n).copied().unwrap_or(0);
                return Err(Error::Invalid(format!("electrodes `{first}` and `{}` touch at node {label}: leave a gap between them", e.set)));
            }
        }
        if !any {
            return Err(Error::Invalid(format!("electrode `{}` has no face, edge or node on the piezoelectric regions", e.set)));
        }
    }
    Ok(out)
}

/// The root of `i` in a forest of parents, with the path halved on the way.
fn root(parent: &mut [usize], mut i: usize) -> usize {
    while let Some(p) = parent.get(i).copied()
        && p != i
    {
        let above = parent.get(p).copied().unwrap_or(p);
        if let Some(x) = parent.get_mut(i) {
            *x = above;
        }
        i = above;
    }
    i
}

/// Every part of the ceramic, parts joined by an electrode counting as one, needs a voltage.
fn grounded(mesh: &Mesh, input: &PiezoInput, elements: &[(&Elem, Ceramic)], electrode: &[Option<usize>]) -> Result<()> {
    let nodes = electrode.len();
    // The nodes, then the electrodes.
    let mut parent: Vec<usize> = (0..nodes + input.electrodes.len()).collect();
    let mut join = |a: usize, b: usize| {
        let (a, b) = (root(&mut parent, a), root(&mut parent, b));
        if let Some(p) = parent.get_mut(a.max(b)) {
            *p = a.min(b);
        }
    };
    for (e, _) in elements {
        for pair in e.nodes.windows(2) {
            if let &[a, b] = pair {
                join(a, b);
            }
        }
    }
    for (n, e) in electrode.iter().enumerate() {
        if let Some(e) = e {
            join(n, nodes + e);
        }
    }
    let mut fixed = vec![false; parent.len()];
    for (i, e) in input.electrodes.iter().enumerate() {
        if matches!(e.condition, ElectrodeCondition::Voltage(_)) {
            let at = root(&mut parent, nodes + i);
            if let Some(f) = fixed.get_mut(at) {
                *f = true;
            }
        }
    }
    for (e, _) in elements {
        let Some(n) = e.nodes.first() else { continue };
        let at = root(&mut parent, *n);
        if !fixed.get(at).copied().unwrap_or(false) {
            let label = mesh.labels.get(*n).copied().unwrap_or(0);
            return Err(Error::Invalid(format!(
                "no electrode gives a voltage to the piezoelectric part that holds node {label}: give one of its electrodes a voltage, 0 for the ground"
            )));
        }
    }
    Ok(())
}

impl<'a> Field<'a> {
    fn new(model: &Model, mesh: &'a Mesh, red: &Reduction, input: &PiezoInput, max_entries: usize) -> Result<Field<'a>> {
        let ceramics = ceramics(model, mesh, &input.regions)?;
        // Each ceramic element keeps its coupling (3n by n) and capacity (n by n) until the solve ends.
        let entries =
            ceramics.iter().fold(0usize, |sum, (e, _)| sum.saturating_add(4usize.saturating_mul(e.nodes.len()).saturating_mul(e.nodes.len())));
        if entries > max_entries {
            return Err(Error::Limit(format!(
                "the electric matrices of {} ceramic elements need {entries} entries; at most {max_entries}",
                ceramics.len()
            )));
        }
        let mut ceramic = vec![false; mesh.labels.len()];
        for n in ceramics.iter().flat_map(|(e, _)| &e.nodes) {
            if let Some(c) = ceramic.get_mut(*n) {
                *c = true;
            }
        }
        let electrode = electrodes(model, mesh, input, &ceramic)?;
        grounded(mesh, input, &ceramics, &electrode)?;

        let mut nodes: Vec<usize> = ceramic.iter().zip(&electrode).enumerate().filter(|(_, (c, e))| **c && e.is_none()).map(|(n, _)| n).collect();
        let single = nodes.len();
        let mut charges = vec![0.0; single];
        let of_electrode: Vec<Potential> = input
            .electrodes
            .iter()
            .enumerate()
            .map(|(i, e)| match e.condition {
                ElectrodeCondition::Voltage(v) => Potential::Known(v),
                ElectrodeCondition::Charge(q) => {
                    nodes.push(electrode.iter().position(|e| *e == Some(i)).unwrap_or(0));
                    charges.push(q);
                    Potential::Unknown(nodes.len() - 1)
                }
            })
            .collect();
        let mut potential: Vec<Potential> =
            electrode.iter().map(|e| e.and_then(|e| of_electrode.get(e)).copied().unwrap_or(Potential::None)).collect();
        for (i, n) in nodes.iter().take(single).enumerate() {
            if let Some(p) = potential.get_mut(*n) {
                *p = Potential::Unknown(i);
            }
        }

        let matrices = parallel::map_grained(ceramics.len(), GRAIN, |i| -> Result<Electric> {
            let (e, law) = ceramics.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
            match e.kernel()? {
                Kernel::Solid(s) => solid(&s, law),
                Kernel::Plane(p) => plane(&p, law),
                Kernel::Twist(_) => Err(fieldcraft_fem::Error::NotSupported("piezoelectricity in axisymmetric elements with twist".into())),
            }
            .map_err(|err| Error::element(e.label, err))
        })
        .into_iter()
        .collect::<Result<Vec<_>>>()?;
        fieldcraft_model::progress::check()?;
        let elements: Vec<(&Elem, Electric)> = ceramics.iter().map(|(e, _)| *e).zip(matrices).collect();

        let count = nodes.len();
        let mut coupling: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); count];
        let mut rows: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); count];
        let mut right_side: Vec<f64> = charges.iter().map(|q| -q).collect();
        let mut displaced = vec![0.0; count];
        let mut force = vec![0.0; red.neq()];
        for (e, m) in &elements {
            fieldcraft_model::progress::check()?;
            let at: Vec<Potential> = e.nodes.iter().map(|n| potential.get(*n).copied().unwrap_or(Potential::None)).collect();
            let dofs = element_dofs(mesh, e, m.components)?;
            for (dof, row) in dofs.iter().zip(m.coupling.chunks_exact(at.len())) {
                let motion = red.prescribed_motion(*dof);
                let free: Vec<(usize, f64)> = red.free_row(*dof).collect();
                for (p, c) in at.iter().zip(row) {
                    match *p {
                        Potential::None => {}
                        Potential::Known(v) => {
                            for (eq, t) in &free {
                                if let Some(x) = force.get_mut(*eq) {
                                    *x += t * c * v;
                                }
                            }
                        }
                        Potential::Unknown(j) => {
                            if let Some(x) = right_side.get_mut(j) {
                                *x -= c * motion;
                            }
                            if let Some(column) = coupling.get_mut(j) {
                                for (eq, t) in &free {
                                    *column.entry(*eq).or_insert(0.0) += t * c;
                                }
                            }
                        }
                    }
                }
            }
            for (a, i) in at.iter().enumerate() {
                let Potential::Unknown(i) = *i else { continue };
                for (b, j) in at.iter().enumerate() {
                    let v = m.capacity.get(a, b);
                    match *j {
                        Potential::None => {}
                        Potential::Known(known) => {
                            if let Some(x) = displaced.get_mut(i) {
                                *x += v * known;
                            }
                        }
                        Potential::Unknown(j) => {
                            if let Some(row) = rows.get_mut(i) {
                                *row.entry(j).or_insert(0.0) += v;
                            }
                        }
                    }
                }
            }
        }
        Ok(Field {
            elements,
            potential,
            electrode,
            nodes,
            single,
            coupling: coupling.into_iter().map(|c| c.into_iter().collect()).collect(),
            rows: rows.into_iter().map(|r| r.into_iter().collect()).collect(),
            right_side,
            displaced,
            force,
        })
    }

    /// The potential of every mesh node, for the unknowns' values.
    fn potentials(&self, phi: &[f64]) -> Vec<Option<f64>> {
        self.potential
            .iter()
            .map(|p| match *p {
                Potential::None => None,
                Potential::Known(v) => Some(v),
                Potential::Unknown(j) => phi.get(j).copied(),
            })
            .collect()
    }

    /// Each electrode's charge, P φ − Cᵀ u over its nodes, for the full displacements `u`.
    fn charges(&self, mesh: &Mesh, u: &[f64], potential: &[Option<f64>], electrodes: usize) -> Result<Vec<f64>> {
        let mut out = vec![0.0; electrodes];
        for (e, m) in &self.elements {
            let at: Vec<Option<usize>> = e.nodes.iter().map(|n| self.electrode.get(*n).copied().flatten()).collect();
            if at.iter().all(Option::is_none) {
                continue;
            }
            let phi: Vec<f64> = e.nodes.iter().map(|n| potential.get(*n).copied().flatten().unwrap_or(0.0)).collect();
            let mut q = m.capacity.mul_vec(&phi);
            for (dof, row) in element_dofs(mesh, e, m.components)?.iter().zip(m.coupling.chunks_exact(at.len())) {
                let u = u.get(*dof).copied().unwrap_or(0.0);
                for (x, c) in q.iter_mut().zip(row) {
                    *x -= c * u;
                }
            }
            for (on, q) in at.iter().zip(&q) {
                if let Some(x) = on.and_then(|i| out.get_mut(i)) {
                    *x += q;
                }
            }
        }
        Ok(out)
    }

    /// The first element of the largest electric field, and the field.
    fn largest(&self, potential: &[Option<f64>]) -> Result<(u32, f64)> {
        let peaks = parallel::map_grained(self.elements.len(), GRAIN, |i| -> Result<(u32, f64)> {
            let (e, _) = self.elements.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
            let phi: Vec<f64> = e.nodes.iter().map(|n| potential.get(*n).copied().flatten().unwrap_or(0.0)).collect();
            let field = match e.kernel()? {
                Kernel::Solid(s) => solid_field(&s, &phi),
                Kernel::Plane(p) => plane_field(&p, &phi),
                Kernel::Twist(t) => plane_field(t.plane(), &phi),
            }
            .map_err(|err| Error::element(e.label, err))?;
            let peak = field.iter().map(|f| f.iter().map(|x| x * x).sum::<f64>().sqrt()).fold(0.0, f64::max);
            if !peak.is_finite() {
                return Err(Error::Singular(format!(
                    "the electric field of element {} overflows a number; the electrode voltages are too large",
                    e.label
                )));
            }
            Ok((e.label, peak))
        });
        let mut best = (0, 0.0);
        for peak in peaks {
            let peak = peak?;
            if best.0 == 0 || peak.1 > best.1 {
                best = peak;
            }
        }
        Ok(best)
    }
}

/// The matrix of both unknowns: where each stands in it, and the factor `scale` of the potentials
/// that brings their entries to the size of the stiffness.
struct System {
    /// The place of each displacement equation, and of each potential.
    equations: Vec<usize>,
    potentials: Vec<usize>,
    /// What stands at each place: an equation, or a potential.
    order: Vec<(bool, usize)>,
    scale: f64,
}

impl System {
    /// Each potential goes after the last equation of its own node, so the fill-reducing order of
    /// the displacements serves both; an electrode's, which touches many nodes, goes last.
    fn new(k: &Csr, field: &Field, mesh: &Mesh, red: &Reduction) -> Result<System> {
        let mut keys: Vec<(usize, bool, usize)> = (0..k.n).map(|e| (e, false, e)).collect();
        for (j, (node, column)) in field.nodes.iter().zip(&field.coupling).enumerate() {
            let own = mesh.layout.element_dofs(&[*node], mesh.translation_kinds()).unwrap_or_default();
            let last = own.iter().flat_map(|d| red.free_row(*d)).map(|(e, _)| e).max();
            // A node whose motion is held stands with its neighbours.
            let after = if j >= field.single { k.n } else { last.or_else(|| column.last().map(|(e, _)| *e)).unwrap_or(0) };
            keys.push((after, true, j));
        }
        keys.sort_unstable();
        let (mut equations, mut potentials) = (vec![0; k.n], vec![0; field.nodes.len()]);
        for (place, (_, potential, i)) in keys.iter().enumerate() {
            let list = if *potential { &mut potentials } else { &mut equations };
            if let Some(x) = list.get_mut(*i) {
                *x = place;
            }
        }
        let largest = |d: &mut dyn Iterator<Item = f64>| d.fold(0.0, f64::max);
        let stiffest = largest(&mut k.diagonal().into_iter());
        let capacity = largest(&mut field.rows.iter().enumerate().flat_map(|(i, row)| row.iter().filter(move |(j, _)| *j == i).map(|(_, v)| *v)));
        // With every potential known there is nothing to scale, and with every displacement held, nothing to scale to.
        let scale = match (field.nodes.is_empty(), k.n) {
            (true, _) => 1.0,
            (false, 0) => (1.0 / capacity).sqrt(),
            (false, _) => (stiffest / capacity).sqrt(),
        };
        if !(scale.is_finite() && scale > 0.0) {
            return Err(Error::Singular("the stiffness or the permittivity vanishes, or is too large for a number".into()));
        }
        Ok(System { equations, potentials, order: keys.into_iter().map(|(_, p, i)| (p, i)).collect(), scale })
    }

    fn matrix(&self, k: &Csr, field: &Field) -> Csr {
        self.matrix_of(k, field, |i| k.val.get(i).copied().unwrap_or(0.0), |c| c, |p| p)
    }

    /// The matrix on the pattern of the stiffness `k`, with the structure's entry for each of
    /// `k`'s by its place in the list, and what stands for each entry of C and of P.
    fn matrix_of<T: Scalar>(
        &self,
        k: &Csr,
        field: &Field,
        structure: impl Fn(usize) -> T,
        coupled: impl Fn(f64) -> T,
        electric: impl Fn(f64) -> T,
    ) -> Csr<T> {
        // C by rows, from its columns.
        let mut by_row: Vec<Vec<(usize, T)>> = vec![Vec::new(); k.n];
        for (column, place) in field.coupling.iter().zip(&self.potentials) {
            for (e, c) in column {
                if let Some(row) = by_row.get_mut(*e) {
                    row.push((*place, coupled(c * self.scale)));
                }
            }
        }
        let place = |list: &[usize], i: usize| list.get(i).copied().unwrap_or(0);
        let mut out = Csr { n: self.order.len(), ptr: vec![0], idx: Vec::new(), val: Vec::new() };
        let mut row: Vec<(usize, T)> = Vec::new();
        for (potential, i) in &self.order {
            row.clear();
            if *potential {
                row.extend(field.coupling.get(*i).into_iter().flatten().map(|(e, c)| (place(&self.equations, *e), coupled(c * self.scale))));
                let square = self.scale * self.scale;
                row.extend(field.rows.get(*i).into_iter().flatten().map(|(j, p)| (place(&self.potentials, *j), electric(-p * square))));
            } else {
                let first = k.ptr.get(*i).copied().unwrap_or(0);
                row.extend(k.row(*i).0.iter().enumerate().map(|(n, c)| (place(&self.equations, *c), structure(first + n))));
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

    /// The right side for the loads `f` over the equations.
    fn right_side(&self, f: &[f64], field: &Field) -> Vec<f64> {
        let v = |list: &[f64], i: usize| list.get(i).copied().unwrap_or(0.0);
        self.order
            .iter()
            .map(
                |(potential, i)| {
                    if *potential { (v(&field.right_side, *i) + v(&field.displaced, *i)) * self.scale } else { v(f, *i) - v(&field.force, *i) }
                },
            )
            .collect()
    }

    /// The displacement equations' values and the potentials of a solution.
    fn part(&self, x: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let take = |places: &[usize], scale: f64| places.iter().map(|p| x.get(*p).copied().unwrap_or(0.0) * scale).collect();
        (take(&self.equations, 1.0), take(&self.potentials, self.scale))
    }

    fn error(&self, e: FactorError, field: &Field, mesh: &Mesh, red: &Reduction, limits: &Limits) -> Error {
        match e {
            FactorError::TooLarge { entries, .. } => Error::factor_limit(entries, limits.max_factor_entries),
            FactorError::OutOfMemory { entries } => Error::Limit(format!("not enough memory for the factorization ({entries} entries)")),
            FactorError::Cancelled => Error::Model(fieldcraft_model::Error::Cancelled),
            FactorError::Internal(what) => Error::Internal(what),
            FactorError::NotPositiveDefinite { column } | FactorError::Singular { column } => {
                let at = match self.order.get(column) {
                    Some((true, j)) => {
                        let label = field.nodes.get(*j).and_then(|n| mesh.labels.get(*n)).copied().unwrap_or(0);
                        format!("the electric potential of node {label}")
                    }
                    Some((false, e)) => red.eq_dof.get(*e).map_or_else(|| "an unknown degree of freedom".into(), |d| mesh.describe_dof(*d)),
                    None => "an unknown degree of freedom".into(),
                };
                Error::Singular(format!(
                    "the piezoelectric matrix is singular at {at}: the model can move without straining (missing or insufficient boundary conditions, or a part not connected to the rest)"
                ))
            }
        }
    }
}

/// The matrices over the equations: empty ones for a structure held everywhere, which still has its potentials to solve
/// for, and its charges.
fn reduced<const M: usize>(red: &Reduction, matrices: [&Csr; M]) -> Result<[Csr; M]> {
    if red.neq() == 0 {
        return Ok(std::array::from_fn(|_| Csr { n: 0, ptr: vec![0], idx: Vec::new(), val: Vec::new() }));
    }
    red.reduce(matrices)
}

/// The displacements, potentials and charges under a static step's loads and boundary conditions
/// and the electrodes' voltages and charges (the module docs).
pub fn solve_piezoelectric(model: &Model, step: Option<&str>, input: &PiezoInput, limits: &Limits) -> Result<PiezoResult> {
    fieldcraft_model::progress::check()?;
    let resolved = model.resolve()?;
    let step = model.select_step(step, |p| matches!(p, Procedure::Static {}), "static")?;
    crate::system::refuse_contact(model, "piezoelectric")?;
    if let Some(name) = step.loads.iter().find(|name| model.load(name).is_some_and(Load::is_temperature)) {
        return Err(Error::NotSupported(format!("temperature load `{name}` in a piezoelectric analysis")));
    }
    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    // An electrode with a voltage or a charge drives this step with no load; another step's warning stays.
    let subject = format!("step `{}`", step.name);
    let driven = input.electrodes.iter().any(|e| match e.condition {
        ElectrodeCondition::Voltage(v) | ElectrodeCondition::Charge(v) => v != 0.0,
    });
    let told = resolved.warnings.iter().filter(|w| !(driven && w.subject == subject && w.message == fieldcraft_model::check::NOTHING_LOADS));
    let mut warnings: Vec<String> = told.map(ToString::to_string).chain(mesh.warnings.iter().cloned()).collect();
    warnings.extend(inelastic_warnings(model));
    // The piezoelectric solve does not apply an initial stress yet; refuse it rather than ignore it.
    if InitialState::new(model, &mesh, step, &mut warnings)?.stress.iter().any(Option::is_some) {
        return Err(Error::NotSupported("initial stress in a piezoelectric analysis".into()));
    }

    let graph = pattern(&mesh);
    let setup = Setup { model, resolved: &resolved, mesh: &mesh, step, sector: None };
    let red = reduction(&setup, true, &graph, budget(limits, &mesh, &graph, 1), &mut warnings)?;
    let field = Field::new(model, &mesh, &red, input, limits.max_store_entries())?;
    let k = assemble(&mesh, &graph, None)?.k;
    let f = red.rhs(&loads(model, &resolved, &mesh, step, &red.active)?, &k);
    let [kff] = reduced(&red, [&k])?;
    drop(k);

    let system = System::new(&kff, &field, &mesh, &red)?;
    let matrix = system.matrix(&kff, &field);
    drop(kff);
    let mut x = system.right_side(&f, &field);
    let mut factor_entries = 0;
    if !x.is_empty() {
        let factor = factor_symmetric(&matrix, limits, Kind::Indefinite).map_err(|e| system.error(e, &field, &mesh, &red, limits))?;
        factor.solve_refined(&matrix, &mut x, REFINEMENT_STEPS)?;
        factor_entries = factor.entries();
    }
    if x.iter().any(|v| !v.is_finite()) {
        return Err(Error::Singular("the solution is not finite; the model is ill-conditioned".into()));
    }
    let (q, phi) = system.part(&x);
    let u = red.expand(&q, true);
    let potential = field.potentials(&phi);
    let charges = field.charges(&mesh, &u, &potential, input.electrodes.len())?;
    let electrodes = input
        .electrodes
        .iter()
        .zip(charges)
        .enumerate()
        .map(|(i, (e, charge))| match e.condition {
            ElectrodeCondition::Voltage(voltage) => ElectrodeState { voltage, charge },
            ElectrodeCondition::Charge(charge) => {
                let node = field.electrode.iter().position(|e| *e == Some(i));
                ElectrodeState { voltage: node.and_then(|n| potential.get(n)).copied().flatten().unwrap_or(0.0), charge }
            }
        })
        .collect();
    let max_field = field.largest(&potential)?;
    let (displacement, ..) = split(&u, &mesh);
    Ok(PiezoResult {
        step: step.name.clone(),
        electrodes,
        nodes: mesh.labels.clone(),
        displacement,
        potential,
        max_field,
        stats: Stats { dofs: mesh.dofs() + field.nodes.len(), equations: system.order.len(), factor_entries, lanczos_vectors: 0 },
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roots_join_what_was_joined() {
        let mut parent = vec![0, 0, 1, 3, 3];
        assert_eq!((0..5).map(|i| root(&mut parent, i)).collect::<Vec<_>>(), [0, 0, 0, 3, 3]);
    }
}
