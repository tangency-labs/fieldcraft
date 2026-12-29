//! A vibrating structure and the still fluid it touches, solved together: the steady motion and
//! sound at each frequency of a harmonic step.
//!
//! The structure obeys the equations of [`crate::harmonic`] and the fluid, of density ρ and sound
//! speed c, those of [`crate::acoustic_response`]. Where they touch, the pressure pushes on the
//! structure along the normal n out of the fluid, and the structure's motion moves the fluid:
//! ∂p/∂n = ρω² u·n (A. D. Pierce, *Acoustics: An Introduction to Its Physical Principles and
//! Applications*, 3rd ed., Springer 2019, ch. 3). With A = ∫ N_uᵀ n N_p dS over the wetted faces
//! this is the displacement–pressure form (O. C. Zienkiewicz, P. Bettess, *Fluid-structure dynamic
//! interaction and wave forces: an introduction to numerical treatment*, Int. J. Numer. Meth.
//! Engng 13(1):1–16, 1978; G. C. Everstine, *Finite element formulations of structural acoustics
//! problems*, Comput. Struct. 65(3):307–321, 1997):
//!
//! ```text
//! (K(1 + iη) + iω(αM + βK + C) − ω²M) u − A p                         = F
//! −ρω² Aᵀ u + (H − (ω/c)² Q + i(ω/c) Σ S/ζ) p                          = iωρ Σ v ∫ N dS
//! ```
//!
//! H = ∫ ∇Nᵀ∇N dV, Q = ∫ NᵀN dV and S = ∫ NᵀN dS over a lining of specific impedance ζ. With
//! p = ω√(ρκ) q and the second line divided by ω√(ρ/κ), the system is complex symmetric with the
//! coupling −ω√(ρκ) A, the fluid's own block κ(H − (ω/c)²Q + i(ω/c)ΣS/ζ) and its right side
//! i√(ρκ) Σ v ∫ N dS. κ is the largest diagonal entry of K over that of H, so the two blocks are of
//! one size and the backward error of the solve speaks for both. Every frequency is factored by
//! the sparse LDLᵀ ([`crate::ldlt`]) on one symbolic factorization and refined.
//!
//! **What touches.** The meshes share their nodes: a face on the surface of the fluid is wetted
//! when it is also a face of a solid element of the structure, or one of its shells. A shell with
//! fluid on both sides would need a pressure on each side at the same node, and is refused.
//!
//! **Power.** The loads put in the mean power ½ Re Σ F̄ iωu and the moving walls ½ Re ∫ p v̄ dS; the
//! structure's damping takes ½ω² ūᵀ(αM + βK + C)u + ½ωη ūᵀKu and each lining ½ Re(1/Z) ∫ |p|² dS.
//! The imaginary part of the system times the conjugate of its solution says that what goes in is
//! what is taken, whatever the mesh, so the difference checks the solve.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::face::normal_coupling;
use fieldcraft_model::{Load, Model, Procedure, Step};
use num_complex::Complex64;

use crate::acoustic::{Cavity, Face, fluid, separate_parts_warning};
use crate::acoustic_response::{Lining, Linings, MovingWall, over_all, peak, product, rms, validate_fluid, validate_nodes, wall_drive, wall_faces};
use crate::analysis::{Assembled, MassKind, Setup, Stats, assemble, budget, pattern, reduction, split};
use crate::cavity::restrict;
use crate::cholesky::{FactorError, Symbolic, UpperColumns};
use crate::constraints::Reduction;
use crate::harmonic::{MAX_BACKWARD_ERROR, REFINEMENT_STEPS, phased_loads, refined_warning};
use crate::ldlt::LdltFactor;
use crate::ordering::fill_reducing_order;
use crate::sparse::Csr;
use crate::system::{Mesh, inelastic_warnings, refuse_contact};
use crate::{Error, Limits, Result};

/// What to solve beside the harmonic step, which has the sweep, the loads, the supports and the
/// structure's damping.
#[derive(Debug, Clone, PartialEq)]
pub struct VibroacousticInput {
    /// The speed of sound c in the fluid, m/s.
    pub sound_speed: f64,
    /// The density of the fluid ρ, kg/m³.
    pub density: f64,
    /// The set whose solid elements are the fluid; the solid elements in no section when `None`.
    pub region: Option<String>,
    /// Sets of faces (or nodes) open to the outside, where the pressure is zero.
    pub open: Vec<String>,
    /// Walls of the fluid with a given motion, on faces the structure does not have.
    pub moving: Vec<MovingWall>,
    /// Walls that absorb, on faces the structure does not have.
    pub linings: Vec<Lining>,
    /// The nodes, of the structure or the fluid, whose motion and pressure to report.
    pub nodes: Vec<u32>,
}

/// The complex amplitudes `[re, im]` at a node: its motion when it is in the structure, m, and its
/// pressure when it is in the fluid, Pa.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NodeResponse {
    pub displacement: Option<[[f64; 2]; 3]>,
    pub pressure: Option<[f64; 2]>,
}

/// The motion and the sound at one frequency.
#[derive(Debug, Clone, PartialEq)]
pub struct VibroacousticFrame {
    /// Hz.
    pub frequency: f64,
    /// The node that moves furthest from its place, and how far, m.
    pub displacement: (u32, f64),
    /// The root mean square of the pressure over time and over the fluid's volume, Pa.
    pub rms: f64,
    /// The node with the largest pressure amplitude, and the amplitude, Pa.
    pub peak: (u32, f64),
    /// The mean power the loads and the moving walls put in, W.
    pub power: f64,
    /// The mean power the structure's damping takes, W.
    pub damped: f64,
    /// The mean power each lining takes, W.
    pub absorbed: Vec<f64>,
    /// The response at each of the input's nodes.
    pub nodes: Vec<NodeResponse>,
}

/// The response over the step's sweep.
#[derive(Debug, Clone, PartialEq)]
pub struct VibroacousticResult {
    pub step: String,
    pub frames: Vec<VibroacousticFrame>,
    /// The fluid's volume, m³, and the area where it touches the structure, m².
    pub volume: f64,
    pub wetted_area: f64,
    pub stats: Stats,
    pub warnings: Vec<String>,
}

/// How far a point with the complex amplitude U = X + iY gets from its place: the long half axis
/// of the ellipse Re(U e^{iθ}), a² = ½(Σ|U_c|² + |Σ U_c²|).
fn reach(u: &[Complex64; 3]) -> f64 {
    // Scaled, so that the squares of a small motion do not underflow.
    let largest = u.iter().fold(0.0_f64, |s, x| s.max(x.re.abs()).max(x.im.abs()));
    if largest == 0.0 {
        return 0.0;
    }
    let u = u.map(|x| x / largest);
    let sizes: f64 = u.iter().map(Complex64::norm_sqr).sum();
    let turned: Complex64 = u.iter().map(|x| x * x).sum();
    largest * (0.5 * (sizes + libm::hypot(turned.re, turned.im))).sqrt()
}

/// The fluid's elements: those of `region`, or the solid ones in no section. None may be in one.
fn fluid_elements(model: &Model, region: Option<&str>) -> Result<BTreeSet<u32>> {
    let mut owner: BTreeMap<u32, &str> = BTreeMap::new();
    for (name, section) in model.sections() {
        owner.extend(model.resolve_set(&section.set)?.elements.into_iter().map(|e| (e, name.as_str())));
    }
    if region.is_none() {
        let free: BTreeSet<u32> =
            model.elements().iter().filter(|(l, e)| e.kind.dimension() == 3 && !owner.contains_key(l)).map(|(l, _)| *l).collect();
        return if free.is_empty() {
            Err(Error::Invalid("every solid element is in a section, so none is left to be the fluid: leave the fluid's elements out of them".into()))
        } else {
            Ok(free)
        };
    }
    let labels: BTreeSet<u32> = fluid(model, region)?.into_iter().collect();
    match labels.iter().find_map(|l| owner.get(l).map(|name| (l, name))) {
        Some((l, name)) => Err(Error::Invalid(format!(
            "element {l} of the fluid is in section `{name}`: an element is either fluid or structure, so leave the fluid out of every section"
        ))),
        None => Ok(labels),
    }
}

/// The faces on the surface of the fluid that are faces or shells of the structure.
fn wetted(model: &Model, fluid: &BTreeSet<u32>, cavity: &Cavity, mesh: &Mesh) -> Result<Vec<Face>> {
    let mut structure: BTreeMap<Vec<usize>, u32> = BTreeMap::new();
    for (label, e) in model.elements().iter().filter(|(l, _)| !fluid.contains(l)) {
        let places: Vec<Option<usize>> = e.nodes.iter().map(|n| cavity.place.get(n).copied()).collect();
        let mut keys: Vec<Option<Vec<usize>>> = Vec::new();
        match e.kind.dimension() {
            3 => keys.extend(e.kind.faces().iter().map(|f| f.iter().map(|i| places.get(*i).copied().flatten()).collect())),
            2 => keys.push(places.into_iter().collect()),
            _ => {}
        }
        for mut key in keys.into_iter().flatten() {
            key.sort_unstable();
            structure.insert(key, *label);
        }
    }
    let mut found: BTreeMap<Vec<usize>, (Face, usize)> = BTreeMap::new();
    let touching: BTreeSet<usize> = cavity.nodes.iter().enumerate().filter(|(_, n)| mesh.node(**n).is_some()).map(|(i, _)| i).collect();
    for face in cavity.element_faces().filter(|f| f.nodes.iter().all(|n| touching.contains(n))) {
        let key = face.key();
        if structure.contains_key(&key) {
            found.entry(key).or_insert((face, 0)).1 += 1;
        }
    }
    let mut out = Vec::with_capacity(found.len());
    for (key, (face, count)) in found {
        if count > 1 {
            let label = structure.get(&key).copied().unwrap_or(0);
            return Err(Error::NotSupported(format!(
                "element {label} of the structure has the fluid on both sides with the same nodes, where the pressure differs: mesh the wall with solid elements, or give the fluid on one side only"
            )));
        }
        out.push(face);
    }
    if out.is_empty() {
        return Err(Error::Invalid(
            "the fluid and the structure do not touch: where they do, their meshes must share the nodes of whole element faces".into(),
        ));
    }
    Ok(out)
}

/// A of the module docs over the structure's equations and the fluid's free pressures: per
/// pressure, (equation, value) in ascending order.
fn coupling(faces: &[Face], cavity: &Cavity, mesh: &Mesh, red: &Reduction) -> Result<Vec<Vec<(usize, f64)>>> {
    let mut place = vec![None; cavity.nodes.len()];
    for (k, i) in cavity.free.iter().enumerate() {
        if let Some(p) = place.get_mut(*i) {
            *p = Some(k);
        }
    }
    let mut columns: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); cavity.free.len()];
    for face in faces {
        let lost = || Error::Internal(format!("the wetted face of element {} has a node with no motion", face.element));
        let block = normal_coupling(&face.xyz).map_err(|e| Error::element(face.element, e))?;
        for (row, i) in block.chunks_exact(face.nodes.len().max(1)).zip(&face.nodes) {
            let slot = cavity.nodes.get(*i).and_then(|n| mesh.node(*n)).ok_or_else(lost)?;
            let dofs = mesh.layout.element_dofs(&[slot], mesh.translation_kinds()).ok_or_else(lost)?;
            for (v, j) in row.iter().zip(&face.nodes) {
                // An open node has no pressure.
                let Some(column) = place.get(*j).copied().flatten().and_then(|k| columns.get_mut(k)) else { continue };
                for (dof, v) in dofs.iter().zip(v) {
                    for (equation, share) in red.free_row(*dof) {
                        *column.entry(equation).or_default() += share * v;
                    }
                }
            }
        }
    }
    Ok(columns.into_iter().map(|c| c.into_iter().collect()).collect())
}

/// An unknown of the coupled system: an equation of the structure or a free pressure of the fluid.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Unknown {
    Motion(usize),
    Pressure(usize),
}

/// An entry of the coupled matrix, (stiff − ω² mass + ω cross) + i(loss + ω damp).
#[derive(Debug, Clone, Copy, Default)]
struct Entry {
    stiff: f64,
    mass: f64,
    cross: f64,
    loss: f64,
    damp: f64,
}

impl Entry {
    fn at(&self, omega: f64) -> Complex64 {
        Complex64::new(self.stiff - omega * omega * self.mass + omega * self.cross, self.loss + omega * self.damp)
    }
}

/// The matrices of the two parts on their own equations.
struct Parts<'a> {
    /// The structure's stiffness, mass and dashpots, on one pattern.
    k: &'a Csr,
    m: &'a Csr,
    c: &'a Csr,
    /// H, Q and the real and imaginary parts of Σ S/ζ over the free pressures, on one pattern.
    h: &'a Csr,
    q: &'a Csr,
    g: &'a Csr,
    b: &'a Csr,
    coupling: &'a [Vec<(usize, f64)>],
    damping: fieldcraft_model::Damping,
    sound_speed: f64,
    /// κ and √(ρκ).
    kappa: f64,
    scale: f64,
}

/// The coupled system: what stands at each place, where each part's unknowns went, and the matrix.
struct System {
    order: Vec<Unknown>,
    motions: Vec<usize>,
    pressures: Vec<usize>,
    ptr: Vec<usize>,
    idx: Vec<usize>,
    val: Vec<Entry>,
}

impl System {
    /// The unknowns ordered by their nodes, those of the structure and the fluid in one graph: the
    /// two share the nodes where they touch.
    fn new(parts: &Parts<'_>, cavity: &Cavity, mesh: &Mesh, red: &Reduction) -> Result<System> {
        // A slot of the structure's mesh, or behind them a node only the fluid has.
        let mut xyz = mesh.xyz.clone();
        xyz.extend(mesh.points.iter().map(|p| p.xyz));
        let mut slot_of = Vec::with_capacity(cavity.free.len());
        for i in &cavity.free {
            let (label, at) =
                cavity.nodes.get(*i).copied().zip(cavity.xyz.get(*i).copied()).ok_or_else(|| Error::Internal("a pressure has no node".into()))?;
            slot_of.push(mesh.node(label).unwrap_or_else(|| {
                xyz.push(at);
                xyz.len() - 1
            }));
        }
        let motion_slot: Vec<usize> = red
            .eq_dof
            .iter()
            .map(|d| mesh.layout.locate(*d).map(|(slot, _)| slot).ok_or_else(|| Error::Internal("an equation has no node".into())))
            .collect::<Result<_>>()?;
        let mut adjacency: Vec<Vec<usize>> = vec![Vec::new(); xyz.len()];
        for (a, slots) in [(parts.k, &motion_slot), (parts.h, &slot_of)] {
            for (r, slot) in slots.iter().enumerate() {
                if let Some(row) = adjacency.get_mut(*slot) {
                    row.extend(a.row(r).0.iter().filter_map(|c| slots.get(*c).copied()));
                }
            }
        }
        for (column, p) in parts.coupling.iter().zip(&slot_of) {
            for u in column.iter().filter_map(|(e, _)| motion_slot.get(*e).copied()) {
                for (from, to) in [(u, *p), (*p, u)] {
                    if let Some(row) = adjacency.get_mut(from) {
                        row.push(to);
                    }
                }
            }
        }
        for row in &mut adjacency {
            row.sort_unstable();
            row.dedup();
        }
        let mut rank = vec![0; xyz.len()];
        for (place, slot) in fill_reducing_order(&xyz, &adjacency).into_iter().enumerate() {
            if let Some(r) = rank.get_mut(slot) {
                *r = place;
            }
        }
        drop(adjacency);
        let key = |slot: &usize| rank.get(*slot).copied().unwrap_or(0);
        let mut keys: Vec<(usize, bool, usize)> = motion_slot.iter().enumerate().map(|(e, s)| (key(s), false, e)).collect();
        keys.extend(slot_of.iter().enumerate().map(|(j, s)| (key(s), true, j)));
        keys.sort_unstable();
        let (mut motions, mut pressures) = (vec![0; motion_slot.len()], vec![0; slot_of.len()]);
        for (place, (_, pressure, i)) in keys.iter().enumerate() {
            let list = if *pressure { &mut pressures } else { &mut motions };
            if let Some(x) = list.get_mut(*i) {
                *x = place;
            }
        }
        let order = keys.into_iter().map(|(_, pressure, i)| if pressure { Unknown::Pressure(i) } else { Unknown::Motion(i) }).collect();
        let mut system = System { order, motions, pressures, ptr: vec![0], idx: Vec::new(), val: Vec::new() };
        system.fill(parts);
        Ok(system)
    }

    fn fill(&mut self, parts: &Parts<'_>) {
        let coupled = |v: f64| Entry { cross: -parts.scale * v, ..Entry::default() };
        let mut by_equation: Vec<Vec<(usize, f64)>> = vec![Vec::new(); parts.k.n];
        for (column, place) in parts.coupling.iter().zip(&self.pressures) {
            for (e, v) in column {
                if let Some(row) = by_equation.get_mut(*e) {
                    row.push((*place, *v));
                }
            }
        }
        let place = |list: &[usize], i: usize| list.get(i).copied().unwrap_or(0);
        let (d, kappa, c) = (parts.damping, parts.kappa, parts.sound_speed);
        let mut row: Vec<(usize, Entry)> = Vec::new();
        for unknown in &self.order {
            row.clear();
            match *unknown {
                Unknown::Motion(e) => {
                    let (cols, k) = parts.k.row(e);
                    let (m, dashpot) = (parts.m.row(e).1, parts.c.row(e).1);
                    row.extend(cols.iter().zip(k).zip(m).zip(dashpot).map(|(((c, k), m), dashpot)| {
                        let entry = Entry { stiff: *k, mass: *m, cross: 0.0, loss: d.structural * k, damp: d.alpha * m + d.beta * k + dashpot };
                        (place(&self.motions, *c), entry)
                    }));
                    row.extend(by_equation.get(e).into_iter().flatten().map(|(p, v)| (*p, coupled(*v))));
                }
                Unknown::Pressure(j) => {
                    let (cols, h) = parts.h.row(j);
                    let (q, g, b) = (parts.q.row(j).1, parts.g.row(j).1, parts.b.row(j).1);
                    row.extend(cols.iter().zip(h).zip(q).zip(g).zip(b).map(|((((i, h), q), g), b)| {
                        let entry = Entry { stiff: kappa * h, mass: kappa * q / (c * c), cross: -kappa * b / c, loss: 0.0, damp: kappa * g / c };
                        (place(&self.pressures, *i), entry)
                    }));
                    row.extend(parts.coupling.get(j).into_iter().flatten().map(|(e, v)| (place(&self.motions, *e), coupled(*v))));
                }
            }
            row.sort_unstable_by_key(|(c, _)| *c);
            self.idx.extend(row.iter().map(|(c, _)| *c));
            self.val.extend(row.iter().map(|(_, v)| *v));
            self.ptr.push(self.idx.len());
        }
    }

    fn matrix(&self, omega: f64) -> Csr<Complex64> {
        Csr { n: self.order.len(), ptr: self.ptr.clone(), idx: self.idx.clone(), val: self.val.iter().map(|v| v.at(omega)).collect() }
    }

    /// The structure's share of ½ω xᴴ Im(A) x, the mean power its damping takes.
    fn damped(&self, omega: f64, x: &[Complex64]) -> f64 {
        let at = |i: usize| x.get(i).copied().unwrap_or(Complex64::ZERO);
        // The squares run on the motions over their largest, so that those of small ones do not underflow.
        let largest = self.motions.iter().map(|i| at(*i)).fold(0.0_f64, |s, x| s.max(x.re.abs()).max(x.im.abs()));
        if largest == 0.0 {
            return 0.0;
        }
        let unit = |i: usize| Complex64::new(at(i).re / largest, at(i).im / largest);
        let rows = self.motions.iter().map(|r| {
            let range = self.ptr.get(*r).copied().unwrap_or(0)..self.ptr.get(r + 1).copied().unwrap_or(0);
            let (cols, vals) = (self.idx.get(range.clone()).unwrap_or_default(), self.val.get(range).unwrap_or_default());
            let xi = unit(*r).conj();
            // The entries of the pressures take nothing, and the largest motion is no scale for them.
            let takes = cols.iter().zip(vals).map(|(c, v)| (c, v.loss + omega * v.damp)).filter(|(_, loss)| *loss != 0.0);
            takes.map(|(c, loss)| loss * (xi * unit(*c)).re).sum::<f64>()
        });
        product([0.5, omega, rows.sum(), largest, largest])
    }

    /// What stands at a place, in the user's terms.
    fn describe(&self, place: usize, cavity: &Cavity, mesh: &Mesh, red: &Reduction) -> String {
        let named = match self.order.get(place) {
            Some(Unknown::Motion(e)) => red.eq_dof.get(*e).map(|d| mesh.describe_dof(*d)),
            Some(Unknown::Pressure(j)) => cavity.free.get(*j).and_then(|i| cavity.nodes.get(*i)).map(|n| format!("the pressure of node {n}")),
            None => None,
        };
        named.unwrap_or_else(|| "an unknown degree of freedom".into())
    }
}

/// The step's loads and boundary conditions must still act on something without the fluid: on nodes, and on
/// faces or elements where they are made from those.
fn refuse_lost(model: &Model, resolved: &fieldcraft_model::Resolved, step: &Step) -> Result<()> {
    let loads = step.loads.iter().filter_map(|n| Some(("load", n, model.load(n).filter(|l| resolved.lost_load(l))?.set()?)));
    let held = step
        .boundary_conditions
        .iter()
        .filter_map(|n| Some(("boundary condition", n, model.boundary_conditions().get(n).filter(|c| resolved.lost_condition(c))?.target().set()?)));
    match loads.chain(held).next() {
        None => Ok(()),
        Some((what, name, set)) => Err(Error::Invalid(format!(
            "{what} `{name}` acts on set `{set}`, which has nothing of the structure: a step's loads and boundary conditions act on the structure (the fluid has open faces, moving walls and linings)"
        ))),
    }
}

/// The steady motion of a structure and the sound in the fluid it touches at each frequency of a
/// harmonic step (the module docs).
pub fn solve_vibroacoustic(model: &Model, step: Option<&str>, input: &VibroacousticInput, limits: &Limits) -> Result<VibroacousticResult> {
    fieldcraft_model::progress::check()?;
    let (c, rho) = (input.sound_speed, input.density);
    validate_fluid(rho, &input.moving, &input.linings)?;
    let step = model.select_step(step, |p| matches!(p, Procedure::Harmonic(_)), "harmonic")?;
    let Procedure::Harmonic(harmonic) = &step.procedure else {
        return Err(Error::Internal("harmonic step".into()));
    };
    let frequencies = harmonic.frequencies();
    validate_nodes(input.nodes.len(), frequencies.len())?;
    refuse_contact(model, "harmonic")?;
    if let Some(name) = step.loads.iter().find(|n| model.load(n).is_some_and(Load::is_temperature)) {
        return Err(Error::NotSupported(format!("temperature load `{name}` in a harmonic step")));
    }

    let elements = fluid_elements(model, input.region.as_deref())?;
    let resolved = model.resolve_beside(&elements)?;
    refuse_lost(model, &resolved, step)?;
    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    if mesh.theory.is_some() {
        return Err(Error::NotSupported("sound in a 2D model: the fluid is a volume".into()));
    }
    // With no load the fluid's moving walls drive the response, or it is refused below.
    let told = resolved.warnings.iter().filter(|w| w.message != fieldcraft_model::check::NOTHING_RESPONDS);
    let mut warnings: Vec<String> = told.map(ToString::to_string).chain(mesh.warnings.iter().cloned()).collect();
    warnings.extend(inelastic_warnings(model));
    warnings.extend(fieldcraft_model::initial::left_out(model, step));

    let labels: Vec<u32> = elements.iter().copied().collect();
    let cavity = Cavity::of(model, c, &labels, &input.open, limits)?;
    // Separate parts of the fluid are not walled off here: the structure couples them.
    let walled = separate_parts_warning(cavity.parts);
    warnings.extend(cavity.warnings.iter().filter(|w| **w != walled).cloned());
    if cavity.parts > 1 {
        warnings.push(format!("the fluid is in {} parts that share no nodes: sound passes between them only through the structure", cavity.parts));
    }
    if cavity.free.is_empty() {
        return Err(Error::Invalid("every node of the fluid is open: there is no pressure to find".into()));
    }
    let dofs = mesh.dofs().saturating_add(cavity.layout.dofs());
    if dofs > limits.max_dofs {
        return Err(Error::Limit(format!("the structure and the fluid have {dofs} unknowns; the limit is {}", limits.max_dofs)));
    }
    let asked: Vec<(Option<usize>, Option<usize>)> = input
        .nodes
        .iter()
        .map(|n| match (mesh.node(*n), cavity.place.get(n).copied()) {
            (None, None) => Err(Error::Invalid(format!("node {n} is neither in the structure nor in the fluid"))),
            both => Ok(both),
        })
        .collect::<Result<_>>()?;
    // Each frequency keeps six values of a motion and two of a pressure for the nodes asked for, and one for each lining.
    let of_nodes: usize = asked.iter().map(|(u, p)| 6 * usize::from(u.is_some()) + 2 * usize::from(p.is_some())).sum();
    let kept = frequencies.len().saturating_mul(of_nodes.saturating_add(input.linings.len()));
    if kept > limits.max_result_values {
        return Err(Error::Limit(format!(
            "{} frequencies keep {kept} values; the limit is {} (use fewer frequencies or nodes, or raise max_result_values)",
            frequencies.len(),
            limits.max_result_values
        )));
    }
    let faces = wetted(model, &elements, &cavity, &mesh)?;
    let moving = wall_faces(model, &cavity, &input.moving.iter().map(|w| w.set.as_str()).collect::<Vec<_>>(), "moving walls")?;
    let lined = wall_faces(model, &cavity, &input.linings.iter().map(|l| l.set.as_str()).collect::<Vec<_>>(), "linings")?;
    let touched: BTreeSet<Vec<usize>> = faces.iter().map(Face::key).collect();
    for (set, walls) in input.moving.iter().map(|w| &w.set).zip(&moving).chain(input.linings.iter().map(|l| &l.set).zip(&lined)) {
        if let Some(f) = walls.iter().find(|f| touched.contains(&f.key())) {
            return Err(Error::Invalid(format!(
                "set `{set}`: a face of element {} is on the structure, which gives that wall its motion; moving walls and linings are the fluid's other faces",
                f.element
            )));
        }
    }

    // The structure, reduced.
    let graph = pattern(&mesh);
    let setup = Setup { model, resolved: &resolved, mesh: &mesh, step, sector: None };
    let red = reduction(&setup, true, &graph, budget(limits, &mesh, &graph, 3), &mut warnings)?;
    if red.largest_prescribed() != 0.0 {
        return Err(Error::NotSupported(
            "a prescribed motion in a harmonic step: base excitation is not supported yet; the boundary conditions of a harmonic step hold at zero"
                .into(),
        ));
    }
    if red.neq() == 0 {
        return Err(Error::Invalid(
            "every degree of freedom of the structure is held: its walls are rigid, which solve.acoustic_response solves".into(),
        ));
    }
    let (f_re, f_im) = phased_loads(model, &resolved, &mesh, step, harmonic, &red.active)?;
    let Assembled { k, m } = assemble(&mesh, &graph, Some(MassKind::default()))?;
    let m = m.ok_or_else(|| Error::Internal("mass matrix".into()))?;
    let mut dashpots = graph.zero_matrix(&mesh.layout);
    mesh.discrete.add_damping(&mut dashpots)?;
    fieldcraft_model::progress::check()?;
    let force: Vec<Complex64> = red.rhs(&f_re, &k).into_iter().zip(red.rhs(&f_im, &k)).map(|(re, im)| Complex64::new(re, im)).collect();
    let [k, m, dashpots] = red.reduce([&k, &m, &dashpots])?;
    if [&m, &dashpots].iter().any(|x| x.ptr != k.ptr || x.idx != k.idx) {
        return Err(Error::Internal("the stiffness, mass and damping patterns differ".into()));
    }

    // The fluid, over its free pressures.
    let drive = wall_drive(&cavity, &input.moving, &moving)?;
    let drive: Vec<f64> = cavity.free.iter().map(|i| drive.get(*i).copied().unwrap_or(0.0)).collect();
    if force.iter().all(|f| *f == Complex64::ZERO) && drive.iter().all(|d| *d == 0.0) {
        return Err(Error::Invalid("nothing shakes the structure or the fluid: the step needs a load, or the fluid a moving wall".into()));
    }
    let linings = Linings::new(&input.linings, &lined)?;
    let (h, q) = cavity.matrices()?;
    let (g, b) = linings.matrices(&cavity)?;
    // Σ Q_ij = ∫ (Σ N)² dV, the volume.
    let volume: f64 = q.val.iter().sum();
    let [h, q, g, b] = [h, q, g, b].map(|x| restrict(&x, &cavity.free));
    if [&q, &g, &b].iter().any(|x| x.ptr != h.ptr || x.idx != h.idx) {
        return Err(Error::Internal("the fluid's matrices differ in pattern".into()));
    }
    let mut wetted_area = 0.0;
    for f in &faces {
        wetted_area += fieldcraft_fem::heat::face_weights(&f.xyz).map_err(|e| Error::element(f.element, e))?.iter().sum::<f64>();
    }

    let largest = |a: &Csr| a.diagonal().into_iter().fold(0.0, f64::max);
    // The structure's size at the top of the sweep: one that moves without straining has its inertia alone.
    let fastest = std::f64::consts::TAU * frequencies.iter().copied().fold(0.0, f64::max);
    let kappa = largest(&k).max(fastest * fastest * largest(&m)) / largest(&h);
    let scale = (rho * kappa).sqrt();
    if !(scale.is_finite() && scale > 0.0) {
        return Err(Error::Singular("the structure has neither stiffness nor mass, or they are too large for a number".into()));
    }
    let undamped = harmonic.damping.is_undamped() && dashpots.val.iter().all(|v| *v == 0.0);
    if undamped && !input.linings.iter().any(|l| l.resistance > 0.0) {
        warnings.push("nothing takes power, so the response near a natural frequency of the structure and fluid is unbounded; give the step damping, or a wall of the fluid a lining with a resistance, for a finite peak".into());
    }
    warnings.extend(cavity.coarse(c, harmonic.stop_hz));

    let coupling = coupling(&faces, &cavity, &mesh, &red)?;
    let parts = Parts {
        k: &k,
        m: &m,
        c: &dashpots,
        h: &h,
        q: &q,
        g: &g,
        b: &b,
        coupling: &coupling,
        damping: harmonic.damping,
        sound_speed: c,
        kappa,
        scale,
    };
    let system = System::new(&parts, &cavity, &mesh, &red)?;
    drop((k, m, dashpots, h, g, b, coupling));
    let factor_error = |e: FactorError| match e {
        FactorError::Singular { column } | FactorError::NotPositiveDefinite { column } => {
            Error::Singular(format!("the coupled matrix is singular at {}", system.describe(column, &cavity, &mesh, &red)))
        }
        e => crate::cavity::factor_error(e),
    };
    // One symbolic factorization for the sweep; a complex entry is two values, so it counts twice.
    let whole = |omega: f64| {
        let a = system.matrix(omega);
        let upper = UpperColumns::from_symmetric(&a);
        (a, upper)
    };
    let symbolic = Symbolic::new(&whole(0.0).1, limits.max_factor_entries / 2).map_err(|e| match e {
        FactorError::TooLarge { entries, .. } => Error::factor_limit(entries.saturating_mul(2), limits.max_factor_entries),
        e => factor_error(e),
    })?;

    fieldcraft_model::progress::stage("Frequency", Some(frequencies.len() as f64), "");
    let mut worst = 0.0f64;
    let mut frames = Vec::with_capacity(frequencies.len());
    for (done, &frequency) in frequencies.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        let omega = std::f64::consts::TAU * frequency;
        let (a, upper) = whole(omega);
        let resonance = |at: &str| {
            Error::Singular(format!(
                "the response is unbounded at {frequency} Hz{at}, a natural frequency of the structure and fluid, or the structure can move there without straining: hold it, add damping or a lining, or move the sweep off it"
            ))
        };
        let factor = LdltFactor::<Complex64>::from_symbolic(&symbolic, &upper).map_err(|e| match e {
            FactorError::Singular { column } => resonance(&format!(" (at {})", system.describe(column, &cavity, &mesh, &red))),
            e => factor_error(e),
        })?;
        drop(upper);
        let mut x: Vec<Complex64> = system
            .order
            .iter()
            .map(|unknown| match unknown {
                Unknown::Motion(e) => force.get(*e).copied().unwrap_or(Complex64::ZERO),
                Unknown::Pressure(j) => Complex64::new(0.0, scale * drive.get(*j).copied().unwrap_or(0.0)),
            })
            .collect();
        let refined = factor.solve_refined(&a, &mut x, REFINEMENT_STEPS)?;
        drop((factor, a));
        // NaN is refused as well.
        if !(refined.backward_error <= MAX_BACKWARD_ERROR) {
            return Err(resonance(""));
        }
        worst = worst.max(refined.backward_error);

        let take = |places: &[usize], by: f64| -> Vec<Complex64> { places.iter().map(|i| x.get(*i).map_or(Complex64::ZERO, |v| v * by)).collect() };
        let (u, p) = (take(&system.motions, 1.0), take(&system.pressures, omega * scale));
        // Re(F̄ iωu) = −ω Im(F̄ u).
        let by_loads = -0.5 * omega * force.iter().zip(&u).map(|(f, u)| (f.conj() * u).im).sum::<f64>();
        let by_walls = 0.5 * p.iter().zip(&drive).map(|(p, d)| p.re * d).sum::<f64>();
        let (re, im): (Vec<f64>, Vec<f64>) = u.iter().map(|x| (x.re, x.im)).unzip();
        let (re, im) = (split(&red.expand(&re, false), &mesh).0, split(&red.expand(&im, false), &mesh).0);
        let motion: Vec<[Complex64; 3]> = re.iter().zip(&im).map(|(x, y)| [0, 1, 2].map(|k| Complex64::new(x[k], y[k]))).collect();
        let first = (mesh.labels.first().copied().unwrap_or(0), 0.0_f64);
        let furthest = mesh.labels.iter().zip(&motion).fold(first, |best, (n, u)| {
            let far = reach(u);
            if far > best.1 { (*n, far) } else { best }
        });
        let full = over_all(&cavity, &p);
        let nodes = asked
            .iter()
            .map(|(slot, place)| NodeResponse {
                displacement: slot.and_then(|s| motion.get(s)).map(|u| u.map(|x| [x.re, x.im])),
                pressure: place.and_then(|i| full.get(i)).map(|x| [x.re, x.im]),
            })
            .collect();
        frames.push(VibroacousticFrame {
            frequency,
            displacement: furthest,
            rms: rms(&q, &p, volume),
            peak: peak(&cavity.nodes, &full),
            power: by_loads + by_walls,
            damped: system.damped(omega, &x),
            absorbed: linings.absorbed(&full, rho * c, frequency)?,
            nodes,
        });
        fieldcraft_model::progress::count((done + 1) as f64);
    }
    warnings.extend(refined_warning(worst));
    Ok(VibroacousticResult {
        step: step.name.clone(),
        frames,
        volume,
        wetted_area,
        stats: Stats { dofs, equations: system.order.len(), factor_entries: symbolic.entries, lanczos_vectors: 0 },
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A motion along a line reaches its amplitude, one round a circle its radius, at any size.
    #[test]
    fn a_motion_reaches_as_far_at_any_size() {
        for size in [1e-180, 1.0, 1e180] {
            let line = [Complex64::new(3.0 * size, 0.0), Complex64::new(4.0 * size, 0.0), Complex64::ZERO];
            let circle = [Complex64::new(size, 0.0), Complex64::new(0.0, size), Complex64::ZERO];
            assert!((reach(&line) / size - 5.0).abs() < 1e-12 && (reach(&circle) / size - 1.0).abs() < 1e-12, "{size:e}");
        }
        assert_eq!(reach(&[Complex64::ZERO; 3]), 0.0);
    }

    /// The damping's power ½ω c |x|² holds for motions whose square is no number, whatever the pressure beside them.
    #[test]
    fn the_damping_takes_its_power_from_motions_of_any_size() {
        let (own, beside) = (|loss| Entry { loss, ..Entry::default() }, Entry { cross: 1.0, ..Entry::default() });
        for (size, loss) in [(1e-170, 1e200), (1.0, 3.0), (1e170, 1e-200)] {
            let system = System {
                order: vec![Unknown::Motion(0), Unknown::Pressure(0)],
                motions: vec![0],
                pressures: vec![1],
                ptr: vec![0, 2, 4],
                idx: vec![0, 1, 0, 1],
                val: vec![own(loss), beside, beside, own(0.0)],
            };
            // |x|² = 25 size², and ω = 2.
            let want = loss * size * size * 25.0;
            for pressure in [0.0, 1e300] {
                let got = system.damped(2.0, &[Complex64::new(3.0 * size, 4.0 * size), Complex64::new(pressure, 0.0)]);
                assert!((got / want - 1.0).abs() < 1e-12, "{size:e}: {got:e} against {want:e}");
            }
        }
    }
}
