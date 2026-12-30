//! Trusses, point masses, springs and dashpots in explicit dynamics.
//!
//! - **Trusses** (rod2, rod3) with lumped (HRZ) mass; an elastic one first. With nonlinear geometry a rod2
//!   is corotational: its strain is (l − L)/L from its current length l and its force acts along
//!   its current axis (Belytschko et al. 2014, §2.4 and §4.5); a rod3 then is not supported yet.
//!   Without it the internal force is K u with the kernel's stiffness ([`fieldcraft_fem::truss`]).
//!   The stress is the uniaxial tensor along the axis (the mean of the integration points'), and
//!   the critical increment comes from the kernel's frequency bound (exact for rod2: L/c).
//! - **Plastic trusses** keep a material point per integration point (one for a rod2, whose strain
//!   is uniform) and take each strain increment through the uniaxial return
//!   ([`fieldcraft_fem::plasticity::J2::update_uniaxial`]). With nonlinear geometry the strain is
//!   ln(l/L) and the section thins at constant plastic volume, see [`Rod::plastic_forces`]. The
//!   element erodes once all its points have failed.
//! - **Point masses** add to the lumped mass of their node, per direction.
//! - **Springs** add the force k (cᵀ Δu) c and **dashpots** c_d (cᵀ Δv) c, with Δu, Δv the
//!   relative motion of the ends along the unit direction c (a fixed direction; one along the line
//!   of the ends follows that line as it turns under nonlinear geometry, with the stretch
//!   l − L₀); dashpots use the velocity of the
//!   previous half increment, v^{n−½}, as the bulk viscosity does (Belytschko, Liu, Moran,
//!   Elkhodary 2014, §6.2). Spring work counts as internal energy, dashpot work as viscous
//!   (dissipated) energy.
//! - **Stable increment** of springs and dashpots, per degree of freedom: with
//!   ω² ≤ Σⱼ |Kᵢⱼ| / √(mᵢ mⱼ) (Gershgorin's bound on M^{-1/2} K M^{-1/2}, exact for one spring on
//!   one mass) and the same row sum D of the damping, the central-difference scheme with lagged
//!   damping is stable for Δt ≤ (2/ω)(√(1 + ξ²) − ξ) with ξ = D / (2ω) (Belytschko et al. 2014,
//!   §6.3), which is 2/D for a dashpot alone. Rotary inertia and rotational springs/dashpots act on
//!   beam and other rotational nodes via [`DofLayout`]; diagonal rotary inertia (`I11`, `I22`,
//!   `I33` in 3D, or `I33` in 2D planar models) is added directly to the nodal 3 × 3 rotary inertia
//!   tensor, while off-diagonal products of inertia (`I12`, `I13`, `I23`) are refused at the gate.
//!   A rotational link's bound takes the smallest eigenvalue of that tensor where it has products
//!   of inertia (a skew beam) or turns with the node's triad (nonlinear geometry), see
//!   [`crate::system::System::link_mass`]; a beam adds the springs' bound on its nodes to its own
//!   ([`Discrete::stiffness_rows`]). With nonlinear geometry (3D) a rotational spring reads the
//!   rotation vector of its node's triad, not the sum of the node's rotation increments, and the
//!   run stops with an error when that node turns past 162 degrees (a rotation vector is not
//!   continuous at a half turn); a 2D model keeps the sum, which is exact about Z.

use fieldcraft_fem::dense::Matrix;
use fieldcraft_fem::plasticity::{Flow, J2, PointState};
use fieldcraft_fem::truss::{Truss, uniaxial};
use fieldcraft_fem::{DofKind, DofLayout, DofSet};
use fieldcraft_model::{ElementKind, Resolved, ResolvedDirection};

use crate::elements::{Failure, point_failure, station_density};
use crate::system::Material;
use crate::{Error, Result};

/// A truss element.
#[derive(Debug, Clone)]
pub struct Rod {
    pub label: u32,
    /// Position in [`crate::system::System::elements`].
    pub index: usize,
    pub nodes: Vec<usize>,
    /// Global translational degree-of-freedom indices, three per node.
    pub dofs: Vec<usize>,
    pub material: usize,
    pub young: f64,
    /// Stiffness on the element's translations, node by node.
    pub stiffness: Matrix,
    /// Per integration point: the axial strain operator and the tangent.
    pub strain: Vec<(Vec<f64>, [f64; 3])>,
    /// The lumped mass per node for unit density.
    pub nodal_volume: Vec<f64>,
    /// The stable length: the critical increment is `length / wave_speed`.
    pub length: f64,
    /// E A and the rest length (a rod2's corotational force).
    pub axial: f64,
    pub rest_length: f64,
    /// The cross-sectional area at rest, and the rest length each integration point stands for.
    pub area: f64,
    pub point_lengths: Vec<f64>,
    /// The thermal strain rate α ΔT / step time ([`crate::system::System`]'s temperature loads).
    pub thermal_rate: f64,
}

/// The history of material points in uniaxial stress along an element whose material flows: a
/// truss's one point where the strain is uniform (rod2) or one per integration point (rod3), or a
/// beam's fibres.
#[derive(Debug, Clone)]
pub struct AxialHistory {
    /// Per point, its state (the axial stress first, along the current axis).
    pub points: Vec<PointState>,
    /// Per point, why it stopped carrying stress.
    pub failed: Vec<Option<Failure>>,
    /// Per point, the mechanical axial strain it has taken.
    pub strain: Vec<f64>,
    /// Work of the stress (a beam's shear and twist with it), and the plastic work, on the element.
    pub energy: f64,
    pub plastic_work: f64,
    /// A beam's [`fieldcraft_fem::beam::CorotationalResponse::elastic`] at the last evaluation.
    elastic: [[f64; 2]; 3],
    /// Whether its yield stress falls anywhere on the hardening curve.
    softens: bool,
}

/// What a plastic truss reports: its mean stress and mechanical strain tensors, and its stable length.
#[derive(Debug, Clone, Copy)]
pub struct RodResponse {
    pub stress: [f64; 6],
    pub strain: [f64; 6],
    pub length: f64,
}

/// The ends of a rod2: their translational degrees of freedom, its length and its unit axis (zero
/// when it has no length).
struct Chord {
    first: [usize; 3],
    second: [usize; 3],
    length: f64,
    axis: [f64; 3],
}

impl Chord {
    /// Pull the ends together with the axial force `n`.
    fn pull(&self, n: f64, force: &mut [f64]) {
        for k in 0..3 {
            if let Some(x) = force.get_mut(self.first[k]) {
                *x -= n * self.axis[k];
            }
            if let Some(x) = force.get_mut(self.second[k]) {
                *x += n * self.axis[k];
            }
        }
    }
}

impl AxialHistory {
    /// `None` when `material` does not flow.
    pub(crate) fn of(material: &Material, points: usize) -> Option<AxialHistory> {
        let j2 = material.j2.as_ref().filter(|j| j.flow.is_some())?;
        Some(AxialHistory::new(j2, points))
    }

    fn new(j2: &J2, points: usize) -> AxialHistory {
        AxialHistory {
            points: vec![PointState::new(j2.initial_temperature()); points],
            failed: vec![None; points],
            strain: vec![0.0; points],
            energy: 0.0,
            plastic_work: 0.0,
            elastic: [[0.0; 2]; 3],
            softens: j2.flow.as_ref().is_some_and(|f| f.steepest_fall() > 0.0),
        }
    }

    /// Add the work of a beam's shear and twist since the last evaluation to its energy.
    pub(crate) fn add_elastic_work(&mut self, now: [[f64; 2]; 3]) {
        let before = std::mem::replace(&mut self.elastic, now);
        self.energy += before.iter().zip(&now).map(|(a, b)| 0.5 * (a[0] + b[0]) * (b[1] - a[1])).sum::<f64>();
    }

    /// Bring point `k` to the axial strain `strain` and return its stress (0 once it failed).
    /// `volume` is the volume it stands for at the stress it is given; `thermal` the thermal strain when
    /// that volume follows the strain (`None`: it is the undeformed one).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn advance(
        &mut self,
        k: usize,
        mat: &Material,
        j2: &J2,
        strain: f64,
        dt: f64,
        thermal: Option<f64>,
        volume: impl Fn(f64) -> f64,
    ) -> f64 {
        let (Some(point), Some(failed), Some(taken)) = (self.points.get_mut(k), self.failed.get_mut(k), self.strain.get_mut(k)) else {
            return 0.0;
        };
        if failed.is_some() {
            return 0.0;
        }
        let de = strain - *taken;
        *taken = strain;
        let before = point.stress[0];
        // Heating runs at the current density, in the finite-strain branch only.
        let density = thermal.map_or(mat.density, |thermal| station_density(mat.density, j2.bulk, &point.stress, thermal));
        let inc = j2.update_uniaxial(point, de, dt, density);
        let after = point.stress[0];
        let volume = volume(after);
        self.energy += 0.5 * (before + after) * de * volume;
        self.plastic_work += inc.plastic_work * volume;
        *failed = point_failure(mat, point);
        if failed.is_some() {
            point.stress = [0.0; 6];
        }
        point.stress[0]
    }
}

/// What a truss is made of: Young's modulus, density and cross-sectional area.
#[derive(Debug, Clone, Copy)]
pub struct RodSection {
    pub young: f64,
    pub density: f64,
    pub area: f64,
}

impl Rod {
    /// `material` is the index in [`crate::system::System::materials`].
    pub fn new(
        label: u32,
        index: usize,
        kind: ElementKind,
        nodes: Vec<usize>,
        node_offset: &[usize],
        xyz: &[[f64; 3]],
        material: usize,
        section: RodSection,
    ) -> Result<Rod> {
        let RodSection { young, density, area } = section;
        let at = |e| Error::element(label, e);
        let t = Truss::new(kind, xyz).map_err(at)?;
        let omega2 = t.frequency_bound(young, density).map_err(at)?;
        let wave_speed = (young / density).sqrt();
        let mut dofs = Vec::with_capacity(3 * nodes.len());
        for &n in &nodes {
            let base = node_offset.get(n).copied().ok_or_else(|| Error::Internal(format!("node offset {n}")))?;
            dofs.extend((0..3).map(|d| base + d));
        }
        Ok(Rod {
            label,
            index,
            nodes,
            dofs,
            material,
            young,
            stiffness: t.stiffness(young, area).map_err(at)?,
            strain: t.strain_operator().map_err(at)?,
            nodal_volume: t.lumped_mass(1.0, area).map_err(at)?,
            length: 2.0 * wave_speed / omega2.sqrt(),
            axial: young * area,
            rest_length: t.length().map_err(at)?,
            area,
            point_lengths: t.point_lengths().map_err(at)?,
            thermal_rate: 0.0,
        })
    }

    /// The history of a truss of `material` at rest: `None` when it does not flow.
    pub fn history(&self, material: &Material) -> Option<AxialHistory> {
        AxialHistory::of(material, if self.nodes.len() == 2 { 1 } else { self.strain.len() })
    }

    /// The current axis of a rod2 (`None` for a rod3).
    fn chord(&self, xyz: &[[f64; 3]], u: &[f64]) -> Option<Chord> {
        let ([a, b], [da0, da1, da2, db0, db1, db2]) = (&self.nodes[..], &self.dofs[..]) else { return None };
        let (first, second) = ([*da0, *da1, *da2], [*db0, *db1, *db2]);
        let at = |n: usize, d: [usize; 3]| -> [f64; 3] {
            let x = xyz.get(n).copied().unwrap_or_default();
            [0, 1, 2].map(|k| x[k] + u.get(d[k]).copied().unwrap_or(0.0))
        };
        let (pa, pb) = (at(*a, first), at(*b, second));
        let d = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
        let length = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let axis = if length > 0.0 { d.map(|c| c / length) } else { [0.0; 3] };
        Some(Chord { first, second, length, axis })
    }

    /// [`Self::forces`] of a truss whose material flows, over an increment `dt` that ends at the
    /// displacements `u`.
    ///
    /// With nonlinear geometry the strain is logarithmic, ε = ln(l/L), and the section follows
    /// it: plastic flow keeps the volume, so the volume strain is the elastic σ/3K alone and
    /// a l = A L exp(σ/3K), times exp(3 ε_th) with the thermal strain. The axial force is N = σ a, whose
    /// slope along the axis is at most (E + |σ| max(1, |2ν|)) a/l, or (E + |σ| (1 + E/3K)) a/l when it
    /// softens ([`axial_slope`]), and across it σ a/l; the stable length follows that bound.
    #[allow(clippy::too_many_arguments)]
    pub fn plastic_forces(
        &self,
        xyz: &[[f64; 3]],
        u: &[f64],
        nonlinear: bool,
        thermal: f64,
        dt: f64,
        mat: &Material,
        history: &mut AxialHistory,
        force: &mut [f64],
    ) -> Result<RodResponse> {
        let j2 = mat.j2.as_ref().ok_or_else(|| Error::Internal("plastic truss material".into()))?;
        if nonlinear && let Some(chord) = self.chord(xyz, u) {
            let l = chord.length;
            if !(l > 0.0 && l.is_finite()) {
                return Err(Error::Unstable(format!("element {}: the truss has no length left", self.label)));
            }
            let e = libm::log(l / self.rest_length) - thermal;
            let volume = |s: f64| self.area * self.rest_length * libm::exp(s / (3.0 * j2.bulk) + 3.0 * thermal);
            let s = history.advance(0, mat, j2, e, dt, Some(thermal), volume);
            let area = volume(s) / l;
            chord.pull(s * area, force);
            let stiffening = axial_slope(self.young, j2.bulk, s, history.softens) * area / l / (self.axial / self.rest_length);
            return Ok(RodResponse {
                stress: uniaxial(s, chord.axis, 1.0),
                strain: uniaxial(e, chord.axis, 2.0),
                length: self.length / stiffening.sqrt(),
            });
        }
        let mut ue = [0.0; MAX_DOFS];
        for (x, d) in ue.iter_mut().zip(self.dofs()) {
            *x = u.get(d).copied().unwrap_or(0.0);
        }
        let (mut stress, mut strain) = ([0.0; 6], [0.0; 6]);
        // A rod2's strain is the same at both of its integration points: one stands for the length.
        let count = history.points.len();
        for (k, ((row, t), part)) in self.strain.iter().zip(&self.point_lengths).take(count).enumerate() {
            let length = if count == 1 { self.rest_length } else { *part };
            let e = row.iter().zip(&ue).map(|(a, b)| a * b).sum::<f64>() - thermal;
            let volume = self.area * length;
            let s = history.advance(k, mat, j2, e, dt, None, |_| volume);
            for (b, d) in row.iter().zip(self.dofs()) {
                if let Some(x) = force.get_mut(d) {
                    *x += s * volume * b;
                }
            }
            let share = 1.0 / count as f64;
            for (i, (a, b)) in uniaxial(s, *t, 1.0).iter().zip(uniaxial(e, *t, 2.0)).enumerate() {
                stress[i] += share * a;
                strain[i] += share * b;
            }
        }
        Ok(RodResponse { stress, strain, length: self.length })
    }

    /// The element's degrees of freedom, node by node.
    pub fn dofs(&self) -> impl Iterator<Item = usize> + '_ {
        self.dofs.iter().copied()
    }

    /// Add its internal force into `force` and return the element's mean stress and strain
    /// tensors: corotational for a rod2 with nonlinear geometry (`xyz` the rest positions of the
    /// system's nodes), K u otherwise. The thermal strain `thermal` is taken off the axial strain;
    /// the strain returned is the mechanical one.
    pub fn forces(&self, xyz: &[[f64; 3]], u: &[f64], nonlinear: bool, thermal: f64, force: &mut [f64]) -> ([f64; 6], [f64; 6]) {
        if nonlinear && let Some(chord) = self.chord(xyz, u) {
            let e = (chord.length - self.rest_length) / self.rest_length - thermal;
            chord.pull(self.axial * e, force);
            return (uniaxial(self.young * e, chord.axis, 1.0), uniaxial(e, chord.axis, 2.0));
        }
        // At most three nodes of three translations: the element vectors live on the stack.
        let n = self.stiffness.n.min(MAX_DOFS);
        let mut ue = [0.0; MAX_DOFS];
        for (x, d) in ue.iter_mut().zip(self.dofs()) {
            *x = u.get(d).copied().unwrap_or(0.0);
        }
        for (i, d) in self.dofs().enumerate().take(n) {
            let f: f64 = (0..n).map(|j| self.stiffness.get(i, j) * ue[j]).sum();
            if let Some(x) = force.get_mut(d) {
                *x += f;
            }
        }
        let (mut stress, mut strain) = ([0.0; 6], [0.0; 6]);
        let share = 1.0 / self.strain.len().max(1) as f64;
        for ((row, t), part) in self.strain.iter().zip(&self.point_lengths) {
            // The equivalent nodal forces of the thermal strain, ∫ Bᵀ E A ε_th ds.
            for (b, d) in row.iter().zip(self.dofs()) {
                if let Some(x) = force.get_mut(d) {
                    *x -= self.axial * thermal * part * b;
                }
            }
            let e = row.iter().zip(&ue).map(|(a, b)| a * b).sum::<f64>() - thermal;
            for (k, (s, x)) in uniaxial(self.young * e, *t, 1.0).iter().zip(uniaxial(e, *t, 2.0)).enumerate() {
                stress[k] += share * s;
                strain[k] += share * x;
            }
        }
        (stress, strain)
    }
}

/// The stable increment (2/ω)(√(1 + ξ²) − ξ), ξ = D / (2ω), of central differences with lagged damping on
/// a squared frequency bound `omega2` and a damping row sum `damping` (2/ω without damping).
pub fn damped_increment(omega2: f64, damping: f64) -> f64 {
    let w = omega2.sqrt();
    let xi = damping / (2.0 * w);
    (2.0 / w) * ((1.0 + xi * xi).sqrt() - xi)
}

/// Degrees of freedom of the largest truss (rod3: three nodes of three translations).
const MAX_DOFS: usize = 9;

/// A spring or dashpot on degrees of freedom: the elongation is Σ c u(second) − Σ c u(first).
#[derive(Debug, Clone)]
pub struct Link {
    pub name: String,
    pub dashpot: bool,
    /// (degree of freedom, coefficient) with the first end's coefficients negated.
    pub terms: Vec<(usize, f64)>,
    pub value: f64,
    /// For one along the line of its ends: the two nodes, their translational DOFs, and rest distance.
    pub line: Option<(usize, usize, [usize; 3], [usize; 3], f64)>,
}

impl Link {
    fn stretch(&self, x: &[f64]) -> f64 {
        self.terms.iter().map(|(d, c)| c * x.get(*d).copied().unwrap_or(0.0)).sum()
    }

    /// Add its internal force (spring on `u`, dashpot on `v`; `xyz` the rest positions of the
    /// system's nodes, for a line that turns under nonlinear geometry).
    pub fn forces(&self, xyz: &[[f64; 3]], u: &[f64], v: &[f64], nonlinear: bool, stiffness: &mut [f64], viscous: &mut [f64]) {
        if nonlinear && let Some((a, b, da, db, rest)) = self.line {
            let at = |dofs: [usize; 3], x: &[f64]| -> [f64; 3] { [0, 1, 2].map(|k| x.get(dofs[k]).copied().unwrap_or(0.0)) };
            let pos = |n: usize, dofs: [usize; 3]| {
                let (p, d) = (xyz.get(n).copied().unwrap_or_default(), at(dofs, u));
                [p[0] + d[0], p[1] + d[1], p[2] + d[2]]
            };
            let (pa, pb) = (pos(a, da), pos(b, db));
            let d = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
            let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            let t = if l > 0.0 { d.map(|c| c / l) } else { [0.0; 3] };
            let (va, vb) = (at(da, v), at(db, v));
            let s = if self.dashpot { self.value * (0..3).map(|k| t[k] * (vb[k] - va[k])).sum::<f64>() } else { self.value * (l - rest) };
            let out = if self.dashpot { viscous } else { stiffness };
            for k in 0..3 {
                if let Some(x) = out.get_mut(da[k]) {
                    *x -= s * t[k];
                }
                if let Some(x) = out.get_mut(db[k]) {
                    *x += s * t[k];
                }
            }
            return;
        }
        let (x, out) = if self.dashpot { (v, viscous) } else { (u, stiffness) };
        let s = self.value * self.stretch(x);
        for (d, c) in &self.terms {
            if let Some(f) = out.get_mut(*d) {
                *f += s * c;
            }
        }
    }
}

/// Springs, dashpots and point masses of a model on the explicit system's nodes.
#[derive(Debug, Clone, Default)]
pub struct Discrete {
    pub links: Vec<Link>,
    /// Point mass per degree of freedom.
    pub mass: Vec<f64>,
    /// The nodes (sorted) with a rotational spring (not a dashpot): under nonlinear geometry the
    /// spring reads the orientation of its node's triad, not the sum of the node's rotation increments.
    pub rotational_spring_nodes: Vec<usize>,
}

impl Discrete {
    /// `node` maps a label to its node index, `xyz` gives the nodes' rest positions.
    pub fn new(
        resolved: &Resolved,
        layout: &DofLayout,
        node_offset: &[usize],
        xyz: &[[f64; 3]],
        planar: bool,
        node: impl Fn(u32) -> Option<usize>,
    ) -> Result<Discrete> {
        let off = |what: &str, name: &str, label: u32| {
            Error::NotSupported(format!(
                "{what} `{name}` at node {label}: explicit dynamics takes discrete elements on mesh nodes (not reference points) so far"
            ))
        };
        let mut out = Discrete { links: Vec::new(), mass: vec![0.0; layout.dofs()], rotational_spring_nodes: Vec::new() };
        for m in &resolved.masses {
            let n = node(m.node);
            if m.inertia.iter().any(|c| *c != 0.0) {
                let Some(n) = n else {
                    return Err(Error::NotSupported(format!(
                        "rotary inertia (point mass `{}`) at node {}: explicit dynamics requires rotational degrees of freedom",
                        m.name, m.node
                    )));
                };
                let kinds = layout.kinds(n);
                let has_all_rot = !planar && kinds.includes(DofSet::ROTATIONS);
                let is_planar_rot = kinds.contains(DofKind::Rz) && (planar || (!kinds.contains(DofKind::Rx) && !kinds.contains(DofKind::Ry)));
                if !has_all_rot && !is_planar_rot {
                    return Err(Error::NotSupported(format!(
                        "rotary inertia (point mass `{}`) at node {}: explicit dynamics requires rotational degrees of freedom",
                        m.name, m.node
                    )));
                }
                if m.inertia[3..].iter().any(|c| *c != 0.0) {
                    return Err(Error::NotSupported(format!(
                        "off-diagonal rotary inertia (point mass `{}`): explicit rotational integration takes diagonal nodal inertia only",
                        m.name
                    )));
                }
                if is_planar_rot {
                    if let Some(d) = layout.dof(n, DofKind::Rz)
                        && let Some(x) = out.mass.get_mut(d)
                    {
                        *x += m.inertia[2];
                    }
                } else {
                    for (axis, kind) in [DofKind::Rx, DofKind::Ry, DofKind::Rz].into_iter().enumerate() {
                        if let Some(d) = layout.dof(n, kind)
                            && let Some(x) = out.mass.get_mut(d)
                        {
                            *x += m.inertia[axis];
                        }
                    }
                }
            }
            let n = n.ok_or_else(|| off("point mass", &m.name, m.node))?;
            let base = node_offset.get(n).copied().ok_or_else(|| Error::Internal(format!("node offset {n}")))?;
            for d in 0..3 {
                if let Some(x) = out.mass.get_mut(base + d) {
                    *x += m.mass[d];
                }
            }
        }
        for s in &resolved.springs {
            let what = s.kind();
            let c = s.direction.coefficients();
            let mut terms = Vec::new();
            let mut ends = Vec::new();
            for (label, sign) in std::iter::once((s.first, -1.0)).chain(s.second.map(|b| (b, 1.0))) {
                let n = node(label).ok_or_else(|| off(what, &s.name, label))?;
                if s.direction.is_rotational() {
                    let kinds = layout.kinds(n);
                    if !kinds.contains(DofKind::Rx) && !kinds.contains(DofKind::Ry) && !kinds.contains(DofKind::Rz) {
                        return Err(Error::NotSupported(format!(
                            "rotational {what} (`{}`): node {label} has no rotational degrees of freedom",
                            s.name
                        )));
                    }
                }
                ends.push(n);
                for (dir, coef) in c.iter().enumerate() {
                    if *coef == 0.0 {
                        continue;
                    }
                    let kind =
                        DofKind::from_direction(dir).ok_or_else(|| Error::NotSupported(format!("{what} (`{}`): unsupported direction", s.name)))?;
                    if planar && matches!(kind, DofKind::Rx | DofKind::Ry) {
                        return Err(Error::NotSupported(format!(
                            "rotational {what} (`{}`): in a 2D model only the rotation about Z is active, not {} at node {label}",
                            s.name,
                            kind.describe()
                        )));
                    }
                    let dof = layout.dof(n, kind).ok_or_else(|| {
                        Error::NotSupported(format!(
                            "rotational {what} (`{}`): degree of freedom {} is inactive at node {label}",
                            s.name,
                            kind.describe()
                        ))
                    })?;
                    terms.push((dof, sign * *coef));
                }
            }
            let line = match (s.direction, ends.as_slice()) {
                (ResolvedDirection::Line(_), [a, b]) => {
                    let (pa, pb) = (xyz.get(*a).copied().unwrap_or_default(), xyz.get(*b).copied().unwrap_or_default());
                    let oa = node_offset.get(*a).copied().ok_or_else(|| Error::Internal(format!("node offset {a}")))?;
                    let ob = node_offset.get(*b).copied().ok_or_else(|| Error::Internal(format!("node offset {b}")))?;
                    let da = [oa, oa + 1, oa + 2];
                    let db = [ob, ob + 1, ob + 2];
                    Some((*a, *b, da, db, ((pb[0] - pa[0]).powi(2) + (pb[1] - pa[1]).powi(2) + (pb[2] - pa[2]).powi(2)).sqrt()))
                }
                _ => None,
            };
            if s.direction.is_rotational() && !s.dashpot {
                out.rotational_spring_nodes.extend(ends.iter().copied());
            }
            out.links.push(Link { name: s.name.clone(), dashpot: s.dashpot, terms, value: s.value, line });
        }
        out.rotational_spring_nodes.sort_unstable();
        out.rotational_spring_nodes.dedup();
        Ok(out)
    }

    /// Per degree of freedom: the stiffness and damping row sums `Σⱼ |Kᵢⱼ| / √(mᵢ mⱼ)` (Gershgorin's
    /// bound on M^{-1/2} K M^{-1/2}) and the first link that touches it. A link along its turning
    /// line (`nonlinear`) is bounded for every direction it may take.
    fn rows(&self, mass: &[f64], nonlinear: bool) -> (Vec<f64>, Vec<f64>, Vec<Option<usize>>) {
        let mut stiff = vec![0.0; mass.len()];
        let mut damp = vec![0.0; mass.len()];
        let mut owner: Vec<Option<usize>> = vec![None; mass.len()];
        for (k, l) in self.links.iter().enumerate() {
            let rows = if l.dashpot { &mut damp } else { &mut stiff };
            let turning: Vec<(usize, f64)>;
            let terms = match l.line {
                Some((_, _, da, db, _)) if nonlinear => {
                    turning = (0..3).map(|d| (da[d], -1.0)).chain((0..3).map(|d| (db[d], 1.0))).collect();
                    &turning
                }
                _ => &l.terms,
            };
            for (i, ci) in terms {
                let mi = mass.get(*i).copied().unwrap_or(0.0);
                let sum: f64 = terms.iter().map(|(j, cj)| (l.value * ci * cj).abs() / (mi * mass.get(*j).copied().unwrap_or(0.0)).sqrt()).sum();
                if let Some(r) = rows.get_mut(*i) {
                    *r += sum;
                }
                if let Some(o) = owner.get_mut(*i) {
                    o.get_or_insert(k);
                }
            }
        }
        (stiff, damp, owner)
    }

    /// The squared frequency bound ω² of the springs and the damping row sum D of the dashpots at
    /// each degree of freedom, on the masses `mass` (see [`Discrete::critical_increment`]). A beam
    /// whose nodes carry springs adds ω² to its own bound: both act on the same degrees of freedom,
    /// so the largest squared frequency of the pair is at most the sum of theirs; D damps the
    /// pair's step as it damps a link's.
    pub fn link_rows(&self, mass: &[f64], nonlinear: bool) -> (Vec<f64>, Vec<f64>) {
        let (stiff, damp, _) = self.rows(mass, nonlinear);
        (stiff, damp)
    }

    /// The smallest stable increment of the springs and dashpots on the lumped mass `mass` (per
    /// degree of freedom), and the name of a link at the degree of freedom that sets it. A link
    /// along its turning line (`nonlinear`) is bounded for every direction it may take.
    pub fn critical_increment(&self, mass: &[f64], nonlinear: bool) -> Option<(f64, String)> {
        let (stiff, damp, owner) = self.rows(mass, nonlinear);
        let mut best: Option<(f64, usize)> = None;
        for (i, (w2, d)) in stiff.iter().zip(&damp).enumerate() {
            let dt = match (*w2 > 0.0, *d > 0.0) {
                (false, false) => continue,
                (false, true) => 2.0 / d,
                (true, _) => damped_increment(*w2, *d),
            };
            if best.is_none_or(|(b, _)| dt < b) {
                best = Some((dt, i));
            }
        }
        let (dt, i) = best?;
        let name = owner.get(i).copied().flatten().and_then(|k| self.links.get(k)).map(|l| l.name.clone()).unwrap_or_default();
        Some((dt, name))
    }
}

/// A bound on the slope of the axial force N = σ A L exp(σ/3K)/l of a truss at the stress `s` and a fixed temperature, over
/// a/l. With the tangent E_t = dσ/dε, 0 ≤ E_t ≤ E, the slope is E_t (1 + σ/3K) − σ: −σ when the truss
/// flows perfectly and E − 2νσ when it is elastic (E/3K = 1 − 2ν), and in between for the others.
/// One that `softens`, no faster than [`softens_too_fast`] allows, has −E ≤ E_t: the slope may
/// also be −E (1 + σ/3K) − σ.
fn axial_slope(young: f64, bulk: f64, s: f64, softens: bool) -> f64 {
    let ratio = young / (3.0 * bulk);
    young + s.abs() * if softens { 1.0 + ratio } else { (1.0 - ratio).abs().max(1.0) }
}

/// Whether the yield stress of a truss falls faster than E/2 with plastic strain. Its tangent E h/(E + h), h the
/// slope, is then below −E, without bound as h nears −E, and past it the stress no longer follows from the strain.
pub(crate) fn softens_too_fast(flow: &Flow, young: f64) -> bool {
    !(flow.steepest_fall() <= 0.5 * young)
}

#[cfg(test)]
mod tests {
    use super::{Flow, axial_slope, softens_too_fast};

    /// The bound holds for the slope of the elastic force, taken by differences, over the range of
    /// Poisson's ratio, and E + |σ| would not for ν < −1/2 in tension.
    #[test]
    fn the_slope_of_an_elastic_truss_stays_under_its_bound() {
        let young = 1.0e4;
        let mut beyond = 0;
        for poisson in [-0.9, -0.7, -0.5, -0.2, 0.0, 0.3, 0.49] {
            let bulk = young / (3.0 * (1.0 - 2.0 * poisson));
            for strain in [-0.05, -0.01, 0.01, 0.05] {
                // Per undeformed area; the current one over it is exp(σ/3K − ε).
                let area = |e: f64| libm::exp(young * e / (3.0 * bulk) - e);
                let force = |e: f64| young * e * area(e);
                let h = 1e-5;
                let slope = (force(strain + h) - force(strain - h)) / (2.0 * h) / area(strain);
                let stress = young * strain;
                assert!((slope - (young - 2.0 * poisson * stress)).abs() < 1e-6 * young, "{poisson}, {strain}: {slope}");
                assert!(slope.abs() <= axial_slope(young, bulk, stress, false) * (1.0 + 1e-6), "{poisson}, {strain}: {slope}");
                beyond += usize::from(slope > (young + stress.abs()) * (1.0 + 1e-6));
            }
        }
        // ν = −0.9 and −0.7, at both tensile strains.
        assert_eq!(beyond, 4);
    }

    /// The bound of a softening truss holds down to the steepest table taken, whose tangent is −E.
    #[test]
    fn the_slope_of_a_softening_truss_stays_under_its_bound() {
        let young = 1.0e4;
        let table = |h: f64| Flow::Table(vec![(0.0, 1000.0), (0.01, 1000.0 + 0.01 * h)]);
        assert!(!softens_too_fast(&table(500.0), young) && !softens_too_fast(&table(-0.49 * young), young));
        assert!(softens_too_fast(&table(-0.51 * young), young) && softens_too_fast(&table(-9.0 * young), young));
        for poisson in [-0.9, 0.0, 0.3, 0.49] {
            let bulk = young / (3.0 * (1.0 - 2.0 * poisson));
            for h in [-0.1, -0.3, -0.5].map(|share| share * young) {
                let tangent = young * h / (young + h);
                for stress in [-900.0, 900.0] {
                    let slope: f64 = tangent * (1.0 + stress / (3.0 * bulk)) - stress;
                    assert!(slope.abs() <= axial_slope(young, bulk, stress, true) * (1.0 + 1e-12), "{poisson}, {h}, {stress}: {slope}");
                }
            }
        }
    }
}
