//! Trusses, point masses, springs and dashpots in explicit dynamics.
//!
//! - **Trusses** (rod2, rod3), elastic, with lumped (HRZ) mass. With nonlinear geometry a rod2
//!   is corotational: its strain is (l − L)/L from its current length l and its force acts along
//!   its current axis (Belytschko et al. 2014, §2.4 and §4.5); a rod3 then is not supported yet.
//!   Without it the internal force is K u with the kernel's stiffness ([`fieldcraft_fem::truss`]).
//!   The stress is the uniaxial tensor along the axis (the mean of the integration points'), and
//!   the critical increment comes from the kernel's frequency bound (exact for rod2: L/c).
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
use fieldcraft_fem::rotation::Mat3;
use fieldcraft_fem::truss::{Truss, uniaxial};
use fieldcraft_fem::{DofKind, DofLayout, DofSet};
use fieldcraft_model::{ElementKind, Resolved, ResolvedDirection};

use crate::rigid::{RigidSystem, dot3, inertia_mat3};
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
    /// Whether all nodes of this truss belong to a single rigid body (skipped from internal forces and Δt).
    pub rigid: bool,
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
            rigid: false,
        })
    }

    /// The element's degrees of freedom, node by node.
    pub fn dofs(&self) -> impl Iterator<Item = usize> + '_ {
        self.dofs.iter().copied()
    }

    /// Add its internal force into `force` and return the element's mean stress and strain
    /// tensors: corotational for a rod2 with nonlinear geometry (`xyz` the rest positions of the
    /// system's nodes), K u otherwise.
    pub fn forces(&self, xyz: &[[f64; 3]], u: &[f64], nonlinear: bool, force: &mut [f64]) -> ([f64; 6], [f64; 6]) {
        if nonlinear
            && let [a, b] = self.nodes[..]
            && let [da0, da1, da2, db0, db1, db2] = self.dofs[..]
        {
            let da = [da0, da1, da2];
            let db = [db0, db1, db2];
            let at = |n: usize, d: [usize; 3]| -> [f64; 3] {
                let x = xyz.get(n).copied().unwrap_or_default();
                [0, 1, 2].map(|k| x[k] + u.get(d[k]).copied().unwrap_or(0.0))
            };
            let (pa, pb) = (at(a, da), at(b, db));
            let d = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
            let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            let t = if l > 0.0 { d.map(|c| c / l) } else { [0.0; 3] };
            let e = (l - self.rest_length) / self.rest_length;
            let n = self.axial * e;
            for k in 0..3 {
                if let Some(x) = force.get_mut(da[k]) {
                    *x -= n * t[k];
                }
                if let Some(x) = force.get_mut(db[k]) {
                    *x += n * t[k];
                }
            }
            return (uniaxial(self.young * e, t, 1.0), uniaxial(e, t, 2.0));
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
        for (row, t) in &self.strain {
            let e: f64 = row.iter().zip(&ue).map(|(a, b)| a * b).sum();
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

/// Where one term of a spring or dashpot acts: a mesh DOF or a coupled rigid body's RP DOF `0..6`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LinkDof {
    Mesh(usize),
    Rigid { body: usize, dof: usize },
}

/// One end of a line spring or dashpot: a mesh node or a coupled rigid body's reference point.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LinkEnd {
    Mesh { node: usize, dofs: [usize; 3] },
    Rigid(usize),
}

/// A spring or dashpot on degrees of freedom: the elongation is Σ c u(second) − Σ c u(first).
#[derive(Debug, Clone)]
pub struct Link {
    pub name: String,
    pub dashpot: bool,
    pub rotational: bool,
    /// (degree of freedom, coefficient) with the first end's coefficients negated.
    pub terms: Vec<(LinkDof, f64)>,
    /// The one or two ends of this link (for rigid-body compliance bounds).
    pub ends: Vec<LinkEnd>,
    pub value: f64,
    /// For one along the line of its ends: the two ends and rest distance.
    pub line: Option<(LinkEnd, LinkEnd, f64)>,
}

impl Link {
    fn read_dof(d: LinkDof, mesh: &[f64], rigid: &[[f64; 6]]) -> f64 {
        match d {
            LinkDof::Mesh(i) => mesh.get(i).copied().unwrap_or(0.0),
            LinkDof::Rigid { body, dof } => rigid.get(body).and_then(|r| r.get(dof)).copied().unwrap_or(0.0),
        }
    }

    fn add_dof(d: LinkDof, val: f64, mesh: &mut [f64], rigid: &mut [[f64; 6]]) {
        match d {
            LinkDof::Mesh(i) => {
                if let Some(f) = mesh.get_mut(i) {
                    *f += val;
                }
            }
            LinkDof::Rigid { body, dof } => {
                if let Some(f) = rigid.get_mut(body).and_then(|r| r.get_mut(dof)) {
                    *f += val;
                }
            }
        }
    }

    fn stretch(&self, mesh: &[f64], rigid: &[[f64; 6]]) -> f64 {
        self.terms.iter().map(|(d, c)| c * Self::read_dof(*d, mesh, rigid)).sum()
    }

    /// Add its internal force (spring on `u`, dashpot on `v`; `xyz` the rest positions of the
    /// system's nodes, for a line that turns under nonlinear geometry).
    pub fn forces(
        &self,
        xyz: &[[f64; 3]],
        rigid_sys: &RigidSystem,
        u: &[f64],
        v: &[f64],
        rigid_u: &[[f64; 6]],
        rigid_v: &[[f64; 6]],
        nonlinear: bool,
        stiffness: &mut [f64],
        viscous: &mut [f64],
        rigid_stiff: &mut [[f64; 6]],
        rigid_visc: &mut [[f64; 6]],
    ) {
        if nonlinear && let Some((a, b, rest)) = self.line {
            let end_pos = |end: LinkEnd| -> [f64; 3] {
                match end {
                    LinkEnd::Mesh { node, dofs } => {
                        let p = xyz.get(node).copied().unwrap_or_default();
                        [0, 1, 2].map(|k| p[k] + u.get(dofs[k]).copied().unwrap_or(0.0))
                    }
                    LinkEnd::Rigid(bi) => {
                        let p = rigid_sys.bodies.get(bi).map_or([0.0; 3], |b| b.rp_xyz);
                        let du = rigid_u.get(bi).copied().unwrap_or([0.0; 6]);
                        [0, 1, 2].map(|k| p[k] + du[k])
                    }
                }
            };
            let end_vel = |end: LinkEnd| -> [f64; 3] {
                match end {
                    LinkEnd::Mesh { dofs, .. } => [0, 1, 2].map(|k| v.get(dofs[k]).copied().unwrap_or(0.0)),
                    LinkEnd::Rigid(bi) => {
                        let dv = rigid_v.get(bi).copied().unwrap_or([0.0; 6]);
                        [dv[0], dv[1], dv[2]]
                    }
                }
            };
            let (pa, pb) = (end_pos(a), end_pos(b));
            let d = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
            let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            let t = if l > 0.0 { d.map(|c| c / l) } else { [0.0; 3] };
            let (va, vb) = (end_vel(a), end_vel(b));
            let s = if self.dashpot { self.value * (0..3).map(|k| t[k] * (vb[k] - va[k])).sum::<f64>() } else { self.value * (l - rest) };
            let (out_m, out_r) = if self.dashpot { (viscous, rigid_visc) } else { (stiffness, rigid_stiff) };
            let mut scatter = |end: LinkEnd, sign: f64| match end {
                LinkEnd::Mesh { dofs, .. } => {
                    for k in 0..3 {
                        if let Some(x) = out_m.get_mut(dofs[k]) {
                            *x += sign * s * t[k];
                        }
                    }
                }
                LinkEnd::Rigid(bi) => {
                    if let Some(r) = out_r.get_mut(bi) {
                        for k in 0..3 {
                            r[k] += sign * s * t[k];
                        }
                    }
                }
            };
            scatter(a, -1.0);
            scatter(b, 1.0);
            return;
        }
        let (xm, xr, out_m, out_r) = if self.dashpot { (v, rigid_v, viscous, rigid_visc) } else { (u, rigid_u, stiffness, rigid_stiff) };
        let s = self.value * self.stretch(xm, xr);
        for (d, c) in &self.terms {
            Self::add_dof(*d, s * c, out_m, out_r);
        }
    }
}

/// Springs, dashpots and point masses of a model on the explicit system's nodes and coupled
/// reference points.
#[derive(Debug, Clone, Default)]
pub struct Discrete {
    pub links: Vec<Link>,
    /// Point mass per mesh degree of freedom.
    pub mass: Vec<f64>,
    /// Point masses on coupled reference points: `(body_index, isotropic_mass, inertia_mat3)`.
    pub rp_masses: Vec<(usize, f64, Mat3)>,
    /// Mesh nodes (sorted) with a rotational spring (not a dashpot): under nonlinear geometry the
    /// spring reads the orientation of its node's triad, not the sum of the node's rotation increments.
    pub rotational_spring_nodes: Vec<usize>,
    /// Coupled rigid bodies (sorted) carrying a rotational spring directly on their reference point.
    pub rotational_spring_bodies: Vec<usize>,
}

impl Discrete {
    /// `node` maps a label to its mesh node index, `xyz` gives the mesh nodes' rest positions, and
    /// `rigid` holds the coupled reference points.
    pub fn new(
        resolved: &Resolved,
        layout: &DofLayout,
        node_offset: &[usize],
        xyz: &[[f64; 3]],
        rigid: &RigidSystem,
        planar: bool,
        node: impl Fn(u32) -> Option<usize>,
    ) -> Result<Discrete> {
        let off = |what: &str, name: &str, label: u32| {
            Error::NotSupported(format!(
                "{what} `{name}` at node {label}: explicit dynamics takes discrete elements on mesh nodes or coupled reference points only"
            ))
        };
        let mut out = Discrete {
            links: Vec::new(),
            mass: vec![0.0; layout.dofs()],
            rp_masses: Vec::new(),
            rotational_spring_nodes: Vec::new(),
            rotational_spring_bodies: Vec::new(),
        };
        for m in &resolved.masses {
            if let Some(bi) = rigid.body_by_label(m.node) {
                if m.mass[0] != m.mass[1] || m.mass[1] != m.mass[2] {
                    let rp_name = rigid.bodies.get(bi).map_or("", |b| b.name.as_str());
                    return Err(Error::NotSupported(format!(
                        "anisotropic translational point mass `{}` on coupled reference point `{rp_name}`: explicit rigid bodies require isotropic translational mass",
                        m.name
                    )));
                }
                out.rp_masses.push((bi, m.mass[0], inertia_mat3(m.inertia)));
                continue;
            }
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
                if let Some(bi) = rigid.body_by_label(label) {
                    for (dir, coef) in c.iter().enumerate() {
                        if *coef == 0.0 {
                            continue;
                        }
                        if planar && matches!(dir, 2..=4) {
                            let kind_desc = DofKind::from_direction(dir).map_or("out-of-plane", DofKind::describe);
                            return Err(Error::NotSupported(format!(
                                "{what} (`{}`): in a 2D model {kind_desc} is inactive on reference point `{}`",
                                s.name,
                                rigid.bodies.get(bi).map_or("", |b| b.name.as_str())
                            )));
                        }
                        terms.push((LinkDof::Rigid { body: bi, dof: dir }, sign * *coef));
                    }
                    ends.push(LinkEnd::Rigid(bi));
                    if s.direction.is_rotational() && !s.dashpot {
                        out.rotational_spring_bodies.push(bi);
                    }
                    continue;
                }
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
                let on = node_offset.get(n).copied().ok_or_else(|| Error::Internal(format!("node offset {n}")))?;
                ends.push(LinkEnd::Mesh { node: n, dofs: [on, on + 1, on + 2] });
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
                    terms.push((LinkDof::Mesh(dof), sign * *coef));
                }
                if s.direction.is_rotational() && !s.dashpot {
                    out.rotational_spring_nodes.push(n);
                }
            }
            let line = match (s.direction, ends.as_slice()) {
                (ResolvedDirection::Line(_), [a, b]) => {
                    let pos = |end: LinkEnd| match end {
                        LinkEnd::Mesh { node, .. } => xyz.get(node).copied().unwrap_or_default(),
                        LinkEnd::Rigid(bi) => rigid.bodies.get(bi).map_or([0.0; 3], |b| b.rp_xyz),
                    };
                    let (pa, pb) = (pos(*a), pos(*b));
                    Some((*a, *b, ((pb[0] - pa[0]).powi(2) + (pb[1] - pa[1]).powi(2) + (pb[2] - pa[2]).powi(2)).sqrt()))
                }
                _ => None,
            };
            out.links.push(Link {
                name: s.name.clone(),
                dashpot: s.dashpot,
                rotational: s.direction.is_rotational(),
                terms,
                ends,
                value: s.value,
                line,
            });
        }
        out.rotational_spring_nodes.sort_unstable();
        out.rotational_spring_nodes.dedup();
        out.rotational_spring_bodies.sort_unstable();
        out.rotational_spring_bodies.dedup();
        Ok(out)
    }

    /// Effective translational compliance of a point at `lever_from_com = X − X_c` on rigid body `bi`.
    /// When `fixed_pivot` is active, the pivot `X_r` is prescribed so motion is pure rotation about
    /// `X_r` with lever `X − X_r = lever_from_com − rp_lever` and inertia `J_pivot`.
    fn rigid_trans_compliance(rigid: &RigidSystem, bi: usize, lever_from_com: [f64; 3], planar: bool) -> f64 {
        let Some(b) = rigid.bodies.get(bi) else { return 0.0 };
        if b.fixed_pivot.is_some() {
            let pivot_lever = [0, 1, 2].map(|k| lever_from_com[k] - b.rp_lever[k]);
            b.min_rot_inertia(planar).map_or(0.0, |j| dot3(pivot_lever, pivot_lever) / j)
        } else {
            let ct = if b.mass > 0.0 { 1.0 / b.mass } else { 0.0 };
            let cr = b.min_rot_inertia(planar).map_or(0.0, |j| dot3(lever_from_com, lever_from_com) / j);
            ct + cr
        }
    }

    /// Effective compliance `1/m_eff` of one link term, plus `Some(body_idx)` when the term acts on a rigid body.
    fn term_compliance(dof: LinkDof, mass: &[f64], layout: &DofLayout, rigid: &RigidSystem, planar: bool) -> (Option<usize>, f64) {
        let rigid_rot = |bi: usize| -> f64 { rigid.bodies.get(bi).and_then(|b| b.min_rot_inertia(planar)).map_or(0.0, |j| 1.0 / j) };
        match dof {
            LinkDof::Rigid { body, dof } => {
                let c = if dof < 3 {
                    let lever = rigid.bodies.get(body).map_or([0.0; 3], |b| b.rp_lever);
                    Self::rigid_trans_compliance(rigid, body, lever, planar)
                } else {
                    rigid_rot(body)
                };
                (Some(body), c)
            }
            LinkDof::Mesh(d) => {
                if let Some((node, kind)) = layout.locate(d)
                    && let Some((bi, rot_coupled)) = rigid.slave_body(node)
                {
                    let is_rot = matches!(kind, DofKind::Rx | DofKind::Ry | DofKind::Rz);
                    if !is_rot {
                        let lever = rigid
                            .bodies
                            .get(bi)
                            .and_then(|b| b.slaves.binary_search_by_key(&node, |s| s.node).ok().and_then(|i| b.slaves.get(i)))
                            .map_or([0.0; 3], |s| s.lever);
                        return (Some(bi), Self::rigid_trans_compliance(rigid, bi, lever, planar));
                    }
                    if rot_coupled {
                        return (Some(bi), rigid_rot(bi));
                    }
                }
                let m = mass.get(d).copied().unwrap_or(0.0);
                (None, if m > 0.0 && m.is_finite() { 1.0 / m } else { 0.0 })
            }
        }
    }

    /// Effective compliance of one end of a link (used for orientation-independent rigid-body bounds).
    fn end_compliance(end: LinkEnd, rotational: bool, mass: &[f64], layout: &DofLayout, rigid: &RigidSystem, planar: bool) -> (Option<usize>, f64) {
        let rigid_rot = |bi: usize| -> f64 { rigid.bodies.get(bi).and_then(|b| b.min_rot_inertia(planar)).map_or(0.0, |j| 1.0 / j) };
        match end {
            LinkEnd::Rigid(bi) => {
                let c = if rotational {
                    rigid_rot(bi)
                } else {
                    let lever = rigid.bodies.get(bi).map_or([0.0; 3], |b| b.rp_lever);
                    Self::rigid_trans_compliance(rigid, bi, lever, planar)
                };
                (Some(bi), c)
            }
            LinkEnd::Mesh { node, dofs } => {
                if let Some((bi, rot_coupled)) = rigid.slave_body(node) {
                    if !rotational {
                        let lever = rigid
                            .bodies
                            .get(bi)
                            .and_then(|b| b.slaves.binary_search_by_key(&node, |s| s.node).ok().and_then(|i| b.slaves.get(i)))
                            .map_or([0.0; 3], |s| s.lever);
                        return (Some(bi), Self::rigid_trans_compliance(rigid, bi, lever, planar));
                    }
                    if rot_coupled {
                        return (Some(bi), rigid_rot(bi));
                    }
                }
                let m = if rotational {
                    if planar {
                        layout.dof(node, DofKind::Rz).and_then(|d| mass.get(d).copied()).unwrap_or(0.0)
                    } else {
                        [DofKind::Rx, DofKind::Ry, DofKind::Rz]
                            .into_iter()
                            .filter_map(|kind| layout.dof(node, kind).and_then(|d| mass.get(d).copied()))
                            .fold(f64::INFINITY, f64::min)
                    }
                } else {
                    dofs.iter().filter_map(|&d| mass.get(d).copied()).fold(f64::INFINITY, f64::min)
                };
                (None, if m > 0.0 && m.is_finite() { 1.0 / m } else { 0.0 })
            }
        }
    }

    /// Per free mesh DOF: the stiffness and damping row sums `Σⱼ |Kᵢⱼ| / √(mᵢ mⱼ)` (Gershgorin's
    /// bound on M^{-1/2} K M^{-1/2}) and the first link that touches it, plus per rigid body the
    /// orientation-independent spectral upper bound from all links touching that body.
    fn rows(
        &self,
        mass: &[f64],
        layout: &DofLayout,
        rigid: &RigidSystem,
        nonlinear: bool,
        planar: bool,
    ) -> (Vec<f64>, Vec<f64>, Vec<Option<usize>>, Vec<f64>, Vec<f64>, Vec<Option<usize>>) {
        let mut stiff = vec![0.0; mass.len()];
        let mut damp = vec![0.0; mass.len()];
        let mut owner: Vec<Option<usize>> = vec![None; mass.len()];
        let nb = rigid.bodies.len();
        let mut r_stiff = vec![0.0; nb];
        let mut r_damp = vec![0.0; nb];
        let mut r_owner: Vec<Option<usize>> = vec![None; nb];

        for (k, l) in self.links.iter().enumerate() {
            let rows = if l.dashpot { &mut damp } else { &mut stiff };
            let r_rows = if l.dashpot { &mut r_damp } else { &mut r_stiff };
            let turning: Vec<(LinkDof, f64)>;
            let terms = match l.line {
                Some((a, b, _)) if nonlinear => {
                    let push_end = |end: LinkEnd, sign: f64, out: &mut Vec<(LinkDof, f64)>| match end {
                        LinkEnd::Mesh { dofs, .. } => {
                            for d in dofs {
                                out.push((LinkDof::Mesh(d), sign));
                            }
                        }
                        LinkEnd::Rigid(bi) => {
                            for d in 0..3 {
                                out.push((LinkDof::Rigid { body: bi, dof: d }, sign));
                            }
                        }
                    };
                    let mut v = Vec::with_capacity(6);
                    push_end(a, -1.0, &mut v);
                    push_end(b, 1.0, &mut v);
                    turning = v;
                    &turning
                }
                _ => &l.terms,
            };
            let compliances: Vec<(Option<usize>, f64)> = terms.iter().map(|(d, _)| Self::term_compliance(*d, mass, layout, rigid, planar)).collect();
            for ((di, ci), (bi_i, comp_i)) in terms.iter().zip(&compliances) {
                let LinkDof::Mesh(i) = *di else { continue };
                if bi_i.is_some() {
                    continue;
                }
                let sum: f64 =
                    terms.iter().zip(&compliances).map(|((_, cj), (_, comp_j))| (l.value * ci * cj).abs() * (comp_i * comp_j).sqrt()).sum();
                if let Some(r) = rows.get_mut(i) {
                    *r += sum;
                }
                if let Some(o) = owner.get_mut(i) {
                    o.get_or_insert(k);
                }
            }
            // Spectral bound for any rigid body touched by this link: k * (c_end_a + c_end_b),
            // doubled when both ends attach to the same body since ‖r_B − r_A‖² ≤ 2(‖r_A‖² + ‖r_B‖²).
            let end_comps: Vec<(Option<usize>, f64)> =
                l.ends.iter().map(|&end| Self::end_compliance(end, l.rotational, mass, layout, rigid, planar)).collect();
            if end_comps.iter().any(|(b, _)| b.is_some()) {
                let total_c: f64 = end_comps.iter().map(|(_, c)| *c).sum();
                let same_body = matches!(end_comps.as_slice(), [(Some(a), _), (Some(b), _)] if a == b);
                let bound = if same_body { 2.0 * l.value * total_c } else { l.value * total_c };
                let mut seen: Option<usize> = None;
                for &(bi, _) in &end_comps {
                    if let Some(bi) = bi
                        && seen != Some(bi)
                    {
                        seen = Some(bi);
                        if let Some(r) = r_rows.get_mut(bi) {
                            *r += bound;
                        }
                        if let Some(o) = r_owner.get_mut(bi) {
                            o.get_or_insert(k);
                        }
                    }
                }
            }
        }
        (stiff, damp, owner, r_stiff, r_damp, r_owner)
    }

    /// The squared frequency bound ω² of the springs and the damping row sum D of the dashpots at
    /// each free mesh degree of freedom, on the masses `mass` (see [`Discrete::critical_increment`]).
    pub fn link_rows(&self, mass: &[f64], layout: &DofLayout, rigid: &RigidSystem, nonlinear: bool, planar: bool) -> (Vec<f64>, Vec<f64>) {
        let (stiff, damp, _, _, _, _) = self.rows(mass, layout, rigid, nonlinear, planar);
        (stiff, damp)
    }

    /// The smallest stable increment of the springs and dashpots on the lumped mass `mass` (per
    /// free mesh DOF) and on all coupled rigid bodies, and the name of a link that sets it.
    pub fn critical_increment(&self, mass: &[f64], layout: &DofLayout, rigid: &RigidSystem, nonlinear: bool, planar: bool) -> Option<(f64, String)> {
        let (stiff, damp, owner, r_stiff, r_damp, r_owner) = self.rows(mass, layout, rigid, nonlinear, planar);
        let mut best: Option<(f64, usize)> = None;
        for (i, (w2, d)) in stiff.iter().zip(&damp).enumerate() {
            let dt = match (*w2 > 0.0, *d > 0.0) {
                (false, false) => continue,
                (false, true) => 2.0 / d,
                (true, _) => damped_increment(*w2, *d),
            };
            if let Some(k) = owner.get(i).copied().flatten()
                && best.is_none_or(|(b, _)| dt < b)
            {
                best = Some((dt, k));
            }
        }
        for (bi, (w2, d)) in r_stiff.iter().zip(&r_damp).enumerate() {
            let dt = match (*w2 > 0.0, *d > 0.0) {
                (false, false) => continue,
                (false, true) => 2.0 / d,
                (true, _) => damped_increment(*w2, *d),
            };
            if let Some(k) = r_owner.get(bi).copied().flatten()
                && best.is_none_or(|(b, _)| dt < b)
            {
                best = Some((dt, k));
            }
        }
        let (dt, k) = best?;
        let name = self.links.get(k).map(|l| l.name.clone()).unwrap_or_default();
        Some((dt, name))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rigid::RigidBody;

    #[test]
    fn rigid_trans_compliance_keeps_com_bound_outside_fixed_pivot() {
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let body = RigidBody {
            name: "RP".into(),
            label: 100,
            coupling_name: "C1".into(),
            rp_xyz: [0.0, 0.0, 0.0],
            com_xyz: [1.0, 0.0, 0.0],
            rp_lever: [-1.0, 0.0, 0.0],
            slaves: Vec::new(),
            rot_coupled: true,
            mass: 2.0,
            rp_point_mass: 2.0,
            rp_point_inertia: [[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]],
            j0: [[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]],
            j0_inv: Some([[1.0, 0.0, 0.0], [0.0, 0.5, 0.0], [0.0, 0.0, 0.5]]),
            j_pivot: [[1.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 4.0]],
            j_pivot_inv: Some([[1.0, 0.0, 0.0], [0.0, 0.25, 0.0], [0.0, 0.0, 0.25]]),
            single_free_rot_axis: None,
            all_trans_held: true,
            all_rot_held: false,
            fixed_pivot: None,
            anisotropy: 2.0,
            added_mass: 0.0,
            added_first_moment: [0.0; 3],
            added_j0: [[0.0; 3]; 3],
            rp_external: [0.0; 6],
            rp_scaled_external: Vec::new(),
            prescribed: [Some(0.0), None, Some(0.0), None, None, None],
            scaled_prescribed: Vec::new(),
            sym_trans: vec![[s, s, 0.0]],
            sym_rot: Vec::new(),
            initial_velocity: [0.0; 3],
        };
        let rigid = RigidSystem { bodies: vec![body], slave_of: Vec::new() };
        assert!(!rigid.bodies[0].has_free_translation(false));
        let c = Discrete::rigid_trans_compliance(&rigid, 0, [0.0, 0.0, 0.0], false);
        assert!((c - 0.5).abs() < 1e-15, "expected 1/M = 0.5 even when RP translations are held via symmetry, got {c}");
    }
}
