//! Couplings of reference points to the mesh, and the elimination of every linear constraint
//! (couplings and prescribed values) from the system.
//!
//! A coupled reference point is a node with six degrees of freedom (three translations, three
//! rotations) after the mesh's translational ones. Each coupling becomes linear constraint rows
//! Σ cⱼ uⱼ = 0:
//!
//! - **Kinematic** (a rigid link): every node s of the set follows the reference point r rigidly
//!   in the coupled translations, u_s = u_r + θ_r × (x_s − x_r) (small rotations; R. D. Cook,
//!   D. S. Malkus, M. E. Plesha, R. J. Witt, *Concepts and Applications of Finite Element
//!   Analysis*, 4th ed., Wiley 2002, §9.2). The reference point's rotations take part through the
//!   lever arms, so a moment on it reaches the face as a couple even when only translations are
//!   coupled. Coupled rotations tie the rotations of shell and beam nodes, θ_s = θ_r; solid
//!   nodes have none.
//! - **Distributing** (an interpolation constraint): the reference point moves with the rigid
//!   motion that fits the set's displacement best in the least-squares sense. For a set with
//!   element faces the fit is taken over those faces, ∫ |u_h − u_c − θ × r|² dA with u_h = Σ Nᵢ uᵢ,
//!   so the point's force reaches the nodes as the consistent nodal loads of a uniform plus a linear
//!   traction (Zienkiewicz, Taylor & Zhu, *The Finite Element Method*, 7th ed., 2013, §6.6); a set
//!   of nodes only (no faces) is fitted with equal weights. About the centroid c, with the fit's
//!   weights, u_c = Σ sᵢ uᵢ and θ = J⁻¹ Σ pᵢ × uᵢ with J the inertia of the fit; the reference
//!   point's motion is θ_r = θ and u_r = u_c + θ × (x_r − c). Only the coupled degrees of freedom
//!   are tied. By virtual work a force or moment on the point is spread over the nodes with the same
//!   weights, and the region stays free to deform (G. H. K. Heirman, W. Desmet, *Interface reduction
//!   of flexible bodies for efficient modeling of body flexibility in multibody dynamics*, Multibody
//!   Syst. Dyn. 24(2):219–234, 2010, on interpolation constraints). Nodes on one line cannot carry a
//!   rotation about that line: that is an error when rotations are coupled, and their mean motion is
//!   used otherwise. Whether a set is a line (or a point) is the one test `remote_load` takes for the
//!   moments it carries, `fieldcraft_model::linalg::spread_rank` on the scatter of the weights: the
//!   other two principal spreads at most 1e-8 of the largest. A set with faces and nodes off them is refused: the surface does not reach them.
//!
//! **Elimination** (master–slave by transformation, Cook et al. 2002 §9.2; C. A. Felippa,
//! *Introduction to Finite Element Methods*, ch. 8, University of Colorado lecture notes): every
//! degree of freedom is free, prescribed (a boundary condition), dependent on others, or inactive
//! (a reference point direction no coupling ties). Rows are taken one at a time in a fixed order
//! (boundary conditions first, then couplings by name, nodes by label, directions in order). A
//! row is first rewritten in terms of the current free and prescribed degrees of freedom; one
//! free degree of freedom is then chosen to depend on the rest: the row's intended one (the
//! coupled node, or the distributing coupling's reference point) while it is free, otherwise the
//! largest coefficient, lowest index first (the automatic choice of J. F. Abel, M. S. Shephard,
//! *An algorithm for multipoint constraints in finite element analysis*, IJNME 14(3):464–467,
//! 1979). A row with no free degree of freedom left is redundant when the prescribed values
//! satisfy it and contradictory otherwise. Every dependent degree of freedom ends up as a
//! combination of free and prescribed ones, u = T_f q + T_p u_p, so the reduced system is
//! T_fᵀ K T_f q = T_fᵀ (f − K T_p u_p) and the reactions at prescribed degrees of freedom are
//! T_pᵀ (K u − f): no penalty numbers and no Lagrange multipliers, so the matrix stays symmetric
//! positive definite for the Cholesky factorization. With no coupling, T is the identity on the
//! free degrees of freedom and the result is the plain elimination of prescribed values, bit for
//! bit.
//!
//! **Values.** A row may have a right-hand side, Σ cⱼ uⱼ = v (a cylindrical support holding a
//! component at a non-zero value, [`support_rows`]): its dependent degree of freedom then carries
//! the constant v / c_pivot (less the constants of the dependents the row names), substituted
//! with it wherever it is used, so u = T_f q + T_p u_p + u_c. The constants join T_p u_p as
//! motion that does not depend on the free equations: they enter the right-hand side, scale with
//! a nonlinear step's load factor, and are zero in frequency and buckling steps, like prescribed
//! values. Rows with no value leave every result as it was, bit for bit.
//!
//! **Inclined planes' reactions.** The row k of an inclined symmetry plane, Σ cⱼ uⱼ = 0, is taken
//! as Σ cⱼ uⱼ = s_k with s_k a value of its own held at zero, carried through the elimination like
//! a prescribed one, so u = T_f q + T_p u_p + T_s s + u_c. The plane's reaction is then its row's
//! multiplier alone, λ_k = (T_sᵀ (K u − f))_k, reported where it acts, λ_k cⱼ on the row's degrees
//! of freedom: seen through the couplings and ties, it leaves out the forces they carry between
//! free degrees of freedom (a node coupled to a reference point that nothing holds), and by
//! virtual work the reactions still balance the loads. Without them, λ_k cⱼ is the row's share of
//! K u − f, which vanishes along the plane.
//!
//! **Memory.** A held distributing coupling point makes one coupled node depend on all the others,
//! a dense (3N)² block in the reduced matrix; its size is estimated from the rows and refused
//! against the factorization's memory budget before anything is built, and every other reduction
//! counts its entries (stopping at the budget) before it allocates them.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::dense::inverse3;
use fieldcraft_fem::{DofKind, DofLayout, DofSet};
use fieldcraft_model::connector::axis_zero;
use fieldcraft_model::linalg::{Rank, spread_rank};
use fieldcraft_model::nodal::surface_fit as model_surface_fit;
use fieldcraft_model::{BoundaryCondition, ConnectorKind, CouplingKind, Model, Resolved, ResolvedSet, Step};

use crate::sparse::{Csr, NodeGraph};
use crate::system::Mesh;
use crate::{Error, Result};

/// One linear constraint Σ cⱼ uⱼ = value and the degree of freedom meant to be eliminated with it.
#[derive(Debug, Clone)]
pub struct Row<'m> {
    pub terms: Vec<(usize, f64)>,
    pub pivot: usize,
    /// The right-hand side: zero but for a cylindrical support's non-zero component.
    pub value: f64,
    /// The name of the coupling or tie it comes from (for messages).
    pub coupling: &'m str,
    /// What made it.
    pub source: Source,
}

/// What a constraint row comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Source {
    Coupling,
    /// A symmetry boundary condition on an inclined plane: n · u = 0, and θ ∥ n at nodes with
    /// rotations.
    Symmetry,
    /// A tie: its secondary node follows a weighted average of main nodes.
    Tie,
    /// A frictionless or cylindrical support: d · u = value along a direction of its own at a
    /// node ([`support_rows`]).
    Support,
    /// A cyclic symmetry: the high cut's node follows the low cut's turned by a sector
    /// (`crate::cyclic`).
    Cyclic,
    /// A mechanical connector kinematic constraint ([`connector_rows`]).
    Connector {
        grounded: bool,
    },
}

impl Source {
    fn what(self) -> &'static str {
        match self {
            Source::Coupling => "coupling",
            Source::Symmetry | Source::Support => "boundary condition",
            Source::Tie => "tie",
            Source::Cyclic => "cyclic symmetry",
            Source::Connector { .. } => "connector",
        }
    }
}

/// A coefficient below this fraction of a row's largest one is round-off, not a constraint.
const NEGLIGIBLE: f64 = 1e-10;

/// A tie row whose free coefficients, once the constraints before it are substituted, are all
/// below this fraction of the coefficients that cancelled to give them nearly repeats those
/// constraints: eliminating it would divide by round-off (#389), so it is a conflict.
pub(crate) const NEARLY_REPEATED: f64 = 1e-4;

/// A row held by prescribed values alone is consistent with them when its residual is below this
/// fraction of the size of its terms.
const CONSISTENT: f64 = 1e-9; // unit-factors: relative to the row's terms

/// Bytes in a gigabyte, for messages.
const GIGABYTE: f64 = 1e9; // unit-factors: bytes of memory, not a physical quantity

/// The degree of freedom of a row's largest coefficient, the first of equal ones.
pub(crate) fn largest_term(terms: &[(usize, f64)]) -> Option<usize> {
    let largest = terms.iter().fold(None, |best: Option<(usize, f64)>, t| match best {
        Some(b) if b.1.abs() >= t.1.abs() => Some(b),
        _ => Some(*t),
    });
    largest.map(|(dof, _)| dof)
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// [a]×, the matrix of a × ·.
fn cross_matrix(a: [f64; 3]) -> [[f64; 3]; 3] {
    [[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]]
}

fn mat_mul(a: &[[f64; 3]; 3], b: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            c[i][j] = (0..3).map(|k| a[i][k] * b[k][j]).sum();
        }
    }
    c
}

/// The weights of a distributing coupling's set and the rigid fit they define about the centroid.
struct Fit {
    /// The centroid c about which the rotations and levers are taken.
    centroid: [f64; 3],
    /// Per set node: the share sᵢ of the point's translation, u_c = Σ sᵢ uᵢ.
    share: Vec<f64>,
    /// Per set node: the lever pᵢ, θ = J⁻¹ Σ pᵢ × uᵢ.
    lever: Vec<[f64; 3]>,
    /// J, the inertia of the fit about the centroid.
    inertia: [[f64; 3]; 3],
    /// S = ∫ r rᵀ dA (or Σ r rᵀ on node-only sets), strictly positive semidefinite.
    scatter: [[f64; 3]; 3],
}

/// The fit of a set of nodes, each a point with equal weight: u_c = Σ uᵢ / N, pᵢ = rᵢ.
fn points_fit(xs: &[[f64; 3]]) -> Fit {
    let count = xs.len() as f64;
    let mut centroid = [0.0; 3];
    for x in xs {
        for k in 0..3 {
            centroid[k] += x[k] / count;
        }
    }
    let lever: Vec<[f64; 3]> = xs.iter().map(|x| sub(*x, centroid)).collect();
    let mut inertia = [[0.0; 3]; 3];
    let mut scatter = [[0.0; 3]; 3];
    for r in &lever {
        let rr = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
        for a in 0..3 {
            for b in 0..3 {
                inertia[a][b] += if a == b { rr } else { 0.0 } - r[a] * r[b];
                scatter[a][b] += r[a] * r[b];
            }
        }
    }
    Fit { centroid, share: vec![1.0 / count; xs.len()], lever, inertia, scatter }
}

/// The fit of a set with element faces, delegating consistent integration to
/// [`fieldcraft_model::nodal::surface_fit`].
fn surface_fit(
    name: &str,
    set_name: &str,
    set: &ResolvedSet,
    model: &Model,
    mesh: &Mesh,
    nodes: &[usize],
    xyz: &impl Fn(usize) -> [f64; 3],
) -> Result<Fit> {
    let position: BTreeMap<usize, usize> = nodes.iter().enumerate().map(|(i, n)| (*n, i)).collect();
    // Each face: the set positions of its nodes and their coordinates, in the face's node order.
    let mut patches: Vec<(Vec<usize>, Vec<[f64; 3]>)> = Vec::with_capacity(set.faces.len());
    for face in &set.faces {
        let labels = model.face_nodes(*face).ok_or_else(|| Error::Internal(format!("coupling `{name}`: a face of set `{set_name}` has no nodes")))?;
        let mut idx = Vec::with_capacity(labels.len());
        let mut xs = Vec::with_capacity(labels.len());
        for label in labels {
            let n = mesh.node(label).ok_or_else(|| Error::Internal(format!("coupling `{name}`: face node {label} is not a mesh node")))?;
            let i = *position.get(&n).ok_or_else(|| Error::Internal(format!("coupling `{name}`: face node {label} is not in set `{set_name}`")))?;
            idx.push(i);
            xs.push(xyz(n));
        }
        patches.push((idx, xs));
    }
    let Some(fit) = model_surface_fit(&patches, nodes.len())? else {
        return Err(Error::Invalid(format!("coupling `{name}`: the faces of set `{set_name}` have no area")));
    };
    // A set node no face reaches would carry no motion of the surface: refuse it, naming it.
    if let Some((label, _)) = set.nodes.iter().zip(&fit.reached).find(|(_, seen)| !**seen) {
        return Err(Error::Invalid(format!(
            "coupling `{name}`: node {label} of set `{set_name}` is on none of the set's element faces, so the coupling's surface does not reach it (a set with element faces, such as a body's, couples through its faces); couple a set of the faces only, or of nodes only"
        )));
    }
    Ok(Fit { centroid: fit.centroid, share: fit.share, lever: fit.lever, inertia: fit.inertia, scatter: fit.scatter })
}

/// The constraint rows of every coupling: couplings by name, nodes by label, directions in order.
pub fn coupling_rows<'m>(model: &'m Model, resolved: &Resolved, mesh: &Mesh) -> Result<Vec<Row<'m>>> {
    let mut rows = Vec::new();
    for (name, c) in model.couplings() {
        let point = mesh.point(&c.reference_point).ok_or_else(|| Error::Internal(format!("reference point `{}`", c.reference_point)))?;
        let xr = mesh.points.get(point).map(|p| p.xyz).ok_or_else(|| Error::Internal("reference point index".into()))?;
        let slot = mesh.layout.point_slot(point);
        // Reference point direction c (0–5), and translation k of mesh node n.
        let rp = |c: usize| DofKind::from_direction(c).ok_or_else(|| Error::Internal("direction".into())).and_then(|kind| mesh.dof(slot, kind));
        let u = |n: usize, k: usize| DofKind::translation(k).ok_or_else(|| Error::Internal("axis".into())).and_then(|kind| mesh.dof(n, kind));
        let set = resolved.sets.get(&c.set).ok_or_else(|| Error::Invalid(format!("coupling `{name}`: set `{}` is not resolved", c.set)))?;
        if set.nodes.is_empty() {
            return Err(Error::Invalid(format!("coupling `{name}`: set `{}` has no nodes", c.set)));
        }
        let nodes: Vec<usize> = set
            .nodes
            .iter()
            .map(|l| mesh.node(*l).ok_or_else(|| Error::Invalid(format!("coupling `{name}`: node {l} belongs to no solid element"))))
            .collect::<Result<_>>()?;
        let xyz = |n: usize| mesh.xyz.get(n).copied().unwrap_or_default();
        // The coupled directions of the reference point, 0–5.
        let coupled = |range: std::ops::Range<usize>| range.filter(|k| c.dofs.contains(*k as u8 + 1));
        match c.kind {
            CouplingKind::Kinematic => {
                let rotations = |n: usize| mesh.layout.kinds(n).includes(DofSet::ROTATIONS);
                if coupled(0..3).next().is_none() && !(nodes.iter().any(|n| rotations(*n)) && coupled(3..6).next().is_some()) {
                    return Err(Error::Invalid(format!(
                        "coupling `{name}` couples only rotations, which the nodes of solid elements do not have; couple translations too"
                    )));
                }
                for &n in &nodes {
                    let r = sub(xyz(n), xr);
                    for k in coupled(0..3) {
                        // u_s,k − u_r,k − (θ × r)_k = 0, (θ × r)_k = θ_a r_b − θ_b r_a.
                        let (a, b) = ((k + 1) % 3, (k + 2) % 3);
                        let pivot = u(n, k)?;
                        let mut terms = vec![(pivot, 1.0), (rp(k)?, -1.0)];
                        if r[b] != 0.0 {
                            terms.push((rp(3 + a)?, -r[b]));
                        }
                        if r[a] != 0.0 {
                            terms.push((rp(3 + b)?, r[a]));
                        }
                        rows.push(Row { terms, pivot, value: 0.0, coupling: name, source: Source::Coupling });
                    }
                    // Shell and beam nodes also turn with the point: θ_s = θ_r.
                    if rotations(n) {
                        for k in coupled(3..6) {
                            let pivot =
                                DofKind::from_direction(k).ok_or_else(|| Error::Internal("direction".into())).and_then(|kind| mesh.dof(n, kind))?;
                            rows.push(Row { terms: vec![(pivot, 1.0), (rp(k)?, -1.0)], pivot, value: 0.0, coupling: name, source: Source::Coupling });
                        }
                    }
                }
            }
            CouplingKind::Distributing => {
                let fit = if set.faces.is_empty() {
                    let xs: Vec<[f64; 3]> = nodes.iter().map(|n| xyz(*n)).collect();
                    points_fit(&xs)
                } else {
                    surface_fit(name, &c.set, set, model, mesh, &nodes, &xyz)?
                };
                // Rotations need J invertible: the set must span a plane or a volume, by the test
                // `remote_load` takes for its moments (`spread_rank`, on S = ∫ r rᵀ dA).
                let j = fit.inertia;
                let spans = spread_rank(&fit.scatter).is_some_and(|s| s.rank == Rank::Spread);
                let inverse = if spans { inverse3(&j).map(|(inv, _)| inv) } else { None };
                if inverse.is_none() && coupled(3..6).next().is_some() {
                    return Err(Error::Invalid(format!(
                        "coupling `{name}`: the nodes of set `{}` lie on one line (or at one point), so a distributing coupling cannot carry rotations through them; couple translations only or use a kinematic coupling",
                        c.set
                    )));
                }
                // θ = Σ Gᵢ uᵢ with Gᵢ = J⁻¹ [pᵢ]×; u_r = Σ (sᵢ I − [d]× Gᵢ) uᵢ with d = x_r − c.
                let d = cross_matrix(sub(xr, fit.centroid));
                let g: Vec<[[f64; 3]; 3]> = fit.lever.iter().map(|p| inverse.map_or([[0.0; 3]; 3], |inv| mat_mul(&inv, &cross_matrix(*p)))).collect();
                for k in coupled(0..6) {
                    let mut terms = Vec::with_capacity(1 + 3 * nodes.len());
                    let pivot = rp(k)?;
                    terms.push((pivot, 1.0));
                    for ((&n, gi), share) in nodes.iter().zip(&g).zip(&fit.share) {
                        for comp in 0..3 {
                            let a = if k < 3 {
                                let dg: f64 = (0..3).map(|m| d[k][m] * gi[m][comp]).sum();
                                if k == comp { *share - dg } else { -dg }
                            } else {
                                gi[k - 3][comp]
                            };
                            if a != 0.0 {
                                terms.push((u(n, comp)?, -a));
                            }
                        }
                    }
                    rows.push(Row { terms, pivot, value: 0.0, coupling: name, source: Source::Coupling });
                }
            }
        }
    }
    Ok(rows)
}

/// Whether a lever-arm component (a length, `r × e`) is zero by rounding relative to `|r|`.
pub(crate) fn lever_zero(component: f64, r: [f64; 3]) -> bool {
    component.abs() <= fieldcraft_model::connector::UNIT_ROUNDING * (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt()
}

/// Linear constraint rows of every resolved mechanical connector ([`Resolved::connectors`]):
/// for each locked local degree of freedom in `[u1, u2, u3, ur1, ur2, ur3]`, the relative motion
/// `eᵢ · (u_b − u_a − θ × r) = 0` or `eᵢ · (θ_b − θ_a) = 0` (with `r = x_b − x_a` and `θ = θ_a`,
/// placing the joint pivot at `second` while `first` carries the rigid arm `r`: rigid-body offset
/// kinematics and local-triad joint constraints as treated in Shabana, *Computational Dynamics*, and
/// Géradin & Cardona, *Flexible Multibody Dynamics* (cited at book level);
/// or `eᵢ · u_a = 0` when grounded).
pub fn connector_rows<'m>(model: &Model, resolved: &'m Resolved, mesh: &Mesh) -> Result<Vec<Row<'m>>> {
    let mut rows = Vec::new();
    let planar = mesh.theory.is_some();
    let dof = |label: u32, dir: usize| -> Option<usize> {
        let kind = DofKind::from_direction(dir)?;
        let slot = mesh.layout.slot(label)?;
        mesh.layout.kinds(slot).contains(kind).then(|| mesh.layout.dof(slot, kind)).flatten()
    };
    for c in &resolved.connectors {
        let locked = c.kind.locked_dofs();
        if !locked.iter().any(|&l| l) {
            continue;
        }
        let xa = model.label_xyz(c.first).ok_or_else(|| Error::Internal(format!("connector `{}`: node {} has no coordinates", c.name, c.first)))?;
        let xb = match c.second {
            Some(b) => Some(model.label_xyz(b).ok_or_else(|| Error::Internal(format!("connector `{}`: node {b} has no coordinates", c.name)))?),
            None => None,
        };
        let source = Source::Connector { grounded: c.second.is_none() };
        // Translations along locked local axes (0..3).
        for (i, &is_locked) in locked[..3].iter().enumerate() {
            if !is_locked {
                continue;
            }
            let e = c.frame[i];
            if planar && !mesh.twist && axis_zero(e[0]) && axis_zero(e[1]) {
                continue;
            }
            let mut terms = Vec::with_capacity(9);
            let mut b_terms = Vec::with_capacity(3);
            if let (Some(b), Some(xb)) = (c.second, xb) {
                let r = sub(xb, xa);
                for (k, &ek) in e.iter().enumerate() {
                    if axis_zero(ek) || (planar && k == 2 && !mesh.twist) {
                        continue;
                    }
                    let db = dof(b, k).ok_or_else(|| Error::Invalid(format!("connector `{}`: node {b} lacks translation {k}", c.name)))?;
                    let da =
                        dof(c.first, k).ok_or_else(|| Error::Invalid(format!("connector `{}`: node {} lacks translation {k}", c.name, c.first)))?;
                    b_terms.push((db, ek));
                    terms.push((db, ek));
                    terms.push((da, -ek));
                }
                let rot_node = match c.kind {
                    ConnectorKind::Rigid
                    | ConnectorKind::Hinge
                    | ConnectorKind::Slider
                    | ConnectorKind::Cylindrical
                    | ConnectorKind::Planar
                    | ConnectorKind::Spherical => Some(c.first),
                    ConnectorKind::Bushing => None,
                };
                if let Some(rn) = rot_node {
                    // −eᵢ · (θ × r) = −(r × eᵢ) · θ.
                    let lever = [r[1] * e[2] - r[2] * e[1], r[2] * e[0] - r[0] * e[2], r[0] * e[1] - r[1] * e[0]];
                    for (k, &lv) in lever.iter().enumerate() {
                        if lever_zero(lv, r) || (planar && k != 2) {
                            continue;
                        }
                        if let Some(dr) = dof(rn, 3 + k) {
                            terms.push((dr, -lv));
                        }
                    }
                }
                if let Some(pivot) = largest_term(&b_terms).or_else(|| largest_term(&terms)) {
                    rows.push(Row { terms, pivot, value: 0.0, coupling: &c.name, source });
                }
            } else {
                for (k, &ek) in e.iter().enumerate() {
                    if axis_zero(ek) || (planar && k == 2 && !mesh.twist) {
                        continue;
                    }
                    let da =
                        dof(c.first, k).ok_or_else(|| Error::Invalid(format!("connector `{}`: node {} lacks translation {k}", c.name, c.first)))?;
                    terms.push((da, ek));
                }
                if let Some(pivot) = largest_term(&terms) {
                    rows.push(Row { terms, pivot, value: 0.0, coupling: &c.name, source });
                }
            }
        }
        // Rotations about locked local axes (3..6).
        for (i, &is_locked) in locked[3..].iter().enumerate() {
            if !is_locked {
                continue;
            }
            let e = c.frame[i];
            if planar && axis_zero(e[2]) {
                continue;
            }
            let mut terms = Vec::with_capacity(6);
            let mut b_terms = Vec::with_capacity(3);
            if let Some(b) = c.second {
                for (k, &ek) in e.iter().enumerate() {
                    if axis_zero(ek) || (planar && k != 2) {
                        continue;
                    }
                    let db = dof(b, 3 + k).ok_or_else(|| Error::Invalid(format!("connector `{}`: node {b} lacks rotation {k}", c.name)))?;
                    let da =
                        dof(c.first, 3 + k).ok_or_else(|| Error::Invalid(format!("connector `{}`: node {} lacks rotation {k}", c.name, c.first)))?;
                    b_terms.push((db, ek));
                    terms.push((db, ek));
                    terms.push((da, -ek));
                }
                if let Some(pivot) = largest_term(&b_terms).or_else(|| largest_term(&terms)) {
                    rows.push(Row { terms, pivot, value: 0.0, coupling: &c.name, source });
                }
            } else {
                for (k, &ek) in e.iter().enumerate() {
                    if axis_zero(ek) || (planar && k != 2) {
                        continue;
                    }
                    let da =
                        dof(c.first, 3 + k).ok_or_else(|| Error::Invalid(format!("connector `{}`: node {} lacks rotation {k}", c.name, c.first)))?;
                    terms.push((da, ek));
                }
                if let Some(pivot) = largest_term(&terms) {
                    rows.push(Row { terms, pivot, value: 0.0, coupling: &c.name, source });
                }
            }
        }
    }
    Ok(rows)
}
/// normal to an axis hold global degrees of freedom and are prescribed values instead), in the
/// step's order, nodes by label. At every target node the translation along the unit normal n
/// is zero, n · u = 0, eliminating the translation of the largest |nₖ|; at a node with
/// rotations (shells, beams, a reference point whose rotations exist) the rotation about each of
/// two in-plane axes t₁, t₂ is zero too, tᵢ · θ = 0: a mirror image turns only about the normal.
/// `exists` says whether a reference point direction exists (mesh node ones always do).
pub fn symmetry_rows<'m>(model: &Model, resolved: &Resolved, mesh: &Mesh, step: &'m Step, exists: impl Fn(usize) -> bool) -> Result<Vec<Row<'m>>> {
    let mut rows = Vec::new();
    for name in &step.boundary_conditions {
        let Some(BoundaryCondition::Symmetry { target, plane }) = model.boundary_condition(name) else { continue };
        let (Some(n), Some([t1, t2])) = (plane.inclined(), plane.in_plane()) else { continue };
        let rp = target.reference_point();
        if rp.is_some_and(|r| mesh.point(r).is_none()) {
            // Reported by `prescribed` as holding nothing, like any condition on such a point.
            continue;
        }
        for &label in resolved.target_nodes(target) {
            let slot = match rp {
                Some(r) => mesh.point(r).map(|k| mesh.layout.point_slot(k)),
                None => mesh.layout.slot(label),
            };
            let Some(slot) = slot else { continue };
            let kinds = mesh.layout.kinds(slot);
            let dof = |kind: Option<DofKind>| kind.and_then(|k| kinds.contains(k).then(|| mesh.layout.dof(slot, k)).flatten()).filter(|d| exists(*d));
            let row = |axis: [f64; 3], rotation: bool| -> Result<Option<Row<'m>>> {
                let mut terms = Vec::with_capacity(3);
                let mut missing = false;
                for (k, c) in axis.into_iter().enumerate().filter(|(_, c)| *c != 0.0) {
                    match dof(if rotation { DofKind::rotation(k) } else { DofKind::translation(k) }) {
                        Some(d) => terms.push((d, c)),
                        None => missing = true,
                    }
                }
                if missing {
                    // No rotation exists at a solid node: only its translation is held.
                    if rotation && terms.is_empty() {
                        return Ok(None);
                    }
                    return Err(Error::Invalid(format!(
                        "boundary condition `{name}`: node {label} cannot move along the symmetry plane's normal {n:?} (it has no {} along some axis the normal leans on); in a 2D model the plane must contain the Z axis",
                        if rotation { "rotation" } else { "translation" }
                    )));
                }
                let pivot = largest_term(&terms);
                Ok(pivot.map(|pivot| Row { terms, pivot, value: 0.0, coupling: name, source: Source::Symmetry }))
            };
            rows.extend(row(n, false)?);
            rows.extend(row(t1, true)?);
            rows.extend(row(t2, true)?);
        }
    }
    Ok(rows)
}

/// The constraint rows of a step's frictionless and cylindrical supports, in the step's order,
/// node by node as [`BoundaryCondition::held_directions`] gives them: d · u = value along each
/// held unit direction d, eliminating the translation of the largest |dₖ| (Cook et al. 2002 §9.2,
/// a skew support as a multipoint constraint). The values are taken when `values` (a frequency or
/// buckling step holds them at zero). The nodes on a cylindrical support's axis, which hold only
/// their axial component, are reported in `warnings`.
pub fn support_rows<'m>(
    model: &Model,
    resolved: &Resolved,
    mesh: &Mesh,
    step: &'m Step,
    values: bool,
    warnings: &mut Vec<String>,
) -> Result<Vec<Row<'m>>> {
    let mut rows = Vec::new();
    for name in &step.boundary_conditions {
        let Some(bc) = model.boundary_condition(name).filter(|b| b.holds_directions()) else { continue };
        let held = bc.held_directions(model, resolved).map_err(|e| Error::Invalid(format!("boundary condition `{name}`: {e}")))?;
        if let Some(first) = held.on_axis.first() {
            warnings.push(format!(
                "boundary condition `{name}`: {} node(s) lie on the cylindrical support's axis (node {first} first), where the radial and tangential directions are undefined; only their axial component is held",
                held.on_axis.len()
            ));
        }
        for h in &held.held {
            let Some(slot) = mesh.layout.slot(h.node) else { continue };
            let kinds = mesh.layout.kinds(slot);
            let mut terms = Vec::with_capacity(3);
            for (k, c) in h.direction.into_iter().enumerate().filter(|(_, c)| *c != 0.0) {
                match DofKind::translation(k).filter(|kind| kinds.contains(*kind)).and_then(|kind| mesh.layout.dof(slot, kind)) {
                    Some(d) => terms.push((d, c)),
                    None => {
                        return Err(Error::Invalid(format!(
                            "boundary condition `{name}`: node {} cannot move along the held direction {:?} (it has no translation along some axis the direction leans on); in a 2D model a support's directions lie in the model's plane",
                            h.node, h.direction
                        )));
                    }
                }
            }
            let pivot = largest_term(&terms);
            if let Some(pivot) = pivot {
                rows.push(Row { terms, pivot, value: if values { h.value } else { 0.0 }, coupling: name, source: Source::Support });
            }
        }
    }
    Ok(rows)
}

/// The degrees of freedom that exist: every mesh node's, and the reference point directions
/// some constraint row or `extra` (the discrete elements') involves.
fn active_dofs(layout: &DofLayout, extra: impl Iterator<Item = usize>, rows: &[Row]) -> Vec<bool> {
    let mut active = vec![false; layout.dofs()];
    active.iter_mut().take(layout.node_dofs()).for_each(|a| *a = true);
    for dof in extra {
        if let Some(a) = active.get_mut(dof) {
            *a = true;
        }
    }
    for row in rows {
        for (dof, c) in &row.terms {
            if *c != 0.0
                && let Some(a) = active.get_mut(*dof)
            {
                *a = true;
            }
        }
    }
    active
}

/// A sparse list of (index, coefficient) per row.
#[derive(Debug, Clone, Default)]
struct Terms {
    ptr: Vec<usize>,
    idx: Vec<usize>,
    val: Vec<f64>,
}

impl Terms {
    fn row(&self, r: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let (idx, val) = self.row_slices(r);
        idx.iter().copied().zip(val.iter().copied())
    }

    fn row_indices(&self, r: usize) -> &[usize] {
        let (a, b) = (self.ptr.get(r).copied().unwrap_or(0), self.ptr.get(r + 1).copied().unwrap_or(0));
        self.idx.get(a..b).unwrap_or_default()
    }

    fn row_slices(&self, r: usize) -> (&[usize], &[f64]) {
        let (a, b) = (self.ptr.get(r).copied().unwrap_or(0), self.ptr.get(r + 1).copied().unwrap_or(0));
        (self.idx.get(a..b).unwrap_or_default(), self.val.get(a..b).unwrap_or_default())
    }

    fn is_empty_row(&self, r: usize) -> bool {
        self.ptr.get(r) == self.ptr.get(r + 1)
    }

    fn push_row(&mut self, terms: impl Iterator<Item = (usize, f64)>) {
        if self.ptr.is_empty() {
            self.ptr.push(0);
        }
        for (i, v) in terms {
            self.idx.push(i);
            self.val.push(v);
        }
        self.ptr.push(self.idx.len());
    }

    /// Replace the rows listed in `rows` (ascending, distinct row numbers) with their new terms,
    /// copying every other row unchanged.
    fn replace_rows(&mut self, rows: &[(usize, Vec<(usize, f64)>)]) {
        let n = self.ptr.len().saturating_sub(1);
        let mut ptr = Vec::with_capacity(self.ptr.len());
        let mut idx = Vec::with_capacity(self.idx.len());
        let mut val = Vec::with_capacity(self.val.len());
        ptr.push(0);
        let mut next = 0;
        for r in 0..n {
            if let Some((_, terms)) = rows.get(next).filter(|(row, _)| *row == r) {
                idx.extend(terms.iter().map(|t| t.0));
                val.extend(terms.iter().map(|t| t.1));
                next += 1;
            } else {
                for (i, v) in self.row(r) {
                    idx.push(i);
                    val.push(v);
                }
            }
            ptr.push(idx.len());
        }
        *self = Terms { ptr, idx, val };
    }

    /// The transpose, with `n` rows.
    fn transpose(&self, n: usize) -> Terms {
        self.transpose_with_map(n).0
    }

    /// The transpose with `n` rows, and for each entry of `self` its position in the transpose.
    fn transpose_with_map(&self, n: usize) -> (Terms, Vec<usize>) {
        let rows = self.ptr.len().saturating_sub(1);
        let mut count = vec![0usize; n + 1];
        for i in &self.idx {
            if let Some(c) = count.get_mut(i + 1) {
                *c += 1;
            }
        }
        for i in 0..n {
            count[i + 1] += count[i];
        }
        let mut next = count.clone();
        let mut idx = vec![0; self.idx.len()];
        let mut val = vec![0.0; self.idx.len()];
        let mut map = vec![0; self.idx.len()];
        let mut entry = 0;
        for r in 0..rows {
            for (i, v) in self.row(r) {
                if let Some(slot) = next.get_mut(i)
                    && let (Some(x), Some(y)) = (idx.get_mut(*slot), val.get_mut(*slot))
                {
                    *x = r;
                    *y = v;
                    if let Some(m) = map.get_mut(entry) {
                        *m = *slot;
                    }
                    *slot += 1;
                }
                entry += 1;
            }
        }
        (Terms { ptr: count, idx, val }, map)
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum State {
    Free,
    Fixed,
    Dependent(usize),
    Inactive,
}

/// Sort terms by degree of freedom (stably, so equal ones add in the order given) and add the
/// equal ones, dropping exact zeros.
fn combine(mut terms: Vec<(usize, f64)>) -> Vec<(usize, f64)> {
    terms.sort_by_key(|t| t.0);
    let mut out: Vec<(usize, f64)> = Vec::with_capacity(terms.len());
    for (dof, c) in terms {
        match out.last_mut() {
            Some(last) if last.0 == dof => last.1 += c,
            _ => out.push((dof, c)),
        }
    }
    out.retain(|t| t.1 != 0.0);
    out
}

/// The rows of tied and coupled nodes on inclined planes and frictionless supports, written along those: the row
/// of the direction the plane takes becomes Σ cᵢ (row of uᵢ) for its Σ cᵢ uᵢ = v. Together with the
/// node's other rows it says the same, but the node drops out of it as it does on a plane
/// along an axis, and what is left constrains what it follows across the plane only. One axis at a time
/// the rows mix both, what the node follows may be eliminated in the node's place, divided by a small
/// number, and a turned model is no longer the same model. `None` when none of them meets a plane.
fn along_planes<'m>(rows: &[Row<'m>], state: &[State], layout: &DofLayout) -> Option<Vec<Row<'m>>> {
    let free = |d: usize| state.get(d) == Some(&State::Free);
    let coefficient = |terms: &[(usize, f64)], d: usize| terms.iter().find(|t| t.0 == d).map_or(0.0, |t| t.1);
    // The one row each degree of freedom of a mesh node depends by. (Two, a tie and a coupling, are a conflict to report.)
    let mut follows: BTreeMap<usize, usize> = BTreeMap::new();
    let mut twice: BTreeSet<usize> = BTreeSet::new();
    for (i, r) in rows.iter().enumerate().filter(|(_, r)| matches!(r.source, Source::Tie | Source::Coupling) && r.pivot < layout.node_dofs()) {
        if follows.insert(r.pivot, i).is_some() {
            twice.insert(r.pivot);
        }
    }
    follows.retain(|d, _| !twice.contains(d));
    // Per node, the planes so far: the degree of freedom each takes, and its terms without the earlier ones'.
    let mut planes: BTreeMap<usize, Vec<(usize, Vec<(usize, f64)>)>> = BTreeMap::new();
    let mut out: Option<Vec<Row<'m>>> = None;
    for row in rows.iter().filter(|r| matches!(r.source, Source::Symmetry | Source::Support)) {
        if !row.terms.iter().all(|t| !free(t.0) || follows.contains_key(&t.0)) {
            continue;
        }
        let Some((node, _)) = layout.locate(row.pivot) else { continue };
        let before = planes.entry(node).or_default();
        let mut terms: Vec<(usize, f64)> = row.terms.iter().filter(|t| free(t.0)).copied().collect();
        for (taken, earlier) in before.iter() {
            let share = coefficient(&terms, *taken) / coefficient(earlier, *taken);
            terms = combine(terms.into_iter().chain(earlier.iter().map(|t| (t.0, -share * t.1))).filter(|t| t.0 != *taken).collect());
        }
        // The one the elimination takes: the row's own, or the largest.
        let scale = row.terms.iter().fold(0.0f64, |m, t| m.max(t.1.abs()));
        terms.retain(|t| t.1.abs() > NEGLIGIBLE * scale);
        let largest =
            terms.iter().fold(None, |best: Option<&(usize, f64)>, t| if best.is_some_and(|b| b.1.abs() >= t.1.abs()) { best } else { Some(t) });
        let Some(&(taken, c)) = terms.iter().find(|t| t.0 == row.pivot).or(largest) else { continue };
        let parts: Vec<(f64, &Row)> = terms.iter().filter_map(|t| Some((t.1 / c, rows.get(*follows.get(&t.0)?)?))).collect();
        let all = out.get_or_insert_with(|| rows.to_vec());
        if let Some(tie) = follows.get(&taken).and_then(|i| all.get_mut(*i)) {
            tie.terms = combine(parts.iter().flat_map(|(a, r)| r.terms.iter().map(move |t| (t.0, a * t.1))).collect());
            tie.value = parts.iter().map(|(a, r)| a * r.value).sum();
        }
        before.push((taken, terms));
    }
    out
}

/// A constraint row that held only prescribed degrees of freedom when [`Reduction::ordered`] met
/// it, so it was dropped after checking that the values satisfy it: [`Reduction::set_values`]
/// checks it again for the values it sets.
#[derive(Debug, Clone)]
struct Dropped {
    what: &'static str,
    coupling: String,
    /// The prescribed degrees of freedom of the row and their coefficients.
    terms: Vec<(usize, f64)>,
    /// The row's right-hand side as `ordered` used it: the row's value less the constants of the
    /// dependent degrees of freedom it names (a support holding a component at a value), and less
    /// what the row's free degrees of freedom already moved where the step starts.
    rhs: f64,
    /// The prescribed degrees of freedom and the sizes of all the coefficients that were added up to
    /// give `terms`, whose round-off is in them: where those cancel, little else may be left.
    gross: Vec<(usize, f64)>,
    /// The size of what was added up to give `rhs`, for the same reason: the constants of the
    /// dependent ones and the starting displacements' part.
    carried: f64,
    /// The share of those sizes the row may be off by.
    tolerance: f64,
}

impl Dropped {
    /// `expanded`: the row's terms before those of one degree of freedom were added up; `rhs`: its
    /// right-hand side and the size of what gave it.
    /// `start`: the displacements the step's values and rows are measured from. A row dropped while
    /// free degrees of freedom are left in it does not hold them, so it was off by their motion and
    /// stays so: that is not a value the prescribed ones must make up for.
    fn new(
        row: &Row<'_>,
        terms: &[(usize, f64)],
        expanded: &[(usize, f64)],
        (rhs, carried): (f64, f64),
        state: &[State],
        start: Option<&[f64]>,
    ) -> Dropped {
        let held = |t: &&(usize, f64)| state.get(t.0) == Some(&State::Fixed);
        let moved = |t: &(usize, f64)| t.1 * start.and_then(|u| u.get(t.0)).copied().unwrap_or(0.0);
        let free: f64 = terms.iter().filter(|t| state.get(t.0) != Some(&State::Fixed)).map(moved).sum();
        Dropped {
            what: row.source.what(),
            coupling: row.coupling.to_string(),
            terms: terms.iter().filter(held).copied().collect(),
            rhs: rhs + free,
            tolerance: CONSISTENT,
            gross: combine(expanded.iter().filter(held).map(|t| (t.0, t.1.abs())).collect()),
            carried: carried + expanded.iter().chain(&row.terms).map(|t| moved(t).abs()).sum::<f64>(),
        }
    }

    /// Whether `value` (per degree of freedom) breaks the row beyond round-off: Σ c·value − rhs
    /// against the size of what was added up to give them, as `ordered` checked it.
    fn broken_by(&self, value: impl Fn(usize) -> f64) -> bool {
        let part = |t: &(usize, f64)| t.1 * value(t.0);
        let residual: f64 = self.terms.iter().map(part).sum::<f64>() - self.rhs;
        let size: f64 = self.gross.iter().map(|t| part(t).abs()).sum::<f64>() + self.rhs.abs() + self.carried;
        residual.abs() > self.tolerance * size.max(f64::MIN_POSITIVE) && residual.abs() > 0.0
    }
}

/// The map from the free equations and prescribed values to every degree of freedom.
#[derive(Debug, Clone)]
pub struct Reduction {
    /// The degree of freedom of each free equation.
    pub eq_dof: Vec<usize>,
    /// The free equation index of each degree of freedom (`usize::MAX` if not free).
    dof_to_eq: Vec<usize>,
    /// Whether `eq_dof` is strictly increasing (so sorted mesh columns map to sorted reduced
    /// columns without per-row sorting on the plain-selection fast path).
    eq_dof_sorted: bool,
    /// Whether a degree of freedom exists (the mesh nodes', and the reference point directions
    /// some coupling ties).
    pub active: Vec<bool>,
    /// T_f: per degree of freedom, (equation, coefficient).
    free: Terms,
    /// T_fᵀ: per equation, (degree of freedom, coefficient).
    columns: Terms,
    /// T_p: per degree of freedom, (prescribed degree of freedom, coefficient).
    fixed: Terms,
    /// T_p u_p, the motion of the prescribed values alone.
    prescribed_motion: Vec<f64>,
    /// The prescribed values passed to `ordered` (or `set_values`), per degree of freedom (0 where free).
    prescribed_values: Vec<f64>,
    /// The fixed pattern of the finite-rotation coupling rows, once installed.
    kinematic: Option<Kinematic>,
    /// The constant part of `prescribed_motion`, per degree of freedom: the constant a dependent
    /// one carries from the rows' values (zero where none), which `set_values` keeps.
    constant_motion: Vec<f64>,
    /// The rows with only prescribed degrees of freedom left, which `ordered` dropped.
    dropped: Vec<Dropped>,
    /// Whether any degree of freedom depends on others (T is not a plain selection).
    has_dependents: bool,
    /// The degrees of freedom a frictionless or cylindrical support supports (those of its rows
    /// that are not prescribed, and those it holds entirely through couplings and ties): their
    /// share of K u − f is the support's reaction on them and is reported where it acts rather than
    /// carried to prescribed degrees of freedom.
    supports: Vec<bool>,
    /// T_s: per degree of freedom, (inclined plane row, coefficient), how it moves with each
    /// plane row's own value s_k (see the module documentation).
    supported: Terms,
    /// The terms cⱼ of each inclined plane row, where its reaction λ_k cⱼ acts.
    support_rows: Vec<Vec<(usize, f64)>>,
    /// Linear reaction transfer from degrees of freedom held through a grounded connector (and
    /// same-branch symmetry/support rows) back to the grounded/support endpoint degrees of freedom.
    transfer: Terms,
    budget: Budget,
}

/// The memory the reduced matrices may take, checked before they are built: the same budget as
/// [`crate::Limits::max_store_entries`] doubles of 8 bytes.
#[derive(Debug, Clone, Copy)]
pub struct Budget {
    pub max_bytes: usize,
    /// Entries of the assembled mesh pattern.
    pub pattern_entries: usize,
    /// Matrices reduced together (stiffness, and mass for frequency steps).
    pub matrices: usize,
}

impl Budget {
    /// Bytes of `entries` reduced entries: one column index and one value per matrix.
    fn bytes(&self, entries: usize) -> usize {
        entries.saturating_mul(8 * (1 + self.matrices))
    }

    fn exceeded(&self, entries: usize) -> bool {
        entries > self.max_bytes / (8 * (1 + self.matrices))
    }
}

/// Rows per fixed parallel block on the plain-selection (`!has_dependents`) fast path.
///
/// Each row does lightweight work: one sequential pass over `pattern.idx` filtering through
/// `dof_to_eq` and copying values (plus an `O(deg log deg)` sort of a ~1 KB L1-resident
/// `row_pairs` scratch buffer when `!eq_dof_sorted`). On typical 3D solid meshes (~50–80
/// nonzeros/row), 512 rows scan ~25k–40k entries (~400–640 KB of CSR input and output per
/// matrix), fitting inside per-core L2/L3 cache while keeping per-block work well above Rayon
/// task-dispatch overhead (a 24³ hex8 grid with ~39k free equations splits into 77 fixed blocks;
/// small meshes with `n <= 512` run in a single block with zero parallel overhead).
const SELECTION_BLOCK_ROWS: usize = 512;

/// Target number of fixed row blocks on the general (`has_dependents`) path for medium systems.
/// Independent of thread count for bit-for-bit determinism while giving 2×–4× oversubscription on
/// 8–16 core machines so dynamic block claiming balances uneven coupling rows (notably reference
/// point equations clustered at the tail of `eq_dof`).
const GENERAL_TARGET_BLOCKS: usize = 32;

/// Break-even floor for `general_block_rows`: on 3D solid meshes (~50–80 nonzeros/row), 256 rows
/// touch ~13k–20k entries (~200–320 KB of CSR input/output, matching a 256–512 KB per-core L2
/// cache) and amortize Rayon dispatch and block-queue pop overhead; meshes with `n <= 256` run
/// sequentially in one block.
const MIN_GENERAL_BLOCK_ROWS: usize = 256;

/// Upper bound for `general_block_rows` on large systems (`n > 32 * 4096 = 131_072`), matching
/// [`crate::sparse`]'s 4096-row SpMV block size. Keeps per-block CSR traffic (~3–5 MB) within an
/// L3 cache slice and prevents coarse tail blocks from stalling parallel load balance when heavy
/// coupling rows sit at the end of `eq_dof`; because workspaces are allocated once per worker
/// thread and cleared sparsely in `O(touched)`, additional blocks incur zero `O(n)` allocation or
/// memset cost.
const MAX_GENERAL_BLOCK_ROWS: usize = 4096;

/// Rows per fixed parallel block on the general (`has_dependents`) path.
///
/// Targets [`GENERAL_TARGET_BLOCKS`] fixed blocks, clamped to
/// `MIN_GENERAL_BLOCK_ROWS..=MAX_GENERAL_BLOCK_ROWS` so small meshes stay L2-sized above the
/// threading break-even and multi-million-DOF meshes keep fine-grained L3-sized load balancing.
fn general_block_rows(n: usize) -> usize {
    n.div_ceil(GENERAL_TARGET_BLOCKS).clamp(MIN_GENERAL_BLOCK_ROWS, MAX_GENERAL_BLOCK_ROWS)
}

/// An empty vector with room for `n` elements, or a limit error when the memory is not there.
fn reserved<T>(n: usize) -> Result<Vec<T>> {
    let mut v = Vec::new();
    v.try_reserve_exact(n)
        .map_err(|_| Error::Limit(format!("cannot allocate {} for the reduced matrices", gigabytes(n.saturating_mul(std::mem::size_of::<T>())))))?;
    Ok(v)
}

/// A vector of `n` copies of `fill`, or a limit error when the memory is not there.
fn allocated<T: Copy>(n: usize, fill: T) -> Result<Vec<T>> {
    let mut v = reserved(n)?;
    v.resize(n, fill);
    Ok(v)
}

/// Choose how many per-thread workspaces of `bytes_per_worker` fit alongside `used_bytes` within
/// `max_bytes`, capped at `max_workers`. Returns [`Error::Limit`] when even one workspace would
/// exceed `max_bytes` (or overflow `usize`).
fn workspace_workers(bytes_per_worker: usize, used_bytes: usize, max_bytes: usize, max_workers: usize) -> Result<usize> {
    if bytes_per_worker == 0 || max_workers == 0 {
        return Ok(0);
    }
    let Some(min_total) = used_bytes.checked_add(bytes_per_worker) else {
        return Err(Error::Limit(format!(
            "the reduced matrices need more than {} including reduction workspace (the limit is {})",
            gigabytes(usize::MAX),
            gigabytes(max_bytes)
        )));
    };
    if min_total > max_bytes {
        return Err(Error::Limit(format!(
            "the reduced matrices need more than {} including reduction workspace (the limit is {})",
            gigabytes(min_total),
            gigabytes(max_bytes)
        )));
    }
    let remaining = max_bytes.saturating_sub(used_bytes);
    Ok((remaining / bytes_per_worker).clamp(1, max_workers))
}

/// Per-worker reusable symbolic workspace for [`Reduction::reduce_general`].
///
/// `mark` is allocated once (1 byte per equation) and kept all-zero between rows by sparsely
/// clearing only `touched` entries (`O(touched)` per row/block, never an `O(n)` memset).
struct SymbolicWorkspace {
    mark: Vec<u8>,
    touched: Vec<usize>,
}

impl SymbolicWorkspace {
    fn new(n: usize) -> Result<Self> {
        Ok(Self { mark: allocated(n, 0u8)?, touched: Vec::new() })
    }

    /// Sparsely clear every touched `mark` entry back to `0` in `O(touched)` time.
    fn clear_touched(&mut self) -> usize {
        let count = self.touched.len();
        for &f in &self.touched {
            if let Some(m) = self.mark.get_mut(f) {
                *m = 0;
            }
        }
        count
    }
}

/// Per-worker reusable numeric workspace for [`Reduction::reduce_general`].
///
/// Reuses `mark` and `touched` from the symbolic pass and allocates `acc` once per worker thread;
/// `acc[f]` is initialized lazily on first touch of `f` in each row, and only `mark[f]` for
/// `f in &touched` is cleared at row end (`O(touched)`).
struct NumericWorkspace<const M: usize> {
    mark: Vec<u8>,
    acc: Vec<[f64; M]>,
    touched: Vec<usize>,
}

impl<const M: usize> NumericWorkspace<M> {
    fn from_symbolic(sym: SymbolicWorkspace, n: usize) -> Result<Self> {
        Ok(Self { mark: sym.mark, acc: allocated(n, [0.0; M])?, touched: sym.touched })
    }

    /// Sparsely clear every touched `mark` entry back to `0` in `O(touched)` time.
    fn clear_touched(&mut self) -> usize {
        let count = self.touched.len();
        for &f in &self.touched {
            if let Some(m) = self.mark.get_mut(f) {
                *m = 0;
            }
        }
        count
    }
}

/// Safe entry range of row `dof` in `pattern`.
fn row_bounds(pattern: &Csr, dof: usize) -> std::ops::Range<usize> {
    let start = pattern.ptr.get(dof).copied().unwrap_or(0);
    let end = pattern.ptr.get(dof + 1).copied().unwrap_or(0).min(pattern.idx.len());
    if start <= end { start..end } else { 0..0 }
}

/// Split the preallocated reduced `idx` and `vals` buffers into disjoint per-block mutable slices
/// matching `fieldcraft_parallel::blocks(n, block_rows)` and row offsets `ptr`.
fn split_output_blocks<'a, const M: usize>(
    n: usize,
    block_rows: usize,
    ptr: &[usize],
    idx: &'a mut [usize],
    vals: &'a mut [Vec<f64>; M],
) -> Result<Vec<(std::ops::Range<usize>, &'a mut [usize], [&'a mut [f64]; M])>> {
    let mut idx_rem = idx;
    let mut val_rems: [&mut [f64]; M] = vals.each_mut().map(Vec::as_mut_slice);
    let mut tasks = reserved(n.div_ceil(block_rows.max(1)))?;
    for range in fieldcraft_parallel::blocks(n, block_rows) {
        let start = ptr.get(range.start).copied().unwrap_or(0);
        let end = ptr.get(range.end).copied().unwrap_or(start);
        let block_nnz = end.saturating_sub(start);
        let (idx_head, idx_tail) = idx_rem.split_at_mut(block_nnz.min(idx_rem.len()));
        idx_rem = idx_tail;
        let mut val_heads: [&mut [f64]; M] = std::array::from_fn(|_| Default::default());
        for i in 0..M {
            let rem = std::mem::take(&mut val_rems[i]);
            let (head, tail) = rem.split_at_mut(block_nnz.min(rem.len()));
            val_heads[i] = head;
            val_rems[i] = tail;
        }
        tasks.push((range, idx_head, val_heads));
    }
    Ok(tasks)
}

/// Assemble the `M` reduced matrices without cloning `ptr`/`idx` for the last matrix, and mirror
/// the lower triangle onto the upper one when `mirror` is set (in parallel across `M > 1`).
fn finish_reduced<const M: usize>(n: usize, ptr: Vec<usize>, idx: Vec<usize>, vals: [Vec<f64>; M], mirror: bool) -> [Csr; M] {
    let mut ptr_opt = Some(ptr);
    let mut idx_opt = Some(idx);
    let mut rem = M;
    let mut out = vals.map(|val| {
        rem -= 1;
        let (p, i) = if rem == 0 {
            (ptr_opt.take().unwrap_or_default(), idx_opt.take().unwrap_or_default())
        } else {
            (ptr_opt.clone().unwrap_or_default(), idx_opt.clone().unwrap_or_default())
        };
        Csr { n, ptr: p, idx: i, val }
    });
    if mirror {
        fieldcraft_parallel::for_each_mut(&mut out, |_, m| m.mirror_lower());
    }
    out
}

pub(crate) fn gigabytes(bytes: usize) -> String {
    format!("{:.2} GB", bytes as f64 / GIGABYTE)
}

/// Compute a fill-reducing order of the physical (non-slave) layout slots on the sparsity graph
/// **after** constraint elimination (ties, couplings, connectors, inclined symmetries, supports,
/// and prescribed boundary conditions).
///
/// Eliminated slave-only mesh slots (those with at least one `State::Dependent` DOF and no
/// `State::Free` DOF) are omitted from the compacted graph and their incident edges are projected
/// onto their free master slots through `T_f`. Non-slave mesh slots — including fully `State::Fixed`
/// Dirichlet boundary slots — stay as vertices so the nested-dissection partition follows the
/// physical mesh geometry regardless of which boundary nodes are constrained (and tie-free models
/// keep their geometric mesh partition unchanged). Two retained mesh slots `u` and `v` are adjacent
/// in the reduced graph whenever a pair `(s, t)` in `graph` (over all `0..graph_slots`, including
/// reference-point slots when `graph` carries discrete or generalized-plane-strain blocks on them)
/// connects a slot `s` whose degrees of freedom depend on `u` (directly or through `exprs`) with a
/// slot `t` whose degrees of freedom depend on `v`. Ordering that graph sees connections introduced
/// by ties, couplings, and connectors, so nested dissection puts interface layers into separators
/// rather than treating tied parts as disconnected components. Free reference-point slots follow
/// the mesh slots so coupling hubs stay last as top-level separators.
fn post_elimination_order(
    layout: &DofLayout,
    graph: &NodeGraph,
    xyz: &[[f64; 3]],
    state: &[State],
    exprs: &[Vec<(usize, f64)>],
    budget: Budget,
) -> Result<Vec<usize>> {
    let n = layout.dofs();
    let num_slots = layout.slots();
    let mesh_slots = layout.nodes() + layout.edges() + layout.faces();
    if xyz.len() != mesh_slots {
        return Err(Error::Internal(format!("node coordinate count {} does not match mesh slot count {mesh_slots}", xyz.len())));
    }
    let graph_slots = graph.adjacency.len().min(num_slots);
    let ref_slots: Vec<usize> = (mesh_slots..num_slots).filter(|&slot| layout.range(slot).any(|d| state.get(d) == Some(&State::Free))).collect();
    if mesh_slots == 0 {
        return Ok(ref_slots);
    }

    // Without constraint expressions every mesh slot is non-slave and `T_f` is the identity on
    // `0..mesh_slots`, so the mesh slice of `graph` already is the post-elimination slot graph
    // (entries `>= mesh_slots` in adjacency rows are ignored by `fill_reducing_order`). Borrow it
    // directly instead of copying the graph.
    if exprs.is_empty()
        && let Some(mesh_adj) = graph.adjacency.get(..mesh_slots)
    {
        let mut ordered = crate::ordering::fill_reducing_order(xyz, mesh_adj);
        ordered.extend(ref_slots);
        return Ok(ordered);
    }

    // Compact the ordering graph to physical (non-slave) mesh slots: drop slave-only slots that
    // were eliminated onto masters (so tied interfaces merge onto the master vertices cleanly),
    // while retaining `State::Fixed` boundary slots so nested dissection partitions the physical
    // mesh geometry consistently across boundary-condition sets.
    let mut kept_mesh: Vec<usize> = Vec::with_capacity(mesh_slots);
    let mut kept_is_free: Vec<bool> = Vec::with_capacity(mesh_slots);
    let mut slot_to_compact = vec![usize::MAX; mesh_slots];
    for s in 0..mesh_slots {
        let has_dependent = layout.range(s).any(|d| matches!(state.get(d), Some(State::Dependent(_))));
        let has_free = layout.range(s).any(|d| state.get(d) == Some(&State::Free));
        if !has_dependent || has_free {
            if let Some(slot) = slot_to_compact.get_mut(s) {
                *slot = kept_mesh.len();
            }
            kept_mesh.push(s);
            kept_is_free.push(has_free);
        }
    }
    let kept_count = kept_mesh.len();
    if kept_count == 0 {
        return Ok(ref_slots);
    }

    let reduced_adj: Vec<Vec<usize>> = {
        // Map every global DOF to its layout slot in O(n).
        let mut dof_slot = vec![usize::MAX; n];
        for slot in 0..num_slots {
            for d in layout.range(slot) {
                if let Some(s) = dof_slot.get_mut(d) {
                    *s = slot;
                }
            }
        }
        // For each slot `s` in `0..graph_slots` (including reference-point slots when present in
        // `graph`), `target[s]` holds the unique compacted mesh-slot indices `s` depends on
        // through T_f; `sources[u]` is its transpose. Retained non-slave mesh slots map to their
        // own compacted vertex, while dependent slave slots project only onto their free masters.
        let mut target: Vec<Vec<usize>> = Vec::with_capacity(graph_slots);
        let mut sources: Vec<Vec<usize>> = vec![Vec::new(); kept_count];
        let mut slot_mark = vec![usize::MAX; kept_count];
        for s in 0..graph_slots {
            let mut row = Vec::new();
            if s < mesh_slots
                && let Some(&cu) = slot_to_compact.get(s)
                && cu < kept_count
                && let Some(mk) = slot_mark.get_mut(cu)
                && *mk != s
            {
                *mk = s;
                row.push(cu);
                if let Some(src) = sources.get_mut(cu) {
                    src.push(s);
                }
            }
            for d in layout.range(s) {
                if let Some(State::Dependent(e)) = state.get(d).copied() {
                    for &(f_dof, _) in exprs.get(e).map(Vec::as_slice).unwrap_or_default() {
                        if state.get(f_dof) == Some(&State::Free) {
                            let f_slot = dof_slot.get(f_dof).copied().unwrap_or(usize::MAX);
                            if f_slot < mesh_slots
                                && let Some(&cu) = slot_to_compact.get(f_slot)
                                && cu < kept_count
                                && let Some(mk) = slot_mark.get_mut(cu)
                                && *mk != s
                            {
                                *mk = s;
                                row.push(cu);
                                if let Some(src) = sources.get_mut(cu) {
                                    src.push(s);
                                }
                            }
                        }
                    }
                }
            }
            target.push(row);
        }
        // Build the reduced slot adjacency T_fᵀ G T_f over the `kept_count` retained mesh slots,
        // enforcing the same memory budget as `Reduction::reduce`: only pairs `(u, v)` where both
        // slots carry at least one `State::Free` DOF produce structural entries in the DOF-level
        // reduced matrix (fully fixed boundary slots stay as geometric vertices for nested
        // dissection and never receive projected constraint edges, so they are not charged against
        // the reduced-matrix budget).
        let mut mark = vec![usize::MAX; kept_count];
        let mut adj: Vec<Vec<usize>> = Vec::with_capacity(kept_count);
        let mut total_free_pairs = 0usize;
        for u in 0..kept_count {
            let mut row = Vec::new();
            for &s in sources.get(u).map(Vec::as_slice).unwrap_or_default() {
                for &t in graph.adjacency.get(s).map(Vec::as_slice).unwrap_or_default() {
                    for &v in target.get(t).map(Vec::as_slice).unwrap_or_default() {
                        if let Some(mk) = mark.get_mut(v)
                            && *mk != u
                        {
                            *mk = u;
                            row.push(v);
                        }
                    }
                }
            }
            if kept_is_free.get(u).copied().unwrap_or(false) {
                let free_pairs = row.iter().filter(|&&v| kept_is_free.get(v).copied().unwrap_or(false)).count();
                total_free_pairs = total_free_pairs.saturating_add(free_pairs);
                if budget.exceeded(total_free_pairs) {
                    return Err(Error::Limit(format!(
                        "the reduced matrices need more than {} (the limit is {}); couplings tie too many nodes together",
                        gigabytes(budget.bytes(total_free_pairs)),
                        gigabytes(budget.max_bytes)
                    )));
                }
            }
            row.sort_unstable();
            adj.push(row);
        }
        adj
    };

    let reduced_xyz: Vec<[f64; 3]> = kept_mesh
        .iter()
        .map(|&s| xyz.get(s).copied().ok_or_else(|| Error::Internal(format!("missing coordinate for mesh slot {s}"))))
        .collect::<Result<Vec<_>>>()?;
    let compact_order = crate::ordering::fill_reducing_order(&reduced_xyz, &reduced_adj);
    let mut ordered: Vec<usize> = compact_order.into_iter().filter_map(|c| kept_mesh.get(c).copied()).collect();
    ordered.extend(ref_slots);
    Ok(ordered)
}

impl Reduction {
    /// Eliminate the prescribed values (`prescribed(active)` gives them) and the constraint rows,
    /// then compute a fill-reducing equation order on the post-elimination slot graph built from
    /// `graph` and mesh-node coordinates `xyz` (reference-point equations follow the mesh ones).
    /// `layout` numbers the degrees of freedom (mesh nodes, then reference points) and `extra`
    /// lists the reference point ones that exist without a row (discrete elements); a heat
    /// transfer model passes its temperatures and none.
    ///
    /// A distributing coupling whose reference point is held makes one of its nodes depend on
    /// all the others, which couples every coupled degree of freedom with every other: a dense
    /// (3N)² block in the reduced matrix. Its size is checked against `budget` before anything is
    /// built.
    pub fn ordered(
        layout: &DofLayout,
        extra: impl Iterator<Item = usize>,
        graph: &NodeGraph,
        xyz: &[[f64; 3]],
        rows: &[Row],
        prescribed: impl FnOnce(&[bool]) -> Result<Vec<Option<f64>>>,
        budget: Budget,
    ) -> Result<Reduction> {
        Self::continued(layout, extra, graph, xyz, rows, prescribed, None, budget)
    }

    /// [`Reduction::ordered`] of a step that starts from the displacements `start`: `rows` and
    /// `prescribed` give what is left to move from there.
    #[allow(clippy::too_many_arguments)]
    pub fn continued(
        layout: &DofLayout,
        extra: impl Iterator<Item = usize>,
        graph: &NodeGraph,
        xyz: &[[f64; 3]],
        rows: &[Row],
        prescribed: impl FnOnce(&[bool]) -> Result<Vec<Option<f64>>>,
        start: Option<&[f64]>,
        budget: Budget,
    ) -> Result<Reduction> {
        Self::build_with_order(layout, extra, rows, prescribed, start, budget, |state, exprs| {
            post_elimination_order(layout, graph, xyz, state, exprs, budget)
        })
    }

    #[cfg(test)]
    fn with_order(
        layout: &DofLayout,
        extra: impl Iterator<Item = usize>,
        order: &[usize],
        rows: &[Row],
        prescribed: impl FnOnce(&[bool]) -> Result<Vec<Option<f64>>>,
        budget: Budget,
    ) -> Result<Reduction> {
        Self::build_with_order(layout, extra, rows, prescribed, None, budget, |_, _| Ok(order.iter().copied().chain(0..layout.slots()).collect()))
    }

    fn build_with_order(
        layout: &DofLayout,
        extra: impl Iterator<Item = usize>,
        rows: &[Row],
        prescribed: impl FnOnce(&[bool]) -> Result<Vec<Option<f64>>>,
        start: Option<&[f64]>,
        budget: Budget,
        slot_order_fn: impl FnOnce(&[State], &[Vec<(usize, f64)>]) -> Result<Vec<usize>>,
    ) -> Result<Reduction> {
        let n = layout.dofs();
        let mesh_dofs = layout.node_dofs();
        let active = active_dofs(layout, extra, rows);
        let prescribed = prescribed(&active)?;
        let mut state: Vec<State> = (0..n)
            .map(|d| match (active.get(d).copied().unwrap_or(false), prescribed.get(d).copied().flatten()) {
                (false, _) => State::Inactive,
                (true, Some(_)) => State::Fixed,
                (true, None) => State::Free,
            })
            .collect();
        let values: Vec<f64> = (0..n).map(|d| prescribed.get(d).copied().flatten().unwrap_or(0.0)).collect();
        let turned = along_planes(rows, &state, layout);
        let rows = turned.as_deref().unwrap_or(rows);
        let mut dropped: Vec<Dropped> = Vec::new();
        // Dense blocks: the mesh degrees of freedom of the rows meant to eliminate a held
        // reference point, one block per coupling.
        let mut coupled: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
        for row in rows {
            if row.pivot >= mesh_dofs && state.get(row.pivot) == Some(&State::Fixed) {
                coupled.entry(row.coupling).or_default().extend(row.terms.iter().map(|t| t.0).filter(|d| *d < mesh_dofs));
            }
        }
        let mut blocks: Vec<(&str, usize, usize)> = Vec::new();
        for (name, mut dofs) in coupled {
            dofs.sort_unstable();
            dofs.dedup();
            let mut nodes: Vec<usize> = dofs.iter().filter_map(|d| layout.locate(*d).map(|(slot, _)| slot)).collect();
            nodes.dedup();
            blocks.push((name, nodes.len(), dofs.len().saturating_mul(dofs.len())));
        }
        let dense: usize = blocks.iter().fold(0, |a, b| a.saturating_add(b.2));
        if dense > 0 && budget.exceeded(budget.pattern_entries.saturating_add(dense)) {
            let (name, nodes, _) = blocks.iter().max_by_key(|b| b.2).copied().unwrap_or(("?", 0, 0));
            return Err(Error::Limit(format!(
                "distributing coupling `{name}` couples {nodes} nodes and its reference point is held, which ties every coupled node to every other: the reduced stiffness needs about {} (the limit is {}); split the surface into smaller couplings, hold the surface itself, or use a kinematic coupling",
                gigabytes(budget.bytes(budget.pattern_entries.saturating_add(dense))),
                gigabytes(budget.max_bytes)
            )));
        }
        // Dependent expressions in free and prescribed degrees of freedom, and for each free
        // degree of freedom the expressions that use it (possibly listed twice).
        let mut exprs: Vec<Vec<(usize, f64)>> = Vec::new();
        // Reaction-transfer expressions keeping support/grounded pivots as leaves so reactions at
        // free endpoints held through grounded connectors transfer back to the grounded endpoint.
        let mut react_exprs: Vec<Vec<(usize, f64)>> = Vec::new();
        // The constant of each expression: a dependent degree of freedom is Σ eⱼ uⱼ + its constant,
        // zero but where a row has a value (a cylindrical support's non-zero component).
        let mut constants: Vec<f64> = Vec::new();
        // The row each expression came from (for messages).
        let mut made_by: Vec<(Source, &str)> = Vec::new();
        let mut users: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        // Whether each expression is held by a frictionless or cylindrical support: made by a
        // support row, or by a row (a coupling, a tie) that substituted such an expression, or
        // since given one in place of its pivot. Whatever the rows' order, a degree of freedom a
        // support holds through a chain of couplings ends up flagged (see `supports` below).
        let mut held_by_support: Vec<bool> = Vec::new();
        // The terms of each inclined plane row; its own value s_k is the term n + k of the
        // expressions (an index no degree of freedom has, never free, never prescribed, so it
        // changes neither T_f nor T_p).
        let mut support_rows: Vec<Vec<(usize, f64)>> = Vec::new();
        let mut react_users: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        // The degrees of freedom of nodes on inclined planes and frictionless or cylindrical supports.
        let mut planes: BTreeSet<usize> = BTreeSet::new();
        let mut held_by_grounded: Vec<bool> = Vec::new();
        for row in rows {
            let scale = row.terms.iter().fold(0.0f64, |m, t| m.max(t.1.abs()));
            if !(scale > 0.0 && scale.is_finite() && row.value.is_finite()) {
                return Err(Error::Invalid(format!("{} `{}`: a constraint with no finite coefficient", row.source.what(), row.coupling)));
            }
            // The row in current free and prescribed degrees of freedom, and its right-hand side
            // less the constants of the dependent ones it names.
            let is_support_source = matches!(row.source, Source::Support | Source::Connector { grounded: true });
            // A plane's own reaction is its multiplier (T_s); the transfer treats its pivot as a leaf.
            let react_leaf = is_support_source || row.source == Source::Symmetry;
            let mut expanded = Vec::with_capacity(row.terms.len());
            let mut react_expanded = if react_leaf { Vec::new() } else { Vec::with_capacity(row.terms.len()) };
            let mut rhs = row.value;
            // The size of what was added up to give it.
            let mut carried = row.value.abs();
            let mut by_support = is_support_source;
            let mut by_grounded = matches!(row.source, Source::Connector { grounded: true });
            for &(dof, c) in &row.terms {
                match state.get(dof).copied() {
                    Some(State::Free | State::Fixed) => {
                        expanded.push((dof, c));
                        if !react_leaf {
                            react_expanded.push((dof, c));
                        }
                    }
                    Some(State::Dependent(e)) => {
                        expanded.extend(exprs.get(e).into_iter().flatten().map(|t| (t.0, c * t.1)));
                        if !react_leaf {
                            react_expanded.extend(react_exprs.get(e).into_iter().flatten().map(|t| (t.0, c * t.1)));
                        }
                        let constant = c * constants.get(e).copied().unwrap_or(0.0);
                        rhs -= constant;
                        carried += constant.abs();
                        by_support |= held_by_support.get(e).copied().unwrap_or(false);
                        by_grounded |= held_by_grounded.get(e).copied().unwrap_or(false);
                    }
                    Some(State::Inactive) | None => return Err(Error::Internal("a constraint on a missing degree of freedom".into())),
                }
            }
            if matches!(row.source, Source::Symmetry | Source::Support) {
                planes.extend(row.terms.iter().map(|t| t.0));
            }
            // Of the row as it was given, if that is more: a node on two planes has nothing left to
            // expand to, and what its row leaves on the others is small beside the row all the same.
            let given: f64 = row.terms.iter().map(|t| t.1.abs()).sum();
            let gross = expanded.iter().filter(|t| t.0 < n).map(|t| t.1.abs()).sum::<f64>().max(given);
            if row.source == Source::Symmetry {
                expanded.push((n + support_rows.len(), -1.0));
                support_rows.push(row.terms.clone());
            }
            let terms = combine(expanded.clone());
            let candidate = |t: &&(usize, f64)| state.get(t.0) == Some(&State::Free) && t.1.abs() > NEGLIGIBLE * scale;
            let intended = terms.iter().filter(candidate).find(|t| t.0 == row.pivot);
            let largest = terms.iter().filter(candidate).fold(None, |best: Option<&(usize, f64)>, t| match best {
                Some(b) if b.1.abs() >= t.1.abs() => Some(b),
                _ => Some(t),
            });
            // A coupling whose node is held already says something of its reference point alone, and for
            // a third node on one line, or a fourth on one plane, nothing new: its coefficients cancel,
            // but for the last digits of the nodes' places. Taken for a constraint, those would hold the
            // point where it is free to turn, or give motions divided by round-off. A coefficient counts
            // against all that was added up to give it, so that arms are measured against arms. What is
            // dropped holds to that share of the motion, as its values need to.
            let cancelled = |t: &(usize, f64)| t.1.abs() < NEARLY_REPEATED * expanded.iter().filter(|e| e.0 == t.0).map(|e| e.1.abs()).sum::<f64>();
            if row.source == Source::Coupling && intended.is_none() && terms.iter().filter(candidate).all(cancelled) {
                let left = Dropped { tolerance: NEARLY_REPEATED, ..Dropped::new(row, &terms, &expanded, (rhs, carried), &state, start) };
                if left.broken_by(|d| values.get(d).copied().unwrap_or(0.0)) {
                    return Err(Error::Invalid(format!(
                        "{} `{}` contradicts the prescribed values (boundary conditions or couplings hold its nodes in a way it cannot follow)",
                        row.source.what(),
                        row.coupling
                    )));
                }
                dropped.push(left);
                continue;
            }
            // A tie whose secondary node is held already: what is left of the row must be a
            // constraint of its own, not the difference of two near copies of one.
            let nearly_repeated = row.source == Source::Tie && intended.is_none() && largest.is_some_and(|t| t.1.abs() < NEARLY_REPEATED * gross);
            // Held by a prescribed value (the secondary surface meeting a boundary condition or an
            // axis-aligned symmetry plane: a crosspoint), the row can only constrain main degrees
            // of freedom, and nearly repeated, what it adds is the mortar condition of a node
            // whose motion is already given: its weights on main nodes off the boundary do not
            // vanish (the dual basis spreads over the node's faces), so after the substitutions
            // a small but real constraint is left, not round-off (1.3e-6 of the coefficients that
            // cancelled to give it where a tet face meets a symmetry plane, #540; round-off would
            // be ~1e-14 there). Eliminating it divides by that smallness; dropping it leaves the
            // tie off by that fraction at the crosspoint, below the discretization error. So it
            // is dropped, with the same threshold that calls it a near repeat. A node an inclined
            // plane or a frictionless support holds is the same crosspoint ([`along_planes`]). A
            // secondary degree of freedom another constraint already eliminated (a node secondary in
            // two ties, a tie and a coupling) is a real conflict and still refused (#389).
            let shared = |t: &(usize, f64)| match state.get(t.0) {
                Some(State::Dependent(e)) => made_by
                    .get(*e)
                    .is_some_and(|(k, name)| !matches!(k, Source::Symmetry | Source::Support) && (*k, *name) != (row.source, row.coupling)),
                _ => false,
            };
            let crosspoint = || state.get(row.pivot) == Some(&State::Fixed) || planes.contains(&row.pivot) && !row.terms.iter().any(shared);
            if nearly_repeated && crosspoint() {
                // Still consistent with the prescribed values, or a contradiction.
                let left = Dropped::new(row, &terms, &expanded, (rhs, carried), &state, start);
                if left.broken_by(|d| values.get(d).copied().unwrap_or(0.0)) {
                    return Err(Error::Invalid(format!(
                        "{} `{}` contradicts the prescribed values (boundary conditions or couplings hold its nodes in a way it cannot follow)",
                        row.source.what(),
                        row.coupling
                    )));
                }
                dropped.push(left);
                continue;
            }
            if nearly_repeated {
                let mut others: Vec<String> = row
                    .terms
                    .iter()
                    .filter_map(|t| match state.get(t.0) {
                        Some(State::Dependent(e)) => made_by.get(*e).map(|(k, n)| format!("{} `{n}`", k.what())),
                        _ => None,
                    })
                    .filter(|o| *o != format!("tie `{}`", row.coupling))
                    .collect();
                others.sort_unstable();
                others.dedup();
                return Err(Error::Invalid(format!(
                    "tie `{}` conflicts with {}: they hold the same nodes almost alike (a node secondary in two ties, or two ties on one interface), which over-constrains the model; keep one of them there",
                    row.coupling,
                    if others.is_empty() { "the constraints before it".to_string() } else { others.join(", ") }
                )));
            }
            let Some(&(pivot, cp)) = intended.or(largest) else {
                // Only prescribed degrees of freedom (or round-off) are left.
                let left = Dropped::new(row, &terms, &expanded, (rhs, carried), &state, start);
                if left.broken_by(|d| values.get(d).copied().unwrap_or(0.0)) {
                    return Err(Error::Invalid(format!(
                        "{} `{}` contradicts the prescribed values (boundary conditions or couplings hold its nodes in a way it cannot follow)",
                        row.source.what(),
                        row.coupling
                    )));
                }
                dropped.push(left);
                continue;
            };
            let expr: Vec<(usize, f64)> = terms.iter().filter(|t| t.0 != pivot).map(|t| (t.0, -t.1 / cp)).collect();
            let react_expr: Vec<(usize, f64)> = if react_leaf {
                vec![(pivot, 1.0)]
            } else {
                let react_terms = combine(react_expanded);
                react_terms.iter().filter(|t| t.0 != pivot).map(|t| (t.0, -t.1 / cp)).collect()
            };
            let constant = rhs / cp;
            let free_terms: Vec<usize> = expr.iter().filter(|t| state.get(t.0) == Some(&State::Free)).map(|t| t.0).collect();
            let react_free_terms: Vec<usize> = react_expr.iter().filter(|t| state.get(t.0) == Some(&State::Free)).map(|t| t.0).collect();
            // Substitute the pivot in the expressions that use it.
            if let Some(mut using) = users.remove(&pivot) {
                using.sort_unstable();
                using.dedup();
                for u in using {
                    let Some(e) = exprs.get_mut(u) else { continue };
                    let Ok(at) = e.binary_search_by_key(&pivot, |t| t.0) else { continue };
                    let a = e.remove(at).1;
                    let merged = combine(e.drain(..).chain(expr.iter().map(|t| (t.0, a * t.1))).collect());
                    *e = merged;
                    if by_support && let Some(h) = held_by_support.get_mut(u) {
                        *h = true;
                    }
                    if constant != 0.0
                        && let Some(k) = constants.get_mut(u)
                    {
                        *k += a * constant;
                    }
                    for &dof in &free_terms {
                        users.entry(dof).or_default().push(u);
                    }
                }
            }
            if let Some(mut using) = react_users.remove(&pivot) {
                using.sort_unstable();
                using.dedup();
                for u in using {
                    let Some(e) = react_exprs.get_mut(u) else { continue };
                    let Ok(at) = e.binary_search_by_key(&pivot, |t| t.0) else { continue };
                    let a = e.remove(at).1;
                    let merged = combine(e.drain(..).chain(react_expr.iter().map(|t| (t.0, a * t.1))).collect());
                    *e = merged;
                    if by_grounded && let Some(g) = held_by_grounded.get_mut(u) {
                        *g = true;
                    }
                    for &dof in &react_free_terms {
                        react_users.entry(dof).or_default().push(u);
                    }
                }
            }
            let index = exprs.len();
            for &dof in &free_terms {
                users.entry(dof).or_default().push(index);
            }
            for &dof in &react_free_terms {
                react_users.entry(dof).or_default().push(index);
            }
            exprs.push(expr);
            react_exprs.push(react_expr);
            constants.push(constant);
            held_by_support.push(by_support);
            held_by_grounded.push(by_grounded);
            made_by.push((row.source, row.coupling));
            if let Some(s) = state.get_mut(pivot) {
                *s = State::Dependent(index);
            }
        }
        // Equations: free degrees of freedom in the fill-reducing order computed on the
        // post-elimination slot graph (reference-point equations following).
        let mut eq = vec![usize::MAX; n];
        let mut eq_dof = Vec::new();
        let slot_order = slot_order_fn(&state, &exprs)?;
        for dof in slot_order.into_iter().flat_map(|slot| layout.range(slot)) {
            if state.get(dof) == Some(&State::Free)
                && let Some(e) = eq.get_mut(dof)
                && *e == usize::MAX
            {
                *e = eq_dof.len();
                eq_dof.push(dof);
            }
        }
        if state.iter().enumerate().any(|(d, s)| *s == State::Free && eq.get(d) == Some(&usize::MAX)) {
            return Err(Error::Internal("the node order misses a degree of freedom".into()));
        }
        let (mut free, mut fixed, mut supported) = (Terms::default(), Terms::default(), Terms::default());
        for dof in 0..n {
            match state.get(dof).copied().unwrap_or(State::Inactive) {
                State::Free => {
                    free.push_row(std::iter::once((eq.get(dof).copied().unwrap_or(0), 1.0)));
                    fixed.push_row(std::iter::empty());
                    supported.push_row(std::iter::empty());
                }
                State::Fixed => {
                    free.push_row(std::iter::empty());
                    fixed.push_row(std::iter::once((dof, 1.0)));
                    supported.push_row(std::iter::empty());
                }
                State::Dependent(e) => {
                    let expr = exprs.get(e).map(Vec::as_slice).unwrap_or_default();
                    let state = &state;
                    let on = |want: State| expr.iter().filter(move |t| state.get(t.0) == Some(&want));
                    free.push_row(on(State::Free).map(|t| (eq.get(t.0).copied().unwrap_or(0), t.1)));
                    fixed.push_row(on(State::Fixed).copied());
                    supported.push_row(expr.iter().filter(|t| t.0 >= n).map(|t| (t.0 - n, t.1)));
                }
                State::Inactive => {
                    free.push_row(std::iter::empty());
                    fixed.push_row(std::iter::empty());
                    supported.push_row(std::iter::empty());
                }
            }
        }
        let constant_motion: Vec<f64> = (0..n)
            .map(|d| match state.get(d) {
                Some(State::Dependent(e)) => constants.get(*e).copied().unwrap_or(0.0),
                _ => 0.0,
            })
            .collect();
        let prescribed_motion = (0..n)
            .map(|d| {
                let held: f64 = fixed.row(d).map(|(p, c)| c * values.get(p).copied().unwrap_or(0.0)).sum();
                match constant_motion.get(d) {
                    Some(k) if *k != 0.0 => held + k,
                    _ => held,
                }
            })
            .collect();
        let columns = free.transpose(eq_dof.len());
        // The degrees of freedom whose out-of-balance force is itself a frictionless or cylindrical
        // support's reaction: those its rows name, and those it holds entirely through the
        // couplings and ties that reach it: dependent, held, and with neither a free nor a
        // prescribed degree of freedom left in their expression. These have no T_p to carry their
        // out-of-balance force to a prescribed degree of freedom, so without them it is lost: the
        // load on a reference point coupled to a supported face (the point has no stiffness: g is
        // the load), or the element forces at another node coupled to that point. A held degree of
        // freedom that keeps a prescribed one in its expression still reports through T_p, where it
        // did.
        let mut supports = vec![false; n];
        let named = rows
            .iter()
            .filter(|r| matches!(r.source, Source::Support | Source::Connector { grounded: true }))
            .flat_map(|r| r.terms.iter().map(|t| t.0));
        for dof in named {
            if state.get(dof) != Some(&State::Fixed)
                && let Some(x) = supports.get_mut(dof)
            {
                *x = true;
            }
        }
        let mut transfer = Terms::default();
        for dof in 0..n {
            if supports.get(dof).copied().unwrap_or(false) {
                transfer.push_row(std::iter::empty());
                continue;
            }
            match state.get(dof).copied() {
                Some(State::Dependent(e))
                    if !held_by_grounded.get(e).copied().unwrap_or(false)
                        && held_by_support.get(e).copied().unwrap_or(false)
                        && exprs.get(e).is_some_and(Vec::is_empty)
                        && !matches!(made_by.get(e), Some((Source::Connector { grounded: false }, _))) =>
                {
                    if state.get(dof) != Some(&State::Fixed)
                        && let Some(x) = supports.get_mut(dof)
                    {
                        *x = true;
                    }
                    transfer.push_row(std::iter::empty());
                }
                Some(State::Dependent(e)) => {
                    let supports_ref = &supports;
                    let terms = react_exprs.get(e).map(Vec::as_slice).unwrap_or_default();
                    transfer.push_row(terms.iter().copied().filter(|(t, _)| supports_ref.get(*t).copied().unwrap_or(false)));
                }
                _ => transfer.push_row(std::iter::empty()),
            }
        }
        let eq_dof_sorted = eq_dof.windows(2).all(|w| w[0] < w[1]);
        Ok(Reduction {
            eq_dof,
            dof_to_eq: eq,
            eq_dof_sorted,
            active,
            free,
            columns,
            fixed,
            prescribed_motion,
            prescribed_values: values,
            kinematic: None,
            constant_motion,
            dropped,
            has_dependents: !exprs.is_empty(),
            supports,
            supported,
            support_rows,
            transfer,
            budget,
        })
    }

    /// Free equations.
    pub fn neq(&self) -> usize {
        self.eq_dof.len()
    }

    /// T_fᵀ A T_f for each matrix, all over the mesh's degrees of freedom and on one pattern
    /// (reference points carry no stiffness or mass of their own). Row by row with a dense
    /// accumulator (F. G. Gustavson, *Two fast algorithms for sparse matrices*, ACM TOMS
    /// 4(3):250–269, 1978), in a fixed order, sharing the symbolic work between the matrices;
    /// structural zeros are kept, so the results share one pattern too.
    pub fn reduce<const M: usize>(&self, mats: [&Csr; M]) -> Result<[Csr; M]> {
        if let Some(first) = mats.first()
            && mats.iter().any(|m| m.ptr != first.ptr || m.idx != first.idx)
        {
            return Err(Error::Internal("matrices with different patterns".into()));
        }
        let pattern = mats.first().ok_or_else(|| Error::Internal("no matrix to reduce".into()))?;
        if !self.has_dependents && self.kinematic.is_none() { self.reduce_selection(pattern, mats) } else { self.reduce_general(pattern, mats) }
    }

    /// Plain-selection fast path when no degree of freedom depends on others (`T_f` is a pure
    /// subset and permutation with unit coefficients): skips `mark`/`acc` tables and `ca * v * cb`,
    /// avoids per-row sorting when `eq_dof` is strictly increasing, and parallelizes counting and
    /// fill across fixed row blocks.
    fn reduce_selection<const M: usize>(&self, pattern: &Csr, mats: [&Csr; M]) -> Result<[Csr; M]> {
        let n = self.neq();
        let eq_dof = self.eq_dof.as_slice();
        let dof_to_eq = self.dof_to_eq.as_slice();
        let row_counts: Vec<usize> = fieldcraft_parallel::map_grained(n, SELECTION_BLOCK_ROWS, |e| {
            let Some(&dof) = eq_dof.get(e) else { return 0 };
            let Some(cols) = pattern.idx.get(row_bounds(pattern, dof)) else { return 0 };
            cols.iter().filter(|&&b| dof_to_eq.get(b).copied().unwrap_or(usize::MAX) != usize::MAX).count()
        });
        let mut ptr = reserved(n + 1)?;
        ptr.push(0);
        let mut total = 0usize;
        for &cnt in &row_counts {
            total += cnt;
            ptr.push(total);
        }
        let mut idx = allocated(total, 0usize)?;
        let mut vals: [Vec<f64>; M] = std::array::from_fn(|_| Vec::new());
        for v in &mut vals {
            *v = allocated(total, 0.0f64)?;
        }
        let mut tasks = split_output_blocks(n, SELECTION_BLOCK_ROWS, &ptr, &mut idx, &mut vals)?;
        let sorted = self.eq_dof_sorted;
        fieldcraft_parallel::for_each_mut(&mut tasks, |_, (range, block_idx, block_vals)| {
            if sorted {
                let mut out = 0usize;
                for e in range.clone() {
                    let Some(&dof) = eq_dof.get(e) else { continue };
                    let bounds = row_bounds(pattern, dof);
                    let Some(cols) = pattern.idx.get(bounds.clone()) else { continue };
                    for (offset, &b) in cols.iter().enumerate() {
                        let f = dof_to_eq.get(b).copied().unwrap_or(usize::MAX);
                        if f != usize::MAX {
                            let at = bounds.start + offset;
                            if let Some(slot) = block_idx.get_mut(out) {
                                *slot = f;
                            }
                            for i in 0..M {
                                if let Some(slot) = block_vals[i].get_mut(out) {
                                    // `0.0 + v` normalizes `-0.0` to `+0.0`, matching Gustavson's
                                    // `0.0 + 1.0 * v * 1.0` bit for bit.
                                    *slot = 0.0 + mats[i].val.get(at).copied().unwrap_or(0.0);
                                }
                            }
                            out += 1;
                        }
                    }
                }
            } else {
                let mut row_pairs: Vec<(usize, usize)> = Vec::new();
                let mut out = 0usize;
                for e in range.clone() {
                    let Some(&dof) = eq_dof.get(e) else { continue };
                    let bounds = row_bounds(pattern, dof);
                    let Some(cols) = pattern.idx.get(bounds.clone()) else { continue };
                    row_pairs.clear();
                    for (offset, &b) in cols.iter().enumerate() {
                        let f = dof_to_eq.get(b).copied().unwrap_or(usize::MAX);
                        if f != usize::MAX {
                            row_pairs.push((f, bounds.start + offset));
                        }
                    }
                    row_pairs.sort_unstable_by_key(|&(f, _)| f);
                    let count = row_pairs.len();
                    if let Some(dst_idx) = block_idx.get_mut(out..out + count) {
                        for (slot, &(f, _)) in dst_idx.iter_mut().zip(&row_pairs) {
                            *slot = f;
                        }
                    }
                    for i in 0..M {
                        let src_val = mats[i].val.as_slice();
                        if let Some(dst_val) = block_vals[i].get_mut(out..out + count) {
                            for (slot, &(_, at)) in dst_val.iter_mut().zip(&row_pairs) {
                                *slot = 0.0 + src_val.get(at).copied().unwrap_or(0.0);
                            }
                        }
                    }
                    out += count;
                }
            }
        });
        Ok(finish_reduced(n, ptr, idx, vals, false))
    }

    /// General Gustavson reduction when dependent degrees of freedom exist: parallel symbolic
    /// counting and numeric accumulation across fixed row blocks using per-thread reusable
    /// `mark`/`acc`/`touched` workspaces allocated once through the budgeted fallible path and
    /// sparsely cleared in `O(touched)`, preserving exact per-row accumulation order.
    fn reduce_general<const M: usize>(&self, pattern: &Csr, mats: [&Csr; M]) -> Result<[Csr; M]> {
        let n = self.neq();
        if n == 0 {
            return Ok(finish_reduced(0, vec![0], Vec::new(), std::array::from_fn(|_| Vec::new()), false));
        }
        let budget = Budget { matrices: M, ..self.budget };
        let check_budget = self.has_dependents;
        let block_rows = general_block_rows(n);
        let num_blocks = n.div_ceil(block_rows);
        let max_workers = fieldcraft_parallel::current_threads().clamp(1, num_blocks);
        // `SymbolicWorkspace::mark` stores 1 byte (`u8`) per equation.
        let sym_workers = workspace_workers(n, 0, budget.max_bytes, max_workers)?;
        let mut sym_workspaces: Vec<SymbolicWorkspace> = reserved(sym_workers)?;
        for _ in 0..sym_workers {
            sym_workspaces.push(SymbolicWorkspace::new(n)?);
        }
        let mut row_counts = allocated(n, 0usize)?;
        {
            let mut count_blocks: Vec<(usize, &mut [usize])> = reserved(num_blocks)?;
            count_blocks.extend(row_counts.chunks_mut(block_rows).enumerate());
            let queue = std::sync::Mutex::new(count_blocks.into_iter());
            fieldcraft_parallel::for_each_mut(&mut sym_workspaces, |_, ws| {
                loop {
                    let next = queue.lock().unwrap_or_else(std::sync::PoisonError::into_inner).next();
                    let Some((block_idx, counts)) = next else { break };
                    let row_start = block_idx * block_rows;
                    let mut block_total = 0usize;
                    for (local_e, slot) in counts.iter_mut().enumerate() {
                        let e = row_start + local_e;
                        ws.touched.clear();
                        let mut exceeded = false;
                        'row: for &dof in self.columns.row_indices(e) {
                            let Some(cols) = pattern.idx.get(row_bounds(pattern, dof)) else { continue };
                            for &b in cols {
                                for &f in self.free.row_indices(b) {
                                    if let Some(m) = ws.mark.get_mut(f)
                                        && *m == 0
                                    {
                                        *m = 1;
                                        ws.touched.push(f);
                                        if check_budget && budget.exceeded(block_total.saturating_add(ws.touched.len())) {
                                            exceeded = true;
                                            break 'row;
                                        }
                                    }
                                }
                            }
                        }
                        let row_nnz = ws.clear_touched();
                        *slot = row_nnz;
                        block_total = block_total.saturating_add(row_nnz);
                        if exceeded {
                            break;
                        }
                    }
                }
            });
        }
        let mut ptr = reserved(n + 1)?;
        ptr.push(0);
        let mut total = 0usize;
        for &cnt in &row_counts {
            total = total.saturating_add(cnt);
            if check_budget && budget.exceeded(total) {
                return Err(Error::Limit(format!(
                    "the reduced matrices need more than {} (the limit is {}); couplings tie too many nodes together",
                    gigabytes(budget.bytes(total)),
                    gigabytes(budget.max_bytes)
                )));
            }
            ptr.push(total);
        }
        drop(row_counts);
        if total == 0 {
            drop(sym_workspaces);
            return Ok(finish_reduced(n, ptr, Vec::new(), std::array::from_fn(|_| Vec::new()), false));
        }
        let matrix_bytes = budget.bytes(total);
        let ws_stride = std::mem::size_of::<u8>().saturating_add(std::mem::size_of::<[f64; M]>());
        let num_ws_bytes = n.checked_mul(ws_stride).ok_or_else(|| {
            Error::Limit(format!(
                "the reduced matrices need more than {} including reduction workspace (the limit is {})",
                gigabytes(usize::MAX),
                gigabytes(budget.max_bytes)
            ))
        })?;
        let num_workers = workspace_workers(num_ws_bytes, matrix_bytes, budget.max_bytes, max_workers)?;
        // Release excess symbolic workspaces before allocating the output matrices and `acc` buffers.
        sym_workspaces.truncate(num_workers);
        let mut idx = allocated(total, 0usize)?;
        let mut vals: [Vec<f64>; M] = std::array::from_fn(|_| Vec::new());
        for v in &mut vals {
            *v = allocated(total, 0.0f64)?;
        }
        let mut num_workspaces: Vec<NumericWorkspace<M>> = reserved(num_workers)?;
        for sym in sym_workspaces {
            num_workspaces.push(NumericWorkspace::from_symbolic(sym, n)?);
        }
        {
            let tasks = split_output_blocks(n, block_rows, &ptr, &mut idx, &mut vals)?;
            let queue = std::sync::Mutex::new(tasks.into_iter());
            fieldcraft_parallel::for_each_mut(&mut num_workspaces, |_, ws| {
                loop {
                    let next = queue.lock().unwrap_or_else(std::sync::PoisonError::into_inner).next();
                    let Some((range, block_idx, block_vals)) = next else { break };
                    let mut out = 0usize;
                    for e in range {
                        ws.touched.clear();
                        let (c_dofs, c_vals) = self.columns.row_slices(e);
                        for (&dof, &ca) in c_dofs.iter().zip(c_vals) {
                            let bounds = row_bounds(pattern, dof);
                            let Some(cols) = pattern.idx.get(bounds.clone()) else { continue };
                            for (offset, &b) in cols.iter().enumerate() {
                                let (f_cols, f_vals) = self.free.row_slices(b);
                                if f_cols.is_empty() {
                                    continue;
                                }
                                let at = bounds.start + offset;
                                // `(ca * v[i]) * cb` is identical to `ca * v[i] * cb` in IEEE-754.
                                let ca_v: [f64; M] = std::array::from_fn(|i| ca * mats[i].val.get(at).copied().unwrap_or(0.0));
                                for (&f, &cb) in f_cols.iter().zip(f_vals) {
                                    let (Some(m), Some(x)) = (ws.mark.get_mut(f), ws.acc.get_mut(f)) else { continue };
                                    if *m == 0 {
                                        *m = 1;
                                        *x = [0.0; M];
                                        ws.touched.push(f);
                                    }
                                    for i in 0..M {
                                        x[i] += ca_v[i] * cb;
                                    }
                                }
                            }
                        }
                        ws.touched.sort_unstable();
                        let count = ws.touched.len();
                        if let Some(dst_idx) = block_idx.get_mut(out..out + count) {
                            dst_idx.copy_from_slice(&ws.touched);
                        }
                        for i in 0..M {
                            if let Some(dst_val) = block_vals[i].get_mut(out..out + count) {
                                for (slot, &f) in dst_val.iter_mut().zip(&ws.touched) {
                                    *slot = ws.acc.get(f).map_or(0.0, |x| x[i]);
                                }
                            }
                        }
                        ws.clear_touched();
                        out += count;
                    }
                }
            });
        }
        drop(num_workspaces);
        Ok(finish_reduced(n, ptr, idx, vals, self.has_dependents))
    }

    /// The reduced right-hand side T_fᵀ (f − K T_p u_p); `k` is over the mesh's degrees of freedom.
    pub fn rhs(&self, f: &[f64], k: &Csr) -> Vec<f64> {
        let mut ku = Vec::new();
        if self.prescribed_motion.iter().any(|v| *v != 0.0) {
            ku = vec![0.0; k.n];
            k.mul(self.prescribed_motion.get(..k.n).unwrap_or_default(), &mut ku);
        }
        let mut rhs = vec![0.0; self.neq()];
        for (dof, fv) in f.iter().enumerate() {
            let g = fv - ku.get(dof).copied().unwrap_or(0.0);
            for (e, c) in self.free.row(dof) {
                if let Some(r) = rhs.get_mut(e) {
                    *r += c * g;
                }
            }
        }
        rhs
    }

    /// Every degree of freedom from the free equations' values `q` (and the prescribed values
    /// when `with_values`).
    pub fn expand(&self, q: &[f64], with_values: bool) -> Vec<f64> {
        (0..self.prescribed_motion.len())
            .map(|d| {
                let free: f64 = self.free.row(d).map(|(e, c)| c * q.get(e).copied().unwrap_or(0.0)).sum();
                match self.prescribed_motion.get(d) {
                    // A dependent one with a constant (a cylindrical support's value) has no
                    // prescribed term but a motion of its own.
                    Some(base) if with_values && (!self.fixed.is_empty_row(d) || *base != 0.0) => base + free,
                    _ => free,
                }
            })
            .collect()
    }

    /// T_fᵀ r: a vector over every degree of freedom (a residual) restricted to the free
    /// equations.
    pub fn restrict(&self, r: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; self.neq()];
        for (dof, v) in r.iter().enumerate() {
            for (e, c) in self.free.row(dof) {
                if let Some(x) = out.get_mut(e) {
                    *x += c * v;
                }
            }
        }
        out
    }

    /// Every degree of freedom from the free equations' values `q` with the prescribed values
    /// scaled by `scale` (a load factor): T_f q + scale T_p u_p.
    pub fn expand_scaled(&self, q: &[f64], scale: f64) -> Vec<f64> {
        (0..self.prescribed_motion.len())
            .map(|d| {
                let free: f64 = self.free.row(d).map(|(e, c)| c * q.get(e).copied().unwrap_or(0.0)).sum();
                free + scale * self.prescribed_motion.get(d).copied().unwrap_or(0.0)
            })
            .collect()
    }

    /// Prescribe new values `values` (per degree of freedom; those not prescribed are not read):
    /// T_p u_p is rebuilt, the free equations and T are kept, so a factor of the reduced matrices
    /// stays valid. One pass over T_p, and over the rows `new` dropped because only prescribed
    /// degrees of freedom were left in them (two tied nodes both held): `new` checked them
    /// against its values and they are checked against these, so two held nodes of a tie must
    /// still be given values the tie allows; the error names the row (the caller stops, the
    /// values it set are not to be used).
    pub fn set_values(&mut self, values: &[f64]) -> Result<()> {
        // The motion of everything prescribed is T_p u_p plus the constants the rows' values give
        // the dependent degrees of freedom (a support at a non-zero value), which these values do
        // not touch and `new` kept in `constant_motion`.
        for (d, motion) in self.prescribed_motion.iter_mut().enumerate() {
            let held: f64 = self.fixed.row(d).map(|(p, c)| c * values.get(p).copied().unwrap_or(0.0)).sum();
            *motion = match self.constant_motion.get(d) {
                Some(k) if *k != 0.0 => held + k,
                _ => held,
            };
        }
        for (p, v) in self.prescribed_values.iter_mut().zip(values) {
            *p = *v;
        }
        if let Some(row) = self.dropped.iter().find(|r| r.broken_by(|d| values.get(d).copied().unwrap_or(0.0))) {
            return Err(Error::Invalid(format!(
                "{} `{}` contradicts the prescribed values (the values just set hold its nodes in a way it cannot follow, for instance two tied nodes given different values)",
                row.what, row.coupling
            )));
        }
        Ok(())
    }

    /// The largest prescribed motion, |T_p u_p|∞.
    pub fn largest_prescribed(&self) -> f64 {
        self.prescribed_motion.iter().fold(0.0, |m, v| m.max(v.abs()))
    }

    /// The largest prescribed motion over the degrees of freedom `select` picks (the
    /// translations, or the rotations, which a nonlinear step measures apart).
    pub fn largest_prescribed_where(&self, select: impl Fn(usize) -> bool) -> f64 {
        self.prescribed_motion.iter().enumerate().filter(|(d, _)| select(*d)).fold(0.0, |m, (_, v)| m.max(v.abs()))
    }

    /// T_pᵀ g for a vector g over every degree of freedom (the reactions of the out-of-balance
    /// forces g = f_int − f_ext), zero where nothing is prescribed; at the degrees of freedom a
    /// frictionless or cylindrical support holds (and those it holds entirely through couplings: a
    /// reference point coupled to its nodes, the other nodes coupled to that point), g itself; and
    /// each inclined symmetry plane row's multiplier λ_k = (T_sᵀ g)_k where the row acts, λ_k cⱼ
    /// on its degrees of freedom (the module documentation): the plane's own reaction, not the
    /// forces couplings and ties carry past it.
    pub fn reactions_of(&self, g: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; self.prescribed_motion.len()];
        let mut multipliers = vec![0.0; self.support_rows.len()];
        for (dof, v) in g.iter().enumerate() {
            for (k, c) in self.supported.row(dof) {
                if let Some(x) = multipliers.get_mut(k) {
                    *x += c * v;
                }
            }
            if self.supports.get(dof).copied().unwrap_or(false) {
                if let Some(x) = out.get_mut(dof) {
                    *x += v;
                }
                continue;
            }
            for (t, c) in self.transfer.row(dof) {
                if let Some(x) = out.get_mut(t) {
                    *x += c * v;
                }
            }
            for (p, c) in self.fixed.row(dof) {
                if let Some(x) = out.get_mut(p) {
                    *x += c * v;
                }
            }
        }
        // Only scatter symmetry-row multipliers onto degrees of freedom not already accounted for
        // by a directional support; where a directional support holds the same degree of freedom,
        // its compensating residual g_d − Σ λ_k c_{k,d} sums with the plane's share back to g_d.
        for (terms, lambda) in self.support_rows.iter().zip(&multipliers).filter(|(_, l)| **l != 0.0) {
            for &(dof, c) in terms {
                if !self.supports.get(dof).copied().unwrap_or(false)
                    && let Some(x) = out.get_mut(dof)
                {
                    *x += c * lambda;
                }
            }
        }
        out
    }

    /// The reactions at the prescribed degrees of freedom, T_pᵀ (K u − f), at those a frictionless
    /// or cylindrical support holds, and at those an inclined symmetry plane supports, its rows'
    /// multipliers ([`Reduction::reactions_of`]), over every degree of freedom (zero elsewhere).
    pub fn reactions(&self, k: &Csr, u: &[f64], f: &[f64]) -> Vec<f64> {
        let residual: Vec<f64> = f
            .iter()
            .enumerate()
            .map(|(dof, fv)| {
                if self.fixed.is_empty_row(dof)
                    && self.supported.is_empty_row(dof)
                    && self.transfer.is_empty_row(dof)
                    && !self.supports.get(dof).copied().unwrap_or(false)
                {
                    return 0.0;
                }
                let (cols, vals) = k.row(dof);
                let ku: f64 = cols.iter().zip(vals).map(|(j, v)| v * u.get(*j).copied().unwrap_or(0.0)).sum();
                ku - fv
            })
            .collect();
        self.reactions_of(&residual)
    }

    /// The `(equation, coefficient)` terms of `T_f` for degree of freedom `dof`.
    pub fn free_row(&self, dof: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        self.free.row(dof)
    }

    /// The inner product of row `dof` of `T_f` with `q`.
    pub fn free_dot(&self, dof: usize, q: &[f64]) -> f64 {
        self.free.row(dof).map(|(e, c)| c * q.get(e).copied().unwrap_or(0.0)).sum()
    }

    /// The effective prescribed motion `(T_p u_p + constant_motion)[dof]` (zero when free or inactive).
    pub fn prescribed_motion(&self, dof: usize) -> f64 {
        self.prescribed_motion.get(dof).copied().unwrap_or(0.0)
    }

    /// Maximum memory budget in bytes from [`crate::Limits::max_store_entries`].
    pub fn max_bytes(&self) -> usize {
        self.budget.max_bytes
    }

    /// Whether the finite-rotation coupling rows are installed.
    pub fn kinematic_installed(&self) -> bool {
        self.kinematic.is_some()
    }

    /// Give the rows of the coupled nodes `(node_dofs [ux, uy, uz], rp_dofs [ux, uy, uz, rx, ry, rz])`
    /// the fixed pattern of a finite-rotation coupling (`row(u_k) + r_b row(θ_a) − r_a row(θ_b)`, all
    /// three terms present whatever `r`), so that `update_kinematic_arms` only rewrites values. The
    /// reference points' own rows must not be coupled nodes' rows. Call once; values are zero until the
    /// first `update_kinematic_arms`.
    pub fn install_kinematic_couplings(&mut self, couplings: &[([usize; 3], [usize; 6])]) {
        let mut kin = Kinematic::default();
        let mut free_rows: Vec<(usize, Vec<(usize, f64)>)> = Vec::new();
        let mut fixed_rows: Vec<(usize, Vec<(usize, f64)>)> = Vec::new();
        for &(node_dofs, rp) in couplings {
            for (k, &dof) in node_dofs.iter().enumerate() {
                let (a, b) = ((k + 1) % 3, (k + 2) % 3);
                let sources = [rp[k], rp[3 + a], rp[3 + b]];
                let (free_cols, free_src) = union_rows(&self.free, sources);
                let (fixed_cols, fixed_src) = union_rows(&self.fixed, sources);
                let free_start = kin.free_src.len();
                kin.free_src.extend(free_src);
                let fixed_start = kin.fixed_src.len();
                kin.fixed_src.extend(fixed_src);
                kin.rows.push(KinRow { dof, k, free: free_start..kin.free_src.len(), fixed: fixed_start..kin.fixed_src.len() });
                free_rows.push((dof, free_cols.into_iter().map(|c| (c, 0.0)).collect()));
                fixed_rows.push((dof, fixed_cols.into_iter().map(|c| (c, 0.0)).collect()));
            }
        }
        free_rows.sort_by_key(|r| r.0);
        fixed_rows.sort_by_key(|r| r.0);
        self.free.replace_rows(&free_rows);
        self.fixed.replace_rows(&fixed_rows);
        let (columns, map) = self.free.transpose_with_map(self.neq());
        self.columns = columns;
        for row in &kin.rows {
            let start = self.free.ptr.get(row.dof).copied().unwrap_or(0);
            kin.free_pos.extend((0..row.free.len()).map(|i| map.get(start + i).copied().unwrap_or(0)));
        }
        self.kinematic = Some(kin);
    }

    /// Set the spatial lever arms `r_s = Q (X_s − X_r)` of the installed couplings, one per coupled
    /// node in the order given to `install_kinematic_couplings`, writing `T_f`, `T_p` (and its
    /// transpose) and the prescribed motion of the coupled rows in place.
    pub fn update_kinematic_arms(&mut self, arms: impl Iterator<Item = [f64; 3]>) {
        let Some(kin) = self.kinematic.take() else { return };
        for (node, r) in arms.enumerate() {
            for row in kin.rows.iter().skip(3 * node).take(3) {
                let (a, b) = ((row.k + 1) % 3, (row.k + 2) % 3);
                let blend = |s: &[f64; 3]| s[0] + r[b] * s[1] - r[a] * s[2];
                let free_start = self.free.ptr.get(row.dof).copied().unwrap_or(0);
                let free_src = kin.free_src.get(row.free.clone()).unwrap_or_default();
                let free_pos = kin.free_pos.get(row.free.clone()).unwrap_or_default();
                for (i, (src, &pos)) in free_src.iter().zip(free_pos).enumerate() {
                    let v = blend(src);
                    if let Some(x) = self.free.val.get_mut(free_start + i) {
                        *x = v;
                    }
                    if let Some(x) = self.columns.val.get_mut(pos) {
                        *x = v;
                    }
                }
                let fixed_start = self.fixed.ptr.get(row.dof).copied().unwrap_or(0);
                let mut motion = 0.0;
                for (i, src) in kin.fixed_src.get(row.fixed.clone()).unwrap_or_default().iter().enumerate() {
                    let v = blend(src);
                    if let Some(x) = self.fixed.val.get_mut(fixed_start + i) {
                        *x = v;
                    }
                    let held = self.fixed.idx.get(fixed_start + i).and_then(|p| self.prescribed_values.get(*p)).copied().unwrap_or(0.0);
                    motion += v * held;
                }
                if let Some(m) = self.prescribed_motion.get_mut(row.dof) {
                    *m = motion;
                }
            }
        }
        self.kinematic = Some(kin);
    }
}

/// One coupled degree of freedom of the finite-rotation coupling pattern.
#[derive(Debug, Clone)]
struct KinRow {
    dof: usize,
    /// The translation direction (0..3) of `dof`.
    k: usize,
    /// Its entries in `Kinematic::free_src` / `free_pos`, and in `fixed_src`.
    free: std::ops::Range<usize>,
    fixed: std::ops::Range<usize>,
}

/// The fixed pattern of the coupled rows: per entry, the three source rows' values
/// (`row(u_k)`, `row(θ_a)`, `row(θ_b)`) combine into `s₀ + r_b s₁ − r_a s₂`.
#[derive(Debug, Clone, Default)]
struct Kinematic {
    rows: Vec<KinRow>,
    free_src: Vec<[f64; 3]>,
    /// Position of each free entry in the transpose `columns`.
    free_pos: Vec<usize>,
    fixed_src: Vec<[f64; 3]>,
}

/// The sorted union of the columns of three rows of `terms`, and each column's value in the three.
fn union_rows(terms: &Terms, rows: [usize; 3]) -> (Vec<usize>, Vec<[f64; 3]>) {
    let mut cols: Vec<usize> = rows.iter().flat_map(|&r| terms.row(r).map(|t| t.0)).collect();
    cols.sort_unstable();
    cols.dedup();
    let values = cols.iter().map(|&c| rows.map(|r| terms.row(r).filter(|t| t.0 == c).map(|t| t.1).sum::<f64>())).collect();
    (cols, values)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tie(terms: Vec<(usize, f64)>, pivot: usize) -> Row<'static> {
        Row { terms, pivot, value: 0.0, coupling: "glue", source: Source::Tie }
    }

    /// Dofs `held` prescribed, dof 1 at `one` and the others at 0.
    fn reduce(rows: &[Row], held: &[usize], one: f64) -> Result<Reduction> {
        let layout = DofLayout::uniform(0..2, DofSet::TRANSLATIONS);
        let graph = NodeGraph::new(layout.nodes(), std::iter::empty::<&[usize]>());
        let xyz = vec![[0.0; 3]; layout.nodes()];
        let budget = Budget { max_bytes: usize::MAX, pattern_entries: 0, matrices: 1 };
        Reduction::ordered(
            &layout,
            std::iter::empty(),
            &graph,
            &xyz,
            rows,
            |active| Ok((0..active.len()).map(|d| held.contains(&d).then_some(if d == 1 { one } else { 0.0 })).collect()),
            budget,
        )
    }

    /// A tie row of a secondary degree of freedom held by a boundary condition (dof 1), which
    /// after substituting an earlier tie row (dof 0 following dofs 2 and 3) nearly repeats it, is
    /// dropped (a crosspoint); dof 3 stays free.
    #[test]
    fn a_tie_row_on_a_held_degree_of_freedom_is_dropped() {
        let rows = [tie(vec![(0, 1.0), (2, -0.5), (3, -0.5)], 0), tie(vec![(1, 1.0), (0, -1.0), (2, 0.5), (3, 0.5 - 1e-7)], 1)];
        let r = reduce(&rows, &[1, 2], 0.0).unwrap();
        assert_eq!(r.neq(), 3, "dofs 3, 4, 5 free");
    }

    /// The same rows in a step that starts where dof 3 moved by 1 and dof 0 followed it by a half, which leaves the
    /// dropped row off by 1e-7. With the same dofs held it is dropped again and not called a contradiction; with dof 3
    /// brought back to zero too, every row holds at the end; and dof 1 moved away from what it follows is refused.
    #[test]
    fn a_dropped_tie_row_is_no_contradiction_in_the_next_step() {
        let rows = [tie(vec![(0, 1.0), (2, -0.5), (3, -0.5)], 0), tie(vec![(1, 1.0), (0, -1.0), (2, 0.5), (3, 0.5 - 1e-7)], 1)];
        let start = [0.5, 0.0, 0.0, 1.0, 0.0, 0.0];
        let next = |ends: &[(usize, f64)]| {
            let rows: Vec<Row> = rows.iter().map(|r| Row { value: -r.terms.iter().map(|(d, c)| c * start[*d]).sum::<f64>(), ..r.clone() }).collect();
            let layout = DofLayout::uniform(0..2, DofSet::TRANSLATIONS);
            let graph = NodeGraph::new(layout.nodes(), std::iter::empty::<&[usize]>());
            let budget = Budget { max_bytes: usize::MAX, pattern_entries: 0, matrices: 1 };
            let held = |active: &[bool]| Ok((0..active.len()).map(|d| ends.iter().find(|e| e.0 == d).map(|e| e.1 - start[d])).collect());
            Reduction::continued(&layout, std::iter::empty(), &graph, &[[0.0; 3]; 2], &rows, held, Some(&start), budget)
        };
        assert_eq!(next(&[(1, 0.0), (2, 0.0)]).unwrap().neq(), 3, "dofs 3, 4, 5 free");
        let back = next(&[(1, 0.0), (2, 0.0), (3, 0.0)]).unwrap().expand_scaled(&[0.0; 2], 1.0);
        assert!(back.iter().zip(start).all(|(u, s)| (u + s).abs() < 1e-15), "{back:?}");
        let e = next(&[(1, 0.1), (2, 0.0), (3, 0.0)]).err().map(|e| e.to_string()).unwrap_or_default();
        assert!(e.contains("contradicts"), "{e}");
    }

    /// A tie row whose nodes a stiff plate moves together (dofs 0 and 1 follow dof 2, which is moved): what is left of it
    /// is the round-off of its weights, 0.1 + 0.2 - 0.3, times the movement. That is no contradiction; 0.1 more in one
    /// weight is.
    #[test]
    fn round_off_left_of_a_tie_row_is_no_contradiction() {
        for (more, fits) in [(0.0, true), (0.1, false)] {
            let plate = |d: usize| Row { terms: vec![(d, 1.0), (2, -1.0)], pivot: d, value: 0.0, coupling: "plate", source: Source::Coupling };
            let rows = [plate(0), plate(1), tie(vec![(0, 0.1), (1, 0.2 + more), (2, -0.3)], 0)];
            let layout = DofLayout::uniform(0..2, DofSet::TRANSLATIONS);
            let graph = NodeGraph::new(layout.nodes(), std::iter::empty::<&[usize]>());
            let budget = Budget { max_bytes: usize::MAX, pattern_entries: 0, matrices: 1 };
            let moved = |active: &[bool]| Ok((0..active.len()).map(|d| (d == 2).then_some(-4e-5)).collect());
            let r = Reduction::ordered(&layout, std::iter::empty(), &graph, &[[0.0; 3]; 2], &rows, moved, budget);
            assert_eq!(r.is_ok(), fits, "{:?}", r.err().map(|e| e.to_string()));
        }
    }

    /// Three nodes moved by 0.01 and 0.02 by supports along (0.8, 0.6) and (0.6, 0.8), one tied to the mean of the two
    /// others: nothing is left of the tie's rows but the round-off of those movements, which is no contradiction. With
    /// the first node moved elsewhere it is one.
    #[test]
    fn round_off_of_moved_supports_is_no_contradiction_for_a_tie() {
        for (first, fits) in [(0.020, true), (0.021, false)] {
            let held = |node: usize| {
                let (x, y) = (3 * node, 3 * node + 1);
                [support(vec![(x, 0.8), (y, 0.6)], x, if node == 0 { first } else { 0.020 }), support(vec![(x, 0.6), (y, 0.8)], y, 0.022)]
            };
            let mut rows: Vec<Row> = (0..3).flat_map(held).collect();
            rows.extend((0..2).map(|k| tie(vec![(k, 1.0), (3 + k, -0.5), (6 + k, -0.5)], k)));
            let layout = DofLayout::uniform(0..3, DofSet::TRANSLATIONS);
            let graph = NodeGraph::new(layout.nodes(), std::iter::empty::<&[usize]>());
            let budget = Budget { max_bytes: usize::MAX, pattern_entries: 0, matrices: 1 };
            let r = Reduction::ordered(&layout, std::iter::empty(), &graph, &[[0.0; 3]; 3], &rows, |active| Ok(vec![None; active.len()]), budget);
            assert_eq!(r.is_ok(), fits, "{:?}", r.err().map(|e| e.to_string()));
        }
    }

    /// Nearly repeated but inconsistent: on a secondary degree of freedom another tie already
    /// eliminated (a node secondary in two ties) it is refused (#389), and on a held one whose
    /// prescribed values it contradicts too.
    #[test]
    fn a_near_repeat_on_an_eliminated_degree_of_freedom_is_refused() {
        let rows = [tie(vec![(0, 1.0), (2, -0.5), (3, -0.5)], 0), tie(vec![(0, 1.0), (2, -0.5), (3, -0.5 - 1e-7)], 0)];
        let e = reduce(&rows, &[2], 0.0).err().map(|e| e.to_string()).unwrap_or_default();
        assert!(e.contains("almost alike"), "{e}");
        // Dof 1 held at 1 and dof 2 at 0 while the row says dof 1 follows them.
        let rows = [tie(vec![(0, 1.0), (2, -0.5), (3, -0.5)], 0), tie(vec![(1, 1.0), (0, -1.0), (2, 0.5), (3, 0.5 - 1e-7)], 1)];
        let e = reduce(&rows, &[1, 2], 1.0).err().map(|e| e.to_string()).unwrap_or_default();
        assert!(e.contains("contradicts"), "{e}");
    }

    /// Node A (dofs 0–2) on the inclined plane normal to n = (1, 1, 0)/√2, its x coupled to a point
    /// P (dof 3, node B's x here) that nothing holds, u₀ = u₃; the plane makes u₁ = −u₀ = −u₃. With
    /// +1 along x on A and −1 on P, at rest g = K u − f = (−1, 0, 0, 1, 0, 0): the free unknown u₃
    /// balances (g₀ − g₁ + g₃ = 0) and nothing pushes on the plane, λ = 0 by hand, so no reaction at
    /// all; before, A's whole residual, (−1, 0, 0), was the plane's. With F = (1, 1, 0) on A,
    /// g = (−1, −1, 0, 0, 0, 0): the plane carries −F, λ = −√2 and λ n = (−1, −1, 0). The plane
    /// alone (no coupling): g = (−½, −½, 0, …) is its reaction, as before. In either order of the
    /// rows.
    #[test]
    fn an_inclined_plane_s_reaction_leaves_out_what_a_coupling_carries_past_it() {
        let c = std::f64::consts::FRAC_1_SQRT_2;
        let plane = Row { terms: vec![(0, c), (1, c)], pivot: 0, value: 0.0, coupling: "slide", source: Source::Symmetry };
        let grip = Row { terms: vec![(0, 1.0), (3, -1.0)], pivot: 0, value: 0.0, coupling: "grip", source: Source::Coupling };
        let close = |r: &[f64], want: [f64; 6]| r.len() == 6 && r.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-12);
        for rows in [[plane.clone(), grip.clone()], [grip.clone(), plane.clone()]] {
            let r = reduce(&rows, &[], 0.0).unwrap();
            assert_eq!(r.neq(), 4, "dofs 2, 3, 4, 5 free");
            assert_eq!(r.reactions_of(&[-1.0, 0.0, 0.0, 1.0, 0.0, 0.0]), vec![0.0; 6]);
            let pushed = r.reactions_of(&[-1.0, -1.0, 0.0, 0.0, 0.0, 0.0]);
            assert!(close(&pushed, [-1.0, -1.0, 0.0, 0.0, 0.0, 0.0]), "{pushed:?}");
        }
        let r = reduce(std::slice::from_ref(&plane), &[], 0.0).unwrap();
        assert_eq!(r.neq(), 5, "dofs 1 to 5 free");
        let alone = r.reactions_of(&[-0.5, -0.5, 0.0, 0.0, 0.0, 0.0]);
        assert!(close(&alone, [-0.5, -0.5, 0.0, 0.0, 0.0, 0.0]), "{alone:?}");
        // Overlapping directional support u_0 = 0 and inclined symmetry c u_0 + c u_1 = 0: with
        // g = [0, -1, 0, ...], the plane takes (-1, -1) and the directional support supplies (+1, 0),
        // combining to (0, -1) in either row order (and likewise when support eliminates the plane's pivot).
        let wall = Row { terms: vec![(0, 1.0)], pivot: 0, value: 0.0, coupling: "wall", source: Source::Support };
        for rows in [[wall.clone(), plane.clone()], [plane, wall]] {
            let r = reduce(&rows, &[], 0.0).unwrap();
            assert_eq!(r.neq(), 4, "dofs 2, 3, 4, 5 free");
            let both = r.reactions_of(&[0.0, -1.0, 0.0, 0.0, 0.0, 0.0]);
            assert!(close(&both, [0.0, -1.0, 0.0, 0.0, 0.0, 0.0]), "{both:?}");
        }
    }

    fn support(terms: Vec<(usize, f64)>, pivot: usize, value: f64) -> Row<'static> {
        Row { terms, pivot, value, coupling: "bore", source: Source::Support }
    }

    /// A row with a value, u₀ + 2 u₁ = 3, makes u₀ = 3 − 2 u₁: the constant 3 joins the motion of
    /// the prescribed values (left out without them, scaled with them), and a row naming u₀
    /// carries it on, u₂ − u₀ = 0 giving u₂ = 3 − 2 u₁, in either order. Held at values that
    /// contradict it, it is refused; at values that satisfy it, it is redundant.
    #[test]
    fn a_row_with_a_value_carries_its_constant() {
        let orders = [
            [support(vec![(0, 1.0), (1, 2.0)], 0, 3.0), support(vec![(2, 1.0), (0, -1.0)], 2, 0.0)],
            [support(vec![(2, 1.0), (0, -1.0)], 2, 0.0), support(vec![(0, 1.0), (1, 2.0)], 0, 3.0)],
        ];
        for rows in orders {
            let r = reduce(&rows, &[], 0.0).unwrap();
            assert_eq!(r.neq(), 4, "dofs 1, 3, 4, 5 are free");
            // u₁ = 0.5: u₀ = u₂ = 3 − 1 = 2.
            let q: Vec<f64> = r.eq_dof.iter().map(|&d| if d == 1 { 0.5 } else { 0.0 }).collect();
            let u = r.expand(&q, true);
            assert_eq!((u[0], u[1], u[2]), (2.0, 0.5, 2.0));
            let u = r.expand(&q, false);
            assert_eq!((u[0], u[2]), (-1.0, -1.0));
            let half = r.expand_scaled(&q, 0.5);
            assert_eq!((half[0], half[2]), (0.5, 0.5));
            assert_eq!(r.largest_prescribed(), 3.0);
        }
        let e = reduce(&[support(vec![(0, 1.0), (1, 2.0)], 0, 3.0)], &[0, 1], 1.0).err().map(|e| e.to_string()).unwrap_or_default();
        assert!(e.contains("boundary condition `bore` contradicts"), "{e}");
        let r = reduce(&[support(vec![(0, 1.0), (1, 2.0)], 0, 3.0)], &[0, 1], 1.5).unwrap();
        assert_eq!(r.neq(), 4, "u₀ and u₁ held, the row satisfied");
        let e = reduce(&[support(vec![(0, 1.0)], 0, f64::NAN)], &[], 0.0).err().map(|e| e.to_string()).unwrap_or_default();
        assert!(e.contains("no finite coefficient"), "{e}");
    }

    /// `nodes` mesh nodes and one reference point, translations only, nothing prescribed, reduced
    /// with `rows` in the order given.
    fn reduce_with_point(nodes: u32, rows: &[Row]) -> (DofLayout, Reduction) {
        let mut b = DofLayout::builder();
        for label in 1..=nodes {
            b.node(label, DofSet::TRANSLATIONS);
        }
        b.point(9, DofSet::TRANSLATIONS);
        let layout = b.build();
        let budget = Budget { max_bytes: usize::MAX, pattern_entries: 0, matrices: 1 };
        let graph = NodeGraph::new(layout.nodes(), std::iter::empty::<&[usize]>());
        let xyz = vec![[0.0; 3]; layout.nodes()];
        let r = Reduction::ordered(&layout, std::iter::empty(), &graph, &xyz, rows, |active| Ok(vec![None; active.len()]), budget).unwrap();
        (layout, r)
    }

    fn coupled(node: usize, point: usize) -> Row<'static> {
        Row { terms: vec![(node, 1.0), (point, -1.0)], pivot: node, value: 0.0, coupling: "grip", source: Source::Coupling }
    }

    fn wall(dof: usize) -> Row<'static> {
        Row { terms: vec![(dof, 1.0)], pivot: dof, value: 0.0, coupling: "wall", source: Source::Support }
    }

    /// A reference point (dofs 3..6, after the node's 0..3) coupled to the node's x translation,
    /// u₀ = u₃, and the node held along x by a support, u₀ = 0, which with the coupling holds the
    /// point's u₃ = 0. The point has no stiffness: its out-of-balance force is only its load,
    /// g₃ = 0 − F with F = 7.5 (g = K u − f). The reactions must count it: R₃ = g₃ = −7.5, so the
    /// support's total, R₀ + R₃ with g₀ = 0 (a node with no stiffness here), balances the load.
    /// In either order: the support first, as `analysis::reduction` gives them (u₀ = 0, then the
    /// coupling, (3, −1) once u₀ is substituted, makes u₃ = 0 from a held expression), or the
    /// coupling first (u₀ = u₃, then the support's row, u₃ = 0 once u₀ is substituted, held, and
    /// u₀ given it). Before, the point's degree of freedom was not marked and its load was dropped
    /// (total 0).
    #[test]
    fn a_load_on_a_coupled_reference_point_held_by_a_support_is_a_reaction() {
        for (rows, order) in [([wall(0), coupled(0, 3)], "support first"), ([coupled(0, 3), wall(0)], "coupling first")] {
            let (layout, r) = reduce_with_point(1, &rows);
            let mut g = vec![0.0; layout.dofs()];
            g[3] = -7.5;
            let reactions = r.reactions_of(&g);
            assert_eq!(reactions, vec![0.0, 0.0, 0.0, -7.5, 0.0, 0.0], "{order}");
            assert_eq!(reactions.iter().sum::<f64>(), -7.5, "{order}");
        }
    }

    /// A second node B coupled to the same point (A: dofs 0..3, B: 3..6, the point: 6..9),
    /// u_A = u_r and u_B = u_r along x, A held by a support, u_A = 0: B is held too, through the
    /// point, and the element forces there are part of the support's reaction. With g_A = 3 and
    /// g_B = −3 (one element between A and B: its forces balance) and the point's load F = 7.5
    /// (g_r = −7.5), each is reported where it acts and the total is −F, in every order of the
    /// rows: the support first (u_A = 0; u_r = 0 from the held u_A; u_B = 0 from the held u_r),
    /// last (u_A = u_r, u_B = u_r; then u_r = 0, held, given to both), or between (u_A = u_r;
    /// u_r = 0, held, given to u_A; u_B = 0 from the held u_r). Before, B and the point were not
    /// marked in the first order (the one `analysis` uses): total 3.
    #[test]
    fn a_node_coupled_through_a_held_reference_point_is_held_too() {
        let orders = [
            ([wall(0), coupled(0, 6), coupled(3, 6)], "support first"),
            ([coupled(0, 6), coupled(3, 6), wall(0)], "support last"),
            ([coupled(0, 6), wall(0), coupled(3, 6)], "support between"),
        ];
        for (rows, order) in orders {
            let (layout, r) = reduce_with_point(2, &rows);
            assert_eq!(r.neq(), 4, "{order}: y and z of A and B free");
            let mut g = vec![0.0; layout.dofs()];
            g[0] = 3.0;
            g[3] = -3.0;
            g[6] = -7.5;
            let reactions = r.reactions_of(&g);
            assert_eq!(reactions, vec![3.0, 0.0, 0.0, -3.0, 0.0, 0.0, -7.5, 0.0, 0.0], "{order}");
            assert_eq!(reactions.iter().sum::<f64>(), -7.5, "{order}");
        }
    }

    /// Two tied nodes (dofs 0 and 1: x0 = x1) both held at 100 a(t) and 100 b(t), a(t) = t/2 and
    /// b rising to 1 over [0, 1] and held: `new` takes them at 100 each, but `set_values` checks the
    /// tie again. At t = 0 both are 0 (accepted); at t = 0.5, 25 against 50, and at t = 1, 50
    /// against 100 (refused, the tie's name in the error); at t = 2 both are 100 (accepted). The
    /// same amplitude on both is accepted at every time.
    #[test]
    fn set_values_checks_the_ties_new_dropped() {
        use fieldcraft_model::{Amplitude, AmplitudePoint};
        let point = |time, value| AmplitudePoint { time, value };
        let a = Amplitude::Tabular { points: vec![point(0.0, 0.0), point(2.0, 1.0)].into() };
        let b = Amplitude::Tabular { points: vec![point(0.0, 0.0), point(1.0, 1.0), point(2.0, 1.0)].into() };
        let layout = DofLayout::uniform(0..2, DofSet::TRANSLATIONS);
        let graph = NodeGraph::new(layout.nodes(), std::iter::empty::<&[usize]>());
        let xyz = vec![[0.0; 3]; layout.nodes()];
        let budget = Budget { max_bytes: usize::MAX, pattern_entries: 0, matrices: 1 };
        let rows = [tie(vec![(0, 1.0), (1, -1.0)], 1)];
        let held = |active: &[bool]| Ok((0..active.len()).map(|d| (d < 2).then_some(100.0)).collect());
        let mut r = Reduction::ordered(&layout, std::iter::empty(), &graph, &xyz, &rows, held, budget).unwrap();
        assert_eq!(r.neq(), 4, "dofs 2 to 5 are free");
        let mut values = vec![0.0; 6];
        let mut set = |r: &mut Reduction, first: &Amplitude, second: &Amplitude, t: f64| {
            values[0] = 100.0 * first.value(t);
            values[1] = 100.0 * second.value(t);
            r.set_values(&values)
        };
        assert!(set(&mut r, &a, &b, 0.0).is_ok());
        for t in [0.5, 1.0, 1.5] {
            let e = set(&mut r, &a, &b, t).unwrap_err().to_string();
            assert!(e.contains("tie `glue` contradicts the prescribed values"), "t = {t}: {e}");
        }
        assert!(set(&mut r, &a, &b, 2.0).is_ok());
        for t in [0.0, 0.5, 1.0, 2.0, 3.0] {
            assert!(set(&mut r, &a, &a, t).is_ok(), "t = {t}");
        }
    }

    /// A support row with a value keeps its constant through `set_values`: u₀ + 2 u₁ = 0.1 with u₁
    /// held, and u₂ − u₀ = 0 carrying it on, give u₀ = u₂ = 0.1 − 2 u₁. With u₁ = 0.25 that is
    /// −0.4 at the start; `set_values` at u₁ = 0.5 gives −0.9 (not −1, the held part alone) and at
    /// u₁ = 0 gives 0.1, the constant by itself.
    #[test]
    fn set_values_keeps_the_constants_of_the_rows_values() {
        let rows = [support(vec![(0, 1.0), (1, 2.0)], 0, 0.1), support(vec![(2, 1.0), (0, -1.0)], 2, 0.0)];
        let mut r = reduce(&rows, &[1], 0.25).unwrap();
        assert_eq!(r.neq(), 3, "dofs 3, 4, 5 free: u₁ is held, u₀ and u₂ follow it");
        let q = vec![0.0; r.neq()];
        let near = |a: f64, b: f64| (a - b).abs() < 1e-12;
        let u = r.expand(&q, true);
        assert!(near(u[0], -0.4) && near(u[2], -0.4), "{u:?}");
        let mut values = vec![0.0; 6];
        for (held, expected) in [(0.5, -0.9), (0.0, 0.1), (0.25, -0.4)] {
            values[1] = held;
            r.set_values(&values).unwrap();
            let u = r.expand(&q, true);
            assert!(near(u[0], expected) && near(u[2], expected), "u₁ = {held}: {u:?}");
            assert!(near(u[1], held), "u₁ = {held}: {u:?}");
            assert!(near(r.largest_prescribed(), expected.abs().max(held)), "u₁ = {held}");
        }
    }

    /// A row with a value that both its dofs held satisfy is dropped by `new` (u₀ + 2 u₁ = 3 with
    /// u₀ = 0 and u₁ = 1.5), and `set_values` checks it with its value: the same values are
    /// accepted (a), and u₁ following an amplitude a(t) = t, u₁ = 1.5 a(t), is accepted at t = 1
    /// and refused at t = 0.5 (u₁ = 0.75: 1.5 against 3) and t = 0 (0 against 3) (b).
    #[test]
    fn set_values_checks_a_dropped_row_with_its_value() {
        use fieldcraft_model::{Amplitude, AmplitudePoint};
        let a = Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: 0.0 }, AmplitudePoint { time: 1.0, value: 1.0 }].into() };
        let rows = [support(vec![(0, 1.0), (1, 2.0)], 0, 3.0)];
        let mut r = reduce(&rows, &[0, 1], 1.5).unwrap();
        assert_eq!(r.neq(), 4, "u₀ and u₁ held, the row dropped");
        let mut values = vec![0.0; 6];
        // (a) The values `new` took.
        values[1] = 1.5;
        assert!(r.set_values(&values).is_ok());
        // (b) Scaled by an amplitude.
        for (t, accepted) in [(1.0, true), (0.5, false), (0.0, false), (1.0, true)] {
            values[1] = 1.5 * a.value(t);
            let result = r.set_values(&values);
            assert_eq!(result.is_ok(), accepted, "t = {t}: {result:?}");
            if let Err(e) = result {
                assert!(e.to_string().contains("boundary condition `bore` contradicts the prescribed values"), "t = {t}: {e}");
            }
        }
    }

    #[test]
    fn grounded_connector_transfers_reactions_through_rigid_link_to_grounded_endpoint() {
        let mut b = DofLayout::builder();
        b.point(1, DofSet::STRUCTURAL); // A: dofs 0..6
        b.point(2, DofSet::STRUCTURAL); // B: dofs 6..12
        let layout = b.build();
        let budget = Budget { max_bytes: usize::MAX, pattern_entries: 0, matrices: 1 };

        // A at [0, 0, 0] grounded; B at [1, 0, 0] rigid-linked to A (u_B,y - u_A,y - 1.0 * θ_A,z = 0).
        let ground_rows: Vec<Row<'static>> = (0..6)
            .map(|d| Row { terms: vec![(d, 1.0)], pivot: d, value: 0.0, coupling: "ground_a", source: Source::Connector { grounded: true } })
            .collect();
        let mut link_rows = vec![
            Row { terms: vec![(6, 1.0), (0, -1.0)], pivot: 6, value: 0.0, coupling: "link_ab", source: Source::Connector { grounded: false } },
            Row {
                terms: vec![(7, 1.0), (1, -1.0), (5, -1.0)],
                pivot: 7,
                value: 0.0,
                coupling: "link_ab",
                source: Source::Connector { grounded: false },
            },
            Row {
                terms: vec![(8, 1.0), (2, -1.0), (4, 1.0)],
                pivot: 8,
                value: 0.0,
                coupling: "link_ab",
                source: Source::Connector { grounded: false },
            },
        ];
        for d in 3..6 {
            link_rows.push(Row {
                terms: vec![(6 + d, 1.0), (d, -1.0)],
                pivot: 6 + d,
                value: 0.0,
                coupling: "link_ab",
                source: Source::Connector { grounded: false },
            });
        }

        let mut g = vec![0.0; layout.dofs()];
        g[7] = -10.0; // +10 N Y load at B => g = Ku - f = -10 at B_uy

        let empty_graph = NodeGraph::new(0, std::iter::empty::<&[usize]>());
        for (order_name, rows) in [
            ("ground first", ground_rows.iter().cloned().chain(link_rows.iter().cloned()).collect::<Vec<_>>()),
            ("link first", link_rows.iter().cloned().chain(ground_rows.iter().cloned()).collect::<Vec<_>>()),
        ] {
            let r = Reduction::ordered(&layout, 0..layout.dofs(), &empty_graph, &[], &rows, |active| Ok(vec![None; active.len()]), budget).unwrap();
            let reactions = r.reactions_of(&g);
            assert_eq!(reactions[1], -10.0, "{order_name}: R_y at A");
            assert_eq!(reactions[5], -10.0, "{order_name}: M_z at A");
            assert_eq!(&reactions[6..12], &[0.0; 6], "{order_name}: free endpoint B must report zero reaction");
        }

        // Same-branch Symmetry on u_A,x + grounded connector on θ_A,z: u_B,x = u_A,x - 1.0 * θ_A,z (1 m Y offset),
        // with +10 N X load at B (g[6] = -10) -> R_x(A) = -10 and M_z(A) = +10, zero at B.
        let mixed_rows = [
            Row { terms: vec![(0, 1.0)], pivot: 0, value: 0.0, coupling: "sym_ax", source: Source::Symmetry },
            Row { terms: vec![(5, 1.0)], pivot: 5, value: 0.0, coupling: "ground_rot", source: Source::Connector { grounded: true } },
            Row {
                terms: vec![(6, 1.0), (0, -1.0), (5, 1.0)],
                pivot: 6,
                value: 0.0,
                coupling: "link_ab",
                source: Source::Connector { grounded: false },
            },
        ];
        let r_mix =
            Reduction::ordered(&layout, 0..layout.dofs(), &empty_graph, &[], &mixed_rows, |active| Ok(vec![None; active.len()]), budget).unwrap();
        let mut g_mix = vec![0.0; layout.dofs()];
        g_mix[6] = -10.0;
        let react_mix = r_mix.reactions_of(&g_mix);
        assert_eq!(react_mix[0], -10.0);
        assert_eq!(react_mix[5], 10.0);
        assert_eq!(react_mix[6], 0.0);
    }

    #[test]
    fn grounded_planar_connector_transfers_free_plane_normal_dof_residual_through_rigid_link() {
        let mut b = DofLayout::builder();
        b.point(1, DofSet::STRUCTURAL); // A: dofs 0..6
        b.point(2, DofSet::STRUCTURAL); // B: dofs 6..12
        let layout = b.build();
        let budget = Budget { max_bytes: usize::MAX, pattern_entries: 0, matrices: 1 };

        // Grounded Planar connector at A with normal n = [1, 1, 0] / sqrt(2):
        // u_Ax + u_Ay = 0 (eliminates u_Ax = 0, leaves u_Ay = 1 free), plus θ_Az = 0 and θ_Ax - θ_Ay = 0.
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let planar_rows = [
            Row { terms: vec![(0, s), (1, s)], pivot: 0, value: 0.0, coupling: "plane_a", source: Source::Connector { grounded: true } },
            Row { terms: vec![(5, 1.0)], pivot: 5, value: 0.0, coupling: "plane_a", source: Source::Connector { grounded: true } },
            Row { terms: vec![(3, s), (4, -s)], pivot: 3, value: 0.0, coupling: "plane_a", source: Source::Connector { grounded: true } },
        ];
        // Coincident rigid link A -> B: B_i - A_i = 0 for i in 0..6.
        let link_rows: Vec<Row<'static>> = (0..6)
            .map(|d| Row {
                terms: vec![(6 + d, 1.0), (d, -1.0)],
                pivot: 6 + d,
                value: 0.0,
                coupling: "link_ab",
                source: Source::Connector { grounded: false },
            })
            .collect();

        // +10 N along n at B => g = -10 * [s, s, 0] at B_x (6) and B_y (7).
        let mut g = vec![0.0; layout.dofs()];
        g[6] = -10.0 * s;
        g[7] = -10.0 * s;

        let empty_graph = NodeGraph::new(0, std::iter::empty::<&[usize]>());
        for (order_name, rows) in [
            ("ground first", planar_rows.iter().cloned().chain(link_rows.iter().cloned()).collect::<Vec<_>>()),
            ("link first", link_rows.iter().cloned().chain(planar_rows.iter().cloned()).collect::<Vec<_>>()),
        ] {
            let r = Reduction::ordered(&layout, 0..layout.dofs(), &empty_graph, &[], &rows, |active| Ok(vec![None; active.len()]), budget).unwrap();
            let reactions = r.reactions_of(&g);
            assert!((reactions[0] - (-10.0 * s)).abs() < 1e-12, "{order_name}: R_x at A = {}", reactions[0]);
            assert!((reactions[1] - (-10.0 * s)).abs() < 1e-12, "{order_name}: R_y at A = {}", reactions[1]);
            assert_eq!(&reactions[6..12], &[0.0; 6], "{order_name}: free endpoint B must report zero reaction");
        }
    }

    #[test]
    fn reduced_matrix_budget_refuses_byte_counts_that_overflow() {
        for matrices in [1, 2] {
            let budget = Budget { max_bytes: usize::MAX, pattern_entries: 0, matrices };
            let entries = usize::MAX / (8 * (1 + matrices));
            assert!(!budget.exceeded(entries));
            assert!(budget.exceeded(entries + 1));
        }
    }

    fn build_grid_3d(nx: usize, ny: usize, nz: usize, with_point: bool) -> (DofLayout, Csr, Csr, Csr) {
        use crate::sparse::NodeGraph;
        let nodes = nx * ny * nz;
        let mut b = DofLayout::builder();
        for label in 1..=nodes as u32 {
            b.node(label, DofSet::TRANSLATIONS);
        }
        if with_point {
            b.point((nodes + 1) as u32, DofSet::STRUCTURAL);
        }
        let layout = b.build();
        let node = |ix: usize, iy: usize, iz: usize| (iz * ny + iy) * nx + ix;
        let mut elems = Vec::with_capacity((nx - 1) * (ny - 1) * (nz - 1));
        for iz in 0..nz - 1 {
            for iy in 0..ny - 1 {
                for ix in 0..nx - 1 {
                    elems.push([
                        node(ix, iy, iz),
                        node(ix + 1, iy, iz),
                        node(ix, iy + 1, iz),
                        node(ix + 1, iy + 1, iz),
                        node(ix, iy, iz + 1),
                        node(ix + 1, iy, iz + 1),
                        node(ix, iy + 1, iz + 1),
                        node(ix + 1, iy + 1, iz + 1),
                    ]);
                }
            }
        }
        let graph = NodeGraph::new(nodes, elems.iter());
        let mut k = graph.zero_matrix(&layout);
        let mut m = graph.zero_matrix(&layout);
        let mut c = graph.zero_matrix(&layout);
        for r in 0..k.n {
            for at in k.ptr[r]..k.ptr[r + 1] {
                let col = k.idx[at];
                let (lo, hi) = if r <= col { (r, col) } else { (col, r) };
                if r == col {
                    k.val[at] = 100.0 + (r % 17) as f64 * 0.75;
                    m.val[at] = 1.5 + (r % 13) as f64 * 0.125;
                    c.val[at] = 0.25 + (r % 11) as f64 * 0.05;
                } else if (lo + hi).is_multiple_of(29) {
                    // Explicit `-0.0` entries verify IEEE-754 sign normalization bit for bit.
                    k.val[at] = -0.0;
                    m.val[at] = -0.0;
                    c.val[at] = 0.01 * ((lo % 5) as f64 - 2.0);
                } else {
                    let sign = if (lo ^ hi) & 1 == 0 { 1.0 } else { -1.0 };
                    k.val[at] = sign * (1.0 + ((lo * 7 + hi * 3) % 19) as f64) / 13.0;
                    m.val[at] = sign * (0.2 + ((lo * 5 + hi * 11) % 17) as f64) / 31.0;
                    c.val[at] = sign * (0.05 + ((lo * 3 + hi * 13) % 23) as f64) / 47.0;
                }
            }
        }
        (layout, k, m, c)
    }

    fn reference_reduce<const M: usize>(red: &Reduction, mats: [&Csr; M]) -> Result<[Csr; M]> {
        let pattern = mats.first().ok_or_else(|| Error::Internal("no matrix to reduce".into()))?;
        let n = red.neq();
        let mut mark = vec![usize::MAX; n];
        let mut acc = vec![[0.0; M]; n];
        let mut touched: Vec<usize> = Vec::new();
        let mut ptr = Vec::with_capacity(n + 1);
        ptr.push(0);
        let mut idx: Vec<usize> = Vec::new();
        let mut vals: [Vec<f64>; M] = std::array::from_fn(|_| Vec::new());
        for e in 0..n {
            touched.clear();
            for (dof, ca) in red.columns.row(e) {
                let (start, end) = (pattern.ptr.get(dof).copied().unwrap_or(0), pattern.ptr.get(dof + 1).copied().unwrap_or(0));
                for at in start..end {
                    let Some(&b) = pattern.idx.get(at) else { continue };
                    let v: [f64; M] = std::array::from_fn(|i| mats.get(i).and_then(|m| m.val.get(at)).copied().unwrap_or(0.0));
                    for (f, cb) in red.free.row(b) {
                        let (Some(m), Some(x)) = (mark.get_mut(f), acc.get_mut(f)) else { continue };
                        if *m != e {
                            *m = e;
                            *x = [0.0; M];
                            touched.push(f);
                        }
                        for i in 0..M {
                            x[i] += ca * v[i] * cb;
                        }
                    }
                }
            }
            touched.sort_unstable();
            for &f in &touched {
                idx.push(f);
                let x = acc.get(f).copied().unwrap_or([0.0; M]);
                for i in 0..M {
                    vals[i].push(x[i]);
                }
            }
            ptr.push(idx.len());
        }
        Ok(vals.map(|val| {
            let mut out = Csr { n, ptr: ptr.clone(), idx: idx.clone(), val };
            if red.has_dependents {
                // Reference binary-search mirror_lower.
                for r in 0..out.n {
                    let (start, end) = (out.ptr[r], out.ptr[r + 1]);
                    for at in start..end {
                        let c = out.idx[at];
                        if c <= r {
                            continue;
                        }
                        let (cs, ce) = (out.ptr[c], out.ptr[c + 1]);
                        if let Ok(i) = out.idx[cs..ce].binary_search(&r) {
                            out.val[at] = out.val[cs + i];
                        }
                    }
                }
            }
            out
        }))
    }

    fn assert_csr_bit_identical(got: &Csr, want: &Csr, label: &str) {
        assert_eq!(got.n, want.n, "{label}: n");
        assert_eq!(got.ptr, want.ptr, "{label}: ptr");
        assert_eq!(got.idx, want.idx, "{label}: idx");
        assert_eq!(got.val.len(), want.val.len(), "{label}: val len");
        for (i, (a, b)) in got.val.iter().zip(&want.val).enumerate() {
            assert_eq!(a.to_bits(), b.to_bits(), "{label}: val[{i}] mismatch ({a:?} vs {b:?})");
        }
    }

    fn csr_checksum(a: &Csr) -> u64 {
        let mut h: u64 = 0xcbf2_9ce4_8422_2325;
        let mix = |h: &mut u64, x: u64| {
            *h ^= x;
            *h = h.wrapping_mul(0x0100_0000_01b3);
        };
        mix(&mut h, a.n as u64);
        for &p in &a.ptr {
            mix(&mut h, p as u64);
        }
        for &c in &a.idx {
            mix(&mut h, c as u64);
        }
        for &v in &a.val {
            mix(&mut h, v.to_bits());
        }
        h
    }

    fn build_dependent_rows(nx: usize, ny: usize, nz: usize, rp_base: usize) -> Vec<Row<'static>> {
        let node = |ix: usize, iy: usize, iz: usize| (iz * ny + iy) * nx + ix;
        let mut rows = Vec::new();
        // Inclined symmetry plane on face iy == 0 (interior nodes): (u_x + u_y)/sqrt(2) = 0.
        let s = std::f64::consts::FRAC_1_SQRT_2;
        for iz in 1..nz - 1 {
            for ix in 1..nx - 1 {
                let d0 = node(ix, 0, iz) * 3;
                rows.push(Row { terms: vec![(d0, s), (d0 + 1, s)], pivot: d0, value: 0.0, coupling: "sym_inclined", source: Source::Symmetry });
            }
        }
        // Tie constraints on face ix == nx - 1 (interior nodes) to 4 neighboring interior nodes.
        for iz in 1..nz - 1 {
            for iy in 1..ny - 1 {
                let sec = node(nx - 1, iy, iz) * 3;
                let m0 = node(nx - 2, iy, iz) * 3;
                let m1 = node(nx - 2, iy - 1, iz) * 3;
                let m2 = node(nx - 2, iy, iz - 1) * 3;
                let m3 = node(nx - 2, iy - 1, iz - 1) * 3;
                for dir in 0..3 {
                    rows.push(Row {
                        terms: vec![(sec + dir, 1.0), (m0 + dir, -0.4), (m1 + dir, -0.25), (m2 + dir, -0.2), (m3 + dir, -0.15)],
                        pivot: sec + dir,
                        value: 0.0,
                        coupling: "tie_face",
                        source: Source::Tie,
                    });
                }
            }
        }
        // Kinematic coupling patch on face iz == nz - 1 coupled to the reference point.
        let patch_x = (nx / 2).saturating_sub(1).max(1)..((nx / 2) + 2).min(nx - 1);
        let patch_y = (ny / 2).saturating_sub(1).max(1)..((ny / 2) + 2).min(ny - 1);
        for iy in patch_y {
            for ix in patch_x.clone() {
                let d0 = node(ix, iy, nz - 1) * 3;
                let rx = ix as f64 - (nx as f64) * 0.5;
                let ry = iy as f64 - (ny as f64) * 0.5;
                let rz = 1.5;
                rows.push(Row {
                    terms: vec![(d0, 1.0), (rp_base, -1.0), (rp_base + 4, -rz), (rp_base + 5, ry)],
                    pivot: d0,
                    value: 0.0,
                    coupling: "kin_patch",
                    source: Source::Coupling,
                });
                rows.push(Row {
                    terms: vec![(d0 + 1, 1.0), (rp_base + 1, -1.0), (rp_base + 3, rz), (rp_base + 5, -rx)],
                    pivot: d0 + 1,
                    value: 0.0,
                    coupling: "kin_patch",
                    source: Source::Coupling,
                });
                rows.push(Row {
                    terms: vec![(d0 + 2, 1.0), (rp_base + 2, -1.0), (rp_base + 3, -ry), (rp_base + 4, rx)],
                    pivot: d0 + 2,
                    value: 0.0,
                    coupling: "kin_patch",
                    source: Source::Coupling,
                });
            }
        }
        rows
    }

    #[test]
    fn reduce_selection_is_bit_identical_across_orders_matrices_and_threads() {
        let (nx, ny, nz) = (6usize, 6usize, 6usize);
        let nodes = nx * ny * nz;
        let (layout, k, m, c) = build_grid_3d(nx, ny, nz, false);
        let budget = Budget { max_bytes: usize::MAX, pattern_entries: k.idx.len(), matrices: 3 };
        let natural: Vec<usize> = (0..nodes).collect();
        // 73 is coprime to 216 = 2^3 * 3^3, giving a deterministic non-sorted permutation.
        let permuted: Vec<usize> = (0..nodes).map(|i| (i * 73 + 19) % nodes).collect();
        let fixed_x0 = |active: &[bool]| {
            Ok((0..active.len())
                .map(|d| {
                    let node_idx = d / 3;
                    let ix = node_idx % nx;
                    (ix == 0).then_some(0.0)
                })
                .collect())
        };

        for (order_name, order, expect_sorted) in [("natural", &natural, true), ("permuted", &permuted, false)] {
            let red = Reduction::with_order(&layout, std::iter::empty(), order, &[], fixed_x0, budget).unwrap();
            assert!(!red.has_dependents);
            assert_eq!(red.eq_dof_sorted, expect_sorted, "{order_name}");
            assert!(red.neq() > SELECTION_BLOCK_ROWS, "exercise multiple parallel blocks");

            let [ref_k1] = reference_reduce(&red, [&k]).unwrap();
            let [ref_k2, ref_m2] = reference_reduce(&red, [&k, &m]).unwrap();
            let [ref_k3, ref_m3, ref_c3] = reference_reduce(&red, [&k, &m, &c]).unwrap();

            for threads in [1usize, 2, 4] {
                let ([got_k1], [got_k2, got_m2], [got_k3, got_m3, got_c3]) = fieldcraft_parallel::with_threads(threads, || {
                    (red.reduce([&k]).unwrap(), red.reduce([&k, &m]).unwrap(), red.reduce([&k, &m, &c]).unwrap())
                });
                assert_csr_bit_identical(&got_k1, &ref_k1, &format!("{order_name}/1mat/{threads}t"));
                assert_csr_bit_identical(&got_k2, &ref_k2, &format!("{order_name}/2mat-k/{threads}t"));
                assert_csr_bit_identical(&got_m2, &ref_m2, &format!("{order_name}/2mat-m/{threads}t"));
                assert_csr_bit_identical(&got_k3, &ref_k3, &format!("{order_name}/3mat-k/{threads}t"));
                assert_csr_bit_identical(&got_m3, &ref_m3, &format!("{order_name}/3mat-m/{threads}t"));
                assert_csr_bit_identical(&got_c3, &ref_c3, &format!("{order_name}/3mat-c/{threads}t"));
            }
        }
    }

    #[test]
    fn reduce_with_dependents_is_bit_identical_for_ties_couplings_and_inclined_planes() {
        let (nx, ny, nz) = (6usize, 6usize, 6usize);
        let nodes = nx * ny * nz;
        let (layout, k, m, _) = build_grid_3d(nx, ny, nz, true);
        let rp_base = nodes * 3;
        let rows = build_dependent_rows(nx, ny, nz, rp_base);
        let budget = Budget { max_bytes: usize::MAX, pattern_entries: k.idx.len(), matrices: 2 };
        let natural: Vec<usize> = (0..nodes).collect();
        let permuted: Vec<usize> = (0..nodes).map(|i| (i * 73 + 19) % nodes).collect();
        let fixed_x0 = |active: &[bool]| Ok((0..active.len()).map(|d| if d < rp_base && (d / 3) % nx == 0 { Some(0.0) } else { None }).collect());

        for (order_name, order) in [("natural", &natural), ("permuted", &permuted)] {
            let red = Reduction::with_order(&layout, std::iter::empty(), order, &rows, fixed_x0, budget).unwrap();
            assert!(red.has_dependents);
            assert!(red.neq() > 256, "exercise multiple parallel blocks in reduce_general");

            let [ref_k1] = reference_reduce(&red, [&k]).unwrap();
            let [ref_k2, ref_m2] = reference_reduce(&red, [&k, &m]).unwrap();

            for threads in [1usize, 2, 4] {
                let ([got_k1], [got_k2, got_m2]) =
                    fieldcraft_parallel::with_threads(threads, || (red.reduce([&k]).unwrap(), red.reduce([&k, &m]).unwrap()));
                assert_csr_bit_identical(&got_k1, &ref_k1, &format!("{order_name}/dep-1mat/{threads}t"));
                assert_csr_bit_identical(&got_k2, &ref_k2, &format!("{order_name}/dep-2mat-k/{threads}t"));
                assert_csr_bit_identical(&got_m2, &ref_m2, &format!("{order_name}/dep-2mat-m/{threads}t"));
            }
        }

        // Tiny budget must still reject oversized dependent reductions cleanly.
        let tight = Budget { max_bytes: 1024, pattern_entries: 0, matrices: 1 };
        let red_tight = Reduction::with_order(&layout, std::iter::empty(), &natural, &rows, fixed_x0, tight).unwrap();
        let err = red_tight.reduce([&k]).unwrap_err().to_string();
        assert!(err.contains("couplings tie too many nodes together"), "{err}");
    }

    #[test]
    fn reduce_general_large_n_budgeted_workspaces_and_sparse_clearing() {
        let nodes = 50_000usize;
        let layout = DofLayout::uniform(0..nodes as u32, DofSet::TRANSLATIONS);
        let dofs = layout.dofs();
        let order: Vec<usize> = (0..nodes).collect();
        // Eliminate node 0's 3 translations onto nodes 1 and 2 so `reduce_general` runs.
        let rows: Vec<Row<'static>> = (0..3)
            .map(|dir| Row {
                terms: vec![(dir, 1.0), (3 + dir, -0.6), (6 + dir, -0.4)],
                pivot: dir,
                value: 0.0,
                coupling: "large_tie",
                source: Source::Tie,
            })
            .collect();
        let no_bc = |active: &[bool]| Ok(vec![None; active.len()]);

        // Symmetric tridiagonal matrix over 150k DOFs (~450k nonzeros).
        let mut ptr = Vec::with_capacity(dofs + 1);
        let mut idx = Vec::with_capacity(3 * dofs);
        let mut val = Vec::with_capacity(3 * dofs);
        ptr.push(0);
        for r in 0..dofs {
            if r > 0 {
                idx.push(r - 1);
                val.push(-1.0 - ((r - 1) % 7) as f64 * 0.1);
            }
            idx.push(r);
            val.push(10.0 + (r % 11) as f64 * 0.25);
            if r + 1 < dofs {
                idx.push(r + 1);
                val.push(-1.0 - (r % 7) as f64 * 0.1);
            }
            ptr.push(idx.len());
        }
        let k = Csr { n: dofs, ptr, idx, val };

        let generous = Budget { max_bytes: usize::MAX, pattern_entries: k.idx.len(), matrices: 1 };
        let red = Reduction::with_order(&layout, std::iter::empty(), &order, &rows, no_bc, generous).unwrap();
        let n = red.neq();
        assert_eq!(n, dofs - 3);
        assert!(red.has_dependents);
        assert_eq!(general_block_rows(n), MAX_GENERAL_BLOCK_ROWS);
        assert!(n.div_ceil(general_block_rows(n)) > GENERAL_TARGET_BLOCKS, "exercise many blocks per worker");

        let [got_1t] = fieldcraft_parallel::with_threads(1, || red.reduce([&k]).unwrap());
        for threads in [2usize, 4] {
            let [got] = fieldcraft_parallel::with_threads(threads, || red.reduce([&k]).unwrap());
            assert_csr_bit_identical(&got, &got_1t, &format!("large_n/{threads}t"));
        }

        // Spot-check tied row 0 (dof 3 absorbs 0.6 weight from eliminated dof 0) and an interior row.
        let (r0_cols, r0_vals) = got_1t.row(0);
        let entry = |col: usize| r0_cols.binary_search(&col).ok().map(|i| r0_vals[i]);
        assert!((entry(0).unwrap() - 14.35).abs() < 1e-12, "row 0 diag = {:?}", entry(0));
        assert!((entry(3).unwrap() - 2.4).abs() < 1e-12, "row 0 tie coupling = {:?}", entry(3));
        let (mid_cols, mid_vals) = got_1t.row(100_000);
        assert_eq!(mid_cols, &[99_999, 100_000, 100_001]);
        assert_eq!(mid_vals, k.row(100_003).1);

        let total = got_1t.idx.len();
        let matrix_bytes = total * 8 * 2;
        let num_ws_bytes = n * (std::mem::size_of::<u8>() + std::mem::size_of::<[f64; 1]>());

        // Budget with room for the reduced matrix plus exactly one numeric workspace must succeed
        // even on 4 threads by capping worker workspaces instead of allocating per block/thread.
        let one_ws_budget = Budget { max_bytes: matrix_bytes + num_ws_bytes, pattern_entries: k.idx.len(), matrices: 1 };
        let red_one = Reduction::with_order(&layout, std::iter::empty(), &order, &rows, no_bc, one_ws_budget).unwrap();
        let [got_capped] = fieldcraft_parallel::with_threads(4, || red_one.reduce([&k]).unwrap());
        assert_csr_bit_identical(&got_capped, &got_1t, "large_n/budget_capped_1ws");

        // One byte short of a single numeric workspace must return `Error::Limit` cleanly.
        let short_num = Budget { max_bytes: matrix_bytes + num_ws_bytes - 1, pattern_entries: k.idx.len(), matrices: 1 };
        let red_short_num = Reduction::with_order(&layout, std::iter::empty(), &order, &rows, no_bc, short_num).unwrap();
        let err = red_short_num.reduce([&k]).unwrap_err();
        assert!(matches!(err, Error::Limit(_)), "expected Limit, got {err:?}");
        assert!(err.to_string().contains("workspace"), "{err}");

        // One byte short of a single symbolic workspace must return `Error::Limit` before counting.
        let short_sym = Budget { max_bytes: n - 1, pattern_entries: k.idx.len(), matrices: 1 };
        let red_short_sym = Reduction::with_order(&layout, std::iter::empty(), &order, &rows, no_bc, short_sym).unwrap();
        let err = red_short_sym.reduce([&k]).unwrap_err();
        assert!(matches!(err, Error::Limit(_)), "expected Limit, got {err:?}");
        assert!(err.to_string().contains("workspace"), "{err}");
    }

    #[test]
    fn reduce_general_workspace_scales_o_touched_above_two_million_eqs() {
        let n = 2_500_000usize;
        let block_rows = general_block_rows(n);
        assert_eq!(block_rows, MAX_GENERAL_BLOCK_ROWS);
        let num_blocks = n.div_ceil(block_rows);
        assert_eq!(num_blocks, 611);

        // One symbolic workspace reused across all 611 blocks clears only touched entries, O(touched).
        let mut sym = SymbolicWorkspace::new(n).unwrap();
        let sym_ptr = sym.mark.as_ptr();
        let mut sym_cleared = 0usize;
        for block in 0..num_blocks {
            sym.touched.clear();
            let base = block * block_rows;
            for f in [base % n, (base + 7) % n, (base + 500_003) % n, (base + 1_700_009) % n] {
                if sym.mark[f] == 0 {
                    sym.mark[f] = 1;
                    sym.touched.push(f);
                }
            }
            sym_cleared += sym.clear_touched();
        }
        assert_eq!(sym_cleared, num_blocks * 4);
        assert_eq!(sym.mark.as_ptr(), sym_ptr);
        assert!(sym.mark.iter().all(|&m| m == 0));

        // Upgrading to a numeric workspace reuses `mark` in place and keeps sparse O(touched) clearing.
        let mut num = NumericWorkspace::<1>::from_symbolic(sym, n).unwrap();
        assert_eq!(num.mark.as_ptr(), sym_ptr);
        let mut num_cleared = 0usize;
        for block in 0..num_blocks {
            num.touched.clear();
            let base = block * block_rows;
            for f in [base % n, (base + 7) % n, (base + 500_003) % n, (base + 1_700_009) % n] {
                if num.mark[f] == 0 {
                    num.mark[f] = 1;
                    num.acc[f] = [0.0];
                    num.touched.push(f);
                }
                num.acc[f][0] += 1.0;
                assert_eq!(num.acc[f][0], 1.0);
            }
            num_cleared += num.clear_touched();
        }
        assert_eq!(num_cleared, num_blocks * 4);
        assert!(num.mark.iter().all(|&m| m == 0));

        // At n = 10M equations, per-thread budgeting caps worker count cleanly instead of OOMing.
        let n10m = 10_000_000usize;
        let ws_1mat = n10m * (std::mem::size_of::<u8>() + std::mem::size_of::<[f64; 1]>());
        let ws_2mat = n10m * (std::mem::size_of::<u8>() + std::mem::size_of::<[f64; 2]>());
        let default_budget = crate::Limits::MAX_FACTOR_ENTRIES * 8;
        assert_eq!(workspace_workers(ws_1mat, 800_000_000, default_budget, 16).unwrap(), 16);
        assert_eq!(workspace_workers(ws_2mat, 800_000_000, default_budget, 16).unwrap(), 14);
        assert!(matches!(workspace_workers(ws_1mat, 0, 50_000_000, 16), Err(Error::Limit(_))));
        assert!(matches!(workspace_workers(ws_1mat, usize::MAX - 10, usize::MAX, 16), Err(Error::Limit(_))));
    }

    #[test]
    #[ignore = "benchmark: run explicitly with -- --ignored --nocapture"]
    fn bench_reduction_reduce_and_mirror_lower() {
        const ITERS: usize = 15;
        let (nx, ny, nz) = (24usize, 24usize, 24usize);
        let nodes = nx * ny * nz;
        let (layout, k, m, _) = build_grid_3d(nx, ny, nz, true);
        let rp_base = nodes * 3;
        let budget = Budget { max_bytes: usize::MAX, pattern_entries: k.idx.len(), matrices: 2 };
        let natural: Vec<usize> = (0..nodes).collect();
        // 7919 is prime and coprime to 24^3 = 13824, simulating a nested-dissection permutation.
        let permuted: Vec<usize> = (0..nodes).map(|i| (i * 7919 + 13) % nodes).collect();
        let fixed_x0 = |active: &[bool]| Ok((0..active.len()).map(|d| if d < rp_base && (d / 3) % nx == 0 { Some(0.0) } else { None }).collect());

        let red_sel_sorted = Reduction::with_order(&layout, std::iter::empty(), &natural, &[], fixed_x0, budget).unwrap();
        let red_sel_perm = Reduction::with_order(&layout, std::iter::empty(), &permuted, &[], fixed_x0, budget).unwrap();
        let rows = build_dependent_rows(nx, ny, nz, rp_base);
        let red_dep_perm = Reduction::with_order(&layout, std::iter::empty(), &permuted, &rows, fixed_x0, budget).unwrap();

        let threads = fieldcraft_parallel::current_threads();
        println!(
            "bench_reduction_reduce_and_mirror_lower: grid={}x{}x{} ({} mesh dofs, {} nnz), threads={}, iters={}",
            nx,
            ny,
            nz,
            k.n,
            k.idx.len(),
            threads,
            ITERS
        );

        let t0 = std::time::Instant::now();
        let mut last_sel_sorted = None;
        for _ in 0..ITERS {
            let [out] = red_sel_sorted.reduce([&k]).unwrap();
            last_sel_sorted = Some(out);
        }
        let dt = t0.elapsed().as_secs_f64() * 1e3;
        let out = last_sel_sorted.unwrap();
        println!(
            "  selection_sorted   [1 mat]: total={:.2} ms ({:.2} ms/iter) neq={} nnz={} checksum={:#018x}",
            dt,
            dt / ITERS as f64,
            out.n,
            out.idx.len(),
            csr_checksum(&out)
        );

        let t0 = std::time::Instant::now();
        let mut last_sel_perm = None;
        for _ in 0..ITERS {
            let [out] = red_sel_perm.reduce([&k]).unwrap();
            last_sel_perm = Some(out);
        }
        let dt = t0.elapsed().as_secs_f64() * 1e3;
        let out = last_sel_perm.unwrap();
        println!(
            "  selection_permuted [1 mat]: total={:.2} ms ({:.2} ms/iter) neq={} nnz={} checksum={:#018x}",
            dt,
            dt / ITERS as f64,
            out.n,
            out.idx.len(),
            csr_checksum(&out)
        );

        let t0 = std::time::Instant::now();
        let mut last_sel_2 = None;
        for _ in 0..ITERS {
            let [out_k, out_m] = red_sel_perm.reduce([&k, &m]).unwrap();
            last_sel_2 = Some((out_k, out_m));
        }
        let dt = t0.elapsed().as_secs_f64() * 1e3;
        let (out_k, out_m) = last_sel_2.unwrap();
        println!(
            "  selection_permuted [2 mat]: total={:.2} ms ({:.2} ms/iter) neq={} nnz={} checksum={:#018x}/{:#018x}",
            dt,
            dt / ITERS as f64,
            out_k.n,
            out_k.idx.len(),
            csr_checksum(&out_k),
            csr_checksum(&out_m)
        );

        let t0 = std::time::Instant::now();
        let mut last_dep = None;
        for _ in 0..ITERS {
            let [out] = red_dep_perm.reduce([&k]).unwrap();
            last_dep = Some(out);
        }
        let dt = t0.elapsed().as_secs_f64() * 1e3;
        let dep_out = last_dep.unwrap();
        println!(
            "  dependents_permuted[1 mat]: total={:.2} ms ({:.2} ms/iter) neq={} nnz={} checksum={:#018x}",
            dt,
            dt / ITERS as f64,
            dep_out.n,
            dep_out.idx.len(),
            csr_checksum(&dep_out)
        );

        let mut mirror_mat = dep_out.clone();
        let t0 = std::time::Instant::now();
        for _ in 0..ITERS {
            mirror_mat.mirror_lower();
        }
        let dt = t0.elapsed().as_secs_f64() * 1e3;
        println!(
            "  mirror_lower       [1 mat]: total={:.2} ms ({:.2} ms/iter) n={} nnz={} checksum={:#018x}",
            dt,
            dt / ITERS as f64,
            mirror_mat.n,
            mirror_mat.idx.len(),
            csr_checksum(&mirror_mat)
        );
    }

    /// Two disconnected 3D block grids (each 4×6×6 cells) joined by nodal ties across the shared
    /// interface: `Reduction::ordered` builds the post-elimination slot graph (connecting the two
    /// parts) and achieves the same Cholesky factor fill as a single untied monolithic 8×6×6 grid
    /// oracle, while refusing an oversized reduced graph against `budget`.
    #[test]
    fn post_elimination_order_connects_tied_grids_and_reduces_fill() {
        let hex_grid = |slabs: usize, nx: usize, ny: usize, nz: usize, sx: f64| {
            let (px, py, pz) = (nx + 1, ny + 1, nz + 1);
            let per_part = px * py * pz;
            // X-plane-major numbering so dropping the conforming tie's slave plane leaves the
            // exact same vertex order as the monolithic untied slab.
            let id = move |part: usize, i: usize, j: usize, k: usize| part * per_part + k + pz * (j + py * i);
            let mut xyz = vec![[0.0; 3]; slabs * per_part];
            let mut elems: Vec<Vec<usize>> = Vec::new();
            for part in 0..slabs {
                for k in 0..pz {
                    for j in 0..py {
                        for i in 0..px {
                            xyz[id(part, i, j, k)] =
                                [(part as f64 + i as f64 / nx as f64) * sx, 1.5 * j as f64 / ny as f64, 1.5 * k as f64 / nz as f64];
                        }
                    }
                }
                for k in 0..nz {
                    for j in 0..ny {
                        for i in 0..nx {
                            elems.push(vec![
                                id(part, i, j, k),
                                id(part, i + 1, j, k),
                                id(part, i + 1, j + 1, k),
                                id(part, i, j + 1, k),
                                id(part, i, j, k + 1),
                                id(part, i + 1, j, k + 1),
                                id(part, i + 1, j + 1, k + 1),
                                id(part, i, j + 1, k + 1),
                            ]);
                        }
                    }
                }
            }
            let graph = NodeGraph::new(slabs * per_part, elems.iter());
            let layout = DofLayout::uniform(1..=(slabs * per_part) as u32, DofSet::TRANSLATIONS);
            let mut fixed = vec![None; layout.dofs()];
            for k in 0..pz {
                for j in 0..py {
                    for d in layout.range(id(0, 0, j, k)) {
                        fixed[d] = Some(0.0);
                    }
                }
            }
            (xyz, graph, layout, fixed, id)
        };

        let (nx, ny, nz) = (4usize, 6usize, 6usize);
        let (xyz_tied, graph_tied, layout_tied, fixed_tied, id_tied) = hex_grid(2, nx, ny, nz, 1.0);
        // Tie part 1's i = 0 face to part 0's i = nx face (node-to-node matching ties).
        let mut rows = Vec::new();
        for k in 0..=nz {
            for j in 0..=ny {
                let main = id_tied(0, nx, j, k);
                let sec = id_tied(1, 0, j, k);
                for (md, sd) in layout_tied.range(main).zip(layout_tied.range(sec)) {
                    rows.push(tie(vec![(sd, 1.0), (md, -1.0)], sd));
                }
            }
        }
        let budget_tied = Budget { max_bytes: usize::MAX, pattern_entries: graph_tied.entries(&layout_tied), matrices: 1 };
        let red_tied =
            Reduction::ordered(&layout_tied, std::iter::empty(), &graph_tied, &xyz_tied, &rows, |_| Ok(fixed_tied.clone()), budget_tied).unwrap();

        // Monolithic untied 8×6×6 oracle covering the exact same [0, 2] × [0, 1.5] × [0, 1.5] domain.
        let (xyz_mono, graph_mono, layout_mono, fixed_mono, _) = hex_grid(1, 2 * nx, ny, nz, 2.0);
        let budget_mono = Budget { max_bytes: usize::MAX, pattern_entries: graph_mono.entries(&layout_mono), matrices: 1 };
        let red_mono = Reduction::ordered(&layout_mono, std::iter::empty(), &graph_mono, &xyz_mono, &[], |_| Ok(fixed_mono), budget_mono).unwrap();

        let expected_neq = 3 * (2 * nx) * (ny + 1) * (nz + 1);
        assert_eq!(red_tied.neq(), expected_neq);
        assert_eq!(red_mono.neq(), expected_neq);

        let [kff_tied] = red_tied.reduce([&graph_tied.zero_matrix(&layout_tied)]).unwrap();
        let [kff_mono] = red_mono.reduce([&graph_mono.zero_matrix(&layout_mono)]).unwrap();
        let entries_tied = crate::cholesky::factor_entries(&crate::cholesky::UpperColumns::from_symmetric(&kff_tied));
        let entries_mono = crate::cholesky::factor_entries(&crate::cholesky::UpperColumns::from_symmetric(&kff_mono));
        // The conforming-tie and monolithic reduced free-slot graphs and coordinates are
        // isomorphic, so nested dissection produces the exact same Cholesky factor fill.
        assert_eq!(
            entries_tied, entries_mono,
            "post-tie ordering must match monolithic untied fill exactly: tied={entries_tied}, mono={entries_mono}"
        );

        // Tight budget is refused before allocating an oversized reduced slot graph.
        let tight = Budget { max_bytes: 32, pattern_entries: graph_tied.entries(&layout_tied), matrices: 1 };
        let err = Reduction::ordered(&layout_tied, std::iter::empty(), &graph_tied, &xyz_tied, &rows, |_| Ok(fixed_tied), tight).unwrap_err();
        assert!(matches!(err, Error::Limit(_)), "expected Error::Limit, got {err:?}");
    }

    /// Reference-point slots present in `graph` (from discrete elements or generalized plane
    /// strain) must be included in `0..graph_slots` so distributing couplings that eliminate a
    /// reference point onto mesh nodes propagate their `A–B` edges into the reduced slot graph and
    /// enforce the fill budget.
    #[test]
    fn post_elimination_order_includes_reference_point_slots_for_distributing_coupling() {
        let k = 10usize;
        let mut b = DofLayout::builder();
        for label in 1..=(2 * k) as u32 {
            b.node(label, DofSet::TRANSLATIONS);
        }
        b.point(100, DofSet::TRANSLATIONS);
        b.point(101, DofSet::TRANSLATIONS);
        let layout = b.build();
        let rp_a = layout.point_slot(0);
        let rp_b = layout.point_slot(1);

        // Mesh nodes carry only self-blocks (`2k = 20` slot pairs); the two reference points are
        // coupled by a discrete element `(rp_a, rp_b)` in `graph`.
        let mut blocks: Vec<Vec<usize>> = (0..2 * k).map(|s| vec![s]).collect();
        blocks.push(vec![rp_a, rp_b]);
        let graph = NodeGraph::new(layout.slots(), blocks.iter());
        let xyz: Vec<[f64; 3]> = (0..2 * k).map(|i| [i as f64, 0.0, 0.0]).collect();

        // Distributing couplings eliminate `rp_a` onto nodes `0..k` and `rp_b` onto `k..2k`.
        let w = -1.0 / k as f64;
        let mut rows = Vec::new();
        for c in 0..3 {
            let mut terms_a = vec![(layout.range(rp_a).start + c, 1.0)];
            let mut terms_b = vec![(layout.range(rp_b).start + c, 1.0)];
            for s in 0..k {
                terms_a.push((layout.range(s).start + c, w));
                terms_b.push((layout.range(k + s).start + c, w));
            }
            rows.push(Row { terms: terms_a, pivot: layout.range(rp_a).start + c, value: 0.0, coupling: "dist_a", source: Source::Coupling });
            rows.push(Row { terms: terms_b, pivot: layout.range(rp_b).start + c, value: 0.0, coupling: "dist_b", source: Source::Coupling });
        }

        // Through `(rp_a, rp_b)`, every node in `0..2k` couples to every node in `0..2k`:
        // `(2k)^2 = 400` slot pairs, vs only `2k = 20` if reference-point slots were skipped.
        // A budget allowing 100 entries (`max_bytes = 100 * 16` with `matrices = 1`) must refuse it.
        let tight = Budget { max_bytes: 100 * 16, pattern_entries: graph.entries(&layout), matrices: 1 };
        let err = Reduction::ordered(&layout, std::iter::empty(), &graph, &xyz, &rows, |a| Ok(vec![None; a.len()]), tight).unwrap_err();
        assert!(matches!(err, Error::Limit(_)), "expected Error::Limit, got {err:?}");

        // With an ample budget, all `2k` mesh nodes (60 DOFs) stay free, both reference points are
        // eliminated, and `(rp_a, rp_b)` densely couples all 60 DOFs: `60^2 = 3600` entries.
        let ample = Budget { max_bytes: usize::MAX, pattern_entries: graph.entries(&layout), matrices: 1 };
        let red = Reduction::ordered(&layout, std::iter::empty(), &graph, &xyz, &rows, |a| Ok(vec![None; a.len()]), ample).unwrap();
        assert_eq!(red.neq(), 2 * k * 3);
        let [kff] = red.reduce([&graph.zero_matrix(&layout)]).unwrap();
        assert_eq!(kff.val.len(), (2 * k * 3) * (2 * k * 3));
    }

    #[test]
    fn post_elimination_order_refuses_mismatched_xyz_length() {
        let layout = DofLayout::uniform(1..=3, DofSet::TEMPERATURE);
        let graph = NodeGraph::new(layout.nodes(), [&[0usize, 1, 2][..]].into_iter());
        let budget = Budget { max_bytes: usize::MAX, pattern_entries: graph.entries(&layout), matrices: 1 };

        let short = Reduction::ordered(&layout, std::iter::empty(), &graph, &[[0.0; 3]; 2], &[], |a| Ok(vec![None; a.len()]), budget).unwrap_err();
        assert!(matches!(short, Error::Internal(_)), "expected Error::Internal for short xyz, got {short:?}");

        let empty = Reduction::ordered(&layout, std::iter::empty(), &graph, &[], &[], |a| Ok(vec![None; a.len()]), budget).unwrap_err();
        assert!(matches!(empty, Error::Internal(_)), "expected Error::Internal for empty xyz, got {empty:?}");
    }

    #[test]
    fn post_elimination_order_does_not_charge_fixed_slots_against_budget() {
        // 20-node scalar (heat) chain where 17 nodes are fixed, 2 are free (slots 17 and 18), and
        // slot 19 is tied to slot 18. Total mesh slot pairs in the 19-node compacted graph exceed
        // 50, while the free reduced matrix has only 4 entries (2×2 block on slots 17 and 18).
        let n = 20usize;
        let layout = DofLayout::uniform(1..=n as u32, DofSet::TEMPERATURE);
        let edges: Vec<[usize; 2]> = (0..n - 1).map(|i| [i, i + 1]).collect();
        let graph = NodeGraph::new(n, edges.iter().map(|e| e.as_slice()));
        let xyz: Vec<[f64; 3]> = (0..n).map(|i| [i as f64, 0.0, 0.0]).collect();
        let rows = [tie(vec![(19, 1.0), (18, -1.0)], 19)];
        let fixed = |active: &[bool]| Ok((0..active.len()).map(|d| (d < 17).then_some(0.0)).collect());

        // Budget allows the 2×2 free matrix (4 entries, `4 * 16 = 64` bytes for `matrices = 1`) plus
        // one reduction workspace, yet stays far below the >50 slot pairs (>800 bytes) the full
        // geometric mesh graph would charge if fixed slots were counted against the budget.
        let tight = Budget { max_bytes: 160, pattern_entries: graph.entries(&layout), matrices: 1 };
        let red = Reduction::ordered(&layout, std::iter::empty(), &graph, &xyz, &rows, fixed, tight).unwrap();
        assert_eq!(red.neq(), 2);
        let [kff] = red.reduce([&graph.zero_matrix(&layout)]).unwrap();
        assert_eq!(kff.val.len(), 4);
    }
}
