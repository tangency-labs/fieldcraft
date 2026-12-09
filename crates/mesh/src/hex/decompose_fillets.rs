//! Automatic 3D block decomposition for the fillets-and-rounds part family:
//!
//! 1. **Rounded boxes** (6 planar faces, 12 convex cylindrical edge fillets, 8 convex spherical
//!    corner blends): an O-grid (pillowed) block topology split at the fillet tangent planes so
//!    that no hexahedral corner flattens to 180° on a cylindrical edge or spherical corner, and
//!    curvature-driven refinement stays localized to the fillet and corner strips.
//! 2. **Filleted L-brackets with transverse holes** (two orthogonal legs joined by a concave
//!    cylindrical inside fillet along the extrusion axis, with zero or more transverse cylindrical
//!    through-holes piercing either or both legs): partitioned into conforming width slabs, a
//!    diagonal two-block split across the concave fillet corner, and four-block O-grid rings
//!    around each transverse hole. Each hole in a leg must occupy a distinct slab cell (disjoint
//!    holes whose coordinate intervals overlap along both the leg and width axes are rejected as
//!    [`Error::Unsupported`]).
//!
//! Both recognizers are frame- and position-independent (arbitrary orthonormal frames, dimensions,
//! and radii), purely deterministic, and project the resulting conforming multi-block topology
//! onto the exact B-rep surfaces via [`crate::project::project_mesh_with_field`].
//!
//! # Sources
//! - W. J. Gordon, L. C. Thiel, *Transfinite mappings and their application to grid generation*,
//!   Applied Mathematics and Computation 10–11:171–233, 1982 (transfinite block interpolation).
//! - C. Ronchi, R. Iacono, P. S. Paolucci, *The "Cubed Sphere": A New Method for the Solution of
//!   Partial Differential Equations in Spherical Geometry*, J. Comput. Phys. 124(1):93–114, 1996
//!   (inscribed-cube corner projection factor `1 − 1/√3` and inner-cube ratio `sphere_cube_ratio`).
//! - J. F. Thompson, B. K. Soni, N. P. Weatherill (eds.), *Handbook of Grid Generation*, CRC
//!   Press, 1999, ch. 13 (O-grid / pillowed block topologies around circular holes and blends).
//! - J. R. Shewchuk, *Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric
//!   Predicates*, Discrete & Computational Geometry 18(3):305–363, 1997 (adaptive-precision
//!   `orient3d` for face convexity and block orientation).
//! - P. J. Frey, P.-L. George, *Mesh Generation: Application to Finite Elements*, 2nd ed.,
//!   Wiley–ISTE, 2008 (chordal-tolerance geometric size map `2 acos(1 − δ / ρ)`).

use std::collections::BTreeMap;

use super::brep::RELATIVE_EPS;
use super::decompose_common::{AXIS_TOL, BrepGeometry, block_face_for_quad, canonical_dir, orient_block, plane_axis_offset, refuse_edge_seeds};
use super::geom::{Surface, add, scale, unit};
use super::{Ctx, Raw};
use crate::predicates::{Sign, tet_volume_sign_finite};
use crate::project::topology::{FACE_SIDES, corner_at};
use crate::project::{DEFAULT_MIN_QUALITY, Geometry, PLANE_CAPTURE_FRACTION, ProjectOptions, Topology, project_mesh_with_field};
use crate::vec3::{P, dot, norm, sub};
use crate::{Error, Result};

/// Relative tolerance for matching fillet/hole centers and radii against box/bracket planes
/// (matches [`super::decompose_3d`]'s `REL_TOL`).
const GEOM_REL_TOL: f64 = 1e-3; // unit-factors: relative geometric tolerance

/// Relative merge epsilon for 1D slab breakpoints (matches `brep::FLAT`).
const SLAB_MERGE_REL: f64 = 1e-9; // unit-factors: relative to slab span

/// Minimum quantization grid spacing in [`VertexPool`] (matches `decompose_common::DIR_TIE_TOL`).
const VERTEX_POOL_MIN_TOL: f64 = 1e-12; // unit-factors: dimensionless coordinate quantization floor

/// Whether a body is recognised by the fillets-and-rounds decomposer (without meshing it).
///
/// Used by [`super::hex_plan`] so `mesh.hex.detect` reports `automatic: "decompose"` for
/// recognised rounded boxes and filleted brackets. Refuses matched edge seeds with the same
/// error as [`mesh`].
pub(super) fn recognizes(ctx: &Ctx<'_>) -> Result<bool> {
    refuse_edge_seeds(ctx, "automatic 3D decomposition")?;
    let geom = BrepGeometry::new(ctx)?;
    Ok(recognize_rounded_box(ctx, &geom)?.is_some() || recognize_filleted_bracket(ctx, &geom)?.is_some())
}

/// Try to decompose and mesh a body in the fillets-and-rounds family.
///
/// Returns `Ok(Some(Raw))` when recognized and meshed, `Ok(None)` when the body does not match
/// either recognizer, `Err(Error::Limit(_))` or cancellation when a hard limit is hit, or
/// `Err(Error::Unsupported(_))` when a recognized body cannot be meshed (e.g., matched edge seeds).
pub(super) fn mesh(ctx: &Ctx<'_>) -> Result<Option<Raw>> {
    refuse_edge_seeds(ctx, "automatic 3D decomposition")?;
    let geom = BrepGeometry::new(ctx)?;
    if let Some(rb) = recognize_rounded_box(ctx, &geom)? {
        return mesh_rounded_box(ctx, &geom, &rb).map(Some);
    }
    if let Some(fb) = recognize_filleted_bracket(ctx, &geom)? {
        return mesh_filleted_bracket(ctx, &geom, &fb).map(Some);
    }
    Ok(None)
}

// ---------------------------------------------------------------------------
// Shared geometry & exact-predicate helpers
// ---------------------------------------------------------------------------

/// Compute `ProjectOptions::max_arc_angle` for a minimum curved radius and chordal tolerance,
/// returning `Error::Limit` when a positive chordal tolerance underflows `chord_angle` to zero
/// or requires more than `MAX_DIVISIONS` on a quarter-turn arc.
fn checked_max_arc_angle(min_radius: f64, chordal_tolerance: f64) -> Result<f64> {
    let max_turn = super::max_curve_turn(chordal_tolerance);
    if chordal_tolerance > 0.0 {
        let angle = crate::size::chord_angle(min_radius, chordal_tolerance);
        if !(angle > 0.0 && angle.is_finite()) {
            return Err(Error::Limit(format!(
                "chordal tolerance {chordal_tolerance:.3e} on radius {min_radius:.3e} exceeds the division limit ({})",
                crate::block::MAX_DIVISIONS
            )));
        }
        let eff = angle.min(max_turn);
        let quarter_divs = std::f64::consts::FRAC_PI_2 / eff;
        if !(quarter_divs.is_finite() && quarter_divs <= crate::block::MAX_DIVISIONS as f64) {
            return Err(Error::Limit(format!(
                "chordal tolerance {chordal_tolerance:.3e} on radius {min_radius:.3e} requires {quarter_divs:.0} divisions per quarter-turn; limit is {}",
                crate::block::MAX_DIVISIONS
            )));
        }
        Ok(eff)
    } else {
        Ok(max_turn)
    }
}

/// Negate a vector while normalizing `-0.0` to `+0.0`.
fn negate_dir(d: P) -> P {
    d.map(|x| if x == 0.0 { 0.0 } else { -x })
}

/// Ensure `(u, v, w)` is a right-handed frame using Shewchuk adaptive-precision `orient3d`.
fn ensure_right_handed_frame(u: P, v: P, w: P) -> Result<(P, P, P)> {
    match tet_volume_sign_finite([0.0; 3], u, v, w)? {
        Sign::Positive => Ok((u, v, w)),
        Sign::Negative => Ok((u, v, negate_dir(w))),
        Sign::Zero => Err(Error::Unsupported("frame axes are coplanar".into())),
    }
}

/// Whether cylindrical face `f` is convex, decided by Shewchuk's exact adaptive-precision
/// `orient3d` predicate: for an outward-oriented triangle `(a, b, c)` on a convex cylinder,
/// the signed tetrahedron `(axis_pt, a, b, c)` has `Sign::Positive` where `axis_pt` is the
/// axial projection of the triangle's centroid onto the cylinder axis.
fn cylinder_is_convex(ctx: &Ctx<'_>, f: usize, origin: P, axis: P) -> Option<bool> {
    let face = ctx.brep.faces.get(f)?;
    let axis = unit(axis)?;
    let pts = ctx.brep.surface.points();
    let tris = ctx.brep.surface.triangles();
    let (mut pos, mut neg) = (0usize, 0usize);
    for &t in &face.triangles {
        let tri = tris.get(t as usize)?;
        let a = *pts.get(tri[0] as usize)?;
        let b = *pts.get(tri[1] as usize)?;
        let c = *pts.get(tri[2] as usize)?;
        let centroid = scale(add(add(a, b), c), 1.0 / 3.0);
        let axis_pt = add(origin, scale(axis, dot(sub(centroid, origin), axis)));
        match tet_volume_sign_finite(axis_pt, a, b, c).ok()? {
            Sign::Positive => pos += 1,
            Sign::Negative => neg += 1,
            Sign::Zero => {}
        }
    }
    (pos != neg).then_some(pos > neg)
}

/// Whether spherical face `f` is convex, decided by Shewchuk's exact adaptive-precision
/// `orient3d` predicate: for an outward-oriented triangle `(a, b, c)` on a convex sphere
/// centered at `center`, the signed tetrahedron `(center, a, b, c)` has `Sign::Positive`.
fn sphere_is_convex(ctx: &Ctx<'_>, f: usize, center: P) -> Option<bool> {
    let face = ctx.brep.faces.get(f)?;
    let pts = ctx.brep.surface.points();
    let tris = ctx.brep.surface.triangles();
    let (mut pos, mut neg) = (0usize, 0usize);
    for &t in &face.triangles {
        let tri = tris.get(t as usize)?;
        let a = *pts.get(tri[0] as usize)?;
        let b = *pts.get(tri[1] as usize)?;
        let c = *pts.get(tri[2] as usize)?;
        match tet_volume_sign_finite(center, a, b, c).ok()? {
            Sign::Positive => pos += 1,
            Sign::Negative => neg += 1,
            Sign::Zero => {}
        }
    }
    (pos != neg).then_some(pos > neg)
}

/// Group planar faces `(face_idx, point, outward_normal)` by parallel canonical axis.
fn group_planes_by_axis(planes: &[(usize, P, P)]) -> Vec<(P, Vec<(usize, P, P)>)> {
    let mut groups: Vec<(P, Vec<(usize, P, P)>)> = Vec::new();
    for &(f, pt, n) in planes {
        let Some(u) = unit(n) else { continue };
        let cn = canonical_dir(u);
        if let Some((_, list)) = groups.iter_mut().find(|(ax, _)| dot(*ax, cn).abs() >= 1.0 - AXIS_TOL) {
            list.push((f, pt, n));
        } else {
            groups.push((cn, vec![(f, pt, n)]));
        }
    }
    groups
}

/// Orthonormalize three nearly orthogonal unit vectors and orient right-handed with `orient3d`.
fn orthonormal_frame(a0: P, a1: P, a2: P) -> Result<[P; 3]> {
    if dot(a0, a1).abs() > AXIS_TOL || dot(a0, a2).abs() > AXIS_TOL || dot(a1, a2).abs() > AXIS_TOL {
        return Err(Error::Unsupported("plane normals are not mutually orthogonal".into()));
    }
    let e0 = unit(a0).ok_or_else(|| Error::Unsupported("degenerate axis 0".into()))?;
    let e1 = unit(sub(a1, scale(e0, dot(a1, e0)))).ok_or_else(|| Error::Unsupported("degenerate axis 1".into()))?;
    let e2_raw = sub(sub(a2, scale(e0, dot(a2, e0))), scale(e1, dot(a2, e1)));
    let e2 = unit(e2_raw).ok_or_else(|| Error::Unsupported("degenerate axis 2".into()))?;
    let (e0, e1, e2) = ensure_right_handed_frame(e0, e1, e2)?;
    Ok([e0, e1, e2])
}

// ---------------------------------------------------------------------------
// Family 1: Rounded Box (6 planes, 12 convex cylinders, 8 convex spheres)
// ---------------------------------------------------------------------------

struct RoundedBox {
    axes: [P; 3],
    lo: [f64; 3],
    hi: [f64; 3],
    radius: f64,
    plane_faces: [[u32; 2]; 3],
    cyl_faces: [[[u32; 2]; 2]; 3],
    sphere_faces: [u32; 8],
}

impl RoundedBox {
    fn to_world(&self, local: P) -> P {
        add(add(scale(self.axes[0], local[0]), scale(self.axes[1], local[1])), scale(self.axes[2], local[2]))
    }

    fn to_local(&self, world: P) -> P {
        [dot(world, self.axes[0]), dot(world, self.axes[1]), dot(world, self.axes[2])]
    }

    /// Exact Minkowski projection of an outer box point in local coordinates onto the rounded box.
    fn project_local_outer(&self, p: P) -> P {
        let r = self.radius;
        let c = [0, 1, 2].map(|d| p[d].clamp(self.lo[d] + r, self.hi[d] - r));
        let v = sub(p, c);
        let n = norm(v);
        if n > 0.0 { add(c, scale(v, r / n)) } else { p }
    }

    /// Exact B-rep face index for an outer block face whose local centroid is `fc`.
    fn face_for_local_centroid(&self, fc: P) -> u32 {
        let r = self.radius;
        let zone = [0, 1, 2].map(|d| {
            if fc[d] < self.lo[d] + r {
                0usize
            } else if fc[d] > self.hi[d] - r {
                2usize
            } else {
                1usize
            }
        });
        let count_mid = zone.iter().filter(|&&k| k == 1).count();
        match count_mid {
            2 => {
                let d = zone.iter().position(|&k| k != 1).unwrap_or(0);
                let side = usize::from(zone[d] == 2);
                self.plane_faces[d][side]
            }
            1 => {
                let d = zone.iter().position(|&k| k == 1).unwrap_or(0);
                let (e1, e2) = match d {
                    0 => (1, 2),
                    1 => (0, 2),
                    _ => (0, 1),
                };
                let s1 = usize::from(zone[e1] == 2);
                let s2 = usize::from(zone[e2] == 2);
                self.cyl_faces[d][s2][s1]
            }
            _ => {
                let s0 = usize::from(zone[0] == 2);
                let s1 = usize::from(zone[1] == 2);
                let s2 = usize::from(zone[2] == 2);
                self.sphere_faces[(s2 << 2) | (s1 << 1) | s0]
            }
        }
    }
}

fn recognize_rounded_box(ctx: &Ctx<'_>, geom: &BrepGeometry<'_>) -> Result<Option<RoundedBox>> {
    if ctx.brep.faces.len() != 26 {
        return Ok(None);
    }
    if !ctx.brep.surface.shells().first().is_some_and(|s| s.genus == 0) {
        return Ok(None);
    }

    let mut planes = Vec::new();
    let mut cylinders = Vec::new();
    let mut spheres = Vec::new();

    for f in 0..ctx.brep.faces.len() {
        if let Some((pt, n)) = geom.plane(f) {
            planes.push((f, pt, n));
        } else {
            match geom.face(f as u32).and_then(|face| face.snap) {
                Some(Surface::Cylinder { origin, axis, radius }) => {
                    if !(radius > 0.0 && radius.is_finite()) {
                        return Ok(None);
                    }
                    if cylinder_is_convex(ctx, f, origin, axis) != Some(true) {
                        return Ok(None);
                    }
                    cylinders.push((f, origin, axis, radius));
                }
                Some(Surface::Sphere { center, radius }) => {
                    if !(radius > 0.0 && radius.is_finite()) {
                        return Ok(None);
                    }
                    if sphere_is_convex(ctx, f, center) != Some(true) {
                        return Ok(None);
                    }
                    spheres.push((f, center, radius));
                }
                _ => return Ok(None),
            }
        }
    }

    if planes.len() != 6 || cylinders.len() != 12 || spheres.len() != 8 {
        return Ok(None);
    }

    let groups = group_planes_by_axis(&planes);
    if groups.len() != 3 || groups.iter().any(|(_, list)| list.len() != 2) {
        return Ok(None);
    }

    let Ok(axes) = orthonormal_frame(groups[0].0, groups[1].0, groups[2].0) else {
        return Ok(None);
    };

    let mut lo = [0.0; 3];
    let mut hi = [0.0; 3];
    let mut plane_faces = [[0u32; 2]; 3];
    for d in 0..3 {
        let (_, list) = &groups[d];
        let mut neg = None;
        let mut pos = None;
        for &(f, pt, n) in list {
            let dp = dot(n, axes[d]);
            let Some(off) = plane_axis_offset([0.0; 3], axes[d], pt, n) else {
                return Ok(None);
            };
            if dp < -(1.0 - AXIS_TOL) && neg.is_none() {
                neg = Some((f as u32, off));
            } else if dp > 1.0 - AXIS_TOL && pos.is_none() {
                pos = Some((f as u32, off));
            } else {
                return Ok(None);
            }
        }
        let (Some((fa, a)), Some((fb, b))) = (neg, pos) else { return Ok(None) };
        if !(b > a && a.is_finite() && b.is_finite()) {
            return Ok(None);
        }
        lo[d] = a;
        hi[d] = b;
        plane_faces[d] = [fa, fb];
    }

    // Verify uniform fillet radius across all 8 spheres and 12 cylinders.
    let radius = spheres.first().map_or(0.0, |s| s.2);
    if !(radius > 0.0 && radius.is_finite()) {
        return Ok(None);
    }
    let lengths = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    let min_dim = lengths[0].min(lengths[1]).min(lengths[2]);
    // Axis-orthonormalization drift over the bounding diagonal is bounded by `AXIS_TOL * diagonal`.
    let geom_tol = (GEOM_REL_TOL * radius).max(AXIS_TOL * ctx.brep.diagonal);
    if !(2.0 * radius < min_dim - geom_tol) {
        return Ok(None);
    }

    let mut sphere_faces = [0u32; 8];
    let mut sphere_slots = [false; 8];
    let mut cyl_faces = [[[0u32; 2]; 2]; 3];
    let mut cyl_slots = [false; 12];

    let to_local_pt = |world: P| [dot(world, axes[0]), dot(world, axes[1]), dot(world, axes[2])];

    // Match each of the 8 spheres to a unique octant corner (s0, s1, s2).
    for &(f, center, r) in &spheres {
        if (r - radius).abs() > geom_tol {
            return Ok(None);
        }
        let lc = to_local_pt(center);
        let mut slot = 0usize;
        for d in 0..3 {
            let c0 = lo[d] + radius;
            let c1 = hi[d] - radius;
            if (lc[d] - c0).abs() <= geom_tol {
                // bit 0
            } else if (lc[d] - c1).abs() <= geom_tol {
                slot |= 1 << d;
            } else {
                return Ok(None);
            }
        }
        if sphere_slots[slot] {
            return Ok(None);
        }
        sphere_slots[slot] = true;
        sphere_faces[slot] = f as u32;
    }
    if !sphere_slots.iter().all(|&x| x) {
        return Ok(None);
    }

    // Match each of the 12 cylinders to a unique box edge (axis d, s1, s2).
    for &(f, origin, axis, r) in &cylinders {
        if (r - radius).abs() > geom_tol {
            return Ok(None);
        }
        let Some(d) = (0..3).find(|&k| dot(axis, axes[k]).abs() >= 1.0 - AXIS_TOL) else {
            return Ok(None);
        };
        let (e1, e2) = match d {
            0 => (1, 2),
            1 => (0, 2),
            _ => (0, 1),
        };
        let lo_orig = to_local_pt(origin);
        let side = |k: usize| -> Option<usize> {
            if (lo_orig[k] - (lo[k] + radius)).abs() <= geom_tol {
                Some(0)
            } else if (lo_orig[k] - (hi[k] - radius)).abs() <= geom_tol {
                Some(1)
            } else {
                None
            }
        };
        let (Some(s1), Some(s2)) = (side(e1), side(e2)) else {
            return Ok(None);
        };
        let slot = d * 4 + s2 * 2 + s1;
        if cyl_slots[slot] {
            return Ok(None);
        }
        cyl_slots[slot] = true;
        cyl_faces[d][s2][s1] = f as u32;
    }
    if !cyl_slots.iter().all(|&x| x) {
        return Ok(None);
    }

    let rb = RoundedBox { axes, lo, hi, radius, plane_faces, cyl_faces, sphere_faces };

    // Verify all surface points stay inside the box bounds.
    let bound_tol = (2.0 * ctx.opts.chordal_tolerance.max(0.0)).max(geom_tol);
    for &p in ctx.brep.surface.points() {
        let lp = rb.to_local(p);
        for d in 0..3 {
            if lp[d] < lo[d] - bound_tol || lp[d] > hi[d] + bound_tol {
                return Ok(None);
            }
        }
    }

    Ok(Some(rb))
}

/// Exact trimmed Minkowski projection geometry for a [`RoundedBox`] when at least one axis is
/// not split at its tangent planes, preventing untrimmed cylinder/plane extensions from capturing
/// outer block faces during curvature sampling or projection.
struct RoundedBoxGeometry<'a>(&'a RoundedBox);

impl RoundedBoxGeometry<'_> {
    fn project_and_normal_local(&self, lp: P) -> (P, P) {
        let rb = self.0;
        let r = rb.radius;
        let c = [0, 1, 2].map(|d| lp[d].clamp(rb.lo[d] + r, rb.hi[d] - r));
        let v = sub(lp, c);
        let n = norm(v);
        if n > 0.0 && n.is_finite() {
            let dir = scale(v, 1.0 / n);
            (add(c, scale(dir, r)), dir)
        } else {
            // Point is strictly inside (or on the boundary of) the inner core box: push radially
            // to the nearest face of the inner box + r.
            let mut best_d = 0usize;
            let mut best_side = 0usize;
            let mut best_dist = f64::INFINITY;
            for (d, &coord) in lp.iter().enumerate() {
                let d0 = (coord - (rb.lo[d] + r)).abs();
                if d0 < best_dist {
                    best_dist = d0;
                    best_d = d;
                    best_side = 0;
                }
                let d1 = ((rb.hi[d] - r) - coord).abs();
                if d1 < best_dist {
                    best_dist = d1;
                    best_d = d;
                    best_side = 1;
                }
            }
            let mut proj = lp;
            proj[best_d] = if best_side == 0 { rb.lo[best_d] } else { rb.hi[best_d] };
            let mut dir = [0.0; 3];
            dir[best_d] = if best_side == 0 { -1.0 } else { 1.0 };
            (proj, dir)
        }
    }
}

impl Geometry for RoundedBoxGeometry<'_> {
    fn project(&self, _face: u32, p: P) -> Option<P> {
        let (proj_local, _) = self.project_and_normal_local(self.0.to_local(p));
        Some(self.0.to_world(proj_local))
    }

    fn normal(&self, _face: u32, p: P) -> Option<P> {
        let (_, dir_local) = self.project_and_normal_local(self.0.to_local(p));
        unit(self.0.to_world(dir_local))
    }
}

fn mesh_rounded_box(ctx: &Ctx<'_>, geom: &BrepGeometry<'_>, rb: &RoundedBox) -> Result<Raw> {
    let max_arc_angle = checked_max_arc_angle(rb.radius, ctx.opts.chordal_tolerance)?;

    let core_ratio = ctx.opts.sphere_cube_ratio;
    if !(core_ratio.is_finite() && core_ratio > 0.0 && core_ratio < 1.0) {
        return Err(Error::Unsupported("sphere_cube_ratio must lie strictly between 0 and 1".into()));
    }
    let inv_sqrt3 = 1.0 / 3.0_f64.sqrt();
    // Exact inscribed-cube corner projection factor `1 - 1/√3` (Ronchi, Iacono & Paolucci, 1996):
    // projecting an outer box corner radially onto its corner sphere moves it inward by
    // `r * (1 - 1/√3)` along each axis.
    let corner_margin = 1.0 - inv_sqrt3;

    let lengths = [rb.hi[0] - rb.lo[0], rb.hi[1] - rb.lo[1], rb.hi[2] - rb.lo[2]];
    let min_dim = lengths[0].min(lengths[1]).min(lengths[2]);
    // Place the inner O-grid cube so each corner matches the cubed-sphere inner cube of
    // circumradius `core_ratio * r` inside the corner sphere (Ronchi, Iacono & Paolucci, 1996):
    // its face sits at `r * (1 - core_ratio / √3)` from the outer box face, strictly between the
    // Minkowski-projected outer corner `r * (1 - 1/√3)` and the fillet tangent plane `r`.
    // Cap by `0.5 * (1 - core_ratio) * min_dim` so the inner cube retains at least `core_ratio`
    // of the shortest box dimension on high-radius boxes.
    let pillow = (rb.radius * (1.0 - core_ratio * inv_sqrt3)).min(0.5 * (1.0 - core_ratio) * min_dim);
    let inset = [0, 1, 2].map(|d| (1.0 - 2.0 * pillow / lengths[d]).min(1.0 - RELATIVE_EPS));
    let eff_pillow = [0, 1, 2].map(|d| 0.5 * lengths[d] * (1.0 - inset[d]));

    let mut topo = Topology::grid([&[rb.lo[0], rb.hi[0]], &[rb.lo[1], rb.hi[1]], &[rb.lo[2], rb.hi[2]]])?;
    topo.o_grid(0, &[], inset)?;

    // Split the O-grid at the fillet tangent planes along each axis whose inner cube sits strictly
    // between the Minkowski-projected outer corner `r * (1 - 1/√3)` and the tangent plane `r`.
    let mut tangent_plane_pairs: Vec<((P, P), (P, P), f64, f64)> = Vec::new();
    let mut split_all_axes = true;
    for d in 0..3 {
        let ratio = rb.radius / lengths[d];
        let core_gap = rb.radius - eff_pillow[d];
        if eff_pillow[d] > rb.radius * corner_margin + RELATIVE_EPS * rb.radius && core_gap > RELATIVE_EPS * rb.radius {
            let before = topo.vertices.len();
            topo.split(0, d, &[ratio, 1.0 - ratio])?;
            let mid = 0.5 * (rb.lo[d] + rb.hi[d]);
            let t_lo = rb.lo[d] + rb.radius;
            let t_hi = rb.hi[d] - rb.radius;
            for v in topo.vertices.iter_mut().skip(before) {
                v[d] = if v[d] < mid { t_lo } else { t_hi };
            }
            let mut p_lo = [0.0; 3];
            p_lo[d] = t_lo;
            let mut p_hi = [0.0; 3];
            p_hi[d] = t_hi;
            tangent_plane_pairs.push(((rb.to_world(p_lo), rb.axes[d]), (rb.to_world(p_hi), rb.axes[d]), t_hi - t_lo, core_gap));
        } else {
            split_all_axes = false;
        }
    }

    // Assign each outer block face its exact B-rep face target (plane, cylinder, or sphere) when
    // all three axes are split at their tangent planes; when any axis is unsplit, project every
    // outer face onto the exact trimmed Minkowski rounded-box geometry (`RoundedBoxGeometry`) so
    // untrimmed cylinder/plane extensions can never capture outer nodes.
    let outer_faces = outer_block_faces(&topo);
    let mut faces: Vec<(usize, u8, Vec<u32>)> = Vec::with_capacity(outer_faces.len());
    let mut outer_verts = vec![false; topo.vertices.len()];
    for (b, fnum) in outer_faces {
        let block = topo.blocks[b];
        let (d, s) = FACE_SIDES[usize::from(fnum) - 1];
        let (e1, e2) = match d {
            0 => (1, 2),
            1 => (0, 2),
            _ => (0, 1),
        };
        let mut fc = [0.0; 3];
        for [a, bb] in [[0, 0], [1, 0], [1, 1], [0, 1]] {
            let mut bits = [0; 3];
            bits[d] = s;
            bits[e1] = a;
            bits[e2] = bb;
            let vid = block[corner_at(bits)] as usize;
            outer_verts[vid] = true;
            fc = add(fc, scale(topo.vertices[vid], 0.25));
        }
        let target = if split_all_axes { vec![rb.face_for_local_centroid(fc)] } else { vec![0] };
        faces.push((b, fnum, target));
    }

    // Project outer block vertices onto the exact Minkowski rounded box before transforming to
    // world space so every corner/edge/face starts exactly on its B-rep surface.
    for (v, is_outer) in topo.vertices.iter_mut().zip(outer_verts) {
        if is_outer {
            *v = rb.project_local_outer(*v);
        }
        *v = rb.to_world(*v);
    }
    for block in &mut topo.blocks {
        *block = orient_block(&topo.vertices, *block)?;
    }

    let center = rb.to_world([0.5 * (rb.lo[0] + rb.hi[0]), 0.5 * (rb.lo[1] + rb.hi[1]), 0.5 * (rb.lo[2] + rb.hi[2])]);
    let size = crate::size::checked_size(ctx.field, center)?;
    // `project_mesh_with_field` captures any inner face within `PLANE_CAPTURE_FRACTION * size` of
    // a plane in `ProjectOptions::planes`. Only include a split axis's tangent-plane pair when
    // both the inner core faces (`core_gap`) and the opposite tangent plane (`plane_sep`) stay
    // strictly outside that capture band.
    let capture = PLANE_CAPTURE_FRACTION * size;
    let mut planes: Vec<(P, P)> = Vec::with_capacity(tangent_plane_pairs.len() * 2);
    for (p_lo, p_hi, plane_sep, core_gap) in tangent_plane_pairs {
        if capture < core_gap && capture < plane_sep {
            planes.push(p_lo);
            planes.push(p_hi);
        }
    }
    let options = ProjectOptions {
        size,
        max_elements: ctx.opts.max_elements,
        max_arc_angle,
        faces,
        planes,
        min_quality: DEFAULT_MIN_QUALITY,
        ..ProjectOptions::default()
    };
    let trimmed_geom = RoundedBoxGeometry(rb);
    let proj_geom: &dyn Geometry = if split_all_axes { geom } else { &trimmed_geom };
    let projected = project_mesh_with_field(&topo, geom.surface(), proj_geom, &options, ctx.field)?;
    Ok(Raw {
        nodes: projected.nodes,
        hexes: projected.hexes,
        others: Vec::new(),
        description: crate::message![format!("rounded-box O-grid decomposition ({} blocks)", topo.blocks.len())],
        optimize_volume: true,
        edge_mids: std::collections::HashMap::new(),
    })
}

/// All outer `(block_index, hex8_face_1based)` pairs of a conforming topology.
fn outer_block_faces(topo: &Topology) -> Vec<(usize, u8)> {
    let mut uses: BTreeMap<[u32; 4], usize> = BTreeMap::new();
    let face_key = |block: &[u32; 8], d: usize, s: usize| -> [u32; 4] {
        let (e1, e2) = match d {
            0 => (1, 2),
            1 => (0, 2),
            _ => (0, 1),
        };
        let mut k = [[0, 0], [1, 0], [1, 1], [0, 1]].map(|[a, b]| {
            let mut bits = [0; 3];
            bits[d] = s;
            bits[e1] = a;
            bits[e2] = b;
            block[corner_at(bits)]
        });
        k.sort_unstable();
        k
    };
    for block in &topo.blocks {
        for &(d, s) in &FACE_SIDES {
            *uses.entry(face_key(block, d, s)).or_insert(0) += 1;
        }
    }
    let mut out = Vec::new();
    for (b, block) in topo.blocks.iter().enumerate() {
        for (fi, &(d, s)) in FACE_SIDES.iter().enumerate() {
            if uses.get(&face_key(block, d, s)) == Some(&1) {
                out.push((b, fi as u8 + 1));
            }
        }
    }
    out
}

// ---------------------------------------------------------------------------
// Family 2: Filleted L-Bracket with Transverse Through-Holes
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy)]
struct TransverseHole {
    face: u32,
    /// Center coordinate along the leg (`u` for horizontal leg, `v` for vertical leg).
    along: f64,
    /// Center coordinate along the width axis `w`.
    width: f64,
    radius: f64,
}

struct FilletedBracket {
    axes: [P; 3], // [u, v, w] right-handed
    u0: f64,
    u_leg: f64,
    u_end: f64,
    v0: f64,
    v_leg: f64,
    v_end: f64,
    w0: f64,
    w1: f64,
    fillet_radius: f64,
    face_u0: u32,
    face_u_leg: u32,
    face_u_end: u32,
    face_v0: u32,
    face_v_leg: u32,
    face_v_end: u32,
    face_w0: u32,
    face_w1: u32,
    face_fillet: u32,
    holes_h: Vec<TransverseHole>,
    holes_v: Vec<TransverseHole>,
}

impl FilletedBracket {
    fn to_world(&self, local: P) -> P {
        add(add(scale(self.axes[0], local[0]), scale(self.axes[1], local[1])), scale(self.axes[2], local[2]))
    }

    fn to_local(&self, world: P) -> P {
        [dot(world, self.axes[0]), dot(world, self.axes[1]), dot(world, self.axes[2])]
    }
}

fn recognize_filleted_bracket(ctx: &Ctx<'_>, geom: &BrepGeometry<'_>) -> Result<Option<FilletedBracket>> {
    let mut planes = Vec::new();
    let mut cylinders = Vec::new();

    for f in 0..ctx.brep.faces.len() {
        if let Some((pt, n)) = geom.plane(f) {
            planes.push((f, pt, n));
        } else if let Some(Surface::Cylinder { origin, axis, radius }) = geom.face(f as u32).and_then(|face| face.snap) {
            if !(radius > 0.0 && radius.is_finite()) {
                return Ok(None);
            }
            if cylinder_is_convex(ctx, f, origin, axis) != Some(false) {
                return Ok(None);
            }
            cylinders.push((f, origin, axis, radius));
        } else {
            return Ok(None);
        }
    }

    if planes.len() != 8 || cylinders.is_empty() {
        return Ok(None);
    }

    let groups = group_planes_by_axis(&planes);
    if groups.len() != 3 {
        return Ok(None);
    }

    // Must have one width group of 2 planes and two leg groups of 3 planes each.
    let w_idx = match groups.iter().position(|(_, list)| list.len() == 2) {
        Some(i) => i,
        None => return Ok(None),
    };
    let leg_indices: Vec<usize> = (0..3).filter(|&i| i != w_idx).collect();
    if leg_indices.len() != 2 || groups[leg_indices[0]].1.len() != 3 || groups[leg_indices[1]].1.len() != 3 {
        return Ok(None);
    }

    // Orient each leg axis so its single outer back face has normal `-axis` and its two inner/tip
    // faces have normal `+axis`.
    let orient_leg = |ax: P, list: &[(usize, P, P)]| -> Option<(P, (u32, f64), (u32, f64), (u32, f64))> {
        let mut neg = Vec::new();
        let mut pos = Vec::new();
        for &(f, pt, n) in list {
            let dp = dot(n, ax);
            if dp < -(1.0 - AXIS_TOL) {
                neg.push((f, pt, n));
            } else if dp > 1.0 - AXIS_TOL {
                pos.push((f, pt, n));
            } else {
                return None;
            }
        }
        let (dir, back, fronts) = if neg.len() == 1 && pos.len() == 2 {
            (ax, neg[0], pos)
        } else if pos.len() == 1 && neg.len() == 2 {
            (negate_dir(ax), pos[0], neg)
        } else {
            return None;
        };
        let off0 = plane_axis_offset([0.0; 3], dir, back.1, back.2)?;
        let off_a = plane_axis_offset([0.0; 3], dir, fronts[0].1, fronts[0].2)?;
        let off_b = plane_axis_offset([0.0; 3], dir, fronts[1].1, fronts[1].2)?;
        let mut sorted = [(fronts[0].0 as u32, off_a), (fronts[1].0 as u32, off_b)];
        sorted.sort_by(|x, y| x.1.total_cmp(&y.1));
        if !(sorted[0].1 > off0 && sorted[1].1 > sorted[0].1) {
            return None;
        }
        Some((dir, (back.0 as u32, off0), sorted[0], sorted[1]))
    };

    let Some((u_raw, (face_u0, u0_raw), (face_u_leg, u_leg_raw), (face_u_end, u_end_raw))) =
        orient_leg(groups[leg_indices[0]].0, &groups[leg_indices[0]].1)
    else {
        return Ok(None);
    };
    let Some((v_raw, (face_v0, v0_raw), (face_v_leg, v_leg_raw), (face_v_end, v_end_raw))) =
        orient_leg(groups[leg_indices[1]].0, &groups[leg_indices[1]].1)
    else {
        return Ok(None);
    };

    let Ok(axes) = orthonormal_frame(u_raw, v_raw, groups[w_idx].0) else {
        return Ok(None);
    };

    // Recompute exact offsets along the orthonormalized frame axes.
    let exact_off = |face_id: u32, axis: P| -> Option<f64> {
        let (pt, n) = geom.plane(face_id as usize)?;
        plane_axis_offset([0.0; 3], axis, pt, n)
    };
    let (Some(u0), Some(u_leg), Some(u_end)) = (exact_off(face_u0, axes[0]), exact_off(face_u_leg, axes[0]), exact_off(face_u_end, axes[0])) else {
        return Ok(None);
    };
    let (Some(v0), Some(v_leg), Some(v_end)) = (exact_off(face_v0, axes[1]), exact_off(face_v_leg, axes[1]), exact_off(face_v_end, axes[1])) else {
        return Ok(None);
    };
    let _ = (u0_raw, u_leg_raw, u_end_raw, v0_raw, v_leg_raw, v_end_raw);
    if !(u_leg > u0 && u_end > u_leg && v_leg > v0 && v_end > v_leg) {
        return Ok(None);
    }

    // Width end-cap faces along `axes[2]`.
    let mut w_neg = None;
    let mut w_pos = None;
    for &(f, pt, n) in &groups[w_idx].1 {
        let dp = dot(n, axes[2]);
        let Some(off) = plane_axis_offset([0.0; 3], axes[2], pt, n) else {
            return Ok(None);
        };
        if dp < -(1.0 - AXIS_TOL) && w_neg.is_none() {
            w_neg = Some((f as u32, off));
        } else if dp > 1.0 - AXIS_TOL && w_pos.is_none() {
            w_pos = Some((f as u32, off));
        } else {
            return Ok(None);
        }
    }
    let (Some((face_w0, w0)), Some((face_w1, w1))) = (w_neg, w_pos) else {
        return Ok(None);
    };
    if !(w1 > w0) {
        return Ok(None);
    }

    // Classify the concave cylinders: 1 inside fillet along `w`, plus transverse holes along `v`/`u`.
    let mut fillet: Option<(u32, f64)> = None;
    let mut holes_h = Vec::new();
    let mut holes_v = Vec::new();

    for &(f, origin, axis, radius) in &cylinders {
        let lc = [dot(origin, axes[0]), dot(origin, axes[1]), dot(origin, axes[2])];
        if dot(axis, axes[2]).abs() >= 1.0 - AXIS_TOL {
            if fillet.is_some() {
                return Ok(None);
            }
            let tol = (GEOM_REL_TOL * radius).max(AXIS_TOL * ctx.brep.diagonal);
            if (lc[0] - (u_leg + radius)).abs() > tol || (lc[1] - (v_leg + radius)).abs() > tol {
                return Ok(None);
            }
            if !(u_leg + radius < u_end - tol && v_leg + radius < v_end - tol) {
                return Ok(None);
            }
            fillet = Some((f as u32, radius));
        } else if dot(axis, axes[1]).abs() >= 1.0 - AXIS_TOL {
            holes_h.push(TransverseHole { face: f as u32, along: lc[0], width: lc[2], radius });
        } else if dot(axis, axes[0]).abs() >= 1.0 - AXIS_TOL {
            holes_v.push(TransverseHole { face: f as u32, along: lc[1], width: lc[2], radius });
        } else {
            return Ok(None);
        }
    }

    let Some((face_fillet, fillet_radius)) = fillet else {
        return Ok(None);
    };

    // Genus must match total transverse through-holes.
    let expected_genus = (holes_h.len() + holes_v.len()) as u32;
    if !ctx.brep.surface.shells().first().is_some_and(|s| s.genus == expected_genus) {
        return Ok(None);
    }

    let u_corner = u_leg + fillet_radius;
    let v_corner = v_leg + fillet_radius;
    // Axis-orthonormalization drift over the bounding diagonal is bounded by `AXIS_TOL * diagonal`.
    let clear_eps = AXIS_TOL * ctx.brep.diagonal;

    // Bound hole count before O(n^2) pairwise clearance checks: each hole needs a 4-block O-grid ring.
    let total_holes = holes_h.len().checked_add(holes_v.len());
    let min_hole_blocks = total_holes.and_then(|n| n.checked_mul(4));
    let block_cap = ctx.opts.max_elements.min(crate::project::topology::MAX_BLOCKS);
    if min_hole_blocks.is_none_or(|b| b > block_cap) {
        return Err(Error::Limit(format!(
            "filleted-bracket has {} transverse holes requiring more than {block_cap} blocks",
            holes_h.len() + holes_v.len()
        )));
    }

    // Validate all holes stay strictly inside their respective flat leg spans and do not overlap.
    let validate_holes = |holes: &[TransverseHole], along_lo: f64, along_hi: f64| -> bool {
        for (i, h) in holes.iter().enumerate() {
            if !(h.along - h.radius > along_lo + clear_eps
                && h.along + h.radius < along_hi - clear_eps
                && h.width - h.radius > w0 + clear_eps
                && h.width + h.radius < w1 - clear_eps)
            {
                return false;
            }
            for other in holes.iter().skip(i + 1) {
                let d = libm::hypot(h.along - other.along, h.width - other.width);
                if !(d > h.radius + other.radius + clear_eps) {
                    return false;
                }
            }
        }
        true
    };
    if !validate_holes(&holes_h, u_corner, u_end) || !validate_holes(&holes_v, v_corner, v_end) {
        return Ok(None);
    }

    // Sort holes deterministically by `(along, width, face)`.
    holes_h.sort_by(|a, b| a.along.total_cmp(&b.along).then(a.width.total_cmp(&b.width)).then(a.face.cmp(&b.face)));
    holes_v.sort_by(|a, b| a.along.total_cmp(&b.along).then(a.width.total_cmp(&b.width)).then(a.face.cmp(&b.face)));

    let fb = FilletedBracket {
        axes,
        u0,
        u_leg,
        u_end,
        v0,
        v_leg,
        v_end,
        w0,
        w1,
        fillet_radius,
        face_u0,
        face_u_leg,
        face_u_end,
        face_v0,
        face_v_leg,
        face_v_end,
        face_w0,
        face_w1,
        face_fillet,
        holes_h,
        holes_v,
    };

    // Verify all surface vertices stay within the L-bracket's outer bounds and outside the empty
    // concave quadrant.
    let bound_tol = (2.0 * ctx.opts.chordal_tolerance.max(0.0)).max(GEOM_REL_TOL * fillet_radius).max(clear_eps);
    for &p in ctx.brep.surface.points() {
        let lp = fb.to_local(p);
        if lp[0] < u0 - bound_tol
            || lp[0] > u_end + bound_tol
            || lp[1] < v0 - bound_tol
            || lp[1] > v_end + bound_tol
            || lp[2] < w0 - bound_tol
            || lp[2] > w1 + bound_tol
        {
            return Ok(None);
        }
        if lp[0] > u_corner + bound_tol && lp[1] > v_corner + bound_tol {
            return Ok(None);
        }
    }

    Ok(Some(fb))
}

/// Build 1D slab breakpoints `[lo, ..., hi]` partitioning `[lo, hi]` so each interval `(center, r)`
/// sits cleanly inside a single slab `(planes[k], planes[k+1])` with an O-grid box margin around
/// it, merging cuts closer than `max(SLAB_MERGE_REL * (hi - lo), 2 * pool_tol)` so distinct slabs
/// never collapse onto the same [`VertexPool`] grid coordinate. Returns `(planes, slab_index_per_item)`.
fn build_hole_slabs(lo: f64, hi: f64, items: &[(f64, f64)], pool_tol: f64) -> Result<(Vec<f64>, Vec<usize>)> {
    if items.is_empty() {
        return Ok((vec![lo, hi], Vec::new()));
    }
    // Sort items by lower endpoint (`center - radius`) so overlapping intervals always merge into
    // their full union `[min_edge, max_edge]`.
    let mut order: Vec<usize> = (0..items.len()).collect();
    order.sort_by(|&a, &b| (items[a].0 - items[a].1).total_cmp(&(items[b].0 - items[b].1)).then(a.cmp(&b)));

    struct Band {
        min_edge: f64,
        max_edge: f64,
        max_r: f64,
        members: Vec<usize>,
    }

    let mut bands: Vec<Band> = Vec::new();
    for idx in order {
        let (c, r) = items[idx];
        let e_lo = c - r;
        let e_hi = c + r;
        if let Some(last) = bands.last_mut()
            && e_lo <= last.max_edge
        {
            last.max_edge = last.max_edge.max(e_hi);
            last.max_r = last.max_r.max(r);
            last.members.push(idx);
        } else {
            bands.push(Band { min_edge: e_lo, max_edge: e_hi, max_r: r, members: vec![idx] });
        }
    }

    // Target O-grid box margin around each hole band: equal to the hole radius `r` so the
    // surrounding square O-grid cell has half-width `2r` (1:1 radial ring thickness to hole
    // radius, Thompson, Soni & Weatherill, 1999, ch. 13), clamped by available space.
    let mut box_bounds: Vec<(f64, f64)> = Vec::with_capacity(bands.len());
    for (i, b) in bands.iter().enumerate() {
        let ideal_margin = b.max_r;
        let left_limit = if i == 0 { lo } else { 0.5 * (bands[i - 1].max_edge + b.min_edge) };
        let right_limit = if i + 1 == bands.len() { hi } else { 0.5 * (b.max_edge + bands[i + 1].min_edge) };
        let left_space = b.min_edge - left_limit;
        let right_space = right_limit - b.max_edge;
        if !(left_space > 0.0 && right_space > 0.0) {
            return Err(Error::Unsupported("holes are too close to separate into conforming slabs".into()));
        }
        // Leave a clean outer slab when there is room, otherwise place the split at the midpoint
        // between the hole edge and the limit.
        let b_lo = if i == 0 { (b.min_edge - ideal_margin).max(0.5 * (lo + b.min_edge)) } else { (b.min_edge - ideal_margin).max(left_limit) };
        let b_hi = if i + 1 == bands.len() {
            (b.max_edge + ideal_margin).min(0.5 * (hi + b.max_edge))
        } else {
            (b.max_edge + ideal_margin).min(right_limit)
        };
        box_bounds.push((b_lo, b_hi));
    }

    let mut planes = vec![lo];
    let mut band_slab = vec![0usize; bands.len()];
    let merge_eps = (SLAB_MERGE_REL * (hi - lo)).max(2.0 * pool_tol);
    for (i, &(b_lo, b_hi)) in box_bounds.iter().enumerate() {
        if b_lo > planes.last().copied().unwrap_or(lo) + merge_eps && b_lo < hi - merge_eps {
            planes.push(b_lo);
        }
        band_slab[i] = planes.len() - 1;
        if b_hi > planes.last().copied().unwrap_or(lo) + merge_eps && b_hi < hi - merge_eps {
            planes.push(b_hi);
        }
    }
    planes.push(hi);

    let mut item_slab = vec![0usize; items.len()];
    for (bi, band) in bands.iter().enumerate() {
        let slab = band_slab[bi];
        for &m in &band.members {
            item_slab[m] = slab;
        }
    }
    Ok((planes, item_slab))
}

/// Deterministic vertex pool with origin-shifted coordinate quantization for shared corners in
/// local space (immune to `i64` overflow even when translated far from the world origin).
struct VertexPool {
    vertices: Vec<P>,
    index: BTreeMap<[i64; 3], u32>,
    inv_tol: f64,
    local_origin: P,
    axes: [P; 3],
}

impl VertexPool {
    fn new(axes: [P; 3], local_origin: P, tol: f64) -> Self {
        VertexPool { vertices: Vec::new(), index: BTreeMap::new(), inv_tol: 1.0 / tol.max(VERTEX_POOL_MIN_TOL), local_origin, axes }
    }

    fn add_local(&mut self, local: P) -> u32 {
        let key = [
            ((local[0] - self.local_origin[0]) * self.inv_tol).round() as i64,
            ((local[1] - self.local_origin[1]) * self.inv_tol).round() as i64,
            ((local[2] - self.local_origin[2]) * self.inv_tol).round() as i64,
        ];
        if let Some(&id) = self.index.get(&key) {
            return id;
        }
        let world = add(add(scale(self.axes[0], local[0]), scale(self.axes[1], local[1])), scale(self.axes[2], local[2]));
        let id = self.vertices.len() as u32;
        self.vertices.push(world);
        self.index.insert(key, id);
        id
    }
}

fn mesh_filleted_bracket(ctx: &Ctx<'_>, geom: &BrepGeometry<'_>, fb: &FilletedBracket) -> Result<Raw> {
    // Larger radius has smaller chordal angle `2 acos(1 - delta / R)`, so take the maximum radius
    // across the fillet and all holes to guarantee every curved surface meets `chordal_tolerance`.
    let mut max_radius = fb.fillet_radius;
    for h in fb.holes_h.iter().chain(&fb.holes_v) {
        max_radius = max_radius.max(h.radius);
    }
    let max_arc_angle = checked_max_arc_angle(max_radius, ctx.opts.chordal_tolerance)?;

    // Build conforming width slabs across both legs, and leg slabs along `u` and `v`, using the
    // exact same effective floored `pool_tol` as `VertexPool` so consecutive cuts never round to
    // the same vertex key.
    let pool_tol = (RELATIVE_EPS * ctx.brep.diagonal).max(VERTEX_POOL_MIN_TOL);
    let w_items: Vec<(f64, f64)> = fb.holes_h.iter().chain(&fb.holes_v).map(|h| (h.width, h.radius)).collect();
    let (w_planes, w_slabs_all) = build_hole_slabs(fb.w0, fb.w1, &w_items, pool_tol)?;
    let (w_slabs_h, w_slabs_v) = w_slabs_all.split_at(fb.holes_h.len());

    let u_corner = fb.u_leg + fb.fillet_radius;
    let v_corner = fb.v_leg + fb.fillet_radius;
    let u_items: Vec<(f64, f64)> = fb.holes_h.iter().map(|h| (h.along, h.radius)).collect();
    let (u_planes, u_slabs_h) = build_hole_slabs(u_corner, fb.u_end, &u_items, pool_tol)?;
    let v_items: Vec<(f64, f64)> = fb.holes_v.iter().map(|h| (h.along, h.radius)).collect();
    let (v_planes, v_slabs_v) = build_hole_slabs(v_corner, fb.v_end, &v_items, pool_tol)?;

    // Map `(leg_slab, w_slab) -> hole` and reject collisions where two holes share one slab cell.
    let mut cell_hole_h: BTreeMap<(usize, usize), TransverseHole> = BTreeMap::new();
    for (i, &h) in fb.holes_h.iter().enumerate() {
        let key = (u_slabs_h[i], w_slabs_h[i]);
        if let Some(prev) = cell_hole_h.insert(key, h) {
            return Err(Error::Unsupported(format!(
                "two horizontal-leg holes at (along={:.6}, width={:.6}) and (along={:.6}, width={:.6}) share the same slab cell",
                prev.along, prev.width, h.along, h.width
            )));
        }
    }
    let mut cell_hole_v: BTreeMap<(usize, usize), TransverseHole> = BTreeMap::new();
    for (i, &h) in fb.holes_v.iter().enumerate() {
        let key = (v_slabs_v[i], w_slabs_v[i]);
        if let Some(prev) = cell_hole_v.insert(key, h) {
            return Err(Error::Unsupported(format!(
                "two vertical-leg holes at (along={:.6}, width={:.6}) and (along={:.6}, width={:.6}) share the same slab cell",
                prev.along, prev.width, h.along, h.width
            )));
        }
    }

    let nw = w_planes.len() - 1;
    let nu = u_planes.len() - 1;
    let nv = v_planes.len() - 1;

    // Guard block count before allocation: each width slab has 2 corner blocks + `nu` horizontal
    // cells + `nv` vertical cells, plus 3 extra blocks per holed cell (4-block ring vs 1 block).
    let hole_count = cell_hole_h.len() + cell_hole_v.len();
    let per_slab = 2usize.checked_add(nu).and_then(|s| s.checked_add(nv));
    let total_blocks = per_slab.and_then(|s| s.checked_mul(nw)).and_then(|b| hole_count.checked_mul(3).and_then(|extra| b.checked_add(extra)));
    let block_cap = ctx.opts.max_elements.min(crate::project::topology::MAX_BLOCKS);
    if total_blocks.is_none_or(|b| b > block_cap) {
        return Err(Error::Limit(format!("filleted-bracket topology requires more than {block_cap} blocks")));
    }

    let mut pool = VertexPool::new(fb.axes, [fb.u0, fb.v0, fb.w0], pool_tol);
    let mut blocks: Vec<[u32; 8]> = Vec::new();
    let mut face_targets: Vec<(usize, u8, Vec<u32>)> = Vec::new();

    let mut inner_l = vec![fb.face_v_leg, fb.face_fillet, fb.face_u_leg];
    inner_l.sort_unstable();
    inner_l.dedup();

    // Helper to push a block oriented via exact orient3d and tag its outer faces by vertex set.
    let mut push_block = |pool: &VertexPool, raw: [u32; 8], tagged_quads: &[([u32; 4], &[u32])]| -> Result<()> {
        let blk = orient_block(&pool.vertices, raw)?;
        let bi = blocks.len();
        blocks.push(blk);
        for &(quad, target) in tagged_quads {
            let fnum = block_face_for_quad(&blk, quad).ok_or_else(|| Error::Failed("tagged quad is not a face of its block".into()))?;
            face_targets.push((bi, fnum, target.to_vec()));
        }
        Ok(())
    };

    // Fillet midpoint in (u, v).
    let s45 = std::f64::consts::FRAC_1_SQRT_2;
    let m_u = fb.u_leg + fb.fillet_radius * (1.0 - s45);
    let m_v = fb.v_leg + fb.fillet_radius * (1.0 - s45);

    for kw in 0..nw {
        let (wa, wb) = (w_planes[kw], w_planes[kw + 1]);
        let on_w0 = kw == 0;
        let on_w1 = kw + 1 == nw;

        // 1. Corner blocks (2 blocks split along the diagonal A -> M).
        {
            let a0 = pool.add_local([fb.u0, fb.v0, wa]);
            let b0 = pool.add_local([u_corner, fb.v0, wa]);
            let c0 = pool.add_local([u_corner, fb.v_leg, wa]);
            let m0 = pool.add_local([m_u, m_v, wa]);
            let d0 = pool.add_local([fb.u_leg, v_corner, wa]);
            let e0 = pool.add_local([fb.u0, v_corner, wa]);

            let a1 = pool.add_local([fb.u0, fb.v0, wb]);
            let b1 = pool.add_local([u_corner, fb.v0, wb]);
            let c1 = pool.add_local([u_corner, fb.v_leg, wb]);
            let m1 = pool.add_local([m_u, m_v, wb]);
            let d1 = pool.add_local([fb.u_leg, v_corner, wb]);
            let e1 = pool.add_local([fb.u0, v_corner, wb]);

            // Corner Block 0 (horizontal side): quad (A, B, C, M).
            let mut tags0: Vec<([u32; 4], &[u32])> =
                vec![([a0, b0, b1, a1], std::slice::from_ref(&fb.face_v0)), ([c0, m0, m1, c1], inner_l.as_slice())];
            if on_w0 {
                tags0.push(([a0, b0, c0, m0], std::slice::from_ref(&fb.face_w0)));
            }
            if on_w1 {
                tags0.push(([a1, b1, c1, m1], std::slice::from_ref(&fb.face_w1)));
            }
            push_block(&pool, [a0, b0, c0, m0, a1, b1, c1, m1], &tags0)?;

            // Corner Block 1 (vertical side): quad (A, M, D, E).
            let mut tags1: Vec<([u32; 4], &[u32])> =
                vec![([e0, a0, a1, e1], std::slice::from_ref(&fb.face_u0)), ([m0, d0, d1, m1], inner_l.as_slice())];
            if on_w0 {
                tags1.push(([a0, m0, d0, e0], std::slice::from_ref(&fb.face_w0)));
            }
            if on_w1 {
                tags1.push(([a1, m1, d1, e1], std::slice::from_ref(&fb.face_w1)));
            }
            push_block(&pool, [a0, m0, d0, e0, a1, m1, d1, e1], &tags1)?;
        }

        // 2. Horizontal leg cells `(ku, kw)`.
        for ku in 0..nu {
            let (ua, ub) = (u_planes[ku], u_planes[ku + 1]);
            let on_u_end = ku + 1 == nu;
            if let Some(&hole) = cell_hole_h.get(&(ku, kw)) {
                let r = hole.radius * s45;
                let outer_uw = [[ua, wa], [ub, wa], [ub, wb], [ua, wb]];
                let inner_uw = [
                    [hole.along - r, hole.width - r],
                    [hole.along + r, hole.width - r],
                    [hole.along + r, hole.width + r],
                    [hole.along - r, hole.width + r],
                ];
                let o_bot = outer_uw.map(|[u, w]| pool.add_local([u, fb.v0, w]));
                let o_top = outer_uw.map(|[u, w]| pool.add_local([u, fb.v_leg, w]));
                let i_bot = inner_uw.map(|[u, w]| pool.add_local([u, fb.v0, w]));
                let i_top = inner_uw.map(|[u, w]| pool.add_local([u, fb.v_leg, w]));

                for m in 0..4 {
                    let n = (m + 1) % 4;
                    let raw = [o_bot[m], o_bot[n], i_bot[n], i_bot[m], o_top[m], o_top[n], i_top[n], i_top[m]];
                    let mut tags: Vec<([u32; 4], &[u32])> = vec![
                        ([o_bot[m], o_bot[n], i_bot[n], i_bot[m]], std::slice::from_ref(&fb.face_v0)),
                        ([o_top[m], o_top[n], i_top[n], i_top[m]], inner_l.as_slice()),
                        ([i_bot[m], i_bot[n], i_top[n], i_top[m]], std::slice::from_ref(&hole.face)),
                    ];
                    let outer_quad = [o_bot[m], o_bot[n], o_top[n], o_top[m]];
                    match m {
                        0 if on_w0 => tags.push((outer_quad, std::slice::from_ref(&fb.face_w0))),
                        1 if on_u_end => tags.push((outer_quad, std::slice::from_ref(&fb.face_u_end))),
                        2 if on_w1 => tags.push((outer_quad, std::slice::from_ref(&fb.face_w1))),
                        _ => {}
                    }
                    push_block(&pool, raw, &tags)?;
                }
            } else {
                let p000 = pool.add_local([ua, fb.v0, wa]);
                let p100 = pool.add_local([ub, fb.v0, wa]);
                let p110 = pool.add_local([ub, fb.v_leg, wa]);
                let p010 = pool.add_local([ua, fb.v_leg, wa]);
                let p001 = pool.add_local([ua, fb.v0, wb]);
                let p101 = pool.add_local([ub, fb.v0, wb]);
                let p111 = pool.add_local([ub, fb.v_leg, wb]);
                let p011 = pool.add_local([ua, fb.v_leg, wb]);

                let mut tags: Vec<([u32; 4], &[u32])> =
                    vec![([p000, p100, p101, p001], std::slice::from_ref(&fb.face_v0)), ([p010, p110, p111, p011], inner_l.as_slice())];
                if on_w0 {
                    tags.push(([p000, p100, p110, p010], std::slice::from_ref(&fb.face_w0)));
                }
                if on_w1 {
                    tags.push(([p001, p101, p111, p011], std::slice::from_ref(&fb.face_w1)));
                }
                if on_u_end {
                    tags.push(([p100, p110, p111, p101], std::slice::from_ref(&fb.face_u_end)));
                }
                push_block(&pool, [p000, p100, p110, p010, p001, p101, p111, p011], &tags)?;
            }
        }

        // 3. Vertical leg cells `(kv, kw)`.
        for kv in 0..nv {
            let (va, vb) = (v_planes[kv], v_planes[kv + 1]);
            let on_v_end = kv + 1 == nv;
            if let Some(&hole) = cell_hole_v.get(&(kv, kw)) {
                let r = hole.radius * s45;
                let outer_vw = [[va, wa], [vb, wa], [vb, wb], [va, wb]];
                let inner_vw = [
                    [hole.along - r, hole.width - r],
                    [hole.along + r, hole.width - r],
                    [hole.along + r, hole.width + r],
                    [hole.along - r, hole.width + r],
                ];
                let o_back = outer_vw.map(|[v, w]| pool.add_local([fb.u0, v, w]));
                let o_front = outer_vw.map(|[v, w]| pool.add_local([fb.u_leg, v, w]));
                let i_back = inner_vw.map(|[v, w]| pool.add_local([fb.u0, v, w]));
                let i_front = inner_vw.map(|[v, w]| pool.add_local([fb.u_leg, v, w]));

                for m in 0..4 {
                    let n = (m + 1) % 4;
                    let raw = [o_back[m], o_back[n], i_back[n], i_back[m], o_front[m], o_front[n], i_front[n], i_front[m]];
                    let mut tags: Vec<([u32; 4], &[u32])> = vec![
                        ([o_back[m], o_back[n], i_back[n], i_back[m]], std::slice::from_ref(&fb.face_u0)),
                        ([o_front[m], o_front[n], i_front[n], i_front[m]], inner_l.as_slice()),
                        ([i_back[m], i_back[n], i_front[n], i_front[m]], std::slice::from_ref(&hole.face)),
                    ];
                    let outer_quad = [o_back[m], o_back[n], o_front[n], o_front[m]];
                    match m {
                        0 if on_w0 => tags.push((outer_quad, std::slice::from_ref(&fb.face_w0))),
                        1 if on_v_end => tags.push((outer_quad, std::slice::from_ref(&fb.face_v_end))),
                        2 if on_w1 => tags.push((outer_quad, std::slice::from_ref(&fb.face_w1))),
                        _ => {}
                    }
                    push_block(&pool, raw, &tags)?;
                }
            } else {
                let p000 = pool.add_local([fb.u0, va, wa]);
                let p100 = pool.add_local([fb.u_leg, va, wa]);
                let p110 = pool.add_local([fb.u_leg, vb, wa]);
                let p010 = pool.add_local([fb.u0, vb, wa]);
                let p001 = pool.add_local([fb.u0, va, wb]);
                let p101 = pool.add_local([fb.u_leg, va, wb]);
                let p111 = pool.add_local([fb.u_leg, vb, wb]);
                let p011 = pool.add_local([fb.u0, vb, wb]);

                let mut tags: Vec<([u32; 4], &[u32])> =
                    vec![([p000, p010, p011, p001], std::slice::from_ref(&fb.face_u0)), ([p100, p110, p111, p101], inner_l.as_slice())];
                if on_w0 {
                    tags.push(([p000, p100, p110, p010], std::slice::from_ref(&fb.face_w0)));
                }
                if on_w1 {
                    tags.push(([p001, p101, p111, p011], std::slice::from_ref(&fb.face_w1)));
                }
                if on_v_end {
                    tags.push(([p010, p110, p111, p011], std::slice::from_ref(&fb.face_v_end)));
                }
                push_block(&pool, [p000, p100, p110, p010, p001, p101, p111, p011], &tags)?;
            }
        }
    }

    let topo = Topology { vertices: pool.vertices, blocks };
    let probe = fb.to_world([0.5 * (fb.u0 + fb.u_leg), 0.5 * (fb.v0 + fb.v_leg), 0.5 * (fb.w0 + fb.w1)]);
    let size = crate::size::checked_size(ctx.field, probe)?;
    let options = ProjectOptions {
        size,
        max_elements: ctx.opts.max_elements,
        max_arc_angle,
        faces: face_targets,
        min_quality: DEFAULT_MIN_QUALITY,
        ..ProjectOptions::default()
    };
    let projected = project_mesh_with_field(&topo, geom.surface(), geom, &options, ctx.field)?;
    Ok(Raw {
        nodes: projected.nodes,
        hexes: projected.hexes,
        others: Vec::new(),
        description: crate::message![format!("filleted-bracket decomposition ({} blocks)", topo.blocks.len())],
        optimize_volume: true,
        edge_mids: std::collections::HashMap::new(),
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use std::collections::BTreeSet;

    use fieldcraft_model::{ElementKind, SeedConstraint};

    use super::*;
    use crate::hex::brep::Brep;
    use crate::hex::geom::TriangleTree;
    use crate::hex::{HexMethod, HexOptions, hex_mesh};
    use crate::seeds::EdgeSeed;
    use crate::size::UniformSize;
    use crate::surface::{BoundarySurface, SurfaceOptions};
    use crate::vec3::cross;

    fn decompose_opts() -> HexOptions {
        HexOptions { method: HexMethod::Decompose, ..HexOptions::default() }
    }

    /// Orthonormal rotated frame for frame-independence tests.
    fn rotated_frame() -> [P; 3] {
        let u = unit([2.0, 1.0, -2.0]).unwrap();
        let v = unit(sub([0.0, 2.0, 1.0], scale(u, dot([0.0, 2.0, 1.0], u)))).unwrap();
        let w = cross(u, v);
        [u, v, w]
    }

    fn xform(frame: [P; 3], origin: P, local: P) -> P {
        add(origin, add(add(scale(frame[0], local[0]), scale(frame[1], local[1])), scale(frame[2], local[2])))
    }

    fn xform_dir(frame: [P; 3], local: P) -> P {
        add(add(scale(frame[0], local[0]), scale(frame[1], local[1])), scale(frame[2], local[2]))
    }

    /// Build a watertight 26-face rounded box `[0, lx] x [0, ly] x [0, lz]` with fillet radius `r`
    /// in an arbitrary orthonormal frame and origin.
    ///
    /// Returns `(BoundarySurface, surfaces, original_tags)` where `tag_override` optionally remaps
    /// dense face indices `0..26` to sparse B-rep tags (e.g., containing `u32::MAX`).
    fn build_rounded_box(
        frame: [P; 3],
        origin: P,
        dims: [f64; 3],
        r: f64,
        n_arc: usize,
        drop_plane_snaps: bool,
        tag_override: Option<&[u32]>,
    ) -> (BoundarySurface, Vec<Option<Surface>>, Vec<u32>) {
        // 1D grid coordinates along each axis: [0..r] in n_arc steps, [r..L-r] in 1 step, [L-r..L] in n_arc steps.
        let axis_coords = |len: f64| -> Vec<f64> {
            let mut c = Vec::with_capacity(2 * n_arc + 2);
            for i in 0..=n_arc {
                c.push(r * i as f64 / n_arc as f64);
            }
            for i in 0..=n_arc {
                c.push((len - r) + r * i as f64 / n_arc as f64);
            }
            c
        };
        let xs = axis_coords(dims[0]);
        let ys = axis_coords(dims[1]);
        let zs = axis_coords(dims[2]);
        let (nx, ny, nz) = (xs.len(), ys.len(), zs.len());

        // Map a cube-grid point to the Minkowski rounded box.
        let project_pt = |p: P| -> P {
            let c = [p[0].clamp(r, dims[0] - r), p[1].clamp(r, dims[1] - r), p[2].clamp(r, dims[2] - r)];
            let v = sub(p, c);
            let n = norm(v);
            if n > 0.0 { add(c, scale(v, r / n)) } else { p }
        };

        // Classify a zone `(zx, zy, zz)` in `{0, 1, 2}^3` (excluding `(1, 1, 1)`) into dense face 0..26.
        // 0..6: 6 planes, 6..18: 12 cylinders, 18..26: 8 spheres.
        let zone_to_face = |z: [usize; 3]| -> usize {
            let count_mid = z.iter().filter(|&&k| k == 1).count();
            match count_mid {
                2 => {
                    if z[0] == 0 {
                        0
                    } else if z[0] == 2 {
                        1
                    } else if z[1] == 0 {
                        2
                    } else if z[1] == 2 {
                        3
                    } else if z[2] == 0 {
                        4
                    } else {
                        5
                    }
                }
                1 => {
                    let d = z.iter().position(|&k| k == 1).unwrap();
                    let (e1, e2) = match d {
                        0 => (1, 2),
                        1 => (0, 2),
                        _ => (0, 1),
                    };
                    let s1 = usize::from(z[e1] == 2);
                    let s2 = usize::from(z[e2] == 2);
                    6 + d * 4 + s2 * 2 + s1
                }
                _ => {
                    let s0 = usize::from(z[0] == 2);
                    let s1 = usize::from(z[1] == 2);
                    let s2 = usize::from(z[2] == 2);
                    18 + (s2 << 2) + (s1 << 1) + s0
                }
            }
        };

        let seg_zone = |i: usize| -> usize {
            if i < n_arc {
                0
            } else if i == n_arc {
                1
            } else {
                2
            }
        };

        let mut pts = Vec::new();
        let mut tris = Vec::new();
        let mut tri_face = Vec::new();

        let tag_of = |f: usize| -> u32 { tag_override.and_then(|m| m.get(f).copied()).unwrap_or(f as u32) };

        let mut push_quad = |q: [P; 4], face: usize, outward: P| {
            let base = pts.len() as u32;
            for p in q {
                pts.push(xform(frame, origin, project_pt(p)));
            }
            let n = cross(sub(pts[base as usize + 1], pts[base as usize]), sub(pts[base as usize + 2], pts[base as usize]));
            let out_w = xform_dir(frame, outward);
            let tag = tag_of(face);
            if dot(n, out_w) >= 0.0 {
                tris.push([base, base + 1, base + 2]);
                tris.push([base, base + 2, base + 3]);
            } else {
                tris.push([base, base + 2, base + 1]);
                tris.push([base, base + 3, base + 2]);
            }
            tri_face.extend([tag, tag]);
        };

        // -X and +X faces
        for (ix, x, zx, out) in [(0, xs[0], 0, [-1.0, 0.0, 0.0]), (nx - 1, xs[nx - 1], 2, [1.0, 0.0, 0.0])] {
            let _ = ix;
            for j in 0..ny - 1 {
                for k in 0..nz - 1 {
                    let f = zone_to_face([zx, seg_zone(j), seg_zone(k)]);
                    push_quad([[x, ys[j], zs[k]], [x, ys[j + 1], zs[k]], [x, ys[j + 1], zs[k + 1]], [x, ys[j], zs[k + 1]]], f, out);
                }
            }
        }
        // -Y and +Y faces
        for (y, zy, out) in [(ys[0], 0, [0.0, -1.0, 0.0]), (ys[ny - 1], 2, [0.0, 1.0, 0.0])] {
            for i in 0..nx - 1 {
                for k in 0..nz - 1 {
                    let f = zone_to_face([seg_zone(i), zy, seg_zone(k)]);
                    push_quad([[xs[i], y, zs[k]], [xs[i + 1], y, zs[k]], [xs[i + 1], y, zs[k + 1]], [xs[i], y, zs[k + 1]]], f, out);
                }
            }
        }
        // -Z and +Z faces
        for (z, zz, out) in [(zs[0], 0, [0.0, 0.0, -1.0]), (zs[nz - 1], 2, [0.0, 0.0, 1.0])] {
            for i in 0..nx - 1 {
                for j in 0..ny - 1 {
                    let f = zone_to_face([seg_zone(i), seg_zone(j), zz]);
                    push_quad([[xs[i], ys[j], z], [xs[i + 1], ys[j], z], [xs[i + 1], ys[j + 1], z], [xs[i], ys[j + 1], z]], f, out);
                }
            }
        }

        // Analytic surfaces indexed by dense tag (when tag_override is None) or sparse tag when small.
        let mut dense_surfaces: Vec<Option<Surface>> = vec![None; 26];
        if !drop_plane_snaps {
            dense_surfaces[0] = Some(Surface::Plane { point: xform(frame, origin, [0.0, 0.0, 0.0]), normal: xform_dir(frame, [-1.0, 0.0, 0.0]) });
            dense_surfaces[1] = Some(Surface::Plane { point: xform(frame, origin, [dims[0], 0.0, 0.0]), normal: xform_dir(frame, [1.0, 0.0, 0.0]) });
            dense_surfaces[2] = Some(Surface::Plane { point: xform(frame, origin, [0.0, 0.0, 0.0]), normal: xform_dir(frame, [0.0, -1.0, 0.0]) });
            dense_surfaces[3] = Some(Surface::Plane { point: xform(frame, origin, [0.0, dims[1], 0.0]), normal: xform_dir(frame, [0.0, 1.0, 0.0]) });
            dense_surfaces[4] = Some(Surface::Plane { point: xform(frame, origin, [0.0, 0.0, 0.0]), normal: xform_dir(frame, [0.0, 0.0, -1.0]) });
            dense_surfaces[5] = Some(Surface::Plane { point: xform(frame, origin, [0.0, 0.0, dims[2]]), normal: xform_dir(frame, [0.0, 0.0, 1.0]) });
        }
        for d in 0..3 {
            let (e1, e2) = match d {
                0 => (1, 2),
                1 => (0, 2),
                _ => (0, 1),
            };
            let mut ax = [0.0; 3];
            ax[d] = 1.0;
            for s2 in 0..2 {
                for s1 in 0..2 {
                    let mut orig = [0.0; 3];
                    orig[e1] = if s1 == 0 { r } else { dims[e1] - r };
                    orig[e2] = if s2 == 0 { r } else { dims[e2] - r };
                    dense_surfaces[6 + d * 4 + s2 * 2 + s1] =
                        Some(Surface::Cylinder { origin: xform(frame, origin, orig), axis: xform_dir(frame, ax), radius: r });
                }
            }
        }
        for s2 in 0..2 {
            for s1 in 0..2 {
                for s0 in 0..2 {
                    let c = [if s0 == 0 { r } else { dims[0] - r }, if s1 == 0 { r } else { dims[1] - r }, if s2 == 0 { r } else { dims[2] - r }];
                    dense_surfaces[18 + (s2 << 2) + (s1 << 1) + s0] = Some(Surface::Sphere { center: xform(frame, origin, c), radius: r });
                }
            }
        }

        let tags: Vec<u32> = (0..26).map(tag_of).collect();
        let surfaces = if tag_override.is_some() {
            // Only populate analytic surfaces for tags that fit in a small slice (e.g. non-u32::MAX);
            // sparse u32::MAX tags have no slice slot and rely on plane recovery when planar.
            let max_small = tags.iter().copied().filter(|&t| t < 10_000).max().unwrap_or(0) as usize;
            let mut s = vec![None; max_small + 1];
            for (i, &t) in tags.iter().enumerate() {
                if (t as usize) < s.len() {
                    s[t as usize] = dense_surfaces[i];
                }
            }
            s
        } else {
            dense_surfaces
        };

        let opts = SurfaceOptions { weld_tolerance: 1e-6, ..SurfaceOptions::default() };
        let bs = BoundarySurface::new(&pts, &tris, &tri_face, &opts).unwrap();
        (bs, surfaces, tags)
    }

    /// Build a watertight 11-face filleted L-bracket with one transverse hole per leg in an
    /// arbitrary orthonormal frame and origin.
    fn build_filleted_bracket(
        frame: [P; 3],
        origin: P,
        u_leg: f64,
        u_end: f64,
        v_leg: f64,
        v_end: f64,
        w_len: f64,
        r_f: f64,
        hole_h: (f64, f64, f64), // (u, w, r)
        hole_v: (f64, f64, f64), // (v, w, r)
        drop_plane_snaps: bool,
    ) -> (BoundarySurface, Vec<Option<Surface>>) {
        // Face tags:
        // 0: u=0, 1: u=u_leg, 2: u=u_end, 3: v=0, 4: v=v_leg, 5: v=v_end, 6: w=0, 7: w=w_len,
        // 8: concave fillet, 9: horizontal leg hole, 10: vertical leg hole.
        struct TriBuilder {
            frame: [P; 3],
            origin: P,
            pts: Vec<P>,
            tris: Vec<[u32; 3]>,
            tri_face: Vec<u32>,
        }
        impl TriBuilder {
            fn push_tri(&mut self, t: [P; 3], tag: u32, outward: P) {
                let base = self.pts.len() as u32;
                for p in t {
                    self.pts.push(xform(self.frame, self.origin, p));
                }
                let n = cross(sub(self.pts[base as usize + 1], self.pts[base as usize]), sub(self.pts[base as usize + 2], self.pts[base as usize]));
                if dot(n, xform_dir(self.frame, outward)) >= 0.0 {
                    self.tris.push([base, base + 1, base + 2]);
                } else {
                    self.tris.push([base, base + 2, base + 1]);
                }
                self.tri_face.push(tag);
            }
            fn push_quad(&mut self, q: [P; 4], tag: u32, outward: P) {
                self.push_tri([q[0], q[1], q[2]], tag, outward);
                self.push_tri([q[0], q[2], q[3]], tag, outward);
            }
        }
        let mut tb = TriBuilder { frame, origin, pts: Vec::new(), tris: Vec::new(), tri_face: Vec::new() };

        let u_corner = u_leg + r_f;
        let v_corner = v_leg + r_f;
        let (hu, hw, hr) = hole_h;
        let (hv, vw, vr) = hole_v;

        // Width slabs aligned with both holes.
        let w_lo_h = hw - 2.0 * hr;
        let w_hi_h = hw + 2.0 * hr;
        let w_lo_v = vw - 2.0 * vr;
        let w_hi_v = vw + 2.0 * vr;
        let mut w_planes = vec![0.0, w_lo_h, w_hi_h, w_lo_v, w_hi_v, w_len];
        w_planes.sort_by(|a, b| a.total_cmp(b));
        w_planes.dedup_by(|a, b| (*a - *b).abs() < 1e-6);

        let u_box_lo = hu - 2.0 * hr;
        let u_box_hi = hu + 2.0 * hr;
        let v_box_lo = hv - 2.0 * vr;
        let v_box_hi = hv + 2.0 * vr;

        let n_arc = 12usize;
        let n_hole = 8usize; // per quadrant

        // Build corner region [0, u_corner] x [0, v_corner] with concave fillet arc.
        let fillet_pts: Vec<[f64; 2]> = (0..=n_arc)
            .map(|i| {
                // Angle from -pi/2 (bottom tangent at (u_corner, v_leg)) to pi (left tangent at (u_leg, v_corner)).
                let th = -std::f64::consts::FRAC_PI_2 - std::f64::consts::FRAC_PI_2 * (i as f64 / n_arc as f64);
                [u_corner + r_f * libm::cos(th), v_corner + r_f * libm::sin(th)]
            })
            .collect();

        for w_pair in w_planes.windows(2) {
            let (wa, wb) = (w_pair[0], w_pair[1]);
            for j in 0..n_hole {
                let w0 = wa + (wb - wa) * j as f64 / n_hole as f64;
                let w1 = wa + (wb - wa) * (j + 1) as f64 / n_hole as f64;
                // Fillet cylinder surface.
                for i in 0..n_arc {
                    let (p0, p1) = (fillet_pts[i], fillet_pts[i + 1]);
                    let mid_u = 0.5 * (p0[0] + p1[0]);
                    let mid_v = 0.5 * (p0[1] + p1[1]);
                    let out = [u_corner - mid_u, v_corner - mid_v, 0.0];
                    tb.push_quad([[p0[0], p0[1], w0], [p1[0], p1[1], w0], [p1[0], p1[1], w1], [p0[0], p0[1], w1]], 8, out);
                }
                // Corner outer faces on v=0 and u=0.
                tb.push_quad([[0.0, 0.0, w0], [u_corner, 0.0, w0], [u_corner, 0.0, w1], [0.0, 0.0, w1]], 3, [0.0, -1.0, 0.0]);
                tb.push_quad([[0.0, 0.0, w0], [0.0, v_corner, w0], [0.0, v_corner, w1], [0.0, 0.0, w1]], 0, [-1.0, 0.0, 0.0]);
            }
        }
        // End-caps of corner (w=0 and w=w_len): fan from (0,0) to (u_corner,0), fillet_pts, (0,v_corner).
        for (w, tag, out) in [(0.0, 6u32, [0.0, 0.0, -1.0]), (w_len, 7u32, [0.0, 0.0, 1.0])] {
            let mut ring: Vec<[f64; 2]> = vec![[u_corner, 0.0]];
            ring.extend(fillet_pts.iter().copied());
            ring.push([0.0, v_corner]);
            for seg in ring.windows(2) {
                tb.push_tri([[0.0, 0.0, w], [seg[0][0], seg[0][1], w], [seg[1][0], seg[1][1], w]], tag, out);
            }
        }

        // Helper for a rectangular slab with an optional circular through-hole.
        let emit_holed_box =
            |tb: &mut TriBuilder, ua: f64, ub: f64, wa: f64, wb: f64, t0: f64, t1: f64, hole: Option<(f64, f64, f64, u32)>, is_horiz: bool| {
                let map_pt = |a: f64, b: f64, t: f64| -> P { if is_horiz { [a, t, b] } else { [t, a, b] } };
                let dir_t = |s: f64| -> P { if is_horiz { [0.0, s, 0.0] } else { [s, 0.0, 0.0] } };
                let (tag_t0, tag_t1) = if is_horiz { (3u32, 4u32) } else { (0u32, 1u32) };
                let tag_end = if is_horiz { 2u32 } else { 5u32 };
                let dir_end = if is_horiz { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
                let at_end = if is_horiz { (ub - u_end).abs() < 1e-6 } else { (ub - v_end).abs() < 1e-6 };

                if let Some((hc, hw_c, r, htag)) = hole {
                    let corners = [[ua, wa], [ub, wa], [ub, wb], [ua, wb]];
                    for q in 0..4 {
                        let a0 = -3.0 * std::f64::consts::FRAC_PI_4 + q as f64 * std::f64::consts::FRAC_PI_2;
                        let c0 = corners[q];
                        let c1 = corners[(q + 1) % 4];
                        for k in 0..n_hole {
                            let f0 = k as f64 / n_hole as f64;
                            let f1 = (k + 1) as f64 / n_hole as f64;
                            let th0 = a0 + f0 * std::f64::consts::FRAC_PI_2;
                            let th1 = a0 + f1 * std::f64::consts::FRAC_PI_2;
                            let o0 = [c0[0] + f0 * (c1[0] - c0[0]), c0[1] + f0 * (c1[1] - c0[1])];
                            let o1 = [c0[0] + f1 * (c1[0] - c0[0]), c0[1] + f1 * (c1[1] - c0[1])];
                            let i0 = [hc + r * libm::cos(th0), hw_c + r * libm::sin(th0)];
                            let i1 = [hc + r * libm::cos(th1), hw_c + r * libm::sin(th1)];

                            tb.push_quad(
                                [map_pt(o0[0], o0[1], t0), map_pt(o1[0], o1[1], t0), map_pt(i1[0], i1[1], t0), map_pt(i0[0], i0[1], t0)],
                                tag_t0,
                                dir_t(-1.0),
                            );
                            tb.push_quad(
                                [map_pt(o0[0], o0[1], t1), map_pt(o1[0], o1[1], t1), map_pt(i1[0], i1[1], t1), map_pt(i0[0], i0[1], t1)],
                                tag_t1,
                                dir_t(1.0),
                            );

                            let mid_th = 0.5 * (th0 + th1);
                            let h_out =
                                if is_horiz { [-libm::cos(mid_th), 0.0, -libm::sin(mid_th)] } else { [0.0, -libm::cos(mid_th), -libm::sin(mid_th)] };
                            tb.push_quad(
                                [map_pt(i0[0], i0[1], t0), map_pt(i1[0], i1[1], t0), map_pt(i1[0], i1[1], t1), map_pt(i0[0], i0[1], t1)],
                                htag,
                                h_out,
                            );

                            if q == 0 && wa.abs() < 1e-6 {
                                tb.push_quad(
                                    [map_pt(o0[0], o0[1], t0), map_pt(o1[0], o1[1], t0), map_pt(o1[0], o1[1], t1), map_pt(o0[0], o0[1], t1)],
                                    6,
                                    [0.0, 0.0, -1.0],
                                );
                            }
                            if q == 2 && (wb - w_len).abs() < 1e-6 {
                                tb.push_quad(
                                    [map_pt(o0[0], o0[1], t0), map_pt(o1[0], o1[1], t0), map_pt(o1[0], o1[1], t1), map_pt(o0[0], o0[1], t1)],
                                    7,
                                    [0.0, 0.0, 1.0],
                                );
                            }
                            if q == 1 && at_end {
                                tb.push_quad(
                                    [map_pt(o0[0], o0[1], t0), map_pt(o1[0], o1[1], t0), map_pt(o1[0], o1[1], t1), map_pt(o0[0], o0[1], t1)],
                                    tag_end,
                                    dir_end,
                                );
                            }
                        }
                    }
                } else {
                    for i in 0..n_hole {
                        let a0 = ua + (ub - ua) * i as f64 / n_hole as f64;
                        let a1 = ua + (ub - ua) * (i + 1) as f64 / n_hole as f64;
                        for j in 0..n_hole {
                            let b0 = wa + (wb - wa) * j as f64 / n_hole as f64;
                            let b1 = wa + (wb - wa) * (j + 1) as f64 / n_hole as f64;
                            tb.push_quad([map_pt(a0, b0, t0), map_pt(a1, b0, t0), map_pt(a1, b1, t0), map_pt(a0, b1, t0)], tag_t0, dir_t(-1.0));
                            tb.push_quad([map_pt(a0, b0, t1), map_pt(a1, b0, t1), map_pt(a1, b1, t1), map_pt(a0, b1, t1)], tag_t1, dir_t(1.0));
                        }
                        if wa.abs() < 1e-6 {
                            tb.push_quad([map_pt(a0, wa, t0), map_pt(a1, wa, t0), map_pt(a1, wa, t1), map_pt(a0, wa, t1)], 6, [0.0, 0.0, -1.0]);
                        }
                        if (wb - w_len).abs() < 1e-6 {
                            tb.push_quad([map_pt(a0, wb, t0), map_pt(a1, wb, t0), map_pt(a1, wb, t1), map_pt(a0, wb, t1)], 7, [0.0, 0.0, 1.0]);
                        }
                    }
                    if at_end {
                        for j in 0..n_hole {
                            let b0 = wa + (wb - wa) * j as f64 / n_hole as f64;
                            let b1 = wa + (wb - wa) * (j + 1) as f64 / n_hole as f64;
                            tb.push_quad([map_pt(ub, b0, t0), map_pt(ub, b1, t0), map_pt(ub, b1, t1), map_pt(ub, b0, t1)], tag_end, dir_end);
                        }
                    }
                }
            };

        let u_planes = [u_corner, u_box_lo, u_box_hi, u_end];
        let v_planes = [v_corner, v_box_lo, v_box_hi, v_end];
        for w_pair in w_planes.windows(2) {
            let (wa, wb) = (w_pair[0], w_pair[1]);
            for u_pair in u_planes.windows(2) {
                let (ua, ub) = (u_pair[0], u_pair[1]);
                let has_h = hu > ua && hu < ub && hw > wa && hw < wb;
                emit_holed_box(&mut tb, ua, ub, wa, wb, 0.0, v_leg, has_h.then_some((hu, hw, hr, 9)), true);
            }
            for v_pair in v_planes.windows(2) {
                let (va, vb) = (v_pair[0], v_pair[1]);
                let has_v = hv > va && hv < vb && vw > wa && vw < wb;
                emit_holed_box(&mut tb, va, vb, wa, wb, 0.0, u_leg, has_v.then_some((hv, vw, vr, 10)), false);
            }
        }

        let mut surfaces: Vec<Option<Surface>> = vec![None; 11];
        if !drop_plane_snaps {
            surfaces[0] = Some(Surface::Plane { point: xform(frame, origin, [0.0, 0.0, 0.0]), normal: xform_dir(frame, [-1.0, 0.0, 0.0]) });
            surfaces[1] = Some(Surface::Plane { point: xform(frame, origin, [u_leg, 0.0, 0.0]), normal: xform_dir(frame, [1.0, 0.0, 0.0]) });
            surfaces[2] = Some(Surface::Plane { point: xform(frame, origin, [u_end, 0.0, 0.0]), normal: xform_dir(frame, [1.0, 0.0, 0.0]) });
            surfaces[3] = Some(Surface::Plane { point: xform(frame, origin, [0.0, 0.0, 0.0]), normal: xform_dir(frame, [0.0, -1.0, 0.0]) });
            surfaces[4] = Some(Surface::Plane { point: xform(frame, origin, [0.0, v_leg, 0.0]), normal: xform_dir(frame, [0.0, 1.0, 0.0]) });
            surfaces[5] = Some(Surface::Plane { point: xform(frame, origin, [0.0, v_end, 0.0]), normal: xform_dir(frame, [0.0, 1.0, 0.0]) });
            surfaces[6] = Some(Surface::Plane { point: xform(frame, origin, [0.0, 0.0, 0.0]), normal: xform_dir(frame, [0.0, 0.0, -1.0]) });
            surfaces[7] = Some(Surface::Plane { point: xform(frame, origin, [0.0, 0.0, w_len]), normal: xform_dir(frame, [0.0, 0.0, 1.0]) });
        }
        surfaces[8] =
            Some(Surface::Cylinder { origin: xform(frame, origin, [u_corner, v_corner, 0.0]), axis: xform_dir(frame, [0.0, 0.0, 1.0]), radius: r_f });
        surfaces[9] = Some(Surface::Cylinder { origin: xform(frame, origin, [hu, 0.0, hw]), axis: xform_dir(frame, [0.0, 1.0, 0.0]), radius: hr });
        surfaces[10] = Some(Surface::Cylinder { origin: xform(frame, origin, [0.0, hv, vw]), axis: xform_dir(frame, [1.0, 0.0, 0.0]), radius: vr });

        let opts = SurfaceOptions { weld_tolerance: 1e-6, ..SurfaceOptions::default() };
        let bs = BoundarySurface::new(&tb.pts, &tb.tris, &tb.tri_face, &opts).unwrap();
        (bs, surfaces)
    }

    #[test]
    fn rotated_asymmetric_rounded_box_meshes_hex8_and_hex20_deterministically() {
        let frame = rotated_frame();
        let origin = [15.0, -22.5, 7.25];
        let (surf, faces, _) = build_rounded_box(frame, origin, [36.0, 26.0, 18.0], 3.0, 6, false, None);
        let field = UniformSize(3.5);
        let opts8 = decompose_opts();
        let m1 = hex_mesh(&surf, &faces, &field, &opts8).unwrap();
        let m2 = hex_mesh(&surf, &faces, &field, &opts8).unwrap();
        assert_eq!(m1.kind, ElementKind::Hex8);
        assert!(m1.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY, "hex8 min SJ = {}", m1.report.min_scaled_jacobian);
        assert_eq!(m1.nodes, m2.nodes);
        assert_eq!(m1.connectivity, m2.connectivity);

        let opts20 = HexOptions { method: HexMethod::Decompose, quadratic: true, ..HexOptions::default() };
        let m20 = hex_mesh(&surf, &faces, &field, &opts20).unwrap();
        assert_eq!(m20.kind, ElementKind::Hex20);
        assert!(m20.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY, "hex20 min SJ = {}", m20.report.min_scaled_jacobian);
    }

    #[test]
    fn rotated_asymmetric_filleted_bracket_meshes_hex8_and_hex20_deterministically() {
        let frame = rotated_frame();
        let origin = [-12.0, 31.0, -4.5];
        let (surf, faces) = build_filleted_bracket(frame, origin, 9.0, 56.0, 7.5, 48.0, 38.0, 5.5, (38.0, 19.0, 3.5), (30.0, 19.0, 3.5), false);
        let field = UniformSize(4.5);
        let opts8 = decompose_opts();
        let m1 = hex_mesh(&surf, &faces, &field, &opts8).unwrap();
        let m2 = hex_mesh(&surf, &faces, &field, &opts8).unwrap();
        assert_eq!(m1.kind, ElementKind::Hex8);
        assert!(m1.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY, "hex8 min SJ = {}", m1.report.min_scaled_jacobian);
        assert_eq!(m1.nodes, m2.nodes);
        assert_eq!(m1.connectivity, m2.connectivity);

        let opts20 = HexOptions { method: HexMethod::Decompose, quadratic: true, ..HexOptions::default() };
        let m20 = hex_mesh(&surf, &faces, &field, &opts20).unwrap();
        assert_eq!(m20.kind, ElementKind::Hex20);
        assert!(m20.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY, "hex20 min SJ = {}", m20.report.min_scaled_jacobian);
    }

    #[test]
    fn recovers_planar_faces_without_face_snap() {
        let frame = rotated_frame();
        let (rb_surf, rb_faces, _) = build_rounded_box(frame, [1.0, 2.0, 3.0], [30.0, 24.0, 18.0], 3.0, 4, true, None);
        let m_rb = hex_mesh(&rb_surf, &rb_faces, &UniformSize(4.0), &decompose_opts()).unwrap();
        assert!(m_rb.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY);

        let (fb_surf, fb_faces) =
            build_filleted_bracket(frame, [0.0; 3], 8.0, 54.0, 8.0, 46.0, 36.0, 5.0, (36.0, 18.0, 3.5), (28.0, 18.0, 3.5), true);
        let m_fb = hex_mesh(&fb_surf, &fb_faces, &UniformSize(5.0), &decompose_opts()).unwrap();
        assert!(m_fb.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY);
    }

    #[test]
    fn sparse_u32_max_face_tags_preserve_original_tags_without_oom() {
        // Assign u32::MAX and u32::MAX - 7 to two planar faces (recovered from triangles without
        // needing a 4-billion-element `faces` slice) while keeping curved faces at dense tags.
        let mut tags: Vec<u32> = (0..26).collect();
        tags[0] = u32::MAX;
        tags[1] = u32::MAX - 7;
        let (surf, faces, _) =
            build_rounded_box([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [0.0; 3], [30.0, 24.0, 18.0], 3.0, 4, true, Some(&tags));
        let mesh = hex_mesh(&surf, &faces, &UniformSize(4.0), &decompose_opts()).unwrap();
        assert!(mesh.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY);
        let out_tags: BTreeSet<u32> = mesh.boundary.iter().map(|b| b.brep_face).collect();
        assert!(out_tags.contains(&u32::MAX), "original u32::MAX tag must be preserved");
        assert!(out_tags.contains(&(u32::MAX - 7)), "original u32::MAX - 7 tag must be preserved");
    }

    #[test]
    fn matched_edge_seed_is_refused_and_named() {
        let (surf, faces) = build_filleted_bracket(
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            [0.0; 3],
            8.0,
            54.0,
            8.0,
            46.0,
            36.0,
            5.0,
            (36.0, 18.0, 3.5),
            (28.0, 18.0, 3.5),
            false,
        );
        let brep = Brep::new(&surf, &faces).unwrap();
        let edge_pts = brep.edge_points(0, true);
        let seed =
            EdgeSeed { name: "Bracket:edge0".into(), points: edge_pts, tolerance: 1e-4, count: 7, bias: None, constraint: SeedConstraint::Exact };
        let opts = HexOptions { method: HexMethod::Decompose, seeds: vec![seed], ..HexOptions::default() };
        let err = hex_mesh(&surf, &faces, &UniformSize(5.0), &opts).unwrap_err();
        assert_eq!(err.kind(), Some(crate::Kind::Unsupported));
        let msg = err.to_string();
        assert!(msg.contains("Bracket:edge0 (7 exact)"), "expected named seed in error, got: {msg}");
    }

    #[test]
    fn extreme_chordal_tolerance_returns_error_limit_through_decompose() {
        let (surf, faces, _) =
            build_rounded_box([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [0.0; 3], [30.0, 24.0, 18.0], 3.0, 4, false, None);
        for tol in [1e-300, 1e-18] {
            let opts = HexOptions { method: HexMethod::Decompose, chordal_tolerance: tol, ..HexOptions::default() };
            let err = hex_mesh(&surf, &faces, &UniformSize(4.0), &opts).unwrap_err();
            assert_eq!(err.kind(), Some(crate::Kind::Limit), "tol={tol:e} produced {err}");
        }
    }

    #[test]
    fn hostile_bogus_claimed_plane_is_not_trusted() {
        let (surf, mut faces, _) =
            build_rounded_box([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [0.0; 3], [30.0, 24.0, 18.0], 3.0, 4, false, None);
        // Corrupt a planar face's claimed surface so Face::snap becomes None, while its triangles
        // are still flat and recovered cleanly from geometry.
        faces[0] = Some(Surface::Plane { point: [999.0, 0.0, 0.0], normal: [0.0, 1.0, 0.0] });
        let mesh = hex_mesh(&surf, &faces, &UniformSize(4.0), &decompose_opts()).unwrap();
        assert!(mesh.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY);
    }

    #[test]
    fn small_radius_rounded_cube_keeps_ordered_core_strips() {
        let (surf, faces, _) =
            build_rounded_box([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [0.0; 3], [100.0, 100.0, 100.0], 1.0, 4, false, None);
        let mesh = hex_mesh(&surf, &faces, &UniformSize(20.0), &decompose_opts()).unwrap();
        assert!(mesh.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY, "min SJ = {}", mesh.report.min_scaled_jacobian);
    }

    #[test]
    fn hole_slabs_merge_overlapping_intervals_by_lower_endpoint() {
        // Intervals [9, 11], [14, 16], and [8, 32] in center order must merge into one band covering [8, 32].
        let (planes, slabs) = build_hole_slabs(0.0, 40.0, &[(10.0, 1.0), (15.0, 1.0), (20.0, 12.0)], 1e-6).unwrap();
        assert_eq!(slabs, vec![slabs[0]; 3]);
        let s = slabs[0];
        assert!(planes[s] < 8.0 && planes[s + 1] > 32.0, "planes={planes:?}, slab={s}");
    }

    #[test]
    fn high_radius_rounded_box_projects_onto_exact_trimmed_boundary_hex8_and_hex20() {
        // 10 x 20 x 20 box with radius 4.5 (r / Lx = 0.45): every boundary node and Hex20 mid-edge
        // node must lie on the exact trimmed Minkowski rounded box.
        let dims = [10.0, 20.0, 20.0];
        let r = 4.5;
        let (surf, faces, _) = build_rounded_box([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [0.0; 3], dims, r, 6, false, None);
        for quadratic in [false, true] {
            let opts = HexOptions { method: HexMethod::Decompose, quadratic, ..HexOptions::default() };
            let mesh = hex_mesh(&surf, &faces, &UniformSize(3.0), &opts).unwrap();
            assert!(mesh.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY, "quadratic={quadratic} min SJ = {}", mesh.report.min_scaled_jacobian);
            let face_nodes = mesh.kind.faces();
            for bf in &mesh.boundary {
                let elem = mesh.element(bf.element as usize).unwrap();
                for &local in face_nodes[bf.face as usize - 1] {
                    let p = mesh.nodes[elem[local] as usize];
                    let c = [0, 1, 2].map(|d| p[d].clamp(r, dims[d] - r));
                    let dist_to_core = norm(sub(p, c));
                    assert!(
                        (dist_to_core - r).abs() <= 1e-6,
                        "quadratic={quadratic} boundary node {p:?} strayed off trimmed rounded box (dist={dist_to_core}, r={r})"
                    );
                }
            }
        }
    }

    #[test]
    fn near_coincident_hole_slabs_merge_with_vertex_pool_grid() {
        // Two holes at u = 25 and u = 29.000001 with radius 1 in a 54 x 46 x 36 bracket (diag ≈ 79.3):
        // their ideal cut margins (radius = 1) meet at 27.0 and 27.000001 (1e-6 apart < 2 * pool_tol ≈ 1.59e-5)
        // and must merge into one separator rather than collapsing on the VertexPool grid.
        let diag = norm([54.0, 46.0, 36.0]);
        let pool_tol = RELATIVE_EPS * diag;
        let (planes, slabs) = build_hole_slabs(13.0, 54.0, &[(25.0, 1.0), (29.000_001, 1.0)], pool_tol).unwrap();
        assert_ne!(slabs[0], slabs[1], "distinct holes must occupy distinct slabs");
        for w in planes.windows(2) {
            assert!(w[1] - w[0] > 2.0 * pool_tol, "slab width {} <= 2 * pool_tol ({})", w[1] - w[0], 2.0 * pool_tol);
        }
        assert_eq!(planes.first().copied(), Some(13.0));
        assert_eq!(planes.last().copied(), Some(54.0));
    }

    #[test]
    fn auto_invokes_decompose_fillets() {
        let frame = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let (rb_surf, rb_faces, _) = build_rounded_box(frame, [0.0; 3], [30.0, 24.0, 18.0], 3.0, 4, false, None);
        let rb_mesh = hex_mesh(&rb_surf, &rb_faces, &UniformSize(4.0), &HexOptions::default()).unwrap();
        assert_eq!(rb_mesh.report.method, HexMethod::Auto);
        assert!(rb_mesh.report.min_scaled_jacobian >= crate::project::DEFAULT_MIN_QUALITY);

        let (fb_surf, fb_faces) =
            build_filleted_bracket(frame, [0.0; 3], 8.0, 54.0, 8.0, 46.0, 36.0, 5.0, (36.0, 18.0, 3.5), (28.0, 18.0, 3.5), false);
        let fb_mesh = hex_mesh(&fb_surf, &fb_faces, &UniformSize(5.0), &HexOptions::default()).unwrap();
        assert_eq!(fb_mesh.report.method, HexMethod::Auto);
        assert!(fb_mesh.report.min_scaled_jacobian >= crate::project::DEFAULT_MIN_QUALITY);
    }

    #[test]
    fn decompose_refuses_non_matching_body() {
        // Plain box [0, 10]^3: handled by Extrude/Mapped, never matched by HexMethod::Decompose.
        let pts = [
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
            [0.0, 0.0, 10.0],
            [10.0, 0.0, 10.0],
            [10.0, 10.0, 10.0],
            [0.0, 10.0, 10.0],
        ];
        let tris =
            [[0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7], [0, 1, 5], [0, 5, 4], [2, 3, 7], [2, 7, 6], [0, 4, 7], [0, 7, 3], [1, 2, 6], [1, 6, 5]];
        let tri_face = [0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5];
        let surf = BoundarySurface::new(&pts, &tris, &tri_face, &SurfaceOptions::default()).unwrap();
        let faces = vec![None; 6];
        let err = hex_mesh(&surf, &faces, &UniformSize(2.0), &decompose_opts()).unwrap_err();
        assert_eq!(err.kind(), Some(crate::Kind::Unsupported), "Decompose must refuse plain box: {err}");
    }

    #[test]
    fn convexity_predicates_distinguish_convex_and_concave_faces() {
        let frame = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let opts = decompose_opts();
        let field = UniformSize(4.0);

        // Convex cylinders and convex spheres on a rounded box.
        let (rb_surf, rb_faces, _) = build_rounded_box(frame, [0.0; 3], [30.0, 24.0, 18.0], 3.0, 4, false, None);
        let rb_brep = Brep::new(&rb_surf, &rb_faces).unwrap();
        let rb_tree = TriangleTree::new(&rb_surf).unwrap();
        let rb_ctx = Ctx::new(&rb_brep, &rb_tree, &field, &opts).unwrap();
        for (f, face) in rb_brep.faces.iter().enumerate() {
            match face.snap {
                Some(Surface::Cylinder { origin, axis, .. }) => {
                    assert_eq!(cylinder_is_convex(&rb_ctx, f, origin, axis), Some(true), "rounded-box cylinder {f} must be convex");
                }
                Some(Surface::Sphere { center, .. }) => {
                    assert_eq!(sphere_is_convex(&rb_ctx, f, center), Some(true), "rounded-box sphere {f} must be convex");
                }
                _ => {}
            }
        }

        // Concave fillet and concave through-holes on a filleted bracket.
        let (fb_surf, fb_faces) =
            build_filleted_bracket(frame, [0.0; 3], 8.0, 54.0, 8.0, 46.0, 36.0, 5.0, (36.0, 18.0, 3.5), (28.0, 18.0, 3.5), false);
        let fb_brep = Brep::new(&fb_surf, &fb_faces).unwrap();
        let fb_tree = TriangleTree::new(&fb_surf).unwrap();
        let fb_ctx = Ctx::new(&fb_brep, &fb_tree, &field, &opts).unwrap();
        let mut saw_concave_cyl = 0usize;
        for (f, face) in fb_brep.faces.iter().enumerate() {
            if let Some(Surface::Cylinder { origin, axis, .. }) = face.snap {
                assert_eq!(cylinder_is_convex(&fb_ctx, f, origin, axis), Some(false), "filleted-bracket cylinder {f} must be concave");
                saw_concave_cyl += 1;
            }
        }
        assert_eq!(saw_concave_cyl, 3, "expected 1 concave fillet + 2 concave holes");

        // Concave sphere cavity (inward-oriented octahedron inside an outer box).
        let mut cav_pts = vec![
            [-2.0, -2.0, -2.0],
            [2.0, -2.0, -2.0],
            [2.0, 2.0, -2.0],
            [-2.0, 2.0, -2.0],
            [-2.0, -2.0, 2.0],
            [2.0, -2.0, 2.0],
            [2.0, 2.0, 2.0],
            [-2.0, 2.0, 2.0],
        ];
        let mut cav_tris =
            vec![[0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7], [0, 1, 5], [0, 5, 4], [2, 3, 7], [2, 7, 6], [0, 4, 7], [0, 7, 3], [1, 2, 6], [1, 6, 5]];
        let mut cav_faces = vec![0u32; 12];
        let b = cav_pts.len() as u32;
        cav_pts.extend([[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, -1.0]]);
        cav_tris.extend([
            [b, b + 4, b + 2],
            [b + 2, b + 4, b + 1],
            [b + 1, b + 4, b + 3],
            [b + 3, b + 4, b],
            [b, b + 2, b + 5],
            [b + 2, b + 1, b + 5],
            [b + 1, b + 3, b + 5],
            [b + 3, b, b + 5],
        ]);
        cav_faces.extend([1u32; 8]);
        let concave_surf = BoundarySurface::new(&cav_pts, &cav_tris, &cav_faces, &SurfaceOptions::default()).unwrap();
        let concave_snaps = vec![None, Some(Surface::Sphere { center: [0.0; 3], radius: 1.0 })];
        let concave_brep = Brep::new(&concave_surf, &concave_snaps).unwrap();
        let concave_tree = TriangleTree::new(&concave_surf).unwrap();
        let concave_ctx = Ctx::new(&concave_brep, &concave_tree, &field, &opts).unwrap();
        let sph_idx = concave_brep.faces.iter().position(|f| f.id == 1).unwrap();
        assert_eq!(sphere_is_convex(&concave_ctx, sph_idx, [0.0; 3]), Some(false), "inward-oriented sphere cavity must be concave");
    }

    #[test]
    fn hex_plan_recognizes_rounded_box_and_filleted_bracket() {
        let frame = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let field = UniformSize(4.0);
        let opts = HexOptions::default();

        let (rb_surf, rb_faces, _) = build_rounded_box(frame, [0.0; 3], [40.0, 30.0, 20.0], 4.0, 4, false, None);
        let rb_plans = crate::hex::hex_plan(&rb_surf, &rb_faces, &field, &opts).unwrap();
        let rb_first = rb_plans.iter().find(|p| p.found.is_ok()).map(|p| p.method);
        assert_eq!(rb_first, Some(HexMethod::Decompose), "rounded box must detect as decompose: {rb_plans:?}");

        // Holding a direction or axis hint must refuse decompose in hex_plan.
        let held_dir = HexOptions { hints: crate::hex::HexHints { direction: Some([0.0, 0.0, 1.0]), ..Default::default() }, ..opts.clone() };
        let rb_held = crate::hex::hex_plan(&rb_surf, &rb_faces, &field, &held_dir).unwrap();
        let rb_held_decomp = rb_held.iter().find(|p| p.method == HexMethod::Decompose).unwrap();
        assert!(rb_held_decomp.found.is_err(), "held direction hint must refuse decompose in hex_plan");

        let (fb_surf, fb_faces) =
            build_filleted_bracket(frame, [0.0; 3], 8.0, 54.0, 8.0, 46.0, 36.0, 5.0, (36.0, 18.0, 3.5), (28.0, 18.0, 3.5), false);
        let fb_plans = crate::hex::hex_plan(&fb_surf, &fb_faces, &field, &opts).unwrap();
        let fb_first = fb_plans.iter().find(|p| p.found.is_ok()).map(|p| p.method);
        assert_eq!(fb_first, Some(HexMethod::Decompose), "filleted bracket must detect as decompose: {fb_plans:?}");
    }
}
