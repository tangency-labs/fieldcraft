//! Concave-edge and concave-fillet-axis cut-plane proposal for automatic 3D hexahedral volume
//! decomposition.
//!
//! Given a body's closed, outward-oriented B-rep boundary surface and analytic face surfaces,
//! [`propose_cut_planes`] identifies candidate planar cuts that separate interacting features
//! (such as holes in orthogonal legs of a bracket, channel, or T-section) into sweepable or
//! mappable sub-volumes:
//!
//! 1. **Concave dihedral edges between planar faces**: for each B-rep edge shared by two
//!    non-parallel planar faces `A` and `B`, concavity is decided with Shewchuk's exact
//!    adaptive-precision [`orient3d`] predicate on the incident triangles' vertices (never a
//!    bare floating-point dot product). When the dihedral edge is reflex (concave), the planes
//!    of both `A` and `B` are proposed.
//! 2. **Concave cylindrical fillets**: for each cylindrical face whose outward-wound triangles
//!    face toward the cylinder axis (decided with exact [`orient3d`] against the projected axis
//!    point) and whose angular span is strictly less than a half-turn (`π - SMOOTH_ANGLE`, so
//!    blend fillets are separated from 180° split bores and full holes), planes through the
//!    cylinder axis aligned with adjacent planar faces' normals are proposed — cutting the fillet
//!    squarely without creating a zero-angle cusp.
//!
//! Candidate planes are filtered to those that strictly intersect the interior of the body,
//! canonicalized, deduplicated, deterministically sorted, and capped at [`MAX_CANDIDATE_CUTS`].
//!
//! ## Literature
//! - Y. Lu, R. Gadh, T. J. Tautges, *Feature based hex meshing methodology: feature recognition
//!   and volume decomposition*, Computer-Aided Design 33(3):221–232, 2001,
//!   DOI `10.1016/S0010-4485(00)00073-7` (cutting along concave edges and blend features to
//!   decompose a solid into sweepable sub-volumes).
//! - J. R. Shewchuk, *Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric
//!   Predicates*, Discrete & Computational Geometry 18(3):305–363, 1997 (adaptive `orient3d`
//!   predicate for exact concavity classification).

use super::brep::{Brep, SMOOTH_ANGLE};
use super::decompose_common::{canonical_dir, fit_verified_plane};
use super::geom::{Surface, add, scale, unit};
use crate::predicates::{Point3, Sign, orient3d};
use crate::surface::BoundarySurface;
use crate::vec3::{P, cross, dot, norm, sub};
use crate::{Error, Result};

/// Maximum number of candidate cut planes for which exhaustive subset search (`2^n - 1 <= 63`
/// non-empty subsets) is run; beyond this bound a deterministic all-cuts / greedy strategy is
/// used instead.
pub const MAX_EXHAUSTIVE_CUTS: usize = 6;

/// Explicit upper bound on the number of candidate cut planes returned by [`propose_cut_planes`].
pub const MAX_CANDIDATE_CUTS: usize = 32;

/// A candidate cutting plane in the boundary surface's coordinate frame: `{ x : (x - point) · normal = 0 }`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CutPlane {
    /// Canonical point on the plane (`normal * offset`).
    pub point: P,
    /// Canonical unit normal ([`canonical_dir`]).
    pub normal: P,
}

/// Propose candidate planar cuts for decomposing a single solid body along its concave planar
/// dihedral edges and concave cylindrical fillet axes (Lu, Gadh & Tautges 2001).
///
/// The returned planes are strictly interior to the body, deduplicated, deterministically
/// ordered, and bounded to at most [`MAX_CANDIDATE_CUTS`].
pub fn propose_cut_planes(surface: &BoundarySurface, faces: &[Option<Surface>]) -> Result<Vec<CutPlane>> {
    if surface.shells().len() != 1 {
        return Err(Error::Unsupported(format!(
            "the boundary has {} shells; cut-plane decomposition takes one solid without internal voids",
            surface.shells().len()
        )));
    }
    let brep = Brep::new(surface, faces)?;
    Ok(propose_from_brep(&brep))
}

/// Propose candidate cut planes directly from an already-built [`Brep`].
pub(crate) fn propose_from_brep(brep: &Brep<'_>) -> Vec<CutPlane> {
    let planes: Vec<Option<(P, P)>> = brep.faces.iter().map(|f| fit_verified_plane(brep, f)).collect();
    let cos_smooth = libm::cos(SMOOTH_ANGLE);
    let sin_smooth = libm::sin(SMOOTH_ANGLE);
    let mut raw: Vec<(P, P)> = Vec::new();

    // 1. Concave dihedral edges between two non-parallel planar faces.
    for (e_idx, edge) in brep.edges.iter().enumerate() {
        let [fa, fb] = edge.faces;
        if fa == fb {
            continue;
        }
        let (Some((pa, na)), Some((pb, nb))) = (planes.get(fa).copied().flatten(), planes.get(fb).copied().flatten()) else {
            continue;
        };
        // Skip coplanar or smooth-tangent face pairs (within brep::SMOOTH_ANGLE = 1°).
        if dot(na, nb).abs() >= cos_smooth {
            continue;
        }
        if dihedral_is_concave(brep, e_idx) {
            raw.push((pa, na));
            raw.push((pb, nb));
        }
    }

    // 2. Concave cylindrical fillets (arc span strictly less than π - SMOOTH_ANGLE).
    let max_fillet_span = std::f64::consts::PI - SMOOTH_ANGLE;
    for (f_idx, face) in brep.faces.iter().enumerate() {
        let Some(Surface::Cylinder { origin, axis, radius }) = face.snap.or(face.surface) else {
            continue;
        };
        if !(radius > 0.0 && radius.is_finite()) {
            continue;
        }
        let Some(axis_unit) = unit(axis) else {
            continue;
        };
        if !cylinder_is_concave(brep, f_idx, origin, axis_unit) {
            continue;
        }
        let Some(span) = cylinder_arc_span(brep, f_idx, origin, axis_unit) else {
            continue;
        };
        if !(span > SMOOTH_ANGLE && span < max_fillet_span) {
            continue;
        }
        // Align cut planes through the fillet axis with the normals of adjacent planar faces
        // (projected perpendicular to the cylinder axis), so each cut meets the fillet squarely.
        let mut fillet_normals: Vec<P> = Vec::new();
        for edge in &brep.edges {
            let other = if edge.faces[0] == f_idx && edge.faces[1] != f_idx {
                edge.faces[1]
            } else if edge.faces[1] == f_idx && edge.faces[0] != f_idx {
                edge.faces[0]
            } else {
                continue;
            };
            let Some((_, adj_n)) = planes.get(other).copied().flatten() else {
                continue;
            };
            let perp = sub(adj_n, scale(axis_unit, dot(adj_n, axis_unit)));
            if norm(perp) <= sin_smooth {
                continue;
            }
            if let Some(n_unit) = unit(perp).map(canonical_dir)
                && !fillet_normals.iter().any(|&existing| dot(existing, n_unit).abs() >= cos_smooth)
            {
                fillet_normals.push(n_unit);
            }
        }
        if fillet_normals.len() < 2 {
            let (u, v) = orthogonal_basis(axis_unit);
            for basis in [u, v] {
                let b = canonical_dir(basis);
                if !fillet_normals.iter().any(|&existing| dot(existing, b).abs() >= cos_smooth) {
                    fillet_normals.push(b);
                }
            }
        }
        for n in fillet_normals {
            raw.push((origin, n));
        }
    }

    // 3. Canonicalize, filter to strict interior, deduplicate, and deterministically sort.
    let pts = brep.surface.points();
    let eps = super::RELATIVE_TOLERANCE * brep.diagonal;
    let mut kept: Vec<(CutPlane, f64)> = Vec::new();

    for (pt, normal) in raw {
        let Some(n) = unit(normal).map(canonical_dir) else {
            continue;
        };
        let offset = dot(pt, n);
        if !offset.is_finite() {
            continue;
        }
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for &p in pts {
            let d = dot(p, n);
            lo = lo.min(d);
            hi = hi.max(d);
        }
        if !(offset > lo + eps && offset < hi - eps) {
            continue;
        }
        let dup = kept.iter().any(|(existing, ex_off)| dot(existing.normal, n) >= cos_smooth && (offset - *ex_off).abs() <= eps);
        if !dup {
            kept.push((CutPlane { point: scale(n, offset), normal: n }, offset));
        }
    }

    kept.sort_by(|(a, ao), (b, bo)| {
        a.normal[0]
            .total_cmp(&b.normal[0])
            .then_with(|| a.normal[1].total_cmp(&b.normal[1]))
            .then_with(|| a.normal[2].total_cmp(&b.normal[2]))
            .then_with(|| ao.total_cmp(bo))
    });
    kept.truncate(MAX_CANDIDATE_CUTS);
    kept.into_iter().map(|(plane, _)| plane).collect()
}

/// Decide whether B-rep edge `edge_idx` (shared by two distinct faces) is concave (reflex) using
/// Shewchuk's exact [`orient3d`] predicate.
///
/// For each mesh segment `(u, v)` along the edge, let `tri_a = (a0, a1, a2)` be the outward-wound
/// triangle on `faces[0]` and `d` be the opposite vertex of the adjacent triangle on `faces[1]`.
/// Under Shewchuk's convention, `orient3d(a0, a1, a2, d) == Sign::Negative` iff `d` lies strictly
/// on the outward (above) side of `tri_a` — i.e., the dihedral angle is reflex (> 180°).
fn dihedral_is_concave(brep: &Brep<'_>, edge_idx: usize) -> bool {
    let Some(edge) = brep.edges.get(edge_idx) else {
        return false;
    };
    let [fa, fb] = edge.faces;
    if fa == fb {
        return false;
    }
    let (Some(face_a), Some(face_b)) = (brep.faces.get(fa), brep.faces.get(fb)) else {
        return false;
    };
    let (tag_a, tag_b) = (face_a.id, face_b.id);
    let pts = brep.surface.points();
    let tris = brep.surface.triangles();

    let mut concave = 0usize;
    let mut convex = 0usize;
    for seg in edge.points.windows(2) {
        let &[u, v] = seg else {
            continue;
        };
        let Some([t0, t1]) = brep.segment_triangles(u, v) else {
            continue;
        };
        let (tri_a_idx, tri_b_idx) = match (brep.tag(t0), brep.tag(t1)) {
            (Some(a), Some(b)) if a == tag_a && b == tag_b => (t0, t1),
            (Some(b), Some(a)) if a == tag_a && b == tag_b => (t1, t0),
            _ => continue,
        };
        let (Some(&ta), Some(&tb)) = (tris.get(tri_a_idx as usize), tris.get(tri_b_idx as usize)) else {
            continue;
        };
        let Some(&d_idx) = tb.iter().find(|&&w| w != u && w != v) else {
            continue;
        };
        let (Some(&p0), Some(&p1), Some(&p2), Some(&pd)) =
            (pts.get(ta[0] as usize), pts.get(ta[1] as usize), pts.get(ta[2] as usize), pts.get(d_idx as usize))
        else {
            continue;
        };
        let (Ok(a0), Ok(a1), Ok(a2), Ok(d)) = (Point3::try_from(p0), Point3::try_from(p1), Point3::try_from(p2), Point3::try_from(pd)) else {
            continue;
        };
        match orient3d(&a0, &a1, &a2, &d) {
            Sign::Negative => concave += 1,
            Sign::Positive => convex += 1,
            Sign::Zero => {}
        }
    }
    concave > 0 && convex == 0
}

/// Decide whether cylindrical face `face_idx` is concave (curves away from the solid, i.e., its
/// outward normals point toward the axis) using Shewchuk's exact [`orient3d`] predicate.
///
/// For each outward-wound triangle `(a, b, c)` of the face, the projection `q` of `a` onto the
/// cylinder axis lies strictly on the outward (above) side of `(a, b, c)` iff
/// `orient3d(a, b, c, q) == Sign::Negative`.
fn cylinder_is_concave(brep: &Brep<'_>, face_idx: usize, origin: P, axis_unit: P) -> bool {
    let Some(face) = brep.faces.get(face_idx) else {
        return false;
    };
    let pts = brep.surface.points();
    let tris = brep.surface.triangles();

    let mut concave = 0usize;
    let mut convex = 0usize;
    for &t_idx in &face.triangles {
        let Some(&tri) = tris.get(t_idx as usize) else {
            continue;
        };
        let (Some(&pa), Some(&pb), Some(&pc)) = (pts.get(tri[0] as usize), pts.get(tri[1] as usize), pts.get(tri[2] as usize)) else {
            continue;
        };
        let q = add(origin, scale(axis_unit, dot(sub(pa, origin), axis_unit)));
        let (Ok(a), Ok(b), Ok(c), Ok(axis_pt)) = (Point3::try_from(pa), Point3::try_from(pb), Point3::try_from(pc), Point3::try_from(q)) else {
            continue;
        };
        match orient3d(&a, &b, &c, &axis_pt) {
            Sign::Negative => concave += 1,
            Sign::Positive => convex += 1,
            Sign::Zero => {}
        }
    }
    concave > 0 && convex == 0
}

/// Angular span (radians, in `[0, 2π]`) of the vertices of cylindrical face `face_idx` around
/// `(origin, axis_unit)`.
fn cylinder_arc_span(brep: &Brep<'_>, face_idx: usize, origin: P, axis_unit: P) -> Option<f64> {
    let face = brep.faces.get(face_idx)?;
    let pts = brep.surface.points();
    let (u, v) = orthogonal_basis(axis_unit);
    let mut angles: Vec<f64> = Vec::with_capacity(face.vertices.len());
    for &vi in &face.vertices {
        let Some(&p) = pts.get(vi as usize) else {
            continue;
        };
        let rel = sub(p, origin);
        let x = dot(rel, u);
        let y = dot(rel, v);
        if x != 0.0 || y != 0.0 {
            angles.push(libm::atan2(y, x));
        }
    }
    if angles.len() < 2 {
        return None;
    }
    angles.sort_by(f64::total_cmp);
    let first = *angles.first()?;
    let last = *angles.last()?;
    let mut max_gap = first + std::f64::consts::TAU - last;
    for w in angles.windows(2) {
        if let &[a, b] = w {
            max_gap = max_gap.max(b - a);
        }
    }
    Some((std::f64::consts::TAU - max_gap).max(0.0))
}

/// Deterministic orthonormal basis `(u, v)` perpendicular to unit vector `axis`.
///
/// When `axis` is aligned with a principal coordinate axis, `(u, v)` are the remaining two
/// principal coordinate axes.
fn orthogonal_basis(axis: P) -> (P, P) {
    let pick = if axis[0].abs() <= axis[1].abs() && axis[0].abs() <= axis[2].abs() {
        [1.0, 0.0, 0.0]
    } else if axis[1].abs() <= axis[2].abs() {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let u = unit(cross(axis, pick)).unwrap_or([1.0, 0.0, 0.0]);
    let v = unit(cross(axis, u)).unwrap_or([0.0, 1.0, 0.0]);
    (u, v)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::SurfaceOptions;

    /// Build a watertight, outward-oriented extruded prism from a 2D CCW polygon in XY, extruded
    /// from `z = 0` to `z = height`, optionally rotated by `angle` around Z.
    fn extruded_polygon(poly: &[[f64; 2]], height: f64, rot_z: f64) -> (BoundarySurface, Vec<Option<Surface>>) {
        let (c, s) = (rot_z.cos(), rot_z.sin());
        let rot = |p: P| [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]];
        let n = poly.len();
        let mut pts = Vec::with_capacity(2 * n);
        for &[x, y] in poly {
            pts.push(rot([x, y, 0.0]));
        }
        for &[x, y] in poly {
            pts.push(rot([x, y, height]));
        }
        let mut tris = Vec::new();
        let mut tri_face = Vec::new();
        let mut surfaces = Vec::new();

        // Face 0: bottom (z = 0, normal -z), ear-clipped for convex/L-shaped polygons.
        // Triangulate via fan from a vertex visible to all (works for star-shaped / L-shaped from inner corner).
        let cap_tris = triangulate_ccw_2d(poly);
        for &[a, b, c_idx] in &cap_tris {
            // Bottom: reverse winding so outward normal is -z.
            tris.push([a as u32, c_idx as u32, b as u32]);
            tri_face.push(0);
        }
        surfaces.push(Some(Surface::Plane { point: rot([poly[0][0], poly[0][1], 0.0]), normal: [0.0, 0.0, -1.0] }));

        // Face 1: top (z = height, normal +z).
        for &[a, b, c_idx] in &cap_tris {
            tris.push([(n + a) as u32, (n + b) as u32, (n + c_idx) as u32]);
            tri_face.push(1);
        }
        surfaces.push(Some(Surface::Plane { point: rot([poly[0][0], poly[0][1], height]), normal: [0.0, 0.0, 1.0] }));

        // Side faces: 2..2+n.
        for i in 0..n {
            let j = (i + 1) % n;
            let f = (2 + i) as u32;
            let (b0, b1, t0, t1) = (i as u32, j as u32, (n + i) as u32, (n + j) as u32);
            tris.push([b0, b1, t1]);
            tri_face.push(f);
            tris.push([b0, t1, t0]);
            tri_face.push(f);
            let p0 = pts[i];
            let p1 = pts[j];
            let edge = sub(p1, p0);
            let normal = unit(cross(edge, [0.0, 0.0, 1.0])).unwrap();
            surfaces.push(Some(Surface::Plane { point: p0, normal }));
        }

        let surf = BoundarySurface::new(&pts, &tris, &tri_face, &SurfaceOptions::default()).unwrap();
        (surf, surfaces)
    }

    /// Simple ear-clipping triangulation of a 2D CCW simple polygon (for test geometry only).
    fn triangulate_ccw_2d(poly: &[[f64; 2]]) -> Vec<[usize; 3]> {
        let mut idx: Vec<usize> = (0..poly.len()).collect();
        let mut out = Vec::new();
        let cross2 = |a: [f64; 2], b: [f64; 2], c: [f64; 2]| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        let in_tri = |p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2]| cross2(a, b, p) >= 0.0 && cross2(b, c, p) >= 0.0 && cross2(c, a, p) >= 0.0;
        while idx.len() > 3 {
            let m = idx.len();
            let mut clipped = false;
            for k in 0..m {
                let (i0, i1, i2) = (idx[(k + m - 1) % m], idx[k], idx[(k + 1) % m]);
                let (a, b, c) = (poly[i0], poly[i1], poly[i2]);
                if cross2(a, b, c) <= 0.0 {
                    continue;
                }
                if idx.iter().all(|&q| q == i0 || q == i1 || q == i2 || !in_tri(poly[q], a, b, c)) {
                    out.push([i0, i1, i2]);
                    idx.remove(k);
                    clipped = true;
                    break;
                }
            }
            assert!(clipped, "ear clipping failed on test polygon");
        }
        if idx.len() == 3 {
            out.push([idx[0], idx[1], idx[2]]);
        }
        out
    }

    #[test]
    fn convex_box_proposes_no_cut_planes() {
        let rect = [[0.0, 0.0], [10.0, 0.0], [10.0, 8.0], [0.0, 8.0]];
        let (surf, faces) = extruded_polygon(&rect, 5.0, 0.0);
        let cuts = propose_cut_planes(&surf, &faces).unwrap();
        assert!(cuts.is_empty(), "a convex box has no concave edges: {cuts:?}");
    }

    #[test]
    fn concave_l_prism_proposes_both_interior_leg_planes_at_arbitrary_rotation() {
        let l_poly = [[0.0, 0.0], [50.0, 0.0], [50.0, 6.0], [6.0, 6.0], [6.0, 50.0], [0.0, 50.0]];
        // Axis-aligned L-prism: concave edge at (6, 6, z) proposes x = 6 and y = 6.
        let (surf, faces) = extruded_polygon(&l_poly, 40.0, 0.0);
        let cuts = propose_cut_planes(&surf, &faces).unwrap();
        assert_eq!(cuts.len(), 2, "expected x=6 and y=6: {cuts:?}");
        assert!((cuts[0].normal[1] - 1.0).abs() < 1e-12 && (cuts[0].point[1] - 6.0).abs() < 1e-9);
        assert!((cuts[1].normal[0] - 1.0).abs() < 1e-12 && (cuts[1].point[0] - 6.0).abs() < 1e-9);

        // Rotated by 37°: exact orient3d classifies the same concave edge without axis alignment.
        let angle = 37.0_f64.to_radians();
        let (surf_rot, faces_rot) = extruded_polygon(&l_poly, 40.0, angle);
        let cuts_rot = propose_cut_planes(&surf_rot, &faces_rot).unwrap();
        assert_eq!(cuts_rot.len(), 2, "rotated L-prism should propose 2 orthogonal planes: {cuts_rot:?}");
        assert!(dot(cuts_rot[0].normal, cuts_rot[1].normal).abs() < 1e-12);
    }

    #[test]
    fn u_channel_deduplicates_shared_floor_plane_deterministically() {
        let u_poly = [[0.0, 0.0], [60.0, 0.0], [60.0, 40.0], [54.0, 40.0], [54.0, 6.0], [6.0, 6.0], [6.0, 40.0], [0.0, 40.0]];
        let (surf, faces) = extruded_polygon(&u_poly, 50.0, 0.0);
        let cuts1 = propose_cut_planes(&surf, &faces).unwrap();
        let cuts2 = propose_cut_planes(&surf, &faces).unwrap();
        assert_eq!(cuts1, cuts2, "proposal must be deterministic");
        // Two concave edges share y = 6, plus x = 6 and x = 54 => 3 unique planes.
        assert_eq!(cuts1.len(), 3, "expected y=6, x=6, x=54: {cuts1:?}");
    }

    #[test]
    fn cylinder_concavity_and_arc_span_distinguish_fillet_from_boss_and_bore() {
        // Build an L-prism with a 90° concave fillet of radius 4 along the inner corner (8, 8):
        // fillet center at (12, 12), tangent to y = 8 at (12, 8) and x = 8 at (8, 12).
        let mut poly = vec![[0.0, 0.0], [60.0, 0.0], [60.0, 8.0], [12.0, 8.0]];
        let steps = 8;
        for k in 1..steps {
            let theta = -std::f64::consts::FRAC_PI_2 - (std::f64::consts::FRAC_PI_2 * k as f64 / steps as f64);
            poly.push([12.0 + 4.0 * theta.cos(), 12.0 + 4.0 * theta.sin()]);
        }
        poly.extend([[8.0, 12.0], [8.0, 50.0], [0.0, 50.0]]);

        let n = poly.len();
        let height = 40.0;
        let mut pts = Vec::with_capacity(2 * n);
        for &[x, y] in &poly {
            pts.push([x, y, 0.0]);
        }
        for &[x, y] in &poly {
            pts.push([x, y, height]);
        }
        let mut tris = Vec::new();
        let mut tri_face = Vec::new();
        let cap_tris = triangulate_ccw_2d(&poly);
        for &[a, b, c] in &cap_tris {
            tris.push([a as u32, c as u32, b as u32]);
            tri_face.push(0);
        }
        for &[a, b, c] in &cap_tris {
            tris.push([(n + a) as u32, (n + b) as u32, (n + c) as u32]);
            tri_face.push(1);
        }
        // Group all `steps` fillet segments (edges 3..3+steps) into one cylindrical face tag.
        let mut surfaces = vec![
            Some(Surface::Plane { point: [0.0, 0.0, 0.0], normal: [0.0, 0.0, -1.0] }),
            Some(Surface::Plane { point: [0.0, 0.0, height], normal: [0.0, 0.0, 1.0] }),
        ];
        let fillet_face_id = 2u32;
        surfaces.push(Some(Surface::Cylinder { origin: [12.0, 12.0, 0.0], axis: [0.0, 0.0, 1.0], radius: 4.0 }));
        let mut next_face = 3u32;
        for i in 0..n {
            let j = (i + 1) % n;
            let is_fillet = (3..3 + steps).contains(&i);
            let f = if is_fillet {
                fillet_face_id
            } else {
                let id = next_face;
                next_face += 1;
                let edge = sub(pts[j], pts[i]);
                let normal = unit(cross(edge, [0.0, 0.0, 1.0])).unwrap();
                surfaces.push(Some(Surface::Plane { point: pts[i], normal }));
                id
            };
            let (b0, b1, t0, t1) = (i as u32, j as u32, (n + i) as u32, (n + j) as u32);
            tris.push([b0, b1, t1]);
            tri_face.push(f);
            tris.push([b0, t1, t0]);
            tri_face.push(f);
        }
        let surf = BoundarySurface::new(&pts, &tris, &tri_face, &SurfaceOptions::default()).unwrap();
        let cuts = propose_cut_planes(&surf, &surfaces).unwrap();
        assert_eq!(cuts.len(), 2, "concave 90° fillet should propose x=12 and y=12: {cuts:?}");
        assert!((cuts[0].normal[1] - 1.0).abs() < 1e-12 && (cuts[0].point[1] - 12.0).abs() < 1e-9);
        assert!((cuts[1].normal[0] - 1.0).abs() < 1e-12 && (cuts[1].point[0] - 12.0).abs() < 1e-9);

        // A convex cylinder (full 360° shaft) must propose zero cuts.
        let cyl_n = 16;
        let cyl_poly: Vec<[f64; 2]> = (0..cyl_n)
            .map(|k| {
                let a = std::f64::consts::TAU * k as f64 / cyl_n as f64;
                [10.0 * a.cos(), 10.0 * a.sin()]
            })
            .collect();
        let mut c_pts = Vec::new();
        for &[x, y] in &cyl_poly {
            c_pts.push([x, y, 0.0]);
        }
        for &[x, y] in &cyl_poly {
            c_pts.push([x, y, 20.0]);
        }
        let mut c_tris = Vec::new();
        let mut c_tf = Vec::new();
        for k in 1..cyl_n - 1 {
            c_tris.push([0, (k + 1) as u32, k as u32]);
            c_tf.push(0);
            c_tris.push([cyl_n as u32, (cyl_n + k) as u32, (cyl_n + k + 1) as u32]);
            c_tf.push(1);
        }
        for i in 0..cyl_n {
            let j = (i + 1) % cyl_n;
            c_tris.push([i as u32, j as u32, (cyl_n + j) as u32]);
            c_tf.push(2);
            c_tris.push([i as u32, (cyl_n + j) as u32, (cyl_n + i) as u32]);
            c_tf.push(2);
        }
        let c_surfs = vec![
            Some(Surface::Plane { point: [0.0, 0.0, 0.0], normal: [0.0, 0.0, -1.0] }),
            Some(Surface::Plane { point: [0.0, 0.0, 20.0], normal: [0.0, 0.0, 1.0] }),
            Some(Surface::Cylinder { origin: [0.0, 0.0, 0.0], axis: [0.0, 0.0, 1.0], radius: 10.0 }),
        ];
        let c_surf = BoundarySurface::new(&c_pts, &c_tris, &c_tf, &SurfaceOptions::default()).unwrap();
        let c_cuts = propose_cut_planes(&c_surf, &c_surfs).unwrap();
        assert!(c_cuts.is_empty(), "convex cylinder must propose no cuts: {c_cuts:?}");
    }

    #[test]
    fn hollow_cylinder_bore_and_split_half_bore_propose_no_cut_planes() {
        // Watertight hollow tube: outer convex cylinder (R = 10) and inner concave bore (r = 5).
        // Tested both as a single 360° bore face and as two 180° half-bore faces (as CAD kernels
        // often split cylindrical bores along a seam).
        for split_bore in [false, true] {
            let n = 16usize;
            let (r_out, r_in, h) = (10.0, 5.0, 20.0);
            let mut pts = Vec::with_capacity(4 * n);
            for &z in &[0.0, h] {
                for &r in &[r_out, r_in] {
                    for k in 0..n {
                        let a = std::f64::consts::TAU * k as f64 / n as f64;
                        pts.push([r * a.cos(), r * a.sin(), z]);
                    }
                }
            }
            let idx = |ring: usize, k: usize| (ring * n + (k % n)) as u32;
            // rings: 0 = z=0 outer, 1 = z=0 inner, 2 = z=h outer, 3 = z=h inner.
            let mut tris = Vec::new();
            let mut tf = Vec::new();
            for k in 0..n {
                // Bottom annulus (face 0, normal -z).
                tris.push([idx(0, k), idx(1, k), idx(1, k + 1)]);
                tf.push(0);
                tris.push([idx(0, k), idx(1, k + 1), idx(0, k + 1)]);
                tf.push(0);
                // Top annulus (face 1, normal +z).
                tris.push([idx(2, k), idx(2, k + 1), idx(3, k + 1)]);
                tf.push(1);
                tris.push([idx(2, k), idx(3, k + 1), idx(3, k)]);
                tf.push(1);
                // Outer convex cylinder (face 2).
                tris.push([idx(0, k), idx(0, k + 1), idx(2, k + 1)]);
                tf.push(2);
                tris.push([idx(0, k), idx(2, k + 1), idx(2, k)]);
                tf.push(2);
                // Inner concave bore (face 3, or faces 3 and 4 when split at 180°).
                let bore_face = if split_bore && k >= n / 2 { 4 } else { 3 };
                tris.push([idx(1, k), idx(3, k + 1), idx(1, k + 1)]);
                tf.push(bore_face);
                tris.push([idx(1, k), idx(3, k), idx(3, k + 1)]);
                tf.push(bore_face);
            }
            let mut surfs = vec![
                Some(Surface::Plane { point: [0.0, 0.0, 0.0], normal: [0.0, 0.0, -1.0] }),
                Some(Surface::Plane { point: [0.0, 0.0, h], normal: [0.0, 0.0, 1.0] }),
                Some(Surface::Cylinder { origin: [0.0, 0.0, 0.0], axis: [0.0, 0.0, 1.0], radius: r_out }),
                Some(Surface::Cylinder { origin: [0.0, 0.0, 0.0], axis: [0.0, 0.0, 1.0], radius: r_in }),
            ];
            if split_bore {
                surfs.push(Some(Surface::Cylinder { origin: [0.0, 0.0, 0.0], axis: [0.0, 0.0, 1.0], radius: r_in }));
            }
            let surf = BoundarySurface::new(&pts, &tris, &tf, &SurfaceOptions::default()).unwrap();
            let brep = Brep::new(&surf, &surfs).unwrap();
            assert!(cylinder_is_concave(&brep, 3, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), "bore face must classify concave (split={split_bore})");
            assert!(!cylinder_is_concave(&brep, 2, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), "outer cylinder must classify convex");
            let cuts = propose_cut_planes(&surf, &surfs).unwrap();
            assert!(cuts.is_empty(), "bore (split={split_bore}) must not propose fillet cuts: {cuts:?}");
        }
    }
}
