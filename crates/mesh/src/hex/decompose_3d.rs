//! Automatic 3D decomposition of crossing and boolean bodies into conforming multi-block
//! hexahedral topologies.
//!
//! When no single structured method ([`super::layered`], [`super::sweep`], [`super::mapped`])
//! fits a body, this module recognises specific analytic intersection configurations in the
//! recovered B-rep and builds conforming multi-block topologies projected and elliptically
//! smoothed onto the exact surfaces and intersection curves via [`crate::project`]:
//!
//! - **Crossing equal-radius orthogonal cylinders** (4-way cross):
//!   cut along the exact diagonal miter planes where the cylindrical surfaces intersect, each arm
//!   meshed with a symmetrically split 8-block butterfly (O-grid) whose half-disks meet
//!   node-for-node across every miter plane. The singular points where the intersection ellipses
//!   cross lie on block vertices with 45° corners rather than folded faces.
//! - **Spherical boss on a planar face of a box/plate**: cut at the planar concave intersection
//!   loop into a 9-block plate (4 outer blocks surrounding a 5-block butterfly column under the
//!   circular imprint) joined conformingly across the circle to a 19-block cubed-sphere topology
//!   whose polar column carries the same 5-block butterfly. Four blocks meet around the circular
//!   concave neck so every element stays well-shaped even for shallow near-tangent immersions.
//!
//! Every candidate topology is projected, elliptically smoothed, scored by its certified minimum
//! and mean scaled Jacobian, and kept only when its minimum scaled Jacobian meets
//! [`DEFAULT_MIN_QUALITY`].
//!
//! ## Literature
//! - C. Ronchi, R. Iacono, P. S. Paolucci, *The "cubed sphere": a new method for the solution of
//!   partial differential equations in spherical geometry*, J. Comput. Phys. 124:93–114, 1996,
//!   DOI `10.1006/jcph.1996.0047` (inscribed-cube spherical O-grid polar angle `acos(1/√3)` and
//!   inner-cube scaling).
//! - J. F. Thompson, B. K. Soni, N. P. Weatherill (eds.), *Handbook of Grid Generation*, CRC
//!   Press, 1999, ch. 13 (multiblock O-grid / butterfly decompositions of circular cross-sections).
//! - W. J. Gordon, L. C. Thiel, *Transfinite mappings and their application to grid generation*,
//!   Applied Mathematics and Computation 10–11:171–233, 1982 (trivariate transfinite block
//!   interpolation via [`crate::project`]).
//! - J. R. Shewchuk, *Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric
//!   Predicates*, Discrete & Computational Geometry 18(3):305–363, 1997 (adaptive `orient3d` block
//!   orientation checks via [`super::decompose_common`]).

use super::decompose_common::{
    AXIS_TOL, BrepGeometry, block_face_for_quad, canonical_dir, face_centroid, orient_block, plane_axis_offset, refuse_edge_seeds,
};
use super::geom::{Surface, add, scale, unit};
use super::{Ctx, Raw};
use crate::message;
use crate::project::{DEFAULT_MIN_QUALITY, ProjectOptions, Topology, project_mesh_with_field};
use crate::vec3::{P, cross, dot, norm, sub};
use crate::{Error, Result};

/// Relative tolerance for comparing cylinder radii and axis coplanarity.
const REL_TOL: f64 = 1e-3; // unit-factors: relative to feature radius

/// Tie-breaking tolerance for comparing dimensionless scaled-Jacobian scores.
const QUALITY_TIE_TOL: f64 = 1e-9; // unit-factors: dimensionless scaled-Jacobian tie-breaker

/// Relative tolerance for merging coincident topology vertices and strict geometric bounds.
const MERGE_TOL: f64 = 1e-6; // unit-factors: dimensionless relative tolerance

/// Radial midpoint ratio (`1/2`) for a 5-block butterfly (O-grid) disk cross-section:
/// placing the inner square's corners at radius `R / 2` (half-width `R / (2√2) = 0.5 * (R / √2)`)
/// bisects the diagonal radius equally between the inner core and the surrounding O-grid ring
/// (Thompson, Soni & Weatherill, 1999, ch. 13).
const BUTTERFLY_INSET: f64 = 0.5;

/// One candidate 3D block decomposition before projection and scoring.
struct Candidate {
    label: String,
    topology: Topology,
    faces: Vec<(usize, u8, Vec<u32>)>,
    /// Minimum divisions `(block, dir, min_count)` passed as lower bounds to [`ProjectOptions`]
    /// for high-curvature edges (such as a narrow concave neck) whose chord bound is tighter than
    /// the adjacent surface turn, without coarsening finer automatic size-field counts.
    min_divisions: Vec<(usize, usize, usize)>,
    min_radius: f64,
    reference_point: P,
}

/// Try to decompose the body in `ctx` into conforming sweepable/mappable blocks and mesh it.
///
/// Candidates are generated deterministically, projected and smoothed via [`crate::project`],
/// scored by certified `(min_scaled_jacobian, mean_scaled_jacobian)`, and kept only when their
/// minimum scaled Jacobian meets [`DEFAULT_MIN_QUALITY`].
pub(super) fn mesh(ctx: &Ctx<'_>) -> Result<Raw> {
    refuse_edge_seeds(ctx, "automatic 3D decomposition")?;
    let geom = BrepGeometry::new(ctx)?;
    let mut candidates = Vec::new();
    if let Some(c) = build_cross_cylinders(ctx, &geom)? {
        candidates.push(c);
    }
    if let Some(c) = build_sphere_on_plate(ctx, &geom)? {
        candidates.push(c);
    }
    if candidates.is_empty() {
        return Err(Error::Unsupported("no automatic 3D decomposition fits this body".into()));
    }

    let proj_surface = geom.surface();
    let mut best: Option<(f64, f64, usize, Raw)> = None;
    let mut last_err: Option<Error> = None;

    for cand in candidates {
        fieldcraft_model::progress::check()?;
        let size = crate::size::checked_size(ctx.field, cand.reference_point)?;
        let max_arc_angle = if cand.min_radius > 0.0 && cand.min_radius.is_finite() {
            crate::size::chord_angle(cand.min_radius, ctx.opts.chordal_tolerance).min(super::max_curve_turn(ctx.opts.chordal_tolerance))
        } else {
            super::max_curve_turn(ctx.opts.chordal_tolerance)
        };
        let block_count = cand.topology.blocks.len();
        let options = ProjectOptions {
            size,
            max_arc_angle,
            min_divisions: cand.min_divisions,
            faces: cand.faces,
            max_elements: ctx.opts.max_elements,
            min_quality: DEFAULT_MIN_QUALITY,
            ..ProjectOptions::default()
        };
        match project_mesh_with_field(&cand.topology, proj_surface, &geom, &options, ctx.field) {
            Ok(projected) => {
                let min_sj = projected.report.min_scaled_jacobian;
                let mean_sj = projected.report.mean_scaled_jacobian;
                if min_sj >= DEFAULT_MIN_QUALITY {
                    let better = match &best {
                        None => true,
                        Some((b_min, b_mean, b_blocks, _)) => {
                            min_sj > *b_min + QUALITY_TIE_TOL
                                || ((min_sj - *b_min).abs() <= QUALITY_TIE_TOL
                                    && (mean_sj > *b_mean + QUALITY_TIE_TOL
                                        || ((mean_sj - *b_mean).abs() <= QUALITY_TIE_TOL && block_count < *b_blocks)))
                        }
                    };
                    if better {
                        let raw = Raw {
                            nodes: projected.nodes,
                            hexes: projected.hexes,
                            others: Vec::new(),
                            description: message![format!("3D decomposition: {} ({block_count} blocks)", cand.label)],
                            optimize_volume: true,
                            edge_mids: std::collections::HashMap::new(),
                        };
                        best = Some((min_sj, mean_sj, block_count, raw));
                    }
                }
            }
            Err(e) => {
                if super::stops_dispatch(&e) {
                    return Err(e);
                }
                last_err = Some(e);
            }
        }
    }

    if let Some((_, _, _, raw)) = best {
        Ok(raw)
    } else if let Some(e) = last_err {
        Err(e)
    } else {
        Err(Error::Unsupported("3D decomposition did not meet the minimum quality floor".into()))
    }
}

// ============================================================================
// Decomposer A: Crossing Equal-Radius Orthogonal Cylinders
// ============================================================================

/// A recognized coaxial group of cylindrical faces.
struct CylGroup {
    origin: P,
    axis: P,
    radius: f64,
    face_indices: Vec<usize>,
}

/// Recognize two orthogonal equal-radius intersecting cylinders (4-way cross) and build the
/// 32-block miter-plane multi-block topology.
fn build_cross_cylinders(ctx: &Ctx<'_>, geom: &BrepGeometry<'_>) -> Result<Option<Candidate>> {
    let mut groups: Vec<CylGroup> = Vec::new();
    let mut planar_indices: Vec<usize> = Vec::new();

    for (i, face) in ctx.brep.faces.iter().enumerate() {
        match face.snap {
            Some(Surface::Cylinder { origin, axis, radius }) => {
                if !(radius.is_finite() && radius > 0.0) || !origin.iter().all(|v| v.is_finite()) {
                    return Ok(None);
                }
                let Some(axis) = unit(axis) else { return Ok(None) };
                let axis = canonical_dir(axis);
                let mut matched = false;
                for g in &mut groups {
                    let parallel = dot(g.axis, axis).abs() > 1.0 - AXIS_TOL;
                    let same_r = (g.radius - radius).abs() <= MERGE_TOL * g.radius.max(radius);
                    let sep = norm(cross(sub(origin, g.origin), g.axis));
                    if parallel && same_r && sep <= REL_TOL * g.radius {
                        g.face_indices.push(i);
                        matched = true;
                        break;
                    }
                }
                if !matched {
                    if groups.len() == 2 {
                        return Ok(None);
                    }
                    groups.push(CylGroup { origin, axis, radius, face_indices: vec![i] });
                }
            }
            Some(Surface::Plane { .. }) | None if geom.plane(i).is_some() => {
                planar_indices.push(i);
            }
            _ => return Ok(None),
        }
    }

    if groups.len() != 2 || planar_indices.len() != 4 {
        return Ok(None);
    }
    // Order the two cylinder groups deterministically by canonical axis so the frame (u, v, w)
    // does not depend on B-rep face order.
    groups.sort_by(|a, b| a.axis[0].total_cmp(&b.axis[0]).then(a.axis[1].total_cmp(&b.axis[1])).then(a.axis[2].total_cmp(&b.axis[2])));
    let [g0, g1] = groups.as_slice() else {
        return Ok(None);
    };
    let radius = 0.5 * (g0.radius + g1.radius);
    if (g0.radius - g1.radius).abs() > MERGE_TOL * radius {
        return Ok(None);
    }
    if dot(g0.axis, g1.axis).abs() > AXIS_TOL {
        return Ok(None);
    }
    // Exact closest-point intersection O of the two cylinder axis lines, invariant to axial
    // origin shifts even when dot(d0, d1) is nonzero within AXIS_TOL.
    let d0 = g0.axis;
    let d1 = g1.axis;
    let b_dot = dot(d0, d1);
    let denom = 1.0 - b_dot * b_dot;
    if !(denom.is_finite() && denom > AXIS_TOL) {
        return Ok(None);
    }
    let delta = sub(g1.origin, g0.origin);
    let d0_delta = dot(delta, d0);
    let d1_delta = dot(delta, d1);
    let s0 = (d0_delta - b_dot * d1_delta) / denom;
    let s1 = (b_dot * d0_delta - d1_delta) / denom;
    let p0 = add(g0.origin, scale(d0, s0));
    let p1 = add(g1.origin, scale(d1, s1));
    let axis_dist = norm(sub(p1, p0));
    if axis_dist > REL_TOL * radius {
        return Ok(None);
    }
    let center = scale(add(p0, p1), 0.5);
    let u = d0;
    let v = unit(sub(d1, scale(u, dot(d1, u)))).ok_or_else(|| Error::Failed("degenerate cylinder axes".into()))?;
    let w = unit(cross(u, v)).ok_or_else(|| Error::Failed("degenerate cylinder frame".into()))?;

    // Match the 4 arm directions: 0 = +u, 1 = +v, 2 = -u, 3 = -v.
    let arm_dirs: [P; 4] = [u, v, scale(u, -1.0), scale(v, -1.0)];
    let mut cap_tags: [Option<u32>; 4] = [None; 4];
    let mut arm_lengths: [f64; 4] = [0.0; 4];
    for &fi in &planar_indices {
        let Some((pt, normal)) = geom.plane(fi) else { return Ok(None) };
        let Some(arm) = arm_dirs.iter().position(|&d| dot(normal, d) > 1.0 - AXIS_TOL) else {
            return Ok(None);
        };
        if cap_tags[arm].is_some() {
            return Ok(None);
        }
        let Some(len) = plane_axis_offset(center, arm_dirs[arm], pt, normal) else { return Ok(None) };
        if !(len > radius * (1.0 + REL_TOL)) {
            return Ok(None);
        }
        cap_tags[arm] = Some(fi as u32);
        arm_lengths[arm] = len;
    }
    let [Some(cap0), Some(cap1), Some(cap2), Some(cap3)] = cap_tags else {
        return Ok(None);
    };
    let cap_tags = [cap0, cap1, cap2, cap3];

    // Assign each cylindrical face to its arm by its centroid along the arm directions.
    let mut cyl_tags: [Vec<u32>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    for g in &groups {
        for &fi in &g.face_indices {
            let Some(face) = ctx.brep.faces.get(fi) else { return Ok(None) };
            let Some(c) = face_centroid(ctx, face) else { return Ok(None) };
            let rel = sub(c, center);
            let (cu, cv) = (dot(rel, u), dot(rel, v));
            let arm = if cu.abs() >= cv.abs() {
                if cu >= 0.0 { 0 } else { 2 }
            } else if cv >= 0.0 {
                1
            } else {
                3
            };
            cyl_tags[arm].push(fi as u32);
        }
    }
    for tags in &mut cyl_tags {
        tags.sort_unstable();
        tags.dedup();
    }
    if cyl_tags.iter().any(Vec::is_empty) {
        return Ok(None);
    }

    // Build the 32-block miter-plane topology (4 arms × 8 blocks per arm).
    // For each arm with axial unit vector `a`, transverse unit vector `b = w × a`, and vertical
    // `w`, the cross-section disk b² + z² <= R² is partitioned into 8 quads symmetric across b = 0:
    //   0: M_bot (0, -s)    1: M_br (+s, -s)    2: M_tr (+s, +s)    3: M_top (0, +s)
    //   4: M_bl (-s, -s)    5: M_tl (-s, +s)
    //   6: C_bot (0, -R)    7: C_br (+c, -c)    8: C_tr (+c, +c)    9: C_top (0, +R)
    //  10: C_bl (-c, -c)   11: C_tl (-c, +c)
    // where c = R / √2 and s = BUTTERFLY_INSET * c.
    let c = radius / 2.0_f64.sqrt();
    let s = BUTTERFLY_INSET * c;
    let pts_2d: [[f64; 2]; 12] = [
        [0.0, -s],      // 0: M_bot
        [s, -s],        // 1: M_br
        [s, s],         // 2: M_tr
        [0.0, s],       // 3: M_top
        [-s, -s],       // 4: M_bl
        [-s, s],        // 5: M_tl
        [0.0, -radius], // 6: C_bot
        [c, -c],        // 7: C_br
        [c, c],         // 8: C_tr
        [0.0, radius],  // 9: C_top
        [-c, -c],       // 10: C_bl
        [-c, c],        // 11: C_tl
    ];

    // 8 cross-section quads (CCW in (b, z)) and whether an edge (local 0..4) lies on the cylinder.
    let quads: [([usize; 4], Option<usize>); 8] = [
        ([0, 1, 2, 3], None),      // I_pos (inner right)
        ([4, 0, 3, 5], None),      // I_neg (inner left)
        ([1, 7, 8, 2], Some(1)),   // O_right: edge 7-8 on cylinder
        ([10, 4, 5, 11], Some(3)), // O_left:  edge 11-10 on cylinder
        ([3, 2, 8, 9], Some(2)),   // O_top_r: edge 8-9 on cylinder
        ([5, 3, 9, 11], Some(2)),  // O_top_l: edge 9-11 on cylinder
        ([6, 7, 1, 0], Some(0)),   // O_bot_r: edge 6-7 on cylinder
        ([10, 6, 0, 4], Some(0)),  // O_bot_l: edge 10-6 on cylinder
    ];

    let mut vertices: Vec<P> = Vec::with_capacity(4 * 24);
    let mut blocks: Vec<[u32; 8]> = Vec::with_capacity(32);
    // Store face bindings by vertex positions (before merge) via (block_idx, face_num, tags).
    // `Topology::merge` only renumbers vertices and keeps block indices and face numbers intact!
    let mut face_bindings: Vec<(usize, u8, Vec<u32>)> = Vec::new();

    for (arm, &a_dir) in arm_dirs.iter().enumerate() {
        let b_dir = cross(w, a_dir);
        let len = arm_lengths[arm];
        let base_v = vertices.len() as u32;
        // 12 vertices on the miter surface a = |b|, then 12 vertices on the end cap a = len.
        for &[b_val, z_val] in &pts_2d {
            let a_val = b_val.abs();
            vertices.push(add(center, add(add(scale(a_dir, a_val), scale(b_dir, b_val)), scale(w, z_val))));
        }
        for &[b_val, z_val] in &pts_2d {
            vertices.push(add(center, add(add(scale(a_dir, len), scale(b_dir, b_val)), scale(w, z_val))));
        }

        for &(q, cyl_edge) in &quads {
            let miter_quad = q.map(|k| base_v + k as u32);
            let cap_quad = q.map(|k| base_v + 12 + k as u32);
            let raw_block = [miter_quad[0], miter_quad[1], miter_quad[2], miter_quad[3], cap_quad[0], cap_quad[1], cap_quad[2], cap_quad[3]];
            let block = orient_block(&vertices, raw_block)?;
            let b_idx = blocks.len();
            blocks.push(block);

            // Bind end-cap face.
            if let Some(fnum) = block_face_for_quad(&block, cap_quad) {
                face_bindings.push((b_idx, fnum, vec![cap_tags[arm]]));
            }
            // Bind outer cylindrical face if this quad touches the cylinder boundary.
            if let Some(ei) = cyl_edge {
                let k0 = q[ei];
                let k1 = q[(ei + 1) % 4];
                let cyl_quad = [base_v + k0 as u32, base_v + k1 as u32, base_v + 12 + k1 as u32, base_v + 12 + k0 as u32];
                if let Some(fnum) = block_face_for_quad(&block, cyl_quad) {
                    face_bindings.push((b_idx, fnum, cyl_tags[arm].clone()));
                }
            }
        }
    }

    let mut topology = Topology { vertices, blocks };
    topology.merge(MERGE_TOL * radius);

    Ok(Some(Candidate {
        label: "crossing cylinders".into(),
        topology,
        faces: face_bindings,
        min_divisions: Vec::new(),
        min_radius: radius,
        reference_point: center,
    }))
}

// ============================================================================
// Decomposer B: Spherical Boss on Planar Face of a Rectangular Plate/Box
// ============================================================================

/// Recognize a spherical boss joined onto one planar face of a rectangular box/plate and build
/// the 28-block conforming topology (9-block plate + 19-block cubed sphere sharing a 5-block
/// butterfly interface at the circular concave neck).
fn build_sphere_on_plate(ctx: &Ctx<'_>, geom: &BrepGeometry<'_>) -> Result<Option<Candidate>> {
    let mut sphere_idx: Option<usize> = None;
    let mut planar_indices: Vec<usize> = Vec::new();

    for (i, face) in ctx.brep.faces.iter().enumerate() {
        match face.snap {
            Some(Surface::Sphere { .. }) => {
                if sphere_idx.is_some() {
                    return Ok(None);
                }
                sphere_idx = Some(i);
            }
            Some(Surface::Plane { .. }) | None if geom.plane(i).is_some() => {
                planar_indices.push(i);
            }
            _ => return Ok(None),
        }
    }

    let Some(si) = sphere_idx else { return Ok(None) };
    if planar_indices.len() != 6 {
        return Ok(None);
    }
    let Some(sphere_face) = ctx.brep.faces.get(si) else { return Ok(None) };
    let Some(Surface::Sphere { center: sphere_center, radius }) = sphere_face.snap else {
        return Ok(None);
    };
    if !(radius.is_finite() && radius > 0.0) || !sphere_center.iter().all(|v| v.is_finite()) {
        return Ok(None);
    }

    // Find the planar face adjacent to the spherical face (the top face of the plate).
    let mut top_idx: Option<usize> = None;
    for edge in &ctx.brep.edges {
        if edge.faces[0] == si && edge.faces[1] != si {
            top_idx = Some(edge.faces[1]);
            break;
        }
        if edge.faces[1] == si && edge.faces[0] != si {
            top_idx = Some(edge.faces[0]);
            break;
        }
    }
    let Some(top_i) = top_idx else { return Ok(None) };
    let Some((top_pt, top_normal)) = geom.plane(top_i) else { return Ok(None) };
    let w = top_normal;

    // Check sphere intersection with the top plane: |d_c| < R, protruding on +w side.
    let dc = dot(sub(sphere_center, top_pt), w);
    if !(dc.abs() < radius * (1.0 - MERGE_TOL)) {
        return Ok(None);
    }
    let rc = (radius * radius - dc * dc).sqrt();
    if !(rc > MERGE_TOL * radius) {
        return Ok(None);
    }
    // Verify the spherical face lies on the +w side (boss, not pocket).
    let Some(s_cent) = face_centroid(ctx, sphere_face) else { return Ok(None) };
    if dot(sub(s_cent, top_pt), w) <= 0.0 {
        return Ok(None);
    }

    // Classify the remaining 5 planar faces: 1 bottom face (-w) and 4 orthogonal side faces.
    let mut bot_i: Option<usize> = None;
    let mut side_indices: Vec<usize> = Vec::new();
    for &fi in &planar_indices {
        if fi == top_i {
            continue;
        }
        let Some((_, n)) = geom.plane(fi) else { return Ok(None) };
        if dot(n, w) < -(1.0 - AXIS_TOL) {
            if bot_i.is_some() {
                return Ok(None);
            }
            bot_i = Some(fi);
        } else if dot(n, w).abs() < AXIS_TOL {
            side_indices.push(fi);
        } else {
            return Ok(None);
        }
    }
    let Some(bot_i) = bot_i else { return Ok(None) };
    if side_indices.len() != 4 {
        return Ok(None);
    }

    // Build orthonormal frame (u, v, w) aligned with the box side faces, sorted deterministically
    // by canonicalized normal so the frame does not depend on B-rep face order.
    let side_key = |fi: usize| -> P { geom.plane(fi).map(|(_, n)| canonical_dir(n)).unwrap_or([0.0; 3]) };
    side_indices.sort_by(|&a, &b| {
        let (ka, kb) = (side_key(a), side_key(b));
        ka[0].total_cmp(&kb[0]).then(ka[1].total_cmp(&kb[1])).then(ka[2].total_cmp(&kb[2]))
    });
    let first_side_i = *side_indices.first().ok_or_else(|| Error::Failed("missing side face".into()))?;
    let first_side_n = geom.plane(first_side_i).map(|(_, n)| n).ok_or_else(|| Error::Failed("missing side face".into()))?;
    let u = canonical_dir(unit(sub(first_side_n, scale(w, dot(first_side_n, w)))).ok_or_else(|| Error::Failed("degenerate side normal".into()))?);
    let v = unit(cross(w, u)).ok_or_else(|| Error::Failed("degenerate plate frame".into()))?;

    // Circle center on the top plane.
    let origin = sub(sphere_center, scale(w, dc));

    // Match the 4 side faces to +u, -u, +v, -v and measure plate bounds relative to `origin`.
    let mut u_pos: Option<(u32, f64)> = None;
    let mut u_neg: Option<(u32, f64)> = None;
    let mut v_pos: Option<(u32, f64)> = None;
    let mut v_neg: Option<(u32, f64)> = None;
    for &fi in &side_indices {
        let Some((pt, n)) = geom.plane(fi) else { return Ok(None) };
        if dot(n, u) > 1.0 - AXIS_TOL {
            let Some(off) = plane_axis_offset(origin, u, pt, n) else { return Ok(None) };
            u_pos = Some((fi as u32, off));
        } else if dot(n, u) < -(1.0 - AXIS_TOL) {
            let Some(off) = plane_axis_offset(origin, u, pt, n) else { return Ok(None) };
            u_neg = Some((fi as u32, off));
        } else if dot(n, v) > 1.0 - AXIS_TOL {
            let Some(off) = plane_axis_offset(origin, v, pt, n) else { return Ok(None) };
            v_pos = Some((fi as u32, off));
        } else if dot(n, v) < -(1.0 - AXIS_TOL) {
            let Some(off) = plane_axis_offset(origin, v, pt, n) else { return Ok(None) };
            v_neg = Some((fi as u32, off));
        } else {
            return Ok(None);
        }
    }
    let (Some((tag_up, u_max)), Some((tag_un, u_min)), Some((tag_vp, v_max)), Some((tag_vn, v_min))) = (u_pos, u_neg, v_pos, v_neg) else {
        return Ok(None);
    };
    let Some((bot_pt, bot_n)) = geom.plane(bot_i) else { return Ok(None) };
    let Some(w_min) = plane_axis_offset(origin, w, bot_pt, bot_n) else { return Ok(None) };
    if !(w_min < -MERGE_TOL * radius) {
        return Ok(None);
    }
    // Circle must lie strictly inside the top rectangle.
    let margin = rc * (1.0 + REL_TOL);
    if !(u_min < -margin && u_max > margin && v_min < -margin && v_max > margin) {
        return Ok(None);
    }

    let tag_top = top_i as u32;
    let tag_bot = bot_i as u32;
    let tag_sph = si as u32;

    // Local-to-world coordinate helper.
    let pt3 = |x: f64, y: f64, z: f64| add(origin, add(add(scale(u, x), scale(v, y)), scale(w, z)));

    // ------------------------------------------------------------------------
    // Build the 28-block conforming topology:
    //
    // Cross-section rings at each level (indices 0..4 = inner square, 4..8 = middle/rim square,
    // 8..12 = outer boundary):
    //   Corners ordered CCW in (u, v): 0 = (-,-), 1 = (+,-), 2 = (+,+), 3 = (-,+).
    //
    // Levels:
    //   Plate bottom (z = w_min):
    //     pb_in[0..4]  at (±a, ±a, w_min)
    //     pb_rim[0..4] at (±c, ±c, w_min)
    //     pb_out[0..4] at (u_min/max, v_min/max, w_min)
    //   Plate top / neck (z = 0):
    //     pt_in[0..4]  at (±a, ±a, 0)
    //     pt_rim[0..4] at (±c, ±c, 0)           <-- on intersection circle r = rc, z = 0!
    //     pt_out[0..4] at (u_min/max, v_min/max, 0)
    //   Sphere inner cube bottom (z = z_lo):
    //     cb_in[0..4]  at (±s_in, ±s_in, z_lo)
    //     cb_out[0..4] at (±s_xy, ±s_xy, z_lo)
    //   Sphere inner cube top (z = z_hi):
    //     ct_in[0..4]  at (±s_in, ±s_in, z_hi)
    //     ct_out[0..4] at (±s_xy, ±s_xy, z_hi)
    //   Sphere top panel (on sphere):
    //     sp_in[0..4]  at (±s_top_in, ±s_top_in, z_top_in)  projected onto sphere
    //     sp_out[0..4] at (±s_top, ±s_top, z_top)           projected onto sphere
    // ------------------------------------------------------------------------
    let c = rc / 2.0_f64.sqrt();
    let a = BUTTERFLY_INSET * c;

    // Polar angle of the circular rim from +w, and of the cubed-sphere top panel: capped at the
    // inscribed-cube half-angle `acos(1/√3)` (Ronchi, Iacono & Paolucci 1996) and at `theta_rim / 2`
    // (polar-angle midpoint) for shallow caps so `0 < top_z < dc + radius` for every immersion.
    let theta_rim = libm::acos((-dc / radius).clamp(-1.0, 1.0));
    let theta_top = (0.5 * theta_rim).min(libm::acos(1.0 / 3.0_f64.sqrt()));
    let top_xy = radius * libm::sin(theta_top) / 2.0_f64.sqrt();
    let top_z = dc + radius * libm::cos(theta_top);
    let top_in_xy = BUTTERFLY_INSET * top_xy;

    // The spherical column has three axial block layers between the neck plane (`z = 0`,
    // half-width `c`) and the top panel (`z = top_z`, half-width `top_xy`): bottom column S_-z,
    // inner core C, and top column S_+z. Trisecting `[0, top_z]` places `cb` at `1/3` and `ct`
    // at `2/3` of the frustum height. Scaling the frustum's linear half-width `r_line(z)` by the
    // cubed-sphere inner-cube ratio `ctx.opts.sphere_cube_ratio` (validated in `(0, 1)`, default
    // `1/2`, Ronchi, Iacono & Paolucci 1996) keeps the inner core strictly homothetic inside the
    // outer frustum so every block corner is convex for all immersions `|dc| < radius`.
    let core_ratio = ctx.opts.sphere_cube_ratio;
    if !core_ratio.is_finite() || !(0.0..1.0).contains(&core_ratio) || core_ratio == 0.0 {
        return Err(Error::Invalid("sphere cube ratio must be finite and between zero and one".into()));
    }
    let z_lo = top_z / 3.0;
    let z_hi = (2.0 / 3.0) * top_z;
    let r_line = |t: f64| c + (top_xy - c) * t;
    let s_xy_lo = core_ratio * r_line(1.0 / 3.0);
    let s_xy_hi = core_ratio * r_line(2.0 / 3.0);
    let s_in_lo = BUTTERFLY_INSET * s_xy_lo;
    let s_in_hi = BUTTERFLY_INSET * s_xy_hi;

    // Top panel corners projected radially onto the sphere from sphere_center.
    let on_sphere = |x: f64, y: f64, z: f64| -> P {
        let p = pt3(x, y, z);
        let dir = unit(sub(p, sphere_center)).unwrap_or(w);
        add(sphere_center, scale(dir, radius))
    };

    let signs: [[f64; 2]; 4] = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
    let box_xy: [[f64; 2]; 4] = [[u_min, v_min], [u_max, v_min], [u_max, v_max], [u_min, v_max]];

    let mut vertices: Vec<P> = Vec::with_capacity(48);
    let mut add_ring = |pts: [P; 4]| -> [u32; 4] {
        let base = vertices.len() as u32;
        vertices.extend_from_slice(&pts);
        [base, base + 1, base + 2, base + 3]
    };

    let pb_in = add_ring(signs.map(|[sx, sy]| pt3(sx * a, sy * a, w_min)));
    let pb_rim = add_ring(signs.map(|[sx, sy]| pt3(sx * c, sy * c, w_min)));
    let pb_out = add_ring(box_xy.map(|[x, y]| pt3(x, y, w_min)));

    let pt_in = add_ring(signs.map(|[sx, sy]| pt3(sx * a, sy * a, 0.0)));
    let pt_rim = add_ring(signs.map(|[sx, sy]| pt3(sx * c, sy * c, 0.0)));
    let pt_out = add_ring(box_xy.map(|[x, y]| pt3(x, y, 0.0)));

    let cb_in = add_ring(signs.map(|[sx, sy]| pt3(sx * s_in_lo, sy * s_in_lo, z_lo)));
    let cb_out = add_ring(signs.map(|[sx, sy]| pt3(sx * s_xy_lo, sy * s_xy_lo, z_lo)));

    let ct_in = add_ring(signs.map(|[sx, sy]| pt3(sx * s_in_hi, sy * s_in_hi, z_hi)));
    let ct_out = add_ring(signs.map(|[sx, sy]| pt3(sx * s_xy_hi, sy * s_xy_hi, z_hi)));

    let sp_in = add_ring(signs.map(|[sx, sy]| on_sphere(sx * top_in_xy, sy * top_in_xy, top_z)));
    let sp_out = add_ring(signs.map(|[sx, sy]| on_sphere(sx * top_xy, sy * top_xy, top_z)));

    let mut blocks: Vec<[u32; 8]> = Vec::with_capacity(28);
    let mut face_bindings: Vec<(usize, u8, Vec<u32>)> = Vec::new();

    let mut push_block = |bot: [u32; 4], top: [u32; 4], bindings: &[([u32; 4], u32)]| -> Result<()> {
        let raw = [bot[0], bot[1], bot[2], bot[3], top[0], top[1], top[2], top[3]];
        let block = orient_block(&vertices, raw)?;
        let b_idx = blocks.len();
        blocks.push(block);
        for &(quad, tag) in bindings {
            if let Some(fnum) = block_face_for_quad(&block, quad) {
                face_bindings.push((b_idx, fnum, vec![tag]));
            }
        }
        Ok(())
    };

    // Helper: 4 radial quads between an inner ring `ir` and an outer ring `or`, indexed by side:
    // side 0 = -v (0->1), side 1 = +u (1->2), side 2 = +v (2->3), side 3 = -u (3->0).
    let radial_quad = |ir: [u32; 4], or: [u32; 4], s: usize| -> [u32; 4] {
        let n = (s + 1) % 4;
        [or[s], or[n], ir[n], ir[s]]
    };
    let side_tags = [tag_vn, tag_up, tag_vp, tag_un];

    // 1. Plate inner butterfly (5 blocks): bottom face on `tag_bot`.
    push_block(pb_in, pt_in, &[(pb_in, tag_bot)])?;
    for s in 0..4 {
        let bq = radial_quad(pb_in, pb_rim, s);
        let tq = radial_quad(pt_in, pt_rim, s);
        push_block(bq, tq, &[(bq, tag_bot)])?;
    }

    // 2. Plate outer ring (4 blocks): bottom on `tag_bot`, top on `tag_top`, outer side on `side_tags[s]`.
    for s in 0..4 {
        let n = (s + 1) % 4;
        let bq = radial_quad(pb_rim, pb_out, s);
        let tq = radial_quad(pt_rim, pt_out, s);
        let outer_side = [pb_out[s], pb_out[n], pt_out[n], pt_out[s]];
        push_block(bq, tq, &[(bq, tag_bot), (tq, tag_top), (outer_side, side_tags[s])])?;
    }

    // 3. Sphere bottom column S_-z (5 blocks): all interior (shared with plate, C, and equatorial blocks).
    push_block(pt_in, cb_in, &[])?;
    for s in 0..4 {
        let bq = radial_quad(pt_in, pt_rim, s);
        let tq = radial_quad(cb_in, cb_out, s);
        push_block(bq, tq, &[])?;
    }

    // 4. Sphere inner core C (5 blocks): all interior.
    push_block(cb_in, ct_in, &[])?;
    for s in 0..4 {
        let bq = radial_quad(cb_in, cb_out, s);
        let tq = radial_quad(ct_in, ct_out, s);
        push_block(bq, tq, &[])?;
    }

    // 5. Sphere top column S_+z (5 blocks): top faces on `tag_sph`.
    push_block(ct_in, sp_in, &[(sp_in, tag_sph)])?;
    for s in 0..4 {
        let bq = radial_quad(ct_in, ct_out, s);
        let tq = radial_quad(sp_in, sp_out, s);
        push_block(bq, tq, &[(tq, tag_sph)])?;
    }

    // 6. Sphere 4 equatorial blocks: outer face connects `pt_rim` -> `sp_out` on `tag_sph`,
    //    inner face connects `cb_out` -> `ct_out`, bottom connects `pt_rim` -> `cb_out`,
    //    top connects `ct_out` -> `sp_out`.
    for s in 0..4 {
        let n = (s + 1) % 4;
        let bot = [pt_rim[s], pt_rim[n], cb_out[n], cb_out[s]];
        let top = [sp_out[s], sp_out[n], ct_out[n], ct_out[s]];
        let outer = [pt_rim[s], pt_rim[n], sp_out[n], sp_out[s]];
        push_block(bot, top, &[(outer, tag_sph)])?;
    }

    // Enforce the neck circle's chordal tolerance as a lower bound on the butterfly's two
    // quarter-circle edge classes (block 0 dirs 0 and 1): for near-tangent necks (rc << R), the
    // sphere's normal turns at 1/R rather than 1/rc, while finer size-field counts are preserved.
    let neck_angle = crate::size::chord_angle(rc, ctx.opts.chordal_tolerance).min(super::max_curve_turn(ctx.opts.chordal_tolerance));
    let neck_divs = if neck_angle > 0.0 && neck_angle.is_finite() {
        let raw = (std::f64::consts::FRAC_PI_2 / neck_angle).ceil();
        if !(raw.is_finite() && raw <= crate::block::MAX_DIVISIONS as f64) {
            return Err(Error::Limit(format!(
                "neck chordal tolerance requires {raw:.0} divisions per quarter-circle; the limit is {}",
                crate::block::MAX_DIVISIONS
            )));
        }
        (raw as usize).max(1)
    } else if ctx.opts.chordal_tolerance > 0.0 {
        return Err(Error::Limit(format!(
            "neck chordal tolerance ({:.3e}) exceeds the division limit ({})",
            ctx.opts.chordal_tolerance,
            crate::block::MAX_DIVISIONS
        )));
    } else {
        1
    };
    let min_divisions = vec![(0, 0, neck_divs), (0, 1, neck_divs)];

    let topology = Topology { vertices, blocks };

    Ok(Some(Candidate {
        label: "spherical boss on plate".into(),
        topology,
        faces: face_bindings,
        min_divisions,
        min_radius: rc.min(radius),
        reference_point: origin,
    }))
}

#[cfg(test)]
mod tests {
    use super::super::brep::Brep;
    use super::super::geom::TriangleTree;
    use super::*;
    use crate::hex::{HexHints, HexMethod, HexOptions, hex_mesh};
    use crate::size::UniformSize;
    use crate::surface::BoundarySurface;
    use crate::surface::SurfaceOptions;

    fn unit_box_surface() -> BoundarySurface {
        let pts =
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]];
        let tris = [
            [0, 2, 1],
            [0, 3, 2], // -z
            [4, 5, 6],
            [4, 6, 7], // +z
            [0, 1, 5],
            [0, 5, 4], // -y
            [2, 3, 7],
            [2, 7, 6], // +y
            [0, 4, 7],
            [0, 7, 3], // -x
            [1, 2, 6],
            [1, 6, 5], // +x
        ];
        let faces = [0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5];
        BoundarySurface::new(&pts, &tris, &faces, &SurfaceOptions::default()).unwrap()
    }

    #[test]
    fn non_matching_box_returns_unsupported() {
        let s = unit_box_surface();
        let brep = Brep::new(&s, &[]).unwrap();
        let tree = TriangleTree::new(&s).unwrap();
        let field = UniformSize(0.5);
        let opts = HexOptions::default();
        let ctx = Ctx::new(&brep, &tree, &field, &opts).unwrap();
        let err = match mesh(&ctx) {
            Ok(_) => panic!("expected Unsupported for unit box"),
            Err(e) => e,
        };
        assert_eq!(err.kind(), Some(crate::Kind::Unsupported));
        // Explicit HexMethod::Decompose refuses a non-matching box with a clear reason.
        let decomp_err = hex_mesh(&s, &[], &field, &HexOptions { method: HexMethod::Decompose, ..opts.clone() }).unwrap_err();
        assert_eq!(decomp_err.kind(), Some(crate::Kind::Unsupported));
        assert!(decomp_err.to_string().contains("Decompose: no automatic 3D decomposition fits this body"), "{decomp_err}");
        // Box still meshes via extrude through top-level hex_mesh with Auto.
        let m = hex_mesh(&s, &[], &field, &opts).unwrap();
        assert_eq!(m.report.method, HexMethod::Extrude);
    }

    #[test]
    fn auto_does_not_silently_invoke_decompose_3d() {
        let field = UniformSize(0.9);
        let auto_opts = HexOptions { method: HexMethod::Auto, chordal_tolerance: 0.05, ..HexOptions::default() };

        let (cc_s, cc_faces) = cross_cylinders_surface([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0, [2.5; 4], 16);
        let cc_err = hex_mesh(&cc_s, &cc_faces, &field, &auto_opts).unwrap_err();
        assert_eq!(cc_err.kind(), Some(crate::Kind::Unsupported));
        assert!(!cc_err.to_string().contains("decompose"), "Auto should not try decompose_3d: {cc_err}");

        let (sp_s, sp_faces) =
            sphere_on_plate_surface([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [-2.5, 2.5, -2.5, 2.5, -1.0], 0.0, 1.0, 8, 4);
        let sp_err = hex_mesh(&sp_s, &sp_faces, &field, &auto_opts).unwrap_err();
        assert_eq!(sp_err.kind(), Some(crate::Kind::Unsupported));
        assert!(!sp_err.to_string().contains("decompose"), "Auto should not try decompose_3d: {sp_err}");
    }

    /// Build a watertight analytical crossing-cylinders B-rep (4 arms, arbitrary frame & lengths).
    fn cross_cylinders_surface(center: P, u: P, v: P, radius: f64, arm_lengths: [f64; 4], n_seg: usize) -> (BoundarySurface, Vec<Option<Surface>>) {
        let w = cross(u, v);
        let arm_dirs = [u, v, scale(u, -1.0), scale(v, -1.0)];
        let mut pts: Vec<P> = Vec::new();
        let mut tris: Vec<[u32; 3]> = Vec::new();
        let mut tri_face: Vec<u32> = Vec::new();
        let mut surfaces: Vec<Option<Surface>> = vec![None; 8];

        for (arm, &a_dir) in arm_dirs.iter().enumerate() {
            let b_dir = cross(w, a_dir);
            let len = arm_lengths[arm];
            let cyl_axis = if arm % 2 == 0 { u } else { v };
            surfaces[arm] = Some(Surface::Cylinder { origin: center, axis: cyl_axis, radius });
            let cap_center = add(center, scale(a_dir, len));
            surfaces[4 + arm] = Some(Surface::Plane { point: cap_center, normal: a_dir });

            let miter_base = pts.len() as u32;
            for j in 0..n_seg {
                let th = 2.0 * std::f64::consts::PI * (j as f64) / (n_seg as f64);
                let b = radius * th.cos();
                let z = radius * th.sin();
                let a = b.abs();
                pts.push(add(center, add(add(scale(a_dir, a), scale(b_dir, b)), scale(w, z))));
            }
            let cap_base = pts.len() as u32;
            for j in 0..n_seg {
                let th = 2.0 * std::f64::consts::PI * (j as f64) / (n_seg as f64);
                let b = radius * th.cos();
                let z = radius * th.sin();
                pts.push(add(center, add(add(scale(a_dir, len), scale(b_dir, b)), scale(w, z))));
            }
            let cap_mid = pts.len() as u32;
            pts.push(cap_center);

            for j in 0..n_seg {
                let jn = (j + 1) % n_seg;
                let (m0, m1) = (miter_base + j as u32, miter_base + jn as u32);
                let (c0, c1) = (cap_base + j as u32, cap_base + jn as u32);
                // Outward orientation on cylinder: (m0 -> m1 -> c1 -> c0) since tangent × a_dir = outward.
                tris.push([m0, c1, c0]);
                tri_face.push(arm as u32);
                tris.push([m0, m1, c1]);
                tri_face.push(arm as u32);
                // Outward orientation on cap (+a_dir): (cap_mid -> c0 -> c1) since b × w = a_dir.
                tris.push([cap_mid, c0, c1]);
                tri_face.push((4 + arm) as u32);
            }
        }
        let opts = SurfaceOptions { weld_distance: 1e-6 * radius, ..SurfaceOptions::default() };
        let surface = BoundarySurface::new(&pts, &tris, &tri_face, &opts).unwrap();
        (surface, surfaces)
    }

    /// Build a watertight analytical sphere-on-plate B-rep (arbitrary frame, box bounds, immersion `dc`).
    #[allow(clippy::too_many_arguments)]
    fn sphere_on_plate_surface(
        origin: P,
        u: P,
        v: P,
        w: P,
        bounds: [f64; 5], // [u_min, u_max, v_min, v_max, w_min]
        dc: f64,
        radius: f64,
        n_lat: usize,
        n_side: usize,
    ) -> (BoundarySurface, Vec<Option<Surface>>) {
        let [u_min, u_max, v_min, v_max, w_min] = bounds;
        let pt3 = |x: f64, y: f64, z: f64| add(origin, add(add(scale(u, x), scale(v, y)), scale(w, z)));
        let n_lon = 4 * n_side;
        let sphere_center = pt3(0.0, 0.0, dc);
        let theta_rim = (-dc / radius).clamp(-1.0, 1.0).acos();

        let mut pts: Vec<P> = Vec::new();
        let mut tris: Vec<[u32; 3]> = Vec::new();
        let mut tri_face: Vec<u32> = Vec::new();
        let surfaces: Vec<Option<Surface>> = vec![
            Some(Surface::Plane { point: origin, normal: w }),                            // 0: top
            Some(Surface::Plane { point: pt3(0.0, 0.0, w_min), normal: scale(w, -1.0) }), // 1: bottom
            Some(Surface::Plane { point: pt3(0.0, v_min, 0.0), normal: scale(v, -1.0) }), // 2: -v
            Some(Surface::Plane { point: pt3(u_max, 0.0, 0.0), normal: u }),              // 3: +u
            Some(Surface::Plane { point: pt3(0.0, v_max, 0.0), normal: v }),              // 4: +v
            Some(Surface::Plane { point: pt3(u_min, 0.0, 0.0), normal: scale(u, -1.0) }), // 5: -u
            Some(Surface::Sphere { center: sphere_center, radius }),                      // 6: sphere
        ];

        // 1. Spherical cap from north pole down to rim at z = 0.
        let pole = pts.len() as u32;
        pts.push(pt3(0.0, 0.0, dc + radius));
        let mut ring_bases = Vec::with_capacity(n_lat);
        for i in 1..=n_lat {
            let th = theta_rim * (i as f64) / (n_lat as f64);
            let r_ring = radius * th.sin();
            let z_ring = if i == n_lat { 0.0 } else { dc + radius * th.cos() };
            let base = pts.len() as u32;
            ring_bases.push(base);
            for j in 0..n_lon {
                // Start at -3π/4 (corner (-,-)) so indices align with the box perimeter!
                let phi = -3.0 * std::f64::consts::FRAC_PI_4 + 2.0 * std::f64::consts::PI * (j as f64) / (n_lon as f64);
                pts.push(pt3(r_ring * phi.cos(), r_ring * phi.sin(), z_ring));
            }
        }
        let first_ring = ring_bases[0];
        for j in 0..n_lon {
            let jn = (j + 1) % n_lon;
            tris.push([pole, first_ring + j as u32, first_ring + jn as u32]);
            tri_face.push(6);
        }
        for r in 0..n_lat - 1 {
            let b0 = ring_bases[r];
            let b1 = ring_bases[r + 1];
            for j in 0..n_lon {
                let jn = (j + 1) % n_lon;
                tris.push([b0 + j as u32, b1 + j as u32, b1 + jn as u32]);
                tri_face.push(6);
                tris.push([b0 + j as u32, b1 + jn as u32, b0 + jn as u32]);
                tri_face.push(6);
            }
        }
        let rim_ring = *ring_bases.last().unwrap();

        // 2. Box perimeter vertices at z = 0 (top) and z = w_min (bottom), ordered CCW starting at (-,-).
        let corners_xy = [[u_min, v_min], [u_max, v_min], [u_max, v_max], [u_min, v_max]];
        let mut perim_xy = Vec::with_capacity(n_lon);
        for side in 0..4 {
            let c0 = corners_xy[side];
            let c1 = corners_xy[(side + 1) % 4];
            for k in 0..n_side {
                let t = (k as f64) / (n_side as f64);
                perim_xy.push([c0[0] + t * (c1[0] - c0[0]), c0[1] + t * (c1[1] - c0[1])]);
            }
        }
        let top_perim = pts.len() as u32;
        for &[x, y] in &perim_xy {
            pts.push(pt3(x, y, 0.0));
        }
        let bot_perim = pts.len() as u32;
        for &[x, y] in &perim_xy {
            pts.push(pt3(x, y, w_min));
        }
        let bot_mid = pts.len() as u32;
        pts.push(pt3(0.5 * (u_min + u_max), 0.5 * (v_min + v_max), w_min));

        // Top annular face (+w).
        for j in 0..n_lon {
            let jn = (j + 1) % n_lon;
            tris.push([rim_ring + j as u32, top_perim + j as u32, top_perim + jn as u32]);
            tri_face.push(0);
            tris.push([rim_ring + j as u32, top_perim + jn as u32, rim_ring + jn as u32]);
            tri_face.push(0);
        }
        // Bottom face (-w).
        for j in 0..n_lon {
            let jn = (j + 1) % n_lon;
            tris.push([bot_mid, bot_perim + jn as u32, bot_perim + j as u32]);
            tri_face.push(1);
        }
        // 4 Side faces.
        for side in 0..4 {
            let face_id = (2 + side) as u32;
            for k in 0..n_side {
                let j = side * n_side + k;
                let jn = (j + 1) % n_lon;
                tris.push([bot_perim + j as u32, bot_perim + jn as u32, top_perim + jn as u32]);
                tri_face.push(face_id);
                tris.push([bot_perim + j as u32, top_perim + jn as u32, top_perim + j as u32]);
                tri_face.push(face_id);
            }
        }

        let opts = SurfaceOptions { weld_distance: 1e-6 * radius, ..SurfaceOptions::default() };
        let surface = BoundarySurface::new(&pts, &tris, &tri_face, &opts).unwrap();
        (surface, surfaces)
    }

    #[test]
    fn rotated_asymmetric_cross_cylinders_meshes_all_hex_deterministically() {
        // Non-axis-aligned, translated, asymmetric 4-way cross cylinders.
        let angle = 0.6_f64;
        let u = [angle.cos(), angle.sin(), 0.0];
        let v = [-angle.sin(), angle.cos(), 0.0];
        let (s, faces) = cross_cylinders_surface([1.5, -2.0, 0.75], u, v, 1.0, [2.5, 3.2, 2.2, 3.8], 32);
        let field = UniformSize(0.85);
        let opts = HexOptions { method: HexMethod::Decompose, chordal_tolerance: 0.05, ..HexOptions::default() };

        let m1 = hex_mesh(&s, &faces, &field, &opts).unwrap();
        let m2 = hex_mesh(&s, &faces, &field, &opts).unwrap();
        assert_eq!(m1.report.method, HexMethod::Decompose);
        assert!(m1.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY, "min SJ = {}", m1.report.min_scaled_jacobian);
        assert_eq!(m1.nodes, m2.nodes);
        assert_eq!(m1.connectivity, m2.connectivity);

        // Quadratic (Hex20) also passes the quality floor.
        let m20 = hex_mesh(&s, &faces, &field, &HexOptions { quadratic: true, ..opts }).unwrap();
        assert_eq!(m20.kind, fieldcraft_model::ElementKind::Hex20);
        assert!(m20.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY, "hex20 min SJ = {}", m20.report.min_scaled_jacobian);
    }

    #[test]
    fn off_center_and_varied_depth_sphere_on_plate_meshes_all_hex_deterministically() {
        // Test both a hemisphere (dc = 0.0) and a near-tangent boss (dc = 0.9 * R) off-center on a tilted plate.
        let angle = 0.4_f64;
        let u = [angle.cos(), angle.sin(), 0.0];
        let v = [-angle.sin(), angle.cos(), 0.0];
        let w = [0.0, 0.0, 1.0];
        for (dc, label) in [(0.0, "hemisphere"), (0.9, "near-tangent boss")] {
            let (s, faces) = sphere_on_plate_surface([0.5, -0.3, 0.2], u, v, w, [-2.5, 3.5, -3.0, 2.5, -1.0], dc, 1.0, 8, 4);
            let field = UniformSize(0.95);
            let opts = HexOptions { method: HexMethod::Decompose, chordal_tolerance: 0.05, ..HexOptions::default() };

            let m1 = hex_mesh(&s, &faces, &field, &opts).unwrap_or_else(|e| panic!("{label} failed: {e}"));
            let m2 = hex_mesh(&s, &faces, &field, &opts).unwrap();
            assert_eq!(m1.report.method, HexMethod::Decompose);
            assert!(m1.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY, "{label} min SJ = {}", m1.report.min_scaled_jacobian);
            assert_eq!(m1.nodes, m2.nodes);
            assert_eq!(m1.connectivity, m2.connectivity);
        }
    }

    #[test]
    fn edge_seeds_are_refused_on_recognized_body() {
        let (s, faces) = cross_cylinders_surface([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0, [2.5; 4], 16);
        let brep = Brep::new(&s, &faces).unwrap();
        let tree = TriangleTree::new(&s).unwrap();
        let field = UniformSize(0.85);
        assert!(!brep.edges.is_empty());
        let seed = crate::seeds::EdgeSeed {
            name: "cap-rim".into(),
            points: brep.edge_points(0, true),
            tolerance: 1e-4,
            count: 6,
            bias: None,
            constraint: fieldcraft_model::SeedConstraint::Exact,
        };
        let opts = HexOptions { seeds: vec![seed], ..HexOptions::default() };
        let ctx = Ctx::new(&brep, &tree, &field, &opts).unwrap();
        assert!(ctx.edge_seeds.iter().any(Option::is_some), "expected seed to match an edge");
        let err = match mesh(&ctx) {
            Ok(_) => panic!("expected Unsupported when edge seeds are present"),
            Err(e) => e,
        };
        assert_eq!(err.kind(), Some(crate::Kind::Unsupported));
        let text = err.to_string();
        assert!(text.contains("cap-rim (6 exact)"), "expected named seed in refusal, got: {text}");
    }

    #[test]
    fn recovered_planes_without_analytic_snap_still_decompose() {
        let field = UniformSize(0.9);
        let opts = HexOptions { method: HexMethod::Decompose, chordal_tolerance: 0.05, ..HexOptions::default() };

        // Crossing cylinders with planar end-cap metadata omitted (Face::snap = None) AND one
        // cap given a mismatched claimed analytic plane at x = 10.0 while its triangles sit at
        // x = 2.5 (Brep::new clears snap = None but retains Face::plane). The decomposer must fit
        // the plane from the cap's own vertices and keep all nodes within x <= 2.5.
        let (cc_s, mut cc_faces) = cross_cylinders_surface([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0, [2.5; 4], 16);
        cc_faces[4] = Some(Surface::Plane { point: [10.0, 0.0, 0.0], normal: [1.0, 0.0, 0.0] });
        for slot in &mut cc_faces[5..8] {
            *slot = None;
        }
        let cc_mesh = hex_mesh(&cc_s, &cc_faces, &field, &opts).unwrap();
        assert_eq!(cc_mesh.report.method, HexMethod::Decompose);
        assert!(cc_mesh.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY);
        let max_x = cc_mesh.nodes.iter().map(|p| p[0]).fold(f64::NEG_INFINITY, f64::max);
        assert!((max_x - 2.5).abs() < 1e-4, "cap projected onto stale claimed plane instead of vertex plane: max_x = {max_x}");

        // Sphere-on-plate with all 6 planar box faces omitted from analytic metadata.
        let (sp_s, mut sp_faces) =
            sphere_on_plate_surface([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [-2.5, 2.5, -2.5, 2.5, -1.0], 0.0, 1.0, 8, 4);
        for slot in &mut sp_faces[0..6] {
            *slot = None;
        }
        let sp_mesh = hex_mesh(&sp_s, &sp_faces, &field, &opts).unwrap();
        assert_eq!(sp_mesh.report.method, HexMethod::Decompose);
        assert!(sp_mesh.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY);

        // Sparse hostile face tag (`u32::MAX`) with `snap = None` must be remapped to dense
        // local indices before projection (never OOMing on `max_tag + 1`) and preserve the
        // original `u32::MAX` tag in the finished mesh boundary.
        let sparse_tri_face: Vec<u32> = cc_s.tri_face().iter().map(|&t| if t == 4 { u32::MAX } else { t }).collect();
        let sparse_s = BoundarySurface::new(cc_s.points(), cc_s.triangles(), &sparse_tri_face, &SurfaceOptions::default()).unwrap();
        let sparse_mesh = hex_mesh(&sparse_s, &cc_faces[..4], &field, &opts).unwrap();
        assert_eq!(sparse_mesh.report.method, HexMethod::Decompose);
        assert!(sparse_mesh.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY);
        assert!(sparse_mesh.boundary.iter().any(|bf| bf.brep_face == u32::MAX));
    }

    #[test]
    fn plane_axis_offset_is_reference_point_invariant_and_sparse_remap_preserves_mesh() {
        // Two different reference points on the same slightly tilted plane x + 0.001*y = 2.5
        // must produce the exact same intersection offset along +X.
        let n = unit([1.0, 0.001, 0.0]).unwrap();
        let d1 = plane_axis_offset([0.0; 3], [1.0, 0.0, 0.0], [2.5, 0.0, 0.0], n).unwrap();
        let d2 = plane_axis_offset([0.0; 3], [1.0, 0.0, 0.0], [0.5, 2000.0, 0.0], n).unwrap();
        assert!((d1 - 2.5).abs() < 1e-12 && (d2 - 2.5).abs() < 1e-12 && (d1 - d2).abs() < 1e-12, "d1={d1}, d2={d2}");

        // Remapping sparse face tags via BrepGeometry must preserve vertices, triangles, and
        // feature edges verbatim without re-welding.
        let (cc_s, cc_faces) = cross_cylinders_surface([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0, [2.5; 4], 16);
        let sparse_s = cc_s.with_remapped_face_tags(|t| if t == 4 { u32::MAX } else { t });
        let brep = Brep::new(&sparse_s, &cc_faces[..4]).unwrap();
        let tree = TriangleTree::new(&sparse_s).unwrap();
        let field = UniformSize(0.9);
        let opts = HexOptions::default();
        let ctx = Ctx::new(&brep, &tree, &field, &opts).unwrap();
        let geom = BrepGeometry::new(&ctx).unwrap();
        let dense = geom.surface();
        assert_eq!(dense.points(), sparse_s.points());
        assert_eq!(dense.triangles(), sparse_s.triangles());
        assert_eq!(dense.feature_edges(), sparse_s.feature_edges());
    }

    #[test]
    fn a_held_source_or_target_face_is_refused() {
        let (s, faces) = cross_cylinders_surface([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0, [2.5; 4], 16);
        for hints in [HexHints { source: Some(4), ..HexHints::default() }, HexHints { target: Some(5), ..HexHints::default() }] {
            let opts = HexOptions { method: HexMethod::Decompose, hints, ..HexOptions::default() };
            let e = hex_mesh(&s, &faces, &UniformSize(0.9), &opts).unwrap_err().to_string();
            assert!(e.contains("Decompose: it takes no source or target face"), "{e}");
        }
    }

    #[test]
    fn extreme_neck_chordal_tolerance_returns_limit_error() {
        let (s, faces) =
            sphere_on_plate_surface([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [-2.5, 2.5, -2.5, 2.5, -1.0], 0.9, 1.0, 8, 4);
        for tol in [1e-12, f64::from_bits(1)] {
            let opts = HexOptions { method: HexMethod::Decompose, chordal_tolerance: tol, ..HexOptions::default() };
            let err = hex_mesh(&s, &faces, &UniformSize(1.0), &opts).unwrap_err();
            assert_eq!(err.kind(), Some(crate::Kind::Limit), "expected Error::Limit for chordal_tolerance={tol:e}, got: {err}");
        }
    }

    #[test]
    fn neck_min_divisions_enforces_chord_without_coarsening_graded_field() {
        /// Size field coarse at the neck center (`10.0`) and fine along outer plate edges (`0.6`).
        struct GradedPlateField;
        impl crate::size::SizeField for GradedPlateField {
            fn size(&self, p: [f64; 3]) -> f64 {
                if p[0].abs() > 1.5 || p[1].abs() > 1.5 { 0.6 } else { 10.0 }
            }
        }

        // Shallow near-tangent boss (dc = 0.9, R = 1.0, rc ≈ 0.436).
        let (s, faces) =
            sphere_on_plate_surface([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [-2.5, 2.5, -2.5, 2.5, -1.0], 0.9, 1.0, 8, 4);
        let rc = (1.0_f64 - 0.81).sqrt();
        let tol = 0.02;
        let opts = HexOptions { method: HexMethod::Decompose, chordal_tolerance: tol, ..HexOptions::default() };

        // 1. Coarse uniform size field: neck chordal tolerance must still subdivide the neck rim
        //    to at least `neck_divs` per quarter-circle (4 * neck_divs distinct rim nodes).
        let coarse = hex_mesh(&s, &faces, &UniformSize(10.0), &opts).unwrap();
        assert_eq!(coarse.report.method, HexMethod::Decompose);
        assert!(coarse.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY);
        let neck_angle = crate::size::chord_angle(rc, tol).min(crate::hex::max_curve_turn(tol));
        let neck_divs = (std::f64::consts::FRAC_PI_2 / neck_angle).ceil().max(1.0) as usize;
        let rim_nodes = coarse.nodes.iter().filter(|p| p[2].abs() < 1e-3 && ((p[0] * p[0] + p[1] * p[1]).sqrt() - rc).abs() < 1e-2).count();
        assert!(rim_nodes >= 4 * neck_divs, "expected at least {} neck rim nodes, got {rim_nodes}", 4 * neck_divs);

        // 2. Spatially varying size field (coarse at neck, fine on outer plate): min_divisions
        //    must act as a lower bound only and must NOT coarsen the outer plate's refinement.
        let graded = hex_mesh(&s, &faces, &GradedPlateField, &opts).unwrap();
        assert_eq!(graded.report.method, HexMethod::Decompose);
        assert!(graded.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY);
        assert!(
            graded.element_count() > coarse.element_count(),
            "graded field ({} elements) should not be coarsened down to coarse uniform ({} elements)",
            graded.element_count(),
            coarse.element_count()
        );
    }

    #[test]
    fn hostile_and_non_matching_geometries_are_rejected_without_panicking() {
        let field = UniformSize(0.6);
        let opts = HexOptions::default();

        // 1. Cross-cylinders with hostile radii (0, -1, NaN, inf), unequal radii, or non-orthogonal axes.
        let (base_s, base_faces) = cross_cylinders_surface([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0, [2.5; 4], 16);
        for bad_r in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let mut faces = base_faces.clone();
            faces[0] = Some(Surface::Cylinder { origin: [0.0; 3], axis: [1.0, 0.0, 0.0], radius: bad_r });
            let brep = Brep::new(&base_s, &faces).unwrap();
            let tree = TriangleTree::new(&base_s).unwrap();
            let ctx = Ctx::new(&brep, &tree, &field, &opts).unwrap();
            assert!(mesh(&ctx).is_err(), "bad cylinder radius {bad_r} should be rejected");
        }
        // Unequal cylinder radii: both a large difference (1.5) and a near-equal delta (1.000002)
        // that exceeds MERGE_TOL while remaining within Brep::new's surface verification tolerance,
        // confirming both cylinder groups retain Face::snap and build_cross_cylinders rejects them.
        for (other_r, expect_snap) in [(1.5, false), (1.000_002, true)] {
            let mut faces = base_faces.clone();
            faces[1] = Some(Surface::Cylinder { origin: [0.0; 3], axis: [0.0, 1.0, 0.0], radius: other_r });
            faces[3] = Some(Surface::Cylinder { origin: [0.0; 3], axis: [0.0, 1.0, 0.0], radius: other_r });
            let brep = Brep::new(&base_s, &faces).unwrap();
            if expect_snap {
                let cyl_snaps = brep.faces.iter().filter(|f| matches!(f.snap, Some(Surface::Cylinder { .. }))).count();
                assert_eq!(cyl_snaps, 4, "expected all 4 cylinder faces to retain verified snap for r={other_r}");
            }
            let tree = TriangleTree::new(&base_s).unwrap();
            let ctx = Ctx::new(&brep, &tree, &field, &opts).unwrap();
            assert!(mesh(&ctx).is_err(), "unequal cylinder radius {other_r} should be rejected");
        }
        // Non-orthogonal cylinders (60 degrees).
        {
            let mut faces = base_faces.clone();
            let tilted = [0.5, 3.0_f64.sqrt() * 0.5, 0.0];
            faces[1] = Some(Surface::Cylinder { origin: [0.0; 3], axis: tilted, radius: 1.0 });
            faces[3] = Some(Surface::Cylinder { origin: [0.0; 3], axis: tilted, radius: 1.0 });
            let brep = Brep::new(&base_s, &faces).unwrap();
            let tree = TriangleTree::new(&base_s).unwrap();
            let ctx = Ctx::new(&brep, &tree, &field, &opts).unwrap();
            assert!(mesh(&ctx).is_err(), "non-orthogonal cylinders should be rejected");
        }

        // 2. Sphere-on-plate with hostile radius, pocket instead of boss, and overhanging sphere.
        let (sp_s, sp_faces) =
            sphere_on_plate_surface([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [-2.5, 2.5, -2.5, 2.5, -1.0], 0.0, 1.0, 6, 4);
        for bad_r in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let mut faces = sp_faces.clone();
            faces[6] = Some(Surface::Sphere { center: [0.0; 3], radius: bad_r });
            let brep = Brep::new(&sp_s, &faces).unwrap();
            let tree = TriangleTree::new(&sp_s).unwrap();
            let ctx = Ctx::new(&brep, &tree, &field, &opts).unwrap();
            assert!(mesh(&ctx).is_err(), "bad sphere radius {bad_r} should be rejected");
        }
        // Plate margin check: a verified unit hemisphere on a plate with half-width 1.0005 fits
        // inside the plate while failing the 1.001 margin, whereas half-width 1.002 is accepted.
        for (half_w, expect_some) in [(1.0005, false), (1.002, true)] {
            let (ms, mfaces) = sphere_on_plate_surface(
                [0.0; 3],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
                [-half_w, half_w, -half_w, half_w, -1.0],
                0.0,
                1.0,
                6,
                4,
            );
            let brep = Brep::new(&ms, &mfaces).unwrap();
            assert!(
                brep.faces.iter().any(|f| matches!(f.snap, Some(Surface::Sphere { .. }))),
                "expected sphere face to retain verified snap for half_w={half_w}"
            );
            let tree = TriangleTree::new(&ms).unwrap();
            let ctx = Ctx::new(&brep, &tree, &field, &opts).unwrap();
            let geom = BrepGeometry::new(&ctx).unwrap();
            let cand = build_sphere_on_plate(&ctx, &geom).unwrap();
            assert_eq!(cand.is_some(), expect_some, "unexpected plate-margin result for half_w={half_w}");
        }
        // Real watertight spherical pocket (hemisphere reflected below z = 0 inside a deep plate,
        // rim and top plane unchanged so dc = 0 passes the intersection check and rejection
        // happens specifically at the boss-vs-pocket centroid check). Reflecting z -> -z keeps
        // rim-edge orientation compatible with the top face while pointing pocket normals outward.
        {
            let (boss_s, pocket_faces) =
                sphere_on_plate_surface([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [-2.5, 2.5, -2.5, 2.5, -2.5], 0.0, 1.0, 6, 4);
            let mut pocket_pts: Vec<P> = boss_s.points().to_vec();
            let pocket_tris: Vec<[u32; 3]> = boss_s.triangles().to_vec();
            let pocket_tri_face: Vec<u32> = boss_s.tri_face().to_vec();
            for p in &mut pocket_pts {
                if p[2] > 0.0 {
                    p[2] = -p[2];
                }
            }
            let pocket_s = BoundarySurface::new(&pocket_pts, &pocket_tris, &pocket_tri_face, &SurfaceOptions::default()).unwrap();
            let brep = Brep::new(&pocket_s, &pocket_faces).unwrap();
            let tree = TriangleTree::new(&pocket_s).unwrap();
            let ctx = Ctx::new(&brep, &tree, &field, &opts).unwrap();
            // Confirm the pocket passes dc/rc checks and is rejected because its centroid is below z = 0.
            let sph_face = brep.faces.iter().find(|f| matches!(f.snap, Some(Surface::Sphere { .. }))).unwrap();
            assert!(face_centroid(&ctx, sph_face).unwrap()[2] < 0.0);
            assert!(mesh(&ctx).is_err(), "real spherical pocket should be rejected");
        }
    }
}
