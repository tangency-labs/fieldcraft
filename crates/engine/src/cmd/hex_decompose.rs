//! Automatic 3D concave-edge and fillet-axis hexahedral volume decomposition fallback for
//! `mesh.hex.generate`.
//!
//! When single-body structured hex meshing (`extrude`, `sweep`, `revolve`, `mapped`, and analytic
//! `decompose_3d`) refuses a body under `method: "auto"` or `"decompose"` with no caller-held
//! sweep constraints or edge seeds, this module:
//!
//! 1. Proposes interior cut planes along concave planar dihedral edges and concave cylindrical
//!    fillet axes via [`fieldcraft_mesh::hex::propose_cut_planes`] (Lu, Gadh & Tautges, CAD
//!    33(3):221–232, 2001).
//! 2. Transiently partitions a copy of the [`Shape`] in memory via
//!    [`fieldcraft_geometry::partition::partition_shape`] — never mutating the session's model
//!    datums, partitions, ties, or open design.
//! 3. Meshes the partitioned cells conformingly into all-hexahedral elements (`Hex8` or `Hex20`),
//!    reconciling shared-edge division counts across cells, verifying node-for-node conformity
//!    across every internal cut face, and running the certified validity gate.
//! 4. Scores candidate cut subsets by certified minimum scaled Jacobian (requiring
//!    `>= DEFAULT_MIN_QUALITY`, breaking ties by fewer cuts), tags outer boundary quads with the
//!    original body's B-rep faces, and returns a single [`HexMesh`].

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_geometry::partition::partition_shape;
use fieldcraft_geometry::{Cut, Shape};
use fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE;
use fieldcraft_mesh::hex::{
    BoundaryFace, Cell, CutPlane, HexMesh, HexMethod, HexOptions, HexReport, MAX_CELLS, MAX_EXHAUSTIVE_CUTS, SweepElements, hex_mesh,
    hex_mesh_swept_cells, propose_cut_planes, verify_hex_mesh,
};
use fieldcraft_mesh::message;
use fieldcraft_mesh::project::DEFAULT_MIN_QUALITY;
use fieldcraft_mesh::quality::VOLUME_TOLERANCE;
use fieldcraft_mesh::seeds::{EdgeSeed, distance_to};
use fieldcraft_mesh::surface::BoundarySurface;
use fieldcraft_mesh::tet::geometry::closest_on_triangle;
use fieldcraft_model::{ElementKind, SeedConstraint};
use serde_json::Value;

use super::cells::interfaces::COINCIDENT;
use super::hex::{Input, hex_surface, number, shape_input, shared_seeds};
use super::sizes::{DEFAULT_RELATIVE_SIZE, Sizing};
use crate::{EngineError, Result};

/// Tie-breaking tolerance for comparing dimensionless scaled-Jacobian scores, matching
/// `fieldcraft_mesh::hex::decompose_3d`.
const QUALITY_TIE_TOL: f64 = 1e-9; // unit-factors: dimensionless scaled-Jacobian tie-breaker

/// Maximum shared-edge division reconciliation passes when cells raise free shared-edge counts
/// (e.g. an O-grid around a hole raising a shared edge's count above a plain neighboring block).
const MAX_RECONCILE_PASSES: usize = 2;

/// Whether a single-body `hex_body` failure is eligible for concave-edge / fillet-axis
/// decomposition fallback.
pub(super) fn eligible(err: &EngineError, method: HexMethod, b: &Input) -> bool {
    if !matches!(method, HexMethod::Auto | HexMethod::Decompose) || err.is_cancelled() {
        return false;
    }
    if !is_mesh_refusal(err) {
        return false;
    }
    let hints = &b.hints;
    let held = hints.source.is_some()
        || hints.target.is_some()
        || hints.direction.is_some()
        || hints.axis.is_some()
        || hints.layers.is_some()
        || hints.bias.is_some()
        || hints.segments.is_some();
    !held && b.seeds.is_empty()
}

fn is_mesh_refusal(e: &EngineError) -> bool {
    match e {
        EngineError::Context { source, .. } => is_mesh_refusal(source),
        EngineError::Mesh(me) => matches!(me.kind(), Some(fieldcraft_mesh::Kind::Unsupported | fieldcraft_mesh::Kind::Failed)),
        _ => false,
    }
}

/// Attempt to decompose `shape` along its concave edges and concave fillet axes and mesh it into a
/// single conforming all-hex [`HexMesh`] with boundary faces tagged on the original body's faces.
///
/// Returns `Ok(None)` when no candidate cut subset yields a valid conforming all-hex mesh meeting
/// [`DEFAULT_MIN_QUALITY`].
pub(super) fn try_decompose_by_cuts(
    p: &Value,
    shape: &Shape,
    b: &Input,
    quadratic: bool,
    size: Option<f64>,
    sizing: &Sizing,
) -> Result<Option<HexMesh>> {
    if !(b.diagonal > 0.0 && b.diagonal.is_finite()) {
        return Ok(None);
    }
    let surface_options = super::mesh::surface_options(p, &b.mesh)?;
    let surface = match hex_surface(&surface_options, b) {
        Ok(s) => s,
        Err(fieldcraft_mesh::Error::Model(fieldcraft_model::Error::Cancelled)) => {
            return Err(EngineError::Model(fieldcraft_model::Error::Cancelled));
        }
        Err(_) => return Ok(None),
    };
    let candidates = match propose_cut_planes(&surface, &b.surfaces) {
        Ok(c) if !c.is_empty() => c,
        Ok(_) => return Ok(None),
        Err(fieldcraft_mesh::Error::Model(fieldcraft_model::Error::Cancelled)) => {
            return Err(EngineError::Model(fieldcraft_model::Error::Cancelled));
        }
        Err(_) => return Ok(None),
    };

    let h = sizing.body_size(&b.name, size.unwrap_or(DEFAULT_RELATIVE_SIZE * b.diagonal));
    let tolerance = number(p, "tolerance")?.unwrap_or(DEFAULT_RELATIVE_TOLERANCE * b.diagonal);
    let cell_sizing = sizing.joint(&[b.name.as_str()]);
    let orig_surface_volume = surface.volume().abs();

    // Score candidate subsets with linear Hex8 at no finer than the default size so subset search
    // stays fast even when the caller requests a fine quadratic mesh.
    let score_h = h.max(DEFAULT_RELATIVE_SIZE * b.diagonal);
    let need_remesh = quadratic || (score_h - h).abs() > f64::EPSILON * h.max(1.0);

    let eval = |cuts: &[CutPlane], target_h: f64, target_quadratic: bool| -> Result<Option<HexMesh>> {
        evaluate_subset(p, shape, &surface, b.diagonal, orig_surface_volume, cuts, target_h, tolerance, target_quadratic, &cell_sizing)
    };

    if candidates.len() <= MAX_EXHAUSTIVE_CUTS {
        let mut masks: Vec<u32> = (1u32..(1u32 << candidates.len())).collect();
        masks.sort_by_key(|m| (m.count_ones(), *m));

        let mut best: Option<(f64, usize, Vec<CutPlane>, HexMesh)> = None;
        for mask in masks {
            fieldcraft_model::progress::check()?;
            let subset: Vec<CutPlane> = candidates.iter().enumerate().filter(|(i, _)| (mask & (1u32 << i)) != 0).map(|(_, &c)| c).collect();
            let Some(mesh) = eval(&subset, score_h, false)? else {
                continue;
            };
            let min_sj = mesh.report.min_scaled_jacobian;
            if min_sj < DEFAULT_MIN_QUALITY {
                continue;
            }
            let better = match &best {
                None => true,
                Some((b_sj, b_cuts, _, _)) => {
                    min_sj > *b_sj + QUALITY_TIE_TOL || ((min_sj - *b_sj).abs() <= QUALITY_TIE_TOL && subset.len() < *b_cuts)
                }
            };
            if better {
                best = Some((min_sj, subset.len(), subset, mesh));
            }
        }
        let Some((_, _, best_cuts, best_mesh)) = best else {
            return Ok(None);
        };
        if !need_remesh {
            return Ok(Some(best_mesh));
        }
        return eval(&best_cuts, h, quadratic);
    }

    // Beyond MAX_EXHAUSTIVE_CUTS: apply all proposed cuts sequentially (skipping any single cut
    // that fails in the kernel) and evaluate at the requested size and order.
    let mut active_cuts = Vec::new();
    let mut current_cells = vec![shape.clone()];
    for (i, &cp) in candidates.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        let cut = Cut { name: format!("auto_cut_{i}"), point: cp.point, normal: cp.normal, bodies: Vec::new() };
        let mut next = Vec::with_capacity(current_cells.len() + 1);
        let mut ok = true;
        for cell in &current_cells {
            match partition_shape(cell, std::slice::from_ref(&cut)) {
                Ok(parts) => next.extend(parts),
                Err(fieldcraft_geometry::Error::Model(fieldcraft_model::Error::Cancelled)) => {
                    return Err(EngineError::Model(fieldcraft_model::Error::Cancelled));
                }
                Err(_) => {
                    ok = false;
                    break;
                }
            }
            if next.len() > MAX_CELLS {
                ok = false;
                break;
            }
        }
        if ok && next.len() > current_cells.len() {
            current_cells = next;
            active_cuts.push(cp);
        }
    }
    if current_cells.len() < 2 {
        return Ok(None);
    }
    eval(&active_cuts, h, quadratic)
}

/// Closest triangle on `orig_surface` to point `q` within `max_dist`, returning its original
/// B-rep face tag (`tri_face`) and Euclidean distance to the triangle.
fn orig_face_at(orig_surface: &BoundarySurface, q: [f64; 3], max_dist: f64) -> Option<(u32, f64)> {
    let pts = orig_surface.points();
    let tris = orig_surface.triangles();
    let tri_face = orig_surface.tri_face();
    let max_d2 = max_dist * max_dist;
    let mut best: Option<(f64, u32)> = None;
    for (t_idx, tri) in tris.iter().enumerate() {
        let (Some(&a), Some(&b), Some(&c)) = (pts.get(tri[0] as usize), pts.get(tri[1] as usize), pts.get(tri[2] as usize)) else {
            continue;
        };
        // Fast AABB reject.
        if (q[0] < a[0].min(b[0]).min(c[0]) - max_dist || q[0] > a[0].max(b[0]).max(c[0]) + max_dist)
            || (q[1] < a[1].min(b[1]).min(c[1]) - max_dist || q[1] > a[1].max(b[1]).max(c[1]) + max_dist)
            || (q[2] < a[2].min(b[2]).min(c[2]) - max_dist || q[2] > a[2].max(b[2]).max(c[2]) + max_dist)
        {
            continue;
        }
        let hit = closest_on_triangle(q, a, b, c);
        let d2 = (q[0] - hit[0]).powi(2) + (q[1] - hit[1]).powi(2) + (q[2] - hit[2]).powi(2);
        if d2 <= max_d2
            && best.is_none_or(|(bd2, _)| d2 < bd2)
            && let Some(&tag) = tri_face.get(t_idx)
        {
            best = Some((d2, tag));
        }
    }
    best.map(|(d2, tag)| (tag, d2.sqrt()))
}

#[allow(clippy::too_many_arguments)]
fn evaluate_subset(
    p: &Value,
    shape: &Shape,
    orig_surface: &BoundarySurface,
    orig_diagonal: f64,
    orig_surface_volume: f64,
    cuts: &[CutPlane],
    h: f64,
    tolerance: f64,
    quadratic: bool,
    cell_sizing: &Sizing,
) -> Result<Option<HexMesh>> {
    if cuts.is_empty() {
        return Ok(None);
    }
    let geo_cuts: Vec<Cut> = cuts
        .iter()
        .enumerate()
        .map(|(i, cp)| Cut { name: format!("auto_cut_{i}"), point: cp.point, normal: cp.normal, bodies: Vec::new() })
        .collect();
    let cells = match partition_shape(shape, &geo_cuts) {
        Ok(c) if c.len() >= 2 && c.len() <= MAX_CELLS => c,
        Ok(_) => return Ok(None),
        Err(fieldcraft_geometry::Error::Model(fieldcraft_model::Error::Cancelled)) => {
            return Err(EngineError::Model(fieldcraft_model::Error::Cancelled));
        }
        Err(_) => return Ok(None),
    };

    let mut cell_inputs = Vec::with_capacity(cells.len());
    for cell in &cells {
        fieldcraft_model::progress::check()?;
        match shape_input(cell, Some(tolerance)) {
            Ok(inp) => cell_inputs.push(inp),
            Err(e) if e.is_cancelled() => return Err(e),
            Err(_) => return Ok(None),
        }
    }

    // Path A: try sweeping all cells together in one conforming frame.
    if let Some(mesh) =
        try_swept_together(p, &cell_inputs, cuts.len(), orig_surface, orig_diagonal, orig_surface_volume, h, tolerance, quadratic, cell_sizing)?
    {
        return Ok(Some(mesh));
    }

    // Path B: mesh each cell independently with shared edge divisions across touching cut faces,
    // reconcile any raised edge counts across shared edges (up to MAX_RECONCILE_PASSES), merge
    // coincident boundary nodes, and verify strict node-for-node conformity across all cuts.
    let mut active_seeds = match shared_seeds(tolerance, &cell_inputs, Some(h), cell_sizing) {
        Ok(extra) => extra,
        Err(e) if e.is_cancelled() => return Err(e),
        Err(_) => Vec::new(),
    };
    let field = cell_sizing.field("", h)?;

    let mut cell_surfaces = Vec::with_capacity(cell_inputs.len());
    for cell_in in &cell_inputs {
        let surf_opts = super::mesh::surface_options(p, &cell_in.mesh)?;
        match hex_surface(&surf_opts, cell_in) {
            Ok(s) => cell_surfaces.push(s),
            Err(fieldcraft_mesh::Error::Model(fieldcraft_model::Error::Cancelled)) => {
                return Err(EngineError::Model(fieldcraft_model::Error::Cancelled));
            }
            Err(_) => return Ok(None),
        }
    }

    let mesh_one = |idx: usize, seeds: &[EdgeSeed]| -> Result<Option<HexMesh>> {
        let (Some(cell_in), Some(surf)) = (cell_inputs.get(idx), cell_surfaces.get(idx)) else {
            return Ok(None);
        };
        let opts = HexOptions {
            method: HexMethod::Auto,
            quadratic,
            chordal_tolerance: tolerance,
            max_elements: fieldcraft_model::MAX_ELEMENTS / 8,
            seeds: seeds.to_vec(),
            elements: SweepElements::HexOnly,
            ..HexOptions::default()
        };
        match hex_mesh(surf, &cell_in.surfaces, &field, &opts) {
            Ok(m) if m.others.is_empty() => Ok(Some(m)),
            Ok(_) => Ok(None),
            Err(fieldcraft_mesh::Error::Model(fieldcraft_model::Error::Cancelled)) => Err(EngineError::Model(fieldcraft_model::Error::Cancelled)),
            Err(_) => Ok(None),
        }
    };

    let mut cell_meshes = Vec::with_capacity(cell_inputs.len());
    for idx in 0..cell_inputs.len() {
        fieldcraft_model::progress::check()?;
        let Some(m) = mesh_one(idx, &active_seeds)? else {
            return Ok(None);
        };
        cell_meshes.push(m);
    }

    let skin_tol = two_tessellation_tol(tolerance, orig_diagonal);
    let edge_tol = single_tessellation_tol(tolerance, orig_diagonal);
    let shared_edge_polys = collect_shared_edges(&cell_inputs, edge_tol);

    for pass in 0..=MAX_RECONCILE_PASSES {
        if let Some(combined) =
            combine_cell_meshes(&cell_meshes, cuts.len(), orig_surface, orig_diagonal, orig_surface_volume, tolerance, skin_tol, quadratic)?
        {
            return Ok(Some(combined));
        }
        // If counts already match across cut faces but interior spacing differs (e.g. an O-grid
        // frame on a holed leg vs uniform layers on a plain corner block), try bounded harmonic
        // alignment of the simpler cell's nodes onto its neighbor's cut face.
        let mut aligned = cell_meshes.clone();
        if align_cut_interfaces(&cell_inputs, &mut aligned, orig_diagonal, tolerance, quadratic)
            && let Some(combined) =
                combine_cell_meshes(&aligned, cuts.len(), orig_surface, orig_diagonal, orig_surface_volume, tolerance, skin_tol, quadratic)?
        {
            return Ok(Some(combined));
        }
        if pass == MAX_RECONCILE_PASSES || shared_edge_polys.is_empty() {
            break;
        }
        // Reconcile shared-edge division counts: if any cell raised a shared edge's count
        // (e.g. an O-grid around a hole), propagate that count as an exact seed to the cells that
        // used a lower count on that edge, replacing any earlier Free/Exact seed on the same curve.
        let mut raised_cells: BTreeSet<usize> = BTreeSet::new();
        let mut changed = false;
        for (edge_idx, poly) in shared_edge_polys.iter().enumerate() {
            let mut max_n = 0usize;
            let mut per_cell: Vec<(usize, usize)> = Vec::new();
            for (c_idx, m) in cell_meshes.iter().enumerate() {
                if let Some(n) = mesh_edge_divisions(m, poly, edge_tol) {
                    max_n = max_n.max(n);
                    per_cell.push((c_idx, n));
                }
            }
            if max_n > 0 && per_cell.iter().any(|&(_, n)| n < max_n) {
                replace_curve_seed(&mut active_seeds, format!("decompose_shared_edge_{edge_idx}"), poly, tolerance, edge_tol, max_n);
                changed = true;
                for (c_idx, n) in per_cell {
                    if n < max_n {
                        raised_cells.insert(c_idx);
                    }
                }
            }
        }
        if !changed || raised_cells.is_empty() {
            break;
        }
        for c_idx in raised_cells {
            fieldcraft_model::progress::check()?;
            let Some(remeshed) = mesh_one(c_idx, &active_seeds)? else {
                return Ok(None);
            };
            if let Some(slot) = cell_meshes.get_mut(c_idx) {
                *slot = remeshed;
            }
        }
    }

    Ok(None)
}

/// Remove every existing generated seed matching `poly` (within `match_tol`) before inserting the
/// exact reconciliation seed so `match_curves` never sees overlapping Free and Exact seeds on the
/// same curve, while preserving seeds belonging to all other curves.
fn replace_curve_seed(seeds: &mut Vec<EdgeSeed>, name: String, poly: &[[f64; 3]], tolerance: f64, match_tol: f64, count: usize) {
    seeds.retain(|s| !same_edge_polyline(&s.points, poly, match_tol));
    seeds.push(EdgeSeed { name, points: poly.to_vec(), tolerance, count, bias: None, constraint: SeedConstraint::Exact });
}

/// Two-tessellation gap tolerance: each surface tessellation stays within `tolerance` of the exact
/// B-rep surface (giving up to `2 * tolerance` between two independent tessellations), plus
/// [`COINCIDENT`] times `diagonal` for node-coincidence slack.
fn two_tessellation_tol(tolerance: f64, diagonal: f64) -> f64 {
    (2.0 * tolerance + COINCIDENT * diagonal).max(f64::EPSILON)
}

/// Single-tessellation matching tolerance: one chordal `tolerance` plus [`COINCIDENT`] times
/// `diagonal` for node-coincidence slack on shared edges and planar cut-face boxes.
fn single_tessellation_tol(tolerance: f64, diagonal: f64) -> f64 {
    (tolerance + COINCIDENT * diagonal).max(f64::EPSILON)
}

/// Bounded Jacobi iterations for harmonic displacement interpolation inside a cell when aligning
/// its cut-face nodes to an adjacent cell with the same grid topology.
///
/// For a typical corner/junction cell of 2–6 layers across its thickness (`N <= 8`), 1D/2D
/// interior Jacobi relaxation has spectral radius `ρ = cos(π / N) <= cos(π / 8) ≈ 0.924`, so 40
/// iterations attenuate any smooth mode by `ρ^40 <= 0.042` while remaining strictly bounded; the
/// loop also exits early once the maximum nodal step falls below `COINCIDENT * orig_diagonal`.
const MAX_ALIGN_ITERS: usize = 40;

/// Align nodes across matching-topology cut faces between cells by prescribing the cut-face
/// displacement on the smaller (simpler) cell and harmonically interpolating it into that cell's
/// interior while keeping outer planar faces flat and curved faces fixed.
///
/// Returns `true` if at least one cut-face node was moved.
fn align_cut_interfaces(cell_inputs: &[Input], cell_meshes: &mut [HexMesh], orig_diagonal: f64, tolerance: f64, quadratic: bool) -> bool {
    use fieldcraft_geometry::partition::base_name;
    use fieldcraft_mesh::hex::Surface;

    let kind = if quadratic { ElementKind::Hex20 } else { ElementKind::Hex8 };
    let local_faces = kind.faces();
    let plane_tol = single_tessellation_tol(tolerance, orig_diagonal);

    struct CutFacePatch {
        cell: usize,
        /// Corner quads `[n0, n1, n2, n3]` in `cell_meshes[cell].nodes`.
        quads: Vec<[u32; 4]>,
        /// Sorted unique corner node indices on this face.
        corners: Vec<u32>,
        /// Mid-edge node lookup `(min(a,b), max(a,b)) -> mid_node` for Hex20.
        mids: BTreeMap<(u32, u32), u32>,
        lo: [f64; 3],
        hi: [f64; 3],
    }

    // Collect every `partition:<cut>:a|b` planar cut face patch on each cell.
    let mut patches: BTreeMap<(String, String), Vec<CutFacePatch>> = BTreeMap::new();
    for (c_idx, (inp, mesh)) in cell_inputs.iter().zip(cell_meshes.iter()).enumerate() {
        let mut by_face: BTreeMap<u32, Vec<(u32, u8)>> = BTreeMap::new();
        for bf in &mesh.boundary {
            by_face.entry(bf.brep_face).or_default().push((bf.element, bf.face));
        }
        for (brep_face, efaces) in by_face {
            let Some(name) = inp.face_names.get(brep_face as usize) else {
                continue;
            };
            let base = base_name(name);
            let Some(rest) = base.strip_prefix("partition:") else {
                continue;
            };
            let Some((part_name, side)) = rest.rsplit_once(':') else {
                continue;
            };
            if side != "a" && side != "b" {
                continue;
            }
            let mut quads = Vec::with_capacity(efaces.len());
            let mut corner_set = BTreeSet::new();
            let mut mids = BTreeMap::new();
            let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for &(elem, face_num) in &efaces {
                let (Some(en), Some(fl)) = (mesh.element(elem as usize), local_faces.get(face_num.saturating_sub(1) as usize)) else {
                    continue;
                };
                let mut q = [0u32; 4];
                for (slot, &li) in q.iter_mut().zip(fl.iter().take(4)) {
                    let ni = en.get(li).copied().unwrap_or(0);
                    *slot = ni;
                    corner_set.insert(ni);
                    if let Some(&p) = mesh.nodes.get(ni as usize) {
                        for k in 0..3 {
                            lo[k] = lo[k].min(p[k]);
                            hi[k] = hi[k].max(p[k]);
                        }
                    }
                }
                if quadratic && fl.len() >= 8 {
                    for edge_k in 0..4 {
                        let a = q[edge_k];
                        let b = q[(edge_k + 1) % 4];
                        if let Some(&mid_li) = fl.get(4 + edge_k)
                            && let Some(&mid_ni) = en.get(mid_li)
                        {
                            mids.insert((a.min(b), a.max(b)), mid_ni);
                        }
                    }
                }
                quads.push(q);
            }
            if !quads.is_empty() {
                patches.entry((part_name.to_string(), side.to_string())).or_default().push(CutFacePatch {
                    cell: c_idx,
                    quads,
                    corners: corner_set.into_iter().collect(),
                    mids,
                    lo,
                    hi,
                });
            }
        }
    }

    // For each partition cut, pair overlapping `a` and `b` patches that have the exact same corner
    // and quad counts, and accumulate prescribed displacements on the simpler cell (fewer elements).
    let mut prescribed_corners: BTreeMap<usize, BTreeMap<u32, [f64; 3]>> = BTreeMap::new();
    let mut prescribed_mids: BTreeMap<usize, BTreeMap<u32, [f64; 3]>> = BTreeMap::new();
    let part_names: BTreeSet<String> = patches.keys().map(|(p, _)| p.clone()).collect();
    let dist2 = |a: [f64; 3], b: [f64; 3]| (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2);

    for part in part_names {
        let (Some(a_list), Some(b_list)) = (patches.get(&(part.clone(), "a".into())), patches.get(&(part, "b".into()))) else {
            continue;
        };
        for pa in a_list {
            for pb in b_list {
                if pa.cell == pb.cell || pa.corners.len() != pb.corners.len() || pa.quads.len() != pb.quads.len() {
                    continue;
                }
                // Must share the same bounding box within `plane_tol`.
                let same_box = (0..3).all(|k| (pa.lo[k] - pb.lo[k]).abs() <= plane_tol && (pa.hi[k] - pb.hi[k]).abs() <= plane_tol);
                if !same_box {
                    continue;
                }
                // Choose the cell with fewer elements as the deformable side (ties broken by cell index).
                let (ea, eb) =
                    (cell_meshes.get(pa.cell).map_or(0, HexMesh::element_count), cell_meshes.get(pb.cell).map_or(0, HexMesh::element_count));
                let (src, dst) = if (ea, pa.cell) <= (eb, pb.cell) { (pa, pb) } else { (pb, pa) };
                let (Some(ms), Some(md)) = (cell_meshes.get(src.cell), cell_meshes.get(dst.cell)) else {
                    continue;
                };
                // Explicit cap so fine cut patches never trigger quadratic work or memory blowup;
                // above this cap optional alignment is declined cleanly.
                const MAX_ALIGN_PATCH_CORNERS: usize = 2048;
                const ALIGN_K_NEAREST: usize = 8;
                if src.corners.len() > MAX_ALIGN_PATCH_CORNERS {
                    continue;
                }
                // Bounded k-nearest bijection between `src.corners` and `dst.corners`
                // (`<= ALIGN_K_NEAREST * N` candidate pairs instead of `N * M`).
                let mut pairs: Vec<(f64, u32, u32)> = Vec::with_capacity(src.corners.len().saturating_mul(ALIGN_K_NEAREST));
                for &u in &src.corners {
                    let Some(&pu) = ms.nodes.get(u as usize) else {
                        continue;
                    };
                    let mut best_k: [(f64, u32); ALIGN_K_NEAREST] = [(f64::INFINITY, u32::MAX); ALIGN_K_NEAREST];
                    for &v in &dst.corners {
                        let Some(&pv) = md.nodes.get(v as usize) else {
                            continue;
                        };
                        let d2 = dist2(pu, pv);
                        if d2 < best_k[ALIGN_K_NEAREST - 1].0 || (d2 == best_k[ALIGN_K_NEAREST - 1].0 && v < best_k[ALIGN_K_NEAREST - 1].1) {
                            best_k[ALIGN_K_NEAREST - 1] = (d2, v);
                            let mut pos = ALIGN_K_NEAREST - 1;
                            while pos > 0
                                && (best_k[pos].0 < best_k[pos - 1].0 || (best_k[pos].0 == best_k[pos - 1].0 && best_k[pos].1 < best_k[pos - 1].1))
                            {
                                best_k.swap(pos, pos - 1);
                                pos -= 1;
                            }
                        }
                    }
                    for (d2, v) in best_k {
                        if v != u32::MAX && d2.is_finite() {
                            pairs.push((d2, u, v));
                        }
                    }
                }
                pairs.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)).then(x.2.cmp(&y.2)));
                let mut map: BTreeMap<u32, u32> = BTreeMap::new();
                let mut used_dst: BTreeSet<u32> = BTreeSet::new();
                for (_, u, v) in pairs {
                    if !map.contains_key(&u) && used_dst.insert(v) {
                        map.insert(u, v);
                    }
                }
                if map.len() != src.corners.len() {
                    continue;
                }
                // Topology check: every quad of `src` must map to an exact quad of `dst`.
                let dst_quads: BTreeSet<[u32; 4]> = dst
                    .quads
                    .iter()
                    .map(|&q| {
                        let mut s = q;
                        s.sort_unstable();
                        s
                    })
                    .collect();
                let topo_ok = src.quads.iter().all(|q| {
                    let mut mapped = [0u32; 4];
                    for (slot, &u) in mapped.iter_mut().zip(q) {
                        let Some(&v) = map.get(&u) else {
                            return false;
                        };
                        *slot = v;
                    }
                    mapped.sort_unstable();
                    dst_quads.contains(&mapped)
                });
                if !topo_ok {
                    continue;
                }
                let mut dst_touched = false;
                for (&u, &v) in &map {
                    if let (Some(&pu), Some(&pv)) = (ms.nodes.get(u as usize), md.nodes.get(v as usize)) {
                        if let Some(&existing_d) = prescribed_corners.get(&src.cell).and_then(|m| m.get(&u)) {
                            // `u` lies on an intersection edge shared with an earlier cut face:
                            // keep its canonical target and snap `v` on `dst.cell` to match it.
                            let target = [pu[0] + existing_d[0], pu[1] + existing_d[1], pu[2] + existing_d[2]];
                            let delta = [target[0] - pv[0], target[1] - pv[1], target[2] - pv[2]];
                            if delta[0] != 0.0 || delta[1] != 0.0 || delta[2] != 0.0 {
                                prescribed_corners.entry(dst.cell).or_default().entry(v).or_insert(delta);
                                dst_touched = true;
                            }
                        } else {
                            prescribed_corners.entry(src.cell).or_default().insert(u, [pv[0] - pu[0], pv[1] - pu[1], pv[2] - pu[2]]);
                        }
                    }
                }
                if dst_touched {
                    let dst_entry = prescribed_corners.entry(dst.cell).or_default();
                    for &v in &dst.corners {
                        dst_entry.entry(v).or_insert([0.0; 3]);
                    }
                }
                if quadratic {
                    let mut dst_mid_touched = false;
                    for (&(a, b), &mid_u) in &src.mids {
                        if let (Some(&va), Some(&vb)) = (map.get(&a), map.get(&b))
                            && let Some(&mid_v) = dst.mids.get(&(va.min(vb), va.max(vb)))
                            && let (Some(&pu), Some(&pv)) = (ms.nodes.get(mid_u as usize), md.nodes.get(mid_v as usize))
                        {
                            if let Some(&existing_d) = prescribed_mids.get(&src.cell).and_then(|m| m.get(&mid_u)) {
                                let target = [pu[0] + existing_d[0], pu[1] + existing_d[1], pu[2] + existing_d[2]];
                                let delta = [target[0] - pv[0], target[1] - pv[1], target[2] - pv[2]];
                                if delta[0] != 0.0 || delta[1] != 0.0 || delta[2] != 0.0 {
                                    prescribed_mids.entry(dst.cell).or_default().entry(mid_v).or_insert(delta);
                                    dst_mid_touched = true;
                                }
                            } else {
                                prescribed_mids.entry(src.cell).or_default().insert(mid_u, [pv[0] - pu[0], pv[1] - pu[1], pv[2] - pu[2]]);
                            }
                        }
                    }
                    if dst_mid_touched {
                        let dst_mid_entry = prescribed_mids.entry(dst.cell).or_default();
                        for &mid_v in dst.mids.values() {
                            dst_mid_entry.entry(mid_v).or_insert([0.0; 3]);
                        }
                    }
                }
            }
        }
    }

    if prescribed_corners.is_empty() {
        return false;
    }

    // Harmonically interpolate prescribed cut-face displacements inside each affected cell.
    let mut moved_any = false;
    for (c_idx, fixed_corners) in prescribed_corners {
        let (Some(inp), Some(mesh)) = (cell_inputs.get(c_idx), cell_meshes.get_mut(c_idx)) else {
            continue;
        };
        let n_nodes = mesh.nodes.len();
        // Per corner node: constraining outer face normals (planar) or `None` if locked on a curved face.
        let mut locked: Vec<bool> = vec![false; n_nodes];
        let mut plane_normals: Vec<Vec<[f64; 3]>> = vec![Vec::new(); n_nodes];
        for bf in &mesh.boundary {
            let is_cut = inp.face_names.get(bf.brep_face as usize).is_some_and(|n| base_name(n).starts_with("partition:"));
            if is_cut {
                continue;
            }
            let surf = inp.surfaces.get(bf.brep_face as usize).copied().flatten();
            let (Some(en), Some(fl)) = (mesh.element(bf.element as usize), local_faces.get(bf.face.saturating_sub(1) as usize)) else {
                continue;
            };
            for &li in fl.iter().take(4) {
                let Some(&ni) = en.get(li) else {
                    continue;
                };
                match surf {
                    Some(Surface::Plane { normal, .. }) => {
                        let len = (normal[0].powi(2) + normal[1].powi(2) + normal[2].powi(2)).sqrt();
                        if len > 0.0
                            && let Some(list) = plane_normals.get_mut(ni as usize)
                        {
                            let unit_n = [normal[0] / len, normal[1] / len, normal[2] / len];
                            if !list.iter().any(|&ex| {
                                (ex[0] * unit_n[0] + ex[1] * unit_n[1] + ex[2] * unit_n[2]).abs()
                                    > 1.0 - fieldcraft_geometry::partition::SAME_DIRECTION
                            }) {
                                list.push(unit_n);
                            }
                        }
                    }
                    _ => {
                        if let Some(slot) = locked.get_mut(ni as usize) {
                            *slot = true;
                        }
                    }
                }
            }
        }

        // Build corner-node adjacency from Hex8 edges.
        let mut adj: Vec<BTreeSet<u32>> = vec![BTreeSet::new(); n_nodes];
        let hex_edges = ElementKind::Hex8.edges();
        for e in 0..mesh.element_count() {
            let Some(en) = mesh.element(e) else {
                continue;
            };
            for edge in hex_edges {
                if let (Some(&i), Some(&j)) = (edge.first().and_then(|&k| en.get(k)), edge.get(1).and_then(|&k| en.get(k))) {
                    if let Some(s) = adj.get_mut(i as usize) {
                        s.insert(j);
                    }
                    if let Some(s) = adj.get_mut(j as usize) {
                        s.insert(i);
                    }
                }
            }
        }

        let mut disp = vec![[0.0; 3]; n_nodes];
        for (&u, &d) in &fixed_corners {
            if let Some(slot) = disp.get_mut(u as usize) {
                *slot = d;
            }
        }
        let converge_tol2 = (COINCIDENT * orig_diagonal).powi(2);
        for _ in 0..MAX_ALIGN_ITERS {
            let prev = disp.clone();
            let mut max_step2 = 0.0_f64;
            for (u, neighbors) in adj.iter().enumerate() {
                if neighbors.is_empty() || fixed_corners.contains_key(&(u as u32)) || locked.get(u).copied().unwrap_or(false) {
                    continue;
                }
                let mut avg = [0.0; 3];
                for &nb in neighbors {
                    if let Some(&dn) = prev.get(nb as usize) {
                        avg[0] += dn[0];
                        avg[1] += dn[1];
                        avg[2] += dn[2];
                    }
                }
                let inv = 1.0 / neighbors.len() as f64;
                avg = [avg[0] * inv, avg[1] * inv, avg[2] * inv];
                // Project onto the exact tangent subspace of all outer planar faces containing `u`
                // (plane for 1 face, exact intersection line `n0 × n1` for 2 non-parallel faces,
                // fixed origin for 3+ faces) so outer flat faces stay exact at any dihedral angle.
                if let Some(normals) = plane_normals.get(u) {
                    avg = match normals.as_slice() {
                        [] => avg,
                        [n0] => {
                            let dot_n = avg[0] * n0[0] + avg[1] * n0[1] + avg[2] * n0[2];
                            [avg[0] - dot_n * n0[0], avg[1] - dot_n * n0[1], avg[2] - dot_n * n0[2]]
                        }
                        [n0, n1] => {
                            let line = [n0[1] * n1[2] - n0[2] * n1[1], n0[2] * n1[0] - n0[0] * n1[2], n0[0] * n1[1] - n0[1] * n1[0]];
                            let len = (line[0].powi(2) + line[1].powi(2) + line[2].powi(2)).sqrt();
                            if len > fieldcraft_geometry::partition::SAME_DIRECTION {
                                let d = [line[0] / len, line[1] / len, line[2] / len];
                                let proj = avg[0] * d[0] + avg[1] * d[1] + avg[2] * d[2];
                                [proj * d[0], proj * d[1], proj * d[2]]
                            } else {
                                [0.0; 3]
                            }
                        }
                        _ => [0.0; 3],
                    };
                }
                if let Some(&old) = prev.get(u) {
                    let step2 = (avg[0] - old[0]).powi(2) + (avg[1] - old[1]).powi(2) + (avg[2] - old[2]).powi(2);
                    max_step2 = max_step2.max(step2);
                }
                if let Some(slot) = disp.get_mut(u) {
                    *slot = avg;
                }
            }
            if max_step2 <= converge_tol2 {
                break;
            }
        }

        // Apply corner displacements.
        let mut applied_mid: BTreeSet<u32> = BTreeSet::new();
        for (u, d) in disp.iter().enumerate() {
            if (d[0] != 0.0 || d[1] != 0.0 || d[2] != 0.0)
                && let Some(p) = mesh.nodes.get_mut(u)
            {
                p[0] += d[0];
                p[1] += d[1];
                p[2] += d[2];
                moved_any = true;
            }
        }

        // For Hex20, apply exact prescribed mid-edge displacements on cut faces and endpoint-averaged
        // displacements on all other edges whose endpoints moved (leaving curved outer edges untouched).
        if quadratic {
            let fixed_mids = prescribed_mids.get(&c_idx);
            let edges20 = ElementKind::Hex20.edges();
            let mut mid_triples: Vec<(u32, u32, u32)> = Vec::new();
            for e in 0..mesh.element_count() {
                let Some(en) = mesh.element(e) else {
                    continue;
                };
                for edge in edges20 {
                    if let (Some(&i), Some(&j), Some(&mid)) =
                        (edge.first().and_then(|&k| en.get(k)), edge.get(1).and_then(|&k| en.get(k)), edge.get(2).and_then(|&k| en.get(k)))
                        && applied_mid.insert(mid)
                    {
                        mid_triples.push((i, j, mid));
                    }
                }
            }
            for (i, j, mid) in mid_triples {
                let d = if let Some(&fm) = fixed_mids.and_then(|m| m.get(&mid)) {
                    fm
                } else if let (Some(&di), Some(&dj)) = (disp.get(i as usize), disp.get(j as usize)) {
                    [0.5 * (di[0] + dj[0]), 0.5 * (di[1] + dj[1]), 0.5 * (di[2] + dj[2])]
                } else {
                    [0.0; 3]
                };
                if (d[0] != 0.0 || d[1] != 0.0 || d[2] != 0.0)
                    && let Some(p) = mesh.nodes.get_mut(mid as usize)
                {
                    p[0] += d[0];
                    p[1] += d[1];
                    p[2] += d[2];
                    moved_any = true;
                }
            }
        }
    }
    moved_any
}

/// Whether two edge polylines coincide end-to-end (in either direction) within `tol`.
fn same_edge_polyline(a: &[[f64; 3]], b: &[[f64; 3]], tol: f64) -> bool {
    let dist = |p: [f64; 3], q: [f64; 3]| ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt();
    let (Some(&a0), Some(&a1), Some(&b0), Some(&b1)) = (a.first(), a.last(), b.first(), b.last()) else {
        return false;
    };
    let ends = (dist(a0, b0) <= tol && dist(a1, b1) <= tol) || (dist(a0, b1) <= tol && dist(a1, b0) <= tol);
    ends && a.iter().all(|&p| distance_to(b, p) <= tol) && b.iter().all(|&p| distance_to(a, p) <= tol)
}

/// Collect unique B-rep edge polylines that coincide end-to-end across at least two distinct cells.
fn collect_shared_edges(cell_inputs: &[Input], tol: f64) -> Vec<Vec<[f64; 3]>> {
    let mut reps: Vec<(Vec<[f64; 3]>, BTreeSet<usize>)> = Vec::new();
    for (c_idx, inp) in cell_inputs.iter().enumerate() {
        for poly in &inp.mesh.edges {
            if poly.len() < 2 {
                continue;
            }
            if let Some((_, bodies)) = reps.iter_mut().find(|(r, _)| same_edge_polyline(r, poly, tol)) {
                bodies.insert(c_idx);
            } else {
                let mut bodies = BTreeSet::new();
                bodies.insert(c_idx);
                reps.push((poly.clone(), bodies));
            }
        }
    }
    reps.into_iter().filter(|(_, bodies)| bodies.len() >= 2).map(|(poly, _)| poly).collect()
}

/// Count how many linear corner divisions cell mesh `m` placed along edge polyline `poly`
/// (returning `None` if `m` has no corner nodes at both endpoints of `poly`).
fn mesh_edge_divisions(m: &HexMesh, poly: &[[f64; 3]], tol: f64) -> Option<usize> {
    let (Some(&start), Some(&end)) = (poly.first(), poly.last()) else {
        return None;
    };
    let mut corner_nodes: BTreeSet<u32> = BTreeSet::new();
    for e in 0..m.element_count() {
        if let Some(en) = m.element(e) {
            for &ni in en.iter().take(8) {
                corner_nodes.insert(ni);
            }
        }
    }
    let dist = |a: [f64; 3], b: [f64; 3]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
    let mut has_start = false;
    let mut has_end = false;
    let mut on_edge = 0usize;
    for ni in corner_nodes {
        let Some(&p) = m.nodes.get(ni as usize) else {
            continue;
        };
        if distance_to(poly, p) <= tol {
            on_edge += 1;
            if dist(p, start) <= tol {
                has_start = true;
            }
            if dist(p, end) <= tol {
                has_end = true;
            }
        }
    }
    if has_start && has_end && on_edge >= 2 { Some(on_edge - 1) } else { None }
}

#[allow(clippy::too_many_arguments)]
fn try_swept_together(
    p: &Value,
    cell_inputs: &[Input],
    cut_count: usize,
    orig_surface: &BoundarySurface,
    orig_diagonal: f64,
    orig_surface_volume: f64,
    h: f64,
    tolerance: f64,
    quadratic: bool,
    cell_sizing: &Sizing,
) -> Result<Option<HexMesh>> {
    let field = cell_sizing.field("", h)?;
    let mut surfaces = Vec::with_capacity(cell_inputs.len());
    for cell_in in cell_inputs {
        let surf_opts = super::mesh::surface_options(p, &cell_in.mesh)?;
        match hex_surface(&surf_opts, cell_in) {
            Ok(s) => surfaces.push(s),
            Err(fieldcraft_mesh::Error::Model(fieldcraft_model::Error::Cancelled)) => {
                return Err(EngineError::Model(fieldcraft_model::Error::Cancelled));
            }
            Err(_) => return Ok(None),
        }
    }
    let cells: Vec<Cell> = surfaces.iter().zip(cell_inputs).map(|(surface, b)| Cell { name: &b.name, surface, faces: &b.surfaces }).collect();
    let opts = HexOptions {
        method: HexMethod::Swept,
        quadratic,
        chordal_tolerance: tolerance,
        max_elements: fieldcraft_model::MAX_ELEMENTS / 8,
        elements: SweepElements::HexOnly,
        ..HexOptions::default()
    };
    let cm = match hex_mesh_swept_cells(&cells, &field, &opts) {
        Ok(cm) if cm.mesh.others.is_empty() && cm.mesh.report.min_scaled_jacobian >= DEFAULT_MIN_QUALITY => cm,
        Ok(_) => return Ok(None),
        Err(fieldcraft_mesh::Error::Model(fieldcraft_model::Error::Cancelled)) => {
            return Err(EngineError::Model(fieldcraft_model::Error::Cancelled));
        }
        Err(_) => return Ok(None),
    };

    // `cm.mesh.boundary` from `hex_mesh_swept_cells` contains strictly single-use outer boundary
    // faces: every face must map onto the original body's boundary surface (reject if any fails).
    let skin_tol = two_tessellation_tol(tolerance, orig_diagonal);
    let local_faces = cm.mesh.kind.faces();
    let mut boundary = Vec::with_capacity(cm.mesh.boundary.len());
    for bf in &cm.mesh.boundary {
        let Some(en) = cm.mesh.element(bf.element as usize) else {
            return Ok(None);
        };
        let Some(face_local) = local_faces.get(bf.face.saturating_sub(1) as usize) else {
            return Ok(None);
        };
        let Some(cen) = face_corner_centroid(&cm.mesh.nodes, en, face_local) else {
            return Ok(None);
        };
        let Some((orig_tag, _)) = orig_face_at(orig_surface, cen, skin_tol) else {
            return Ok(None);
        };
        boundary.push(BoundaryFace { element: bf.element, face: bf.face, brep_face: orig_tag });
    }
    let mut mesh = cm.mesh;
    mesh.boundary = boundary;
    mesh.report.method = HexMethod::Decompose;
    mesh.report.surface_volume = orig_surface_volume;
    mesh.report.description = description(cut_count, cell_inputs.len());
    Ok(Some(mesh))
}

fn face_corner_centroid(nodes: &[[f64; 3]], elem_nodes: &[u32], face_local: &[usize]) -> Option<[f64; 3]> {
    let mut sum = [0.0; 3];
    let mut count = 0usize;
    for &li in face_local.iter().take(4) {
        let &ni = elem_nodes.get(li)?;
        let &p = nodes.get(ni as usize)?;
        sum[0] += p[0];
        sum[1] += p[1];
        sum[2] += p[2];
        count += 1;
    }
    (count == 4).then(|| [sum[0] / 4.0, sum[1] / 4.0, sum[2] / 4.0])
}

fn description(cut_count: usize, cell_count: usize) -> fieldcraft_mesh::message::Message {
    let plural = if cut_count == 1 { "" } else { "s" };
    message![format!("3D decomposition: {cut_count} concave cut{plural}, {cell_count} cells")]
}

/// Merge cell hex meshes into a single conforming [`HexMesh`], verifying that every `count == 1`
/// face lies on the original body's outer boundary (zero internal cracks) and every element passes
/// the certified validity gate.
#[allow(clippy::too_many_arguments)]
fn combine_cell_meshes(
    cell_meshes: &[HexMesh],
    cut_count: usize,
    orig_surface: &BoundarySurface,
    orig_diagonal: f64,
    orig_surface_volume: f64,
    tolerance: f64,
    skin_tol: f64,
    quadratic: bool,
) -> Result<Option<HexMesh>> {
    let kind = if quadratic { ElementKind::Hex20 } else { ElementKind::Hex8 };
    let npe = kind.node_count();
    let merge_tol = (COINCIDENT * orig_diagonal).max(f64::EPSILON);

    // 1. Concatenate nodes and mark boundary nodes of each cell for coincidence merging.
    let mut raw_nodes: Vec<[f64; 3]> = Vec::new();
    let mut node_offsets: Vec<u32> = Vec::with_capacity(cell_meshes.len());
    let mut boundary_node_flags: Vec<bool> = Vec::new();
    let mut total_elems = 0usize;

    let local_faces = kind.faces();
    for m in cell_meshes {
        if m.kind != kind || !m.others.is_empty() {
            return Ok(None);
        }
        let Ok(offset) = u32::try_from(raw_nodes.len()) else {
            return Ok(None);
        };
        node_offsets.push(offset);
        raw_nodes.extend_from_slice(&m.nodes);
        boundary_node_flags.resize(raw_nodes.len(), false);
        total_elems += m.element_count();

        for bf in &m.boundary {
            let Some(elem_nodes) = m.element(bf.element as usize) else {
                continue;
            };
            let Some(face_local) = local_faces.get(bf.face.saturating_sub(1) as usize) else {
                continue;
            };
            for &li in *face_local {
                if let Some(&ni) = elem_nodes.get(li)
                    && let Some(flag) = boundary_node_flags.get_mut((offset + ni) as usize)
                {
                    *flag = true;
                }
            }
        }
    }

    // 2. Deterministically merge coincident boundary nodes within `merge_tol` using a 3D grid.
    let mut remap: Vec<u32> = (0..raw_nodes.len() as u32).collect();
    let mut grid: BTreeMap<(i64, i64, i64), Vec<u32>> = BTreeMap::new();
    let tol2 = merge_tol * merge_tol;
    let bucket_of = |p: [f64; 3]| -> Option<(i64, i64, i64)> {
        let bx = (p[0] / merge_tol).floor();
        let by = (p[1] / merge_tol).floor();
        let bz = (p[2] / merge_tol).floor();
        if !(bx.is_finite() && by.is_finite() && bz.is_finite()) {
            return None;
        }
        Some((bx as i64, by as i64, bz as i64))
    };

    for (idx, (&xyz, &is_bndry)) in raw_nodes.iter().zip(&boundary_node_flags).enumerate() {
        if !is_bndry {
            continue;
        }
        let Some((gx, gy, gz)) = bucket_of(xyz) else {
            return Ok(None);
        };
        let mut matched: Option<u32> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let (Some(nx), Some(ny), Some(nz)) = (gx.checked_add(dx), gy.checked_add(dy), gz.checked_add(dz)) else {
                        continue;
                    };
                    let Some(list) = grid.get(&(nx, ny, nz)) else {
                        continue;
                    };
                    for &cand in list {
                        let Some(&q) = raw_nodes.get(cand as usize) else {
                            continue;
                        };
                        let d2 = (xyz[0] - q[0]).powi(2) + (xyz[1] - q[1]).powi(2) + (xyz[2] - q[2]).powi(2);
                        if d2 <= tol2 {
                            matched = Some(matched.map_or(cand, |prev| prev.min(cand)));
                        }
                    }
                }
            }
        }
        let target = match matched {
            Some(existing) => existing,
            None => {
                let id = idx as u32;
                grid.entry((gx, gy, gz)).or_default().push(id);
                id
            }
        };
        if let Some(slot) = remap.get_mut(idx) {
            *slot = target;
        }
    }

    // 3. Compact surviving nodes and build combined connectivity.
    let mut compact: Vec<Option<u32>> = vec![None; raw_nodes.len()];
    let mut nodes: Vec<[f64; 3]> = Vec::with_capacity(raw_nodes.len());
    for (idx, &target) in remap.iter().enumerate() {
        if compact.get(target as usize).copied().flatten().is_none() {
            let new_id = nodes.len() as u32;
            if let Some(&xyz) = raw_nodes.get(target as usize) {
                nodes.push(xyz);
            }
            if let Some(slot) = compact.get_mut(target as usize) {
                *slot = Some(new_id);
            }
        }
        let mapped = compact.get(target as usize).copied().flatten();
        if let Some(slot) = compact.get_mut(idx) {
            *slot = mapped;
        }
    }

    let mut connectivity: Vec<u32> = Vec::with_capacity(total_elems * npe);
    for (cell_idx, m) in cell_meshes.iter().enumerate() {
        let Some(&node_off) = node_offsets.get(cell_idx) else {
            return Ok(None);
        };
        for e in 0..m.element_count() {
            let Some(en) = m.element(e) else {
                return Ok(None);
            };
            for &ni in en {
                let Some(mapped) = compact.get((node_off + ni) as usize).copied().flatten() else {
                    return Ok(None);
                };
                connectivity.push(mapped);
            }
        }
    }

    // 4. Count every hex face across the combined mesh:
    //    - Every 4-corner face appears 1 (outer boundary) or 2 (conforming interior) times.
    //    - For Hex20, both elements sharing a 4-corner face must share identical 8-node face sets.
    let mut face_owner: BTreeMap<[u32; 4], (usize, u32, u8)> = BTreeMap::new();
    let mut full_face_nodes: BTreeMap<[u32; 4], Vec<u32>> = BTreeMap::new();
    let elem_count = connectivity.len() / npe;
    for e in 0..elem_count {
        let Some(en) = connectivity.get(e * npe..(e + 1) * npe) else {
            return Ok(None);
        };
        for (fi, face_local) in local_faces.iter().enumerate() {
            let mut corners = [0u32; 4];
            for (slot, &li) in corners.iter_mut().zip(face_local.iter().take(4)) {
                *slot = en.get(li).copied().unwrap_or(0);
            }
            corners.sort_unstable();
            let entry = face_owner.entry(corners).or_insert((0, e as u32, (fi + 1) as u8));
            entry.0 += 1;
            if entry.0 > 2 {
                return Ok(None);
            }
            if quadratic {
                let mut full: Vec<u32> = face_local.iter().filter_map(|&li| en.get(li).copied()).collect();
                full.sort_unstable();
                match full_face_nodes.get(&corners) {
                    None => {
                        full_face_nodes.insert(corners, full);
                    }
                    Some(prev) if *prev != full => return Ok(None),
                    Some(_) => {}
                }
            }
        }
    }

    // 5. Every single-owner face MUST lie on the original body's outer boundary surface (any
    //    single-owner face strictly inside the original body is an unmatched internal cut crack!)
    //    and the outer boundary skin must be a closed 2-manifold (every boundary quad edge shared
    //    by exactly 2 boundary faces).
    let mut boundary: Vec<BoundaryFace> = Vec::new();
    let mut boundary_edges: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    let mut fidelity = 0.0;
    for &(count, elem, face_num) in face_owner.values() {
        if count != 1 {
            continue;
        }
        let Some(en) = connectivity.get(elem as usize * npe..(elem as usize + 1) * npe) else {
            return Ok(None);
        };
        let Some(face_local) = local_faces.get(face_num.saturating_sub(1) as usize) else {
            return Ok(None);
        };
        let Some(cen) = face_corner_centroid(&nodes, en, face_local) else {
            return Ok(None);
        };
        let Some((orig_tag, dist_to_surf)) = orig_face_at(orig_surface, cen, skin_tol) else {
            // Unmatched internal cut face (crack): reject this candidate.
            return Ok(None);
        };
        let mut q = [0u32; 4];
        for (slot, &li) in q.iter_mut().zip(face_local.iter().take(4)) {
            *slot = en.get(li).copied().unwrap_or(0);
        }
        if let (Some(&p0), Some(&p1), Some(&p2), Some(&p3)) =
            (nodes.get(q[0] as usize), nodes.get(q[1] as usize), nodes.get(q[2] as usize), nodes.get(q[3] as usize))
        {
            let tri_area = |a: [f64; 3], b: [f64; 3], c: [f64; 3]| {
                let (u, v) = ([b[0] - a[0], b[1] - a[1], b[2] - a[2]], [c[0] - a[0], c[1] - a[1], c[2] - a[2]]);
                let cr = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
                0.5 * (cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]).sqrt()
            };
            let area = tri_area(p0, p1, p2) + tri_area(p0, p2, p3);
            fidelity += area * (dist_to_surf + tolerance);
        }
        for k in 0..4 {
            let (a, b) = (q[k], q[(k + 1) % 4]);
            *boundary_edges.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
        boundary.push(BoundaryFace { element: elem, face: face_num, brep_face: orig_tag });
    }
    if boundary.is_empty() || !boundary_edges.values().all(|&c| c == 2) {
        return Ok(None);
    }
    boundary.sort_by_key(|bf| (bf.element, bf.face));

    // 6. Run the certified validity gate, enclosed-volume tiling check, and CAD-fidelity
    //    body-volume conservation check on the final aligned, combined coordinates.
    if elem_count == 0 {
        return Ok(None);
    }
    let slack = 2.0 * fidelity + VOLUME_TOLERANCE * orig_surface_volume.abs();
    let (scores, gate) = match verify_hex_mesh(&nodes, &connectivity, kind, &boundary, orig_surface_volume, slack) {
        Ok(res) => res,
        Err(_) => return Ok(None),
    };
    let min_sj = scores.iter().copied().fold(f64::INFINITY, f64::min);
    if !min_sj.is_finite() || min_sj < DEFAULT_MIN_QUALITY {
        return Ok(None);
    }
    let mean_sj = scores.iter().sum::<f64>() / scores.len() as f64;
    let volume = gate.volume;
    let report = HexReport {
        method: HexMethod::Decompose,
        description: description(cut_count, cell_meshes.len()),
        min_scaled_jacobian: min_sj,
        mean_scaled_jacobian: mean_sj,
        volume,
        surface_volume: orig_surface_volume,
        gate,
    };
    Ok(Some(HexMesh { nodes, kind, connectivity, others: Vec::new(), boundary, report }))
}

#[cfg(test)]
mod tests {
    use serde_json::{Value, json};

    use crate::Session;

    /// Build a history-free STEP-reopened session from a SolidCraft script (mm).
    fn step_reopened(script: Value) -> (crate::tests::TempDir, Session) {
        let (_d, mut native) = super::super::datum::tests::scripted(script);
        let dir = crate::tests::TempDir::new();
        let path = dir.path().join("part.step");
        native.execute("geometry.export.step", &json!({"path": path.to_str().unwrap()})).unwrap();
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path.to_str().unwrap()})).unwrap();
        (dir, s)
    }

    fn hole(x: f64, y: f64, z: f64, d: f64) -> Value {
        json!({"command": "solid.hole", "params": {"position": [x, y, z], "diameter": d}})
    }

    fn angle_holes_script() -> Value {
        json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Profile"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [50, 0], [50, 6], [6, 6], [6, 50], [0, 50]], "closed": true}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.extrude", "params": {"distance": 40, "body_name": "Angle"}},
            hole(30.0, 6.0, 20.0, 8.0),
            hole(6.0, 30.0, 20.0, 8.0)
        ])
    }

    fn bracket_script() -> Value {
        json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Profile"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [60, 0], [60, 8], [8, 8], [8, 50], [0, 50]], "closed": true}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.extrude", "params": {"distance": 40, "body_name": "Bracket"}},
            {"command": "solid.fillet", "params": {"edges": [[8, 8, 20]], "radius": 4}},
            hole(40.0, 8.0, 20.0, 8.0),
            hole(8.0, 32.0, 20.0, 8.0)
        ])
    }

    fn u_channel_script() -> Value {
        json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Profile"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [60, 0], [60, 40], [54, 40], [54, 6], [6, 6], [6, 40], [0, 40]], "closed": true}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.extrude", "params": {"distance": 50, "body_name": "Channel"}},
            hole(30.0, 6.0, 25.0, 10.0),
            hole(6.0, 25.0, 25.0, 8.0),
            hole(54.0, 25.0, 25.0, 8.0)
        ])
    }

    fn t_bracket_script() -> Value {
        json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Profile"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [60, 0], [60, 6], [33, 6], [33, 50], [27, 50], [27, 6], [0, 6]], "closed": true}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.extrude", "params": {"distance": 40, "body_name": "Tee"}},
            {"command": "solid.fillet", "params": {"edges": [[27, 6, 20], [33, 6, 20]], "radius": 3}},
            hole(12.0, 6.0, 20.0, 8.0),
            hole(48.0, 6.0, 20.0, 8.0),
            hole(33.0, 35.0, 20.0, 8.0)
        ])
    }

    fn assert_step_part_meshes_all_hex(name: &str, script: Value, orders: &[u64]) {
        let (_dir, mut s) = step_reopened(script);
        for &order in orders {
            let r = s.execute("mesh.hex.generate", &json!({"order": order})).unwrap_or_else(|e| panic!("{name} order {order}: {e}"));
            let b = &r["bodies"][0];
            assert_eq!(b["method"], "decompose", "{name} order {order}: {r}");
            let expected_kind = if order == 1 { "hex8" } else { "hex20" };
            assert_eq!(b["kind"], expected_kind, "{name} order {order}: {r}");
            let sj = b["quality"]["min_scaled_jacobian"].as_f64().unwrap();
            assert!(sj >= 0.2, "{name} order {order} min SJ {sj} < 0.2: {r}");
            let expected_elem_kind = if order == 1 { fieldcraft_model::ElementKind::Hex8 } else { fieldcraft_model::ElementKind::Hex20 };
            let n = b["elements"].as_u64().unwrap() as usize;
            assert_eq!(s.model.element_counts(), vec![(expected_elem_kind, n)], "{name} order {order}: all-hex expected");
            let q = s.execute("mesh.quality", &json!({})).unwrap();
            assert_eq!(q["invalid"]["count"].as_u64(), Some(0), "{name} order {order}: {q}");
            assert_eq!(q["undetermined"]["count"].as_u64(), Some(0), "{name} order {order}: {q}");
        }
    }

    #[test]
    fn step_reopened_angle_holes_meshes_all_hex() {
        assert_step_part_meshes_all_hex("angle-holes", angle_holes_script(), &[1, 2]);
    }

    #[test]
    fn step_reopened_filleted_bracket_meshes_all_hex() {
        assert_step_part_meshes_all_hex("bracket", bracket_script(), &[1, 2]);
    }

    #[test]
    fn step_reopened_u_channel_meshes_all_hex() {
        assert_step_part_meshes_all_hex("u-channel", u_channel_script(), &[1]);
    }

    #[test]
    fn step_reopened_t_bracket_meshes_all_hex() {
        assert_step_part_meshes_all_hex("t-bracket", t_bracket_script(), &[1]);
    }

    #[test]
    fn cut_decomposition_leaves_model_clean_and_preserves_face_tags() {
        let (_dir, mut s) = step_reopened(bracket_script());
        let body_name = s.design.as_ref().unwrap().bodies[0].name.clone();
        let face_name = s.design.as_ref().unwrap().bodies[0].faces()[0].name.clone();

        let r = s.execute("mesh.hex.generate", &json!({"body": body_name, "order": 1})).unwrap();
        assert_eq!(r["bodies"][0]["method"], "decompose", "{r}");

        // Model cleanliness: no datums, partitions, or ties added; open design untouched.
        assert!(s.model.datums().is_empty(), "datums must remain empty");
        assert!(s.model.partitions().is_empty(), "partitions must remain empty");
        assert!(s.model.ties().is_empty(), "ties must remain empty");
        assert_eq!(s.design.as_ref().unwrap().bodies.len(), 1, "open design must keep original single body");
        assert_eq!(s.design.as_ref().unwrap().bodies[0].name, body_name);

        // Face-tag preservation: a geometry-bound set on a face of the original body resolves.
        s.execute("model.set.create", &json!({"name": "face0", "geometry": [{"body": body_name, "face": face_name}]})).unwrap();
        let resolved = s.execute("model.set.resolve", &json!({"name": "face0"})).unwrap();
        assert!(resolved["faces"]["count"].as_u64().is_some_and(|c| c > 0), "face set must resolve: {resolved}");
        assert!(resolved["nodes"]["count"].as_u64().is_some_and(|c| c > 0), "face set nodes must resolve: {resolved}");
    }

    #[test]
    fn cut_decomposition_is_deterministic() {
        let (_d1, mut s1) = step_reopened(angle_holes_script());
        let (_d2, mut s2) = step_reopened(angle_holes_script());
        let r1 = s1.execute("mesh.hex.generate", &json!({"order": 1})).unwrap();
        let r2 = s2.execute("mesh.hex.generate", &json!({"order": 1})).unwrap();
        assert_eq!(r1["bodies"][0]["elements"], r2["bodies"][0]["elements"]);
        assert_eq!(r1["bodies"][0]["nodes"], r2["bodies"][0]["nodes"]);
        let coords = |s: &Session| -> Vec<(u32, [u64; 3])> { s.model.nodes().iter().map(|(&id, n)| (id, n.xyz.map(f64::to_bits))).collect() };
        assert_eq!(coords(&s1), coords(&s2), "node coordinates must be bit-for-bit identical");
    }

    #[test]
    fn cut_decomposition_respects_caller_constraints() {
        let (_dir, mut s) = step_reopened(angle_holes_script());
        let body = s.design.as_ref().unwrap().bodies[0].name.clone();
        let face = s.design.as_ref().unwrap().bodies[0].faces()[0].name.clone();
        let edge = s.design.as_ref().unwrap().bodies[0].edges().unwrap()[0].name.clone();
        // Incompatible direction or source face must be refused rather than silently decomposing.
        assert!(s.execute("mesh.hex.generate", &json!({"body": body, "direction": [0, 0, 1]})).is_err());
        assert!(s.execute("mesh.hex.generate", &json!({"body": body, "source": face})).is_err());
        // An edge seed on the body must also prevent silent cut-plane decomposition.
        s.execute("mesh.seed.edge", &json!({"edges": [{"body": body, "edge": edge}], "count": 6, "constraint": "exact"})).unwrap();
        assert!(s.execute("mesh.hex.generate", &json!({"body": body})).is_err());
        assert!(s.model.elements().is_empty(), "refused constrained call must mesh nothing");
    }

    #[test]
    fn replace_curve_seed_removes_overlapping_free_seed_and_preserves_other_curves() {
        use super::replace_curve_seed;
        use fieldcraft_mesh::seeds::EdgeSeed;
        use fieldcraft_model::SeedConstraint;

        let curve_a = vec![[0.0, 0.0, 0.0], [0.0, 0.0, 40.0]];
        let curve_a_rev = vec![[0.0, 0.0, 40.0], [0.0, 0.0, 0.0]];
        let curve_b = vec![[6.0, 0.0, 0.0], [6.0, 0.0, 40.0]];
        let mut seeds = vec![
            EdgeSeed { name: "shared_free_a".into(), points: curve_a_rev, tolerance: 0.05, count: 12, bias: None, constraint: SeedConstraint::Free },
            EdgeSeed {
                name: "shared_free_b".into(),
                points: curve_b.clone(),
                tolerance: 0.05,
                count: 10,
                bias: None,
                constraint: SeedConstraint::Free,
            },
        ];
        replace_curve_seed(&mut seeds, "decompose_shared_edge_0".into(), &curve_a, 0.05, 0.06, 14);
        assert_eq!(seeds.len(), 2, "overlapping Free seed on curve_a must be replaced, not duplicated: {seeds:?}");
        assert!(seeds.iter().any(|s| s.name == "shared_free_b" && s.constraint == SeedConstraint::Free && s.count == 10));
        assert!(seeds.iter().any(|s| s.name == "decompose_shared_edge_0" && s.constraint == SeedConstraint::Exact && s.count == 14));
    }
}
