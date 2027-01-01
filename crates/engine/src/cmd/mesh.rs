use super::tet_join;

use crate::schema::ProblemKind;
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_geometry::SurfaceMesh;
use fieldcraft_mesh::cdt::{CdtOptions, tetrahedralize};
use fieldcraft_mesh::delaunay::Triangulation;
use fieldcraft_mesh::quality::{self, QualityReport};
use fieldcraft_mesh::surface::{BoundarySurface, Defect, FeatureKind, SurfaceOptions};
use fieldcraft_mesh::tet::canonical::CanonicalSoup;
use fieldcraft_mesh::tet::geometry::{AnalyticSurface, ExactFaceSurfaces};
use fieldcraft_mesh::tet::improve::ImproveOptions;
use fieldcraft_mesh::tet::{Order, QualityMesh, QualityOptions, TetQuality, quality_mesh_exact, raw_mesh};
use fieldcraft_model::{ElementKind, GeometryRef, MAX_ELEMENTS};
use serde_json::{Value, json};

use super::{label, labels, listed, optional_number, points, xyz};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const IMPORT_ORPHAN: CommandSpec = CommandSpec {
    id: "mesh.import.orphan",
    label: "Import Orphan Mesh",
    params: r#"{"path": "part.msh", "unmatched": "refuse" | "shell" (default refuse)} — imports ASCII Gmsh MSH 4.1, preserving node/element tags; the file has no unit declaration, so its coordinates use the current input length unit (`coordinate_unit` in the reply). Replaces the whole mesh and its geometry tags while keeping geometry and model definitions; refuses existing geometry/label sets, node-specific step limits, reference-point label collisions and physical-set name collisions rather than silently retargeting them (import into a new model or remove those selections first). Physical volumes become element sets, surfaces matching volume faces become face sets (an internal surface selects both adjacent element faces), curves become edge sets and physical points become node sets. Surface-only meshes keep their surface elements. Unmatched volume-boundary surfaces refuse unless `unmatched: shell` explicitly keeps intentional shells; unmatched curves still refuse. Supports rod2/rod3, tri3/tri6, quad4/quad8, tet4/tet10, wedge6, hex8/hex20. Refuses binary, partitioned, unsupported types and invalid physical names. Replies nodes, elements by kind, sets with membership counts, skipped_sections, replaced mesh counts, and results made stale. One undo step"#,
    form: Some(super::forms::IMPORT_ORPHAN),
    kind: CommandKind::Model,
    requires: &[],
    run: super::orphan::import,
};

pub const NODE_ADD: CommandSpec = CommandSpec {
    id: "mesh.node.add",
    label: "Add Node",
    params: r#"{"label": 1, "xyz": [x, y, z]} — adds the node, or moves it if the label exists"#,
    form: Some(super::forms::NODE_ADD),
    kind: CommandKind::Model,
    requires: &[],
    run: node_add,
};

pub const NODE_REMOVE: CommandSpec = CommandSpec {
    id: "mesh.node.remove",
    label: "Remove Node",
    params: r#"{"label": 1} — only a node no element uses"#,
    form: Some(super::forms::LABEL),
    kind: CommandKind::Model,
    requires: &[Requirement::Nodes],
    run: node_remove,
};

pub const ELEMENT_ADD: CommandSpec = CommandSpec {
    id: "mesh.element.add",
    label: "Add Element",
    params: r#"{"label": 1, "kind": "rod2|beam2|beam3|tri3|tri6|quad4|quad8|tet4|tet10|wedge6|pyramid5|pyramid13|hex8|hex20", "nodes": [labels]} — adds or replaces"#,
    form: Some(super::forms::ELEMENT_ADD),
    kind: CommandKind::Model,
    requires: &[Requirement::Nodes],
    run: element_add,
};

pub const MEMBER_CREATE: CommandSpec = CommandSpec {
    id: "mesh.member.create",
    label: "Create Straight Member",
    params: r#"{"start": 1, "end": 2, "divisions": 4, "kind": "beam2" | "rod2"} - meshes a straight member between existing nodes with evenly spaced internal nodes and new element labels; shares the existing ends, one undo step"#,
    form: Some(super::forms::MEMBER_CREATE),
    kind: CommandKind::Model,
    requires: &[Requirement::Nodes],
    run: member_create,
};

pub const MEMBER_ARRAY: CommandSpec = CommandSpec {
    id: "mesh.member.array",
    label: "Array Members",
    params: r#"{"set": "bay", "delta": [3.0, 0.0, 0.0], "count": 4} - copies a set of line elements (beam2, beam3, rod2, rod3) and their nodes by delta repeated count times, one undo step"#,
    form: Some(super::forms::MEMBER_ARRAY),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: member_array,
};

pub const MEMBER_SUBDIVIDE: CommandSpec = CommandSpec {
    id: "mesh.member.subdivide",
    label: "Subdivide Member",
    params: r#"{"element": 1, "divisions": 4} - replaces an existing beam2 or rod2 element with equal-length line elements of the same kind, keeping its end nodes, one undo step"#,
    form: Some(super::forms::MEMBER_SUBDIVIDE),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: member_subdivide,
};

pub const MEMBER_EXTRUDE: CommandSpec = CommandSpec {
    id: "mesh.member.extrude",
    label: "Extrude Node to Member",
    params: r#"{"node": 1, "delta": [1.0, 0.0, 0.0], "divisions": 4, "kind": "beam2" | "rod2"} - extrudes a node by delta into equal-length beam2 or rod2 elements, creating the end node and internal nodes, one undo step"#,
    form: Some(super::forms::MEMBER_EXTRUDE),
    kind: CommandKind::Model,
    requires: &[Requirement::Nodes],
    run: member_extrude,
};

pub const ELEMENT_REMOVE: CommandSpec = CommandSpec {
    id: "mesh.element.remove",
    label: "Remove Element",
    params: r#"{"label": 1}"#,
    form: Some(super::forms::LABEL),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: element_remove,
};

pub const QUALITY: CommandSpec = CommandSpec {
    id: "mesh.quality",
    label: "Mesh Quality",
    params: r#"{"elements": [labels] (optional, default all), "bins": 10 (1..=1000)} — certified validity (det J > 0 everywhere), volume, and min/max/mean/worst/histogram per metric (angles in degrees, a concave quadrilateral's reflex corner over 180°; histograms over each metric's fixed range, out-of-range values in the end bins)"#,
    form: Some(super::forms::QUALITY),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: quality_report,
};

pub const QUALITY_MARK: CommandSpec = CommandSpec {
    id: "mesh.quality.mark",
    label: "Mark Bad Elements",
    params: r#"{"limits"?: {"scaled_jacobian": 0.2, "min_dihedral": 10, "max_dihedral": 165, "aspect_ratio": 10, "min_angle": 15, "max_angle": 165} (the defaults; given limits are merged over them, null drops one; any metric of mesh.quality may be limited: a floor for those where higher is better, a ceiling for max_dihedral, aspect_ratio, edge_ratio, max_angle, skew and warp; angles in degrees; a quadrilateral's reflex corner measures over 180°, 360° less the angle between its edges, so `max_angle` marks every concave quadrilateral), "elements"?: [labels] (default all)} — after meshing, marks the elements that fail a limit (and every solid not proven valid) as the element set `quality_marked`, replaced on every run and removed when none fail; the viewport and `fieldcraft-cli snapshot` draw its elements in the marker colour. Replies `summary`, `measured`, `marked`, `invalid`, the `limits` used and `elements` (worst first: not valid, then lowest scaled Jacobian; at most 1000, `truncated` says when more): each `label`, `kind`, `body`, `at` (its centroid), `valid` and `failed` ({metric, value, limit} per limit it fails). One undo step"#,
    form: Some(super::forms::QUALITY_MARK),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: quality_mark,
};

pub const VERIFY: CommandSpec = CommandSpec {
    id: "mesh.verify",
    label: "Verify Set",
    params: r#"{"set": "web", "bins": 10 (1..=1000), "limits"?: {…} (as mesh.quality.mark: its defaults, given limits merged over them, null drops one), "mark"?: false} — after meshing, verifies the elements of one set: the set's elements; for a set with none, the elements its element faces and edges belong to (a face set verifies the elements on the face); for a set with only nodes, every element using one of them. Fails when the set does not exist, names members that are not on the mesh, or reaches no element. Replies what mesh.quality does for those elements (`summary`, `measured`, `skipped`, `valid`, `invalid`, `undetermined`, `volume`, `area`, `metrics`), with `set`, `by` (elements, faces or nodes: how the set reached them), `checked` (the elements verified), the `limits` used, `failing` (how many fail a limit or are not proven valid) and `elements` (the failing ones worst first, as mesh.quality.mark lists them; at most 100, `truncated` says when more). `mark: true` also keeps the failing elements as the element set `quality_marked` (replaced, removed when none fail), drawn in the marker colour: one undo step. Without it the model is not changed"#,
    form: Some(super::forms::VERIFY),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh, Requirement::Set],
    run: verify,
};

pub const EXPORT_STL: CommandSpec = CommandSpec {
    id: "mesh.export.stl",
    label: "Export STL",
    params: r#"{"path": "skin.stl", "set": "top", "format": "binary|ascii"} — writes the mesh's outer surface as STL: every solid element face no other solid shares, and the top side (face 1) of every shell; `set` (optional) writes only that set's element faces instead; `format` defaults to binary. Quadrilaterals are split in two, normals point out of the elements, and coordinates are rounded to single precision (STL stores f32). Replies {path, triangles, bytes}"#,
    form: Some(super::forms::EXPORT_STL),
    kind: CommandKind::Session,
    requires: &[Requirement::Mesh],
    run: export_stl,
};

pub const EXPORT_VOL: CommandSpec = CommandSpec {
    id: "mesh.export.vol",
    label: "Export Netgen Mesh",
    params: r#"{"path": "part.vol", "materials"?: ["core", "air"], "boundaries"?: ["outer", "joint"]} — writes a linear XY Tri3/Quad4 or 3D Tet4/Hex8 mesh in meters. A path without an extension receives .vol. The optional materials list names element sets that partition the mesh into domains. With no list, each cell takes its section material name, CAD body name, or default, in that order. Boundary sets name exterior or shared edges in 2D and faces in 3D. Other boundaries use qualified CAD names, default or interface. Replies {path, dimension, points, cells, facets, coordinate_unit, domains: [{number, name, source}]}. Source is element_set, section_material, cad_body, or unassigned."#,
    form: Some(super::forms::EXPORT_VOL),
    kind: CommandKind::Session,
    requires: &[Requirement::Mesh],
    run: export_vol,
};

pub const DELAUNAY_POINTS: CommandSpec = CommandSpec {
    id: "mesh.delaunay.points",
    label: "Delaunay of Points",
    params: r#"{"points": [[x, y, z], ...] (at most 20000)} — the exact Delaunay tetrahedralization (a debugging report; the model is not changed): {"dimension", "vertices", "duplicates": [[point, kept point], ...], "tets": [[i, j, k, l], ...]} with 0-based point indices in tet4 order; collinear or coplanar points give no tets"#,
    form: Some(super::forms::DELAUNAY_POINTS),
    kind: CommandKind::Model,
    requires: &[],
    run: delaunay_points,
};

/// The most points `mesh.delaunay.points` takes (its report lists every tetrahedron).
const DELAUNAY_MAX_POINTS: usize = 20_000;

fn delaunay_points(_: &mut Session, p: &Value) -> Result<Value> {
    let points = points(p, "points", DELAUNAY_MAX_POINTS)?;
    let tri = Triangulation::new(&points)?;
    tri.verify()?;
    let duplicates: Vec<[u32; 2]> = (0..points.len() as u32).filter_map(|v| tri.duplicate_of(v).map(|d| [v, d])).collect();
    let tets: Vec<[u32; 4]> = tri.finite_tets().map(|(_, vs)| vs).collect();
    Ok(json!({
        "dimension": tri.dimension(),
        "vertices": points.len() - duplicates.len(),
        "duplicates": duplicates,
        "tets": tets,
    }))
}

pub const SURFACE_CHECK: CommandSpec = CommandSpec {
    id: "mesh.surface.check",
    label: "Check Boundary Surface",
    params: r#"{"body": "Body1", "tolerance"?: 0.05 (default 1e-3 of the body's bounding-box diagonal)} or {"surface": 0}, optional "weld": 1e-9 (0 or 1e-15..=1e-3 of the bounding-box diagonal), "weld_distance": length (default: the surface's own, twice SolidCraft's linear tolerance for a tessellated body, 0 for an imported mesh), "feature_angle": 45 (degrees, (0, 180]) — welds the tessellated body or imported surface and checks it can bound a volume mesh: closed, manifold, outward, no self-intersections; reports shells, genus, volume and feature edges (a design body's faces with exact surfaces have no sharp edges inside), or the located defects; for a design body also `reversed_facets` (per face: `face`, `triangles`, `worst_angle` in degrees, `at`), the faces whose tessellation has triangles facing the other way from the face, a defect of the kernel's tessellation, each also a `warnings` entry (a warning: the surface is still checked)"#,
    form: Some(super::forms::SURFACE_CHECK),
    kind: CommandKind::Model,
    requires: &[Requirement::Geometry],
    run: surface_check,
};

pub const TET_GENERATE: CommandSpec = CommandSpec {
    id: "mesh.tet.generate",
    label: "Generate Tet Mesh",
    params: r#"{"body": "Body1" or "bodies": ["Body1", "Body2"] (optional, mutually exclusive, each body once, only design bodies with a B-rep), "meshing"?: {"type": "automatic"} (default, optional named interfaces), {"type": "independent"} or {"type": "together", "interfaces": [{"name": "Joint", "a": {"body":"A","face":"F1"}, "b": {"body":"B","face":"F2"}}]}. Automatic and independent modes mesh every body unless a selection is given. Automatic mode uses one size and tolerance for several bodies from their joint bounding box. It tries to freeze one triangulation on touching faces and merge matching nodes. The reply lists shared and refused pairs under `shared`, joined, nonconforming or separated faces under `interfaces` (a joined pair whose faces really stand apart, or reach into each other, on their exact surfaces past twice the kernel's tolerance has `gap` or `overlap`, the largest distance, and a warning: the join closed it as if they touched; a joined pair with element faces left unmerged on it has `open_faces` and a warning), and warnings for unmatched meshes. Independent mode sizes each body separately and never joins nodes. Together mode regenerates only the paired bodies as distinct linear Tet4 regions. Leave the selection empty to infer it from the pairs, or list exactly the participating bodies. Each pair requires full matching planar faces on opposite material sides. The finer body target and local sizes control the shared surface. Together mode fails without changing the model if any required triangle or node cannot be shared. Its tetrahedron limit covers both temporary recovery cells and the combined output, subject to the session cap. Both joining modes accept the same named pairs and create a geometry set for both sides only when every pair under that name matches in full. Automatic mode reports unmatched pairs as warnings. All modes accept "tolerance": 0.05 (chordal tolerance of the tessellation, a length, default 1e-3 of the applicable bounding-box diagonal), "weld": 1e-9 (fraction of the bounding-box diagonal, 0 or 1e-15..=1e-3), "weld_distance": length (default the surface's own: twice the kernel linear tolerance for a design body; the larger of this and weld times the diagonal is used), "feature_angle": 45 (degrees), optional "size": length (target edge length; default the global size (mesh.size.global), else a twentieth of the bounding-box diagonal), "order": "linear" | "quadratic" (tet4 or tet10; quadratic mid-edge nodes lie on the B-rep faces), "quality": true (false: the raw constrained Delaunay tetrahedralization), "quality_target": 40 (degrees: tetrahedra whose smallest dihedral-angle sine is at least sin of this are left alone by improvement, 5..=60), "curvature_angle": 22.5 (degrees per element along curved boundary, 0 for none, at most 90), "grading": 0.3 (largest size change per unit length, 0.05..=2; default the model's growth rate, mesh.size.growth), "max_passes": 200 (improvement passes, 0..=200: a bound on the work; improvement ends by itself after three passes that raise neither the worst quality at all nor a thresholded mean by 1e-4), "max_points": 1000000 (1..=20000000), "max_steiner": 50000 (0..=10000000), "max_tets": 5000000 (1..=50000000) — the constrained Delaunay tetrahedralization of the welded boundary (every boundary triangle a union of tet faces), refined to the size field with its boundary vertices on the B-rep faces, smoothed and improved (Delaunay refinement, ODT smoothing, Klingner–Shewchuk improvement), with a quality report. Replaces the mesh of each body it meshes (its elements and the nodes only they use; other bodies' meshes stay; the reply's `replaced`, `stale_sets` and `results_cleared` say what went), adds the elements and their nodes (labels after the largest existing ones), tags the elements with the body and each boundary element face with its geometry face, and fails, changing nothing, if a surface is invalid or a mesh does not pass the validity gate. An open-edge failure suggests mesh.surface.check and an explicit weld_distance or weld only for a confirmed small seam: keep it below features to preserve; the default does not cover every boolean retry displacement, and welding does not repair inconsistent face orientation. Edge seeds (mesh.seed.edge) divide their edges at the seeded nodes, and the size field grades from them; size controls (mesh.size.set) refine it, graded at the model's growth rate (mesh.size.growth) unless `grading` is given. Reports the totals and, under `bodies`, each body's counts, size, quality report (its `unsnapped` counts the boundary nodes left off their exact face or curve, where moving one would spoil an element, `snap_gap` is the furthest of them, `exact_fallbacks` counts the projections onto a free-form face's exact surface (a spline's, from the geometry kernel) that found no point near the face and kept the tessellation's, and `exact_faces_missing` the free-form faces with no exact surface, left whole on their tessellation) and `seeds` (per seeded edge, the mesh edges along it)"#,
    form: Some(super::forms::TET),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: tet_generate,
};

/// The most Steiner points and tetrahedra `mesh.tet.generate` may be asked for.
const TET_MAX_STEINER: u64 = 10_000_000;
const TET_MAX_TETS: u64 = 50_000_000;
const TET_MAX_POINTS: u64 = 20_000_000;
const TET_MAX_PASSES: u64 = fieldcraft_mesh::tet::improve::MAX_PASSES as u64;

/// An optional whole-number parameter in `range`.
pub(super) fn optional_count(p: &Value, key: &str, default: u64, range: std::ops::RangeInclusive<u64>) -> Result<usize> {
    let v = match p.get(key) {
        None => default,
        Some(v) => v.as_u64().filter(|n| range.contains(n)).ok_or_else(|| EngineError::param(key, whole_in(&range)))?,
    };
    usize::try_from(v).map_err(|_| EngineError::param(key, whole_in(&range)))
}

/// A whole number in `range`, as a problem's kind.
pub(super) fn whole_in(range: &std::ops::RangeInclusive<u64>) -> ProblemKind {
    let int = |n: u64| i64::try_from(n).unwrap_or(i64::MAX);
    ProblemKind::NotAWholeNumber { min: int(*range.start()), max: int(*range.end()) }
}

/// The boundary options of `mesh.surface.check`, `mesh.tet.generate` and the hex meshers.
pub(super) fn surface_options(p: &Value, mesh: &SurfaceMesh) -> Result<SurfaceOptions> {
    let defaults = SurfaceOptions::default();
    Ok(SurfaceOptions {
        weld_tolerance: optional_number(p, "weld", defaults.weld_tolerance)?,
        weld_distance: optional_number(p, "weld_distance", mesh.weld_distance)?,
        feature_angle: optional_number(p, "feature_angle", defaults.feature_angle)?,
    })
}

/// An optional number in `range`.
pub(super) fn number_in(p: &Value, key: &str, default: f64, range: std::ops::RangeInclusive<f64>) -> Result<f64> {
    let v = optional_number(p, key, default)?;
    if range.contains(&v) { Ok(v) } else { Err(EngineError::param(key, ProblemKind::NotInRange { min: *range.start(), max: *range.end() })) }
}

/// The quality options of `mesh.tet.generate`, and whether the quality stage runs at all.
pub(super) fn quality_options(p: &Value, max_tets: u64) -> Result<(QualityOptions, bool)> {
    let d = QualityOptions::default();
    let size = match p.get("size") {
        None => None,
        Some(v) => Some(
            v.as_f64()
                .filter(|h| *h > 0.0 && h.is_finite() && *h <= fieldcraft_model::MAX_COORD)
                .ok_or_else(|| EngineError::param("size", ProblemKind::NotPositive))?,
        ),
    };
    let order = match p.get("order") {
        None => Order::Linear,
        Some(v) => match v.as_str() {
            Some("linear") => Order::Linear,
            Some("quadratic") => Order::Quadratic,
            _ => return Err(EngineError::param("order", ProblemKind::NotAChoice)),
        },
    };
    let target = number_in(p, "quality_target", 40.0, 5.0..=60.0)?;
    let improve_options = ImproveOptions {
        max_passes: optional_count(p, "max_passes", d.improve_options.max_passes as u64, 0..=TET_MAX_PASSES)?,
        good: fieldcraft_mesh::tet::geometry::sin_cos(target.to_radians()).0,
        ..d.improve_options
    };
    let quality = super::opt::<bool>(p, "quality")?.unwrap_or(true);
    if !quality && order == Order::Quadratic {
        return Err(EngineError::Params("quadratic elements need the quality stage (`quality`: true)".into()));
    }
    let options = QualityOptions {
        size,
        curvature_angle: number_in(p, "curvature_angle", d.curvature_angle.to_degrees(), 0.0..=90.0)?.to_radians(),
        grading: number_in(p, "grading", d.grading, 0.05..=2.0)?,
        improve_options,
        order,
        max_tets: optional_count(p, "max_tets", max_tets, 1..=TET_MAX_TETS)?,
        max_points: optional_count(p, "max_points", d.max_points as u64, 1..=TET_MAX_POINTS)?,
        ..d
    };
    Ok((options, quality))
}

/// The exact surfaces of a body's faces, for the quality stage's projections (none when the
/// kernel cannot give them: the stage then keeps to the tessellation). Projection keeps each
/// face's own geometry ([`fieldcraft_geometry::Shape::projection_surfaces`]): an absorbed face's
/// nodes snap to the pieces they lie on (`pieces`), not to the surface it was absorbed into.
pub fn analytic_surfaces(shape: &fieldcraft_geometry::Shape) -> Vec<Option<AnalyticSurface>> {
    shape.projection_surfaces().unwrap_or_default().into_iter().map(|f| f.map(analytic_surface)).collect()
}

pub(crate) fn analytic_surface(f: fieldcraft_geometry::FaceSurface) -> AnalyticSurface {
    use fieldcraft_geometry::FaceSurface as F;
    match f {
        F::Plane { normal, point } => AnalyticSurface::Plane { normal, point },
        F::Cylinder { origin, axis, radius } => AnalyticSurface::Cylinder { origin, axis, radius },
        F::Cone { apex, axis, half_angle } => AnalyticSurface::Cone { apex, axis, half_angle },
        F::Sphere { center, radius } => AnalyticSurface::Sphere { center, radius },
        F::Torus { center, axis, major, minor } => AnalyticSurface::Torus { center, axis, major, minor },
    }
}

/// The B-rep pieces of `shape`'s merged faces (virtual topology) for a projection target built
/// on its tessellation whose triangles lie on the B-rep faces `tri_piece`
/// ([`fieldcraft_geometry::Shape::tessellate_pieces`]): a merged face on no one surface then
/// projects onto each piece's own; none when no face is merged.
pub(crate) fn pieces(shape: &fieldcraft_geometry::Shape, tri_piece: &[u32]) -> fieldcraft_mesh::tet::geometry::Pieces {
    if !shape.has_merged_faces() {
        return fieldcraft_mesh::tet::geometry::Pieces::default();
    }
    let analytic = shape.brep_face_surfaces().unwrap_or_default().into_iter().map(|f| f.map(analytic_surface)).collect();
    fieldcraft_mesh::tet::geometry::Pieces { tri_piece: tri_piece.to_vec(), analytic }
}

/// A [`TetQuality`] as JSON: the `quality` object under each body of a `mesh.tet.generate`
/// reply — the mesh's element count and quality metrics.
pub(super) fn quality_json(q: &TetQuality) -> Value {
    json!({
        "tets": q.tets,
        "min_dihedral": q.min_dihedral,
        "max_dihedral": q.max_dihedral,
        "min_radius_ratio": q.min_radius_ratio,
        "mean_radius_ratio": q.mean_radius_ratio,
        "min_scaled_jacobian": q.min_scaled_jacobian,
        "mean_scaled_jacobian": q.mean_scaled_jacobian,
        "slivers": q.slivers,
        "inadmissible": q.inadmissible,
    })
}

/// One body's tetrahedra, ready to add, with what its report needs of the surface and the CDT.
pub(super) struct BodyTets {
    pub(super) name: String,
    pub(super) face_names: Vec<String>,
    pub(super) mesh: QualityMesh,
    /// Local nodes with a shared vertex ID from joint boundary recovery.
    pub(super) shared_nodes: BTreeMap<u32, u32>,
    steiner: usize,
    cavities: usize,
    surface_volume: f64,
}

impl BodyTets {
    pub(super) fn new(name: String, face_names: Vec<String>, mesh: QualityMesh, steiner: usize, cavities: usize, surface_volume: f64) -> Self {
        BodyTets { name, face_names, mesh, steiner, cavities, surface_volume, shared_nodes: BTreeMap::new() }
    }
}

/// Keep the face order, analytic data, and feature treatment identical in both recoveries.
pub(super) struct TetBoundary {
    pub(super) soup: CanonicalSoup,
    pub(super) surface: BoundarySurface,
    pub(super) analytic: Vec<Option<AnalyticSurface>>,
}

pub(super) fn tet_boundary(input: &super::hex::Input, shape: Option<&fieldcraft_geometry::Shape>, p: &Value, several: bool) -> Result<TetBoundary> {
    fieldcraft_model::progress::stage(&format!("{}: boundary", input.name), None, "");
    let soup = CanonicalSoup::new(&input.mesh.positions, &input.mesh.triangles, &input.mesh.tri_face)?;
    let analytic = soup.analytic(&shape.map(analytic_surfaces).unwrap_or_default());
    let surface = BoundarySurface::new(&soup.positions, &soup.triangles, &soup.tri_face, &surface_options(p, &input.mesh)?)
        .map_err(|e| super::hex::surface_body(input, e, !several))
        .map_err(tet_boundary_error)?
        .smooth_inside(&smooth_faces(&analytic));
    Ok(TetBoundary { soup, surface, analytic })
}

/// Mesh one body; the model is not touched. With `several` bodies an error names the body.
pub(super) fn mesh_body(
    design: Option<&fieldcraft_geometry::Design>,
    p: &Value,
    input: super::hex::Input,
    cdt: &CdtOptions,
    options: &QualityOptions,
    quality: bool,
    several: bool,
) -> Result<BodyTets> {
    let mesh = || -> Result<BodyTets> {
        // The exact faces of the body's B-rep: closed forms, and the kernel's surfaces of the rest.
        let shape = design.and_then(|d| d.body(&input.name));
        let TetBoundary { soup, surface, analytic } = tet_boundary(&input, shape, p, several)?;
        fieldcraft_model::progress::stage(&format!("{}: Delaunay", input.name), None, "");
        let tets = tetrahedralize(&surface, cdt)?;
        let mut mesh = if quality {
            let frozen_faces = options.frozen_faces.iter().filter_map(|&f| soup.canonical_tag(f)).collect();
            let options = QualityOptions { seeds: input.seeds.clone(), frozen_faces, ..options.clone() };
            let freeform = shape
                .and_then(|s| s.exact_faces().ok())
                .map(|exact| std::sync::Arc::new(SoupFaces { exact, original: soup.faces.clone() }) as std::sync::Arc<dyn ExactFaceSurfaces>);
            quality_mesh_exact(&surface, &tets, analytic, freeform, &options)?
        } else {
            raw_mesh(&surface, &tets)?
        };
        soup.restore_tags(&mut mesh);
        Ok(BodyTets::new(input.name.clone(), input.face_names.clone(), mesh, tets.steiner.len(), tets.stats.cavities, surface.volume()))
    };
    mesh().map_err(|e| if several { EngineError::context(format!("body `{}`", input.name), e) } else { e })
}

/// A body's free-form exact surfaces ([`fieldcraft_geometry::Shape::exact_faces`]) by the
/// canonical soup's face tags (`original[c]`: the body's face of canonical tag `c`).
struct SoupFaces {
    exact: fieldcraft_geometry::exact::ExactFaces,
    original: Vec<u32>,
}

impl ExactFaceSurfaces for SoupFaces {
    fn has(&self, face: u32) -> bool {
        self.original.get(face as usize).is_some_and(|&f| self.exact.has(f))
    }

    fn closest(&self, face: u32, p: [f64; 3]) -> Option<[f64; 3]> {
        self.exact.closest(*self.original.get(face as usize)?, p)
    }
}

/// An open boundary may be a tessellation seam, but its size and intent cannot be inferred from
/// the listed edges. Keep the defects and their units; offer an explicit, conservative retry.
fn tet_boundary_error(error: fieldcraft_mesh::Error) -> fieldcraft_mesh::Error {
    match error {
        fieldcraft_mesh::Error::Surface(defects) if defects.listed.iter().any(|d| matches!(d, Defect::OpenEdge { .. })) => {
            fieldcraft_mesh::Error::Measured(
                fieldcraft_mesh::Kind::Surface,
                defects.message().then(fieldcraft_mesh::message![
                    "; inspect with mesh.surface.check. For a confirmed small seam, retry with weld_distance (a length) or weld (a fraction of the diagonal), smaller than features to preserve. Repair orientation or nonmanifold defects in the source surface; welding does not fix them."
                ]),
            )
        }
        error => error,
    }
}

fn tet_generate(s: &mut Session, p: &Value) -> Result<Value> {
    let (mode, names) = tet_join::selection(s, p)?;
    let p = super::sizes::sized(s, p);
    // Only automatic joining uses a common size and tolerance and merges matching nodes.
    let (p, joint) = if matches!(mode, tet_join::Mode::Automatic(_)) {
        super::hex::one_size(s, &p, &names, 1.0 / fieldcraft_mesh::tet::DEFAULT_ELEMENTS_ACROSS)?
    } else {
        (p, None)
    };
    let p = &p;
    let (options, quality) = quality_options(p, s.limits.max_tets as u64)?;
    let cdt_options =
        CdtOptions { max_steiner: optional_count(p, "max_steiner", s.limits.max_steiner as u64, 0..=TET_MAX_STEINER)?, max_tets: options.max_tets };
    let request = tet_join::Request { params: p, names: &names, cdt: &cdt_options, options: &options, quality, diagonal: joint };
    let (meshed, shared) = tet_join::share(s, &mode, &request)?;

    // Replace the bodies' meshes (replace.rs); other bodies and the definitions stay.
    let cleared = super::replace::clear(&mut s.model, meshed.iter().map(|b| b.name.as_str()));
    let mut bodies = Vec::with_capacity(meshed.len());
    let mut labels = BTreeMap::new();
    let mut reused = 0;
    for b in &meshed {
        let (first_node, first_element) = if b.shared_nodes.is_empty() {
            add_tets(&mut s.model, &b.name, &b.face_names, &b.mesh)?
        } else {
            add_shared_tets(&mut s.model, b, &mut labels, &mut reused)?
        };
        let r = &b.mesh.report;
        bodies.push(json!({
            "body": b.name,
            "nodes": b.mesh.points.len(),
            "elements": b.mesh.elements.len(),
            "first_node": first_node,
            "first_element": first_element,
            "steiner": b.steiner,
            "cavities": b.cavities,
            "boundary_faces": b.mesh.boundary.len(),
            "volume": r.volume,
            "boundary_volume": r.boundary_volume,
            "surface_volume": b.surface_volume,
            "size": r.size,
            "quality": {
                "cdt": quality_json(&r.input),
                "mesh": quality_json(&r.output),
                "refined": r.refine.iter().map(|x| x.interior + x.boundary).sum::<usize>(),
                "odt_moves": r.odt_moves,
                "improvement": {"passes": r.improve.passes, "smoothed": r.improve.smoothed, "topological": r.improve.topological, "inserted": r.improve.inserted},
                "straightened": r.straightened,
                "unsnapped": r.unsnapped,
                "snap_gap": r.snap_gap,
                "exact_fallbacks": r.exact_fallbacks,
                "exact_faces_missing": r.exact_faces_missing,
                "stopped": r.stopped,
            },
            "seeds": r.seeds.iter().map(|(name, count, edges)| json!({"edge": name, "count": count, "mesh_edges": edges})).collect::<Vec<_>>(),
        }));
    }
    // Touching bodies join where their element faces match node for node; the rest are listed
    // as not conforming, with a warning per pair of bodies.
    let mut joined = match joint {
        Some(diagonal) => {
            let mut model = s.model.clone();
            let (interfaces, warnings) = super::hex::join_bodies(s, &mut model, p, &names, diagonal)?;
            s.model = model;
            Some((interfaces, warnings))
        }
        None if matches!(mode, tet_join::Mode::Together(_)) => Some((Vec::new(), Vec::new())),
        None => None,
    };
    // Count each reused label once, even at a junction of several interfaces.
    let merged = reused
        + joined
            .iter()
            .flat_map(|(interfaces, _)| interfaces)
            .filter(|i| i["joined"] == "merged")
            .filter_map(|i| i["nodes"].as_u64())
            .filter_map(|n| usize::try_from(n).ok())
            .sum::<usize>();
    if let Some((interfaces, warnings)) = &mut joined {
        tet_join::name_interfaces(&mut s.model, &mode, interfaces, warnings)?;
        // Faces joined as touching that stand apart, or reach into each other, on the exact
        // geometry: the merge moves one face onto the other without a word, and
        // whether faces that far apart are joined at all depends on the element size.
        let on_faces = joined_nodes(&s.model, interfaces)?;
        let mut skins = BTreeMap::new();
        for i in interfaces.iter_mut().filter(|i| i["joined"] == "merged") {
            let text = |v: &Value| v.as_str().map(str::to_string);
            let (Some(a), Some(b), Some(fa), Some(fb)) = (text(&i["bodies"][0]), text(&i["bodies"][1]), text(&i["faces"][0]), text(&i["faces"][1]))
            else {
                continue;
            };
            let (a, b, fa, fb) = (a.as_str(), b.as_str(), fa.as_str(), fb.as_str());
            for body in [a, b] {
                if !skins.contains_key(body) {
                    skins.insert(body.to_string(), BodySkin::of(s, body));
                }
            }
            let (Some(Some(on_a)), Some(Some(on_b))) = (skins.get(a), skins.get(b)) else { continue };
            let nodes = |body: &str, face: &str| on_faces.get(&(body.to_string(), face.to_string()));
            let (Some(here), Some(there)) = (nodes(a, fa), nodes(b, fb)) else { continue };
            // The command's model is in millimetres until it is stored.
            let shared = here.intersection(there).filter_map(|n| s.model.node(*n)).map(|n| n.xyz);
            let Some((gap, overlap)) = joined_apart(on_a.face(fa), on_b.face(fb), shared) else { continue };
            if gap > 0.0 {
                i["gap"] = json!(gap);
                warnings.push(format!(
                    "`{a}` and `{b}` were joined across a gap of up to {} (faces `{fa}` and `{fb}`): the mesh closes it as if they touched, and at another element size they may stay apart; close the gap in the geometry if they should touch, or mesh them apart (\"meshing\": {{\"type\": \"independent\"}}) and add contact if they should not",
                    crate::units::shown_length(s, gap)
                ));
            }
            if overlap > 0.0 {
                i["overlap"] = json!(overlap);
                warnings.push(format!(
                    "`{a}` and `{b}` were joined where they overlap by up to {} (faces `{fa}` and `{fb}`): the mesh moves one face onto the other, so they are meshed slightly smaller than drawn, and at another element size they may not be joined; take the overlap out of one of them in the geometry",
                    crate::units::shown_length(s, overlap)
                ));
            }
        }
        // A face reported as shared can still be left open where the two meshes did not meet node
        // for node: free element faces lying on each other, on the two joined faces.
        if interfaces.iter().any(|i| i["joined"] == "merged") {
            let tol = super::nodes::tolerance(&s.model, &json!({}))?;
            let cracks = fieldcraft_mesh::nodes::duplicates(&s.model, tol)?.cracks;
            for i in interfaces.iter_mut().filter(|i| i["joined"] == "merged") {
                let text = |v: &Value| v.as_str().map(str::to_string);
                let (Some(a), Some(b), Some(fa), Some(fb)) =
                    (text(&i["bodies"][0]), text(&i["bodies"][1]), text(&i["faces"][0]), text(&i["faces"][1]))
                else {
                    continue;
                };
                let empty = BTreeSet::new();
                let here = on_faces.get(&(a.clone(), fa.clone())).unwrap_or(&empty);
                let there = on_faces.get(&(b.clone(), fb.clone())).unwrap_or(&empty);
                let on = |n: &u32| here.contains(n) || there.contains(n);
                let open = cracks.iter().filter(|f| s.model.face_nodes(**f).is_some_and(|nodes| !nodes.is_empty() && nodes.iter().all(on))).count();
                if open > 0 {
                    i["open_faces"] = json!(open);
                    warnings.push(format!(
                        "`{a}` and `{b}` were joined at faces `{fa}` and `{fb}`, but {open} element face{} there did not meet the other mesh node for node, so the mesh is cracked there; mesh them at another size, or with Partitioned (mesh.cells), which ties them",
                        if open == 1 { "" } else { "s" }
                    ));
                }
            }
        }
    }
    let sum = |f: fn(&BodyTets) -> f64| meshed.iter().map(f).sum::<f64>();
    let count = |f: fn(&BodyTets) -> usize| meshed.iter().map(f).sum::<usize>();
    let first = bodies.first();
    let mut reply = json!({
        "kind": meshed.first().map(|b| b.mesh.kind.name()),
        "nodes": count(|b| b.mesh.points.len()).saturating_sub(merged),
        "elements": count(|b| b.mesh.elements.len()),
        "first_node": first.map(|b| b["first_node"].clone()),
        "first_element": first.map(|b| b["first_element"].clone()),
        "boundary_faces": count(|b| b.mesh.boundary.len()),
        "volume": sum(|b| b.mesh.report.volume),
        "boundary_volume": sum(|b| b.mesh.report.boundary_volume),
        "surface_volume": sum(|b| b.surface_volume),
        "bodies": bodies,
    });
    if matches!(mode, tet_join::Mode::Together(_)) {
        reply["meshing"] = json!("together");
    }
    if let Some((interfaces, warnings)) = joined {
        reply["interfaces"] = json!(interfaces);
        reply["warnings"] = json!(warnings);
        reply["shared"] = json!({"faces": shared.pairs, "refused": shared.refused});
    }
    Ok(cleared.report(s, reply))
}

/// The mesh nodes on each face of the merged `interfaces`, by body and face.
fn joined_nodes(model: &fieldcraft_model::Model, interfaces: &[Value]) -> Result<BTreeMap<(String, String), BTreeSet<u32>>> {
    let tags = model.classification();
    let mut of_tag: BTreeMap<u32, Vec<(String, String)>> = BTreeMap::new();
    for i in interfaces.iter().filter(|i| i["joined"] == "merged") {
        for k in 0..2 {
            let (Some(body), Some(face)) = (i["bodies"][k].as_str(), i["faces"][k].as_str()) else { continue };
            for tag in tags.tags_selected_by(&GeometryRef::face(body, face)?) {
                let of = of_tag.entry(tag).or_default();
                let key = (body.to_string(), face.to_string());
                if !of.contains(&key) {
                    of.push(key);
                }
            }
        }
    }
    let mut nodes: BTreeMap<(String, String), BTreeSet<u32>> = BTreeMap::new();
    for (&element, c) in tags.elements() {
        for (&face, tag) in &c.faces {
            for key in of_tag.get(tag).into_iter().flatten() {
                nodes.entry(key.clone()).or_default().extend(model.face_nodes(fieldcraft_model::ElementFace { element, face }).into_iter().flatten());
            }
        }
    }
    Ok(nodes)
}

/// A body's tessellation and exact surfaces, read once for all the faces it is joined at.
struct BodySkin {
    mesh: SurfaceMesh,
    /// Name and closed-form surface of each face, in the order of `mesh.tri_face`.
    faces: Vec<(String, Option<AnalyticSurface>)>,
}

/// One face of a [`BodySkin`]: its surface, 1 where the surface's normal points out of the body and −1 where it
/// points into it, and the tessellation's weld distance.
type SkinFace<'a> = (&'a AnalyticSurface, f64, f64);

impl BodySkin {
    /// `None` without the body, or where it does not tessellate: what stands apart is then not said, and the mesh stays.
    fn of(s: &Session, body: &str) -> Option<Self> {
        let shape = s.design.as_deref().and_then(|d| d.body(body))?;
        let mesh = shape.tessellate(fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE * shape.size().ok()?).ok()?;
        let faces = shape.faces().iter().map(|f| f.name.clone()).zip(analytic_surfaces(shape)).collect();
        Some(Self { mesh, faces })
    }

    /// The face `name`; `None` where there is none or it has no closed-form surface.
    fn face(&self, name: &str) -> Option<SkinFace<'_>> {
        let index = self.faces.iter().position(|(n, _)| n == name)?;
        let surface = self.faces.get(index)?.1.as_ref()?;
        let outward = self.mesh.triangles.iter().zip(&self.mesh.tri_face).filter(|(_, g)| **g as usize == index).find_map(|(t, _)| {
            let p = |k: usize| self.mesh.positions.get(t[k] as usize).copied();
            let (a, b, c) = (p(0)?, p(1)?, p(2)?);
            let (u, v) = ([0, 1, 2].map(|j| b[j] - a[j]), [0, 1, 2].map(|j| c[j] - a[j]));
            let n = surface.normal_at(surface.project(a)?)?;
            let along = n[0] * (u[1] * v[2] - u[2] * v[1]) + n[1] * (u[2] * v[0] - u[0] * v[2]) + n[2] * (u[0] * v[1] - u[1] * v[0]);
            (along != 0.0).then(|| along.signum())
        })?;
        Some((surface, outward, self.mesh.weld_distance))
    }
}

/// How far the faces `a` and `b` of two bodies, joined as touching, really stand apart (a gap) or
/// reach into each other (an overlap), in mm, on their exact surfaces: at each of the nodes `shared` by both, from
/// its foot on one surface to the other surface, the sign by the outward normal; past the tessellation's weld
/// distance (twice the kernel's tolerance: within it faces touch). `None` where a face has no closed-form surface.
fn joined_apart(a: Option<SkinFace>, b: Option<SkinFace>, shared: impl Iterator<Item = [f64; 3]>) -> Option<(f64, f64)> {
    let ((from, outward, skin_a), (onto, _, skin_b)) = (a?, b?);
    let skin = skin_a.max(skin_b);
    let (mut gap, mut overlap) = (0.0f64, 0.0f64);
    for p in shared {
        let Some(q) = from.project(p) else { continue };
        let (Some(r), Some(n)) = (onto.project(q), from.normal_at(q)) else { continue };
        let d = [r[0] - q[0], r[1] - q[1], r[2] - q[2]];
        let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        if len <= skin {
            continue;
        }
        if outward * (d[0] * n[0] + d[1] * n[1] + d[2] * n[2]) > 0.0 { gap = gap.max(len) } else { overlap = overlap.max(len) }
    }
    Some((gap, overlap))
}

/// Add one body's elements after the model's largest labels, tagging them with the body and each
/// boundary element face with its geometry face; returns the first node and element labels.
pub(super) fn add_tets(model: &mut fieldcraft_model::Model, body: &str, face_names: &[String], mesh: &QualityMesh) -> Result<(u32, u32)> {
    let (first_node, first_element) = super::fresh_labels(model, mesh.points.len(), mesh.elements.len())?;
    for (i, xyz) in mesh.points.iter().enumerate() {
        model.set_node(first_node + i as u32, *xyz)?;
    }
    add_tet_elements(model, body, face_names, mesh, first_element, |v| first_node.checked_add(v))?;
    Ok((first_node, first_element))
}

/// Allocate a shared CDT vertex once. Equal coordinates away from a selected interface
/// never imply a shared node. Each body still owns its elements and CAD classification.
fn add_shared_tets(model: &mut fieldcraft_model::Model, b: &BodyTets, labels: &mut BTreeMap<u32, u32>, reused: &mut usize) -> Result<(u32, u32)> {
    let count = b.shared_nodes.values().filter(|id| labels.contains_key(*id)).count();
    let (first, element) = super::fresh_labels(model, b.mesh.points.len() - count, b.mesh.elements.len())?;
    let mut next = first;
    let mut local = Vec::with_capacity(b.mesh.points.len());
    for (i, &xyz) in b.mesh.points.iter().enumerate() {
        let id = b.shared_nodes.get(&(i as u32));
        if let Some(&label) = id.and_then(|id| labels.get(id)) {
            local.push(label);
            continue;
        }
        model.set_node(next, xyz)?;
        if let Some(&id) = id {
            labels.insert(id, next);
        }
        local.push(next);
        next += 1;
    }
    add_tet_elements(model, &b.name, &b.face_names, &b.mesh, element, |v| local.get(v as usize).copied())?;
    *reused += count;
    Ok((local.into_iter().min().unwrap_or(first), element))
}

/// Write a body's connectivity and classification using its local-to-model node labels.
fn add_tet_elements(
    model: &mut fieldcraft_model::Model,
    body: &str,
    face_names: &[String],
    mesh: &QualityMesh,
    first_element: u32,
    node_label: impl Fn(u32) -> Option<u32>,
) -> Result<()> {
    let body_tag = model.geometry_tag(&GeometryRef::body(body)?)?;
    for (i, e) in mesh.elements.iter().enumerate() {
        let label = first_element + i as u32;
        let nodes = e
            .iter()
            .copied()
            .map(&node_label)
            .collect::<Option<Vec<_>>>()
            .ok_or_else(|| EngineError::Params(format!("missing node of element {label}")))?;
        model.set_element(label, mesh.kind, nodes)?;
        model.tag_element(label, body_tag)?;
    }
    let mut face_tags: Vec<Option<u32>> = vec![None; face_names.len()];
    for b in &mesh.boundary {
        let face = b.face as usize;
        let tag = match face_tags.get(face).copied().flatten() {
            Some(t) => t,
            None => {
                let name = face_names.get(face).ok_or_else(|| EngineError::Params(format!("boundary face {} has no geometry face", b.face)))?;
                let t = model.geometry_tag(&GeometryRef::face(body, name.clone())?)?;
                if let Some(slot) = face_tags.get_mut(face) {
                    *slot = Some(t);
                }
                t
            }
        };
        let number = b.element_face().ok_or_else(|| EngineError::Params(format!("boundary face {} has no element face number", b.opposite)))?;
        model.tag_element_face(first_element + b.tet, number, tag)?;
    }
    Ok(())
}

pub const PLANAR: CommandSpec = CommandSpec {
    id: "mesh.planar",
    label: "2D Section Mesh",
    params: r#"{"size": 1.0 (default the global size, mesh.size.global, else 1/25 of the region's bounding-box diagonal), "kind": "quad4|quad8|tri3|tri6" (default quad4), and either "polygon": [[x, y], ...] with optional "holes": [[[x, y], ...], ...] and "name": "Plane" (the body name its tags use), or "body": "Body1", "face": "F2:top", "tolerance": 0.05 (a planar face of an open design, parallel to XY); optional "max_elements": 1000000 (1..=4000000)} — meshes the planar region with 2D elements in the XY plane (a face at z = c is meshed at z = 0) for plane stress, plane strain or axisymmetric sections (x the radius, Y the axis): free quadrilaterals (or constrained Delaunay triangles) of about `size`, mid-side nodes on the boundary for quadratic kinds. Replaces the body's mesh (as mesh.tet.generate), then adds nodes and elements after the largest existing labels and tags them: the elements with the face (polygon: face `area` of body `name`), the boundary element edges with edges named after the neighbouring face of the body (polygon: `e1`, `e2`, … side by side, the outer loop then each hole, and vertices `v1`, … at the corners), so sets on those edges carry loads and boundary conditions"#,
    form: Some(super::forms::PLANAR),
    kind: CommandKind::Model,
    requires: &[],
    run: planar,
};

/// Most points of a `mesh.planar` polygon or hole, and most holes.
const PLANAR_MAX_POINTS: usize = 100_000;
const PLANAR_MAX_HOLES: usize = 10_000;
const PLANAR_MAX_ELEMENTS: u64 = 4_000_000;

/// A list of `[x, y]` points.
fn polygon(v: &Value, what: &str) -> Result<Vec<[f64; 2]>> {
    let bad = || EngineError::Params(format!("`{what}` must be a list of 3 to {PLANAR_MAX_POINTS} [x, y] points"));
    let raw = v.as_array().filter(|a| (3..=PLANAR_MAX_POINTS).contains(&a.len())).ok_or_else(bad)?;
    raw.iter()
        .map(|p| match p.as_array().map(Vec::as_slice) {
            Some([x, y]) => x.as_f64().zip(y.as_f64()).map(|(x, y)| [x, y]).filter(|c| c.iter().all(|v| v.is_finite())),
            _ => None,
        })
        .collect::<Option<Vec<_>>>()
        .ok_or_else(bad)
}

fn planar(s: &mut Session, p: &Value) -> Result<Value> {
    use fieldcraft_mesh::planar::{Curve, face_boundary, mesh_region};
    use fieldcraft_model::Entity;

    let p = &super::sizes::sized(s, p);
    let given = match p.get("size").filter(|v| !v.is_null()) {
        None => None,
        Some(v) => Some(v.as_f64().filter(|v| *v > 0.0 && v.is_finite()).ok_or_else(|| super::wrong(p, "size", ProblemKind::NotPositive))?),
    };
    let kind = match p.get("kind") {
        None => ElementKind::Quad4,
        Some(k) => k
            .as_str()
            .and_then(ElementKind::from_name)
            .filter(|k| k.dimension() == 2)
            .ok_or_else(|| EngineError::param("kind", ProblemKind::NotAChoice))?,
    };
    let opts = fieldcraft_mesh::quad::QuadOptions {
        max_elements: optional_count(p, "max_elements", 1_000_000, 1..=PLANAR_MAX_ELEMENTS)?,
        ..Default::default()
    };
    // The region's loops of curves, the body name, the face its elements fill, and each curve
    // id's edge name.
    let (loops, body, face, names): (Vec<Vec<Curve>>, String, String, BTreeMap<u32, String>) = match (p.get("polygon"), p.get("body")) {
        (Some(outer), None) => {
            let mut rings = vec![polygon(outer, "polygon")?];
            if let Some(h) = p.get("holes") {
                let list = h
                    .as_array()
                    .filter(|a| a.len() <= PLANAR_MAX_HOLES)
                    .ok_or_else(|| EngineError::Params(format!("`holes` must be a list of at most {PLANAR_MAX_HOLES} polygons")))?;
                for hole in list {
                    rings.push(polygon(hole, "holes")?);
                }
            }
            let name = match p.get("name") {
                None => "Plane".to_string(),
                Some(n) => n.as_str().map(str::to_string).ok_or_else(|| EngineError::param("name", ProblemKind::NotAName))?,
            };
            GeometryRef::body(name.clone())?;
            let mut id = 0u32;
            let mut names = BTreeMap::new();
            let loops = rings
                .into_iter()
                .map(|ring| {
                    ring.into_iter()
                        .map(|pt| {
                            id += 1;
                            names.insert(id, format!("e{id}"));
                            Curve { id: Some(id), points: vec![pt] }
                        })
                        .collect()
                })
                .collect();
            (loops, name, "area".to_string(), names)
        }
        (None, Some(_)) => {
            let face_name = p.get("face").and_then(Value::as_str).ok_or_else(|| EngineError::param("face", ProblemKind::NotAName))?;
            let (shape, mesh) = super::geometry::body_mesh(s, p)?;
            let face = shape.face_index(face_name).ok_or_else(|| EngineError::Params(format!("body `{}` has no face `{face_name}`", shape.name)))?;
            let b = face_boundary(&mesh.positions, &mesh.triangles, &mesh.tri_face, face, mesh.weld_distance)?;
            let names = shape.faces().iter().enumerate().map(|(i, f)| (i as u32, f.name.clone())).collect();
            (b.loops, shape.name.clone(), face_name.to_string(), names)
        }
        _ => return Err(EngineError::Params("give either `polygon` (and `holes`) or `body` with `face` and `tolerance`".into())),
    };
    let size = match given {
        Some(size) => size,
        None => super::sizes::DEFAULT_RELATIVE_SIZE * region_diagonal(&loops)?,
    };
    let m = mesh_region(&loops, kind, size, &opts)?;

    // Replace the body's mesh (replace.rs); other bodies and the definitions stay.
    let cleared = super::replace::clear(&mut s.model, [body.as_str()]);
    let (first_node, first_element) = super::fresh_labels(&s.model, m.nodes.len(), m.elements.len())?;
    for (i, xy) in m.nodes.iter().enumerate() {
        s.model.set_node(first_node + i as u32, [xy[0], xy[1], 0.0])?;
    }
    let region = s.model.geometry_tag(&GeometryRef::face(body.clone(), face.clone())?)?;
    for (i, nodes) in m.elements.iter().enumerate() {
        let label = first_element + i as u32;
        s.model.set_element(label, kind, nodes.iter().map(|v| first_node + v).collect())?;
        s.model.tag_element(label, region)?;
    }
    let mut tags: BTreeMap<u32, u32> = BTreeMap::new();
    for (e, edge, id) in &m.edges {
        let Some(name) = names.get(id) else { continue };
        let tag = match tags.get(id) {
            Some(t) => *t,
            None => {
                let t = s.model.geometry_tag(&GeometryRef::new(body.clone(), Entity::Edge(name.clone()))?)?;
                tags.insert(*id, t);
                t
            }
        };
        s.model.tag_element_edge(first_element + *e as u32, *edge, tag)?;
    }
    let polygon_input = p.get("polygon").is_some();
    if polygon_input {
        for (node, id) in &m.corners {
            let t = s.model.geometry_tag(&GeometryRef::new(body.clone(), Entity::Vertex(format!("v{id}")))?)?;
            s.model.tag_node(first_node + node, t)?;
        }
    }
    let edges: Vec<String> = tags.keys().filter_map(|id| names.get(id)).cloned().collect();
    let reply = json!({
        "body": body,
        "face": face,
        "kind": kind.name(),
        "nodes": m.nodes.len(),
        "elements": m.elements.len(),
        "first_node": first_node,
        "first_element": first_element,
        "edges": edges,
    });
    Ok(cleared.report(s, reply))
}

/// The diagonal of the bounding box of a planar region's loops; an error when it has no extent.
fn region_diagonal(loops: &[Vec<fieldcraft_mesh::planar::Curve>]) -> Result<f64> {
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in loops.iter().flatten().flat_map(|c| &c.points) {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let diagonal = (0..2).map(|k| (hi[k] - lo[k]).powi(2)).sum::<f64>().sqrt();
    if diagonal > 0.0 && diagonal.is_finite() { Ok(diagonal) } else { Err(EngineError::Params("the region has no extent".into())) }
}

/// The body `mesh.planar` fills: `body`, or the polygon's `name` (default `Plane`).
pub(super) fn planar_body(_: &Session, p: &Value) -> Result<Vec<String>> {
    let name = match (p.get("polygon"), p.get("body")) {
        (Some(_), None) => p.get("name").map_or(Some("Plane"), Value::as_str),
        (None, Some(b)) => b.as_str(),
        _ => None,
    };
    Ok(vec![name.ok_or_else(|| EngineError::Params("give either `polygon` or `body`".into()))?.to_string()])
}

fn node_add(s: &mut Session, p: &Value) -> Result<Value> {
    let l = label(p, "label")?;
    s.model.set_node(l, xyz(p, "xyz")?)?;
    Ok(json!({"label": l}))
}

fn node_remove(s: &mut Session, p: &Value) -> Result<Value> {
    s.model.remove_node(label(p, "label")?)?;
    Ok(Value::Null)
}

fn element_add(s: &mut Session, p: &Value) -> Result<Value> {
    let l = label(p, "label")?;
    let name = p.get("kind").and_then(Value::as_str).unwrap_or_default();
    let kind = ElementKind::from_name(name).ok_or_else(|| EngineError::Params(format!("unknown element kind `{name}`")))?;
    let nodes = labels(p, "nodes", ElementKind::Hex20.node_count())?;
    if nodes.len() != kind.node_count() {
        return Err(EngineError::Params(format!("{name} needs {} nodes, got {}", kind.node_count(), nodes.len())));
    }
    s.model.set_element(l, kind, nodes)?;
    Ok(json!({"label": l}))
}

fn member_kind(p: &Value) -> Result<ElementKind> {
    match p.get("kind").and_then(Value::as_str) {
        Some("beam2") => Ok(ElementKind::Beam2),
        Some("rod2") => Ok(ElementKind::Rod2),
        _ => Err(EngineError::Params("member kind must be beam2 or rod2".into())),
    }
}

/// The `divisions` parameter: at least `min`, adding at most `max_add` elements once the
/// `removed` ones it replaces are gone (`removed` is at most `min`).
fn member_divisions(p: &Value, min: usize, removed: usize, max_add: usize) -> Result<usize> {
    p.get("divisions").and_then(Value::as_u64).and_then(|n| usize::try_from(n).ok()).filter(|&n| n >= min && n - removed <= max_add).ok_or_else(
        || {
            EngineError::Params(if min > 1 {
                format!("member divisions must be at least {min} and within the mesh limit")
            } else {
                "member divisions exceed the mesh limit or are not positive".into()
            })
        },
    )
}

/// Interpolate `count - 1` internal node coordinates between `a` and `b`, refusing
/// divisions too fine for the stored coordinates before any model mutation.
fn plan_internal_nodes(a: [f64; 3], b: [f64; 3], count: usize) -> Result<Vec<[f64; 3]>> {
    if a == b {
        return Err(EngineError::Params("member ends must be distinct".into()));
    }
    let mut internal = Vec::with_capacity(count.saturating_sub(1));
    let mut prev = a;
    for i in 1..count {
        let t = i as f64 / count as f64;
        // From the start along the member: an axis on which the ends agree keeps their value
        // exactly, and each coordinate moves only towards the end, so a node that does not
        // advance lands on the one before it or on the end.
        let xyz = std::array::from_fn(|k| a[k] + (b[k] - a[k]) * t);
        if xyz == prev || xyz == b {
            return Err(EngineError::Params("member divisions are too fine for its coordinates".into()));
        }
        internal.push(xyz);
        prev = xyz;
    }
    Ok(internal)
}

/// Adds the `internal` nodes and returns the member's node chain from `start` to `end`.
fn write_member_nodes(model: &mut fieldcraft_model::Model, start: u32, end: u32, internal: &[[f64; 3]]) -> Result<Vec<u32>> {
    let mut next_node = model.last_node_label();
    let mut nodes = Vec::with_capacity(internal.len() + 2);
    nodes.push(start);
    for &xyz in internal {
        next_node = next_node.checked_add(1).ok_or_else(|| EngineError::Params("node labels exhausted".into()))?;
        model.set_node(next_node, xyz)?;
        nodes.push(next_node);
    }
    nodes.push(end);
    Ok(nodes)
}

fn write_straight_member(
    model: &mut fieldcraft_model::Model,
    start: u32,
    end: u32,
    internal: &[[f64; 3]],
    kind: ElementKind,
) -> Result<(Vec<u32>, Vec<u32>)> {
    let nodes = write_member_nodes(model, start, end, internal)?;
    let mut next_element = model.last_element_label();
    let mut elements = Vec::with_capacity(internal.len() + 1);
    for ends in nodes.windows(2) {
        next_element = next_element.checked_add(1).ok_or_else(|| EngineError::Params("element labels exhausted".into()))?;
        model.set_element(next_element, kind, ends.to_vec())?;
        elements.push(next_element);
    }
    Ok((nodes, elements))
}

fn member_create(s: &mut Session, p: &Value) -> Result<Value> {
    let start = label(p, "start")?;
    let end = label(p, "end")?;
    let a = s.model.node(start).ok_or_else(|| EngineError::Params(format!("unknown start node {start}")))?.xyz;
    let b = s.model.node(end).ok_or_else(|| EngineError::Params(format!("unknown end node {end}")))?.xyz;
    let count = member_divisions(p, 1, 0, MAX_ELEMENTS.saturating_sub(s.model.elements().len()))?;
    if count.saturating_sub(1) > fieldcraft_model::MAX_NODES.saturating_sub(s.model.nodes().len()) {
        return Err(EngineError::Params("member exceeds the node limit".into()));
    }
    let kind = member_kind(p)?;
    let internal = plan_internal_nodes(a, b, count)?;
    let (nodes, elements) = write_straight_member(&mut s.model, start, end, &internal, kind)?;
    Ok(json!({"nodes": nodes, "elements": elements}))
}

fn member_array(s: &mut Session, p: &Value) -> Result<Value> {
    let set_name =
        p.get("set").and_then(Value::as_str).filter(|n| !n.is_empty()).ok_or_else(|| EngineError::Params("set name is required".into()))?;
    let resolved = s.model.resolve_set(set_name)?;
    if resolved.elements.is_empty() {
        return Err(EngineError::Params(format!("set `{set_name}` has no elements to array")));
    }
    let delta = xyz(p, "delta")?;
    if !delta.iter().all(|v| v.is_finite()) || delta == [0.0; 3] {
        return Err(EngineError::Params("array delta must be finite and nonzero".into()));
    }
    let count = p
        .get("count")
        .and_then(Value::as_u64)
        .and_then(|n| usize::try_from(n).ok())
        .filter(|&n| n > 0)
        .ok_or_else(|| EngineError::Params("array count must be positive".into()))?;

    let mut source_elements = Vec::with_capacity(resolved.elements.len());
    let mut source_nodes = std::collections::BTreeMap::new();
    for elem_label in &resolved.elements {
        let element = s.model.element(*elem_label).ok_or_else(|| EngineError::Params(format!("unknown element {elem_label}")))?;
        if !matches!(element.kind, ElementKind::Beam2 | ElementKind::Beam3 | ElementKind::Rod2 | ElementKind::Rod3) {
            return Err(EngineError::Params("member array only supports line elements (beam2, beam3, rod2, rod3)".into()));
        }
        for &node_label in &element.nodes {
            let node = s.model.node(node_label).ok_or_else(|| EngineError::Params(format!("unknown node {node_label}")))?;
            source_nodes.entry(node_label).or_insert(node.xyz);
        }
        source_elements.push((element.kind, element.nodes.clone()));
    }

    let add_elements = count
        .checked_mul(source_elements.len())
        .filter(|&n| n <= MAX_ELEMENTS.saturating_sub(s.model.elements().len()))
        .ok_or_else(|| EngineError::Params("member array exceeds the element limit".into()))?;
    let add_nodes = count
        .checked_mul(source_nodes.len())
        .filter(|&n| n <= fieldcraft_model::MAX_NODES.saturating_sub(s.model.nodes().len()))
        .ok_or_else(|| EngineError::Params("member array exceeds the node limit".into()))?;
    for copy in 1..=count {
        let scale = copy as f64;
        for &orig_xyz in source_nodes.values() {
            if !(0..3).all(|k| (orig_xyz[k] + delta[k] * scale).is_finite()) {
                return Err(EngineError::Params("arrayed node coordinates must be finite".into()));
            }
        }
    }

    let mut next_node = s.model.last_node_label();
    let mut next_element = s.model.last_element_label();
    let mut created_nodes = Vec::with_capacity(add_nodes);
    let mut created_elements = Vec::with_capacity(add_elements);
    let mut node_map = std::collections::BTreeMap::new();

    for copy in 1..=count {
        let scale = copy as f64;
        node_map.clear();
        for (&orig_node, &orig_xyz) in &source_nodes {
            let xyz = std::array::from_fn(|k| orig_xyz[k] + delta[k] * scale);
            next_node = next_node.checked_add(1).ok_or_else(|| EngineError::Params("node labels exhausted".into()))?;
            s.model.set_node(next_node, xyz)?;
            node_map.insert(orig_node, next_node);
            created_nodes.push(next_node);
        }
        for (kind, orig_nodes) in &source_elements {
            let mapped_nodes: Vec<u32> = orig_nodes.iter().map(|n| node_map[n]).collect();
            next_element = next_element.checked_add(1).ok_or_else(|| EngineError::Params("element labels exhausted".into()))?;
            s.model.set_element(next_element, *kind, mapped_nodes)?;
            created_elements.push(next_element);
        }
    }
    Ok(json!({"nodes": created_nodes, "elements": created_elements}))
}

fn member_subdivide(s: &mut Session, p: &Value) -> Result<Value> {
    let elem_label = label(p, "element")?;
    let element = s.model.element(elem_label).ok_or_else(|| EngineError::Params(format!("unknown element {elem_label}")))?;
    if !matches!(element.kind, ElementKind::Beam2 | ElementKind::Rod2) {
        return Err(EngineError::Params("only beam2 or rod2 elements can be subdivided".into()));
    }
    let [start, end] = element.nodes.as_slice() else {
        return Err(EngineError::Params("member element must have two end nodes".into()));
    };
    let (start, end) = (*start, *end);
    let a = s.model.node(start).ok_or_else(|| EngineError::Params(format!("unknown start node {start}")))?.xyz;
    let b = s.model.node(end).ok_or_else(|| EngineError::Params(format!("unknown end node {end}")))?.xyz;
    let count = member_divisions(p, 2, 1, MAX_ELEMENTS.saturating_sub(s.model.elements().len()))?;
    if count - 1 > fieldcraft_model::MAX_NODES.saturating_sub(s.model.nodes().len()) {
        return Err(EngineError::Params("member exceeds the node limit".into()));
    }
    let internal = plan_internal_nodes(a, b, count)?;
    let nodes = write_member_nodes(&mut s.model, start, end, &internal)?;
    let elements = s.model.split_element(elem_label, &nodes)?;
    Ok(json!({"removed": elem_label, "nodes": nodes, "elements": elements}))
}

fn member_extrude(s: &mut Session, p: &Value) -> Result<Value> {
    let start = label(p, "node")?;
    let a = s.model.node(start).ok_or_else(|| EngineError::Params(format!("unknown start node {start}")))?.xyz;
    let delta = xyz(p, "delta")?;
    let b = [a[0] + delta[0], a[1] + delta[1], a[2] + delta[2]];
    if !b.iter().all(|v| v.is_finite()) {
        return Err(EngineError::Params("extruded end coordinates must be finite".into()));
    }
    if a == b {
        return Err(EngineError::Params("extrusion delta must be nonzero".into()));
    }
    let count = member_divisions(p, 1, 0, MAX_ELEMENTS.saturating_sub(s.model.elements().len()))?;
    if count > fieldcraft_model::MAX_NODES.saturating_sub(s.model.nodes().len()) {
        return Err(EngineError::Params("member exceeds the node limit".into()));
    }
    let kind = member_kind(p)?;
    let internal = plan_internal_nodes(a, b, count)?;
    let end = s.model.last_node_label().checked_add(1).ok_or_else(|| EngineError::Params("node labels exhausted".into()))?;
    s.model.set_node(end, b)?;
    let (nodes, elements) = write_straight_member(&mut s.model, start, end, &internal, kind)?;
    Ok(json!({"end": end, "nodes": nodes, "elements": elements}))
}

fn element_remove(s: &mut Session, p: &Value) -> Result<Value> {
    s.model.remove_element(label(p, "label")?)?;
    Ok(Value::Null)
}

/// A JSON number, or a string for ±∞ (JSON has no infinity).
fn number(v: f64) -> Value {
    if v.is_finite() { json!(v) } else { json!(if v > 0.0 { "inf" } else { "-inf" }) }
}

fn export_stl(s: &mut Session, p: &Value) -> Result<Value> {
    let set: Option<String> = super::opt(p, "set")?;
    let format: Option<String> = super::opt(p, "format")?;
    let ascii = match format.as_deref() {
        None | Some("binary") => false,
        Some("ascii") => true,
        Some(other) => {
            let shown: String = other.chars().take(32).collect();
            return Err(EngineError::Params(format!("unknown STL format `{shown}`; known: binary, ascii")));
        }
    };
    let path = super::file_param(s, p, "path", fieldcraft_io::roots::Access::Write)?;
    let m = &s.model;
    if m.elements().is_empty() {
        return Err(EngineError::Params("the mesh has no elements".into()));
    }
    let faces = match &set {
        Some(name) => {
            let shown: String = name.chars().take(64).collect();
            if !m.sets().contains_key(name) {
                return Err(EngineError::Params(format!("no set `{shown}`")));
            }
            let faces = m.resolve_set(name)?.faces;
            if faces.is_empty() {
                return Err(EngineError::Params(format!("set `{shown}` has no element faces")));
            }
            faces
        }
        None => {
            let faces = m.skin_faces();
            if faces.is_empty() {
                return Err(EngineError::Params("the mesh has only line elements: no surface to write".into()));
            }
            faces
        }
    };
    let bytes = if ascii {
        let name = std::path::Path::new(&path).file_stem().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
        fieldcraft_io::stl::write_ascii(m, &faces, &name)?.into_bytes()
    } else {
        fieldcraft_io::stl::write_binary(m, &faces)?
    };
    let triangles = fieldcraft_io::stl::triangles(m, &faces)?.len();
    fieldcraft_io::fs::write_output(std::path::Path::new(&path), &bytes)?;
    // The file has no unit of its own: it is in the display length (the command's frame).
    let length = s.input_units().symbol(fieldcraft_model::units::Quantity::Length).to_string();
    Ok(json!({"path": path, "triangles": triangles, "bytes": bytes.len(), "units": {"length": length}}))
}

fn export_vol(s: &mut Session, p: &Value) -> Result<Value> {
    let requested = super::path_param(p, "path")?;
    let name = std::path::Path::new(requested);
    if matches!(requested.rsplit(std::path::is_separator).next(), None | Some("" | "." | "..")) {
        return Err(EngineError::invalid("path", "choose a file name"));
    }
    let destination = match name.extension() {
        None => format!("{requested}.vol"),
        Some(ext) if ext.eq_ignore_ascii_case("vol") => requested.to_owned(),
        _ => return Err(EngineError::invalid("path", "choose a .vol file")),
    };
    if destination.len() > fieldcraft_io::MAX_PATH_LEN {
        return Err(EngineError::invalid("path", "the output path is too long"));
    }
    let path = s.checked_path(&destination, fieldcraft_io::roots::Access::Write)?;
    let file = std::path::Path::new(&path);
    let materials: Vec<String> = super::opt(p, "materials")?.unwrap_or_default();
    let boundaries: Vec<String> = super::opt(p, "boundaries")?.unwrap_or_default();
    let summary = fieldcraft_io::vol::write(file, &s.model, &materials, &boundaries)?;
    Ok(json!({
        "path": path, "dimension": summary.dimension, "points": summary.points, "cells": summary.cells, "facets": summary.facets, "coordinate_unit": "m", "domains": summary.domains
    }))
}

/// The `bins` parameter of `mesh.quality` and `mesh.verify` (default 10; the report checks
/// the range).
fn bins_param(p: &Value) -> Result<usize> {
    match p.get("bins") {
        None => Ok(10),
        Some(v) => v.as_u64().and_then(|b| usize::try_from(b).ok()).ok_or_else(|| EngineError::invalid("bins", "must be a whole number")),
    }
}

/// The optional `elements` parameter: `None` for all.
fn element_selection(p: &Value) -> Result<Option<Vec<u32>>> {
    match p.get("elements") {
        None => Ok(None),
        Some(_) => Ok(Some(labels(p, "elements", MAX_ELEMENTS)?)),
    }
}

fn quality_report(s: &mut Session, p: &Value) -> Result<Value> {
    let bins = bins_param(p)?;
    let selection = element_selection(p)?;
    let r: QualityReport = quality::quality_report(&s.model, selection.as_deref(), bins)?;
    Ok(Value::Object(report_json(&r)))
}

/// The reply of `mesh.quality` for a report (`mesh.verify` adds to it).
fn report_json(r: &QualityReport) -> serde_json::Map<String, Value> {
    let skipped: serde_json::Map<String, Value> = r.skipped.iter().map(|(k, n)| (k.name().to_string(), json!(n))).collect();
    let metrics: serde_json::Map<String, Value> = r
        .metrics
        .iter()
        .map(|m| {
            let (lo, hi) = m.metric.range();
            let stats = json!({
                "count": m.count,
                "min": number(m.min),
                "max": number(m.max),
                "mean": m.mean.map(number),
                "worst": m.worst,
                "histogram": {"range": [lo, hi], "counts": m.histogram},
            });
            (m.metric.name().to_string(), stats)
        })
        .collect();
    [
        ("summary", json!(quality_summary(r))),
        ("measured", json!(r.measured)),
        ("skipped", Value::Object(skipped)),
        ("valid", json!(r.valid)),
        ("invalid", listed(&r.invalid)),
        ("undetermined", listed(&r.undetermined)),
        ("volume", json!(r.volume)),
        ("area", json!(r.area)),
        ("metrics", Value::Object(metrics)),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v))
    .collect()
}

/// The element set `mesh.quality.mark` keeps the marked elements in.
pub const MARKED_SET: &str = "quality_marked";

/// The default limits of `mesh.quality.mark`.
const MARK_LIMITS: [(quality::Metric, f64); 6] = [
    (quality::Metric::ScaledJacobian, 0.2),
    (quality::Metric::MinDihedral, 10.0),
    (quality::Metric::MaxDihedral, 165.0),
    (quality::Metric::AspectRatio, 10.0),
    (quality::Metric::MinAngle, 15.0),
    (quality::Metric::MaxAngle, 165.0),
];

/// Most marked elements `mesh.quality.mark` lists.
const MAX_MARKED_LISTED: usize = 1000;

/// The `limits` parameter of `mesh.quality.mark` and `mesh.verify`: the given limits merged
/// over [`MARK_LIMITS`], null dropping one, in metric order.
fn limits_param(p: &Value) -> Result<Vec<(quality::Metric, f64)>> {
    let mut limits: std::collections::BTreeMap<quality::Metric, f64> = MARK_LIMITS.into_iter().collect();
    match p.get("limits") {
        None | Some(Value::Null) => {}
        Some(Value::Object(given)) => {
            for (name, v) in given {
                let metric = quality::Metric::parse(name).ok_or_else(|| {
                    let known: Vec<&str> = quality::Metric::ALL.iter().map(|m| m.name()).collect();
                    EngineError::Params(format!("no quality metric `{}` (one of {})", name.chars().take(40).collect::<String>(), known.join(", ")))
                })?;
                match v {
                    Value::Null => {
                        limits.remove(&metric);
                    }
                    v => {
                        let limit = v
                            .as_f64()
                            .filter(|x| x.is_finite())
                            .ok_or_else(|| EngineError::Params(format!("the limit of `{name}` must be a number")))?;
                        limits.insert(metric, limit);
                    }
                }
            }
        }
        Some(_) => return Err(EngineError::Params("`limits` must be an object of metric names and numbers".into())),
    }
    Ok(limits.into_iter().collect())
}

/// Keeps `marked` as the element set [`MARKED_SET`], replacing it; removes it when empty.
fn keep_marked(s: &mut Session, marked: &[quality::Marked]) -> Result<()> {
    let set = fieldcraft_model::Set { elements: marked.iter().map(|m| m.label).collect(), ..Default::default() };
    if set.elements.is_empty() {
        if s.model.set(MARKED_SET).is_some() {
            s.model.remove_set(MARKED_SET)?;
        }
    } else if s.model.set(MARKED_SET).is_some() {
        s.model.replace_set(MARKED_SET, set)?;
    } else {
        s.model.add_set(MARKED_SET, set)?;
    }
    Ok(())
}

/// The first `max` marked elements as the replies list them: label, kind, body, centroid,
/// validity and each limit failed.
fn marked_json(s: &Session, marked: &[quality::Marked], max: usize) -> Vec<Value> {
    let c = s.model.classification();
    let body = |label: u32| c.elements().get(&label).and_then(|t| t.region).and_then(|r| c.entity(r)).map(|g| g.body.clone());
    marked
        .iter()
        .take(max)
        .map(|m| {
            json!({
                "label": m.label,
                "kind": m.kind.name(),
                "body": body(m.label),
                "at": m.centroid,
                "valid": m.validity.map(|v| v == quality::Validity::Valid),
                "failed": m.failed.iter().map(|(metric, v, limit)| json!({"metric": metric.name(), "value": number(*v), "limit": limit})).collect::<Vec<_>>(),
            })
        })
        .collect()
}

fn quality_mark(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits_param(p)?;
    let selection = element_selection(p)?;
    let (measured, marked) = quality::mark_elements(&s.model, selection.as_deref(), &limits)?;
    keep_marked(s, &marked)?;
    let invalid = marked.iter().filter(|m| m.is_invalid()).count();
    let elements = marked_json(s, &marked, MAX_MARKED_LISTED);
    let mut summary = format!("{} of {measured} elements marked", marked.len());
    if invalid > 0 {
        summary.push_str(&format!(", {invalid} not valid"));
    }
    if let Some(worst) = marked.first().and_then(|m| m.scaled_jacobian) {
        summary.push_str(&format!("; worst scaled Jacobian {worst:.3}"));
    }
    if !marked.is_empty() {
        summary.push_str(&format!(" (set {MARKED_SET})"));
    }
    Ok(json!({
        "summary": summary,
        "set": (!marked.is_empty()).then_some(MARKED_SET),
        "measured": measured,
        "marked": marked.len(),
        "invalid": invalid,
        "limits": limits.iter().map(|(m, v)| (m.name().to_string(), json!(v))).collect::<serde_json::Map<_, _>>(),
        "elements": elements,
        "truncated": marked.len() > MAX_MARKED_LISTED,
    }))
}

/// How `mesh.verify` reached a set's elements.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Reach {
    /// The set's own elements.
    Elements,
    /// The elements its element faces and edges belong to.
    Faces,
    /// The elements using one of its nodes.
    Nodes,
}

impl Reach {
    fn name(self) -> &'static str {
        match self {
            Reach::Elements => "elements",
            Reach::Faces => "faces",
            Reach::Nodes => "nodes",
        }
    }
}

/// The elements `mesh.verify` checks for set `name`, in label order: its elements; for a set
/// with none, the elements its element faces and edges belong to; for one with only nodes,
/// the elements using one of them. Fails naming the members that are not on the mesh.
fn set_elements(m: &fieldcraft_model::Model, name: &str) -> Result<(Vec<u32>, Reach)> {
    let r = m.resolve_set(name)?;
    if !r.elements.is_empty() {
        return Ok((r.elements, Reach::Elements));
    }
    let owners: std::collections::BTreeSet<u32> = r.faces.iter().map(|f| f.element).chain(r.edges.iter().map(|e| e.element)).collect();
    if !owners.is_empty() {
        return Ok((owners.into_iter().collect(), Reach::Faces));
    }
    // The resolved nodes are sorted, without repeats.
    let using = m.elements().iter().filter(|(_, e)| e.nodes.iter().any(|n| r.nodes.binary_search(n).is_ok())).map(|(&l, _)| l).collect();
    Ok((using, Reach::Nodes))
}

fn verify(s: &mut Session, p: &Value) -> Result<Value> {
    let name: String = super::req(p, "set")?;
    let shown: String = name.chars().take(64).collect();
    if s.model.set(&name).is_none() {
        return Err(EngineError::Params(format!("no set `{shown}`")));
    }
    let bins = bins_param(p)?;
    let limits = limits_param(p)?;
    let mark: bool = super::opt(p, "mark")?.unwrap_or(false);
    let (elements, by) = set_elements(&s.model, &name)?;
    if elements.is_empty() {
        return Err(EngineError::Params(format!("set `{shown}` reaches no element of the mesh")));
    }
    let r = quality::quality_report(&s.model, Some(&elements), bins)?;
    let (_, failing) = quality::mark_elements(&s.model, Some(&elements), &limits)?;
    if mark {
        keep_marked(s, &failing)?;
    }
    let mut summary = format!("set `{shown}`: {}", quality_summary(&r));
    if r.measured > 0 {
        summary.push_str(&format!("; {} fail a limit", failing.len()));
    }
    if mark && !failing.is_empty() {
        summary.push_str(&format!(" (set {MARKED_SET})"));
    }
    let limits: serde_json::Map<String, Value> = limits.iter().map(|(m, v)| (m.name().to_string(), json!(v))).collect();
    let mut reply = report_json(&r);
    reply.extend([
        ("summary".to_string(), json!(summary)),
        ("set".to_string(), json!(name)),
        ("by".to_string(), json!(by.name())),
        ("checked".to_string(), json!(elements.len())),
        ("limits".to_string(), Value::Object(limits)),
        ("failing".to_string(), json!(failing.len())),
        ("elements".to_string(), json!(marked_json(s, &failing, super::LISTED))),
        ("truncated".to_string(), json!(failing.len() > super::LISTED)),
        ("marked_set".to_string(), json!((mark && !failing.is_empty()).then_some(MARKED_SET))),
    ]);
    Ok(Value::Object(reply))
}

/// A quality report in a line, for the status bar and the CLI: the elements measured, how many
/// are invalid or undetermined, and the scaled Jacobian's minimum and mean.
fn quality_summary(r: &QualityReport) -> String {
    if r.measured == 0 {
        return "no elements to measure".into();
    }
    let mut text = format!("{} elements", r.measured);
    if r.invalid.is_empty() && r.undetermined.is_empty() {
        text.push_str(", all valid");
    }
    if !r.invalid.is_empty() {
        text.push_str(&format!(", {} invalid", r.invalid.len()));
    }
    if !r.undetermined.is_empty() {
        text.push_str(&format!(", {} undetermined", r.undetermined.len()));
    }
    let jacobian = r.metrics.iter().find(|m| m.metric == quality::Metric::ScaledJacobian && m.count > 0);
    if let Some((min, mean)) = jacobian.and_then(|m| m.mean.map(|mean| (m.min, mean))) {
        text.push_str(&format!("; scaled Jacobian min {min:.3}, mean {mean:.3}"));
    }
    text
}

/// The surface named by `body` (tessellated at `tolerance`) or `surface` (an imported index).
/// The surface to check: a design body's tessellation with the body, or an imported surface.
fn surface_input<'a>(s: &'a Session, p: &Value) -> Result<(Cow<'a, SurfaceMesh>, Option<&'a fieldcraft_geometry::Shape>)> {
    match (p.get("body"), p.get("surface")) {
        (Some(_), None) => {
            let (shape, mesh) = super::geometry::body_mesh(s, p)?;
            Ok((Cow::Owned(mesh), Some(shape)))
        }
        (None, Some(i)) => {
            let n = s.surfaces.len();
            let t = i
                .as_u64()
                .and_then(|i| usize::try_from(i).ok())
                .and_then(|i| s.surfaces.get(i))
                .ok_or_else(|| EngineError::Params(format!("`surface` must be the index of an imported surface (there are {n})")))?;
            Ok((Cow::Borrowed(&t.mesh), None))
        }
        _ => Err(EngineError::Params("give either `body` (with `tolerance`) or `surface`".into())),
    }
}

fn defect_json(d: &Defect, display: &fieldcraft_model::DisplaySystem) -> Value {
    let message = d.message().render(&crate::units::MeshUnits { from: crate::units::geometry(), to: display });
    json!({"kind": d.kind(), "message": message, "at": d.at()})
}

/// Whether each face is smooth inside: its exact surface is known
/// ([`BoundarySurface::smooth_inside`]).
pub(super) fn smooth_faces(analytic: &[Option<AnalyticSurface>]) -> Vec<bool> {
    fieldcraft_mesh::region_surface::smooth_faces(analytic)
}

/// The faces whose tessellation has triangles facing the other way from the face's exact
/// surface ([`fieldcraft_mesh::tet::geometry::reversed_facets`]): per face, its name, how many,
/// the worst angle (degrees) and where the worst is; and a warning for each.
fn reversed_facet_report(shape: &fieldcraft_geometry::Shape, mesh: &SurfaceMesh, analytic: &[Option<AnalyticSurface>]) -> (Vec<Value>, Vec<String>) {
    let reversed = fieldcraft_mesh::tet::geometry::reversed_facets(&mesh.positions, &mesh.triangles, &mesh.tri_face, analytic);
    let mut by_face: std::collections::BTreeMap<u32, (usize, f64, [f64; 3])> = std::collections::BTreeMap::new();
    for r in &reversed {
        let e = by_face.entry(r.face).or_insert((0, r.angle, r.at));
        e.0 += 1;
        if r.angle > e.1 {
            (e.1, e.2) = (r.angle, r.at);
        }
    }
    let faces = shape.faces();
    let mut report = Vec::new();
    let mut warnings = Vec::new();
    for (face, (count, worst, at)) in by_face {
        let name = faces.get(face as usize).map_or_else(|| format!("#{face}"), |f| f.name.clone());
        report.push(json!({"face": name, "triangles": count, "worst_angle": worst, "at": at}));
        warnings.push(format!(
            "face `{name}` of body `{}`: {count} triangle(s) of its tessellation face the other way from the face (worst {worst:.0}°), a defect of the kernel's tessellation; a smaller tolerance may avoid it",
            shape.name
        ));
    }
    (report, warnings)
}

fn surface_check(s: &mut Session, p: &Value) -> Result<Value> {
    let (mesh, shape) = surface_input(s, p)?;
    let options = surface_options(p, &mesh)?;
    // A design body's faces with exact surfaces are smooth inside; an imported surface keeps
    // its creases.
    let analytic = shape.map(analytic_surfaces).unwrap_or_default();
    let surface = match BoundarySurface::new(&mesh.positions, &mesh.triangles, &mesh.tri_face, &options) {
        Ok(surface) => surface.smooth_inside(&smooth_faces(&analytic)),
        Err(fieldcraft_mesh::Error::Surface(d)) => {
            return Ok(
                json!({"valid": false, "defects": {"count": d.total, "listed": d.listed.iter().map(|x| defect_json(x, s.units())).collect::<Vec<_>>()}}),
            );
        }
        Err(e) => return Err(e.into()),
    };
    let mut faces: Vec<u32> = surface.tri_face().to_vec();
    faces.sort_unstable();
    faces.dedup();
    let count = |k: FeatureKind| surface.feature_edges().iter().filter(|e| e.kind == k).count();
    let (reversed, warnings) = shape.map(|shape| reversed_facet_report(shape, &mesh, &analytic)).unwrap_or_default();
    let shells: Vec<Value> = surface
        .shells()
        .iter()
        .map(|sh| json!({"triangles": sh.triangles, "vertices": sh.vertices, "genus": sh.genus, "volume": sh.volume, "void": sh.void}))
        .collect();
    Ok(json!({
        "valid": true,
        "vertices": surface.points().len(),
        "triangles": surface.triangles().len(),
        "input": {"vertices": mesh.positions.len(), "triangles": mesh.triangles.len()},
        "faces": faces.len(),
        "volume": surface.volume(),
        "shells": shells,
        "feature_edges": {"face_boundary": count(FeatureKind::FaceBoundary), "sharp": count(FeatureKind::Sharp)},
        "feature_corners": surface.feature_corners().len(),
        "reversed_facets": reversed,
        "warnings": warnings,
    }))
}

#[cfg(test)]
mod tests {
    /// A cylinder of height `h` (mm) written by hand as STEP: two planes and a linear extrusion
    /// of a closed section curve. `curves` defines the section at the bottom as entity #14 and at
    /// the top as #22 (with any points they need, numbered from #200), both starting at `start`
    /// (x, y).
    fn extruded_section_step(curves: &str, start: [f64; 2], h: f64) -> String {
        let [x, y] = start;
        format!(
            r#"ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('extruded section'),'2;1');
FILE_NAME('cylinder.step','2026-12-17T00:00:00',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));
ENDSEC;
DATA;
#10=CARTESIAN_POINT('',(0.,0.,0.));
#11=DIRECTION('',(0.,0.,1.));
#12=DIRECTION('',(1.,0.,0.));
#13=AXIS2_PLACEMENT_3D('',#10,#11,#12);
#20=CARTESIAN_POINT('',(0.,0.,{h:?}));
#21=AXIS2_PLACEMENT_3D('',#20,#11,#12);
{curves}
#30=CARTESIAN_POINT('',({x:?},{y:?},0.));
#31=VERTEX_POINT('',#30);
#32=CARTESIAN_POINT('',({x:?},{y:?},{h:?}));
#33=VERTEX_POINT('',#32);
#34=VECTOR('',#11,1.);
#35=LINE('',#30,#34);
#40=EDGE_CURVE('',#31,#31,#14,.T.);
#41=EDGE_CURVE('',#33,#33,#22,.T.);
#42=EDGE_CURVE('',#31,#33,#35,.T.);
#50=VECTOR('',#11,{h:?});
#51=SURFACE_OF_LINEAR_EXTRUSION('',#14,#50);
#61=ORIENTED_EDGE('',*,*,#40,.T.);
#62=ORIENTED_EDGE('',*,*,#42,.T.);
#63=ORIENTED_EDGE('',*,*,#41,.F.);
#64=ORIENTED_EDGE('',*,*,#42,.F.);
#60=EDGE_LOOP('',(#61,#62,#63,#64));
#65=FACE_OUTER_BOUND('',#60,.T.);
#66=ADVANCED_FACE('',(#65),#51,.T.);
#70=PLANE('',#13);
#71=ORIENTED_EDGE('',*,*,#40,.F.);
#72=EDGE_LOOP('',(#71));
#73=FACE_OUTER_BOUND('',#72,.T.);
#74=ADVANCED_FACE('',(#73),#70,.F.);
#80=PLANE('',#21);
#81=ORIENTED_EDGE('',*,*,#41,.T.);
#82=EDGE_LOOP('',(#81));
#83=FACE_OUTER_BOUND('',#82,.T.);
#84=ADVANCED_FACE('',(#83),#80,.T.);
#90=CLOSED_SHELL('',(#66,#74,#84));
#91=MANIFOLD_SOLID_BREP('cylinder',#90);
#100=APPLICATION_CONTEXT('automotive design');
#101=APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#100);
#102=PRODUCT_CONTEXT('',#100,'mechanical');
#103=PRODUCT('cylinder','cylinder','',(#102));
#104=PRODUCT_DEFINITION_CONTEXT('part definition',#100,'design');
#105=PRODUCT_DEFINITION_FORMATION('','',#103);
#106=PRODUCT_DEFINITION('design','',#105,#104);
#107=PRODUCT_DEFINITION_SHAPE('','',#106);
#108=SHAPE_DEFINITION_REPRESENTATION(#107,#109);
#109=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#91,#13),#110);
#110=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#114)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#111,#112,#113)) REPRESENTATION_CONTEXT('',''));
#111=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#112=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));
#113=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());
#114=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#111,'distance_accuracy_value','');
ENDSEC;
END-ISO-10303-21;
"#
        )
    }

    /// A cylinder of elliptic section, semi-axes `a` and `b`, height `h` (mm), as STEP.
    fn elliptic_cylinder_step(a: f64, b: f64, h: f64) -> String {
        extruded_section_step(&format!("#14=ELLIPSE('',#13,{a:?},{b:?});\n#22=ELLIPSE('',#21,{a:?},{b:?});"), [a, 0.0], h)
    }

    /// The STEP text `text` written as `name`.step in a new directory and opened in a session in
    /// millimetre units; the directory, to remove after.
    fn open_step(name: &str, text: &str) -> (Session, std::path::PathBuf) {
        let dir = std::env::temp_dir().join(format!("fieldcraft-{name}-{}-{:?}", std::process::id(), std::thread::current().id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join(format!("{name}.step"));
        std::fs::write(&path, text).unwrap();
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        s.execute("geometry.open", &json!({"path": path.to_str().unwrap()})).unwrap();
        (s, dir)
    }

    /// The control points of a closed uniform cubic B-spline section (mm), not an ellipse: a
    /// rounded star of eight points alternately 30 and 20 mm from the axis.
    const SPLINE_SECTION: [[f64; 2]; 8] = [
        [30.0, 0.0],
        [14.142135623730951, 14.142135623730951],
        [0.0, 30.0],
        [-14.142135623730951, 14.142135623730951],
        [-30.0, 0.0],
        [-14.142135623730951, -14.142135623730951],
        [0.0, -30.0],
        [14.142135623730951, -14.142135623730951],
    ];

    /// The point of the closed uniform cubic B-spline with control points [`SPLINE_SECTION`] at
    /// span `i`, `u` in [0, 1]: the uniform cubic basis (de Boor, *A Practical Guide to
    /// Splines*), written out.
    fn spline_section(i: usize, u: f64) -> [f64; 2] {
        let w = [(1.0 - u).powi(3), 3.0 * u.powi(3) - 6.0 * u * u + 4.0, -3.0 * u.powi(3) + 3.0 * u * u + 3.0 * u + 1.0, u.powi(3)];
        let mut p = [0.0; 2];
        for (k, wk) in w.iter().enumerate() {
            let c = SPLINE_SECTION[(i + k) % SPLINE_SECTION.len()];
            p = [p[0] + wk * c[0] / 6.0, p[1] + wk * c[1] / 6.0];
        }
        p
    }

    /// A cylinder of B-spline section ([`SPLINE_SECTION`]), height `h` (mm), as STEP: a closed
    /// `B_SPLINE_CURVE_WITH_KNOTS` of degree 3, its first three points repeated after the last,
    /// on uniform knots each used once.
    fn spline_cylinder_step(h: f64) -> String {
        let n = SPLINE_SECTION.len();
        let curve = |id: usize, first: usize, z: f64| {
            let points: Vec<String> = (0..n + 3)
                .map(|k| {
                    let c = SPLINE_SECTION[k % n];
                    format!("#{}=CARTESIAN_POINT('',({:?},{:?},{z:?}));", first + k, c[0], c[1])
                })
                .collect();
            let refs: Vec<String> = (0..n + 3).map(|k| format!("#{}", first + k)).collect();
            // n + 3 points of degree 3 take n + 7 knots.
            let knots: Vec<String> = (0..n + 7).map(|k| format!("{:?}", k as f64)).collect();
            let mults = vec!["1"; n + 7].join(",");
            format!(
                "{}\n#{id}=B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.T.,.F.,({mults}),({}),.UNSPECIFIED.);",
                points.join("\n"),
                refs.join(","),
                knots.join(",")
            )
        };
        let curves = format!("{}\n{}", curve(14, 200, 0.0), curve(22, 300, h));
        extruded_section_step(&curves, spline_section(0, 0.0), h)
    }

    /// #1346 review: with the elliptic side split by a datum plane (and a cap split as well),
    /// both pieces of the side keep the exact surface, so its skin nodes still lie on the
    /// ellipse, and the reply says no face was left on its tessellation.
    #[test]
    fn a_split_elliptic_side_is_meshed_on_its_surface() {
        let (a, b, h) = (30.0, 15.0, 10.0);
        let (mut s, dir) = open_step("ellipse-split", &elliptic_cylinder_step(a, b, h));
        let body = s.design.as_ref().unwrap().bodies[0].name.clone();
        s.execute("geometry.datum", &json!({"name": "Cut", "by": {"type": "offset", "plane": "yz", "offset": 5.0}})).unwrap();
        for (name, face) in [("Side", "F1:face:0"), ("Cap", "F1:face:1")] {
            s.execute("geometry.face.split", &json!({"name": name, "face": {"body": body, "face": face}, "datum": "Cut"})).unwrap();
        }
        let r = s.execute("mesh.tet.generate", &json!({"size": 5.0})).unwrap();
        let q = &r["bodies"][0]["quality"];
        assert_eq!((&q["exact_faces_missing"], &q["exact_fallbacks"]), (&json!(0), &json!(0)), "{q}");
        let (am, bm, hm) = (a * 1e-3, b * 1e-3, h * 1e-3);
        let skin = fieldcraft_io::stl::triangles(&s.model, &s.model.skin_faces()).unwrap();
        let side: Vec<f64> = skin
            .iter()
            .flatten()
            .filter(|p| p[2] > 1e-9 && p[2] < hm - 1e-9)
            .map(|p| ((p[0] / am).powi(2) + (p[1] / bm).powi(2)).sqrt() - 1.0)
            .collect();
        assert!(side.len() > 100, "{} side skin nodes", side.len());
        let worst = side.iter().fold(0.0f64, |m, off| m.max(off.abs()));
        assert!(worst < 1e-9, "a side skin node lies {:.4} % off the ellipse", 100.0 * worst);
        std::fs::remove_dir_all(dir).ok();
    }

    /// #1346, for a spline that is not an ellipse: the side skin nodes of a tet mesh of a STEP
    /// cylinder of B-spline section lie on the spline, as the kernel's closest point puts them,
    /// measured against the section evaluated independently here (a dense polyline of it, whose
    /// own chord error is far below the tolerance asserted).
    #[test]
    fn a_spline_cylinder_is_meshed_on_its_surface() {
        let h = 10.0;
        let (mut s, dir) = open_step("spline", &spline_cylinder_step(h));
        let r = s.execute("mesh.tet.generate", &json!({"size": 4.0})).unwrap();
        assert_eq!(r["bodies"][0]["quality"]["exact_fallbacks"], 0, "{r}");
        // The section, densely: 4000 points per span (chords sag below 1e-7 mm on it).
        let dense: Vec<[f64; 2]> = (0..SPLINE_SECTION.len()).flat_map(|i| (0..4000).map(move |k| spline_section(i, f64::from(k) / 4000.0))).collect();
        let off = |x: f64, y: f64| {
            let d = |a: [f64; 2], b: [f64; 2]| {
                let (ab, ap) = ([b[0] - a[0], b[1] - a[1]], [x - a[0], y - a[1]]);
                let t = ((ab[0] * ap[0] + ab[1] * ap[1]) / (ab[0] * ab[0] + ab[1] * ab[1])).clamp(0.0, 1.0);
                ((ap[0] - t * ab[0]).powi(2) + (ap[1] - t * ab[1]).powi(2)).sqrt()
            };
            (0..dense.len()).map(|k| d(dense[k], dense[(k + 1) % dense.len()])).fold(f64::INFINITY, f64::min)
        };
        let skin = fieldcraft_io::stl::triangles(&s.model, &s.model.skin_faces()).unwrap();
        // Model coordinates are metres; the section is in millimetres.
        let mm = |m: f64| m * 1e3;
        let mut side = std::collections::BTreeSet::new();
        for p in skin.iter().flatten() {
            if mm(p[2]) > 1e-6 && mm(p[2]) < h - 1e-6 {
                side.insert([p[0].to_bits(), p[1].to_bits(), p[2].to_bits()]);
            }
        }
        assert!(side.len() > 50, "{} side skin nodes", side.len());
        let worst = side.iter().map(|b| off(mm(f64::from_bits(b[0])), mm(f64::from_bits(b[1])))).fold(0.0f64, f64::max);
        assert!(worst < 1e-5, "a side skin node lies {worst:.2e} mm off the spline");
        std::fs::remove_dir_all(dir).ok();
    }

    /// #1346: the skin nodes of a tet mesh of an elliptic cylinder from STEP lie on the ellipse
    /// (they lay on the tessellation, up to 0.3 % inside, at every mesh size), and the mesh
    /// volume converges to π·a·b·h from below as the size falls, as a circular cylinder's does.
    #[test]
    fn an_elliptic_cylinder_is_meshed_on_its_surface() {
        let (a, b, h) = (30.0, 15.0, 10.0);
        let (mut s, dir) = open_step("ellipse", &elliptic_cylinder_step(a, b, h));
        let exact = std::f64::consts::PI * a * b * h;
        // Model coordinates are metres.
        let (am, bm, hm) = (a * 1e-3, b * 1e-3, h * 1e-3);
        let mut last = f64::INFINITY;
        for size in [5.0, 2.5] {
            let r = s.execute("mesh.tet.generate", &json!({"size": size})).unwrap();
            let skin = fieldcraft_io::stl::triangles(&s.model, &s.model.skin_faces()).unwrap();
            let mut lateral = 0;
            for p in skin.iter().flatten() {
                if p[2] > 1e-9 && p[2] < hm - 1e-9 {
                    lateral += 1;
                    let off = ((p[0] / am).powi(2) + (p[1] / bm).powi(2)).sqrt() - 1.0;
                    assert!(off.abs() < 1e-9, "size {size}: {p:?} lies {:.4} % off the ellipse", 100.0 * off);
                }
            }
            assert!(lateral > 100, "size {size}: {lateral} lateral skin nodes");
            // The rims, where the side meets the caps, lie on the ellipse too (its curve is where
            // the kernel's surface meets the plane).
            let rims =
                skin.iter().flatten().filter(|p| p[2] <= 1e-9 || p[2] >= hm - 1e-9).map(|p| ((p[0] / am).powi(2) + (p[1] / bm).powi(2)).sqrt() - 1.0);
            let worst_rim = rims.filter(|off| off.abs() < 1e-3).fold(0.0f64, |m, off| m.max(off.abs()));
            assert!(worst_rim < 1e-9, "size {size}: a rim node lies {:.2e} off the ellipse", worst_rim);
            let q = &r["bodies"][0]["quality"];
            assert_eq!(
                (&q["exact_fallbacks"], &q["exact_faces_missing"]),
                (&json!(0), &json!(0)),
                "size {size}: every projection found the exact surface"
            );
            // Chords only: the mesh lies inside, by less at the finer size.
            let error = (exact - r["volume"].as_f64().unwrap()) / exact;
            assert!(error > 0.0 && error < last && error < 0.003, "size {size}: volume off by {:.4} %", 100.0 * error);
            last = error;
        }
        std::fs::remove_dir_all(dir).ok();
    }

    #[test]
    fn straight_member_shares_end_nodes_and_subdivides() {
        let mut s = Session::default();
        s.model.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        s.model.set_node(2, [4.0, 0.0, 0.0]).unwrap();
        let r = s.execute("mesh.member.create", &json!({"start": 1, "end": 2, "divisions": 4, "kind": "beam2"})).unwrap();
        assert_eq!(r["nodes"], json!([1, 3, 4, 5, 2]));
        assert_eq!(r["elements"], json!([1, 2, 3, 4]));
        assert_eq!(s.model.node(4).unwrap().xyz, [2.0, 0.0, 0.0]);
        assert_eq!(s.model.element(4).unwrap().nodes, vec![5, 2]);
        assert!(s.execute("mesh.member.create", &json!({"start": 1, "end": 1, "divisions": 4, "kind": "beam2"})).is_err());
        assert_eq!(s.model.elements().len(), 4);
    }

    #[test]
    fn a_refused_member_leaves_the_mesh_as_it_was() {
        let mut s = Session::default();
        s.model.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        s.model.set_node(2, [4.0, 0.0, 0.0]).unwrap();
        s.model.set_node(3, [0.0, 0.0, 0.0]).unwrap();
        s.model.set_node(4, [1.0, 0.0, 0.0]).unwrap();
        s.model.set_node(5, [1.0 + 2.0 * f64::EPSILON, 0.0, 0.0]).unwrap();
        let member = |start: serde_json::Value, end: serde_json::Value, divisions: serde_json::Value, kind: serde_json::Value| json!({"start": start, "end": end, "divisions": divisions, "kind": kind});
        let refused = [
            // Ends at the same place, by label or by coordinates.
            member(json!(1), json!(1), json!(4), json!("beam2")),
            member(json!(1), json!(3), json!(4), json!("beam2")),
            // A missing or malformed node.
            member(json!(1), json!(99), json!(4), json!("beam2")),
            member(json!(99), json!(2), json!(4), json!("beam2")),
            member(json!(-1), json!(2), json!(4), json!("beam2")),
            member(json!("1"), json!(2), json!(4), json!("beam2")),
            // Divisions that are not positive whole numbers, or pass the mesh limits.
            member(json!(1), json!(2), json!(0), json!("beam2")),
            member(json!(1), json!(2), json!(-4), json!("beam2")),
            member(json!(1), json!(2), json!(2.5), json!("beam2")),
            member(json!(1), json!(2), json!("4"), json!("beam2")),
            member(json!(1), json!(2), json!(fieldcraft_model::MAX_ELEMENTS as u64 + 1), json!("beam2")),
            member(json!(1), json!(2), json!(u64::MAX), json!("beam2")),
            // Kinds other than beam2 and rod2.
            member(json!(1), json!(2), json!(4), json!("beam3")),
            member(json!(1), json!(2), json!(4), json!("tet4")),
            member(json!(1), json!(2), json!(4), json!(2)),
            // Divisions too fine for the coordinates: the second internal node would land on the end.
            member(json!(4), json!(5), json!(3), json!("beam2")),
        ];
        for params in refused {
            assert!(s.execute("mesh.member.create", &params).is_err(), "{params}");
            assert_eq!(s.model.nodes().len(), 5, "{params}");
            assert!(s.model.elements().is_empty(), "{params}");
        }
        let mut without_kind = member(json!(1), json!(2), json!(4), json!("beam2"));
        without_kind.as_object_mut().unwrap().remove("kind");
        assert!(s.execute("mesh.member.create", &without_kind).is_err());
        let r = s.execute("mesh.member.create", &member(json!(1), json!(2), json!(2), json!("rod2"))).unwrap();
        assert_eq!(r["nodes"], json!([1, 6, 2]));
        assert_eq!(s.model.element(1).unwrap().kind, fieldcraft_model::ElementKind::Rod2);
        // The command works on the stored coordinates: the nodes it does not make keep every bit.
        assert_eq!(s.model.node(5).unwrap().xyz, [1.0 + 2.0 * f64::EPSILON, 0.0, 0.0]);
        let r = s.execute("mesh.member.create", &member(json!(4), json!(5), json!(2), json!("beam2"))).unwrap();
        assert_eq!(r["nodes"], json!([4, 7, 5]));
        assert_eq!(s.model.node(7).unwrap().xyz, [1.0 + f64::EPSILON, 0.0, 0.0]);
        assert_eq!(s.model.node(5).unwrap().xyz, [1.0 + 2.0 * f64::EPSILON, 0.0, 0.0]);
    }

    #[test]
    fn a_member_keeps_the_coordinates_its_ends_share() {
        let mut s = Session::default();
        s.model.set_node(1, [0.0, 0.1, 0.3]).unwrap();
        s.model.set_node(2, [4.0, 0.1, 0.3]).unwrap();
        let r = s.execute("mesh.member.create", &json!({"start": 1, "end": 2, "divisions": 7, "kind": "beam2"})).unwrap();
        let nodes: Vec<u32> = serde_json::from_value(r["nodes"].clone()).unwrap();
        let x: Vec<f64> = nodes.iter().map(|n| s.model.node(*n).unwrap().xyz[0]).collect();
        for n in &nodes {
            let xyz = s.model.node(*n).unwrap().xyz;
            assert_eq!((xyz[1], xyz[2]), (0.1, 0.3), "node {n}");
        }
        assert!(x.windows(2).all(|w| w[0] < w[1]), "{x:?}");
        // Ends one step apart on one axis: the first internal node cannot leave the start.
        s.model.set_node(3, [0.001, 0.0003333333333333333, 0.0006666666666666666]).unwrap();
        s.model.set_node(4, [0.0010000000000000002, 0.0003333333333333333, 0.0006666666666666666]).unwrap();
        let before = (s.model.nodes().len(), s.model.elements().len());
        assert!(s.execute("mesh.member.create", &json!({"start": 3, "end": 4, "divisions": 3, "kind": "rod2"})).is_err());
        assert_eq!((s.model.nodes().len(), s.model.elements().len()), before);
    }

    #[test]
    fn member_array_copies_line_elements_with_units_and_refuses_invalid_inputs() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        s.model.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        s.model.set_node(2, [0.0, 1.0, 0.0]).unwrap();
        s.model.set_node(3, [1.0, 0.0, 0.0]).unwrap();
        s.model.set_element(1, fieldcraft_model::ElementKind::Beam2, vec![1, 2]).unwrap();
        s.model.set_element(2, fieldcraft_model::ElementKind::Rod2, vec![1, 3]).unwrap();
        s.model.set_element(3, fieldcraft_model::ElementKind::Tri3, vec![1, 2, 3]).unwrap();
        s.execute("model.set.create", &json!({"name": "bay", "elements": [1, 2]})).unwrap();
        s.execute("model.set.create", &json!({"name": "mixed", "elements": [1, 3]})).unwrap();

        let r = s.execute("mesh.member.array", &json!({"set": "bay", "delta": [2000.0, 0.0, 0.0], "count": 2})).unwrap();
        let nodes: Vec<u32> = serde_json::from_value(r["nodes"].clone()).unwrap();
        let elements: Vec<u32> = serde_json::from_value(r["elements"].clone()).unwrap();
        assert_eq!((nodes.len(), elements.len()), (6, 4));
        assert_eq!(s.model.node(nodes[0]).unwrap().xyz, [2.0, 0.0, 0.0]);
        assert_eq!(s.model.node(nodes[3]).unwrap().xyz, [4.0, 0.0, 0.0]);

        let before = (s.model.nodes().len(), s.model.elements().len());
        for bad in [
            json!({"set": "missing", "delta": [1000.0, 0.0, 0.0], "count": 1}),
            json!({"set": "mixed", "delta": [1000.0, 0.0, 0.0], "count": 1}),
            json!({"set": "bay", "delta": [0.0, 0.0, 0.0], "count": 1}),
            json!({"set": "bay", "delta": [1000.0, 0.0, 0.0], "count": 0}),
        ] {
            assert!(s.execute("mesh.member.array", &bad).is_err(), "{bad}");
            assert_eq!((s.model.nodes().len(), s.model.elements().len()), before);
        }
    }

    #[test]
    fn member_subdivide_replaces_beam_or_rod_and_refuses_invalid_inputs() {
        let mut s = Session::default();
        s.model.set_node(1, [0.0, 0.25, 0.5]).unwrap();
        s.model.set_node(2, [3.0, 0.25, 0.5]).unwrap();
        s.model.set_node(3, [0.0, 1.0, 0.5]).unwrap();
        s.model.set_element(10, fieldcraft_model::ElementKind::Beam2, vec![1, 2]).unwrap();
        s.model.set_element(11, fieldcraft_model::ElementKind::Tri3, vec![1, 2, 3]).unwrap();

        let r = s.execute("mesh.member.subdivide", &json!({"element": 10, "divisions": 3})).unwrap();
        assert_eq!(r["removed"], 10);
        assert!(s.model.element(10).is_none());
        let nodes: Vec<u32> = serde_json::from_value(r["nodes"].clone()).unwrap();
        let elements: Vec<u32> = serde_json::from_value(r["elements"].clone()).unwrap();
        assert_eq!((nodes.first().copied(), nodes.last().copied()), (Some(1), Some(2)));
        assert_eq!((nodes.len(), elements.len()), (4, 3));
        for e in &elements {
            assert_eq!(s.model.element(*e).unwrap().kind, fieldcraft_model::ElementKind::Beam2);
        }
        for n in &nodes {
            let xyz = s.model.node(*n).unwrap().xyz;
            assert_eq!((xyz[1], xyz[2]), (0.25, 0.5));
        }

        let before = (s.model.nodes().len(), s.model.elements().len());
        for bad in [
            json!({"element": 999, "divisions": 3}),
            json!({"element": 11, "divisions": 3}),
            json!({"element": elements[0], "divisions": 1}),
            json!({"element": elements[0], "divisions": 0}),
        ] {
            assert!(s.execute("mesh.member.subdivide", &bad).is_err(), "{bad}");
            assert_eq!((s.model.nodes().len(), s.model.elements().len()), before);
        }
    }

    /// Subdividing the highest-labelled member keeps its sets, section and curve tag on every segment.
    #[test]
    fn member_subdivide_keeps_sets_and_geometry_tags() {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [3, 0, 0]}},
            {"command": "mesh.member.create", "params": {"start": 1, "end": 2, "divisions": 1, "kind": "beam2"}},
            {"command": "mesh.tag", "params": {"geometry": {"body": "Frame", "edge": "span"}, "elements": [1]}},
            {"command": "model.set.create", "params": {"name": "girder", "elements": [1]}},
            {"command": "model.set.create", "params": {"name": "along", "edges": [{"element": 1, "edge": 1}]}},
            {"command": "model.set.create", "params": {"name": "curve", "geometry": [{"body": "Frame", "edge": "span"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "beam", "set": "girder", "material": "Steel", "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 0.1, "height": 0.2}, "orientation": [0, 0, 1]}}},
            {"command": "model.set.create", "params": {"name": "root", "nodes": [1]}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.step.create", "params": {"name": "Bend", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"]}}
        ]))
        .unwrap();

        let r = s.execute("mesh.member.subdivide", &json!({"element": 1, "divisions": 3})).unwrap();
        let elements: Vec<u32> = serde_json::from_value(r["elements"].clone()).unwrap();
        assert_eq!(elements.len(), 3);
        for set in ["girder", "curve", "along"] {
            assert_eq!(s.model.resolve_set(set).unwrap().elements.len(), if set == "along" { 0 } else { 3 }, "{set}");
        }
        assert_eq!(s.model.set("along").unwrap().edges.len(), 3);
        assert_eq!(s.model.body_elements("Frame"), elements);
        let check = s.execute("model.check", &json!({})).unwrap();
        assert_eq!(check["errors"], 0, "{check}");
    }

    #[test]
    fn member_extrude_creates_end_node_and_respects_units_and_refusals() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        s.model.set_node(1, [0.0, 0.5, 0.0]).unwrap();

        let r = s.execute("mesh.member.extrude", &json!({"node": 1, "delta": [2000.0, 0.0, 0.0], "divisions": 4, "kind": "rod2"})).unwrap();
        let end: u32 = serde_json::from_value(r["end"].clone()).unwrap();
        let nodes: Vec<u32> = serde_json::from_value(r["nodes"].clone()).unwrap();
        let elements: Vec<u32> = serde_json::from_value(r["elements"].clone()).unwrap();
        assert_eq!(s.model.node(end).unwrap().xyz, [2.0, 0.5, 0.0]);
        assert_eq!((nodes.first().copied(), nodes.last().copied()), (Some(1), Some(end)));
        assert_eq!((nodes.len(), elements.len()), (5, 4));
        for e in &elements {
            assert_eq!(s.model.element(*e).unwrap().kind, fieldcraft_model::ElementKind::Rod2);
        }

        let before = (s.model.nodes().len(), s.model.elements().len());
        for bad in [
            json!({"node": 999, "delta": [100.0, 0.0, 0.0], "divisions": 2, "kind": "beam2"}),
            json!({"node": 1, "delta": [0.0, 0.0, 0.0], "divisions": 2, "kind": "beam2"}),
            json!({"node": 1, "delta": [100.0, 0.0, 0.0], "divisions": 0, "kind": "beam2"}),
            json!({"node": 1, "delta": [100.0, 0.0, 0.0], "divisions": 2, "kind": "tet4"}),
        ] {
            assert!(s.execute("mesh.member.extrude", &bad).is_err(), "{bad}");
            assert_eq!((s.model.nodes().len(), s.model.elements().len()), before);
        }
    }

    #[test]
    fn export_vol_keeps_coordinates_in_meters_and_leaves_the_model_unchanged() {
        let dir = crate::tests::TempDir::new();
        let path = dir.path().join("mesh.vol");
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        for (label, xyz) in [(1, [0, 0, 0]), (2, [100, 0, 0]), (3, [0, 100, 0]), (4, [0, 0, 100])] {
            s.execute("mesh.node.add", &json!({"label": label, "xyz": xyz})).unwrap();
        }
        s.execute("mesh.element.add", &json!({"label": 1, "kind": "tet4", "nodes": [1, 2, 3, 4]})).unwrap();

        let journal = s.journal.len();
        let reply = s.execute("mesh.export.vol", &json!({"path": dir.path().join("mesh")})).unwrap();
        assert_eq!(reply["path"], path.to_str().unwrap());
        assert!(s.execute("mesh.export.vol", &json!({"path": dir.path().join("mesh.stl")})).is_err());
        assert_eq!(reply["coordinate_unit"], "m");
        assert_eq!(reply["dimension"], 3);
        assert_eq!(reply["facets"], 4);
        assert_eq!(reply["domains"], json!([{"number": 1, "name": "default", "source": "unassigned"}]));
        assert_eq!(s.journal.len(), journal);
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("points\n4\n0e0 0e0 0e0\n1e-1 0e0 0e0\n"));

        let rejected = s.execute("mesh.export.vol", &json!({"path": path, "materials": ["missing"]}));
        assert!(rejected.is_err());
        assert_eq!(std::fs::read_to_string(&path).unwrap(), text);
    }

    #[test]
    fn export_stl_writes_the_skin_or_a_set() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-stl-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("skin.stl");
        let path_str = path.to_string_lossy().into_owned();
        let mut s = Session::default();
        assert!(s.execute("mesh.export.stl", &json!({"path": path_str})).is_err(), "no mesh");
        s.execute("file.sample", &json!({"name": "cantilever"})).unwrap();
        let journal = s.journal.len();
        let out = s.execute("mesh.export.stl", &json!({"path": path_str})).unwrap();
        let bytes = std::fs::read(&path).unwrap();
        assert!(!bytes.starts_with(b"solid"));
        let skin = fieldcraft_io::stl::triangles(&s.model, &s.model.skin_faces()).unwrap().len();
        assert!(skin >= s.model.skin_faces().len() && skin > 0);
        assert_eq!(out["triangles"], skin);
        assert_eq!(bytes.len(), 84 + 50 * skin);
        assert_eq!(out["bytes"], bytes.len());
        assert_eq!(s.journal.len(), journal, "exporting does not change the model");

        // A set with faces writes only those; one without faces, or an unknown one, is refused.
        let faces = s.model.skin_faces();
        let two: Vec<serde_json::Value> = faces.iter().take(2).map(|f| json!({"element": f.element, "face": f.face})).collect();
        let first = *s.model.elements().keys().next().unwrap();
        s.execute("model.set.create", &json!({"name": "stl_faces", "faces": two})).unwrap();
        s.execute("model.set.create", &json!({"name": "stl_elements", "elements": [first]})).unwrap();
        let out = s.execute("mesh.export.stl", &json!({"path": path_str, "set": "stl_faces"})).unwrap();
        assert_eq!(out["triangles"], fieldcraft_io::stl::triangles(&s.model, &faces[..2]).unwrap().len());
        let other = dir.join("other.stl").to_string_lossy().into_owned();
        let e = s.execute("mesh.export.stl", &json!({"path": other, "set": "nope"})).unwrap_err().to_string();
        assert!(e.contains("no set `nope`"), "{e}");
        let e = s.execute("mesh.export.stl", &json!({"path": other, "set": "stl_elements"})).unwrap_err().to_string();
        assert!(e.contains("has no element faces"), "{e}");
        let e = s.execute("mesh.export.stl", &json!({"path": other, "format": "obj"})).unwrap_err().to_string();
        assert!(e.contains("known: binary, ascii"), "{e}");
        assert!(!dir.join("other.stl").exists());

        let out = s.execute("mesh.export.stl", &json!({"path": path_str, "format": "ascii"})).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.starts_with("solid skin\n"));
        assert_eq!(text.matches("facet normal").count(), skin);
        assert_eq!(out["triangles"], skin);
        // In the display length: the 100 mm beam reaches x = 100, and 0.1 in SI.
        let reach = |text: &str| {
            text.lines()
                .filter_map(|l| l.trim().strip_prefix("vertex "))
                .filter_map(|v| v.split_whitespace().next()?.parse::<f64>().ok())
                .fold(0.0, f64::max)
        };
        assert_eq!((reach(&text), out["units"]["length"].as_str()), (100.0, Some("mm")));
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        let out = s.execute("mesh.export.stl", &json!({"path": path_str, "format": "ascii"})).unwrap();
        assert_eq!((reach(&std::fs::read_to_string(&path).unwrap()), out["units"]["length"].as_str()), (0.1, Some("m")));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn export_stl_refuses_a_mesh_of_lines() {
        let mut s = Session::default();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 2, "xyz": [1, 0, 0]})).unwrap();
        s.execute("mesh.element.add", &json!({"label": 1, "kind": "rod2", "nodes": [1, 2]})).unwrap();
        let path = std::env::temp_dir().join(format!("fieldcraft-stl-lines-{}.stl", std::process::id()));
        let e = s.execute("mesh.export.stl", &json!({"path": path.to_string_lossy()})).unwrap_err().to_string();
        assert!(e.contains("only line elements"), "{e}");
        assert!(!path.exists());
    }

    use serde_json::json;

    use crate::Session;

    fn hex(s: &mut Session, label: u32, first_node: u32, mirror: bool) {
        let corners = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
        for (i, c) in corners.iter().enumerate() {
            let x = if mirror { -c[0] - 2 } else { c[0] };
            s.execute("mesh.node.add", &json!({"label": first_node + i as u32, "xyz": [x, c[1], c[2]]})).unwrap();
        }
        let nodes: Vec<u32> = (first_node..first_node + 8).collect();
        s.execute("mesh.element.add", &json!({"label": label, "kind": "hex8", "nodes": nodes})).unwrap();
    }

    #[test]
    fn delaunay_of_points_reports_tets_and_duplicates() {
        let mut s = Session::default();
        let cube = json!({"points": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 1], [1, 1, 1]]});
        let r = s.execute("mesh.delaunay.points", &cube).unwrap();
        assert_eq!(r["dimension"], 3);
        assert_eq!(r["vertices"], 8);
        assert_eq!(r["duplicates"], json!([[8, 7]]));
        let tets = r["tets"].as_array().unwrap();
        assert!((5..=6).contains(&tets.len()), "{tets:?}");
        assert!(s.journal.is_empty(), "a report does not change the model");

        let flat = s.execute("mesh.delaunay.points", &json!({"points": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]]})).unwrap();
        assert_eq!((flat["dimension"].clone(), flat["tets"].clone()), (json!(2), json!([])));
        for bad in [
            json!({}),
            json!({"points": [[0, 0]]}),
            json!({"points": [[0, 0, "x"]]}),
            json!({"points": [[f64::MAX, 0, 0]]}),
            json!({"points": [[1e-300, 0, 0]]}),
            json!({"points": vec![[0, 0, 0]; 20_001]}),
        ] {
            assert!(s.execute("mesh.delaunay.points", &bad).is_err(), "{bad}");
        }
    }

    fn mark_session() -> Session {
        let mut s = Session::default();
        let corners = json!([[0, 0, 0], [2, 0, 0], [2, 1, 0], [0, 1, 0], [0, 0, 1], [2, 0, 1], [2, 1, 1], [0, 1, 1]]);
        s.execute("mesh.block", &json!({"body": "Bar", "kind": "hex8", "corners": corners, "divisions": [2, 1, 1]})).unwrap();
        s
    }

    /// Two good hexes mark nothing; a corner pulled in marks its element, located, as the set
    /// the viewport draws; looser limits empty it; undo brings it back.
    #[test]
    fn marks_bad_elements_as_a_set() {
        let mut s = mark_session();
        let r = s.execute("mesh.quality.mark", &json!({})).unwrap();
        assert_eq!((r["measured"].as_u64(), r["marked"].as_u64()), (Some(2), Some(0)), "{r}");
        assert!(s.model.set(super::MARKED_SET).is_none() && r["set"].is_null());
        assert_eq!(r["limits"]["scaled_jacobian"], 0.2);
        // Pull the far top corner of the second hex nearly onto its middle.
        // Stored in metres: the corner at 2, 1, 1 mm.
        let (&corner, _) = s.model.nodes().iter().find(|(_, n)| n.xyz == [0.002, 0.001, 0.001]).unwrap();
        let (&bad, _) = s.model.elements().iter().find(|(_, e)| e.nodes.contains(&corner)).unwrap();
        s.execute("mesh.node.add", &json!({"label": corner, "xyz": [1.7, 0.7, 0.7]})).unwrap();
        let r = s.execute("mesh.quality.mark", &json!({})).unwrap();
        assert_eq!((r["marked"].as_u64(), r["invalid"].as_u64()), (Some(1), Some(0)), "{r}");
        assert_eq!(r["set"], super::MARKED_SET);
        let e = &r["elements"][0];
        assert_eq!((e["label"].as_u64(), e["kind"].as_str(), e["body"].as_str()), (Some(bad as u64), Some("hex8"), Some("Bar")), "{e}");
        assert!(e["failed"].as_array().unwrap().iter().any(|f| f["metric"] == "scaled_jacobian"), "{e}");
        let at: Vec<f64> = e["at"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
        assert!(at[0] > 1.0 && at[0] < 2.0, "{at:?}");
        assert!(r["summary"].as_str().unwrap().starts_with("1 of 2 elements marked"), "{r}");
        assert_eq!(s.model.set(super::MARKED_SET).unwrap().elements, [bad]);
        assert_eq!(crate::view::marked(&s).into_iter().collect::<Vec<_>>(), [bad]);
        // The picture draws its faces in the marker colour, and only its.
        let p = crate::view::Palette::LIGHT;
        let (scene, _, _) = crate::view::scene(&s, &p);
        let red = scene.tris.iter().filter(|t| t.color == p.marked).count();
        assert_eq!(red, 5 * 2, "the bad hex's outer faces (all but the shared one), as triangles");
        // Without limits the (valid) element passes and the set goes.
        let all_off = json!({"limits": {"scaled_jacobian": null, "min_dihedral": null, "max_dihedral": null, "aspect_ratio": null, "min_angle": null, "max_angle": null}});
        let r = s.execute("mesh.quality.mark", &all_off).unwrap();
        assert_eq!(r["marked"], 0, "{r}");
        assert!(s.model.set(super::MARKED_SET).is_none());
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.model.set(super::MARKED_SET).unwrap().elements, [bad], "undo restores the marks");
        // Only the elements asked about.
        let other = s.model.elements().keys().copied().find(|l| *l != bad).unwrap();
        assert_eq!(s.execute("mesh.quality.mark", &json!({"elements": [other]})).unwrap()["marked"], 0);
    }

    #[test]
    fn mark_rejects_hostile_parameters() {
        let mut s = Session::default();
        assert!(s.execute("mesh.quality.mark", &json!({})).is_err(), "needs a mesh");
        let mut s = mark_session();
        for p in [
            json!({"limits": {"nope": 1}}),
            json!({"limits": {"scaled_jacobian": "low"}}),
            json!({"limits": {"scaled_jacobian": true}}),
            json!({"limits": [0.2]}),
            json!({"limits": {"x".repeat(10000): 1}}),
            json!({"elements": [0]}),
            json!({"elements": [99]}),
            json!({"elements": "all"}),
        ] {
            assert!(s.execute("mesh.quality.mark", &p).is_err(), "{p}");
        }
    }

    /// The two-hex bar of [`mark_session`] with its x = 2 mm face named `tip`, and sets over the
    /// body, the face and the tip's top corner node.
    fn verify_session() -> Session {
        let mut s = Session::default();
        let corners = json!([[0, 0, 0], [2, 0, 0], [2, 1, 0], [0, 1, 0], [0, 0, 1], [2, 0, 1], [2, 1, 1], [0, 1, 1]]);
        s.execute("mesh.block", &json!({"body": "Bar", "kind": "hex8", "corners": corners, "divisions": [2, 1, 1], "faces": {"4": "tip"}})).unwrap();
        s.execute("model.set.create", &json!({"name": "bar", "geometry": [{"body": "Bar"}]})).unwrap();
        s.execute("model.set.create", &json!({"name": "tip", "geometry": [{"body": "Bar", "face": "tip"}]})).unwrap();
        let corner = tip_corner(&s);
        s.execute("model.set.create", &json!({"name": "corner", "nodes": [corner]})).unwrap();
        s
    }

    /// The node at (2, 1, 1) mm, stored in metres.
    fn tip_corner(s: &Session) -> u32 {
        s.model.nodes().iter().find(|(_, n)| n.xyz == [0.002, 0.001, 0.001]).map(|(&l, _)| l).unwrap()
    }

    /// A body set verifies its elements, a face set the elements on the face, a node set the
    /// elements using its nodes; a report leaves the model alone.
    #[test]
    fn verifies_a_set_over_a_body_a_face_and_nodes() {
        let mut s = verify_session();
        let journal = s.journal.len();
        let r = s.execute("mesh.verify", &json!({"set": "bar"})).unwrap();
        assert_eq!(
            (r["by"].as_str(), r["checked"].as_u64(), r["measured"].as_u64(), r["valid"].as_u64()),
            (Some("elements"), Some(2), Some(2), Some(2)),
            "{r}"
        );
        assert_eq!((r["failing"].as_u64(), r["elements"].as_array().map(Vec::len)), (Some(0), Some(0)), "{r}");
        assert_eq!(r["set"], "bar");
        assert!((r["volume"].as_f64().unwrap() - 2.0).abs() < 1e-9, "in mm³: {r}");
        assert_eq!(r["metrics"]["scaled_jacobian"]["histogram"]["counts"].as_array().map(Vec::len), Some(10));
        assert!(r["summary"].as_str().unwrap().starts_with("set `bar`: 2 elements, all valid"), "{r}");
        assert_eq!(r["limits"]["scaled_jacobian"], 0.2);

        // Pull the tip's top corner in: the hex at the tip fails, the other does not.
        let corner = tip_corner(&s);
        let (&bad, _) = s.model.elements().iter().find(|(_, e)| e.nodes.contains(&corner)).unwrap();
        s.execute("mesh.node.add", &json!({"label": corner, "xyz": [1.7, 0.7, 0.7]})).unwrap();
        let journal_after_move = s.journal.len();
        assert!(journal_after_move > journal);
        for (set, by) in [("bar", "elements"), ("tip", "faces"), ("corner", "nodes")] {
            let r = s.execute("mesh.verify", &json!({"set": set, "bins": 4})).unwrap();
            assert_eq!(r["by"], by, "{r}");
            assert_eq!(r["failing"], 1, "{set}: {r}");
            let e = &r["elements"][0];
            assert_eq!((e["label"].as_u64(), e["body"].as_str(), e["valid"].as_bool()), (Some(u64::from(bad)), Some("Bar"), Some(true)), "{e}");
            assert!(e["failed"].as_array().unwrap().iter().any(|f| f["metric"] == "scaled_jacobian"), "{e}");
            assert_eq!(r["metrics"]["scaled_jacobian"]["histogram"]["counts"].as_array().map(Vec::len), Some(4));
            assert!(r["marked_set"].is_null());
        }
        let tip = s.execute("mesh.verify", &json!({"set": "tip"})).unwrap();
        assert_eq!((tip["checked"].as_u64(), tip["measured"].as_u64()), (Some(1), Some(1)), "only the hex on the face: {tip}");
        assert_eq!(s.journal.len(), journal_after_move, "verifying does not change the model");
        assert!(s.model.set(super::MARKED_SET).is_none());

        // Looser limits pass it.
        let r = s.execute("mesh.verify", &json!({"set": "bar", "limits": {"scaled_jacobian": null, "aspect_ratio": null}})).unwrap();
        assert_eq!(r["failing"], 0, "{r}");
    }

    /// `mark` keeps the set's failing elements as the marked set, one undo step.
    #[test]
    fn verify_marks_the_failing_elements_of_the_set() {
        let mut s = verify_session();
        let corner = tip_corner(&s);
        s.execute("mesh.node.add", &json!({"label": corner, "xyz": [1.7, 0.7, 0.7]})).unwrap();
        let r = s.execute("mesh.verify", &json!({"set": "tip", "mark": true})).unwrap();
        assert_eq!(r["marked_set"], super::MARKED_SET, "{r}");
        let (&bad, _) = s.model.elements().iter().find(|(_, e)| e.nodes.contains(&corner)).unwrap();
        assert_eq!(s.model.set(super::MARKED_SET).unwrap().elements, [bad]);
        assert_eq!(crate::view::marked(&s).into_iter().collect::<Vec<_>>(), [bad]);
        s.execute("edit.undo", &json!({})).unwrap();
        assert!(s.model.set(super::MARKED_SET).is_none(), "undo takes the marks back");
    }

    /// An inverted element in the set is certified invalid; a set without it is all valid.
    #[test]
    fn verify_detects_an_invalid_element_in_the_set() {
        let mut s = Session::default();
        hex(&mut s, 1, 1, false);
        hex(&mut s, 2, 11, true);
        s.execute("model.set.create", &json!({"name": "good", "elements": [1]})).unwrap();
        s.execute("model.set.create", &json!({"name": "both", "elements": [1, 2]})).unwrap();
        let r = s.execute("mesh.verify", &json!({"set": "both"})).unwrap();
        assert_eq!((r["valid"].clone(), r["invalid"].clone()), (json!(1), json!({"count": 1, "labels": [2]})), "{r}");
        assert_eq!(
            (r["failing"].as_u64(), r["elements"][0]["label"].as_u64(), r["elements"][0]["valid"].as_bool()),
            (Some(1), Some(2), Some(false)),
            "{r}"
        );
        assert!(r["summary"].as_str().unwrap().contains("1 invalid"), "{r}");
        let r = s.execute("mesh.verify", &json!({"set": "good"})).unwrap();
        assert_eq!((r["valid"].as_u64(), r["invalid"]["count"].as_u64(), r["failing"].as_u64()), (Some(1), Some(0), Some(0)), "{r}");
    }

    /// A missing set, one naming members not on the mesh and one reaching no element are
    /// refused, as are hostile parameters.
    #[test]
    fn verify_refuses_missing_empty_and_hostile_sets() {
        let mut s = Session::default();
        assert!(s.execute("mesh.verify", &json!({"set": "bar"})).is_err(), "needs a mesh");
        let mut s = verify_session();
        let e = s.execute("mesh.verify", &json!({"set": "nope"})).unwrap_err().to_string();
        assert!(e.contains("no set `nope`"), "{e}");
        s.execute("mesh.node.add", &json!({"label": 90_000, "xyz": [9, 9, 9]})).unwrap();
        s.execute("model.set.create", &json!({"name": "lone", "nodes": [90_000]})).unwrap();
        let e = s.execute("mesh.verify", &json!({"set": "lone"})).unwrap_err().to_string();
        assert!(e.contains("reaches no element"), "{e}");
        let first = s.model.elements().keys().copied().next().unwrap();
        s.execute("model.set.create", &json!({"name": "stale", "nodes": [90_000], "elements": [first]})).unwrap();
        s.execute("mesh.element.remove", &json!({"label": first})).unwrap();
        let e = s.execute("mesh.verify", &json!({"set": "stale"})).unwrap_err().to_string();
        assert!(e.contains("is not in the mesh"), "{e}");
        let journal = s.journal.len();
        for p in [
            json!({}),
            json!({"set": 7}),
            json!({"set": null}),
            json!({"set": "x".repeat(100_000)}),
            json!({"set": "bar", "bins": 0}),
            json!({"set": "bar", "bins": 1e9}),
            json!({"set": "bar", "bins": -1}),
            json!({"set": "bar", "limits": {"nope": 1}}),
            json!({"set": "bar", "limits": {"scaled_jacobian": "low"}}),
            json!({"set": "bar", "limits": [0.2]}),
            json!({"set": "bar", "mark": "yes"}),
            json!({"set": "bar", "mark": 1}),
        ] {
            assert!(s.execute("mesh.verify", &p).is_err(), "{p}");
        }
        assert_eq!(s.journal.len(), journal, "refusals change nothing");
    }

    #[test]
    fn reports_quality_and_inverted_elements() {
        let mut s = Session::default();
        hex(&mut s, 1, 1, false);
        hex(&mut s, 2, 11, true);
        let journal = s.journal.len();
        let r = s.execute("mesh.quality", &json!({"bins": 2})).unwrap();
        assert_eq!(r["measured"], 2);
        assert_eq!(r["valid"], 1);
        assert_eq!(r["invalid"], json!({"count": 1, "labels": [2]}));
        assert_eq!(r["volume"], 0.0);
        let sj = &r["metrics"]["scaled_jacobian"];
        assert_eq!((sj["min"].clone(), sj["max"].clone(), sj["worst"].clone()), (json!(-1.0), json!(1.0), json!(2)));
        assert_eq!(sj["histogram"]["counts"], json!([1, 1]));
        assert_eq!(s.journal.len(), journal, "a report does not change the model");

        let one = s.execute("mesh.quality", &json!({"elements": [1, 1]})).unwrap();
        assert_eq!((one["measured"].clone(), one["volume"].clone()), (json!(1), json!(1.0)));
        assert!(s.execute("mesh.quality", &json!({"elements": [3]})).is_err());
        assert!(s.execute("mesh.quality", &json!({"elements": [0]})).is_err());
        assert!(s.execute("mesh.quality", &json!({"bins": 0})).is_err());
        assert!(s.execute("mesh.quality", &json!({"bins": 1e9})).is_err());
        assert!(s.execute("mesh.quality", &json!({"elements": "all"})).is_err());
    }

    #[test]
    fn a_tessellated_block_is_a_valid_boundary() {
        use fieldcraft_mesh::surface::{BoundarySurface, FeatureKind, SurfaceOptions};
        let mesh = fieldcraft_geometry::block([0.0; 3], [2.0, 3.0, 4.0]).unwrap().tessellate(0.01).unwrap();
        let options = SurfaceOptions { weld_distance: mesh.weld_distance, ..SurfaceOptions::default() };
        let s = BoundarySurface::new(&mesh.positions, &mesh.triangles, &mesh.tri_face, &options).unwrap();
        assert_eq!(s.points().len(), mesh.positions.len(), "the analysis tessellation's faces share their nodes already");
        assert_eq!((s.shells().len(), s.shells()[0].genus), (1, 0));
        assert!((s.volume() - 24.0).abs() < 1e-9, "{}", s.volume());
        assert!(s.feature_edges().iter().all(|e| e.kind == FeatureKind::FaceBoundary));
        assert_eq!(s.feature_corners().len(), 8);
        let length: f64 = s
            .feature_edges()
            .iter()
            .map(|e| {
                let [a, b] = e.vertices.map(|v| s.points()[v as usize]);
                ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
            })
            .sum();
        assert!((length - 4.0 * (2.0 + 3.0 + 4.0)).abs() < 1e-9, "the twelve edges: {length}");
    }

    #[test]
    fn surface_check_on_an_open_design_and_on_imported_surfaces() {
        use std::sync::Arc;

        use fieldcraft_geometry::sample::{Plate, plate_design};
        use fieldcraft_geometry::tagged_mesh::TaggedSurface;
        use fieldcraft_geometry::{SurfaceMesh, open_design};

        let plate = Plate::default();
        let mut s = Session { design: Some(Arc::new(open_design(&plate_design(&plate).unwrap()).unwrap())), ..Session::default() };
        let r = s.execute("mesh.surface.check", &json!({"body": "Body1", "tolerance": 0.05})).unwrap();
        assert_eq!(r["valid"], true, "{r}");
        assert_eq!(r["faces"], 7);
        assert_eq!(r["shells"].as_array().unwrap().len(), 1);
        assert_eq!(r["shells"][0]["genus"], 1, "the hole is a handle");
        let exact = (plate.width * plate.depth - std::f64::consts::PI * (plate.hole_diameter / 2.0).powi(2)) * plate.thickness;
        let volume = r["volume"].as_f64().unwrap();
        assert!(volume >= exact && volume < exact * 1.01, "a polygonal hole inscribed in the circle: {volume} vs {exact}");
        assert!(r["feature_edges"]["face_boundary"].as_u64().unwrap() > 12);
        assert!(r["feature_corners"].as_u64().unwrap() >= 8);
        // Every face has its exact surface: no creases inside them, and no triangle faces the
        // other way.
        assert_eq!(r["feature_edges"]["sharp"], 0, "{r}");
        assert_eq!((&r["reversed_facets"], &r["warnings"]), (&json!([]), &json!([])), "{r}");
        assert!(s.journal.is_empty(), "a check changes nothing");
        // Without a tolerance, the meshers' own: a thousandth of the diagonal.
        let r = s.execute("mesh.surface.check", &json!({"body": "Body1"})).unwrap();
        assert_eq!((&r["valid"], &r["faces"]), (&json!(true), &json!(7)), "{r}");
        assert!(s.execute("geometry.tessellate", &json!({"body": "Body1"})).is_ok());
        assert!(s.execute("geometry.tessellate", &json!({"body": "Body1", "tolerance": "fine"})).is_err());

        // A tagged tetrahedron, and the same with a face missing.
        let p = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let t = vec![[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]];
        let tet =
            SurfaceMesh { positions: p.clone(), triangles: t.clone(), tri_face: vec![0, 1, 1, 1], weld_distance: 0.0, ..SurfaceMesh::default() };
        let open = SurfaceMesh { positions: p, triangles: t[..3].to_vec(), tri_face: vec![0, 1, 1], weld_distance: 0.0, ..SurfaceMesh::default() };
        for mesh in [tet, open] {
            s.surfaces.push(Arc::new(TaggedSurface { name: "Tet".into(), file: String::new(), mesh, faces: 2, original: None }));
        }
        let r = s.execute("mesh.surface.check", &json!({"surface": 0, "feature_angle": 180})).unwrap();
        assert_eq!((r["valid"].clone(), r["feature_edges"].clone()), (json!(true), json!({"face_boundary": 3, "sharp": 0})));
        let r = s.execute("mesh.surface.check", &json!({"surface": 1})).unwrap();
        assert_eq!(r["valid"], false);
        assert_eq!(r["defects"]["count"], 3);
        assert_eq!(r["defects"]["listed"][0]["kind"], "open_edge");
        assert!(r["defects"]["listed"][0]["at"].is_array());

        for bad in [
            json!({"surface": 2}),
            json!({"surface": -1}),
            json!({"surface": 0, "body": "Body1"}),
            json!({}),
            json!({"surface": 0, "weld": 1.0}),
            json!({"surface": 0, "weld": "fine"}),
            json!({"surface": 0, "weld_distance": -1}),
            json!({"surface": 0, "weld_distance": 1}),
            json!({"surface": 0, "feature_angle": 0}),
            json!({"body": "Nope", "tolerance": 0.05}),
        ] {
            assert!(s.execute("mesh.surface.check", &bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn tet_generate_meshes_a_body_with_tags_and_replaces_its_mesh() {
        use std::sync::Arc;

        use fieldcraft_geometry::open_design;
        use fieldcraft_geometry::sample::{Plate, plate_design};

        let plate = Plate::default();
        let mut s = Session { design: Some(Arc::new(open_design(&plate_design(&plate).unwrap()).unwrap())), ..Session::default() };
        let r = s.execute("mesh.tet.generate", &json!({"body": "Body1", "tolerance": 0.5})).unwrap();
        let elements = r["elements"].as_u64().unwrap() as usize;
        assert!(elements > 0, "{r}");
        assert_eq!(s.model.elements().len(), elements);
        assert!(s.model.elements().values().all(|e| e.kind == fieldcraft_model::ElementKind::Tet4));
        let (volume, boundary) = (r["volume"].as_f64().unwrap(), r["boundary_volume"].as_f64().unwrap());
        assert!((volume - boundary).abs() <= 1e-9 * boundary, "{r}");
        // Every element is on the body; boundary faces carry the 7 face names.
        let c = s.model.classification();
        assert_eq!(c.elements().len(), elements);
        let faces: std::collections::BTreeSet<u32> = c.elements().values().flat_map(|t| t.faces.values().copied()).collect();
        assert_eq!(faces.len(), 7);
        let tagged: usize = c.elements().values().map(|t| t.faces.len()).sum();
        assert_eq!(tagged as u64, r["boundary_faces"].as_u64().unwrap());
        // The certified quality report agrees.
        let q = s.execute("mesh.quality", &json!({})).unwrap();
        assert_eq!(q["valid"].as_u64().unwrap() as usize, elements);
        assert!(q["summary"].as_str().unwrap().starts_with(&format!("{elements} elements, all valid; scaled Jacobian min ")), "{q}");
        // A second run replaces the body's mesh (#267).
        let again = s.execute("mesh.tet.generate", &json!({"body": "Body1", "tolerance": 0.5})).unwrap();
        assert_eq!(again["replaced"][0]["elements"].as_u64().unwrap() as usize, elements, "{again}");
        assert_eq!(s.model.elements().len(), elements);
        // The same mesh again, under the same labels: nothing changed, so no undo step.
        assert_eq!(s.journal.len(), 1);

        let journal = s.journal.len();
        let model = s.model.clone();
        for bad in [
            json!({"body": "Body1", "tolerance": 0.5, "max_steiner": -1}),
            json!({"body": "Body1", "tolerance": 0.5, "max_steiner": 1e300}),
            json!({"body": "Body1", "tolerance": 0.5, "max_tets": 0}),
            json!({"body": "Body1", "tolerance": 0.5, "max_tets": 10}),
            json!({"body": "Body1", "tolerance": 0.5, "max_tets": "many"}),
            json!({"body": "Body1", "tolerance": -1}),
            json!({"body": "Nope", "tolerance": 0.5}),
            json!({"body": "Body1", "surface": 0}),
            json!({"surface": 0}),
        ] {
            assert!(s.execute("mesh.tet.generate", &bad).is_err(), "{bad}");
        }
        assert_eq!((s.journal.len(), &s.model), (journal, &model), "failures change nothing");
    }

    /// Without parameters every body of the open design is meshed, each at a tolerance from its
    /// size; an error says which body it is about.
    #[test]
    fn tet_generate_defaults_to_every_body() {
        let commands = json!({"commands": [
            {"command": "solid.box", "params": {"length": 20, "width": 10, "height": 10, "body_name": "Box"}},
            {"command": "solid.split_body", "params": {"body": "Box", "plane": {"origin": [10, 0, 0], "normal": [1, 0, 0]}}},
        ]});
        let bytes = fieldcraft_geometry::script_design(&commands.to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        assert!(s.execute("mesh.tet.generate", &json!({})).unwrap_err().to_string().contains("Needs an open design"));
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let r = s.execute("mesh.tet.generate", &json!({})).unwrap();
        let bodies = r["bodies"].as_array().unwrap();
        assert_eq!(bodies.len(), 2, "{r}");
        assert_eq!(r["kind"], "tet4");
        assert!((r["volume"].as_f64().unwrap() - 2000.0).abs() < 1e-6, "{r}");
        assert_eq!(s.model.elements().len() as u64, r["elements"].as_u64().unwrap());
        assert_eq!(s.model.classification().elements().len(), s.model.elements().len(), "every element is on its body");
        // The second body's labels follow the first's.
        assert_eq!(bodies[1]["first_element"].as_u64(), Some(bodies[0]["elements"].as_u64().unwrap() + 1));
        assert_eq!(s.journal.len(), 2);
        // Both bodies take one size from their joint diagonal; a body named alone, its own.
        let joint = (20.0f64 * 20.0 + 10.0 * 10.0 + 10.0 * 10.0).sqrt() / fieldcraft_mesh::tet::DEFAULT_ELEMENTS_ACROSS;
        assert!(bodies.iter().all(|b| (b["size"].as_f64().unwrap() - joint).abs() < 1e-9 * joint), "{r}");
        let one = s.execute("mesh.tet.generate", &json!({"body": bodies[0]["body"]})).unwrap();
        let alone = (3.0f64 * 10.0 * 10.0).sqrt() / fieldcraft_mesh::tet::DEFAULT_ELEMENTS_ACROSS;
        assert!((one["bodies"][0]["size"].as_f64().unwrap() - alone).abs() < 1e-9 * alone, "{one}");
        let e = s.execute("mesh.tet.generate", &json!({"max_tets": 1})).unwrap_err().to_string();
        assert!(e.starts_with("body `Box"), "{e}");
    }

    /// A block standing on a larger plate, meshed coarsely: the joined faces leave a few element
    /// faces unmerged near the block's corner. The reply says so, and the duplicates check agrees;
    /// finer, the faces join whole and nothing is said (#2394).
    #[test]
    fn a_joined_face_left_partly_cracked_is_said() {
        let pair = json!([
            {"command": "solid.box", "params": {"corner": [0, 0, 0], "length": 75.5, "width": 57.5, "height": 27, "body_name": "A"}},
            {"command": "solid.box", "params": {"corner": [28, 3, 27], "length": 44, "width": 42, "height": 5.5, "body_name": "B"}},
        ]);
        let cracks = |s: &mut Session| s.execute("mesh.check.duplicates", &json!({})).unwrap()["counts"]["cracks"].as_u64().unwrap();
        let (_d, mut s, r) = tet_meshed(pair.clone(), 12.58);
        let open = r["interfaces"].as_array().unwrap().iter().filter_map(|i| i["open_faces"].as_u64()).sum::<u64>();
        assert!(open > 0 && open == cracks(&mut s), "{r}");
        assert!(r["warnings"].to_string().contains("did not meet the other mesh node for node"), "{r}");
        let (_d, mut s, r) = tet_meshed(pair, 2.75);
        assert_eq!(cracks(&mut s), 0);
        assert!(!r["warnings"].to_string().contains("did not meet"), "{r}");
    }

    /// A block 0.1 mm above a plate, or 0.2 mm into it, is joined to it at a 4 mm element size (the
    /// faces lie within twice the tessellation tolerance, a thousandth of the size of the pair):
    /// the reply says how far apart the joined faces really were, and warns; the block standing
    /// exactly on the plate joins with nothing said.
    #[test]
    fn faces_joined_across_a_gap_or_an_overlap_are_said() {
        let pair = |z: f64| {
            json!([
                {"command": "solid.box", "params": {"corner": [0, 0, 0], "length": 100, "width": 60, "height": 10, "body_name": "Base"}},
                {"command": "solid.box", "params": {"corner": [40, 0, z], "length": 20, "width": 60, "height": 40, "body_name": "Block"}},
            ])
        };
        let merged = |r: &serde_json::Value| r["interfaces"].as_array().unwrap().iter().find(|i| i["joined"] == "merged").cloned();
        let (_d, _s, r) = tet_meshed(pair(10.0), 4.0);
        let i = merged(&r).unwrap_or_else(|| panic!("{r}"));
        assert!(i["gap"].is_null() && i["overlap"].is_null() && r["warnings"] == json!([]), "{r}");
        let (_d, _s, r) = tet_meshed(pair(10.1), 4.0);
        let i = merged(&r).unwrap_or_else(|| panic!("the 0.1 mm gap is joined at 4 mm: {r}"));
        assert!((i["gap"].as_f64().unwrap() - 0.1).abs() < 1e-6, "{r}");
        assert!(r["warnings"].to_string().contains("joined across a gap of up to 0.1"), "{r}");
        let (_d, _s, r) = tet_meshed(pair(9.8), 4.0);
        let i = merged(&r).unwrap_or_else(|| panic!("the 0.2 mm overlap is joined at 4 mm: {r}"));
        assert!((i["overlap"].as_f64().unwrap() - 0.2).abs() < 1e-6, "{r}");
        // The overlap of 20 × 60 × 0.2 mm is there once: the two meshes meet on one face.
        assert!((r["volume"].as_f64().unwrap() - (108_000.0 - 240.0)).abs() < 1.0, "{r}");
        assert!(r["warnings"].to_string().contains("where they overlap by up to 0.2"), "{r}");
        // A block whose underside rises from 0.01 to 0.07 mm above the plate: the gap is the larger.
        let profile = |points: serde_json::Value, name: &str| {
            [
                json!({"command": "sketch.create", "params": {"plane": "XY", "name": name}}),
                json!({"command": "sketch.line", "params": {"points": points}}),
                json!({"command": "sketch.finish", "params": {}}),
                json!({"command": "solid.extrude", "params": {"distance": 20, "operation": "new", "body_name": name}}),
            ]
        };
        let mut wedge = profile(json!([[0, 0], [110, 0], [110, 10], [0, 10], [0, 0]]), "Base").to_vec();
        wedge.extend(profile(json!([[40, 10.01], [100, 10.07], [100, 30], [40, 30], [40, 10.01]]), "Block"));
        let (_d, _s, r) = tet_meshed(json!(wedge), 4.0);
        let i = merged(&r).unwrap_or_else(|| panic!("{r}"));
        assert!((i["gap"].as_f64().unwrap() - 0.07).abs() < 1e-5, "{r}");
        // In a model shown in metres, the lengths are in metres too.
        let bytes = fieldcraft_geometry::script_design(&json!({"commands": pair(10.1)}).to_string()).unwrap();
        let (_d, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "SI"})).unwrap();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let r = s.execute("mesh.tet.generate", &json!({"size": 0.004})).unwrap();
        let i = merged(&r).unwrap_or_else(|| panic!("{r}"));
        assert!((i["gap"].as_f64().unwrap() - 1e-4).abs() < 1e-9, "{r}");
    }

    /// Tet-mesh every body of the design `commands` builds at `size`; the reply, and the session.
    fn tet_meshed(commands: serde_json::Value, size: f64) -> (crate::tests::TempDir, Session, serde_json::Value) {
        let bytes = fieldcraft_geometry::script_design(&json!({"commands": commands}).to_string()).unwrap();
        let (dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let r = s.execute("mesh.tet.generate", &json!({"size": size})).unwrap();
        (dir, s, r)
    }

    /// Every interface of `r` merged, no coincident node or crack left, and the reply's node
    /// count the model's.
    fn conforms(s: &mut Session, r: &serde_json::Value, interfaces: usize) {
        let list = r["interfaces"].as_array().unwrap();
        assert_eq!(list.len(), interfaces, "{r}");
        assert!(list.iter().all(|i| i["joined"] == "merged"), "{r}");
        assert_eq!(r["warnings"], json!([]), "{r}");
        assert_eq!(r["shared"]["faces"], json!(interfaces), "{r}");
        assert_eq!(r["shared"]["refused"], json!([]), "{r}");
        let d = s.execute("mesh.check.duplicates", &json!({})).unwrap();
        assert_eq!((d["counts"]["coincident"].as_u64(), d["counts"]["cracks"].as_u64()), (Some(0), Some(0)), "{d}");
        assert_eq!(r["nodes"].as_u64().unwrap() as usize, s.model.nodes().len(), "{r}");
    }

    /// A plain 40 × 30 × 20 block at the automatic size: improvement ends by its own rule, no pass
    /// stopped at a cap (it took 14 passes against a cap of 10 before).
    #[test]
    fn a_plain_block_tet_meshes_without_reaching_a_cap() {
        let bytes = fieldcraft_geometry::script_design(
            &json!({"commands": [{"command": "solid.box", "params": {"length": 40, "width": 30, "height": 20, "body_name": "Block"}}]}).to_string(),
        )
        .unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let r = s.execute("mesh.tet.generate", &json!({})).unwrap();
        let q = &r["bodies"][0]["quality"];
        assert_eq!(q["stopped"], json!([]), "{q}");
        assert!(q["improvement"]["passes"].as_u64().unwrap() < fieldcraft_mesh::tet::improve::MAX_PASSES as u64, "{q}");
    }

    /// Two touching boxes (a box split in two) share one triangulation of the face they touch on,
    /// and their tetrahedra meet node for node there.
    #[test]
    fn touching_boxes_tet_meshed_together_conform() {
        let (_dir, mut s, r) = tet_meshed(
            json!([
                {"command": "solid.box", "params": {"length": 20, "width": 10, "height": 10, "body_name": "Box"}},
                {"command": "solid.split_body", "params": {"body": "Box", "plane": {"origin": [10, 0, 0], "normal": [1, 0, 0]}}},
            ]),
            2.5,
        );
        conforms(&mut s, &r, 1);
    }

    /// An L of three boxes (one beside the corner box, one on it) conforms across both faces the
    /// corner box touches; the other two meet along an edge only, which is no interface.
    #[test]
    fn an_l_of_three_boxes_tet_meshed_together_conforms() {
        let (_dir, mut s, r) = tet_meshed(
            json!([
                {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "corner": [0, 0, 0], "body_name": "Corner"}},
                {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "corner": [10, 0, 0], "operation": "new_body", "body_name": "Side"}},
                {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "corner": [0, 0, 10], "operation": "new_body", "body_name": "Top"}},
            ]),
            2.5,
        );
        conforms(&mut s, &r, 2);
    }

    /// Two boxes side by side on a base: the base's top covers both their bottoms, so it stands
    /// for two faces of two bodies, and the two boxes' faces on each other are the third pair.
    #[test]
    fn a_face_covering_two_neighbours_tet_meshes_conforming() {
        let (_dir, mut s, r) = tet_meshed(
            json!([
                {"command": "solid.box", "params": {"length": 20, "width": 10, "height": 10, "corner": [0, 0, 0], "body_name": "Base"}},
                {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "corner": [0, 0, 10], "operation": "new_body", "body_name": "Left"}},
                {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "corner": [10, 0, 10], "operation": "new_body", "body_name": "Right"}},
            ]),
            2.5,
        );
        conforms(&mut s, &r, 3);
    }

    /// Four boxes meeting along one line (two cells beside each other, two more on them), as the
    /// bracket's legs meet: four interfaces, all shared through the one line.
    #[test]
    fn four_boxes_meeting_along_a_line_tet_mesh_conforming() {
        let (_dir, mut s, r) = tet_meshed(
            json!([
                {"command": "solid.box", "params": {"length": 8, "width": 16, "height": 10, "corner": [0, 0, 0], "body_name": "A"}},
                {"command": "solid.box", "params": {"length": 8, "width": 6, "height": 10, "corner": [0, 16, 0], "operation": "new_body", "body_name": "B"}},
                {"command": "solid.box", "params": {"length": 8, "width": 16, "height": 20, "corner": [0, 0, 10], "operation": "new_body", "body_name": "C"}},
                {"command": "solid.box", "params": {"length": 8, "width": 6, "height": 20, "corner": [0, 16, 10], "operation": "new_body", "body_name": "D"}},
            ]),
            2.5,
        );
        conforms(&mut s, &r, 4);
    }

    /// Two boxes stacked half off each other: their faces overlap in part, each one's outline is
    /// put into the other, and they share the half they have in common.
    #[test]
    fn boxes_overlapping_in_part_tet_mesh_conforming() {
        let (_dir, mut s, r) = tet_meshed(
            json!([
                {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "corner": [0, 0, 0], "body_name": "Lower"}},
                {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "corner": [5, 0, 10], "operation": "new_body", "body_name": "Upper"}},
            ]),
            2.5,
        );
        conforms(&mut s, &r, 1);
    }

    /// A box on two: its bottom overlaps the first one's top in part (that pair found first) and
    /// covers the second one's whole; the bottom's part off the first stands for the second.
    #[test]
    fn a_face_overlapping_one_box_in_part_and_covering_another_tet_meshes_conforming() {
        let (_dir, mut s, r) = tet_meshed(
            json!([
                {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "corner": [15, 0, 0], "body_name": "Part"}},
                {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "corner": [0, 0, 0], "operation": "new_body", "body_name": "Whole"}},
                {"command": "solid.box", "params": {"length": 20, "width": 10, "height": 10, "corner": [0, 0, 10], "operation": "new_body", "body_name": "Top"}},
            ]),
            2.5,
        );
        conforms(&mut s, &r, 2);
    }

    /// A small box on the middle of a large box's top: the large face covers the small one, its
    /// triangles inside the small one's outline stand for it.
    #[test]
    fn a_small_box_on_a_large_one_tet_meshes_conforming() {
        let (_dir, mut s, r) = tet_meshed(
            json!([
                {"command": "solid.box", "params": {"length": 20, "width": 20, "height": 5, "corner": [0, 0, 0], "body_name": "Plate"}},
                {"command": "solid.box", "params": {"length": 6, "width": 6, "height": 6, "corner": [7, 7, 5], "operation": "new_body", "body_name": "Block"}},
            ]),
            2.5,
        );
        conforms(&mut s, &r, 1);
    }

    /// `bodies` tet-meshes two cells of a three-cell box in one undo step, and the meshers' targets
    /// name the listed bodies only.
    #[test]
    fn tet_generate_meshes_listed_bodies_in_one_step() {
        let (_dir, mut s) = crate::cmd::hex::tests::split_box(true);
        let names = crate::cmd::hex::tests::body_names(&mut s);
        let listed = [names[0].clone(), names[2].clone()];
        let p = json!({"bodies": listed});
        let targets = crate::MESHERS.iter().find(|(m, _)| *m == "mesh.tet.generate").unwrap().1;
        assert_eq!(targets(&s, &p).unwrap(), listed);
        let journal = s.journal.len();
        let r = s.execute("mesh.tet.generate", &p).unwrap();
        assert_eq!(r["bodies"].as_array().unwrap().len(), 2, "{r}");
        assert_eq!(r["elements"].as_u64().unwrap() as usize, s.model.elements().len());
        for b in &listed {
            assert!(!s.model.body_elements(b).is_empty(), "{b}");
        }
        assert!(s.model.body_elements(&names[1]).is_empty());
        assert_eq!(s.journal.len(), journal + 1, "one step");
        s.execute("edit.undo", &json!({})).unwrap();
        assert!(s.model.elements().is_empty());
    }

    /// Persistent names grow with the design's split history: a block's top split by joined ribs
    /// names every split, past the old 256-character cap. Such a design meshes, and a set on that
    /// face resolves by its full name, again after a remesh (#374).
    #[test]
    fn long_persistent_face_names_mesh_and_resolve() {
        let mut commands =
            vec![json!({"command": "solid.box", "params": {"length": 120, "width": 30, "height": 10, "corner": [0, 0, 0], "body_name": "Case"}})];
        // Ribs across the top split it into strips, each named by every split.
        for x in (3..=114).step_by(3) {
            commands.push(json!({"command": "solid.box", "params": {"length": 1.5, "width": 30, "height": 2, "corner": [x, 0, 10], "operation": "join", "targets": ["Case"]}}));
        }
        let bytes = fieldcraft_geometry::script_design(&json!({"commands": commands}).to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        let long = bodies[0]["faces"].as_array().unwrap().iter().filter_map(|f| f["name"].as_str()).max_by_key(|n| n.len()).unwrap().to_string();
        assert!(long.len() > 256, "the fixture needs a face name past the old cap: {long}");
        s.execute("mesh.tet.generate", &json!({"body": "Case"})).unwrap();
        s.execute("model.set.create", &json!({"name": "floor", "geometry": [{"body": "Case", "face": long}]})).unwrap();
        let first = s.model.resolve_set("floor").unwrap();
        assert!(!first.faces.is_empty());
        s.execute("mesh.tet.generate", &json!({"body": "Case", "tolerance": 0.5})).unwrap();
        let again = s.model.resolve_set("floor").unwrap();
        assert!(!again.faces.is_empty(), "the set follows the remesh by the full name");
    }

    /// The quality report's one-line summary counts the inverted elements.
    #[test]
    fn quality_summary_counts_invalid_elements() {
        let mut s = Session::default();
        assert!(matches!(s.execute("mesh.quality", &json!({})), Err(crate::EngineError::Unavailable(_))), "no elements to measure");
        for (label, xyz) in [(1, [0, 0, 0]), (2, [1, 0, 0]), (3, [0, 1, 0]), (4, [0, 0, 1])] {
            s.execute("mesh.node.add", &json!({"label": label, "xyz": xyz})).unwrap();
        }
        s.execute("mesh.element.add", &json!({"label": 1, "kind": "tet4", "nodes": [1, 2, 3, 4]})).unwrap();
        s.execute("mesh.element.add", &json!({"label": 2, "kind": "tet4", "nodes": [1, 3, 2, 4]})).unwrap();
        let q = s.execute("mesh.quality", &json!({})).unwrap();
        assert!(q["summary"].as_str().unwrap().starts_with("2 elements, 1 invalid; scaled Jacobian min -"), "{q}");
    }

    /// The session's caps are the defaults of `max_steiner` and `max_tets`; a parameter overrides them.
    #[test]
    fn tet_generate_honours_the_session_caps() {
        use std::sync::Arc;

        use fieldcraft_geometry::open_design;
        use fieldcraft_geometry::sample::{Plate, plate_design};

        use crate::{EngineError, Limits};

        let design = Arc::new(open_design(&plate_design(&Plate::default()).unwrap()).unwrap());
        let mut s = Session { design: Some(design), limits: Limits { max_tets: 10, ..Limits::default() }, ..Session::default() };
        let plate = json!({"body": "Body1", "tolerance": 0.5});
        let refused = s.execute("mesh.tet.generate", &plate).unwrap_err();
        assert!(matches!(refused, EngineError::Mesh(ref e) if e.kind() == Some(fieldcraft_mesh::Kind::Limit)), "{refused}");
        assert!(s.model.elements().is_empty());
        let r = s.execute("mesh.tet.generate", &json!({"body": "Body1", "tolerance": 0.5, "max_tets": 1_000_000})).unwrap();
        assert!(r["elements"].as_u64().unwrap() > 0, "{r}");
    }

    /// The quality stage: a graded, improved tet4 mesh with its report, and tet10 with mid-edge
    /// nodes on the bore; the raw tetrahedralization on request.
    #[test]
    fn tet_generate_quality_report_and_quadratic_elements() {
        use std::sync::Arc;

        use fieldcraft_geometry::open_design;
        use fieldcraft_geometry::sample::{Plate, plate_design};

        let plate = Plate::default();
        let design = Arc::new(open_design(&plate_design(&plate).unwrap()).unwrap());
        let mut s = Session { design: Some(design.clone()), ..Session::default() };
        let r = s.execute("mesh.tet.generate", &json!({"body": "Body1", "tolerance": 0.2, "size": 6})).unwrap();
        let q = &r["bodies"][0]["quality"];
        assert_eq!(q["mesh"]["inadmissible"], json!(0), "{r}");
        assert_eq!(q["mesh"]["slivers"], json!(0), "{r}");
        assert!(q["mesh"]["min_dihedral"].as_f64().unwrap() > 15.0, "{r}");
        assert!(q["mesh"]["max_dihedral"].as_f64().unwrap() < 165.0, "{r}");
        assert!(q["cdt"]["slivers"].as_u64().unwrap() > 0, "{r}");
        assert_eq!((&q["unsnapped"], &q["snap_gap"]), (&json!(0), &json!(0.0)), "every boundary node is on its face or curve: {r}");
        // The mesh fills what its boundary encloses, which is the plate within the chordal error.
        let (volume, boundary) = (r["volume"].as_f64().unwrap(), r["boundary_volume"].as_f64().unwrap());
        assert!((volume - boundary).abs() <= 1e-9 * boundary, "{r}");
        let exact = plate.width * plate.depth * plate.thickness - std::f64::consts::PI * 0.25 * plate.hole_diameter.powi(2) * plate.thickness;
        // The bore's chordal error at 0.2 mm is at most 2/3 · 0.2 · its area (≈ 42 mm³).
        assert!((volume - exact).abs() < 42.0, "{volume} vs {exact}");

        // Quadratic: mid-edge nodes on the bore's cylinder.
        let mut s = Session { design: Some(design), ..Session::default() };
        let r = s.execute("mesh.tet.generate", &json!({"body": "Body1", "tolerance": 0.2, "size": 6, "order": "quadratic"})).unwrap();
        assert_eq!(r["kind"], json!("tet10"), "{r}");
        assert!(s.model.elements().values().all(|e| e.kind == fieldcraft_model::ElementKind::Tet10));
        let report = s.execute("mesh.quality", &json!({})).unwrap();
        assert_eq!(report["valid"].as_u64().unwrap(), r["elements"].as_u64().unwrap(), "{report}");
        // Nodes on the bore (within the tessellation's reach of its axis) lie on its radius.
        let (cx, cy) = (plate.depth / 2.0, plate.depth / 2.0);
        let radius = plate.hole_diameter / 2.0;
        let mut on_bore = 0;
        for n in s.model.nodes().values() {
            // In millimetres, as the design is.
            let xyz = crate::units::to_geometry_point(n.xyz);
            let d = ((xyz[0] - cx).powi(2) + (xyz[1] - cy).powi(2)).sqrt();
            if (d - radius).abs() < 0.05 {
                on_bore += 1;
                assert!((d - radius).abs() < 1e-9, "a bore node at {xyz:?} is {d} from the axis");
            }
        }
        assert!(on_bore > 20, "{on_bore}");
    }

    /// An imported triangle surface is never volume-meshed (#1049): every volume mesher refuses it
    /// with the file it came from and the way out, and changes nothing. Checking still accepts it.
    #[test]
    fn volume_meshing_refuses_an_imported_surface() {
        use std::sync::Arc;

        use fieldcraft_geometry::SurfaceMesh;
        use fieldcraft_geometry::tagged_mesh::TaggedSurface;

        let p = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let t = vec![[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]];
        let tet = SurfaceMesh { positions: p, triangles: t, tri_face: vec![0, 1, 1, 1], weld_distance: 0.0, ..SurfaceMesh::default() };
        let mut s = Session::default();
        s.surfaces.push(Arc::new(TaggedSurface { name: "Tray".into(), file: "tray.stl".into(), mesh: tet, faces: 2, original: None }));
        // An imported surface named like a body, or by its index as `surface` (a script written
        // before #1049), is refused with its file and the way out.
        for cmd in ["mesh.tet.generate", "mesh.hex.generate", "mesh.hex.sweep", "mesh.hex.mapped", "mesh.hex.octree"] {
            for params in [json!({"body": "Tray"}), json!({"surface": 0}), json!({"surface": 0, "size": 0.5})] {
                let error = s.execute(cmd, &params).unwrap_err().to_string();
                assert!(error.contains("`tray.stl` is triangles without a B-rep: open the CAD file (STEP, IGES, .sc) to mesh it; as triangles it can be a fluid obstacle"), "{cmd} {params}: {error}");
                assert!(!error.contains("has no parameter"), "{cmd} {params}: {error}");
                assert!(s.model.elements().is_empty() && s.journal.is_empty(), "{cmd} changes nothing");
            }
            let error = s.execute(cmd, &json!({"surface": 7})).unwrap_err().to_string();
            assert!(error.contains("triangles without a B-rep"), "{cmd}: {error}");
        }

        let check = s.execute("mesh.surface.check", &json!({"surface": 0})).unwrap();
        assert_eq!(check["valid"], json!(true), "{check}");
    }

    /// The volume meshers need a design body: with only an imported surface they cannot run, and
    /// what greys them out names the surface's file and the way out; with a design open, a surface
    /// named as a body or a cell is refused the same way (#1049).
    #[test]
    fn volume_meshers_need_a_design_and_name_the_triangle_file() {
        use std::sync::Arc;

        use fieldcraft_geometry::tagged_mesh::TaggedSurface;

        const REASON: &str =
            "`tray.stl` is triangles without a B-rep: open the CAD file (STEP, IGES, .sc) to mesh it; as triangles it can be a fluid obstacle";
        let tray = || {
            Arc::new(TaggedSurface {
                name: "Tray".into(),
                file: "tray.stl".into(),
                mesh: fieldcraft_geometry::stitch::test_cube(0.0, false),
                faces: 6,
                original: None,
            })
        };
        let meshers =
            ["mesh.tet.generate", "mesh.hex.generate", "mesh.hex.sweep", "mesh.hex.mapped", "mesh.hex.octree", "mesh.hex.project", "mesh.cells"];
        let mut s = Session::default();
        s.surfaces.push(tray());
        for cmd in meshers {
            let spec = crate::find_command(cmd).unwrap();
            let why = s.availability(spec).unwrap_err().to_string();
            assert!(why.contains(REASON), "{cmd}: {why}");
            let error = s.execute(cmd, &json!({})).unwrap_err().to_string();
            assert!(error.contains(REASON), "{cmd}: {error}");
        }
        // Checking the surface needs no design.
        assert!(s.availability(crate::find_command("mesh.surface.check").unwrap()).is_ok());
        let (_dir, mut s) = super::super::geometry::tests::design(
            json!([{"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "body_name": "Base"}}]),
        );
        s.surfaces.push(tray());
        for (cmd, params) in [
            ("mesh.tet.generate", json!({"body": "Tray"})),
            ("mesh.hex.generate", json!({"body": "Tray"})),
            ("mesh.hex.octree", json!({"body": "Tray"})),
            ("mesh.hex.project", json!({"body": "Tray"})),
            ("mesh.cells", json!({"bodies": ["Tray"]})),
        ] {
            let error = s.execute(cmd, &params).unwrap_err().to_string();
            assert!(error.contains(REASON), "{cmd}: {error}");
        }
        assert!(s.model.elements().is_empty());
        // A key no mesher takes is still refused as one.
        assert!(s.execute("mesh.tet.generate", &json!({"surfaces": 0})).unwrap_err().to_string().contains("has no parameter `surfaces`"));
    }

    /// A seam larger than the CAD weld tolerance is refused with an actionable, unit-correct
    /// diagnostic. Both explicit weld controls close it without changing the source surface;
    /// neither silently accepts a closed surface whose triangles have inconsistent orientation.
    /// The seamed cube is a mesh body of a design (SolidCraft keeps the triangles of a mesh it
    /// imports, merging only identical points), meshed through the command. SolidCraft turns a
    /// mesh's triangles to one winding as it imports it, so the inconsistent cube cannot be a
    /// design body: its boundary goes to the mesher directly, with the parameters converted from
    /// the session's units as the command converts them.
    #[test]
    fn tet_seam_diagnostic_and_explicit_weld_preserve_validation() {
        use fieldcraft_mesh::cdt::CdtOptions;

        use super::super::hex::Input;

        let seam = fieldcraft_geometry::stitch::test_cube(1e-5, false);
        // The CAD default weld distance, rather than a guessed tolerance, is below the seam.
        assert!(fieldcraft_geometry::block([0.0; 3], [1.0; 3]).unwrap().tessellate(0.01).unwrap().weld_distance < 1e-5);
        let dir = std::env::temp_dir().join(format!("fieldcraft-seam-{}-{:?}", std::process::id(), std::thread::current().id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut obj = String::from("o Cube\n");
        for p in &seam.positions {
            obj.push_str(&format!("v {:?} {:?} {:?}\n", p[0], p[1], p[2]));
        }
        for t in &seam.triangles {
            obj.push_str(&format!("f {} {} {}\n", t[0] + 1, t[1] + 1, t[2] + 1));
        }
        let obj_path = dir.join("cube.obj");
        std::fs::write(&obj_path, obj).unwrap();
        let bytes = fieldcraft_geometry::script_design(
            &json!({"commands": [{"command": "file.insert_mesh", "params": {"path": obj_path.to_str().unwrap()}}]}).to_string(),
        )
        .unwrap();
        let (_design_dir, design) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": design})).unwrap();
        let source = s.design.as_ref().unwrap().body("Cube").unwrap().tessellate(0.01).unwrap();
        s.execute("model.units", &json!({"system": "in-lbf-s-psi"})).unwrap();
        let params = json!({"body": "Cube", "quality": false});
        let journal = s.journal.len();
        let error = s.execute("mesh.tet.generate", &params).unwrap_err().to_string();
        for text in [
            "open edge",
            ") in (only triangle",
            "mesh.surface.check",
            "confirmed small seam",
            "weld_distance",
            "fraction of the diagonal",
            "orientation",
        ] {
            assert!(error.contains(text), "{text}: {error}");
        }
        assert_eq!(s.journal.len(), journal);
        assert!(s.model.nodes().is_empty() && s.model.elements().is_empty());
        let check = s.execute("mesh.surface.check", &json!({"body": "Cube", "tolerance": 0.01})).unwrap();
        assert_eq!(check["valid"], false);
        assert!(check["defects"]["listed"].as_array().unwrap().iter().all(|d| d["kind"] == "open_edge"));
        for option in [json!({"weld_distance": "0.00002 mm"}), json!({"weld": 2e-5})] {
            let mut params = params.clone();
            params.as_object_mut().unwrap().extend(option.as_object().unwrap().clone());
            let reply = s.execute("mesh.tet.generate", &params).unwrap();
            assert!(reply["elements"].as_u64().unwrap() > 0, "{reply}");
            // A unit-mm cube, expressed in cubic inches; welding may move its top by the seam.
            assert!((reply["volume"].as_f64().unwrap() * 25.4_f64.powi(3) - 1.0).abs() < 2e-5, "{reply}");
        }
        assert_eq!(s.design.as_ref().unwrap().body("Cube").unwrap().tessellate(0.01).unwrap(), source, "the design is unchanged");

        // A closed cube with one triangle the other way round, meshed directly.
        let mut flipped = fieldcraft_geometry::stitch::test_cube(0.0, false);
        flipped.triangles[2].swap(1, 2);
        let original = flipped.clone();
        let nodes = s.model.nodes().clone();
        let elements = s.model.elements().clone();
        let journal = s.journal.len();
        for option in [json!({"weld_distance": "0.00002 mm"}), json!({"weld": 2e-5})] {
            let mut typed = json!({"quality": false});
            typed.as_object_mut().unwrap().extend(option.as_object().unwrap().clone());
            let params = crate::units::convert_params(super::super::forms::TET, &typed, s.input_units(), crate::units::geometry()).unwrap();
            let (options, quality) = super::quality_options(&params, s.limits.max_tets as u64).unwrap();
            let input = Input {
                name: "Flipped".into(),
                mesh: flipped.clone(),
                surfaces: Vec::new(),
                face_names: (0..6).map(|f| f.to_string()).collect(),
                diagonal: 3f64.sqrt(),
                seeds: Vec::new(),
                pieces: Vec::new(),
                sheet: 0,
                hints: Default::default(),
            };
            let error = super::mesh_body(None, &params, input, &CdtOptions::default(), &options, quality, false)
                .err()
                .unwrap()
                .shown(crate::units::geometry(), s.units())
                .to_string();
            assert!(error.contains("oriented inconsistently"), "{error}");
            assert!(!error.contains("confirmed small seam"), "{error}");
            assert_eq!(s.model.nodes(), &nodes);
            assert_eq!(s.model.elements(), &elements);
            assert_eq!(s.journal.len(), journal);
        }
        assert_eq!(flipped, original);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn planar_meshes_a_polygon_that_solves_as_a_2d_model() {
        let mut s = Session::default();
        let hole: Vec<[f64; 2]> = (0..12).map(|k| std::f64::consts::TAU * k as f64 / 12.0).map(|t| [5.0 + t.cos(), 2.0 + t.sin()]).collect();
        let r = s
            .execute(
                "mesh.planar",
                &json!({"polygon": [[0, 0], [10, 0], [10, 4], [0, 4]], "holes": [hole], "size": 0.5, "kind": "quad8", "name": "Strip"}),
            )
            .unwrap();
        assert_eq!(r["kind"], "quad8");
        let elements = r["elements"].as_u64().unwrap() as usize;
        assert!(elements > 20, "{r}");
        assert!(s.model.elements().values().all(|e| e.kind == fieldcraft_model::ElementKind::Quad8));
        assert!(s.model.nodes().values().all(|n| n.xyz[2] == 0.0));
        // Sets on the tagged edges carry the boundary condition and the load.
        for (cmd, params) in [
            ("model.set.create", json!({"name": "all", "geometry": [{"body": "Strip", "face": "area"}]})),
            ("model.set.create", json!({"name": "left", "geometry": [{"body": "Strip", "edge": "e4"}]})),
            ("model.set.create", json!({"name": "right", "geometry": [{"body": "Strip", "edge": "e2"}]})),
            ("model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000.0, "poisson": 0.3}})),
            ("model.section.create", json!({"name": "plate", "set": "all", "material": "Steel", "kind": {"type": "plane_stress", "thickness": 2.0}})),
            ("model.boundary_condition.create", json!({"name": "hold", "type": "fixed", "target": {"set": "left"}})),
            ("model.load.create", json!({"name": "pull", "type": "traction", "set": "right", "vector": [10.0, 0.0, 0.0]})),
            ("model.step.create", json!({"name": "Pull", "procedure": {"type": "static"}, "boundary_conditions": ["hold"], "loads": ["pull"]})),
        ] {
            s.execute(cmd, &params).unwrap_or_else(|e| panic!("{cmd}: {e}"));
        }
        let r = s.execute("solve.static", &json!({})).unwrap();
        let total: f64 = r["reaction_total"][0].as_f64().unwrap();
        // The traction over the right edge: 10 × 4 × 2.
        assert!((total + 80.0).abs() < 1e-9, "{r}");
        // A second mesh appends; failures change nothing.
        let journal = s.journal.len();
        let model = s.model.clone();
        for bad in [
            json!({"polygon": [[0, 0], [1, 0], [0, 1]], "size": 0}),
            json!({"polygon": [[0, 0], [1, 0], [0, 1]], "size": 1e-9}),
            json!({"polygon": [[0, 0], [1, 0], [0, 1]], "size": 0.1, "kind": "hex8"}),
            json!({"polygon": [[0, 0], [1, 0]], "size": 0.1}),
            json!({"polygon": [[0, 0], [1, 0], [1, 1], [0, 1]], "holes": [[[2, 2], [3, 2], [3, 3]]], "size": 0.1}),
            json!({"polygon": [[0, 0], [1, 1], [1, 0], [0, 1]], "size": 0.1}),
            json!({"polygon": [[0, 0], [1, 0], [0, 1]], "size": 0.1, "max_elements": 0}),
            json!({"polygon": [[0, 0], [1, 0], [0, 1]], "size": 0.1, "name": ""}),
            json!({"polygon": [[0, 0], [1, 0], [0, 1]], "size": 0.1, "body": "Body1", "face": "x"}),
            json!({"body": "Body1", "face": "x", "tolerance": 0.1, "size": 1}),
            json!({"size": 1}),
        ] {
            assert!(s.execute("mesh.planar", &bad).is_err(), "{bad}");
        }
        assert_eq!((s.journal.len(), &s.model), (journal, &model), "failures change nothing");
    }

    #[test]
    fn planar_meshes_a_flat_face_of_a_design_with_edges_named_by_their_neighbours() {
        use std::sync::Arc;

        use fieldcraft_geometry::open_design;
        use fieldcraft_geometry::sample::{Plate, plate_design};

        let design = open_design(&plate_design(&Plate::default()).unwrap()).unwrap();
        let names: Vec<String> = design.bodies[0].faces().iter().map(|f| f.name.clone()).collect();
        let mut s = Session { design: Some(Arc::new(design)), ..Session::default() };
        let mut meshed = 0;
        for face in &names {
            let Ok(r) = s.execute("mesh.planar", &json!({"body": "Body1", "face": face, "tolerance": 0.2, "size": 4.0, "kind": "tri6"})) else {
                continue;
            };
            meshed += 1;
            let edges: Vec<&str> = r["edges"].as_array().unwrap().iter().map(|e| e.as_str().unwrap()).collect();
            // The plate's top and bottom faces border its four sides and the hole.
            assert!(edges.len() >= 5 && edges.iter().all(|e| names.iter().any(|n| n == e)), "{face}: {edges:?}");
        }
        assert_eq!(meshed, 2, "the top and bottom faces are flat and parallel to XY; the sides and hole are not");
    }

    #[test]
    fn planar_polygon_body_set_resolves_checks_and_solves() {
        for (kind, name, expected_body) in [("quad4", Some("Strip"), "Strip"), ("tri3", None, "Plane")] {
            let mut s = Session::default();
            let mut planar = json!({"polygon": [[0, 0], [10, 0], [10, 4], [0, 4]], "size": 1.0, "kind": kind});
            if let Some(n) = name {
                planar["name"] = json!(n);
            }
            let r = s.execute("mesh.planar", &planar).unwrap();
            let count = r["elements"].as_u64().unwrap();

            s.execute("model.set.create", &json!({"name": "whole_body", "geometry": [{"body": expected_body}]})).unwrap();
            s.execute("model.set.create", &json!({"name": "whole_face", "geometry": [{"body": expected_body, "face": "area"}]})).unwrap();
            let by_body = s.execute("model.set.resolve", &json!({"name": "whole_body"})).unwrap();
            let by_face = s.execute("model.set.resolve", &json!({"name": "whole_face"})).unwrap();
            let used_nodes: std::collections::BTreeSet<u32> = s.model.elements().values().flat_map(|e| e.nodes.iter().copied()).collect();
            assert_eq!(by_body["elements"]["count"], count);
            assert_eq!(by_body["nodes"]["count"], used_nodes.len());
            assert_eq!(by_body, by_face);

            for (cmd, params) in [
                ("model.set.create", json!({"name": "left", "geometry": [{"body": expected_body, "edge": "e4"}]})),
                ("model.set.create", json!({"name": "right", "geometry": [{"body": expected_body, "edge": "e2"}]})),
                ("model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000.0, "poisson": 0.3}})),
                (
                    "model.section.create",
                    json!({"name": "plate", "set": "whole_body", "material": "Steel", "kind": {"type": "plane_stress", "thickness": 2.0}}),
                ),
                ("model.boundary_condition.create", json!({"name": "hold", "type": "fixed", "target": {"set": "left"}})),
                ("model.load.create", json!({"name": "pull", "type": "traction", "set": "right", "vector": [10.0, 0.0, 0.0]})),
                ("model.step.create", json!({"name": "Pull", "procedure": {"type": "static"}, "boundary_conditions": ["hold"], "loads": ["pull"]})),
            ] {
                s.execute(cmd, &params).unwrap_or_else(|e| panic!("{cmd}: {e}"));
            }
            let check = s.execute("model.check", &json!({})).unwrap();
            assert_eq!(check["ready"], true, "{check}");
            assert_eq!(check["errors"], 0, "{check}");
            let solved = s.execute("solve.static", &json!({})).unwrap();
            let total = solved["reaction_total"][0].as_f64().unwrap();
            assert!((total + 80.0).abs() < 1e-6, "{kind}: {solved}");

            // A body that is genuinely absent from the mesh is still refused by resolve and check.
            s.execute("model.set.create", &json!({"name": "missing", "geometry": [{"body": "Ghost"}]})).unwrap();
            let err = s.execute("model.set.resolve", &json!({"name": "missing"})).unwrap_err().to_string();
            assert!(err.contains("body Ghost is not on the mesh"), "{err}");
            let check = s.execute("model.check", &json!({})).unwrap();
            assert_eq!(check["ready"], false);
            let msgs: Vec<String> = check["diagnostics"].as_array().unwrap().iter().map(|d| d["message"].as_str().unwrap().to_string()).collect();
            assert!(msgs.iter().any(|m| m.contains("body Ghost is not on the mesh")), "{msgs:#?}");
            assert!(msgs.iter().any(|m| m.contains("the mesh has no body Ghost")), "{msgs:#?}");

            s.execute("mesh.tag.clear", &json!({})).unwrap();
            let cleared = s.execute("model.set.resolve", &json!({"name": "whole_body"})).unwrap_err().to_string();
            assert!(cleared.contains(&format!("body {expected_body} is not on the mesh (the mesh carries no geometry tags)")), "{cleared}");
        }
    }

    #[test]
    fn planar_design_body_face_body_set_resolves_checks_and_solves() {
        use std::sync::Arc;

        use fieldcraft_geometry::sample::{Plate, plate_design};
        use fieldcraft_geometry::{FaceSurface, open_design};

        let design = open_design(&plate_design(&Plate::default()).unwrap()).unwrap();
        let body = &design.bodies[0];
        let face = body
            .faces()
            .iter()
            .zip(body.face_surfaces().unwrap())
            .find(|(_, surface)| matches!(surface, Some(FaceSurface::Plane { normal, point }) if normal[2] > 0.5 && point[2] > 9.0))
            .expect("plate design has a top XY-parallel face")
            .0
            .name
            .clone();
        let mut s = Session { design: Some(Arc::new(design)), ..Session::default() };

        let r = s.execute("mesh.planar", &json!({"body": "Body1", "face": face, "tolerance": 0.2, "size": 4.0, "kind": "quad8"})).unwrap();

        s.execute("model.set.create", &json!({"name": "body_set", "geometry": [{"body": "Body1"}]})).unwrap();
        s.execute("model.set.create", &json!({"name": "face_set", "geometry": [{"body": "Body1", "face": face}]})).unwrap();
        let by_body = s.execute("model.set.resolve", &json!({"name": "body_set"})).unwrap();
        let by_face = s.execute("model.set.resolve", &json!({"name": "face_set"})).unwrap();
        assert_eq!(by_body["elements"]["count"], r["elements"]);
        assert_eq!(by_body["nodes"]["count"], r["nodes"]);
        assert_eq!(by_body, by_face);

        let max_x = s.model.nodes().values().map(|n| n.xyz[0]).fold(0.0_f64, f64::max);
        let edges: Vec<String> = r["edges"].as_array().unwrap().iter().map(|e| e.as_str().unwrap().to_string()).collect();
        let mut left_edge = None;
        let mut right_edge = None;
        for (idx, edge) in edges.iter().enumerate() {
            let tmp = format!("edge_{idx}");
            s.execute("model.set.create", &json!({"name": tmp, "geometry": [{"body": "Body1", "edge": edge}]})).unwrap();
            let resolved = s.model.resolve_set(&tmp).unwrap();
            if resolved.nodes.iter().all(|n| s.model.node(*n).unwrap().xyz[0].abs() < 1e-6) {
                left_edge = Some(tmp);
            } else if resolved.nodes.iter().all(|n| (s.model.node(*n).unwrap().xyz[0] - max_x).abs() < 1e-6) {
                right_edge = Some(tmp);
            }
        }
        let left_edge = left_edge.expect("x = 0 boundary edge");
        let right_edge = right_edge.expect("x = width boundary edge");

        for (cmd, params) in [
            ("model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000.0, "poisson": 0.3}})),
            (
                "model.section.create",
                json!({"name": "plate", "set": "body_set", "material": "Steel", "kind": {"type": "plane_stress", "thickness": 10.0}}),
            ),
            ("model.boundary_condition.create", json!({"name": "hold", "type": "fixed", "target": {"set": left_edge}})),
            ("model.load.create", json!({"name": "pull", "type": "traction", "set": right_edge, "vector": [10.0, 0.0, 0.0]})),
            ("model.step.create", json!({"name": "Pull", "procedure": {"type": "static"}, "boundary_conditions": ["hold"], "loads": ["pull"]})),
        ] {
            s.execute(cmd, &params).unwrap_or_else(|e| panic!("{cmd}: {e}"));
        }

        let check = s.execute("model.check", &json!({})).unwrap();
        assert_eq!(check["ready"], true, "{check}");
        assert_eq!(check["errors"], 0, "{check}");

        let solved = s.execute("solve.static", &json!({})).unwrap();
        let total = solved["reaction_total"][0].as_f64().unwrap();
        // 10 MPa over depth 30 mm and thickness 10 mm = 3000 N.
        assert!((total + 3000.0).abs() < 1e-4, "{solved}");

        // Missing body refusal on a design-backed planar mesh.
        s.execute("model.set.create", &json!({"name": "other", "geometry": [{"body": "OtherBody"}]})).unwrap();
        let err = s.execute("model.set.resolve", &json!({"name": "other"})).unwrap_err().to_string();
        assert!(err.contains("body OtherBody is not on the mesh"), "{err}");
    }
}

/// #674: the nodes refinement adds on a small fillet and the bore below it lie on the exact
/// torus and cylinder, not on the tessellation's facets (0.0155 and 0.0217 mm off at the 95th
/// percentile before). Takes about half a minute in release.
#[cfg(test)]
mod boundary_on_the_geometry {
    use serde_json::json;

    use crate::Session;

    #[test]
    #[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
    fn refinement_below_the_facets_keeps_a_fillets_nodes_on_its_torus() {
        let script = json!([
            {"command": "solid.box", "params": {"corner": [0, 0, 0], "length": 30, "width": 30, "height": 10, "body_name": "Block"}},
            {"command": "solid.cylinder", "params": {"diameter": 10, "height": 10, "base": [15, 15, 0], "axis": "Z", "operation": "cut", "targets": ["Block"]}},
            {"command": "solid.fillet", "params": {"edges": [[20, 15, 10]], "radius": 0.3}}
        ]);
        let bytes = fieldcraft_geometry::script_design(&script.to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        s.execute("mesh.size.set", &json!({"name": "Round", "size": 0.06, "sphere": {"center": [20.3, 15, 9.7], "radius": 1}})).unwrap();
        let r = s.execute("mesh.tet.generate", &json!({"tolerance": 0.05, "size": 2, "order": "quadratic"})).unwrap();
        let q = &r["bodies"][0]["quality"];
        // In millimetres (the session's default display).
        let (unsnapped, snap_gap) = (q["unsnapped"].as_u64().unwrap(), q["snap_gap"].as_f64().unwrap());
        assert!(unsnapped < 50 && snap_gap < 0.02, "{q}");

        // Every node of a boundary element face, mid-side nodes included, within 1 mm of the
        // size control's centre: its distance from the torus (centre circle radius 5.3 at
        // z = 9.7, tube 0.3) or the bore (radius 5).
        let mut skin = std::collections::BTreeSet::new();
        for f in s.model.skin_faces() {
            skin.extend(s.model.face_nodes(f).unwrap());
        }
        let (mut torus, mut bore) = (Vec::new(), Vec::new());
        for n in skin {
            let p = crate::units::to_geometry_point(s.model.node(n).unwrap().xyz);
            let rho = (p[0] - 15.0).hypot(p[1] - 15.0);
            if (p[0] - 20.3).hypot(p[1] - 15.0).hypot(p[2] - 9.7) > 1.0 {
                continue;
            }
            if p[2] > 9.7 - 1e-9 && (5.0 - 1e-9..5.3 + 1e-9).contains(&rho) {
                torus.push(((rho - 5.3).hypot(p[2] - 9.7) - 0.3).abs());
            } else if (rho - 5.0).abs() < 0.1 && p[2] < 9.7 + 1e-9 {
                bore.push((rho - 5.0).abs());
            }
        }
        // The 95th percentile separates before from after on both. The furthest node, one the
        // snap could not move all the way without spoiling an element, is 0.0098 mm off the
        // torus and 0.0179 mm off the bore (0.0178 and 0.0275 mm before), so each bound fails
        // on the old mesh too.
        for (name, mut d, most) in [("torus", torus, 0.012), ("bore", bore, 0.02)] {
            d.sort_by(f64::total_cmp);
            assert!(d.len() > 200, "{name}: {} nodes", d.len());
            let (p95, max) = (d[d.len() * 95 / 100], d[d.len() - 1]);
            assert!(p95 < 1e-9, "{name}: 95th percentile {p95} mm off");
            assert!(max < most, "{name}: a node {max} mm off");
        }
    }
}
