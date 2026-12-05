//! Structured hexahedral meshing of the open design's bodies or of imported surfaces.

use crate::schema::ProblemKind;

use fieldcraft_geometry::{FaceSurface, Shape, SurfaceMesh};
use fieldcraft_mesh::hex::{BoundaryFace, Cell, HexMesh, HexMethod, HexOptions, MAX_CELLS, Surface, hex_mesh, hex_mesh_cells};
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
use fieldcraft_model::{GeometryRef, Model};
use serde_json::{Value, json};

use super::sizes::Sizing;
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const HEX_GENERATE: CommandSpec = CommandSpec {
    id: "mesh.hex.generate",
    label: "Hex Mesh",
    params: r#"{"body": "Body1" (default: every body of the open design; an imported surface, named as a body or by its index as "surface", is refused: triangles without a B-rep are never volume-meshed), "size": 2.0 (element size, a length; default 1/25 of the bounding-box diagonal), "order": 1 (hex8) or 2 (hex20, mid-edge nodes on the geometry), "method": "auto" (default) | "swept" (any sweep) | "extrude" | "sweep" | "revolve" | "mapped", "sphere_cube_ratio": 0.5 (inner cube corner distance from centre divided by sphere radius, strictly between 0 and 1, for mapped spheres), "tolerance": 0.05 (chordal tolerance of the tessellation, a length; default 1e-3 of the diagonal)} — replaces the meshes of the bodies it meshes (as mesh.tet.generate; other bodies keep theirs) with structured hexahedra: multi-level sweeps along a direction or around an axis (their cross-section cut into mappable blocks automatically: O-grids round holes, triangle primitives, four-sided blocks; nothing is added to the model), one-to-one sweeps through linking faces, or mapped blocks (including a seven-block mesh on a body bounded by one spherical face). Boundary element faces are tagged with their B-rep faces (named as in geometry.bodies; by index when a face has no name; `weld`, `weld_distance` and `feature_angle` as in mesh.tet.generate), so sets by geometry resolve. Edge seeds (mesh.seed.edge) set the counts and spacing of their edges: exact seeds are held, and seeds that cannot all hold (opposite sides of a mapped face, the layers between two levels) are an error naming them. Size controls (mesh.size.set) set the division counts and spacing of the other edges through the graded size field (a structured mesh carries a count across its block, so a control refines the whole layer or row it lies in). Reports per body the method, counts and quality; a body no structured method fits is an error that says why"#,
    form: Some(super::forms::HEX_GENERATE),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: hex_generate,
};

/// Bodies at most a command meshes.
pub(super) const MAX_BODIES: usize = 1000;
/// Smallest element size and chordal tolerance, relative to the bounding-box diagonal.
const MIN_RELATIVE_SIZE: f64 = 1e-4;
pub(super) const MIN_RELATIVE_TOLERANCE: f64 = 1e-5;
/// Default element size and chordal tolerance, relative to the bounding-box diagonal.
const DEFAULT_RELATIVE_SIZE: f64 = 1.0 / 25.0;
pub(super) const DEFAULT_RELATIVE_TOLERANCE: f64 = 1e-3; // unit-factors: relative to the bounding-box diagonal

/// One body to mesh (also the input of `mesh.hex.octree`).
pub(super) struct Input {
    pub(super) name: String,
    pub(super) mesh: SurfaceMesh,
    pub(super) surfaces: Vec<Option<Surface>>,
    pub(super) face_names: Vec<String>,
    pub(super) diagonal: f64,
    /// The design's edge seeds ([`super::seeds::edge_seeds`]); the mesher applies those on its
    /// edges.
    pub(super) seeds: Vec<fieldcraft_mesh::seeds::EdgeSeed>,
    /// Per triangle of `mesh`, the B-rep face it lies on: its piece of a merged face (empty for
    /// a surface that is not a body's).
    pub(super) pieces: Vec<u32>,
    /// For a surface body (B-rep edges that bound one face only, and no volume: a sheet, open by
    /// design), its edges of one face; 0 for a solid. A closed face's seam also bounds one face,
    /// so the volume tells a solid with seams from a sheet.
    pub(super) sheet: usize,
}

/// The boundary surface a structured hex mesher takes for body `b`: its tessellation welded as
/// `options` say, with the kernel's seams marked ([`BoundarySurface::with_seams`]): the edges
/// with one face, along which a closed face (a whole cylinder or torus) meets itself, bound it
/// on both sides as the meshers need.
pub(super) fn hex_surface(options: &SurfaceOptions, b: &Input) -> fieldcraft_mesh::Result<BoundarySurface> {
    let surface = BoundarySurface::new(&b.mesh.positions, &b.mesh.triangles, &b.mesh.tri_face, options).map_err(|e| surface_body(b, e, false))?;
    surface.with_seams(&b.mesh.seams(), options.weld_distance.max(options.weld_tolerance * b.diagonal))
}

fn analytic(s: FaceSurface) -> Surface {
    match s {
        FaceSurface::Plane { normal, point } => Surface::Plane { point, normal },
        FaceSurface::Cylinder { origin, axis, radius } => Surface::Cylinder { origin, axis, radius },
        FaceSurface::Cone { apex, axis, half_angle } => Surface::Cone { apex, axis, half_angle },
        FaceSurface::Sphere { center, radius } => Surface::Sphere { center, radius },
        FaceSurface::Torus { center, axis, major, minor } => Surface::Torus { center, axis, major, minor },
    }
}

pub(super) fn number(p: &Value, key: &str) -> Result<Option<f64>> {
    match p.get(key) {
        None => Ok(None),
        Some(v) => v.as_f64().filter(|x| x.is_finite() && *x > 0.0).map(Some).ok_or_else(|| EngineError::param(key, ProblemKind::NotPositive)),
    }
}

fn diagonal(lo: [f64; 3], hi: [f64; 3]) -> f64 {
    (0..3).map(|i| (hi[i] - lo[i]).powi(2)).sum::<f64>().sqrt()
}

/// One body's hex-meshing input from its shape: the boundary tessellated within `tolerance`
/// (defaulting to [`DEFAULT_RELATIVE_TOLERANCE`] of the bounding-box diagonal, refused below
/// [`MIN_RELATIVE_TOLERANCE`]), each face's classification surface, and the B-rep pieces of
/// its merged faces.
pub(super) fn shape_input(shape: &Shape, tolerance: Option<f64>) -> Result<Input> {
    let diag = shape.size()?;
    let tol = tolerance.unwrap_or(DEFAULT_RELATIVE_TOLERANCE * diag);
    if tol < MIN_RELATIVE_TOLERANCE * diag {
        return Err(crate::units::below_diagonal("tolerance", MIN_RELATIVE_TOLERANCE, diag, &format!("body `{}`'s", shape.name)));
    }
    // Classification surfaces ([`Shape::face_surfaces`]): the hex mesher's B-rep goes by them
    // for its frames, roles and planar faces, so an absorbed face keeps the surface of the face
    // it was absorbed into (#546). Projection needs no override of its own: the mesher snaps a
    // face's nodes onto a claimed surface only where the face's own vertices lie on it.
    let surfaces = shape.face_surfaces()?.into_iter().map(|f| f.map(analytic)).collect();
    let face_names = shape.faces().iter().map(|f| f.name.clone()).collect();
    let (mesh, pieces) = shape.tessellate_pieces(tol)?;
    let one_face = mesh.edge_faces.iter().filter(|f| f.len() == 1).count();
    let sheet = if one_face == 0 || encloses_volume(shape, tol) { 0 } else { one_face };
    Ok(Input { name: shape.name.clone(), mesh, surfaces, face_names, diagonal: diag, seeds: Vec::new(), pieces, sheet })
}

/// Whether `shape` encloses a volume: its mean thickness (twice its volume over its area, a
/// closed plate's thickness) exceeds `tolerance`, the chordal tolerance, which cannot tell a
/// thinner body from a sheet. A closed face's seam also bounds one face, so this tells a solid
/// with seams from a sheet.
fn encloses_volume(shape: &Shape, tolerance: f64) -> bool {
    shape.measure().is_ok_and(|m| 2.0 * m.volume.abs() > tolerance * m.area)
}

/// Whether `shape` is a surface body ([`Input::sheet`]): no volume (asked first, so a solid is
/// never tessellated here), and B-rep edges that bound one face at the default tolerance.
pub(super) fn is_surface_body(shape: &Shape) -> bool {
    let Ok(diag) = shape.size() else { return false };
    !encloses_volume(shape, DEFAULT_RELATIVE_TOLERANCE * diag)
        && shape.tessellate(DEFAULT_RELATIVE_TOLERANCE * diag).is_ok_and(|m| m.edge_faces.iter().any(|f| f.len() == 1))
}

/// `error` from preparing body `b`'s boundary surface, said as what it is when the body is a
/// surface body ([`Input::sheet`]: open by design, a midsurface model) and the surface is open:
/// no volume mesher can fill it, and welding cannot close it. `named` puts the body's name in the
/// message (for a caller that does not add it).
pub(super) fn surface_body(b: &Input, error: fieldcraft_mesh::Error, named: bool) -> fieldcraft_mesh::Error {
    use fieldcraft_mesh::surface::Defect;
    let free = b.sheet;
    let open = matches!(&error, fieldcraft_mesh::Error::Surface(d) if d.listed.iter().any(|x| matches!(x, Defect::OpenEdge { .. })));
    if free == 0 || !open {
        return error;
    }
    let who = if named { format!("body `{}`", b.name) } else { "the body".to_string() };
    fieldcraft_mesh::Error::Unsupported(format!(
        "{who} is a surface body ({free} of its edges bound one face only: it is open and encloses no volume), and tet and hex meshes fill a closed solid. Mesh its faces with shell elements (mesh.shell), or thicken it in SolidCraft for a solid mesh"
    ))
}

/// The refusal of an imported surface: triangles without a B-rep, never volume-meshed (#1049).
/// It names the surface's file (its name when it came from no file) and the way out.
fn no_brep(t: &fieldcraft_geometry::tagged_mesh::TaggedSurface) -> EngineError {
    EngineError::Params(fieldcraft_geometry::formats::no_brep(if t.file.is_empty() { &t.name } else { &t.file }))
}

/// The error for a body name the design lacks: an imported surface of that name is refused
/// ([`no_brep`]).
pub(super) fn no_body(s: &Session, name: &str) -> EngineError {
    match s.surfaces.iter().find(|t| t.name == name) {
        Some(t) => no_brep(t),
        None => EngineError::Params(format!("no body `{name}` (open a design first)")),
    }
}

/// The refusal of the volume meshers' retired `surface` (an imported surface by index, as scripts
/// written before #1049 give it): [`no_brep`] for the surface it names.
pub(super) fn refuse_surface(s: &Session, p: &Value) -> EngineError {
    let named = p.get("surface").and_then(Value::as_u64).and_then(|i| usize::try_from(i).ok()).and_then(|i| s.surfaces.get(i));
    match named {
        Some(t) => no_brep(t),
        None => EngineError::Params(format!(
            "`surface` names an imported surface (there are {}), and those are triangles without a B-rep: volume meshing takes a design `body`",
            s.surfaces.len()
        )),
    }
}

pub(super) fn inputs(s: &Session, p: &Value) -> Result<Vec<Input>> {
    if p.get("surface").is_some() {
        return Err(refuse_surface(s, p));
    }
    let tolerance = number(p, "tolerance")?;
    match p.get("body") {
        Some(b) => {
            let name = b.as_str().ok_or_else(|| EngineError::param("body", ProblemKind::NotAName))?;
            let shape = s.design.as_deref().and_then(|d| d.body(name)).ok_or_else(|| no_body(s, name))?;
            Ok(vec![Input { seeds: super::seeds::edge_seeds(s)?, ..shape_input(shape, tolerance)? }])
        }
        None => {
            let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a design first".into()))?;
            if design.bodies.is_empty() || design.bodies.len() > MAX_BODIES {
                return Err(EngineError::Params(format!("the design has {} bodies; meshing takes 1 to {MAX_BODIES}", design.bodies.len())));
            }
            let seeds = super::seeds::edge_seeds(s)?;
            design.bodies.iter().map(|b| Ok(Input { seeds: seeds.clone(), ..shape_input(b, tolerance)? })).collect()
        }
    }
}

pub const HEX_SWEEP: CommandSpec = CommandSpec {
    id: "mesh.hex.sweep",
    label: "Sweep Hex Mesh",
    params: r#"the parameters of mesh.hex.generate, with "method": "swept" (default: extrude, sweep or revolve, whichever fits first) | "extrude" | "sweep" | "revolve" — mesh.hex.generate limited to the sweeping methods"#,
    form: Some(super::forms::HEX_SWEEP),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: hex_sweep,
};

pub const HEX_MAPPED: CommandSpec = CommandSpec {
    id: "mesh.hex.mapped",
    label: "Mapped Hex Mesh",
    params: r#"the parameters of mesh.hex.generate without "method" — mesh.hex.generate with the mapped method: a six-sided block (six faces of four edges, three edges at each of eight corners) or a seven-block mesh of a sphere"#,
    form: Some(super::forms::HEX_MAPPED),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: hex_mapped,
};

pub const HEX_BLOCKS: CommandSpec = CommandSpec {
    id: "mesh.hex.blocks",
    label: "Block Hex Mesh",
    params: r#"{"bodies": ["Cell1", "Cell2"] (default: every body of the open design), "size": 2.0 (element size, a length; default 1/25 of the bounding-box diagonal of all of them), "order": 1 (hex8) or 2 (hex20, mid-edge nodes on the geometry), "tolerance": 0.05 (chordal tolerance of the tessellation, a length; default 1e-3 of that diagonal)} — replaces the cells' meshes (as mesh.tet.generate; other bodies keep theirs) with one conforming all-hex mesh of a part partitioned into cells (bodies that meet face to face, such as the pieces of solid.split_body in SolidCraft): every cell a mapped block (six four-sided faces; faces that meet smoothly, such as the two halves of a hole, count as one), division counts assigned over all cells together, each shared face meshed once and its nodes merged, radial lines graded off holes and fillets, size controls (mesh.size.set; one on a whole cell refines its surface) setting the counts and spacing through the graded size field, edge seeds (mesh.seed.edge) over it: an exact seed sets the count of the whole line of edges the blocks tie to its edge, a biased one their spacing. Elements are tagged with their cell's body and boundary faces with its B-rep faces (`weld`, `weld_distance` and `feature_angle` as in mesh.tet.generate). Reports the cells, the shared faces, counts and quality; a cell that is not a block, or cells that touch without sharing whole faces, is an error that says which"#,
    form: Some(super::forms::HEX_BLOCKS),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: hex_blocks,
};

pub(super) fn hex_blocks(s: &mut Session, p: &Value) -> Result<Value> {
    let size = number(p, "size")?;
    let quadratic = order(p)?;
    let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a design first".into()))?;
    let shapes: Vec<&Shape> = match p.get("bodies") {
        None => design.bodies.iter().collect(),
        Some(v) => {
            let names = v.as_array().ok_or_else(|| EngineError::param("bodies", ProblemKind::NotNames))?;
            // Bounded before the duplicate check, which is quadratic in the list.
            if names.len() > MAX_CELLS {
                return Err(EngineError::Params(format!("`bodies` lists {} bodies; at most {MAX_CELLS} are meshed together", names.len())));
            }
            let mut out: Vec<&Shape> = Vec::with_capacity(names.len());
            for n in names {
                let name = n.as_str().ok_or_else(|| EngineError::param("bodies", ProblemKind::NotNames))?;
                let shape = design.body(name).ok_or_else(|| EngineError::Params(format!("no body `{name}`")))?;
                if out.iter().any(|b| b.name == shape.name) {
                    return Err(EngineError::Params(format!("body `{name}` is listed twice")));
                }
                out.push(shape);
            }
            out
        }
    };
    if shapes.is_empty() || shapes.len() > MAX_CELLS {
        return Err(EngineError::Params(format!("{} bodies; mesh.hex.blocks meshes 1 to {MAX_CELLS}", shapes.len())));
    }
    // One size and one tessellation tolerance for all cells, from their joint extent, so shared
    // curves are divided alike.
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for b in &shapes {
        let m = b.measure()?;
        for k in 0..3 {
            lo[k] = lo[k].min(m.bbox_min[k]);
            hi[k] = hi[k].max(m.bbox_max[k]);
        }
    }
    let diag = diagonal(lo, hi);
    if !(diag > 0.0 && diag.is_finite()) {
        return Err(EngineError::Params("the bodies have no extent".into()));
    }
    let tolerance = number(p, "tolerance")?.unwrap_or(DEFAULT_RELATIVE_TOLERANCE * diag);
    if tolerance < MIN_RELATIVE_TOLERANCE * diag {
        return Err(crate::units::below_diagonal("tolerance", MIN_RELATIVE_TOLERANCE, diag, "the bodies'"));
    }
    let h = size.unwrap_or(DEFAULT_RELATIVE_SIZE * diag);
    if h < MIN_RELATIVE_SIZE * diag {
        return Err(crate::units::below_diagonal("size", MIN_RELATIVE_SIZE, diag, "the bodies'"));
    }
    let inputs: Vec<Input> = shapes.iter().map(|b| shape_input(b, Some(tolerance))).collect::<Result<_>>()?;
    let mut surfaces = Vec::with_capacity(inputs.len());
    for b in &inputs {
        let options = super::mesh::surface_options(p, &b.mesh)?;
        surfaces.push(hex_surface(&options, b).map_err(|e| EngineError::context(format!("body `{}`", b.name), e))?);
    }
    let cells: Vec<Cell> = surfaces.iter().zip(&inputs).map(|(surface, b)| Cell { name: &b.name, surface, faces: &b.surfaces }).collect();
    let options = HexOptions {
        method: HexMethod::Mapped,
        quadratic,
        chordal_tolerance: tolerance,
        max_elements: fieldcraft_model::MAX_ELEMENTS / 8,
        seeds: super::seeds::edge_seeds(s)?,
        ..HexOptions::default()
    };
    let names: Vec<&str> = inputs.iter().map(|b| b.name.as_str()).collect();
    let field = super::sizes::sizing(s)?.joint(&names).field("", h)?;
    let cm = hex_mesh_cells(&cells, &field, &options).map_err(|e| match e {
        fieldcraft_mesh::Error::Model(fieldcraft_model::Error::Cancelled) => EngineError::Model(fieldcraft_model::Error::Cancelled),
        e => EngineError::Mesh(e),
    })?;
    let m = &cm.mesh;
    // Replace the cells' meshes (replace.rs); other bodies and the definitions stay.
    let model = &mut s.model;
    let cleared = super::replace::clear(model, inputs.iter().map(|b| b.name.as_str()));
    add_cells(model, &inputs, &cm)?;
    let blocks: Vec<Value> =
        inputs.iter().zip(&cm.blocks).map(|(b, d)| json!({"body": b.name, "divisions": d, "elements": d.iter().product::<usize>()})).collect();
    let reply = json!({
        "cells": inputs.len(),
        "interfaces": cm.interfaces,
        "description": crate::units::mesh_text(s, &m.report.description),
        "kind": m.kind.name(),
        "elements": m.element_count(),
        "nodes": m.nodes.len(),
        "boundary_faces": m.boundary.len(),
        "quality": {"min_scaled_jacobian": m.report.min_scaled_jacobian, "mean_scaled_jacobian": m.report.mean_scaled_jacobian},
        "volume": m.report.volume,
        "surface_volume": m.report.surface_volume,
        "size": h,
        "blocks": blocks,
    });
    Ok(cleared.report(s, reply))
}

/// The `order` parameter: false for hex8, true for hex20.
fn order(p: &Value) -> Result<bool> {
    match p.get("order") {
        None => Ok(false),
        Some(v) => match v.as_u64() {
            Some(1) => Ok(false),
            Some(2) => Ok(true),
            _ => Err(EngineError::invalid("order", "must be 1 (hex8) or 2 (hex20)")),
        },
    }
}

fn hex_generate(s: &mut Session, p: &Value) -> Result<Value> {
    let all = [HexMethod::Auto, HexMethod::Swept, HexMethod::Extrude, HexMethod::Sweep, HexMethod::Revolve, HexMethod::Mapped];
    generate(s, p, HexMethod::Auto, &all)
}

fn hex_sweep(s: &mut Session, p: &Value) -> Result<Value> {
    generate(s, p, HexMethod::Swept, &[HexMethod::Swept, HexMethod::Extrude, HexMethod::Sweep, HexMethod::Revolve])
}

fn hex_mapped(s: &mut Session, p: &Value) -> Result<Value> {
    generate(s, p, HexMethod::Mapped, &[HexMethod::Mapped])
}

/// Mesh with `default` or the `method` parameter, which must be one of `allowed`.
fn generate(s: &mut Session, p: &Value, default: HexMethod, allowed: &[HexMethod]) -> Result<Value> {
    let size = number(p, "size")?;
    let quadratic = order(p)?;
    let method = match p.get("method") {
        None => default,
        Some(v) => v.as_str().and_then(HexMethod::from_name).filter(|m| allowed.contains(m)).ok_or_else(|| {
            let names: Vec<&str> = allowed.iter().map(|m| m.name()).collect();
            EngineError::Params(format!("`method` must be one of {}", names.join(", ")))
        })?,
    };
    let bodies = inputs(s, p)?;
    let sizing = super::sizes::sizing(s)?;
    let mut meshes: Vec<(Input, HexMesh)> = Vec::with_capacity(bodies.len());
    for b in bodies {
        let mesh = hex_body(p, &b, method, quadratic, size, &sizing)?;
        meshes.push((b, mesh));
    }
    // Replace the bodies' meshes (replace.rs); other bodies and the definitions stay.
    // A copy: the inputs borrow the session.
    let mut model = s.model.clone();
    let cleared = super::replace::clear(&mut model, meshes.iter().map(|(b, _)| b.name.as_str()));
    let mut report = Vec::with_capacity(meshes.len());
    for (b, m) in &meshes {
        add_hex(&mut model, b, m)?;
        report.push(json!({
            "body": b.name,
            "method": m.report.method.name(),
            "description": crate::units::mesh_text(s, &m.report.description),
            "kind": m.kind.name(),
            "elements": m.element_count(),
            "nodes": m.nodes.len(),
            "boundary_faces": m.boundary.len(),
            "quality": {"min_scaled_jacobian": m.report.min_scaled_jacobian, "mean_scaled_jacobian": m.report.mean_scaled_jacobian},
            "volume": m.report.volume,
            "surface_volume": m.report.surface_volume,
        }));
    }
    let (nodes, elements) = (model.nodes().len(), model.elements().len());
    s.model = model;
    Ok(cleared.report(s, json!({"bodies": report, "nodes": nodes, "elements": elements})))
}

/// Mesh one body with `method` (hex20 when `quadratic`) at `size` (default: from its extent) and
/// the size controls of `sizing`; the model is not touched. Errors name the body.
pub(super) fn hex_body(p: &Value, b: &Input, method: HexMethod, quadratic: bool, size: Option<f64>, sizing: &Sizing) -> Result<HexMesh> {
    if !(b.diagonal > 0.0 && b.diagonal.is_finite()) {
        return Err(EngineError::Params(format!("body `{}` has no extent", b.name)));
    }
    let h = sizing.body_size(&b.name, size.unwrap_or(DEFAULT_RELATIVE_SIZE * b.diagonal));
    if h < MIN_RELATIVE_SIZE * b.diagonal {
        return Err(crate::units::below_diagonal("size", MIN_RELATIVE_SIZE, b.diagonal, &format!("body `{}`'s", b.name)));
    }
    let surface_options = super::mesh::surface_options(p, &b.mesh)?;
    let surface = hex_surface(&surface_options, b).map_err(|e| EngineError::context(format!("body `{}`", b.name), e))?;
    let chord = if b.surfaces.is_empty() { 0.0 } else { number(p, "tolerance")?.unwrap_or(DEFAULT_RELATIVE_TOLERANCE * b.diagonal) };
    let defaults = HexOptions::default();
    let sphere_cube_ratio = number(p, "sphere_cube_ratio")?.unwrap_or(defaults.sphere_cube_ratio);
    if sphere_cube_ratio >= 1.0 {
        return Err(EngineError::invalid("sphere_cube_ratio", "must be strictly between 0 and 1"));
    }
    let options = HexOptions {
        method,
        quadratic,
        chordal_tolerance: chord,
        max_elements: fieldcraft_model::MAX_ELEMENTS / 8,
        seeds: b.seeds.clone(),
        sphere_cube_ratio,
        ..defaults
    };
    let field = sizing.field(&b.name, h)?;
    hex_mesh(&surface, &b.surfaces, &field, &options).map_err(|e| EngineError::of_body(&b.name, e))
}

/// Add a mesh of several cells (`inputs[c]` is cell `c`) after the model's largest labels, its
/// nodes shared between the cells, tagging each element with its cell's body and the boundary
/// element faces with the cell's B-rep faces.
pub(super) fn add_cells(model: &mut Model, inputs: &[Input], cm: &fieldcraft_mesh::hex::CellsMesh) -> Result<()> {
    let m = &cm.mesh;
    let (first_node, first_element) = super::fresh_labels(model, m.nodes.len(), m.element_count())?;
    for (i, xyz) in m.nodes.iter().enumerate() {
        model.set_node(first_node + i as u32, *xyz)?;
    }
    let mut body_tags = Vec::with_capacity(inputs.len());
    for b in inputs {
        body_tags.push(model.geometry_tag(&GeometryRef::body(b.name.as_str())?)?);
    }
    for e in 0..m.element_count() {
        let cell = cm.element_cell.get(e).map_or(0, |&c| c as usize);
        let nodes: Vec<u32> = m.element(e).unwrap_or(&[]).iter().map(|&i| first_node + i).collect();
        let l = first_element + e as u32;
        model.set_element(l, m.kind, nodes)?;
        model.tag_element(l, body_tags.get(cell).copied().ok_or_else(|| EngineError::Params("element without a cell".into()))?)?;
    }
    tag_faces(model, inputs, |e| cm.element_cell.get(e as usize).map_or(0, |&c| c as usize), &m.boundary, first_element)
}

/// Add one body's hex mesh after the model's largest labels, tagging the elements with the body
/// and the boundary element faces with its B-rep faces; returns the first node and element
/// labels.
pub(super) fn add_hex(model: &mut Model, b: &Input, m: &HexMesh) -> Result<(u32, u32)> {
    let (first_node, first_element) = super::fresh_labels(model, m.nodes.len(), m.element_count())?;
    for (i, xyz) in m.nodes.iter().enumerate() {
        model.set_node(first_node + i as u32, *xyz)?;
    }
    let body_tag = model.geometry_tag(&GeometryRef::body(b.name.as_str())?)?;
    for e in 0..m.element_count() {
        let nodes: Vec<u32> = m.element(e).unwrap_or(&[]).iter().map(|&i| first_node + i).collect();
        let l = first_element + e as u32;
        model.set_element(l, m.kind, nodes)?;
        model.tag_element(l, body_tag)?;
    }
    tag_faces(model, std::slice::from_ref(b), |_| 0, &m.boundary, first_element)?;
    Ok((first_node, first_element))
}

/// Tag every boundary element face with the B-rep face it lies on, of the body
/// (`bodies[cell(element)]`) its element meshes.
pub(super) fn tag_faces(
    model: &mut Model,
    bodies: &[Input],
    cell: impl Fn(u32) -> usize,
    boundary: &[BoundaryFace],
    first_element: u32,
) -> Result<()> {
    let mut tags: std::collections::BTreeMap<(usize, u32), u32> = std::collections::BTreeMap::new();
    for f in boundary {
        let c = cell(f.element);
        let tag = match tags.get(&(c, f.brep_face)) {
            Some(&t) => t,
            None => {
                let b = bodies.get(c).ok_or_else(|| EngineError::Params("a boundary face without its body".into()))?;
                let i = f.brep_face as usize;
                let name = b.face_names.get(i).cloned().unwrap_or_else(|| i.to_string());
                let t = model.geometry_tag(&GeometryRef::face(b.name.as_str(), name)?)?;
                tags.insert((c, f.brep_face), t);
                t
            }
        };
        model.tag_element_face(first_element + f.element, f.face, tag)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_geometry::sample::Plate;

    fn opened() -> (crate::tests::TempDir, Session) {
        let (dir, path) = crate::tests::sample_design_file(&Plate::default());
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        (dir, s)
    }

    #[test]
    fn structured_hex_commands_map_a_sphere() {
        let script = json!({"commands": [{"command": "solid.sphere", "params": {"radius": 10.0, "body_name": "Ball"}}]});
        let bytes = fieldcraft_geometry::script_design(&script.to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();

        for (command, order, kind) in [("mesh.hex.generate", 1, "hex8"), ("mesh.hex.mapped", 2, "hex20")] {
            let reply = s.execute(command, &json!({"body": "Ball", "size": 3.0, "order": order, "sphere_cube_ratio": 0.6})).unwrap();
            let body = &reply["bodies"][0];
            assert_eq!(body["method"], "mapped", "{reply}");
            assert_eq!(body["kind"], kind, "{reply}");
            assert!(body["quality"]["min_scaled_jacobian"].as_f64().unwrap() > 0.0, "{reply}");
            assert!(body["boundary_faces"].as_u64().unwrap() > 0, "{reply}");
        }
        for value in [json!(0), json!(1), json!(-0.1), json!("large")] {
            let error = s.execute("mesh.hex.generate", &json!({"body": "Ball", "sphere_cube_ratio": value})).unwrap_err();
            assert!(error.to_string().contains("sphere_cube_ratio"), "{error}");
        }
    }

    #[test]
    fn plate_with_a_hole_meshes_with_hexahedra_and_face_sets_resolve() {
        let (_dir, mut s) = opened();
        let r = s.execute("mesh.hex.generate", &json!({"body": "Body1", "size": 2.5})).unwrap();
        let body = &r["bodies"][0];
        assert_eq!(body["method"], "extrude", "{r}");
        assert_eq!(body["kind"], "hex8");
        let n = body["elements"].as_u64().unwrap() as usize;
        assert!(n > 100, "{r}");
        assert!(body["quality"]["min_scaled_jacobian"].as_f64().unwrap() > 0.3, "{r}");
        assert_eq!(s.model.element_counts(), vec![(fieldcraft_model::ElementKind::Hex8, n)]);
        // Volume: the plate minus the hole, to the tessellation's accuracy.
        let v = 40.0 * 30.0 * 10.0 - std::f64::consts::PI * 25.0 * 10.0;
        assert!((body["volume"].as_f64().unwrap() - v).abs() < 0.01 * v, "{r}");
        // A set on the top face resolves to element faces.
        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        let faces: Vec<String> = bodies[0]["faces"].as_array().unwrap().iter().map(|f| f["name"].as_str().unwrap().to_string()).collect();
        let top = faces.iter().find(|f| f.ends_with("top") || f.contains("end")).unwrap_or(&faces[0]).clone();
        s.execute("model.set.create", &json!({"name": "top", "geometry": [{"body": "Body1", "face": top}]})).unwrap();
        let set = s.execute("model.set.resolve", &json!({"name": "top"})).unwrap();
        assert!(set["faces"]["count"].as_u64().unwrap() > 0, "{set}");
        // Every boundary face is tagged: the skin of the body set.
        s.execute("model.set.create", &json!({"name": "skin", "geometry": [{"body": "Body1"}]})).unwrap();
        let skin = s.execute("model.set.resolve", &json!({"name": "skin"})).unwrap();
        assert_eq!(skin["faces"]["count"], body["boundary_faces"], "{skin}");
        assert_eq!(skin["elements"]["count"].as_u64().unwrap() as usize, n);
        // Hex20 with mid-edge nodes on the hole.
        let r2 = s.execute("mesh.hex.generate", &json!({"order": 2, "size": 2.5})).unwrap();
        assert_eq!(r2["bodies"][0]["kind"], "hex20");
        assert_eq!(s.model.element_counts(), vec![(fieldcraft_model::ElementKind::Hex20, n)]);
        let v2 = r2["bodies"][0]["volume"].as_f64().unwrap();
        assert!((v2 - v).abs() < (body["volume"].as_f64().unwrap() - v).abs() + 1e-6 * v, "hex20 {v2} vs hex8 {} vs {v}", body["volume"]);
        // The set still resolves after the remesh.
        let set = s.execute("model.set.resolve", &json!({"name": "top"})).unwrap();
        assert!(set["faces"]["count"].as_u64().unwrap() > 0);
        // Undo returns the hex8 mesh.
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.model.element_counts(), vec![(fieldcraft_model::ElementKind::Hex8, n)]);
    }

    /// A 20 × 10 × 10 box split by SolidCraft into four cells (x = 10, then y = 5 on each half),
    /// opened as a design; with `t_junction` the second half is not split, so the first half's
    /// two cells meet it on one face.
    fn split_box(t_junction: bool) -> (crate::tests::TempDir, Session) {
        let mut commands = vec![
            json!({"command": "solid.box", "params": {"length": 20, "width": 10, "height": 10, "body_name": "Box"}}),
            json!({"command": "solid.split_body", "params": {"body": "Box", "plane": {"origin": [10, 0, 0], "normal": [1, 0, 0]}}}),
            json!({"command": "solid.split_body", "params": {"body": "Box (1)", "plane": {"origin": [0, 5, 0], "normal": [0, 1, 0]}}}),
        ];
        if !t_junction {
            commands.push(json!({"command": "solid.split_body", "params": {"body": "Box", "plane": {"origin": [0, 5, 0], "normal": [0, 1, 0]}}}));
        }
        let bytes = fieldcraft_geometry::script_design(&json!({"commands": commands}).to_string()).unwrap();
        let (dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        (dir, s)
    }

    #[test]
    fn split_cells_mesh_into_one_conforming_hex_mesh() {
        let (_dir, mut s) = split_box(false);
        let r = s.execute("mesh.hex.blocks", &json!({"size": 2.5})).unwrap();
        assert_eq!(r["cells"], 4, "{r}");
        assert_eq!(r["interfaces"], 4, "{r}");
        assert_eq!(r["elements"], 8 * 4 * 4, "{r}");
        // One 9 × 5 × 5 grid of nodes: the cells' nodes are merged on the interfaces.
        assert_eq!(r["nodes"], 9 * 5 * 5, "{r}");
        assert_eq!(s.model.element_counts(), vec![(fieldcraft_model::ElementKind::Hex8, 128)]);
        assert!((r["volume"].as_f64().unwrap() - 2000.0).abs() < 1e-6, "{r}");
        // Each cell's elements carry its body, and the outer faces their B-rep faces: a set of
        // all four bodies skins the box with no internal faces.
        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        let names: Vec<Value> = bodies.as_array().unwrap().iter().map(|b| json!({"body": b["name"]})).collect();
        s.execute("model.set.create", &json!({"name": "all", "geometry": names})).unwrap();
        let all = s.execute("model.set.resolve", &json!({"name": "all"})).unwrap();
        assert_eq!(all["elements"]["count"], 128, "{all}");
        assert_eq!(all["faces"]["count"], r["boundary_faces"], "{all}");
        assert_eq!(r["boundary_faces"], 2 * (8 * 4 + 8 * 4 + 4 * 4), "{r}");
        let first = bodies[0]["name"].as_str().unwrap();
        s.execute("model.set.create", &json!({"name": "one", "geometry": [{"body": first}]})).unwrap();
        assert_eq!(s.execute("model.set.resolve", &json!({"name": "one"})).unwrap()["elements"]["count"], 32);
        // Hex20 shares mid-edge nodes across the interfaces as well.
        let q = s.execute("mesh.hex.blocks", &json!({"size": 2.5, "order": 2})).unwrap();
        assert_eq!(q["kind"], "hex20");
        assert_eq!(q["nodes"], 9 * 5 * 5 + 8 * 5 * 5 + 9 * 4 * 5 + 9 * 5 * 4, "{q}");
        // A list of bodies meshes those only.
        let two = s.execute("mesh.hex.blocks", &json!({"bodies": [bodies[0]["name"], bodies[1]["name"]], "size": 2.5})).unwrap();
        assert_eq!(two["cells"], 2);
    }

    /// The Partitioned Mesh form's "All hex" option is mesh.hex.blocks.
    #[test]
    fn mesh_cells_all_blocks_is_mesh_hex_blocks() {
        let (_dir, mut s) = split_box(false);
        let blocks = s.execute("mesh.hex.blocks", &json!({"size": 2.5})).unwrap();
        let mut cells = s.execute("mesh.cells", &json!({"default": "blocks", "size": 2.5})).unwrap();
        let mut blocks = blocks;
        // The same mesh, in place of the first one.
        let replaced = cells.as_object_mut().and_then(|o| o.remove("replaced")).unwrap();
        assert_eq!(replaced.as_array().map(Vec::len), Some(4), "{replaced}");
        blocks.as_object_mut().and_then(|o| o.remove("replaced"));
        assert_eq!(cells, blocks);
        let e = s.execute("mesh.cells", &json!({"default": "blocks", "methods": {"Box": "tet"}})).unwrap_err().to_string();
        assert!(e.contains("methods"), "{e}");
    }

    #[test]
    fn cells_that_do_not_conform_and_hostile_params_are_errors() {
        let (_dir, mut s) = split_box(true);
        let before = s.model.clone();
        let e = s.execute("mesh.hex.blocks", &json!({"size": 2.5})).unwrap_err().to_string();
        assert!(e.contains("do not conform") && e.contains("`Box.1`"), "{e}");
        assert_eq!(s.model, before);
        for p in [
            json!({"size": 0}),
            json!({"size": -1}),
            json!({"size": "big"}),
            json!({"size": 1e-300}),
            json!({"order": 3}),
            json!({"tolerance": -1}),
            json!({"tolerance": 1e-300}),
            json!({"bodies": "Box"}),
            json!({"bodies": []}),
            json!({"bodies": ["Nope"]}),
            json!({"bodies": ["Box", "Box"]}),
            json!({"bodies": [7]}),
            json!({"size": 1e-3}),
        ] {
            assert!(s.execute("mesh.hex.blocks", &p).is_err(), "{p}");
            assert_eq!(s.model, before, "{p}");
        }
        assert!(Session::default().execute("mesh.hex.blocks", &json!({})).is_err());
        // One cell that is no block says which.
        let (_dir, mut plate) = opened();
        let e = plate.execute("mesh.hex.blocks", &json!({})).unwrap_err().to_string();
        assert!(e.contains("`Body1`") && e.contains("not a logical cube"), "{e}");
    }

    /// A straight tube (a cylinder with a coaxial bore) revolves about its axis, as it sweeps and
    /// extrudes (#895): SolidCraft gives its ends as whole annuli with no edge across them, which
    /// the revolution draws from their meridians.
    #[test]
    fn a_straight_tube_revolves() {
        let script = json!([
            {"command": "solid.cylinder", "params": {"diameter": 20, "height": 30, "base": [0, 0, 0], "axis": "Z", "body_name": "Tube"}},
            {"command": "solid.cylinder", "params": {"diameter": 10, "height": 30, "base": [0, 0, 0], "axis": "Z", "operation": "cut", "targets": ["Tube"]}}
        ]);
        let bytes = fieldcraft_geometry::script_design(&script.to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        use std::f64::consts::PI;
        let exact = PI * (10.0 * 10.0 - 5.0 * 5.0) * 30.0;
        // The circles are polygons of 16 sides or more, which keep (16 / 2π) sin(2π / 16) of the
        // outer circle's area.
        let chords = 1.0 - 16.0 / (2.0 * PI) * (2.0 * PI / 16.0).sin();
        for method in ["revolve", "sweep", "extrude"] {
            let r = s.execute("mesh.hex.generate", &json!({"body": "Tube", "method": method, "size": 3})).unwrap();
            let body = &r["bodies"][0];
            assert_eq!(body["method"], method, "{r}");
            assert!(body["quality"]["min_scaled_jacobian"].as_f64().unwrap() > 0.5, "{method}: {r}");
            let error = (exact - body["volume"].as_f64().unwrap()) / exact;
            assert!((0.0..=chords).contains(&error), "{method}: {} against {exact}", body["volume"]);
        }
    }

    /// The n cells of the geometric series of first cell `first` that fills `length`, growing by at most `growth`, and its
    /// last cell over its first.
    fn graded(length: f64, first: f64, growth: f64) -> (u32, f64) {
        let n = ((1.0 + length * (growth - 1.0) / first).ln() / growth.ln()).ceil().max(1.0);
        (n as u32, series_ratio(length, first, n as i32).powi(n as i32 - 1))
    }

    /// The ratio q of n cells, the first `first` long, that fill `length`: first·(qⁿ − 1)/(q − 1) = length.
    fn series_ratio(length: f64, first: f64, n: i32) -> f64 {
        let fill = |q: f64| if (q - 1.0).abs() < 1e-12 { first * f64::from(n) } else { first * (q.powi(n) - 1.0) / (q - 1.0) };
        let (mut lo, mut hi) = (1e-3, 10.0);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if fill(mid) < length { lo = mid } else { hi = mid }
        }
        0.5 * (lo + hi)
    }

    /// A 600 × 400 × 1 plate with a Ø10 hole at the origin (x −200…400), cut into the 23 blocks of an O-grid in a
    /// square of half-width 15, a wake column to x = 150 and bands to |y| = 50, seeded for `n_c` cells per quarter
    /// circle and a first cell `wall` off the hole, and meshed. Returns the session, the reply and the element count
    /// the seeds give.
    fn wake_blocks(n_c: u32, wall: f64) -> (crate::tests::TempDir, Session, Value, u64) {
        let script = json!({"commands": [
            {"command": "solid.box", "params": {"length": 600, "width": 400, "height": 1, "corner": [-200, -200, 0], "body_name": "Air"}},
            {"command": "solid.cylinder", "params": {"diameter": 10, "height": 1, "base": [0, 0, 0], "axis": "Z", "operation": "cut", "targets": ["Air"]}}
        ]});
        let bytes = fieldcraft_geometry::script_design(&script.to_string()).unwrap();
        let (dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        for (name, plane, offset) in
            [("XL", "yz", -15), ("XR", "yz", 15), ("XW", "yz", 150), ("YB", "zx", -15), ("YT", "zx", 15), ("YBB", "zx", -50), ("YTT", "zx", 50)]
        {
            s.execute("geometry.datum", &json!({"name": name, "by": {"type": "offset", "plane": plane, "offset": offset}})).unwrap();
            s.execute("geometry.partition", &json!({"name": format!("P{name}"), "datum": name})).unwrap();
        }
        // The cell round the hole, cut by its two diagonals.
        let centre = s
            .design
            .as_deref()
            .unwrap()
            .bodies
            .iter()
            .find(|b| {
                b.measure().is_ok_and(|m| {
                    (m.bbox_min[0] + 15.0).abs() < 1e-6
                        && (m.bbox_max[0] - 15.0).abs() < 1e-6
                        && (m.bbox_min[1] + 15.0).abs() < 1e-6
                        && (m.bbox_max[1] - 15.0).abs() < 1e-6
                })
            })
            .unwrap()
            .name
            .clone();
        s.execute("geometry.datum", &json!({"name": "D1", "by": {"type": "point_normal", "point": [0, 0, 0], "normal": [1, -1, 0]}})).unwrap();
        s.execute("geometry.datum", &json!({"name": "D2", "by": {"type": "point_normal", "point": [0, 0, 0], "normal": [1, 1, 0]}})).unwrap();
        s.execute("geometry.partition", &json!({"name": "PD1", "datum": "D1", "bodies": [centre]})).unwrap();
        s.execute("geometry.partition", &json!({"name": "PD2", "datum": "D2", "bodies": [format!("{centre}/a"), format!("{centre}/b")]})).unwrap();
        assert_eq!(s.design.as_deref().unwrap().bodies.len(), 23);
        // Counts and gradings (lengths in mm, D = 10): the square's sides and the arcs `n_c` even cells of length
        // `edge`; radially the series from `wall` at the hole to `edge` at the square's side, over the 10 mm between
        // them; away from the square 10 % growth, 1 % along the wake to x = 150, 3 % across the bands to |y| = 50.
        let edge = 30.0 / f64::from(n_c);
        let q = (10.0 - wall) / (10.0 - edge);
        let n_r = ((edge / wall).ln() / q.ln()).round() as u32 + 1;
        let radial = (n_r, series_ratio(10.0, wall, n_r as i32).powi(n_r as i32 - 1));
        let up = graded(185.0, edge, 1.1);
        let wake = graded(135.0, edge, 1.01);
        let far = graded(250.0, edge * wake.1, 1.1);
        let band = graded(35.0, edge, 1.03);
        let side = graded(150.0, edge * band.1, 1.1);
        // Per line of edges: its span, its count and ratio, and the coordinate of its fine end.
        let columns = [(-200.0, -15.0, up, -15.0), (-15.0, 15.0, (n_c, 1.0), 0.0), (15.0, 150.0, wake, 15.0), (150.0, 400.0, far, 150.0)];
        let rows = [
            (-200.0, -50.0, side, -50.0),
            (-50.0, -15.0, band, -15.0),
            (-15.0, 15.0, (n_c, 1.0), 0.0),
            (15.0, 50.0, band, 15.0),
            (50.0, 200.0, side, 50.0),
        ];
        let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
        let design = s.design.clone().unwrap();
        let mut seeded: Vec<[i64; 4]> = Vec::new();
        let mut commands = Vec::new();
        for body in &design.bodies {
            for e in body.edges().unwrap() {
                let (a, b) = (e.points[0], e.points[e.points.len() - 1]);
                if !(near(a[2], 0.0) && near(b[2], 0.0)) {
                    continue;
                }
                // The count, the ratio and the fine end of the edge's line.
                let line = |span: &[(f64, f64, (u32, f64), f64)], k: usize| {
                    let (lo, hi) = (a[k].min(b[k]), a[k].max(b[k]));
                    span.iter().find(|l| near(l.0, lo) && near(l.1, hi)).map(|l| {
                        let mut fine = a;
                        fine[k] = l.3;
                        (l.2, fine)
                    })
                };
                let (ra, rb) = (a[0].hypot(a[1]), b[0].hypot(b[1]));
                let found = if near(a[1], b[1]) {
                    line(&columns, 0)
                } else if near(a[0], b[0]) {
                    line(&rows, 1)
                } else if near(ra.min(rb), 5.0) && !near(ra, rb) {
                    Some((radial, if ra < rb { a } else { b }))
                } else {
                    None
                };
                let Some(((count, ratio), fine)) = found else { continue };
                // An edge two cells share is seeded once.
                let mut key = [a, b].map(|p| [(p[0] * 1e3).round() as i64, (p[1] * 1e3).round() as i64]);
                key.sort_unstable();
                let key = [key[0][0], key[0][1], key[1][0], key[1][1]];
                if seeded.contains(&key) {
                    continue;
                }
                seeded.push(key);
                let mut p = json!({"edges": [{"body": body.name, "edge": e.name}], "count": count});
                if ratio > 1.0 {
                    let d = |p: [f64; 3]| (p[0] - fine[0]).hypot(p[1] - fine[1]);
                    p["bias"] = json!({"ratio": ratio, "toward": if d(a) < d(b) { "start" } else { "end" }});
                }
                commands.push(p);
            }
        }
        for p in &commands {
            s.execute("mesh.seed.edge", p).unwrap();
        }
        let reply = s.execute("mesh.hex.blocks", &json!({"size": 8})).unwrap();
        let (columns, rows): (u32, u32) = (up.0 + n_c + wake.0 + far.0, 2 * (side.0 + band.0) + n_c);
        (dir, s, reply, u64::from(columns * rows - n_c * n_c + 4 * n_c * n_r))
    }

    /// What the mesh of [`wake_blocks`] must be: one cell deep, conforming, the seeds' counts, the first cell off the
    /// hole `wall` on the x axis, and the hole's arcs divided evenly.
    fn check_wake_blocks(s: &mut Session, reply: &Value, elements: u64, n_c: u32, wall: f64) {
        assert_eq!(reply["cells"], 23, "{reply}");
        assert_eq!(reply["elements"], elements, "{reply}");
        // The diagonals meet the hole and the square's corners at 45°: sin 45° is the least scaled Jacobian.
        assert!(reply["quality"]["min_scaled_jacobian"].as_f64().unwrap() > 0.7, "{reply}");
        let d = s.execute("mesh.check.duplicates", &json!({})).unwrap();
        assert_eq!(d["counts"], json!({"coincident": 0, "cracks": 0, "duplicate_elements": 0, "free_edges": 0}), "{d}");
        // Lengths in units of the hole's radius r (5 mm), whatever the model's unit. An edge's exact polyline is
        // its curve to (8/3)·1e-8 of its length (`onto_exact`): a node of the quarter arc is within 4.2e-8 rad of
        // its even angle, a step within 8.4e-8 rad.
        let low = s.model.nodes().values().map(|n| n.xyz[2]).fold(f64::INFINITY, f64::min);
        let r = s.model.nodes().values().map(|n| n.xyz[0].hypot(n.xyz[1])).fold(f64::INFINITY, f64::min);
        let nodes: Vec<[f64; 3]> = s.model.nodes().values().map(|n| n.xyz).filter(|p| (p[2] - low).abs() < 1e-9 * r).collect();
        let mut x: Vec<f64> = nodes.iter().filter(|p| p[1].abs() < 1e-6 * r && p[0] > 0.0 && p[0] < 3.0 * r * (1.0 + 1e-9)).map(|p| p[0]).collect();
        x.sort_by(f64::total_cmp);
        assert!((x[0] - r).abs() < 1e-9 * r && ((x[1] - x[0]) / r - wall / 5.0).abs() < 1e-6 * wall / 5.0, "{x:?}");
        let mut angles: Vec<f64> = nodes.iter().filter(|p| (p[0].hypot(p[1]) - r).abs() < 1e-9 * r).map(|p| p[1].atan2(p[0])).collect();
        angles.sort_by(f64::total_cmp);
        assert_eq!(angles.len(), 4 * n_c as usize);
        let worst = angles.windows(2).map(|w| (w[1] - w[0] - std::f64::consts::FRAC_PI_2 / f64::from(n_c)).abs()).fold(0.0, f64::max);
        assert!(worst < 1e-7, "{worst}");
    }

    /// A plate one cell deep, 1/700 of its diagonal thick, meshes in the O-grid blocks round its hole from edge seeds alone.
    /// 13 s (23 partitions): the mesh crate's hex tests hold each of its causes in the trunk gate.
    #[test]
    #[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
    fn a_thin_plate_meshes_in_seeded_o_grid_blocks() {
        let (_dir, mut s, reply, elements) = wake_blocks(8, 0.78);
        check_wake_blocks(&mut s, &reply, elements, 8, 0.78);
    }

    /// The cylinder-wake mesh: 32 cells per quarter circle, the first 0.195 mm (0.0195 D) off the hole, 25,556 cells.
    #[test]
    #[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
    fn the_cylinder_wake_blocks_are_the_examples_mesh() {
        let (_dir, mut s, reply, elements) = wake_blocks(32, 0.195);
        assert_eq!(elements, 25_556);
        check_wake_blocks(&mut s, &reply, elements, 32, 0.195);
    }

    #[test]
    fn hostile_params_are_errors_and_change_nothing() {
        let (_dir, mut s) = opened();
        let before = s.model.clone();
        for p in [
            json!({"body": "Body1", "size": 0}),
            json!({"body": "Body1", "size": -1}),
            json!({"body": "Body1", "size": 1e-300}),
            json!({"body": "Body1", "size": "big"}),
            json!({"body": "Body1", "size": 1e300}),
            json!({"body": "Body1", "order": 3}),
            json!({"body": "Body1", "order": "2"}),
            json!({"body": "Body1", "method": "octree"}),
            json!({"body": "Body1", "method": null}),
            json!({"body": "Body1", "tolerance": 1e-300}),
            json!({"body": "Body1", "tolerance": -1}),
            json!({"body": "Nope"}),
            json!({"body": 7}),
            json!({"surface": 0}),
            json!({"surface": -1}),
            json!({"body": "Body1", "surface": 0}),
            json!({"body": "Body1", "method": "revolve"}),
            json!({"body": "Body1", "method": "mapped"}),
        ] {
            let r = s.execute("mesh.hex.generate", &p);
            if p.get("size") == Some(&json!(1e300)) {
                // One element through the whole body is still a valid request.
                if r.is_ok() {
                    s.model = before.clone();
                }
                continue;
            }
            assert!(r.is_err(), "{p}: {r:?}");
            assert_eq!(s.model, before, "{p}");
        }
        assert!(Session::default().execute("mesh.hex.generate", &json!({})).is_err());
        assert!(s.execute("mesh.hex.sweep", &json!({"body": "Body1", "method": "mapped"})).is_err());
        assert!(s.execute("mesh.hex.mapped", &json!({"body": "Body1", "method": "sweep"})).is_err());
        // The plate is not a six-sided block; it is a sweep.
        assert!(s.execute("mesh.hex.mapped", &json!({"body": "Body1"})).unwrap_err().to_string().contains("logical cube"));
        assert_eq!(s.model, before);
        let r = s.execute("mesh.hex.sweep", &json!({"body": "Body1", "size": 4})).unwrap();
        assert_eq!(r["bodies"][0]["method"], "extrude");
    }
}
