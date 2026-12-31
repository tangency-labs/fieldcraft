//! Structured hexahedral meshing of the open design's bodies or of imported surfaces, and
//! `mesh.hex.detect`, what each structured method would use without meshing.

use crate::schema::ProblemKind;

use fieldcraft_geometry::{FaceSurface, Shape, SurfaceMesh};
use fieldcraft_mesh::hex::{
    BoundaryFace, Cell, HexHints, HexMesh, HexMethod, HexOptions, MAX_BIAS, MAX_CELLS, MAX_LAYERS, Surface, hex_extrude_preview, hex_mesh,
    hex_mesh_cells, hex_plan, hex_revolve_preview, hex_sweep_preview,
};
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
use fieldcraft_mesh::{DEFAULT_RELATIVE_TOLERANCE, MIN_RELATIVE_TOLERANCE};
use fieldcraft_model::{GeometryRef, Model};
use serde_json::{Value, json};

use super::sizes::{DEFAULT_RELATIVE_SIZE, Sizing};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const HEX_GENERATE: CommandSpec = CommandSpec {
    id: "mesh.hex.generate",
    label: "Hex Mesh",
    params: r#"{"body": "Body1" or "bodies": ["Body1", "Body2"] (not both; each listed body once, at most the design's body count, all in one step; default: every body of the open design; several bodies are meshed at one size and joined where their faces touch; an unknown name fails before anything is meshed; an imported surface, named as a body or by its index as "surface", is refused: triangles without a B-rep are never volume-meshed), "size": 2.0 (element size, a length; default the global size (mesh.size.global), else 1/25 of the joint bounding-box diagonal of the bodies meshed), "order": 1 (hex8) or 2 (hex20, mid-edge nodes on the geometry), "method": "auto" (default) | "swept" (any sweep) | "extrude" | "sweep" | "revolve" | "mapped" | "decompose", "sphere_cube_ratio": 0.5 (inner cube corner distance from centre divided by sphere radius, strictly between 0 and 1, for mapped spheres), "tolerance": 0.05 (chordal tolerance of the tessellation, a length; default 1e-3 of that diagonal), and, for one body, what the method is held to: "source": "F2:top" (the face a sweep starts from; for an extrusion, a planar cap whose normal is the direction), "target": "F2:start" (the face a sweep ends on: for an extrusion, a planar face across the sweep from the source, facing along the direction; a side face or the source itself is refused, and the methods that take no faces (revolve, mapped) are not tried), "direction": an edge name or [x, y, z] (the extrusion direction), "axis": a straight edge's name or a datum axis's (the axis of revolution), and, with "method": "extrude" or "sweep", "layers": 24 (the layers along the whole sweep, 1 to 10000, split at an extrusion's levels or a sweep's stages; default from the size), with "method": "extrude", "bias": 2.0 (the last layer's thickness over the first's, 0.001 to 1000; default 1), and with "method": "revolve", "segments": 36 (the segments round the whole turn, 1 to 10000, spread evenly and split at its levels, none more than a quarter turn; default from the size and the tolerance); a face, direction, axis or count the method cannot use, or a count an exact edge seed sets otherwise, is an error that says why} — replaces the meshes of the bodies it meshes (as mesh.tet.generate; other bodies keep theirs) with structured hexahedra: multi-level sweeps along a direction or around an axis (their cross-section cut into blocks by the quadrilateral mesher's block rules (a hole split from a window, a square frame round a round hole, an O-grid's cuts, a right-angled region's lattice) and meshed by the quadrilateral shell mesher on curve counts shared across the levels: four-sided regions mapped, right-angled ones submapped, a hole in four sides an O-grid, a ring or a disk a ring or a butterfly, the rest paved; nothing is added to the model), one-to-one sweeps through linking faces, or mapped blocks (including a seven-block mesh on a body bounded by one spherical face). Boundary element faces are tagged with their B-rep faces (named as in geometry.bodies; by index when a face has no name; `weld`, `weld_distance` and `feature_angle` as in mesh.tet.generate), so sets by geometry resolve. Edge seeds (mesh.seed.edge) set the counts and spacing of their edges: exact seeds are held, and seeds that cannot all hold (opposite sides of a mapped face, the layers between two levels) are an error naming them. Size controls (mesh.size.set) set the division counts and spacing of the other edges through the graded size field (a structured mesh carries a count across its block, so a control refines the whole layer or row it lies in). Reports per body the method, counts, quality and `size`; with several bodies, the edges on faces that touch another body's take one division count across the bodies (one interval assignment: edges that coincide alike, an edge tiled by equal edges of other bodies as many as they have together; free seeds each body's own counts may still raise), `shared_edges` their number, `interfaces` (each pair of touching faces, found on the tessellations as interaction.bond.find finds them: `merged`, with the nodes merged, where the element faces of one face are element faces of the other node for node; `apart`, with `why`, where no element face of either lies on the other's (they meet along an edge); else `not conforming`) and `warnings` (per pair of bodies whose touching faces do not match, so the mesh is cracked there). A body no structured method fits is an error that says why"#,
    form: Some(super::forms::HEX_GENERATE),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: hex_generate,
};

pub const HEX_DETECT: CommandSpec = CommandSpec {
    id: "mesh.hex.detect",
    label: "Find Hex Methods",
    params: r#"the parameters of mesh.hex.generate (the body or bodies, and `source`, `target`, `direction`, `axis`, `layers`, `bias` and `segments` for one body), with "grid": true (the extrusion's preview below) and, for one body, "to_surface": [{"body", "face"}, …] (the faces an extrusion ends on instead of its opposite caps) — meshes nothing: per body, what each structured method would use, in the order Automatic tries them: `extrude` (its `source` and `target` caps, `direction` and the `length` it spans, `levels`, and with "grid": `grid`: the section's `quads`, the `layers` and the `hexes` the extrusion makes, the mean `length` of its paths and `layer_size`, `section` ("size": meshed from the size, edge seeds and local sizes; "mesh": the 2D mesh already on the source, kept), and, while `drawn` (at most 20000 quads), the section's `nodes` and `quadrilaterals` (node index quadruples), each node's path end `ends` and the layer parameters `fractions` (0 to 1 along every path); `run`, the mesh.hex.extrude command and parameters it runs as when the section is kept or `to_surface` is given (else mesh.hex.generate makes it); or `why` it cannot be made), `sweep` (`source`, `target`, `linking` four-sided faces, `path`: the centre of each layer's cross-section, source to target, as points, and with "grid": `grid`: the source's `quads`, the `layers`, the `hexes` and the `path`, and while `drawn` the source's `nodes` and `quadrilaterals`; or `why`), `revolve` (`axis` {point, direction}, `full_turn`, `levels`, and with "grid": `grid`: the first level's `quads`, the `segments` and the `hexes`, and while `drawn` its `nodes` and `quadrilaterals`, the `axis` {point, direction} and each segment boundary's angle from the first level in radians, `angles`; or `why`), `mapped` (`sides`: six faces, or `sphere`), or for a method that does not fit, `why`; and `automatic`, the method Automatic would use"#,
    form: Some(super::forms::HEX_DETECT),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: hex_detect,
};

/// The most quadrilaterals an extrusion's preview carries: a finer grid draws its lines closer than
/// the pixels of a view, and is reported by its counts alone.
const MAX_PREVIEW_QUADS: usize = 20_000;

/// Bodies at most a command meshes.
pub(super) const MAX_BODIES: usize = 1000;
/// Smallest element size, relative to the bounding-box diagonal.
const MIN_RELATIVE_SIZE: f64 = 1e-4;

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
    /// What the structured methods are held to ([`hints`]).
    pub(super) hints: HexHints,
    /// The kernel's exact surfaces of the body's free-form faces, by face tag: hex nodes go onto
    /// them (#2002).
    pub(super) freeform: fieldcraft_mesh::hex::Freeform,
}

/// A body's free-form exact surfaces ([`fieldcraft_geometry::Shape::exact_faces`]) by its face
/// index, which the hex mesher's face tags are.
struct ShapeFaces(fieldcraft_geometry::exact::ExactFaces);

impl fieldcraft_mesh::tet::geometry::ExactFaceSurfaces for ShapeFaces {
    fn has(&self, face: u32) -> bool {
        self.0.has(face)
    }

    fn closest(&self, face: u32, p: [f64; 3]) -> Option<[f64; 3]> {
        self.0.closest(face, p)
    }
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
    // Free-form faces are on the kernel's exact surface for the mesher; without them (a failed
    // query) their nodes stay on the tessellation, as before.
    // Kept only when a face of the tessellation has one: a body of closed-form faces alone has
    // nothing to project, and its failures nothing to retry.
    let freeform = fieldcraft_mesh::hex::Freeform(
        shape
            .exact_faces()
            .ok()
            .filter(|f| mesh.tri_face.iter().any(|&t| f.has(t)))
            .map(|f| std::sync::Arc::new(ShapeFaces(f)) as std::sync::Arc<dyn fieldcraft_mesh::tet::geometry::ExactFaceSurfaces>),
    );
    Ok(Input {
        name: shape.name.clone(),
        mesh,
        surfaces,
        face_names,
        diagonal: diag,
        seeds: Vec::new(),
        pieces,
        sheet,
        hints: HexHints::default(),
        freeform,
    })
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

/// The bodies `body` or the list `bodies` names (each once, at most the open design's body count),
/// checked for form only; `None` when neither is given (every body). The volume meshers' retired
/// `surface` is refused.
pub(super) fn named<'p>(s: &Session, p: &'p Value) -> Result<Option<Vec<&'p str>>> {
    if p.get("surface").is_some() {
        return Err(refuse_surface(s, p));
    }
    match (p.get("body"), p.get("bodies")) {
        (Some(_), Some(_)) => Err(EngineError::Params("give either `body` or `bodies`, not both".into())),
        (Some(b), None) => Ok(Some(vec![b.as_str().ok_or_else(|| EngineError::param("body", ProblemKind::NotAName))?])),
        (None, Some(v)) => {
            let names = v.as_array().ok_or_else(|| EngineError::param("bodies", ProblemKind::NotNames))?;
            let cap = s.design.as_deref().map_or(MAX_BODIES, |d| d.bodies.len().min(MAX_BODIES));
            if names.is_empty() || names.len() > cap {
                return Err(EngineError::Params(format!("`bodies` lists {} bodies; give 1 to {cap} of the design's bodies", names.len())));
            }
            let mut listed = std::collections::BTreeSet::new();
            names
                .iter()
                .map(|n| {
                    let name = n.as_str().ok_or_else(|| EngineError::param("bodies", ProblemKind::NotNames))?;
                    if listed.insert(name) { Ok(name) } else { Err(EngineError::Params(format!("body `{name}` is listed twice"))) }
                })
                .collect::<Result<_>>()
                .map(Some)
        }
        (None, None) => Ok(None),
    }
}

/// Every body of the open design, when it has 1 to [`MAX_BODIES`].
fn every_body(s: &Session) -> Result<&[Shape]> {
    let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a design first".into()))?;
    if design.bodies.is_empty() || design.bodies.len() > MAX_BODIES {
        return Err(EngineError::Params(format!("the design has {} bodies; meshing takes 1 to {MAX_BODIES}", design.bodies.len())));
    }
    Ok(&design.bodies)
}

/// The bodies `mesh.tet.generate` and the hex meshers that take `body` or `bodies` fill, by name
/// ([`named`], else every body), for [`super::replace::MESHERS`].
pub(super) fn targets(s: &Session, p: &Value) -> Result<Vec<String>> {
    match named(s, p)? {
        Some(names) => Ok(names.into_iter().map(str::to_string).collect()),
        None => Ok(every_body(s)?.iter().map(|b| b.name.clone()).collect()),
    }
}

/// The bodies to mesh ([`named`], each a body of the open design, else every body), tessellated at
/// `tolerance`, with the design's edge seeds.
pub(super) fn inputs(s: &Session, p: &Value) -> Result<Vec<Input>> {
    inputs_for(s, p, &targets(s, p)?, &super::seeds::edge_seeds(s)?)
}

/// Resolve the selection once, including selections inferred from named face pairs.
pub(super) fn inputs_for(s: &Session, p: &Value, names: &[String], seeds: &[fieldcraft_mesh::seeds::EdgeSeed]) -> Result<Vec<Input>> {
    let tolerance = number(p, "tolerance")?;
    names
        .iter()
        .map(|name| {
            let shape = s.design.as_deref().and_then(|d| d.body(name)).ok_or_else(|| no_body(s, name))?;
            Ok(Input { seeds: seeds.to_vec(), ..shape_input(shape, tolerance)? })
        })
        .collect()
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
    params: r#"{"bodies": ["Cell1", "Cell2"] (default: every body of the open design), "size": 2.0 (element size, a length; default the global size (mesh.size.global), else 1/25 of the bounding-box diagonal of all of them), "order": 1 (hex8) or 2 (hex20, mid-edge nodes on the geometry), "tolerance": 0.05 (chordal tolerance of the tessellation, a length; default 1e-3 of that diagonal)} — replaces the cells' meshes (as mesh.tet.generate; other bodies keep theirs) with one conforming all-hex mesh of a part partitioned into cells (bodies that meet face to face, such as the pieces of solid.split_body in SolidCraft): every cell a mapped block (six four-sided faces; faces that meet smoothly, such as the two halves of a hole, count as one), division counts assigned over all cells together, each shared face meshed once and its nodes merged, radial lines graded off holes and fillets, size controls (mesh.size.set; one on a whole cell refines its surface) setting the counts and spacing through the graded size field, edge seeds (mesh.seed.edge) over it: an exact seed sets the count of the whole line of edges the blocks tie to its edge, a biased one their spacing. Elements are tagged with their cell's body and boundary faces with its B-rep faces (`weld`, `weld_distance` and `feature_angle` as in mesh.tet.generate). Reports the cells, the shared faces, counts and quality; a cell that is not a block, or cells that touch without sharing whole faces, is an error that says which"#,
    form: Some(super::forms::HEX_BLOCKS),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: hex_blocks,
};

pub(super) fn hex_blocks(s: &mut Session, p: &Value) -> Result<Value> {
    let p = &super::sizes::sized(s, p);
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
        cell_freeform: inputs.iter().map(|b| b.freeform.clone()).collect(),
        ..HexOptions::default()
    };
    let names: Vec<&str> = inputs.iter().map(|b| b.name.as_str()).collect();
    let field = super::sizes::sizing(s)?.joint(&names).field("", h)?;
    let failed = |e| match e {
        fieldcraft_mesh::Error::Model(fieldcraft_model::Error::Cancelled) => EngineError::Model(fieldcraft_model::Error::Cancelled),
        e => EngineError::Mesh(e),
    };
    let mut note = None;
    let cm = match hex_mesh_cells(&cells, &field, &options) {
        Ok(cm) => cm,
        Err(e)
            if matches!(e, fieldcraft_mesh::Error::Model(fieldcraft_model::Error::Cancelled))
                || e.kind() == Some(fieldcraft_mesh::Kind::Limit)
                || options.cell_freeform.iter().all(|f| f.0.is_none()) =>
        {
            return Err(failed(e));
        }
        // As a single body: on the tessellation, and say so, when the exact surfaces fail.
        Err(e) => match hex_mesh_cells(&cells, &field, &HexOptions { cell_freeform: Vec::new(), ..options.clone() }) {
            Ok(cm) => {
                note = Some(cells_freeform_note(&crate::units::mesh_error_text(&e, s.units())));
                cm
            }
            // A cancelled retry is a cancelled command, not the first attempt's failure.
            Err(retry @ fieldcraft_mesh::Error::Model(fieldcraft_model::Error::Cancelled)) => return Err(failed(retry)),
            Err(_) => return Err(failed(e)),
        },
    };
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
    let mut reply = reply;
    if let Some(note) = note {
        reply["warnings"] = json!([note]);
    }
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
    let all = [HexMethod::Auto, HexMethod::Swept, HexMethod::Extrude, HexMethod::Sweep, HexMethod::Revolve, HexMethod::Mapped, HexMethod::Decompose];
    generate(s, p, HexMethod::Auto, &all)
}

fn hex_sweep(s: &mut Session, p: &Value) -> Result<Value> {
    generate(s, p, HexMethod::Swept, &[HexMethod::Swept, HexMethod::Extrude, HexMethod::Sweep, HexMethod::Revolve])
}

fn hex_mapped(s: &mut Session, p: &Value) -> Result<Value> {
    generate(s, p, HexMethod::Mapped, &[HexMethod::Mapped])
}

/// Mesh with `default` or the `method` parameter, which must be one of `allowed`. Several bodies
/// are meshed at one size ([`one_size`]) and joined where their faces touch: merged where their
/// element faces match node for node, listed as not conforming (and warned of) where they do not.
fn generate(s: &mut Session, p: &Value, default: HexMethod, allowed: &[HexMethod]) -> Result<Value> {
    let p = &super::sizes::sized(s, p);
    let quadratic = order(p)?;
    let method = match p.get("method") {
        None => default,
        Some(v) => v.as_str().and_then(HexMethod::from_name).filter(|m| allowed.contains(m)).ok_or_else(|| {
            let names: Vec<&str> = allowed.iter().map(|m| m.name()).collect();
            EngineError::Params(format!("`method` must be one of {}", names.join(", ")))
        })?,
    };
    if p.get("to_surface").is_some_and(|v| !v.is_null()) {
        return Err(EngineError::invalid("to_surface", "extrudes up to a surface: run mesh.hex.extrude"));
    }
    // Each count is a method's own.
    let given = |k: &str| p.get(k).is_some_and(|v| !v.is_null());
    if given("layers") && !matches!(method, HexMethod::Extrude | HexMethod::Sweep) {
        return Err(EngineError::invalid("layers", "holds an extrusion's or a sweep's layers: give \"method\": \"extrude\" or \"sweep\""));
    }
    if given("bias") && method != HexMethod::Extrude {
        return Err(EngineError::invalid("bias", "holds an extrusion's layers: give \"method\": \"extrude\""));
    }
    if given("segments") && method != HexMethod::Revolve {
        return Err(EngineError::invalid("segments", "holds a revolution's segments: give \"method\": \"revolve\""));
    }
    let names = targets(s, p)?;
    let (p, joint) = one_size(s, p, &names, DEFAULT_RELATIVE_SIZE)?;
    let p = &p;
    let size = number(p, "size")?;
    let mut bodies = held(s, p, inputs(s, p)?)?;
    let sizing = match joint {
        Some(_) => super::sizes::sizing(s)?.joint(&names.iter().map(String::as_str).collect::<Vec<_>>()),
        None => super::sizes::sizing(s)?,
    };
    // Touching bodies' edges on the faces they touch take one count across them.
    let mut shared_edges = 0;
    let mut notes = Vec::new();
    if joint.is_some() {
        match shared_seeds(number(p, "tolerance")?.unwrap_or(0.0), &bodies, size, &sizing) {
            Ok(extra) => {
                shared_edges = extra.len();
                for b in &mut bodies {
                    b.seeds.extend(extra.iter().cloned());
                }
            }
            Err(e) if e.is_cancelled() => return Err(e),
            Err(e) => notes.push(format!("the touching bodies' edges keep their own division counts: assigning them together failed ({e})")),
        }
    }
    let display = s.units().clone();
    let mut meshes: Vec<(Input, HexMesh)> = Vec::with_capacity(bodies.len());
    for b in bodies {
        let (mesh, note) = hex_body_noted(p, &b, method, quadratic, size, &sizing, &display)?;
        notes.extend(note);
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
            "size": sizing.body_size(&b.name, size.unwrap_or(DEFAULT_RELATIVE_SIZE * b.diagonal)),
        }));
    }
    let mut reply = json!({"bodies": report});
    if let Some(diagonal) = joint {
        let (interfaces, warnings) = join_bodies(s, &mut model, p, &names, diagonal)?;
        reply["interfaces"] = json!(interfaces);
        reply["warnings"] = json!(notes.into_iter().chain(warnings).collect::<Vec<_>>());
        reply["shared_edges"] = json!(shared_edges);
    } else if !notes.is_empty() {
        reply["warnings"] = json!(notes);
    }
    reply["nodes"] = json!(model.nodes().len());
    reply["elements"] = json!(model.elements().len());
    s.model = model;
    Ok(cleared.report(s, reply))
}

/// Free edge seeds that give the edges of `bodies` on faces touching another body's one division
/// count across the bodies ([`fieldcraft_mesh::hex::shared_counts`]): each edge's goal from its
/// body's size field as [`body_setup`] makes it, the faces that touch found on the tessellations
/// (made within `chordal`) as [`super::cells::interfaces::contact_meetings`] finds them.
pub(super) fn shared_seeds(chordal: f64, bodies: &[Input], size: Option<f64>, sizing: &Sizing) -> Result<Vec<fieldcraft_mesh::seeds::EdgeSeed>> {
    use fieldcraft_mesh::hex::{SharedEdge, edge_goal, shared_counts, shared_seed};
    let reach = fieldcraft_fcm_step::bond_tolerance(chordal, chordal);
    let mut surfaces = Vec::with_capacity(bodies.len());
    for b in bodies {
        let options = SurfaceOptions { weld_distance: b.mesh.weld_distance, ..SurfaceOptions::default() };
        let surface = BoundarySurface::new(&b.mesh.positions, &b.mesh.triangles, &b.mesh.tri_face, &options)
            .map_err(|e| EngineError::context(format!("body `{}`", b.name), e))?;
        surfaces.push(surface);
    }
    let refs: Vec<&BoundarySurface> = surfaces.iter().collect();
    let touches = fieldcraft_fcm::touching(&refs, |_, _| reach, |_| chordal).map_err(fieldcraft_fcm_step::Error::from)?;
    let touching: std::collections::BTreeSet<(usize, u32)> = touches.iter().flat_map(|t| [t.first, t.second]).collect();
    let mut edges = Vec::new();
    let mut names = Vec::new();
    for (i, b) in bodies.iter().enumerate() {
        let h = sizing.body_size(&b.name, size.unwrap_or(DEFAULT_RELATIVE_SIZE * b.diagonal));
        let field = sizing.field(&b.name, h)?;
        let chord = if b.surfaces.is_empty() { 0.0 } else { chordal };
        for (k, (points, faces)) in b.mesh.edges.iter().zip(&b.mesh.edge_faces).enumerate() {
            if !faces.iter().any(|&f| touching.contains(&(i, f))) {
                continue;
            }
            let (goal, min) = edge_goal(&field, points, chord)?;
            edges.push(SharedEdge { body: i, points: points.clone(), goal, min });
            names.push(format!("{}: edge {k}, its count shared with the bodies it touches", b.name));
        }
    }
    let user = bodies.first().map(|b| b.seeds.as_slice()).unwrap_or(&[]);
    let counts = shared_counts(&edges, user, reach)?;
    Ok(edges.into_iter().zip(names).zip(counts).filter_map(|((e, name), n)| n.map(|n| shared_seed(name, e.points, chordal, n))).collect())
}

/// Several bodies meshed in one run take one size and one tessellation tolerance from their joint
/// bounding-box diagonal, so the faces they share are divided alike and their meshes can join:
/// `p` with `size` (the one given or the global size, else `relative_size` of the diagonal) and
/// `tolerance` (else [`DEFAULT_RELATIVE_TOLERANCE`] of it), and the diagonal. One body keeps its
/// own defaults (`None`).
pub(super) fn one_size(s: &Session, p: &Value, names: &[String], relative_size: f64) -> Result<(Value, Option<f64>)> {
    if names.len() < 2 {
        return Ok((p.clone(), None));
    }
    let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a design first".into()))?;
    let shapes = names.iter().map(|n| design.body(n).ok_or_else(|| no_body(s, n))).collect::<Result<Vec<&Shape>>>()?;
    let diagonal = super::sizes::joint_diagonal(shapes)?;
    let mut out = p.clone();
    if let Some(o) = out.as_object_mut() {
        for (key, relative) in [("size", relative_size), ("tolerance", DEFAULT_RELATIVE_TOLERANCE)] {
            if p.get(key).is_none_or(Value::is_null) {
                o.insert(key.into(), json!(relative * diagonal));
            }
        }
    }
    Ok((out, Some(diagonal)))
}

pub(super) fn interface(bodies: [&str; 2], faces: [&str; 2]) -> Value {
    json!({"bodies": bodies, "faces": faces})
}

/// Join the meshes of the bodies `names` (in `model`, meshed at the tolerance `p` gives) where
/// their faces touch ([`super::cells::interfaces`]): the interfaces, each merged or not
/// conforming, and a warning per pair of bodies whose touching faces do not match.
pub(super) fn join_bodies(s: &Session, model: &mut Model, p: &Value, names: &[String], diagonal: f64) -> Result<(Vec<Value>, Vec<String>)> {
    use super::cells::interfaces::{APART, COINCIDENT, Joined, contact_meetings, merge_matching};
    let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a design first".into()))?;
    let shapes = names.iter().map(|n| design.body(n).ok_or_else(|| no_body(s, n))).collect::<Result<Vec<&Shape>>>()?;
    let chordal = number(p, "tolerance")?.unwrap_or(DEFAULT_RELATIVE_TOLERANCE * diagonal);
    let meetings = contact_meetings(model, &shapes, chordal, |_, _| false)?;
    let mut interfaces = Vec::with_capacity(meetings.len());
    // Per pair of bodies, the touching faces that do not match.
    let mut apart: std::collections::BTreeMap<(String, String), usize> = std::collections::BTreeMap::new();
    for m in &meetings {
        let mut entry = interface([&m.a.body, &m.b.body], [&m.a.face, &m.b.face]);
        match merge_matching(model, m, COINCIDENT * diagonal)? {
            Joined::Merged(nodes) => {
                entry["joined"] = json!("merged");
                entry["nodes"] = json!(nodes);
            }
            Joined::Apart => {
                entry["joined"] = json!("apart");
                entry["why"] = json!(APART);
            }
            Joined::Differ => {
                entry["joined"] = json!("not conforming");
                entry["element_faces"] = json!([m.a.faces.len(), m.b.faces.len()]);
                *apart.entry((m.a.body.clone(), m.b.body.clone())).or_default() += 1;
            }
        }
        interfaces.push(entry);
    }
    let warnings = apart
        .into_iter()
        .map(|((a, b), n)| {
            let faces = if n == 1 { "1 touching face".to_string() } else { format!("{n} touching faces") };
            format!(
                "{faces} between `{a}` and `{b}` do not match node for node, so the mesh is cracked there: mesh them with Partitioned (mesh.cells), which ties them"
            )
        })
        .collect();
    Ok((interfaces, warnings))
}

/// `bodies` with what `p` holds the structured methods to (`source`, `target`, `direction`,
/// `axis`, an extrusion's or a sweep's `layers`, `bias`, a revolution's `segments` and
/// `to_surface`), which take one body.
fn held(s: &Session, p: &Value, mut bodies: Vec<Input>) -> Result<Vec<Input>> {
    let given = ["source", "target", "direction", "axis", "layers", "bias", "segments", "to_surface"]
        .into_iter()
        .find(|k| p.get(*k).is_some_and(|v| !v.is_null()));
    match (given, bodies.as_mut_slice()) {
        (None, _) => {}
        (Some(_), [b]) => b.hints = hints(s, p, b)?,
        (Some(key), _) => return Err(EngineError::invalid(key, "holds the method on one body: name it with `body`")),
    }
    Ok(bodies)
}

/// Most a straight edge's polyline may stray from its chord, relative to the chord's length.
const STRAIGHT: f64 = 1e-6; // unit-factors: relative to the edge's length

/// The faces, direction and axis `p` holds body `b`'s structured methods to.
fn hints(s: &Session, p: &Value, b: &Input) -> Result<HexHints> {
    let face = |key: &str| -> Result<Option<u32>> {
        let Some(v) = p.get(key).filter(|v| !v.is_null()) else { return Ok(None) };
        let name = v.as_str().ok_or_else(|| EngineError::param(key, ProblemKind::NotAName))?;
        let tag = b.face_names.iter().position(|n| n == name).and_then(|i| u32::try_from(i).ok());
        tag.map(Some).ok_or_else(|| EngineError::invalid(key, format!("body `{}` has no face `{name}` (geometry.bodies lists them)", b.name)))
    };
    // A straight edge of the body by name: a point on it and its direction.
    let edge = |key: &str, name: &str| -> Result<([f64; 3], [f64; 3])> {
        let shape = s.design.as_deref().and_then(|d| d.body(&b.name)).ok_or_else(|| no_body(s, &b.name))?;
        let edges = shape.edges()?;
        let e = edges.iter().find(|e| e.name == name).ok_or_else(|| EngineError::invalid(key, format!("body `{}` has no edge `{name}`", b.name)))?;
        let (Some(&a), Some(&z)) = (e.points.first(), e.points.last()) else {
            return Err(EngineError::invalid(key, format!("edge `{name}` has no points")));
        };
        let d = [z[0] - a[0], z[1] - a[1], z[2] - a[2]];
        let length = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let off = |q: &[f64; 3]| {
            let w = [q[0] - a[0], q[1] - a[1], q[2] - a[2]];
            let t = (w[0] * d[0] + w[1] * d[1] + w[2] * d[2]) / (length * length);
            ((w[0] - t * d[0]).powi(2) + (w[1] - t * d[1]).powi(2) + (w[2] - t * d[2]).powi(2)).sqrt()
        };
        if !(length > 0.0) || e.points.iter().any(|q| off(q) > STRAIGHT * length) {
            return Err(EngineError::invalid(key, format!("edge `{name}` is not straight: pick a straight edge")));
        }
        Ok((a, d))
    };
    let direction = match p.get("direction").filter(|v| !v.is_null()) {
        None => None,
        Some(Value::String(name)) => Some(edge("direction", name)?.1),
        Some(v) => {
            let d: [f64; 3] =
                serde_json::from_value(v.clone()).map_err(|_| EngineError::invalid("direction", "must be an edge name or [x, y, z]"))?;
            if !d.iter().all(|c| c.is_finite()) || d.iter().all(|c| *c == 0.0) {
                return Err(EngineError::invalid("direction", "must be a finite vector of some length"));
            }
            Some(d)
        }
    };
    let axis = match p.get("axis").filter(|v| !v.is_null()) {
        None => None,
        Some(Value::String(name)) => match s.model.datums().get(name.as_str()).and_then(|d| d.axis()) {
            Some(axis) => Some(axis),
            None => Some(edge("axis", name)?),
        },
        Some(_) => return Err(EngineError::invalid("axis", "must be a straight edge's name or a datum axis's")),
    };
    let count = |key: &str| -> Result<Option<usize>> {
        match p.get(key).filter(|v| !v.is_null()) {
            None => Ok(None),
            Some(v) => v
                .as_u64()
                .and_then(|n| usize::try_from(n).ok())
                .filter(|n| (1..=MAX_LAYERS).contains(n))
                .map(Some)
                .ok_or_else(|| EngineError::invalid(key, format!("a whole number from 1 to {MAX_LAYERS}"))),
        }
    };
    let (layers, segments) = (count("layers")?, count("segments")?);
    let bias = match p.get("bias").filter(|v| !v.is_null()) {
        None => None,
        Some(v) => Some(
            v.as_f64()
                .filter(|b| (1.0 / MAX_BIAS..=MAX_BIAS).contains(b))
                .ok_or_else(|| EngineError::invalid("bias", format!("a number from {} to {MAX_BIAS}", 1.0 / MAX_BIAS)))?,
        ),
    };
    Ok(HexHints { source: face("source")?, target: face("target")?, direction, axis, layers, bias, segments })
}

/// What `mesh.hex.detect` replies for `params` (typed in the session's input units), worked out
/// on a copy of the model in the geometry's frame: nothing is journalled, undone or reported, for
/// a form's live display.
pub fn detect(s: &Session, params: &Value) -> Result<Value> {
    let mut framed = crate::units::geometry_session(s)?;
    let params = crate::units::geometry_params(s, HEX_DETECT.id, params)?;
    let mut reply = hex_detect(&mut framed, &params)?;
    crate::units::convert_reply(HEX_DETECT.id, &mut reply, crate::units::geometry(), s.units())?;
    Ok(reply)
}

/// `mesh.hex.detect`: what each structured method would use on each body.
fn hex_detect(s: &mut Session, p: &Value) -> Result<Value> {
    let bodies = held(s, p, inputs(s, p)?)?;
    let sizing = super::sizes::sizing(s)?;
    let p = &super::sizes::sized(s, p);
    let size = number(p, "size")?;
    let grid = match p.get("grid") {
        None => false,
        Some(v) => v.as_bool().ok_or_else(|| EngineError::invalid("grid", "true or false"))?,
    };
    let mut out = Vec::with_capacity(bodies.len());
    for b in &bodies {
        if !(b.diagonal > 0.0 && b.diagonal.is_finite()) {
            return Err(EngineError::Params(format!("body `{}` has no extent", b.name)));
        }
        let surface_options = super::mesh::surface_options(p, &b.mesh)?;
        let surface = hex_surface(&surface_options, b).map_err(|e| EngineError::context(format!("body `{}`", b.name), e))?;
        let options = HexOptions { seeds: b.seeds.clone(), hints: b.hints.clone(), ..HexOptions::default() };
        let field = sizing.field(&b.name, sizing.body_size(&b.name, size.unwrap_or(DEFAULT_RELATIVE_SIZE * b.diagonal)))?;
        let plans = hex_plan(&surface, &b.surfaces, &field, &options).map_err(|e| EngineError::of_body(&b.name, e))?;
        let names = |tags: &[u32]| tags.iter().map(|t| face_name(b, *t)).collect::<Vec<_>>();
        let mut methods = serde_json::Map::new();
        let mut automatic = Value::Null;
        for plan in &plans {
            let v = match &plan.found {
                Ok(f) => {
                    if automatic.is_null() {
                        automatic = json!(plan.method.name());
                    }
                    let mut v = json!({"source": names(&f.sources), "target": names(&f.targets), "levels": f.levels});
                    if let Some((d, length)) = f.direction {
                        v["direction"] = json!(d);
                        v["length"] = json!(length);
                    }
                    if let Some((point, along, full)) = f.axis {
                        v["axis"] = json!({"point": point, "direction": along});
                        v["full_turn"] = json!(full);
                    }
                    if plan.method == HexMethod::Sweep {
                        v["linking"] = json!(f.linking);
                        v["path"] = json!(f.path);
                    }
                    if plan.method == HexMethod::Mapped {
                        v["sides"] = json!(names(&f.sides));
                        v["sphere"] = json!(f.sphere);
                    }
                    if grid {
                        let made = match plan.method {
                            HexMethod::Extrude => Some(extrude_grid(s, p, b, f, &sizing, size)),
                            HexMethod::Sweep => Some(sweep_grid(p, b, &sizing, size)),
                            HexMethod::Revolve => Some(revolve_grid(p, b, &sizing, size)),
                            _ => None,
                        };
                        if let Some(made) = made {
                            v["grid"] = made.unwrap_or_else(|e| json!({"why": e.to_string()}));
                        }
                    }
                    v
                }
                Err(why) => json!({"why": crate::units::mesh_text(s, &why.clone().with_faces(&b.face_names))}),
            };
            methods.insert(plan.method.name().to_string(), v);
        }
        out.push(json!({"body": b.name, "automatic": automatic, "methods": methods}));
    }
    Ok(json!({"bodies": out}))
}

/// Whether face `face` of design body `body` runs along `d`: it lies on a plane whose normal is
/// across `d` or a cylinder about an axis along it (a merged face when every surface it is made
/// of does), so no line along `d` meets it. An extrusion's walls are ruled along it; a face on
/// another surface is not along it. Exact surfaces, not the tessellation: a cylinder's facets
/// lean along its axis wherever its rims' points do not face each other.
fn runs_along(s: &Session, body: &str, face: &str, d: [f64; 3]) -> Result<bool> {
    let Some(shape) = s.design.as_deref().and_then(|g| g.body(body)) else { return Ok(false) };
    let Some(tag) = shape.face_index(face) else { return Ok(false) };
    let along = |surface: Option<FaceSurface>| match surface {
        Some(FaceSurface::Plane { normal, .. }) => super::plan::perpendicular(normal, d),
        Some(FaceSurface::Cylinder { axis, .. }) => super::plan::parallel(axis, d),
        _ => false,
    };
    Ok(match shape.face_surfaces()?.get(tag as usize).copied().flatten() {
        Some(surface) => along(Some(surface)),
        None => shape.member_surfaces(tag).is_ok_and(|m| m.len() > 1 && m.into_iter().all(along)),
    })
}

/// B-rep face `tag` of body `b` by its name, by its index when it has none.
fn face_name(b: &Input, tag: u32) -> String {
    b.face_names.get(tag as usize).filter(|n| !n.is_empty()).cloned().unwrap_or_else(|| tag.to_string())
}

/// What an extrusion of body `b` held to what `found` (its plan) uses would make: `mesh.hex.detect`'s
/// `grid`. It runs as `mesh.hex.extrude` when the source faces carry a 2D mesh (kept as the
/// section) or `p` gives `to_surface`; else it is the layered extrusion `mesh.hex.generate` makes.
fn extrude_grid(s: &Session, p: &Value, b: &Input, found: &fieldcraft_mesh::hex::Found, sizing: &Sizing, size: Option<f64>) -> Result<Value> {
    let (d, _) = found.direction.ok_or_else(|| EngineError::Params("the extrusion has no direction".into()))?;
    let sources: Vec<String> = found.sources.iter().map(|t| face_name(b, *t)).collect();
    let kept = super::extrude::meshed_quads(&s.model, &b.name, &sources)?;
    let to_surface = p.get("to_surface").filter(|v| !v.is_null());
    // A target the layers can never reach is refused before the extrusion is tried, in the box
    // of the pick that caused it.
    for r in to_surface.and_then(Value::as_array).into_iter().flatten() {
        let (Some(body), Some(face)) = (r.get("body").and_then(Value::as_str), r.get("face").and_then(Value::as_str)) else { continue };
        if runs_along(s, body, face, d)? {
            return Ok(json!({
                "why": format!("`{face}` runs along the extrusion, so the layers never reach it: pick a face across the direction"),
                "slot": "to_surface",
            }));
        }
    }
    let (nodes, quads, ends, fractions, hexes, run) = if kept > 0 || to_surface.is_some() {
        let refs = |faces: &[String]| faces.iter().map(|f| json!({"body": b.name, "face": f})).collect::<Vec<_>>();
        let targets: Vec<String> = found.targets.iter().map(|t| face_name(b, *t)).collect();
        let mut run = json!({"source": refs(&sources), "to_surface": to_surface.cloned().unwrap_or_else(|| json!(refs(&targets))), "direction": d, "body": b.name});
        if let Some(bias) = b.hints.bias {
            run["bias"] = json!(bias);
        }
        if let Some(n) = b.hints.layers {
            run["layers"] = json!(n);
        }
        // The preview reads the lengths of `p`; the command the form runs takes its own.
        let mut asked = run.clone();
        for key in ["size", "tolerance"] {
            if let Some(v) = p.get(key) {
                asked[key] = v.clone();
            }
        }
        let x = super::extrude::preview(s, &asked)?;
        let layers = x.fractions.len().saturating_sub(1);
        // The count the size gave, held, so the command makes the layers drawn.
        run["layers"] = json!(layers);
        let hexes = x.quads.len().saturating_mul(layers);
        (x.nodes, x.quads, x.ends, x.fractions, hexes, Some(json!({"command": super::extrude::HEX_EXTRUDE.id, "params": run})))
    } else {
        let (surface, options, field) = body_setup(p, b, HexMethod::Extrude, false, size, sizing)?;
        let g = hex_extrude_preview(&surface, &b.surfaces, &field, &options).map_err(|e| EngineError::of_body(&b.name, e))?;
        let length = g.stations.last().copied().unwrap_or(0.0);
        let ends = g.nodes.iter().map(|q| [0, 1, 2].map(|k| q[k] + g.direction[k] * length)).collect();
        let fractions = if length > 0.0 { g.stations.iter().map(|h| h / length).collect() } else { Vec::new() };
        (g.nodes, g.quads, ends, fractions, g.hexes, None)
    };
    let layers = fractions.len().saturating_sub(1);
    let paths: f64 = nodes.iter().zip(&ends).map(|(a, e)| (0..3).map(|k| (e[k] - a[k]).powi(2)).sum::<f64>().sqrt()).sum();
    let length = if nodes.is_empty() { 0.0 } else { paths / nodes.len() as f64 };
    let drawn = quads.len() <= MAX_PREVIEW_QUADS;
    let mut v = json!({
        "section": if kept > 0 { "mesh" } else { "size" },
        "quads": quads.len(),
        "layers": layers,
        "hexes": hexes,
        "length": length,
        "layer_size": if layers > 0 { length / layers as f64 } else { 0.0 },
        "drawn": drawn,
    });
    if drawn {
        v["nodes"] = json!(nodes);
        v["quadrilaterals"] = json!(quads);
        v["ends"] = json!(ends);
        v["fractions"] = json!(fractions);
    }
    if let Some(run) = run {
        v["run"] = run;
    }
    Ok(v)
}

/// What a one-to-one sweep of body `b` would make: `mesh.hex.detect`'s `grid` for the sweep.
fn sweep_grid(p: &Value, b: &Input, sizing: &Sizing, size: Option<f64>) -> Result<Value> {
    let (surface, options, field) = body_setup(p, b, HexMethod::Sweep, false, size, sizing)?;
    let g = hex_sweep_preview(&surface, &b.surfaces, &field, &options).map_err(|e| EngineError::of_body(&b.name, e))?;
    let drawn = g.quads.len() <= MAX_PREVIEW_QUADS;
    let mut v = json!({"quads": g.quads.len(), "layers": g.layers, "hexes": g.hexes, "drawn": drawn, "path": g.path});
    if drawn {
        v["nodes"] = json!(g.nodes);
        v["quadrilaterals"] = json!(g.quads);
    }
    Ok(v)
}

/// What a revolution of body `b` would make: `mesh.hex.detect`'s `grid` for the revolution.
fn revolve_grid(p: &Value, b: &Input, sizing: &Sizing, size: Option<f64>) -> Result<Value> {
    let (surface, options, field) = body_setup(p, b, HexMethod::Revolve, false, size, sizing)?;
    let g = hex_revolve_preview(&surface, &b.surfaces, &field, &options).map_err(|e| EngineError::of_body(&b.name, e))?;
    let drawn = g.quads.len() <= MAX_PREVIEW_QUADS;
    let mut v = json!({"quads": g.quads.len(), "segments": g.segments, "hexes": g.hexes, "drawn": drawn});
    if drawn {
        v["nodes"] = json!(g.nodes);
        v["quadrilaterals"] = json!(g.quads);
        v["axis"] = json!({"point": g.axis.0, "direction": g.axis.1});
        v["angles"] = json!(g.angles);
    }
    Ok(v)
}

/// What [`hex_body_noted`] meshes body `b` with: its boundary surface, the options and the size field.
fn body_setup(
    p: &Value,
    b: &Input,
    method: HexMethod,
    quadratic: bool,
    size: Option<f64>,
    sizing: &Sizing,
) -> Result<(BoundarySurface, HexOptions, fieldcraft_mesh::size::RegionSize)> {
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
        hints: b.hints.clone(),
        freeform: b.freeform.clone(),
        ..defaults
    };
    Ok((surface, options, sizing.field(&b.name, h)?))
}

/// Mesh one body with `method` (hex20 when `quadratic`) at `size` (default: from its extent) and
/// the size controls of `sizing`; the model is not touched. Errors name the body. With the mesh,
/// a note when the body's free-form faces' nodes could not go onto their exact
/// surfaces: a mesh that fails with them there (a node pressed onto another, an element folded)
/// is made again with those nodes left on the tessellation, within the chordal tolerance of the
/// surface, as before #2002, and the note says so.
pub(super) fn hex_body_noted(
    p: &Value,
    b: &Input,
    method: HexMethod,
    quadratic: bool,
    size: Option<f64>,
    sizing: &Sizing,
    display: &fieldcraft_model::DisplaySystem,
) -> Result<(HexMesh, Option<String>)> {
    let (surface, options, field) = body_setup(p, b, method, quadratic, size, sizing)?;
    let named = |e: fieldcraft_mesh::Error| EngineError::of_body(&b.name, e.with_faces(&b.face_names));
    match hex_mesh(&surface, &b.surfaces, &field, &options) {
        Ok(mesh) => Ok((mesh, None)),
        // A cancel or a work cap ends the attempt: the retry would hit the same cap.
        Err(e)
            if matches!(e, fieldcraft_mesh::Error::Model(fieldcraft_model::Error::Cancelled))
                || e.kind() == Some(fieldcraft_mesh::Kind::Limit)
                || options.freeform.0.is_none() =>
        {
            Err(named(e))
        }
        Err(e) => {
            let plain = HexOptions { freeform: fieldcraft_mesh::hex::Freeform::default(), ..options };
            match hex_mesh(&surface, &b.surfaces, &field, &plain) {
                Ok(mesh) => {
                    let why = crate::units::mesh_error_text(&e, display);
                    let note = format!(
                        "body `{}`: the nodes on its free-form faces stay on their tessellation, within the chordal tolerance of the surface: on the exact surface the mesh failed ({why})",
                        b.name
                    );
                    Ok((mesh, Some(note)))
                }
                // A cancelled retry is a cancelled command, not the first attempt's failure.
                Err(retry @ fieldcraft_mesh::Error::Model(fieldcraft_model::Error::Cancelled)) => Err(named(retry)),
                Err(_) => Err(named(e)),
            }
        }
    }
}

/// The note for cells meshed together whose free-form faces' nodes stay on the tessellation:
/// with them on the exact surfaces the mesh failed with `why`, and the cells were meshed again
/// without (as a single body is, [`hex_body_noted`]).
pub(super) fn cells_freeform_note(why: &str) -> String {
    format!(
        "the nodes on the cells' free-form faces stay on their tessellation, within the chordal tolerance of the surface: on the exact surface the mesh failed ({why})"
    )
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
        model.set_element(l, m.element_kind(e), nodes)?;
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
        model.set_element(l, m.element_kind(e), nodes)?;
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
pub(in crate::cmd) mod tests {
    use super::*;
    use fieldcraft_geometry::sample::Plate;

    /// A session with the meshing recipe `bytes` open.
    fn recipe(bytes: &[u8]) -> Session {
        Session { design: Some(std::sync::Arc::new(fieldcraft_geometry::open_design(bytes).unwrap())), ..Session::default() }
    }

    /// `mesh.hex.generate` at size 4 on `body` of the recipe `bytes` with `params`: the body's
    /// description and smallest scaled Jacobian.
    fn part(bytes: &[u8], body: &str, params: Value) -> Vec<(String, f64)> {
        let mut s = recipe(bytes);
        let mut p = json!({"body": body, "size": 4});
        if let (Some(p), Some(extra)) = (p.as_object_mut(), params.as_object()) {
            p.extend(extra.clone());
        }
        let r = s.execute("mesh.hex.generate", &p).unwrap();
        let b = &r["bodies"][0];
        vec![(b["description"].as_str().unwrap_or_default().to_string(), b["quality"]["min_scaled_jacobian"].as_f64().unwrap_or(0.0))]
    }

    /// p1's extruded L: its section cut on its lattice into three mapped blocks.
    #[test]
    fn p1_s_section_is_three_mapped_blocks() {
        for (text, sj) in part(include_bytes!("../../../../docs/recipes/meshing/p1-extrude-l.sc"), "LPrism", json!({"method": "extrude"})) {
            assert!(text.contains("3 regions (3 structured, 0 free)"), "{text}");
            assert!(sj > 0.99, "{sj}: {text}");
        }
    }

    /// p2's extrusion through levels: every region of its section structured, no wedges.
    #[test]
    fn p2_s_sections_are_structured() {
        for (text, sj) in part(include_bytes!("../../../../docs/recipes/meshing/p2-extrude-levels.sc"), "Step", json!({"method": "extrude"})) {
            assert!(text.contains("0 free") && !text.contains("wedge6"), "{text}");
            assert!(sj > 0.99, "{sj}: {text}");
        }
    }

    /// p4's revolved flange: its section's three regions rectangles, so each hexahedron's worst
    /// corner is the half segment's turn, cos(π/48).
    #[test]
    fn p4_s_section_is_three_rectangles() {
        let segments = 48.0;
        for (text, sj) in
            part(include_bytes!("../../../../docs/recipes/meshing/p4-revolve-flange.sc"), "Flange", json!({"method": "revolve", "segments": 48}))
        {
            assert!(text.contains("3 regions (3 structured, 0 free)"), "{text}");
            assert!(sj >= (std::f64::consts::PI / segments).cos() - 1e-6, "{sj}: {text}");
        }
    }

    /// p8's plate with a window and a bore: the window's half on its lattice, the bore in a square
    /// frame of four O-grid blocks, rectangles round them. The O-grid's corners are 45° at the
    /// frame (0.7071); the section's curve divisions graded from the holes' chord floors, with
    /// block cuts snapped onto curve ends, divide the bore's rim unlike the frame's sides, which
    /// leans the blocks' lines to 0.64.
    #[test]
    fn p8_s_section_is_sixteen_blocks() {
        for (text, sj) in part(include_bytes!("../../../../docs/recipes/meshing/p8-plate-holes.sc"), "Plate", json!({"method": "extrude"})) {
            assert!(text.contains("16 regions (16 structured, 0 free)"), "{text}");
            assert!(sj >= 0.63, "{sj}: {text}");
        }
    }

    /// A target surface along the extrusion (the plate's sides, its hole) is refused up front in
    /// the target's words; its caps are across it.
    #[test]
    fn a_target_along_the_extrusion_is_refused() {
        let (s, _) = super::super::datum::tests::plate();
        let r = detect(&s, &json!({"body": "Body1", "grid": true})).unwrap();
        let extrude = &r["bodies"][0]["methods"]["extrude"];
        let d: [f64; 3] = serde_json::from_value(extrude["direction"].clone()).unwrap();
        let shape = s.design.as_deref().unwrap().body("Body1").unwrap();
        let along: Vec<String> = shape.faces().iter().map(|f| f.name.clone()).filter(|f| runs_along(&s, "Body1", f, d).unwrap()).collect();
        let surfaces = shape.face_surfaces().unwrap();
        assert_eq!(along.len(), shape.faces().len() - 2, "every face but the caps: {along:?}; along {d:?}, the faces' surfaces {surfaces:?}");
        let target = extrude["target"][0].as_str().unwrap();
        assert!(!along.iter().any(|f| f == target), "{target}");
        let side = json!([{"body": "Body1", "face": along[0]}]);
        let r = detect(&s, &json!({"body": "Body1", "grid": true, "to_surface": side})).unwrap();
        let grid = &r["bodies"][0]["methods"]["extrude"]["grid"];
        assert_eq!(grid["slot"], "to_surface", "{grid}");
        assert!(grid["why"].as_str().unwrap().contains("runs along the extrusion"), "{grid}");
    }

    /// The command mesh.hex.detect takes every parameter its help documents, `grid` and
    /// `to_surface` too, as the form's quiet call does.
    #[test]
    fn the_detect_command_takes_its_documented_parameters() {
        let (mut s, _) = super::super::datum::tests::plate();
        let r = s.execute("mesh.hex.detect", &json!({"body": "Body1", "grid": true})).unwrap();
        let caps = r["bodies"][0]["methods"]["extrude"]["target"].clone();
        assert!(r["bodies"][0]["methods"]["extrude"]["grid"]["quads"].as_u64().is_some_and(|q| q > 0), "{r}");
        let to_surface: Vec<Value> = caps.as_array().unwrap().iter().map(|f| json!({"body": "Body1", "face": f})).collect();
        let r = s.execute("mesh.hex.detect", &json!({"body": "Body1", "grid": true, "to_surface": to_surface})).unwrap();
        assert!(r["bodies"][0]["methods"]["extrude"]["grid"]["run"].is_object(), "{r}");
        let documented = ["body", "size", "order", "method", "tolerance", "source", "layers", "bias", "segments", "grid", "to_surface"];
        let accepted: Vec<&str> = HEX_DETECT.form.unwrap().iter().map(|f| f.key).collect();
        for key in documented {
            assert!(accepted.contains(&key), "{key}: {accepted:?}");
        }
    }

    /// An extrusion's target must lie across the sweep from its source: a side face or the source
    /// itself is refused with why, with or without the method named; the other cap meshes.
    #[test]
    fn an_extrusion_target_off_the_far_cap_is_refused() {
        let (mut s, _) = super::super::datum::tests::plate();
        let r = detect(&s, &json!({"body": "Body1"})).unwrap();
        let extrude = &r["bodies"][0]["methods"]["extrude"];
        let d: [f64; 3] = serde_json::from_value(extrude["direction"].clone()).unwrap();
        let (source, target) = (extrude["source"][0].as_str().unwrap().to_string(), extrude["target"][0].as_str().unwrap().to_string());
        let shape = s.design.as_deref().unwrap().body("Body1").unwrap();
        let side = shape.faces().iter().map(|f| f.name.clone()).find(|f| runs_along(&s, "Body1", f, d).unwrap()).unwrap();
        // With the method named, and with none (a null method is refused as no method's name).
        for method in [Some("extrude"), None] {
            for (bad, why) in [(&side, "not across the sweep from the source"), (&source, "is the source")] {
                let mut p = json!({"body": "Body1", "size": 5, "source": source, "target": bad});
                if let Some(m) = method {
                    p["method"] = json!(m);
                }
                let e = s.execute("mesh.hex.generate", &p).unwrap_err().to_string();
                assert!(e.contains(why), "{e}");
                // A method chosen alone leads with its own reason.
                assert_eq!(e.contains("Extrude: `"), method == Some("extrude"), "{e}");
            }
        }
        assert!(s.model.elements().is_empty(), "nothing is meshed");
        s.execute("mesh.hex.generate", &json!({"body": "Body1", "size": 5, "method": "extrude", "source": source, "target": target})).unwrap();
    }

    /// The plate (a slab with a hole through it) extrudes through its thickness: detection names
    /// the method Automatic picks, its caps, direction and levels, and why the others do not fit,
    /// meshing nothing; a source face held to the plate's end, across the hole, says why it fails.
    #[test]
    fn detect_names_what_each_method_uses() {
        let (mut s, _) = super::super::datum::tests::plate();
        let r = s.execute("mesh.hex.detect", &json!({"body": "Body1"})).unwrap();
        let before = (s.revision(), s.journal.len());
        assert_eq!(detect(&s, &json!({"body": "Body1"})).unwrap(), r, "the quiet query replies as the command");
        assert_eq!((s.revision(), s.journal.len()), before, "and leaves no step");
        let body = &r["bodies"][0];
        assert_eq!(body["automatic"], "extrude", "{r}");
        let extrude = &body["methods"]["extrude"];
        assert_eq!(extrude["levels"], 1, "one span, the hole through it: {r}");
        assert!(extrude["source"].as_array().is_some_and(|f| !f.is_empty()) && extrude["direction"].is_array(), "{r}");
        assert!(body["methods"]["mapped"]["why"].is_string(), "a holed plate is no six-sided block: {r}");
        assert!(s.model.elements().is_empty(), "nothing is meshed");
        let end = super::super::sizes::tests::face_at_x(&s, 40.0);
        let r = s.execute("mesh.hex.detect", &json!({"body": "Body1", "source": end})).unwrap();
        assert!(r["bodies"][0]["methods"]["extrude"]["why"].is_string(), "the hole runs across the end's normal: {r}");
        let r = s.execute("mesh.hex.detect", &json!({"body": "Body1", "direction": [0, 0, 1]})).unwrap();
        assert!(r["bodies"][0]["methods"]["extrude"]["levels"].is_number(), "{r}");
        s.execute("mesh.hex.generate", &json!({"body": "Body1", "size": 5, "method": "extrude", "direction": [0, 0, 1]})).unwrap();
        assert!(!s.model.elements().is_empty());
        let e = s.execute("mesh.hex.generate", &json!({"body": "Body1", "size": 5, "method": "extrude", "source": end})).unwrap_err().to_string();
        assert!(!e.is_empty(), "a source that does not fit is refused");
    }

    /// Hints that cannot be read are refused, meshing nothing.
    #[test]
    fn hostile_hints_never_panic() {
        let (mut s, _) = super::super::datum::tests::plate();
        for p in [
            json!({"body": "Body1", "source": "Nope"}),
            json!({"body": "Body1", "source": 3}),
            json!({"body": "Body1", "target": ["F1"]}),
            json!({"body": "Body1", "direction": [0, 0, 0]}),
            json!({"body": "Body1", "direction": [0, 0]}),
            json!({"body": "Body1", "direction": "No|Such"}),
            json!({"body": "Body1", "axis": [0, 0, 1]}),
            json!({"body": "Body1", "axis": "No|Such"}),
        ] {
            assert!(s.execute("mesh.hex.detect", &p).is_err(), "{p}");
            assert!(s.execute("mesh.hex.generate", &p).is_err(), "{p}");
        }
        assert!(s.model.elements().is_empty());
    }

    /// The plate's extrusion grid with `extra` parameters.
    fn grid(s: &mut Session, extra: Value) -> Value {
        let mut p = json!({"body": "Body1", "size": 2.5, "grid": true});
        if let (Some(o), Value::Object(extra)) = (p.as_object_mut(), extra) {
            o.extend(extra);
        }
        let r = s.execute("mesh.hex.detect", &p).unwrap();
        r["bodies"][0]["methods"]["extrude"]["grid"].clone()
    }

    /// The extrusion's grid counts the mesh Run makes: the plate's hexes from the size, then held to
    /// three layers growing to twice as thick; a quad mesh on its source is kept, and the grid
    /// carries the mesh.hex.extrude command that keeps it.
    #[test]
    fn the_extrusion_grid_counts_the_mesh_run_makes() {
        let (_dir, mut s) = opened();
        let g = grid(&mut s, json!({}));
        assert_eq!((g["section"].as_str(), g["drawn"].as_bool(), g["run"].is_null()), (Some("size"), Some(true), true), "{g}");
        let quads = g["quads"].as_u64().unwrap();
        assert_eq!(g["quadrilaterals"].as_array().unwrap().len() as u64, quads);
        assert_eq!(g["nodes"].as_array().unwrap().len(), g["ends"].as_array().unwrap().len());
        assert_eq!(g["fractions"].as_array().unwrap().len() as u64, g["layers"].as_u64().unwrap() + 1);
        let made = s.execute("mesh.hex.generate", &json!({"body": "Body1", "size": 2.5, "method": "extrude"})).unwrap();
        assert_eq!(made["bodies"][0]["elements"], g["hexes"], "{made}");
        let held = grid(&mut s, json!({"layers": 3, "bias": 2.0}));
        assert_eq!((held["layers"].as_u64(), held["hexes"].as_u64()), (Some(3), Some(3 * quads)), "{held}");
        let made = s.execute("mesh.hex.generate", &json!({"body": "Body1", "size": 2.5, "method": "extrude", "layers": 3, "bias": 2.0})).unwrap();
        assert_eq!(made["bodies"][0]["elements"], held["hexes"], "{made}");
        s.execute("mesh.shell", &json!({"body": "Body1", "size": 2.5, "kind": "quad4"})).unwrap();
        let kept = grid(&mut s, json!({"layers": 4}));
        assert_eq!((kept["section"].as_str(), kept["run"]["command"].as_str()), (Some("mesh"), Some("mesh.hex.extrude")), "{kept}");
        let r = s.execute("mesh.hex.extrude", &kept["run"]["params"]).unwrap();
        assert_eq!(r["section"]["from"], "mesh", "{r}");
        assert_eq!((r["elements"].as_u64(), r["section"]["quadrilaterals"].as_u64()), (kept["hexes"].as_u64(), kept["quads"].as_u64()), "{r}");
    }

    /// Layers, a bias, a target surface or a grid flag that cannot be read are refused, meshing
    /// nothing; a target surface that cannot be used says why in the grid.
    #[test]
    fn hostile_extrusion_layers_never_panic() {
        let (_dir, mut s) = opened();
        for (key, value) in [
            ("layers", json!(0)),
            ("layers", json!(10_001)),
            ("layers", json!(-3)),
            ("layers", json!(2.5)),
            ("layers", json!(1e300)),
            ("layers", json!("many")),
            ("bias", json!(0)),
            ("bias", json!(-1)),
            ("bias", json!(1e9)),
            ("bias", json!("steep")),
        ] {
            let mut p = json!({"body": "Body1", "method": "extrude"});
            p[key] = value;
            assert!(s.execute("mesh.hex.detect", &p).is_err(), "{p}");
            assert!(s.execute("mesh.hex.generate", &p).is_err(), "{p}");
        }
        for value in [json!(0), json!(10_001), json!(-3), json!(2.5), json!(1e300), json!("many")] {
            let p = json!({"body": "Body1", "method": "revolve", "segments": value});
            assert!(s.execute("mesh.hex.detect", &p).is_err(), "{p}");
            assert!(s.execute("mesh.hex.generate", &p).is_err(), "{p}");
        }
        for p in [
            json!({"body": "Body1", "layers": 3}),
            json!({"body": "Body1", "method": "revolve", "layers": 3}),
            json!({"body": "Body1", "segments": 12}),
            json!({"body": "Body1", "method": "extrude", "segments": 12}),
            json!({"body": "Body1", "method": "sweep", "bias": 2}),
            json!({"body": "Body1", "method": "extrude", "to_surface": [{"body": "Body1", "face": "F1"}]}),
        ] {
            assert!(s.execute("mesh.hex.generate", &p).is_err(), "{p}");
        }
        assert!(s.execute("mesh.hex.detect", &json!({"body": "Body1", "grid": "yes"})).is_err());
        for to_surface in [json!("Wall"), json!([{"body": "Body1", "face": "Nope"}]), json!([{"body": "Nope", "face": "F1"}])] {
            let g = grid(&mut s, json!({"to_surface": to_surface}));
            assert!(g["why"].is_string(), "{g}");
        }
        assert!(s.model.elements().is_empty());
    }

    /// A sweep held to its layers previews them and makes them.
    #[test]
    fn a_sweep_holds_its_layers_and_previews_them() {
        let (_dir, mut s) = opened();
        let d = s.execute("mesh.hex.detect", &json!({"body": "Body1", "size": 2.5, "layers": 3, "grid": true})).unwrap();
        let g = &d["bodies"][0]["methods"]["sweep"]["grid"];
        assert_eq!(g["layers"].as_u64(), Some(3), "{d}");
        assert_eq!(g["hexes"].as_u64(), g["quads"].as_u64().map(|q| 3 * q), "{g}");
        let made = s.execute("mesh.hex.generate", &json!({"body": "Body1", "size": 2.5, "method": "sweep", "layers": 3})).unwrap();
        assert_eq!(made["bodies"][0]["elements"], g["hexes"], "{made}");
    }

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
    pub(in crate::cmd) fn split_box(t_junction: bool) -> (crate::tests::TempDir, Session) {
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

    /// The bodies of the open design, in its order.
    pub(in crate::cmd) fn body_names(s: &mut Session) -> Vec<String> {
        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        bodies.as_array().unwrap().iter().map(|b| b["name"].as_str().unwrap().to_string()).collect()
    }

    /// `bodies` meshes two cells of a three-cell box in one undo step; the third keeps no mesh.
    #[test]
    fn hex_generate_meshes_listed_bodies_in_one_step() {
        let (_dir, mut s) = split_box(true);
        let names = body_names(&mut s);
        assert_eq!(names.len(), 3, "{names:?}");
        let listed = [names[2].clone(), names[0].clone()];
        let journal = s.journal.len();
        let r = s.execute("mesh.hex.generate", &json!({"bodies": listed, "size": 2.5})).unwrap();
        let meshed: Vec<&str> = r["bodies"].as_array().unwrap().iter().map(|b| b["body"].as_str().unwrap()).collect();
        assert_eq!(meshed, [listed[0].as_str(), listed[1].as_str()], "{r}");
        for b in &listed {
            assert!(!s.model.body_elements(b).is_empty(), "{b}");
        }
        assert!(s.model.body_elements(&names[1]).is_empty());
        assert_eq!(s.journal.len(), journal + 1, "one step");
        s.execute("edit.undo", &json!({})).unwrap();
        assert!(s.model.elements().is_empty());
    }

    /// `body` with `bodies`, an empty list, an unknown or repeated name and a list longer than
    /// the design's bodies are refused by every mesher taking them, leaving a meshed model as it was.
    #[test]
    fn bad_body_lists_change_nothing() {
        let (_dir, mut s) = split_box(true);
        let names = body_names(&mut s);
        let (a, b) = (names[0].as_str(), names[1].as_str());
        s.execute("mesh.hex.generate", &json!({"body": a, "size": 2.5})).unwrap();
        let (model, journal) = (s.model.clone(), s.journal.len());
        let mut too_many = names.clone();
        too_many.push("Extra".into());
        for p in [
            json!({"body": a, "bodies": [b]}),
            json!({"bodies": []}),
            json!({"bodies": [b, "Nope"]}),
            json!({"bodies": [b, b]}),
            json!({"bodies": too_many}),
            json!({"bodies": b}),
            json!({"bodies": [7]}),
            json!({"bodies": [b], "surface": 0}),
        ] {
            for command in ["mesh.tet.generate", "mesh.hex.generate", "mesh.hex.sweep", "mesh.hex.mapped"] {
                assert!(s.execute(command, &p).is_err(), "{command} {p}");
                assert_eq!((&s.model, s.journal.len()), (&model, journal), "{command} {p}");
            }
        }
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

    /// A 600 × 400 × 1 plate with a Ø10 hole at the origin (x −200…400), cut into the 23 blocks of an O-grid in a
    /// square of half-width 15, a wake column to x = 150 and bands to |y| = 50, seeded for `n_c` cells per quarter
    /// circle and a first cell `wall` off the hole, and meshed. Returns the session, the reply and the element count
    /// the seeds give.
    fn wake_blocks(n_c: u32, wall: f64) -> (crate::tests::TempDir, Session, Value, u64) {
        let bytes = fieldcraft_geometry::script_design(crate::sample::cylinder_wake::DESIGN).unwrap();
        let (dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        s.run_script(&crate::sample::cylinder_wake::prepare()).unwrap();
        assert_eq!(s.design.as_deref().unwrap().bodies.len(), 23);
        let bodies = s.design.as_deref().unwrap().bodies.clone();
        for p in crate::sample::cylinder_wake::seeds(&bodies, n_c, wall).unwrap() {
            s.execute("mesh.seed.edge", &p).unwrap();
        }
        let reply = s.execute("mesh.hex.blocks", &json!({"size": 8})).unwrap();
        (dir, s, reply, crate::sample::cylinder_wake::hexahedra(n_c, wall))
    }

    /// What the mesh of [`wake_blocks`] must be: one cell deep, conforming, the seeds' counts, the first cell off the
    /// hole `wall` on the x axis, and the hole's arcs divided evenly.
    fn check_wake_blocks(s: &mut Session, reply: &Value, elements: u64, n_c: u32, wall: f64) {
        assert_eq!(reply["cells"], 23, "{reply}");
        assert_eq!(reply["elements"], elements, "{reply}");
        // The diagonals meet the hole and the square's corners at 45°: sin 45° is the least scaled Jacobian.
        assert!(reply["quality"]["min_scaled_jacobian"].as_f64().unwrap() > 0.7, "{reply}");
        let d = s.execute("mesh.check.duplicates", &json!({})).unwrap();
        assert_eq!(
            d["counts"],
            json!({"coincident": 0, "cracks": 0, "duplicate_elements": 0, "free_edges": 0, "shell_free_edges": 0, "tied": 0}),
            "{d}"
        );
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

    /// Every body of a run meshes at one size: 1/25 of the bodies' joint diagonal, whatever each
    /// body's own extent.
    #[test]
    fn every_body_meshes_at_one_size() {
        let (_dir, mut s) = split_box(true);
        let r = s.execute("mesh.hex.generate", &json!({})).unwrap();
        let joint = (20.0f64 * 20.0 + 10.0 * 10.0 + 10.0 * 10.0).sqrt() * DEFAULT_RELATIVE_SIZE;
        let bodies = r["bodies"].as_array().unwrap();
        assert_eq!(bodies.len(), 3, "{r}");
        assert!(bodies.iter().all(|b| (b["size"].as_f64().unwrap() - joint).abs() < 1e-9 * joint), "{r}");
        let (lo, hi) = super::super::sizes::automatic_size(&s, "mesh.hex.generate", &json!({})).unwrap();
        assert_eq!(lo, hi);
        assert!((crate::units::to_geometry_length(lo) - joint).abs() < 1e-9 * joint, "{lo}");
    }

    /// Four cells of a split box meshed by hex every body join node for node across the faces
    /// they touch on: one conforming mesh, no coincident nodes, no cracks.
    #[test]
    fn touching_bodies_meshed_together_conform() {
        let (_dir, mut s) = split_box(false);
        let r = s.execute("mesh.hex.generate", &json!({"size": 2.5})).unwrap();
        let interfaces = r["interfaces"].as_array().unwrap();
        assert_eq!(interfaces.len(), 4, "{r}");
        assert!(interfaces.iter().all(|i| i["joined"] == "merged"), "{r}");
        assert_eq!(r["warnings"], json!([]), "{r}");
        assert_eq!(r["elements"], 128, "{r}");
        assert_eq!(r["nodes"], 9 * 5 * 5, "{r}");
        let d = s.execute("mesh.check.duplicates", &json!({})).unwrap();
        assert_eq!((d["counts"]["coincident"].as_u64(), d["counts"]["cracks"].as_u64()), (Some(0), Some(0)), "{d}");
    }

    /// A 10 × 10 × 10 block beside two cells 4 and 6 mm wide: at 2.5 mm the cells' faces on the
    /// block do not match its nodes, which the reply lists as not conforming and warns of, while
    /// the two cells join each other.
    #[test]
    fn touching_faces_that_do_not_match_are_reported() {
        let commands = json!({"commands": [
            {"command": "solid.box", "params": {"length": 20, "width": 10, "height": 10, "body_name": "Box"}},
            {"command": "solid.split_body", "params": {"body": "Box", "plane": {"origin": [10, 0, 0], "normal": [1, 0, 0]}}},
            {"command": "solid.split_body", "params": {"body": "Box (1)", "plane": {"origin": [0, 4, 0], "normal": [0, 1, 0]}}},
        ]});
        let bytes = fieldcraft_geometry::script_design(&commands.to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let r = s.execute("mesh.hex.generate", &json!({"size": 2.5})).unwrap();
        let interfaces = r["interfaces"].as_array().unwrap();
        let count = |joined: &str| interfaces.iter().filter(|i| i["joined"] == joined).count();
        assert_eq!((count("merged"), count("not conforming")), (1, 2), "{r}");
        let warnings = r["warnings"].as_array().unwrap();
        assert_eq!(warnings.len(), 2, "{r}");
        assert!(warnings.iter().all(|w| w.as_str().is_some_and(|w| w.contains("do not match") && w.contains("mesh.cells"))), "{r}");
    }

    /// Two 20 mm cubes under a 40 × 20 × 10 slab across both: at the default size the slab's long
    /// edges round to 19 against the cubes' 9 + 9 alone; assigned together they divide alike and
    /// every touching face merges.
    #[test]
    fn a_slab_across_two_cubes_takes_their_counts() {
        let commands = json!({"commands": [
            {"command": "solid.box", "params": {"length": 20, "width": 20, "height": 20, "corner": [0, 0, 0], "body_name": "Left"}},
            {"command": "solid.box", "params": {"length": 20, "width": 20, "height": 20, "corner": [20, 0, 0], "operation": "new_body", "body_name": "Right"}},
            {"command": "solid.box", "params": {"length": 40, "width": 20, "height": 10, "corner": [0, 0, 20], "operation": "new_body", "body_name": "Slab"}},
        ]});
        let bytes = fieldcraft_geometry::script_design(&commands.to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let r = s.execute("mesh.hex.generate", &json!({})).unwrap();
        let interfaces = r["interfaces"].as_array().unwrap();
        assert_eq!(interfaces.len(), 3, "{r}");
        assert!(interfaces.iter().all(|i| i["joined"] == "merged"), "{r}");
        assert_eq!(r["warnings"], json!([]), "{r}");
        assert!(r["shared_edges"].as_u64().unwrap() > 0, "{r}");
        let d = s.execute("mesh.check.duplicates", &json!({})).unwrap();
        assert_eq!((d["counts"]["coincident"].as_u64(), d["counts"]["cracks"].as_u64()), (Some(0), Some(0)), "{d}");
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

    /// #2002: a free-form face's nodes go onto its exact surface, so a hex20 mesh of a bar with a
    /// spline side holds the part's volume (it was 0.06 % short at any size, its nodes up to the
    /// chordal tolerance inside the surface).
    #[test]
    fn hex20_nodes_lie_on_a_free_form_face() {
        let (_d, mut s) = super::super::datum::tests::scripted(json!([
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Profile"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [40, 0]], "ids": ["base"]}},
            {"command": "sketch.spline.fit_point", "params": {"points": ["base.end", [50, 12], [32, 26], [10, 30]]}},
            {"command": "sketch.line", "params": {"points": [[10, 30], [0, 30], [0, 0]]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.extrude", "params": {"distance": 25, "body_name": "Bar"}}
        ]));
        let cad = s.design.as_ref().unwrap().body("Bar").unwrap().measure().unwrap().volume;
        let r = s.execute("mesh.hex.generate", &json!({"body": "Bar", "order": 2})).unwrap();
        assert!(r.get("warnings").is_none(), "{r}");
        let q = s.execute("mesh.quality", &json!({})).unwrap();
        let volume = q["volume"].as_f64().unwrap();
        assert!(((volume - cad) / cad).abs() < 1e-5, "hex20 volume {volume} against {cad}: {r}");
        assert!(q["metrics"]["scaled_jacobian"]["min"].as_f64().unwrap() > 0.5, "{q}");
    }

    /// Mapped blocks put their free-form faces' nodes on the exact surface too: a box with a
    /// spline top, cut in two, meshes in hex20 to its CAD volume with the two blocks sharing
    /// their nodes on the cut, the spline's included.
    #[test]
    fn blocks_put_free_form_nodes_on_the_surface() {
        let (_d, mut s) = super::super::datum::tests::scripted(json!([
            {"command": "sketch.create", "params": {"plane": "XZ", "name": "Profile"}},
            {"command": "sketch.line", "params": {"points": [[0, 10], [0, 0], [40, 0], [40, 10]], "ids": ["walls"]}},
            {"command": "sketch.spline.fit_point", "params": {"points": [[40, 10], [28, 16], [12, 8], [0, 10]]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.extrude", "params": {"distance": 20, "body_name": "Lid"}}
        ]));
        let cad = s.design.as_ref().unwrap().body("Lid").unwrap().measure().unwrap().volume;
        s.execute("geometry.datum", &json!({"name": "X20", "by": {"type": "offset", "plane": "yz", "offset": 20}})).unwrap();
        s.execute("geometry.partition", &json!({"name": "Cut", "datum": "X20"})).unwrap();
        let r = s.execute("mesh.hex.blocks", &json!({"order": 2, "size": 2.5})).unwrap();
        assert!(r.get("warnings").is_none(), "{r}");
        assert_eq!(r["interfaces"], 1, "{r}");
        let q = s.execute("mesh.quality", &json!({})).unwrap();
        let volume = q["volume"].as_f64().unwrap();
        assert!(((volume - cad) / cad).abs() < 1e-5, "hex20 volume {volume} against {cad}: {r}");
        assert!(q["metrics"]["scaled_jacobian"]["min"].as_f64().unwrap() > 0.5, "{q}");
        let mut at: Vec<[i64; 3]> = s.model.nodes().values().map(|n| n.xyz.map(|x| (x * 1e9).round() as i64)).collect();
        let all = at.len();
        at.sort_unstable();
        at.dedup();
        assert_eq!(at.len(), all, "coincident nodes: {r}");
    }
}
