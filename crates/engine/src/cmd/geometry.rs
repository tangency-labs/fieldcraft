use crate::schema::ProblemKind;
use std::collections::BTreeSet;
use std::sync::Arc;

use fieldcraft_geometry::tagged_mesh;
use fieldcraft_geometry::triangles;
use fieldcraft_geometry::{Design, Shape, SurfaceMesh, design_file_limit, open_geometry};
use fieldcraft_io::SourceFile;
use fieldcraft_io::roots::Access;
use fieldcraft_model::Model;
use fieldcraft_model::geometry::{Entity, GeometryRef};
use fieldcraft_model::units::{Quantity, Unit};
use serde_json::{Value, json};

use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Points lie on one circle when their distances from its centre agree to this fraction of its radius.
const ON_CIRCLE: f64 = 1e-3; // unit-factors: relative to the radius
/// Two unit axes are one direction when the square of the sine between them is below this.
const SAME_AXIS_SINE2: f64 = 1e-12; // unit-factors: the square of the sine of an angle
/// Points this close, relative to the body's size, are on one axis.
const SAME_AXIS: f64 = 1e-6; // unit-factors: relative to the body's size

pub const OPEN: CommandSpec = CommandSpec {
    id: "geometry.open",
    label: "Open Design",
    params: r#"{"path": "part.solidcraft", "model"?: "keep"} — opens a SolidCraft design (.sc, .solidcraft, .solvecraft) or imports a CAD file through SolidCraft as a base feature (STEP .step/.stp, IGES .iges/.igs, and FreeCAD .fcstd and Rhino .3dm in native builds: what SolidCraft's format table reads as B-rep) and makes its placed bodies the geometry; a triangle file is refused (geometry.import.mesh imports it as surfaces, never volume-meshed). When `path` is allowed by the session's folder roots, the file is not found on disk, and `path` matches a design copy embedded in the opened model, that embedded copy is opened instead with a warning in `warnings`. `model`: "keep" (default) keeps the mesh and every definition, so opening the same design again after an edit picks up the change and sets follow their persistent face names; "new" starts a new model with the design (no mesh, sets, materials, sections, BCs, loads or steps; the unit system stays; the model is untitled until saved, and undo restores the previous file). The reply's `related` is false when the model (before the open) refers to bodies (mesh tags, set geometry) and the design has none of them, or refers to none but has a mesh or definitions and its design (if any) shares no body with this one, and `stale` lists what no longer resolves: `mesh_bodies` (bodies the mesh is tagged with that the design lacks) `sets` (sets naming a body or face it lacks) and `seeds` (seeds on edges or faces it lacks), and `references` every definition naming a face, edge or vertex of a body the design has but not that entity ({owner, reference, why}). Such a name is first looked for again as file.open does (`renamed`, `mismatched`). `errors` lists the features that failed to rebuild with the `bodies` each may change, `surface_bodies` the bodies that are surfaces (open by design, enclosing no volume: a midsurface model for shell elements, mesh.shell, which tet and hex meshes cannot fill), and `warnings` says each in one line. `import_notes` is what the CAD reader noted, grouped by kind across the solids, in plain words and the display units: [{level: "check" (something may be missing or wrong: look before meshing) | "info" (handled: nothing to do), text, solids, details (the reader's own lines)}], the ones to check first; each text is also a warning. One undo step"#,
    form: Some(super::forms::OPEN_DESIGN),
    kind: CommandKind::Model,
    requires: &[],
    run: open,
};

pub const BODIES: CommandSpec = CommandSpec {
    id: "geometry.bodies",
    label: "Bodies",
    params: "{} — the open design's bodies: measures, persistent face names (by face index) and edges (persistent name `<face>|<face>`, `~k` when several separate the same faces, `length` along the exact curve, and `length_exact`: false where the kernel gives no curve to measure on, so the polyline's shorter length is given) and vertices (persistent name `<face>|<face>|<face>` after the faces that meet there, `~k` when several touch the same faces, and point). A body SolidCraft cannot tessellate is listed with its measures and faces, no edges or vertices, and `error` saying why; one with a face that is not valid (its edges cross) without its measures, which would be wrong",
    form: Some(&[]),
    kind: CommandKind::Model,
    requires: &[], // No design is an answer too: no bodies.
    run: bodies,
};

pub const FEATURES: CommandSpec = CommandSpec {
    id: "geometry.features",
    label: "Feature Graph",
    params: r#"{"body"?: "Base" (default: every body)} — the features of the SolidCraft timeline that built each body of the open design, in order (read-only): each feature's `id` (`F<id>` in persistent names), `name`, `type` (extrude, box, cylinder, hole, shell, fillet, combine, pattern, mirror, split, …), `operation` (new_body, join, cut, intersect), `values` (its numeric inputs evaluated: lengths in the display units, radians, counts), `placement` (a primitive's corner, base or centre), `direction` (an extrude's along the sketch normal, a cylinder's axis, a hole's drilling direction), `two_sided`, `sketch` (plane origin, axes and normal, and the profiles used: lines, arcs and circles in sketch coordinates, holes, curve ids), `transforms` (pattern and mirror copies, 4×4 row-major), `targets` and `tools`, the stored `definition`, the persistent `faces` and `edges` of the body it made, and `error` when it failed to rebuild. A partition cell is described by the body it was cut from"#,
    form: Some(super::forms::FEATURES),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: features,
};

pub const CENTRE: CommandSpec = CommandSpec {
    id: "geometry.centre",
    label: "Centre of Selection",
    params: r#"{"geometry": [{"body": "Body1", "face": "F3:hole"} | {"body", "edge"} | {"body", "vertex"}], "nodes": [labels]} — the point a reference point or datum point goes at for what is picked: a vertex's point; the mean of nodes; the centre of a hole (cylindrical faces on one axis, or circular edges on one circle: the axis point at their mid-depth, the circle's centre); otherwise the area centroid of the faces and the length centroid of the edges. Replies `point` and `from` (`vertex`, `nodes`, `circle`, `centroid`)"#,
    form: Some(super::forms::CENTRE),
    kind: CommandKind::Model,
    requires: &[],
    run: centre,
};

pub const CHECK: CommandSpec = CommandSpec {
    id: "geometry.check",
    label: "Check Geometry",
    params: r#"{"body"?: "Body1" (default: every body of the open design), "size"?: length (the target element size; default a twentieth of the smallest checked body's bounding-box diagonal), "short_edge": 0.3, "small_face": 0.1, "sliver": 0.3, "gap": 0.3 (fractions of the size, 0..=10), "parallel_angle": 10 (degrees, 0..=60), "interference"?: true} — before meshing, finds what is small or overlapping against the size (read-only): `short_edge` edges shorter than short_edge × size, `small_face` faces with area below small_face × size², `sliver_face` faces narrower (2 × area / perimeter) than sliver × size, and `near_faces` pairs of faces within parallel_angle of parallel that are closer than gap × size without touching (a gap between bodies or cells, an overlap, or a wall thinner than the gap; faces within twice the tessellation tolerance touch), and, with `interference` and two or more bodies, `interference` pairs of solid bodies whose overlap is thicker than a skin of the kernel's tolerance (bodies that only touch are not listed; the smaller body is `body`; a pair the kernel cannot intersect is listed in `unchecked`, and `stopped` is set when the cap of 1000 pairs is reached). Replies `size`, `counts` per kind, `summary`, and `findings` (by kind, worst first, at most 1000; `truncated` says when more were found), each with `kind`, `body`, `edge`, `faces` (persistent names; near faces: the second on `other_body`), `value` (a length; an area for `small_face`; a volume for `interference`), `limit`, `share` (the overlap's part of the smaller body, for `interference`) and `at` (a point on it), and `warnings` for what the check could not do. `mark` (default true): the viewport and pictures mark the findings in the marker colour (their faces, short edges and overlap edges as lines, and a dot at each `at`) until the design changes or a check with `mark: false` or nothing found"#,
    form: Some(super::forms::GEOMETRY_CHECK),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: check,
};

pub const TESSELLATE: CommandSpec = CommandSpec {
    id: "geometry.tessellate",
    label: "Tessellate Body",
    params: r#"{"body": "Body1", "tolerance"?: 0.05 (default 1e-3 of the body's bounding-box diagonal)} — triangulates the body's boundary within the chordal tolerance; reports triangles per face"#,
    form: Some(super::forms::TESSELLATE),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: tessellate,
};

pub const IMPORT_MESH: CommandSpec = CommandSpec {
    id: "geometry.import.mesh",
    label: "Import Triangle Mesh",
    params: r#"{"path": "part.stl", "unit"?: "in"} — adds a triangle file as surfaces, for display, reference and fluid obstacles (they are never volume-meshed: mesh the CAD file instead): each build item of a 3MF package, whose triangles keep their B-rep face tags (docs/formats/tagged-mesh.md), or each mesh of an STL, OBJ, PLY or glTF file (one face each). When `path` is allowed by the session's folder roots, the file is not found on disk, and `path` matches a mesh copy embedded in the opened model, that embedded copy is opened instead with a warning in `warnings`. `unit` (a length unit of the form's list: micrometres, millimetres, centimetres, metres, inches or feet, by symbol such as µm, in or m; default millimetres) is the unit of a file that states none (STL, OBJ, PLY, a 3MF without one) and is kept with the model, so opening it again reads the file alike; a 3MF that states its unit, and glTF (metres by its specification), are read in their own, and a `unit` for them is an error. An STL is binary of exactly 84 + 50·n bytes for its header's n triangles, or ASCII; every coordinate must be a finite number. Replies the `surfaces` added, the `unit` read in and the bounding box's `size` in the display units (what shows a wrong unit), and passes on what the reader said that left nothing out; a reader that left geometry out (an OBJ line, a PLY face, a glTF part or placement past its caps) refuses the file"#,
    form: Some(super::forms::IMPORT_MESH),
    kind: CommandKind::Model,
    requires: &[],
    run: import_mesh,
};

fn open(s: &mut Session, p: &Value) -> Result<Value> {
    let new_model = match p.get("model") {
        None | Some(Value::Null) => false,
        Some(v) => match v.as_str() {
            Some("keep") => false,
            Some("new") => true,
            _ => return Err(EngineError::Params(r#"`model` must be "keep" or "new""#.into())),
        },
    };
    let path = super::typed_path::resolve(super::path_param(p, "path")?);
    let path = path.as_str();
    // A symlink's name selects the reader, including when the saved model reopens its source.
    let mut fallback_warning = None;
    let checked = s.checked_path(path, Access::Read)?;
    let bytes = match super::file::read_file(&checked, design_file_limit(path) as u64) {
        Ok(b) => b,
        Err(e @ EngineError::File(fieldcraft_io::Error::Io(_))) if super::typed_path::is_not_found(std::path::Path::new(&checked)) => {
            match s.embedded_design_bytes(path) {
                Some(copy) => {
                    fallback_warning = Some(format!("design `{path}` was not found ({e}); the copy embedded in the model was opened instead"));
                    copy.to_vec()
                }
                None => return Err(e),
            }
        }
        Err(e) => return Err(e),
    };
    let source = SourceFile::of(super::file::absolute(path), &bytes)?;
    let (opened, import_notes) = open_geometry(path, &bytes)?;
    // The model's partitions cut the design again (a new model has none), and its names are
    // brought to the design's (#605).
    let (design, names) = if new_model {
        (opened, super::names::Report::default())
    } else {
        let cut = super::datum::partitioned(&opened, &s.model)?;
        super::names::reconcile(&mut s.model, None, &opened, cut)?
    };
    let mut fit = fit(s, &design);
    let surface_bodies: Vec<String> = design.bodies.iter().filter(|b| super::hex::is_surface_body(b)).map(|b| b.name.clone()).collect();
    if new_model {
        let mut model = Model::default();
        model.set_display_units(s.model.display_units().cloned());
        s.model = model;
        s.surfaces.clear();
        s.sources.meshes.clear();
        s.results_view = None;
        // A new model is untitled: saving asks for a file instead of overwriting the old model's
        // (undo brings the old file back with the old model).
        s.set_document(Default::default());
        fit.mesh_bodies.clear();
        fit.sets.clear();
        fit.seeds.clear();
    }
    // What the reader noted, in plain words and the display units: each also a warning.
    let notes = import_notes.explain(s.units());
    let mut warnings: Vec<String> = notes
        .iter()
        .map(|n| n.text.clone())
        .chain(import_notes.warnings)
        .chain(fallback_warning)
        .chain(design.errors.iter().map(|e| e.warning()))
        .chain(names.warnings())
        // One a midsurface made is the person's own asking.
        .chain(surface_bodies.iter().filter(|b| !design.midsurfaces().iter().any(|m| m.body == **b)).map(|b| surface_body_note(b)))
        .collect();
    if let Err(e) = super::instances::sync_model_instances(&mut s.model, &design, true) {
        let _ = s.model.set_instances(Vec::new());
        warnings.push(format!("the design's instances could not be synced ({e})"));
    }
    let out = json!({
        "name": design.name,
        "bodies": design.bodies.iter().map(|b| b.name.as_str()).collect::<Vec<_>>(),
        "errors": design.errors.iter().map(|e| json!({"feature": e.feature, "message": e.message, "bodies": e.bodies})).collect::<Vec<_>>(),
        // Shown with the open: a body that differs from the design is never silent.
        // So is a definition whose name the design no longer has, or one it now names otherwise.
        "warnings": warnings,
        "surface_bodies": surface_bodies,
        "import_notes": notes,
        "model": if new_model { "new" } else { "kept" },
        "related": fit.related,
        "renamed": names.json()["renamed"],
        "mismatched": names.json()["mismatched"],
        "stale": stale_json(&fit, &names),
    });
    // Another design file (or a new model) is another document; the same file opened again after
    // an edit is the same one.
    if new_model || s.sources.design.as_ref().is_none_or(|d| d.path() != source.path()) {
        s.mark_opened();
    }
    s.design = Some(Arc::new(design));
    s.sources.design = Some(source);
    Ok(out)
}

/// What opening a surface body means for meshing: it is open by design, not broken.
fn surface_body_note(body: &str) -> String {
    format!(
        "body `{body}` is a surface body: open by design, it encloses no volume. Mesh its faces with shell elements (mesh.shell); tet and hex meshes fill a closed solid only"
    )
}

/// How the model's geometry references fit a design about to become the geometry.
struct Fit {
    /// Whether the design (or an imported surface) has a body the model refers to; for a model
    /// that refers to none, whether it is empty or its previous design shares a body with this
    /// one. `false` means the model is of another part.
    related: bool,
    /// Bodies the mesh is tagged with that neither the design nor a surface has.
    mesh_bodies: Vec<String>,
    /// Sets naming a body or a face that is not there.
    sets: Vec<String>,
    /// Seeds on an edge or a face the design lacks.
    seeds: Vec<String>,
}

/// The `stale` object of geometry.open and file.open: what of the model the design does not have.
fn stale_json(fit: &Fit, names: &super::names::Report) -> Value {
    json!({"mesh_bodies": fit.mesh_bodies, "sets": fit.sets, "seeds": fit.seeds, "references": names.json()["references"]})
}

/// file.open's `stale` (see [`stale_json`]), for the session it opened.
pub(super) fn opened_stale(s: &Session, names: &super::names::Report) -> Value {
    match s.design.as_deref() {
        Some(design) => stale_json(&fit(s, design), names),
        None => stale_json(&Fit { related: true, mesh_bodies: Vec::new(), sets: Vec::new(), seeds: Vec::new() }, names),
    }
}

fn fit(s: &Session, design: &Design) -> Fit {
    // A sketch's line members are tagged on a body named after it (mesh.line.generate).
    let sketches = super::names::SketchNames::new(design);
    let has = |body: &str| design.body(body).is_some() || s.surfaces.iter().any(|t| t.name == body) || sketches.has(body);
    let resolves = |r: &GeometryRef| match (&r.entity, design.body(&r.body)) {
        (Entity::Face(face), Some(b)) => b.faces().iter().any(|f| &f.name == face),
        _ => sketches.resolves(r).unwrap_or_else(|| has(&r.body)),
    };
    let tagged: BTreeSet<&str> = s.model.classification().entities().iter().map(|r| r.body.as_str()).collect();
    let mut referenced = tagged.clone();
    referenced.extend(s.model.sets().values().flat_map(|set| set.geometry.iter().map(|r| r.body.as_str())));
    // A model that refers to no body (a sample's or an imported deck's untagged mesh, label sets,
    // definitions alone) is of the same part only when it has nothing to lose, or when the design
    // it was built on (before this open) shares a body with this one.
    let related = if referenced.is_empty() {
        let empty = s.model.elements().is_empty() && s.model.nodes().is_empty() && s.model.definition_counts().iter().all(|(_, n)| *n == 0);
        empty || s.design.as_deref().is_some_and(|before| before.bodies.iter().any(|b| has(&b.name)))
    } else {
        referenced.iter().any(|b| has(b))
    };
    Fit {
        related,
        mesh_bodies: tagged.into_iter().filter(|b| !has(b)).map(str::to_string).collect(),
        sets: s.model.sets().iter().filter(|(_, set)| !set.geometry.iter().all(resolves)).map(|(n, _)| n.clone()).collect(),
        seeds: s
            .model
            .seeds()
            .iter()
            .filter(|seed| !super::seeds::resolves(design, &seed.on).unwrap_or(false))
            .map(|seed| seed.on.to_string())
            .collect(),
    }
}

fn bodies(s: &mut Session, _: &Value) -> Result<Value> {
    let Some(design) = &s.design else { return Ok(json!([])) };
    let mut by_body: std::collections::HashMap<&str, &fieldcraft_model::PartInstance> = std::collections::HashMap::new();
    for inst in design.instances() {
        for name in &inst.bodies {
            by_body.insert(name.as_str(), inst);
        }
    }
    let mut out = Vec::with_capacity(design.bodies.len());
    for b in &design.bodies {
        let m = b.measure()?;
        let mut body = json!({
            "name": b.name,
            "volume": m.volume,
            "area": m.area,
            "centroid": m.centroid,
            "bbox": [m.bbox_min, m.bbox_max],
            "faces": b.faces().iter().map(|f| json!({"name": f.name, "exact": f.exact})).collect::<Vec<_>>(),
        });
        let inst = by_body.get(b.name.as_str()).copied().or_else(|| design.source_of(&b.name).and_then(|src| by_body.get(src).copied()));
        if let Some(inst) = inst {
            body["instance"] = json!({"id": inst.id, "name": inst.name, "path": inst.path, "component": inst.component});
        }
        // Edges and vertices are placed on a tessellation: a body SolidCraft cannot tessellate
        // is still listed, with why, so one such part does not hide the rest of an assembly.
        match b.edges_and_vertices() {
            Ok((edges, vertices)) => {
                body["edges"] = edges.iter().map(|e| json!({"name": e.name, "length": e.length, "length_exact": e.length_exact})).collect();
                body["vertices"] = vertices.iter().map(|v| json!({"name": v.name, "point": v.point})).collect();
            }
            Err(e) => {
                body["edges"] = json!([]);
                body["vertices"] = json!([]);
                // A face that is not valid (its edges cross): the kernel's measures of the body
                // are not to be trusted either, so they are left out (#1514).
                if matches!(e, fieldcraft_geometry::Error::InvalidFace(_))
                    && let Some(o) = body.as_object_mut()
                {
                    for key in ["volume", "area", "centroid", "bbox"] {
                        o.remove(key);
                    }
                }
                body["error"] = json!(e.to_string());
            }
        }
        out.push(body);
    }
    Ok(Value::Array(out))
}

fn features(s: &mut Session, p: &Value) -> Result<Value> {
    let body = match p.get("body") {
        None | Some(Value::Null) => None,
        Some(v) => Some(v.as_str().ok_or_else(|| EngineError::param("body", ProblemKind::NotAName))?),
    };
    let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a design first".into()))?;
    let mut graph = design.features(body)?;
    // Its lengths keyed by the feature's own labels, so shown here rather than by the reply
    // table: the design's millimetres in the display system.
    let (display, mm) = (s.units(), crate::units::geometry());
    let show = |q: Quantity, v: f64| mm.to_si(q, v).and_then(|si| display.express(q, si)).unwrap_or(f64::NAN);
    for b in &mut graph {
        b.convert(&|v| show(Quantity::Length, v), &|v| show(Quantity::Area, v));
    }
    Ok(json!({"bodies": graph, "units": {"length": display.symbol(Quantity::Length), "area": display.symbol(Quantity::Area)}}))
}

/// Most geometry items and nodes `geometry.centre` takes.
const MAX_CENTRE_ITEMS: usize = 10_000;

fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale3(a: [f64; 3], k: f64) -> [f64; 3] {
    a.map(|v| v * k)
}

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// The centre of the circle through three points, `None` when they lie on a line.
fn circumcentre(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> Option<[f64; 3]> {
    let (u, v) = (sub3(b, a), sub3(c, a));
    let n = cross3(u, v);
    let nn = dot3(n, n);
    if !(nn > 1e-24 * dot3(u, u) * dot3(v, v)) {
        return None;
    }
    let k = add3(scale3(cross3(n, u), dot3(v, v)), scale3(cross3(v, n), dot3(u, u)));
    Some(add3(a, scale3(k, 0.5 / nn)))
}

/// The centre of an edge's polyline when it is an arc or circle (every point at one distance
/// from it, within a thousandth), else `None`.
fn circle_centre(points: &[[f64; 3]]) -> Option<[f64; 3]> {
    let n = points.len();
    if n < 3 {
        return None;
    }
    let closed = points.first().zip(points.last()).is_some_and(|(a, b)| dot3(sub3(*a, *b), sub3(*a, *b)) < 1e-18);
    let pick = |f: f64| points.get(((n - 1) as f64 * f).round() as usize).copied();
    let (a, b, c) = if closed { (pick(0.0)?, pick(1.0 / 3.0)?, pick(2.0 / 3.0)?) } else { (pick(0.0)?, pick(0.5)?, pick(1.0)?) };
    let centre = circumcentre(a, b, c)?;
    let r = dot3(sub3(a, centre), sub3(a, centre)).sqrt();
    let on = points.iter().all(|p| (dot3(sub3(*p, centre), sub3(*p, centre)).sqrt() - r).abs() <= ON_CIRCLE * r);
    on.then_some(centre)
}

/// The length-weighted centre of a polyline and its length.
fn polyline_centroid(points: &[[f64; 3]]) -> ([f64; 3], f64) {
    let (mut sum, mut length) = ([0.0; 3], 0.0);
    for w in points.windows(2) {
        let l = dot3(sub3(w[1], w[0]), sub3(w[1], w[0])).sqrt();
        sum = add3(sum, scale3(add3(w[0], w[1]), 0.5 * l));
        length += l;
    }
    (if length > 0.0 { scale3(sum, 1.0 / length) } else { points.first().copied().unwrap_or_default() }, length)
}

fn centre(s: &mut Session, p: &Value) -> Result<Value> {
    let geometry: Vec<GeometryRef> = super::opt(p, "geometry")?.unwrap_or_default();
    let nodes: Vec<u32> = super::opt(p, "nodes")?.unwrap_or_default();
    if geometry.len() + nodes.len() > MAX_CENTRE_ITEMS {
        return Err(EngineError::Params(format!("geometry.centre takes at most {MAX_CENTRE_ITEMS} items")));
    }
    if geometry.is_empty() && nodes.is_empty() {
        return Err(EngineError::Params("give one of `geometry` or `nodes`: what to find the centre of".into()));
    }
    if !geometry.is_empty() && !nodes.is_empty() {
        return Err(EngineError::Params("give either `geometry` or `nodes`, not both".into()));
    }
    if !nodes.is_empty() {
        let mut sum = [0.0; 3];
        for n in &nodes {
            let node = s.model.node(*n).ok_or_else(|| EngineError::Params(format!("no node {n}")))?;
            sum = add3(sum, node.xyz);
        }
        return Ok(json!({"point": scale3(sum, 1.0 / nodes.len() as f64), "from": "nodes"}));
    }
    let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a design first".into()))?;
    let shape = |b: &str| design.body(b).ok_or_else(|| EngineError::Params(format!("the design has no body `{b}`")));
    if let [g] = geometry.as_slice()
        && let Entity::Vertex(v) = &g.entity
    {
        let vertex = shape(&g.body)?.vertices()?.into_iter().find(|x| &x.name == v);
        let vertex = vertex.ok_or_else(|| EngineError::Params(format!("body `{}` has no vertex `{v}`", g.body)))?;
        return Ok(json!({"point": vertex.point, "from": "vertex"}));
    }
    // Hole centres: every face a cylinder about one axis, or every edge an arc of one circle.
    let mut circles: Vec<[f64; 3]> = Vec::new();
    let mut axis: Option<([f64; 3], [f64; 3])> = None;
    let mut round = true;
    // Centroids, weighted by area (faces) or length (edges).
    let (mut faces_sum, mut faces_area, mut edges_sum, mut edges_length) = ([0.0; 3], 0.0, [0.0; 3], 0.0);
    for g in &geometry {
        let body = shape(&g.body)?;
        match &g.entity {
            Entity::Face(f) => {
                let i = body.face_index(f).ok_or_else(|| EngineError::Params(format!("body `{}` has no face `{f}`", g.body)))?;
                let c = body.face_centre(f)?;
                let mesh = body.tessellate((body.size()? * fieldcraft_geometry::EDGE_TOLERANCE).max(1e-4))?;
                let area: f64 = mesh
                    .triangles
                    .iter()
                    .zip(&mesh.tri_face)
                    .filter(|(_, t)| **t == i)
                    .filter_map(|(t, _)| {
                        let q = |k: usize| mesh.positions.get(t[k] as usize).copied();
                        let (a, b, c) = (q(0)?, q(1)?, q(2)?);
                        let n = cross3(sub3(b, a), sub3(c, a));
                        Some(0.5 * dot3(n, n).sqrt())
                    })
                    .sum();
                faces_sum = add3(faces_sum, scale3(c, area));
                faces_area += area;
                match body.face_surfaces()?.get(i as usize).copied().flatten() {
                    Some(fieldcraft_geometry::FaceSurface::Cylinder { origin, axis: d, .. }) => {
                        let len = dot3(d, d).sqrt();
                        let d = scale3(d, 1.0 / len.max(1e-300));
                        // The axis point at the face's mid-depth: halfway between its extremes
                        // along the axis, which its rims' nodes (on the exact edges) reach
                        // whatever the triangulation. The area centroid's foot is mid-depth only
                        // for a symmetric triangulation.
                        let along = mesh
                            .triangles
                            .iter()
                            .zip(&mesh.tri_face)
                            .filter(|(_, t)| **t == i)
                            .flat_map(|(t, _)| t.iter().filter_map(|&v| mesh.positions.get(v as usize)))
                            .map(|p| dot3(sub3(*p, origin), d))
                            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), t| (lo.min(t), hi.max(t)));
                        let mid = if along.0 <= along.1 { 0.5 * (along.0 + along.1) } else { dot3(sub3(c, origin), d) };
                        let foot = add3(origin, scale3(d, mid));
                        let same = axis.is_none_or(|(o, a)| {
                            let off = sub3(foot, o);
                            let across = sub3(off, scale3(a, dot3(off, a)));
                            dot3(cross3(a, d), cross3(a, d)) < SAME_AXIS_SINE2
                                && dot3(across, across).sqrt() <= SAME_AXIS * body.size().unwrap_or(1.0).max(crate::units::min_length())
                        });
                        round &= same;
                        axis.get_or_insert((foot, d));
                        circles.push(foot);
                    }
                    _ => round = false,
                }
            }
            Entity::Edge(e) => {
                let edges = body.edges()?;
                let edge = edges.iter().find(|x| &x.name == e).ok_or_else(|| EngineError::Params(format!("body `{}` has no edge `{e}`", g.body)))?;
                let (c, l) = polyline_centroid(&edge.points);
                edges_sum = add3(edges_sum, scale3(c, l));
                edges_length += l;
                match circle_centre(&edge.points) {
                    Some(c) => circles.push(c),
                    None => round = false,
                }
            }
            Entity::Vertex(_) | Entity::Body => {
                return Err(EngineError::Params("geometry.centre takes one vertex, or faces and edges".into()));
            }
        }
    }
    // Arcs of one circle share a centre; faces of one axis were checked as they came.
    let spread = circles.iter().map(|c| circles.first().map_or(0.0, |f| dot3(sub3(*c, *f), sub3(*c, *f)).sqrt())).fold(0.0f64, f64::max);
    let size = geometry.first().and_then(|g| design.body(&g.body)).and_then(|b| b.size().ok()).unwrap_or(1.0).max(crate::units::min_length());
    let edges_only = geometry.iter().all(|g| matches!(g.entity, Entity::Edge(_)));
    if round && !circles.is_empty() && (!edges_only || spread <= SAME_AXIS * size) {
        let point = match axis {
            // Cylinder faces: the axis point at the mean of their centres' feet.
            Some((_, d)) => {
                let mean = scale3(circles.iter().fold([0.0; 3], |a, c| add3(a, *c)), 1.0 / circles.len() as f64);
                let o = circles.first().copied().unwrap_or(mean);
                add3(o, scale3(d, dot3(sub3(mean, o), d)))
            }
            None => circles.first().copied().unwrap_or_default(),
        };
        return Ok(json!({"point": point, "from": "circle"}));
    }
    let point = if faces_area > 0.0 {
        scale3(faces_sum, 1.0 / faces_area)
    } else if edges_length > 0.0 {
        scale3(edges_sum, 1.0 / edges_length)
    } else {
        return Err(EngineError::Params("what is picked has no area or length to find a centre of".into()));
    };
    if !point.iter().all(|v| v.is_finite()) {
        return Err(EngineError::Params("the centre is not a finite point".into()));
    }
    Ok(json!({"point": point, "from": "centroid"}))
}

fn body<'a>(s: &'a Session, p: &Value) -> Result<&'a Shape> {
    let name = p.get("body").and_then(Value::as_str).ok_or_else(|| EngineError::param("body", ProblemKind::NotAName))?;
    s.design.as_deref().and_then(|d| d.body(name)).ok_or_else(|| EngineError::Params(format!("no body `{name}` (open a design first)")))
}

/// The body named by `body`, tessellated within `tolerance` (by default
/// [`fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE`] of its bounding-box diagonal, as the meshers).
pub(crate) fn body_mesh<'a>(s: &'a Session, p: &Value) -> Result<(&'a Shape, SurfaceMesh)> {
    let shape = body(s, p)?;
    let tolerance = match p.get("tolerance").filter(|v| !v.is_null()) {
        Some(v) => v.as_f64().ok_or_else(|| EngineError::param("tolerance", ProblemKind::NotANumber))?,
        None => fieldcraft_mesh::DEFAULT_RELATIVE_TOLERANCE * shape.size()?,
    };
    Ok((shape, shape.tessellate(tolerance)?))
}

/// Most findings `geometry.check` lists.
const MAX_FINDINGS: usize = 1000;

fn check(s: &mut Session, p: &Value) -> Result<Value> {
    use fieldcraft_geometry::check::{self, CheckOptions, Kind};
    let shapes: Vec<&Shape> = match p.get("body") {
        Some(_) => vec![body(s, p)?],
        None => s.design.as_deref().map(|d| d.bodies.iter().collect()).unwrap_or_default(),
    };
    if shapes.is_empty() {
        return Err(EngineError::Params("the design has no bodies to check".into()));
    }
    let size = match p.get("size") {
        Some(v) => v.as_f64().filter(|x| *x > 0.0 && x.is_finite()).ok_or_else(|| EngineError::param("size", ProblemKind::NotPositive))?,
        None => {
            let mut smallest = f64::INFINITY;
            for b in &shapes {
                smallest = smallest.min(b.size()?);
            }
            smallest / 20.0
        }
    };
    let fraction = |key: &str, default: f64| super::mesh::number_in(p, key, default, 0.0..=10.0);
    let defaults = CheckOptions::new(size);
    let options = CheckOptions {
        size,
        short_edge: fraction("short_edge", defaults.short_edge)?,
        small_face: fraction("small_face", defaults.small_face)?,
        sliver: fraction("sliver", defaults.sliver)?,
        gap: fraction("gap", defaults.gap)?,
        parallel_angle: super::mesh::number_in(p, "parallel_angle", defaults.parallel_angle.to_degrees(), 0.0..=60.0)?.to_radians(),
    };
    let mark = match p.get("mark") {
        None => true,
        Some(v) => v.as_bool().ok_or_else(|| EngineError::Params("`mark` must be true or false".into()))?,
    };
    let interference = match p.get("interference") {
        None => true,
        Some(v) => v.as_bool().ok_or_else(|| EngineError::Params("`interference` must be true or false".into()))?,
    };
    let mut findings = check::check(&shapes, &options)?;
    let overlaps = if interference && shapes.len() > 1 { check::interference(&shapes)? } else { check::Interference::default() };
    findings.extend(overlaps.findings);
    s.geometry_marks = s.design.as_ref().filter(|_| mark && !findings.is_empty()).map(|design| {
        let marks = findings
            .iter()
            .map(|f| {
                // A near pair's second face lies on the other body.
                let on = |k: usize| if k == 1 { f.other_body.clone().unwrap_or_else(|| f.body.clone()) } else { f.body.clone() };
                // A short edge is drawn itself: its faces can be large.
                let faces = if f.kind == Kind::ShortEdge {
                    Vec::new()
                } else if f.kind == Kind::NearFaces {
                    f.face_indices.iter().enumerate().map(|(k, &i)| (on(k), i)).collect()
                } else if f.kind == Kind::Interference {
                    f.mark_faces.clone()
                } else {
                    f.face_indices.iter().map(|&i| (f.body.clone(), i)).collect()
                };
                let small =
                    matches!(f.kind, Kind::SmallFace | Kind::SliverFace).then(|| f.faces.first().map(|n| (f.body.clone(), n.clone()))).flatten();
                crate::view::GeometryMark { faces, path: f.path.clone(), polylines: f.polylines.clone(), at: f.at, small }
            })
            .collect();
        Arc::new(crate::view::GeometryMarks { design: Arc::downgrade(design), marks })
    });
    let counts: serde_json::Map<String, Value> =
        Kind::ALL.iter().map(|k| (k.name().to_string(), json!(findings.iter().filter(|f| f.kind == *k).count()))).collect();
    let mut warnings = overlaps.warnings;
    if let Some((checked, candidates)) = overlaps.stopped {
        warnings.push(format!(
            "checked {checked} of {candidates} pairs of bodies close enough to overlap (the cap); check fewer bodies, or set `interference` to false"
        ));
    }
    if !overlaps.unchecked.is_empty() {
        let n = overlaps.unchecked.len();
        warnings.push(format!("{n} pair{} of bodies could not be checked for overlap (listed in `unchecked`)", if n == 1 { "" } else { "s" }));
    }
    let shown = crate::units::shown_length(s, size);
    let summary = if findings.is_empty() {
        format!("nothing small against size {shown}")
    } else {
        let parts: Vec<String> = Kind::ALL
            .iter()
            .filter_map(|k| {
                let n = findings.iter().filter(|f| f.kind == *k).count();
                (n > 0).then(|| format!("{n} {}", k.name().replace('_', " ")))
            })
            .collect();
        format!("{} against size {shown}", parts.join(", "))
    };
    let summary = if warnings.is_empty() { summary } else { format!("{summary}; {}", warnings.join("; ")) };
    let listed: Vec<Value> = findings
        .iter()
        .take(MAX_FINDINGS)
        .map(|f| {
            let mut item = json!({
                "kind": f.kind.name(),
                "body": f.body,
                "edge": f.edge,
                "faces": f.faces,
                "other_body": f.other_body,
                "value": f.value,
                "limit": f.limit,
                "at": f.at,
            });
            if let Some(share) = f.share {
                item["share"] = json!(share);
            }
            item
        })
        .collect();
    let mut out = json!({
        "size": size,
        "counts": counts,
        "summary": summary,
        "findings": listed,
        "truncated": findings.len() > MAX_FINDINGS,
    });
    if !overlaps.unchecked.is_empty() {
        out["unchecked"] = overlaps.unchecked.iter().map(|u| json!({"body": u.body, "other_body": u.other_body, "reason": u.reason})).collect();
    }
    if overlaps.stopped.is_some() {
        out["stopped"] = json!(true);
    }
    if !warnings.is_empty() {
        out["warnings"] = json!(warnings);
    }
    Ok(out)
}

fn tessellate(s: &mut Session, p: &Value) -> Result<Value> {
    let (shape, mesh) = body_mesh(s, p)?;
    let mut per_face = vec![0usize; shape.faces().len()];
    for &f in &mesh.tri_face {
        if let Some(n) = per_face.get_mut(f as usize) {
            *n += 1;
        }
    }
    let faces: Vec<Value> = shape.faces().iter().zip(per_face).map(|(f, n)| json!({"name": f.name, "triangles": n})).collect();
    Ok(json!({"body": shape.name, "vertices": mesh.positions.len(), "triangles": mesh.triangles.len(), "faces": faces}))
}

fn import_mesh(s: &mut Session, p: &Value) -> Result<Value> {
    let raw_path = super::typed_path::resolve(super::path_param(p, "path")?);
    if s.sources.meshes.len() >= fieldcraft_io::MAX_MESH_SOURCES {
        return Err(EngineError::Params(format!("a model imports at most {} meshes", fieldcraft_io::MAX_MESH_SOURCES)));
    }
    let unit = match super::opt::<String>(p, "unit")? {
        None => None,
        Some(symbol) => {
            let unit = Unit::parse(&symbol).map_err(|e| EngineError::invalid("unit", e.to_string()))?;
            triangles::mm_per(&unit)?;
            Some(unit)
        }
    };
    let mut fallback_warning = None;
    let checked = s.checked_path(&raw_path, Access::Read)?;
    let (path, bytes) = match super::file::read_file(&checked, tagged_mesh::MAX_FILE_BYTES as u64) {
        Ok(b) => (checked, b),
        Err(e @ EngineError::File(fieldcraft_io::Error::Io(_))) if super::typed_path::is_not_found(std::path::Path::new(&checked)) => {
            match s.embedded_mesh_bytes(&raw_path) {
                Some(copy) => {
                    fallback_warning = Some(format!("mesh `{raw_path}` was not found ({e}); the copy embedded in the model was opened instead"));
                    (raw_path, copy.to_vec())
                }
                None => return Err(e),
            }
        }
        Err(e) => return Err(e),
    };
    let source = SourceFile::of(super::file::absolute(&path), &bytes)?.with_unit(unit.as_ref().map(|u| u.symbol().to_string()))?;
    let triangles::Read { surfaces, mut warnings } = triangles::read_surfaces(&path, &bytes, unit.as_ref())?;
    if let Some(w) = fallback_warning {
        warnings.insert(0, w);
    }
    // The unit read in and the size it gives, in the display units: what shows a wrong unit.
    let used = unit.as_ref().map_or("mm", Unit::symbol).to_string();
    let size = extent(&surfaces);
    let first = s.surfaces.len();
    let added: Vec<Value> = surfaces
        .iter()
        .enumerate()
        .map(|(k, t)| json!({"index": first + k, "name": t.name, "vertices": t.mesh.positions.len(), "triangles": t.mesh.triangles.len(), "faces": t.faces}))
        .collect();
    s.surfaces.extend(surfaces.into_iter().map(Arc::new));
    s.sources.meshes.push(source);
    // The model's stitches of surfaces by these names apply to them too.
    let (_, failed) = super::stitch::restitch(s);
    let mut reply = json!({"path": path, "surfaces": added, "unit": used, "size": size});
    warnings.extend(failed.into_iter().filter(|(_, why)| !why.starts_with("no surface")).map(|(n, why)| format!("stitch `{n}`: {why}")));
    if !warnings.is_empty()
        && let Some(o) = reply.as_object_mut()
    {
        o.insert("warnings".into(), json!(warnings));
    }
    Ok(reply)
}

/// The bounding box's sides of `surfaces`, in millimetres.
fn extent(surfaces: &[fieldcraft_geometry::tagged_mesh::TaggedSurface]) -> [f64; 3] {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in surfaces.iter().flat_map(|t| &t.mesh.positions) {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    std::array::from_fn(|k| (hi[k] - lo[k]).max(0.0))
}

#[cfg(test)]
pub(crate) mod tests {
    use std::io::{Cursor, Write};

    use super::*;

    /// A session with the design the SolidCraft `commands` build open.
    pub(crate) fn design(commands: Value) -> (crate::tests::TempDir, Session) {
        let bytes = fieldcraft_geometry::script_design(&json!({"commands": commands}).to_string()).unwrap();
        let (dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        (dir, s)
    }

    /// A design of surface bodies only (an open cylinder and a flat patch, a midsurface model)
    /// says so on opening, and that shell elements mesh it; a solid says nothing of the kind.
    #[test]
    fn opening_surface_bodies_says_they_are_open_by_design() {
        let commands = json!([
            {"command": "sketch.create", "params": {"plane": "XY"}},
            {"command": "sketch.circle.center", "params": {"center": [0, 0], "radius": 100}},
            {"command": "sketch.finish", "params": {}},
            {"command": "surface.extrude", "params": {"distance": "300 mm"}},
            {"command": "sketch.create", "params": {"plane": "XY"}},
            {"command": "sketch.rectangle.two_point", "params": {"p0": [-150, -150], "p1": [150, 150]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "surface.patch", "params": {}},
        ]);
        let bytes = fieldcraft_geometry::script_design(&commands.to_string()).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        let r = s.execute("geometry.open", &json!({"path": path})).unwrap();
        assert_eq!(r["surface_bodies"], r["bodies"], "{r}");
        let notes: Vec<&str> = r["warnings"].as_array().unwrap().iter().filter_map(Value::as_str).filter(|w| w.contains("surface body")).collect();
        assert_eq!(notes.len(), 2, "{r}");
        assert!(notes.iter().all(|w| w.contains("open by design") && w.contains("no volume") && w.contains("mesh.shell")), "{notes:?}");
        let (_dir, path) = crate::tests::sample_design_file(&fieldcraft_geometry::sample::Plate::default());
        let r = Session::default().execute("geometry.open", &json!({"path": path})).unwrap();
        assert_eq!(r["surface_bodies"], json!([]), "{r}");
    }

    fn kinds(r: &Value) -> Vec<&str> {
        r["findings"].as_array().unwrap().iter().map(|f| f["kind"].as_str().unwrap()).collect()
    }

    /// A STEP file of two bodies: a round rod (radius 5 mm, 10 mm long) and a flat sheet whose
    /// outline crosses itself, which SolidCraft refuses to tessellate.
    const ROD_AND_CROSSED_SHEET: &str = r#"ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('a rod, and a flat sheet whose outline crosses itself'),'2;1');
FILE_NAME('rod-and-sheet.step','2026-11-30T00:00:00',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));
ENDSEC;
DATA;
#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=CARTESIAN_POINT('',(0.,0.,10.));
#6=AXIS2_PLACEMENT_3D('',#5,#2,#3);
#7=CIRCLE('',#4,5.);
#8=CIRCLE('',#6,5.);
#9=CARTESIAN_POINT('',(5.,0.,0.));
#10=CARTESIAN_POINT('',(5.,0.,10.));
#11=VERTEX_POINT('',#9);
#12=VERTEX_POINT('',#10);
#13=EDGE_CURVE('',#11,#11,#7,.T.);
#14=EDGE_CURVE('',#12,#12,#8,.T.);
#15=DIRECTION('',(0.,0.,1.));
#16=VECTOR('',#15,1.);
#17=LINE('',#9,#16);
#18=EDGE_CURVE('',#11,#12,#17,.T.);
#20=ORIENTED_EDGE('',*,*,#13,.T.);
#21=ORIENTED_EDGE('',*,*,#18,.T.);
#22=ORIENTED_EDGE('',*,*,#14,.F.);
#23=ORIENTED_EDGE('',*,*,#18,.F.);
#24=EDGE_LOOP('',(#20,#21,#22,#23));
#25=FACE_OUTER_BOUND('',#24,.T.);
#26=CYLINDRICAL_SURFACE('',#4,5.);
#27=ADVANCED_FACE('',(#25),#26,.T.);
#30=ORIENTED_EDGE('',*,*,#13,.F.);
#31=EDGE_LOOP('',(#30));
#32=FACE_OUTER_BOUND('',#31,.T.);
#33=PLANE('',#4);
#34=ADVANCED_FACE('',(#32),#33,.F.);
#40=ORIENTED_EDGE('',*,*,#14,.T.);
#41=EDGE_LOOP('',(#40));
#42=FACE_OUTER_BOUND('',#41,.T.);
#43=CARTESIAN_POINT('',(0.,0.,10.0));
#44=AXIS2_PLACEMENT_3D('',#43,#2,#3);
#45=PLANE('',#44);
#46=ADVANCED_FACE('',(#42),#45,.T.);
#50=CLOSED_SHELL('',(#27,#34,#46));
#51=MANIFOLD_SOLID_BREP('Rod',#50);
#60=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#61=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#62=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#63=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-6),#60,'distance_accuracy_value','');
#64=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#63))GLOBAL_UNIT_ASSIGNED_CONTEXT((#60,#61,#62))REPRESENTATION_CONTEXT('',''));
#65=SHAPE_REPRESENTATION('',(#51,#136,#4),#64);
#70=APPLICATION_CONTEXT('automotive design');
#71=PRODUCT_CONTEXT('',#70,'mechanical');
#72=PRODUCT('Rod','Rod','',(#71));
#73=PRODUCT_DEFINITION_FORMATION('','',#72);
#74=PRODUCT_DEFINITION_CONTEXT('part definition',#70,'design');
#75=PRODUCT_DEFINITION('design','',#73,#74);
#76=PRODUCT_DEFINITION_SHAPE('','',#75);
#77=SHAPE_DEFINITION_REPRESENTATION(#76,#65);
#101=CARTESIAN_POINT('',(0.0,0.0,0.));
#102=CARTESIAN_POINT('',(10.0,10.0,0.));
#103=CARTESIAN_POINT('',(10.0,0.0,0.));
#104=CARTESIAN_POINT('',(0.0,6.0,0.));
#105=VERTEX_POINT('',#101);
#106=VERTEX_POINT('',#102);
#107=VERTEX_POINT('',#103);
#108=VERTEX_POINT('',#104);
#109=DIRECTION('',(0.7071067811865475,0.7071067811865475,0.));
#110=DIRECTION('',(0.0,-1.0,0.));
#111=DIRECTION('',(-0.8574929257125441,0.5144957554275265,0.));
#112=LINE('',#101,#113);
#113=VECTOR('',#109,1.);
#114=LINE('',#102,#115);
#115=VECTOR('',#110,1.);
#116=LINE('',#103,#117);
#117=VECTOR('',#111,1.);
#118=LINE('',#104,#119);
#119=VECTOR('',#137,1.);
#137=DIRECTION('',(0.0,-1.0,0.));
#120=EDGE_CURVE('',#105,#106,#112,.T.);
#121=EDGE_CURVE('',#106,#107,#114,.T.);
#122=EDGE_CURVE('',#107,#108,#116,.T.);
#123=EDGE_CURVE('',#108,#105,#118,.T.);
#124=ORIENTED_EDGE('',*,*,#120,.T.);
#125=ORIENTED_EDGE('',*,*,#121,.T.);
#126=ORIENTED_EDGE('',*,*,#122,.T.);
#127=ORIENTED_EDGE('',*,*,#123,.T.);
#128=EDGE_LOOP('',(#124,#125,#126,#127));
#129=FACE_OUTER_BOUND('',#128,.T.);
#130=DIRECTION('',(0.,0.,1.));
#131=DIRECTION('',(1.,0.,0.));
#132=AXIS2_PLACEMENT_3D('',#101,#130,#131);
#133=PLANE('',#132);
#134=ADVANCED_FACE('',(#129),#133,.T.);
#135=OPEN_SHELL('',(#134));
#136=SHELL_BASED_SURFACE_MODEL('BowTie',(#135));
ENDSEC;
END-ISO-10303-21;
"#;

    /// One body SolidCraft cannot tessellate does not hide the others: every body is listed, the
    /// refused one with its measures, no edges or vertices, and why.
    #[test]
    fn bodies_lists_every_body_when_one_cannot_be_tessellated() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-bodies-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("rod-and-sheet.step");
        std::fs::write(&path, ROD_AND_CROSSED_SHEET).unwrap();
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path.to_str().unwrap()})).unwrap();
        let listed = s.execute("geometry.bodies", &json!({})).unwrap();
        let bodies = listed.as_array().unwrap();
        assert_eq!(bodies.len(), 2, "{listed}");
        let rod = bodies.iter().find(|b| b["name"] == "Rod").unwrap_or_else(|| panic!("no body named Rod in {listed}"));
        assert!(rod.get("error").is_none(), "{rod}");
        assert_eq!(rod["edges"].as_array().unwrap().len(), 3, "{rod}");
        let sheet = bodies.iter().find(|b| b["name"] == "BowTie").unwrap_or_else(|| panic!("no body named BowTie in {listed}"));
        assert!(sheet["error"].as_str().is_some_and(|e| e.contains("tessellat")), "{sheet}");
        assert!(sheet["edges"].as_array().unwrap().is_empty() && sheet["vertices"].as_array().unwrap().is_empty(), "{sheet}");
        assert_eq!(sheet["faces"].as_array().unwrap().len(), 1, "{sheet}");
        // Its measures (area 20, a centroid outside its box) are not the face's: left out.
        assert!(["volume", "area", "centroid", "bbox"].iter().all(|k| sheet.get(k).is_none()), "{sheet}");
        assert!(rod["area"].as_f64().is_some_and(|a| a > 0.0), "{rod}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A design opened as a new model over a sample is untitled, not the sample; undo brings the
    /// sample back with its name (A4-15).
    #[test]
    fn a_new_model_over_a_sample_is_untitled_until_undone() {
        let bytes = fieldcraft_geometry::script_design(
            &json!({"commands": [{"command": "solid.box", "params": {"length": 40, "width": 20, "height": 10, "body_name": "Base"}}]}).to_string(),
        )
        .unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("file.sample", &json!({"name": "cantilever"})).unwrap();
        let sample = s.sample;
        assert!(sample.is_some());
        s.execute("geometry.open", &json!({"path": path, "model": "new"})).unwrap();
        assert_eq!(s.sample, None);
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.sample, sample);
        s.execute("edit.redo", &json!({})).unwrap();
        assert_eq!(s.sample, None);
    }

    /// A model that refers to no body is related to a design only when it has nothing to lose or
    /// its previous design shares a body with it: the test beam's untagged mesh is of another part.
    #[test]
    fn a_model_without_body_references_is_unrelated_unless_empty_or_the_same_part() {
        let block = |name: &str| {
            let bytes = fieldcraft_geometry::script_design(
                &json!({"commands": [{"command": "solid.box", "params": {"length": 40, "width": 20, "height": 10, "body_name": name}}]}).to_string(),
            )
            .unwrap();
            crate::tests::design_file(&bytes)
        };
        let ((_a, base), (_b, other)) = (block("Base"), block("Case"));
        let related = |s: &mut Session, path: &str| s.execute("geometry.open", &json!({"path": path})).unwrap()["related"].as_bool();

        let mut empty = Session::default();
        assert_eq!(related(&mut empty, &base), Some(true), "an empty model has nothing to lose");

        let mut beam = Session::default();
        beam.run_script(&crate::sample::cantilever_mesh()).unwrap();
        assert_eq!(related(&mut beam, &other), Some(false), "an untagged mesh and label sets");

        let mut defined = Session::default();
        assert_eq!(related(&mut defined, &base), Some(true));
        defined
            .execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}))
            .unwrap();
        assert_eq!(related(&mut defined, &base), Some(true), "the same part opened again");
        assert_eq!(related(&mut defined, &other), Some(false), "another part over a defined model");
    }

    /// A plain block is clean at a size it can be meshed with; a 0.4 mm step on its top is a
    /// sliver riser with two short edges, located on the step; the check changes nothing.
    #[test]
    fn check_finds_a_small_step() {
        let (_dir, mut s) = design(json!([{"command": "solid.box", "params": {"length": 40, "width": 20, "height": 10, "body_name": "Base"}}]));
        let clean = s.execute("geometry.check", &json!({"size": 5})).unwrap();
        assert!(kinds(&clean).is_empty(), "{clean}");
        assert_eq!(clean["summary"], "nothing small against size 5 mm");
        let (_dir, mut s) = design(json!([
            {"command": "solid.box", "params": {"length": 40, "width": 20, "height": 10, "body_name": "Base"}},
            {"command": "solid.box", "params": {"length": 20, "width": 20, "height": 10.4, "operation": "join", "targets": ["Base"]}},
        ]));
        let journal = s.journal.len();
        let r = s.execute("geometry.check", &json!({"body": "Base", "size": 5})).unwrap();
        assert_eq!(s.journal.len(), journal, "read-only");
        assert_eq!(r["counts"]["short_edge"], 2, "{r}");
        assert_eq!(r["counts"]["sliver_face"], 1, "{r}");
        assert_eq!(r["counts"]["small_face"], 0, "{r}");
        assert_eq!(r["counts"]["near_faces"], 0, "{r}");
        let names: Vec<String> = s.execute("geometry.bodies", &json!({})).unwrap()[0]["faces"]
            .as_array()
            .unwrap()
            .iter()
            .map(|f| f["name"].as_str().unwrap().to_string())
            .collect();
        for f in r["findings"].as_array().unwrap() {
            let at: Vec<f64> = f["at"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
            assert!((at[0] - 20.0).abs() < 1e-6 && at[2] >= 10.0 - 1e-6 && at[2] <= 10.4 + 1e-6, "on the riser: {f}");
            assert!(f["faces"].as_array().unwrap().iter().all(|n| names.contains(&n.as_str().unwrap().to_string())), "{f}");
            assert!(f["value"].as_f64().unwrap() < f["limit"].as_f64().unwrap());
        }
        let short = &r["findings"][0];
        assert!((short["value"].as_f64().unwrap() - 0.4).abs() < 1e-6, "{short}");
        assert!(short["edge"].is_string());
        // The size is what makes the step small: at 1 mm it is a feature like any other.
        let fine = s.execute("geometry.check", &json!({"size": 1})).unwrap();
        assert!(kinds(&fine).is_empty(), "{fine}");
    }

    /// The findings are drawn in the picture: the sliver riser's faces in the marker colour, the
    /// short edges as lines and a dot at each finding over everything; a clean check, `mark:
    /// false` or another design takes them away.
    #[test]
    fn check_marks_its_findings_in_the_picture() {
        let (_dir, mut s) = design(json!([
            {"command": "solid.box", "params": {"length": 40, "width": 20, "height": 10, "body_name": "Base"}},
            {"command": "solid.box", "params": {"length": 20, "width": 20, "height": 10.4, "operation": "join", "targets": ["Base"]}},
        ]));
        let p = crate::view::Palette::LIGHT;
        let marked = |s: &Session| {
            let (scene, _, _) = crate::view::scene(s, &p);
            let faces = scene.tris.iter().filter(|t| t.color == p.marked).count();
            let lines: Vec<_> = scene.on_top.iter().filter(|l| l.color == p.marked).collect();
            let dots = lines.iter().filter(|l| l.a == l.b).count();
            (faces, lines.len() - dots, dots)
        };
        assert_eq!(marked(&s), (0, 0, 0), "nothing checked yet");
        let r = s.execute("geometry.check", &json!({"size": 5})).unwrap();
        let (faces, edges, dots) = marked(&s);
        assert!(faces > 0, "the riser's faces are marked");
        assert!(edges >= 2, "the short edges are drawn: {edges}");
        assert_eq!(dots, r["findings"].as_array().unwrap().len(), "a dot at each finding");
        // Every marked triangle lies on the riser, x = 20, between z = 10 and 10.4.
        let (scene, _, _) = crate::view::scene(&s, &p);
        // The scene is in metres, the design in millimetres.
        let mm = crate::units::to_geometry_length;
        for t in scene.tris.iter().filter(|t| t.color == p.marked) {
            assert!(t.p.iter().all(|v| (mm(v.x) - 20.0).abs() < 1e-6 && mm(v.z) > 10.0 - 1e-6 && mm(v.z) < 10.4 + 1e-6), "{t:?}");
        }
        s.execute("geometry.check", &json!({"size": 5, "mark": false})).unwrap();
        assert_eq!(marked(&s), (0, 0, 0), "mark: false clears");
        s.execute("geometry.check", &json!({"size": 5})).unwrap();
        s.execute("geometry.check", &json!({"size": 1})).unwrap();
        assert_eq!(marked(&s), (0, 0, 0), "a clean check clears");
        s.execute("geometry.check", &json!({"size": 5})).unwrap();
        assert!(s.execute("geometry.check", &json!({"size": 5, "mark": "yes"})).is_err());
        assert!(marked(&s).2 > 0, "a failed check keeps the marks");
        s.design = s.design.as_deref().map(|d| Arc::new(d.clone()));
        assert_eq!(marked(&s), (0, 0, 0), "stale once another design is open");
    }

    /// Two bodies 0.5 mm apart: their facing faces are near faces; once they touch they are not.
    #[test]
    fn check_finds_a_gap_between_bodies() {
        let (_dir, mut s) = design(json!([
            {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "body_name": "A"}},
            {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "corner": [0, 0, 10.5], "body_name": "B"}},
        ]));
        let r = s.execute("geometry.check", &json!({"size": 2.5})).unwrap();
        assert_eq!(kinds(&r), ["near_faces"], "{r}");
        let f = &r["findings"][0];
        assert!((f["value"].as_f64().unwrap() - 0.5).abs() < 1e-6, "{f}");
        let bodies = [f["body"].as_str().unwrap(), f["other_body"].as_str().unwrap()];
        assert!(bodies.contains(&"A") && bodies.contains(&"B"), "{f}");
        assert!(s.execute("geometry.check", &json!({"size": 2.5, "gap": 0.1})).unwrap()["findings"].as_array().unwrap().is_empty());
        // Without a size the default is a twentieth of the smaller diagonal.
        let d = s.execute("geometry.check", &json!({})).unwrap();
        assert!((d["size"].as_f64().unwrap() - 300f64.sqrt() / 20.0).abs() < 1e-9, "{d}");
    }

    /// A pin through a plate overlaps it: listed with the overlap volume and its share of the
    /// pin, marked by its edges and a dot, and left out with `interference: false`; a block
    /// resting on the plate only touches it. In metres the volume is converted as a volume.
    #[test]
    fn check_finds_bodies_that_overlap() {
        let (_dir, mut s) = design(json!([
            {"command": "solid.box", "params": {"length": 20, "width": 20, "height": 5, "body_name": "Plate"}},
            {"command": "solid.box", "params": {"length": 2, "width": 2, "height": 10, "corner": [9, 9, -2], "body_name": "Pin"}},
            {"command": "solid.box", "params": {"length": 4, "width": 4, "height": 4, "corner": [0, 0, 5], "body_name": "Rest"}},
        ]));
        let r = s.execute("geometry.check", &json!({"size": 1})).unwrap();
        let overlaps: Vec<&Value> = r["findings"].as_array().unwrap().iter().filter(|f| f["kind"] == "interference").collect();
        assert_eq!(overlaps.len(), 1, "{r}");
        let f = overlaps[0];
        assert_eq!((f["body"].as_str(), f["other_body"].as_str()), (Some("Pin"), Some("Plate")), "{f}");
        assert!((f["value"].as_f64().unwrap() - 20.0).abs() < 1e-6, "2 × 2 × 5 mm³: {f}");
        assert!((f["share"].as_f64().unwrap() - 0.5).abs() < 1e-9, "{f}");
        assert!((f["at"][2].as_f64().unwrap() - 2.5).abs() < 1e-6, "{f}");
        assert_eq!(r["counts"]["interference"], 1, "{r}");
        assert!(r.get("unchecked").is_none() && r.get("stopped").is_none() && r.get("warnings").is_none(), "{r}");
        assert!(r["summary"].as_str().unwrap().contains("1 interference"), "{r}");
        let p = crate::view::Palette::LIGHT;
        let (scene, _, _) = crate::view::scene(&s, &p);
        let lines = scene.on_top.iter().filter(|l| l.color == p.marked && l.a != l.b).count();
        assert!(lines >= 12, "the overlap's edges are drawn: {lines}");

        let off = s.execute("geometry.check", &json!({"size": 1, "interference": false})).unwrap();
        assert_eq!(off["counts"]["interference"], 0, "{off}");

        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        let rm = s.execute("geometry.check", &json!({"size": 0.001})).unwrap();
        let fm = rm["findings"].as_array().unwrap().iter().find(|f| f["kind"] == "interference").unwrap().clone();
        assert!((fm["value"].as_f64().unwrap() - 20e-9).abs() < 1e-15, "{fm}");
        assert!((fm["at"][2].as_f64().unwrap() - 0.0025).abs() < 1e-9, "{fm}");
    }

    #[test]
    fn check_rejects_hostile_parameters() {
        let mut s = Session::default();
        assert!(s.execute("geometry.check", &json!({})).is_err(), "needs a design");
        let (_dir, mut s) = design(json!([{"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "body_name": "A"}}]));
        for p in [
            json!({"size": 0}),
            json!({"size": -1}),
            json!({"size": "big"}),
            json!({"size": 1e308, "gap": 1e308}),
            json!({"short_edge": -1}),
            json!({"sliver": 1e9}),
            json!({"interference": "yes"}),
            json!({"interference": 1}),
            json!({"parallel_angle": 90}),
            json!({"body": "Nope"}),
            json!({"body": 3}),
        ] {
            assert!(s.execute("geometry.check", &p).is_err(), "{p}");
        }
    }

    pub(crate) fn package(model: &str) -> Vec<u8> {
        let mut zip = zip::ZipWriter::new(Cursor::new(Vec::new()));
        zip.start_file("3D/3dmodel.model", zip::write::SimpleFileOptions::default()).unwrap();
        zip.write_all(model.as_bytes()).unwrap();
        zip.finish().unwrap().into_inner()
    }

    /// The plate's hole (Ø10 at x = y = 15 through z 0..10): its faces give the axis point at
    /// mid-depth, a rim arc its circle's centre, a corner vertex its point, a flat face its
    /// centroid; datum points take the design's vertices by name.
    #[test]
    fn centres_of_holes_vertices_and_faces() {
        use fieldcraft_geometry::FaceSurface;
        use fieldcraft_geometry::sample::{Plate, plate_design};
        let design = Arc::new(fieldcraft_geometry::open_design(&plate_design(&Plate::default()).unwrap()).unwrap());
        let mut s = Session { design: Some(design.clone()), ..Session::default() };
        let body = &design.bodies[0];
        let near = |v: &Value, p: [f64; 3]| {
            let q: [f64; 3] = serde_json::from_value(v["point"].clone()).unwrap();
            assert!((0..3).all(|k| (q[k] - p[k]).abs() < 1e-6), "{v} vs {p:?}");
        };
        let surfaces = body.face_surfaces().unwrap();
        let hole: Vec<Value> = body
            .faces()
            .iter()
            .zip(&surfaces)
            .filter(|(_, s)| matches!(s, Some(FaceSurface::Cylinder { .. })))
            .map(|(f, _)| json!({"body": body.name, "face": f.name}))
            .collect();
        // The hole is one cylindrical face.
        assert_eq!(hole.len(), 1);
        let r = s.execute("geometry.centre", &json!({"geometry": hole})).unwrap();
        near(&r, [15.0, 15.0, 5.0]);
        assert_eq!(r["from"], "circle");
        let r = s.execute("geometry.centre", &json!({"geometry": [hole[0]]})).unwrap();
        near(&r, [15.0, 15.0, 5.0]);
        // A rim arc on top.
        let edges = body.edges().unwrap();
        let arc = edges
            .iter()
            .find(|e| e.points.iter().all(|p| (p[2] - 10.0).abs() < 1e-9 && ((p[0] - 15.0).hypot(p[1] - 15.0) - 5.0).abs() < 1e-9))
            .unwrap();
        let r = s.execute("geometry.centre", &json!({"geometry": [{"body": body.name, "edge": arc.name}]})).unwrap();
        near(&r, [15.0, 15.0, 10.0]);
        assert_eq!(r["from"], "circle");
        // The corner at the origin, and a datum point on it by name.
        let corner = body.vertices().unwrap().into_iter().find(|v| v.point == [0.0; 3]).unwrap();
        let r = s.execute("geometry.centre", &json!({"geometry": [{"body": body.name, "vertex": corner.name}]})).unwrap();
        near(&r, [0.0; 3]);
        s.execute("geometry.datum.point", &json!({"name": "P", "by": {"type": "vertex", "body": body.name, "vertex": corner.name}})).unwrap();
        assert_eq!(s.model.datum("P").and_then(|d| d.point()), Some([0.0; 3]));
        let listed = s.execute("geometry.bodies", &json!({})).unwrap();
        assert!(listed[0]["vertices"].as_array().unwrap().iter().any(|v| v["name"] == corner.name.as_str()), "{listed}");
        // The bottom face (z = 0): its centroid, off the hole.
        let bottom = body
            .faces()
            .iter()
            .zip(&surfaces)
            .find(|(_, s)| matches!(s, Some(FaceSurface::Plane { normal, point }) if normal[2].abs() > 0.99 && point[2].abs() < 1e-9))
            .unwrap()
            .0;
        let r = s.execute("geometry.centre", &json!({"geometry": [{"body": body.name, "face": bottom.name}]})).unwrap();
        assert_eq!(r["from"], "centroid");
        // Nodes, and what is refused.
        // The model is stored in metres: these are 1, 2, 3 mm and 3, 2, 1 mm.
        s.model.set_node(1, [0.001, 0.002, 0.003]).unwrap();
        s.model.set_node(2, [0.003, 0.002, 0.001]).unwrap();
        near(&s.execute("geometry.centre", &json!({"nodes": [1, 2]})).unwrap(), [2.0, 2.0, 2.0]);
        for bad in [
            json!({}),
            json!({"nodes": [99]}),
            json!({"geometry": [{"body": "nope"}]}),
            json!({"geometry": [{"body": body.name}]}),
            json!({"nodes": "x"}),
        ] {
            assert!(s.execute("geometry.centre", &bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn import_adds_tagged_surfaces_and_failures_change_nothing() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-import-mesh-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let model = format!(
            r#"<model unit="millimeter" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" xmlns:ft="{}"><resources>
<object id="1" name="Tet" ft:faces="2"><mesh><vertices><vertex x="0" y="0" z="0"/><vertex x="1" y="0" z="0"/><vertex x="0" y="1" z="0"/><vertex x="0" y="0" z="1"/></vertices>
<triangles><triangle v1="0" v2="2" v3="1" ft:face="0"/><triangle v1="0" v2="1" v3="3" ft:face="1"/><triangle v1="1" v2="2" v3="3" ft:face="1"/><triangle v1="0" v2="3" v3="2" ft:face="1"/></triangles></mesh></object>
</resources><build><item objectid="1"/></build></model>"#,
            tagged_mesh::FACE_TAGS_NS
        );
        let good = dir.join("tet.3mf");
        std::fs::write(&good, package(&model)).unwrap();
        let junk = dir.join("junk.3mf");
        std::fs::write(&junk, b"PK\x03\x04 not really").unwrap();

        let mut s = Session::default();
        let r = s.execute("geometry.import.mesh", &json!({"path": good.to_str().unwrap()})).unwrap();
        assert_eq!(r["surfaces"][0], json!({"index": 0, "name": "Tet", "vertices": 4, "triangles": 4, "faces": 2}));
        assert_eq!(s.surfaces[0].mesh.tri_face, vec![0, 1, 1, 1]);
        assert_eq!(s.journal.len(), 1);

        let hostile = [
            json!({"path": junk.to_str().unwrap()}),
            json!({"path": dir.join("missing.3mf").to_str().unwrap()}),
            json!({"path": dir.to_str().unwrap()}),
            json!({"path": "/dev/zero"}),
            json!({"path": ""}),
            json!({"path": "x".repeat(5000)}),
        ];
        for p in hostile {
            assert!(s.execute("geometry.import.mesh", &p).is_err(), "{p}");
        }
        assert_eq!(s.surfaces.len(), 1);
        assert_eq!(s.journal.len(), 1);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// STL, OBJ and PLY import as one-face surfaces through SolidCraft's readers and reopen with
    /// the model; truncated and garbage files are errors that change nothing; a triangle file is
    /// never opened as a design.
    #[test]
    fn import_reads_stl_obj_ply_and_hostile_files_change_nothing() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-import-triangles-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let t = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]];
        let mut stl = String::from("solid tet\n");
        for tri in t {
            stl.push_str("facet normal 0 0 0\nouter loop\n");
            for v in tri {
                let q: [f64; 3] = p[v];
                stl.push_str(&format!("vertex {} {} {}\n", q[0], q[1], q[2]));
            }
            stl.push_str("endloop\nendfacet\n");
        }
        stl.push_str("endsolid tet\n");
        let vertices: String = p.iter().map(|q| format!("{} {} {}\n", q[0], q[1], q[2])).collect();
        let obj = format!(
            "o Tet\n{}{}",
            vertices.lines().map(|l| format!("v {l}\n")).collect::<String>(),
            t.iter().map(|f| format!("f {} {} {}\n", f[0] + 1, f[1] + 1, f[2] + 1)).collect::<String>()
        );
        let ply = format!(
            "ply\nformat ascii 1.0\nelement vertex 4\nproperty float x\nproperty float y\nproperty float z\nelement face 4\nproperty list uchar int vertex_indices\nend_header\n{vertices}{}",
            t.iter().map(|f| format!("3 {} {} {}\n", f[0], f[1], f[2])).collect::<String>()
        );
        let random: Vec<u8> = (0..4096u32).map(|i| (i.wrapping_mul(2_654_435_761) >> 24) as u8).collect();
        let files: [(&str, Vec<u8>); 7] = [
            ("tet.stl", stl.into_bytes()),
            ("tet.obj", obj.into_bytes()),
            ("tet.ply", ply.into_bytes()),
            ("junk.stl", random.clone()),
            ("junk.obj", random),
            ("cut.ply", b"ply\nformat ascii 1.0\nelement vertex 3\n".to_vec()),
            ("empty.stl", Vec::new()),
        ];
        let path = |name: &str| dir.join(name).to_str().unwrap().to_string();
        for (name, bytes) in &files {
            std::fs::write(dir.join(name), bytes).unwrap();
        }
        let mut s = Session::default();
        for name in ["tet.stl", "tet.obj", "tet.ply"] {
            let r = s.execute("geometry.import.mesh", &json!({"path": path(name)})).unwrap();
            assert_eq!((r["surfaces"][0]["triangles"].clone(), r["surfaces"][0]["faces"].clone()), (json!(4), json!(1)), "{name}: {r}");
            assert_eq!((r["unit"].clone(), r["size"].clone(), r.get("warnings")), (json!("mm"), json!([1.0, 1.0, 1.0]), None), "{name}: {r}");
        }
        // Read in inches, the same file is 25.4 mm (the display unit) at a side, and stays so
        // when the model is opened again.
        let r = s.execute("geometry.import.mesh", &json!({"path": path("tet.stl"), "unit": "in"})).unwrap();
        assert_eq!((r["unit"].clone(), r["size"].clone()), (json!("in"), json!([25.4, 25.4, 25.4])), "{r}");
        // Read in micrometres it is 0.001 mm at a side: the reply says what unit gave what size.
        let r = s.execute("geometry.import.mesh", &json!({"path": path("tet.obj"), "unit": "µm"})).unwrap();
        assert_eq!((r["unit"].clone(), r["size"].clone(), r.get("warnings")), (json!("µm"), json!([0.001, 0.001, 0.001]), None), "{r}");
        assert_eq!(s.surfaces.iter().map(|x| x.file.as_str()).collect::<Vec<_>>(), ["tet.stl", "tet.obj", "tet.ply", "tet.stl", "tet.obj"]);
        assert_eq!(s.surfaces[1].name, "Tet");
        assert_eq!(s.journal.len(), 5);
        for (name, unit) in
            [("junk.stl", None), ("junk.obj", None), ("cut.ply", None), ("empty.stl", None), ("tet.stl", Some("s")), ("tet.stl", Some("furlong"))]
        {
            let mut p = json!({"path": path(name)});
            if let Some(u) = unit {
                p["unit"] = json!(u);
            }
            assert!(s.execute("geometry.import.mesh", &p).is_err(), "{p}");
        }
        assert_eq!((s.surfaces.len(), s.journal.len()), (5, 5));
        let model = path("m.fieldcraft");
        s.execute("file.save", &json!({"path": model})).unwrap();
        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path": model})).unwrap();
        let of = |s: &Session| s.surfaces.iter().map(|x| (x.name.clone(), x.file.clone(), x.mesh.clone())).collect::<Vec<_>>();
        assert_eq!(of(&reopened), of(&s));
        let e = s.execute("geometry.open", &json!({"path": path("tet.stl")})).unwrap_err().to_string();
        assert!(e.contains("`tet.stl` is triangles without a B-rep"), "{e}");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
