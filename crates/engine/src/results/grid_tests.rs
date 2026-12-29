//! A result kept on a body's surface ([`GridResult`]), built by hand: drawn on its own surface,
//! probed at its points, its faces' reactions summed, refused by what reads a mesh, and not
//! kept by files.

use fieldcraft_model::ElementKind;
use fieldcraft_render::{DisplayNode, DisplayTri, Vec3};
use fieldcraft_solver::{StaticResult, Stats};
use serde_json::json;

use super::*;
use crate::Session;
use crate::view::Palette;

/// The stress along x at the corner (0, 0) of [`square`], and its rise along x.
const STRESS: f64 = 100.0;
const RISE: f64 = 10.0;

/// A unit square in z = 0 of two triangles, on faces `Top` (the first) and `Side`, of body
/// `Block`: a displacement x / 1000 along x and a stress along x of 100 + 10 x at its corners,
/// labelled from [`GRID_LABELS`]. The face `Top` is held, with a reaction of −1 along x, and
/// `Side` with one of −2.
fn square(step: &str) -> GridResult {
    let corners = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
    let nodes: Vec<u32> = (0..4).map(|k| GRID_LABELS + k).collect();
    let mut display = DisplayMesh::default();
    for (label, p) in nodes.iter().zip(corners) {
        display.nodes.push(DisplayNode { label: *label, p: Vec3::from(p) });
        display.bounds.add(Vec3::from(p));
    }
    for (k, t) in [[0usize, 1, 2], [0, 2, 3]].into_iter().enumerate() {
        display.tris.push(DisplayTri {
            p: t.map(|i| Vec3::from(corners[i])),
            nodes: t.map(|i| nodes[i]),
            normal: Vec3 { x: 0.0, y: 0.0, z: 1.0 },
            kind: ElementKind::Tri3,
            element: GRID_LABELS + k as u32,
            face: 1,
            wire: false,
        });
    }
    let stress: Vec<[f64; 6]> = corners.iter().map(|p| [STRESS + RISE * p[0], 0.0, 0.0, 0.0, 0.0, 0.0]).collect();
    let result = StaticResult {
        step: step.into(),
        displacement: corners.iter().map(|p| [p[0] / 1000.0, 0.0, 0.0]).collect(),
        rotation: Vec::new(),
        reaction: Vec::new(),
        reaction_moment: Vec::new(),
        von_mises: stress.iter().map(fieldcraft_fem::von_mises).collect(),
        stress,
        nodes,
        elements: Vec::new(),
        shells: Vec::new(),
        beams: Vec::new(),
        reference_points: Vec::new(),
        applied_total: [3.0, 0.0, 0.0],
        reaction_total: [-3.0, 0.0, 0.0],
        stats: Stats { dofs: 0, equations: 0, factor_entries: 0, lanczos_vectors: 0 },
        warnings: Vec::new(),
        table_ranges: Vec::new(),
        temperature: None,
        nonlinear: None,
        contacts: Vec::new(),
        plastic_strain: Vec::new(),
    };
    GridResult {
        design: DesignStamp::default(),
        bodies: vec!["Block".into()],
        result,
        display,
        point_face: vec![Some(0), Some(0), Some(0), Some(1)],
        faces: vec![GridFace { body: 0, name: "Top".into() }, GridFace { body: 0, name: "Side".into() }],
        reactions: vec![
            FaceReaction { body: "Block".into(), face: "Top".into(), force: [-1.0, 0.0, 0.0] },
            FaceReaction { body: "Block".into(), face: "Side".into(), force: [-2.0, 0.0, 0.0] },
        ],
    }
}

/// [`square`] kept on two bodies: its second triangle's last point on face `Top` of body
/// `Lid`, a face named as one of `Block`'s is. `Block`'s `Top` is held with −1 along x and
/// `Lid`'s with −2.
fn pair(step: &str) -> GridResult {
    let mut g = square(step);
    g.bodies.push("Lid".into());
    g.faces.push(GridFace { body: 1, name: "Top".into() });
    g.point_face = vec![Some(0), Some(0), Some(0), Some(2)];
    g.reactions = vec![
        FaceReaction { body: "Block".into(), face: "Top".into(), force: [-1.0, 0.0, 0.0] },
        FaceReaction { body: "Lid".into(), face: "Top".into(), force: [-2.0, 0.0, 0.0] },
    ];
    g
}

/// [`square`] with a second square of `Lid`, on its face `Top`, one higher along z: two
/// surfaces of their own, as a solve of two bodies keeps them.
fn apart(step: &str) -> GridResult {
    let mut g = square(step);
    g.bodies.push("Lid".into());
    g.faces.push(GridFace { body: 1, name: "Top".into() });
    let lifted: Vec<DisplayNode> = g.display.nodes.iter().map(|n| DisplayNode { label: n.label + 4, p: Vec3 { z: 1.0, ..n.p } }).collect();
    let tris: Vec<DisplayTri> = g
        .display
        .tris
        .iter()
        .map(|t| DisplayTri { p: t.p.map(|p| Vec3 { z: 1.0, ..p }), nodes: t.nodes.map(|n| n + 4), element: t.element + 2, face: 2, ..*t })
        .collect();
    for n in &lifted {
        g.display.bounds.add(n.p);
        g.result.nodes.push(n.label);
    }
    g.display.nodes.extend(lifted);
    g.display.tris.extend(tris);
    let r = &mut g.result;
    (r.displacement, r.stress, r.von_mises) = (
        [r.displacement.clone(), r.displacement.clone()].concat(),
        [r.stress.clone(), r.stress.clone()].concat(),
        [r.von_mises.clone(), r.von_mises.clone()].concat(),
    );
    g.point_face.extend([Some(2); 4]);
    g
}

/// A session in SI units with a static step `Pull` whose result is [`square`], and a mesh of
/// one beam along x from 0 to 5, which the result is not on.
fn solved() -> Session {
    let mut s = Session::default();
    s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
    s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0, 0, 0]})).unwrap();
    s.execute("mesh.node.add", &json!({"label": 2, "xyz": [5, 0, 0]})).unwrap();
    s.execute("mesh.element.add", &json!({"label": 1, "kind": "beam2", "nodes": [1, 2]})).unwrap();
    s.execute("model.step.create", &json!({"name": "Pull", "procedure": {"type": "static"}})).unwrap();
    s.store_result(StepResult::Grid(Box::new(square("Pull"))));
    s
}

/// The results display draws the result on the surface it is sampled on, not on the mesh: the
/// contour's extremes are at the square's points, and the deformed shape moves them.
#[test]
fn a_grid_result_is_drawn_on_its_own_surface() {
    let mut s = solved();
    s.execute("results.contour", &json!({"step": "Pull", "field": "stress_xx"})).unwrap();
    let (scene, _, shown) = crate::view::scene(&s, &Palette::LIGHT);
    let ((low, min), (high, max)) = shown.contour.as_ref().map(|(_, lo, hi)| (*lo, *hi)).unwrap();
    assert_eq!((low, high), (GRID_LABELS, GRID_LABELS + 1), "{shown:?}");
    assert!((min - STRESS).abs() < 1e-12 && (max - STRESS - RISE).abs() < 1e-12, "{shown:?}");
    assert!(!scene.tris.is_empty());
    s.execute("results.deformed", &json!({"step": "Pull", "show": true, "scale": 100})).unwrap();
    let (_, bounds, shown) = crate::view::scene(&s, &Palette::LIGHT);
    assert_eq!(shown.scale, 100.0);
    // The far side moves by 100 × 1/1000 along x, and the beam to x = 5 is not drawn.
    assert!((bounds.max.x - 1.1).abs() < 1e-9, "{bounds:?}");
}

/// A probe reads the sampled point nearest a point asked for, with its face, or the points a
/// reply named; a set or elements, which a mesh has, are refused.
#[test]
fn a_grid_result_is_probed_at_its_points() {
    let mut s = solved();
    let r = s.execute("solve.probe", &json!({"step": "Pull", "at": [[0.9, 0.1, 0.0]]})).unwrap();
    let entry = &r["nodes"][0];
    assert_eq!((entry["node"].as_u64(), entry["face"].as_str()), (Some(u64::from(GRID_LABELS + 1)), Some("Top")), "{r}");
    assert!((entry["distance"].as_f64().unwrap() - 0.02f64.sqrt()).abs() < 1e-12, "{r}");
    assert!((entry["von_mises"].as_f64().unwrap() - STRESS - RISE).abs() < 1e-12, "{r}");
    assert_eq!(r["max_von_mises"]["node"].as_u64(), Some(u64::from(GRID_LABELS + 1)), "{r}");
    let r = s.execute("solve.probe", &json!({"step": "Pull", "nodes": [GRID_LABELS + 3]})).unwrap();
    assert_eq!((r["nodes"][0]["face"].as_str(), r["nodes"][0]["xyz"].clone()), (Some("Side"), json!([0.0, 1.0, 0.0])), "{r}");
    for (params, says) in [
        (json!({"step": "Pull", "nodes": [7]}), "7 is no point its result is sampled at"),
        (json!({"step": "Pull", "set": "all"}), "solved on a grid, with no mesh"),
        (json!({"step": "Pull", "elements": [1]}), "solved on a grid, with no mesh"),
        (json!({"step": "Pull", "nodes": [GRID_LABELS], "set": "all"}), "solved on a grid, with no mesh"),
    ] {
        let e = s.execute("solve.probe", &params).unwrap_err().to_string();
        assert!(e.contains(says), "{params}: {e}");
    }
}

/// The reaction sums of a grid result are the forces of its supported faces: no moment, since
/// where on a face its reaction acts is not kept.
#[test]
fn the_reactions_of_a_grid_result_are_its_faces() {
    let mut s = solved();
    let r = s.execute("results.reactions", &json!({"step": "Pull"})).unwrap();
    assert_eq!((r["total"]["faces"].as_u64(), r["total"]["force"].clone()), (Some(2), json!([-3.0, 0.0, 0.0])), "{r}");
    assert!(r["total"]["moment"].is_null() && r["note"].as_str().unwrap().contains("no moment"), "{r}");
    assert_eq!(r["applied"], json!([3.0, 0.0, 0.0]), "{r}");
    // A set of faces sums the reactions of its supported faces.
    s.execute("model.set.create", &json!({"name": "held", "geometry": [{"body": "Block", "face": "Side"}]})).unwrap();
    let r = s.execute("results.reactions", &json!({"step": "Pull", "sets": ["held"]})).unwrap();
    let held = &r["sets"][0];
    assert_eq!((held["set"].as_str(), held["faces"].as_u64(), held["force"].clone()), (Some("held"), Some(1), json!([-2.0, 0.0, 0.0])), "{r}");
    // A set of the body has all its faces.
    s.execute("model.set.create", &json!({"name": "block", "geometry": [{"body": "Block"}]})).unwrap();
    let r = s.execute("results.reactions", &json!({"step": "Pull", "sets": ["block"]})).unwrap();
    assert_eq!((r["sets"][0]["faces"].as_u64(), r["sets"][0]["force"].clone()), (Some(2), json!([-3.0, 0.0, 0.0])), "{r}");
    let e = s.execute("results.reactions", &json!({"step": "Pull", "frame": 0})).unwrap_err().to_string();
    assert!(e.contains("`frame`") && e.contains("nonlinear static steps"), "{e}");
    let e = s.execute("results.reactions", &json!({"step": "Pull", "about": [1, 0, 0]})).unwrap_err().to_string();
    assert!(e.contains("`about`") && e.contains("no moment"), "{e}");
    // A set that names no face of the body is refused, not summed to nothing.
    s.execute("model.set.create", &json!({"name": "ends", "nodes": [1, 2]})).unwrap();
    s.execute("model.set.create", &json!({"name": "other", "geometry": [{"body": "Lid", "face": "Top"}]})).unwrap();
    for (set, says) in [("ends", "nodes or elements of a mesh"), ("other", "edges, vertices or another body")] {
        let e = s.execute("results.reactions", &json!({"step": "Pull", "sets": [set]})).unwrap_err().to_string();
        assert!(e.contains("faces of body `Block`") && e.contains(says), "{set}: {e}");
    }
}

/// The CSV export writes each point's body and face, and the reactions with their face count.
#[test]
fn a_grid_result_is_exported_as_csv() {
    let mut s = solved();
    let path = std::env::temp_dir().join(format!("fieldcraft-grid-csv-{}.csv", std::process::id()));
    let path = path.to_string_lossy().into_owned();
    let params = json!({"what": "probe", "path": path, "step": "Pull", "nodes": [GRID_LABELS + 2]});
    s.execute("results.export.csv", &params).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    let mut lines = text.lines();
    let (header, row) = (lines.next().unwrap(), lines.next().unwrap());
    assert!(header.starts_with("node,body,face,x [m],y [m],z [m],ux [m]"), "{text}");
    assert!(row.starts_with(&format!("{},Block,Top,1,1,0,0.001", GRID_LABELS + 2)), "{text}");
    s.execute("results.export.csv", &json!({"what": "reactions", "path": path, "step": "Pull"})).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    let _ = std::fs::remove_file(&path);
    assert_eq!(text.lines().next(), Some("set,faces,fx [N],fy [N],fz [N]"), "{text}");
    assert!(text.contains("total,2,-3,0,0"), "{text}");
}

/// A result on two bodies keeps each face with its body.
#[test]
fn a_grid_result_of_two_bodies_keeps_each_face_with_its_body() {
    let mut s = solved();
    s.store_result(StepResult::Grid(Box::new(pair("Pull"))));
    // A probe names the body and the face of each point.
    let r = s.execute("solve.probe", &json!({"step": "Pull", "nodes": [GRID_LABELS + 3, GRID_LABELS]})).unwrap();
    let at = |k: usize| (r["nodes"][k]["body"].as_str(), r["nodes"][k]["face"].as_str());
    assert_eq!((at(0), at(1)), ((Some("Lid"), Some("Top")), (Some("Block"), Some("Top"))), "{r}");
    // A set picks its own body's face where both bodies have a `Top`.
    for (set, geometry, force) in [
        ("lid_top", json!([{"body": "Lid", "face": "Top"}]), -2.0),
        ("block_top", json!([{"body": "Block", "face": "Top"}]), -1.0),
        ("lid", json!([{"body": "Lid"}]), -2.0),
        ("block", json!([{"body": "Block"}]), -1.0),
    ] {
        s.execute("model.set.create", &json!({"name": set, "geometry": geometry})).unwrap();
        let r = s.execute("results.reactions", &json!({"step": "Pull", "sets": [set]})).unwrap();
        assert_eq!((r["sets"][0]["faces"].as_u64(), r["sets"][0]["force"][0].as_f64()), (Some(1), Some(force)), "{set}: {r}");
    }
    let grid = pair("Pull");
    let result = StepResult::Grid(Box::new(grid.clone()));
    // The display draws both bodies as the result, and a refusal names both.
    let base = DisplayMesh { bodies: 3, ..DisplayMesh::default() };
    let shown = result.own_display(&base, &["Block", "Other", "Lid"], |_| true).unwrap();
    assert_eq!((shown.meshed, shown.tris.len()), (vec![true, false, true], 2));
    let e = result.on_mesh("results.path").unwrap_err().to_string();
    assert!(e.contains("bodies `Block`, `Lid`"), "{e}");
    assert_eq!((grid.body_of(GRID_LABELS + 3), grid.body_of(GRID_LABELS + 9)), (Some("Lid"), None));
}

/// Hiding a body of a result leaves out its triangles, its points and its share of the bounds.
#[test]
fn a_hidden_body_of_a_grid_result_is_not_drawn() {
    let grid = apart("Pull");
    let result = StepResult::Grid(Box::new(grid.clone()));
    let base = DisplayMesh { bodies: 3, ..DisplayMesh::default() };
    let all = result.own_display(&base, &["Block", "Other", "Lid"], |_| true).unwrap();
    assert_eq!((all.tris.len(), all.nodes.len(), all.bounds.min.z, all.bounds.max.z), (4, 8, 0.0, 1.0));
    // Each body alone: its two triangles and four points, at its own height.
    for (shown, z) in [("Block", 0.0), ("Lid", 1.0)] {
        let d = result.own_display(&base, &["Block", "Other", "Lid"], |b| b == shown).unwrap();
        assert_eq!((d.tris.len(), d.nodes.len()), (2, 4), "{shown}");
        assert!(d.tris.iter().all(|t| grid.body_of(t.nodes[0]) == Some(shown)), "{shown}");
        assert!(d.nodes.iter().all(|n| grid.body_of(n.label) == Some(shown)), "{shown}");
        assert_eq!((d.bounds.min.z, d.bounds.max.z), (z, z), "{shown}");
    }
}

/// What reads a result through the mesh's nodes and elements refuses a grid result, naming
/// what it is, and passes over it for a step it picks itself.
#[test]
fn what_reads_a_mesh_refuses_a_grid_result() {
    let mut s = solved();
    for (id, params) in [
        ("results.path", json!({"step": "Pull", "field": "von_mises", "points": [[0, 0, 0], [1, 0, 0]]})),
        ("results.linearize", json!({"step": "Pull", "from": [0, 0, 0], "to": [1, 0, 0]})),
        (
            "results.weld.group",
            json!({"step": "Pull", "segments": [{"name": "Root", "root_start": [0,0,0], "root_end": [1,0,0], "throat_end": [0,1,0]}]}),
        ),
        ("results.xy", json!({"step": "Pull", "y": {"field": "displacement_x", "node": GRID_LABELS}})),
        ("results.export.vtu", json!({"step": "Pull", "path": "out.vtu"})),
        ("model.initial_field.map", json!({"name": "Residual", "quantity": "stress", "step": "Pull"})),
    ] {
        let before = s.model.clone();
        let e = s.execute(id, &params).unwrap_err().to_string();
        assert!(e.contains("was solved on a grid (solve.static.grid)") && e.contains("body `Block`"), "{id}: {e}");
        assert_eq!(s.model, before, "{id}");
    }
    // With no step named, the grid result shown is not taken for one on the mesh.
    let e = s.execute("results.path", &json!({"field": "von_mises", "points": [[0, 0, 0], [1, 0, 0]]})).unwrap_err().to_string();
    assert!(e.contains("no mesh-solved step has a result"), "{e}");
}

/// Files do not keep a grid result: a save leaves it out, and storing one changes nothing a
/// save would write, unless it replaces a result files keep.
#[test]
fn files_do_not_keep_a_grid_result() {
    let mut s = Session::default();
    s.execute("model.step.create", &json!({"name": "Pull", "procedure": {"type": "static"}})).unwrap();
    let stored = s.results_stored;
    s.store_result(StepResult::Grid(Box::new(square("Pull"))));
    assert_eq!(s.results_stored, stored);
    assert!(s.stored_results().is_empty());
    assert!(s.latest_result("Pull").is_some());
    // A grid result that replaces one files keep changes what a save writes: that result goes.
    s.store_result(StepResult::Implicit(fieldcraft_solver::StepResult::Static(square("Pull").result)));
    let stored = s.results_stored;
    assert_eq!(s.stored_results().len(), 1);
    s.store_result(StepResult::Grid(Box::new(square("Pull"))));
    assert_ne!(s.results_stored, stored);
    assert!(s.stored_results().is_empty());
}
