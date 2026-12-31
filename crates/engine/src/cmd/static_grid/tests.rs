//! `solve.static.grid` on bodies built by SolidCraft: a closed-form case, what is refused,
//! what the reply says of the solver's fallbacks, and hostile parameters.

use fieldcraft_model::progress::{self, Progress};
use serde_json::{Value, json};

use super::*;
use crate::Session;
use crate::requirement::Missing;
use crate::tests::TempDir;
use fieldcraft_fcm::{Load as GridLoad, Material as GridMaterial, Support};
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};

/// The reply's `fallbacks` and their sentences, as `solve.static.grid` gives them.
fn fallbacks(stats: &Stats, asked: &Options, warnings: &mut Vec<String>) -> Value {
    fieldcraft_fcm_step::fallbacks(stats, asked, warnings);
    counts(stats)
}

mod bodies;

/// A 20 × 10 × 10 mm block from (0, 0, 0), body `Block`.
const BLOCK: &str = r#"{"commands": [
    {"command": "sketch.create", "params": {"plane": "XY", "name": "Profile"}},
    {"command": "sketch.line", "params": {"points": [[0, 0], [20, 0], [20, 10], [0, 10]], "closed": true}},
    {"command": "sketch.finish", "params": {}},
    {"command": "solid.extrude", "params": {"distance": 10, "body_name": "Block"}}
]}"#;
/// A cylinder of radius 10 mm and height 20 mm on the XY plane, body `Rod`.
const ROD: &str = r#"{"commands": [{"command": "solid.cylinder", "params": {"radius": 10, "height": 20, "body_name": "Rod"}}]}"#;

/// Steel, in the session's default units (mm, t, s, N, MPa).
const YOUNG: f64 = 210_000.0;
const POISSON: f64 = 0.3;
const DENSITY: f64 = 7.85e-9;
/// The pull on the block's end (MPa).
const PULL: f64 = 100.0;
/// How close the grid's stress is to a stress its cells hold exactly: what is left is the
/// stiffness of the empty part of the cut cells, and the solver's own check of this case
/// (`crates/fcm/tests/patch.rs`, faces anywhere in their cells) holds it to this.
const STRESS: f64 = 5e-3;
/// The displacement is an order closer.
const TRAVEL: f64 = 1e-3;
/// The cap on the unknowns of every solve here: what a test asks for by mistake is refused.
const MOST: u64 = 4000;

/// The name of the face of `body` whose centre is `at`.
fn face(s: &Session, body: &str, at: [f64; 3]) -> String {
    let shape = s.design.as_deref().unwrap().body(body).unwrap();
    let found = shape.faces().iter().find(|f| {
        let c = shape.face_centre(&f.name).unwrap();
        (0..3).all(|k| (c[k] - at[k]).abs() < 1e-6)
    });
    found.unwrap_or_else(|| panic!("no face at {at:?}")).name.clone()
}

/// `recipe` opened as a design whose one body is `body`, in steel, with a set of the body
/// (`all`) and one of each face named with its centre, and nothing that holds or loads it.
fn opened(recipe: &str, body: &str, faces: &[(&str, [f64; 3])]) -> (TempDir, Session) {
    let bytes = fieldcraft_geometry::script_design(recipe).unwrap();
    let (dir, path) = crate::tests::design_file(&bytes);
    let mut s = Session::default();
    s.execute("geometry.open", &json!({"path": path})).unwrap();
    let mut script = vec![
        json!({"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": body}]}}),
        json!({"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": YOUNG, "poisson": POISSON}, "density": DENSITY}}),
        json!({"command": "model.section.create", "params": {"name": "Solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}}),
    ];
    for (name, at) in faces {
        script.push(json!({"command": "model.set.create", "params": {"name": name, "geometry": [{"body": body, "face": face(&s, body, *at)}]}}));
    }
    s.run_script(&Value::Array(script)).unwrap();
    (dir, s)
}

/// The block with a set of each of four faces: `x0`, `x1`, `y0` and `z0`.
fn block() -> (TempDir, Session) {
    opened(BLOCK, "Block", &[("x0", [0.0, 5.0, 5.0]), ("x1", [20.0, 5.0, 5.0]), ("y0", [10.0, 0.0, 5.0]), ("z0", [10.0, 5.0, 0.0])])
}

/// [`block`] held on three faces as by symmetry planes (one of each kind of support that
/// holds a face across itself) and pulled on its end with [`PULL`]: step `Pull`. The exact
/// solution is the uniform stress σ_xx = [`PULL`].
fn pulled() -> (TempDir, Session) {
    let (dir, mut s) = block();
    s.run_script(&json!([
        {"command": "model.boundary_condition.create", "params": {"name": "HoldX", "type": "symmetry", "target": {"set": "x0"}, "plane": "x"}},
        {"command": "model.boundary_condition.create", "params": {"name": "HoldY", "type": "displacement", "target": {"set": "y0"}, "values": [null, 0, null, null, null, null]}},
        {"command": "model.boundary_condition.create", "params": {"name": "HoldZ", "type": "frictionless", "target": {"set": "z0"}}},
        {"command": "model.load.create", "params": {"name": "Pull", "type": "pressure", "set": "x1", "magnitude": -PULL}},
        {"command": "model.step.create", "params": {"name": "Pull", "procedure": {"type": "static"}, "boundary_conditions": ["HoldX", "HoldY", "HoldZ"], "loads": ["Pull"]}},
    ]))
    .unwrap();
    (dir, s)
}

/// [`block`] clamped at one end and pushed sideways at the other: step `Bend`.
fn bent() -> (TempDir, Session) {
    let (dir, mut s) = block();
    s.run_script(&json!([
        {"command": "model.boundary_condition.create", "params": {"name": "Clamp", "type": "fixed", "target": {"set": "x0"}}},
        {"command": "model.load.create", "params": {"name": "Push", "type": "force", "target": {"set": "x1"}, "vector": [0, 0, -500]}},
        {"command": "model.step.create", "params": {"name": "Bend", "procedure": {"type": "static"}, "boundary_conditions": ["Clamp"], "loads": ["Push"]}},
    ]))
    .unwrap();
    (dir, s)
}

/// The parameters the tests share: 5 mm cells of degree 2, and the cap of [`MOST`].
fn small() -> Value {
    json!({"cell_size": 5, "degree": 2, "max_dofs": MOST})
}

/// `base` with the keys of `more`.
fn with(base: Value, more: Value) -> Value {
    let mut out = base;
    for (key, value) in more.as_object().unwrap() {
        out[key] = value.clone();
    }
    out
}

fn close(a: f64, b: f64, tolerance: f64) -> bool {
    (a - b).abs() <= tolerance * b.abs().max(1e-300)
}

fn number(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("{v} is no number"))
}

/// The result is kept as the step's on the block's surface, and an edit makes it stale.
#[test]
fn a_grid_solve_keeps_its_result_on_the_surface() {
    let (_dir, mut s) = pulled();
    let r = s.execute("solve.static.grid", &small()).unwrap();
    let (result, current) = s.latest_result("Pull").unwrap();
    let grid = result.grid().unwrap();
    assert!(current && grid.bodies == ["Block"], "{r}");
    let samples = grid.result.nodes.len();
    assert_eq!(r["samples"].as_u64(), Some(samples as u64), "{r}");
    assert!(r["warnings"].as_array().unwrap().is_empty(), "{r}");
    // Cells of 5 mm, degree 2: no side longer than 2.5 mm, so far more points than the
    // twelve triangles of the block's own triangulation have.
    let spacing = crate::units::to_geometry_length(1.0);
    for t in &grid.display.tris {
        for k in 0..3 {
            assert!((t.p[k] - t.p[(k + 1) % 3]).len() <= 2.5 / spacing * (1.0 + 1e-12), "{t:?}");
        }
    }
    assert!(samples > 100 && grid.point_face.len() == samples, "{samples}");
    assert_eq!(grid.faces.len(), 6);
    // Every point is in the block, with the uniform stress.
    assert!(grid.result.von_mises.iter().all(|v| v.is_finite()));
    s.execute("results.contour", &json!({"step": "Pull", "field": "stress_xx"})).unwrap();
    let (_, _, shown) = crate::view::scene(&s, &crate::view::Palette::LIGHT);
    let (_, (_, low), (_, high)) = shown.contour.unwrap();
    assert!(close(low, high, STRESS) && close(number(&r["max_von_mises"]["value"]), PULL, STRESS), "{low} {high}");
    // A probe at the far corner reads the point there, on one of the faces that meet at it.
    let p = s.execute("solve.probe", &json!({"step": "Pull", "at": [[20, 10, 10]]})).unwrap();
    let corner = &p["nodes"][0];
    assert_eq!((corner["xyz"].clone(), corner["distance"].as_f64()), (json!([20.0, 10.0, 10.0]), Some(0.0)), "{p}");
    assert!(corner["face"].is_string() && close(number(&corner["von_mises"]), PULL, STRESS), "{p}");
    // The far corner moves most.
    let moved = (0..3).map(|k| number(&corner["displacement"][k]).powi(2)).sum::<f64>().sqrt();
    assert!(close(moved, number(&r["max_displacement"]["value"]), 1e-12), "{p}");
    let reactions = s.execute("results.reactions", &json!({"step": "Pull"})).unwrap();
    // The faces' sum, which the reply's total is with its round-off set to 0.
    let force = PULL * 100.0;
    for k in 0..3 {
        let (summed, replied) = (number(&reactions["total"]["force"][k]), number(&r["reaction_total"][k]));
        assert!((summed - replied).abs() <= 1e-9 * force, "{reactions}");
    }
    assert!(reactions["total"]["moment"].is_null(), "{reactions}");
    // A changed load leaves the result stale.
    s.execute("model.load.edit", &json!({"name": "Pull", "type": "pressure", "set": "x1", "magnitude": -2.0 * PULL})).unwrap();
    assert!(!s.latest_result("Pull").unwrap().1);
}

/// The result follows its body: a face split (which rebuilds the design and leaves the model's
/// steps as they were) leaves it stale and undo makes it current again; a hidden body draws
/// none of it; a camera aimed at the body frames it; and a section closes its cut.
#[test]
fn a_grid_result_follows_its_body() {
    let (_dir, mut s) = pulled();
    s.execute("solve.static.grid", &small()).unwrap();
    s.execute("results.contour", &json!({"step": "Pull", "field": "von_mises"})).unwrap();
    s.execute("results.deformed", &json!({"step": "Pull", "show": false})).unwrap();
    let p = &crate::view::Palette::LIGHT;
    let at = crate::view::orientation(&json!({"yaw": -70, "pitch": 18})).unwrap();
    // Aimed at the block by name: its centre of mass (the scene is in metres), fitted as the
    // whole picture is, since the block is all it draws.
    let aimed = |target: Value| {
        let aim = crate::view::camera(&json!({"yaw": 0, "pitch": 0, "target": target, "fit": true})).unwrap();
        crate::view::aim(&s, &aim, fieldcraft_render::Camera::default(), 1.5).unwrap()
    };
    let (named, whole) = (aimed(json!({"center_of": "mass", "bodies": ["Block"]})), aimed(json!({"center_of": "mass"})));
    let centre = fieldcraft_render::Vec3::new(0.010, 0.005, 0.005);
    assert!(named.target.dist(centre) < 1e-12, "{:?}", named.target);
    assert!(named.distance == whole.distance && named.distance != fieldcraft_render::Camera::default().distance, "{named:?}");
    // Cut across x = 7 mm: the cap closes the block's 10 × 10 mm section, in one colour.
    let cut = crate::view::Section { axis: 0, at: Some(7.0) };
    let framed = crate::view::frame(&s, &at, 64, 48, p, Some(cut));
    let on_plane = |t: &&fieldcraft_render::SceneTri| t.normal.x.abs() == 1.0 && t.p.iter().all(|q| (q.x - 0.007).abs() < 1e-12);
    let caps: Vec<_> = framed.scene.tris.iter().filter(on_plane).collect();
    let area: f64 = caps.iter().map(|t| (t.p[1] - t.p[0]).cross(t.p[2] - t.p[0]).len() / 2.0).sum();
    assert!((area - 1e-4).abs() < 1e-12, "{area}");
    assert!(caps.iter().all(|t| t.color == caps[0].color));
    // Hidden, the block draws nothing; shown, it draws its result again.
    s.execute("view.hide", &json!({"items": [{"kind": "body", "name": "Block"}]})).unwrap();
    assert!(crate::view::frame(&s, &at, 64, 48, p, None).scene.tris.is_empty());
    s.execute("view.show", &json!({"items": [{"kind": "body", "name": "Block"}]})).unwrap();
    assert!(!crate::view::frame(&s, &at, 64, 48, p, None).scene.tris.is_empty());
    // A face split rebuilds the body the result was solved on.
    let top = face(&s, "Block", [10.0, 5.0, 10.0]);
    s.execute("geometry.datum", &json!({"name": "Cut", "by": {"type": "offset", "plane": "yz", "offset": 10}})).unwrap();
    assert!(s.latest_result("Pull").unwrap().1);
    s.execute("geometry.face.split", &json!({"name": "Band", "face": {"body": "Block", "face": top}, "datum": "Cut"})).unwrap();
    assert!(!s.latest_result("Pull").unwrap().1);
    s.execute("edit.undo", &json!({})).unwrap();
    assert!(s.latest_result("Pull").unwrap().1);
    // With a mesh of the block that the display group leaves out, the camera still finds the block's result.
    for (body, x) in [("Block", 0.0), ("Other", 100.0)] {
        let corners = [[0, 0, 0], [20, 0, 0], [20, 10, 0], [0, 10, 0], [0, 0, 10], [20, 0, 10], [20, 10, 10], [0, 10, 10]];
        let corners = corners.map(|c: [i32; 3]| [x + f64::from(c[0]), f64::from(c[1]), f64::from(c[2])]);
        s.execute("mesh.block", &json!({"body": body, "kind": "hex8", "corners": corners, "divisions": [1, 1, 1]})).unwrap();
    }
    let other = s.model.body_elements("Other");
    s.execute("results.display_group", &json!({"elements": other})).unwrap();
    assert!(!s.draws_body("Block", &s.hidden_elements(), false));
    let aim = json!({"yaw": 0, "pitch": 0, "target": {"center_of": "mass", "bodies": ["Block"]}, "fit": true});
    let named = crate::view::aim(&s, &crate::view::camera(&aim).unwrap(), fieldcraft_render::Camera::default(), 1.5).unwrap();
    assert!(named.target.dist(centre) < 1e-12, "{:?}", named.target);
}

/// Beside another body of the design and an imported surface, the result is drawn on its own
/// body and the others stay drawn as they are, each once, and either body hidden leaves the
/// rest drawn.
#[test]
fn a_grid_result_keeps_the_other_bodies_beside_it() {
    let two = r#"{"commands": [
        {"command": "sketch.create", "params": {"plane": "XY", "name": "Profile"}},
        {"command": "sketch.line", "params": {"points": [[0, 0], [20, 0], [20, 10], [0, 10]], "closed": true}},
        {"command": "sketch.finish", "params": {}},
        {"command": "solid.extrude", "params": {"distance": 10, "body_name": "Block"}},
        {"command": "sketch.create", "params": {"plane": "XY", "name": "Other"}},
        {"command": "sketch.line", "params": {"points": [[30, 0], [40, 0], [40, 10], [30, 10]], "closed": true}},
        {"command": "sketch.finish", "params": {}},
        {"command": "solid.extrude", "params": {"distance": 10, "body_name": "Beside"}}
    ]}"#;
    let (dir, mut s) = opened(two, "Block", &[("x0", [0.0, 5.0, 5.0]), ("x1", [20.0, 5.0, 5.0])]);
    // A triangle from x = 50 to 60 mm, imported as a surface.
    let stl = dir.path().join("plate.stl");
    let facet = "facet normal 0 0 1
outer loop
vertex 50 0 0
vertex 60 0 0
vertex 50 10 0
endloop
endfacet
";
    std::fs::write(
        &stl,
        format!(
            "solid plate
{facet}endsolid plate
"
        ),
    )
    .unwrap();
    s.execute("geometry.import.mesh", &json!({"path": stl.to_string_lossy()})).unwrap();
    s.run_script(&json!([
        {"command": "model.boundary_condition.create", "params": {"name": "Clamp", "type": "fixed", "target": {"set": "x0"}}},
        {"command": "model.load.create", "params": {"name": "Pull", "type": "pressure", "set": "x1", "magnitude": -PULL}},
        {"command": "model.step.create", "params": {"name": "Pull", "procedure": {"type": "static"}, "boundary_conditions": ["Clamp"], "loads": ["Pull"]}},
    ]))
    .unwrap();
    s.execute("solve.static.grid", &with(small(), json!({"body": "Block"}))).unwrap();
    s.execute("results.contour", &json!({"step": "Pull", "field": "von_mises"})).unwrap();
    s.execute("results.deformed", &json!({"step": "Pull", "show": false})).unwrap();
    let at = crate::view::orientation(&json!({"yaw": -70, "pitch": 18})).unwrap();
    // The triangles drawn in the block (x up to 20 mm) and beside it (from 30 mm), in metres.
    let drawn = |s: &Session| {
        let scene = crate::view::frame(s, &at, 64, 48, &crate::view::Palette::LIGHT, None).scene;
        let within = |t: &fieldcraft_render::SceneTri, lo: f64, hi: f64| t.p.iter().all(|q| q.x >= lo - 1e-9 && q.x <= hi + 1e-9);
        let block: Vec<_> = scene.tris.iter().filter(|t| within(t, 0.0, 0.020)).copied().collect();
        let beside: Vec<_> = scene.tris.iter().filter(|t| within(t, 0.030, 0.040)).copied().collect();
        let imported = scene.tris.iter().filter(|t| within(t, 0.050, 0.060)).count();
        (block, beside, imported)
    };
    let (block, beside, imported) = drawn(&s);
    let samples = s.latest_result("Pull").unwrap().0.grid().unwrap().display.tris.len();
    assert!(block.len() >= samples && !beside.is_empty() && imported == 1, "{} {} {imported}", block.len(), beside.len());
    // The block is drawn once: as its result, none of it in the colour of the body beside it,
    // and with no contour, one triangle a sampled triangle.
    assert!(block.iter().all(|t| t.color != beside[0].color));
    s.execute("results.contour", &json!({"step": "Pull", "field": "none"})).unwrap();
    assert_eq!(drawn(&s).0.len(), samples);
    s.execute("view.hide", &json!({"items": [{"kind": "body", "name": "Block"}]})).unwrap();
    let (block, beside, imported) = drawn(&s);
    assert!(block.is_empty() && !beside.is_empty() && imported == 1);
    s.execute("view.show", &json!({"items": [{"kind": "body", "name": "Block"}]})).unwrap();
    s.execute("view.hide", &json!({"items": [{"kind": "body", "name": "Beside"}]})).unwrap();
    let (block, beside, imported) = drawn(&s);
    assert!(block.len() >= samples && beside.is_empty() && imported == 1);
}

/// A block in tension (S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd ed.,
/// McGraw-Hill 1970, the uniform tension of a prismatic bar): the uniform stress, the stretch
/// σ L / E with its Poisson contraction, the reaction of the held end and the block's volume,
/// to the solver's precision (a linear field is in the cells' space: [`STRESS`]), on the
/// surface and at points asked for.
#[test]
fn a_block_in_tension_has_the_uniform_stress() {
    let (_dir, mut s) = pulled();
    let journal = s.journal.len();
    let r = s.execute("solve.static.grid", &with(small(), json!({"at": [[10, 5, 5], [20, 10, 10], [40, 5, 5]]}))).unwrap();
    assert_eq!(
        (r["step"].as_str(), r["body"].as_str(), r["material"].as_str(), r["degree"].as_u64()),
        (Some("Pull"), Some("Block"), Some("Steel"), Some(2)),
        "{r}"
    );
    assert_eq!(s.journal.len(), journal, "solving does not change the model");
    assert!(r["unknowns"].as_u64().unwrap() > 0 && r["cells"]["cut"].as_u64().unwrap() > 0, "{r}");
    // The tolerance nobody gave: cells of 5 halved once for the one level, the turning degree
    // 2 resolves across a cell, and five facets to the cell's edge.
    let turn = Options { degree: 2, ..Options::new(1.0) }.turn_limit();
    assert!(close(number(&r["tolerance"]), 2.5 * turn / (8.0 * 25.0), 1e-12), "{r}");
    assert_eq!((r["solved_by"].as_str(), r["iterations"].as_u64()), (Some("factorization"), Some(0)), "{r}");
    assert!(r["iteration_error"].is_null() && r["iteration_condition"].is_null(), "{r}");
    // Iterated on, the reply says who solved it. In one cell every function is the cell's own
    // and the iteration has nothing left to find: no step, and still the iteration's. The
    // cells of degree 2 are too few to iterate on: factored after all, after steps.
    for (cell_size, degree, by, steps) in [(5, 3, "iteration", true), (40, 2, "iteration", false), (5, 2, "factorization", true)] {
        let r = s.execute("solve.static.grid", &with(small(), json!({"solver": "iterate", "cell_size": cell_size, "degree": degree}))).unwrap();
        assert_eq!((r["solved_by"].as_str(), r["iterations"].as_u64().unwrap() > 0), (Some(by), steps), "{r}");
        let iterated = by == "iteration";
        assert_eq!((r["iteration_error"].is_number(), r["fallbacks"]["refactored"].as_bool()), (iterated, Some(!iterated)), "{r}");
    }
    assert!(close(number(&r["max_von_mises"]["value"]), PULL, STRESS), "{r}");
    // The far corner moves most: σ L / E along x, ν σ w / E back along y and z.
    let strain = PULL / YOUNG;
    let corner = strain * (20.0f64.powi(2) + 2.0 * (POISSON * 10.0).powi(2)).sqrt();
    assert!(close(number(&r["max_displacement"]["value"]), corner, TRAVEL), "{r}");
    assert_eq!(r["max_displacement"]["at"], json!([20.0, 10.0, 10.0]), "{r}");
    // 100 MPa on 100 mm²: the held end carries it, the faces that only slide carry nothing.
    let force = PULL * 100.0;
    assert!(close(number(&r["applied_total"][0]), force, 1e-9) && close(number(&r["reaction_total"][0]), -force, 1e-6), "{r}");
    assert_eq!(r["reaction_total"][1], 0.0, "{r}");
    let reactions = r["reactions"].as_array().unwrap();
    assert_eq!(reactions.len(), 3, "{r}");
    let held = reactions.iter().find(|x| x["face"] == json!(face(&s, "Block", [0.0, 5.0, 5.0]))).unwrap();
    assert!(close(number(&held["force"][0]), -force, 1e-6), "{r}");
    assert!(close(number(&r["volume"]), 2000.0, 1e-9) && close(number(&r["surface_volume"]), 2000.0, 1e-9), "{r}");
    // ½ σ ε V.
    assert!(close(number(&r["strain_energy"]), 0.5 * PULL * strain * 2000.0, TRAVEL), "{r}");
    assert_eq!((r["units"]["pressure"].as_str(), r["units"]["length"].as_str()), (Some("MPa"), Some("mm")), "{r}");
    // The points asked for: the middle of the block, its far corner, and one outside it.
    let points = r["points"].as_array().unwrap();
    assert_eq!(points.len(), 3, "{r}");
    assert!(close(number(&points[0]["stress"][0]), PULL, STRESS) && close(number(&points[0]["von_mises"]), PULL, STRESS), "{r}");
    assert!(close(number(&points[0]["displacement"][0]), strain * 10.0, TRAVEL), "{r}");
    assert!(close(number(&points[0]["fraction"]), 1.0, 1e-12), "{r}");
    let moved = &points[1]["displacement"];
    assert!(close(number(&moved[0]), strain * 20.0, TRAVEL) && close(number(&moved[1]), -POISSON * strain * 10.0, 10.0 * TRAVEL), "{r}");
    assert!(points[2]["stress"].is_null() && points[2]["displacement"].is_null() && points[2]["at"] == json!([40.0, 5.0, 5.0]), "{r}");
    // Nothing was done other than what was asked.
    let fallbacks = &r["fallbacks"];
    for key in ["joined", "left_out", "refactored"] {
        assert_eq!(fallbacks[key], false, "{key}: {r}");
    }
    for key in ["dropped_gap_levels", "turning_cells", "holding_cells", "unmeasured_cells", "unplaced_pieces", "depth_limited_cells"] {
        assert_eq!(fallbacks[key], 0, "{key}: {r}");
    }
    assert_eq!(number(&fallbacks["fictitious"]), Options::FICTITIOUS, "{r}");
    assert_eq!(r["warnings"], json!([]), "{r}");
}

/// A block hanging from its end in gravity: the held end carries the weight ρ g V.
#[test]
fn gravity_loads_the_volume() {
    let (_dir, mut s) = block();
    s.run_script(&json!([
        {"command": "model.boundary_condition.create", "params": {"name": "Clamp", "type": "fixed", "target": {"set": "x0"}}},
        {"command": "model.load.create", "params": {"name": "Weight", "type": "gravity", "acceleration": [9810, 0, 0]}},
        {"command": "model.step.create", "params": {"name": "Hang", "procedure": {"type": "static"}, "boundary_conditions": ["Clamp"], "loads": ["Weight"]}},
    ]))
    .unwrap();
    let r = s.execute("solve.static.grid", &small()).unwrap();
    let weight = DENSITY * 9810.0 * 2000.0;
    assert!(close(number(&r["applied_total"][0]), weight, 1e-9) && close(number(&r["reaction_total"][0]), -weight, 1e-6), "{r}");
}

/// A total force is spread over its faces, and the clamp carries it; the default grid is a
/// twentieth of the diagonal with one level of refinement, and a tolerance is no finer than
/// the floor of the body's diagonal.
#[test]
fn the_defaults_solve_a_bent_block() {
    let (_dir, mut s) = bent();
    let r = s.execute("solve.static.grid", &json!({"degree": 1, "max_dofs": 20_000})).unwrap();
    let diagonal = (20.0f64.powi(2) + 2.0 * 10.0f64.powi(2)).sqrt();
    assert!(close(number(&r["cell_size"]), diagonal / 20.0, 1e-12), "{r}");
    assert_eq!((r["refine"].as_u64(), r["basis"].as_str(), r["gaps"].as_str()), (Some(1), Some("tensor"), Some("open")), "{r}");
    // What degree 1 asks for on these cells is below the floor.
    assert!((diagonal / 40.0) * Options { degree: 1, ..Options::new(1.0) }.turn_limit() / 200.0 < MIN_RELATIVE_TOLERANCE * diagonal);
    assert!(close(number(&r["tolerance"]), MIN_RELATIVE_TOLERANCE * diagonal, 1e-12), "{r}");
    assert!(close(number(&r["applied_total"][2]), -500.0, 1e-12) && close(number(&r["reaction_total"][2]), 500.0, 1e-6), "{r}");
    // A block has no curved face: nothing is divided.
    assert_eq!(r["cells"]["levels"].as_array().unwrap().len(), 1, "{r}");
}

/// What the solver did other than what was asked is in the reply: a round of refinement that
/// would pass the cap on the unknowns is left out, and levels that do not resolve a curved
/// face leave cells counted.
#[test]
fn the_reply_says_what_the_solver_fell_back_on() {
    let (_dir, mut s) = bent();
    let first = s.execute("solve.static.grid", &small()).unwrap();
    let unknowns = first["unknowns"].as_u64().unwrap();
    assert_eq!(
        (first["adapt"].as_u64(), first["settled"].is_null(), first["fallbacks"]["left_out"].as_bool()),
        (Some(0), true, Some(false)),
        "{first}"
    );
    // A round fits a larger cap and is solved; held to the unknowns of the first solve, it
    // is left out, and the reply is the first solve's with that said.
    let round = s.execute("solve.static.grid", &with(small(), json!({"adapt": 1}))).unwrap();
    assert_eq!((round["adapt"].as_u64(), round["fallbacks"]["left_out"].as_bool()), (Some(1), Some(false)), "{round}");
    assert!(round["unknowns"].as_u64().unwrap() > unknowns && round["settled"].is_number(), "{round}");
    let held = s.execute("solve.static.grid", &with(small(), json!({"adapt": 1, "max_dofs": unknowns}))).unwrap();
    assert_eq!(
        (held["adapt"].as_u64(), held["fallbacks"]["left_out"].as_bool(), held["unknowns"].as_u64()),
        (Some(0), Some(true), Some(unknowns)),
        "{held}"
    );
    let said = held["warnings"].as_array().unwrap();
    assert!(said.iter().any(|w| w.as_str().unwrap().contains("a round of refinement was left out")), "{held}");
    assert_eq!(held["max_displacement"], first["max_displacement"], "{held}");

    // A rod of radius 10 on cells of 40, halved once: the cells of 20 still turn by two
    // radians, eight times what degree 3 resolves.
    let (_dir, mut s) = opened(ROD, "Rod", &[("z0", [0.0, 0.0, 0.0]), ("z1", [0.0, 0.0, 20.0])]);
    s.run_script(&json!([
        {"command": "model.boundary_condition.create", "params": {"name": "Clamp", "type": "fixed", "target": {"set": "z0"}}},
        {"command": "model.load.create", "params": {"name": "Pull", "type": "traction", "set": "z1", "vector": [0, 0, PULL]}},
        {"command": "model.step.create", "params": {"name": "Pull", "procedure": {"type": "static"}, "boundary_conditions": ["Clamp"], "loads": ["Pull"]}},
    ]))
    .unwrap();
    let rod = s.execute("solve.static.grid", &json!({"cell_size": 40, "tolerance": 0.05, "max_dofs": MOST})).unwrap();
    assert!(rod["fallbacks"]["turning_cells"].as_u64().unwrap() > 0, "{rod}");
    assert!(rod["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().contains("curved more tightly than they resolve")), "{rod}");
    // The clamp carries the traction on the end's area, which is that of its facets: a
    // polygon within 0.05 of a circle of radius 10 is short of π r² by 4 t / 3 r at most.
    let pull = number(&rod["applied_total"][2]);
    assert!(close(number(&rod["reaction_total"][2]), -pull, 1e-6), "{rod}");
    let short = 1.0 - pull / (PULL * std::f64::consts::PI * 100.0);
    assert!(short > 0.0 && short <= 4.0 * 0.05 / 30.0, "the end's area is {short:.2e} short: {rod}");
}

/// Each thing the solver can do other than what was asked has its count in `fallbacks` and
/// its sentence in `warnings`, and a solve that did none of them has no sentence.
#[test]
fn every_fallback_has_its_count_and_its_sentence() {
    // A unit cube, clamped below and pressed on from above: the statistics of a real solve.
    let points: Vec<[f64; 3]> = (0..8).map(|i| [(i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64]).collect();
    let triangles =
        [[0, 2, 3], [0, 3, 1], [4, 5, 7], [4, 7, 6], [0, 1, 5], [0, 5, 4], [2, 6, 7], [2, 7, 3], [0, 4, 6], [0, 6, 2], [1, 3, 7], [1, 7, 5]];
    let tags = [0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5];
    let surface = BoundarySurface::new(&points, &triangles, &tags, &SurfaceOptions::default()).unwrap();
    let steel = GridMaterial { young: 2.1e11, poisson: 0.3, density: 0.0 };
    let clamp = [Support { face: 0, fixed: [true; 3], value: [0.0; 3] }];
    let press = [GridLoad::Pressure { face: 1, pressure: 1e6 }];
    let asked = Options { degree: 1, adapt: 3, gaps: 2, ..Options::new(0.5) };
    let limits = fieldcraft_solver::Limits::default();
    let clean = fieldcraft_fcm::solve(&surface, &steel, &clamp, &press, &Options { adapt: 0, gaps: 0, ..asked }, &limits).unwrap().stats;
    let mut warnings = Vec::new();
    let counts = fallbacks(&clean, &asked, &mut warnings);
    assert_eq!(warnings, Vec::<String>::new());
    assert_eq!(counts.as_object().unwrap().len(), 12, "{counts}");

    type Case = (&'static str, fn(&mut Stats), Value, Option<&'static str>);
    let cases: [Case; 12] = [
        ("fictitious", |s| s.fictitious = 1e-6, json!(1e-6), Some("raised from 1e-8 to 1e-6")),
        ("joined", |s| s.joined = true, json!(true), Some("solved with them joined")),
        ("dropped_gap_levels", |s| s.dropped_gap_levels = 1, json!(1), Some("1 of the 2 levels where gaps end were given up")),
        ("left_out", |s| (s.left_out, s.rounds) = (true, 2), json!(true), Some("that of 2 of the 3 rounds")),
        ("refactored", |s| s.refactored = true, json!(true), Some("was factored after all")),
        ("turning_cells", |s| s.turning_cells = 7, json!(7), Some("7 cells hold surface that is curved more tightly")),
        ("holding_cells", |s| s.holding = 5, json!(5), Some("5 cells still hold its two sides together over more than 4 widths")),
        ("unmeasured_cells", |s| s.unmeasured_cells = 4, json!(4), Some("in 4 cells the width of a gap could not be measured")),
        ("unplaced_pieces", |s| s.unplaced_pieces = 3, json!(3), Some("3 pieces of surface bound material too thin")),
        ("depth_limited_cells", |s| s.depth_limited_cells = 2, json!(2), Some("2 cut cells were integrated by an octree that stopped")),
        ("unsettled_parameters", |s| s.unsettled_parameters = 9, json!(9), None),
        ("bounded_parameters", |s| s.bounded_parameters = 8, json!(8), Some("8 Nitsche parameters are twice a bound")),
    ];
    for (key, change, value, says) in cases {
        let mut stats = clean;
        change(&mut stats);
        let mut warnings = Vec::new();
        let counts = fallbacks(&stats, &asked, &mut warnings);
        assert_eq!(counts[key], value, "{key}: {counts}");
        match says {
            Some(says) => assert!(warnings.len() == 1 && warnings[0].contains(says), "{key}: {warnings:?}"),
            None => assert!(warnings.is_empty(), "{key}: {warnings:?}"),
        }
    }
}

/// The form starts with what the command takes when a parameter is left out: solved with the
/// values the form starts with, a step has the reply it has with none given.
#[test]
fn the_form_starts_with_the_defaults() {
    let mut started = serde_json::Map::new();
    for field in super::super::forms::SOLVE_STATIC_GRID {
        if let Some(text) = field.default {
            started.insert(field.key.to_string(), serde_json::from_str(text).unwrap_or_else(|_| json!(text)));
        }
    }
    assert_eq!(
        started.keys().map(String::as_str).collect::<Vec<_>>(),
        ["adapt", "basis", "degree", "find_bonds", "gap_levels", "gaps", "refine", "settle", "solver"]
    );
    assert_eq!((&started["degree"], &started["refine"]), (&json!(Options::DEGREE), &json!(REFINE)));
    let (_dir, mut s) = bent();
    let coarse = json!({"cell_size": 5, "max_dofs": MOST});
    let plain = s.execute("solve.static.grid", &coarse).unwrap();
    assert_eq!(s.execute("solve.static.grid", &with(Value::Object(started), coarse)).unwrap(), plain);
}

/// What the grid does not solve is refused by name, and the model is left as it was.
#[test]
fn what_the_grid_cannot_solve_is_refused() {
    let (_dir, mut s) = pulled();
    let refused = |s: &mut Session, script: Value, params: Value, says: &str| {
        let mut tried = s.clone();
        tried.run_script(&script).unwrap();
        let before = tried.model.clone();
        let e = tried.execute("solve.static.grid", &with(small(), params)).unwrap_err().to_string();
        assert!(e.contains(says), "`{says}` is not in: {e}");
        assert!(e.matches("not supported yet").count() <= 1, "said twice: {e}");
        assert_eq!(tried.model, before);
    };
    let step = |name: &str, bcs: Value, loads: Value| json!({"command": "model.step.create", "params": {"name": name, "procedure": {"type": "static"}, "boundary_conditions": bcs, "loads": loads}});
    // The body and the step.
    refused(&mut s, json!([]), json!({"body": "Nope"}), "there is no body `Nope` (the bodies: `Block`)");
    refused(&mut s, json!([]), json!({"step": "Nope"}), "Nope");
    // Nothing holds the body.
    refused(&mut s, json!([step("Free", json!([]), json!(["Pull"]))]), json!({"step": "Free"}), "holds body `Block` nowhere");
    // A support the grid has no form of.
    let inclined = json!({"command": "model.boundary_condition.create", "params": {"name": "Skew", "type": "symmetry", "target": {"set": "x0"}, "plane": {"normal": [1, 1, 0]}}});
    refused(&mut s, json!([inclined, step("S", json!(["Skew"]), json!([]))]), json!({"step": "S"}), "inclined to the axes");
    let rotation = json!({"command": "model.boundary_condition.create", "params": {"name": "Turn", "type": "displacement", "target": {"set": "x0"}, "values": [null, null, null, 0, null, null]}});
    refused(&mut s, json!([rotation, step("S", json!(["Turn"]), json!([]))]), json!({"step": "S"}), "prescribes rotations only");
    // Two values for one component of one face.
    let moved = json!({"command": "model.boundary_condition.create", "params": {"name": "Move", "type": "displacement", "target": {"set": "x0"}, "values": [0.1, null, null, null, null, null]}});
    refused(
        &mut s,
        json!([moved, step("S", json!(["HoldX", "Move"]), json!([]))]),
        json!({"step": "S"}),
        "prescribe different values for displacement component 1",
    );
    // A load the grid has no form of, and gravity on less than the body.
    let moment = json!({"command": "model.load.create", "params": {"name": "Twist", "type": "moment", "target": {"set": "x1"}, "vector": [1, 0, 0]}});
    refused(&mut s, json!([moment, step("S", json!(["HoldX"]), json!(["Twist"]))]), json!({"step": "S"}), "is a moment load");
    let partial =
        json!({"command": "model.load.create", "params": {"name": "Weight", "type": "gravity", "acceleration": [0, 0, -9810], "set": "x1"}});
    refused(&mut s, json!([partial, step("S", json!(["HoldX"]), json!(["Weight"]))]), json!({"step": "S"}), "is not a set of whole bodies");
    // A set that names the body where a face is asked for.
    let whole = json!({"command": "model.load.create", "params": {"name": "Squeeze", "type": "pressure", "set": "all", "magnitude": 1}});
    refused(&mut s, json!([whole, step("S", json!(["HoldX"]), json!(["Squeeze"]))]), json!({"step": "S"}), "whole faces only");
    // A support on a curved face that holds the motion normal to it.
    let (_rod, mut rod) = opened(ROD, "Rod", &[]);
    let side = json!({"command": "model.set.create", "params": {"name": "side", "geometry": [{"body": "Rod", "face": "F1:side"}]}});
    let slide = json!({"command": "model.boundary_condition.create", "params": {"name": "Slide", "type": "frictionless", "target": {"set": "side"}}});
    refused(
        &mut rod,
        json!([side, slide, step("S", json!(["Slide"]), json!([]))]),
        json!({"tolerance": 0.05}),
        "not supported yet: boundary condition `Slide`",
    );
    // What a static step has no time for: a load and a prescribed displacement that follow an
    // amplitude. One that nothing of the step follows is no reason to refuse.
    let ramp = json!({"command": "model.amplitude.create", "params": {"name": "Ramp", "type": "tabular", "points": [{"time": 0, "value": 0}, {"time": 1, "value": 1}]}});
    let ramped = json!({"command": "model.load.create", "params": {"name": "Ramped", "type": "pressure", "set": "x1", "magnitude": -PULL, "amplitude": "Ramp"}});
    refused(
        &mut s,
        json!([ramp, ramped, step("S", json!(["HoldX"]), json!(["Ramped"]))]),
        json!({"step": "S"}),
        "load `Ramped` follows amplitude `Ramp`, but a static step has no time",
    );
    let driven = json!({"command": "model.boundary_condition.create", "params": {"name": "Driven", "type": "displacement", "target": {"set": "x1"}, "values": [0.1, null, null, null, null, null], "amplitude": "Ramp"}});
    refused(
        &mut s,
        json!([ramp, ramped, driven, step("S", json!(["HoldX", "Driven"]), json!(["Ramped"]))]),
        json!({"step": "S"}),
        "load `Ramped` follows amplitude `Ramp` (and 1 more in this step)",
    );
    refused(
        &mut s,
        json!([ramp, driven, step("S", json!(["HoldX", "Driven"]), json!([]))]),
        json!({"step": "S"}),
        "boundary condition `Driven` follows amplitude `Ramp`, but a static step has no time",
    );
    let mut unused = s.clone();
    unused.run_script(&json!([ramp, ramped])).unwrap();
    unused.execute("solve.static.grid", &small()).unwrap();
    // An initial stress, which a static step on a mesh starts from.
    let mut stressed = s.clone();
    let residual = fieldcraft_model::InitialField::Stress { values: [(1, [1.0, 0.0, 0.0, 0.0, 0.0, 0.0])].into(), source: String::new() };
    stressed.model.set_initial_field("Residual", residual).unwrap();
    refused(&mut stressed, json!([]), json!({}), "not supported yet: initial field `Residual`: initial stresses");
    // More unknowns than the cap allows.
    refused(&mut s, json!([]), json!({"max_dofs": 10}), "limit reached");
    // The solve itself still runs.
    s.execute("solve.static.grid", &small()).unwrap();
}

/// An imported surface is no body the grid solves: with one and no open design the command
/// is not available, and a design is among what it says is missing.
#[test]
fn an_imported_surface_alone_does_not_make_the_command_available() {
    let dir = TempDir::new();
    let path = dir.path().join("tet.stl");
    let corners = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let mut stl = String::from("solid tet\n");
    for triangle in [[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]] {
        stl.push_str("facet normal 0 0 0\nouter loop\n");
        for corner in triangle {
            let [x, y, z]: [u8; 3] = corners[corner];
            stl.push_str(&format!("vertex {x} {y} {z}\n"));
        }
        stl.push_str("endloop\nendfacet\n");
    }
    stl.push_str("endsolid tet\n");
    std::fs::write(&path, stl).unwrap();
    let mut s = Session::default();
    s.execute("geometry.import.mesh", &json!({"path": path.to_string_lossy()})).unwrap();
    assert!(s.design.is_none() && s.surfaces.len() == 1);
    let unavailable = s.availability(&STATIC_GRID).unwrap_err();
    assert!(unavailable.missing.contains(&Missing(Requirement::Design)), "{unavailable}");
    let e = s.execute("solve.static.grid", &json!({})).unwrap_err();
    assert!(matches!(e, EngineError::Unavailable(_)), "{e}");
}

/// A command that was cancelled before it starts stops as cancelled.
#[test]
fn a_cancelled_solve_stops() {
    let (_dir, mut s) = pulled();
    let p = Progress::new();
    p.cancel();
    let e = progress::scoped(Some(p), || s.execute("solve.static.grid", &small())).unwrap_err();
    assert!(e.is_cancelled(), "{e}");
}

/// Hostile parameters are refused, each by what is wrong with it, never by a panic, and the
/// model stays as it was.
#[test]
fn hostile_params_never_panic() {
    let (_dir, mut s) = pulled();
    let before = s.model.clone();
    let big = f64::MAX;
    let many: Vec<[f64; 3]> = vec![[0.0; 3]; MAX_AT + 1];
    let hostile = [
        (json!({"degree": 0}), "`degree`"),
        (json!({"degree": 9}), "`degree`"),
        (json!({"degree": -1}), "`degree`"),
        (json!({"degree": 2.5}), "`degree`"),
        (json!({"degree": "three"}), "`degree`"),
        (json!({"degree": null}), "`degree`"),
        (json!({"cell_size": 0}), "`cell_size`"),
        (json!({"cell_size": -5}), "`cell_size`"),
        (json!({"cell_size": 1e-30}), "`cell_size`"),
        // The smallest cell there is: a grid of 10¹¹ cells, refused before it is built.
        (json!({"cell_size": 0.0025, "max_dofs": 6_000_000}), "limit reached: the grid would have more than"),
        (json!({"cell_size": big}), "`cell_size`"),
        (json!({"cell_size": "small"}), "`cell_size`"),
        (json!({"cell_size": [5]}), "`cell_size`"),
        (json!({"refine": 7}), "`refine`"),
        (json!({"refine": -1}), "`refine`"),
        (json!({"adapt": 7}), "`adapt`"),
        (json!({"gap_levels": 1e30}), "`gap_levels`"),
        (json!({"settle": -0.1}), "`settle`"),
        (json!({"settle": 2}), "`settle`"),
        (json!({"settle": big}), "`settle`"),
        (json!({"basis": "auto"}), "`basis`"),
        (json!({"basis": 3}), "`basis`"),
        (json!({"gaps": "closed"}), "`gaps`"),
        (json!({"gaps": true}), "`gaps`"),
        (json!({"solver": ""}), "`solver`"),
        (json!({"solver": ["factor"]}), "`solver`"),
        (json!({"tolerance": 0}), "`tolerance`"),
        (json!({"tolerance": -1}), "`tolerance`"),
        (json!({"tolerance": 1e-12}), "`tolerance`"),
        (json!({"tolerance": big}), "`tolerance`"),
        (json!({"at": "here"}), "`at`"),
        (json!({"at": [[1, 2]]}), "`at`"),
        (json!({"at": many}), "`at`"),
        (json!({"body": 3}), "`body`"),
        (json!({"body": "x".repeat(100_000)}), "`body`"),
        (json!({"step": 7}), "`step`"),
        (json!({"find_bonds": "yes"}), "`find_bonds`"),
        (json!({"find_bonds": 1}), "`find_bonds`"),
        (json!({"max_dofs": 0}), "`max_dofs`"),
        (json!({"max_dofs": big}), "`max_dofs`"),
        (json!({"max_factor_entries": 0}), "`max_factor_entries`"),
        (json!({"threads": 0}), "`threads`"),
        (json!({"threads": 1e9}), "`threads`"),
        (json!({"nonsense": 1}), "no parameter `nonsense`"),
    ];
    for (params, named) in hostile {
        let asked = with(small(), params);
        let e = s.execute("solve.static.grid", &asked).expect_err(named);
        let said = e.to_string();
        assert!(!matches!(e, EngineError::Internal { .. }) && said.contains(named), "{named}: {said}");
        assert!(said.len() < 2000, "{named}: the message has {} characters", said.len());
        assert_eq!(s.model, before, "{named}");
    }
    // Every level there is, on a block that has nothing to divide: solved or refused.
    if let Err(e) = s.execute("solve.static.grid", &with(small(), json!({"adapt": 6, "refine": 6, "gap_levels": 6}))) {
        assert!(!matches!(e, EngineError::Internal { .. }) && e.to_string().len() < 2000, "{e}");
    }
    assert_eq!(s.model, before);
    // Points far outside the body are read as outside it.
    let far = s.execute("solve.static.grid", &with(small(), json!({"at": [[big, big, big], [-big, 0, 0]]}))).unwrap();
    assert!(far["points"].as_array().unwrap().iter().all(|point| point["stress"].is_null()), "{far}");
}
