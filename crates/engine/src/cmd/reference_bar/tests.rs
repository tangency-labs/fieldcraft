//! The bar of issue #2053: 120 × 8 × 5 mm, E = 120,000 MPa, ν = 0, fixed at x = 0 with −60 MPa
//! pressure on the other end: +0.060 mm, +60 MPa and −2,400 N.

use serde_json::{Value, json};

use crate::Session;

/// The bar meshed with 6 × 1 × 1 hexahedra, its axis along `axis` (0 to 2).
fn bar(kind: &str, poisson: f64) -> Session {
    let mut s = Session::default();
    let corners = [[0, 0, 0], [120, 0, 0], [120, 8, 0], [0, 8, 0], [0, 0, 5], [120, 0, 5], [120, 8, 5], [0, 8, 5]];
    s.run_script(&json!([
        {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
        {"command": "mesh.block", "params": {"body": "Bar", "kind": kind, "corners": corners, "divisions": [6, 1, 1], "faces": {"4": "right", "6": "left", "3": "side"}}},
        {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Bar"}]}},
        {"command": "model.set.create", "params": {"name": "left", "geometry": [{"body": "Bar", "face": "left"}]}},
        {"command": "model.set.create", "params": {"name": "right", "geometry": [{"body": "Bar", "face": "right"}]}},
        {"command": "model.set.create", "params": {"name": "side", "geometry": [{"body": "Bar", "face": "side"}]}},
        {"command": "model.material.create", "params": {"name": "Metal", "elastic": {"type": "isotropic", "young": 120000, "poisson": poisson}}},
        {"command": "model.section.create", "params": {"name": "bar", "set": "all", "material": "Metal", "kind": {"type": "solid"}}},
        {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "left"}}},
        {"command": "model.load.create", "params": {"name": "pull", "type": "pressure", "set": "right", "magnitude": -60}},
        {"command": "model.load.create", "params": {"name": "again", "type": "pressure", "set": "right", "magnitude": -60}},
        {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["pull"]}},
    ]))
    .unwrap();
    s
}

fn check(s: &mut Session) -> Value {
    s.execute("model.check.bar", &json!({"step": "Load", "root": "left", "end": "right"})).unwrap()
}

fn near(v: &Value, want: f64) -> bool {
    v.as_f64().is_some_and(|v| (v - want).abs() <= 1e-8 * want.abs().max(1.0))
}

fn reads(v: &Value, displacement: f64, stress: f64, reaction: f64) -> bool {
    near(&v["displacement"], displacement) && near(&v["stress"], stress) && near(&v["reaction"], reaction)
}

#[test]
fn a_bar_is_predicted_before_the_solve_and_compared_after() {
    for kind in ["hex8", "tet4", "hex20"] {
        let mut s = bar(kind, 0.0);
        let revision = s.revision();
        let r = check(&mut s);
        assert!(r["applies"] == true && r["status"] == "unsolved" && r.get("computed").is_none(), "{kind}: {r}");
        assert!(reads(&r["predicted"], 0.06, 60.0, -2400.0), "{kind}: {r}");
        assert!(near(&r["inputs"]["length"]["value"], 120.0) && near(&r["inputs"]["area"]["value"], 40.0), "{kind}: {r}");
        assert_eq!(r["inputs"]["model_load"]["from"], "load `pull`");
        assert_eq!(s.revision(), revision);
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        let r = check(&mut s);
        assert!(r["status"] == "compared" && reads(&r["computed"], 0.06, 60.0, -2400.0), "{kind}: {r}");
        assert!(reads(&r["difference"], 0.0, 0.0, 0.0), "{kind}: {r}");
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        let si = check(&mut s);
        assert!(si["status"] == "compared" && reads(&si["predicted"], 6e-5, 6e7, -2400.0), "{kind}: {si}");
    }
}

#[test]
fn two_loads_a_stiffer_bar_and_an_entered_load() {
    let mut s = bar("hex8", 0.0);
    s.execute("solve.static", &json!({"step": "Load"})).unwrap();
    s.execute("model.step.activate", &json!({"step": "Load", "loads": ["again"], "active": true})).unwrap();
    let r = check(&mut s);
    assert!(r["status"] == "stale" && r.get("difference").is_none() && reads(&r["predicted"], 0.12, 120.0, -4800.0), "{r}");
    // Twice the load on twice the stiffness: the displacement alone would not tell.
    s.execute("model.material.edit", &json!({"name": "Metal", "elastic": {"type": "isotropic", "young": 240000, "poisson": 0}})).unwrap();
    s.execute("solve.static", &json!({"step": "Load"})).unwrap();
    assert!(reads(&check(&mut s)["computed"], 0.06, 120.0, -4800.0));
    let p = json!({"step": "Load", "root": "left", "end": "right", "expected_load": "2.4 kN"});
    let r = s.execute("model.check.bar", &p).unwrap();
    assert!(r["load_used"] == "expected_load" && near(&r["inputs"]["model_load"]["value"], 4800.0), "{r}");
    assert!(near(&r["predicted"]["reaction"], -2400.0) && near(&r["difference"]["reaction"], -2400.0), "{r}");
    let p = json!({"step": "Load", "root": "left", "end": "right", "expected_load": 0});
    let r = s.execute("model.check.bar", &p).unwrap();
    assert!(near(&r["difference"]["reaction"], -4800.0) && r["relative_error"]["reaction"].is_null(), "{r}");
    // Two loads whose sum is no number, with or without an entered one.
    for name in ["pull", "again"] {
        s.execute("model.load.edit", &json!({"name": name, "type": "force", "target": {"set": "right"}, "vector": [1e308, 0, 0]})).unwrap();
    }
    for p in [json!({"step": "Load", "root": "left", "end": "right"}), json!({"step": "Load", "root": "left", "end": "right", "expected_load": 1})] {
        assert!(s.execute("model.check.bar", &p).unwrap_err().to_string().contains("sum of the step's loads"), "{p}");
    }
}

/// A total on the end's four nodes gives each a quarter. So does a uniform traction on one
/// quadrilateral face; on two triangles it gives the nodes they share twice the others'.
#[test]
fn a_total_on_the_end_nodes_is_a_traction_on_one_face_only() {
    for (kind, applies) in [("hex8", true), ("tet4", false)] {
        let mut s = bar(kind, 0.0);
        let nodes = s.model.resolve_set("right").unwrap().nodes;
        assert_eq!(nodes.len(), 4);
        s.run_script(&json!([
            {"command": "model.set.create", "params": {"name": "corners", "nodes": nodes}},
            {"command": "model.load.edit", "params": {"name": "pull", "type": "force", "target": {"set": "corners"}, "vector": [2400, 0, 0]}},
        ]))
        .unwrap();
        let r = check(&mut s);
        assert_eq!(r["applies"], applies, "{kind}: {r}");
        if applies {
            assert!(reads(&r["predicted"], 0.06, 60.0, -2400.0), "{r}");
        }
    }
}

/// Three conditions that hold one direction each are a clamp; two of them are not.
#[test]
fn conditions_hold_the_root_together() {
    let mut s = bar("hex8", 0.0);
    for (name, values) in [
        ("x", json!([0, null, null, null, null, null])),
        ("y", json!([null, 0, null, null, null, null])),
        ("z", json!([null, null, 0, null, null, null])),
    ] {
        let p = json!({"name": name, "type": "displacement", "target": {"set": "left"}, "values": values});
        s.execute("model.boundary_condition.create", &p).unwrap();
    }
    s.execute("model.step.edit", &json!({"name": "Load", "boundary_conditions": ["x", "y", "z"]})).unwrap();
    let r = check(&mut s);
    assert!(r["applies"] == true && reads(&r["predicted"], 0.06, 60.0, -2400.0), "{r}");
    // A static step has no time to follow an amplitude at.
    let points = [0.0, 1.0].into_iter().map(|time| fieldcraft_model::AmplitudePoint { time, value: 1.0 }).collect();
    s.model.add_amplitude("ramp", fieldcraft_model::Amplitude::Tabular { points }).unwrap();
    s.model.set_boundary_condition_amplitude("y", Some("ramp")).unwrap();
    let r = check(&mut s);
    assert!(r["applies"] == false && r["reasons"].to_string().contains("`y` follows an amplitude"), "{r}");
    s.model.set_boundary_condition_amplitude("y", None).unwrap();
    s.execute("model.step.edit", &json!({"name": "Load", "boundary_conditions": ["x", "y"]})).unwrap();
    let r = check(&mut s);
    assert!(r["applies"] == false && r["reasons"].to_string().contains("not held in all three directions"), "{r}");
}

/// Labels of a mesh that is gone may still fit the shape; a result of another kind is stale first.
#[test]
fn stale_sets_and_results_are_named() {
    let mut s = bar("hex8", 0.0);
    s.execute("model.material.edit", &json!({"name": "Metal", "elastic": {"type": "isotropic", "young": 120000, "poisson": 0}, "density": 7.85e-9}))
        .unwrap();
    s.execute("model.step.edit", &json!({"name": "Load", "procedure": {"type": "frequency", "modes": 1}, "loads": []})).unwrap();
    s.execute("solve.frequency", &json!({"step": "Load"})).unwrap();
    s.execute("model.step.edit", &json!({"name": "Load", "procedure": {"type": "static"}, "loads": ["pull"]})).unwrap();
    let r = check(&mut s);
    assert!(r["applies"] == true && r["status"] == "stale", "{r}");
    s.execute("model.load.create", &json!({"name": "unused", "type": "pressure", "set": "side", "magnitude": 1})).unwrap();
    s.model.mark_sets_stale(&["side".into()], "a remesh replaced its mesh");
    assert_eq!(check(&mut s)["applies"], true, "the step does not use that set");
    s.model.mark_sets_stale(&["left".into()], "a remesh replaced its mesh");
    let r = check(&mut s);
    assert!(r["applies"] == false && r["reasons"].to_string().contains("set `left` lists labels"), "{r}");
}

/// Each change makes the bar another problem: no number is quoted, and the reason is named.
#[test]
fn what_is_not_the_bar_is_named() {
    let refused = |s: &mut Session, why: &str| {
        let r = check(s);
        assert!(r["applies"] == false && r.get("predicted").is_none() && r["reasons"].to_string().contains(why), "{why}: {r}");
    };
    // ν = 0.3 with the sides held: the constrained modulus acts, though the geometry is the same.
    let mut s = bar("hex8", 0.3);
    refused(&mut s, "ν = 0.3");
    let run = |s: &mut Session, id: &str, p: Value| s.execute(id, &p).map(|_| ()).unwrap();
    let mut s = bar("hex8", 0.0);
    run(
        &mut s,
        "model.boundary_condition.create",
        json!({"name": "wall", "type": "displacement", "target": {"set": "side"}, "values": [null, 0, null, null, null, null]}),
    );
    run(&mut s, "model.step.activate", json!({"step": "Load", "boundary_conditions": ["wall"], "active": true}));
    refused(&mut s, "boundary condition `wall`");
    let mut s = bar("hex8", 0.0);
    run(&mut s, "model.load.create", json!({"name": "push", "type": "force", "target": {"set": "right"}, "vector": [1, 1, 0]}));
    run(&mut s, "model.step.activate", json!({"step": "Load", "loads": ["push"], "active": true}));
    refused(&mut s, "load `push`");
    // A tapered bar keeps its bounding box and loses its constant section.
    let mut s = bar("hex8", 0.0);
    let middle = s.model.nodes().iter().find(|(_, n)| (n.xyz[0] - 0.06).abs() < 1e-9 && n.xyz[1] == 0.0 && n.xyz[2] == 0.0).map(|(l, _)| *l).unwrap();
    run(&mut s, "mesh.node.move", json!({"nodes": [middle], "to": [60, 1, 0], "on_geometry": false}));
    refused(&mut s, "not on a side of one rectangular bar");
    // Two tetrahedra of the same nodes inside the bar share all their faces with each other.
    let mut s = bar("hex8", 0.0);
    for (label, xyz) in [(901, [5, 2, 1]), (902, [9, 2, 1]), (903, [5, 5, 1]), (904, [5, 2, 3])] {
        run(&mut s, "mesh.node.add", json!({"label": label, "xyz": xyz}));
    }
    for label in [901, 902] {
        run(&mut s, "mesh.element.add", json!({"label": label, "kind": "tet4", "nodes": [901, 902, 903, 904]}));
    }
    refused(&mut s, "lie on the same side of the face they share");
    // An end that is a side, and the root for both.
    let mut s = bar("hex8", 0.0);
    let r = s.execute("model.check.bar", &json!({"step": "Load", "root": "left", "end": "side"})).unwrap();
    assert_eq!(r["applies"], false);
    let r = s.execute("model.check.bar", &json!({"step": "Load", "root": "left", "end": "left"})).unwrap();
    assert_eq!(r["applies"], false);
}
