//! The cantilever of issue #2057: 120 × 6 × 12 mm, E = 200,000 MPa, ν = 0.3, −120 N along Z over
//! the end: −0.400 mm in bending, −0.40312 mm with the shear of κ = 5/6.

use serde_json::{Value, json};

use crate::Session;

/// The cantilever with its axes turned `turn` times (x to y to z to x), its section `[y, z]`.
fn cantilever(kind: &str, divisions: [u32; 3], [w, h]: [f64; 2], turn: usize) -> Session {
    let at = |v: [f64; 3]| -> [f64; 3] { [0, 1, 2].map(|i| v[(i + 3 - turn) % 3]) };
    let l = 120.0;
    let corners = [[0., 0., 0.], [l, 0., 0.], [l, w, 0.], [0., w, 0.], [0., 0., h], [l, 0., h], [l, w, h], [0., w, h]].map(at);
    let mut s = Session::default();
    s.run_script(&json!([
        {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
        {"command": "mesh.block", "params": {"body": "Beam", "kind": kind, "corners": corners, "divisions": divisions, "faces": {"4": "tip", "6": "root"}}},
        {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Beam"}]}},
        {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "Beam", "face": "root"}]}},
        {"command": "model.set.create", "params": {"name": "tip", "geometry": [{"body": "Beam", "face": "tip"}]}},
        {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 200000, "poisson": 0.3}}},
        {"command": "model.section.create", "params": {"name": "beam", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
        {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
        {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": at([0., 0., -120.])}},
        {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["push"]}},
    ]))
    .unwrap();
    s
}

fn check(s: &mut Session) -> Value {
    s.execute("model.check.cantilever", &json!({"step": "Load", "root": "root", "end": "tip", "shear_factor": 5.0 / 6.0})).unwrap()
}

fn near(v: &Value, want: f64, tolerance: f64) -> bool {
    v.as_f64().is_some_and(|v| (v - want).abs() <= tolerance * want.abs())
}

#[test]
fn the_estimates_tell_a_stiff_mesh_from_a_good_one() {
    let mut coarse = cantilever("hex8", [6, 1, 2], [6.0, 12.0], 0);
    let r = check(&mut coarse);
    assert!(r["applies"] == true && r["status"] == "unsolved" && r["direction"] == json!([0.0, 0.0, 1.0]), "{r}");
    assert!(near(&r["inputs"]["second_moment"]["value"], 864.0, 1e-9), "{r}");
    // P L / (κ G A) = −120 · 120 / (5/6 · 200000/2.6 · 72) = −0.00312.
    assert!(near(&r["estimate"]["bending"], -0.4, 1e-9) && near(&r["estimate"]["total"], -0.40312, 1e-9), "{r}");
    coarse.execute("solve.static", &json!({"step": "Load"})).unwrap();
    let r = check(&mut coarse);
    // Two fully integrated linear elements through the depth: less than half the estimate.
    assert!(r["status"] == "compared" && r["computed"].as_f64().is_some_and(|u| u < 0.0 && u > -0.2), "{r}");
    let mut fine = cantilever("hex20", [12, 1, 2], [6.0, 12.0], 0);
    fine.execute("solve.static", &json!({"step": "Load"})).unwrap();
    let r = check(&mut fine);
    assert!(near(&r["computed"], -0.40312, 0.02) && r["relative_error"]["total"].as_f64().is_some_and(|e| e.abs() < 0.02), "{r}");
}

/// Turning the model with its load changes nothing; swapping the section's sides does.
#[test]
fn only_the_section_changes_the_estimate() {
    for turn in 0..3 {
        let r = check(&mut cantilever("hex8", [6, 1, 2], [6.0, 12.0], turn));
        assert!(near(&r["estimate"]["bending"], -0.4, 1e-9), "{turn}: {r}");
    }
    let r = check(&mut cantilever("hex8", [6, 2, 1], [12.0, 6.0], 0));
    assert!(near(&r["inputs"]["second_moment"]["value"], 216.0, 1e-9) && near(&r["estimate"]["bending"], -1.6, 1e-9), "{r}");
}

#[test]
fn what_is_not_the_cantilever_is_named() {
    let mut s = cantilever("hex8", [6, 1, 2], [6.0, 12.0], 0);
    let without = s.execute("model.check.cantilever", &json!({"step": "Load", "root": "root", "end": "tip"})).unwrap();
    assert!(without["estimate"]["shear"].is_null() && without["estimate"]["total"].is_null(), "{without}");
    assert!(s.execute("model.check.cantilever", &json!({"step": "Load", "root": "root", "end": "tip", "shear_factor": 0})).is_err());
    s.execute("model.load.create", &json!({"name": "skew", "type": "force", "target": {"set": "tip"}, "vector": [0, 60, 0]})).unwrap();
    s.execute("model.step.activate", &json!({"step": "Load", "loads": ["skew"], "active": true})).unwrap();
    let r = check(&mut s);
    assert!(r["applies"] == false && r.get("estimate").is_none() && r["reasons"].to_string().contains("one side of the section"), "{r}");
    // However large it is: its squares are beyond the range of a number.
    let mut s = cantilever("hex8", [6, 1, 2], [6.0, 12.0], 0);
    s.execute("model.load.edit", &json!({"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [1e160, 1e160, 1e160]})).unwrap();
    let r = check(&mut s);
    assert!(r["applies"] == false && r["reasons"].to_string().contains("one side of the section"), "{r}");
    // A table of a thermal property leaves the stiffness as it is.
    let mut s = cantilever("hex8", [6, 1, 2], [6.0, 12.0], 0);
    let thermal = json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200000, "poisson": 0.3}, "thermal": {"conductivity": 50},
        "temperature_dependent": {"conductivity": [[20, 50], [200, 45]]}});
    s.execute("model.material.edit", &thermal).unwrap();
    assert!(near(&check(&mut s)["estimate"]["bending"], -0.4, 1e-9));
    // A total on the nodes of an end of one face is spread evenly; on those of two faces it is not.
    for (divisions, applies) in [([6, 1, 1], true), ([6, 1, 2], false)] {
        let mut s = cantilever("hex8", divisions, [6.0, 12.0], 0);
        let nodes = s.model.resolve_set("tip").unwrap().nodes;
        s.execute("model.set.create", &json!({"name": "corners", "nodes": nodes})).unwrap();
        s.execute("model.load.edit", &json!({"name": "push", "type": "force", "target": {"set": "corners"}, "vector": [0, 0, -120]})).unwrap();
        let r = check(&mut s);
        assert_eq!(r["applies"], applies, "{r}");
        assert!(!applies || near(&r["estimate"]["bending"], -0.4, 1e-9), "{r}");
    }
    // A force on one corner is eccentric.
    let mut s = cantilever("hex8", [6, 1, 2], [6.0, 12.0], 0);
    let corner = s.model.resolve_set("tip").unwrap().nodes[0];
    s.execute("model.set.create", &json!({"name": "corner", "nodes": [corner]})).unwrap();
    s.execute("model.load.edit", &json!({"name": "push", "type": "force", "target": {"set": "corner"}, "vector": [0, 0, -120]})).unwrap();
    let r = check(&mut s);
    assert!(r["applies"] == false && r["reasons"].to_string().contains("load `push`"), "{r}");
}
