//! The column of issue #2058: 240 mm long, 12 × 8 mm, E = 200,000 MPa, ν = 0, meshed as its half
//! with 12 × 3 × 2 hex20: 17,545.96 N by Euler, 17,507.56 N with the shear of κ = 5/6.

use serde_json::{Value, json};

use crate::Session;

/// The half column with the section `[y, z]`, pressed by `pressure`.
fn column([w, h]: [f64; 2], pressure: f64, buckle: Value) -> Session {
    let l = 120.0;
    let corners = [[0., 0., 0.], [l, 0., 0.], [l, w, 0.], [0., w, 0.], [0., 0., h], [l, 0., h], [l, w, h], [0., w, h]];
    let mut s = Session::default();
    s.run_script(&json!([
        {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
        {"command": "mesh.block", "params": {"body": "Column", "kind": "hex20", "corners": corners, "divisions": [12, 3, 2], "faces": {"4": "pinned", "6": "middle", "3": "side"}}},
        {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Column"}]}},
        {"command": "model.set.create", "params": {"name": "middle", "geometry": [{"body": "Column", "face": "middle"}]}},
        {"command": "model.set.create", "params": {"name": "pinned", "geometry": [{"body": "Column", "face": "pinned"}]}},
        {"command": "model.set.create", "params": {"name": "side", "geometry": [{"body": "Column", "face": "side"}]}},
        {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 200000, "poisson": 0}}},
        {"command": "model.section.create", "params": {"name": "column", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
        {"command": "model.boundary_condition.create", "params": {"name": "mirror", "type": "symmetry", "target": {"set": "middle"}, "plane": "x"}},
        {"command": "model.boundary_condition.create", "params": {"name": "pin", "type": "displacement", "target": {"set": "pinned"}, "values": [null, 0, 0, null, null, null]}},
        {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "middle"}}},
        {"command": "model.load.create", "params": {"name": "press", "type": "pressure", "set": "pinned", "magnitude": pressure}},
        {"command": "model.load.create", "params": {"name": "sideways", "type": "pressure", "set": "side", "magnitude": 1}},
        {"command": "model.step.create", "params": {"name": "Buckle", "procedure": buckle, "boundary_conditions": ["mirror", "pin"], "loads": ["press"]}},
    ]))
    .unwrap();
    s
}

fn two_modes() -> Value {
    json!({"type": "buckle", "modes": 2})
}

fn check_length(s: &mut Session, length: f64) -> Value {
    let params = json!({"step": "Buckle", "midspan": "middle", "end": "pinned", "full_length": length, "shear_factor": 5.0 / 6.0});
    s.execute("model.check.column", &params).unwrap()
}

fn check(s: &mut Session) -> Value {
    check_length(s, 240.0)
}

fn near(v: &Value, want: f64, tolerance: f64) -> bool {
    v.as_f64().is_some_and(|v| (v - want).abs() <= tolerance * want.abs())
}

#[test]
fn a_half_column_is_predicted_before_the_solve_and_compared_after() {
    // Twice the pressure is half the load factor and the same force.
    for pressure in [1.0, 2.0] {
        let mut s = column([12.0, 8.0], pressure, two_modes());
        let r = check(&mut s);
        assert!(r["applies"] == true && r["status"] == "unsolved" && near(&r["reference_load"]["force"], 96.0 * pressure, 1e-9), "{r}");
        let [weak, strong] = [&r["axes"][0], &r["axes"][1]];
        assert!(near(&weak["second_moment"], 512.0, 1e-9) && near(&strong["second_moment"], 1152.0, 1e-9), "{r}");
        assert!(near(&weak["deflects_along"][2].as_f64().map(f64::abs).into(), 1.0, 1e-9), "{r}");
        assert!(near(&weak["euler"]["force"], 17_545.96, 1e-6) && near(&weak["shear_corrected"]["force"], 17_507.56, 1e-6), "{r}");
        assert!(near(&weak["euler"]["load_factor"], 17_545.96 / (96.0 * pressure), 1e-6), "{r}");

        s.execute("solve.buckle", &json!({"step": "Buckle"})).unwrap();
        let r = check(&mut s);
        let [weak, strong] = [&r["axes"][0], &r["axes"][1]];
        assert!(r["status"] == "compared" && weak["computed"]["mode"] == 1 && strong["computed"]["mode"] == 2, "{r}");
        // A beam estimate of a solid: within a thousandth with the shear, a few without.
        assert!(near(&weak["computed"]["force"], 17_507.56, 1e-3) && near(&weak["computed"]["pressure"], 17_507.56 / 96.0, 1e-3), "{r}");
        assert!(weak["relative_error"]["euler"].as_f64().is_some_and(|e| (-5e-3..0.0).contains(&e)), "{r}");
        assert!(strong["relative_error"]["shear_corrected"].as_f64().is_some_and(|e| e.abs() < 5e-3), "{r}");
    }
}

#[test]
fn a_square_section_bends_any_way_and_a_shift_can_pass_the_first_mode() {
    let mut s = column([8.0, 8.0], 1.0, two_modes());
    s.execute("solve.buckle", &json!({"step": "Buckle"})).unwrap();
    let r = check(&mut s);
    assert!(r["axes"].as_array().is_some_and(|a| a.len() == 1) && r["axes"][0]["deflects_along"].is_null(), "{r}");
    assert!(r["status"] == "compared" && r["axes"][0]["computed"]["mode"] == 1, "{r}");

    // Above both first half-waves (about 182 and 410): what is left has three.
    let mut s = column([12.0, 8.0], 1.0, json!({"type": "buckle", "modes": 1, "shift": 1000}));
    s.execute("solve.buckle", &json!({"step": "Buckle"})).unwrap();
    let r = check(&mut s);
    assert!(r["status"] == "not_identified" && r["axes"][0]["computed"].is_null(), "{r}");
    assert!(r["notes"].to_string().contains("2 load factor(s) between 0 and the shift"), "{r}");
}

/// A modulus whose π²-fold is no number still has its estimate; one that is no number is refused.
#[test]
fn the_largest_moduli_have_estimates_or_are_refused() {
    let stiff = json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 1e302, "poisson": 0}});
    let mut s = column([12.0, 8.0], 1.0, two_modes());
    let usual = check(&mut s)["axes"][0]["euler"]["force"].as_f64().unwrap();
    s.execute("model.material.edit", &stiff).unwrap();
    let r = check(&mut s);
    assert!(near(&r["axes"][0]["euler"]["force"], usual * 5e296, 1e-9) && r["axes"][1]["shear_corrected"]["pressure"].is_number(), "{r}");
    let mut s = column([12.0, 8.0], 1e-20, two_modes());
    s.execute("model.material.edit", &stiff).unwrap();
    let p = json!({"step": "Buckle", "midspan": "middle", "end": "pinned", "full_length": 240});
    assert!(s.execute("model.check.column", &p).unwrap_err().to_string().contains("range of a number"));
}

#[test]
fn another_problem_gets_reasons_and_no_estimate() {
    let mut s = column([12.0, 8.0], 1.0, two_modes());
    // The mesh's own length would make the load four times too large.
    let r = check_length(&mut s, 120.0);
    assert!(r["applies"] == false && r.get("axes").is_none() && r["reasons"].to_string().contains("not twice"), "{r}");
    let changes = [
        (json!({"loads": ["sideways"], "active": true}), "`sideways` is not a uniform axial load"),
        (json!({"boundary_conditions": ["clamp"], "active": true}), "not held along the axis alone"),
        (json!({"boundary_conditions": ["mirror"], "active": false}), "not held along the axis alone"),
        (json!({"boundary_conditions": ["pin"], "active": false}), "the pinned end is not held"),
    ];
    for (mut change, reason) in changes {
        let mut s = column([12.0, 8.0], 1.0, two_modes());
        change["step"] = json!("Buckle");
        s.execute("model.step.activate", &change).unwrap();
        let r = check(&mut s);
        assert!(r["applies"] == false && r["reasons"].to_string().contains(reason), "{reason}: {r}");
    }
    // A buckling step has no time to follow an amplitude at.
    let points = [0.0, 1.0].into_iter().map(|time| fieldcraft_model::AmplitudePoint { time, value: 1.0 }).collect();
    s.model.add_amplitude("ramp", fieldcraft_model::Amplitude::Tabular { points }).unwrap();
    s.model.set_boundary_condition_amplitude("pin", Some("ramp")).unwrap();
    let r = check(&mut s);
    assert!(r["applies"] == false && r["reasons"].to_string().contains("`pin` follows an amplitude"), "{r}");
    // Two loads that are numbers and whose sum is not.
    let mut s = column([12.0, 8.0], 1.0, two_modes());
    for name in ["one", "two"] {
        let p = json!({"name": name, "type": "force", "target": {"set": "pinned"}, "vector": [-1e308, 0, 0]});
        s.execute("model.load.create", &p).unwrap();
    }
    s.execute("model.step.edit", &json!({"name": "Buckle", "loads": ["one", "two"]})).unwrap();
    let p = json!({"step": "Buckle", "midspan": "middle", "end": "pinned", "full_length": 240});
    assert!(s.execute("model.check.column", &p).unwrap_err().to_string().contains("sum of the step's loads"));
    // One whose pressure on the 12 × 8 mm section is not.
    s.execute("model.step.edit", &json!({"name": "Buckle", "loads": ["one"]})).unwrap();
    assert!(s.execute("model.check.column", &p).unwrap_err().to_string().contains("pressure of the step's loads"));
    let r = check(&mut column([12.0, 8.0], -1.0, two_modes()));
    assert!(r["applies"] == false && r["reasons"].to_string().contains("does not press"), "{r}");
    // A column a little off its axis, whose supports are along X, Y and Z.
    let mut s = column([12.0, 8.0], 1.0, two_modes());
    let (sin, cos) = 0.001_f64.sin_cos();
    for (label, [x, y, z]) in s.model.nodes().iter().map(|(l, n)| (*l, n.xyz)).collect::<Vec<_>>() {
        s.model.set_node(label, [cos * x - sin * y, sin * x + cos * y, z]).unwrap();
    }
    let r = check(&mut s);
    assert!(r["applies"] == false && r["reasons"].to_string().contains("does not run along X, Y or Z"), "{r}");
    let zero = json!({"step": "Buckle", "midspan": "middle", "end": "pinned", "full_length": 0});
    assert!(s.execute("model.check.column", &zero).is_err());
}
