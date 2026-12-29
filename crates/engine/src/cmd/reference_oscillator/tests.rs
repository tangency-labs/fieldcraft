//! The oscillator of issue #2059: 2 kg on 800 N/m and 8 N s/m under 16 N, sampled at 10, 20 and
//! 30 rad/s: ωₙ = 20 rad/s, the peak at √392 rad/s and −0.1i m at the middle sample.

use std::f64::consts::TAU;

use serde_json::{Value, json};

use crate::Session;

/// What a test changes of the oscillator.
struct Case {
    dashpot: Option<f64>,
    force: [f64; 3],
    sweep: [f64; 2],
    damping: Value,
    spring: Value,
}

impl Default for Case {
    fn default() -> Case {
        Case {
            dashpot: Some(8.0),
            force: [16.0, 0.0, 0.0],
            sweep: [10.0 / TAU, 30.0 / TAU],
            damping: json!({}),
            spring: json!({"name": "k", "type": "spring", "first": {"set": "n"}, "direction": {"dof": 1}, "stiffness": 800}),
        }
    }
}

fn shake(case: &Case) -> Session {
    let mut s = Session::default();
    let mut script = vec![
        json!({"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}}),
        json!({"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}}),
        json!({"command": "model.set.create", "params": {"name": "n", "nodes": [1]}}),
        json!({"command": "model.mass.create", "params": {"name": "m", "target": {"set": "n"}, "mass": 2}}),
        json!({"command": "model.spring.create", "params": case.spring}),
        json!({"command": "model.boundary_condition.create", "params": {"name": "yz", "type": "displacement", "target": {"set": "n"}, "values": [null, 0, 0, null, null, null]}}),
        json!({"command": "model.load.create", "params": {"name": "F", "type": "force", "target": {"set": "n"}, "vector": case.force}}),
        json!({"command": "model.step.create", "params": {"name": "Shake", "procedure": {"type": "harmonic", "start_hz": case.sweep[0], "stop_hz": case.sweep[1], "points": 3, "damping": case.damping}, "boundary_conditions": ["yz"], "loads": ["F"]}}),
    ];
    if let Some(c) = case.dashpot {
        script.push(json!({"command": "model.spring.create", "params": {"name": "c", "type": "dashpot", "first": {"set": "n"}, "direction": {"dof": 1}, "coefficient": c}}));
    }
    s.run_script(&Value::Array(script)).unwrap();
    s
}

fn check(s: &mut Session) -> Value {
    s.execute("model.check.oscillator", &json!({"step": "Shake"})).unwrap()
}

fn near(v: &Value, want: f64) -> bool {
    v.as_f64().is_some_and(|v| (v - want).abs() <= 1e-9 * want.abs().max(1.0))
}

fn warns(r: &Value, text: &str) -> bool {
    r["warnings"].as_array().is_some_and(|w| w.len() == 1 && w[0].as_str().is_some_and(|w| w.contains(text)))
}

#[test]
fn an_oscillator_is_predicted_before_the_solve_and_compared_after() {
    let mut s = shake(&Case::default());
    let revision = s.revision();
    let r = check(&mut s);
    assert!(r["applies"] == true && r["status"] == "unsolved" && r["direction"] == "x" && r["warnings"] == json!([]), "{r}");
    assert!(near(&r["natural"]["angular_frequency"], 20.0) && near(&r["natural"]["frequency"], 20.0 / TAU), "{r}");
    assert!(near(&r["peak"]["angular_frequency"], 392.0_f64.sqrt()) && near(&r["peak"]["amplitude"], 2.0 / 396.0_f64.sqrt()), "{r}");
    assert!(near(&r["sampled_peak"]["frequency"], 20.0 / TAU) && near(&r["sampled_peak"]["amplitude"], 0.1), "{r}");
    // 16/(600 + 80i), then 16/(160i).
    let p = &r["predicted"];
    assert!(near(&p["real"][0], 9600.0 / 366_400.0) && near(&p["imag"][0], -1280.0 / 366_400.0), "{r}");
    assert!(near(&p["real"][1], 0.0) && near(&p["imag"][1], -0.1) && near(&p["phase"][1], -TAU / 4.0), "{r}");
    assert_eq!(s.revision(), revision);

    s.execute("solve.harmonic", &json!({"step": "Shake"})).unwrap();
    let r = check(&mut s);
    assert!(r["status"] == "compared" && near(&r["computed"]["imag"][1], -0.1) && near(&r["largest_relative_difference"], 0.0), "{r}");
    s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
    let mm = check(&mut s);
    assert!(near(&mm["predicted"]["imag"][1], -100.0) && near(&mm["computed"]["imag"][1], -100.0), "{mm}");
    assert!(near(&mm["natural"]["frequency"], 20.0 / TAU) && near(&mm["inputs"]["stiffness"]["value"], 0.8), "{mm}");
    s.execute("model.mass.create", &json!({"name": "more", "target": {"set": "n"}, "mass": 1})).unwrap();
    let r = check(&mut s);
    assert!(r["status"] == "stale" && r.get("difference").is_none(), "{r}");
}

/// Turning the force round turns the response round at the same amplitude: only the real and
/// imaginary parts show it at once.
#[test]
fn a_reversed_force_and_the_same_oscillator_built_another_way() {
    let mut s = shake(&Case { force: [-16.0, 0.0, 0.0], ..Case::default() });
    let r = check(&mut s);
    assert!(near(&r["predicted"]["imag"][1], 0.1) && near(&r["predicted"]["amplitude"][1], 0.1), "{r}");
    // A spring at 45° to X of twice the stiffness, and αm for the dashpot.
    let slanted = json!({"name": "k", "type": "spring", "first": {"set": "n"}, "direction": {"vector": [1, 1, 0]}, "stiffness": 1600});
    let mut s = shake(&Case { dashpot: None, damping: json!({"alpha": 4}), spring: slanted, ..Case::default() });
    s.execute("solve.harmonic", &json!({"step": "Shake"})).unwrap();
    let r = check(&mut s);
    assert!(near(&r["inputs"]["stiffness"]["value"], 800.0) && near(&r["inputs"]["damping"]["value"], 8.0), "{r}");
    assert!(near(&r["predicted"]["imag"][1], -0.1) && near(&r["largest_relative_difference"], 0.0), "{r}");
}

#[test]
fn the_sweep_is_judged_before_the_solve() {
    let r = check(&mut shake(&Case { sweep: [1.0, 2.0], ..Case::default() }));
    assert!(warns(&r, "outside the sweep") && r["peak"]["in_sweep"] == false, "{r}");
    // c² above 2mk: no interior peak.
    let r = check(&mut shake(&Case { dashpot: Some(60.0), ..Case::default() }));
    assert!(warns(&r, "too heavy") && r["peak"].is_null() && near(&r["sampled_peak"]["frequency"], 10.0 / TAU), "{r}");
    let r = check(&mut shake(&Case { dashpot: None, ..Case::default() }));
    assert!(warns(&r, "is the natural frequency of an undamped") && r["predicted"]["real"][1].is_null() && r["peak"]["amplitude"].is_null(), "{r}");
    let r = check(&mut shake(&Case { dashpot: None, sweep: [3.0, 5.0], ..Case::default() }));
    assert!(warns(&r, "nothing damps") && r["predicted"]["real"][1].is_number(), "{r}");
    // A force along a held axis alone.
    let mut s = shake(&Case { force: [0.0, 16.0, 0.0], ..Case::default() });
    s.execute("solve.harmonic", &json!({"step": "Shake"})).unwrap();
    let r = check(&mut s);
    assert!(warns(&r, "the response is zero") && r["peak"].is_null() && r["sampled_peak"].is_null(), "{r}");
    assert!(r["status"] == "compared" && near(&r["predicted"]["amplitude"][1], 0.0) && near(&r["computed"]["real"][1], 0.0), "{r}");
}

#[test]
fn another_problem_gets_reasons_and_no_prediction() {
    let node = |label: u32| json!({"label": label, "xyz": [label, 0, 0]});
    type Change = Vec<(&'static str, Value)>;
    let changes: Vec<(&str, Change)> = vec![
        (
            "not on one",
            vec![
                ("mesh.node.add", node(2)),
                ("model.set.create", json!({"name": "other", "nodes": [2]})),
                ("model.mass.create", json!({"name": "second", "target": {"set": "other"}, "mass": 1})),
            ],
        ),
        ("are free, not one", vec![("model.step.activate", json!({"step": "Shake", "boundary_conditions": ["yz"], "active": false}))]),
    ];
    for (reason, change) in changes {
        let mut s = shake(&Case::default());
        for (id, params) in change {
            s.execute(id, &params).unwrap();
        }
        let r = check(&mut s);
        assert!(r["applies"] == false && r.get("predicted").is_none() && r["reasons"].to_string().contains(reason), "{reason}: {r}");
    }
    let r = check(&mut shake(&Case { damping: json!({"structural": 0.02}), ..Case::default() }));
    assert!(r["applies"] == false && r["reasons"].to_string().contains("structural damping"), "{r}");
    assert!(shake(&Case::default()).execute("model.check.oscillator", &json!({"step": "None"})).is_err());
}

/// A reference point turns as well as moves: its rotary inertia is a second degree of freedom. Without
/// one, the same model is the oscillator.
#[test]
fn rotary_inertia_is_refused() {
    for (inertia, applies) in [(json!([1, 2, 3, 0, 0, 0]), false), (Value::Null, true)] {
        let at = json!({"reference_point": "RP"});
        let mut mass = json!({"name": "m", "target": at, "mass": 2});
        if !inertia.is_null() {
            mass["inertia"] = inertia;
        }
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}},
            {"command": "model.reference_point.create", "params": {"name": "RP", "xyz": [0, 0, 0]}},
            {"command": "model.mass.create", "params": mass},
            {"command": "model.spring.create", "params": {"name": "k", "type": "spring", "first": at, "direction": {"dof": 1}, "stiffness": 800}},
            {"command": "model.boundary_condition.create", "params": {"name": "yz", "type": "displacement", "target": at, "values": [null, 0, 0, null, null, null]}},
            {"command": "model.load.create", "params": {"name": "F", "type": "force", "target": at, "vector": [16, 0, 0]}},
            {"command": "model.step.create", "params": {"name": "Shake", "procedure": {"type": "harmonic", "start_hz": 1, "stop_hz": 2, "points": 3}, "boundary_conditions": ["yz"], "loads": ["F"]}},
        ]))
        .unwrap();
        let r = check(&mut s);
        assert_eq!(r["applies"], applies, "{r}");
        assert!(applies || r["reasons"].to_string().contains("point mass `m` has rotary inertia"), "{r}");
    }
}
