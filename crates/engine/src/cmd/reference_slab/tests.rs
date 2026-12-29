//! The slab of issue #2054: 60 × 20 × 10 mm, k = 30 W/(m K), 80 °C to 20 °C: 30 mW/mm² along X,
//! +6,000 mW into the hot end and −6,000 mW at the cold one.

use serde_json::{Value, json};

use crate::Session;

fn slab(hot: f64, cold: f64) -> Session {
    let mut s = Session::default();
    let corners = [[0, 0, 0], [60, 0, 0], [60, 20, 0], [0, 20, 0], [0, 0, 10], [60, 0, 10], [60, 20, 10], [0, 20, 10]];
    s.run_script(&json!([
        {"command": "model.units", "params": {"system": "mm-t-s-N-MPa", "temperature": "°C"}},
        {"command": "mesh.block", "params": {"body": "Slab", "kind": "hex8", "corners": corners, "divisions": [6, 2, 1], "faces": {"4": "right", "6": "left", "3": "side"}}},
        {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Slab"}]}},
        {"command": "model.set.create", "params": {"name": "left", "geometry": [{"body": "Slab", "face": "left"}]}},
        {"command": "model.set.create", "params": {"name": "right", "geometry": [{"body": "Slab", "face": "right"}]}},
        {"command": "model.set.create", "params": {"name": "side", "geometry": [{"body": "Slab", "face": "side"}]}},
        {"command": "model.material.create", "params": {"name": "Metal", "thermal": {"conductivity": "30 W/(m*K)"}}},
        {"command": "model.section.create", "params": {"name": "slab", "set": "all", "material": "Metal", "kind": {"type": "solid"}}},
        {"command": "model.boundary_condition.create", "params": {"name": "first", "type": "temperature", "target": {"set": "left"}, "value": hot}},
        {"command": "model.boundary_condition.create", "params": {"name": "second", "type": "temperature", "target": {"set": "right"}, "value": cold}},
        {"command": "model.step.create", "params": {"name": "Heat", "procedure": {"type": "heat_transfer"}, "boundary_conditions": ["first", "second"]}},
    ]))
    .unwrap();
    s
}

fn check(s: &mut Session) -> Value {
    s.execute("model.check.slab", &json!({"step": "Heat", "root": "left", "end": "right"})).unwrap()
}

fn near(v: &Value, want: f64) -> bool {
    v.as_f64().is_some_and(|v| (v - want).abs() <= 1e-7 * want.abs().max(1.0))
}

fn reads(v: &Value, flux: f64, root: f64, end: f64) -> bool {
    near(&v["flux"], flux) && near(&v["root_rate"], root) && near(&v["end_rate"], end)
}

/// Swapping the temperatures keeps the middle and the balance, and turns the heat round.
#[test]
fn the_direction_of_the_heat_is_predicted_and_compared() {
    for (hot, cold, sign) in [(80.0, 20.0, 1.0), (20.0, 80.0, -1.0)] {
        let mut s = slab(hot, cold);
        let r = check(&mut s);
        assert!(r["applies"] == true && r["status"] == "unsolved", "{r}");
        assert!(reads(&r["predicted"], 30.0 * sign, 6000.0 * sign, -6000.0 * sign) && near(&r["predicted"]["middle_temperature"], 50.0), "{r}");
        assert!(near(&r["inputs"]["root_temperature"]["value"], hot), "{r}");
        s.execute("solve.heat", &json!({"step": "Heat"})).unwrap();
        let r = check(&mut s);
        assert!(r["status"] == "compared" && reads(&r["computed"], 30.0 * sign, 6000.0 * sign, -6000.0 * sign), "{r}");
        assert!(near(&r["computed"]["balance"], 0.0) && near(&r["difference"]["temperature"]["value"], 0.0), "{r}");
        assert!(near(&r["relative_error"]["end_rate"], 0.0), "{r}");
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        let si = check(&mut s);
        assert!(reads(&si["computed"], 3e4 * sign, 6.0 * sign, -6.0 * sign) && si["status"] == "compared", "{si}");
    }
}

#[test]
fn equal_ends_have_absolute_differences_only_and_an_edit_withdraws_them() {
    let mut s = slab(50.0, 50.0);
    s.execute("solve.heat", &json!({"step": "Heat"})).unwrap();
    let r = check(&mut s);
    assert!(reads(&r["predicted"], 0.0, 0.0, 0.0) && near(&r["difference"]["root_rate"], 0.0), "{r}");
    assert!(r["relative_error"]["root_rate"].is_null() && r["relative_error"]["flux"].is_null(), "{r}");
    // Against a zero prediction the rates themselves must be (nearly) zero.
    assert!(r["difference"]["root_rate"].as_f64().is_some_and(|v| v.abs() < 1e-9), "{r}");
    assert!(r["difference"]["end_rate"].as_f64().is_some_and(|v| v.abs() < 1e-9), "{r}");
    s.execute("model.boundary_condition.edit", &json!({"name": "second", "type": "temperature", "target": {"set": "right"}, "value": 20})).unwrap();
    let r = check(&mut s);
    assert!(r["status"] == "stale" && r.get("difference").is_none() && near(&r["predicted"]["flux"], 15.0), "{r}");
}

/// The middle of two huge temperatures is a number, though their sum is not; a flux beyond the
/// range of a number is refused and not quoted as null.
#[test]
fn predictions_are_numbers_or_refused() {
    let mut s = slab(80.0, 20.0);
    s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
    for name in ["first", "second"] {
        let set = if name == "first" { "left" } else { "right" };
        let p = json!({"name": name, "type": "temperature", "target": {"set": set}, "value": 1e308});
        s.execute("model.boundary_condition.edit", &p).unwrap();
    }
    let r = check(&mut s);
    assert!(r["applies"] == true && near(&r["predicted"]["flux"], 0.0), "{r}");
    assert!(r["predicted"]["middle_temperature"].as_f64().is_some_and(|t| (t / 1e308 - 1.0).abs() < 1e-9), "{r}");
    let mut s = slab(80.0, 20.0);
    s.execute("model.material.edit", &json!({"name": "Metal", "thermal": {"conductivity": "1e308 W/(m*K)"}})).unwrap();
    let r = s.execute("model.check.slab", &json!({"step": "Heat", "root": "left", "end": "right"}));
    assert!(r.is_err_and(|e| e.to_string().contains("beyond the range")));
}

#[test]
fn what_is_not_the_slab_is_named() {
    let refused = |s: &mut Session, why: &str| {
        let r = check(s);
        assert!(r["applies"] == false && r.get("predicted").is_none() && r["reasons"].to_string().contains(why), "{why}: {r}");
    };
    let mut s = slab(80.0, 20.0);
    s.execute("model.load.create", &json!({"name": "air", "type": "convection", "set": "side", "film": 1, "sink": 20})).unwrap();
    assert_eq!(check(&mut s)["applies"], true, "a load no step has does not act");
    s.execute("model.step.activate", &json!({"step": "Heat", "loads": ["air"], "active": true})).unwrap();
    refused(&mut s, "load `air`");
    let mut s = slab(80.0, 20.0);
    s.execute("model.step.activate", &json!({"step": "Heat", "boundary_conditions": ["second"], "active": false})).unwrap();
    refused(&mut s, "whole face of `right`");
}
