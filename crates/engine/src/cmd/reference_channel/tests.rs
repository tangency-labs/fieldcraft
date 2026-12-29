//! The channel of issue #2060: a 12 mm gap, 1000 kg/m³, 0.1 Pa·s and 0.2 m/s²: 0.036 m/s at its
//! peak and 0.024 m/s on average.

use serde_json::{Value, json};

use crate::Session;

const GAP: f64 = 0.012;

fn channel(cells: u32, acceleration: f64, end_time: f64, extra: Value) -> Session {
    let dx = GAP / f64::from(cells);
    let mut domain = json!({
        "name": "Channel", "material": "Oil", "min": [0, 0, 0], "max": [dx, GAP, dx], "spacing": dx, "acceleration": [acceleration, 0, 0],
        "faces": {"x_min": {"type": "periodic"}, "x_max": {"type": "periodic"}, "z_min": {"type": "periodic"}, "z_max": {"type": "periodic"}},
    });
    for (k, v) in extra.as_object().into_iter().flatten() {
        domain[k.as_str()] = v.clone();
    }
    let mut s = Session::default();
    // Δt = Δx²/(6ν).
    let procedure = json!({"type": "fluid", "domain": "Channel", "end_time": end_time, "time_step": dx * dx / 6e-4, "frames": 1});
    s.run_script(&json!([
        {"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}},
        {"command": "model.material.create", "params": {"name": "Oil", "density": 1000, "fluid": {"type": "newtonian", "viscosity": 0.1}}},
        {"command": "model.material.create", "params": {"name": "Paint", "density": 1000, "fluid": {"type": "power_law", "consistency": 0.1, "index": 0.5}}},
        {"command": "model.fluid_domain.create", "params": domain},
        {"command": "model.step.create", "params": {"name": "Run", "procedure": procedure}},
    ]))
    .unwrap();
    s
}

fn check(s: &mut Session) -> Value {
    s.execute("model.check.channel", &json!({"step": "Run"})).unwrap()
}

fn near(v: &Value, want: f64, tolerance: f64) -> bool {
    v.as_f64().is_some_and(|v| (v - want).abs() <= tolerance)
}

#[test]
fn a_channel_is_predicted_at_its_cell_centres_and_compared_there() {
    for (cells, drive) in [(8, 0.2), (16, 0.2), (16, -0.2)] {
        let sign = f64::signum(drive);
        let mut s = channel(cells, drive, 2.88, json!({}));
        let r = check(&mut s);
        assert!(r["applies"] == true && r["status"] == "unsolved" && r["settling"]["settled"] == true, "{r}");
        assert!(near(&r["predicted"]["peak"], sign * 0.036, 1e-12) && near(&r["predicted"]["mean"], sign * 0.024, 1e-12), "{r}");
        s.execute("solve.fluid", &json!({"step": "Run"})).unwrap();
        let r = check(&mut s);
        assert!(r["status"] == "compared" && near(&r["difference"]["largest"], 0.0, 1e-8), "{cells} {drive}: {r}");
        // The peak lies between two samples: the parabola through them finds it.
        assert!(near(&r["computed"]["extremum"]["value"], sign * 0.036, 1e-8) && near(&r["computed"]["extremum"]["position"], 0.006, 1e-6), "{r}");
        if cells == 16 {
            assert!(near(&r["predicted"]["samples"][7], sign * 0.035_859_375, 1e-10), "{r}");
            assert!(near(&r["computed"]["sample_mean"], sign * 0.024_046_875, 1e-8), "{r}");
        }
    }
}

#[test]
fn a_run_too_short_is_not_compared_and_an_edit_withdraws_the_result() {
    let mut s = channel(16, 0.2, 0.09, json!({}));
    let r = check(&mut s);
    assert!(r["settling"]["settled"] == false && r["settling"]["remaining"].as_f64().is_some_and(|x| (0.5..0.6).contains(&x)), "{r}");
    s.execute("solve.fluid", &json!({"step": "Run"})).unwrap();
    let r = check(&mut s);
    assert!(r["status"] == "developing" && r.get("difference").is_none() && near(&r["computed"]["extremum"]["value"], 0.01604, 1e-4), "{r}");
    s.execute("model.material.create", &json!({"name": "Other", "density": 1})).unwrap();
    let r = check(&mut s);
    assert!(r["status"] == "stale" && r.get("computed").is_none(), "{r}");
}

#[test]
fn another_flow_gets_reasons_and_no_velocity() {
    let periodic = json!({"type": "periodic"});
    let cases = [
        (json!({"material": "Paint"}), "not Newtonian"),
        (json!({"acceleration": [0, 0, 0]}), "no acceleration"),
        (json!({"acceleration": [0.2, 0.1, 0]}), "not along one axis"),
        (json!({"acceleration": [0, 0.2, 0]}), "not along one axis"),
        (json!({"faces": {"x_min": periodic, "x_max": periodic}}), "two opposite no-slip walls"),
        (
            json!({"faces": {"x_min": periodic, "x_max": periodic, "z_min": periodic, "z_max": periodic, "y_max": {"type": "moving_wall", "velocity": [1, 0, 0]}}}),
            "two opposite no-slip walls",
        ),
    ];
    for (extra, reason) in cases {
        let r = check(&mut channel(8, 0.2, 2.88, extra));
        assert!(r["applies"] == false && r.get("predicted").is_none() && r["reasons"].to_string().contains(reason), "{reason}: {r}");
    }
}
