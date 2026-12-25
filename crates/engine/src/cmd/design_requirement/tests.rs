use super::*;
use crate::cmd::solve::tests::{cantilever, chained_bar};

fn need(s: &mut Session, p: Value) {
    s.execute("model.requirement.create", &p).unwrap_or_else(|e| panic!("{p}: {e}"));
}

fn evaluate(s: &mut Session) -> Value {
    s.execute("results.requirements", &json!({})).unwrap()
}

/// The row of requirement `name` for `step`.
fn row_of(r: &Value, name: &str, step: &str) -> Value {
    let rows = r["rows"].as_array().unwrap();
    rows.iter().find(|x| x["requirement"] == name && x["step"] == step).unwrap_or_else(|| panic!("no row {name}, {step}: {r}")).clone()
}

fn near(v: &Value, want: f64) -> bool {
    v.as_f64().is_some_and(|v| (v - want).abs() <= 1e-9 * want.abs().max(1.0))
}

/// The 10 × 1 × 1 cantilever (E 1000 MPa, 1 N across its tip): Euler–Bernoulli's P L³ / (3 E I) = 4 mm and
/// Timoshenko's shear 1.2 P L / (G A) = 0.024 mm. Limits either side of the reached value give the two
/// answers with the formula's margin; the base's reaction is the load.
#[test]
fn a_cantilever_against_limits_either_side() {
    let mut s = Session::default();
    cantilever(&mut s);
    let tip = |take: &str| json!({"type": "field", "field": "displacement", "set": "tip", "take": take});
    need(
        &mut s,
        json!({"name": "Loose", "quantity": tip("max"), "bound": "max", "limit": "4.4 mm", "steps": ["Bend"], "source": "drawing 4711, note 7"}),
    );
    need(&mut s, json!({"name": "Tight", "quantity": tip("max"), "bound": "max", "limit": 3.9}));
    need(&mut s, json!({"name": "Factored", "quantity": tip("max"), "bound": "max", "limit": 4.4, "factor": 1.5}));
    need(&mut s, json!({"name": "Base", "quantity": {"type": "reaction", "set": "root", "part": "fz"}, "bound": "max", "limit": 1.25}));
    need(&mut s, json!({"name": "First", "quantity": {"type": "frequency", "mode": 1}, "bound": "min", "limit": 1e-3}));
    // The limit is stored in metres.
    assert!((s.model.design_requirement("Loose").unwrap().limit - 0.0044).abs() < 1e-15);

    let r = evaluate(&mut s);
    assert_eq!((&r["all_met"], &r["summary"]), (&json!(false), &json!({"met": 0, "not_met": 0, "not_evaluated": 5})), "{r}");
    assert_eq!(row_of(&r, "Loose", "Bend")["reason"], "the step is not solved");

    s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
    s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
    let r = evaluate(&mut s);
    let loose = row_of(&r, "Loose", "Bend");
    let reached = loose["value"].as_f64().unwrap();
    assert!((reached - 4.024).abs() < 0.01 * 4.024, "{reached}");
    assert_eq!((&loose["status"], &loose["unit"], &loose["limit"]), (&json!("met"), &json!("mm"), &json!(4.4)));
    assert!(near(&loose["margin"], 4.4 / reached - 1.0), "{loose}");
    // Where it is: a node of the tip, at x = 10 mm.
    assert_eq!((&loose["nodes"], loose["xyz"][0].as_f64()), (&json!(4), Some(10.0)));
    let tight = row_of(&r, "Tight", "Bend");
    assert!(tight["status"] == "not_met" && near(&tight["margin"], 3.9 / reached - 1.0), "{tight}");
    let factored = row_of(&r, "Factored", "Bend");
    assert!(factored["status"] == "not_met" && near(&factored["margin"], 4.4 / (1.5 * reached) - 1.0), "{factored}");
    let base = row_of(&r, "Base", "Bend");
    assert!(near(&base["value"], 1.0) && near(&base["margin"], 0.25) && base["unit"] == "N", "{base}");
    assert_eq!(row_of(&r, "First", "Modes")["status"], "met");
    // Without `steps`, only the steps that give the quantity have a row.
    assert_eq!(r["rows"].as_array().unwrap().len(), 5, "{r}");
    assert_eq!(r["record"]["elements"], json!({"hex8": 10}));

    // The same limits in another unit system.
    s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
    let r = evaluate(&mut s);
    let loose = row_of(&r, "Loose", "Bend");
    assert!(near(&loose["limit"], 0.0044) && near(&loose["value"], reached / 1000.0) && loose["unit"] == "m", "{loose}");
}

/// An answer never outlives what it was read from: a changed load, a deleted step, a missing yield
/// strength and a set without values are all "not evaluated", by name.
#[test]
fn nothing_is_met_that_is_not_known() {
    let mut s = Session::default();
    cantilever(&mut s);
    need(&mut s, json!({"name": "Tip", "quantity": {"type": "field", "field": "displacement", "take": "max"}, "bound": "max", "limit": 100}));
    need(&mut s, json!({"name": "Yield", "quantity": {"type": "field", "field": "safety_factor", "take": "min"}, "bound": "min", "limit": 1.5}));
    s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
    let reason = |s: &mut Session, name: &str| {
        let r = evaluate(s);
        assert_eq!(r["all_met"], false, "{r}");
        let row = r["rows"].as_array().unwrap().iter().find(|x| x["requirement"] == name).unwrap().clone();
        assert!(row["status"] == "not_evaluated" && row["value"].is_null() && row["margin"].is_null(), "{row}");
        row["reason"].as_str().unwrap().to_string()
    };
    assert!(reason(&mut s, "Yield").contains("Mat"), "the material without a strength is named");
    s.execute("model.material.strength", &json!({"name": "Mat", "yield": 1000})).unwrap();
    s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
    let r = evaluate(&mut s);
    assert_eq!((&r["all_met"], &r["summary"]["met"]), (&json!(true), &json!(2)), "{r}");

    // Adding or editing a requirement keeps the result; a changed load does not.
    s.execute(
        "model.requirement.edit",
        &json!({"name": "Tip", "quantity": {"type": "field", "field": "displacement", "take": "max"}, "bound": "max", "limit": 50}),
    )
    .unwrap();
    assert_eq!(evaluate(&mut s)["all_met"], true);
    s.execute("model.load.edit", &json!({"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -100]})).unwrap();
    assert!(reason(&mut s, "Tip").contains("stale"));
    s.execute("edit.undo", &json!({})).unwrap();
    assert_eq!(evaluate(&mut s)["all_met"], true, "undo brings the solved state back");

    s.execute("model.requirement.edit", &json!({"name": "Tip", "quantity": {"type": "field", "field": "displacement", "take": "max"}, "bound": "max", "limit": 50, "steps": ["Bend"]})).unwrap();
    s.execute("model.rename", &json!({"kind": "step", "from": "Bend", "to": "Lift"})).unwrap();
    assert_eq!(s.model.design_requirement("Tip").unwrap().steps, ["Lift"]);
    s.execute("model.step.delete", &json!({"name": "Lift"})).unwrap();
    assert!(reason(&mut s, "Tip").contains("`Lift` is not in the model"));
    assert!(reason(&mut s, "Yield").contains("no step"));
}

/// A bar pulled to 0.05 mm and let back to 0.02 mm: the end state would meet a limit of 0.03 mm
/// that the part broke on the way.
#[test]
fn the_worst_saved_state_counts_not_the_last() {
    let mut s = Session::default();
    chained_bar(&mut s);
    s.run_script(&json!([
        {"command": "model.step.delete", "params": {"name": "Service"}},
        {"command": "model.step.edit", "params": {"name": "Preload", "procedure": {"type": "nonlinear_static", "nonlinear_geometry": false, "initial_increment": 0.25, "max_increment": 0.25, "load_path": [[0, 0], [0.5, 1], [1, 0.4]]}}},
        {"command": "solve.nonlinear", "params": {"step": "Preload"}},
    ]))
    .unwrap();
    let pull = json!({"type": "field", "field": "displacement_x", "set": "x10", "take": "max"});
    need(&mut s, json!({"name": "Travel", "quantity": pull, "bound": "max", "limit": 0.03}));
    // The support pulls back hardest at the peak too.
    need(&mut s, json!({"name": "Pull", "quantity": {"type": "reaction", "set": "x10", "part": "fx"}, "bound": "max", "limit": 1e6}));
    let r = evaluate(&mut s);
    let travel = row_of(&r, "Travel", "Preload");
    assert!(travel["status"] == "not_met" && near(&travel["value"], 0.05), "{travel}");
    let peak = travel["frame"].as_u64().unwrap();
    let pull = row_of(&r, "Pull", "Preload");
    assert_eq!((pull["frame"].as_u64(), &pull["status"]), (Some(peak), &json!("met")), "{pull}");
}

/// Saved with the model, undone with it, and deleted by name; its set is held.
#[test]
fn requirements_are_part_of_the_model() {
    let mut s = Session::default();
    cantilever(&mut s);
    need(
        &mut s,
        json!({"name": "Tip", "quantity": {"type": "field", "field": "displacement", "set": "tip", "take": "max"}, "bound": "max", "limit": 0.5, "factor": 2, "source": "note 7"}),
    );
    let dir = crate::tests::TempDir::new();
    let path = dir.path().join("arm.fieldcraft");
    s.execute("file.save", &json!({"path": path.to_str().unwrap()})).unwrap();
    let mut t = Session::default();
    t.execute("file.open", &json!({"path": path.to_str().unwrap()})).unwrap();
    assert_eq!(t.model.design_requirements(), s.model.design_requirements());
    assert!(s.execute("model.set.delete", &json!({"name": "tip"})).unwrap_err().to_string().contains("requirement `Tip`"));
    s.execute("model.requirement.delete", &json!({"name": "Tip"})).unwrap();
    s.execute("edit.undo", &json!({})).unwrap();
    assert_eq!(t.model.design_requirements(), s.model.design_requirements());
}

/// A temperature has a limit but no ratio, and its limit follows the unit's zero.
#[test]
fn a_temperature_is_compared_without_a_margin() {
    let r: DesignRequirement = {
        let mut s = Session::default();
        need(&mut s, json!({"name": "Hot", "quantity": {"type": "field", "field": "temperature", "take": "max"}, "bound": "max", "limit": "120 °C"}));
        s.model.design_requirement("Hot").unwrap().clone()
    };
    assert!((r.limit - 393.15).abs() < 1e-9, "{}", r.limit);
    assert!(r.assess(393.0).unwrap().met && !r.assess(394.0).unwrap().met);
}

#[test]
fn hostile_params_never_panic() {
    let mut s = Session::default();
    cantilever(&mut s);
    let field = |f: &str| json!({"type": "field", "field": f, "take": "max"});
    for bad in [
        json!({}),
        json!({"name": "R"}),
        json!({"name": "R", "quantity": field("displacement"), "bound": "max"}),
        json!({"name": "R", "quantity": field("nope"), "bound": "max", "limit": 1}),
        json!({"name": "R", "quantity": field("contact_status"), "bound": "max", "limit": 1}),
        json!({"name": "R", "quantity": field("displacement"), "bound": "between", "limit": 1}),
        json!({"name": "R", "quantity": field("displacement"), "bound": "max", "limit": "1 MPa"}),
        json!({"name": "R", "quantity": field("displacement"), "bound": "max", "limit": 1, "factor": 0}),
        json!({"name": "R", "quantity": field("temperature"), "bound": "max", "limit": 400, "factor": 1.5}),
        json!({"name": "R", "quantity": field("displacement"), "bound": "max", "limit": 1, "steps": ["Nope"]}),
        json!({"name": "R", "quantity": {"type": "field", "field": "displacement", "set": "nope", "take": "max"}, "bound": "max", "limit": 1}),
        json!({"name": "R", "quantity": {"type": "frequency", "mode": 0}, "bound": "min", "limit": 1}),
        json!({"name": "R", "quantity": {"type": "mass"}, "bound": "max", "limit": 1}),
        json!({"name": "R", "quantity": {"type": "reaction", "set": "root", "part": "fq"}, "bound": "max", "limit": 1}),
    ] {
        assert!(s.execute("model.requirement.create", &bad).is_err(), "{bad}");
    }
    assert!(s.model.design_requirements().is_empty());
    need(&mut s, json!({"name": "Ninth", "quantity": {"type": "frequency", "mode": 9}, "bound": "min", "limit": 1}));
    assert!(s.execute("results.requirements", &json!({"names": ["Nope"]})).is_err());
    s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
    let row = row_of(&evaluate(&mut s), "Ninth", "Modes");
    assert!(row["reason"].as_str().is_some_and(|r| r.contains("4 modes")), "{row}");
}
