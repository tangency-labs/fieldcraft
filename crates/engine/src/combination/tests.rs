//! Load combinations through the commands: the bar of issue 1779 against its direct solution,
//! every results command that takes a step's name, staleness, files, undo and the refusals. The
//! solver's own sums are checked against beam theory in `crates/solver/tests/combine.rs`.

use std::sync::Arc;

use serde_json::{Value, json};

use crate::tests::TempDir;
use crate::{Session, StepResult};

fn run(s: &mut Session, id: &str, params: Value) -> Value {
    s.execute(id, &params).unwrap_or_else(|e| panic!("{id} {params}: {e}"))
}

fn refused(s: &mut Session, id: &str, params: Value) -> String {
    let before = s.model.clone();
    let e = match s.execute(id, &params) {
        Ok(v) => panic!("{id} {params} gave {v}"),
        Err(e) => e.to_string(),
    };
    assert_eq!(s.model, before, "a refusal changes nothing");
    e
}

/// The bar of issue 1779, 200 × 20 × 20 mm of hex8 with one end fixed, `n` its divisions: 1000 N
/// along it in step `S0`, 100 N across it in step `S1`. Not solved.
fn bar(n: [u32; 3]) -> Session {
    let mut s = Session::default();
    for (id, p) in [
        ("model.units", json!({"system": "mm-t-s-N-MPa"})),
        (
            "mesh.block",
            json!({"body": "Bar", "kind": "hex8", "divisions": n, "faces": {"6": "root", "4": "tip"},
                "corners": [[0, 0, 0], [200, 0, 0], [200, 20, 0], [0, 20, 0], [0, 0, 20], [200, 0, 20], [200, 20, 20], [0, 20, 20]]}),
        ),
        ("model.set.create", json!({"name": "all", "geometry": [{"body": "Bar"}]})),
        ("model.set.create", json!({"name": "root", "geometry": [{"body": "Bar", "face": "root"}]})),
        ("model.set.create", json!({"name": "tip", "geometry": [{"body": "Bar", "face": "tip"}]})),
        ("model.material.create", json!({"name": "Steel", "density": 7.85e-9, "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})),
        ("model.section.create", json!({"name": "S", "set": "all", "material": "Steel", "kind": {"type": "solid"}})),
        ("model.boundary_condition.create", json!({"name": "clamp", "type": "fixed", "target": {"set": "root"}})),
        ("model.load.create", json!({"name": "L0", "type": "force", "target": {"set": "tip"}, "vector": [1000, 0, 0]})),
        ("model.load.create", json!({"name": "L1", "type": "force", "target": {"set": "tip"}, "vector": [0, 100, 0]})),
        ("model.step.create", step("S0", &["L0"])),
        ("model.step.create", step("S1", &["L1"])),
    ] {
        run(&mut s, id, p);
    }
    s
}

fn step(name: &str, loads: &[&str]) -> Value {
    json!({"name": name, "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": loads})
}

fn combination(name: &str, terms: &[(&str, f64)]) -> Value {
    json!({"name": name, "terms": terms.iter().map(|(s, f)| json!({"step": s, "factor": f})).collect::<Vec<_>>()})
}

/// The bar, coarse, solved, with the combination `Sum` = `S0` + `S1`.
fn solved() -> Session {
    let mut s = bar([4, 1, 1]);
    run(&mut s, "solve.run", json!({}));
    run(&mut s, "model.combination.create", combination("Sum", &[("S0", 1.0), ("S1", 1.0)]));
    s
}

/// The combination is the direct solution of both loads to 1e-10, and its von Mises stress at the
/// corner is above the larger one of the two steps (what an envelope of them shows).
#[test]
fn the_bar_of_the_issue() {
    let mut s = bar([20, 4, 4]);
    run(&mut s, "model.step.create", step("Both", &["L0", "L1"]));
    run(&mut s, "model.combination.create", combination("Sum", &[("S0", 1.0), ("S1", 1.0)]));
    run(&mut s, "solve.run", json!({}));
    let at = json!([[50, 0, 0], [50, 20, 20], [100, 20, 0]]);
    let mut probe = |step: &str| run(&mut s, "solve.probe", json!({"step": step, "at": at}))["nodes"].clone();
    let (axial, side, both, sum) = (probe("S0"), probe("S1"), probe("Both"), probe("Sum"));
    let mises = |v: &Value, i: usize| v[i]["von_mises"].as_f64().unwrap();
    assert!((mises(&sum, 0) - 12.418).abs() < 5e-4, "{}", mises(&sum, 0));
    let envelope = mises(&axial, 0).max(mises(&side, 0));
    assert!((envelope - 9.925).abs() < 5e-4 && (mises(&axial, 0) - 2.5).abs() < 5e-4, "{envelope}");
    // Where the stresses cancel it is below the larger one of the steps.
    assert!((mises(&sum, 1) - 7.435).abs() < 5e-4 && (mises(&sum, 2) - 4.132).abs() < 5e-4);
    for i in 0..3 {
        for key in ["displacement", "stress", "principal"] {
            let read =
                |v: &Value| v[i][key].as_array().unwrap_or_else(|| panic!("{key}: {v}")).iter().map(|x| x.as_f64().unwrap()).collect::<Vec<_>>();
            let (a, b) = (read(&sum), read(&both));
            let size = b.iter().fold(0.0f64, |m, x| m.max(x.abs()));
            assert!(a.iter().zip(&b).all(|(x, y)| (x - y).abs() <= 1e-10 * size), "{key}: {a:?} vs {b:?}");
        }
        assert!((mises(&sum, i) - mises(&both, i)).abs() <= 1e-10 * mises(&both, i));
    }
    // The supports carry both loads.
    let r = run(&mut s, "results.reactions", json!({"step": "Sum"}));
    let force = |v: &Value| v["force"].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect::<Vec<_>>();
    assert_eq!((&r["step"], &r["stale"], &r["sets"][0]["set"]), (&json!("Sum"), &json!(false), &json!("root")));
    for total in [force(&r["total"]), force(&r["sets"][0])] {
        assert!(total.iter().zip([-1000.0, -100.0, 0.0]).all(|(a, b)| (a - b).abs() < 1e-7), "{total:?}");
    }
    let applied: Vec<f64> = r["applied"].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
    assert!(applied.iter().zip([1000.0, 100.0, 0.0]).all(|(a, b)| (a - b).abs() < 1e-7), "{applied:?}");
}

/// A combination of one step with factor 1 reads exactly like the step, and one of zeros is zero
/// everywhere, not "no result".
#[test]
fn factors_of_one_and_zero() {
    let mut s = solved();
    run(&mut s, "model.combination.create", combination("One", &[("S1", 1.0)]));
    run(&mut s, "model.combination.create", combination("None", &[("S0", 0.0), ("S1", 0.0)]));
    let mut probe = |step: &str| run(&mut s, "solve.probe", json!({"step": step, "set": "all"}))["nodes"].clone();
    assert_eq!(probe("One"), probe("S1"));
    for node in probe("None").as_array().unwrap() {
        assert_eq!((&node["displacement"], &node["von_mises"]), (&json!([0.0, 0.0, 0.0]), &json!(0.0)), "{node}");
    }
}

/// Every results command that takes a solved step takes the combination's name.
#[test]
fn results_commands_take_a_combinations_name() {
    let mut s = solved();
    let dir = TempDir::new();
    let file = |name: &str| dir.path().join(name).to_string_lossy().into_owned();
    // Nothing is formed, and nothing shown is changed, until a command asks for it.
    assert!(s.combined.is_empty());
    let shown = run(&mut s, "results.contour", json!({"step": "Sum", "field": "von_mises"}));
    assert_eq!((&shown["view"]["step"], &shown["stale"]), (&json!("Sum"), &json!(false)), "{shown}");
    let largest = shown["contour"]["range"]["max"]["value"].as_f64().unwrap();
    let probed = run(&mut s, "solve.probe", json!({"step": "Sum", "set": "all"}));
    assert_eq!(probed["max_von_mises"]["value"].as_f64().unwrap(), largest);
    // The step shown is the default of the commands after it.
    let reactions = run(&mut s, "results.reactions", json!({}));
    assert_eq!(reactions["step"], "Sum");
    run(&mut s, "results.deformed", json!({"step": "Sum", "scale": 10}));
    let path = json!({"step": "Sum", "field": "von_mises", "points": [[50, 0, 0], [50, 20, 0]], "samples": 5});
    let line = run(&mut s, "results.path", path);
    assert_eq!((&line["step"], line["values"].as_array().unwrap().len()), (&json!("Sum"), 5), "{line}");
    let mut wall = run(&mut s, "results.linearize", json!({"step": "Sum", "from": [100, 0, 10], "to": [100, 20, 10]}));
    assert_eq!(wall["step"].take(), "Sum");
    run(&mut s, "results.export.vtu", json!({"step": "Sum", "path": file("sum.vtu")}));
    for (what, extra) in [("reactions", json!({})), ("probe", json!({"set": "tip"}))] {
        let mut p = json!({"what": what, "path": file(&format!("{what}.csv")), "step": "Sum"});
        for (k, v) in extra.as_object().unwrap() {
            p[k] = v.clone();
        }
        run(&mut s, "results.export.csv", p);
        assert!(std::fs::read_to_string(dir.path().join(format!("{what}.csv"))).unwrap().lines().count() > 1);
    }
    assert!(std::fs::read_to_string(dir.path().join("sum.vtu")).unwrap().contains("displacement"));
    // Forms offer it beside the steps, and a wrong name's message lists it.
    assert_eq!(s.names(crate::schema::Collection::SolvedStep), ["S0", "S1", "Sum"]);
    assert!(refused(&mut s, "results.contour", json!({"step": "Nope", "field": "von_mises"})).contains("solved steps: S0, S1, Sum"));
    // Commands for other kinds of steps refuse it like a static step.
    run(&mut s, "model.step.create", json!({"name": "Modes", "procedure": {"type": "frequency", "modes": 1}, "boundary_conditions": ["clamp"]}));
    run(&mut s, "solve.run", json!({}));
    let e = refused(&mut s, "results.modes", json!({"step": "Sum"}));
    assert!(e.contains("`Sum` is not a frequency"), "{e}");
    assert!(refused(&mut s, "results.fatigue", json!({"step": "Sum"})).contains("`Sum` is a load combination"));
    // What the display and the plot show stays; the steps keep their own results.
    assert_eq!(s.combined.len(), 1);
    assert_eq!(s.solved_steps().collect::<Vec<_>>(), ["Modes", "S0", "S1"]);
    run(&mut s, "results.contour", json!({"step": "S0", "field": "von_mises"}));
    run(&mut s, "results.path", json!({"step": "S0", "field": "von_mises", "points": [[50, 0, 0], [50, 20, 0]]}));
    assert!(s.combined.is_empty(), "nothing shows it any more");
}

/// A pipe pressure in one of the steps only: the probe of the combination has no wall stresses and
/// says why. One that has them, and a step, have nothing to say.
#[test]
fn a_probe_says_that_pipe_walls_are_left_out() {
    let mut s = Session::default();
    let beam = json!({"type": "beam", "profile": {"type": "pipe", "radius": 20, "thickness": 10}, "orientation": [0, 0, 1]});
    for (id, p) in [
        ("mesh.node.add", json!({"label": 1, "xyz": [0, 0, 0]})),
        ("mesh.node.add", json!({"label": 2, "xyz": [1000, 0, 0]})),
        ("mesh.element.add", json!({"label": 1, "kind": "beam2", "nodes": [1, 2]})),
        ("model.set.create", json!({"name": "run", "elements": [1]})),
        ("model.set.create", json!({"name": "root", "nodes": [1]})),
        ("model.set.create", json!({"name": "tip", "nodes": [2]})),
        ("model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})),
        ("model.section.create", json!({"name": "pipe", "set": "run", "material": "Steel", "kind": beam})),
        ("model.boundary_condition.create", json!({"name": "clamp", "type": "fixed", "target": {"set": "root"}})),
        ("model.load.create", json!({"name": "steam", "type": "pipe_pressure", "set": "run", "internal": 100})),
        ("model.load.create", json!({"name": "water", "type": "pipe_pressure", "set": "run", "internal": 40})),
        ("model.load.create", json!({"name": "pull", "type": "force", "target": {"set": "tip"}, "vector": [1000, 0, 0]})),
        ("model.step.create", step("Steam", &["steam"])),
        ("model.step.create", step("Water", &["water"])),
        ("model.step.create", step("Dry", &["pull"])),
        ("model.combination.create", combination("Some", &[("Steam", 1.0), ("Dry", 1.0)])),
        ("model.combination.create", combination("WetOnly", &[("Steam", 1.0), ("Dry", 0.0)])),
        ("model.combination.create", combination("DryOnly", &[("Steam", 0.0), ("Dry", 1.0)])),
        ("model.combination.create", combination("All", &[("Steam", 1.0), ("Water", 1.0)])),
        ("solve.run", json!({})),
    ] {
        run(&mut s, id, p);
    }
    let mut probe = |name: &str| run(&mut s, "solve.probe", json!({"step": name, "elements": [1]}));
    for (name, left_out) in [("Some", true), ("All", false), ("Steam", false), ("WetOnly", false), ("DryOnly", false)] {
        let reply = probe(name);
        let mut warnings = reply["warnings"].as_array().into_iter().flatten().filter_map(Value::as_str);
        assert_eq!(warnings.any(|w| w.contains("wall stresses of pipes are left out")), left_out, "{name}: {reply}");
        assert_eq!(reply["elements"][0].get("pipe").is_none(), left_out || name == "DryOnly", "{name}: {reply}");
    }
}

/// It is stale as soon as one of its steps is, current again when the edit is undone, and formed
/// anew when the step is solved again.
#[test]
fn a_combination_is_as_current_as_its_steps() {
    let mut s = solved();
    let shown = |s: &Session| s.latest_result("Sum").map(|(r, current)| (Arc::clone(r), current)).unwrap();
    run(&mut s, "results.contour", json!({"step": "Sum", "field": "von_mises"}));
    let (first, current) = shown(&s);
    assert!(current);
    // Defining another combination leaves every result as it is.
    run(&mut s, "model.combination.create", combination("Other", &[("S0", 1.35), ("S1", -1.5)]));
    assert!(s.result("S0").is_some() && s.result("S1").is_some() && shown(&s).1);
    assert!(Arc::ptr_eq(&shown(&s).0, &first), "it is not formed again");
    // A load of one step only.
    run(&mut s, "model.load.create", json!({"name": "L2", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, 50]}));
    run(&mut s, "model.step.activate", json!({"step": "S1", "loads": ["L2"]}));
    assert!(s.result("S0").is_some() && s.result("S1").is_none() && !shown(&s).1);
    assert_eq!(run(&mut s, "results.contour", json!({"step": "Sum", "field": "von_mises"}))["stale"], true);
    // One not formed before is of the latest results, and stale too.
    assert_eq!(run(&mut s, "results.contour", json!({"step": "Other", "field": "von_mises"}))["stale"], true);
    assert_eq!(run(&mut s, "results.contour", json!({"step": "Sum", "field": "von_mises"}))["stale"], true);
    let e = refused(&mut s, "solve.probe", json!({"step": "Sum", "set": "tip"}));
    assert!(e.contains("combination `Sum` is stale") && e.contains("step `S1`"), "{e}");
    for (id, p) in [
        ("results.path", json!({"step": "Sum", "field": "von_mises", "points": [[50, 0, 0], [50, 20, 0]]})),
        ("results.linearize", json!({"step": "Sum", "from": [100, 0, 10], "to": [100, 20, 10]})),
        ("results.export.vtu", json!({"step": "Sum", "path": std::env::temp_dir().join("never.vtu").to_string_lossy()})),
        ("results.export.csv", json!({"what": "reactions", "step": "Sum", "path": std::env::temp_dir().join("never.csv").to_string_lossy()})),
    ] {
        assert!(refused(&mut s, id, p).contains("combination `Sum` is stale"), "{id}");
    }
    run(&mut s, "edit.undo", json!({}));
    assert!(shown(&s).1, "the edit undone, it is current again");
    let e = run(&mut s, "solve.probe", json!({"step": "Sum", "set": "tip"}));
    run(&mut s, "edit.redo", json!({}));
    assert!(!shown(&s).1);
    run(&mut s, "solve.run", json!({}));
    let (again, current) = shown(&s);
    assert!(current && !Arc::ptr_eq(&again, &first), "formed anew of the new results");
    assert_ne!(run(&mut s, "solve.probe", json!({"step": "Sum", "set": "tip"}))["nodes"], e["nodes"]);
}

/// One missing or stale part is named; a combination shown whose step was never solved is no
/// result yet.
#[test]
fn an_unsolved_step_is_named() {
    let mut s = bar([4, 1, 1]);
    run(&mut s, "model.combination.create", combination("Sum", &[("S0", 1.0), ("S1", 1.0)]));
    run(&mut s, "solve.static", json!({"step": "S0"}));
    let e = refused(&mut s, "results.reactions", json!({"step": "Sum"}));
    assert!(e.contains("combination `Sum`: step `S1` has no result; solve it first"), "{e}");
    assert_eq!(s.names(crate::schema::Collection::SolvedStep), ["S0"]);
    run(&mut s, "solve.static", json!({"step": "S1"}));
    assert_eq!(run(&mut s, "results.reactions", json!({"step": "Sum"}))["stale"], false);
}

/// The file keeps the terms and the steps' results, no second copy; without a combination it is
/// the file it was before combinations existed.
#[test]
fn files_keep_the_terms_only() {
    let mut s = solved();
    let dir = TempDir::new();
    let (with, without) = (dir.path().join("with.fieldcraft"), dir.path().join("without.fieldcraft"));
    let path = |p: &std::path::Path| json!({"path": p.to_string_lossy()});
    run(&mut s, "results.contour", json!({"step": "Sum", "field": "von_mises"}));
    run(&mut s, "view.save", json!({"name": "Both"}));
    run(&mut s, "file.save_as", path(&with));
    let mut t = Session::default();
    run(&mut t, "file.open", path(&with));
    assert_eq!(t.model.combinations(), s.model.combinations());
    assert_eq!(t.result_steps().collect::<Vec<_>>(), [("S0", true), ("S1", true)]);
    let probe = json!({"step": "Sum", "set": "all"});
    assert_eq!(run(&mut t, "solve.probe", probe.clone()), run(&mut s, "solve.probe", probe));
    // The saved view shows the combination again.
    let shown = run(&mut t, "view.restore", json!({"name": "Both"}));
    assert_eq!((&shown["pending"], &shown["results"]["view"]["step"]), (&json!(false), &json!("Sum")), "{shown}");
    run(&mut s, "results.clear", json!({}));
    run(&mut s, "model.combination.delete", json!({"name": "Sum"}));
    run(&mut s, "file.save_as", path(&without));
    let size = |p: &std::path::Path| std::fs::metadata(p).unwrap().len();
    assert!(size(&with) < size(&without) + 2_000, "{} and {}: no second copy of the results", size(&with), size(&without));
}

/// A view waiting for a combination is shown once its last step is solved.
#[test]
fn a_view_waits_for_every_step() {
    let mut s = solved();
    run(&mut s, "results.contour", json!({"step": "Sum", "field": "von_mises"}));
    run(&mut s, "view.save", json!({"name": "Both"}));
    let mut t = bar([4, 1, 1]);
    run(&mut t, "model.combination.create", combination("Sum", &[("S0", 1.0), ("S1", 1.0)]));
    t.view = s.view.clone();
    let shown = run(&mut t, "view.restore", json!({"name": "Both"}));
    assert_eq!((&shown["pending"], &shown["warnings"]), (&json!(true), &json!([])), "a missing solution is no warning: {shown}");
    run(&mut t, "solve.static", json!({"step": "S0"}));
    assert_eq!(t.results_view.as_ref().map(|v| v.step.as_str()), Some("S0"));
    run(&mut t, "solve.static", json!({"step": "S1"}));
    assert_eq!(t.results_view.as_ref().map(|v| v.step.as_str()), Some("Sum"));
    assert!(t.result("Sum").is_some());
}

/// A view of a combination whose solved steps can no longer be added comes back with the reason
/// and waits for nothing.
#[test]
fn a_view_says_why_its_combination_cannot_be_formed() {
    let mut s = solved();
    run(&mut s, "results.contour", json!({"step": "Sum", "field": "von_mises"}));
    run(&mut s, "view.save", json!({"name": "Both"}));
    run(&mut s, "results.render.save", json!({"name": "Clip", "view": "Both"}));
    let hold = json!({"name": "hold", "type": "displacement", "target": {"set": "tip"}, "values": [null, 0, null, null, null, null]});
    run(&mut s, "model.boundary_condition.create", hold);
    run(&mut s, "model.step.activate", json!({"step": "S1", "boundary_conditions": ["hold"]}));
    run(&mut s, "solve.run", json!({}));
    let shown = run(&mut s, "view.restore", json!({"name": "Both"}));
    assert_eq!(shown["pending"], false, "{shown}");
    let why = shown["warnings"].as_array().filter(|w| w.len() == 1).and_then(|w| w[0].as_str()).unwrap_or_else(|| panic!("{shown}"));
    assert!(why.starts_with("view `Both`: combination `Sum`: ") && why.contains("is held along Y in `S1`, not in `S0`"), "{why}");
    assert!(s.pending_view.is_none() && s.latest_result("Sum").is_none());
    // Even an override that matches the previous display must not export it as this view.
    run(&mut s, "results.contour", json!({"step": "S0", "field": "von_mises"}));
    run(&mut s, "results.render.save", json!({"name": "Override", "view": "Both", "step": "S0"}));
    let dir = TempDir::new();
    for render in ["Clip", "Override"] {
        let e = refused(&mut s, "results.export.animation", json!({"render": render, "path": dir.path().join("clip.png").to_string_lossy()}));
        assert!(e.contains("combination `Sum`") && e.contains("hold different degrees of freedom"), "{e}");
    }
    assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 0);
}

#[test]
fn a_saved_combination_view_does_not_follow_a_step_reusing_its_name() {
    let mut s = solved();
    run(&mut s, "results.contour", json!({"step": "Sum", "field": "von_mises"}));
    run(&mut s, "view.save", json!({"name": "Both"}));
    run(&mut s, "model.combination.delete", json!({"name": "Sum"}));
    let check = |s: &mut Session| {
        let shown = run(s, "view.restore", json!({"name": "Both"}));
        assert_eq!(shown["pending"], false);
        assert!(told(&shown).iter().any(|w| w.contains("no combination `Sum`")), "{shown}");
    };
    check(&mut s);
    run(&mut s, "model.step.create", step("Sum", &["L0"]));
    run(&mut s, "solve.static", json!({"step": "Sum"}));
    run(&mut s, "results.contour", json!({"step": "S0", "field": "von_mises"}));
    check(&mut s);
    assert_eq!(s.results_view.as_ref().unwrap().step, "S0");
}

/// Restoring a changed target warns without replacing the display. Even a render override
/// that matches the previous display must stop before writing the first frame.
fn changed_target(s: &mut Session, why: &str) {
    run(s, "results.contour", json!({"step": "S0", "field": "von_mises"}));
    let shown = run(s, "view.restore", json!({"name": "Both"}));
    assert_eq!(shown["pending"], false);
    assert!(told(&shown).iter().any(|w| w.contains(why)), "{shown}");
    assert_eq!(s.results_view.as_ref().unwrap().step, "S0");
    let dir = TempDir::new();
    for render in ["Clip", "Override"] {
        let e = refused(s, "results.export.animation", json!({"render": render, "path": dir.path().join("clip.png").to_string_lossy()}));
        assert!(e.contains(why), "{e}");
    }
    assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 0);
}

fn save_clips(s: &mut Session, name: &str) {
    run(s, "results.contour", json!({"step": name, "field": "von_mises"}));
    run(s, "view.save", json!({"name": "Both"}));
    run(s, "results.render.save", json!({"name": "Clip", "view": "Both"}));
    run(s, "results.render.save", json!({"name": "Override", "view": "Both", "step": "S0"}));
}

#[test]
fn a_saved_step_does_not_turn_into_a_combination() {
    let mut s = solved();
    run(&mut s, "model.step.create", step("Former", &["L0"]));
    run(&mut s, "solve.static", json!({"step": "Former"}));
    save_clips(&mut s, "Former");
    run(&mut s, "model.step.delete", json!({"name": "Former"}));
    run(&mut s, "model.combination.create", combination("Former", &[("S0", 2.0)]));
    run(&mut s, "solve.static", json!({"step": "S0"}));
    changed_target(&mut s, "saved step `Former` is now a load combination");
}

#[test]
fn saved_views_and_render_overrides_check_the_ordered_terms() {
    let mut s = solved();
    save_clips(&mut s, "Sum");
    run(&mut s, "results.contour", json!({"step": "S0", "field": "von_mises"}));
    run(&mut s, "view.save", json!({"name": "First"}));
    run(&mut s, "results.render.save", json!({"name": "Explicit", "view": "First", "step": "Sum"}));
    let dir = TempDir::new();
    for terms in [[("S0", 1.0), ("S1", -1.0)], [("S1", 1.0), ("S0", 1.0)]] {
        run(&mut s, "model.combination.delete", json!({"name": "Sum"}));
        run(&mut s, "model.combination.create", combination("Sum", &terms));
        let why = "combination `Sum` has different steps or factors";
        changed_target(&mut s, why);
        let e = refused(&mut s, "results.export.animation", json!({"render": "Explicit", "path": dir.path().join("clip.png").to_string_lossy()}));
        assert!(e.contains(why), "{e}");
    }
    assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 0);
    // A changed source note leaves the sum unchanged.
    run(&mut s, "model.combination.delete", json!({"name": "Sum"}));
    let mut same = combination("Sum", &[("S0", 1.0), ("S1", 1.0)]);
    same["note"] = json!("rechecked");
    run(&mut s, "model.combination.create", same);
    let shown = run(&mut s, "view.restore", json!({"name": "Both"}));
    assert!(told(&shown).is_empty() && shown["results"]["view"]["step"] == "Sum", "{shown}");
}

/// The bar, not solved, with the combination `Sum` of its steps and the view `Both` that waits to
/// show it.
fn waiting() -> Session {
    let mut s = solved();
    run(&mut s, "results.contour", json!({"step": "Sum", "field": "von_mises"}));
    run(&mut s, "view.save", json!({"name": "Both"}));
    let mut t = bar([4, 1, 1]);
    run(&mut t, "model.combination.create", combination("Sum", &[("S0", 1.0), ("S1", 1.0)]));
    t.view = s.view.clone();
    assert_eq!(run(&mut t, "view.restore", json!({"name": "Both"}))["pending"], true);
    t
}

/// What the warnings of `reply` say of the view `Both`.
fn told(reply: &Value) -> Vec<String> {
    let warnings = reply["warnings"].as_array().into_iter().flatten().filter_map(Value::as_str);
    warnings.filter(|w| w.starts_with("view `Both`: ")).map(str::to_string).collect()
}

/// A view that waited for its combination's last step comes back with the reason in the reply of the
/// solve that completes it, and waits for nothing any more.
#[test]
fn a_waiting_view_says_why_its_combination_cannot_be_formed() {
    let hold = json!({"name": "hold", "type": "displacement", "target": {"set": "tip"}, "values": [null, 0, null, null, null, null]});
    for together in [false, true] {
        let mut t = waiting();
        run(&mut t, "model.boundary_condition.create", hold.clone());
        run(&mut t, "model.step.activate", json!({"step": "S1", "boundary_conditions": ["hold"]}));
        let reply = if together {
            run(&mut t, "solve.run", json!({}))
        } else {
            let first = run(&mut t, "solve.static", json!({"step": "S0"}));
            assert!(told(&first).is_empty() && t.pending_view.as_deref() == Some("Both"), "it waits for `S1`: {first}");
            run(&mut t, "solve.static", json!({"step": "S1"}))
        };
        let why = told(&reply);
        assert!(matches!(why.as_slice(), [w] if w.contains("combination `Sum`: ") && w.contains("is held along Y in `S1`, not in `S0`")), "{reply}");
        assert!(t.pending_view.is_none() && t.latest_result("Sum").is_none());
        // It is told once.
        assert!(told(&run(&mut t, "solve.static", json!({"step": "S1"}))).is_empty());
    }
}

/// The solve that completes the combination and fails at a later step has no reply: its error gives
/// the reason, once.
#[test]
fn a_failed_solve_says_why_a_waiting_view_is_not_shown() {
    let mut s = waiting();
    let hold = json!({"name": "hold", "type": "displacement", "target": {"set": "tip"}, "values": [null, 0, null, null, null, null]});
    run(&mut s, "model.boundary_condition.create", hold);
    run(&mut s, "model.step.activate", json!({"step": "S1", "boundary_conditions": ["hold"]}));
    // Nothing holds the bar in the last step.
    run(&mut s, "model.step.create", json!({"name": "Loose", "procedure": {"type": "static"}, "loads": ["L0"]}));
    let e = refused(&mut s, "solve.run", json!({}));
    assert!(e.starts_with("step `Loose`: ") && e.contains("singular"), "{e}");
    assert_eq!(e.matches("view `Both`: combination `Sum`: ").count(), 1, "{e}");
    assert!(e.contains("is held along Y in `S1`, not in `S0`"), "{e}");
    assert!(s.result("S0").is_some() && s.result("S1").is_some() && s.pending_view.is_none());
    // Told: neither the next reply nor the next failure says it again.
    assert!(told(&run(&mut s, "solve.static", json!({"step": "S1"}))).is_empty());
    let e = refused(&mut s, "solve.run", json!({}));
    assert!(e.starts_with("step `Loose`: ") && !e.contains("view `Both`"), "{e}");
}

/// Move a node between the ends of the bar: the results so far are of another mesh.
fn move_a_node(s: &mut Session) {
    let node = s.model.nodes().iter().find(|(_, n)| (n.xyz[0] - 0.1).abs() < 1e-9).map(|(label, _)| *label).unwrap();
    run(s, "mesh.node.move", json!({"nodes": [node], "by": [0.5, 0.5, 0.5], "on_geometry": false, "guard": "none"}));
}

/// A stale result is there, so the view does not wait for it: solved on another mesh than the last
/// missing one, it is the reason in the reply of that one's solve.
#[test]
fn a_waiting_view_says_that_its_steps_were_solved_on_two_meshes() {
    let mut s = waiting();
    run(&mut s, "solve.static", json!({"step": "S0"}));
    move_a_node(&mut s);
    let reply = run(&mut s, "solve.static", json!({"step": "S1"}));
    let why = told(&reply);
    assert!(matches!(why.as_slice(), [w] if w.contains("combination `Sum`: ") && w.contains("solve both on one mesh")), "{reply}");
    assert!(s.result("S0").is_none() && s.latest_result("S0").is_some());
    assert!(s.pending_view.is_none() && s.latest_result("Sum").is_none());
    // Showing it again says the same.
    let shown = run(&mut s, "view.restore", json!({"name": "Both"}));
    assert_eq!((&shown["pending"], told(&shown)), (&json!(false), why), "{shown}");
    // Its steps solved again, it is shown.
    run(&mut s, "solve.static", json!({"step": "S0"}));
    let shown = run(&mut s, "view.restore", json!({"name": "Both"}));
    assert!(told(&shown).is_empty() && shown["results"]["view"]["step"] == "Sum", "{shown}");
}

/// `solve.run` solves the stale step too, before or after the missing one: the view is shown and
/// has nothing to say. One that fails on the way leaves it waiting.
#[test]
fn a_waiting_view_is_shown_when_the_stale_step_is_solved_again() {
    for first in ["S0", "S1"] {
        let mut s = waiting();
        run(&mut s, "solve.static", json!({"step": first}));
        move_a_node(&mut s);
        let reply = run(&mut s, "solve.run", json!({}));
        assert!(told(&reply).is_empty() && s.pending_view.is_none(), "{first}: {reply}");
        assert_eq!(s.results_view.as_ref().map(|v| v.step.as_str()), Some("Sum"), "{first}");
    }
    let mut s = waiting();
    run(&mut s, "solve.static", json!({"step": "S1"}));
    move_a_node(&mut s);
    run(&mut s, "model.step.edit", json!({"name": "S1", "boundary_conditions": []}));
    let e = refused(&mut s, "solve.run", json!({}));
    assert!(e.starts_with("step `S1`: ") && !e.contains("view `Both`"), "{e}");
    let reply = run(&mut s, "model.step.edit", json!({"name": "S1", "boundary_conditions": ["clamp"]}));
    assert!(told(&reply).is_empty() && s.pending_view.as_deref() == Some("Both"), "{reply}");
    assert!(told(&run(&mut s, "solve.static", json!({"step": "S1"}))).is_empty());
    assert_eq!(s.results_view.as_ref().map(|v| v.step.as_str()), Some("Sum"));
}

/// The form offers the steps the command takes, by the command's own rule.
#[test]
fn the_form_offers_the_linear_static_steps_only() {
    use crate::schema::{Collection, Kind};
    let mut s = bar([4, 1, 1]);
    for (name, procedure) in [
        ("Modes", json!({"type": "frequency", "modes": 1})),
        ("Large", json!({"type": "nonlinear_static"})),
        ("Buckle", json!({"type": "buckle", "modes": 1})),
    ] {
        run(&mut s, "model.step.create", json!({"name": name, "procedure": procedure, "boundary_conditions": ["clamp"], "loads": ["L0"]}));
    }
    let terms = crate::cmd::forms::COMBINATION.iter().find(|f| f.key == "terms").unwrap();
    let Kind::Rows { fields, .. } = terms.kind else { panic!("{:?}", terms.kind) };
    let Kind::Ref(steps) = fields.iter().find(|f| f.key == "step").unwrap().kind else { panic!("{fields:?}") };
    let offered = s.names(steps);
    assert_eq!(offered, ["S0", "S1"]);
    for (i, step) in s.names(Collection::Step).iter().enumerate() {
        let made = s.execute("model.combination.create", &combination(&format!("C{i}"), &[(step, 1.0)]));
        assert_eq!(made.is_ok(), offered.contains(step), "{step}: {made:?}");
    }
    // Without one the command says what it needs, and the form has nothing to offer.
    let mut s = bar([4, 1, 1]);
    run(&mut s, "model.step.create", json!({"name": "Modes", "procedure": {"type": "frequency", "modes": 1}, "boundary_conditions": ["clamp"]}));
    for step in ["S0", "S1"] {
        run(&mut s, "model.step.delete", json!({"name": step}));
    }
    assert!(s.names(steps).is_empty());
    let e = refused(&mut s, "model.combination.create", combination("Sum", &[("Modes", 1.0)]));
    assert!(e.contains("Needs a linear static step"), "{e}");
}

/// Undo, redo and delete; the display of a combination that is gone shows the model.
#[test]
fn defining_a_combination_is_an_edit() {
    let mut s = solved();
    let two = s.model.clone();
    run(&mut s, "results.contour", json!({"step": "Sum", "field": "von_mises"}));
    run(&mut s, "edit.undo", json!({}));
    assert!(s.model.combinations().is_empty() && s.results_view.is_none() && s.combined.is_empty());
    assert!(s.result("S0").is_some());
    run(&mut s, "edit.redo", json!({}));
    assert_eq!(s.model, two);
    assert_eq!(run(&mut s, "model.info", json!({}))["definitions"]["combinations"], 1);
    run(&mut s, "model.combination.delete", json!({"name": "Sum"}));
    assert!(refused(&mut s, "results.contour", json!({"step": "Sum", "field": "von_mises"})).contains("`Sum` has no result"));
    // The journal builds the model again.
    let script = json!(s.journal.iter().map(|(id, p)| json!({"command": id, "params": p})).collect::<Vec<_>>());
    let mut t = Session::default();
    t.run_script(&script).unwrap();
    assert_eq!(t.model, s.model);
}

/// Renaming a step carries its combinations along; its result keeps the old name, as for every
/// step, so the combination waits for the step to be solved again. Deleting a step in use is
/// refused.
#[test]
fn a_step_of_a_combination_is_renamed_and_kept() {
    let mut s = solved();
    run(&mut s, "model.rename", json!({"kind": "step", "from": "S0", "to": "Pull"}));
    assert_eq!(s.model.combination("Sum").unwrap().steps().collect::<Vec<_>>(), ["Pull", "S1"]);
    let e = refused(&mut s, "solve.probe", json!({"step": "Sum", "set": "tip"}));
    assert!(e.contains("step `Pull` has no result"), "{e}");
    run(&mut s, "solve.static", json!({"step": "Pull"}));
    run(&mut s, "solve.probe", json!({"step": "Sum", "set": "tip"}));
    assert!(refused(&mut s, "model.rename", json!({"kind": "step", "from": "S1", "to": "Sum"})).contains("a combination has this name"));
    assert!(refused(&mut s, "model.step.delete", json!({"name": "Pull"})).contains("combination `Sum`"));
    assert!(refused(&mut s, "model.step.create", step("Sum", &[])).contains("a combination has this name"));
    let e = refused(&mut s, "model.step.edit", json!({"name": "Pull", "procedure": {"type": "nonlinear_static"}}));
    assert!(e.contains("model.combination.delete"), "{e}");
    run(&mut s, "model.combination.delete", json!({"name": "Sum"}));
    run(&mut s, "model.step.delete", json!({"name": "Pull"}));
}

#[test]
fn what_does_not_add_is_refused() {
    let mut s = solved();
    let create = |s: &mut Session, terms: &[(&str, f64)]| refused(s, "model.combination.create", combination("C", terms));
    for (id, p) in [
        ("model.set.create", json!({"name": "corner", "nodes": [1]})),
        ("model.boundary_condition.create", json!({"name": "pin", "type": "fixed", "target": {"set": "corner"}})),
        ("model.load.create", json!({"name": "Warm", "type": "temperature", "target": {"set": "all"}, "value": 100})),
        ("model.step.create", json!({"name": "Pinned", "procedure": {"type": "static"}, "boundary_conditions": ["pin"], "loads": ["L0"]})),
        ("model.step.create", step("Heated", &["L0", "Warm"])),
        ("model.step.create", json!({"name": "Modes", "procedure": {"type": "frequency", "modes": 1}, "boundary_conditions": ["clamp"]})),
        ("model.step.create", json!({"name": "Large", "procedure": {"type": "nonlinear_static"}, "boundary_conditions": ["clamp"], "loads": ["L0"]})),
    ] {
        run(&mut s, id, p);
    }
    for (terms, why) in [
        (vec![("S0", 1.0), ("Pinned", 1.0)], "steps `S0` and `Pinned` hold different degrees of freedom"),
        (vec![("S0", 1.0), ("Heated", 1.0)], "step `Heated` has a thermal strain (load `Warm`)"),
        (vec![("S0", 1.0), ("Modes", 1.0)], "step `Modes` is a frequency step"),
        (vec![("Large", 1.0)], "step `Large` is a nonlinear_static step"),
        (vec![("S0", 1.0), ("Nope", 1.0)], "step `Nope`"),
        (vec![("S0", 1.0), ("S0", 1.0)], "listed twice"),
        (vec![("S0", 1e300)], "beyond"),
        (vec![], "at least one term"),
    ] {
        let e = create(&mut s, &terms);
        assert!(e.contains(why), "{e}");
    }
    assert!(refused(&mut s, "model.combination.create", combination("S0", &[("S1", 1.0)])).contains("a step has this name"));
    assert!(refused(&mut s, "model.combination.create", combination("Sum", &[("S1", 1.0)])).contains("already exists"));
    assert!(refused(&mut s, "model.combination.delete", json!({"name": "C"})).contains("`C`"));
    for terms in [json!([{"step": "S0", "factor": null}]), json!([{"step": "S0"}]), json!("S0"), Value::Null] {
        refused(&mut s, "model.combination.create", json!({"name": "C", "terms": terms}));
    }
    // An initial stress acts in every step.
    let values = std::collections::BTreeMap::from([(1, [1.0; 6])]);
    s.model.set_initial_field("Weld", fieldcraft_model::InitialField::Stress { values, source: String::new() }).unwrap();
    assert!(create(&mut s, &[("S0", 1.0)]).contains("starts from an initial stress (initial field `Weld`)"));
}

/// Steps that can be added when the combination is defined and no longer when it is read: other
/// supports, another mesh and a result on a grid's or a nonlinear one's terms are refused by name.
#[test]
fn results_that_no_longer_add_are_refused() {
    // The supports of one step change, and both are solved.
    let mut s = solved();
    run(&mut s, "model.set.create", json!({"name": "corner", "nodes": [1]}));
    run(&mut s, "model.boundary_condition.create", json!({"name": "pin", "type": "fixed", "target": {"set": "corner"}}));
    run(
        &mut s,
        "model.boundary_condition.create",
        json!({"name": "hold", "type": "displacement", "target": {"set": "tip"}, "values": [null, 0, null, null, null, null]}),
    );
    run(&mut s, "model.step.activate", json!({"step": "S1", "boundary_conditions": ["hold"]}));
    let check = run(&mut s, "model.check", json!({}));
    assert!(check.to_string().contains("combination `Sum`") && check["ready"] == true, "{check}");
    run(&mut s, "solve.run", json!({}));
    let e = refused(&mut s, "results.contour", json!({"step": "Sum", "field": "von_mises"}));
    assert!(e.contains("combination `Sum`") && e.contains("hold different degrees of freedom") && e.contains("along Y in `S1`"), "{e}");
    // One step's result is of another mesh.
    let mut s = solved();
    let Some(StepResult::Implicit(fieldcraft_solver::StepResult::Static(mut r))) = s.result("S1").map(|r| r.as_ref().clone()) else { panic!() };
    r.nodes[0] = 0;
    s.store_result(StepResult::Implicit(fieldcraft_solver::StepResult::Static(r)));
    let e = refused(&mut s, "solve.probe", json!({"step": "Sum", "set": "tip"}));
    assert!(e.contains("combination `Sum`") && e.contains("step `S1` was solved on other nodes than step `S0`"), "{e}");
}
