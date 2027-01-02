//! Reaction targets on a cantilever pushed down by a unit force: the root holds it up with +1
//! along Z, and with +2 once a second equal load acts.

use serde_json::{Value, json};

use crate::Session;
use crate::cmd::solve::tests::cantilever;

fn target(s: &mut Session, expected: Value) -> Value {
    let p = json!({
        "name": "Rz", "step": "Bend", "set": "root", "component": "z", "expected": expected,
        "source": "vertical balance with the tip force", "assumptions": "only the tip force acts", "tolerance": 1e-6,
    });
    s.execute("model.reaction_target.set", &p).unwrap()
}

/// The comparison of target `Rz`.
fn compared(s: &mut Session) -> Value {
    s.execute("model.reaction_target.compare", &json!({"name": "Rz"})).unwrap()["targets"][0].clone()
}

fn near(v: &Value, expected: f64) -> bool {
    v.as_f64().is_some_and(|v| (v - expected).abs() <= 1e-6)
}

fn push_again(s: &mut Session) {
    s.execute("model.load.create", &json!({"name": "second", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -1]})).unwrap();
    s.execute("model.step.activate", &json!({"step": "Bend", "loads": ["second"], "active": true})).unwrap();
}

/// The target of issue #2052: written before the solve, withheld after a load is added whether
/// solved again or not, then kept on purpose (which shows the difference) and revised.
#[test]
fn a_changed_model_asks_for_a_review_before_it_is_compared() {
    let mut s = Session::default();
    cantilever(&mut s);
    let r = target(&mut s, json!(1));
    assert!(r["after_result"] == false && r["step"] == "Bend" && r["set"] == "root" && r["component"] == "z", "{r}");
    assert_eq!(r["sign"], "force of the support on the model, positive along +Z");
    let t = compared(&mut s);
    assert!(t["status"] == "unsolved" && t["difference"].is_null() && t["computed"].is_null(), "{t}");
    s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
    let t = compared(&mut s);
    assert!(t["status"] == "compared" && t["within_tolerance"] == true && t["stale"] == false, "{t}");
    assert!(near(&t["computed"], 1.0) && near(&t["difference"], 0.0) && near(&t["relative_error"], 0.0), "{t}");
    assert_eq!(t["sign"], "force of the support on the model, positive along +Z");

    push_again(&mut s);
    let t = compared(&mut s);
    assert!(t["status"] == "needs_review" && t["stale"] == true && t["difference"].is_null(), "{t}");
    assert_eq!(t["changed"], json!(["load `second` added"]));
    s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
    let t = compared(&mut s);
    assert!(t["status"] == "needs_review" && t["stale"] == false && near(&t["computed"], 2.0) && t["difference"].is_null(), "{t}");

    s.execute("model.reaction_target.keep", &json!({"name": "Rz"})).unwrap();
    let t = compared(&mut s);
    assert!(t["status"] == "compared" && near(&t["difference"], 1.0) && t["within_tolerance"] == false, "{t}");
    let r = target(&mut s, json!(2));
    assert!(r["revised"] == true && r["after_result"] == true, "{r}");
    let t = compared(&mut s);
    assert!(t["within_tolerance"] == true && t["after_result"] == true, "{t}");
    let before: Vec<_> = t["previous"].as_array().unwrap().iter().map(|r| (r["expected"].as_f64(), r["after_result"].as_bool())).collect();
    assert_eq!(before, [(Some(1.0), Some(false)), (Some(1.0), Some(true))]);
    // Writing, keeping and revising a target left the solved result current.
    assert!(s.latest_result("Bend").is_some_and(|(_, current)| current));
}

#[test]
fn units_and_names_do_not_ask_for_a_review() {
    let mut s = Session::default();
    cantilever(&mut s);
    target(&mut s, json!("1 N"));
    s.execute("model.units", &json!({"system": "mm-kg-ms-kN-GPa"})).unwrap();
    s.execute("model.rename", &json!({"kind": "step", "from": "Bend", "to": "Load"})).unwrap();
    s.execute("model.rename", &json!({"kind": "set", "from": "root", "to": "Wall"})).unwrap();
    s.execute("model.rename", &json!({"kind": "load", "from": "push", "to": "Tip"})).unwrap();
    s.execute("solve.static", &json!({"step": "Load"})).unwrap();
    let r = s.execute("results.reactions", &json!({"step": "Load"})).unwrap();
    let t = &r["targets"][0];
    assert!(t["status"] == "compared" && t["set"] == "Wall" && t["within_tolerance"] == true, "{t}");
    assert!((t["expected"].as_f64().unwrap() - 0.001).abs() < 1e-12 && (t["computed"].as_f64().unwrap() - 0.001).abs() < 1e-9, "{t}");
    assert_eq!(r["units"]["force"], "kN");
}

#[test]
fn a_zero_target_has_no_relative_error() {
    let mut s = Session::default();
    cantilever(&mut s);
    let p = json!({"name": "Rz", "step": "Bend", "set": "root", "component": "y", "expected": 0, "source": "nothing acts along Y"});
    s.execute("model.reaction_target.set", &p).unwrap();
    s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
    let t = compared(&mut s);
    assert!(near(&t["difference"], 0.0) && t["relative_error"].is_null() && t["within_tolerance"].is_null(), "{t}");
    // Nor has one so small that the quotient overflows.
    target(&mut s, json!(1e-310));
    let t = compared(&mut s);
    assert!(near(&t["difference"], 1.0) && t["relative_error"].is_null(), "{t}");
}

/// A support whose labels a remesh gave to other nodes is no support until it is defined again.
#[test]
fn a_support_on_a_replaced_mesh_is_not_compared() {
    let mut s = Session::default();
    cantilever(&mut s);
    let wall = json!({"name": "wall", "nodes": s.model.set("root").unwrap().nodes.clone()});
    s.execute("model.set.create", &wall).unwrap();
    let p = json!({"name": "Rz", "step": "Bend", "set": "wall", "component": "z", "expected": 1, "source": "balance"});
    s.execute("model.reaction_target.set", &p).unwrap();
    s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
    assert_eq!(compared(&mut s)["status"], "compared");

    s.model.mark_sets_stale(&["wall".to_string()], "a remesh replaced the mesh they were on");
    let t = compared(&mut s);
    assert!(t["status"] == "unresolved" && t["computed"].is_null() && t["message"].as_str().unwrap().contains("by label"), "{t}");
    for (command, params) in [("model.reaction_target.keep", &json!({"name": "Rz"})), ("model.reaction_target.set", &p)] {
        let e = s.execute(command, params).unwrap_err().to_string();
        assert!(e.contains("define it again"), "{command}: {e}");
    }
    s.execute("model.set.edit", &wall).unwrap();
    s.execute("model.reaction_target.keep", &json!({"name": "Rz"})).unwrap();
    s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
    assert_eq!(compared(&mut s)["status"], "compared");
}

#[test]
fn a_target_without_a_unit_support_or_component_is_refused() {
    let mut s = Session::default();
    cantilever(&mut s);
    let good = json!({"name": "Rz", "step": "Bend", "set": "root", "component": "z", "expected": 1, "source": "balance"});
    for (key, bad) in [
        ("expected", json!("1 MPa")),
        ("component", json!("w")),
        ("component", Value::Null),
        ("set", json!("nowhere")),
        ("step", json!("Modes")),
        ("source", json!(" ")),
        ("tolerance", json!(-1)),
    ] {
        let mut p = good.clone();
        p[key] = bad.clone();
        if bad.is_null() {
            p.as_object_mut().unwrap().remove(key);
        }
        assert!(s.execute("model.reaction_target.set", &p).is_err(), "{key}: {bad}");
    }
    assert!(s.model.reaction_targets().is_empty());
    assert!(s.execute("model.reaction_target.keep", &json!({"name": "Rz"})).is_err());
    assert!(s.execute("model.reaction_target.compare", &json!({"name": "Rz"})).is_err());
    // A support whose nodes are gone is reported, not summed.
    s.execute("model.reaction_target.set", &good).unwrap();
    s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
    s.execute("model.set.edit", &json!({"name": "root", "nodes": [99999]})).unwrap();
    let t = compared(&mut s);
    assert!(t["status"] == "unresolved" && t["difference"].is_null(), "{t}");
}

/// Editing an earlier step in History runs the journal again, the target's command with it: the
/// target still rests on the model it was written for.
#[test]
fn a_history_edit_asks_for_a_review_too() {
    let mut s = Session::default();
    cantilever(&mut s);
    target(&mut s, json!(1));
    let index = s.journal.iter().position(|(c, _)| c == "model.load.create").unwrap();
    let push = |z: f64| json!({"index": index, "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, z]}});
    s.execute("edit.journal.step", &push(-3.0)).unwrap();
    let t = compared(&mut s);
    assert_eq!((&t["status"], &t["changed"]), (&json!("needs_review"), &json!(["load `push` changed"])), "{t}");
    // Back to the load it was written for, it holds again.
    s.execute("edit.journal.step", &push(-1.0)).unwrap();
    assert_eq!(compared(&mut s)["status"], "unsolved");
}

/// The names a target's step and support were given since do not take it for a new one when History runs again.
#[test]
fn a_history_edit_asks_for_a_review_after_renames_too() {
    let mut s = Session::default();
    cantilever(&mut s);
    target(&mut s, json!(1));
    for (kind, from, to) in [("step", "Bend", "Service"), ("set", "root", "Wall")] {
        s.execute("model.rename", &json!({"kind": kind, "from": from, "to": to})).unwrap();
    }
    assert_eq!(compared(&mut s)["status"], "unsolved");
    let index = s.journal.iter().position(|(c, _)| c == "model.load.create").unwrap();
    let push = |z: f64| json!({"index": index, "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, z]}});
    s.execute("edit.journal.step", &push(-3.0)).unwrap();
    let t = compared(&mut s);
    assert_eq!((&t["status"], &t["changed"]), (&json!("needs_review"), &json!(["load `push` changed"])), "{t}");
    s.execute("edit.journal.step", &push(-1.0)).unwrap();
    assert_eq!(compared(&mut s)["status"], "unsolved");
}

/// History runs the undone commands again as well: a target that one of them deletes, and one that one of them
/// renames, still rest on the model they were written for.
#[test]
fn a_history_edit_asks_for_a_review_of_what_undone_commands_change_too() {
    for (command, params) in
        [("model.reaction_target.delete", json!({"name": "Rz"})), ("model.rename", json!({"kind": "set", "from": "root", "to": "Wall"}))]
    {
        let mut s = Session::default();
        cantilever(&mut s);
        target(&mut s, json!(1));
        s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        s.execute(command, &params).unwrap();
        s.execute("edit.undo", &json!({})).unwrap();
        let index = s.journal.iter().position(|(c, _)| c == "model.load.create").unwrap();
        let push = json!({"index": index, "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -3]}});
        s.execute("edit.journal.step", &push).unwrap();
        // The edit ran the undone command too: before it, the target is there.
        for undone in [false, true] {
            if undone {
                s.execute("edit.roll", &json!({"to": s.journal.len() - 1})).unwrap();
            } else if command.ends_with("delete") {
                continue;
            }
            let t = compared(&mut s);
            assert_eq!((&t["status"], &t["changed"]), (&json!("needs_review"), &json!(["load `push` changed"])), "{command}: {t}");
            assert_eq!(t["after_result"], false, "{command}: {t}");
        }
    }
}

/// Without the undo steps History has only the targets as they are now: a rename made before the target was kept
/// again still finds the record of its time, and both records survive the edit.
#[test]
fn a_history_edit_keeps_the_records_of_a_target_kept_after_a_rename() {
    let mut s = Session::default();
    cantilever(&mut s);
    target(&mut s, json!(1));
    s.execute("model.rename", &json!({"kind": "set", "from": "root", "to": "Wall"})).unwrap();
    push_again(&mut s);
    s.execute("model.reaction_target.keep", &json!({"name": "Rz"})).unwrap();
    s.set_undo_memory(0);
    assert_eq!(s.undo_depth().0, 0);
    let index = s.journal.iter().position(|(c, _)| c == "model.load.create").unwrap();
    let push = json!({"index": index, "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -3]}});
    s.execute("edit.journal.step", &push).unwrap();
    let t = compared(&mut s);
    assert_eq!((&t["status"], &t["changed"]), (&json!("needs_review"), &json!(["load `push` changed"])), "{t}");
    assert_eq!(t["previous"].as_array().map(Vec::len), Some(1), "{t}");
}
