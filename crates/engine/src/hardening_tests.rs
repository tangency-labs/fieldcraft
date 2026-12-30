//! Results strained past their hardening curve ([`fieldcraft_model::hardening`]), through the
//! commands: nonlinear static and explicit steps; and nodal stresses above the curve.

use serde_json::{Value, json};

use crate::Session;

/// A bar 100 × 10 × 10 mm in two halves of different steel, stretched by `stretch`.
fn stretched(curves: [Value; 2], stretch: f64, procedure: Value, solve: &str) -> (Session, Value) {
    stretched_with(curves, stretch, procedure, solve, &Value::Null)
}

/// The same with the fields the step writes (`null`: its own choice).
fn stretched_with(curves: [Value; 2], stretch: f64, procedure: Value, solve: &str, output: &Value) -> (Session, Value) {
    let mut s = Session::default();
    let half =
        |x: f64| json!([[x, 0, 0], [x + 50.0, 0, 0], [x + 50.0, 10, 0], [x, 10, 0], [x, 0, 10], [x + 50.0, 0, 10], [x + 50.0, 10, 10], [x, 10, 10]]);
    let explicit = solve == "solve.explicit";
    let mut run = |command: &str, params: Value| s.execute(command, &params).unwrap();
    run("model.units", json!({"system": "mm-t-s-N-MPa"}));
    for (name, x, curve) in [("A", 0.0, &curves[0]), ("B", 50.0, &curves[1])] {
        run(
            "mesh.block",
            json!({"body": name, "kind": "hex8", "corners": half(x), "divisions": [2, 1, 1], "faces": {"6": "low", "4": "high", "3": "side", "1": "base"}}),
        );
        run(
            "model.material.create",
            json!({"name": name, "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9, "plastic": curve}),
        );
        run("model.set.create", json!({"name": name, "geometry": [{"body": name}]}));
        let formulation = if explicit { json!({"integration": "reduced"}) } else { json!({"incompatible_modes": true}) };
        run("model.section.create", json!({"name": name, "set": name, "material": name, "kind": {"type": "solid"}, "formulation": formulation}));
    }
    for (name, faces, values) in [
        ("low", json!([{"body": "A", "face": "low"}]), json!([0, null, null, null, null, null])),
        ("side", json!([{"body": "A", "face": "side"}, {"body": "B", "face": "side"}]), json!([null, 0, null, null, null, null])),
        ("base", json!([{"body": "A", "face": "base"}, {"body": "B", "face": "base"}]), json!([null, null, 0, null, null, null])),
        ("high", json!([{"body": "B", "face": "high"}]), json!([100.0 * stretch, null, null, null, null, null])),
    ] {
        run("model.set.create", json!({"name": name, "geometry": faces}));
        run("model.boundary_condition.create", json!({"name": name, "type": "displacement", "target": {"set": name}, "values": values}));
    }
    run("model.step.create", json!({"name": "Pull", "procedure": procedure, "boundary_conditions": ["low", "side", "base", "high"], "loads": []}));
    if !output.is_null() {
        run("model.step.edit", json!({"name": "Pull", "output": output}));
    }
    let r = run(solve, json!({"step": "Pull"}));
    (s, r)
}

fn said(r: &Value) -> Vec<String> {
    r["warnings"].as_array().unwrap().iter().filter_map(Value::as_str).filter(|w| w.contains("hardening curve")).map(str::to_string).collect()
}

fn table(points: &[[f64; 2]]) -> Value {
    json!({"type": "table", "points": points.iter().map(|p| json!({"strain": p[0], "stress": p[1]})).collect::<Vec<_>>()})
}

/// A result past the end of a hardening curve says so, per material, with the end and the
/// worst element, and keeps saying so with the stored result; within the
/// curve, or past one that ends flat, it says nothing.
#[test]
fn a_result_past_its_hardening_curve_says_so() {
    let still = || json!({"type": "nonlinear_static", "nonlinear_geometry": false});
    let short = table(&[[0.0, 250.0], [0.02, 320.0], [0.05, 360.0]]);
    let long = table(&[[0.0, 250.0], [0.02, 320.0], [0.05, 360.0], [1.0, 900.0]]);
    // One bar, one stress: both halves strain alike to 5 %, then only the short curve's half.
    let (s, r) = stretched([short.clone(), long.clone()], 0.2, still(), "solve.nonlinear");
    let w = said(&r);
    assert_eq!(w.len(), 1, "{r}");
    assert!(w[0].starts_with("material `A`: the plastic strain passes the last point of its hardening curve (0.05) in 2 elements"), "{w:?}");
    assert!(w[0].contains("stays at the curve's last value"), "{w:?}");
    let crate::results::Kind::Static(stored) = s.result("Pull").unwrap().kind() else { panic!() };
    assert!(stored.warnings.contains(&w[0]));
    assert_eq!(said(&stretched([short.clone(), short.clone()], 0.04, still(), "solve.nonlinear").1), Vec::<String>::new());
    // A strain of a few millionths keeps its digits.
    let tiny = table(&[[0.0, 250.0], [1e-6, 260.0]]);
    let w = said(&stretched([tiny.clone(), tiny], 0.00125, still(), "solve.nonlinear").1);
    let most: f64 =
        w[0].split_once(" (").and_then(|(_, rest)| rest.split_once(" (")).and_then(|(_, m)| m.split_once(')')).unwrap().0.parse().unwrap();
    assert!(most > 1e-6 && most < 2e-5, "{w:?}");
    let flat = table(&[[0.0, 250.0], [0.05, 360.0], [0.06, 360.0]]);
    assert_eq!(said(&stretched([flat.clone(), flat], 0.2, still(), "solve.nonlinear").1), Vec::<String>::new());
    assert_eq!(said(&stretched([table(&[[0.0, 250.0]]), long.clone()], 0.02, still(), "solve.nonlinear").1), Vec::<String>::new());
    let quick = json!({"type": "explicit_dynamic", "end_time": 2e-3});
    // Whatever fields the explicit step writes.
    for output in [json!(null), json!(["displacement"])] {
        let w = said(&stretched_with([short.clone(), long.clone()], 0.2, quick.clone(), "solve.explicit", &output).1);
        assert!(w.len() == 1 && w[0].contains("material `A`"), "{output}: {w:?}");
    }
}

/// A cantilever 100 × 10 × 10 mm bent past yield: the nodal stress at its root is extrapolated above
/// the yield stress, and the solve says by how much. Below yield, in a part under one stress, and
/// where an elastic part shares the node it says nothing.
#[test]
fn a_nodal_stress_above_the_hardening_curve_says_so() {
    let bent = |force: f64, plastic: Value, end_plastic: bool, beside: bool| {
        let mut s = Session::default();
        let mut run = |command: &str, params: Value| s.execute(command, &params).unwrap();
        run("model.units", json!({"system": "mm-t-s-N-MPa"}));
        let corners = json!([[0, 0, 0], [100, 0, 0], [100, 10, 0], [0, 10, 0], [0, 0, 10], [100, 0, 10], [100, 10, 10], [0, 10, 10]]);
        run("mesh.block", json!({"body": "Bar", "kind": "hex8", "corners": corners, "divisions": [20, 2, 4], "faces": {"6": "root", "4": "tip"}}));
        for (name, curve) in [("Soft", plastic), ("Hard", json!(null))] {
            let mut p = json!({"name": name, "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}});
            if !curve.is_null() {
                p["plastic"] = curve;
            }
            run("model.material.create", p);
        }
        run("model.set.create", json!({"name": "all", "geometry": [{"body": "Bar"}]}));
        run("model.set.create", json!({"name": "root", "geometry": [{"body": "Bar", "face": "root"}]}));
        run("model.set.create", json!({"name": "tip", "geometry": [{"body": "Bar", "face": "tip"}]}));
        let material = if end_plastic { "Soft" } else { "Hard" };
        run(
            "model.section.create",
            json!({"name": "all", "set": "all", "material": material, "kind": {"type": "solid"}, "formulation": {"incompatible_modes": true}}),
        );
        run("model.boundary_condition.create", json!({"name": "root", "type": "fixed", "target": {"set": "root"}}));
        run("model.load.create", json!({"name": "F", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -force]}));
        let (mut held, mut loads) = (vec!["root"], vec!["F"]);
        // An elastic bar next to it, under three times the load.
        if beside {
            let corners = json!([[0, 50, 0], [100, 50, 0], [100, 60, 0], [0, 60, 0], [0, 50, 10], [100, 50, 10], [100, 60, 10], [0, 60, 10]]);
            run(
                "mesh.block",
                json!({"body": "Next", "kind": "hex8", "corners": corners, "divisions": [20, 2, 4], "faces": {"6": "root", "4": "tip"}}),
            );
            for (name, geometry) in [
                ("next", json!([{"body": "Next"}])),
                ("held", json!([{"body": "Next", "face": "root"}])),
                ("end", json!([{"body": "Next", "face": "tip"}])),
            ] {
                run("model.set.create", json!({"name": name, "geometry": geometry}));
            }
            run("model.section.create", json!({"name": "next", "set": "next", "material": "Hard", "kind": {"type": "solid"}}));
            run("model.boundary_condition.create", json!({"name": "held", "type": "fixed", "target": {"set": "held"}}));
            run("model.load.create", json!({"name": "G", "type": "force", "target": {"set": "end"}, "vector": [0, 0, -3.0 * force]}));
            held.push("held");
            loads.push("G");
        }
        let procedure = json!({"type": "nonlinear_static", "nonlinear_geometry": false});
        run("model.step.create", json!({"name": "Bend", "procedure": procedure, "boundary_conditions": held, "loads": loads}));
        let r = run("solve.nonlinear", json!({"step": "Bend"}));
        let said: Vec<String> = r["warnings"]
            .as_array()
            .unwrap()
            .iter()
            .filter_map(Value::as_str)
            .filter(|w| w.contains("can carry there"))
            .map(str::to_string)
            .collect();
        (r["max_von_mises"]["value"].as_f64().unwrap(), r["max_von_mises"]["node"].as_u64().unwrap(), said)
    };
    let flat = json!({"type": "bilinear", "yield_stress": 250, "hardening_modulus": 0});
    // The fully plastic moment is 250 · 10³/4 N mm, a force of 625 N.
    let (stress, node, said) = bent(600.0, flat.clone(), true, false);
    assert!(stress > 1.05 * 250.0, "{stress}");
    let over = format!(
        "material `Soft`: the von Mises stress shown at node {node} is {:.0} % above what it can carry there",
        100.0 * (stress / 250.0 - 1.0)
    );
    assert!(said.len() == 1 && said[0].contains(&over), "{over}: {said:?}");
    // Which of two equal corners is the largest is round-off.
    let share = |w: &[String]| w.first().and_then(|w| w.split_once(" is ")).map(|(_, rest)| rest.to_string());
    let first = said.clone();
    // A table and a Johnson–Cook law of the same yield stress say the same.
    for same in [
        json!({"type": "table", "points": [{"strain": 0, "stress": 250}, {"strain": 1, "stress": 250}]}),
        json!({"type": "johnson_cook", "a": 250, "b": 0, "n": 1, "room_temperature": 20, "melt_temperature": 1500}),
    ] {
        let again = bent(600.0, same.clone(), true, false).2;
        assert_eq!(share(&again), share(&said), "{same}");
    }
    // A curve that falls: the least strained point beside the node carries the most.
    let falling = json!({"type": "table", "points": [{"strain": 0, "stress": 250}, {"strain": 1e-5, "stress": 250}, {"strain": 1, "stress": 200}]});
    let (stress, _, said) = bent(600.0, falling, true, false);
    let over: f64 = said[0].split_once(" is ").and_then(|(_, rest)| rest.split_once(" %")).unwrap().0.parse().unwrap();
    assert!((over - 100.0 * (stress / 250.0 - 1.0)).abs() < 1.0, "{over} {stress}");
    assert!(bent(100.0, flat.clone(), true, false).2.is_empty());
    assert!(bent(600.0, flat.clone(), false, false).2.is_empty());
    // The model's largest stress may be somewhere else.
    let (most, elsewhere, with) = bent(600.0, flat.clone(), true, true);
    assert!(most > 1.5 * stress && elsewhere != node && share(&with) == share(&first), "{most} {with:?}");
    let still = json!({"type": "nonlinear_static", "nonlinear_geometry": false});
    let r = stretched([flat.clone(), flat], 0.02, still, "solve.nonlinear").1;
    assert!(!r["warnings"].to_string().contains("can carry there"), "{r}");
}
