//! Results strained past their hardening curve ([`fieldcraft_model::hardening`]), through the
//! commands: nonlinear static and explicit steps.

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
