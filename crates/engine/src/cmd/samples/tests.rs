//! The axial bar of #1877's comment: u = F L / (E A), L = 120 mm, A = 40 mm², F from 2376 to
//! 2424 N and E from 117 600 to 122 400 MPa, so u is from 0.0582352941 to 0.0618367347 mm.

use serde_json::{Value, json};

use crate::{EngineError, Session};

const BOUNDS: (f64, f64) = (0.058_235_294_1, 0.061_836_734_7);

fn bar(count: usize) -> Value {
    json!({"seed": 1877, "count": count, "inputs": [
        {"name": "F", "unit": "N", "distribution": {"type": "uniform", "low": 2376, "high": 2424}},
        {"name": "E", "unit": "MPa", "distribution": {"type": "uniform", "low": 117_600, "high": 122_400}},
    ]})
}

fn draw(p: &Value) -> Value {
    Session::default().execute("study.sample", p).unwrap()
}

fn rate(p: Value) -> Value {
    Session::default().execute("study.failure_rate", &p).unwrap()
}

/// Each sample's elongation from its own inputs, as solving it would give.
fn solved(table: &Value) -> Vec<Value> {
    let rows = table["samples"].as_array().unwrap();
    rows.iter()
        .map(|r| {
            let (f, e) = (r["values"][0].as_f64().unwrap(), r["values"][1].as_f64().unwrap());
            json!({"id": r["id"], "value": f * 120.0 / (e * 40.0), "values": r["values"]})
        })
        .collect()
}

#[test]
fn a_sample_is_the_same_whatever_is_drawn_beside_it() {
    let table = draw(&bar(50));
    assert_eq!(table, draw(&bar(50)));
    let rows = table["samples"].as_array().unwrap();
    assert_eq!((rows.len(), rows[0]["id"].as_u64(), rows[49]["id"].as_u64()), (50, Some(1), Some(50)));
    // More samples keep the first ones, and another input beside them, in front even, does too.
    assert_eq!(draw(&bar(80))["samples"].as_array().unwrap()[..50], rows[..]);
    let mut more = bar(50);
    more["inputs"]
        .as_array_mut()
        .unwrap()
        .insert(0, json!({"name": "t", "distribution": {"type": "normal", "mean": 2, "deviation": 0.1, "low": 1.8, "high": 2.2}}));
    for (with, without) in draw(&more)["samples"].as_array().unwrap().iter().zip(rows) {
        assert_eq!(with["values"].as_array().unwrap()[1..], without["values"].as_array().unwrap()[..]);
    }
    let mut other = bar(50);
    other["seed"] = json!(1878);
    assert_ne!(draw(&other)["samples"], table["samples"]);
}

#[test]
fn the_bar_stays_in_its_bounds_and_a_swapped_input_is_found() {
    let table = draw(&bar(200));
    let mut results = solved(&table);
    let ask = |results: &[Value]| rate(json!({"limit": {"at_most": 0.0619}, "results": results, "sample": bar(200)}));
    let r = ask(&results);
    assert!(r["complete"] == true && r["passed"] == 200 && r["failed"] == 0 && r["warnings"] == json!([]), "{r}");
    assert!(r["smallest"].as_f64().unwrap() > BOUNDS.0 && r["largest"].as_f64().unwrap() < BOUNDS.1, "{r}");
    // Zero failures: 1 − 0.05^(1/200).
    assert!((r["upper_limit"].as_f64().unwrap() - (1.0 - 0.05f64.powf(1.0 / 200.0))).abs() < 1e-12 && r["lower_limit"] == 0.0, "{r}");
    // The order the jobs finished in does not matter.
    results.reverse();
    assert_eq!(ask(&results), r);
    // Two saved E values swapped: both answers stay in the range, and both are found.
    let (a, b) = (results[3]["values"][1].clone(), results[7]["values"][1].clone());
    (results[3]["values"][1], results[7]["values"][1]) = (b, a);
    let r = ask(&results);
    assert!(r["mismatched"] == 2 && r["passed"] == 198 && r["complete"] == false, "{r}");
    assert_eq!(r["mismatched_ids"], json!([193, 197]));
}

#[test]
fn an_unanswered_sample_is_no_pass() {
    let mut results = solved(&draw(&bar(100)));
    results[4] = json!({"id": 5, "status": "not_converged"});
    results[5] = json!({"id": 6, "status": "invalid"});
    results.pop();
    let r = rate(json!({"limit": {"at_most": 0.0619}, "results": results, "sample": bar(100)}));
    assert_eq!([&r["solved"], &r["not_converged"], &r["invalid"], &r["missing"]], [97, 1, 1, 1], "{r}");
    assert!(r["complete"] == false && r["warnings"][0].as_str().is_some_and(|w| w.contains("incomplete: 3 of 100")), "{r}");
    // As if the three had failed: the upper limit of 3 in 100, 0.0757 (P(X ≤ 3) = 0.05 there).
    let p = r["upper_limit"].as_f64().unwrap();
    let tail: f64 = [1.0, 100.0, 4950.0, 161_700.0].iter().enumerate().map(|(k, c)| c * p.powi(k as i32) * (1.0 - p).powi(100 - k as i32)).sum();
    assert!((tail - 0.05).abs() < 1e-10, "{tail} at {p}");
    assert_eq!(r["observed_rate"], 0.0);
}

#[test]
fn a_chosen_table_gets_counts_and_no_limits() {
    let results = json!([{"id": 1, "value": 1.0}, {"id": 2, "value": 2.0}, {"id": 30, "value": 3.0}]);
    let r = rate(json!({"limit": {"at_least": 2}, "results": results}));
    assert!(r["failed"] == 1 && r["failed_ids"] == json!([1]) && r["passed"] == 2 && r["count"] == 3, "{r}");
    assert!(r["upper_limit"].is_null() && r["lower_limit"].is_null() && r["warnings"][0].as_str().is_some_and(|w| w.contains("chosen table")), "{r}");
}

#[test]
fn the_table_is_written_as_csv() {
    let path = std::env::temp_dir().join(format!("fieldcraft-samples-{}.csv", std::process::id()));
    let mut p = bar(3);
    p["path"] = json!(path.to_string_lossy());
    let table = draw(&p);
    let text = std::fs::read_to_string(&path).unwrap();
    std::fs::remove_file(&path).unwrap();
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some("id,F [N],E [MPa]"));
    let first: Vec<f64> = lines.next().unwrap().split(',').map(|x| x.parse().unwrap()).collect();
    assert_eq!(json!(first[1..]), table["samples"][0]["values"]);
    assert_eq!(lines.count(), 2);
}

#[test]
fn hostile_samples_never_panic() {
    let mut s = Session::default();
    let with = |change: &dyn Fn(&mut Value)| {
        let mut p = bar(10);
        change(&mut p);
        p
    };
    let distribution = |d: Value| with(&|p| p["inputs"][0]["distribution"] = d.clone());
    let samples = [
        json!({}),
        with(&|p| p["count"] = json!(0)),
        with(&|p| p["count"] = json!(100_001)),
        with(&|p| p["count"] = json!(1.5)),
        with(&|p| p["seed"] = json!(-1)),
        with(&|p| p["seed"] = json!(u64::MAX)),
        with(&|p| p["inputs"] = json!([])),
        with(&|p| p["inputs"][1]["name"] = json!("F")),
        with(&|p| p["inputs"][1]["name"] = json!(" ")),
        with(&|p| p["inputs"][1]["unit"] = json!("a\nb")),
        distribution(json!({"type": "uniform", "low": 1, "high": 1})),
        distribution(json!({"type": "uniform", "low": -1e308, "high": 1e308})),
        distribution(json!({"type": "triangular", "low": 0, "mode": 2, "high": 1})),
        distribution(json!({"type": "normal", "mean": 0, "deviation": 0, "low": 0, "high": 1})),
        distribution(json!({"type": "normal", "mean": 1e6, "deviation": 1, "low": 0, "high": 1})),
        distribution(json!({"type": "weibull", "low": 0, "high": 1})),
    ];
    for p in &samples {
        // A panic comes back as `Internal`, which is not a refusal.
        assert!(matches!(s.execute("study.sample", p), Err(EngineError::Param(_) | EngineError::Params(_))), "{p} was not refused");
    }
    let rates = [
        json!({}),
        json!({"limit": {"at_most": 1}}),
        json!({"limit": {"at_most": 1, "at_least": 0}, "results": []}),
        json!({"limit": {"at_most": 1}, "results": [{"id": 1}]}),
        json!({"limit": {"at_most": 1}, "results": [{"id": 1, "value": 1}, {"id": 1, "value": 2}]}),
        json!({"limit": {"at_most": 1}, "results": [], "confidence": 1}),
        json!({"limit": {"at_most": 1}, "results": [{"id": 11, "value": 1}], "sample": bar(10)}),
        json!({"limit": {"at_most": 1}, "results": [{"id": 0, "value": 1}], "sample": bar(10)}),
        json!({"limit": {"at_most": 1}, "results": [{"id": 1, "value": 1, "values": [1]}], "sample": bar(10)}),
        json!({"limit": {"at_most": 1}, "results": [], "sample": {"seed": 1}}),
    ];
    for p in &rates {
        assert!(matches!(s.execute("study.failure_rate", p), Err(EngineError::Param(_) | EngineError::Params(_))), "{p} was not refused");
    }
    // Nothing solved at all is an answer: nothing is known.
    let r = s.execute("study.failure_rate", &json!({"limit": {"at_most": 1}, "results": [], "sample": bar(10)})).unwrap();
    assert!(r["upper_limit"] == 1.0 && r["lower_limit"] == 0.0 && r["observed_rate"].is_null() && r["missing"] == 10, "{r}");
}
