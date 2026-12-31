//! The fatigue commands against closed forms: a uniform bar reproduces the S-N curve and the mean
//! stress corrections exactly, a two-block history gives Miner's sum, and a plate with a hole
//! gives the life of its stress concentration factor (Kirsch's Kt = 3).

use serde_json::{Value, json};

use crate::Session;
use crate::results::{Field, Pick, field_values};

/// σ_f′ = 1000 MPa, b = −0.1: an illustrative curve in round numbers (not a real material's).
const SIGMA_F: f64 = 1000.0;
const B: f64 = -0.1;

/// Basquin's life N = ½ (σ_ar/σ_f′)^(1/b).
fn basquin(amplitude: f64) -> f64 {
    0.5 * (amplitude / SIGMA_F).powf(1.0 / B)
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * b.abs()
}

/// A bar 10 × 1 × 1 mm of ten hex8 elements along X, held on its three symmetry planes (ν = 0)
/// and pulled by 200 N at its end: a uniform σ_xx = 200 MPa (step `Pull`).
pub(super) fn bar(s: &mut Session) {
    let label = |i: usize, j: usize, k: usize| 1 + i + 11 * (j + 2 * k);
    let mut script = Vec::new();
    for k in 0..2 {
        for j in 0..2 {
            for i in 0..11 {
                script.push(json!({"command": "mesh.node.add", "params": {"label": label(i, j, k), "xyz": [i, j, k]}}));
            }
        }
    }
    for i in 0..10 {
        let nodes = [
            label(i, 0, 0),
            label(i + 1, 0, 0),
            label(i + 1, 1, 0),
            label(i, 1, 0),
            label(i, 0, 1),
            label(i + 1, 0, 1),
            label(i + 1, 1, 1),
            label(i, 1, 1),
        ];
        script.push(json!({"command": "mesh.element.add", "params": {"label": i + 1, "kind": "hex8", "nodes": nodes}}));
    }
    let plane = |f: &dyn Fn(usize, usize, usize) -> bool| -> Vec<usize> {
        let mut v = Vec::new();
        for k in 0..2 {
            for j in 0..2 {
                for i in 0..11 {
                    if f(i, j, k) {
                        v.push(label(i, j, k));
                    }
                }
            }
        }
        v
    };
    script.extend([
        json!({"command": "model.set.create", "params": {"name": "all", "elements": (1..=10).collect::<Vec<_>>()}}),
        json!({"command": "model.set.create", "params": {"name": "x0", "nodes": plane(&|i, _, _| i == 0)}}),
        json!({"command": "model.set.create", "params": {"name": "y0", "nodes": plane(&|_, j, _| j == 0)}}),
        json!({"command": "model.set.create", "params": {"name": "z0", "nodes": plane(&|_, _, k| k == 0)}}),
        json!({"command": "model.set.create", "params": {"name": "end", "nodes": plane(&|i, _, _| i == 10)}}),
        json!({"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 200000, "poisson": 0}, "density": 7.85e-9}}),
        json!({"command": "model.section.create", "params": {"name": "bar", "set": "all", "material": "Steel", "kind": {"type": "solid"}}}),
        json!({"command": "model.boundary_condition.create", "params": {"name": "sx", "type": "symmetry", "target": {"set": "x0"}, "plane": "x"}}),
        json!({"command": "model.boundary_condition.create", "params": {"name": "sy", "type": "symmetry", "target": {"set": "y0"}, "plane": "y"}}),
        json!({"command": "model.boundary_condition.create", "params": {"name": "sz", "type": "symmetry", "target": {"set": "z0"}, "plane": "z"}}),
        json!({"command": "model.load.create", "params": {"name": "pull", "type": "force", "target": {"set": "end"}, "vector": [200, 0, 0]}}),
        json!({"command": "model.step.create", "params": {"name": "Pull", "procedure": {"type": "static"}, "boundary_conditions": ["sx", "sy", "sz"], "loads": ["pull"]}}),
        json!({"command": "model.step.create", "params": {"name": "Modes", "procedure": {"type": "frequency", "modes": 2}, "boundary_conditions": ["sx", "sy", "sz"]}}),
        json!({"command": "solve.static", "params": {"step": "Pull"}}),
    ]);
    s.run_script(&Value::Array(script)).unwrap();
}

/// The bar's material with the illustrative strengths S_u = 800, S_y = 600 (`strength`, a step
/// input: the bar is solved again) and S-N data (MPa, the session's display units).
pub(super) fn give_data(s: &mut Session, endurance: Option<f64>) {
    s.execute("model.material.strength", &json!({"name": "Steel", "yield": 600, "ultimate": 800})).unwrap();
    s.execute("solve.static", &json!({"step": "Pull"})).unwrap();
    let mut fatigue = json!({"curve": {"type": "basquin", "coefficient": SIGMA_F, "exponent": B}});
    if let Some(e) = endurance {
        fatigue["endurance_limit"] = json!(e);
    }
    s.execute("model.material.fatigue", &json!({"name": "Steel", "fatigue": fatigue})).unwrap();
}

pub(super) fn assess(s: &mut Session, loading: Value, mean_stress: &str) {
    s.execute("model.fatigue.set", &json!({"step": "Pull", "loading": loading, "measure": "signed_von_mises", "mean_stress": mean_stress})).unwrap();
}

fn values(s: &Session, field: Field) -> Vec<f64> {
    let r = s.result("Pull").unwrap();
    field_values(&s.model, r, field, Pick::default()).unwrap()
}

/// A uniform bar at constant amplitude: every node's life is Basquin's at the bar's stress, and
/// the mean stress corrections give their formulas' equivalent amplitudes (σ = 200 MPa, S_u = 800,
/// S_y = 600: Goodman σ_a/(1 − σ_m/S_u), Gerber σ_a/(1 − (σ_m/S_u)²), Soderberg σ_a/(1 − σ_m/S_y),
/// Smith-Watson-Topper √((σ_a + σ_m) σ_a)).
#[test]
fn a_uniform_bar_reproduces_the_basquin_curve_and_the_mean_stress_corrections() {
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, None);
    // The data is stored in SI and read by no solver: the result stays current.
    assert!(s.result("Pull").is_some(), "fatigue data keeps the result current");
    let stored = s.model.material("Steel").and_then(|m| m.fatigue.clone()).unwrap();
    assert_eq!(stored.curve, fieldcraft_model::SnCurve::Basquin { coefficient: 1e9, exponent: B });
    let sigma = 200.0;
    let cases: [(Value, &str, f64); 7] = [
        (json!({"type": "stress_ratio", "ratio": -1}), "none", sigma),
        (json!({"type": "stress_ratio", "ratio": -1}), "goodman", sigma),
        (json!({"type": "stress_ratio", "ratio": 0}), "goodman", 100.0 / (1.0 - 100.0 / 800.0)),
        (json!({"type": "stress_ratio", "ratio": 0}), "gerber", 100.0 / (1.0 - (100.0f64 / 800.0).powi(2))),
        (json!({"type": "stress_ratio", "ratio": 0}), "soderberg", 100.0 / (1.0 - 100.0 / 600.0)),
        (json!({"type": "constant_amplitude", "max": 1.5, "min": -0.5}), "goodman", 200.0 / (1.0 - 100.0 / 800.0)),
        // σ_a = σ_m = 100, σ_max = 200: √(200 · 100).
        (json!({"type": "stress_ratio", "ratio": 0}), "swt", 20000.0f64.sqrt()),
    ];
    for (loading, correction, equivalent) in cases {
        assess(&mut s, loading.clone(), correction);
        assert!(s.result("Pull").is_some(), "an assessment keeps the result current");
        let n = basquin(equivalent);
        for v in values(&s, Field::FatigueLogLife) {
            assert!((v - n.log10()).abs() < 1e-9, "{loading} {correction}: log life {v}, Basquin {}", n.log10());
        }
        for d in values(&s, Field::FatigueDamage) {
            assert!(close(d, 1.0 / n, 1e-9), "{loading} {correction}: {d}");
        }
        let r = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap();
        assert_eq!(r["life_unit"], "cycles");
        assert_eq!(r["nodes"]["assessed"], 44, "{r}");
        assert!(close(r["min_life"]["life"].as_f64().unwrap(), n, 1e-9), "{r}");
        assert!(close(r["min_life"]["equivalent_amplitude"].as_f64().unwrap(), equivalent, 1e-9), "{r}");
        assert_eq!(r["units"]["stress"], "MPa");
    }
    // A path plot along the bar reads the same field.
    let path = s
        .execute("results.path", &json!({"step": "Pull", "field": "fatigue_log_life", "points": [[0.5, 0.5, 0.5], [9.5, 0.5, 0.5]], "samples": 5}))
        .unwrap();
    // The last case assessed above is SWT at R = 0: σ_ar = √(200 · 100).
    let last = basquin(20000.0f64.sqrt()).log10();
    let along = path["values"].as_array().unwrap();
    assert!(along.len() == 5 && along.iter().all(|v| (v.as_f64().unwrap() - last).abs() < 1e-9), "{path}");
    // No endurance limit: no safety factor field.
    assert!(field_values(&s.model, s.result("Pull").unwrap(), Field::FatigueSafetyFactor, Pick::default()).is_err());
}

/// Fatigue data goes in and replies come out in the display units, and the stored data is SI:
/// the same bar in Pa and in GPa gives the life of the MPa session.
#[test]
fn fatigue_data_and_replies_follow_the_display_units() {
    for (system, unit, per_mpa) in [("m-kg-s-N-Pa", "Pa", 1e6), ("mm-kg-ms-kN-GPa", "GPa", 1e-3)] {
        let mut s = Session::default();
        bar(&mut s);
        s.execute("model.units", &json!({"system": system})).unwrap();
        let fatigue = json!({"curve": {"type": "basquin", "coefficient": SIGMA_F * per_mpa, "exponent": B}, "endurance_limit": 150.0 * per_mpa});
        s.execute("model.material.strength", &json!({"name": "Steel", "yield": 600.0 * per_mpa, "ultimate": 800.0 * per_mpa})).unwrap();
        s.execute("solve.static", &json!({"step": "Pull"})).unwrap();
        s.execute("model.material.fatigue", &json!({"name": "Steel", "fatigue": fatigue})).unwrap();
        let stored = s.model.material("Steel").and_then(|m| m.fatigue.clone()).unwrap();
        let ultimate = s.model.material("Steel").and_then(|m| m.strength).and_then(|s| s.ultimate).unwrap();
        assert!(close(stored.endurance_limit.unwrap(), 1.5e8, 1e-12) && close(ultimate, 8e8, 1e-12), "{system}: {stored:?}");
        assert_eq!(stored.curve, fieldcraft_model::SnCurve::Basquin { coefficient: 1e9, exponent: B }, "{system}");
        assess(&mut s, json!({"type": "stress_ratio", "ratio": -1}), "swt");
        for d in values(&s, Field::FatigueDamage) {
            assert!(close(d, 1.0 / basquin(200.0), 1e-9), "{system}: {d}");
        }
        let r = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap();
        assert_eq!(r["units"]["stress"], unit, "{r}");
        for key in ["stress_amplitude", "equivalent_amplitude"] {
            assert!(close(r["min_life"][key].as_f64().unwrap(), 200.0 * per_mpa, 1e-9), "{system} {key}: {r}");
        }
        assert!(close(r["min_life"]["safety_factor"].as_f64().unwrap(), 0.75, 1e-9), "{system}: {r}");
    }
}

/// The safety factor against the endurance limit, and infinite life below it: S_e = 150 MPa,
/// fully reversed σ_a = 200 (n = 0.75, finite life) and σ_a = 100 (n = 1.5, infinite life, no
/// damage, drawn in the top band and left out of the range).
#[test]
fn the_endurance_limit_gives_infinite_life_and_the_safety_factor() {
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, Some(150.0));
    assess(&mut s, json!({"type": "stress_ratio", "ratio": -1}), "goodman");
    for v in values(&s, Field::FatigueSafetyFactor) {
        assert!(close(v, 0.75, 1e-9), "{v}");
    }
    assert!(values(&s, Field::FatigueLogLife).iter().all(|v| v.is_finite()));
    assess(&mut s, json!({"type": "stress_ratio", "ratio": -1, "scale": 0.5}), "goodman");
    assert!(values(&s, Field::FatigueSafetyFactor).iter().all(|v| close(*v, 1.5, 1e-9)));
    assert!(values(&s, Field::FatigueLogLife).iter().all(|v| *v == f64::INFINITY));
    assert!(values(&s, Field::FatigueDamage).iter().all(|v| *v == 0.0));
    let r = s.execute("results.fatigue", &json!({})).unwrap();
    assert_eq!((r["min_life"].clone(), r["nodes"]["infinite_life"].clone()), (Value::Null, json!(44)), "{r}");
    assert!(close(r["min_safety_factor"]["value"].as_f64().unwrap(), 1.5, 1e-9), "{r}");
    let c = s.execute("results.contour", &json!({"step": "Pull", "field": "fatigue_safety_factor"})).unwrap();
    assert_eq!(c["contour"]["field"], "fatigue_safety_factor", "{c}");
    assert_eq!(c["contour"]["unit"], Value::Null);
    let life = s.execute("results.contour", &json!({"field": "fatigue_log_life"})).unwrap();
    assert_eq!(life["contour"]["range"], Value::Null, "every value infinite: no finite range: {life}");
}

/// Miner's sum of a two-block history, by hand: three cycles at ±1 and five at ±0.5 times the
/// bar's 200 MPa, repeated: damage 3/N(200) + 5/N(100) per block, life its inverse in blocks.
#[test]
fn a_two_block_history_gives_miners_sum() {
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, None);
    let mut factors = Vec::new();
    for _ in 0..3 {
        factors.extend([1.0, -1.0]);
    }
    for _ in 0..5 {
        factors.extend([0.5, -0.5]);
    }
    assess(&mut s, json!({"type": "history", "factors": factors}), "goodman");
    let hand = 3.0 / basquin(200.0) + 5.0 / basquin(100.0);
    for d in values(&s, Field::FatigueDamage) {
        assert!(close(d, hand, 1e-9), "{d} against {hand}");
    }
    let r = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap();
    assert_eq!(r["life_unit"], "blocks");
    assert_eq!(r["cycles"], json!([{"range": 2.0, "mean": 0.0, "count": 3.0}, {"range": 1.0, "mean": 0.0, "count": 5.0}]), "{r}");
    assert_eq!(r["cycles_per_block"], 8.0);
    assert!(close(r["min_life"]["life"].as_f64().unwrap(), 1.0 / hand, 1e-9), "{r}");
    // Counted once from rest instead: 17 points, 16 ranges, half a cycle each in all (ASTM
    // E1049's count of a history that does not repeat).
    let mut once = factors.clone();
    once.insert(0, 0.0);
    assess(&mut s, json!({"type": "history", "factors": once, "counting": "once"}), "goodman");
    let r = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap();
    assert_eq!(r["cycles_per_block"].as_f64(), Some(8.0), "{r}");
}

/// A plate with a small circular hole in tension, 2D plane stress (the oracle case
/// kirsch-plate-plane-stress's mesh: W = 60a, a quarter by symmetry). Kirsch's Kt = 3 puts
/// σ_xx = 3S at the top of the hole; at S = 100 MPa fully reversed the life there follows from
/// the S-N curve at 300 MPa (Kirsch, Z. VDI 42 (1898) 797–807; Timoshenko & Goodier §35). The FE
/// Kt is within the oracle case's 2 %, which moves log₁₀ N by at most |1/b| log₁₀ 1.02 = 0.086.
#[test]
fn the_life_at_a_hole_follows_its_stress_concentration() {
    let mut s = Session::default();
    let r45 = std::f64::consts::FRAC_1_SQRT_2;
    let script = json!([
        {"command": "mesh.block", "params": {"body": "Plate", "kind": "quad8", "corners": [[1.0, 0, 0], [30.0, 0, 0], [30.0, 30.0, 0], [r45, r45, 0]], "divisions": [40, 16], "bias": [40, 1], "edges": [{"corners": [1, 4], "arc": {"center": [0, 0, 0]}}, {"corners": [1, 2], "name": "y0"}, {"corners": [2, 3], "name": "load"}]}},
        {"command": "mesh.block", "params": {"body": "Plate", "kind": "quad8", "corners": [[r45, r45, 0], [30.0, 30.0, 0], [0, 30.0, 0], [0, 1.0, 0]], "divisions": [40, 16], "bias": [40, 1], "edges": [{"corners": [1, 4], "arc": {"center": [0, 0, 0]}}, {"corners": [3, 4], "name": "x0"}]}},
        {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Plate", "face": "area"}]}},
        {"command": "model.set.create", "params": {"name": "x0", "geometry": [{"body": "Plate", "edge": "x0"}]}},
        {"command": "model.set.create", "params": {"name": "y0", "geometry": [{"body": "Plate", "edge": "y0"}]}},
        {"command": "model.set.create", "params": {"name": "load", "geometry": [{"body": "Plate", "edge": "load"}]}},
        {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 200000.0, "poisson": 0.3},
            "strength": {"yield": 600, "ultimate": 800}, "fatigue": {"curve": {"type": "basquin", "coefficient": SIGMA_F, "exponent": B}}}},
        {"command": "model.section.create", "params": {"name": "plate", "set": "all", "material": "Steel", "kind": {"type": "plane_stress", "thickness": 0.1}}},
        {"command": "model.boundary_condition.create", "params": {"name": "sx", "type": "symmetry", "target": {"set": "x0"}, "plane": "x"}},
        {"command": "model.boundary_condition.create", "params": {"name": "sy", "type": "symmetry", "target": {"set": "y0"}, "plane": "y"}},
        {"command": "model.load.create", "params": {"name": "S", "type": "traction", "set": "load", "vector": [100, 0, 0]}},
        {"command": "model.step.create", "params": {"name": "Tension", "procedure": {"type": "static"}, "boundary_conditions": ["sx", "sy"], "loads": ["S"]}},
        {"command": "solve.static", "params": {}},
        {"command": "model.fatigue.set", "params": {"step": "Tension", "loading": {"type": "stress_ratio", "ratio": -1}, "measure": "max_abs_principal", "mean_stress": "goodman"}},
    ]);
    s.run_script(&script).unwrap();
    let r = s.execute("results.fatigue", &json!({"step": "Tension"})).unwrap();
    // The least life is at the top of the hole, (0, 1).
    let xyz = r["min_life"]["xyz"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect::<Vec<_>>();
    assert!(xyz[0].abs() < 1e-9 && (xyz[1] - 1.0).abs() < 1e-9, "{r}");
    let amplitude = r["min_life"]["stress_amplitude"].as_f64().unwrap();
    let kt = amplitude / 100.0;
    assert!((kt - 3.0).abs() < 0.02 * 3.0, "Kt {kt}");
    // The node's life is Basquin's at its own stress exactly, and Kirsch's within the Kt band.
    let life = r["min_life"]["life"].as_f64().unwrap();
    assert!(close(life, basquin(amplitude), 1e-12), "{life}");
    let theory = basquin(300.0);
    let log_error = (life.log10() - theory.log10()).abs();
    assert!(log_error < 10.0 * 1.02f64.log10(), "log₁₀ N {} against Kirsch's {} ({log_error})", life.log10(), theory.log10());
    // Far from the hole the stress is the remote one and the life Basquin's at S.
    let far = s.execute("solve.probe", &json!({"step": "Tension", "at": [[30, 15, 0]]})).unwrap();
    let remote = far["nodes"][0]["fatigue"]["stress_amplitude"].as_f64().unwrap();
    assert!((remote - 100.0).abs() < 2.0, "{far}");
    assert_eq!(far["units"]["stress_amplitude"], "MPa", "{far}");
    assert!(far["nodes"][0]["fatigue"]["life"].as_f64().unwrap() > 1e3 * life);
    // The contour and the path plot read the same field.
    let c = s.execute("results.contour", &json!({"step": "Tension", "field": "fatigue_log_life"})).unwrap();
    assert!((c["contour"]["range"]["min"]["value"].as_f64().unwrap() - life.log10()).abs() < 1e-9, "{c}");
}

/// The fields follow the saved definitions: a file saved with the result opens with the same
/// fatigue fields, recomputed (the results encoding is unchanged).
#[test]
fn fatigue_fields_survive_save_and_open() {
    let d = std::env::temp_dir().join(format!("fieldcraft-fatigue-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, Some(150.0));
    assess(&mut s, json!({"type": "history", "factors": [0, 1, -0.5, 0.8, -1, 0]}), "gerber");
    let before = values(&s, Field::FatigueDamage);
    let path = d.join("bar.fieldcraft");
    s.execute("file.save_as", &json!({"path": path})).unwrap();
    let mut t = Session::default();
    t.execute("file.open", &json!({"path": path})).unwrap();
    assert_eq!(t.model, s.model);
    assert!(t.result("Pull").is_some(), "the saved result is current");
    assert_eq!(values(&t, Field::FatigueDamage), before);
    // Undo takes an assessment back like any edit.
    t.execute("model.fatigue.delete", &json!({"step": "Pull"})).unwrap();
    assert!(field_values(&t.model, t.result("Pull").unwrap(), Field::FatigueDamage, Pick::default()).is_err());
    t.execute("edit.undo", &json!({})).unwrap();
    assert_eq!(values(&t, Field::FatigueDamage), before);
    let _ = std::fs::remove_dir_all(&d);
}

/// Hostile and unsupported input is refused by name, leaving the model as it was.
#[test]
fn hostile_fatigue_input_is_refused() {
    let mut s = Session::default();
    bar(&mut s);
    let e = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap_err().to_string();
    assert!(e.contains("model.fatigue.set"), "{e}");
    let e = s.execute("results.contour", &json!({"step": "Pull", "field": "fatigue_damage"})).unwrap_err().to_string();
    assert!(e.contains("model.fatigue.set"), "{e}");
    // A static step that is defined but not solved has no result to assess.
    s.execute(
        "model.step.create",
        &json!({"name": "Unsolved", "procedure": {"type": "static"}, "boundary_conditions": ["sx", "sy", "sz"], "loads": ["pull"]}),
    )
    .unwrap();
    s.execute(
        "model.fatigue.set",
        &json!({"step": "Unsolved", "loading": {"type": "stress_ratio", "ratio": -1}, "measure": "signed_von_mises", "mean_stress": "swt"}),
    )
    .unwrap();
    assert!(s.execute("results.fatigue", &json!({"step": "Unsolved"})).is_err());
    s.execute("model.fatigue.delete", &json!({"step": "Unsolved"})).unwrap();
    assess(&mut s, json!({"type": "stress_ratio", "ratio": -1}), "soderberg");
    let e = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap_err().to_string();
    assert!(e.contains("fatigue data") && e.contains("model.material.fatigue"), "{e}");
    s.execute("model.material.fatigue", &json!({"name": "Steel", "fatigue": {"curve": {"type": "basquin", "coefficient": 900, "exponent": -0.09}}}))
        .unwrap();
    let e = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap_err().to_string();
    assert!(e.contains("Steel") && e.contains("yield strength") && e.contains("model.material.strength"), "{e}");
    // The probe says why it has no fatigue, and keeps the rest.
    let p = s.execute("solve.probe", &json!({"step": "Pull", "nodes": [1]})).unwrap();
    assert!(p["fatigue_unavailable"].as_str().unwrap().contains("yield strength") && p["nodes"][0]["stress"].is_array(), "{p}");
    let before = s.model.clone();
    let assessment = |loading: Value| json!({"step": "Pull", "loading": loading, "measure": "signed_von_mises", "mean_stress": "none"});
    for bad in [
        json!({"step": "Modes", "loading": {"type": "stress_ratio", "ratio": -1}, "measure": "signed_von_mises", "mean_stress": "none"}),
        json!({"step": "Nope", "loading": {"type": "stress_ratio", "ratio": -1}, "measure": "signed_von_mises", "mean_stress": "none"}),
        json!({"loading": {"type": "stress_ratio", "ratio": -1}, "measure": "signed_von_mises", "mean_stress": "none"}),
        json!({"step": "Pull", "loading": {"type": "stress_ratio", "ratio": -1}, "mean_stress": "none"}),
        json!({"step": "Pull", "loading": {"type": "stress_ratio", "ratio": -1}, "measure": "tresca", "mean_stress": "none"}),
        json!({"step": "Pull", "loading": {"type": "stress_ratio", "ratio": -1}, "measure": "signed_von_mises", "mean_stress": "morrow"}),
        json!({"step": "Pull", "loading": {"type": "constant_amplitude", "max": "NaN", "min": 0}, "measure": "signed_von_mises", "mean_stress": "swt"}),
        json!({"step": "Pull", "loading": {"type": "history", "factors": []}, "measure": "signed_von_mises", "mean_stress": "swt"}),
        json!({"step": "Pull", "loading": {"type": "stress_ratio", "ratio": -1}, "measure": "signed_von_mises", "mean_stress": "none", "stress_factor": 0}),
        json!({"step": "Pull", "loading": {"type": "stress_ratio", "ratio": -1}, "measure": "signed_von_mises", "mean_stress": "none", "stress_factor": "1e400"}),
        json!({"step": 7, "loading": {"type": "stress_ratio", "ratio": -1}, "measure": "signed_von_mises", "mean_stress": "none"}),
        assessment(json!({"type": "stress_ratio", "ratio": 3})),
        assessment(json!({"type": "stress_ratio", "ratio": "half"})),
        assessment(json!({"type": "constant_amplitude", "max": -1, "min": 1})),
        assessment(json!({"type": "constant_amplitude", "max": 1e300, "min": 0})),
        assessment(json!({"type": "history", "factors": [1]})),
        assessment(json!({"type": "history", "factors": vec![0.5; fieldcraft_model::fatigue::MAX_HISTORY + 1]})),
        assessment(json!({"type": "history", "factors": [0, "x"]})),
        assessment(json!({"type": "spectrum", "levels": [1]})),
        assessment(json!(null)),
    ] {
        assert!(s.execute("model.fatigue.set", &bad).is_err(), "{bad}");
    }
    for bad in [
        json!({"name": "Steel", "fatigue": {"curve": {"type": "basquin", "coefficient": -1, "exponent": -0.1}}}),
        json!({"name": "Steel", "fatigue": {"curve": {"type": "basquin", "coefficient": 900, "exponent": 0.1}}}),
        json!({"name": "Steel", "fatigue": {"curve": {"type": "table", "points": [{"cycles": 1e6, "amplitude": 300}, {"cycles": 1e3, "amplitude": 500}]}}}),
        json!({"name": "Steel", "fatigue": {"curve": {"type": "table", "points": vec![json!({"cycles": 1e3, "amplitude": 500}); 65]}}}),
        json!({"name": "Steel", "fatigue": {"curve": {"type": "basquin", "coefficient": 900, "exponent": -0.1}, "endurance_limit": 1000}}),
        json!({"name": "Steel", "fatigue": {"curve": {"type": "basquin", "coefficient": "9e999", "exponent": -0.1}}}),
        json!({"name": "Nope", "fatigue": null}),
        json!({"name": "Steel"}),
    ] {
        assert!(s.execute("model.material.fatigue", &bad).is_err(), "{bad}");
    }
    // The strengths are the material's own: in the fatigue data they are refused, pointing there.
    for key in ["ultimate_strength", "yield_strength"] {
        let mut fatigue = json!({"curve": {"type": "basquin", "coefficient": 900, "exponent": -0.1}});
        fatigue[key] = json!(800);
        let e = s.execute("model.material.fatigue", &json!({"name": "Steel", "fatigue": fatigue})).unwrap_err().to_string();
        assert!(e.contains(key) && e.contains("model.material.strength"), "{e}");
    }
    assert!(s.execute("model.fatigue.delete", &json!({"step": "Modes"})).is_err());
    assert!(s.execute("results.fatigue", &json!({"step": "Modes"})).is_err(), "a step with no result");
    assert_eq!(s.model, before, "refusals change nothing");
    // Not a linear static result: a frequency step's fields have no fatigue.
    s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
    assert!(s.execute("results.fatigue", &json!({"step": "Modes"})).is_err());
    // Removing the data, then the assessment.
    s.execute("model.material.fatigue", &json!({"name": "Steel", "fatigue": null})).unwrap();
    assert!(s.model.material("Steel").unwrap().fatigue.is_none());
    s.execute("model.fatigue.delete", &json!({"step": "Pull"})).unwrap();
    assert!(s.model.fatigue_assessments().is_empty());
    assert!(s.execute("model.fatigue.delete", &json!({"step": "Pull"})).is_err());
}

/// The longest history runs (a repeated block of 100 000 factors with tens of thousands of
/// distinct cycles over the bar's 44 nodes) and its reply lists a bounded number of cycles.
#[test]
fn the_longest_history_runs_with_a_bounded_reply() {
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, None);
    let factors: Vec<f64> = (0..fieldcraft_model::fatigue::MAX_HISTORY).map(|i| if i % 2 == 0 { 1.0 + i as f64 * 1e-6 } else { -1.0 }).collect();
    assess(&mut s, json!({"type": "history", "factors": factors}), "none");
    let r = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap();
    assert!(r["distinct_cycles"].as_u64().unwrap() > 1000, "{}", r["distinct_cycles"]);
    assert!(r["cycles"].as_array().unwrap().len() <= 200);
    assert!(r["min_life"]["life"].as_f64().unwrap() > 0.0);
}

/// A step that has a fatigue assessment cannot be edited into one that is not linear static
/// (the saved file would not open again), and nothing changes when it is refused. A model that
/// was saved opens again after every accepted command of the sequence.
#[test]
fn an_assessed_step_cannot_become_a_step_fatigue_cannot_read() {
    let d = std::env::temp_dir().join(format!("fieldcraft-fatigue-edit-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    let count = std::cell::Cell::new(0);
    let reopens = |s: &mut Session, what: &str| {
        count.set(count.get() + 1);
        let path = d.join(format!("m{}.fieldcraft", count.get()));
        s.execute("file.save_as", &json!({"path": path})).unwrap();
        let mut t = Session::default();
        t.execute("file.open", &json!({"path": path})).unwrap_or_else(|e| panic!("after {what} the saved file does not open: {e}"));
        assert_eq!(t.model, s.model, "{what}");
    };
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, None);
    reopens(&mut s, "the material data");
    assess(&mut s, json!({"type": "stress_ratio", "ratio": -1}), "goodman");
    reopens(&mut s, "the assessment");
    let before = s.model.clone();
    for procedure in [json!({"type": "nonlinear_static"}), json!({"type": "frequency", "modes": 2})] {
        let e = s.execute("model.step.edit", &json!({"name": "Pull", "procedure": procedure})).unwrap_err().to_string();
        assert!(e.contains("fatigue assessment") && e.contains("model.fatigue.delete"), "{e}");
        assert_eq!(s.model, before, "a refusal changes nothing");
    }
    // An edit that keeps the procedure linear static is fine; deleting the assessment first
    // allows the change; deleting the step takes its assessment along.
    s.execute("model.step.edit", &json!({"name": "Pull", "procedure": {"type": "static"}})).unwrap();
    reopens(&mut s, "a static step edit");
    s.execute("model.fatigue.delete", &json!({"step": "Pull"})).unwrap();
    s.execute("model.step.edit", &json!({"name": "Pull", "procedure": {"type": "nonlinear_static"}})).unwrap();
    reopens(&mut s, "the procedure change after deleting the assessment");
    let _ = std::fs::remove_dir_all(&d);
}

/// A load with equal maximum and minimum has no cycle but can overload the material: a mean of
/// 1000 MPa against an ultimate strength of 800 is a static failure (life 0, safety factor
/// below 1, counted in the reply), and without an ultimate strength the reply says that no
/// static check was made.
#[test]
fn a_static_overload_is_reported_not_called_safe() {
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, Some(150.0));
    assess(&mut s, json!({"type": "constant_amplitude", "max": 5, "min": 5}), "goodman");
    let r = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap();
    assert_eq!(r["nodes"]["static_failures"], 44, "{r}");
    assert_eq!(r["nodes"]["infinite_life"], 0, "{r}");
    assert_eq!(r["min_life"]["life"], 0.0, "{r}");
    assert!(close(r["min_safety_factor"]["value"].as_f64().unwrap(), 0.8, 1e-9), "{r}");
    assert_eq!(r["static_check"], true);
    assert!(values(&s, Field::FatigueLogLife).iter().all(|v| v.is_finite()), "a static failure is drawn at the shortest life");
    // A cycle that peaks past the strength (σ_a = 1000, σ_m = 100) is one, whatever the correction.
    assess(&mut s, json!({"type": "constant_amplitude", "max": 5.5, "min": -4.5}), "none");
    let r = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap();
    assert_eq!(r["nodes"]["static_failures"], 44, "{r}");
    // No ultimate strength: no static check, and the reply says so.
    s.execute("model.material.strength", &json!({"name": "Steel", "yield": 600})).unwrap();
    s.execute("solve.static", &json!({"step": "Pull"})).unwrap();
    assess(&mut s, json!({"type": "constant_amplitude", "max": 5, "min": 5}), "swt");
    let r = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap();
    assert_eq!(r["static_check"], false, "{r}");
    assert!(r["warnings"].to_string().contains("no static check"), "{r}");
}

/// The stress factor multiplies the amplitude and the mean alike: R = 0 at 200 MPa with factor 2
/// reads σ_a = σ_m = 200, Goodman σ_ar = 200 / (1 − 200/800) (amplitude alone gave 228.6).
#[test]
fn the_stress_factor_scales_the_mean_too() {
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, None);
    s.execute(
        "model.fatigue.set",
        &json!({"step": "Pull", "loading": {"type": "stress_ratio", "ratio": 0}, "measure": "signed_von_mises", "mean_stress": "goodman", "stress_factor": 2}),
    )
    .unwrap();
    let r = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap();
    assert!(close(r["min_life"]["mean_stress"].as_f64().unwrap(), 200.0, 1e-9), "{r}");
    assert!(close(r["min_life"]["equivalent_amplitude"].as_f64().unwrap(), 200.0 / 0.75, 1e-9), "{r}");
}

/// The yield check reads the stress the curve sees: the bar's 200 MPa against S_y = 600 is
/// below yield at factor 1 and above it at factor 4 (800 MPa local), at constant amplitude R = -1.
#[test]
fn the_yield_flag_follows_the_stress_factor() {
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, None);
    let above = |s: &mut Session, factor: f64| {
        s.execute(
            "model.fatigue.set",
            &json!({"step": "Pull", "loading": {"type": "constant_amplitude", "max": 1, "min": -1}, "measure": "signed_von_mises", "mean_stress": "none", "stress_factor": factor}),
        )
        .unwrap();
        s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap()["nodes"]["above_yield"].as_u64().unwrap()
    };
    assert_eq!(above(&mut s, 1.0), 0);
    assert_eq!(above(&mut s, 4.0), 44);
}

/// One history, both countings: repeated gives a life in blocks (Basquin's life at 200 MPa for
/// [0, 1, -1, 0]); once gives its damage and no life (no life field, null life in the reply).
#[test]
fn a_history_counted_once_has_damage_and_no_life() {
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, None);
    let history = json!([0, 1, -1, 0]);
    assess(&mut s, json!({"type": "history", "factors": history, "counting": "repeated"}), "none");
    let r = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap();
    assert_eq!(r["life_unit"], "blocks");
    assert!(close(r["min_life"]["life"].as_f64().unwrap(), basquin(200.0), 1e-9), "{r}");
    let repeated_damage = r["min_life"]["damage"].as_f64().unwrap();
    assert!(close(repeated_damage, 1.0 / basquin(200.0), 1e-9), "{r}");
    assess(&mut s, json!({"type": "history", "factors": history, "counting": "once"}), "none");
    let r = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap();
    assert_eq!(r["life_unit"], "none", "{r}");
    assert!(r["life_note"].as_str().unwrap().contains("no life"), "{r}");
    assert!(r["min_life"]["life"].is_null() && r["min_life"]["log10_life"].is_null(), "{r}");
    // Counted once: half a cycle of 200, and two halves of range 1 (amplitude 100) at different means.
    let once_damage = 0.5 / basquin(200.0) + 1.0 / basquin(100.0);
    assert!(close(r["min_life"]["damage"].as_f64().unwrap(), once_damage, 1e-9), "{r}");
    assert!(!r["fields"].to_string().contains("fatigue_log_life"), "{r}");
    let e = s.execute("results.contour", &json!({"step": "Pull", "field": "fatigue_log_life"})).unwrap_err().to_string();
    assert!(e.contains("counted once"), "{e}");
    assert!(field_values(&s.model, s.result("Pull").unwrap(), Field::FatigueLogLife, Pick::default()).is_err());
    assert!(values(&s, Field::FatigueDamage).iter().all(|d| close(*d, once_damage, 1e-9)));
    let p = s.execute("solve.probe", &json!({"step": "Pull", "nodes": [1]})).unwrap();
    assert!(p["nodes"][0]["fatigue"]["life"].is_null(), "{p}");
}

/// A path plot through nodes of infinite life marks them: the values are null (an infinite life
/// has no interpolated number) and `infinite_life` is true there, so it is not read as outside
/// the part (null in both `values` and `infinite_life`).
#[test]
fn a_path_marks_where_the_life_is_infinite() {
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, Some(150.0));
    assess(&mut s, json!({"type": "stress_ratio", "ratio": -1, "scale": 0.5}), "goodman");
    let path = json!({"step": "Pull", "field": "fatigue_log_life", "points": [[0.5, 0.5, 0.5], [9.5, 0.5, 0.5], [12.0, 0.5, 0.5]], "samples": 7});
    let r = s.execute("results.path", &path).unwrap();
    let values = r["values"].as_array().unwrap();
    let marks = r["infinite_life"].as_array().unwrap();
    assert!(values[0].is_null() && marks[0] == json!(true), "{r}");
    assert!(values.last().unwrap().is_null() && marks.last().unwrap().is_null(), "outside the part is null in both: {r}");
    // A finite life is a number and is not marked.
    assess(&mut s, json!({"type": "stress_ratio", "ratio": -1}), "goodman");
    let r = s.execute("results.path", &path).unwrap();
    assert!(r["values"][0].is_number() && r["infinite_life"][0] == json!(false), "{r}");
}

/// A node two materials share takes a static failure in one of them before a larger damage summed in
/// the other, and is above yield when either material is, whichever is read first.
#[test]
fn a_shared_node_keeps_the_worse_materials_failure_and_yield() {
    let curve = |coefficient: f64| json!({"type": "basquin", "coefficient": coefficient, "exponent": -0.5});
    // At 200 MPa: past an ultimate strength of 180 (damage 2), and three cycles of 0.6 cycles' life
    // each (damage 4.96) in a material with no strength.
    let fails = json!({"fatigue": {"curve": curve(2000.0)}, "strength": {"yield": 150, "ultimate": 180}});
    let wears = json!({"fatigue": {"curve": curve(220.0)}});
    let three = json!({"type": "history", "factors": [-1, 1, -1, 1, -1, 1], "counting": "repeated"});
    for (a, b, name) in [(&fails, &wears, "Steel"), (&wears, &fails, "Z")] {
        let r = shared(a, b, three.clone());
        assert_eq!((&r["nodes"]["assessed"], &r["nodes"]["static_failures"]), (&json!(1), &json!(1)), "{r}");
        assert_eq!((&r["min_life"]["life"], &r["min_life"]["material"]), (&json!(0.0), &json!(name)), "{r}");
        assert!(close(r["min_life"]["strength_factor"].as_f64().unwrap(), 0.9, 1e-9) && r["min_life"]["safety_factor"].is_null(), "{r}");
    }
    // Above yield in the material with the smaller damage.
    let yields = json!({"fatigue": {"curve": curve(2000.0)}, "strength": {"yield": 100}});
    let wears = json!({"fatigue": {"curve": curve(400.0)}});
    for (a, b, name) in [(&yields, &wears, "Z"), (&wears, &yields, "Steel")] {
        let r = shared(a, b, json!({"type": "stress_ratio", "ratio": -1}));
        assert_eq!((&r["nodes"]["above_yield"], &r["min_life"]["material"]), (&json!(1), &json!(name)), "{r}");
    }
}

/// The bar in two materials, `Steel` (elements 1 to 5) and `Z` (6 to 10), each given `{"fatigue",
/// "strength"?}` (the strength before the solve: it is a step input), assessed under `loading`
/// with no correction: the summary over node 6, which belongs to both (the materials are read in
/// the order of their names).
fn shared(first: &Value, second: &Value, loading: Value) -> Value {
    let mut s = Session::default();
    bar(&mut s);
    s.run_script(&json!([
        {"command": "model.set.create", "params": {"name": "near", "elements": [1, 2, 3, 4, 5]}},
        {"command": "model.set.create", "params": {"name": "half", "elements": [6, 7, 8, 9, 10]}},
        {"command": "model.section.edit", "params": {"name": "bar", "set": "near", "material": "Steel", "kind": {"type": "solid"}}},
        {"command": "model.material.create", "params": {"name": "Z", "elastic": {"type": "isotropic", "young": 200000, "poisson": 0}, "density": 7.85e-9}},
        {"command": "model.section.create", "params": {"name": "second", "set": "half", "material": "Z", "kind": {"type": "solid"}}},
        {"command": "model.set.create", "params": {"name": "shared", "nodes": [6]}},
    ]))
    .unwrap();
    let materials = [("Steel", first), ("Z", second)];
    for (name, m) in materials {
        if let Some(strength) = m.get("strength") {
            let mut p = strength.clone();
            p["name"] = json!(name);
            s.execute("model.material.strength", &p).unwrap();
        }
    }
    s.execute("solve.static", &json!({"step": "Pull"})).unwrap();
    for (name, m) in materials {
        s.execute("model.material.fatigue", &json!({"name": name, "fatigue": m["fatigue"]})).unwrap();
    }
    assess(&mut s, loading, "none");
    s.execute("results.fatigue", &json!({"step": "Pull", "set": "shared"})).unwrap()
}

/// A steady load (R = 1) has no cycle to count, but its mean is still assessed as a cycle of no
/// amplitude: the bar's 200 MPa mean gives Goodman's and Gerber's safety factor S_u/σ_m = 4, none
/// without a correction or with SWT (infinite), and no damage; at 3.5 times the load (700 MPa,
/// past S_y = 600 and below S_u = 800) Soderberg's mean is a static failure, safety factor
/// S_y/σ_m.
#[test]
fn a_steady_load_is_assessed_at_its_mean() {
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, Some(150.0));
    for (correction, n) in
        [("goodman", json!(4.0)), ("gerber", json!(4.0)), ("soderberg", json!(3.0)), ("none", json!("infinite")), ("swt", json!("infinite"))]
    {
        assess(&mut s, json!({"type": "stress_ratio", "ratio": 1}), correction);
        let r = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap();
        assert_eq!((&r["distinct_cycles"], &r["nodes"]["infinite_life"], &r["nodes"]["static_failures"]), (&json!(0), &json!(44), &json!(0)), "{r}");
        let got = &r["min_safety_factor"]["value"];
        match n.as_f64() {
            Some(n) => assert!(close(got.as_f64().unwrap(), n, 1e-9), "{correction}: {r}"),
            None => assert_eq!(got, &n, "{correction}: {r}"),
        }
        assert!(values(&s, Field::FatigueDamage).iter().all(|d| *d == 0.0), "{correction}");
    }
    assess(&mut s, json!({"type": "stress_ratio", "ratio": 1, "scale": 3.5}), "soderberg");
    let r = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap();
    assert_eq!(r["nodes"]["static_failures"], 44, "{r}");
    assert!(close(r["min_safety_factor"]["value"].as_f64().unwrap(), 600.0 / 700.0, 1e-9), "{r}");
    assert_eq!(r["min_life"]["life"], 0.0, "{r}");
    // A history of one repeated factor is the same steady load.
    assess(&mut s, json!({"type": "history", "factors": [3.5, 3.5, 3.5]}), "soderberg");
    assert_eq!(s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap()["nodes"]["static_failures"], 44);
    // Goodman at the same mean is no failure: 800/700.
    assess(&mut s, json!({"type": "stress_ratio", "ratio": 1, "scale": 3.5}), "goodman");
    let r = s.execute("results.fatigue", &json!({"step": "Pull"})).unwrap();
    assert_eq!(r["nodes"]["static_failures"], 0, "{r}");
    assert!(close(r["min_safety_factor"]["value"].as_f64().unwrap(), 800.0 / 700.0, 1e-9), "{r}");
}

/// A node shared by a material that fails statically without an endurance limit (S_u = 180
/// against 200 MPa: strength factor 0.9) and one with an endurance limit far above the stress
/// (S_e = 400 against σ_a = 200: safety factor 2) has a safety factor of at most its strength
/// factor, 0.9, whichever material is read first.
#[test]
fn a_shared_node_keeps_the_static_bound_on_its_safety_factor() {
    let curve = json!({"type": "basquin", "coefficient": 2000, "exponent": -0.5});
    let fails = json!({"fatigue": {"curve": curve}, "strength": {"yield": 150, "ultimate": 180}});
    let endures = json!({"fatigue": {"curve": curve, "endurance_limit": 400}});
    for (first, second) in [(&fails, &endures), (&endures, &fails)] {
        let r = shared(first, second, json!({"type": "stress_ratio", "ratio": -1}));
        assert_eq!(r["nodes"]["static_failures"], 1, "{r}");
        assert!(close(r["min_safety_factor"]["value"].as_f64().unwrap(), 0.9, 1e-9), "{r}");
        assert!(close(r["min_life"]["safety_factor"].as_f64().unwrap(), 0.9, 1e-9), "{r}");
        assert!(close(r["min_life"]["strength_factor"].as_f64().unwrap(), 0.9, 1e-9), "{r}");
    }
}

/// A path plot of a fatigue field goes stale when the assessment or the fatigue data it shows
/// changes, though the result stays current; a plot of a stress does not.
#[test]
fn a_fatigue_path_plot_goes_stale_when_its_assessment_or_data_change() {
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, None);
    assess(&mut s, json!({"type": "stress_ratio", "ratio": -1}), "none");
    let path = |field: &str| json!({"step": "Pull", "field": field, "points": [[0.5, 0.5, 0.5], [9.5, 0.5, 0.5]], "samples": 5});
    let current = |s: &Session| s.path_plot.as_ref().unwrap().current(s);
    s.execute("results.path", &path("fatigue_log_life")).unwrap();
    assert!(current(&s));
    assess(&mut s, json!({"type": "stress_ratio", "ratio": -1, "scale": 0.5}), "none");
    assert!(s.result("Pull").is_some(), "the result stays current");
    assert!(!current(&s), "a new assessment makes the fatigue plot stale");
    s.execute("results.path", &path("fatigue_damage")).unwrap();
    assert!(current(&s));
    let data = json!({"curve": {"type": "basquin", "coefficient": SIGMA_F, "exponent": B}, "endurance_limit": 50});
    s.execute("model.material.fatigue", &json!({"name": "Steel", "fatigue": data})).unwrap();
    assert!(s.result("Pull").is_some(), "the result stays current");
    assert!(!current(&s), "new fatigue data makes it stale");
    // Undo puts the definitions back, and the plot shows them again.
    s.execute("edit.undo", &json!({})).unwrap();
    assert!(current(&s));
    // A stress plot does not read the fatigue definitions.
    s.execute("results.path", &path("stress_xx")).unwrap();
    assess(&mut s, json!({"type": "stress_ratio", "ratio": 0}), "goodman");
    assert!(current(&s));
}

/// A contour of a fatigue field that is infinite at every node is still drawn (in the top band),
/// in the headless picture as in the manual; its legend has no finite range. Below the endurance
/// limit everywhere (σ_a = 200 against S_e = 500) the life is infinite; under a steady compressive
/// load the safety factor is too.
#[test]
fn an_infinite_fatigue_field_is_drawn_in_the_top_band() {
    use crate::view::Palette;
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, Some(500.0));
    let p = Palette::LIGHT;
    for (loading, field) in [
        (json!({"type": "stress_ratio", "ratio": -1}), "fatigue_log_life"),
        (json!({"type": "constant_amplitude", "max": -1, "min": -1}), "fatigue_safety_factor"),
        (json!({"type": "constant_amplitude", "max": -1, "min": -1}), "fatigue_log_life"),
    ] {
        assess(&mut s, loading.clone(), "goodman");
        let f = Field::parse(field).unwrap();
        assert!(values(&s, f).iter().all(|v| *v == f64::INFINITY), "{loading} {field}");
        let reply = s.execute("results.contour", &json!({"step": "Pull", "field": field, "bands": 6})).unwrap();
        assert_eq!(reply["contour"]["range"], Value::Null, "no finite range: {reply}");
        let (base, _) = crate::view::display(&s);
        let (scene, _, shown) = crate::view::scene(&s, &p);
        let (id, min, max) = shown.contour.clone().unwrap_or_else(|| panic!("{loading} {field}: no contour drawn"));
        assert_eq!((id.as_str(), min.1, max.1), (field, f64::INFINITY, f64::INFINITY));
        let top = fieldcraft_render::contour::band_color(&p.contour, 5, 6);
        assert!(scene.tris.iter().filter(|t| t.color == top).count() >= base.tris.len(), "{loading} {field}: every face in the top band");
        assert!(!scene.tris.iter().any(|t| t.color == p.no_result), "{loading} {field}");
    }
}

/// The bar with the stress of its right half (nodes at x of 5 mm or more; the scene is in metres) taken away, so the field
/// holds a finite life or safety factor (σ_a = 200 against S_e = 150) next to an infinite one.
fn half_unstressed(s: &mut Session) {
    bar(s);
    give_data(s, Some(150.0));
    assess(s, json!({"type": "stress_ratio", "ratio": -1}), "none");
    let mut result = s.result("Pull").unwrap().as_ref().clone();
    let crate::StepResult::Implicit(fieldcraft_solver::StepResult::Static(r)) = &mut result else { panic!("static") };
    for (label, (t, vm)) in r.nodes.iter().zip(r.stress.iter_mut().zip(r.von_mises.iter_mut())) {
        if (label - 1) % 11 >= 5 {
            (*t, *vm) = ([0.0; 6], 0.0);
        }
    }
    s.store_result(result);
}

/// A fatigue contour with a finite life next to an infinite one (nodes under the endurance limit)
/// is drawn with finite geometry: the infinite nodes are drawn at the top of the colour scale, so
/// the top band holds them and starts along an edge to a finite node where the interpolated value
/// reaches the band's level; the legend and the values keep the infinity.
#[test]
fn a_mixed_finite_and_infinite_fatigue_field_is_drawn_with_finite_geometry() {
    use crate::view::Palette;
    let p = Palette::LIGHT;
    for field in ["fatigue_log_life", "fatigue_safety_factor"] {
        let mut s = Session::default();
        half_unstressed(&mut s);
        let f = Field::parse(field).unwrap();
        let v = values(&s, f);
        assert!(v.contains(&f64::INFINITY) && v.iter().any(|x| x.is_finite()), "{field}: {v:?}");
        s.execute("results.contour", &json!({"step": "Pull", "field": field, "bands": 6})).unwrap();
        let (scene, _, shown) = crate::view::scene(&s, &p);
        let (_, min, max) = shown.contour.clone().unwrap();
        assert!(min.1.is_finite() && max.1.is_finite(), "{field}: the legend range is the finite one {min:?} {max:?}");
        assert!(scene.tris.iter().all(|t| t.p.iter().all(|q| q.x.is_finite() && q.y.is_finite() && q.z.is_finite())), "{field}: NaN geometry");
        assert!(!scene.tris.iter().any(|t| t.color == p.no_result), "{field}");
        let top = fieldcraft_render::contour::band_color(&p.contour, 5, 6);
        let in_infinite_half: Vec<_> = scene.tris.iter().filter(|t| t.p.iter().all(|q| q.x >= 5e-3 - 1e-12)).collect();
        assert!(!in_infinite_half.is_empty(), "{field}");
        assert!(in_infinite_half.iter().all(|t| t.color == top), "{field}: the infinite nodes are in the top band");
        // And the finite end is not: the stressed end is in a lower band.
        assert!(scene.tris.iter().any(|t| t.p.iter().all(|q| q.x <= 1e-3 + 1e-12) && t.color != top), "{field}");
        // The stored values stay infinite.
        assert!(values(&s, f).contains(&f64::INFINITY));
    }
}

/// A solve-affecting edit (a section given another material) leaves the stored stresses behind
/// the section-to-material mapping and the fatigue data: a fatigue contour is then withheld in the
/// headless picture and the contour reply says so, as the static safety factor is. An edit of the
/// assessment itself keeps the result current and redraws.
#[test]
fn a_fatigue_contour_is_withheld_while_the_solve_is_stale() {
    use crate::view::Palette;
    let p = Palette::LIGHT;
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, Some(150.0));
    assess(&mut s, json!({"type": "stress_ratio", "ratio": -1}), "none");
    s.execute("results.contour", &json!({"step": "Pull", "field": "fatigue_log_life", "bands": 6})).unwrap();
    assert!(crate::view::scene(&s, &p).2.contour.is_some());
    // The assessment alone does not make the solve stale: it redraws.
    assess(&mut s, json!({"type": "stress_ratio", "ratio": -1, "scale": 0.5}), "none");
    assert!(s.latest_result("Pull").unwrap().1);
    assert!(crate::view::scene(&s, &p).2.contour.is_some());
    s.run_script(&json!([
        {"command": "model.material.create", "params": {"name": "Z", "elastic": {"type": "isotropic", "young": 100000, "poisson": 0}, "density": 7.85e-9}},
        {"command": "model.material.fatigue", "params": {"name": "Z", "fatigue": {"curve": {"type": "basquin", "coefficient": SIGMA_F, "exponent": B}, "endurance_limit": 150}}},
        {"command": "model.section.edit", "params": {"name": "bar", "set": "all", "material": "Z", "kind": {"type": "solid"}}},
    ]))
    .unwrap();
    assert!(!s.latest_result("Pull").unwrap().1, "the solve is stale");
    assert!(crate::view::scene(&s, &p).2.contour.is_none(), "withheld");
    let report = s.results_report();
    assert!(report["contour_unavailable"].as_str().is_some_and(|m| m.contains("solve again")), "{report}");
    let e = s.execute("results.contour", &json!({"step": "Pull", "field": "fatigue_damage"})).unwrap_err().to_string();
    assert!(e.contains("current static result"), "{e}");
    // Solving again draws it.
    s.execute("solve.static", &json!({"step": "Pull"})).unwrap();
    s.execute("results.contour", &json!({"step": "Pull", "field": "fatigue_damage"})).unwrap();
    assert!(crate::view::scene(&s, &p).2.contour.is_some());
}

/// The contour form offers the fatigue fields of an assessed step (the way `results.contour` takes
/// them, with its once and endurance-limit restrictions) and opens on the one shown.
#[test]
fn the_contour_form_offers_the_fatigue_fields() {
    let mut s = Session::default();
    bar(&mut s);
    let choices = |s: &Session| Field::form_choices(s, Some("Pull")).unwrap();
    assert!(!choices(&s).0.iter().any(|id| id.starts_with("fatigue")));
    give_data(&mut s, None);
    assess(&mut s, json!({"type": "stress_ratio", "ratio": -1}), "none");
    let (ids, _) = choices(&s);
    assert!(ids.contains(&"fatigue_log_life") && ids.contains(&"fatigue_damage"), "{ids:?}");
    assert!(!ids.contains(&"fatigue_safety_factor"), "no endurance limit: {ids:?}");
    assert_eq!(ids.last(), Some(&"none"));
    give_data(&mut s, Some(150.0));
    assert!(choices(&s).0.contains(&"fatigue_safety_factor"));
    // The form opens on the field shown.
    s.execute("results.contour", &json!({"step": "Pull", "field": "fatigue_damage"})).unwrap();
    assert_eq!(choices(&s).1, "fatigue_damage");
    // A history counted once has no life.
    assess(&mut s, json!({"type": "history", "factors": [0, 1, -1, 1], "counting": "once"}), "none");
    let (ids, _) = choices(&s);
    assert!(!ids.contains(&"fatigue_log_life") && ids.contains(&"fatigue_damage"), "{ids:?}");
}

/// The path overlay checks that its plot is current once per draw, not once per station: the
/// check serialises the whole assessment and the materials' data. `station` is `displayed_point`
/// without the check, and does not touch them.
#[test]
fn the_overlay_stations_do_not_serialise_the_fatigue_inputs() {
    let mut s = Session::default();
    bar(&mut s);
    give_data(&mut s, None);
    assess(&mut s, json!({"type": "stress_ratio", "ratio": -1}), "none");
    s.execute("results.path", &json!({"step": "Pull", "field": "fatigue_log_life", "points": [[0.5, 0.5, 0.5], [9.5, 0.5, 0.5]], "samples": 5}))
        .unwrap();
    let plot = s.path_plot.clone().unwrap();
    let pick = Pick::default();
    let calls = || crate::fatigue::INPUTS_CALLS.with(std::cell::Cell::get);
    let before = calls();
    for i in 0..5 {
        assert!(plot.station(&s, i, "Pull", pick, 0.0).is_some());
    }
    assert_eq!(calls(), before, "stations read no model state");
    assert!(plot.current(&s));
    assert_eq!(calls(), before + 1, "one check serialises once");
    for i in 0..5 {
        assert_eq!(plot.displayed_point(&s, i, "Pull", pick, 0.0), plot.station(&s, i, "Pull", pick, 0.0));
    }
    assert_eq!(calls(), before + 6, "the checked form checks every station");
    // A stale plot has no stations through the checked form.
    assess(&mut s, json!({"type": "stress_ratio", "ratio": -1, "scale": 0.5}), "none");
    assert!(plot.displayed_point(&s, 0, "Pull", pick, 0.0).is_none());
}

/// The strip of #2104: four shells, 40 × 10 × 1 mm, pulled to 30 MPa and bent to ±60 MPa by
/// `moment` (100 N·mm: tension on +z), the shells in `turned` wound the other way.
fn bent_strip(moment: f64, turned: &[u32], loading: Value, mean_stress: &str) -> Session {
    let mut s = Session::default();
    let mut script = vec![json!({"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}})];
    for i in 0..5 {
        for j in 0..2 {
            script.push(json!({"command": "mesh.node.add", "params": {"label": 1 + i + 5 * j, "xyz": [10 * i, 10 * j, 0]}}));
        }
    }
    for i in 1..5 {
        let nodes = if turned.contains(&i) { [i, i + 5, i + 6, i + 1] } else { [i, i + 1, i + 6, i + 5] };
        script.push(json!({"command": "mesh.element.add", "params": {"label": i, "kind": "quad4", "nodes": nodes}}));
    }
    script.extend([
        json!({"command": "model.set.create", "params": {"name": "strip", "elements": [1, 2, 3, 4]}}),
        json!({"command": "model.set.create", "params": {"name": "root", "nodes": [1, 6]}}),
        json!({"command": "model.set.create", "params": {"name": "end", "nodes": [5, 10]}}),
        json!({"command": "model.material.create", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0}}}),
        json!({"command": "model.material.strength", "params": {"name": "Mat", "yield": 235, "ultimate": 360}}),
        json!({"command": "model.material.fatigue", "params": {"name": "Mat", "fatigue": {"curve": {"type": "basquin", "coefficient": 1000, "exponent": -0.1}, "endurance_limit": 20}}}),
        json!({"command": "model.section.create", "params": {"name": "skin", "set": "strip", "material": "Mat", "kind": {"type": "shell", "thickness": 1}}}),
        json!({"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}}),
        json!({"command": "model.load.create", "params": {"name": "pull", "type": "force", "target": {"set": "end"}, "vector": [300, 0, 0]}}),
        json!({"command": "model.load.create", "params": {"name": "bend", "type": "moment", "target": {"set": "end"}, "vector": [0, moment, 0]}}),
        json!({"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["pull", "bend"]}}),
        json!({"command": "solve.static", "params": {"step": "Load"}}),
        json!({"command": "model.fatigue.set", "params": {"step": "Load", "loading": loading, "measure": "signed_von_mises", "mean_stress": mean_stress}}),
    ]);
    s.run_script(&Value::Array(script)).unwrap();
    s
}

/// A shell lives as long as the worse of its surfaces, whichever that is and whichever way its
/// normals point: 90 MPa on one side, −30 on the other. Fully reversed N = ½ (90/1000)^(−10);
/// from zero with Goodman's correction σ_a = σ_m = 45, σ_ar = 45/(1 − 45/360) = 360/7.
#[test]
fn a_shell_is_assessed_on_its_worse_surface() {
    let life = |amplitude: f64| 0.5 * (amplitude / 1000.0).powi(-10);
    let cases = [("none", -1, 90.0, 0.0, 90.0), ("goodman", 0, 45.0, 45.0, 360.0 / 7.0)];
    for (mean_stress, min, amplitude, mean, equivalent) in cases {
        for (moment, turned, surface) in [
            (100.0, vec![], Some("top")),
            (-100.0, vec![], Some("bottom")),
            (100.0, vec![1, 2, 3, 4], Some("bottom")),
            (-100.0, vec![1, 2, 3, 4], Some("top")),
            // Shells 1 and 2 have opposed normals: which side is `top` changes along the strip.
            (100.0, vec![2], None),
            (-100.0, vec![2], None),
        ] {
            let what = format!("{mean_stress}, moment {moment}, turned {turned:?}");
            let mut s = bent_strip(moment, &turned, json!({"type": "constant_amplitude", "max": 1, "min": min}), mean_stress);
            let r = s.execute("results.fatigue", &json!({"step": "Load"})).unwrap();
            let least = &r["min_life"];
            let is =
                |v: &Value, want: f64| assert!((v.as_f64().unwrap() - want).abs() <= 1e-6 * want.abs().max(1.0), "{what}: {v} against {want}: {r}");
            is(&least["stress_amplitude"], amplitude);
            is(&least["mean_stress"], mean);
            is(&least["equivalent_amplitude"], equivalent);
            is(&least["log10_life"], life(equivalent).log10());
            assert!(surface.is_none_or(|side| least["surface"] == side), "{what}: {r}");
            assert!(r["warnings"].as_array().unwrap().is_empty(), "{what}: {r}");
            // Every node of the strip carries the same stresses: the contour's field and the probe
            // give the same life everywhere, where the normals change too.
            let result = s.result("Load").unwrap();
            for v in field_values(&s.model, result, Field::FatigueLogLife, Pick::default()).unwrap() {
                assert!((v - life(equivalent).log10()).abs() < 1e-6, "{what}: {v}");
            }
            let probe = s.execute("solve.probe", &json!({"step": "Load", "nodes": [2, 5]})).unwrap();
            for n in probe["nodes"].as_array().unwrap() {
                is(&n["fatigue"]["log10_life"], life(equivalent).log10());
                assert!(matches!(n["fatigue"]["surface"].as_str(), Some("top" | "bottom")), "{what}: {probe}");
            }
            // 1/n = σ_a/S_e + σ_m/S_u on the worse surface.
            let n = 1.0 / (amplitude / 20.0 + mean / 360.0);
            is(&r["min_safety_factor"]["value"], n);
        }
    }
}

/// Shells that touch at a node alone are assessed apart, and the reply names the one that governs:
/// its first shell, whose normal says which surface is the top.
#[test]
fn a_surface_is_named_with_its_shell() {
    let mut s = bent_strip(100.0, &[], json!({"type": "constant_amplitude", "max": 1, "min": -1}), "none");
    s.run_script(&json!([
        {"command": "mesh.node.add", "params": {"label": 11, "xyz": [50, 10, 0]}},
        {"command": "mesh.node.add", "params": {"label": 12, "xyz": [50, 20, 0]}},
        {"command": "mesh.node.add", "params": {"label": 13, "xyz": [40, 20, 0]}},
        {"command": "mesh.element.add", "params": {"label": 6, "kind": "quad4", "nodes": [10, 11, 12, 13]}},
        {"command": "model.set.create", "params": {"name": "flag", "elements": [6]}},
        {"command": "model.section.create", "params": {"name": "flag", "set": "flag", "material": "Mat", "kind": {"type": "shell", "thickness": 1}}},
        {"command": "model.set.create", "params": {"name": "corner", "nodes": [12]}},
        {"command": "model.load.create", "params": {"name": "tug", "type": "force", "target": {"set": "corner"}, "vector": [1500, 1500, 0]}},
        {"command": "model.set.create", "params": {"name": "joint", "nodes": [10]}},
        {"command": "model.load.create", "params": {"name": "back", "type": "force", "target": {"set": "joint"}, "vector": [-1500, -1500, 0]}},
        {"command": "model.step.edit", "params": {"name": "Load", "loads": ["pull", "bend", "tug", "back"]}},
        {"command": "solve.static", "params": {"step": "Load"}},
    ]))
    .unwrap();
    let probe = s.execute("solve.probe", &json!({"step": "Load", "nodes": [2, 4, 10, 12]})).unwrap();
    let shells: Vec<Option<u64>> = probe["nodes"].as_array().unwrap().iter().map(|n| n["fatigue"]["shell"].as_u64()).collect();
    assert_eq!(shells, [Some(1), Some(3), Some(6), Some(6)], "{probe}");
    let r = s.execute("results.fatigue", &json!({"step": "Load"})).unwrap();
    assert!(r["min_life"]["surface"].is_string() && r["min_life"]["shell"].is_u64(), "{r}");
}

/// Plates of two materials that touch are each judged on their own stress: an idle flag of a weak material at the
/// strip's corner does not fail by what the strip carries.
#[test]
fn a_sheet_is_judged_by_its_own_material() {
    let mut s = bent_strip(100.0, &[], json!({"type": "constant_amplitude", "max": 1, "min": -1}), "none");
    s.run_script(&json!([
        {"command": "mesh.node.add", "params": {"label": 11, "xyz": [50, 10, 0]}},
        {"command": "mesh.node.add", "params": {"label": 12, "xyz": [50, 20, 0]}},
        {"command": "mesh.node.add", "params": {"label": 13, "xyz": [40, 20, 0]}},
        {"command": "mesh.element.add", "params": {"label": 6, "kind": "quad4", "nodes": [10, 11, 12, 13]}},
        {"command": "model.set.create", "params": {"name": "flag", "elements": [6]}},
        {"command": "model.material.create", "params": {"name": "Weak", "elastic": {"type": "isotropic", "young": 200000, "poisson": 0}}},
        {"command": "model.material.fatigue", "params": {"name": "Weak", "fatigue": {"curve": {"type": "basquin", "coefficient": 60, "exponent": -0.1}}}},
        {"command": "model.material.strength", "params": {"name": "Weak", "yield": 50, "ultimate": 60}},
        {"command": "model.section.create", "params": {"name": "flag", "set": "flag", "material": "Weak", "kind": {"type": "shell", "thickness": 1}}},
        {"command": "solve.static", "params": {"step": "Load"}},
    ]))
    .unwrap();
    let probe = s.execute("solve.probe", &json!({"step": "Load", "nodes": [2, 10, 12]})).unwrap();
    let at = |k: usize| &probe["nodes"][k]["fatigue"];
    assert!(at(1)["material"] == "Mat" && at(1)["static_failure"] == false, "{probe}");
    assert!((at(1)["log10_life"].as_f64().unwrap() - at(0)["log10_life"].as_f64().unwrap()).abs() < 1e-6, "{probe}");
    assert_eq!(at(2)["material"], "Weak", "{probe}");
}

/// Where a shell and a solid share nodes the averaged stress counts too, and a node of solids alone
/// names no surface.
#[test]
fn a_surface_is_named_at_shells_only() {
    let mut s = bent_strip(-100.0, &[], json!({"type": "constant_amplitude", "max": 1, "min": -1}), "none");
    s.run_script(&json!([
        {"command": "mesh.node.add", "params": {"label": 11, "xyz": [50, 0, 0]}},
        {"command": "mesh.node.add", "params": {"label": 12, "xyz": [50, 10, 0]}},
        {"command": "mesh.node.add", "params": {"label": 13, "xyz": [40, 0, 5]}},
        {"command": "mesh.node.add", "params": {"label": 14, "xyz": [50, 0, 5]}},
        {"command": "mesh.node.add", "params": {"label": 15, "xyz": [50, 10, 5]}},
        {"command": "mesh.node.add", "params": {"label": 16, "xyz": [40, 10, 5]}},
        {"command": "mesh.element.add", "params": {"label": 5, "kind": "hex8", "nodes": [5, 11, 12, 10, 13, 14, 15, 16]}},
        {"command": "model.set.create", "params": {"name": "block", "elements": [5]}},
        {"command": "model.section.create", "params": {"name": "solid", "set": "block", "material": "Mat", "kind": {"type": "solid"}}},
        {"command": "model.set.create", "params": {"name": "far", "nodes": [14, 15]}},
        {"command": "model.set.create", "params": {"name": "near", "nodes": [13, 16]}},
        {"command": "model.boundary_condition.create", "params": {"name": "prop", "type": "displacement", "target": {"set": "far"}, "values": [null, null, 0, null, null, null]}},
        {"command": "model.step.edit", "params": {"name": "Load", "boundary_conditions": ["clamp", "prop"]}},
        {"command": "solve.static", "params": {"step": "Load"}},
    ]))
    .unwrap();
    let probe = s.execute("solve.probe", &json!({"step": "Load", "nodes": [2, 14]})).unwrap();
    assert_eq!(probe["nodes"][0]["fatigue"]["surface"], "bottom", "{probe}");
    assert!(
        probe["nodes"][1]["fatigue"].is_object() && ["surface", "shell"].iter().all(|k| probe["nodes"][1]["fatigue"].get(k).is_none()),
        "{probe}"
    );
    // A shell's node on the solid takes the worst of the shell's two surfaces and the average with
    // the solid, which governs once the solid is stretched by itself, and then no surface is named.
    let own = |r: &Value| {
        let vm = |side: &str| {
            let t: [f64; 6] = serde_json::from_value(r["elements"][0][side][1].clone()).unwrap();
            fieldcraft_fem::von_mises(&t)
        };
        vm("top").max(vm("bottom"))
    };
    for (pull, governs) in [(1, false), (20_000, true)] {
        s.run_script(&json!([
            {"command": "model.load.edit", "params": {"name": "bend", "type": "moment", "target": {"set": "end"}, "vector": [0, -100, 0]}},
            {"command": "model.load.create", "params": {"name": format!("tug{pull}"), "type": "force", "target": {"set": "far"}, "vector": [pull, 0, 0]}},
            {"command": "model.load.create", "params": {"name": format!("back{pull}"), "type": "force", "target": {"set": "near"}, "vector": [-pull, 0, 0]}},
            {"command": "model.step.edit", "params": {"name": "Load", "loads": ["pull", "bend", format!("tug{pull}"), format!("back{pull}")]}},
            {"command": "solve.static", "params": {"step": "Load"}},
        ]))
        .unwrap();
        let r = s.execute("solve.probe", &json!({"step": "Load", "nodes": [5], "elements": [4]})).unwrap();
        let (own, both) = (own(&r), r["nodes"][0]["von_mises"].as_f64().unwrap());
        assert_eq!(both > own, governs, "{own} {both}");
        let fatigue = &r["nodes"][0]["fatigue"];
        assert!((fatigue["stress_amplitude"].as_f64().unwrap() - own.max(both)).abs() < 1e-6 * own.max(both), "{own} {both}: {fatigue}");
        assert_eq!(fatigue.get("surface").is_none(), governs, "{fatigue}");
    }
}

/// Where three plates meet along an edge each is assessed by itself, so the lives do not depend on
/// which shell has the lowest label or on the way it is wound.
#[test]
fn a_junction_of_three_plates_has_one_life_whatever_the_labels() {
    // A rib 10 mm high on the strip's nodes 3 and 8, pushed along the strip at its top; the strip's
    // second shell takes the label `second` in the end, so that another shell comes first there.
    let lives = |second: u32, turned: &[u32], rib: [u32; 4]| -> Vec<f64> {
        let mut s = bent_strip(100.0, turned, json!({"type": "constant_amplitude", "max": 1, "min": -1}), "none");
        let nodes = s.model.element(2).unwrap().nodes.clone();
        s.run_script(&json!([
            {"command": "mesh.node.add", "params": {"label": 11, "xyz": [20, 0, 10]}},
            {"command": "mesh.node.add", "params": {"label": 12, "xyz": [20, 10, 10]}},
            {"command": "mesh.element.add", "params": {"label": 5, "kind": "quad4", "nodes": rib}},
            {"command": "mesh.element.remove", "params": {"label": 2}},
            {"command": "mesh.element.add", "params": {"label": second, "kind": "quad4", "nodes": nodes}},
            {"command": "model.set.edit", "params": {"name": "strip", "elements": [1, 3, 4, 5, second]}},
            {"command": "model.set.create", "params": {"name": "top", "nodes": [11, 12]}},
            {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "top"}, "vector": [15, 0, 0]}},
            {"command": "model.step.edit", "params": {"name": "Load", "loads": ["pull", "bend", "push"]}},
            {"command": "solve.static", "params": {"step": "Load"}},
        ]))
        .unwrap();
        field_values(&s.model, s.result("Load").unwrap(), Field::FatigueLogLife, Pick::default()).unwrap()
    };
    let one = lives(2, &[], [3, 8, 12, 11]);
    assert!(one.iter().all(|v| v.is_finite()), "{one:?}");
    for (second, turned, rib) in [(7, vec![], [3, 8, 12, 11]), (2, vec![2], [3, 8, 12, 11]), (7, vec![3, 4], [8, 3, 11, 12])] {
        let other = lives(second, &turned, rib);
        assert_eq!(one.len(), other.len());
        for (a, b) in one.iter().zip(&other) {
            assert!((a - b).abs() < 1e-6, "{second} {turned:?} {rib:?}: {one:?} {other:?}");
        }
    }
}
