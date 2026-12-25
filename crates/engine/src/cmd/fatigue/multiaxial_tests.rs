//! Integration, unit-scaling, cancellation, and hostile-input tests for
//! `results.fatigue.multiaxial` (Findley critical-plane criterion on multi-channel histories).

use std::cell::{Cell, RefCell};
use std::rc::Rc;

use fieldcraft_fem::fatigue::multiaxial::{WORST_CASE_PLANE_EVALS, findley_axial_to_torsion_ratio, findley_calibration};
use fieldcraft_model::fatigue::Counting;
use fieldcraft_model::progress::Progress;
use serde_json::{Value, json};

use crate::fatigue::{self, MultiaxialChannel, ON_CHECK};
use crate::{EngineError, Session};

const SIGMA_F: f64 = 1000.0;
const B: f64 = -0.1;

fn basquin(amplitude: f64) -> f64 {
    0.5 * (amplitude / SIGMA_F).powf(1.0 / B)
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * b.abs().max(1e-300)
}

/// Unit solid `hex8` cube `[0, 1]^3` with minimal 6-DOF rigid-body vertex supports and two
/// self-equilibrated linear static load cases:
/// - `Axial`: uniform `σ_xx = 200 MPa` (zero reactions);
/// - `Shear`: uniform pure shear `σ_xy = 100 MPa` (zero reactions).
fn axial_shear_cube(s: &mut Session, endurance: Option<f64>) {
    let mut fatigue_val = json!({"curve": {"type": "basquin", "coefficient": SIGMA_F, "exponent": B}});
    if let Some(e) = endurance {
        fatigue_val["endurance_limit"] = json!(e);
    }
    let script = json!([
        {"command": "mesh.block", "params": {
            "body": "Cube",
            "kind": "hex8",
            "corners": [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]],
            "divisions": [1, 1, 1],
            "faces": {"6": "x0", "4": "x1", "3": "y0", "5": "y1"},
            "vertices": {"1": "o", "2": "px", "4": "py"}
        }},
        {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Cube"}]}},
        {"command": "model.set.create", "params": {"name": "x0", "geometry": [{"body": "Cube", "face": "x0"}]}},
        {"command": "model.set.create", "params": {"name": "x1", "geometry": [{"body": "Cube", "face": "x1"}]}},
        {"command": "model.set.create", "params": {"name": "y0", "geometry": [{"body": "Cube", "face": "y0"}]}},
        {"command": "model.set.create", "params": {"name": "y1", "geometry": [{"body": "Cube", "face": "y1"}]}},
        {"command": "model.set.create", "params": {"name": "o", "geometry": [{"body": "Cube", "vertex": "o"}]}},
        {"command": "model.set.create", "params": {"name": "px", "geometry": [{"body": "Cube", "vertex": "px"}]}},
        {"command": "model.set.create", "params": {"name": "py", "geometry": [{"body": "Cube", "vertex": "py"}]}},
        {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 200000.0, "poisson": 0.3}, "density": 7.85e-9}},
        {"command": "model.material.strength", "params": {"name": "Steel", "yield": 600.0, "ultimate": 800.0}},
        {"command": "model.material.fatigue", "params": {"name": "Steel", "fatigue": fatigue_val}},
        {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
        {"command": "model.boundary_condition.create", "params": {"name": "bc_o", "type": "displacement", "target": {"set": "o"}, "values": [0, 0, 0, null, null, null]}},
        {"command": "model.boundary_condition.create", "params": {"name": "bc_px", "type": "displacement", "target": {"set": "px"}, "values": [null, 0, 0, null, null, null]}},
        {"command": "model.boundary_condition.create", "params": {"name": "bc_py", "type": "displacement", "target": {"set": "py"}, "values": [null, null, 0, null, null, null]}},
        {"command": "model.load.create", "params": {"name": "tx_pos", "type": "traction", "set": "x1", "vector": [200.0, 0.0, 0.0]}},
        {"command": "model.load.create", "params": {"name": "tx_neg", "type": "traction", "set": "x0", "vector": [-200.0, 0.0, 0.0]}},
        {"command": "model.load.create", "params": {"name": "sy_pos", "type": "traction", "set": "y1", "vector": [100.0, 0.0, 0.0]}},
        {"command": "model.load.create", "params": {"name": "sy_neg", "type": "traction", "set": "y0", "vector": [-100.0, 0.0, 0.0]}},
        {"command": "model.load.create", "params": {"name": "sx_pos", "type": "traction", "set": "x1", "vector": [0.0, 100.0, 0.0]}},
        {"command": "model.load.create", "params": {"name": "sx_neg", "type": "traction", "set": "x0", "vector": [0.0, -100.0, 0.0]}},
        {"command": "model.step.create", "params": {"name": "Axial", "procedure": {"type": "static"}, "boundary_conditions": ["bc_o", "bc_px", "bc_py"], "loads": ["tx_pos", "tx_neg"]}},
        {"command": "model.step.create", "params": {"name": "Shear", "procedure": {"type": "static"}, "boundary_conditions": ["bc_o", "bc_px", "bc_py"], "loads": ["sy_pos", "sy_neg", "sx_pos", "sx_neg"]}},
        {"command": "model.step.create", "params": {"name": "Modes", "procedure": {"type": "frequency", "modes": 2}, "boundary_conditions": ["bc_o", "bc_px", "bc_py"]}},
        {"command": "model.step.create", "params": {"name": "Unsolved", "procedure": {"type": "static"}, "boundary_conditions": ["bc_o", "bc_px", "bc_py"], "loads": ["tx_pos", "tx_neg"]}},
        {"command": "solve.static", "params": {"step": "Axial"}},
        {"command": "solve.static", "params": {"step": "Shear"}}
    ]);
    s.run_script(&script).unwrap();
}

#[test]
fn multiaxial_cube_reproduces_findley_closed_forms_and_uniaxial_parity() {
    let mut s = Session::default();
    axial_shear_cube(&mut s, Some(150.0));
    let k = 0.3;
    let cal = findley_calibration(k);

    // 1. Uniaxial R = -1 parity with single-step results.fatigue.
    s.execute(
        "model.fatigue.set",
        &json!({"step": "Axial", "loading": {"type": "stress_ratio", "ratio": -1.0}, "measure": "signed_von_mises", "mean_stress": "none"}),
    )
    .unwrap();
    let single = s.execute("results.fatigue", &json!({"step": "Axial"})).unwrap();
    let uni = s
        .execute(
            "results.fatigue.multiaxial",
            &json!({
                "loading": {"type": "history", "channels": [{"step": "Axial", "factors": [1.0, -1.0]}]},
                "criterion": {"type": "findley", "k": k}
            }),
        )
        .unwrap();
    assert_eq!(uni["nodes"]["assessed"], 8);
    assert_eq!(uni["life_unit"], "blocks");
    assert_eq!(uni["units"]["stress"], "MPa");
    assert!(close(uni["min_life"]["life"].as_f64().unwrap(), single["min_life"]["life"].as_f64().unwrap(), 1e-9), "{uni} vs {single}");
    assert!(close(uni["min_life"]["equivalent_amplitude"].as_f64().unwrap(), 200.0, 1e-9));
    assert!(close(uni["min_safety_factor"]["value"].as_f64().unwrap(), 0.75, 1e-9));

    // 2. Pure torsion R = -1.
    let tor = s
        .execute(
            "results.fatigue.multiaxial",
            &json!({
                "loading": {"type": "history", "channels": [{"step": "Shear", "factors": [1.0, -1.0]}]},
                "criterion": {"type": "findley", "k": k}
            }),
        )
        .unwrap();
    let expected_tor = 100.0 * findley_axial_to_torsion_ratio(k);
    assert!(close(tor["min_life"]["equivalent_amplitude"].as_f64().unwrap(), expected_tor, 1e-9), "{tor}");
    assert!(close(tor["min_life"]["life"].as_f64().unwrap(), basquin(expected_tor), 1e-9), "{tor}");

    // 3. In-phase combined axial + shear.
    let in_phase = s
        .execute(
            "results.fatigue.multiaxial",
            &json!({
                "loading": {"type": "history", "channels": [
                    {"step": "Axial", "factors": [1.0, -1.0]},
                    {"step": "Shear", "factors": [1.0, -1.0]}
                ]},
                "criterion": {"type": "findley", "k": k}
            }),
        )
        .unwrap();
    let eq_in = 100.0 * (k + (2.0 * (1.0 + k * k)).sqrt()) / cal;
    assert!(close(in_phase["min_life"]["equivalent_amplitude"].as_f64().unwrap(), eq_in, 1e-9), "{in_phase}");
    assert!(close(in_phase["min_life"]["life"].as_f64().unwrap(), basquin(eq_in), 1e-9), "{in_phase}");

    // 4. 90-degree out-of-phase combined axial + shear: exact n* = [1, 0, 0], FP = 160.
    let out_phase = s
        .execute(
            "results.fatigue.multiaxial",
            &json!({
                "loading": {"type": "history", "channels": [
                    {"step": "Axial", "factors": [1.0, 0.0, -1.0, 0.0]},
                    {"step": "Shear", "factors": [0.0, 1.0, 0.0, -1.0]}
                ]},
                "criterion": {"type": "findley", "k": k}
            }),
        )
        .unwrap();
    let eq_90 = 160.0 / cal;
    assert!(close(out_phase["min_life"]["tau_amplitude"].as_f64().unwrap(), 100.0, 1e-9), "{out_phase}");
    assert!(close(out_phase["min_life"]["normal_stress_max"].as_f64().unwrap(), 200.0, 1e-9), "{out_phase}");
    assert!(close(out_phase["min_life"]["findley_parameter"].as_f64().unwrap(), 160.0, 1e-9), "{out_phase}");
    assert!(close(out_phase["min_life"]["equivalent_amplitude"].as_f64().unwrap(), eq_90, 1e-9), "{out_phase}");
    assert!(close(out_phase["min_life"]["life"].as_f64().unwrap(), basquin(eq_90), 1e-9), "{out_phase}");
    assert!((out_phase["min_life"]["critical_plane"][0].as_f64().unwrap() - 1.0).abs() < 1e-9, "{out_phase}");

    // 5. 90-degree out-of-phase + static tensile mean 100 MPa: FP = 190.
    let mean = s
        .execute(
            "results.fatigue.multiaxial",
            &json!({
                "loading": {"type": "history", "channels": [
                    {"step": "Axial", "factors": [1.5, 0.5, -0.5, 0.5]},
                    {"step": "Shear", "factors": [0.0, 1.0, 0.0, -1.0]}
                ]},
                "criterion": {"type": "findley", "k": k}
            }),
        )
        .unwrap();
    let eq_mean = 190.0 / cal;
    assert!(close(mean["min_life"]["findley_parameter"].as_f64().unwrap(), 190.0, 1e-9), "{mean}");
    assert!(close(mean["min_life"]["life"].as_f64().unwrap(), basquin(eq_mean), 1e-9), "{mean}");

    // 6. Two-block out-of-phase Palmgren-Miner damage (2 cycles at 1.5x + 3 cycles at 1.0x).
    let mut ch_s = Vec::new();
    let mut ch_a = Vec::new();
    for _ in 0..2 {
        ch_s.extend([1.5, 0.0, -1.5, 0.0]);
        ch_a.extend([0.0, 1.5, 0.0, -1.5]);
    }
    for _ in 0..3 {
        ch_s.extend([1.0, 0.0, -1.0, 0.0]);
        ch_a.extend([0.0, 1.0, 0.0, -1.0]);
    }
    let two_block = s
        .execute(
            "results.fatigue.multiaxial",
            &json!({
                "loading": {"type": "history", "channels": [
                    {"step": "Axial", "factors": ch_a},
                    {"step": "Shear", "factors": ch_s}
                ]},
                "criterion": {"type": "findley", "k": k}
            }),
        )
        .unwrap();
    let d_hand = 2.0 / basquin(1.5 * eq_90) + 3.0 / basquin(eq_90);
    assert!(close(two_block["min_life"]["damage"].as_f64().unwrap(), d_hand, 1e-9), "{two_block}");
    assert!(close(two_block["min_life"]["life"].as_f64().unwrap(), 1.0 / d_hand, 1e-9), "{two_block}");

    // 7. Counting `once`: damage only, life is null and life_unit is "none".
    let once = s
        .execute(
            "results.fatigue.multiaxial",
            &json!({
                "loading": {"type": "history", "counting": "once", "channels": [
                    {"step": "Axial", "factors": [0.0, 1.0, 0.0, -1.0, 0.0]},
                    {"step": "Shear", "factors": [1.0, 0.0, -1.0, 0.0, 1.0]}
                ]},
                "criterion": {"type": "findley", "k": k}
            }),
        )
        .unwrap();
    assert_eq!(once["life_unit"], "none");
    assert_eq!(once["min_life"]["life"], Value::Null);
    assert_eq!(once["min_life"]["log10_life"], Value::Null);
    assert!(once["min_life"]["damage"].as_f64().unwrap() > 0.0);
}

#[test]
fn multiaxial_follows_display_units_and_filters_by_set_or_nodes() {
    let mut s = Session::default();
    axial_shear_cube(&mut s, Some(150.0));
    let k = 0.3;
    let eq_90 = 160.0 / findley_calibration(k);

    for (system, unit, per_mpa) in [("m-kg-s-N-Pa", "Pa", 1e6), ("mm-kg-ms-kN-GPa", "GPa", 1e-3)] {
        s.execute("model.units", &json!({"system": system})).unwrap();
        let r = s
            .execute(
                "results.fatigue.multiaxial",
                &json!({
                    "loading": {"type": "history", "channels": [
                        {"step": "Axial", "factors": [1.0, 0.0, -1.0, 0.0]},
                        {"step": "Shear", "factors": [0.0, 1.0, 0.0, -1.0]}
                    ]},
                    "criterion": {"type": "findley", "k": k},
                    "stress_factor": 1.5,
                    "nodes": [1, 2]
                }),
            )
            .unwrap();
        assert_eq!(r["units"]["stress"], unit, "{r}");
        assert_eq!(r["nodes"]["assessed"], 2, "{r}");
        assert_eq!(r["selected_nodes"].as_array().unwrap().len(), 2, "{r}");
        assert!(close(r["min_life"]["tau_amplitude"].as_f64().unwrap(), 150.0 * per_mpa, 1e-9), "{system}: {r}");
        assert!(close(r["min_life"]["normal_stress_max"].as_f64().unwrap(), 300.0 * per_mpa, 1e-9), "{system}: {r}");
        assert!(close(r["min_life"]["findley_parameter"].as_f64().unwrap(), 240.0 * per_mpa, 1e-9), "{system}: {r}");
        assert!(close(r["min_life"]["equivalent_amplitude"].as_f64().unwrap(), 1.5 * eq_90 * per_mpa, 1e-9), "{system}: {r}");
        assert!(close(r["min_life"]["life"].as_f64().unwrap(), basquin(1.5 * eq_90), 1e-9), "{system}: {r}");
    }

    // Set filter: `x0` holds 4 corner nodes.
    let by_set = s
        .execute(
            "results.fatigue.multiaxial",
            &json!({
                "loading": {"type": "history", "channels": [{"step": "Axial", "factors": [1.0, -1.0]}]},
                "criterion": {"type": "findley", "k": k},
                "set": "x0"
            }),
        )
        .unwrap();
    assert_eq!(by_set["nodes"]["assessed"], 4, "{by_set}");
    assert!(by_set.get("selected_nodes").is_none());
}

#[test]
fn multiaxial_handles_steady_load_static_overload_and_cancellation() {
    let mut s = Session::default();
    axial_shear_cube(&mut s, Some(150.0));

    // Steady load below S_u: zero fatigue damage, all nodes infinite life.
    let steady = s
        .execute(
            "results.fatigue.multiaxial",
            &json!({
                "loading": {"type": "history", "channels": [{"step": "Axial", "factors": [2.0, 2.0, 2.0]}]},
                "criterion": {"type": "findley", "k": 0.3}
            }),
        )
        .unwrap();
    assert_eq!(steady["nodes"]["assessed"], 8);
    assert_eq!(steady["nodes"]["infinite_life"], 8);
    assert_eq!(steady["nodes"]["static_failures"], 0);
    assert_eq!(steady["min_life"], Value::Null);

    // Steady static overload past S_u = 800 (5 * 200 = 1000 MPa): static failure, strength_factor = 0.8.
    let overload = s
        .execute(
            "results.fatigue.multiaxial",
            &json!({
                "loading": {"type": "history", "channels": [{"step": "Axial", "factors": [5.0, 5.0]}]},
                "criterion": {"type": "findley", "k": 0.3}
            }),
        )
        .unwrap();
    assert_eq!(overload["nodes"]["static_failures"], 8, "{overload}");
    assert_eq!(overload["min_life"]["static_failure"], true);
    assert_eq!(overload["min_life"]["life"], 0.0);
    assert!(close(overload["min_life"]["strength_factor"].as_f64().unwrap(), 0.8, 1e-9));
    assert!(close(overload["min_safety_factor"]["value"].as_f64().unwrap(), 0.8, 1e-9));

    // Work budget cap and cancellation via `evaluate_multiaxial_within`.
    let r_a = s.result("Axial").unwrap();
    let r_s = s.result("Shear").unwrap();
    let stat_a = fatigue::linear_static(r_a).unwrap();
    let stat_s = fatigue::linear_static(r_s).unwrap();
    let f_a = [1.0, 0.0, -1.0, 0.0];
    let f_s = [0.0, 1.0, 0.0, -1.0];
    let chs =
        [MultiaxialChannel { step: "Axial", result: stat_a, factors: &f_a }, MultiaxialChannel { step: "Shear", result: stat_s, factors: &f_s }];
    let expected_work = f_a.len() * chs.len() * WORST_CASE_PLANE_EVALS;
    let without_channels = f_a.len() * WORST_CASE_PLANE_EVALS;
    let no_ch_err =
        fatigue::evaluate_multiaxial_within(&s.model, &chs, 0.3, 1.0, Counting::Repeated, Some(&[0]), without_channels).unwrap_err().to_string();
    assert!(no_ch_err.contains("2 channel(s)") && no_ch_err.contains(&format!("up to {expected_work}")), "{no_ch_err}");
    let budget_err =
        fatigue::evaluate_multiaxial_within(&s.model, &chs, 0.3, 1.0, Counting::Repeated, Some(&[0]), expected_work - 1).unwrap_err().to_string();
    assert!(budget_err.contains(&format!("more than {}", expected_work - 1)), "{budget_err}");
    fatigue::evaluate_multiaxial_within(&s.model, &chs, 0.3, 1.0, Counting::Repeated, Some(&[0]), expected_work).unwrap();

    let progress = Progress::new();
    let checks = Rc::new(Cell::new(0usize));
    let at = Rc::new(RefCell::new(Vec::new()));
    let hook = {
        let (progress, checks, at) = (progress.clone(), checks.clone(), at.clone());
        move |work: usize| {
            checks.set(checks.get() + 1);
            at.borrow_mut().push(work);
            if checks.get() == 1 {
                progress.cancel();
            }
        }
    };
    ON_CHECK.with(|h| *h.borrow_mut() = Some(Box::new(hook)));
    let cancelled =
        fieldcraft_model::progress::scoped(Some(progress), || fatigue::evaluate_multiaxial(&s.model, &chs, 0.3, 1.0, Counting::Repeated, None));
    ON_CHECK.with(|h| *h.borrow_mut() = None);
    assert!(matches!(cancelled, Err(EngineError::Model(fieldcraft_model::Error::Cancelled))), "{:?}", cancelled.map(|_| ()));
    assert!(checks.get() >= 1 && !at.borrow().is_empty());
}

#[test]
fn multiaxial_refuses_deferred_criteria_unsupported_steps_and_hostile_params() {
    let mut s = Session::default();
    axial_shear_cube(&mut s, Some(150.0));
    let ok_loading = json!({"type": "history", "channels": [{"step": "Axial", "factors": [1.0, -1.0]}]});
    let ok_criterion = json!({"type": "findley", "k": 0.3});

    // Named refusals for deferred PR 2 scope and unsupported criteria.
    let e = s
        .execute(
            "results.fatigue.multiaxial",
            &json!({"loading": {"type": "harmonic", "channels": [{"step": "Axial", "amplitude": 1.0}]}, "criterion": ok_criterion}),
        )
        .unwrap_err()
        .to_string();
    assert!(e.contains("harmonic") && e.contains("not supported yet"), "{e}");

    let e = s
        .execute("results.fatigue.multiaxial", &json!({"loading": ok_loading, "criterion": {"type": "crossland", "torsion_ratio": 0.6}}))
        .unwrap_err()
        .to_string();
    assert!(e.contains("Crossland") && e.contains("not supported yet"), "{e}");

    for crit in ["fatemi_socie", "swt", "dang_van"] {
        let e = s.execute("results.fatigue.multiaxial", &json!({"loading": ok_loading, "criterion": {"type": crit}})).unwrap_err().to_string();
        assert!(e.contains("not supported yet"), "{crit}: {e}");
    }

    // Hostile loading, criterion, stress_factor, set/nodes combinations, and bad steps.
    let bad_cases = [
        json!({"loading": {"type": "history", "channels": []}, "criterion": ok_criterion}),
        json!({"loading": {"type": "history", "channels": [{"step": "Axial", "factors": [1.0, -1.0]}, {"step": "Axial", "factors": [0.0, 1.0]}]}, "criterion": ok_criterion}),
        json!({"loading": {"type": "history", "channels": [{"step": "Axial", "factors": [1.0]}]}, "criterion": ok_criterion}),
        json!({"loading": {"type": "history", "channels": [{"step": "Axial", "factors": [1.0, -1.0]}, {"step": "Shear", "factors": [0.0, 1.0, 0.0]}]}, "criterion": ok_criterion}),
        json!({"loading": {"type": "history", "channels": [{"step": "Axial", "factors": [1e12, 0.0]}]}, "criterion": ok_criterion}),
        json!({"loading": {"type": "history", "counting": "twice", "channels": [{"step": "Axial", "factors": [1.0, -1.0]}]}, "criterion": ok_criterion}),
        json!({"loading": {"type": "history", "channels": [{"step": "Missing", "factors": [1.0, -1.0]}]}, "criterion": ok_criterion}),
        json!({"loading": {"type": "history", "channels": [{"step": "Unsolved", "factors": [1.0, -1.0]}]}, "criterion": ok_criterion}),
        json!({"loading": ok_loading, "criterion": {"type": "findley", "k": -0.1}}),
        json!({"loading": ok_loading, "criterion": {"type": "findley", "k": 11.0}}),
        json!({"loading": ok_loading, "criterion": {"type": "findley", "k": 0.3, "extra": 1}}),
        json!({"loading": ok_loading, "criterion": ok_criterion, "stress_factor": 0.0}),
        json!({"loading": ok_loading, "criterion": ok_criterion, "stress_factor": 101.0}),
        json!({"loading": ok_loading, "criterion": ok_criterion, "set": "x0", "nodes": [1]}),
        json!({"loading": ok_loading, "criterion": ok_criterion, "nodes": []}),
        json!({"loading": ok_loading, "criterion": ok_criterion, "nodes": [9999]}),
    ];
    for p in bad_cases {
        assert!(s.execute("results.fatigue.multiaxial", &p).is_err(), "accepted hostile params: {p}");
    }

    // Non-array `channels` reports NotAList (not TooManyRows).
    let e = s
        .execute("results.fatigue.multiaxial", &json!({"loading": {"type": "history", "channels": "bad"}, "criterion": ok_criterion}))
        .unwrap_err()
        .to_string();
    assert!(e.contains("list"), "{e}");

    // Explicit `null` on optional `counting` and `nodes` fields falls back to their defaults.
    let with_nulls = s
        .execute(
            "results.fatigue.multiaxial",
            &json!({
                "loading": {"type": "history", "counting": null, "channels": [{"step": "Axial", "factors": [1.0, -1.0]}]},
                "criterion": ok_criterion,
                "nodes": null,
            }),
        )
        .unwrap();
    assert_eq!(with_nulls["loading"]["counting"], "repeated");
    assert_eq!(with_nulls["nodes"]["assessed"], 8);

    // Frequency (non-static) step is refused.
    s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
    let e = s
        .execute(
            "results.fatigue.multiaxial",
            &json!({"loading": {"type": "history", "channels": [{"step": "Modes", "factors": [1.0, -1.0]}]}, "criterion": ok_criterion}),
        )
        .unwrap_err()
        .to_string();
    assert!(e.contains("not a linear static step"), "{e}");

    // Removing material fatigue data is refused with NO_DATA.
    s.execute("model.material.fatigue", &json!({"name": "Steel", "fatigue": null})).unwrap();
    let e = s.execute("results.fatigue.multiaxial", &json!({"loading": ok_loading, "criterion": ok_criterion})).unwrap_err().to_string();
    assert!(e.contains("model.material.fatigue"), "{e}");

    // Stale step after material elastic change is refused cleanly.
    s.execute("model.material.fatigue", &json!({"name": "Steel", "fatigue": {"curve": {"type": "basquin", "coefficient": SIGMA_F, "exponent": B}}}))
        .unwrap();
    s.execute(
        "model.material.edit",
        &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000.0, "poisson": 0.3}, "density": 7.85e-9}),
    )
    .unwrap();
    let e = s.execute("results.fatigue.multiaxial", &json!({"loading": ok_loading, "criterion": ok_criterion})).unwrap_err().to_string();
    assert!(e.contains("stale"), "{e}");
}
