//! End-to-end engine tests for linear staggered quasi-static transient coupled
//! thermo-mechanical analysis (`coupled_temperature_displacement` with `transient` and
//! `output_interval`): unit conversions, `solve.static` summary, `results.frame`,
//! `results.contour`, `results.animate`, `solve.probe`, `results.reactions`, `results.xy`,
//! `results.path`, `results.export.vtu` (`.pvd`), `.fieldcraft` format-8 save/open round-trip,
//! `max_result_values` cap refusal, and no-stress output mode.

use fieldcraft_engine::Session;
use serde_json::{Value, json};

fn scratch_dir(tag: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("fieldcraft-coupled-transient-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// Free slab (h = 10 mm, w = 2 mm) in default `mm-t-s-N-MPa` (°C) quenched by convection (Bi = 2)
/// from 100 °C to 0 °C over 20 s with `output_interval = 0.5 s` (41 frames).
fn quenching_slab_session(output: Option<Value>) -> Session {
    let mut s = Session::default();
    let mut step_params = json!({
        "name": "Shock",
        "procedure": {
            "type": "coupled_temperature_displacement",
            "transient": {"end_time": 20.0, "increment": 0.05, "theta": 0.5, "initial_temperature": 100.0},
            "output_interval": 0.5
        },
        "boundary_conditions": ["symx", "symy", "symz", "hold_rpy", "hold_rpz"],
        "loads": ["quench"]
    });
    if let Some(out) = output {
        step_params["output"] = out;
    }
    s.run_script(&json!([
        {"command": "mesh.block", "params": {
            "body": "Slab", "kind": "hex20",
            "corners": [[0, 0, 0], [10, 0, 0], [10, 2, 0], [0, 2, 0], [0, 0, 2], [10, 0, 2], [10, 2, 2], [0, 2, 2]],
            "divisions": [8, 1, 1],
            "faces": {"1": "z0", "2": "z1", "3": "y0", "4": "x1", "5": "y1", "6": "x0"}
        }},
        {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Slab"}]}},
        {"command": "model.set.create", "params": {"name": "x0", "geometry": [{"body": "Slab", "face": "x0"}]}},
        {"command": "model.set.create", "params": {"name": "x1", "geometry": [{"body": "Slab", "face": "x1"}]}},
        {"command": "model.set.create", "params": {"name": "y0", "geometry": [{"body": "Slab", "face": "y0"}]}},
        {"command": "model.set.create", "params": {"name": "y1", "geometry": [{"body": "Slab", "face": "y1"}]}},
        {"command": "model.set.create", "params": {"name": "z0", "geometry": [{"body": "Slab", "face": "z0"}]}},
        {"command": "model.set.create", "params": {"name": "z1", "geometry": [{"body": "Slab", "face": "z1"}]}},
        {"command": "model.material.create", "params": {
            "name": "Steel",
            "elastic": {"type": "isotropic", "young": 200000.0, "poisson": 0.3},
            "density": 8.0e-9,
            "thermal": {"conductivity": 40.0, "specific_heat": 5.0e8, "expansion": 1.2e-5, "reference_temperature": 100.0}
        }},
        {"command": "model.section.create", "params": {"name": "slab", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
        {"command": "model.boundary_condition.create", "params": {"name": "symx", "type": "symmetry", "target": {"set": "x0"}, "plane": "x"}},
        {"command": "model.boundary_condition.create", "params": {"name": "symy", "type": "symmetry", "target": {"set": "y0"}, "plane": "y"}},
        {"command": "model.boundary_condition.create", "params": {"name": "symz", "type": "symmetry", "target": {"set": "z0"}, "plane": "z"}},
        {"command": "model.reference_point.create", "params": {"name": "RP_Y", "xyz": [0, 2, 0]}},
        {"command": "model.reference_point.create", "params": {"name": "RP_Z", "xyz": [0, 0, 2]}},
        {"command": "model.coupling.create", "params": {"name": "plane_y", "reference_point": "RP_Y", "set": "y1", "kind": "kinematic", "dofs": [2]}},
        {"command": "model.coupling.create", "params": {"name": "plane_z", "reference_point": "RP_Z", "set": "z1", "kind": "kinematic", "dofs": [3]}},
        {"command": "model.boundary_condition.create", "params": {"name": "hold_rpy", "type": "displacement", "target": {"reference_point": "RP_Y"}, "values": [0, null, 0, 0, 0, 0]}},
        {"command": "model.boundary_condition.create", "params": {"name": "hold_rpz", "type": "displacement", "target": {"reference_point": "RP_Z"}, "values": [0, 0, null, 0, 0, 0]}},
        {"command": "model.load.create", "params": {"name": "quench", "type": "convection", "set": "x1", "film": 8.0, "sink": 0.0}},
        {"command": "model.step.create", "params": step_params}
    ]))
    .unwrap();
    s
}

#[test]
fn transient_coupled_end_to_end_commands_pvd_and_format8_round_trip() {
    let mut s = quenching_slab_session(None);

    // 1. solve.static summary in mm-t-s-N-MPa (°C).
    let summary = s.execute("solve.static", &json!({"step": "Shock"})).unwrap();
    assert_eq!(summary["step"], "Shock");
    assert_eq!(summary["frames"], 41);
    assert!((summary["end_time"].as_f64().unwrap() - 20.0).abs() < 1e-12);
    let min_t = summary["min_temperature"]["value"].as_f64().unwrap();
    let max_t = summary["max_temperature"]["value"].as_f64().unwrap();
    assert!((min_t - 5.494168).abs() < 0.01, "final skin T (°C): {min_t}");
    assert!((max_t - 11.589041).abs() < 0.01, "final core T (°C): {max_t}");
    assert_eq!(summary["peak_von_mises"]["frame"], 3);
    assert!((summary["peak_von_mises"]["time"].as_f64().unwrap() - 1.5).abs() < 1e-12);
    let peak_vm = summary["peak_von_mises"]["value"].as_f64().unwrap();
    let final_vm = summary["max_von_mises"]["value"].as_f64().unwrap();
    assert!((peak_vm - 107.95).abs() < 0.6, "peak von Mises (MPa): {peak_vm}");
    assert!((final_vm - 13.62).abs() < 0.2, "final von Mises (MPa): {final_vm}");
    assert!(peak_vm > 7.0 * final_vm, "peak {peak_vm} vs final {final_vm}");
    let max_u = summary["max_displacement"]["value"].as_f64().unwrap();
    assert!(max_u > 0.010 && max_u < 0.012, "max displacement (mm): {max_u}");

    // 2. results.contour + results.frame (by index and by physical time) + results.animate.
    s.execute("results.contour", &json!({"step": "Shock", "field": "von_mises"})).unwrap();
    let f0 = s.execute("results.frame", &json!({"step": "Shock", "frame": 0})).unwrap();
    assert_eq!(f0["frames"].as_array().unwrap().len(), 41);
    assert!((f0["time"].as_f64().unwrap() - 0.0).abs() < 1e-12);
    assert!(f0["contour"]["range"]["max"]["value"].as_f64().unwrap().abs() < 1e-6);

    let f_by_time = s.execute("results.frame", &json!({"step": "Shock", "time": 1.52})).unwrap();
    assert_eq!(f_by_time["view"]["frame"], 3);
    assert!((f_by_time["time"].as_f64().unwrap() - 1.5).abs() < 1e-12);
    assert!((f_by_time["contour"]["range"]["max"]["value"].as_f64().unwrap() - peak_vm).abs() < 1e-9);

    let temp_contour = s.execute("results.contour", &json!({"step": "Shock", "field": "temperature"})).unwrap();
    let t_skin_f3 = temp_contour["contour"]["range"]["min"]["value"].as_f64().unwrap();
    let t_core_f3 = temp_contour["contour"]["range"]["max"]["value"].as_f64().unwrap();
    assert!((t_skin_f3 - 49.7937).abs() < 0.02, "frame 3 skin T (°C): {t_skin_f3}");
    assert!((t_core_f3 - 95.8118).abs() < 0.02, "frame 3 core T (°C): {t_core_f3}");

    assert!(s.execute("results.frame", &json!({"step": "Shock", "frame": 41})).is_err());
    let anim = s.execute("results.animate", &json!({"on": true})).unwrap();
    assert_eq!(anim["view"]["animate"], true);
    s.execute("results.animate", &json!({"on": false})).unwrap();

    // 3. solve.probe at frame 0, intermediate frame 3, and final frame 40.
    let p0 = s.execute("solve.probe", &json!({"step": "Shock", "frame": 0, "at": [[10.0, 0.0, 0.0]]})).unwrap();
    assert_eq!(p0["frame"], 0);
    assert!((p0["time"].as_f64().unwrap() - 0.0).abs() < 1e-12);
    assert!((p0["nodes"][0]["temperature"].as_f64().unwrap() - 100.0).abs() < 1e-9);
    assert!(p0["nodes"][0]["stress"][1].as_f64().unwrap().abs() < 1e-6);

    let p3 = s.execute("solve.probe", &json!({"step": "Shock", "frame": 3, "at": [[10.0, 0.0, 0.0], [0.0, 0.0, 0.0]]})).unwrap();
    assert_eq!(p3["frame"], 3);
    assert!((p3["time"].as_f64().unwrap() - 1.5).abs() < 1e-12);
    let skin_node = p3["nodes"][0]["node"].as_u64().unwrap();
    let st_skin = p3["nodes"][0]["stress"].as_array().unwrap();
    let (sxx, syy, szz) = (st_skin[0].as_f64().unwrap(), st_skin[1].as_f64().unwrap(), st_skin[2].as_f64().unwrap());
    let (txy, tyz, txz) = (st_skin[3].as_f64().unwrap(), st_skin[4].as_f64().unwrap(), st_skin[5].as_f64().unwrap());
    let vm_probe = (0.5 * ((sxx - syy).powi(2) + (syy - szz).powi(2) + (szz - sxx).powi(2)) + 3.0 * (txy * txy + tyz * tyz + txz * txz)).sqrt();
    let s_core_3 = p3["nodes"][1]["stress"][1].as_f64().unwrap();
    assert!((vm_probe - peak_vm).abs() < 1e-9, "probe von Mises {vm_probe} vs summary {peak_vm}");
    assert!((syy - 107.98).abs() < 0.05 && sxx.abs() < 0.1, "skin tensile shock: sx={sxx}, sy={syy}");
    assert!(s_core_3 < -49.0 && s_core_3 > -50.5, "core compressive shock: {s_core_3}");
    assert!(s.execute("solve.probe", &json!({"step": "Shock", "frame": 3, "nodes": [skin_node], "elements": [1]})).is_err());

    let p_final = s.execute("solve.probe", &json!({"step": "Shock", "nodes": [skin_node], "elements": [1]})).unwrap();
    assert_eq!(p_final["frame"], 40);
    assert!((p_final["time"].as_f64().unwrap() - 20.0).abs() < 1e-12);
    assert_eq!(p_final["elements"].as_array().unwrap().len(), 1);

    // 4. results.reactions at frame 3 and final frame.
    let rx3 = s.execute("results.reactions", &json!({"step": "Shock", "sets": ["x0"], "frame": 3})).unwrap();
    assert_eq!(rx3["frame"], 3);
    assert!((rx3["time"].as_f64().unwrap() - 1.5).abs() < 1e-12);
    for c in 0..3 {
        assert!(rx3["total"]["force"][c].as_f64().unwrap().abs() < 1e-6, "self-equilibrated frame 3 reaction: {rx3}");
    }

    // 5. results.xy against physical time (`temperature`, `von_mises`, and `reaction`).
    let xy_t = s.execute("results.xy", &json!({"step": "Shock", "y": {"field": "temperature", "node": skin_node}})).unwrap();
    assert_eq!(xy_t["x"]["axis"], "time");
    assert_eq!(xy_t["points"], 41);
    assert_eq!(xy_t["frames"].as_array().unwrap().len(), 41);
    let ts: Vec<f64> = xy_t["x"]["values"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    let ys_t: Vec<f64> = xy_t["y"]["values"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    assert!((ts[0] - 0.0).abs() < 1e-12 && (ts[3] - 1.5).abs() < 1e-12 && (ts[40] - 20.0).abs() < 1e-12);
    assert!((ys_t[0] - 100.0).abs() < 1e-9 && (ys_t[3] - t_skin_f3).abs() < 1e-9 && (ys_t[40] - min_t).abs() < 1e-9);

    let xy_vm = s.execute("results.xy", &json!({"step": "Shock", "x": "time", "y": {"field": "von_mises", "node": skin_node}})).unwrap();
    let ys_vm: Vec<f64> = xy_vm["y"]["values"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    assert!(ys_vm[0].abs() < 1e-6);
    assert!((ys_vm[3] - peak_vm).abs() < 1e-9);
    assert!((ys_vm[40] - final_vm).abs() < 1e-9);

    let xy_rx = s.execute("results.xy", &json!({"step": "Shock", "y": {"reaction": "x0", "component": "x"}})).unwrap();
    assert_eq!(xy_rx["x"]["axis"], "time");
    assert_eq!(xy_rx["points"], 41);

    // 6. results.path at frame 3 for temperature and stress_yy.
    let path_t = s
        .execute(
            "results.path",
            &json!({"step": "Shock", "field": "temperature", "frame": 3, "points": [[0.5, 1.0, 1.0], [9.5, 1.0, 1.0]], "samples": 5}),
        )
        .unwrap();
    let path_vals: Vec<f64> = path_t["values"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    assert!(path_vals[0] > path_vals[4] && path_vals[0] < 100.0 && path_vals[4] > 49.0, "monotone core-to-skin T: {path_vals:?}");
    let path_s = s
        .execute(
            "results.path",
            &json!({"step": "Shock", "field": "stress_yy", "frame": 3, "points": [[0.5, 1.0, 1.0], [9.5, 1.0, 1.0]], "samples": 5}),
        )
        .unwrap();
    let s_vals: Vec<f64> = path_s["values"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    assert!(s_vals[0] < 0.0 && s_vals[4] > 0.0, "compressive core to tensile skin: {s_vals:?}");

    // 7. results.export.vtu (.pvd) with physical timestamps and all fields.
    let dir = scratch_dir("pvd");
    let pvd = dir.join("shock.pvd");
    let exported = s.execute("results.export.vtu", &json!({"step": "Shock", "path": pvd.to_str().unwrap(), "frames": "all"})).unwrap();
    assert_eq!(exported["files"].as_array().unwrap().len(), 42);
    let pvd_text = std::fs::read_to_string(&pvd).unwrap();
    assert!(pvd_text.contains("timestep=\"0.0\"") && pvd_text.contains("timestep=\"1.5\"") && pvd_text.contains("timestep=\"20.0\""), "{pvd_text}");
    let vtu3 = std::fs::read_to_string(dir.join("shock_0003.vtu")).unwrap();
    for array in ["displacement", "reaction", "stress", "von_mises", "temperature"] {
        assert!(vtu3.contains(&format!("Name=\"{array}\"")), "missing {array} in shock_0003.vtu");
    }

    // 8. .fieldcraft format-8 save & open round-trip preserves every frame bit-for-bit.
    let file = dir.join("shock.fieldcraft");
    s.execute("file.save_as", &json!({"path": file.to_str().unwrap()})).unwrap();
    let mut reopened = Session::default();
    reopened.execute("file.open", &json!({"path": file.to_str().unwrap()})).unwrap();
    let p3_back = reopened.execute("solve.probe", &json!({"step": "Shock", "frame": 3, "at": [[10.0, 0.0, 0.0], [0.0, 0.0, 0.0]]})).unwrap();
    assert_eq!(p3_back, p3);
    let xy_vm_back = reopened.execute("results.xy", &json!({"step": "Shock", "y": {"field": "von_mises", "node": skin_node}})).unwrap();
    assert_eq!(xy_vm_back, xy_vm);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn transient_coupled_converts_milliseconds_and_enforces_caps_and_output_selection() {
    // 1. Millisecond preset (`mm-kg-ms-kN-GPa`): time parameters and replies convert cleanly.
    let mut ms = Session::default();
    ms.run_script(&json!([
        {"command": "model.units", "params": {"system": "mm-kg-ms-kN-GPa"}},
        {"command": "mesh.block", "params": {
            "body": "Bar", "kind": "hex8",
            "corners": [[0, 0, 0], [100, 0, 0], [100, 10, 0], [0, 10, 0], [0, 0, 10], [100, 0, 10], [100, 10, 10], [0, 10, 10]],
            "divisions": [2, 1, 1],
            "faces": {"1": "z0", "3": "y0", "4": "x1", "6": "x0"}
        }},
        {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Bar"}]}},
        {"command": "model.set.create", "params": {"name": "x0", "geometry": [{"body": "Bar", "face": "x0"}]}},
        {"command": "model.set.create", "params": {"name": "x1", "geometry": [{"body": "Bar", "face": "x1"}]}},
        {"command": "model.set.create", "params": {"name": "y0", "geometry": [{"body": "Bar", "face": "y0"}]}},
        {"command": "model.set.create", "params": {"name": "z0", "geometry": [{"body": "Bar", "face": "z0"}]}},
        {"command": "model.material.create", "params": {
            "name": "Steel",
            "elastic": {"type": "isotropic", "young": 200.0, "poisson": 0.3},
            "density": 8.0e-6,
            "thermal": {"conductivity": 4.0e-5, "specific_heat": 500.0, "expansion": 1.2e-5, "reference_temperature": 20.0}
        }},
        {"command": "model.section.create", "params": {"name": "bar", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
        {"command": "model.boundary_condition.create", "params": {"name": "symx0", "type": "symmetry", "target": {"set": "x0"}, "plane": "x"}},
        {"command": "model.boundary_condition.create", "params": {"name": "symx1", "type": "symmetry", "target": {"set": "x1"}, "plane": "x"}},
        {"command": "model.boundary_condition.create", "params": {"name": "symy", "type": "symmetry", "target": {"set": "y0"}, "plane": "y"}},
        {"command": "model.boundary_condition.create", "params": {"name": "symz", "type": "symmetry", "target": {"set": "z0"}, "plane": "z"}},
        {"command": "model.load.create", "params": {"name": "heat", "type": "heat_source", "set": "all", "power": 2.0e-5}},
        {"command": "model.step.create", "params": {
            "name": "Warm",
            "procedure": {
                "type": "coupled_temperature_displacement",
                "transient": {"end_time": 2000.0, "increment": 500.0, "theta": 1.0, "initial_temperature": 20.0},
                "output_interval": 1000.0
            },
            "boundary_conditions": ["symx0", "symx1", "symy", "symz"],
            "loads": ["heat"]
        }}
    ]))
    .unwrap();
    let sum = ms.execute("solve.static", &json!({"step": "Warm"})).unwrap();
    assert_eq!(sum["frames"], 3);
    assert!((sum["end_time"].as_f64().unwrap() - 2000.0).abs() < 1e-9, "{sum}");
    assert!((sum["max_temperature"]["value"].as_f64().unwrap() - 30.0).abs() < 1e-9, "{sum}");
    assert!((sum["peak_von_mises"]["time"].as_f64().unwrap() - 2000.0).abs() < 1e-9, "{sum}");
    assert!((sum["peak_von_mises"]["value"].as_f64().unwrap() - 0.024).abs() < 1e-9, "{sum}");

    let f1 = ms.execute("results.frame", &json!({"step": "Warm", "time": 1000.0})).unwrap();
    assert_eq!(f1["view"]["frame"], 1);
    assert!((f1["time"].as_f64().unwrap() - 1000.0).abs() < 1e-9, "{f1}");
    let rx1 = ms.execute("results.reactions", &json!({"step": "Warm", "sets": ["x0"], "frame": 1})).unwrap();
    assert!((rx1["time"].as_f64().unwrap() - 1000.0).abs() < 1e-9, "{rx1}");
    let p1 = ms.execute("solve.probe", &json!({"step": "Warm", "frame": 1, "at": [[0, 0, 0]]})).unwrap();
    assert!((p1["time"].as_f64().unwrap() - 1000.0).abs() < 1e-9, "{p1}");
    assert!((p1["nodes"][0]["temperature"].as_f64().unwrap() - 25.0).abs() < 1e-9, "{p1}");
    let node1 = p1["nodes"][0]["node"].as_u64().unwrap();
    let xy = ms.execute("results.xy", &json!({"step": "Warm", "y": {"field": "temperature", "node": node1}})).unwrap();
    assert_eq!(xy["x"]["values"], json!([0.0, 1000.0, 2000.0]));

    // 2. Lowered `max_result_values` cap refused cleanly via `solve.static`.
    let err = ms.execute("solve.static", &json!({"step": "Warm", "max_result_values": 10})).unwrap_err().to_string();
    assert!(err.contains("max_result_values"), "{err}");

    // 3. `output_interval` without `transient` is refused at step creation.
    assert!(
        ms.execute("model.step.create", &json!({"name": "Bad", "procedure": {"type": "coupled_temperature_displacement", "output_interval": 1.0}}))
            .is_err()
    );

    // 4. Omitting `stress` from `output` omits per-frame stress on non-final frames while keeping final stress;
    // `peak_von_mises` must be `null` with a reason rather than reporting the final frame as the all-frame peak.
    let mut no_stress = quenching_slab_session(Some(json!(["displacement", "reaction_force"])));
    let ns_sum = no_stress.execute("solve.static", &json!({"step": "Shock"})).unwrap();
    assert!(ns_sum["peak_von_mises"].is_null(), "incomplete stress history must not report final frame as peak: {ns_sum}");
    assert!(
        ns_sum["peak_von_mises_unavailable"].as_str().unwrap_or_default().contains("frame 0"),
        "expected reason naming first missing frame: {ns_sum}"
    );
    no_stress.execute("results.contour", &json!({"step": "Shock", "field": "von_mises"})).unwrap();
    let mid = no_stress.execute("results.frame", &json!({"step": "Shock", "frame": 3})).unwrap();
    assert!(mid["contour_unavailable"].as_str().unwrap_or_default().contains("not saved at frame 3"), "{mid}");
    let end = no_stress.execute("results.frame", &json!({"step": "Shock", "frame": 40})).unwrap();
    assert!(end.get("contour_unavailable").is_none(), "{end}");
}
