//! A material whose elastic constants and expansion follow the temperature, through the commands:
//! tables in the display units, the range report, and the refusals.

use fieldcraft_engine::Session;
use serde_json::{Value, json};

fn session(tables: Value) -> Session {
    let mut s = Session::default();
    for (command, params) in [
        (
            "mesh.block",
            json!({"body": "Bar", "kind": "hex8", "corners": [[0,0,0],[200,0,0],[200,20,0],[0,20,0],[0,0,20],[200,0,20],[200,20,20],[0,20,20]], "divisions": [8, 1, 1], "faces": {"6": "x0", "4": "x1"}}),
        ),
        ("model.set.create", json!({"name": "all", "geometry": [{"body": "Bar"}]})),
        ("model.set.create", json!({"name": "x0", "geometry": [{"body": "Bar", "face": "x0"}]})),
        ("model.set.create", json!({"name": "x1", "geometry": [{"body": "Bar", "face": "x1"}]})),
        (
            "model.material.create",
            json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0}, "thermal": {"expansion": 1.2e-5, "reference_temperature": 20}, "temperature_dependent": tables}),
        ),
        ("model.section.create", json!({"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}})),
        ("model.boundary_condition.create", json!({"name": "root", "type": "fixed", "target": {"set": "x0"}})),
        ("model.load.create", json!({"name": "warm", "type": "temperature", "target": {"set": "all"}, "value": 500})),
        ("model.load.create", json!({"name": "pull", "type": "traction", "set": "x1", "vector": [2.5, 0, 0]})),
        ("model.step.create", json!({"name": "Pull", "procedure": {"type": "static"}, "boundary_conditions": ["root"], "loads": ["warm", "pull"]})),
    ] {
        s.execute(command, &params).unwrap_or_else(|e| panic!("{command}: {e}"));
    }
    s
}

#[test]
fn tables_are_read_in_the_display_units_and_their_range_is_reported() {
    let mut s = session(json!({
        "young": [[20, 210000], [400, 170000]],
        "expansion": {"table": [[20, 1.1e-5], [600, 1.4e-5]], "reference_temperature": 20}
    }));
    let m = s.model.material("Steel").unwrap().temperature_dependent.clone().unwrap();
    assert_eq!(m.young.unwrap().0, vec![[293.15, 210e9], [673.15, 170e9]]);
    assert_eq!(m.expansion.unwrap().reference_temperature, 293.15);
    let r = s.execute("solve.static", &json!({})).unwrap();
    let warnings = r["warnings"].to_string();
    assert!(warnings.contains("`Steel` reaches 500 °C") && warnings.contains("64 of its 64 integration points"), "{warnings}");
    assert!(warnings.contains("Young's modulus (20 °C to 400 °C)") && !warnings.contains("heat conduction"), "{warnings}");
    // At 500 °C: E holds 170 GPa, α = 1.1e-5 + 3e-6 · 480/580, and the ends are free to move.
    let probe = s.execute("solve.probe", &json!({"step": "Pull", "at": [[200, 0, 0]]})).unwrap();
    let ux = probe["nodes"][0]["displacement"][0].as_f64().unwrap();
    let want = 200.0 * (2.5 / 170000.0 + (1.1e-5 + 3e-6 * 480.0 / 580.0) * 480.0);
    assert!((ux - want).abs() < 1e-9 * want, "{ux} vs {want}");
}

#[test]
fn a_mean_expansion_without_its_reference_temperature_is_refused() {
    let mut s = Session::default();
    let e = s
        .execute(
            "model.material.create",
            &json!({"name": "Steel", "thermal": {"expansion": 1.2e-5}, "temperature_dependent": {"expansion": {"table": [[20, 1.1e-5], [400, 1.4e-5]]}}}),
        )
        .unwrap_err()
        .to_string();
    assert!(e.contains("reference_temperature"), "{e}");
}
