//! Stress–life (S–N) fatigue commands:
//! - `model.material.fatigue`: attach or clear S–N fatigue data on a material.
//! - `results.fatigue`: evaluate stress–life fatigue (Basquin / tabulated S–N, mean-stress
//!   corrections, Palmgren–Miner damage, ASTM E1049-85 rainflow, nodal safety factors and life)
//!   from a solved linear static step ([`fieldcraft_fem::fatigue`]).

use std::collections::BTreeMap;

use fieldcraft_fem::fatigue::{Loading, MeanStress, NodeFatigue, StressMeasure, check_material, evaluate_node, loading_cycles};
use fieldcraft_model::Fatigue;
use serde_json::{Value, json};

use super::path::current_result;
use super::results::{Want, step_for};
use super::{labels, opt, req};
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Default target cycle count for safety factor when the material declares no endurance limit.
const DEFAULT_TARGET_LIFE: f64 = 1e6; // unit-factors: dimensionless cycle count

/// Progress cancellation check stride (in nodes).
const PROGRESS_STRIDE: usize = 2048;

pub const MATERIAL_FATIGUE: CommandSpec = CommandSpec {
    id: "model.material.fatigue",
    label: "Material Fatigue (S–N)",
    params: r#"{"name": "Steel", "fatigue": {"curve": {"type": "basquin", "coefficient": 1000, "exponent": -0.1} | {"type": "table", "points": [[1e3, 600], [1e6, 200]]}, "endurance_limit": 150, "ultimate_strength": 800, "yield_strength": 600} | null} — sets or clears stress–life (S–N) fatigue properties on an existing material (`coefficient`, table stresses, `endurance_limit`, `ultimate_strength` and `yield_strength` in display stress units; `null` removes the fatigue block)"#,
    form: Some(super::forms::MATERIAL_FATIGUE),
    kind: CommandKind::Model,
    requires: &[Requirement::Material],
    run: run_material_fatigue,
};

pub const RESULTS_FATIGUE: CommandSpec = CommandSpec {
    id: "results.fatigue",
    label: "Fatigue (S–N)",
    params: r#"{"step": "Load", "loading": {"type": "stress_ratio", "ratio": -1, "scale": 1} | {"type": "constant_amplitude", "max_factor": 1, "min_factor": -1} | {"type": "blocks", "blocks": [{"cycles": 1000, "max_factor": 1, "min_factor": -1}]} | {"type": "history", "factors": [0, 1, -0.4, 0.8, -1, 0], "repeated": true}, "measure": "signed_von_mises|max_principal", "mean_stress": "goodman|gerber|soderberg|swt|none", "stress_factor": 1.0, "target_life": 1e6, "nodes": [1]} — post-processes a solved linear static step for stress–life (S–N) fatigue using Basquin or tabulated S–N data, mean-stress corrections (Modified Goodman, Gerber, Soderberg, Smith–Watson–Topper, or none), Palmgren–Miner cumulative damage, and ASTM E1049-85 three-point rainflow counting. Reports governing minimum life, maximum damage, minimum safety factor, counts of infinite-life / static-failure / yield-exceeded nodes, and optional per-node fields. A query: not journalled"#,
    form: Some(super::forms::RESULTS_FATIGUE),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: run_results_fatigue,
};

fn run_material_fatigue(s: &mut Session, p: &Value) -> Result<Value> {
    let name: String = req(p, "name")?;
    let mut mat = s.model.material(&name).ok_or_else(|| EngineError::invalid("name", format!("material `{name}` does not exist")))?.clone();
    let fatigue: Option<Fatigue> = req(p, "fatigue")?;
    mat.fatigue = fatigue;
    s.model.replace_material(&name, mat)?;
    Ok(json!({"name": name}))
}

fn node_json(label: u32, nf: &NodeFatigue) -> Value {
    json!({
        "node": label,
        "reference_stress": nf.reference_stress,
        "damage": if nf.damage.is_finite() { json!(nf.damage) } else { Value::Null },
        "life": nf.life.filter(|v| v.is_finite()),
        "log10_life": nf.log10_life,
        "safety_factor": if nf.safety_factor.is_finite() { json!(nf.safety_factor) } else { Value::Null },
        "infinite_life": nf.infinite_life,
        "static_failure": nf.static_failure,
        "yield_exceeded": nf.yield_exceeded,
    })
}

/// Prefer the more severe of two node evaluations when a node lies on an interface between two
/// materials (static failure > higher damage > lower safety factor).
fn worse(a: NodeFatigue, b: NodeFatigue) -> NodeFatigue {
    if a.static_failure != b.static_failure {
        return if a.static_failure { a } else { b };
    }
    if a.damage != b.damage {
        return if a.damage > b.damage { a } else { b };
    }
    if a.safety_factor < b.safety_factor { a } else { b }
}

fn run_results_fatigue(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let loading: Loading = req(p, "loading")?;
    let measure = opt::<StressMeasure>(p, "measure")?.unwrap_or_default();
    let mean_stress = opt::<MeanStress>(p, "mean_stress")?.unwrap_or_default();
    let stress_factor = opt::<f64>(p, "stress_factor")?.unwrap_or(1.0);
    if !(stress_factor.is_finite() && stress_factor > 0.0) {
        return Err(EngineError::invalid("stress_factor", format!("stress_factor must be finite and positive, got {stress_factor}")));
    }
    let target_life = opt::<f64>(p, "target_life")?.unwrap_or(DEFAULT_TARGET_LIFE);
    if !(target_life.is_finite() && target_life > 0.0) {
        return Err(EngineError::invalid("target_life", format!("target_life must be finite and positive, got {target_life}")));
    }
    let requested_nodes = match p.get("nodes") {
        None | Some(Value::Null) => Vec::new(),
        Some(_) => labels(p, "nodes", 10_000)?,
    };

    let (cycles, peak_factor, life_defined) = loading_cycles(&loading).map_err(|e| EngineError::invalid("loading", e.to_string()))?;

    let step = step_for(s, p, Want::Any)?;
    let result = current_result(s, &step)?;
    let Kind::Static(r) = result.kind() else {
        return Err(EngineError::invalid(
            "step",
            format!("step `{step}` is not a linear static step: stress–life fatigue post-processes linear static steps only"),
        ));
    };
    if r.nonlinear.is_some() {
        return Err(EngineError::invalid("step", "not supported yet: stress–life fatigue of nonlinear static steps"));
    }
    if r.stress.len() != r.nodes.len() || r.nodes.is_empty() {
        return Err(EngineError::invalid("step", format!("step `{step}` has no nodal stresses for fatigue evaluation")));
    }

    // Map each node label to the material(s) of sections containing elements attached to it.
    let resolved = s.model.resolve()?;
    let mut node_materials: BTreeMap<u32, Vec<&str>> = BTreeMap::new();
    let mut active_fatigue_materials: Vec<(&str, &Fatigue)> = Vec::new();
    for section in s.model.sections().values() {
        let Some(mat) = s.model.material(&section.material) else { continue };
        let Some(fat) = mat.fatigue.as_ref() else { continue };
        if !active_fatigue_materials.iter().any(|(n, _)| *n == section.material.as_str()) {
            check_material(fat, mean_stress).map_err(|e| EngineError::invalid("mean_stress", format!("material `{}`: {e}", section.material)))?;
            active_fatigue_materials.push((section.material.as_str(), fat));
        }
        let Some(set) = resolved.sets.get(&section.set) else { continue };
        for &elem_label in &set.elements {
            let Some(el) = s.model.element(elem_label) else { continue };
            for &node_label in &el.nodes {
                let entry = node_materials.entry(node_label).or_default();
                if !entry.contains(&section.material.as_str()) {
                    entry.push(section.material.as_str());
                }
            }
        }
    }
    if active_fatigue_materials.is_empty() {
        return Err(EngineError::invalid("step", "no material used by the model has S–N fatigue data; define it with `model.material.fatigue`"));
    }

    let mut warnings = Vec::new();
    for &(mat_name, fat) in &active_fatigue_materials {
        if fat.ultimate_strength.is_none() {
            warnings.push(format!("material `{mat_name}` has no `ultimate_strength`: static overload check skipped"));
        }
    }

    let mut evaluated: BTreeMap<u32, NodeFatigue> = BTreeMap::new();
    let mut min_life: Option<(u32, f64, f64)> = None;
    let mut max_damage: Option<(u32, f64)> = None;
    let mut min_sf: Option<(u32, f64)> = None;
    let mut infinite_nodes = 0usize;
    let mut static_failure_nodes = 0usize;
    let mut yield_exceeded_nodes = 0usize;
    let mut out_of_table_nodes = 0usize;

    for (idx, (&label, stress)) in r.nodes.iter().zip(&r.stress).enumerate() {
        if idx.is_multiple_of(PROGRESS_STRIDE) {
            fieldcraft_model::progress::check()?;
        }
        let Some(mat_names) = node_materials.get(&label) else { continue };
        let mut best: Option<NodeFatigue> = None;
        for &mat_name in mat_names {
            let Some(fat) = s.model.material(mat_name).and_then(|m| m.fatigue.as_ref()) else { continue };
            let nf = evaluate_node(stress, &cycles, peak_factor, life_defined, stress_factor, target_life, measure, mean_stress, fat)
                .map_err(|e| EngineError::invalid("loading", e.to_string()))?;
            best = Some(match best {
                None => nf,
                Some(prev) => worse(prev, nf),
            });
        }
        let Some(nf) = best else { continue };
        if nf.infinite_life {
            infinite_nodes += 1;
        }
        if nf.static_failure {
            static_failure_nodes += 1;
        }
        if nf.yield_exceeded {
            yield_exceeded_nodes += 1;
        }
        if nf.out_of_table {
            out_of_table_nodes += 1;
        }
        if let Some(life) = nf.life
            && life.is_finite()
        {
            let log10 = nf.log10_life.unwrap_or(f64::NEG_INFINITY);
            let replace = match min_life {
                None => true,
                Some((prev_node, prev_life, _)) => life < prev_life || (life == prev_life && label < prev_node),
            };
            if replace {
                min_life = Some((label, life, log10));
            }
        }
        let replace_dmg = match max_damage {
            None => true,
            Some((prev_node, prev_d)) => nf.damage > prev_d || (nf.damage == prev_d && label < prev_node),
        };
        if replace_dmg {
            max_damage = Some((label, nf.damage));
        }
        let replace_sf = match min_sf {
            None => true,
            Some((prev_node, prev_sf)) => nf.safety_factor < prev_sf || (nf.safety_factor == prev_sf && label < prev_node),
        };
        if replace_sf {
            min_sf = Some((label, nf.safety_factor));
        }
        evaluated.insert(label, nf);
    }

    if yield_exceeded_nodes > 0 {
        warnings.push(format!("{yield_exceeded_nodes} node(s) exceed yield strength at peak load (linear elastic stress–life assumption)"));
    }
    if static_failure_nodes > 0 {
        warnings.push(format!("{static_failure_nodes} node(s) exceed static failure strength"));
    }
    if out_of_table_nodes > 0 {
        warnings.push(format!("{out_of_table_nodes} node(s) extrapolated beyond the tabulated S–N range"));
    }

    let mut probed = Vec::with_capacity(requested_nodes.len());
    for label in requested_nodes {
        let nf =
            evaluated.get(&label).ok_or_else(|| EngineError::invalid("nodes", format!("node {label} has no fatigue evaluation in step `{step}`")))?;
        probed.push(node_json(label, nf));
    }

    Ok(json!({
        "step": step,
        "measure": measure,
        "mean_stress": mean_stress,
        "stress_factor": stress_factor,
        "counted_cycles": cycles.iter().map(|c| json!({"count": c.count, "amplitude": c.amplitude, "mean": c.mean})).collect::<Vec<_>>(),
        "evaluated_nodes": evaluated.len(),
        "min_life": min_life.map(|(node, cycles, log10)| json!({"node": node, "cycles": cycles, "log10_life": if log10.is_finite() { json!(log10) } else { Value::Null }})),
        "max_damage": max_damage.map(|(node, value)| json!({"node": node, "value": if value.is_finite() { json!(value) } else { Value::Null }})),
        "min_safety_factor": min_sf.map(|(node, value)| json!({"node": node, "value": if value.is_finite() { json!(value) } else { Value::Null }})),
        "infinite_life_nodes": infinite_nodes,
        "static_failure_nodes": static_failure_nodes,
        "yield_exceeded_nodes": yield_exceeded_nodes,
        "out_of_table_nodes": out_of_table_nodes,
        "nodes": probed,
        "warnings": warnings,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Single hex8 bar in uniform uniaxial tension σ_xx = 200 MPa (display system mm-t-s-N-MPa).
    fn uniaxial_bar_session() -> Session {
        let mut s = Session::default();
        s.execute(
            "mesh.block",
            &json!({
                "body": "Bar",
                "kind": "hex8",
                "corners": [[0,0,0],[10,0,0],[10,1,0],[0,1,0],[0,0,1],[10,0,1],[10,1,1],[0,1,1]],
                "divisions": [1,1,1],
                "faces": {"6": "x0", "4": "x1", "3": "y0", "1": "z0"}
            }),
        )
        .unwrap();
        s.execute("model.set.create", &json!({"name": "all", "geometry": [{"body": "Bar"}]})).unwrap();
        s.execute("model.set.create", &json!({"name": "x0", "geometry": [{"body": "Bar", "face": "x0"}]})).unwrap();
        s.execute("model.set.create", &json!({"name": "x1", "geometry": [{"body": "Bar", "face": "x1"}]})).unwrap();
        s.execute("model.set.create", &json!({"name": "y0", "geometry": [{"body": "Bar", "face": "y0"}]})).unwrap();
        s.execute("model.set.create", &json!({"name": "z0", "geometry": [{"body": "Bar", "face": "z0"}]})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200000.0, "poisson": 0.3}})).unwrap();
        s.execute(
            "model.material.fatigue",
            &json!({
                "name": "Steel",
                "fatigue": {
                    "curve": {"type": "basquin", "coefficient": 1000.0, "exponent": -0.1},
                    "endurance_limit": 150.0,
                    "ultimate_strength": 800.0,
                    "yield_strength": 600.0
                }
            }),
        )
        .unwrap();
        s.execute("model.section.create", &json!({"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}})).unwrap();
        s.execute(
            "model.boundary_condition.create",
            &json!({"name": "x0", "type": "displacement", "target": {"set": "x0"}, "values": [0, null, null, null, null, null]}),
        )
        .unwrap();
        s.execute(
            "model.boundary_condition.create",
            &json!({"name": "y0", "type": "displacement", "target": {"set": "y0"}, "values": [null, 0, null, null, null, null]}),
        )
        .unwrap();
        s.execute(
            "model.boundary_condition.create",
            &json!({"name": "z0", "type": "displacement", "target": {"set": "z0"}, "values": [null, null, 0, null, null, null]}),
        )
        .unwrap();
        // Strain ε_xx = 0.01 / 10 = 0.001 => σ_xx = 200 000 × 0.001 = 200 MPa uniform everywhere.
        s.execute(
            "model.boundary_condition.create",
            &json!({"name": "pull", "type": "displacement", "target": {"set": "x1"}, "values": [0.01, null, null, null, null, null]}),
        )
        .unwrap();
        s.execute(
            "model.step.create",
            &json!({"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["x0", "y0", "z0", "pull"], "loads": []}),
        )
        .unwrap();
        s.execute("solve.static", &json!({"step": "Load"})).unwrap();
        s
    }

    #[test]
    fn uniaxial_bar_matches_closed_form_goodman_gerber_soderberg_and_miner() {
        let mut s = uniaxial_bar_session();
        // R = -1: σ_a = 200 MPa, σ_m = 0 => N = 0.5 * (200/1000)^(-10) = 4_882_812.5, SF = 150/200 = 0.75
        let r_rev = s
            .execute(
                "results.fatigue",
                &json!({"step": "Load", "loading": {"type": "stress_ratio", "ratio": -1.0}, "mean_stress": "goodman", "nodes": [1]}),
            )
            .unwrap();
        let n_rev = r_rev["min_life"]["cycles"].as_f64().unwrap();
        let expected_rev = 0.5 * (200.0_f64 / 1000.0).powf(-10.0);
        assert!((n_rev - expected_rev).abs() / expected_rev < 1e-9, "R=-1: {n_rev} vs {expected_rev}");
        assert!((r_rev["min_safety_factor"]["value"].as_f64().unwrap() - 0.75).abs() < 1e-9);
        assert!((r_rev["nodes"][0]["reference_stress"].as_f64().unwrap() - 200.0).abs() < 1e-9);

        // R = 0 with scale = 2.0 (σ_max = 400 MPa => σ_a = 200 MPa, σ_m = 200 MPa):
        // Goodman: σ_ar = 200 / (1 - 200/800) = 800/3 MPa; SF = 1 / (200/150 + 200/800) = 12/19
        let r_g = s
            .execute(
                "results.fatigue",
                &json!({"step": "Load", "loading": {"type": "stress_ratio", "ratio": 0.0, "scale": 2.0}, "mean_stress": "goodman"}),
            )
            .unwrap();
        let expected_g = 0.5 * ((800.0_f64 / 3.0) / 1000.0).powf(-10.0);
        assert!((r_g["min_life"]["cycles"].as_f64().unwrap() - expected_g).abs() / expected_g < 1e-9);
        assert!((r_g["min_safety_factor"]["value"].as_f64().unwrap() - 12.0 / 19.0).abs() < 1e-9);

        // Two-block Miner sum D = 0.25 + 0.75 = 1.0 exact.
        let n1 = expected_rev;
        let n2 = 0.5 * (300.0_f64 / 1000.0).powf(-10.0);
        let r_miner = s
            .execute(
                "results.fatigue",
                &json!({
                    "step": "Load",
                    "loading": {
                        "type": "blocks",
                        "blocks": [
                            {"cycles": 0.25 * n1, "max_factor": 1.0, "min_factor": -1.0},
                            {"cycles": 0.75 * n2, "max_factor": 1.5, "min_factor": -1.5}
                        ]
                    },
                    "mean_stress": "goodman"
                }),
            )
            .unwrap();
        assert!((r_miner["max_damage"]["value"].as_f64().unwrap() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn hostile_fatigue_params_never_panic() {
        let mut s = uniaxial_bar_session();
        for bad in [
            json!({}),
            json!({"loading": {"type": "stress_ratio", "ratio": 1.0}}),
            json!({"loading": {"type": "stress_ratio", "ratio": -1.0}, "stress_factor": 0.0}),
            json!({"loading": {"type": "stress_ratio", "ratio": -1.0}, "stress_factor": -2.0}),
            json!({"loading": {"type": "stress_ratio", "ratio": -1.0}, "target_life": 0.0}),
            json!({"loading": {"type": "history", "factors": [1.0]}}),
            json!({"loading": {"type": "blocks", "blocks": []}}),
            json!({"loading": {"type": "stress_ratio", "ratio": -1.0}, "nodes": [9999]}),
        ] {
            assert!(s.execute("results.fatigue", &bad).is_err(), "expected error for {bad}");
        }
        // Hostile material fatigue definitions are refused cleanly.
        for bad_mat in [
            json!({"name": "Steel", "fatigue": {"curve": {"type": "basquin", "coefficient": -100, "exponent": -0.1}}}),
            json!({"name": "Steel", "fatigue": {"curve": {"type": "basquin", "coefficient": 1000, "exponent": 0.1}}}),
            json!({"name": "Steel", "fatigue": {"curve": {"type": "table", "points": [[1e3, 200], [1e4, 300]]}}}),
            json!({"name": "Steel", "fatigue": {"curve": {"type": "table", "points": [[1e3, 300], [1e6, 150]]}, "endurance_limit": 200}}),
            json!({"name": "Missing", "fatigue": null}),
        ] {
            assert!(s.execute("model.material.fatigue", &bad_mat).is_err(), "expected error for {bad_mat}");
        }
    }
}
