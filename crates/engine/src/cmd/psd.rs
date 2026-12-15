//! `solve.psd`: base-excited random vibration (power spectral density) response by modal
//! superposition over a solved frequency step ([`fieldcraft_solver::psd`]).

use fieldcraft_solver::{PsdDamping, PsdInput, PsdInterpolation, solve_psd};
use serde_json::{Value, json};

use super::path::current_result;
use super::results::{Want, step_for};
use super::{labels, opt, req};
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const PSD: CommandSpec = CommandSpec {
    id: "solve.psd",
    label: "Random Vibration (PSD)",
    params: r#"{"step": "Modes", "direction": [1, 0, 0], "damping": 0.02, "psd": [[1.0, 1.0], [100.0, 1.0]], "interpolation": "log_log", "max_modes": 10, "nodes": [2], "max_result_values": 50000000} — computes 1σ and 3σ RMS relative displacement and von Mises stress of a solved frequency step under a one-sided base-acceleration PSD by modal superposition with cross-modal correlation (Miles 1954; Crandall & Mark 1963; Segalman et al. 2000). `direction` is the base-excitation vector (normalized); `damping` is the uniform critical damping ratio ζ ∈ (0, 1) (or `modal_damping` array per mode); `psd` is ascending `[frequency, spectral_density]` pairs in the session's display units or with explicit units (e.g. `"0.04 G²/Hz"`); `interpolation` is `"log_log"` (default) or `"linear"`; optional `nodes` returns per-node 1σ/3σ displacements and stresses (a shell node reports the surface, top or bottom, with the larger RMS von Mises stress; a model with beam elements is refused); `max_result_values` caps the modal stresses held (modes × surfaces × nodes × 6). A query: not journalled"#,
    form: Some(super::forms::SOLVE_PSD),
    kind: CommandKind::Session,
    effect: crate::Effect::Works,
    requires: &[Requirement::Result],
    run: run_psd,
};

fn largest_node(nodes: &[u32], values: &[f64]) -> Option<Value> {
    nodes
        .iter()
        .copied()
        .zip(values.iter().copied())
        .filter(|(_, v)| v.is_finite())
        .max_by(|a, b| a.1.total_cmp(&b.1).then_with(|| b.0.cmp(&a.0)))
        .map(|(node, value)| json!({"node": node, "value": value}))
}

fn run_psd(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let direction: [f64; 3] = req(p, "direction")?;
    let table: Vec<[f64; 2]> = req(p, "psd")?;
    let uniform_damping = opt::<f64>(p, "damping")?;
    let modal_damping = opt::<Vec<f64>>(p, "modal_damping")?;
    let damping = match (uniform_damping, modal_damping) {
        (Some(_), Some(_)) => {
            return Err(EngineError::invalid("damping", "give either `damping` or `modal_damping`, not both"));
        }
        (Some(z), None) => PsdDamping::Uniform(z),
        (None, Some(zs)) => PsdDamping::PerMode(zs),
        (None, None) => {
            return Err(EngineError::invalid("damping", "missing `damping` (uniform ζ) or `modal_damping`"));
        }
    };
    let interpolation = opt::<PsdInterpolation>(p, "interpolation")?.unwrap_or_default();
    let max_modes = opt::<usize>(p, "max_modes")?;
    let requested_nodes = match p.get("nodes") {
        None | Some(Value::Null) => Vec::new(),
        Some(_) => labels(p, "nodes", 10_000)?,
    };

    let step = step_for(s, p, Want::Modes)?;
    let result = current_result(s, &step)?;
    let Kind::Frequency(freq) = result.kind() else {
        return Err(EngineError::invalid(
            "step",
            format!("step `{step}` is not a frequency step: random vibration PSD requires a solved frequency step"),
        ));
    };

    let input = PsdInput { direction, damping, table, interpolation, max_modes };
    let limits = super::solve::limits(p)?;
    let out = solve_psd(&s.model, freq, &input, &limits)?;

    let mut probed = Vec::with_capacity(requested_nodes.len());
    for label in requested_nodes {
        let idx = out.nodes.binary_search(&label).map_err(|_| EngineError::invalid("nodes", format!("node {label} is not in step `{step}`")))?;
        probed.push(json!({
            "node": label,
            "displacement_1sigma": out.displacement_1sigma.get(idx).copied().unwrap_or([0.0; 3]),
            "displacement_3sigma": out.displacement_3sigma.get(idx).copied().unwrap_or([0.0; 3]),
            "displacement_mag_1sigma": out.displacement_mag_1sigma.get(idx).copied().unwrap_or(0.0),
            "displacement_mag_3sigma": out.displacement_mag_3sigma.get(idx).copied().unwrap_or(0.0),
            "stress_1sigma": out.stress_1sigma.get(idx).copied().unwrap_or([0.0; 6]),
            "stress_3sigma": out.stress_3sigma.get(idx).copied().unwrap_or([0.0; 6]),
            "von_mises_1sigma": out.von_mises_1sigma.get(idx).copied().unwrap_or(0.0),
            "von_mises_3sigma": out.von_mises_3sigma.get(idx).copied().unwrap_or(0.0),
        }));
    }

    Ok(json!({
        "step": out.step,
        "direction": out.direction,
        "modes_used": out.modes_used,
        "input_rms_acceleration": out.input_rms_acceleration,
        "max_displacement_1sigma": largest_node(&out.nodes, &out.displacement_mag_1sigma),
        "max_displacement_3sigma": largest_node(&out.nodes, &out.displacement_mag_3sigma),
        "max_von_mises_1sigma": largest_node(&out.nodes, &out.von_mises_1sigma),
        "max_von_mises_3sigma": largest_node(&out.nodes, &out.von_mises_3sigma),
        "nodes": probed,
        "warnings": out.warnings,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sdof_session() -> Session {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 1, "xyz": [0.0, 0.0, 0.0]})).unwrap();
        s.execute("mesh.node.add", &json!({"label": 2, "xyz": [1.0, 0.0, 0.0]})).unwrap();
        s.execute("model.set.create", &json!({"name": "base", "nodes": [1]})).unwrap();
        s.execute("model.set.create", &json!({"name": "mass", "nodes": [2]})).unwrap();
        s.execute("model.mass.create", &json!({"name": "m", "target": {"set": "mass"}, "mass": 2.5})).unwrap();
        s.execute(
            "model.spring.create",
            &json!({"name": "kx", "type": "spring", "first": {"set": "base"}, "second": {"set": "mass"}, "direction": {"dof": 1}, "stiffness": 10000.0}),
        )
        .unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "fix", "type": "fixed", "target": {"set": "base"}})).unwrap();
        s.execute(
            "model.boundary_condition.create",
            &json!({"name": "guide", "type": "displacement", "target": {"set": "mass"}, "values": [null, 0.0, 0.0, null, null, null]}),
        )
        .unwrap();
        s.execute(
            "model.step.create",
            &json!({"name": "Modes", "procedure": {"type": "frequency", "modes": 1}, "boundary_conditions": ["fix", "guide"], "loads": []}),
        )
        .unwrap();
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        s
    }

    #[test]
    fn solve_psd_matches_miles_equation_and_reports_3sigma() {
        let mut s = sdof_session();
        let zeta = 0.02;
        let s0 = 4.0;
        let fn_exact = (10_000.0_f64 / 2.5).sqrt() / (2.0 * std::f64::consts::PI);
        let omega_n = 2.0 * std::f64::consts::PI * fn_exact;
        let miles = (std::f64::consts::PI * fn_exact * s0 / (4.0 * zeta * omega_n.powi(4))).sqrt();

        let r = s
            .execute(
                "solve.psd",
                &json!({
                    "step": "Modes",
                    "direction": [1.0, 0.0, 0.0],
                    "damping": zeta,
                    "psd": [[0.01, s0], [200.0, s0]],
                    "nodes": [2]
                }),
            )
            .unwrap();
        let x1 = r["max_displacement_1sigma"]["value"].as_f64().unwrap();
        let x3 = r["max_displacement_3sigma"]["value"].as_f64().unwrap();
        assert!((x1 - miles).abs() / miles < 1e-3, "ours {x1} vs Miles {miles}");
        assert!((x3 - 3.0 * x1).abs() < 1e-12 * x3);
        assert_eq!(r["nodes"][0]["node"], 2);
        assert!((r["nodes"][0]["displacement_1sigma"][0].as_f64().unwrap() - x1).abs() < 1e-15);

        // Same PSD passed in G²/Hz via the unit system must match identically.
        let g0 = fieldcraft_model::units::STANDARD_GRAVITY;
        let g_str = format!("{} G²/Hz", s0 / (g0 * g0));
        let rg = s
            .execute(
                "solve.psd",
                &json!({
                    "step": "Modes",
                    "direction": [1.0, 0.0, 0.0],
                    "damping": zeta,
                    "psd": [[0.01, g_str], [200.0, g_str]],
                    "nodes": [2]
                }),
            )
            .unwrap();
        let xg = rg["max_displacement_1sigma"]["value"].as_f64().unwrap();
        assert!((xg - x1).abs() < 1e-12 * x1, "G²/Hz {xg} vs SI {x1}");
    }

    #[test]
    fn hostile_psd_params_never_panic() {
        let mut s = sdof_session();
        for bad in [
            json!({}),
            json!({"direction": [0, 0, 0], "damping": 0.02, "psd": [[1, 1], [10, 1]]}),
            json!({"direction": [1, 0, 0], "damping": 0.0, "psd": [[1, 1], [10, 1]]}),
            json!({"direction": [1, 0, 0], "damping": 1.0, "psd": [[1, 1], [10, 1]]}),
            json!({"direction": [1, 0, 0], "damping": -0.05, "psd": [[1, 1], [10, 1]]}),
            json!({"direction": [1, 0, 0], "damping": 0.02, "psd": [[10, 1]]}),
            json!({"direction": [1, 0, 0], "damping": 0.02, "psd": [[10, 1], [5, 1]]}),
            json!({"direction": [1, 0, 0], "damping": 0.02, "psd": [[1, -1], [10, 1]]}),
            json!({"direction": [1, 0, 0], "damping": 0.02, "psd": [[1, 1], [10, 1]], "nodes": [9999]}),
            json!({"direction": [1, 0, 0], "damping": 0.02, "modal_damping": [0.02], "psd": [[1, 1], [10, 1]]}),
            json!({"direction": [1, 0, 0], "damping": 0.02, "psd": [[1, "1 Pa"], [10, "1 Pa"]]}),
            json!({"direction": [1, 0, 0], "damping": 0.02, "psd": [[1, 1], [10, 1]], "max_dofs": 0}),
        ] {
            assert!(s.execute("solve.psd", &bad).is_err(), "expected error for {bad}");
        }
    }
}
