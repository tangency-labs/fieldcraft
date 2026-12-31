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
    params: r#"{"step": "Modes", "direction": [1, 0, 0], "damping": 0.02, "psd": [[1.0, 1.0], [100.0, 1.0]], "interpolation": "log_log", "max_modes": 10, "nodes": [2], "max_result_values": 50000000} — computes 1σ and 3σ RMS relative displacement and von Mises stress of a solved frequency step under a one-sided base-acceleration PSD by modal superposition with cross-modal correlation (Miles 1954; Crandall & Mark 1963; Segalman et al. 2000). `direction` is the base-excitation vector (normalized); `damping` is the uniform critical damping ratio ζ ∈ (0, 1) (or `modal_damping` array per mode); `psd` is ascending `[frequency, spectral_density]` pairs in the session's display units or with explicit units (e.g. `"0.04 G²/Hz"`), zero outside its frequencies (a warning says when it starts above a mode that counts, or is too weak to be felt, as without its unit); `input_rms_acceleration` and, in g, `input_rms_g` are its RMS; `interpolation` is `"log_log"` (default) or `"linear"`; optional `nodes` returns per-node 1σ/3σ displacements and stresses (a shell node reports the surface, top or bottom, with the larger RMS von Mises stress; with beam elements in the model, every stress of the reply is null, at the other elements' nodes too, and a warning says why); `max_result_values` caps the modal stresses held (modes × surfaces × nodes × 6). A query: not journalled"#,
    form: Some(super::forms::SOLVE_PSD),
    kind: CommandKind::Session,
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
    let limits = super::solve::limits(s, p)?;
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
            "stress_1sigma": out.stress_1sigma.get(idx),
            "stress_3sigma": out.stress_3sigma.get(idx),
            "von_mises_1sigma": out.von_mises_1sigma.get(idx),
            "von_mises_3sigma": out.von_mises_3sigma.get(idx),
        }));
    }

    Ok(json!({
        "step": out.step,
        "direction": out.direction,
        "modes_used": out.modes_used,
        "input_rms_acceleration": out.input_rms_acceleration,
        "input_rms_g": out.input_rms_acceleration / fieldcraft_model::units::STANDARD_GRAVITY,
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
        assert!((r["input_rms_g"].as_f64().unwrap() * g0 / r["input_rms_acceleration"].as_f64().unwrap() - 1.0).abs() < 1e-14);
        assert_eq!(r["warnings"], json!([]));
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

    /// In millimetres a table typed without its unit, and one that starts above the only mode
    /// (10.07 Hz), give far too little and say so.
    #[test]
    fn a_table_read_far_too_small_is_said() {
        let mut s = sdof_session();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let mut solve = |table: Value| {
            let r = s.execute("solve.psd", &json!({"step": "Modes", "direction": [1, 0, 0], "damping": 0.02, "psd": table})).unwrap();
            (r["max_displacement_1sigma"]["value"].as_f64().unwrap(), r["warnings"].clone())
        };
        let (right, none) = solve(json!([[5, "0.04 G²/Hz"], [500, "0.04 G²/Hz"]]));
        assert_eq!(none, json!([]));
        let (bare, said) = solve(json!([[5, 0.04], [500, 0.04]]));
        assert!(bare < 2e-4 * right && said.as_array().unwrap().len() == 1 && said.to_string().contains("give them that unit"), "{said}");
        let (high, said) = solve(json!([[20, "0.04 G²/Hz"], [500, "0.04 G²/Hz"]]));
        assert!(
            high < 0.1 * right && said.as_array().unwrap().len() == 1 && said.to_string().contains("starts at 20.000 Hz"),
            "{high} {right} {said}"
        );
    }

    /// A massless Euler–Bernoulli cantilever with a mass `m` at its tip is one degree of freedom
    /// of stiffness `k = 3 E I / L³`, `I = π r⁴ / 4`: under white noise `S_0` its tip has Miles'
    /// `x_rms = sqrt(π f_n S_0 / (4 ζ (2π f_n)⁴))`, and mid-span, on the static shape
    /// `(3 (x/L)² − (x/L)³) / 2`, has 5/16 of it.
    #[test]
    fn solve_psd_gives_a_beam_model_its_displacements() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        for (label, x) in [(1, 0.0), (2, 0.5), (3, 1.0)] {
            s.execute("mesh.node.add", &json!({"label": label, "xyz": [x, 0.0, 0.0]})).unwrap();
        }
        for (label, nodes) in [(1, [1, 2]), (2, [2, 3])] {
            s.execute("mesh.element.add", &json!({"label": label, "kind": "beam2", "nodes": nodes})).unwrap();
        }
        s.execute("model.set.create", &json!({"name": "all", "elements": [1, 2]})).unwrap();
        s.execute("model.set.create", &json!({"name": "root", "nodes": [1]})).unwrap();
        s.execute("model.set.create", &json!({"name": "tip", "nodes": [3]})).unwrap();
        // The density a frequency step needs, small enough to leave the beam massless.
        s.execute(
            "model.material.create",
            &json!({"name": "steel", "elastic": {"type": "isotropic", "young": 2e11, "poisson": 0.3}, "density": 1e-3}),
        )
        .unwrap();
        s.execute(
            "model.section.create",
            &json!({"name": "rod", "set": "all", "material": "steel", "kind": {"type": "beam", "profile": {"type": "circle", "radius": 0.01}, "orientation": [0, 0, 1]}, "formulation": {"beam_theory": "euler_bernoulli"}}),
        )
        .unwrap();
        s.execute("model.mass.create", &json!({"name": "m", "target": {"set": "tip"}, "mass": 2.5})).unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "fix", "type": "fixed", "target": {"set": "root"}})).unwrap();
        s.execute(
            "model.boundary_condition.create",
            &json!({"name": "plane", "type": "displacement", "target": {"set": "tip"}, "values": [null, null, 0.0, null, null, null]}),
        )
        .unwrap();
        s.execute(
            "model.step.create",
            &json!({"name": "Modes", "procedure": {"type": "frequency", "modes": 1}, "boundary_conditions": ["fix", "plane"], "loads": []}),
        )
        .unwrap();
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();

        let (zeta, s0) = (0.02, 4.0);
        let inertia = std::f64::consts::PI * 0.01_f64.powi(4) / 4.0;
        let omega_n = (3.0 * 2e11 * inertia / 2.5).sqrt();
        let fn_exact = omega_n / (2.0 * std::f64::consts::PI);
        let miles = (std::f64::consts::PI * fn_exact * s0 / (4.0 * zeta * omega_n.powi(4))).sqrt();
        let r = s
            .execute(
                "solve.psd",
                &json!({"step": "Modes", "direction": [0, 1, 0], "damping": zeta, "psd": [[0.01, s0], [200.0, s0]], "nodes": [2, 3]}),
            )
            .unwrap();
        let at = |k: usize| r["nodes"][k]["displacement_1sigma"][1].as_f64().unwrap();
        let (mid, tip) = (at(0), at(1));
        assert!((tip - miles).abs() / miles < 1e-3, "ours {tip} vs Miles {miles}");
        assert!((mid / tip - 5.0 / 16.0).abs() < 1e-6, "mid-span over tip {}", mid / tip);
        for k in [0, 1] {
            for key in ["stress_1sigma", "stress_3sigma", "von_mises_1sigma", "von_mises_3sigma"] {
                assert!(r["nodes"][k][key].is_null(), "nodes[{k}].{key}: {r}");
            }
        }
        assert_eq!(r["max_displacement_1sigma"]["node"], 3);
        assert!((r["max_displacement_1sigma"]["value"].as_f64().unwrap() - tip).abs() < 1e-9 * tip, "{r}");
        assert!((r["max_displacement_3sigma"]["value"].as_f64().unwrap() - 3.0 * tip).abs() < 1e-9 * tip, "{r}");
        assert!(r["max_von_mises_1sigma"].is_null() && r["max_von_mises_3sigma"].is_null(), "{r}");
        let warnings = r["warnings"].to_string();
        assert!(warnings.contains("no stresses, at any node") && warnings.contains("element 1"), "{r}");
    }

    /// A plate with a beam stiffener gets RMS displacements at every node (in display units) and
    /// `null` stresses everywhere — at the shell-only node too — with a warning naming the beam.
    #[test]
    fn solve_psd_mixed_shell_and_beam_omits_every_stress() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        for (label, xyz) in [(1, [0.0, 0.0, 0.0]), (2, [1000.0, 0.0, 0.0]), (3, [1000.0, 1000.0, 0.0]), (4, [0.0, 1000.0, 0.0])] {
            s.execute("mesh.node.add", &json!({"label": label, "xyz": xyz})).unwrap();
        }
        s.execute("mesh.element.add", &json!({"label": 1, "kind": "quad4", "nodes": [1, 2, 3, 4]})).unwrap();
        s.execute("mesh.element.add", &json!({"label": 2, "kind": "beam2", "nodes": [1, 2]})).unwrap();
        s.execute("model.set.create", &json!({"name": "plate", "elements": [1]})).unwrap();
        s.execute("model.set.create", &json!({"name": "stiffener", "elements": [2]})).unwrap();
        s.execute("model.set.create", &json!({"name": "root", "nodes": [1, 4]})).unwrap();
        s.execute(
            "model.material.create",
            &json!({"name": "Al", "elastic": {"type": "isotropic", "young": 70_000.0, "poisson": 0.33}, "density": 2.7e-9}),
        )
        .unwrap();
        s.execute(
            "model.section.create",
            &json!({"name": "plate", "set": "plate", "material": "Al", "kind": {"type": "shell", "thickness": 20.0, "offset": 0.0, "points": 5}}),
        )
        .unwrap();
        s.execute(
            "model.section.create",
            &json!({"name": "stiffener", "set": "stiffener", "material": "Al", "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 20.0, "height": 40.0}, "orientation": [0, 1, 0]}}),
        )
        .unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "fix", "type": "fixed", "target": {"set": "root"}})).unwrap();
        s.execute(
            "model.step.create",
            &json!({"name": "Modes", "procedure": {"type": "frequency", "modes": 4}, "boundary_conditions": ["fix"], "loads": []}),
        )
        .unwrap();
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();

        let r = s
            .execute(
                "solve.psd",
                &json!({"step": "Modes", "direction": [0, 0, 1], "damping": 0.02, "psd": [[1.0, "0.04 G²/Hz"], [5000.0, "0.04 G²/Hz"]], "nodes": [2, 3]}),
            )
            .unwrap();
        for k in [0, 1] {
            let uz = r["nodes"][k]["displacement_1sigma"][2].as_f64().unwrap();
            assert!(uz > 0.0 && uz.is_finite(), "nodes[{k}] uz={uz}: {r}");
            for key in ["stress_1sigma", "stress_3sigma", "von_mises_1sigma", "von_mises_3sigma"] {
                assert!(r["nodes"][k][key].is_null(), "nodes[{k}].{key}: {r}");
            }
        }
        assert!(r["max_displacement_1sigma"]["value"].as_f64().unwrap() > 0.0, "{r}");
        assert!(r["max_von_mises_1sigma"].is_null() && r["max_von_mises_3sigma"].is_null(), "{r}");
        assert_eq!(r["units"]["length"], "mm", "{r}");
        assert!(r["units"].get("stress").is_none(), "{r}");
        let warnings = r["warnings"].to_string();
        assert!(warnings.contains("no stresses, at any node") && warnings.contains("element 2"), "{r}");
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
