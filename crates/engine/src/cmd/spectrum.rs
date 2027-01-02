//! `solve.spectrum`: the peak response to a base motion given by its response spectrum, by modal
//! combination over a solved frequency step ([`fieldcraft_solver::spectrum`]).

use fieldcraft_solver::{Combination, SpectrumInput, solve_spectrum};
use serde_json::{Value, json};

use super::path::current_result;
use super::psd::{damping, largest_node};
use super::results::{Want, step_for};
use super::{labels, opt, req};
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const SPECTRUM: CommandSpec = CommandSpec {
    id: "solve.spectrum",
    label: "Response Spectrum",
    params: r#"{"step": "Modes", "direction": [1, 0, 0], "damping": 0.05, "spectrum": [[1.0, "0.4 G"], [10.0, "1 G"], [33.0, "0.4 G"]], "combination": "cqc", "interpolation": "log_log", "max_modes": 10, "nodes": [2], "max_result_values": 50000000} — the peak response of a structure to an earthquake or a shock at its supports, given as the response spectrum of the motion, from the modes of a solved frequency step. `direction` is the base motion's (normalized); `spectrum` is ascending `[frequency, acceleration]` pairs in the session's display units or with explicit units, for the damping of the structure, whose first and last values hold beyond it; `damping` is the modes' damping ratio ζ ∈ (0, 1) (or `modal_damping`, one per mode); `combination` is `"cqc"` (default, with the correlation of close modes: Wilson, Der Kiureghian & Bayo 1981) or `"srss"`; `interpolation` is `"log_log"` (default) or `"linear"`. Replies the largest displacement relative to the base and the largest von Mises stress with their nodes, the base force along the direction, the part of the mass the modes move (with a warning below 90 %, and one for a spectrum too weak to feel, which may lack its unit), each mode's part, and for each of the optional `nodes` its displacements and stresses (a shell node has the surface with the larger von Mises stress; a model with beam elements has no stresses). Peak values have no sign. `max_result_values` caps the modal stresses held (modes × surfaces × nodes × 6). A query: not journalled"#,
    form: Some(super::forms::SOLVE_SPECTRUM),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: run_spectrum,
};

fn run_spectrum(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let input = SpectrumInput {
        direction: req(p, "direction")?,
        damping: damping(p)?,
        table: req(p, "spectrum")?,
        interpolation: opt(p, "interpolation")?.unwrap_or_default(),
        combination: opt::<Combination>(p, "combination")?.unwrap_or_default(),
        max_modes: opt(p, "max_modes")?,
    };
    let requested = match p.get("nodes") {
        None | Some(Value::Null) => Vec::new(),
        Some(_) => labels(p, "nodes", 10_000)?,
    };
    let step = step_for(s, p, Want::Frequency)?;
    let result = current_result(s, &step)?;
    let Kind::Frequency(freq) = result.kind() else {
        return Err(EngineError::invalid("step", format!("step `{step}` is not a frequency step: a response spectrum needs a solved one")));
    };
    let limits = super::solve::limits(s, p)?;
    let out = solve_spectrum(&s.model, freq, &input, &limits)?;

    let mut nodes = Vec::with_capacity(requested.len());
    for label in requested {
        let i = out.nodes.binary_search(&label).map_err(|_| EngineError::invalid("nodes", format!("node {label} is not in step `{step}`")))?;
        nodes.push(json!({
            "node": label,
            "displacement": out.displacement.get(i),
            "displacement_magnitude": out.magnitude.get(i),
            "stress": out.stress.as_ref().and_then(|s| s.get(i)),
            "von_mises": out.von_mises.as_ref().and_then(|v| v.get(i)),
        }));
    }
    let modes: Vec<Value> = out
        .modes
        .iter()
        .map(|m| {
            json!({
                "mode": m.mode,
                "frequency": m.frequency,
                "acceleration": m.acceleration,
                "effective_mass": m.effective_mass,
                "base_force": m.base_force,
            })
        })
        .collect();
    Ok(json!({
        "step": out.step,
        "direction": out.direction,
        "combination": input.combination,
        "max_displacement": largest_node(&out.nodes, &out.magnitude),
        "max_von_mises": out.von_mises.as_ref().and_then(|v| largest_node(&out.nodes, v)),
        "base_force": out.base_force,
        "mass_fraction": out.mass_fraction,
        "modes": modes,
        "nodes": nodes,
        "warnings": out.warnings,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cmd::psd::tests::sdof_session;

    /// One oscillator of 2.5 kg on 10 kN/m, whatever the combination: its peak is S_a/ω² = S_a m/k
    /// and its base force m S_a, with the spectrum in either unit.
    #[test]
    fn an_oscillator_peaks_at_its_spectral_displacement() {
        let mut s = sdof_session();
        let g = fieldcraft_model::units::STANDARD_GRAVITY;
        for (combination, value, sa) in [("cqc", json!(3.0), 3.0), ("srss", json!("0.5 G"), 0.5 * g)] {
            let p = json!({"step": "Modes", "direction": [2, 0, 0], "damping": 0.05, "spectrum": [[0.1, value], [100, value]],
                "combination": combination, "nodes": [1, 2]});
            let r = s.execute("solve.spectrum", &p).unwrap();
            let close = |got: &Value, want: f64| (got.as_f64().unwrap() - want).abs() <= 1e-9 * want;
            assert!(close(&r["max_displacement"]["value"], sa * 2.5 / 1e4) && r["max_displacement"]["node"] == 2, "{r}");
            assert!(close(&r["base_force"], 2.5 * sa) && close(&r["mass_fraction"], 1.0), "{r}");
            assert!(close(&r["modes"][0]["acceleration"], sa) && close(&r["modes"][0]["effective_mass"], 2.5), "{r}");
            assert_eq!(r["nodes"][0]["displacement"], json!([0.0, 0.0, 0.0]), "{r}");
            assert_eq!(r["warnings"], json!([]), "{r}");
        }
    }

    /// A spectrum meant in G and typed without its unit in a millimetre model is mm/s²: the reply asks.
    #[test]
    fn a_spectrum_without_its_unit_is_questioned() {
        let mut s = sdof_session();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        for (value, asks) in [(json!(0.4), true), (json!("0.4 G"), false), (json!("0.016 m/s²"), false), (json!("0.014 m/s²"), true)] {
            let p = json!({"step": "Modes", "direction": [1, 0, 0], "damping": 0.05, "spectrum": [[0.1, value], [100, value]]});
            let r = s.execute("solve.spectrum", &p).unwrap();
            let asked = r["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().contains("give them that unit"));
            assert_eq!(asked, asks, "{value}: {r}");
        }
    }

    #[test]
    fn hostile_spectrum_params_never_panic() {
        let mut s = sdof_session();
        let good = json!({"direction": [1, 0, 0], "damping": 0.05, "spectrum": [[1, 1], [10, 1]]});
        s.execute("solve.spectrum", &good).unwrap();
        for (key, value) in [
            ("direction", json!([0, 0, 0])),
            ("direction", Value::Null),
            ("damping", json!(0)),
            ("damping", json!(1)),
            ("damping", Value::Null),
            ("modal_damping", json!([0.02])),
            ("spectrum", Value::Null),
            ("spectrum", json!([[10, 1]])),
            ("spectrum", json!([[1, 1e160], [10, 1e160]])),
            ("spectrum", json!([[10, 1], [5, 1]])),
            ("spectrum", json!([[1, -1], [10, 1]])),
            ("spectrum", json!([[1, "1 Pa"], [10, "1 Pa"]])),
            ("combination", json!("abs")),
            ("interpolation", json!("cubic")),
            ("max_modes", json!(0)),
            ("nodes", json!([9999])),
            ("step", json!("Nope")),
            ("max_dofs", json!(0)),
        ] {
            let mut bad = good.clone();
            bad[key] = value;
            let e = s.execute("solve.spectrum", &bad).expect_err("an error");
            assert!(!matches!(e, EngineError::Internal { .. }), "{bad} panicked: {e}");
        }
    }

    /// A slow oscillator whose displacement squared overflows while its base force does not: refused, not
    /// reported as the largest of the nodes left.
    #[test]
    fn an_overflowing_displacement_is_refused() {
        let mut s = sdof_session();
        s.execute(
            "model.spring.edit",
            &json!({"name": "kx", "type": "spring", "first": {"set": "base"}, "second": {"set": "mass"}, "direction": {"dof": 1}, "stiffness": 1e-4}),
        )
        .unwrap();
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        let spectrum = |a: f64| json!({"direction": [1, 0, 0], "damping": 0.05, "spectrum": [[1e-4, a], [10, a]]});
        s.execute("solve.spectrum", &spectrum(1.0)).unwrap();
        let e = s.execute("solve.spectrum", &spectrum(1e151)).unwrap_err().to_string();
        assert!(e.contains("not finite"), "{e}");
    }
}
