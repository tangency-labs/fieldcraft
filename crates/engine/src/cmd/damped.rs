//! `solve.damped_modes`: the natural frequencies and damping ratios of a structure with its dashpots
//! and Rayleigh damping ([`fieldcraft_solver::damped`]).

use fieldcraft_model::Damping;
use fieldcraft_solver::{DampedInput, MassKind, solve_damped};
use serde_json::{Value, json};

use super::solve::{limits, threads, with_threads};
use super::{labels, opt};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

const DEFAULT_MODES: usize = 6;
/// Most nodes whose motion one reply gives.
const MAX_NODES: usize = 1000;

pub const DAMPED_MODES: CommandSpec = CommandSpec {
    id: "solve.damped_modes",
    label: "Damped Modes",
    params: r#"{"step": "Modes", "modes": 6, "alpha": 0.0, "beta": 0.0, "mass": "consistent|lumped", "nodes": [5], "max_dofs": 6000000, "max_factor_entries": 400000000, "max_iterations": 3000, "max_result_values": 50000000, "threads": 8} — the damped natural frequencies (complex eigenvalues) of the model on the supports of a frequency step, with its dashpots, its connectors' damping and Rayleigh damping `alpha` M + `beta` K. Replies with `modes`, lowest first: the damped `frequency` it swings at, `natural_frequency` |λ|/2π, the `damping` ratio ζ, the `decay_rate` of its amplitude e^(−rate·t), and for each of `nodes` its `amplitude` and `phase` (an angle, in the display system's unit) along X, Y and Z relative to the largest motion of the model (nodes out of step mean that the dashpots couple the undamped modes); `creeping`, the decay rates of the motions damped beyond critical, which do not swing; `rigid_body_motions`, those nothing resists, left out; `basis_change`, how far the first estimate on `basis` shapes was from the values given, which are refined on the whole matrices. Nothing is stored"#,
    form: Some(super::forms::SOLVE_DAMPED_MODES),
    kind: CommandKind::Session,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run: run_damped,
};

fn run_damped(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let step = opt::<String>(p, "step")?;
    let input = DampedInput {
        damping: Damping::rayleigh(opt(p, "alpha")?.unwrap_or(0.0), opt(p, "beta")?.unwrap_or(0.0)),
        modes: opt(p, "modes")?.unwrap_or(DEFAULT_MODES),
        mass: opt::<MassKind>(p, "mass")?.unwrap_or_default(),
    };
    let nodes = match p.get("nodes") {
        None | Some(Value::Null) => Vec::new(),
        Some(_) => labels(p, "nodes", MAX_NODES)?,
    };
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_damped(model, step.as_deref(), &input, &limits))?;
    let places = nodes
        .iter()
        .map(|n| {
            let at = r.labels.iter().position(|l| l == n);
            at.map(|i| (*n, i)).ok_or_else(|| EngineError::invalid("nodes", format!("node {n} does not move in step `{}`", r.step)))
        })
        .collect::<Result<Vec<_>>>()?;
    let modes: Vec<Value> = r
        .modes
        .iter()
        .enumerate()
        .map(|(i, m)| {
            let moved: Vec<Value> = places
                .iter()
                .map(|(node, at)| {
                    let polar = m.shape.get(*at).copied().unwrap_or_default().map(|z| fieldcraft_solver::harmonic::amplitude_and_phase(z.re, z.im));
                    json!({"node": node, "amplitude": polar.map(|a| a.0), "phase": polar.map(|a| a.1)})
                })
                .collect();
            json!({
                "mode": i + 1,
                "frequency": m.frequency,
                "natural_frequency": m.natural_frequency,
                "damping": m.damping,
                "decay_rate": m.decay_rate,
                "nodes": moved,
            })
        })
        .collect();
    Ok(json!({
        "step": r.step,
        "equations": r.equations,
        "modes": modes,
        "creeping": r.creeping,
        "rigid_body_motions": r.rigid,
        "basis": r.basis,
        "basis_change": r.basis_change,
        "warnings": r.warnings,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A mass of 2 kg on 800 N/m and 8 N·s/m along X: ω = 20 rad/s, ζ = 0.1.
    fn session(units: &str) -> Session {
        let mut s = Session::default();
        for (id, p) in [
            ("model.units", json!({"system": "m-kg-s-N-Pa"})),
            ("mesh.node.add", json!({"label": 7, "xyz": [0.0, 0.0, 0.0]})),
            ("model.set.create", json!({"name": "mass", "nodes": [7]})),
            ("model.mass.create", json!({"name": "m", "target": {"set": "mass"}, "mass": 2.0})),
            ("model.spring.create", json!({"name": "k", "type": "spring", "first": {"set": "mass"}, "direction": {"dof": 1}, "stiffness": 800.0})),
            ("model.spring.create", json!({"name": "c", "type": "dashpot", "first": {"set": "mass"}, "direction": {"dof": 1}, "coefficient": 8.0})),
            (
                "model.boundary_condition.create",
                json!({"name": "guide", "type": "displacement", "target": {"set": "mass"}, "values": [null, 0.0, 0.0, null, null, null]}),
            ),
            (
                "model.step.create",
                json!({"name": "Modes", "procedure": {"type": "frequency", "modes": 1}, "boundary_conditions": ["guide"], "loads": []}),
            ),
            ("model.units", json!({"system": units})),
        ] {
            s.execute(id, &p).unwrap_or_else(|e| panic!("{id}: {e}"));
        }
        s
    }

    #[test]
    fn damped_modes_reply_in_the_display_units() {
        // Per second, then per millisecond.
        for (units, per) in [("m-kg-s-N-Pa", 1.0), ("mm-kg-ms-kN-GPa", 1e-3)] {
            let mut s = session(units);
            let before = s.model.clone();
            let r = s.execute("solve.damped_modes", &json!({"modes": 1, "nodes": [7]})).unwrap();
            let mode = &r["modes"][0];
            let near = |v: &Value, want: f64| assert!((v.as_f64().unwrap() / want - 1.0).abs() < 1e-9, "{units}: {v} vs {want}");
            near(&mode["damping"], 0.1);
            near(&mode["decay_rate"], 2.0 * per);
            near(&mode["natural_frequency"], 20.0 / std::f64::consts::TAU * per);
            near(&mode["frequency"], 20.0 * 0.99_f64.sqrt() / std::f64::consts::TAU * per);
            assert_eq!(mode["nodes"][0]["node"], json!(7));
            near(&mode["nodes"][0]["amplitude"][0], 1.0);
            assert_eq!(s.model, before);
            // α of 4 a second adds α/2ω = 0.1.
            let r = s.execute("solve.damped_modes", &json!({"modes": 1, "alpha": 4.0 * per})).unwrap();
            near(&r["modes"][0]["damping"], 0.2);
        }
    }

    #[test]
    fn hostile_params_are_errors() {
        let mut s = session("m-kg-s-N-Pa");
        for (key, bad) in [
            ("modes", json!(0)),
            ("modes", json!(1_000_000)),
            ("alpha", json!(-1.0)),
            ("beta", json!("x")),
            ("nodes", json!([8])),
            ("nodes", json!("all")),
            ("step", json!("none")),
            ("mass", json!("heavy")),
        ] {
            let mut p = json!({"modes": 1});
            p[key] = bad.clone();
            assert!(s.execute("solve.damped_modes", &p).is_err(), "{key}: {bad}");
        }
    }
}
