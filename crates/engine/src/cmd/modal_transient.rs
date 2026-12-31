//! `solve.modal_transient`: the time history of a linear structure under loads and base
//! acceleration by modal superposition over a solved frequency step
//! ([`fieldcraft_solver::modal_transient`]).

use std::collections::BTreeSet;

use fieldcraft_solver::modal_transient::MAX_HISTORY_NODES;
use fieldcraft_solver::{BaseMotion, ModalTransientInput, PsdDamping, solve_modal_transient};
use serde_json::{Value, json};

use super::path::current_result;
use super::results::{Want, step_for};
use super::{labels, opt, req};
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const MODAL_TRANSIENT: CommandSpec = CommandSpec {
    id: "solve.modal_transient",
    label: "Modal Transient Response",
    params: r#"{"step": "Modes", "loads": ["push"], "base_acceleration": [0, 0, 10], "base_amplitude": "quake", "duration": 2.0, "increment": 0.001, "damping": 0.02, "max_modes": 20, "nodes": [11]} — the transient response, from rest, of a solved frequency step's structure to `loads` of the model, a `base_acceleration` of its supports, or both, by modal superposition. Each load follows its amplitude, the base acceleration the amplitude `base_amplitude`, and either is constant from t = 0 without one. `damping` is the critical damping ratio ζ in [0, 1) of every mode (0 when left out), or `modal_damping` lists one per mode. The step is exact for an excitation that is linear over each `increment` (Nigam & Jennings 1969), which is shortened to fill the `duration` with whole ones (at most 100000). Replies with the largest displacement over the nodes and times, relative to the base; with a base acceleration, the part of the mass the modes carry along it; and for up to 100 `nodes` their largest displacement and the histories, over `times`, of their relative displacement and velocity and absolute acceleration. Temperature loads are refused. A query: not journalled"#,
    form: Some(super::forms::SOLVE_MODAL_TRANSIENT),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run,
};

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let loads: BTreeSet<String> = opt(p, "loads")?.unwrap_or_default();
    let amplitude: Option<String> = opt(p, "base_amplitude")?;
    let base = match opt::<[f64; 3]>(p, "base_acceleration")? {
        Some(acceleration) => Some(BaseMotion { acceleration, amplitude }),
        None if amplitude.is_some() => {
            return Err(EngineError::invalid("base_acceleration", "`base_amplitude` scales a `base_acceleration`: give one"));
        }
        None => None,
    };
    let damping = match (opt::<f64>(p, "damping")?, opt::<Vec<f64>>(p, "modal_damping")?) {
        (Some(_), Some(_)) => return Err(EngineError::invalid("damping", "give either `damping` or `modal_damping`, not both")),
        (z, None) => PsdDamping::Uniform(z.unwrap_or(0.0)),
        (None, Some(zs)) => PsdDamping::PerMode(zs),
    };
    let nodes = match p.get("nodes") {
        None | Some(Value::Null) => Vec::new(),
        Some(_) => labels(p, "nodes", MAX_HISTORY_NODES)?,
    };
    let input = ModalTransientInput {
        loads,
        base,
        damping,
        duration: req(p, "duration")?,
        increment: req(p, "increment")?,
        max_modes: opt(p, "max_modes")?,
        nodes,
    };

    let step = step_for(s, p, Want::Frequency)?;
    let result = current_result(s, &step)?;
    let Kind::Frequency(freq) = result.kind() else {
        return Err(EngineError::invalid("step", format!("step `{step}` is not a frequency step: a modal transient response needs a solved one")));
    };
    let limits = super::solve::limits(s, p)?;
    let out = solve_modal_transient(&s.model, freq, &input, &limits)?;

    let peak = |i: usize| {
        json!({
            "node": out.nodes.get(i),
            "value": out.peak_displacement.get(i),
            "time": out.peak_time.get(i),
        })
    };
    // The largest over the nodes, the first of equal ones.
    let mut largest = 0;
    for (i, v) in out.peak_displacement.iter().enumerate() {
        if out.peak_displacement.get(largest).is_some_and(|best| v > best) {
            largest = i;
        }
    }
    let histories: Vec<Value> = out
        .histories
        .iter()
        .map(|h| {
            json!({
                "node": h.node,
                "peak": out.nodes.binary_search(&h.node).ok().map(peak),
                "displacement": h.displacement,
                "velocity": h.velocity,
                "acceleration": h.acceleration,
            })
        })
        .collect();
    let times = if histories.is_empty() { Value::Null } else { json!(out.times) };
    Ok(json!({
        "step": out.step,
        "modes_used": out.modes_used,
        "increment": out.increment,
        "increments": out.times.len().saturating_sub(1),
        "max_displacement": peak(largest),
        "effective_mass_fraction": out.effective_mass_fraction,
        "times": times,
        "nodes": histories,
        "warnings": out.warnings,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A mass of 2.5 kg on a spring of 10 kN/m along X, its modes solved, with a load of 50 N.
    fn oscillator() -> Session {
        let mut s = Session::default();
        for (command, params) in [
            ("model.units", json!({"system": "m-kg-s-N-Pa"})),
            ("mesh.node.add", json!({"label": 1, "xyz": [0.0, 0.0, 0.0]})),
            ("mesh.node.add", json!({"label": 2, "xyz": [1.0, 0.0, 0.0]})),
            ("model.set.create", json!({"name": "base", "nodes": [1]})),
            ("model.set.create", json!({"name": "mass", "nodes": [2]})),
            ("model.mass.create", json!({"name": "m", "target": {"set": "mass"}, "mass": 2.5})),
            (
                "model.spring.create",
                json!({"name": "kx", "type": "spring", "first": {"set": "base"}, "second": {"set": "mass"}, "direction": {"dof": 1}, "stiffness": 10000.0}),
            ),
            ("model.boundary_condition.create", json!({"name": "fix", "type": "fixed", "target": {"set": "base"}})),
            (
                "model.boundary_condition.create",
                json!({"name": "guide", "type": "displacement", "target": {"set": "mass"}, "values": [null, 0.0, 0.0, null, null, null]}),
            ),
            ("model.load.create", json!({"name": "push", "type": "force", "target": {"set": "mass"}, "vector": [50.0, 0.0, 0.0]})),
            (
                "model.step.create",
                json!({"name": "Modes", "procedure": {"type": "frequency", "modes": 1}, "boundary_conditions": ["fix", "guide"], "loads": []}),
            ),
            ("solve.frequency", json!({"step": "Modes"})),
        ] {
            s.execute(command, &params).unwrap_or_else(|e| panic!("{command}: {e}"));
        }
        s
    }

    fn component(v: &Value, i: usize, c: usize) -> f64 {
        v[i][c].as_f64().unwrap()
    }

    /// A suddenly applied force F moves an undamped oscillator by F/k (1 − cos ωt), twice the
    /// static F/k at its half period; a base that suddenly accelerates by a moves it by
    /// −m a/k (1 − cos ωt), its own acceleration then being a (1 − cos ωt).
    #[test]
    fn sudden_load_and_base_acceleration_follow_their_closed_forms() {
        let mut s = oscillator();
        let omega = 4000.0f64.sqrt();
        let half = std::f64::consts::PI / omega;
        let r = s
            .execute(
                "solve.modal_transient",
                &json!({"step": "Modes", "loads": ["push"], "duration": 2.0 * half, "increment": half / 20.0, "nodes": [2]}),
            )
            .unwrap();
        assert_eq!(r["increments"], 40, "{r}");
        let static_shift = 50.0 / 1e4;
        assert_eq!(r["max_displacement"]["node"], 2);
        assert!((r["max_displacement"]["value"].as_f64().unwrap() / (2.0 * static_shift) - 1.0).abs() < 1e-9, "{r}");
        assert!((r["max_displacement"]["time"].as_f64().unwrap() / half - 1.0).abs() < 1e-6, "{r}");
        for i in 0..=40 {
            let t = r["times"][i].as_f64().unwrap();
            let (sin, cos) = (omega * t).sin_cos();
            let h = &r["nodes"][0];
            assert!((component(&h["displacement"], i, 0) - static_shift * (1.0 - cos)).abs() < 1e-8 * static_shift, "t {t}");
            assert!((component(&h["velocity"], i, 0) - static_shift * omega * sin).abs() < 1e-8 * static_shift * omega, "t {t}");
            assert!((component(&h["acceleration"], i, 0) - 20.0 * cos).abs() < 1e-7 * 20.0, "t {t}");
        }

        let a = 3.0;
        let r = s
            .execute(
                "solve.modal_transient",
                &json!({"step": "Modes", "base_acceleration": [a, 0, 0], "duration": 2.0 * half, "increment": half / 20.0, "nodes": [2]}),
            )
            .unwrap();
        assert!((r["effective_mass_fraction"].as_f64().unwrap() - 1.0).abs() < 1e-9, "{r}");
        for i in 0..=40 {
            let rise = 1.0 - (omega * r["times"][i].as_f64().unwrap()).cos();
            let h = &r["nodes"][0];
            let shift = 2.5 * a / 1e4;
            assert!((component(&h["displacement"], i, 0) + shift * rise).abs() < 1e-8 * shift, "{i}");
            assert!((component(&h["acceleration"], i, 0) - a * rise).abs() < 1e-7 * a, "{i}");
        }
    }

    /// A load that rises over one whole period and then holds leaves an undamped oscillator at
    /// its static displacement, at rest; the amplitude's corner is on an increment.
    #[test]
    fn a_load_follows_its_amplitude() {
        let mut s = oscillator();
        let period = 2.0 * std::f64::consts::PI / 4000.0f64.sqrt();
        let points = json!([{"time": 0.0, "value": 0.0}, {"time": period, "value": 1.0}]);
        s.execute("model.amplitude.create", &json!({"name": "rise", "type": "tabular", "points": points})).unwrap();
        s.execute(
            "model.load.create",
            &json!({"name": "ramped", "type": "force", "target": {"set": "mass"}, "vector": [50.0, 0.0, 0.0], "amplitude": "rise"}),
        )
        .unwrap();
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        let (duration, increment) = (2.0 * period, period / 8.0);
        for (params, want) in [
            (json!({"step": "Modes", "loads": ["ramped"], "duration": duration, "increment": increment, "nodes": [2]}), 50.0 / 1e4),
            (
                json!({"step": "Modes", "base_acceleration": [2.0, 0.0, 0.0], "base_amplitude": "rise", "duration": duration, "increment": increment, "nodes": [2]}),
                -2.5 * 2.0 / 1e4,
            ),
        ] {
            let r = s.execute("solve.modal_transient", &params).unwrap();
            for i in 8..=16 {
                let u = component(&r["nodes"][0]["displacement"], i, 0);
                assert!((u / want - 1.0).abs() < 1e-8, "time {i}: {u} against {want}");
            }
        }
    }

    /// A fixed–free bar of wave speed c under a sudden tip force F has the tip displacement
    /// (FL/AE) Σ 8/(π²k²) (1 − cos(kπct/2L)) over the odd k. Forty linear elements
    /// give the first five modes' frequencies and shapes to order (kπ/2/40)², under 1 %.
    #[test]
    fn a_bar_struck_at_its_tip_rings_as_its_modes_say() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        for i in 0..=40 {
            s.execute("mesh.node.add", &json!({"label": i + 1, "xyz": [f64::from(i) / 40.0, 0.0, 0.0]})).unwrap();
        }
        for i in 1..=40 {
            s.execute("mesh.element.add", &json!({"label": i, "kind": "rod2", "nodes": [i, i + 1]})).unwrap();
        }
        let nodes: Vec<u32> = (1..=41).collect();
        let elements: Vec<u32> = (1..=40).collect();
        for (command, params) in [
            ("model.set.create", json!({"name": "bar", "elements": elements})),
            ("model.set.create", json!({"name": "line", "nodes": nodes})),
            ("model.set.create", json!({"name": "root", "nodes": [1]})),
            ("model.set.create", json!({"name": "tip", "nodes": [41]})),
            ("model.material.create", json!({"name": "m", "elastic": {"type": "isotropic", "young": 1e6, "poisson": 0.3}, "density": 1e4})),
            ("model.section.create", json!({"name": "rod", "set": "bar", "material": "m", "kind": {"type": "rod", "area": 1e-3}})),
            ("model.boundary_condition.create", json!({"name": "fix", "type": "fixed", "target": {"set": "root"}})),
            (
                "model.boundary_condition.create",
                json!({"name": "guide", "type": "displacement", "target": {"set": "line"}, "values": [null, 0.0, 0.0, null, null, null]}),
            ),
            ("model.load.create", json!({"name": "pull", "type": "force", "target": {"set": "tip"}, "vector": [1.0, 0.0, 0.0]})),
            (
                "model.step.create",
                json!({"name": "Modes", "procedure": {"type": "frequency", "modes": 5}, "boundary_conditions": ["fix", "guide"], "loads": []}),
            ),
            ("solve.frequency", json!({"step": "Modes"})),
        ] {
            s.execute(command, &params).unwrap_or_else(|e| panic!("{command}: {e}"));
        }
        // AE/L = 1000 N/m, c = 10 m/s: four passages of the wave.
        let r = s
            .execute("solve.modal_transient", &json!({"step": "Modes", "loads": ["pull"], "duration": 0.4, "increment": 0.005, "nodes": [41]}))
            .unwrap();
        let k = std::f64::consts::PI;
        for i in 0..=80 {
            let t = r["times"][i].as_f64().unwrap();
            let want: f64 =
                [1.0, 3.0, 5.0, 7.0, 9.0].iter().map(|n: &f64| 8.0 / (k * k * n * n) * (1.0 - (n * k * 10.0 * t / 2.0).cos())).sum::<f64>() / 1000.0;
            let got = component(&r["nodes"][0]["displacement"], i, 0);
            assert!((got - want).abs() < 1e-2 / 1000.0, "t {t}: {got} against {want}");
        }
        let r = s
            .execute("solve.modal_transient", &json!({"step": "Modes", "base_acceleration": [1, 0, 0], "duration": 0.4, "increment": 0.005}))
            .unwrap();
        // Σ 8/(π²k²) of the first five modes, 0.9596, of the mass of the whole bar; the frequency
        // step's total counts the part of the held node too.
        let fraction = r["effective_mass_fraction"].as_f64().unwrap();
        assert!((fraction - 0.9596).abs() < 5e-3, "{fraction}");
        assert!(r["times"].is_null());
    }

    #[test]
    fn hostile_modal_transient_params_never_panic() {
        let mut s = oscillator();
        let good = json!({"step": "Modes", "loads": ["push"], "duration": 0.1, "increment": 0.001, "nodes": [2]});
        s.execute("solve.modal_transient", &good).unwrap();
        for (key, bad) in [
            ("step", json!("none")),
            ("loads", json!([])),
            ("loads", json!(["absent"])),
            ("base_acceleration", json!([0, 0, 0])),
            ("base_amplitude", json!("absent")),
            ("duration", json!(0)),
            ("duration", json!(-1.0)),
            ("duration", json!(1e9)),
            ("increment", json!(0)),
            ("increment", json!(1e-300)),
            ("damping", json!(1.0)),
            ("damping", json!(-0.1)),
            ("modal_damping", json!([])),
            ("max_modes", json!(0)),
            ("nodes", json!([9999])),
            ("max_result_values", json!(10)),
        ] {
            let mut p = good.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.modal_transient", &p).is_err(), "expected an error for {key} = {bad}");
        }
        assert!(s.execute("solve.modal_transient", &json!({})).is_err());
    }
}
