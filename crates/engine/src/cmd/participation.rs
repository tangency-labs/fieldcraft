//! `results.mode_participation`: how much of the model's mass each mode of a solved frequency
//! step moves, ranked per direction, and how many modes reach a wanted share of it.

use fieldcraft_solver::FrequencyResult;
use serde_json::{Value, json};

use super::opt;
use super::results::{Want, step_for};
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const MODE_PARTICIPATION: CommandSpec = CommandSpec {
    id: "results.mode_participation",
    label: "Mode Participation",
    params: r#"{"step": "Modes", "direction"?: "x|y|z|rx|ry|rz" (default all six; rotations are about the centre of mass), "target"?: 90 (percent), "top"?: 5} — which modes of a solved frequency step move the model's mass. `directions` has per direction its name, `captured` (the effective mass of all the modes found, in percent of the model's mass, or of its inertia for a rotation) and `modes`, the `top` modes that move most of it, largest first: `mode`, `frequency` and `share` in percent. With `target`, `modes_needed` is the number of modes, counted from the lowest, that together reach that percentage; null when all of them fall short (more modes may reach it, but not in a direction the model cannot move in). A query: not journalled"#,
    form: Some(super::forms::RESULTS_MODE_PARTICIPATION),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::ModalResult],
    run: mode_participation,
};

/// The directions, in the order of [`FrequencyResult::mode_mass_fraction`].
const DIRECTIONS: [&str; 6] = ["x", "y", "z", "rx", "ry", "rz"];
/// Modes listed per direction when `top` is left out, and at most.
const TOP: usize = 5;
const MAX_TOP: usize = 1000;

/// The first of `cumulative` percentages to reach `target`, counted from 1.
fn needed(cumulative: impl Iterator<Item = f64>, target: f64) -> Option<usize> {
    cumulative.into_iter().position(|c| c >= target).map(|i| i + 1)
}

/// The indices of the `top` largest shares, largest first; equal ones keep their order.
fn ranked(shares: &[f64], top: usize) -> Vec<usize> {
    let mut order: Vec<usize> = (0..shares.len()).collect();
    order.sort_by(|a, b| shares.get(*b).copied().unwrap_or(0.0).total_cmp(&shares.get(*a).copied().unwrap_or(0.0)));
    order.truncate(top);
    order
}

fn direction(r: &FrequencyResult, d: usize, name: &str, target: Option<f64>, top: usize) -> Value {
    let at = |v: &[f64; 6]| v.get(d).copied().unwrap_or(0.0);
    let shares: Vec<f64> = r.modes.iter().map(|m| at(&r.mode_mass_fraction(m))).collect();
    let cumulative: Vec<f64> = r.cumulative_mass_fraction().iter().map(at).collect();
    let modes: Vec<Value> = ranked(&shares, top)
        .into_iter()
        .map(|i| json!({"mode": i + 1, "frequency": r.modes.get(i).map(|m| m.frequency), "share": shares.get(i)}))
        .collect();
    let mut reply = json!({"direction": name, "captured": cumulative.last().copied().unwrap_or(0.0), "modes": modes});
    if let Some(target) = target {
        reply["modes_needed"] = json!(needed(cumulative.into_iter(), target));
    }
    reply
}

fn mode_participation(s: &mut Session, p: &Value) -> Result<Value> {
    let step = step_for(s, p, Want::Frequency)?;
    let target = opt::<f64>(p, "target")?;
    if target.is_some_and(|t| !(t > 0.0 && t <= 100.0)) {
        return Err(EngineError::invalid("target", "must be a percentage above 0 and at most 100"));
    }
    let top = match opt::<usize>(p, "top")? {
        None => TOP,
        Some(n) if (1..=MAX_TOP).contains(&n) => n,
        Some(_) => return Err(EngineError::invalid("top", format!("must be from 1 to {MAX_TOP}"))),
    };
    let only = opt::<String>(p, "direction")?;
    if only.as_deref().is_some_and(|d| !DIRECTIONS.contains(&d)) {
        return Err(EngineError::invalid("direction", format!("use one of {}", DIRECTIONS.join(", "))));
    }
    let result = super::path::current_result(s, &step)?;
    let Kind::Frequency(r) = result.kind() else {
        return Err(EngineError::Params(format!("step `{step}` is not a frequency step; its modes move no mass")));
    };
    let directions: Vec<Value> = DIRECTIONS
        .iter()
        .enumerate()
        .filter(|(_, name)| only.as_deref().is_none_or(|o| o == **name))
        .map(|(d, name)| direction(r, d, name, target, top))
        .collect();
    let mut reply = json!({"step": step, "modes": r.modes.len(), "directions": directions});
    if let Some(target) = target {
        reply["target"] = json!(target);
    }
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn modes_are_ranked_and_counted() {
        assert_eq!(ranked(&[1.0, 60.0, 0.0, 60.0, 20.0], 3), [1, 3, 4], "equal shares keep their order");
        assert_eq!(ranked(&[], 3), Vec::<usize>::new());
        let cumulative = [1.0, 61.0, 61.0, 91.0];
        assert_eq!(needed(cumulative.into_iter(), 61.0), Some(2));
        assert_eq!(needed(cumulative.into_iter(), 90.0), Some(4));
        assert_eq!(needed(cumulative.into_iter(), 95.0), None);
    }

    /// The cantilever's `Modes` step: the shares agree with those solve.frequency replied, and the
    /// count of modes a target needs is the first whose cumulative share reaches it.
    #[test]
    fn a_frequency_step_reports_what_its_modes_move() {
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        let solved = s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        let journal = s.journal.len();
        let modes = solved["modes"].as_array().unwrap();
        let percent = |m: &Value, key: &str, d: usize| m[key][d].as_f64().unwrap();
        let captured = percent(modes.last().unwrap(), "cumulative_mass_fraction", 2);
        let r = s.execute("results.mode_participation", &json!({"step": "Modes", "direction": "z", "target": captured, "top": 1})).unwrap();
        let z = &r["directions"][0];
        assert_eq!((r["directions"].as_array().unwrap().len(), z["direction"].as_str()), (1, Some("z")), "{r}");
        assert_eq!(z["captured"].as_f64(), Some(captured), "{r}");
        let largest = modes.iter().map(|m| percent(m, "effective_mass_fraction", 2)).fold(0.0, f64::max);
        assert_eq!(z["modes"].as_array().unwrap().len(), 1, "{r}");
        assert_eq!(z["modes"][0]["share"].as_f64(), Some(largest), "{r}");
        let n = usize::try_from(z["modes_needed"].as_u64().unwrap()).unwrap();
        assert!(percent(&modes[n - 1], "cumulative_mass_fraction", 2) >= captured, "{r}");
        assert!(n == 1 || percent(&modes[n - 2], "cumulative_mass_fraction", 2) < captured, "{r}");

        let r = s.execute("results.mode_participation", &json!({"step": "Modes"})).unwrap();
        assert_eq!(r["directions"].as_array().unwrap().len(), 6, "{r}");
        assert!(r.get("target").is_none() && r["directions"][0].get("modes_needed").is_none(), "{r}");
        assert_eq!(s.journal.len(), journal, "a query");

        // Without `step`, a buckling result is passed over, though its name comes first.
        s.run_script(&json!([
            {"command": "model.section.edit", "params": {"name": "bar", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {}}},
            {"command": "model.load.create", "params": {"name": "compress", "type": "force", "target": {"set": "tip"}, "vector": [-1, 0, 0]}},
            {"command": "model.step.create", "params": {"name": "Buckle", "procedure": {"type": "buckle", "modes": 1}, "boundary_conditions": ["clamp"], "loads": ["compress"]}},
        ]))
        .unwrap();
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        s.execute("solve.buckle", &json!({"step": "Buckle"})).unwrap();
        s.execute("results.clear", &json!({})).unwrap();
        assert_eq!(s.execute("results.mode_participation", &json!({})).unwrap()["step"], "Modes");
        assert!(s.execute("results.mode_participation", &json!({"step": "Buckle"})).is_err());

        for (key, value) in [
            ("step", json!("Nope")),
            ("direction", json!("w")),
            ("target", json!(0)),
            ("target", json!(101)),
            ("target", json!("all")),
            ("top", json!(0)),
            ("top", json!(1e9)),
        ] {
            let mut p = json!({"step": "Modes"});
            p[key] = value;
            assert!(s.execute("results.mode_participation", &p).is_err(), "{p}");
        }
    }
}
