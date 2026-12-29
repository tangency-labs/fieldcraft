//! `results.difference`: one nodal field of two results on the same mesh, subtracted node by node:
//! two load cases, or two frames of one step.

use serde_json::{Value, json};

use super::path::{current_result, optional_index, pick};
use super::results::{Want, step_for};
use super::{labels, opt, req};
use crate::requirement::Requirement;
use crate::results::{Field, Kind, Pick, field_values};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

/// Most nodes one reply lists.
const MAX_NODES: usize = 10_000;

pub const DIFFERENCE: CommandSpec = CommandSpec {
    id: "results.difference",
    label: "Difference",
    params: r#"{"step": "Hot", "minus": "Cold", "field": "von_mises", "frame"?: 4, "minus_frame"?: 0 (stored field frames, as for results.path; default the final states), "nodes"?: [1, 2] or "set"?: "fillet" (nodes to list)} — a nodal field of `step` less the same field of `minus`, node by node: two load cases, or two frames of one step (`minus` the same step). Both are solved on the same mesh. `field` is a nodal field id as for results.contour (default `von_mises`), computed in each result and then subtracted, so a von Mises difference is not the von Mises stress of the difference. Mode shapes have no scale to subtract, and a contact status is a code: both are refused. Replies `min` and `max`, the smallest and largest difference (`node`, `difference`, and `value` and `minus`, the field in the two results), and with `nodes` or `set` the same for each of them. Null at a node where the field has no value in one of the results, or is infinite in it (`safety_factor` without stress); a field one of the results does not have is refused. Of equal differences the lowest node label is named. A query: not journalled"#,
    form: Some(super::forms::RESULTS_DIFFERENCE),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: difference,
};

/// Refuse a result with no scale of its own.
pub(super) fn scaled(name: &str, r: &StepResult) -> Result<()> {
    match r.kind() {
        Kind::Frequency(_) | Kind::Buckling(_) | Kind::Cavity(_) => {
            Err(EngineError::Params(format!("step `{name}` has mode shapes, whose size is arbitrary: they cannot be subtracted")))
        }
        _ => r.on_mesh("results.difference"),
    }
}

/// An error about the subtracted result, on the parameters that name it: `minus` and `minus_frame`.
fn of_minus(e: EngineError) -> EngineError {
    match e {
        EngineError::Param(mut problem) => {
            match problem.path.as_str() {
                "step" => problem.path = "minus".into(),
                "frame" => problem.path = "minus_frame".into(),
                _ => {}
            }
            EngineError::Param(problem)
        }
        e => e,
    }
}

/// The state of `r` that `frame` names, which must have `field`. A finite-volume step's fields are cell
/// values averaged at the nodes, so they subtract as any nodal field does.
fn state(s: &Session, r: &StepResult, field: Field, frame: Option<&Value>) -> Result<Pick> {
    let p = json!({"frame": frame});
    if !matches!(r.kind(), Kind::FluidFv(_)) {
        return pick(&s.model, r, field, &p);
    }
    if !Field::available(r).any(|f| f == field) {
        return Err(EngineError::invalid("field", "field is not available for this solved step"));
    }
    Ok(Pick { frame: optional_index(&p, "frame")?, mode: 1 })
}

/// The index whose difference `beats` every other; of equal ones, the first.
fn extreme(differences: &[f64], beats: fn(&f64, &f64) -> bool) -> Option<usize> {
    let mut best: Option<(usize, f64)> = None;
    for (i, d) in differences.iter().enumerate().filter(|(_, d)| d.is_finite()) {
        if best.is_none_or(|(_, b)| beats(d, &b)) {
            best = Some((i, *d));
        }
    }
    best.map(|(i, _)| i)
}

fn difference(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let step = step_for(s, p, Want::Any)?;
    let minus: String = req(p, "minus")?;
    let id = opt::<String>(p, "field")?;
    let field = Field::parse(id.as_deref().unwrap_or("von_mises"))
        .filter(|f| *f != Field::ContactStatus)
        .ok_or_else(|| EngineError::invalid("field", "use a nodal contour field id (not contact_status, which is a code)"))?;
    if s.latest_result(&minus).is_none() {
        return Err(EngineError::invalid("minus", format!("step `{minus}` has no result; solve it first")));
    }
    let (a, b) = (current_result(s, &step)?, current_result(s, &minus).map_err(of_minus)?);
    scaled(&step, &a)?;
    scaled(&minus, &b)?;
    if a.nodes() != b.nodes() {
        return Err(EngineError::invalid("minus", format!("step `{minus}` was solved on other nodes than step `{step}`")));
    }
    let of = |r: &StepResult, frame: &str| -> Result<Vec<f64>> {
        let chosen = state(s, r, field, p.get(frame))?;
        // Each in display units before the subtraction: a temperature scale's zero cancels.
        Ok(field_values(&s.model, r, field, chosen)?.into_iter().map(|v| field.shown(r, v, s.units())).collect())
    };
    let (first, second) = (of(&a, "frame")?, of(&b, "minus_frame").map_err(of_minus)?);
    let nodes = a.nodes();
    let differences: Vec<f64> = first.iter().zip(&second).map(|(x, y)| x - y).collect();

    // A value that is not a finite number is null: JSON has none.
    let entry = |i: usize| {
        let at = |v: &[f64]| v.get(i).copied();
        json!({"node": nodes.get(i), "difference": at(&differences), "value": at(&first), "minus": at(&second)})
    };
    let listed = match (p.get("nodes"), opt::<String>(p, "set")?) {
        (Some(_), Some(_)) => return Err(EngineError::invalid("set", "give `nodes` or `set`, not both")),
        (Some(_), None) => labels(p, "nodes", MAX_NODES)?,
        (None, Some(name)) => {
            let set = s.model.resolve_set(&name)?;
            if set.nodes.is_empty() || set.nodes.len() > MAX_NODES {
                return Err(EngineError::invalid("set", format!("set `{name}` has {} nodes; 1 to {MAX_NODES} can be listed", set.nodes.len())));
            }
            set.nodes
        }
        (None, None) => Vec::new(),
    };
    let mut reply = json!({
        "step": step,
        "minus": minus,
        "field": field.id(),
        "min": extreme(&differences, f64::lt).map(entry),
        "max": extreme(&differences, f64::gt).map(entry),
        "units": {"value": field.unit(&a, s.units())},
    });
    if !listed.is_empty() {
        let rows = listed.iter().map(|label| {
            let i = nodes.binary_search(label).map_err(|_| EngineError::invalid("nodes", format!("node {label} is not in the results")))?;
            Ok(entry(i))
        });
        reply["nodes"] = Value::Array(rows.collect::<Result<_>>()?);
    }
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The cantilever's bar (10 long, 1 × 1 section, E = 1000, ν = 0, along X) pulled by 3 (`Pull`)
    /// and pushed by 2 (`Press`) along its axis: σ = F / A and u(x) = F x / (E A) exactly.
    fn bar() -> Session {
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        for (step, load, force) in [("Pull", "pull", 3.0), ("Press", "press", -2.0)] {
            s.execute("model.load.create", &json!({"name": load, "type": "force", "target": {"set": "tip"}, "vector": [force, 0, 0]})).unwrap();
            let procedure = json!({"type": "static"});
            s.execute("model.step.create", &json!({"name": step, "procedure": procedure, "boundary_conditions": ["clamp"], "loads": [load]}))
                .unwrap();
        }
        for step in ["Pull", "Press"] {
            s.execute("solve.static", &json!({"step": step})).unwrap();
        }
        s
    }

    fn near(v: &Value, want: f64) {
        assert!((v.as_f64().unwrap() - want).abs() <= 1e-9, "{v} against {want}");
    }

    /// σ differs by (3 − (−2)) / A = 5 everywhere, von Mises by |3| − |−2| = 1, and u by
    /// 5 x / 1000: nothing at the clamp (node 1) and 0.05 at the end (node 11).
    #[test]
    fn two_load_cases_are_subtracted_node_by_node() {
        let mut s = bar();
        let journal = s.journal.len();
        let r = s.execute("results.difference", &json!({"step": "Pull", "minus": "Press", "field": "stress_xx"})).unwrap();
        for end in ["min", "max"] {
            near(&r[end]["difference"], 5.0);
            near(&r[end]["value"], 3.0);
            near(&r[end]["minus"], -2.0);
        }
        assert!(r.get("nodes").is_none(), "{r}");
        let r = s.execute("results.difference", &json!({"step": "Pull", "minus": "Press"})).unwrap();
        assert_eq!(r["field"], "von_mises");
        near(&r["max"]["difference"], 1.0);

        let p = json!({"step": "Pull", "minus": "Press", "field": "displacement_x", "nodes": [1, 6, 11]});
        let r = s.execute("results.difference", &p).unwrap();
        for (row, x) in r["nodes"].as_array().unwrap().iter().zip([0.0, 5.0, 10.0]) {
            near(&row["difference"], 5.0 * x / 1000.0);
        }
        near(&r["min"]["difference"], 0.0);
        near(&r["max"]["difference"], 0.05);
        // The other way round, and a step with itself.
        let r = s.execute("results.difference", &json!({"step": "Press", "minus": "Pull", "field": "displacement_x", "set": "tip"})).unwrap();
        near(&r["min"]["difference"], -0.05);
        assert_eq!(r["nodes"].as_array().unwrap().len(), 4, "{r}");
        let r = s.execute("results.difference", &json!({"step": "Pull", "minus": "Pull"})).unwrap();
        assert_eq!((r["min"]["difference"].as_f64(), r["max"]["difference"].as_f64()), (Some(0.0), Some(0.0)), "{r}");
        assert_eq!(s.journal.len(), journal, "a query");
    }

    /// Two frames of one step: a bar loaded to 1 and back to 0.4 has yielded at its peak, frame 2, by
    /// ε_p = 0.004 E/(E + H) (E = 200 GPa, H = 2 GPa), and not at the start, frame 0.
    #[test]
    fn two_frames_of_a_step_are_subtracted() {
        let mut s = Session::default();
        crate::cmd::solve::tests::chained_bar(&mut s);
        s.run_script(&json!([
            {"command": "model.step.delete", "params": {"name": "Service"}},
            {"command": "model.step.edit", "params": {"name": "Preload", "procedure": {"type": "nonlinear_static", "nonlinear_geometry": false, "initial_increment": 0.25, "max_increment": 0.25, "load_path": [[0, 0], [0.5, 1], [1, 0.4]]}, "output": ["displacement", "reaction_force", "stress", "plastic_strain"]}},
            {"command": "solve.nonlinear", "params": {"step": "Preload"}},
        ]))
        .unwrap();
        let p = json!({"step": "Preload", "minus": "Preload", "field": "equivalent_plastic_strain", "frame": 2, "minus_frame": 0});
        let r = s.execute("results.difference", &p).unwrap();
        for end in ["min", "max"] {
            near(&r[end]["difference"], 0.004 * 200_000.0 / 202_000.0);
            near(&r[end]["minus"], 0.0);
        }
    }

    /// A finite-volume step's fields at the nodes: a step less itself is nothing.
    #[test]
    fn finite_volume_fields_are_subtracted() {
        let mut s = crate::fv::case::tests::channel([8, 4, 1]);
        s.execute("solve.fluid", &json!({})).unwrap();
        for field in ["pressure", "velocity_x"] {
            let r = s.execute("results.difference", &json!({"step": "Flow", "minus": "Flow", "field": field})).unwrap();
            assert_eq!((r["min"]["difference"].as_f64(), r["max"]["difference"].as_f64()), (Some(0.0), Some(0.0)), "{r}");
        }
        for bad in [json!({"field": "stress_xx"}), json!({"field": "pressure", "frame": 9999})] {
            let mut p = json!({"step": "Flow", "minus": "Flow"});
            p.as_object_mut().unwrap().extend(bad.as_object().unwrap().clone());
            assert!(s.execute("results.difference", &p).is_err(), "{p}");
        }
    }

    /// Values that are not finite numbers are passed over, and a tie keeps the first node.
    #[test]
    fn extremes_pass_over_missing_values() {
        let (nan, inf) = (f64::NAN, f64::INFINITY);
        let d = [nan, 2.0, inf, 2.0, -1.0, -1.0, -inf];
        assert_eq!((extreme(&d, f64::gt), extreme(&d, f64::lt)), (Some(1), Some(4)));
        assert_eq!(extreme(&[nan, inf], f64::gt), None);
    }

    #[test]
    fn hostile_params_are_refused() {
        let mut s = bar();
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        for (key, value) in [
            ("minus", json!(null)),
            ("minus", json!("Nope")),
            ("minus", json!("Bend")),
            ("minus", json!("Modes")),
            ("step", json!("Modes")),
            ("step", json!("Nope")),
            ("field", json!("nope")),
            ("field", json!("contact_status")),
            ("field", json!("temperature")),
            ("frame", json!(0)),
            ("minus_frame", json!(-1)),
            ("nodes", json!([9999])),
            ("nodes", json!([0])),
            ("set", json!("nope")),
        ] {
            let mut p = json!({"step": "Pull", "minus": "Press"});
            p[key] = value;
            assert!(s.execute("results.difference", &p).is_err(), "{p}");
        }
        // The parameter at fault is named, on either side.
        for key in ["frame", "minus_frame"] {
            let e = s.execute("results.difference", &json!({"step": "Pull", "minus": "Press", key: 0})).unwrap_err();
            assert!(matches!(&e, EngineError::Param(problem) if problem.path == key), "{key}: {e:?}");
        }
        let both = json!({"step": "Pull", "minus": "Press", "set": "tip", "nodes": [1]});
        assert!(s.execute("results.difference", &both).is_err());
    }
}
