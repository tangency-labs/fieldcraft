//! `model.step.initial_shape`: what a nonlinear static step's measured initial shape does to the
//! mesh, before the step is solved ([`fieldcraft_solver::initial_shape`]).

use fieldcraft_model::{Procedure, Step};
use fieldcraft_solver::initial_shape::{inverted_elements, measured_offsets};
use serde_json::{Value, json};

use super::opt;
use crate::requirement::Requirement;
use crate::results::{Quantity, shown, shown_all, unit_of};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most node or element labels listed in a reply.
const LISTED: usize = 100;

pub const CHECK: CommandSpec = CommandSpec {
    id: "model.step.initial_shape",
    label: "Check Initial Shape",
    params: r#"{"step": "Push"} — what the measured `initial_shape` of a nonlinear static step (the first with one when `step` is left out; model.step.create) does to the mesh, without solving: `nodes`, how many it covers (`covered`), the first 100 `uncovered` nodes with no measured point within reach and their number, the `farthest` a covered node is from its nearest measured point, the `largest` offset ({node, xyz, offset, size}) and the `rms` of them all, the `rigid_motion` taken out of the measured offsets when the shape asks for that ({centre, translation, rotation in radians}), the first 100 elements it inverts (`inverted`) and their number, and `usable`: a solve refuses a shape that leaves a node uncovered or inverts an element. Lengths in the display units. A query: nothing is changed"#,
    form: Some(super::forms::STEP_INITIAL_SHAPE),
    kind: CommandKind::Session,
    requires: &[Requirement::Step],
    run: check,
};

/// The first [`LISTED`] of `labels`, and how many there are.
fn listed(labels: &[u32]) -> Value {
    json!({"count": labels.len(), "labels": labels.get(..LISTED).unwrap_or(labels)})
}

fn check(s: &mut Session, p: &Value) -> Result<Value> {
    let shape_of = |step: &'_ Step| match &step.procedure {
        Procedure::NonlinearStatic(n) => n.initial_shape.clone(),
        _ => None,
    };
    let (step, shape) = match opt::<String>(p, "step")? {
        Some(name) => {
            let step = s.model.step(&name).ok_or_else(|| EngineError::invalid("step", format!("step `{name}` does not exist")))?;
            let shape = shape_of(step).ok_or_else(|| EngineError::invalid("step", format!("step `{name}` has no measured initial shape")))?;
            (step, shape)
        }
        None => s
            .model
            .steps()
            .iter()
            .find_map(|step| shape_of(step).map(|shape| (step, shape)))
            .ok_or_else(|| EngineError::Params("no step has a measured initial shape".into()))?,
    };
    let display = s.units().clone();
    let length = |v: f64| shown(Quantity::Length, v, &display);
    let offsets = measured_offsets(&s.model, &shape)?;
    let uncovered = offsets.uncovered();
    let inverted = inverted_elements(&s.model, &offsets.applied(&s.model)?)?;
    let largest = offsets.largest().map(|(label, size)| {
        let at = s.model.node(label).map(|n| shown_all(Quantity::Length, n.xyz, &display));
        let offset = offsets.nodes.iter().find(|(l, _)| *l == label).and_then(|(_, u)| *u).map(|u| shown_all(Quantity::Length, u, &display));
        json!({"node": label, "xyz": at, "offset": offset, "size": length(size)})
    });
    let rigid = offsets.rigid.map(|m| {
        json!({
            "centre": shown_all(Quantity::Length, m.centre, &display),
            "translation": shown_all(Quantity::Length, m.translation, &display),
            "rotation": m.rotation,
        })
    });
    Ok(json!({
        "step": step.name,
        "points": shape.points.len(),
        "nodes": offsets.nodes.len(),
        "covered": offsets.nodes.len().saturating_sub(uncovered.len()),
        "uncovered": listed(&uncovered),
        "farthest": length(offsets.farthest),
        "largest": largest,
        "rms": length(offsets.rms()),
        "rigid_motion": rigid,
        "inverted": listed(&inverted),
        "usable": uncovered.is_empty() && inverted.is_empty(),
        "units": {"length": unit_of(Quantity::Length, &display)},
    }))
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use crate::Session;
    use crate::cmd::solve::tests::cantilever;

    /// A bow measured along the cantilever's axis is read in the display units, covers the mesh
    /// when its reach does, and is refused by the solve when it does not.
    #[test]
    fn a_measured_shape_is_checked_before_it_is_solved() {
        let mut s = Session::default();
        cantilever(&mut s);
        // The mesh is 10 mm long: points past both ends of its axis, all 0.2 mm along Y.
        let points: Vec<[f64; 6]> = (-1..=11).map(|i| [f64::from(i), 0.5, 0.5, 0.0, 0.2, 0.0]).collect();
        let step = |reach: f64, rigid: bool| {
            json!({"name": "NL", "procedure": {"type": "nonlinear_static", "initial_increment": 0.5,
                "initial_shape": {"points": points, "reach": reach, "remove_rigid_motion": rigid}},
                "boundary_conditions": ["clamp"], "loads": ["push"]})
        };
        s.execute("model.step.create", &step(3.0, false)).unwrap();
        let r = s.execute("model.step.initial_shape", &json!({"step": "NL"})).unwrap();
        assert!(r["usable"] == true && r["uncovered"]["count"] == 0 && r["inverted"]["count"] == 0 && r["covered"] == r["nodes"], "{r}");
        assert!((r["largest"]["size"].as_f64().unwrap() - 0.2).abs() < 1e-12 && (r["rms"].as_f64().unwrap() - 0.2).abs() < 1e-12, "{r}");
        let solved = s.execute("solve.nonlinear", &json!({"step": "NL"})).unwrap().to_string();
        assert!(solved.contains("measured geometry"), "{solved}");
        // A shift alone is a rigid motion: taken out, nothing is left.
        s.execute("model.step.edit", &step(3.0, true)).unwrap();
        let r = s.execute("model.step.initial_shape", &json!({})).unwrap();
        assert!(r["rms"].as_f64().unwrap() < 1e-12 && (r["rigid_motion"]["translation"][1].as_f64().unwrap() - 0.2).abs() < 1e-12, "{r}");
        // Too short a reach leaves nodes uncovered, which the check lists and the solve refuses.
        s.execute("model.step.edit", &step(0.1, false)).unwrap();
        let r = s.execute("model.step.initial_shape", &json!({"step": "NL"})).unwrap();
        assert!(r["usable"] == false && r["uncovered"]["count"].as_u64().unwrap() > 0, "{r}");
        let e = s.execute("solve.nonlinear", &json!({"step": "NL"})).unwrap_err().to_string();
        assert!(e.contains("does not cover"), "{e}");
        // A step without a shape, and shapes that cannot be.
        let e = s.execute("model.step.initial_shape", &json!({"step": "Bend"})).unwrap_err().to_string();
        assert!(e.contains("Bend"), "{e}");
        for bad in [json!({"points": [], "reach": 1}), json!({"points": points, "reach": 0}), json!({"points": points, "reach": -1})] {
            let p = json!({"name": "Bad", "procedure": {"type": "nonlinear_static", "initial_shape": bad}});
            assert!(s.execute("model.step.create", &p).is_err(), "{p}");
        }
    }
}
