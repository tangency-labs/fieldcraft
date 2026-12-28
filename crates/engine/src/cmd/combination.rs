//! `model.combination.create` and `model.combination.delete`: named sums of linear static steps
//! with factors, whose results the results commands read by the combination's name
//! ([`crate::combination`]).

use fieldcraft_model::Combination;
use serde_json::{Value, json};

use super::define::fields;
use super::name;
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const CREATE: CommandSpec = CommandSpec {
    id: "model.combination.create",
    label: "Load Combination",
    params: r#"{"name": "Lift_side_wind", "terms": [{"step": "Lift", "factor": 1.35}, {"step": "SideWind", "factor": 1.5}, …], "note"?: "where the factors come from"} — a sum of linear static steps, each times its factor (of either sign, at most 1e9; at most 1000 steps, each once), without solving again: give its name where a results command takes a solved step (solve.probe, results.contour, results.reactions, results.linearize, results.path, results.export.vtu, results.export.csv, …). Displacements, reactions, section forces and stress tensors are added; the von Mises stress, the principal stresses and the safety factor are computed from the summed tensor. A prescribed displacement is a load like the others and takes its step's factor. The sum is formed from the steps' results when it is asked for and is stale as soon as one of them is. Refused, naming the reason: a step that is not linear static, steps that hold different degrees of freedom, an initial stress or a thermal strain in a step, a name a step has. Incompatible result data, such as different node labels or beam axes, are refused when the combination is read. A stale contour can span a change in beam length if labels, kinds and axes still match. The factors are yours: no design code's are built in"#,
    form: Some(super::forms::COMBINATION),
    kind: CommandKind::Model,
    requires: &[Requirement::LinearStaticStep],
    run: create,
};

pub const DELETE: CommandSpec = CommandSpec {
    id: "model.combination.delete",
    label: "Delete Load Combination",
    params: r#"{"name": "Lift_side_wind"} — removes a load combination; its steps and their results stay"#,
    form: Some(super::forms::COMBINATION_DELETE),
    kind: CommandKind::Model,
    requires: &[Requirement::Combination],
    run: delete,
};

fn create(s: &mut Session, p: &Value) -> Result<Value> {
    let name = name(p)?;
    let c: Combination = fields(p, "combination")?;
    s.model.add_combination(name, c.clone())?;
    s.model.superposable(&c).map_err(|e| EngineError::context(format!("combination `{name}`"), e))?;
    Ok(json!({"name": name, "terms": c.terms.len()}))
}

fn delete(s: &mut Session, p: &Value) -> Result<Value> {
    s.model.remove_combination(name(p)?)?;
    Ok(Value::Null)
}
