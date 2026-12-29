//! Reaction targets: `model.reaction_target.set` writes down the support reaction a hand
//! calculation expects of a static step, before the solve that is to be checked against it;
//! `model.reaction_target.keep` says it still holds after the model changed, and
//! `model.reaction_target.compare` (with `results.reactions` and the results panel) gives the
//! computed reaction less the expected one.
//!
//! A target rests on what its step read when it was written ([`TargetBasis`]). Once the step
//! reads something else the comparison is withheld and what changed is named: neither the old
//! result nor a new solve renews it, only keeping or revising the target does.

use serde_json::{Value, json};

use super::{name, opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};
use fieldcraft_model::reaction_targets::{Component, MAX_PARTS, TargetBasis, TargetRecord};
use fieldcraft_model::{Model, ReactionTarget, ResolvedSet};

pub const SET: CommandSpec = CommandSpec {
    id: "model.reaction_target.set",
    label: "Reaction Target",
    params: r#"{"name": "Rx", "step": "Load", "set": "root", "component": "x" | "y" | "z", "expected": "-2.4 kN", "source": "-60 N/mm² × 40 mm²", "assumptions"?: "only the end pressure acts", "tolerance"?: "10 N"} — writes down the reaction a hand calculation expects of a static step (linear or nonlinear, its final state), to compare the solve with: one signed global component of the force the support (the set's nodes together) exerts on the model, positive along the positive axis, so a bar pulled towards +X reacts with a negative X force. `source` says where the number comes from, `assumptions` what it rests on, and `tolerance` is the largest absolute difference that still agrees (without one the difference is only shown). The target remembers what the step reads (the mesh, loads, boundary conditions, materials, sections and settings): after any of it changes, model.reaction_target.compare says what needs review until the target is kept (model.reaction_target.keep) or revised (this command again, under the same name, which keeps the record it replaces). The set must resolve on the mesh. Results stay current: no solver reads a target. Replies {name, step, set, component, sign (what a positive value means), revised, after_result (the step already had a result)}"#,
    form: Some(super::forms::REACTION_TARGET_SET),
    kind: CommandKind::Model,
    requires: &[Requirement::Step, Requirement::Set],
    run: set,
};

pub const KEEP: CommandSpec = CommandSpec {
    id: "model.reaction_target.keep",
    label: "Keep Reaction Target",
    params: r#"{"name": "Rx"} — says a reaction target still holds for the model as it is now, after what its step reads changed: its value, source and assumptions stay, the record it had is kept, and the next comparison is made. Replies {name, changed (what had changed since it was written)}"#,
    form: Some(super::forms::REACTION_TARGET_NAME),
    kind: CommandKind::Model,
    requires: &[Requirement::Step],
    run: keep,
};

pub const DELETE: CommandSpec = CommandSpec {
    id: "model.reaction_target.delete",
    label: "Delete Reaction Target",
    params: r#"{"name": "Rx"} — removes a reaction target and its earlier records"#,
    form: Some(super::forms::REACTION_TARGET_NAME),
    kind: CommandKind::Model,
    requires: &[Requirement::Step],
    run: |s, p| s.model.remove_reaction_target(name(p)?).map(|_| Value::Null).map_err(Into::into),
};

pub const COMPARE: CommandSpec = CommandSpec {
    id: "model.reaction_target.compare",
    label: "Compare Reaction Targets",
    params: r#"{"name"?: "Rx", "step"?: "Load"} — compares the reaction targets (all of them, one, or a step's) with the solved reactions: per target its record (step, set, component, expected, tolerance, source, assumptions, after_result), `sign` (what a positive value means), `status` with a `message`, `computed` (the summed reaction of the latest result), `stale` (that result is of an earlier model), `difference` (computed less expected), `relative_error` (the difference over the magnitude expected; null for a zero target, or one so small that the ratio is out of range), `within_tolerance` (null without a tolerance), `changed` (what changed since the target was written) and `previous` (the records it replaced, oldest first). `status`: `compared`; `unsolved` (no result yet); `needs_review` (the step reads something else than when the target was written: keep or revise it); `stale` (solve again); `partial` (a nonlinear step that did not end at load factor 1); `unresolved` (the support is not on the mesh, lists labels of a mesh since replaced, or has no reaction in the result). Only `compared` gives a difference. A query: not journalled"#,
    form: Some(super::forms::REACTION_TARGET_COMPARE),
    kind: CommandKind::Session,
    requires: &[Requirement::Step],
    run: |s, p| Ok(json!({"targets": compare(s, opt(p, "name")?, opt(p, "step")?)?})),
};

/// Digits a definition's fingerprint keeps: enough to tell an edit, short in the file.
const PART_DIGITS: usize = 16;

/// What step `step` reads now, with the set whose reactions are summed.
fn basis(s: &Session, step: &str, set: &str) -> Result<TargetBasis> {
    fn part<T: serde::Serialize>(v: &T) -> Result<String> {
        let text = serde_json::to_vec(v).map_err(|e| EngineError::Params(e.to_string()))?;
        Ok(fieldcraft_io::sha256_hex(&text).chars().take(PART_DIGITS).collect())
    }
    let m: &Model = &s.model;
    let missing = || EngineError::from(fieldcraft_model::Error::NotFound(format!("step `{step}`")));
    let st = m.step(step).ok_or_else(missing)?;
    let mut inputs = fieldcraft_io::results::definition_hash(m, step, &s.sources).ok_or_else(missing)?.to_vec();
    let support = part(&m.set(set))?;
    inputs.extend(support.as_bytes());
    let mut parts = std::collections::BTreeMap::from([(format!("set `{set}`"), support)]);
    for n in &st.loads {
        parts.insert(format!("load `{n}`"), part(&m.load(n))?);
    }
    for n in &st.boundary_conditions {
        parts.insert(format!("boundary condition `{n}`"), part(&m.boundary_condition(n))?);
    }
    for (n, material) in m.materials() {
        // Fatigue data is not a step input.
        parts.insert(format!("material `{n}`"), part(&fieldcraft_model::Material { fatigue: None, ..material.clone() })?);
    }
    for (n, section) in m.sections() {
        parts.insert(format!("section `{n}`"), part(section)?);
    }
    while parts.len() > MAX_PARTS {
        parts.pop_last();
    }
    Ok(TargetBasis { inputs: fieldcraft_io::sha256_hex(&inputs), parts })
}

/// Write `record` down as target `name`. A History edit runs the journal again: a record that
/// says what it said before keeps what it rested on then, so that editing an earlier step asks
/// for a review as any other edit does.
fn write(s: &mut Session, name: &str, mut record: TargetRecord) -> Result<()> {
    let place = s.model.reaction_targets().get(name).map_or(0, |t| t.records().count());
    if let Some(old) = s.replayed_target(name).and_then(|t| t.records().nth(place))
        && old.says_the_same(&record)
    {
        record.basis = old.basis.clone();
        record.after_result = old.after_result;
    }
    s.model.record_reaction_target(name, record)?;
    Ok(())
}

/// Support `set` on the mesh. One whose labels a remesh gave to other nodes is refused, as the
/// check refuses it to a step that reads it.
fn support(s: &Session, set: &str) -> Result<ResolvedSet> {
    if let Some(why) = s.model.set(set).and_then(|x| x.stale.as_ref()) {
        return Err(EngineError::Params(format!("set `{set}` lists its members by label, but {why}: define it again")));
    }
    Ok(s.model.resolve_set(set)?)
}

fn set(s: &mut Session, p: &Value) -> Result<Value> {
    let target = name(p)?.to_string();
    let (step, set): (String, String) = (req(p, "step")?, req(p, "set")?);
    let component: Component = req(p, "component")?;
    let expected: f64 = req(p, "expected")?;
    if s.model.step(&step).is_none() {
        return Err(EngineError::from(fieldcraft_model::Error::NotFound(format!("step `{step}`"))));
    }
    let nodes = support(s, &set)?.nodes;
    if nodes.is_empty() && !s.model.nodes().is_empty() {
        return Err(EngineError::Params(format!("set `{set}` has no nodes on the mesh, so it has no reaction")));
    }
    let after_result = s.latest_result(&step).is_some();
    let revised = s.model.reaction_targets().contains_key(&target);
    let record = TargetRecord {
        basis: basis(s, &step, &set)?,
        step,
        set,
        component,
        expected,
        source: req(p, "source")?,
        assumptions: opt(p, "assumptions")?.unwrap_or_default(),
        tolerance: opt(p, "tolerance")?,
        after_result,
        written_for: None,
    };
    let reply = json!({
        "name": target,
        "step": record.step,
        "set": record.set,
        "component": component,
        "sign": sign(component),
        "revised": revised,
        "after_result": after_result,
    });
    write(s, &target, record)?;
    Ok(reply)
}

/// What a positive value of `component` means.
fn sign(component: Component) -> String {
    format!("force of the support on the model, positive along +{}", component.label())
}

/// Target `name` of the model.
fn target<'a>(s: &'a Session, name: &str) -> Result<&'a ReactionTarget> {
    s.model.reaction_targets().get(name).ok_or_else(|| EngineError::from(fieldcraft_model::Error::NotFound(format!("reaction target `{name}`"))))
}

fn keep(s: &mut Session, p: &Value) -> Result<Value> {
    let name = name(p)?;
    let mut record = target(s, name)?.now.clone();
    let now = basis(s, &record.step, &record.set)?;
    let changed = record.basis.changes(&now);
    if !changed.is_empty() {
        support(s, &record.set)?;
        record.basis = now;
        record.after_result = s.latest_result(&record.step).is_some();
        write(s, name, record)?;
    }
    Ok(json!({"name": name, "changed": changed}))
}

/// The targets that rest on the model as it is: a rename leaves them so ([`rebase`]).
pub(crate) fn current(s: &Session) -> Vec<String> {
    let holds = |t: &ReactionTarget| basis(s, &t.now.step, &t.now.set).is_ok_and(|b| b.inputs == t.now.basis.inputs);
    s.model.reaction_targets().iter().filter(|(_, t)| holds(t)).map(|(n, _)| n.clone()).collect()
}

/// Have `targets` ([`current`] before a rename) rest on the model under its new names.
pub(crate) fn rebase(s: &mut Session, targets: Vec<String>) -> Result<()> {
    for name in &targets {
        let now = target(s, name)?.now.clone();
        let basis = basis(s, &now.step, &now.set)?;
        s.model.rebase_reaction_target(name, basis);
    }
    // One that a History edit made out of date rests on what it did, under the new names as well.
    let outdated: Vec<(String, TargetBasis)> = s
        .model
        .reaction_targets()
        .iter()
        .filter(|(n, _)| !targets.contains(n))
        .filter_map(|(n, t)| {
            // The same record of it then: a later one rests on a later model.
            let first = s.replayed_target(n)?.records().nth(t.previous.len())?;
            first.says_the_same(&t.now).then(|| (n.clone(), first.basis.clone()))
        })
        .collect();
    for (name, basis) in outdated {
        s.model.rebase_reaction_target(&name, basis);
    }
    Ok(())
}

/// Every reaction target (only `name`, only those of `step`) beside the solved reaction, in SI.
pub(crate) fn compare(s: &Session, name: Option<String>, step: Option<String>) -> Result<Vec<Value>> {
    if let Some(n) = &name {
        target(s, n)?;
    }
    if let Some(n) = step.as_ref().filter(|n| s.model.step(n).is_none()) {
        return Err(EngineError::from(fieldcraft_model::Error::NotFound(format!("step `{n}`"))));
    }
    s.model
        .reaction_targets()
        .iter()
        .filter(|(n, t)| name.as_ref().is_none_or(|x| x == *n) && step.as_ref().is_none_or(|x| *x == t.now.step))
        .map(|(n, t)| compared(s, n, t))
        .collect()
}

/// A record as replies give it, without its fingerprints.
fn record_json(r: &TargetRecord) -> Value {
    json!({
        "step": r.step,
        "set": r.set,
        "component": r.component,
        "expected": r.expected,
        "tolerance": r.tolerance,
        "source": r.source,
        "assumptions": r.assumptions,
        "after_result": r.after_result,
    })
}

fn compared(s: &Session, name: &str, t: &ReactionTarget) -> Result<Value> {
    let r = &t.now;
    let changed = r.basis.changes(&basis(s, &r.step, &r.set)?);
    let result = s.latest_result(&r.step);
    let stale = result.is_some_and(|(_, current)| !current);
    // The load factor a nonlinear step ended at.
    let ended = result.and_then(|(result, _)| match result.kind() {
        crate::results::Kind::Static(r) => {
            r.nonlinear.as_ref().map(|h| h.increments.iter().rev().find(|i| i.converged).map_or(0.0, |i| i.load_factor))
        }
        _ => None,
    });
    // The support as it is on the mesh now, and its reaction in the latest result.
    let summed = match (support(s, &r.set), result) {
        (Err(e), _) => Err(e.to_string()),
        (Ok(_), Some(_)) => support_force(s, r),
        (Ok(_), None) => Ok(None),
    };
    let computed = summed.as_ref().ok().copied().flatten();
    let (status, message) = if let Err(why) = &summed {
        ("unresolved", format!("The support has no reaction to compare: {why}"))
    } else if !changed.is_empty() {
        ("needs_review", format!("Written for another model: {}. Keep the target if it still holds, or revise it", changed.join(", ")))
    } else if result.is_none() {
        ("unsolved", format!("Step {} has no result yet", r.step))
    } else if stale {
        ("stale", format!("The result is of an earlier model: solve step {} again", r.step))
    } else if ended.is_some_and(|f| (f - 1.0).abs() > f64::EPSILON.sqrt()) {
        ("partial", "The step did not end at its full load (load factor 1), which the target is for".to_string())
    } else {
        ("compared", String::new())
    };
    let difference = computed.filter(|_| status == "compared").map(|c| c - r.expected);
    let within = difference.zip(r.tolerance).map(|(d, t)| d.abs() <= t);
    let message = match (message.is_empty(), within) {
        (false, _) => message,
        (true, Some(true)) => "Agrees within the tolerance".into(),
        (true, Some(false)) => "Differs by more than the tolerance".into(),
        (true, None) => "No tolerance is set: judge the difference".into(),
    };
    let mut out = record_json(r);
    let more = json!({
        "name": name,
        "sign": sign(r.component),
        "status": status,
        "message": message,
        "stale": stale,
        "computed": computed,
        "difference": difference,
        // A zero target has no relative error; one so small that the quotient is infinite is null as well.
        "relative_error": difference.filter(|_| r.expected != 0.0).map(|d| d / r.expected.abs()),
        "within_tolerance": within,
        "changed": changed,
        "previous": t.previous.iter().map(record_json).collect::<Vec<_>>(),
    });
    if let (Value::Object(o), Value::Object(more)) = (&mut out, more) {
        o.extend(more);
    }
    Ok(out)
}

/// The summed reaction of `r`'s support in its step's latest result; why there is none.
fn support_force(s: &Session, r: &TargetRecord) -> std::result::Result<Option<f64>, String> {
    let sums = super::results::reaction_sums(s, &r.step, &json!({"sets": [r.set]})).map_err(|e| e.to_string())?;
    let row = &sums["sets"][0];
    let entities = row["nodes"].as_u64().or(row["faces"].as_u64()).unwrap_or(0);
    if entities == 0 {
        return Err(format!("no part of set `{}` is in the result", r.set));
    }
    match row["force"][r.component.index()].as_f64() {
        Some(f) => Ok(Some(f)),
        None => Err("the summed reaction is not a finite number".into()),
    }
}

#[cfg(test)]
mod tests;
