//! `model.requirement.create|edit|delete`: the limits a part has to keep, stored with the model,
//! and `results.requirements`: what each solved step reaches against them
//! (`fieldcraft_model::design_requirements` for the factor and the margin).
//!
//! A row is met, not met, or not evaluated with its reason. Only a current result is read: a step
//! that is missing, unsolved or changed since it was solved is not evaluated, and neither is a set
//! where the field has no value. A step that saved frames is judged by its worst saved state.

use std::collections::BTreeMap;

use fieldcraft_model::{Bound, DesignRequirement, LimitedQuantity, Model, Procedure, ReactionPart, Take};
use serde_json::{Value, json};

use crate::requirement::Requirement;
use crate::results::{Field, Kind, Pick, Quantity, shown, unit_of};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

pub const CREATE: CommandSpec = CommandSpec {
    id: "model.requirement.create",
    label: "Requirement",
    params: r#"{"name": "R4", "quantity": {"type": "field", "field": "displacement", "set"?: "tip" (default every node), "take": "max" | "min"} | {"type": "reaction", "set": "base", "part": "force" | "fx" | "fy" | "fz" | "moment" | "mx" | "my" | "mz" (force, moment: magnitudes), "about"?: [0, 0, 0] (for moments)} | {"type": "frequency", "mode": 1} | {"type": "buckling", "mode": 1}, "bound": "max" | "min", "limit": 0.5 (in the quantity's display unit, or "0.5 mm"), "factor"?: 1.5 (default 1), "steps"?: ["Lift"] (default every step that can give the quantity, later ones too), "source"?: "drawing 4711, note 7"} — a limit the part has to keep, stored with the model; results.requirements evaluates it. `field` is a results.contour id with a value to compare (no status code). The factor makes the requirement harder: factor × value against an upper limit above 0 (or a lower one below 0), value against factor × limit otherwise; a temperature takes none. No limit is built in"#,
    form: Some(super::forms::DESIGN_REQUIREMENT),
    kind: CommandKind::Model,
    requires: &[],
    run: |s, p| {
        let (name, r) = read(p)?;
        steps_exist(&s.model, &r)?;
        s.model.add_design_requirement(&name, r)?;
        Ok(json!({ "name": name }))
    },
};

pub const EDIT: CommandSpec = CommandSpec {
    id: "model.requirement.edit",
    label: "Edit Requirement",
    params: r#"{"name": "R4", "quantity": …} — replaces a requirement (the parameters of model.requirement.create)"#,
    form: Some(super::forms::DESIGN_REQUIREMENT),
    kind: CommandKind::Model,
    requires: &[Requirement::DesignRequirement],
    run: |s, p| {
        let (name, r) = read(p)?;
        steps_exist(&s.model, &r)?;
        s.model.replace_design_requirement(&name, r)?;
        Ok(json!({ "name": name }))
    },
};

pub const DELETE: CommandSpec = CommandSpec {
    id: "model.requirement.delete",
    label: "Delete Requirement",
    params: r#"{"name": "R4"} — deletes a requirement"#,
    form: Some(super::forms::DESIGN_REQUIREMENT_DELETE),
    kind: CommandKind::Model,
    requires: &[Requirement::DesignRequirement],
    run: |s, p| {
        let name = super::name(p)?.to_string();
        s.model.remove_design_requirement(&name)?;
        Ok(json!({ "name": name }))
    },
};

pub const REPORT: CommandSpec = CommandSpec {
    id: "results.requirements",
    label: "Requirements",
    params: r#"{"names"?: ["R4"] (default all)} — the model's requirements (model.requirement.create) against the solved steps. `rows` has one row per requirement and step: `status` ("met", "not_met", or "not_evaluated" with its `reason`: the step is not in the model, not solved, or its result is stale; the field is not in the result, a material value it needs is missing, no node of the set has a value, or the value of a shell's top surface would pass while its own corners, on both surfaces, do not), `value`, `limit`, `factor`, `unit`, `margin` (0 is exactly met, "infinity" for an infinite value; null with `margin_note` where there is no ratio: a zero limit, a value on the safe side of zero, a temperature), and where the value is: `node` and `xyz` for a field, `nodes` read and `nodes_without_value`. A step with saved frames is judged by its worst saved state (`frame`; none: the final state; `frames_without_field`: frames that did not keep the field). `averaged`, for a quantity from stresses: how the elements' stresses were averaged at the node before the value was taken. `warnings` are the solve's. `summary` counts the statuses; `all_met` is true only when there is a row and every row is met. `record` says what was checked: FieldCraft's version, the design file with its SHA-256 and the mesh. A comparison of numbers against the limits given, not a certification"#,
    form: Some(super::forms::RESULTS_REQUIREMENTS),
    kind: CommandKind::Session,
    requires: &[Requirement::DesignRequirement],
    run: |s, p| report(s, p),
};

/// The limited quantity's own, for units; `None` for a number without one.
pub(crate) fn quantity_of(q: &LimitedQuantity) -> Option<Quantity> {
    match q {
        LimitedQuantity::Field { field, .. } => Field::parse(field)?.quantity(),
        LimitedQuantity::Reaction { part, .. } => Some(if part.is_moment() { Quantity::Moment } else { Quantity::Force }),
        LimitedQuantity::Frequency { .. } => Some(Quantity::Frequency),
        LimitedQuantity::Buckling { .. } => None,
    }
}

/// `v` without the keys a form left empty.
fn without_nulls(v: &Value) -> Value {
    match v {
        Value::Object(o) => o.iter().filter(|(_, x)| !x.is_null()).map(|(k, x)| (k.clone(), without_nulls(x))).collect(),
        v => v.clone(),
    }
}

fn read(p: &Value) -> Result<(String, DesignRequirement)> {
    let name = super::name(p)?.to_string();
    let mut fields = without_nulls(p);
    if let Some(o) = fields.as_object_mut() {
        o.remove("name");
    }
    let r: DesignRequirement = serde_json::from_value(fields).map_err(|e| EngineError::Params(format!("requirement: {e}")))?;
    if let LimitedQuantity::Field { field, .. } = &r.quantity {
        let f = Field::parse(field).ok_or_else(|| EngineError::Params(format!("`{field}` is not a results field")))?;
        if structural_steps(f).is_none() {
            return Err(EngineError::Params(format!("{} is not a field a requirement can limit", f.label())));
        }
        if f == Field::Temperature && r.factor != 1.0 {
            return Err(EngineError::Params("a temperature takes no factor: its zero is the unit's, so a multiple of it means nothing".into()));
        }
    }
    Ok((name, r))
}

fn steps_exist(m: &Model, r: &DesignRequirement) -> Result<()> {
    match r.steps.iter().find(|n| m.step(n).is_none()) {
        Some(n) => Err(EngineError::Params(format!("no step `{n}`"))),
        None => Ok(()),
    }
}

/// Which procedures give a value of `field` to compare with a limit; `None` for a field that has
/// none (a status code, a normalised or oscillating shape, a phase, a cell field).
fn structural_steps(field: Field) -> Option<fn(&Procedure) -> bool> {
    use Procedure as P;
    let solids: fn(&P) -> bool =
        |p| matches!(p, P::Static {} | P::NonlinearStatic(_) | P::ExplicitDynamic(_) | P::ImplicitDynamic(_) | P::CoupledTemperatureDisplacement {});
    Some(match field {
        Field::ContactStatus | Field::WallHeatFlux => return None,
        f if f.is_fatigue() => |p| matches!(p, P::Static {}),
        f if f.is_electromagnetic() || f.is_harmonic() => return None,
        f if f.is_finite_volume() => |p| matches!(p, P::FluidFv(_)),
        Field::Pressure => |p| matches!(p, P::FluidFv(_)),
        Field::Velocity => |p| matches!(p, P::FluidFv(_) | P::ExplicitDynamic(_) | P::ImplicitDynamic(_)),
        Field::Temperature => |p| matches!(p, P::HeatTransfer { .. } | P::CoupledTemperatureDisplacement {}),
        Field::HeatFlux => |p| matches!(p, P::HeatTransfer { .. }),
        Field::SafetyFactor => |p| matches!(p, P::Static {} | P::NonlinearStatic(_) | P::CoupledTemperatureDisplacement {}),
        f if f.is_contact() => |p| matches!(p, P::NonlinearStatic(_)),
        Field::PlasticStrain => |p| matches!(p, P::NonlinearStatic(_) | P::ExplicitDynamic(_)),
        _ => solids,
    })
}

/// Whether a step of procedure `p` can give `q`.
fn gives(p: &Procedure, q: &LimitedQuantity) -> bool {
    match q {
        LimitedQuantity::Field { field, .. } => Field::parse(field).and_then(structural_steps).is_some_and(|f| f(p)),
        LimitedQuantity::Reaction { .. } => {
            matches!(p, Procedure::Static {} | Procedure::NonlinearStatic(_) | Procedure::CoupledTemperatureDisplacement {})
        }
        LimitedQuantity::Frequency { .. } => matches!(p, Procedure::Frequency { .. }),
        LimitedQuantity::Buckling { .. } => matches!(p, Procedure::Buckle { .. }),
    }
}

/// What a step reaches (SI), and where.
#[derive(Debug, Default)]
struct Reached {
    value: f64,
    node: Option<u32>,
    frame: Option<usize>,
    nodes: Option<usize>,
    without_value: usize,
    frames_without_field: usize,
    /// Taken from the nodal average of the elements' stresses ([`AVERAGED`]).
    averaged: bool,
    /// Of shells: the worst value at their own corners, on both surfaces. `value` has the top one alone.
    shells: Option<f64>,
}

type Evaluated = std::result::Result<Reached, String>;

/// How many frames a requirement reads of `r`, besides its final state.
fn frames(r: &StepResult) -> usize {
    match r.kind() {
        Kind::Static(s) => s.nonlinear.as_ref().map_or(0, |h| h.frames.len()),
        Kind::Explicit(e) => e.frames.len(),
        Kind::Heat(h) => h.frames.len(),
        Kind::FluidFv(f) => f.frames.len(),
        _ => 0,
    }
}

/// The worse of two states for a limit on the `take` end.
fn worse(take: Take, a: f64, b: f64) -> bool {
    match take {
        Take::Max => a > b,
        Take::Min => a < b,
    }
}

fn field_reached(s: &Session, r: &std::sync::Arc<StepResult>, id: &str, set: Option<&str>, take: Take) -> Result<Evaluated> {
    let Some(field) = Field::parse(id) else { return Ok(Err(format!("`{id}` is not a results field"))) };
    if r.kind().modes().is_some() || matches!(r.kind(), Kind::Harmonic(_)) {
        return Ok(Err(format!("{} of this step is a shape or an oscillation, not a value to compare", field.label().to_lowercase())));
    }
    if r.grid().is_some() && set.is_some() {
        return Ok(Err("a result solved on a grid is not read over a set".into()));
    }
    let members = match set.map(|name| s.model.resolve_set(name)).transpose() {
        Ok(m) => m,
        Err(e) => return Ok(Err(e.to_string())),
    };
    let inside = |label: u32| members.as_ref().is_none_or(|m| m.nodes.binary_search(&label).is_ok());
    let read = |frame: Option<usize>| -> Result<(Option<(u32, f64)>, usize, usize)> {
        let values = s.field_values(r, field, Pick { mode: 1, frame })?;
        let (mut found, mut counted, mut without) = (None::<(u32, f64)>, 0, 0);
        for (&label, &v) in r.nodes().iter().zip(&values).filter(|(l, _)| inside(**l)) {
            if v.is_nan() {
                without += 1;
                continue;
            }
            counted += 1;
            if found.is_none_or(|(_, best)| worse(take, v, best)) {
                found = Some((label, v));
            }
        }
        Ok((found, counted, without))
    };
    let (last, nodes, without_value) = match read(None) {
        Ok(x) => x,
        // A missing material value, a field the step did not keep.
        Err(e) => return Ok(Err(e.to_string())),
    };
    if field.is_fatigue() && matches!(r.kind(), Kind::Static(x) if !x.shells.is_empty()) {
        return Ok(Err("the fatigue of a shell is read at its top surface only, and the other one can fail first".into()));
    }
    let Some((node, value)) = last else {
        return Ok(Err(match set {
            Some(set) => format!("no node of set `{set}` has a value of {}", field.label().to_lowercase()),
            None => format!("no node has a value of {}", field.label().to_lowercase()),
        }));
    };
    let mut out = Reached {
        value,
        node: Some(node),
        frame: None,
        nodes: Some(nodes),
        without_value,
        frames_without_field: 0,
        averaged: from_stresses(field) && r.grid().is_none(),
        shells: crate::results::shell_corner_values(&s.model, r, field, &inside)?.into_iter().reduce(|a, b| if worse(take, b, a) { b } else { a }),
    };
    for k in 0..frames(r) {
        fieldcraft_model::progress::check()?;
        match read(Some(k)) {
            Ok((Some((node, value)), ..)) if worse(take, value, out.value) => {
                (out.value, out.node, out.frame) = (value, Some(node), Some(k));
            }
            Ok(_) => {}
            Err(_) => out.frames_without_field += 1,
        }
    }
    Ok(Ok(out))
}

/// The support reaction summed over a set. A node of a beam or a shell has a moment of its own
/// besides its force's r × F. Reactions that are all zero mean that no support holds the set (a
/// support at a reference point or a spring to the ground acts elsewhere): there is no value then,
/// rather than a zero that meets every upper limit.
fn reaction_reached(s: &Session, r: &StepResult, set: &str, part: ReactionPart, about: [f64; 3], take: Take) -> Result<Evaluated> {
    if r.grid().is_some() {
        return Ok(Err("a result solved on a grid keeps its reactions per face, not per set".into()));
    }
    let Kind::Static(result) = r.kind() else { return Ok(Err("reactions are kept for static steps".into())) };
    let nodes = match s.model.resolve_set(set) {
        Ok(m) => m.nodes,
        Err(e) => return Ok(Err(e.to_string())),
    };
    let held = |v: &[f64; 3]| v.iter().any(|x| *x != 0.0);
    // The part of the sum, how many nodes are in it, and whether any of them is held.
    let sum = |reaction: &dyn Fn(usize) -> Option<([f64; 3], [f64; 3])>| {
        let (mut force, mut moment, mut count, mut any) = ([0.0; 3], [0.0; 3], 0usize, false);
        for label in &nodes {
            let (Ok(i), Some(node)) = (result.nodes.binary_search(label), s.model.node(*label)) else { continue };
            let Some((f, own)) = reaction(i) else { continue };
            let d = [node.xyz[0] - about[0], node.xyz[1] - about[1], node.xyz[2] - about[2]];
            let arm = [d[1] * f[2] - d[2] * f[1], d[2] * f[0] - d[0] * f[2], d[0] * f[1] - d[1] * f[0]];
            for k in 0..3 {
                force[k] += f[k];
                moment[k] += arm[k] + own[k];
            }
            count += 1;
            any |= held(&f) || held(&own);
        }
        (part.of(if part.is_moment() { moment } else { force }), count, any)
    };
    let (value, count, mut any) = sum(&|i| Some((result.reaction.get(i).copied()?, result.reaction_moment.get(i).copied().unwrap_or_default())));
    if count == 0 {
        return Ok(Err(format!("no node of set `{set}` has a reaction")));
    }
    let mut out = Reached { value, nodes: Some(count), ..Reached::default() };
    // Nonlinear steps take no shells or beams, so their frames have no moments at nodes.
    for (k, frame) in result.nonlinear.iter().flat_map(|h| h.frames.iter()).enumerate() {
        fieldcraft_model::progress::check()?;
        let (value, _, here) = sum(&|i| Some((frame.reaction_at(i), [0.0; 3])));
        any |= here;
        if worse(take, value, out.value) {
            (out.value, out.frame) = (value, Some(k));
        }
    }
    if !any {
        return Ok(Err(format!(
            "no support acts on the nodes of set `{set}`: their reactions are all zero (a support at a reference point and a spring to the ground are not counted)"
        )));
    }
    Ok(Ok(out))
}

fn reached(s: &Session, r: &std::sync::Arc<StepResult>, requirement: &DesignRequirement) -> Result<Evaluated> {
    let toward = match requirement.bound {
        Bound::Max => Take::Max,
        Bound::Min => Take::Min,
    };
    let mode_value = |mode: u32, of: &dyn Fn(&fieldcraft_solver::analysis::Mode) -> f64, modes: &[fieldcraft_solver::analysis::Mode]| -> Evaluated {
        match usize::try_from(mode).ok().and_then(|k| k.checked_sub(1)).and_then(|k| modes.get(k)) {
            Some(m) => Ok(Reached { value: of(m), ..Reached::default() }),
            None => Err(format!("the step has {} mode{}, not {mode}", modes.len(), if modes.len() == 1 { "" } else { "s" })),
        }
    };
    Ok(match (&requirement.quantity, r.kind()) {
        (LimitedQuantity::Field { field, set, take }, _) => return field_reached(s, r, field, set.as_deref(), *take),
        (LimitedQuantity::Reaction { set, part, about }, _) => return reaction_reached(s, r, set, *part, about.unwrap_or_default(), toward),
        (LimitedQuantity::Frequency { mode }, Kind::Frequency(f)) => mode_value(*mode, &|m| m.frequency, &f.modes),
        (LimitedQuantity::Buckling { mode }, Kind::Buckling(b)) => mode_value(*mode, &|m| m.eigenvalue, &b.modes),
        (LimitedQuantity::Frequency { .. }, _) => Err("the step gives no natural frequencies".into()),
        (LimitedQuantity::Buckling { .. }, _) => Err("the step gives no buckling factors".into()),
    })
}

/// The solve's own warnings.
fn warnings(r: &StepResult) -> &[String] {
    match r.kind() {
        Kind::Static(x) => &x.warnings,
        Kind::Frequency(x) => &x.warnings,
        Kind::Buckling(x) => &x.warnings,
        Kind::Explicit(x) => &x.warnings,
        Kind::Heat(x) => &x.warnings,
        _ => &[],
    }
}

/// How a stress was read. The order matters: opposite stresses in neighbouring elements cancel in the
/// average, so the von Mises stress of the average can lie well below the elements' own.
const AVERAGED: &str = "the stress tensors of the elements at a node are averaged first, across materials too, and the value is taken from the average; an element's own stress can be higher";

/// Whether a field is taken from the nodal average of the elements' stresses.
fn from_stresses(field: Field) -> bool {
    matches!(
        field,
        Field::VonMises
            | Field::MaxPrincipal
            | Field::MidPrincipal
            | Field::MinPrincipal
            | Field::StressXx
            | Field::StressYy
            | Field::StressZz
            | Field::StressXy
            | Field::StressXz
            | Field::StressYz
            | Field::SafetyFactor
            | Field::FatigueLogLife
            | Field::FatigueDamage
            | Field::FatigueSafetyFactor
    )
}

/// An infinite value is written as "infinity", as in the other results replies.
fn number(v: f64) -> Value {
    if v == f64::INFINITY { json!("infinity") } else { json!(v) }
}

fn row(s: &Session, name: &str, r: &DesignRequirement, step: &str) -> Result<Value> {
    let display = s.units();
    let quantity = quantity_of(&r.quantity);
    let show = |v: f64| if v.is_finite() { quantity.map_or(v, |q| shown(q, v, display)) } else { v };
    let mut out = json!({"requirement": name, "step": step, "bound": r.bound, "limit": show(r.limit), "factor": r.factor,
        "unit": quantity.and_then(|q| unit_of(q, display)), "value": null, "margin": null});
    let evaluated = if s.model.step(step).is_none() {
        Err(format!("step `{step}` is not in the model"))
    } else {
        match s.latest_result(step) {
            None => Err("the step is not solved".into()),
            Some((_, false)) => Err("the result is stale: the model changed since the step was solved".into()),
            Some((result, true)) => {
                out["warnings"] = json!(warnings(result));
                reached(s, result, r)?
            }
        }
    };
    let assessed = evaluated.and_then(|x| r.assess(x.value).map(|a| (x, a)).ok_or_else(|| "the value is not a number".to_string()));
    // The nodal values have a shell's top surface alone. An answer that would pass is one only when
    // the shells' own corners pass too, on both surfaces.
    let assessed = assessed.and_then(|(x, a)| match x.shells {
        Some(corner) if a.met && r.assess(corner).is_none_or(|own| !own.met) => {
            let unit = quantity.and_then(|q| unit_of(q, display)).map(|u| format!(" {u}")).unwrap_or_default();
            let text = |v: f64| fieldcraft_model::units::format_number(show(v));
            Err(format!(
                "the nodal value of {}{unit} would meet it, but that is a shell's top surface alone, and a shell reaches {}{unit} at a corner of its own, on one of its two surfaces. Read both with solve.probe and `elements`",
                text(x.value),
                text(corner)
            ))
        }
        _ => Ok((x, a)),
    });
    match assessed {
        Err(reason) => {
            out["status"] = json!("not_evaluated");
            out["reason"] = json!(reason);
        }
        Ok((x, a)) => {
            out["status"] = json!(if a.met { "met" } else { "not_met" });
            out["value"] = number(show(x.value));
            let temperature = quantity == Some(Quantity::Temperature);
            match a.margin.filter(|_| !temperature) {
                Some(m) => out["margin"] = number(m),
                None if temperature => out["margin_note"] = json!("a ratio of temperatures depends on their unit's zero"),
                None if r.limit == 0.0 => out["margin_note"] = json!("there is no ratio to a limit of 0"),
                None => out["margin_note"] = json!("the value is on the safe side of 0"),
            }
            if let Some(node) = x.node {
                out["node"] = json!(node);
                out["xyz"] = json!(s.model.node(node).map(|n| crate::results::shown_all(Quantity::Length, n.xyz, display)));
            }
            if let Some(n) = x.nodes {
                out["nodes"] = json!(n);
            }
            for (key, n) in [("nodes_without_value", x.without_value), ("frames_without_field", x.frames_without_field)] {
                if n > 0 {
                    out[key] = json!(n);
                }
            }
            if x.averaged {
                out["averaged"] = json!(AVERAGED);
            }
            if let Some(k) = x.frame {
                out["frame"] = json!(k);
            }
        }
    }
    Ok(out)
}

/// The steps `r` is evaluated for: those it names, else every one of the model's that can give its
/// quantity.
fn steps_of<'a>(m: &'a Model, r: &'a DesignRequirement) -> Vec<&'a str> {
    if r.steps.is_empty() {
        m.steps().iter().filter(|s| gives(&s.procedure, &r.quantity)).map(|s| s.name.as_str()).collect()
    } else {
        r.steps.iter().map(String::as_str).collect()
    }
}

fn report(s: &Session, p: &Value) -> Result<Value> {
    let names: Option<Vec<String>> = super::opt::<Option<Vec<String>>>(p, "names")?.flatten().filter(|n| !n.is_empty());
    let all = s.model.design_requirements();
    let chosen: Vec<(&String, &DesignRequirement)> = match &names {
        None => all.iter().collect(),
        Some(names) => {
            names.iter().map(|n| all.get_key_value(n).ok_or_else(|| EngineError::Params(format!("no requirement `{n}`")))).collect::<Result<_>>()?
        }
    };
    let mut rows = Vec::new();
    for (name, r) in chosen {
        fieldcraft_model::progress::check()?;
        let steps = steps_of(&s.model, r);
        if steps.is_empty() {
            let quantity = quantity_of(&r.quantity);
            let limit = quantity.map_or(r.limit, |q| shown(q, r.limit, s.units()));
            rows.push(json!({"requirement": name, "step": null, "bound": r.bound, "limit": limit, "factor": r.factor,
                "unit": quantity.and_then(|q| unit_of(q, s.units())), "value": null, "margin": null,
                "status": "not_evaluated", "reason": "the model has no step that gives this quantity"}));
        }
        for step in steps {
            rows.push(row(s, name, r, step)?);
        }
    }
    let count = |status: &str| rows.iter().filter(|r| r["status"] == status).count();
    let (met, not_met, not_evaluated) = (count("met"), count("not_met"), count("not_evaluated"));
    let mut kinds: BTreeMap<&str, usize> = BTreeMap::new();
    for e in s.model.elements().values() {
        *kinds.entry(e.kind.name()).or_default() += 1;
    }
    let design = s.sources.design.as_ref().map(|d| json!({"path": d.path(), "sha256": d.sha256()}));
    Ok(json!({
        "summary": {"met": met, "not_met": not_met, "not_evaluated": not_evaluated},
        "all_met": met > 0 && not_met == 0 && not_evaluated == 0,
        "rows": rows,
        "record": {"fieldcraft": env!("CARGO_PKG_VERSION"), "design": design, "nodes": s.model.nodes().len(), "elements": kinds},
    }))
}

#[cfg(test)]
mod tests;
