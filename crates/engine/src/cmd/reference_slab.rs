//! `model.check.slab`: the closed-form temperature, heat flux and end heat rates of a slab held at
//! two temperatures, from the model as it is, before (or without) solving it, and beside the
//! solved values once there are some.
//!
//! Steady conduction through a plane wall of constant conductivity without sources, its sides
//! insulated: T(x) = T₀ + (T₁ − T₀) x/L and q = k (T₀ − T₁)/L (F. P. Incropera and D. P. DeWitt,
//! *Fundamentals of Heat and Mass Transfer*, ch. 3, "The plane wall"). The balance of a heat step
//! says nothing about the direction of the heat, and the middle temperature nothing about its
//! amount: the check compares the flux and each end's rate, with their signs.

use std::collections::BTreeSet;

use serde_json::{Value, json};

use super::reference_bar::{connections, material, stale_sets};
use super::req;
use crate::prism::{self, Prism, dot};
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, Result, Session};
use fieldcraft_model::bcs::BoundaryCondition;
use fieldcraft_model::loads::Load;
use fieldcraft_model::materials::Directional;
use fieldcraft_model::{Error, Model, Procedure, Step};

pub const SLAB: CommandSpec = CommandSpec {
    id: "model.check.slab",
    label: "Check Heat Slab",
    params: r#"{"step": "Heat", "root": "left", "end": "right"} — the closed-form answer of steady heat conduction through a slab, without solving or changing the model: the temperature T(x) = T0 + (T1 − T0) x/L from the root face (T0) to the end face (T1), the heat flux q = k (T0 − T1)/L, positive along `axis` (the unit vector from the root to the end), and the heat rate each end supplies to the slab (`root_rate` = q A, `end_rate` = −q A: positive heats the slab, as the reactions of a heat step do). It applies to a steady heat transfer step of one straight solid slab of rectangular section with one constant, isotropic conductivity, one temperature held on each whole end face, and no heat flux, convection, radiation, source or connection (its sides are then insulated). The section is read from every free face of the mesh, not from a bounding box or a node count. `applies` is false otherwise, with every `reasons` and no predicted value. `inputs` lists each number used and where it comes from. With a result of the step, `status` is `compared`: `computed` has the mean axial flux at the nodes with its range, the summed reaction of each end, and `balance` (the sum of both, which is near zero whatever the direction of the heat); `difference` is computed less predicted, with the node whose temperature is furthest from T(x); `relative_error` is null where the prediction is zero. `status` is `unsolved` before a solve and `stale` when the model changed since (no differences then). A query: not journalled"#,
    form: Some(super::forms::CHECK_SLAB),
    kind: CommandKind::Session,
    requires: &[Requirement::Step, Requirement::Set],
    run: slab,
};

/// The constant isotropic conductivity of material `name`.
fn conductivity(m: &Model, name: &str) -> std::result::Result<f64, String> {
    let material = m.material(name).ok_or_else(|| format!("material `{name}` is missing"))?;
    // Only a conductivity that follows the temperature changes the answer; the capacity tables do not.
    if material.temperature_dependent.as_ref().is_some_and(|t| t.conductivity.is_some()) {
        return Err(format!("material `{name}` has a conductivity that follows the temperature"));
    }
    match material.thermal.as_ref().and_then(|t| t.conductivity) {
        Some(Directional::Isotropic(k)) => Ok(k),
        Some(Directional::Orthotropic(_)) => Err(format!("material `{name}` conducts differently along its axes")),
        None => Err(format!("material `{name}` has no conductivity")),
    }
}

/// One end's held temperature and the condition that holds it.
type Held = Option<(f64, String)>;

/// The temperatures held on the root and the end faces; why the step's conditions and loads are
/// not those two alone.
fn ends(m: &Model, step: &Step, slab: &Prism, [root, end]: [&str; 2]) -> std::result::Result<[(f64, String); 2], Vec<String>> {
    let mut why = Vec::new();
    let mut held: [Held; 2] = [None, None];
    for name in &step.boundary_conditions {
        // A heat step ignores the mechanical conditions.
        let Some(BoundaryCondition::Temperature { target, value }) = m.boundary_condition(name) else { continue };
        let nodes = target.set().and_then(|s| m.resolve_set(s).ok()).map(|s| s.nodes).unwrap_or_default();
        let covers = |face: &BTreeSet<u32>| nodes.len() == face.len() && nodes.iter().all(|n| face.contains(n));
        let [at_root, at_end] = &mut held;
        let place = if covers(&slab.root_nodes) {
            at_root
        } else if covers(&slab.end_nodes) {
            at_end
        } else {
            why.push(format!("temperature `{name}` is not held on one whole end face"));
            continue;
        };
        if m.boundary_condition_amplitude(name).is_some() {
            why.push(format!("temperature `{name}` follows an amplitude"));
        }
        if place.replace((*value, name.clone())).is_some() {
            why.push(format!("temperature `{name}` is a second one on the same end"));
        }
    }
    for name in &step.loads {
        if let Some(Load::SurfaceFlux { .. } | Load::Convection { .. } | Load::Radiation { .. } | Load::HeatSource { .. }) = m.load(name) {
            why.push(format!("load `{name}` brings heat in or takes it out"));
        }
    }
    let [at_root, at_end] = held;
    for (set, held) in [(root, &at_root), (end, &at_end)] {
        if held.is_none() {
            why.push(format!("no temperature is held on the whole face of `{set}`"));
        }
    }
    match (at_root, at_end) {
        (Some(a), Some(b)) if why.is_empty() => Ok([a, b]),
        _ => Err(why),
    }
}

fn slab(s: &mut Session, p: &Value) -> Result<Value> {
    let (name, root, end): (String, String, String) = (req(p, "step")?, req(p, "root")?, req(p, "end")?);
    let m = &s.model;
    let step = m.step(&name).ok_or_else(|| Error::NotFound(format!("step `{name}`")))?;
    let (root_set, end_set) = (m.resolve_set(&root)?, m.resolve_set(&end)?);

    let mut reasons = Vec::new();
    match &step.procedure {
        Procedure::HeatTransfer { transient: None } => {}
        Procedure::HeatTransfer { .. } => reasons.push(format!("step `{name}` is transient: the formulas are for the steady state")),
        other => reasons.push(format!("step `{name}` is a {} step, not a steady heat transfer one", other.name())),
    }
    reasons.extend(connections(m));
    reasons.extend(stale_sets(m, step, &[&root, &end]));
    let used = material(m).and_then(|name| conductivity(m, &name).map(|k| (name, k)));
    reasons.extend(used.as_ref().err().cloned());
    let shape = prism::measure(m, (&root, &root_set), (&end, &end_set));
    reasons.extend(shape.as_ref().err().cloned());
    let held = shape.as_ref().ok().map(|slab| ends(m, step, slab, [&root, &end]));
    if let Some(Err(why)) = &held {
        reasons.extend(why.iter().cloned());
    }
    let (Ok((material, k)), Ok(slab), Some(Ok([(t0, bc0), (t1, bc1)])), true) = (used, shape, held, reasons.is_empty()) else {
        return Ok(json!({"step": name, "applies": false, "reasons": reasons}));
    };

    let flux = k * (t0 - t1) / slab.length;
    let rate = flux * slab.area;
    let predicted = [flux, rate, -rate];
    if !(flux.is_finite() && rate.is_finite()) {
        return Err(crate::EngineError::Params(
            "the predicted heat is beyond the range of a number: check the conductivity and the temperatures".into(),
        ));
    }
    let named = |v: [Option<f64>; 3]| json!({"flux": v[0], "root_rate": v[1], "end_rate": v[2]});
    let mut out = json!({
        "step": name,
        "applies": true,
        "axis": slab.axis,
        "convention": format!("the flux is positive from `{root}` to `{end}`; an end's rate is positive where it heats the slab"),
        "inputs": {
            "length": {"value": slab.length, "from": format!("the distance between the faces of `{root}` and `{end}`")},
            "sides": {"value": slab.sides, "from": "the planes of the mesh's side faces"},
            "area": {"value": slab.area, "from": "the product of the sides"},
            "conductivity": {"value": k, "from": format!("material `{material}`")},
            "root_temperature": {"value": t0, "from": format!("boundary condition `{bc0}`")},
            "end_temperature": {"value": t1, "from": format!("boundary condition `{bc1}`")},
        },
        "predicted": named(predicted.map(Some)),
        "status": "unsolved",
    });
    out["predicted"]["middle_temperature"] = json!(0.5 * t0 + 0.5 * t1);
    let Some((result, current)) = s.latest_result(&name) else { return Ok(out) };
    if !current {
        out["status"] = json!("stale");
        out["note"] = json!("the model changed since the step was solved: solve it again to compare");
        return Ok(out);
    }
    let Kind::Heat(r) = result.kind() else { return Ok(out) };
    let supplied = |nodes: &BTreeSet<u32>| -> f64 { nodes.iter().filter_map(|n| r.reaction.get(r.nodes.binary_search(n).ok()?)).sum() };
    let fluxes: Vec<f64> = r.flux.iter().map(|q| dot(*q, slab.axis)).collect();
    let mean = (!fluxes.is_empty()).then(|| fluxes.iter().sum::<f64>() / fluxes.len() as f64);
    let range = fluxes.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| (lo.min(*q), hi.max(*q)));
    let (at_root, at_end) = (supplied(&slab.root_nodes), supplied(&slab.end_nodes));
    // The node whose temperature is furthest from the straight line between the ends.
    let origin = slab.root_nodes.first().and_then(|n| m.node(*n)).map_or(0.0, |n| dot(n.xyz, slab.axis));
    let mut furthest: Option<(u32, f64)> = None;
    for (label, t) in r.nodes.iter().zip(r.temperature()) {
        let Some(node) = m.node(*label) else { continue };
        let off = t - (t0 + (t1 - t0) * (dot(node.xyz, slab.axis) - origin) / slab.length);
        if furthest.is_none_or(|(_, most)| off.abs() > most.abs()) {
            furthest = Some((*label, off));
        }
    }
    let computed = [mean, Some(at_root), Some(at_end)];
    let mut difference = [None; 3];
    let mut relative = [None; 3];
    for (((d, e), c), p) in difference.iter_mut().zip(&mut relative).zip(computed).zip(predicted) {
        *d = c.map(|c| c - p);
        // Nothing is relative to zero.
        *e = d.filter(|_| p != 0.0).map(|d| d / p.abs());
    }
    out["status"] = json!("compared");
    out["computed"] = named(computed);
    out["computed"]["flux_range"] = json!([range.0, range.1]);
    out["computed"]["balance"] = json!(at_root + at_end);
    out["difference"] = named(difference);
    out["difference"]["temperature"] = json!(furthest.map(|(node, off)| json!({"node": node, "value": off})));
    out["relative_error"] = named(relative);
    Ok(out)
}

#[cfg(test)]
mod tests;
