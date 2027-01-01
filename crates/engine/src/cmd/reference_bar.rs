//! `model.check.bar`: the closed-form extension, stress and support reaction of a uniform bar
//! under an axial end load, from the model as it is, before (or without) solving it, and beside
//! the solved values once there are some.
//!
//! The formulas are the elementary ones of a prismatic bar in uniform axial stress: F = σ A,
//! u = F L / (E A), R = −F (S. P. Timoshenko, *Strength of Materials*, Part I, 3rd ed.,
//! Van Nostrand 1955, ch. I). They hold where nothing holds the section's lateral contraction,
//! which a fixed end does unless ν = 0. So the check asks for exactly that case and says what does
//! not fit instead of quoting a number for another problem.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};

use super::{opt, req};
use crate::prism::{self, Prism, cross, dot};
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, Result, Session};
use fieldcraft_model::bcs::BoundaryCondition;
use fieldcraft_model::loads::{Distribution, Load};
use fieldcraft_model::{Elastic, Error, Model, Procedure, SectionKind, Step};

pub const BAR: CommandSpec = CommandSpec {
    id: "model.check.bar",
    label: "Check Uniform Bar",
    params: r#"{"step": "Load", "root": "left", "end": "right", "expected_load"?: "-2.4 kN"} — the closed-form answer of a uniform bar, without solving or changing the model: the axial force F, stress σ = F/A, end displacement u = F L/(E A) and support reaction R = −F, all signed along `axis` (the unit vector from the root to the end). It applies to a linear static step of one straight solid bar of rectangular section, held at the whole root face (set `root`), with a uniform axial load on the whole opposite face (set `end`; pressures, axial tractions and axial total forces, added up), one isotropic material with constant stiffness and ν = 0, and nothing else acting. The section is read from every free face of the mesh, not from a bounding box. `applies` is false otherwise, with every `reasons` it is not such a bar and no predicted value. `inputs` lists each number used and where it comes from; an `expected_load` (the axial force you expect, positive along the axis) replaces the model's load in the prediction, and both are shown. With a result of the step, `status` is `compared`: `computed` has the mean axial displacement of the end's nodes, the root's summed axial reaction and the mean axial nodal stress (with their smallest and largest node values) and `difference` computed less predicted, with `relative_error` (null where the prediction is zero). `status` is `unsolved` before a solve and `stale` when the model changed since (no differences then). A query: not journalled"#,
    form: Some(super::forms::CHECK_BAR),
    kind: CommandKind::Session,
    requires: &[Requirement::Step, Requirement::Set],
    run: bar,
};

/// What acts between parts or on top of the elements anywhere in the model.
pub(super) fn connections(m: &Model) -> Vec<String> {
    let mut out = Vec::new();
    let mut list = |what: &str, names: Vec<&String>| out.extend(names.into_iter().map(|n| format!("{what} `{n}` acts on the model")));
    list("coupling", m.couplings().keys().collect());
    list("contact", m.contacts().keys().collect());
    list("tie", m.ties().keys().collect());
    list("bond", m.bonds().keys().collect());
    list("cyclic symmetry", m.cyclic_symmetries().keys().collect());
    list("point mass", m.masses().keys().collect());
    list("spring", m.springs().keys().collect());
    list("connector", m.connectors().keys().collect());
    list("initial field", m.initial_fields().keys().collect());
    out
}

/// The sets among `named`, and those that `step` reads, whose labels are of a mesh a remesh
/// replaced: they name other elements now, even where the shape still fits.
pub(super) fn stale_sets(m: &Model, step: &Step, named: &[&str]) -> Vec<String> {
    let used = |name: &str| named.contains(&name) || m.step_uses_set(step, name);
    let stale = m.sets().iter().filter_map(|(name, set)| set.stale.as_ref().map(|why| (name, why)));
    stale.filter(|(name, _)| used(name)).map(|(name, why)| format!("set `{name}` lists labels, but {why}: define it again")).collect()
}

/// Whether `v` is along `d` (a unit vector), either way; of any size, as its squares may not be numbers.
pub(super) fn along(v: [f64; 3], d: [f64; 3]) -> bool {
    let largest = v.iter().fold(0.0_f64, |m, c| m.max(c.abs()));
    if largest == 0.0 {
        return true;
    }
    let v = v.map(|c| c / largest);
    let off = cross(v, d);
    dot(off, off).sqrt() <= f64::EPSILON.sqrt() * dot(v, d).abs()
}

/// The name of the one material of the solid sections that cover the whole mesh.
pub(super) fn material(m: &Model) -> std::result::Result<String, String> {
    let mut covered = BTreeSet::new();
    let mut found: Option<&str> = None;
    for (name, section) in m.sections() {
        if !matches!(section.kind, SectionKind::Solid {}) {
            return Err(format!("section `{name}` is not a solid section"));
        }
        if found.is_some_and(|f| f != section.material) {
            return Err("the sections have more than one material".into());
        }
        found = Some(&section.material);
        let elements: BTreeSet<u32> = m.resolve_set(&section.set).map_err(|e| e.to_string())?.elements.into_iter().collect();
        // One section per element: a set that repeats another section's elements is a model that is not valid.
        if !covered.is_disjoint(&elements) {
            return Err(format!("section `{name}` shares elements with another section"));
        }
        covered.extend(elements);
    }
    if covered.len() < m.elements().len() {
        return Err("some elements have no section".into());
    }
    found.map(str::to_string).ok_or_else(|| "the bar has no section".into())
}

/// Young's modulus of the bar's material `name`, when it is isotropic and constant with ν = 0.
fn stiffness(m: &Model, name: &str) -> std::result::Result<f64, String> {
    let material = m.material(name).ok_or_else(|| format!("material `{name}` is missing"))?;
    match material.elastic {
        Some(Elastic::Isotropic { young, poisson: 0.0 }) => Ok(young),
        Some(Elastic::Isotropic { poisson, .. }) => Err(format!(
            "material `{name}` has ν = {poisson}: the held root keeps the section from contracting there, and the formulas are for free contraction (ν = 0)"
        )),
        Some(Elastic::EngineeringConstants { .. }) => Err(format!("material `{name}` is orthotropic")),
        None => Err(format!("material `{name}` has no elastic constants")),
    }
}

/// Why the step's supports, together, are not the root face held in every direction.
pub(super) fn support(m: &Model, step: &Step, bar: &Prism) -> Vec<String> {
    let mut out = Vec::new();
    // The held translations of each root node: several conditions may share them out.
    let mut held: BTreeMap<u32, [bool; 3]> = BTreeMap::new();
    for name in &step.boundary_conditions {
        let Some(bc) = m.boundary_condition(name) else { continue };
        if m.boundary_condition_amplitude(name).is_some() {
            out.push(format!("boundary condition `{name}` follows an amplitude"));
            continue;
        }
        let holds = match bc {
            BoundaryCondition::Fixed { .. } => true,
            BoundaryCondition::Displacement { .. } => !bc.drives(),
            _ => false,
        };
        let nodes = bc.target().set().and_then(|s| m.resolve_set(s).ok()).map(|s| s.nodes).unwrap_or_default();
        if !holds || nodes.is_empty() || !nodes.iter().all(|n| bar.root_nodes.contains(n)) {
            out.push(format!("boundary condition `{name}` does something else than hold the root face"));
            continue;
        }
        for n in nodes {
            for (dof, h) in (1..=3).zip(held.entry(n).or_default()) {
                *h |= bc.dofs().contains(dof);
            }
        }
    }
    if step.boundary_conditions.is_empty() {
        out.push("nothing holds the root".into());
    } else if out.is_empty() && !bar.root_nodes.iter().all(|n| held.get(n) == Some(&[true; 3])) {
        out.push("the whole root face is not held in all three directions".into());
    }
    out
}

/// Whether set `set` is the whole end face.
pub(super) fn on_end(m: &Model, set: &str, bar: &Prism) -> bool {
    m.resolve_set(set).is_ok_and(|s| s.faces.len() == bar.end_faces.len() && s.faces.iter().all(|f| bar.end_faces.contains(f)))
}

/// Whether set `set` is the four corner nodes of the end alone, which a total shares equally: a
/// uniform traction's shares where the end is one quadrilateral face, not where it is two triangles.
pub(super) fn on_end_corners(m: &Model, set: &str, bar: &Prism) -> bool {
    m.resolve_set(set).is_ok_and(|s| {
        s.faces.is_empty()
            && s.elements.is_empty()
            && bar.end_faces.len() == 1
            && bar.end_nodes.len() == 4
            && s.nodes.len() == 4
            && s.nodes.iter().all(|n| bar.end_nodes.contains(n))
    })
}

/// The axial force of the step's loads (positive along the axis) and the loads it comes from;
/// why any of them is not a uniform axial load on the end face.
pub(super) fn axial_load(m: &Model, step: &Step, bar: &Prism) -> std::result::Result<(f64, Vec<String>), Vec<String>> {
    let axial = |v: [f64; 3]| along(v, bar.axis).then(|| dot(v, bar.axis));
    let (mut force, mut from, mut other) = (0.0, Vec::new(), Vec::new());
    for name in &step.loads {
        let Some(load) = m.load(name) else { continue };
        let part = match load {
            Load::Pressure { set, magnitude } if on_end(m, set, bar) => Some(-magnitude * bar.area),
            Load::Traction { set, vector } if on_end(m, set, bar) => axial(*vector).map(|t| t * bar.area),
            Load::Force { target, vector, distribution: Distribution::Total } if target.set().is_some_and(|s| on_end(m, s, bar)) => axial(*vector),
            // A node-only total on the four corners of the end face shares it equally: as a uniform traction.
            Load::Force { target, vector, distribution: Distribution::Total } if target.set().is_some_and(|s| on_end_corners(m, s, bar)) => {
                axial(*vector)
            }
            _ => None,
        };
        match part {
            Some(_) if m.load_amplitude(name).is_some() => other.push(format!("load `{name}` follows an amplitude")),
            Some(f) => {
                force += f;
                from.push(name.clone());
            }
            None => other.push(format!("load `{name}` is not a uniform axial load on the whole end face")),
        }
    }
    if from.is_empty() && other.is_empty() {
        other.push("no load acts on the end".into());
    }
    if other.is_empty() { Ok((force, from)) } else { Err(other) }
}

fn bar(s: &mut Session, p: &Value) -> Result<Value> {
    let (name, root, end): (String, String, String) = (req(p, "step")?, req(p, "root")?, req(p, "end")?);
    let entered: Option<f64> = opt(p, "expected_load")?;
    let m = &s.model;
    let step = m.step(&name).ok_or_else(|| Error::NotFound(format!("step `{name}`")))?;
    let (root_set, end_set) = (m.resolve_set(&root)?, m.resolve_set(&end)?);

    let mut reasons = Vec::new();
    if !matches!(step.procedure, Procedure::Static {}) {
        reasons.push(format!("step `{name}` is a {} step, not a linear static one", step.procedure.name()));
    }
    reasons.extend(connections(m));
    reasons.extend(stale_sets(m, step, &[&root, &end]));
    let used = material(m).and_then(|name| stiffness(m, &name).map(|young| (name, young)));
    let shape = prism::measure(m, (&root, &root_set), (&end, &end_set));
    let load = shape.as_ref().ok().map(|bar| {
        reasons.extend(support(m, step, bar));
        axial_load(m, step, bar)
    });
    reasons.extend(used.as_ref().err().cloned());
    reasons.extend(shape.as_ref().err().cloned());
    if let Some(Err(why)) = &load {
        reasons.extend(why.iter().cloned());
    }
    let (Ok((material, young)), Ok(bar), Some(Ok((model_force, loads))), true) = (used, shape, load, reasons.is_empty()) else {
        return Ok(json!({"step": name, "applies": false, "reasons": reasons}));
    };

    // Shown beside an expected load too, which does not make up for it.
    if !model_force.is_finite() {
        return Err(crate::EngineError::Params("the sum of the step's loads is beyond the range of a number".into()));
    }
    let force = entered.unwrap_or(model_force);
    let predicted = [force * bar.length / (young * bar.area), -force, force / bar.area];
    if !predicted.iter().all(|v| v.is_finite()) {
        return Err(crate::EngineError::Params(
            "the predicted displacement or stress is beyond the range of a number: give a smaller expected load".into(),
        ));
    }
    let named = |v: [Option<f64>; 3]| json!({"displacement": v[0], "reaction": v[1], "stress": v[2]});
    let mut out = json!({
        "step": name,
        "applies": true,
        "axis": bar.axis,
        "convention": format!("values are signed along the axis from `{root}` to `{end}`; the reaction is the force the support exerts on the bar"),
        "inputs": {
            "length": {"value": bar.length, "from": format!("the distance between the faces of `{root}` and `{end}`")},
            "sides": {"value": bar.sides, "from": "the planes of the mesh's side faces"},
            "area": {"value": bar.area, "from": "the product of the sides"},
            "young": {"value": young, "from": format!("material `{material}`")},
            "model_load": {"value": model_force, "from": loads.iter().map(|l| format!("load `{l}`")).collect::<Vec<_>>().join(", ")},
            "expected_load": {"value": entered, "from": if entered.is_some() { "entered" } else { "not entered" }},
        },
        "load_used": if entered.is_some() { "expected_load" } else { "model_load" },
        "predicted": named(predicted.map(Some)),
        "strain": force / (young * bar.area),
        "status": "unsolved",
    });
    let Some((result, current)) = s.latest_result(&name) else { return Ok(out) };
    if !current {
        out["status"] = json!("stale");
        out["note"] = json!("the model changed since the step was solved: solve it again to compare");
        return Ok(out);
    }
    // A grid result is of Static too, but its samples are not the bar's nodes.
    let (Kind::Static(r), None) = (result.kind(), result.grid()) else {
        out["status"] = json!("not_comparable");
        out["note"] = json!("the step was solved without a mesh (on a grid): its nodes are not the bar's");
        return Ok(out);
    };
    let at = |values: &[[f64; 3]], nodes: &BTreeSet<u32>| -> Vec<f64> {
        nodes.iter().filter_map(|n| values.get(r.nodes.binary_search(n).ok()?)).map(|v| dot(*v, bar.axis)).collect()
    };
    let displacement = at(&r.displacement, &bar.end_nodes);
    // σ along the axis: n · S n.
    let stress: Vec<f64> = r
        .stress
        .iter()
        .map(|t| {
            let [x, y, z] = bar.axis;
            t[0] * x * x + t[1] * y * y + t[2] * z * z + 2.0 * (t[3] * x * y + t[4] * x * z + t[5] * y * z)
        })
        .collect();
    let mean = |v: &[f64]| (!v.is_empty()).then(|| v.iter().sum::<f64>() / v.len() as f64);
    let range =
        |v: &[f64]| (!v.is_empty()).then(|| [v.iter().copied().fold(f64::INFINITY, f64::min), v.iter().copied().fold(f64::NEG_INFINITY, f64::max)]);
    let computed = [mean(&displacement), Some(at(&r.reaction, &bar.root_nodes).iter().sum()), mean(&stress)];
    let mut difference = [None; 3];
    let mut relative = [None; 3];
    for (k, (c, p)) in computed.iter().zip(predicted).enumerate() {
        let d = c.map(|c| c - p);
        if let (Some(a), Some(b)) = (difference.get_mut(k), relative.get_mut(k)) {
            *a = d;
            // Nothing is relative to zero.
            *b = d.filter(|_| p != 0.0).map(|d| d / p.abs());
        }
    }
    out["status"] = json!("compared");
    out["computed"] = named(computed);
    out["computed"]["displacement_range"] = json!(range(&displacement));
    out["computed"]["stress_range"] = json!(range(&stress));
    out["difference"] = named(difference);
    out["relative_error"] = named(relative);
    Ok(out)
}

#[cfg(test)]
mod tests;
