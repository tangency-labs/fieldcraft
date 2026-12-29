//! `model.check.cantilever`: the beam estimates of a solid cantilever's end displacement under a
//! transverse end force, from the model as it is, and the solved end displacement beside them.
//!
//! Bending alone gives δ = P L³ / (3 E I) and the shear of the section adds P L / (κ G A) (S. P.
//! Timoshenko, *Strength of Materials*, Part I, 3rd ed., Van Nostrand 1955, ch. V). κ is the
//! analyst's choice (5/6 is the common value of a rectangle), so the shear term is given only for
//! a factor they enter. Both are approximations of a solid: its fixed face also holds the section's
//! lateral contraction. A large gap points to the mesh (a few linear elements through the depth
//! bend far too stiffly) or to a model that is not this beam, a gap of a percent or so to the
//! beam model.

use serde_json::{Value, json};

use super::reference_bar::{along, connections, material, on_end, on_end_corners, stale_sets, support};
use super::{opt, req};
use crate::prism::{self, Prism, dot};
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, Result, Session};
use fieldcraft_model::loads::{Distribution, Load};
use fieldcraft_model::{Elastic, Error, Model, Procedure, Step};

pub const CANTILEVER: CommandSpec = CommandSpec {
    id: "model.check.cantilever",
    label: "Check Cantilever",
    params: r#"{"step": "Load", "root": "clamped", "end": "tip", "shear_factor"?: 0.8333} — the beam estimates of a solid cantilever's end displacement, without solving or changing the model: bending P L³/(3 E I) and, with a `shear_factor` κ (above 0, at most 1; 5/6 is the common value of a rectangle), the shear term P L/(κ G A) and their sum `total`. Values are signed along `direction`, the side of the section the force acts along, taken positive along its global axis. Both are approximations for a solid. They apply to a linear static step of one straight solid bar of rectangular section, held at the whole root face (set `root`), with a force spread evenly over the whole opposite face (set `end`; total forces and tractions, added up) along one side of the section, one isotropic material with constant stiffness, and nothing else acting. The section is read from every free face of the mesh, not from a bounding box. `applies` is false otherwise, with every `reasons` and no estimate. `inputs` lists each number used (length, depth along the force, width, area, second moment of area I, E, G, load) and where it comes from. With a result of the step, `status` is `compared`: `computed` is the area-weighted mean displacement of the end face (not the largest one anywhere), and `difference` and `relative_error` compare it with the bending estimate and with the total. `status` is `unsolved` before a solve and `stale` when the model changed since (no differences then). A query: not journalled"#,
    form: Some(super::forms::CHECK_CANTILEVER),
    kind: CommandKind::Session,
    requires: &[Requirement::Step, Requirement::Set],
    run: cantilever,
};

/// Young's modulus and Poisson's ratio of material `name`, when it is isotropic. (They are constant:
/// the temperature tables a material may have are of other properties.)
pub(super) fn stiffness(m: &Model, name: &str) -> std::result::Result<(f64, f64), String> {
    let material = m.material(name).ok_or_else(|| format!("material `{name}` is missing"))?;
    match material.elastic {
        Some(Elastic::Isotropic { young, poisson }) => Ok((young, poisson)),
        Some(Elastic::EngineeringConstants { .. }) => Err(format!("material `{name}` is orthotropic")),
        None => Err(format!("material `{name}` has no elastic constants")),
    }
}

/// The end force and the side of the section it acts along.
struct EndForce {
    /// The unit vector along that side, positive along its global axis.
    direction: [f64; 3],
    force: f64,
    /// The section's side along the force and across it.
    depth: f64,
    width: f64,
    loads: Vec<String>,
}

/// The force of the step's loads on the end face; why it is not one along a side of the section.
fn end_force(m: &Model, step: &Step, beam: &Prism) -> std::result::Result<EndForce, Vec<String>> {
    let (mut sum, mut loads, mut other) = ([0.0; 3], Vec::new(), Vec::new());
    for name in &step.loads {
        let Some(load) = m.load(name) else { continue };
        let vector = match load {
            Load::Traction { set, vector } if on_end(m, set, beam) => Some(vector.map(|t| t * beam.area)),
            // On the four corners of one quadrilateral end a total is shared as a uniform traction's is.
            Load::Force { target, vector, distribution: Distribution::Total }
                if target.set().is_some_and(|s| on_end(m, s, beam) || on_end_corners(m, s, beam)) =>
            {
                Some(*vector)
            }
            _ => None,
        };
        match vector {
            Some(_) if m.load_amplitude(name).is_some() => other.push(format!("load `{name}` follows an amplitude")),
            Some(v) => {
                for (total, c) in sum.iter_mut().zip(v) {
                    *total += c;
                }
                loads.push(name.clone());
            }
            None => other.push(format!("load `{name}` is not a force spread evenly over the whole end face")),
        }
    }
    if !other.is_empty() {
        return Err(other);
    }
    if loads.is_empty() {
        return Err(vec!["no load acts on the end".into()]);
    }
    let [a, b] = beam.sides;
    let [first, second] = beam.across;
    for (d, depth, width) in [(first, a, b), (second, b, a)] {
        if sum != [0.0; 3] && along(sum, d) {
            let largest = d.iter().fold(0.0_f64, |m, c| if c.abs() > m.abs() { *c } else { m });
            let direction = if largest < 0.0 { d.map(|c| -c) } else { d };
            return Ok(EndForce { direction, force: dot(sum, direction), depth, width, loads });
        }
    }
    Err(vec!["the end force is zero, or not along one side of the section".into()])
}

fn cantilever(s: &mut Session, p: &Value) -> Result<Value> {
    let (name, root, end): (String, String, String) = (req(p, "step")?, req(p, "root")?, req(p, "end")?);
    let factor: Option<f64> = opt(p, "shear_factor")?;
    if factor.is_some_and(|k| !(k > 0.0 && k <= 1.0)) {
        return Err(crate::EngineError::invalid("shear_factor", "must be above 0 and at most 1"));
    }
    let m = &s.model;
    let step = m.step(&name).ok_or_else(|| Error::NotFound(format!("step `{name}`")))?;
    let (root_set, end_set) = (m.resolve_set(&root)?, m.resolve_set(&end)?);

    let mut reasons = Vec::new();
    if !matches!(step.procedure, Procedure::Static {}) {
        reasons.push(format!("step `{name}` is a {} step, not a linear static one", step.procedure.name()));
    }
    reasons.extend(connections(m));
    reasons.extend(stale_sets(m, step, &[&root, &end]));
    let used = material(m).and_then(|name| stiffness(m, &name).map(|constants| (name, constants)));
    reasons.extend(used.as_ref().err().cloned());
    let shape = prism::measure(m, (&root, &root_set), (&end, &end_set));
    reasons.extend(shape.as_ref().err().cloned());
    let load = shape.as_ref().ok().map(|beam| {
        reasons.extend(support(m, step, beam));
        end_force(m, step, beam)
    });
    if let Some(Err(why)) = &load {
        reasons.extend(why.iter().cloned());
    }
    let (Ok((material, (young, poisson))), Ok(beam), Some(Ok(load)), true) = (used, shape, load, reasons.is_empty()) else {
        return Ok(json!({"step": name, "applies": false, "reasons": reasons}));
    };

    let inertia = load.width * load.depth.powi(3) / 12.0;
    let shear_modulus = young / (2.0 * (1.0 + poisson));
    let bending = load.force * beam.length.powi(3) / (3.0 * young * inertia);
    let shear = factor.map(|k| load.force * beam.length / (k * shear_modulus * beam.area));
    let total = shear.map(|s| bending + s);
    if !bending.is_finite() || shear.is_some_and(|s| !s.is_finite()) || total.is_some_and(|t| !t.is_finite()) {
        return Err(crate::EngineError::Params("the estimate is beyond the range of a number: give a larger shear_factor or a smaller load".into()));
    }
    let mut out = json!({
        "step": name,
        "applies": true,
        "axis": beam.axis,
        "direction": load.direction,
        "convention": "the force and the displacements are signed along `direction`",
        "note": "beam estimates of a solid: approximations, not its exact displacement",
        "inputs": {
            "length": {"value": beam.length, "from": format!("the distance between the faces of `{root}` and `{end}`")},
            "depth": {"value": load.depth, "from": "the section's side along the force"},
            "width": {"value": load.width, "from": "the section's side across the force"},
            "area": {"value": beam.area, "from": "depth times width"},
            "second_moment": {"value": inertia, "from": "width times depth cubed over 12"},
            "young": {"value": young, "from": format!("material `{material}`")},
            "shear_modulus": {"value": shear_modulus, "from": format!("E/(2(1 + ν)) of material `{material}`")},
            "shear_factor": {"value": factor, "from": if factor.is_some() { "entered" } else { "not entered: no shear term" }},
            "load": {"value": load.force, "from": load.loads.iter().map(|l| format!("load `{l}`")).collect::<Vec<_>>().join(", ")},
        },
        "estimate": {"bending": bending, "shear": shear, "total": total},
        "status": "unsolved",
    });
    let Some((result, current)) = s.latest_result(&name) else { return Ok(out) };
    if !current {
        out["status"] = json!("stale");
        out["note"] = json!("the model changed since the step was solved: solve it again to compare");
        return Ok(out);
    }
    let (Kind::Static(r), None) = (result.kind(), result.grid()) else {
        out["status"] = json!("not_comparable");
        out["note"] = json!("the step was solved without a mesh (on a grid): its nodes are not the beam's");
        return Ok(out);
    };
    let faces: Vec<_> = beam.end_faces.iter().copied().collect();
    let mut computed = 0.0;
    for (label, weight) in m.surface_weights(&faces)? {
        let at = r.nodes.binary_search(&label).ok().and_then(|i| r.displacement.get(i));
        let u = at.ok_or_else(|| Error::NotFound(format!("the displacement of node {label}")))?;
        computed += weight * dot(*u, load.direction) / beam.area;
    }
    // The force is not zero, so neither estimate is.
    let (off, share) = (|e: f64| computed - e, |e: f64| (computed - e) / e.abs());
    out["status"] = json!("compared");
    out["computed"] = json!(computed);
    out["difference"] = json!({"bending": off(bending), "total": total.map(off)});
    out["relative_error"] = json!({"bending": share(bending), "total": total.map(share)});
    Ok(out)
}

#[cfg(test)]
mod tests;
