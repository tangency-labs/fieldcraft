//! `model.check.column`: Euler's load of a pinned column modelled as one half of it, from the
//! model as it is, and the solved buckling loads beside it.
//!
//! A straight elastic column of length L, pinned at both ends and pressed along its axis, buckles
//! at P = π² E I / L²; with the shear of the section it is P / (1 + P / (κ G A)) (S. P. Timoshenko
//! and J. M. Gere, *Theory of Elastic Stability*, 2nd ed., McGraw-Hill 1961, §2.1 and §2.17). κ is
//! the analyst's choice, so the second value is given only for a factor they enter.
//!
//! The mesh holds L/2: from the plane of symmetry at midspan to one pinned end. Taking the mesh's
//! length for L makes the load four times too large, so L is entered, and has to be twice what
//! the mesh measures.

use serde_json::{Value, json};

use super::reference_bar::{along, axial_load, connections, material, stale_sets};
use super::reference_cantilever::stiffness;
use super::{opt, req};
use crate::prism::{self, Prism, dot};
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, Result, Session};
use fieldcraft_model::{Error, Model, Procedure, Step};
use fieldcraft_solver::BucklingResult;

pub const COLUMN: CommandSpec = CommandSpec {
    id: "model.check.column",
    label: "Check Column",
    params: r#"{"step": "Buckle", "midspan": "middle", "end": "pinned", "full_length": 240, "shear_factor"?: 0.8333} — Euler's load of a pinned column, π²EI/L², without solving or changing the model, and with a `shear_factor` κ (above 0, at most 1; 5/6 is the common value of a rectangle) the shear-corrected P/(1 + P/(κGA)). The model is one half of the column: a straight solid bar of rectangular section from the plane of symmetry at midspan (the whole face, set `midspan`, held along the axis only) to a pinned end (the whole opposite face, set `end`, held in both directions across the axis and free along it), pressed evenly over that end in a buckling step, of one isotropic material with constant stiffness. `full_length` is the length L of the whole column between its pins and has to be twice the mesh's: it confirms that the face is a mirror and not an end. `applies` is false otherwise, with every `reasons` and no estimate. `inputs` lists each number used and where it comes from; `reference_load` is the load at a factor of 1, as a `force` and a `pressure`. `axes` has one entry per direction the column can bend in, the weaker first (one for a square section): its `second_moment`, the critical `force`, `pressure` and `load_factor` under `euler` and `shear_corrected`, and after a solve `computed` (with its `mode`), the first solved mode that is one half-wave in that direction, or null, with `relative_error` against both estimates. `status` is `compared`, `not_identified` (no solved mode is such a half-wave), `unsolved` or `stale` (the model changed since the solve). `notes` says which modes the symmetry leaves out and whether a shift passed any. An elastic buckling load of a perfect column: not a collapse load or a safe load. A query: not journalled"#,
    form: Some(super::forms::CHECK_COLUMN),
    kind: CommandKind::Session,
    requires: &[Requirement::Step, Requirement::Set],
    run: column,
};

/// How near twice the mesh's length comes to the length entered, relatively: a typed length.
const CONFIRMED: f64 = 1e-6; // unit-factors: a relative tolerance, not a conversion

type V = [f64; 3];

/// Why the step's supports are not a mirror at midspan and a pin at the end, alone.
fn supports(m: &Model, step: &Step, half: &Prism) -> Vec<String> {
    let Some(along) = (0..3).find(|k| along(half.axis, [0, 1, 2].map(|c| if c == *k { 1.0 } else { 0.0 }))) else {
        return vec!["the column does not run along X, Y or Z, so its supports cannot be read".into()];
    };
    let mut out = Vec::new();
    let (mut mirror, mut pin) = ([false; 3], [false; 3]);
    for name in &step.boundary_conditions {
        let Some(bc) = m.boundary_condition(name) else { continue };
        let nodes = bc.target().set().and_then(|s| m.resolve_set(s).ok()).map(|s| s.nodes).unwrap_or_default();
        let whole = |face: &std::collections::BTreeSet<u32>| nodes.len() == face.len() && nodes.iter().all(|n| face.contains(n));
        let held = if whole(&half.root_nodes) {
            &mut mirror
        } else if whole(&half.end_nodes) {
            &mut pin
        } else {
            out.push(format!("boundary condition `{name}` is not on the whole midspan face or the whole pinned end"));
            continue;
        };
        if m.boundary_condition_amplitude(name).is_some() {
            out.push(format!("boundary condition `{name}` follows an amplitude"));
        }
        if bc.drives() || bc.holds_directions() || bc.dofs().is_empty() {
            out.push(format!("boundary condition `{name}` does something else than hold X, Y or Z"));
        }
        for (dof, h) in (1..=3).zip(held) {
            *h |= bc.dofs().contains(dof);
        }
    }
    if mirror != [0, 1, 2].map(|k| k == along) {
        out.push("the midspan face is not held along the axis alone, as a plane of symmetry is".into());
    }
    if pin != [0, 1, 2].map(|k| k != along) {
        out.push("the pinned end is not held in the two directions across the axis alone".into());
    }
    out
}

/// One direction the column bends in.
struct Bending {
    /// The unit vector it deflects along; none for a square section, which has no weaker one.
    along: Option<V>,
    second_moment: f64,
}

/// The directions of bending, the weaker first.
fn bending(half: &Prism) -> Vec<Bending> {
    let ([a, b], [first, second]) = (half.sides, half.across);
    // Of a section that deflects along its side `depth`.
    let inertia = |depth: f64, width: f64| width * depth.powi(3) / 12.0;
    if (a - b).abs() <= CONFIRMED * a.max(b) {
        return vec![Bending { along: None, second_moment: inertia(a, b) }];
    }
    let mut out = vec![Bending { along: Some(first), second_moment: inertia(a, b) }, Bending { along: Some(second), second_moment: inertia(b, a) }];
    out.sort_by(|x, y| x.second_moment.total_cmp(&y.second_moment));
    out
}

/// Whether a mode is the column's first half-wave deflecting along `along` (any direction across
/// the axis for `None`): half a cosine from midspan to the pin, so the section at midspan moves
/// sideways as a whole by most of the largest translation and nothing moves back the other way.
/// The next symmetric mode, three half-waves, comes back by as much as midspan moves.
fn is_half_wave(shape: &[V], nodes: &[u32], half: &Prism, along: Option<V>) -> bool {
    let mut middle = [0.0; 3];
    for (u, _) in shape.iter().zip(nodes).filter(|(_, n)| half.root_nodes.contains(n)) {
        for (sum, c) in middle.iter_mut().zip(u) {
            *sum += c / half.root_nodes.len() as f64;
        }
    }
    let [a, b] = half.across.map(|d| dot(middle, d));
    let size = (a * a + b * b).sqrt();
    let [first, second] = half.across;
    let direction = along.unwrap_or_else(|| [0, 1, 2].map(|k| (a * first[k] + b * second[k]) / size));
    let height = dot(middle, direction);
    // Of the two directions of the section, the one it moves along more.
    let mostly = 2.0 * height * height > size * size;
    let largest = shape.iter().map(|u| dot(*u, *u)).fold(0.0, f64::max).sqrt();
    mostly && height.abs() > 0.5 * largest && shape.iter().all(|u| dot(*u, direction) * height.signum() > -0.5 * height.abs())
}

/// What the symmetry and the step leave out of the modes.
fn notes(shift: Option<f64>, result: Option<&BucklingResult>) -> Vec<String> {
    let mut out = vec![
        "an elastic estimate of a perfect column: not a collapse load or a safe working load".to_string(),
        "the plane of symmetry leaves out the modes of an even number of half-waves; the first, from two half-waves, is at four times Euler's load"
            .to_string(),
    ];
    if let Some(shift) = shift.filter(|s| *s > 0.0) {
        out.push(match result.and_then(|r| r.found.below_shift) {
            Some(0) => format!("no load factor lies between 0 and the shift {shift}"),
            Some(n) => format!("{n} load factor(s) between 0 and the shift {shift} are not among the modes: the first may be one of them"),
            None => format!("the step looks for load factors above the shift {shift}: a lower one is not among the modes"),
        });
    }
    out
}

fn column(s: &mut Session, p: &Value) -> Result<Value> {
    let (name, midspan, end): (String, String, String) = (req(p, "step")?, req(p, "midspan")?, req(p, "end")?);
    let full: f64 = req(p, "full_length")?;
    if !(full > 0.0 && full.is_finite()) {
        return Err(crate::EngineError::invalid("full_length", "must be above 0"));
    }
    let factor: Option<f64> = opt(p, "shear_factor")?;
    if factor.is_some_and(|k| !(k > 0.0 && k <= 1.0)) {
        return Err(crate::EngineError::invalid("shear_factor", "must be above 0 and at most 1"));
    }
    let m = &s.model;
    let step = m.step(&name).ok_or_else(|| Error::NotFound(format!("step `{name}`")))?;
    let (middle_set, end_set) = (m.resolve_set(&midspan)?, m.resolve_set(&end)?);

    let mut reasons = Vec::new();
    let shift = match step.procedure {
        Procedure::Buckle { shift, .. } => shift,
        _ => {
            reasons.push(format!("step `{name}` is a {} step, not a buckling one", step.procedure.name()));
            None
        }
    };
    reasons.extend(connections(m));
    reasons.extend(stale_sets(m, step, &[&midspan, &end]));
    let used = material(m).and_then(|name| stiffness(m, &name).map(|constants| (name, constants)));
    reasons.extend(used.as_ref().err().cloned());
    let shape = prism::measure(m, (&midspan, &middle_set), (&end, &end_set));
    reasons.extend(shape.as_ref().err().cloned());
    let load = shape.as_ref().ok().map(|half| {
        if (2.0 * half.length - full).abs() > CONFIRMED * full {
            reasons.push(format!(
                "the length entered is {} times the mesh's, not twice: the mesh has to be one half of the column, from midspan to a pinned end",
                full / half.length
            ));
        }
        reasons.extend(supports(m, step, half));
        axial_load(m, step, half)
    });
    match &load {
        Some(Err(why)) => reasons.extend(why.iter().cloned()),
        Some(Ok((force, _))) if *force >= 0.0 => reasons.push("the load does not press the column".into()),
        _ => {}
    }
    let (Ok((material, (young, poisson))), Ok(half), Some(Ok((force, loads))), true) = (used, shape, load, reasons.is_empty()) else {
        return Ok(json!({"step": name, "applies": false, "reasons": reasons}));
    };

    if !force.is_finite() {
        return Err(crate::EngineError::Params("the sum of the step's loads is beyond the range of a number".into()));
    }
    let reference = -force;
    if !(reference / half.area).is_finite() {
        return Err(crate::EngineError::Params("the pressure of the step's loads on the section is beyond the range of a number".into()));
    }
    let shear_modulus = young / (2.0 * (1.0 + poisson));
    // A critical force with the pressure on the end and the load factor it stands for.
    let critical = |p: f64| json!({"force": p, "pressure": p / half.area, "load_factor": p / reference});
    let latest = s.latest_result(&name);
    let solved = latest.as_ref().and_then(|(result, current)| match result.kind() {
        Kind::Buckling(r) if *current => Some(r),
        _ => None,
    });
    let mut identified = false;
    let axes: Vec<Value> = bending(&half)
        .into_iter()
        .map(|b| {
            // The small second moment first: a large modulus times π² may be no number.
            let euler = young * b.second_moment * std::f64::consts::PI.powi(2) / (full * full);
            let sheared = factor.map(|k| euler / (1.0 + euler / (k * shear_modulus * half.area)));
            if ![euler, sheared.unwrap_or(0.0)].iter().all(|p| [*p, p / half.area, p / reference].iter().all(|v| v.is_finite())) {
                return Err(crate::EngineError::Params(
                    "the critical force, its pressure or its load factor is beyond the range of a number: check the modulus and the load".into(),
                ));
            }
            let mut axis = json!({
                "deflects_along": b.along,
                "second_moment": b.second_moment,
                "euler": critical(euler),
                "shear_corrected": sheared.map(critical),
            });
            if let Some(r) = solved {
                let found = r.modes.iter().zip(1u32..).find(|(mode, _)| mode.eigenvalue > 0.0 && is_half_wave(&mode.shape, &r.nodes, &half, b.along));
                identified |= found.is_some();
                let computed = found.map(|(mode, number)| (number, mode.eigenvalue * reference));
                axis["computed"] = json!(computed.map(|(number, p)| {
                    let mut value = critical(p);
                    value["mode"] = json!(number);
                    value
                }));
                let error = |estimate: f64| computed.map(|(_, p)| (p - estimate) / estimate);
                axis["relative_error"] = json!({"euler": error(euler), "shear_corrected": sheared.and_then(error)});
            }
            Ok(axis)
        })
        .collect::<Result<_>>()?;
    let status = match (&latest, solved) {
        (None, _) => "unsolved",
        (Some(_), None) => "stale",
        (Some(_), Some(_)) if identified => "compared",
        (Some(_), Some(_)) => "not_identified",
    };
    Ok(json!({
        "step": name,
        "applies": true,
        "axis": half.axis,
        "inputs": {
            "full_length": {"value": full, "from": "entered; twice the mesh's length"},
            "half_length": {"value": half.length, "from": format!("the distance between the faces of `{midspan}` and `{end}`")},
            "sides": {"value": half.sides, "from": "the section's two sides"},
            "area": {"value": half.area, "from": "the product of the sides"},
            "young": {"value": young, "from": format!("material `{material}`")},
            "shear_modulus": {"value": shear_modulus, "from": format!("E/(2(1 + ν)) of material `{material}`")},
            "shear_factor": {"value": factor, "from": if factor.is_some() { "entered" } else { "not entered: no shear correction" }},
        },
        "reference_load": {
            "force": reference,
            "pressure": reference / half.area,
            "from": loads.iter().map(|l| format!("load `{l}`")).collect::<Vec<_>>().join(", "),
        },
        "axes": axes,
        "notes": notes(shift, solved),
        "status": status,
    }))
}

#[cfg(test)]
mod tests;
