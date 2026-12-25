//! `model.load.from_fluid` (#1789): the pressure and wall shear of a solved finite-volume flow as a
//! load on a structure's faces, one way: the flow does not feel the structure move.
//!
//! The wall forces ([`crate::fv::walls`]) become nodal forces that do the same work
//! ([`fieldcraft_fem::surface_load`]), stored with the model as a `nodal_forces` load. The reply
//! holds both sides' force and moment, and a transfer that leaves out more than `max_lost` of the
//! force is refused.

use fieldcraft_fem::surface_load::{TargetFace, transfer};
use fieldcraft_fv::result::{FvResult, StopReason};
use fieldcraft_io::results::Solved;
use fieldcraft_io::roots::Access;
use fieldcraft_model::{ElementFace, Load, Model, progress};
use serde_json::{Value, json};

use super::{file_param, name, opt, req};
use crate::fv::walls::{self, Take};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

pub const FROM_FLUID: CommandSpec = CommandSpec {
    id: "model.load.from_fluid",
    label: "Load from Flow",
    params: r#"{"name": "Wind", "step": "Flow", "file"?: "duct.fc", "walls"?: ["cover"], "set": "cover_outside", "quantities"?: ["pressure", "shear"], "frame"?: 10 | "from"?: 0.5, "dry_pressure"?: 0, "tolerance": 0.5, "max_lost": 0.05, "about"?: [x, y, z]} — puts the pressure and wall shear of a solved finite-volume fluid step (of this model, or of the saved model `file`) on the element faces of solids or shells in `set`, as nodal forces that do the same work (a `nodal_forces` load; one of that name is replaced); `walls`: wall groups as results.fluid.forces names them (default: all); `frame`: a kept frame (default: the last), or `from`: the mean of the frames from that time on; `dry_pressure`: the gauge pressure on the walls' dry side; `tolerance`: how far a wall may lie from the faces and still load them (the gap between the two surfaces, or how far a coarse mesh cuts a curved one's corners); refused when more than the fraction `max_lost` of the wall force reaches no face. The reply compares force and moment (about `about`, default the origin) of the two sides. The load does not follow the flow or the mesh: after either changes run the command again (the model check refuses forces whose nodes moved)"#,
    form: Some(super::forms::LOAD_FROM_FLUID),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh, Requirement::Set],
    run: from_fluid,
};

/// Faces without a partner that the reply names.
const NAMED: usize = 20;

/// At most 64 characters of a name, for messages.
fn short(name: &str) -> String {
    name.chars().take(64).collect()
}

fn not_a_flow(step: &str) -> EngineError {
    EngineError::invalid("step", format!("step `{}` is not a finite-volume fluid step, which this load needs", short(step)))
}

/// The element faces of `set`: those it names, else the front of each of its shells.
fn target_faces(model: &Model, set: &str) -> Result<Vec<ElementFace>> {
    let r = model.resolve_set(set).map_err(|e| EngineError::invalid("set", e.to_string()))?;
    let faces: Vec<ElementFace> = if r.faces.is_empty() {
        let shell = |l: &u32| model.element(*l).is_some_and(|e| e.kind.dimension() == 2);
        r.elements.iter().copied().filter(shell).map(|element| ElementFace { element, face: 1 }).collect()
    } else {
        r.faces
    };
    if faces.is_empty() {
        return Err(EngineError::invalid("set", format!("set `{}` has no element faces and no shells", short(set))));
    }
    Ok(faces)
}

/// Whether element `label` is a cell of a fluid region.
fn in_fluid(model: &Model, label: u32) -> bool {
    let Some(e) = model.element(label) else { return false };
    model.fluid_regions().values().any(|r| crate::fv::case::takes(model.classification(), &r.bodies, label, e.kind))
}

/// The frames to take: the one asked for, those from a time on, or the last.
fn frames(r: &FvResult, frame: Option<usize>, from: Option<f64>) -> Result<std::ops::Range<usize>> {
    let count = r.frames.len();
    let last = count.checked_sub(1).ok_or_else(|| EngineError::invalid("step", format!("step `{}` keeps no frames", short(&r.step))))?;
    match (frame, from) {
        (Some(_), Some(_)) => Err(EngineError::invalid("from", "give `frame` or `from`, not both")),
        (Some(f), None) if f <= last => Ok(f..f + 1),
        (Some(_), None) => Err(EngineError::invalid("frame", format!("step `{}` has frames 0 to {last}", short(&r.step)))),
        (None, Some(t)) => {
            let first = r.frames.iter().position(|f| f.time >= t);
            first.map(|a| a..count).ok_or_else(|| EngineError::invalid("from", format!("step `{}` has no frame from then on", short(&r.step))))
        }
        (None, None) => Ok(last..count),
    }
}

fn from_fluid(s: &mut Session, p: &Value) -> Result<Value> {
    let load_name = name(p)?.to_string();
    let step: String = req(p, "step")?;
    let set: String = req(p, "set")?;
    let walls: Option<Vec<String>> = opt::<Vec<String>>(p, "walls")?.filter(|w| !w.is_empty());
    let quantities: Vec<String> = opt(p, "quantities")?.unwrap_or_else(|| vec!["pressure".into(), "shear".into()]);
    if quantities.is_empty() || quantities.iter().any(|q| q != "pressure" && q != "shear") {
        return Err(EngineError::invalid("quantities", "must be one or both of `pressure` and `shear`"));
    }
    let finite = |key: &str, v: f64| if v.is_finite() { Ok(v) } else { Err(EngineError::invalid(key, "must be a finite number")) };
    let has = |q: &str| quantities.iter().any(|x| x == q);
    let take = Take { pressure: has("pressure"), shear: has("shear"), dry_pressure: finite("dry_pressure", opt(p, "dry_pressure")?.unwrap_or(0.0))? };
    let max_lost: f64 = req(p, "max_lost")?;
    if !(0.0..=1.0).contains(&max_lost) {
        return Err(EngineError::invalid("max_lost", "must be a fraction from 0 to 1"));
    }
    let about: [f64; 3] = opt(p, "about")?.unwrap_or([0.0; 3]);
    for c in about {
        finite("about", c)?;
    }
    if s.model.load(&load_name).is_some_and(|l| !matches!(l, Load::NodalForces { .. })) {
        return Err(EngineError::invalid("name", format!("there is another load `{load_name}`")));
    }

    if s.model.sections().values().any(|x| x.kind.is_continuum_2d()) {
        return Err(EngineError::invalid("set", "nodal forces are not supported in a 2D model yet"));
    }
    let labels = target_faces(&s.model, &set)?;
    // Whether the flow is this model's or a saved one's: the labels of another mesh say nothing here.
    if labels.iter().any(|f| in_fluid(&s.model, f.element)) {
        return Err(EngineError::invalid("set", format!("set `{}` holds faces of the fluid's own mesh; name the structure's", short(&set))));
    }
    let mut target = Vec::with_capacity(labels.len());
    for f in &labels {
        let nodes = s.model.face_nodes(*f).ok_or_else(|| EngineError::invalid("set", format!("element {} has no face {}", f.element, f.face)))?;
        let xyz: Option<Vec<[f64; 3]>> = nodes.iter().map(|n| s.model.node(*n).map(|n| n.xyz)).collect();
        let xyz = xyz.ok_or_else(|| EngineError::invalid("set", format!("a node of element {} is missing", f.element)))?;
        target.push(TargetFace { nodes, xyz });
    }
    let tolerance: f64 = req(p, "tolerance")?;
    if !(tolerance >= 0.0 && tolerance.is_finite()) {
        return Err(EngineError::invalid("tolerance", "must be a length of zero or more"));
    }

    // The flow: of a saved model, or of this one.
    let (frame, from) = (opt::<usize>(p, "frame")?, opt::<f64>(p, "from")?);
    let read = |model: &Model, r: &FvResult| -> Result<_> {
        if let StopReason::Unstable { detail, .. } = &r.stop {
            return Err(EngineError::invalid(
                "step",
                format!("the flow of step `{}` became unstable ({detail}); its walls carry no usable force", short(&step)),
            ));
        }
        let range = frames(r, frame, from)?;
        let times = r.frames.get(range.clone()).unwrap_or_default();
        let times = [times.first().map_or(0.0, |f| f.time), times.last().map_or(0.0, |f| f.time)];
        let source = walls::faces(model, &step, r, walls.as_deref(), range.clone(), take)?;
        Ok((source, range, times, r.warnings.clone()))
    };
    let ((source, range, times, mut warnings), label) = match opt::<String>(p, "file")? {
        Some(_) => {
            let path = super::file::absolute(&file_param(s, p, "file", Access::Read)?);
            let bytes = super::file::read_file(&path, fieldcraft_io::MAX_FILE_BYTES)?;
            let file = fieldcraft_io::read(&bytes).map_err(|e| EngineError::Params(format!("{path}: {e}")))?;
            let stored = file
                .results
                .iter()
                .find(|r| r.result.step() == step)
                .ok_or_else(|| EngineError::invalid("step", format!("`{path}` keeps no results of a step `{}`", short(&step))))?;
            if fieldcraft_io::results::definition_hash(&file.model, &step, &file.geometry) != Some(stored.definition) {
                return Err(EngineError::invalid(
                    "step",
                    format!(
                        "the results of step `{}` in `{path}` were solved from another definition than its model's; solve it again and save",
                        short(&step)
                    ),
                ));
            }
            let Solved::FluidFv(r) = &stored.result else { return Err(not_a_flow(&step)) };
            (read(&file.model, r)?, format!("{path}, step {step}"))
        }
        None => {
            let result = match s.latest_result(&step) {
                Some((r, true)) => r,
                Some((_, false)) => {
                    return Err(EngineError::Params(format!(
                        "the result of step `{}` is stale; solve it again (where an edit of an earlier step asks for this, remove load `{}` first, make the edit, solve the flow and carry the load over again)",
                        short(&step),
                        short(&load_name)
                    )));
                }
                None => return Err(EngineError::Params(format!("step `{}` has no result; solve it first", short(&step)))),
            };
            let StepResult::FluidFv(r) = result.as_ref() else { return Err(not_a_flow(&step)) };
            (read(&s.model, r)?, format!("step {step}"))
        }
    };

    let t = match transfer(&source, &target, tolerance, about) {
        Ok(t) => t,
        Err(e) => {
            // A cancelled transfer fails too, and is told as cancelled.
            progress::check()?;
            return Err(EngineError::Params(format!("the transfer: {e}")));
        }
    };
    if t.forces.is_empty() {
        return Err(EngineError::Params(format!("no wall face lies within the tolerance of set `{}`; are the two in the same place?", short(&set))));
    }
    let lost = if t.total > 0.0 { t.lost / t.total } else { 0.0 };
    if lost > max_lost {
        return Err(EngineError::Params(format!(
            "{:.1} % of the wall force reaches no face of set `{}` within the tolerance, more than the {:.1} % allowed (`max_lost`); name only the walls the set lies on in `walls`, or give a larger `tolerance`",
            100.0 * lost,
            short(&set),
            100.0 * max_lost
        )));
    }
    let frames_taken = range.len();
    let label = if frames_taken == 1 {
        format!("{label}, frame {}", range.start)
    } else {
        format!("{label}, mean of frames {} to {}", range.start, range.end - 1)
    };
    let forces = t.forces.len();
    let places = target.iter().flat_map(|f| f.nodes.iter().zip(&f.xyz)).filter(|(n, _)| t.forces.contains_key(n)).map(|(n, x)| (*n, *x)).collect();
    let load = Load::NodalForces { set: set.clone(), values: t.forces, places, source: label.clone() };
    if s.model.load(&load_name).is_some() {
        s.model.replace_load(&load_name, load)?;
    } else {
        s.model.add_load(&load_name, load)?;
    }
    if !t.untouched.is_empty() {
        warnings.push(format!("{} of the {} faces of set `{}` lie beside no wall and take no load", t.untouched.len(), labels.len(), short(&set)));
    }
    let bare: Vec<Value> = t.untouched.iter().take(NAMED).filter_map(|i| labels.get(*i)).map(|f| json!([f.element, f.face])).collect();
    let less = |a: [f64; 3], b: [f64; 3]| [0, 1, 2].map(|k| a[k] - b[k]);
    Ok(json!({
        "name": load_name,
        "source": label,
        "frames": frames_taken,
        "times": times,
        "nodes": forces,
        "fluid": {"force": t.source.force, "moment": t.source.moment, "area": t.area},
        "structure": {"force": t.target.force, "moment": t.target.moment, "area": t.covered},
        "difference": {"force": less(t.target.force, t.source.force), "moment": less(t.target.moment, t.source.moment), "area": t.covered - t.area},
        "about": about,
        "lost": lost,
        "max_distance": t.farthest,
        "tolerance": tolerance,
        "faces_without_wall": t.untouched.len(),
        "faces_without_wall_first": bare,
        "warnings": warnings,
    }))
}

#[cfg(test)]
mod tests;
