//! `model.check.channel`: the plane Poiseuille flow between two walls at rest that a uniform
//! acceleration drives, at the cell centres a lattice step reports, and the solved velocities
//! beside it.
//!
//! Between walls a gap H apart, u(y) = a y (H − y)/(2ν) with ν = μ/ρ: at most a H²/(8ν), halfway,
//! and a H²/(12ν) on average (G. K. Batchelor, *An Introduction to Fluid Dynamics*, Cambridge
//! University Press 1967, §4.2). A cell centre lies halfway only on an odd number of cells, so the
//! largest sample is below the peak and the samples' mean is not the flow's; each is given beside
//! its own counterpart.
//!
//! That is the flow once it has settled. From rest, the velocity halfway lacks at most
//! (32/π³) e^{−π²νt/H²} of the peak at the time t, and what is left of a uniform initial velocity
//! u₀ is at most (4/π) u₀ e^{−π²νt/H²} (the first terms of the alternating series of §4.3), so
//! whether a run is long enough is known before it is solved. A run that is not is not compared.

use std::f64::consts::PI;

use serde_json::{Value, json};

use super::req;
use crate::flow::line::{MAX_POINTS, extreme};
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, Result, Session};
use fieldcraft_model::{BoxFace, Error, FaceCondition, Fluid, FluidDomain, Model, Procedure};

pub const CHANNEL: CommandSpec = CommandSpec {
    id: "model.check.channel",
    label: "Check Channel",
    params: r#"{"step": "Run"} — the settled laminar flow between two parallel walls at rest, u(y) = a y (H − y)/(2ν), without solving or changing the model. It applies to a lattice fluid step whose domain has two opposite no-slip walls at rest, the other four faces periodic, a uniform `acceleration` along one periodic axis, a Newtonian material, and nothing else (no obstacles, zones, thin walls, free surface, refinement, buoyancy or turbulence). `applies` is false otherwise, with every `reasons` and no velocity. `inputs` lists the gap, density, viscosities and acceleration. `predicted` has the continuous `peak` (aH²/(8ν)) and `mean` (aH²/(12ν)), and, at the cell centres `positions` from the lower wall's first cell to the upper wall's last, the `samples` and their `sample_mean`; every velocity is signed along `flow_axis`. `settling` has the step's `end_time` and `remaining`, the largest share of the peak the flow can still lack then; `settled` is whether that is at most 0.001. With a result of the step, `computed` has the last frame's `samples` on one line across the gap, their `sample_mean` and the `extremum` (`value` and `position`) of the parabola through the largest sample and its neighbours. `status` is `compared`, and `difference` has the `samples`, `sample_mean` and `extremum` less the predicted ones and `largest`, over every cell of the domain; or `developing` (the run was too short: no differences), `unsolved`, or `stale` (the model changed since the solve). A query: not journalled"#,
    form: Some(super::forms::CHECK_CHANNEL),
    kind: CommandKind::Session,
    requires: &[Requirement::Step],
    run: channel,
};

/// The share of the peak a settled flow may still lack.
const SETTLED: f64 = 1e-3; // unit-factors: a share of the peak, not a conversion

/// A channel between two walls.
#[derive(Debug, Clone, PartialEq)]
struct Channel {
    /// The axes across the gap and along the flow.
    across: usize,
    along: usize,
    lower: f64,
    gap: f64,
    acceleration: f64,
    density: f64,
    viscosity: f64,
    /// The size of the velocity the flow starts with.
    initial: f64,
}

impl Channel {
    fn kinematic(&self) -> f64 {
        self.viscosity / self.density
    }

    fn velocity(&self, position: f64) -> f64 {
        let y = position - self.lower;
        self.acceleration * y * (self.gap - y) / (2.0 * self.kinematic())
    }

    fn peak(&self) -> f64 {
        self.acceleration * self.gap * self.gap / (8.0 * self.kinematic())
    }

    fn mean(&self) -> f64 {
        self.acceleration * self.gap * self.gap / (12.0 * self.kinematic())
    }

    /// The largest share of the peak the flow can still be off by at `time`.
    fn remaining(&self, time: f64) -> f64 {
        let first = 32.0 / PI.powi(3) + 4.0 / PI * self.initial / self.peak().abs();
        first * libm::exp(-PI * PI * self.kinematic() * time / (self.gap * self.gap))
    }
}

/// The names of the axes, for messages.
fn axis_name(axis: usize) -> &'static str {
    ["x", "y", "z"].get(axis).copied().unwrap_or("?")
}

/// What in the domain is more than a box of fluid between plain walls.
fn extras(d: &FluidDomain) -> Vec<String> {
    let mut out = Vec::new();
    let mut some = |there: bool, what: &str| {
        if there {
            out.push(format!("the domain has {what}"));
        }
    };
    some(!d.obstacles.is_empty(), "obstacles");
    some(!d.porous.is_empty(), "porous zones");
    some(!d.fans.is_empty(), "fans");
    some(!d.actuator_disks.is_empty(), "actuator disks");
    some(!d.baffles.is_empty(), "thin walls");
    some(d.free_surface.is_some(), "a free surface");
    some(!d.layers.is_empty(), "absorbing layers");
    some(!d.refinement.is_empty(), "refined grids");
    some(d.thermal.as_ref().is_some_and(|t| t.expansion.is_some() && t.gravity != [0.0; 3]), "buoyancy");
    out
}

/// The channel that domain `d` is, or every reason it is not one.
fn find(m: &Model, d: &FluidDomain) -> std::result::Result<Channel, Vec<String>> {
    let mut reasons = extras(d);
    // The axes both of whose faces pass `test`.
    let axes = |test: fn(&FaceCondition) -> bool| -> Vec<usize> {
        (0..3).filter(|a| BoxFace::ALL.iter().filter(|f| f.axis() == *a).all(|f| test(d.faces.get(*f)))).collect()
    };
    let walled = axes(|c| matches!(c, FaceCondition::Wall {}));
    let periodic = axes(|c| matches!(c, FaceCondition::Periodic {})).len();
    let across = match walled.as_slice() {
        [axis] if periodic == 2 => Some(*axis),
        _ => {
            reasons.push("the box is not two opposite no-slip walls at rest with its other four faces periodic".into());
            None
        }
    };
    let driven: Vec<(usize, f64)> = d.acceleration.into_iter().enumerate().filter(|(_, a)| *a != 0.0).collect();
    let drive = match driven.as_slice() {
        [(axis, a)] if across != Some(*axis) => Some((*axis, *a)),
        [] => {
            reasons.push("no acceleration drives the flow".into());
            None
        }
        _ => {
            reasons.push("the acceleration is not along one axis in the plane of the walls".into());
            None
        }
    };
    let material = m.material(&d.material);
    let fluid = match material.and_then(|x| x.density.zip(x.fluid.as_ref())) {
        Some((density, Fluid::Newtonian { viscosity })) => Some((density, *viscosity)),
        Some(_) => {
            reasons.push(format!("material `{}` is not Newtonian: its viscosity follows the shear rate", d.material));
            None
        }
        None => {
            reasons.push(format!("material `{}` has no density or no viscosity", d.material));
            None
        }
    };
    if d.thermal.is_some() && material.is_some_and(|x| x.phase_change.is_some()) {
        reasons.push(format!("material `{}` can freeze", d.material));
    }
    if material.is_some_and(|x| x.temperature_dependent.is_some()) {
        reasons.push(format!("material `{}` has properties that follow the temperature", d.material));
    }
    let (Some(across), Some((along, acceleration)), Some((density, viscosity)), true) = (across, drive, fluid, reasons.is_empty()) else {
        return Err(reasons);
    };
    let (lower, upper) = (d.min.get(across).copied().unwrap_or(0.0), d.max.get(across).copied().unwrap_or(0.0));
    let initial = d.initial_velocity.iter().map(|v| v * v).sum::<f64>().sqrt();
    let found = Channel { across, along, lower, gap: upper - lower, acceleration, density, viscosity, initial };
    if found.peak() == 0.0 || !found.peak().is_finite() {
        return Err(vec!["the flow's peak velocity is not a number that can be computed with".into()]);
    }
    Ok(found)
}

fn mean(values: &[f64]) -> f64 {
    values.iter().sum::<f64>() / values.len().max(1) as f64
}

fn channel(s: &mut Session, p: &Value) -> Result<Value> {
    let name: String = req(p, "step")?;
    let m = &s.model;
    let step = m.step(&name).ok_or_else(|| Error::NotFound(format!("step `{name}`")))?;
    let refused = |reasons: Vec<String>| Ok(json!({"step": name, "applies": false, "reasons": reasons}));
    let Procedure::Fluid { domain, end_time, steps, time_step, turbulence, inlet_ramp, .. } = &step.procedure else {
        return refused(vec![format!("step `{name}` is a {} step, not a lattice fluid one", step.procedure.name())]);
    };
    let d = m.fluid_domains().get(domain).ok_or_else(|| Error::NotFound(format!("fluid domain `{domain}`")))?;
    let mut reasons = Vec::new();
    if turbulence.is_some() {
        reasons.push("the step has a turbulence model".to_string());
    }
    if inlet_ramp.is_some() {
        reasons.push("the step has an inlet ramp, which the channel's uniform drive does not have".to_string());
    }
    let found = find(m, d);
    reasons.extend(found.as_ref().err().into_iter().flatten().cloned());
    let cells = found.as_ref().map_or(0.0, |c| (c.gap / d.spacing).round());
    if cells > MAX_POINTS as f64 {
        reasons.push(format!("the gap has more than {MAX_POINTS} cells across it"));
    }
    let (Ok(c), true) = (found, reasons.is_empty()) else { return refused(reasons) };

    let latest = s.latest_result(&name);
    let frame = latest.as_ref().and_then(|(result, current)| match result.kind() {
        Kind::Fluid(r) if *current => r.frames.last().map(|f| (r, f)),
        _ => None,
    });
    let positions: Vec<f64> = match frame {
        Some((r, _)) => (0..r.grid.cells.get(c.across).copied().unwrap_or(0)).map(|i| r.grid.centre_along(c.across, i)).collect(),
        None => (0..cells as usize).map(|i| c.lower + (i as f64 + 0.5) * d.spacing).collect(),
    };
    let predicted: Vec<f64> = positions.iter().map(|y| c.velocity(*y)).collect();
    // The time the last frame is at, or the step's own end.
    let end = frame.map(|(_, f)| f.time).or(*end_time).or_else(|| steps.zip(*time_step).map(|(n, dt)| n as f64 * dt));
    let remaining = end.map(|t| c.remaining(t));
    let settled = remaining.map(|r| r <= SETTLED);
    let mut out = json!({
        "step": name,
        "applies": true,
        "across": axis_name(c.across),
        "flow_axis": axis_name(c.along),
        "inputs": {
            "gap": {"value": c.gap, "from": format!("fluid domain `{domain}`, from wall to wall")},
            "acceleration": {"value": c.acceleration, "from": format!("fluid domain `{domain}`")},
            "density": {"value": c.density, "from": format!("material `{}`", d.material)},
            "viscosity": {"value": c.viscosity, "from": format!("material `{}`", d.material)},
            "kinematic_viscosity": {"value": c.kinematic(), "from": "viscosity over density"},
        },
        "predicted": {"peak": c.peak(), "mean": c.mean(), "positions": positions, "samples": predicted, "sample_mean": mean(&predicted)},
        "settling": {"end_time": end, "remaining": remaining, "settled": settled},
        "status": if latest.is_some() { "stale" } else { "unsolved" },
    });
    let Some((r, frame)) = frame else { return Ok(out) };

    // One line across the gap, through the middle of the box.
    let line: Option<Vec<f64>> = (0..positions.len())
        .map(|i| {
            let mut at = r.grid.cells.map(|n| n / 2);
            *at.get_mut(c.across)? = i;
            frame.velocity.get(r.grid.index(at)).and_then(|u| u.get(c.along)).map(|u| f64::from(*u))
        })
        .collect();
    let line = line.ok_or_else(|| Error::NotFound("the velocity of a cell across the channel".into()))?;
    let values: Vec<Option<f64>> = line.iter().copied().map(Some).collect();
    // A parabola needs the peak's two neighbours: at the end of the line the sample itself is no
    // interpolated extremum, so none is reported (the samples still are).
    let sign = c.acceleration.signum();
    let peak = values.iter().enumerate().filter_map(|(k, v)| Some((k, (*v)?))).fold(None::<(usize, f64)>, |acc, (k, v)| match acc {
        Some((_, b)) if sign * v <= sign * b => acc,
        _ => Some((k, v)),
    });
    let interior = peak.is_some_and(|(k, _)| k > 0 && k + 1 < values.len() && values[k - 1].is_some() && values[k + 1].is_some());
    let extremum = if interior { extreme(&values, sign) } else { None };
    out["computed"] = json!({
        "samples": line,
        "sample_mean": mean(&line),
        "extremum": extremum.map(|(k, value)| json!({"value": value, "position": c.lower + (k + 0.5) * r.grid.spacing})),
    });
    if settled != Some(true) {
        out["status"] = json!("developing");
        out["note"] = json!("the run ended before the flow could settle, whatever its number of frames: the steady profile is not its reference");
        return Ok(out);
    }
    let mut largest = 0.0_f64;
    for (cell, u) in frame.velocity.iter().enumerate() {
        let want = r.grid.coords(cell).get(c.across).and_then(|i| predicted.get(*i)).copied().unwrap_or(0.0);
        let off = u.iter().enumerate().map(|(axis, u)| (f64::from(*u) - if axis == c.along { want } else { 0.0 }).powi(2)).sum::<f64>();
        largest = largest.max(off.sqrt());
    }
    out["difference"] = json!({
        "samples": line.iter().zip(&predicted).map(|(a, b)| a - b).collect::<Vec<_>>(),
        "sample_mean": mean(&line) - mean(&predicted),
        "extremum": extremum.map(|(_, value)| value - c.peak()),
        "largest": largest,
    });
    out["status"] = json!("compared");
    Ok(out)
}

#[cfg(test)]
mod tests;
