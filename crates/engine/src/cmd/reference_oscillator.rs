//! `model.check.oscillator`: the closed-form harmonic response of one forced degree of freedom at
//! the frequencies its step asks for, from the model as it is, and the solved one beside it.
//!
//! A mass m on a spring k and a dashpot c under F e^{iωt} settles into X e^{iωt} with
//! X = F / (k − m ω² + i c ω). Its natural frequency is ωₙ = √(k/m); under a force of constant
//! amplitude |X| is largest at ω = √(k/m − c²/(2 m²)), and it falls from zero frequency on when that
//! radicand is not positive (R. R. Craig and A. J. Kurdila, *Fundamentals of Structural Dynamics*,
//! 2nd ed., Wiley 2006, ch. 4). The two frequencies and the largest of the samples asked for are
//! three different things, so each is given on its own.
//!
//! The model must *be* one degree of freedom: one node, no elements, two translations held. A
//! structure whose response one mode dominates is refused.

use serde_json::{Value, json};

use super::req;
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, Result, Session};
use fieldcraft_model::loads::Load;
use fieldcraft_model::{BoundaryCondition, Error, Harmonic, Model, Procedure, Resolved, Severity, Step};

pub const OSCILLATOR: CommandSpec = CommandSpec {
    id: "model.check.oscillator",
    label: "Check Oscillator",
    params: r#"{"step": "Shake"} — the closed-form response of one forced degree of freedom, X(ω) = F/(k − mω² + icω), at every frequency a harmonic step asks for, without solving or changing the model. It applies to a model that is one degree of freedom: no elements, one node with point masses, springs and dashpots to the ground, two of its translations held and the third free, forces on that node (with their phases) and at most Rayleigh damping (which adds αm + βk to c). `applies` is false otherwise, with every `reasons` and no prediction: a structure that one mode dominates is not one degree of freedom. `inputs` lists the mass, stiffness, damping and complex force along the free direction and where each comes from. `natural` is √(k/m); `peak` is where the displacement is largest between and beyond the samples, √(k/m − c²/(2m²)), with its amplitude and whether the sweep covers it (null when the damping is too heavy for a peak, or the force is zero; its amplitude is null without damping, where it is unbounded); `sampled_peak` is the largest of the samples only. `predicted` has the lists `frequency`, `real`, `imag`, `amplitude` and `phase`, one entry per sample (null at the natural frequency of an undamped oscillator). `warnings` names a peak outside the sweep and an undamped natural frequency on or between the samples. With a result of the step, `status` is `compared`: `computed` and `difference` have `real` and `imag`, and `largest_relative_difference` is the largest |X computed − X predicted| / |X predicted|. `status` is `unsolved` before a solve and `stale` when the model changed since (no differences then). A query: not journalled"#,
    form: Some(super::forms::CHECK_OSCILLATOR),
    kind: CommandKind::Session,
    requires: &[Requirement::Step],
    run: oscillator,
};

/// How near ω² comes to k/m, relatively, to be the undamped pole itself: the few roundings of
/// 2πf, its square and k/m.
const ROUND_OFF: f64 = 16.0 * f64::EPSILON;

/// One degree of freedom: m ẍ + c ẋ + k x = Re((force.0 + i force.1) e^{iωt}).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Oscillator {
    mass: f64,
    stiffness: f64,
    damping: f64,
    force: (f64, f64),
}

impl Oscillator {
    /// The natural angular frequency of the undamped oscillator.
    fn natural(&self) -> f64 {
        (self.stiffness / self.mass).sqrt()
    }

    fn undamped_pole(&self, omega: f64) -> bool {
        self.damping == 0.0 && (self.stiffness - self.mass * omega * omega).abs() <= ROUND_OFF * self.stiffness
    }

    /// The complex amplitude at `omega`; none at the pole of an undamped oscillator.
    fn response(&self, omega: f64) -> Option<(f64, f64)> {
        if self.undamped_pole(omega) {
            return None;
        }
        let (a, b) = (self.stiffness - self.mass * omega * omega, self.damping * omega);
        // Scaled by the larger part first, so that a finite input cannot overflow a² + b².
        let scale = a.abs().max(b.abs());
        if scale == 0.0 || !scale.is_finite() {
            return None;
        }
        let (a, b) = (a / scale, b / scale);
        let (re, im) = (self.force.0 / scale, self.force.1 / scale);
        let size = a * a + b * b;
        Some(((re * a + im * b) / size, (im * a - re * b) / size))
    }

    /// The angular frequency of the largest amplitude, when there is one above zero.
    fn peak(&self) -> Option<f64> {
        let ratio = self.damping / self.mass;
        let square = self.stiffness / self.mass - 0.5 * ratio * ratio;
        (square > 0.0 && self.force != (0.0, 0.0)).then(|| square.sqrt())
    }
}

fn size((re, im): (f64, f64)) -> f64 {
    (re * re + im * im).sqrt()
}

fn hertz(omega: f64) -> f64 {
    omega / (2.0 * std::f64::consts::PI)
}

/// The model's one degree of freedom and where its numbers come from.
struct Found {
    node: u32,
    /// The free translation, 0 to 2.
    axis: usize,
    oscillator: Oscillator,
    masses: Vec<String>,
    springs: Vec<String>,
    dashpots: Vec<String>,
}

/// Everything in the model that is not a point mass, spring or dashpot at a node.
fn others(m: &Model) -> Vec<String> {
    let mut out = Vec::new();
    if !m.elements().is_empty() {
        out.push(format!("the model has {} elements: a structure is not one degree of freedom, even where one mode dominates", m.elements().len()));
    }
    let mut list = |what: &str, names: Vec<&String>| out.extend(names.into_iter().map(|n| format!("{what} `{n}` acts on the model")));
    list("coupling", m.couplings().keys().collect());
    list("contact", m.contacts().keys().collect());
    list("tie", m.ties().keys().collect());
    list("bond", m.bonds().keys().collect());
    list("cyclic symmetry", m.cyclic_symmetries().keys().collect());
    list("connector", m.connectors().keys().collect());
    out
}

/// The translations of `node` the step holds; why its supports are not global ones at zero.
fn held(m: &Model, resolved: &Resolved, step: &Step, node: u32, reasons: &mut Vec<String>) -> [bool; 3] {
    let mut held = [false; 3];
    for name in &step.boundary_conditions {
        let Some(bc) = m.boundary_condition(name) else { continue };
        if !resolved.target_nodes(bc.target()).contains(&node) {
            continue;
        }
        if bc.holds_directions() || matches!(bc, BoundaryCondition::Symmetry { plane, .. } if plane.inclined().is_some()) {
            reasons.push(format!("boundary condition `{name}` holds directions of its own, not X, Y or Z"));
        }
        if bc.drives() {
            reasons.push(format!("boundary condition `{name}` prescribes a motion"));
        }
        for (dof, h) in (1..=3).zip(&mut held) {
            *h |= bc.dofs().contains(dof);
        }
    }
    held
}

/// The force on `node` along `axis`, each load turned by its phase.
fn force(m: &Model, resolved: &Resolved, step: &Step, harmonic: &Harmonic, node: u32, axis: usize, reasons: &mut Vec<String>) -> (f64, f64) {
    let mut sum = (0.0, 0.0);
    for name in &step.loads {
        let Some(load) = m.load(name) else { continue };
        let nodal = resolved.nodal_loads.get(name).map(Vec::as_slice).unwrap_or_default();
        if !matches!(load, Load::Force { .. }) || nodal.iter().any(|(n, _)| *n != node) {
            reasons.push(format!("load `{name}` is not a force on node {node}"));
        } else if m.load_amplitude(name).is_some() {
            reasons.push(format!("load `{name}` follows an amplitude"));
        } else {
            let along: f64 = nodal.iter().filter_map(|(_, v)| v.get(axis)).sum();
            let phase = harmonic.phase(name);
            sum.0 += along * libm::cos(phase);
            sum.1 += along * libm::sin(phase);
        }
    }
    sum
}

/// The one degree of freedom of the model in `step`, or every reason it is not one.
fn find(m: &Model, resolved: &Resolved, step: &Step, harmonic: &Harmonic) -> std::result::Result<Found, Vec<String>> {
    let mut reasons = others(m);
    if harmonic.damping.structural != 0.0 {
        reasons.push("the step has structural damping, a force that does not grow with the frequency".into());
    }
    let mut nodes: Vec<u32> = resolved.masses.iter().map(|p| p.node).collect();
    nodes.extend(resolved.springs.iter().flat_map(|s| std::iter::once(s.first).chain(s.second)));
    nodes.sort_unstable();
    nodes.dedup();
    let node = match nodes.as_slice() {
        [node] => *node,
        [] => {
            reasons.push("the model has no point mass or spring".into());
            return Err(reasons);
        }
        many => {
            reasons.push(format!("masses, springs and dashpots act on {} nodes, not on one", many.len()));
            return Err(reasons);
        }
    };
    let held = held(m, resolved, step, node, &mut reasons);
    let free: Vec<usize> = held.iter().enumerate().filter(|(_, h)| !**h).map(|(i, _)| i).collect();
    let [axis] = *free.as_slice() else {
        reasons.push(format!("{} translations of node {node} are free, not one", free.len()));
        return Err(reasons);
    };

    let (mut mass, mut stiffness, mut damping) = (0.0, 0.0, 0.0);
    let (mut masses, mut springs, mut dashpots) = (Vec::new(), Vec::new(), Vec::new());
    for p in &resolved.masses {
        if p.inertia.iter().any(|i| *i != 0.0) {
            reasons.push(format!("point mass `{}` has rotary inertia", p.name));
        }
        mass += p.mass.get(axis).copied().unwrap_or(0.0);
        masses.push(p.name.clone());
    }
    for s in &resolved.springs {
        if s.direction.is_rotational() {
            reasons.push(format!("{} `{}` turns with a rotation", s.kind(), s.name));
            continue;
        }
        // Held across the free direction, a slanted spring gives k cos²θ along it.
        let along = s.direction.axis().get(axis).copied().unwrap_or(0.0);
        if along == 0.0 {
            continue;
        }
        let (sum, names) = if s.dashpot { (&mut damping, &mut dashpots) } else { (&mut stiffness, &mut springs) };
        *sum += s.value * along * along;
        names.push(s.name.clone());
    }
    if mass <= 0.0 {
        reasons.push("no mass moves along the free direction".into());
    }
    if stiffness <= 0.0 {
        reasons.push("no spring acts along the free direction".into());
    }
    damping += harmonic.damping.alpha * mass + harmonic.damping.beta * stiffness;
    let force = force(m, resolved, step, harmonic, node, axis, &mut reasons);
    let oscillator = Oscillator { mass, stiffness, damping, force };
    if ![mass, stiffness, damping, force.0, force.1].iter().all(|x| x.is_finite()) {
        reasons.push("the mass, stiffness, damping or force is too large to add up".into());
    }
    if reasons.is_empty() { Ok(Found { node, axis, oscillator, masses, springs, dashpots }) } else { Err(reasons) }
}

fn named(what: &str, names: &[String]) -> String {
    if names.is_empty() { format!("no {what}") } else { names.iter().map(|n| format!("{what} `{n}`")).collect::<Vec<_>>().join(", ") }
}

/// What to know about the sweep before solving it.
fn warnings(o: &Oscillator, frequencies: &[f64]) -> Vec<String> {
    let mut out = Vec::new();
    let (Some(first), Some(last)) = (frequencies.first(), frequencies.last()) else { return out };
    let range = format!("the sweep, {first} to {last} Hz");
    // A sampled pole blocks the solve, whatever the force.
    let on = frequencies.iter().find(|f| o.undamped_pole(std::f64::consts::TAU * **f));
    if let Some(f) = on {
        out.push(format!("the sample at {f} Hz is the natural frequency of an undamped oscillator: the response there is unbounded and the solve refuses it; move the sweep or add damping"));
    }
    if o.force == (0.0, 0.0) {
        out.push("no force acts along the free direction: the response is zero".into());
        return out;
    }
    let Some(peak) = o.peak() else {
        out.push("the damping is too heavy for a peak: the amplitude falls from zero frequency on, so the largest sample is the first".into());
        return out;
    };
    let inside = (*first..=*last).contains(&hertz(peak));
    if on.is_none() && !inside {
        out.push(format!("the peak at {} Hz is outside {range}: the largest sample is not the peak", hertz(peak)));
    } else if on.is_none() && o.damping == 0.0 {
        out.push(format!(
            "nothing damps the oscillator and {range}, passes its natural frequency, {} Hz: the response is unbounded there, and the largest sample only says how near a sample comes",
            hertz(peak)
        ));
    }
    out
}

fn oscillator(s: &mut Session, p: &Value) -> Result<Value> {
    let name: String = req(p, "step")?;
    let m = &s.model;
    let step = m.step(&name).ok_or_else(|| Error::NotFound(format!("step `{name}`")))?;
    let Procedure::Harmonic(harmonic) = &step.procedure else {
        let reason = format!("step `{name}` is a {} step, not a harmonic one", step.procedure.name());
        return Ok(json!({"step": name, "applies": false, "reasons": [reason]}));
    };
    // A model the readiness check refuses (a prescribed motion, a cyclic symmetry) has no
    // one-degree-of-freedom reading: its errors are the reasons.
    let errors: Vec<String> = m.check().iter().filter(|d| d.severity == Severity::Error).map(ToString::to_string).collect();
    if !errors.is_empty() {
        return Ok(json!({"step": name, "applies": false, "reasons": errors}));
    }
    let found = match find(m, &m.resolve_sector()?, step, harmonic) {
        Ok(found) => found,
        Err(reasons) => return Ok(json!({"step": name, "applies": false, "reasons": reasons})),
    };

    let o = found.oscillator;
    let direction = ["x", "y", "z"].get(found.axis);
    let frequencies = harmonic.frequencies();
    let predicted: Vec<Option<(f64, f64)>> = frequencies.iter().map(|f| o.response(std::f64::consts::TAU * f)).collect();
    let column = |f: &dyn Fn((f64, f64)) -> f64| predicted.iter().map(|x| x.map(f)).collect::<Vec<_>>();
    let sampled =
        frequencies.iter().zip(&predicted).filter_map(|(f, x)| x.map(|x| (*f, size(x)))).reduce(|best, x| if x.1 > best.1 { x } else { best });
    let covered = |f: f64| frequencies.first().is_some_and(|a| *a <= f) && frequencies.last().is_some_and(|b| f <= *b);
    let rate = |omega: f64| json!({"frequency": hertz(omega), "angular_frequency": omega, "in_sweep": covered(hertz(omega))});
    let peak = o.peak().map(|omega| {
        let mut peak = rate(omega);
        // Without damping the peak is the pole, at which nothing bounds the amplitude.
        peak["amplitude"] = json!(if o.damping > 0.0 { o.response(omega).map(size) } else { None });
        peak
    });
    let mut damped_by = named("dashpot", &found.dashpots);
    if harmonic.damping.alpha != 0.0 || harmonic.damping.beta != 0.0 {
        damped_by.push_str(", and αm + βk of the step's Rayleigh damping");
    }
    let loads: Vec<Value> = step.loads.iter().map(|l| json!({"load": l, "phase": harmonic.phase(l)})).collect();
    let mut out = json!({
        "step": name,
        "applies": true,
        "node": found.node,
        "direction": direction,
        "convention": "a load acts as F cos(ωt + φ) and the displacement is Re((real + i imag) e^{iωt}): a negative phase lags the load",
        "inputs": {
            "mass": {"value": o.mass, "from": named("point mass", &found.masses)},
            "stiffness": {"value": o.stiffness, "from": named("spring", &found.springs)},
            "damping": {"value": o.damping, "from": damped_by},
            "force": {"real": o.force.0, "imag": o.force.1, "from": loads},
        },
        "natural": rate(o.natural()),
        "peak": peak,
        "sampled_peak": sampled.filter(|(_, a)| *a > 0.0).map(|(f, a)| json!({"frequency": f, "amplitude": a})),
        "predicted": {
            "frequency": frequencies,
            "real": column(&|x| x.0),
            "imag": column(&|x| x.1),
            "amplitude": column(&size),
            "phase": column(&|x| libm::atan2(x.1, x.0)),
        },
        "warnings": warnings(&o, &frequencies),
        "status": "unsolved",
    });

    let Some((result, current)) = s.latest_result(&name) else { return Ok(out) };
    let Kind::Harmonic(r) = result.kind() else { return Ok(out) };
    if !current {
        out["status"] = json!("stale");
        out["note"] = json!("the model changed since the step was solved: solve it again to compare");
        return Ok(out);
    }
    let of_node = r.nodes.binary_search(&found.node).ok();
    let of_point = r.reference_points.iter().position(|(_, label)| *label == found.node);
    let mut computed = Vec::with_capacity(r.frames.len());
    for frame in &r.frames {
        let at = |nodes: &[[f64; 3]], points: &[[f64; 6]]| {
            let of_node = of_node.and_then(|i| nodes.get(i)).and_then(|u| u.get(found.axis));
            of_node.or_else(|| of_point.and_then(|i| points.get(i)).and_then(|u| u.get(found.axis))).copied()
        };
        let x = at(&frame.displacement, &frame.point_motion).zip(at(&frame.displacement_imag, &frame.point_motion_imag));
        computed.push(x.ok_or_else(|| Error::NotFound(format!("the displacement of node {}", found.node)))?);
    }
    let differences: Vec<Option<(f64, f64)>> = computed.iter().zip(&predicted).map(|(c, p)| p.map(|p| (c.0 - p.0, c.1 - p.1))).collect();
    let largest = differences.iter().zip(&predicted).filter_map(|(d, p)| Some(size((*d)?) / size((*p)?))).filter(|x| x.is_finite()).reduce(f64::max);
    out["status"] = json!("compared");
    out["computed"] = json!({"real": computed.iter().map(|x| x.0).collect::<Vec<_>>(), "imag": computed.iter().map(|x| x.1).collect::<Vec<_>>()});
    out["difference"] = json!({
        "real": differences.iter().map(|x| x.map(|x| x.0)).collect::<Vec<_>>(),
        "imag": differences.iter().map(|x| x.map(|x| x.1)).collect::<Vec<_>>(),
    });
    out["largest_relative_difference"] = json!(largest);
    Ok(out)
}

#[cfg(test)]
mod tests;
