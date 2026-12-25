//! `results.frequency_response`: a node's amplitude and phase over the frequencies of a harmonic step, and
//! the natural frequency and damping ratio each of its peaks shows.
//!
//! Near a resonance the displacement of a viscously damped mode of natural frequency fₙ and damping ratio ζ is
//! C/(fₙ² − f² + 2iζfₙf) (R. R. Craig, A. J. Kurdila, *Fundamentals of Structural Dynamics*, 2nd ed., Wiley
//! 2006, §3.4). So with λ = f²,
//!
//!   1/|U|² = (λ² − 2λfₙ²(1 − 2ζ²) + fₙ⁴)/C²
//!
//! is a parabola in λ. The one through a peak's three samples has its vertex at λₚ = fₙ²(1 − 2ζ²), the peak
//! between the samples, and its value there over its curvature is d/a = 4ζ²(1 − ζ²)fₙ⁴. With ζ = sin θ the two
//! give tan 2θ = √(d/a)/λₚ and fₙ² = λₚ/cos 2θ. For one mode this is exact however far apart the samples are;
//! other modes add to it, and what a close mode adds stays however close the samples are. Structural damping η, whose 1/|U|² is a parabola
//! too, comes out as the equivalent ζ = η/2, to first order.

use std::f64::consts::PI;

use serde_json::{Value, json};

use super::opt;
use super::path::current_result;
use super::results::{Cell, Table, Want, step_for};
use super::xy::shown_as;
use crate::requirement::Requirement;
use crate::results::{Kind, Quantity, unit_of, with_unit};
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most peaks replied.
const MAX_PEAKS: usize = 20;

pub const FREQUENCY_RESPONSE: CommandSpec = CommandSpec {
    id: "results.frequency_response",
    label: "Frequency Response",
    params: r#"{"step": "Shake", "node": 11, "component": "z", "quantity": "acceleration", "path": "tip-response.csv"} — a node's response over the frequencies of a solved harmonic step: the amplitude and, for one `component` ("x", "y" or "z"; "magnitude", the default, takes the three together and has no phase), the phase, of its "displacement" (default), "velocity" or "acceleration". Replies `x` {label, values}, `amplitude` and `phase` {label, values}, and up to twenty `peaks`, largest first: the `frequency` and `amplitude` of the displacement's peak placed between the sweep's frequencies, and the `natural_frequency` and `damping_ratio` of the mode it shows, from the parabola 1/|U|² is in f² for a single mode (null where the three samples about the peak fit no such parabola). Close modes bias both numbers however fine the sweep, and nothing in the reply tells. A warning names a peak whose neighbours lie outside its half-power band: sweep it more finely. A stale result is refused. With `path` the response is written as CSV. A query: not journalled"#,
    form: Some(super::forms::FREQUENCY_RESPONSE),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run,
};

/// A peak of the displacement amplitude.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Peak {
    frequency: f64,
    amplitude: f64,
    /// The mode's natural frequency and damping ratio.
    mode: Option<(f64, f64)>,
    /// The neighbouring samples lie within its half-power band.
    fine: bool,
}

impl Peak {
    /// What to warn of about the peak near `frequency`, shown with its unit.
    fn warning(&self, frequency: &str) -> Option<String> {
        match self.mode {
            Some(_) if self.fine => None,
            Some(_) => Some(format!(
                "the sweep is coarse at the peak near {frequency}: its neighbours lie outside the half-power band, and other modes may blur its damping"
            )),
            None => Some(format!(
                "the samples about the peak near {frequency} fit no single mode, or its damping is too small for them to show: the peak is the highest sample, with no natural frequency and damping ratio"
            )),
        }
    }
}

/// The peak three samples (frequency, amplitude) show, the middle one the highest.
fn peak(samples: [(f64, f64); 3]) -> Peak {
    let [before, top, after] = samples;
    let sampled = Peak { frequency: top.0, amplitude: top.1, mode: None, fine: false };
    let [p, q, r] = [before, top, after].map(|(f, u)| (f * f, 1.0 / (u * u)));
    let (rise, fall) = ((q.1 - p.1) / (q.0 - p.0), (r.1 - q.1) / (r.0 - q.0));
    let curvature = (fall - rise) / (r.0 - p.0);
    let slope = rise + curvature * (q.0 - p.0);
    let vertex = q.0 - slope / (2.0 * curvature);
    let least = q.1 - slope * slope / (4.0 * curvature);
    if !(curvature > 0.0 && curvature.is_finite() && vertex > 0.0 && least > 0.0 && least.is_finite()) {
        return sampled;
    }
    let width = (least / curvature).sqrt();
    let double_angle = libm::atan(width / vertex);
    Peak {
        frequency: vertex.sqrt(),
        amplitude: 1.0 / least.sqrt(),
        mode: Some(((vertex / libm::cos(double_angle)).sqrt(), libm::sin(0.5 * double_angle))),
        fine: vertex - p.0 <= width && r.0 - vertex <= width,
    }
}

/// The peaks inside a sweep of (frequency, amplitude), the largest first.
fn peaks(sweep: &[(f64, f64)]) -> Vec<Peak> {
    // A sweep over a very narrow range can round neighbouring frequencies to the same number.
    let mut distinct = sweep.to_vec();
    distinct.dedup_by(|next, kept| next.0 <= kept.0);
    let mut found: Vec<Peak> = distinct
        .windows(3)
        .filter_map(|w| match w {
            &[a, b, c] if b.1 > a.1 && b.1 >= c.1 => Some(peak([a, b, c])),
            _ => None,
        })
        .collect();
    found.sort_by(|a, b| b.amplitude.total_cmp(&a.amplitude).then(a.frequency.total_cmp(&b.frequency)));
    found.truncate(MAX_PEAKS);
    found
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let component = match opt::<String>(p, "component")?.as_deref() {
        None | Some("magnitude") => None,
        Some("x") => Some((0, "X")),
        Some("y") => Some((1, "Y")),
        Some("z") => Some((2, "Z")),
        Some(_) => return Err(EngineError::invalid("component", "must be \"x\", \"y\", \"z\" or \"magnitude\"")),
    };
    // Each time derivative multiplies by 2πf and leads by a quarter cycle.
    let (quantity, title, derivatives) = match opt::<String>(p, "quantity")?.as_deref() {
        None | Some("displacement") => (Quantity::Length, "Displacement", 0),
        Some("velocity") => (Quantity::Velocity, "Velocity", 1),
        Some("acceleration") => (Quantity::Acceleration, "Acceleration", 2),
        Some(_) => return Err(EngineError::invalid("quantity", "must be \"displacement\", \"velocity\" or \"acceleration\"")),
    };
    let node = match p.get("node").filter(|v| !v.is_null()) {
        None => return Err(EngineError::param("node", ProblemKind::Required)),
        Some(v) => v.as_u64().and_then(|n| u32::try_from(n).ok()).ok_or_else(|| EngineError::invalid("node", "must be a node label"))?,
    };
    let path = match p.get("path") {
        None | Some(Value::Null) => None,
        Some(_) => Some(super::file_param(s, p, "path", fieldcraft_io::roots::Access::Write)?),
    };
    let step = step_for(s, p, Want::Harmonic)?;
    let result = current_result(s, &step)?;
    let Kind::Harmonic(h) = result.kind() else {
        return Err(EngineError::Params(format!("step `{step}` is not a harmonic step: only one has a response over frequency")));
    };
    let at = h.nodes.binary_search(&node).map_err(|_| EngineError::invalid("node", format!("node {node} has no response in step `{step}`")))?;

    let mut sweep = Vec::with_capacity(h.frames.len());
    let mut phases = Vec::with_capacity(h.frames.len());
    for frame in &h.frames {
        let (Some(re), Some(im)) = (frame.displacement.get(at), frame.displacement_imag.get(at)) else {
            return Err(EngineError::Params(format!("step `{step}` keeps no displacement at node {node}")));
        };
        let (amplitude, phase) = match component {
            Some((k, _)) => fieldcraft_solver::harmonic::amplitude_and_phase(re[k], im[k]),
            None => (re.iter().chain(im).map(|v| v * v).sum::<f64>().sqrt(), 0.0),
        };
        if !(frame.frequency.is_finite() && amplitude.is_finite()) {
            return Err(EngineError::Params(format!("the response of step `{step}` at node {node} is not finite")));
        }
        sweep.push((frame.frequency, amplitude));
        let turned = phase + 0.5 * PI * f64::from(derivatives);
        phases.push(if turned > PI { turned - 2.0 * PI } else { turned });
    }

    let units = s.units();
    let (frequency, value, angle) = (shown_as(units, Quantity::Frequency), shown_as(units, quantity), shown_as(units, Quantity::Angle));
    let derived = |f: f64, u: f64| u * (2.0 * PI * f).powi(derivatives);
    let found = peaks(&sweep);
    let mut warnings: Vec<String> = h.warnings.clone();
    let unit = unit_of(Quantity::Frequency, units).unwrap_or_default();
    warnings.extend(found.iter().filter_map(|p| p.warning(&format!("{:.6} {unit}", frequency(p.frequency)))));
    let xs: Vec<f64> = sweep.iter().map(|s| frequency(s.0)).collect();
    let amplitudes: Vec<f64> = sweep.iter().map(|s| value(derived(s.0, s.1))).collect();
    let angles: Vec<f64> = phases.iter().map(|a| angle(*a)).collect();
    let label = |what: &str, q: Quantity| {
        let axis = component.map(|c| format!(" {}", c.1)).unwrap_or_default();
        with_unit(&format!("{title} {what}{axis} at node {node}"), unit_of(q, units).as_deref())
    };
    let x_label = with_unit("Frequency", unit_of(Quantity::Frequency, units).as_deref());
    let (y_label, phase_label) = (label("amplitude", quantity), label("phase", Quantity::Angle));
    let peaks: Vec<Value> = found
        .iter()
        .map(|p| {
            json!({
                "frequency": frequency(p.frequency),
                "amplitude": value(derived(p.frequency, p.amplitude)),
                "natural_frequency": p.mode.map(|m| frequency(m.0)),
                "damping_ratio": p.mode.map(|m| m.1),
            })
        })
        .collect();
    let mut out = json!({
        "step": step,
        "node": node,
        "x": {"axis": "frequency", "label": x_label, "values": xs},
        "amplitude": {"label": y_label, "values": amplitudes},
        "phase": component.map(|_| json!({"label": phase_label, "values": angles})),
        "peaks": peaks,
        "warnings": warnings,
    });
    if let Some(path) = path {
        let mut header = vec![x_label, y_label];
        header.extend(component.map(|_| phase_label));
        let rows = (0..xs.len())
            .map(|i| {
                let columns = [Some(&xs), Some(&amplitudes), component.map(|_| &angles)];
                columns.into_iter().flatten().filter_map(|c| c.get(i)).map(|v| Cell::Number(*v)).collect()
            })
            .collect();
        fieldcraft_io::fs::write_output(std::path::Path::new(&path), Table { header, rows }.csv().as_bytes())?;
        out["path"] = json!(path);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    const MASS: f64 = 2.5;
    const STIFFNESS: f64 = 1e4;
    const FORCE: f64 = 5.0;

    /// Node 2, a mass on a spring along X, pushed at 5 to 20 Hz; its natural frequency is 10.07 Hz.
    fn oscillator(damping: Value) -> Session {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}},
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [1, 0, 0]}},
            {"command": "model.set.create", "params": {"name": "base", "nodes": [1]}},
            {"command": "model.set.create", "params": {"name": "mass", "nodes": [2]}},
            {"command": "model.mass.create", "params": {"name": "m", "target": {"set": "mass"}, "mass": MASS}},
            {"command": "model.spring.create", "params": {"name": "kx", "type": "spring", "first": {"set": "base"}, "second": {"set": "mass"}, "direction": {"dof": 1}, "stiffness": STIFFNESS}},
            {"command": "model.boundary_condition.create", "params": {"name": "fix", "type": "fixed", "target": {"set": "base"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "guide", "type": "displacement", "target": {"set": "mass"}, "values": [null, 0, 0, null, null, null]}},
            {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "mass"}, "vector": [FORCE, 0, 0]}},
            {"command": "model.step.create", "params": {"name": "Shake", "procedure": {"type": "harmonic", "start_hz": 5, "stop_hz": 20, "points": 121, "damping": damping}, "boundary_conditions": ["fix", "guide"], "loads": ["push"]}},
            {"command": "solve.harmonic", "params": {"step": "Shake"}}
        ]))
        .unwrap();
        s
    }

    fn numbers(v: &Value) -> Vec<f64> {
        v["values"].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect()
    }

    /// A viscously damped oscillator: F/√((k − mω²)² + (cω)²) and its lag, times ω and ω² for the velocity and
    /// the acceleration, whose phases lead by a quarter and half a cycle; the peak gives back fₙ and ζ.
    #[test]
    fn an_oscillator_gives_back_its_frequency_and_damping() {
        let omega = (STIFFNESS / MASS).sqrt();
        let (natural, ratio) = (omega / (2.0 * PI), 0.03);
        let mut s = oscillator(json!({"alpha": 2.0 * ratio * omega}));
        let journal = s.journal.len();
        for (quantity, power) in [("displacement", 0), ("velocity", 1), ("acceleration", 2)] {
            let r = s.execute("results.frequency_response", &json!({"node": 2, "component": "x", "quantity": quantity})).unwrap();
            let (xs, ys, phases) = (numbers(&r["x"]), numbers(&r["amplitude"]), numbers(&r["phase"]));
            assert_eq!((xs.len(), ys.len(), phases.len()), (121, 121, 121));
            let c = 2.0 * ratio * omega * MASS;
            for ((f, y), phase) in xs.iter().zip(&ys).zip(&phases) {
                let w = 2.0 * PI * f;
                let (re, im) = (STIFFNESS - MASS * w * w, c * w);
                assert!((y / (FORCE / re.hypot(im) * w.powi(power)) - 1.0).abs() < 1e-9, "{quantity} at {f}");
                let lead = -im.atan2(re) + 0.5 * PI * f64::from(power) - phase;
                assert!((lead / (2.0 * PI) - (lead / (2.0 * PI)).round()).abs() < 1e-9, "{quantity} at {f}: {phase}");
            }
            let peak = &r["peaks"][0];
            assert_eq!(r["peaks"].as_array().unwrap().len(), 1, "{peak}");
            let close = |key: &str, want: f64| (peak[key].as_f64().unwrap() / want - 1.0).abs() < 1e-6;
            assert!(close("natural_frequency", natural) && close("damping_ratio", ratio), "{peak}");
            let top = natural * (1.0 - 2.0 * ratio * ratio).sqrt();
            let height = FORCE / STIFFNESS / (2.0 * ratio * (1.0 - ratio * ratio).sqrt()) * (2.0 * PI * top).powi(power);
            assert!(close("frequency", top) && close("amplitude", height), "{peak}");
            assert!(!r["warnings"].to_string().contains("coarse"), "{r}");
        }
        assert_eq!(s.journal.len(), journal, "a query");

        // The three components together are the only one that moves, without a phase.
        let dir = crate::tests::TempDir::new();
        let file = dir.path().join("response.csv");
        let r = s.execute("results.frequency_response", &json!({"node": 2, "path": file.to_str().unwrap()})).unwrap();
        assert!(r["phase"].is_null() && (r["peaks"][0]["damping_ratio"].as_f64().unwrap() / ratio - 1.0).abs() < 1e-6, "{r}");
        assert_eq!(std::fs::read_to_string(&file).unwrap().lines().count(), 122);
    }

    /// Without a `step`, the harmonic one is read though a static one comes first by name and is shown; a
    /// static one asked for is refused by its kind.
    #[test]
    fn the_default_step_is_the_harmonic_one() {
        let mut s = oscillator(json!({"structural": 0.06}));
        s.execute(
            "model.step.create",
            &json!({"name": "A", "procedure": {"type": "static"}, "boundary_conditions": ["fix", "guide"], "loads": ["push"]}),
        )
        .unwrap();
        s.execute("solve.static", &json!({"step": "A"})).unwrap();
        s.execute("results.deformed", &json!({"step": "A"})).unwrap();
        assert_eq!(s.execute("results.frequency_response", &json!({"node": 2})).unwrap()["step"], "Shake");
        let e = s.execute("results.frequency_response", &json!({"node": 2, "step": "A"})).unwrap_err().to_string();
        assert!(e.contains("not a harmonic step"), "{e}");
    }

    /// Structural damping shows as half its loss factor.
    #[test]
    fn structural_damping_is_twice_the_ratio() {
        let mut s = oscillator(json!({"structural": 0.06}));
        let r = s.execute("results.frequency_response", &json!({"node": 2, "component": "x"})).unwrap();
        let ratio = r["peaks"][0]["damping_ratio"].as_f64().unwrap();
        assert!((ratio / 0.03 - 1.0).abs() < 2e-3, "{ratio}");
    }

    /// Samples far off the peak still place one mode exactly, and say they are coarse; a flat or undamped
    /// top keeps its sample.
    #[test]
    fn a_coarse_peak_is_placed_and_flagged() {
        let mode = |f: f64| 1.0 / ((1.0 - f * f).powi(2) + (0.04 * f).powi(2)).sqrt();
        let [a, b, c] = [0.9, 0.97, 1.08].map(|f| (f, mode(f)));
        let p = peak([a, b, c]);
        let (natural, ratio) = p.mode.unwrap();
        assert!((natural - 1.0).abs() < 1e-9 && (ratio - 0.02).abs() < 1e-9 && !p.fine, "{p:?}");
        assert!(p.warning("1 Hz").unwrap().contains("coarse at the peak near 1 Hz"));
        let [a, b, c] = [0.99, 1.0, 1.01].map(|f| (f, mode(f)));
        let p = peak([a, b, c]);
        assert!(p.fine && p.warning("1 Hz").is_none());
        let flat = peak([(1.0, 0.0), (2.0, 1.0), (3.0, 0.0)]);
        assert_eq!((flat.frequency, flat.amplitude, flat.mode), (2.0, 1.0, None));
        assert!(flat.warning("2 Hz").unwrap().contains("fit no single mode"));
        assert!(peaks(&[(1.0, 1.0), (2.0, 2.0), (3.0, 3.0)]).is_empty(), "still rising");
    }

    /// Neighbouring frequencies a very narrow sweep rounds to one number: no peak on a rise, and a true one kept.
    #[test]
    fn repeated_frequencies_make_no_peak() {
        assert!(peaks(&[(1.0, 1.0), (2.0, 2.0), (2.0, 2.0)]).is_empty());
        assert_eq!(peaks(&[(1.0, 1.0), (2.0, 2.0), (2.0, 2.0), (3.0, 1.0)]).len(), 1);
    }

    #[test]
    fn hostile_params_are_refused() {
        let mut s = oscillator(json!({"alpha": 1}));
        for p in [
            json!({}),
            json!({"node": 0}),
            json!({"node": 99}),
            json!({"node": -1}),
            json!({"node": "tip"}),
            json!({"node": 2, "component": "w"}),
            json!({"node": 2, "component": 1}),
            json!({"node": 2, "quantity": "stress"}),
            json!({"node": 2, "step": "Nope"}),
        ] {
            let e = s.execute("results.frequency_response", &p).expect_err("an error");
            assert!(!matches!(e, EngineError::Internal { .. }), "{p} panicked: {e}");
        }
    }
}
