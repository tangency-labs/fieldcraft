//! `results.sparameters`, `results.port_modes`, `results.far_field`: what a driven
//! electromagnetic step's stored result holds (RFC 0001 §3.5), read by commands so that scripts,
//! MCP, exports and the panels that draw them get the same numbers.
//!
//! The S-matrix is normalised to unit power of each port's mode, or of a lumped port's resistance,
//! reference planes at the ports (docs/rfc/0001-phase3-driven.md). A Touchstone file declares the impedance its S-parameters
//! are normalised to, which a waveguide mode does not have uniquely (D. M. Pozar, *Microwave
//! Engineering*, 4th ed., Wiley 2012, §4.1): `results.sparameters` writes no file until the
//! matrix can be renormalised to a chosen reference impedance (power waves, K. Kurokawa, IEEE
//! Trans. MTT 13(2):194–202, 1965); [`fieldcraft_io::touchstone`] is the writer it will use.
//! The far field is the one `solve.driven` computed on its
//! Huygens box (docs/rfc/0001-phase4-open.md); directivity in dBi is 10 log₁₀ D (C. A. Balanis,
//! *Antenna Theory*, 4th ed., Wiley 2016, §2.6).

use fieldcraft_solver::cavity::SPEED_OF_LIGHT;
use serde_json::{Value, json};

use super::opt;
use super::results::{Want, step_for};
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};
use fieldcraft_model::units::radians_to_degrees;
use fieldcraft_solver::DrivenResult;

pub const SPARAMETERS: CommandSpec = CommandSpec {
    id: "results.sparameters",
    label: "S-Parameters",
    params: r#"{"step": "Sweep"} — a solved driven step's S-matrix per frequency (hertz): S[q][p] (the wave leaving port q when port p is driven, normalised to unit power of each port's mode, or of a lumped port's resistance, reference planes at the ports) as `s` ([re, im]), `db` (20 log₁₀ |S|) and `phase` (degrees), with the ports' numbers and modes: a port of several modes (two strips in a shield: TEM even, then TEM odd) has a row and a column for each, and `mode_numbers` then gives every row's mode number, from 1 within its port. S holds while each port carries its mode alone: below every port's next cutoff (results.port_modes; for TEM an estimate from above), else solve.driven warns. Writing a Touchstone file (`path`, `format`) is not supported yet: the file declares a reference impedance, and these S-parameters are normalised to each port's mode, not to one impedance. `step` is the driven step shown, or the first solved, when empty. Replies {step, stale, ports, modes, points}, with `mode_numbers` added when a port has several modes"#,
    form: Some(super::forms::RESULTS_SPARAMETERS),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: sparameters,
};

pub const PORT_MODES: CommandSpec = CommandSpec {
    id: "results.port_modes",
    label: "Port Modes",
    params: r#"{"step": "Sweep"} — a solved driven step's ports: each port's mode (TE10, TEM, the two modes `TEM even` and `TEM odd` of a port on two strips in a shield, one entry each, `quasi-TEM` of a strip in a shield over more than one medium, `hybrid` of a guide of several media with no conductor inside it, or `lumped` for a lumped port, which has a `resistance` in place of cutoffs, β and guide wavelength, all null, and its width across the gap and the gap as its sides), the broad and narrow sides of its rectangle or of its ring's extent, its cutoff (0 for TEM and quasi-TEM) and the next mode's cutoff (but for TE10 an estimate from above on the port's mesh, so just under it a second mode may already propagate; a finer mesh sharpens it), and per frequency each mode's propagation constant `beta` ([re, im]: real above cutoff, negative imaginary below), `guide_wavelength` (2π / Re β, null below cutoff) and `effective_permittivity` ((β / k₀)², the relative permittivity of a medium whose plane wave has that β; null below cutoff). Replies {step, stale, ports, points}, with `mode_numbers` (each entry's, from 1 within its port) added when a port has several modes"#,
    form: Some(super::forms::RESULTS_PORT_MODES),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: port_modes,
};

pub const FAR_FIELD: CommandSpec = CommandSpec {
    id: "results.far_field",
    label: "Far Field",
    params: r#"{"step": "Radiate", "port": 1} — the far field a driven step's sources gave, or the far field of one selected port when ports drive the step, as solve.driven computed it with `far_field`: per frequency the `power` out through the Huygens box and per direction `theta` and `phi` (degrees), `e_theta` and `e_phi` (r e^{jkr} E, [re, im], V), `directivity`, `directivity_db` (dBi) and, for one plane wave, the bistatic `cross_section`; port fields also give `gain`, `gain_db` (null when the port accepts no power), `realized_gain` and `realized_gain_db`. A port below cutoff has a null far field (`power`, `pattern` and `peak` all null). `peak` is the direction of largest directivity among those asked for. A port choice is required for port-driven steps; `port` is not accepted for source-driven steps. On a port of several modes `mode_number` (from 1, as results.port_modes lists them) is required too, and chooses the mode driven. Refused for a step solved without `far_field`. Replies {step, stale, points}, with `port` added for a port-driven step, and `mode_number` and `mode` (its name) on a port of several modes"#,
    form: Some(super::forms::RESULTS_FAR_FIELD),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: far_field,
};

/// The driven result `p` names (or the one shown, or the first solved), and whether it is
/// current; with `ports`, refused for a step its sources drive, which has none.
fn driven<'s>(s: &'s Session, p: &Value, ports: bool) -> Result<(String, &'s DrivenResult, bool)> {
    // An empty `step` (a form's picker left blank) asks for the shown or first solved one.
    let unnamed;
    let p = match p.as_object() {
        Some(o) if o.get("step").and_then(Value::as_str).is_some_and(str::is_empty) => {
            unnamed = Value::Object(o.iter().filter(|(k, _)| *k != "step").map(|(k, v)| (k.clone(), v.clone())).collect());
            &unnamed
        }
        _ => p,
    };
    let step = step_for(s, p, Want::Driven)?;
    // `step_for` found a driven result for `step`.
    let Some((r, current)) = s.latest_result(&step) else { return Err(EngineError::Params(format!("step `{step}` has no result"))) };
    let Kind::Driven(d) = r.kind() else { return Err(EngineError::Params(format!("step `{step}` is not a driven step"))) };
    if ports && d.ports.is_empty() {
        return Err(EngineError::Params(format!("step `{step}` is driven by sources and has no ports; read results.far_field")));
    }
    Ok((step, d, current))
}

/// The row of S, and of every array with an entry per port, that `port` and `mode_number` name. A port of several
/// modes needs the number: its first mode alone is not the port's answer.
fn row_of(step: &str, r: &DrivenResult, port: u32, mode_number: Option<u32>) -> Result<usize> {
    let rows = r.modes_of(port);
    let listed = || {
        let names = rows.iter().enumerate().map(|(k, row)| format!("{} ({})", k + 1, r.ports.get(*row).map_or("", |m| m.mode.as_str())));
        names.collect::<Vec<_>>().join(", ")
    };
    let refused = |why: String| Err(EngineError::Params(why));
    match (rows.as_slice(), mode_number) {
        ([], _) => {
            let mut numbers: Vec<u32> = r.ports.iter().map(|p| p.port).collect();
            numbers.dedup();
            let numbers: Vec<String> = numbers.iter().map(u32::to_string).collect();
            refused(format!("step `{step}` has no port {port}; choose one of {}", numbers.join(", ")))
        }
        ([row], None) => Ok(*row),
        (_, None) => refused(format!("port {port} of step `{step}` has {} modes; choose one with `mode_number`: {}", rows.len(), listed())),
        (_, Some(n)) => match (n as usize).checked_sub(1).and_then(|k| rows.get(k)) {
            Some(row) => Ok(*row),
            None => refused(format!("port {port} of step `{step}` has no mode number {n}; choose one of {}", listed())),
        },
    }
}

/// `reply` with each row's mode number, where a port has several modes.
pub(super) fn with_mode_numbers(mut reply: Value, r: &DrivenResult) -> Value {
    if let Some(numbers) = r.mode_numbers() {
        reply["mode_numbers"] = json!(numbers);
    }
    reply
}

fn sparameters(s: &mut Session, p: &Value) -> Result<Value> {
    if ["path", "format"].iter().any(|k| p.get(k).is_some_and(|v| !v.is_null())) {
        return Err(EngineError::Params(
            "not supported yet: writing S-parameters to a Touchstone file. The file declares the impedance its S-parameters are normalised to, and a driven step's are normalised to each port's mode; read them from the reply".into(),
        ));
    }
    let (step, r, current) = driven(s, p, true)?;
    let points: Vec<Value> = r
        .points
        .iter()
        .map(|pt| {
            let converted: Vec<Vec<[f64; 2]>> =
                pt.s.iter()
                    .map(|row| {
                        row.iter()
                            .map(|&v| {
                                let [level, phase] = fieldcraft_solver::decibels_and_phase(v);
                                [level, radians_to_degrees(phase)]
                            })
                            .collect()
                    })
                    .collect();
            let part = |k: usize| -> Value { converted.iter().map(|row| row.iter().map(|v| v[k]).collect::<Value>()).collect() };
            json!({"frequency": pt.frequency, "s": pt.s, "db": part(0), "phase": part(1)})
        })
        .collect();
    let reply = json!({
        "step": step,
        "stale": !current,
        "ports": r.ports.iter().map(|m| m.port).collect::<Vec<_>>(),
        "modes": r.ports.iter().map(|m| &m.mode).collect::<Vec<_>>(),
        "points": points,
    });
    Ok(with_mode_numbers(reply, r))
}

fn port_modes(s: &mut Session, p: &Value) -> Result<Value> {
    let (step, r, current) = driven(s, p, true)?;
    let points: Vec<Value> = r
        .points
        .iter()
        .map(|pt| {
            let wavelength: Vec<Option<f64>> =
                pt.beta.iter().map(|b| b.and_then(|[re, _]| (re.is_finite() && re > 0.0).then(|| std::f64::consts::TAU / re))).collect();
            // β / k₀ is the wavelength in vacuum over the guide's.
            let permittivity: Vec<Option<f64>> = wavelength.iter().map(|w| w.map(|w| (SPEED_OF_LIGHT / (pt.frequency * w)).powi(2))).collect();
            json!({"frequency": pt.frequency, "beta": pt.beta, "guide_wavelength": wavelength, "effective_permittivity": permittivity})
        })
        .collect();
    Ok(with_mode_numbers(json!({"step": step, "stale": !current, "ports": r.ports, "points": points}), r))
}

fn far_field(s: &mut Session, p: &Value) -> Result<Value> {
    let (step, r, current) = driven(s, p, false)?;
    let (port, mode_number) = (opt::<u32>(p, "port")?, opt::<u32>(p, "mode_number")?);
    if r.ports.is_empty() {
        if port.is_some() || mode_number.is_some() {
            return Err(EngineError::Params(format!("step `{step}` is driven by sources and has no port to select")));
        }
        if r.points.iter().all(|pt| pt.far_field.is_none()) {
            return Err(EngineError::Params(format!("step `{step}` was solved without a far field; run solve.driven with `far_field`")));
        }
        let points: Vec<Value> = r.points.iter().filter_map(|pt| pt.far_field.as_ref().map(|f| far_field_point(pt.frequency, f, false))).collect();
        return Ok(json!({"step": step, "stale": !current, "points": points}));
    }
    let Some(port) = port else {
        return Err(EngineError::Params(format!("step `{step}` is driven by its ports; choose a port with `port`")));
    };
    let row = row_of(&step, r, port, mode_number)?;
    if r.points.iter().all(|pt| pt.port_far_fields.is_none()) {
        return Err(EngineError::Params(format!("step `{step}` was solved without a far field; run solve.driven with `far_field`")));
    }
    let points: Vec<Value> = r
        .points
        .iter()
        .map(|pt| {
            let far_field = pt.port_far_fields.as_ref().and_then(|fields| fields.get(row)).and_then(|f| f.far_field.as_ref());
            match far_field {
                Some(f) => far_field_point(pt.frequency, f, true),
                None => json!({"frequency": pt.frequency, "power": null, "pattern": null, "peak": null}),
            }
        })
        .collect();
    let mut reply = json!({"step": step, "stale": !current, "port": port, "points": points});
    if r.modes_of(port).len() > 1 {
        reply["mode_number"] = json!(mode_number);
        reply["mode"] = json!(r.ports.get(row).map(|m| &m.mode));
    }
    Ok(reply)
}

/// One frequency's far field as the reply gives it, with the gains when a `port` drove it.
fn far_field_point(frequency: f64, f: &fieldcraft_solver::FarFieldPoint, port: bool) -> Value {
    let db = |d: Option<f64>| d.filter(|d| *d > 0.0).map(|d| 10.0 * libm::log10(d));
    let pattern: Vec<Value> = f
        .pattern
        .iter()
        .map(|d| {
            let mut point = json!({
                "theta": radians_to_degrees(d.theta),
                "phi": radians_to_degrees(d.phi),
                "e_theta": d.e_theta,
                "e_phi": d.e_phi,
                "directivity": d.directivity,
                "directivity_db": db(d.directivity),
                "cross_section": d.cross_section,
            });
            if port {
                point["gain"] = json!(d.gain);
                point["gain_db"] = json!(db(d.gain));
                point["realized_gain"] = json!(d.realized_gain);
                point["realized_gain_db"] = json!(db(d.realized_gain));
            }
            point
        })
        .collect();
    // The first of equal largest directivities, so the reply is the same on every run.
    let peak = f.pattern.iter().filter_map(|d| d.directivity.map(|v| (d, v))).reduce(|a, b| if b.1 > a.1 { b } else { a });
    json!({
        "frequency": frequency,
        "power": f.power,
        "pattern": pattern,
        "peak": peak.map(|(d, v)| json!({"theta": radians_to_degrees(d.theta), "phi": radians_to_degrees(d.phi), "directivity": v, "directivity_db": db(Some(v))})),
    })
}

#[cfg(test)]
mod tests {
    use serde_json::{Value, json};

    use crate::Session;
    use crate::cmd::solve::tests::copper_guide;
    use fieldcraft_model::units::radians_to_degrees;

    fn solved_guide() -> (Session, Value) {
        let mut s = Session::default();
        copper_guide(&mut s);
        let reply = s.execute("solve.driven", &json!({"step": "Sweep"})).unwrap();
        (s, reply)
    }

    fn temp(name: &str) -> String {
        std::env::temp_dir().join(format!("fieldcraft-em-{}-{name}", std::process::id())).to_string_lossy().into_owned()
    }

    /// The stored S-matrix is the one solve.driven replied with; |S21| is close to 1 (0 dB) on the
    /// short copper guide, |S11| far below it; the reply is stale once the model changes.
    #[test]
    fn the_s_matrix_is_read_from_the_stored_result() {
        let (mut s, solved) = solved_guide();
        let r = s.execute("results.sparameters", &json!({})).unwrap();
        assert_eq!(r["step"], "Sweep");
        assert_eq!(r["ports"], json!([1, 2]));
        assert_eq!(r["modes"], json!(["TE10", "TE10"]), "{r}");
        assert_eq!(r["points"][0]["s"], solved["points"][0]["s"]);
        assert_eq!(r["points"][0]["frequency"], solved["points"][0]["frequency"]);
        let db = |q: usize, p: usize| r["points"][0]["db"][q][p].as_f64().unwrap();
        assert!(db(1, 0).abs() < 0.1 && db(0, 1).abs() < 0.1, "{r}");
        assert!(db(0, 0) < -20.0, "{r}");
        let [re, im] = [solved["points"][0]["s"][1][0][0].as_f64().unwrap(), solved["points"][0]["s"][1][0][1].as_f64().unwrap()];
        assert_eq!(r["points"][0]["phase"][1][0].as_f64(), Some(radians_to_degrees(fieldcraft_solver::decibels_and_phase([re, im])[1])));
        assert_eq!(r["stale"], false);
        let f = 1.5 * fieldcraft_solver::cavity::SPEED_OF_LIGHT / 2.0;
        let first_order = json!({"name": "Sweep", "procedure": {"type": "driven", "start_hz": f, "stop_hz": f, "order": 1}, "boundary_conditions": ["copper", "p1", "p2"]});
        s.execute("model.step.edit", &first_order).unwrap();
        assert_eq!(s.execute("results.sparameters", &json!({"step": "Sweep"})).unwrap()["stale"], true);
    }

    /// Writing a Touchstone file is refused, whatever its format, and writes nothing; a null
    /// `path` or `format` asks for nothing.
    #[test]
    fn a_touchstone_file_is_not_written_yet() {
        let (mut s, _) = solved_guide();
        let path = temp("guide.s2p");
        for p in [json!({"path": path}), json!({"path": path, "format": "db"}), json!({"format": "ri"})] {
            let e = s.execute("results.sparameters", &p).unwrap_err().to_string();
            assert!(e.contains("not supported yet") && e.contains("Touchstone"), "{e}");
        }
        assert!(std::fs::metadata(&path).is_err(), "nothing is written");
        assert!(s.execute("results.sparameters", &json!({"path": null, "format": null})).is_ok());
    }

    /// Each port's mode and its β per frequency, as solve.driven gave them, and the guide
    /// wavelength 2π / β.
    #[test]
    fn port_modes_are_read_from_the_stored_result() {
        let (mut s, solved) = solved_guide();
        let r = s.execute("results.port_modes", &json!({"step": "Sweep"})).unwrap();
        assert_eq!(r["ports"], solved["ports"]);
        assert_eq!(r["points"][0]["beta"], solved["points"][0]["beta"]);
        let beta = r["points"][0]["beta"][0][0].as_f64().unwrap();
        let wavelength = r["points"][0]["guide_wavelength"][0].as_f64().unwrap();
        assert!((wavelength * beta / std::f64::consts::TAU - 1.0).abs() < 1e-12, "{r}");
        // (β / k₀)² of an air-filled guide is 1 − (f_c / f)², here f = 1.5 f_c.
        let permittivity = r["points"][0]["effective_permittivity"][0].as_f64().unwrap();
        assert!((permittivity - 5.0 / 9.0).abs() < 1e-12, "{r}");
    }

    /// The far field in degrees and dBi, its peak the first of the largest directivities; a step
    /// solved without one is refused.
    #[test]
    fn the_far_field_is_read_from_the_stored_result() {
        let (mut s, _) = solved_guide();
        let e = s.execute("results.far_field", &json!({"port": 1})).unwrap_err().to_string();
        assert!(e.contains("without a far field"), "{e}");
        // An empty step is the shown or first solved driven step, as the params docs say.
        for cmd in ["results.sparameters", "results.port_modes"] {
            let named = s.execute(cmd, &json!({"step": "Sweep"})).unwrap();
            assert_eq!(s.execute(cmd, &json!({"step": ""})).unwrap(), named, "{cmd}");
        }
        let Some(crate::StepResult::Implicit(fieldcraft_solver::StepResult::Driven(mut r))) = s.result("Sweep").map(|r| r.as_ref().clone()) else {
            panic!("a driven result")
        };
        r.ports.clear();
        for point in &mut r.points {
            point.s.clear();
            point.beta.clear();
            point.absorbed.clear();
        }
        let direction = |theta: f64, directivity: f64| fieldcraft_solver::PatternPoint {
            theta: theta.to_radians(),
            phi: 0.0,
            e_theta: [1.0, 0.0],
            e_phi: [0.0, 0.0],
            directivity: Some(directivity),
            cross_section: None,
            gain: None,
            realized_gain: None,
        };
        r.points[0].far_field =
            Some(fieldcraft_solver::FarFieldPoint { power: 2.0, pattern: vec![direction(45.0, 0.75), direction(90.0, 1.5), direction(135.0, 1.5)] });
        s.store_result(crate::StepResult::Implicit(fieldcraft_solver::StepResult::Driven(r)));
        let reply = s.execute("results.far_field", &json!({"step": "Sweep"})).unwrap();
        let point = &reply["points"][0];
        let theta = point["pattern"][1]["theta"].as_f64().unwrap();
        assert!((theta - 90.0).abs() < 1e-12, "{reply}");
        let db = point["pattern"][1]["directivity_db"].as_f64().unwrap();
        assert!((db - 10.0 * 1.5f64.log10()).abs() < 1e-12, "{reply}");
        assert!((point["peak"]["theta"].as_f64().unwrap() - 90.0).abs() < 1e-12, "the first of equal peaks: {reply}");
        assert!(point["power"].as_f64().is_some_and(|p| p > 0.0), "{reply}");
        let named = s.execute("results.far_field", &json!({"step": "Sweep"})).unwrap();
        assert_eq!(s.execute("results.far_field", &json!({"step": ""})).unwrap(), named);
        let port = s.execute("results.far_field", &json!({"step": "Sweep", "port": 1})).unwrap_err().to_string();
        assert!(port.contains("driven by sources"), "{port}");
    }

    #[test]
    fn the_port_far_field_requires_and_selects_a_port() {
        let (mut s, _) = solved_guide();
        let Some(crate::StepResult::Implicit(fieldcraft_solver::StepResult::Driven(mut r))) = s.result("Sweep").map(|r| r.as_ref().clone()) else {
            panic!("a driven result")
        };
        let direction = fieldcraft_solver::PatternPoint {
            theta: 0.5,
            phi: 0.25,
            e_theta: [1.0, -0.5],
            e_phi: [0.0, 0.0],
            directivity: Some(1.5),
            cross_section: None,
            gain: Some(1.25),
            realized_gain: Some(0.75),
        };
        let far_field = fieldcraft_solver::FarFieldPoint { power: 2.0, pattern: vec![direction] };
        r.points[0].port_far_fields = Some(vec![
            fieldcraft_solver::PortFarField { port: 1, far_field: Some(far_field) },
            fieldcraft_solver::PortFarField { port: 2, far_field: None },
        ]);
        r.points[0].beta[1] = Some([0.0, -1.0]);
        s.store_result(crate::StepResult::Implicit(fieldcraft_solver::StepResult::Driven(r)));

        let missing = s.execute("results.far_field", &json!({"step": "Sweep"})).unwrap_err().to_string();
        assert!(missing.contains("choose a port"), "{missing}");
        let selected = s.execute("results.far_field", &json!({"step": "Sweep", "port": 1})).unwrap();
        assert_eq!(selected["port"], 1);
        // The same flat point shape as a source-driven far field, with the gains added.
        let point = &selected["points"][0];
        assert!(point["power"].as_f64().is_some_and(|p| p > 0.0), "{selected}");
        let direction = &point["pattern"][0];
        assert_eq!(direction["gain"], 1.25);
        assert_eq!(direction["realized_gain"], 0.75);
        assert!(direction["gain_db"].as_f64().is_some(), "{selected}");
        assert!(point["peak"]["directivity_db"].as_f64().is_some(), "{selected}");
        let below_cutoff = s.execute("results.far_field", &json!({"step": "Sweep", "port": 2})).unwrap();
        let point = &below_cutoff["points"][0];
        assert_eq!(point["frequency"], selected["points"][0]["frequency"]);
        assert!(point["power"].is_null() && point["pattern"].is_null() && point["peak"].is_null(), "{below_cutoff}");
        let invalid = s.execute("results.far_field", &json!({"step": "Sweep", "port": 3})).unwrap_err().to_string();
        assert!(invalid.contains("has no port 3"), "{invalid}");
        // A port of one mode is the same with and without its mode number, and has no second.
        assert_eq!(s.execute("results.far_field", &json!({"step": "Sweep", "port": 1, "mode_number": 1})).unwrap(), selected);
        for n in [0, 2, u32::MAX] {
            let e = s.execute("results.far_field", &json!({"step": "Sweep", "port": 1, "mode_number": n})).unwrap_err().to_string();
            assert!(e.contains(&format!("no mode number {n}; choose one of 1 (TE10)")), "{e}");
        }
    }

    /// What does not fit is refused, and nothing panics: no driven result, another kind of step,
    /// a wrong extension, a format or step of the wrong type.
    #[test]
    fn em_results_hostile_params_never_panic() {
        let mut empty = Session::default();
        for cmd in ["results.sparameters", "results.port_modes", "results.far_field"] {
            assert!(empty.execute(cmd, &json!({})).is_err(), "{cmd} with nothing solved");
        }
        let (mut s, _) = solved_guide();
        s.execute("model.step.create", &json!({"name": "Modes", "procedure": {"type": "cavity", "modes": 1}, "boundary_conditions": ["copper"]}))
            .unwrap();
        s.execute("solve.cavity", &json!({"step": "Modes"})).unwrap();
        let refused = [
            ("results.sparameters", json!({"step": "Modes"})),
            ("results.sparameters", json!({"step": "Nope"})),
            ("results.sparameters", json!({"step": 7})),
            ("results.sparameters", json!({"format": "touchstone"})),
            ("results.sparameters", json!({"format": 3})),
            ("results.sparameters", json!({"path": temp("guide.s3p")})),
            ("results.sparameters", json!({"path": temp("guide.csv")})),
            ("results.sparameters", json!({"path": ""})),
            ("results.sparameters", json!({"path": "a\u{0}b.s2p"})),
            ("results.sparameters", json!({"path": 5})),
            ("results.port_modes", json!({"step": "Modes"})),
            ("results.port_modes", json!({"step": []})),
            ("results.far_field", json!({"step": "Modes"})),
            ("results.far_field", json!({"step": {"a": 1}})),
            ("results.far_field", json!({"step": "Sweep", "port": "1"})),
            ("results.far_field", json!({"step": "Sweep", "port": -1})),
            ("results.far_field", json!({"step": "Sweep", "port": 1.5})),
            ("results.far_field", json!({"step": "Sweep", "port": 1, "mode_number": "2"})),
            ("results.far_field", json!({"step": "Sweep", "port": 1, "mode_number": -1})),
        ];
        for (cmd, p) in &refused {
            let mut t = s.clone();
            let results = t.results.clone();
            assert!(t.execute(cmd, p).is_err(), "{cmd} {p} was accepted");
            assert_eq!(t.results, results, "{cmd} {p}");
        }
    }
}
