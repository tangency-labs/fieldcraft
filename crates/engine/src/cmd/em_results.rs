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

use serde_json::{Value, json};

use super::results::{Want, step_for};
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};
use fieldcraft_model::units::radians_to_degrees;
use fieldcraft_solver::DrivenResult;

pub const SPARAMETERS: CommandSpec = CommandSpec {
    id: "results.sparameters",
    label: "S-Parameters",
    params: r#"{"step": "Sweep"} — a solved driven step's S-matrix per frequency (hertz): S[q][p] (the wave leaving port q when port p is driven, normalised to unit power of each port's mode, or of a lumped port's resistance, reference planes at the ports) as `s` ([re, im]), `db` (20 log₁₀ |S|) and `phase` (degrees), with the ports' numbers and modes. S holds while each port carries its mode alone: below every port's next cutoff (results.port_modes; for TEM an estimate from above), else solve.driven warns. Writing a Touchstone file (`path`, `format`) is not supported yet: the file declares a reference impedance, and these S-parameters are normalised to each port's mode, not to one impedance. `step` is the driven step shown, or the first solved, when empty. Replies {step, stale, ports, modes, points}"#,
    form: Some(super::forms::RESULTS_SPARAMETERS),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: sparameters,
};

pub const PORT_MODES: CommandSpec = CommandSpec {
    id: "results.port_modes",
    label: "Port Modes",
    params: r#"{"step": "Sweep"} — a solved driven step's ports: each port's mode (TE10, TEM, or `lumped` for a lumped port, which has a `resistance` in place of cutoffs, β and guide wavelength, all null, and its width across the gap and the gap as its sides), the broad and narrow sides of its rectangle or of its ring's extent, its cutoff (0 for TEM) and the next mode's cutoff (for TEM an estimate from above on the port's mesh, so just under it a second mode may already propagate; a finer mesh sharpens it), and per frequency each mode's propagation constant `beta` ([re, im]: real above cutoff, negative imaginary below) and `guide_wavelength` (2π / Re β, null below cutoff). Replies {step, stale, ports, points}"#,
    form: Some(super::forms::RESULTS_PORT_MODES),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: port_modes,
};

pub const FAR_FIELD: CommandSpec = CommandSpec {
    id: "results.far_field",
    label: "Far Field",
    params: r#"{"step": "Radiate"} — the far field a driven step's sources gave, as solve.driven computed it with `far_field`: per frequency the `power` out through the Huygens box and per direction `theta` and `phi` (degrees), `e_theta` and `e_phi` (r e^{jkr} E, [re, im], V), `directivity`, `directivity_db` (dBi) and, for one plane wave, the bistatic `cross_section`; `peak` is the direction of largest directivity among those asked for. Refused for a step solved without `far_field`. Replies {step, stale, points}"#,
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
    Ok(json!({
        "step": step,
        "stale": !current,
        "ports": r.ports.iter().map(|m| m.port).collect::<Vec<_>>(),
        "modes": r.ports.iter().map(|m| &m.mode).collect::<Vec<_>>(),
        "points": points,
    }))
}

fn port_modes(s: &mut Session, p: &Value) -> Result<Value> {
    let (step, r, current) = driven(s, p, true)?;
    let points: Vec<Value> = r
        .points
        .iter()
        .map(|pt| {
            let wavelength: Vec<Option<f64>> =
                pt.beta.iter().map(|b| b.and_then(|[re, _]| (re.is_finite() && re > 0.0).then(|| std::f64::consts::TAU / re))).collect();
            json!({"frequency": pt.frequency, "beta": pt.beta, "guide_wavelength": wavelength})
        })
        .collect();
    Ok(json!({"step": step, "stale": !current, "ports": r.ports, "points": points}))
}

fn far_field(s: &mut Session, p: &Value) -> Result<Value> {
    let (step, r, current) = driven(s, p, false)?;
    if r.points.iter().all(|pt| pt.far_field.is_none()) {
        return Err(EngineError::Params(format!("step `{step}` was solved without a far field; run solve.driven with `far_field`")));
    }
    let db = |d: Option<f64>| d.filter(|d| *d > 0.0).map(|d| 10.0 * libm::log10(d));
    let points: Vec<Value> = r
        .points
        .iter()
        .filter_map(|pt| pt.far_field.as_ref().map(|f| (pt.frequency, f)))
        .map(|(frequency, f)| {
            let pattern: Vec<Value> = f
                .pattern
                .iter()
                .map(|d| {
                    json!({
                        "theta": radians_to_degrees(d.theta),
                        "phi": radians_to_degrees(d.phi),
                        "e_theta": d.e_theta,
                        "e_phi": d.e_phi,
                        "directivity": d.directivity,
                        "directivity_db": db(d.directivity),
                        "cross_section": d.cross_section,
                    })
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
        })
        .collect();
    Ok(json!({"step": step, "stale": !current, "points": points}))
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
    }

    /// The far field in degrees and dBi, its peak the first of the largest directivities; a step
    /// solved without one is refused.
    #[test]
    fn the_far_field_is_read_from_the_stored_result() {
        let (mut s, _) = solved_guide();
        let e = s.execute("results.far_field", &json!({})).unwrap_err().to_string();
        assert!(e.contains("without a far field"), "{e}");
        let Some(crate::StepResult::Implicit(fieldcraft_solver::StepResult::Driven(mut r))) = s.result("Sweep").map(|r| r.as_ref().clone()) else {
            panic!("a driven result")
        };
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
        // An empty step is the shown or first solved driven step, as the params docs say.
        for cmd in ["results.sparameters", "results.port_modes", "results.far_field"] {
            let named = s.execute(cmd, &json!({"step": "Sweep"})).unwrap();
            assert_eq!(s.execute(cmd, &json!({"step": ""})).unwrap(), named, "{cmd}");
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
        ];
        for (cmd, p) in &refused {
            let mut t = s.clone();
            let results = t.results.clone();
            assert!(t.execute(cmd, p).is_err(), "{cmd} {p} was accepted");
            assert_eq!(t.results, results, "{cmd} {p}");
        }
    }
}
