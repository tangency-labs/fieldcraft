//! `results.fatigue.spectral`: the narrow-band fatigue damage of a random stress given as a power
//! spectral density ([`fieldcraft_fem::spectral_fatigue`]).

use fieldcraft_fem::spectral_fatigue::{Interpolation, damage, moments};
use fieldcraft_model::units::Quantity;
use serde_json::{Value, json};

use super::{opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const SPECTRAL: CommandSpec = CommandSpec {
    id: "results.fatigue.spectral",
    label: "Random Vibration Fatigue",
    params: r#"{"material": "Steel", "psd": [[9, 50], [11, 50]], "interpolation"?: "log_log" | "linear", "exposure": 100, "min_irregularity": 0.95, "mean_stress"?: 0} — the fatigue damage of a stationary, zero-mean, narrow-band Gaussian stress over an exposure time, by the material's S-N data (model.material.fatigue, whose curve is in stress amplitude). `psd` is the one-sided spectrum of one signed stress component as ascending `[frequency, density]` points, the density in stress² per hertz (not per rad/s; a bare number is in the display units, MPa²/Hz in the default system and Pa²/Hz in SI, and `"50 MPa²/Hz"` says its own) and zero outside them; an acceleration spectrum (solve.psd's input) or an RMS stress is not one. Replies `rms_stress`, the spectral `moments` m_k = ∫ f^k S df with their units, the `crossing_rate` √(m2/m0) and `peak_rate` √(m4/m2), the `irregularity` γ = m2/√(m0 m4) (1: one peak per crossing), whether the stress is `narrow_band` (γ at or above `min_irregularity`, which is yours to set), the `cycles` in the exposure and, for a narrow-band stress only (null otherwise), `damage_per_cycle` (Rayleigh amplitudes, Palmgren–Miner), `damage` (failure at 1), `time_to_failure` (null when nothing damages), the share of the damage read beyond a tabulated curve's points (`extended_share`), the expected `cycles_beyond_curve` above its short-life end, and `warnings`. Refused: a mean stress other than 0. A query: not journalled"#,
    form: Some(super::forms::RESULTS_FATIGUE_SPECTRAL),
    kind: CommandKind::Session,
    requires: &[Requirement::Material],
    run: spectral,
};

fn spectral(s: &mut Session, p: &Value) -> Result<Value> {
    let name: String = req(p, "material")?;
    let spectrum: Vec<[f64; 2]> = req(p, "psd")?;
    let interpolation = match opt::<String>(p, "interpolation")?.as_deref() {
        None | Some("log_log") => Interpolation::LogLog,
        Some("linear") => Interpolation::Linear,
        Some(_) => return Err(EngineError::invalid("interpolation", "`interpolation` is \"log_log\" or \"linear\"")),
    };
    let exposure: f64 = req(p, "exposure")?;
    if !(exposure >= 0.0 && exposure.is_finite()) {
        return Err(EngineError::invalid("exposure", format!("the exposure must be a finite time of at least 0, got {exposure}")));
    }
    let least: f64 = req(p, "min_irregularity")?;
    if !(least > 0.0 && least <= 1.0) {
        return Err(EngineError::invalid("min_irregularity", format!("the least irregularity factor must be above 0 and at most 1, got {least}")));
    }
    if opt::<f64>(p, "mean_stress")?.unwrap_or(0.0) != 0.0 {
        return Err(EngineError::invalid("mean_stress", "not supported yet: a mean stress; the estimate is for a zero-mean stress"));
    }

    let material = s.model.material(&name).ok_or_else(|| EngineError::Params(format!("material `{name}` does not exist")))?;
    let fatigue = material
        .fatigue
        .as_ref()
        .ok_or_else(|| EngineError::Params(format!("material `{name}` has no fatigue data: give it an S-N curve with model.material.fatigue")))?;

    let m = moments(&spectrum, interpolation).map_err(|e| EngineError::invalid("psd", e.to_string()))?;
    let (rate, irregularity) = (m.crossing_rate(), m.irregularity());
    let cycles = rate * exposure;
    if !cycles.is_finite() {
        return Err(EngineError::invalid("exposure", "the number of cycles in the exposure is out of range"));
    }
    let narrow = irregularity >= least;
    // A moment is a stress² times a frequency to its order, which is no one quantity: converted here.
    let units = s.units();
    let (stress, frequency) = (units.unit_ref(Quantity::Pressure), units.unit_ref(Quantity::Frequency));
    let moment = |value: f64, order: i32| value / stress.factor() / stress.factor() / frequency.factor().powi(order);
    let square = format!("({})²", stress.symbol());
    let mut reply = json!({
        "material": name,
        "rms_stress": m.rms(),
        "moments": {
            "m0": moment(m.m0, 0),
            "m1": moment(m.m1, 1),
            "m2": moment(m.m2, 2),
            "m4": moment(m.m4, 4),
            "units": {
                "m0": square,
                "m1": format!("{square}·{}", frequency.symbol()),
                "m2": format!("{square}·{}²", frequency.symbol()),
                "m4": format!("{square}·{}⁴", frequency.symbol()),
            },
        },
        "crossing_rate": rate,
        "peak_rate": m.peak_rate(),
        "irregularity": irregularity,
        "narrow_band": narrow,
        "exposure": exposure,
        "cycles": cycles,
        "damage_per_cycle": null,
        "damage": null,
        "time_to_failure": null,
        "extended_share": null,
        "cycles_beyond_curve": null,
    });
    let mut warnings = Vec::new();
    if narrow {
        let d = damage(fatigue, m.m0).map_err(|e| EngineError::Params(format!("material `{name}`: {e}")))?;
        let beyond = d.beyond_curve * cycles;
        reply["damage_per_cycle"] = json!(d.per_cycle);
        let damage = d.per_cycle * cycles;
        if !damage.is_finite() {
            return Err(EngineError::Params(format!(
                "the damage over the exposure of {exposure:e} s overflows: the exposure or the stress is out of range"
            )));
        }
        reply["damage"] = json!(damage);
        // Taken in two steps: the product of the damage per cycle and the rate can overflow where the life does not.
        // JSON has no infinity: a life too long for a number is null too.
        reply["time_to_failure"] = json!(Some((1.0 / d.per_cycle) / rate).filter(|t| t.is_finite()));
        reply["extended_share"] = json!(d.extended_share);
        reply["cycles_beyond_curve"] = json!(beyond);
        if beyond >= 1.0 {
            warnings.push(format!(
                "{beyond:.3e} cycles of the exposure are expected above the S-N curve's short-life end, where it means nothing: check the static strength"
            ));
        }
    } else {
        warnings.push(format!(
            "the stress is broad-band: its irregularity factor {irregularity:.4} is below the {least} asked for, so no narrow-band damage is given"
        ));
    }
    reply["warnings"] = json!(warnings);
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A steel with Basquin's σf′ = 1000 MPa, b = −0.1 (round numbers, not a real material's).
    fn session(system: &str, fatigue: Value) -> Session {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": system})).unwrap();
        let elastic = json!({"type": "isotropic", "young": "210 GPa", "poisson": 0.3});
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": elastic})).unwrap();
        s.execute("model.material.create", &json!({"name": "Bare", "elastic": elastic})).unwrap();
        s.execute("model.material.fatigue", &json!({"name": "Steel", "fatigue": fatigue})).unwrap();
        s
    }

    fn basquin() -> Value {
        json!({"curve": {"type": "basquin", "coefficient": "1000 MPa", "exponent": -0.1}})
    }

    /// 10 MPa RMS in a band of 0.01 Hz round `centre`, typed with its units.
    fn band(centre: f64) -> Value {
        json!([[format!("{} Hz", centre - 0.005), "10000 MPa²/Hz"], [format!("{} Hz", centre + 0.005), "10000 MPa²/Hz"]])
    }

    fn close(v: &Value, b: f64, tol: f64) -> bool {
        v.as_f64().is_some_and(|a| (a - b).abs() <= tol * b.abs())
    }

    /// The same RMS stress at twice the frequency does twice the damage, in any display units.
    #[test]
    fn twice_the_frequency_does_twice_the_damage() {
        for (system, mpa, hz, seconds) in [("mm-t-s-N-MPa", 1.0, 1.0, 1.0), ("mm-kg-ms-kN-GPa", 1e-3, 1e-3, 1e3)] {
            let mut s = session(system, basquin());
            let journal = s.journal.len();
            // 2 (√2 · 10/1000)^10 Γ(6) for each cycle.
            let per_cycle = 240.0 * 32.0 * 1e-20;
            for (centre, cycles) in [(10.0, 1000.0), (20.0, 2000.0)] {
                let p = json!({"material": "Steel", "psd": band(centre), "exposure": "100 s", "min_irregularity": 0.99});
                let r = s.execute("results.fatigue.spectral", &p).unwrap();
                assert!(close(&r["rms_stress"], 10.0 * mpa, 1e-9) && close(&r["moments"]["m0"], 100.0 * mpa * mpa, 1e-9), "{system}: {r}");
                assert!(close(&r["moments"]["m2"], 100.0 * mpa * mpa * (centre * hz).powi(2), 1e-6), "{system}: {r}");
                assert!(close(&r["crossing_rate"], centre * hz, 1e-6) && close(&r["cycles"], cycles, 1e-6), "{system}: {r}");
                assert_eq!((&r["narrow_band"], &r["warnings"]), (&json!(true), &json!([])), "{r}");
                assert!(close(&r["damage_per_cycle"], per_cycle, 1e-8) && close(&r["damage"], per_cycle * cycles, 1e-6), "{system}: {r}");
                assert!(close(&r["time_to_failure"], seconds / (per_cycle * centre), 1e-6), "{system}: {r}");
            }
            assert_eq!(s.journal.len(), journal, "a query is not journalled");
        }
    }

    #[test]
    fn no_exposure_or_no_amplitude_above_the_limit_does_no_damage() {
        let mut s = session("mm-t-s-N-MPa", basquin());
        let ask = |exposure: f64| json!({"material": "Steel", "psd": band(10.0), "exposure": exposure, "min_irregularity": 0.99});
        let r = s.execute("results.fatigue.spectral", &ask(0.0)).unwrap();
        assert_eq!((&r["cycles"], &r["damage"]), (&json!(0.0), &json!(0.0)), "{r}");
        // 900 MPa is 90 standard deviations up: exp(−4050) is zero.
        let mut limited = basquin();
        limited["endurance_limit"] = json!(900);
        s.execute("model.material.fatigue", &json!({"name": "Steel", "fatigue": limited})).unwrap();
        let r = s.execute("results.fatigue.spectral", &ask(100.0)).unwrap();
        assert!(r["damage"] == json!(0.0) && r["time_to_failure"].is_null(), "{r}");
    }

    #[test]
    fn a_broad_band_stress_is_named_and_given_no_damage() {
        let mut s = session("mm-t-s-N-MPa", basquin());
        let p = |least: f64| json!({"material": "Steel", "psd": [[0, 1], [100, 1]], "exposure": 100, "min_irregularity": least});
        let r = s.execute("results.fatigue.spectral", &p(0.95)).unwrap();
        assert!(close(&r["irregularity"], 5f64.sqrt() / 3.0, 1e-9), "{r}");
        assert_eq!((&r["narrow_band"], &r["damage"]), (&json!(false), &Value::Null), "{r}");
        assert!(r["warnings"][0].as_str().unwrap().contains("broad-band"), "{r}");
        // Accepting it is the user's to say.
        assert!(s.execute("results.fatigue.spectral", &p(0.7)).unwrap()["damage"].as_f64().unwrap() > 0.0);
    }

    #[test]
    fn cycles_beyond_the_curve_are_warned_of() {
        let mut s = session("mm-t-s-N-MPa", basquin());
        // 400 MPa RMS: exp(−3.125) of the cycles pass σf′.
        let p = json!({"material": "Steel", "psd": [[9.995, 1.6e7], [10.005, 1.6e7]], "exposure": 100, "min_irregularity": 0.99});
        let r = s.execute("results.fatigue.spectral", &p).unwrap();
        assert!(close(&r["cycles_beyond_curve"], 1000.0 * (-3.125f64).exp(), 1e-6), "{r}");
        assert!(r["warnings"][0].as_str().unwrap().contains("static strength"), "{r}");
    }

    #[test]
    fn hostile_spectral_input_is_refused() {
        let mut s = session("mm-t-s-N-MPa", basquin());
        let good = json!({"material": "Steel", "psd": [[9, 50], [11, 50]], "exposure": 100, "min_irregularity": 0.9});
        s.execute("results.fatigue.spectral", &good).unwrap();
        let before = s.model.clone();
        for (key, bad, says) in [
            ("material", json!("Nope"), "Nope"),
            ("material", json!("Bare"), "model.material.fatigue"),
            // An acceleration spectrum is not a stress spectrum.
            ("psd", json!([[9, "0.04 G²/Hz"], [11, "0.04 G²/Hz"]]), "psd"),
            ("psd", json!([[9, "10 MPa"], [11, "10 MPa"]]), "psd"),
            ("psd", json!([["60 rad/s", 50], ["70 rad/s", 50]]), "psd"),
            ("psd", json!([[9, 50]]), "2 to"),
            ("psd", json!([[11, 50], [9, 50]]), "rise"),
            ("psd", json!([[9, -50], [11, 50]]), "at least 0"),
            ("psd", json!([[9, 0], [11, 0]]), "no stress"),
            ("psd", json!(10), "psd"),
            ("interpolation", json!("cubic"), "interpolation"),
            ("exposure", json!(-1), "exposure"),
            ("exposure", json!("5 mm"), "exposure"),
            ("min_irregularity", json!(null), "min_irregularity"),
            ("min_irregularity", json!(1.5), "min_irregularity"),
            ("mean_stress", json!(20), "mean stress"),
        ] {
            let mut p = good.clone();
            p[key] = bad.clone();
            let e = s.execute("results.fatigue.spectral", &p).unwrap_err().to_string();
            assert!(e.contains(says), "{key} {bad}: {e}");
        }
        assert_eq!(s.model, before);
    }
}
