//! `results.psd_response`: a node's acceleration spectrum under a base motion's power spectral density,
//! by modal superposition over a solved frequency step ([`fieldcraft_solver::psd_response`]).

use fieldcraft_solver::{PsdInput, psd_response};
use serde_json::{Value, json};

use super::path::current_result;
use super::psd::damping;
use super::results::{Want, step_for};
use super::{opt, req};
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most frequencies a reply lists.
const LISTED: usize = 2000;

pub const PSD_RESPONSE: CommandSpec = CommandSpec {
    id: "results.psd_response",
    label: "PSD Response",
    params: r#"{"step": "Modes", "node": 120, "direction": [1, 0, 0], "damping": 0.02, "psd": [[20, "0.01 G²/Hz"], [80, "0.04 G²/Hz"], [350, "0.04 G²/Hz"], [2000, "0.007 G²/Hz"]], "interpolation": "log_log", "max_modes": 10} — the spectrum of a node's absolute acceleration when the supports of a solved frequency step shake at random along `direction` (normalized) with the one-sided acceleration PSD `psd`, ascending `[frequency, spectral density]` pairs in the session's display units or with explicit units. `damping` is the modes' critical damping ratio ζ ∈ (0, 1) (or `modal_damping`, one per mode); `interpolation` is `"log_log"` (default) or `"linear"`. Replies `frequencies`, closer together about each mode, with the PSDs there of the `base` and of the node along `x`, `y` and `z` (at most 2000: `every` keeps one in so many, beside the modes' own frequencies and the peak's), the root mean squares `rms` along the three axes and `base_rms` over the input's frequencies, and the `peak` with its axis and frequency. Displacements and stresses are solve.psd's. A query: not journalled"#,
    form: Some(super::forms::RESULTS_PSD_RESPONSE),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::ModalResult],
    run,
};

/// The places of at most `most` of the `frequencies`: one in so many (the number replied), with each of the
/// `resonances` and the `peak` whatever their places.
fn thinned(frequencies: &[f64], resonances: &[f64], peak: Option<usize>, most: usize) -> (usize, Vec<usize>) {
    if frequencies.len() <= most {
        return (1, (0..frequencies.len()).collect());
    }
    // The grid holds every resonance inside the input's frequencies, but for one next to another point.
    let nearest = |f: &f64| {
        let after = frequencies.partition_point(|g| g < f);
        let near = |i: usize| frequencies.get(i).map(|g| ((g - f).abs(), i));
        near(after)?;
        [near(after), after.checked_sub(1).and_then(near)].into_iter().flatten().min_by(|a, b| a.0.total_cmp(&b.0)).map(|(_, i)| i)
    };
    let mut kept: Vec<usize> = resonances.iter().filter_map(nearest).filter(|i| Some(*i) != peak).collect();
    kept.sort_unstable();
    kept.dedup();
    // The peak comes before the resonances, and those before the places between.
    kept.truncate(most.saturating_sub(peak.iter().len()));
    kept.extend(peak);
    let room = most.saturating_sub(kept.len());
    let every = frequencies.len().div_ceil(room.max(1)).max(1);
    kept.extend((0..frequencies.len()).step_by(every).take(room));
    kept.sort_unstable();
    kept.dedup();
    (every, kept)
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let node: u32 = req(p, "node")?;
    let input = PsdInput {
        direction: req(p, "direction")?,
        damping: damping(p)?,
        table: req(p, "psd")?,
        interpolation: opt(p, "interpolation")?.unwrap_or_default(),
        max_modes: opt(p, "max_modes")?,
    };
    let step = step_for(s, p, Want::Frequency)?;
    let result = current_result(s, &step)?;
    let Kind::Frequency(freq) = result.kind() else {
        return Err(EngineError::invalid("step", format!("step `{step}` is not a frequency step: a PSD response needs a solved one")));
    };
    if freq.nodes.binary_search(&node).is_err() {
        return Err(EngineError::invalid("node", format!("node {node} is not in step `{step}`")));
    }
    let out = psd_response(freq, &input, node, &super::solve::limits(s, p)?)?;

    let mut peak: Option<(f64, usize, &str)> = None;
    for (i, spectra) in out.acceleration.iter().enumerate() {
        for (value, axis) in spectra.iter().zip(["x", "y", "z"]) {
            if peak.is_none_or(|(most, ..)| *value > most) {
                peak = Some((*value, i, axis));
            }
        }
    }
    let (every, places) = thinned(&out.frequencies, &out.resonances, peak.map(|(_, i, _)| i), LISTED);
    let listed = |values: &[f64]| places.iter().filter_map(|&i| values.get(i).copied()).collect::<Vec<f64>>();
    let along = |k: usize| places.iter().filter_map(|&i| out.acceleration.get(i).map(|a| a[k])).collect::<Vec<f64>>();
    Ok(json!({
        "step": step,
        "node": node,
        "direction": out.direction,
        "modes_used": out.modes_used,
        "frequencies": listed(&out.frequencies),
        "base": listed(&out.base),
        "x": along(0),
        "y": along(1),
        "z": along(2),
        "every": every,
        "rms": out.rms,
        "base_rms": out.base_rms,
        "peak": peak.map(|(value, i, axis)| json!({"value": value, "frequency": out.frequencies.get(i), "axis": axis})),
        "warnings": out.warnings,
    }))
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use super::super::psd::tests::sdof_session;
    use super::*;

    const ZETA: f64 = 0.02;

    fn numbers(v: &Value) -> Vec<f64> {
        v.as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect()
    }

    fn params(node: u32, direction: [f64; 3]) -> Value {
        json!({"step": "Modes", "node": node, "direction": direction, "damping": ZETA, "psd": [[0.01, 4], [200, 4]]})
    }

    /// An oscillator on a base with the flat spectrum S₀: at its frequency f the spectrum is
    /// S₀ (1 + 4ζ²)/(4ζ²), and the mean square π f S₀ (1 + 4ζ²)/(4ζ) (Crandall & Mark 1963) but for the
    /// little outside 0.01 to 200 Hz. A node the base holds has the base's spectrum.
    #[test]
    fn an_oscillator_transmits_its_base_motion() {
        let mut s = sdof_session();
        let journal = s.journal.len();
        let own = (10_000.0_f64 / 2.5).sqrt() / (2.0 * PI);
        let r = s.execute("results.psd_response", &params(2, [3.0, 0.0, 0.0])).unwrap();
        assert_eq!(s.journal.len(), journal, "a query");
        let (f, x, base) = (numbers(&r["frequencies"]), numbers(&r["x"]), numbers(&r["base"]));
        assert!(f.len() == x.len() && f.len() == base.len() && r["every"] == 1, "{r}");
        for ((f, x), base) in f.iter().zip(&x).zip(&base) {
            let q = f / own;
            let want = 4.0 * (1.0 + 4.0 * ZETA * ZETA * q * q) / ((1.0 - q * q).powi(2) + 4.0 * ZETA * ZETA * q * q);
            assert!((x / want - 1.0).abs() < 1e-6 && (base - 4.0).abs() < 1e-12, "{f} Hz: {x} against {want}");
        }
        let mean_square = PI * own * 4.0 * (1.0 + 4.0 * ZETA * ZETA) / (4.0 * ZETA);
        let rms = numbers(&r["rms"]);
        assert!((rms[0] / mean_square.sqrt() - 1.0).abs() < 1e-4 && rms[1] == 0.0 && rms[2] == 0.0, "{r}");
        assert!((r["base_rms"].as_f64().unwrap() / (4.0_f64 * 199.99).sqrt() - 1.0).abs() < 1e-9, "{r}");
        assert!((r["peak"]["frequency"].as_f64().unwrap() / own - 1.0).abs() < ZETA && r["peak"]["axis"] == "x", "{r}");
        let held = s.execute("results.psd_response", &params(1, [1.0, 0.0, 0.0])).unwrap();
        assert!(numbers(&held["x"]).iter().all(|v| (v - 4.0).abs() < 1e-12), "{held}");
    }

    /// Thinning a long list keeps the modes' own frequencies and the peak.
    #[test]
    fn a_thinned_list_keeps_the_resonances() {
        let frequencies: Vec<f64> = (0..10_000).map(f64::from).collect();
        let (every, places) = thinned(&frequencies, &[1234.0, 7777.2, 20_000.0], Some(4321), 100);
        assert!(every > 1 && places.len() <= 100, "{every} {}", places.len());
        assert!([1234, 7777, 4321].iter().all(|i| places.contains(i)) && places.windows(2).all(|w| w[1] > w[0]), "{places:?}");
        for few in [50, 100] {
            assert_eq!(thinned(&frequencies[..few], &[7.0], Some(3), 100), (1, (0..few).collect()));
        }
        // More resonances than places: the peak is kept, and the list is no longer than it may be.
        let (_, places) = thinned(&frequencies, &frequencies[..500], Some(9999), 100);
        assert!(places.len() == 100 && places.contains(&9999), "{places:?}");
    }

    /// A motion between X and Y: half of the spectrum along each, amplified along X, where the mass is free.
    #[test]
    fn an_oblique_motion_splits_between_the_axes() {
        let mut s = sdof_session();
        let along = numbers(&s.execute("results.psd_response", &params(2, [1.0, 0.0, 0.0])).unwrap()["x"]);
        let r = s.execute("results.psd_response", &params(2, [1.0, 1.0, 0.0])).unwrap();
        assert!(numbers(&r["x"]).iter().zip(&along).all(|(half, whole)| (2.0 * half / whole - 1.0).abs() < 1e-9), "{r}");
        assert!(numbers(&r["y"]).iter().all(|v| (v - 2.0).abs() < 1e-9), "{r}");
    }

    #[test]
    fn hostile_params_are_refused() {
        let mut s = sdof_session();
        for (key, value) in [
            ("node", json!(99)),
            ("node", json!(-1)),
            ("node", Value::Null),
            ("direction", json!([0, 0, 0])),
            ("damping", json!(0)),
            ("damping", Value::Null),
            ("psd", json!([[10, 1]])),
            ("psd", json!([[10, 1], [5, 1]])),
            ("psd", json!([[1, 1e308], [100, 1e308]])),
            ("max_modes", json!(0)),
            ("step", json!("Nope")),
        ] {
            let mut p = params(2, [1.0, 0.0, 0.0]);
            p[key] = value;
            let e = s.execute("results.psd_response", &p).expect_err("an error");
            assert!(!matches!(e, EngineError::Internal { .. }), "{p} panicked: {e}");
        }
    }
}
