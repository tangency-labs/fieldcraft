//! `results.spectrum`: the frequency content of a quantity a solved step keeps over time (the series of
//! `results.xy`): its amplitude spectrum and largest peaks.
//!
//! The Fourier integral of the windowed samples is summed by the trapezoidal rule at their own times,
//! so uneven increments need no resampling. With wᵢ the window (F. J. Harris, *On the use of windows for
//! harmonic analysis with the discrete Fourier transform*, Proc. IEEE 66(1):51–83, 1978) times the
//! trapezoid's width, the amplitude at f is √(a² + b²) of the sinusoid that fits best,
//!
//!   min over a, b, c of Σ wᵢ (yᵢ − a cos 2πf tᵢ − b sin 2πf tᵢ − c)²
//!
//! (M. Zechmeister, M. Kürster, *The generalised Lomb–Scargle periodogram*, A&A 496:577–584, 2009). Over
//! whole periods without a window that is the Fourier coefficient, 2 |Σ wᵢ yᵢ e^(−2πi f tᵢ)| / Σ wᵢ. Fitting
//! the offset with the sinusoid matters at the lowest frequencies, where a window makes the two overlap: a
//! sine of amplitude a at f gives a there too, whatever its phase. The frequencies are the multiples of
//! 1/T, T the record's length, below the Nyquist frequency of its widest gap: at that frequency itself only
//! one of the two parts shows in the samples.

use std::f64::consts::{FRAC_2_PI, PI};

use serde_json::{Value, json};

use super::opt;
use super::results::{Cell, Table, Want, step_for};
use super::xy::{Axis, MAX_POINTS, Series, natural, series, shown_as};
use crate::requirement::Requirement;
use crate::results::{Quantity, with_unit};
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most frequencies worked out.
const MAX_FREQUENCIES: usize = 5000;
/// Fewest samples that make a spectrum: the sinusoid and its offset are three unknowns, and the Hann window
/// gives the first and the last sample no weight.
const MIN_SAMPLES: usize = 5;
/// Most peaks replied.
const MAX_PEAKS: usize = 10;
/// The least peak replied, of the largest, without a window and with the Hann window: the highest side lobe of
/// the window's transform, −13 and −32 dB (Harris 1978, Table 1), below which a peak may be the largest one's
/// lobe. These are the largest values of |sin πx/πx| beyond x = 1 and of |sin πx/(πx (1 − x²))| beyond x = 2.
const SIDE_LOBE: [f64; 2] = [0.2172, 0.0267];
/// The share of its amplitude a sine halfway between two frequencies has at both, without a window and with
/// the Hann window: |sin πx/πx| and |sin πx/(πx (1 − x²))| at x = 1/2, the scallop loss (Harris 1978, Table 1:
/// 3.92 and 1.42 dB).
const HALFWAY: [f64; 2] = [FRAC_2_PI, 4.0 / 3.0 * FRAC_2_PI];
/// Golden-section steps that narrow a peak from two frequency steps to under a billionth of one.
const PEAK_STEPS: usize = 45;
/// The share of a frequency step the highest frequency stays below the Nyquist frequency. N even gaps put that
/// at N/2 steps, so the last frequency below it is half a step or a whole one away: midway between none and
/// half, rounding neither lists the Nyquist frequency nor loses the one before.
const BELOW_NYQUIST: f64 = 0.25;

pub const SPECTRUM: CommandSpec = CommandSpec {
    id: "results.spectrum",
    label: "Spectrum",
    params: r#"{"step": "Shake", "y": {"history_node": 21, "quantity": "displacement_z"}, "window": "hann", "from": 0, "to": 0.5, "max_frequency": 200, "path": "tip-spectrum.csv"} — the frequency content of a quantity a solved step keeps over time (explicit and implicit dynamics, transient heat, finite-volume flow): the natural frequencies in a ring-down, or a wake's shedding frequency from a lift history. `y` is a series over time of results.xy: {"history_node", "quantity"}, {"energy"}, {"history"} (with `wall` on a finite-volume step), {"probe", "field"} or {"field", "node"}. `from` and `to` keep a part of the record (all of it by default); leave a start-up transient out with `from`. `window` is "hann" (default: little leakage between frequencies) or "none" (sharper peaks, for a record of whole periods). The mean is taken off first. Replies the amplitude spectrum: `x` {label, values} the frequencies, multiples of `resolution` = 1/duration, and `y` {label, values} the amplitude of the sine at each, in the quantity's unit; up to ten `peaks` {frequency, amplitude}, largest first and above the window's side lobes (2.7 % of the largest, 22 % without a window), placed between the frequencies; the `mean`, the `samples` used and `highest_frequency`, which the record's sampling can show. Content above it folds back below it: keep histories often enough. At most 5000 frequencies and 100000 samples. A stale result is refused. With `path` the spectrum is written as CSV. A query: not journalled"#,
    form: Some(super::forms::RESULTS_SPECTRUM),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run,
};

/// Samples of a record with their weights, the mean taken off the values.
struct Record {
    /// (time from the start, value over `scale`, weight); the weights add up to one.
    samples: Vec<(f64, f64, f64)>,
    /// The largest value without the mean, so that squares neither overflow nor vanish.
    scale: f64,
    /// The least peak told from the window's side lobes, of the largest.
    least_peak: f64,
    /// The window's [`HALFWAY`].
    halfway: f64,
    mean: f64,
    duration: f64,
    /// Half of one over the widest gap between samples.
    nyquist: f64,
}

/// The weighted sums of a sinusoid's least-squares fit with an offset, the weights adding up to one and the
/// values' weighted mean zero.
#[derive(Default)]
struct Fit {
    c: f64,
    s: f64,
    yc: f64,
    ys: f64,
    cc: f64,
    cs: f64,
    ss: f64,
}

impl Fit {
    fn add(&mut self, (sin, cos): (f64, f64), value: f64, weight: f64) {
        let (wc, ws) = (weight * cos, weight * sin);
        self.c += wc;
        self.s += ws;
        self.yc += wc * value;
        self.ys += ws * value;
        self.cc += wc * cos;
        self.cs += wc * sin;
        self.ss += ws * sin;
    }

    /// The fitted sinusoid's amplitude and the part of the values' variance it explains (Zechmeister & Kürster
    /// 2009, eqs. 5–15).
    fn sinusoid(&self) -> (f64, f64) {
        let cc = self.cc - self.c * self.c;
        let cs = self.cs - self.c * self.s;
        let ss = self.ss - self.s * self.s;
        let determinant = cc * ss - cs * cs;
        if determinant > 0.0 {
            let (a, b) = (self.yc * ss - self.ys * cs, self.ys * cc - self.yc * cs);
            (libm::hypot(a, b) / determinant, (self.yc * a + self.ys * b) / determinant)
        } else {
            (0.0, 0.0)
        }
    }
}

impl Record {
    /// `points` are (time, value), finite, the times rising strictly.
    fn new(points: &[(f64, f64)], hann: bool) -> Option<Record> {
        let (&(start, _), &(end, _)) = (points.first()?, points.last()?);
        let duration = end - start;
        let widest = points.windows(2).map(|p| p[1].0 - p[0].0).fold(0.0, f64::max);
        if points.len() < MIN_SAMPLES || !(duration > 0.0 && duration.is_finite() && widest > 0.0) {
            return None;
        }
        let mut samples = Vec::with_capacity(points.len());
        for (i, &(t, v)) in points.iter().enumerate() {
            let before = i.checked_sub(1).and_then(|k| points.get(k)).map_or(t, |p| p.0);
            let after = points.get(i + 1).map_or(t, |p| p.0);
            let time = t - start;
            let window = if hann { 0.5 - 0.5 * libm::cos(2.0 * PI * time / duration) } else { 1.0 };
            samples.push((time, v, 0.5 * (after - before) * window));
        }
        let weight: f64 = samples.iter().map(|s| s.2).sum();
        for s in &mut samples {
            s.2 /= weight;
        }
        let mean = samples.iter().map(|s| s.1 * s.2).sum::<f64>();
        if !(weight > 0.0 && mean.is_finite()) {
            return None;
        }
        let largest = samples.iter().map(|s| (s.1 - mean).abs()).fold(0.0, f64::max);
        let scale = if largest > 0.0 { largest } else { 1.0 };
        for s in &mut samples {
            s.1 = (s.1 - mean) / scale;
        }
        let of = |[rectangle, cosine]: [f64; 2]| if hann { cosine } else { rectangle };
        Some(Record { samples, scale, least_peak: of(SIDE_LOBE), halfway: of(HALFWAY), mean, duration, nyquist: 0.5 / widest })
    }

    /// The frequencies 1/T, 2/T, … below the Nyquist frequency, and up to `highest`.
    fn count(&self, highest: Option<f64>) -> usize {
        let shown = self.nyquist * self.duration - BELOW_NYQUIST;
        highest.map_or(shown, |f| shown.min(f * self.duration)).floor().max(0.0) as usize
    }

    /// The amplitude at `frequency` and the variance it explains, of the values over their scale.
    fn at(&self, frequency: f64) -> (f64, f64) {
        let mut fit = Fit::default();
        for &(t, v, w) in &self.samples {
            fit.add(libm::sincos(2.0 * PI * frequency * t), v, w);
        }
        let (amplitude, explained) = fit.sinusoid();
        (amplitude * self.scale, explained)
    }

    /// The amplitudes at 1/T, 2/T, … `count`/T.
    fn spectrum(&self, count: usize) -> Result<Vec<f64>> {
        // Each sample's phasor turns by the same angle from one frequency to the next.
        let turns: Vec<(f64, f64)> = self.samples.iter().map(|s| libm::sincos(2.0 * PI * s.0 / self.duration)).collect();
        let mut phasors = vec![(0.0, 1.0); turns.len()];
        let mut out = Vec::with_capacity(count);
        for _ in 0..count {
            fieldcraft_model::progress::check()?;
            let mut fit = Fit::default();
            for ((phasor, turn), &(_, v, w)) in phasors.iter_mut().zip(&turns).zip(&self.samples) {
                let ((s, c), (ds, dc)) = (*phasor, *turn);
                *phasor = (s * dc + c * ds, c * dc - s * ds);
                fit.add(*phasor, v, w);
            }
            out.push(fit.sinusoid().0 * self.scale);
        }
        Ok(out)
    }

    /// The frequency within a step of the `k`-th (from 1) of `count` whose sinusoid explains the most of the
    /// record, by golden section, and its amplitude. The amplitude itself is no guide: beside a slow sine's
    /// frequency a larger sinusoid and offset that nearly cancel can fit worse. Below the first, less than one period is in the record and a drift would pass for a sine.
    fn peak(&self, k: usize, count: usize) -> (f64, f64) {
        let ratio = 0.5 * (5.0_f64.sqrt() - 1.0);
        let step = 1.0 / self.duration;
        let (mut low, mut high) = ((k as f64 - 1.0).max(1.0) * step, (k + 1).min(count) as f64 * step);
        let (mut a, mut b) = (high - ratio * (high - low), low + ratio * (high - low));
        let (mut at_a, mut at_b) = (self.at(a).1, self.at(b).1);
        for _ in 0..PEAK_STEPS {
            if at_a < at_b {
                (low, a, at_a) = (a, b, at_b);
                b = low + ratio * (high - low);
                at_b = self.at(b).1;
            } else {
                (high, b, at_b) = (b, a, at_a);
                a = high - ratio * (high - low);
                at_a = self.at(a).1;
            }
        }
        let frequency = if at_a < at_b { b } else { a };
        (frequency, self.at(frequency).0)
    }

    /// The peaks of `amplitudes` (of [`Record::spectrum`]), the largest first.
    fn peaks(&self, amplitudes: &[f64]) -> Result<Vec<(f64, f64)>> {
        let largest = amplitudes.iter().copied().fold(0.0, f64::max);
        // Between two frequencies a peak is higher than it is at either.
        let least = self.halfway * self.least_peak * largest;
        let before = |i: usize| i.checked_sub(1).and_then(|i| amplitudes.get(i)).copied().unwrap_or(0.0);
        // The last amplitude is compared with the next one the record shows; at the record's highest
        // frequency it is no peak: it may still rise beyond.
        let shown = self.count(None);
        let beyond = (amplitudes.len() < shown).then(|| self.at((amplitudes.len() + 1) as f64 / self.duration).0);
        let tops = |i: usize, v: f64| v > before(i) && amplitudes.get(i + 1).copied().or(beyond).is_some_and(|after| v >= after);
        let mut found: Vec<(usize, f64)> =
            amplitudes.iter().enumerate().filter(|(i, v)| **v >= least && tops(*i, **v)).map(|(i, v)| (i + 1, *v)).collect();
        found.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        // Placing them can change their order.
        found.truncate(2 * MAX_PEAKS);
        let mut out = Vec::with_capacity(found.len());
        let mut largest = largest;
        for (k, _) in found {
            fieldcraft_model::progress::check()?;
            let (frequency, amplitude) = self.peak(k, shown);
            largest = largest.max(amplitude);
            // One nearer to the first frequency left out than to the last listed is not listed either.
            if frequency * self.duration < amplitudes.len() as f64 + 0.5 {
                out.push((frequency, amplitude));
            }
        }
        out.retain(|(_, amplitude)| *amplitude >= self.least_peak * largest);
        out.sort_by(|a, b| b.1.total_cmp(&a.1));
        out.truncate(MAX_PEAKS);
        Ok(out)
    }
}

/// The solved step `p` names (for `command`), and its result, which keeps quantities over time.
pub(super) fn over_time(s: &Session, p: &Value, command: &'static str) -> Result<(String, std::sync::Arc<crate::StepResult>)> {
    let step = step_for(s, p, Want::Mesh(command))?;
    let result = super::path::current_result(s, &step)?;
    if natural(&step, &result)? != Axis::Time {
        return Err(EngineError::Params(format!(
            "step `{step}` keeps nothing over time: a spectrum needs a dynamic, transient heat or finite-volume step"
        )));
    }
    Ok((step, result))
}

/// The samples (time, value) of a series between `from` and `to`, finite and the times rising: a sample at the
/// time of the one before is left out.
pub(super) fn samples_of(series: &Series<'_>, from: Option<f64>, to: Option<f64>) -> Result<Vec<(f64, f64)>> {
    let mut points: Vec<(f64, f64)> = Vec::new();
    for i in 0..series.len {
        fieldcraft_model::progress::check()?;
        let (t, v) = (series.point)(i)?;
        if from.is_some_and(|from| t < from) || to.is_some_and(|to| t > to) || points.last().is_some_and(|p| t <= p.0) {
            continue;
        }
        if !(t.is_finite() && v.is_finite()) {
            return Err(EngineError::invalid("y", format!("has no value at sample {}", i + 1)));
        }
        if points.len() >= MAX_POINTS {
            return Err(EngineError::invalid("y", format!("has more than {MAX_POINTS} samples: keep a part of the record with `from` and `to`")));
        }
        points.push((t, v));
    }
    Ok(points)
}

/// An optional number that must be finite.
pub(super) fn finite(p: &Value, key: &str) -> Result<Option<f64>> {
    match opt::<f64>(p, key)? {
        Some(v) if !v.is_finite() => Err(EngineError::invalid(key, "must be finite")),
        v => Ok(v),
    }
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let hann = match opt::<String>(p, "window")?.as_deref() {
        None | Some("hann") => true,
        Some("none") => false,
        Some(_) => return Err(EngineError::invalid("window", "must be \"hann\" or \"none\"")),
    };
    let (from, to, max_frequency) = (finite(p, "from")?, finite(p, "to")?, finite(p, "max_frequency")?);
    if max_frequency.is_some_and(|f| f <= 0.0) {
        return Err(EngineError::invalid("max_frequency", "must be above zero"));
    }
    let y = p.get("y").filter(|v| !v.is_null()).ok_or_else(|| EngineError::param("y", ProblemKind::Required))?;
    let path = match p.get("path") {
        None | Some(Value::Null) => None,
        Some(_) => Some(super::file_param(s, p, "path", fieldcraft_io::roots::Access::Write)?),
    };
    let (step, result) = over_time(s, p, "results.spectrum")?;
    let units = s.units();
    let series = series(s, units, &step, &result, Axis::Time, y)?;

    let points = samples_of(&series, from, to)?;
    let record = Record::new(&points, hann).ok_or_else(|| {
        EngineError::Params(format!("a spectrum needs at least {MIN_SAMPLES} samples over time; step `{step}` has {} there", points.len()))
    })?;

    if record.count(None) == 0 {
        return Err(EngineError::Params("the record shows no frequency: its widest gap between samples is too long a part of it".into()));
    }
    let count = record.count(max_frequency);
    if count == 0 {
        let least = with_unit(
            &shown_as(units, Quantity::Frequency)(1.0 / record.duration).to_string(),
            crate::results::unit_of(Quantity::Frequency, units).as_deref(),
        );
        return Err(EngineError::invalid("max_frequency", format!("must be at least the lowest the record shows, {least}")));
    }
    let mut warnings: Vec<String> = Vec::new();
    if count > MAX_FREQUENCIES {
        warnings.push(format!("only the lowest {MAX_FREQUENCIES} frequencies are listed: shorten the record with `from` and `to` to go higher"));
    }
    let amplitudes = record.spectrum(count.min(MAX_FREQUENCIES))?;
    let peaks = record.peaks(&amplitudes)?;
    if !amplitudes.iter().chain(peaks.iter().map(|(_, a)| a)).all(|a| a.is_finite()) {
        return Err(EngineError::Params("the spectrum is not finite".into()));
    }

    let resolution = 1.0 / record.duration;
    let shown_units = units.settled(Quantity::Frequency, resolution * amplitudes.len() as f64);
    let frequency = shown_as(&shown_units, Quantity::Frequency);
    // A difference of the quantity: a temperature's amplitude has no offset.
    let zero = (series.y_shown)(0.0);
    let amplitude = |a: f64| (series.y_shown)(a) - zero;
    let xs: Vec<f64> = (1..=amplitudes.len()).map(|k| frequency(resolution * k as f64)).collect();
    let ys: Vec<f64> = amplitudes.iter().map(|a| amplitude(*a)).collect();
    let x_label = with_unit("Frequency", crate::results::unit_of(Quantity::Frequency, &shown_units).as_deref());
    let y_label = format!("Amplitude of {}", series.y_label);
    let mut out = json!({
        "step": step,
        "window": if hann { "hann" } else { "none" },
        "x": {"axis": "frequency", "label": x_label, "values": xs},
        "y": {"label": y_label, "values": ys},
        "peaks": peaks.iter().map(|(f, a)| json!({"frequency": frequency(*f), "amplitude": amplitude(*a)})).collect::<Vec<_>>(),
        "mean": (series.y_shown)(record.mean),
        "samples": record.samples.len(),
        "resolution": frequency(resolution),
        "highest_frequency": frequency(record.nyquist),
        "warnings": warnings,
    });
    if let Some(path) = path {
        let rows = xs.iter().zip(&ys).map(|(x, y)| vec![Cell::Number(*x), Cell::Number(*y)]).collect();
        fieldcraft_io::fs::write_output(std::path::Path::new(&path), Table { header: vec![x_label, y_label], rows }.csv().as_bytes())?;
        out["path"] = json!(path);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::super::implicit_dynamic::tests::{TIP, shaken};
    use super::*;

    /// Two sines about a mean, sampled at uneven times, 401 over two seconds.
    fn two_sines() -> Vec<(f64, f64)> {
        (0..=400)
            .map(|i| {
                let even = f64::from(i) / 200.0;
                let t = even + 0.001 * (3.0 * PI * even).sin();
                (t, 3.0 + 2.0 * (2.0 * PI * 5.0 * t + 0.3).sin() + 0.5 * (2.0 * PI * 23.0 * t).cos())
            })
            .collect()
    }

    /// The sines come back at their frequencies with their amplitudes, on whole periods without a window
    /// and with the Hann window alike.
    #[test]
    fn sines_sampled_unevenly_come_back() {
        for hann in [true, false] {
            let r = Record::new(&two_sines(), hann).unwrap();
            assert!((r.mean - 3.0).abs() < 1e-2 && (r.duration - 2.0).abs() < 1e-9, "{} {}", r.mean, r.duration);
            let spectrum = r.spectrum(100).unwrap();
            assert!((spectrum[9] - 2.0).abs() < 1e-2 && (spectrum[45] - 0.5).abs() < 1e-2, "{} {}", spectrum[9], spectrum[45]);
            assert!((spectrum[9] - r.at(5.0).0).abs() < 1e-9 && (spectrum[99] - r.at(50.0).0).abs() < 1e-9);
            let peaks = r.peaks(&spectrum).unwrap();
            assert!((peaks[0].0 - 5.0).abs() < 2e-2 && (peaks[0].1 - 2.0).abs() < 2e-2, "{peaks:?}");
            assert!((peaks[1].0 - 23.0).abs() < 2e-2 && (peaks[1].1 - 0.5).abs() < 1e-2, "{peaks:?}");
        }
    }

    /// A sine between two of the frequencies: the Hann window's peak is placed at it, with its amplitude.
    #[test]
    fn a_peak_between_two_frequencies_is_placed() {
        let points: Vec<(f64, f64)> = (0..=1000).map(|i| f64::from(i) / 500.0).map(|t| (t, (2.0 * PI * 20.25 * t).sin())).collect();
        let r = Record::new(&points, true).unwrap();
        let peaks = r.peaks(&r.spectrum(400).unwrap()).unwrap();
        assert!(peaks.len() == 1 && (peaks[0].0 - 20.25).abs() < 1e-3 && (peaks[0].1 - 1.0).abs() < 1e-3, "{peaks:?}");
    }

    /// A sine of 1.25 periods, whose fit at one period has a larger amplitude but explains less of it.
    #[test]
    fn a_slow_peak_is_where_the_sine_fits_best() {
        let points: Vec<(f64, f64)> = (0..=1000).map(|i| f64::from(i) / 1000.0).map(|t| (t, (2.5 * PI * t).cos())).collect();
        let r = Record::new(&points, true).unwrap();
        assert!(r.at(1.0).0 > 1.1 && r.at(1.0).1 < r.at(1.25).1);
        let peaks = r.peaks(&r.spectrum(5).unwrap()).unwrap();
        assert!((peaks[0].0 - 1.25).abs() < 1e-6 && (peaks[0].1 - 1.0).abs() < 1e-6, "{peaks:?}");
    }

    /// A peak at the last frequency listed is a peak, even as the only one; a rise that goes on beyond it is not.
    #[test]
    fn the_last_listed_frequency_can_be_a_peak() {
        let sine = |f: f64| -> Record {
            let points: Vec<(f64, f64)> = (0..=1000).map(|i| f64::from(i) / 1000.0).map(|t| (t, (2.0 * PI * f * t).cos())).collect();
            Record::new(&points, true).unwrap()
        };
        for f in [1.0, 4.0] {
            let r = sine(f);
            let peaks = r.peaks(&r.spectrum(f as usize).unwrap()).unwrap();
            assert!(peaks.len() == 1 && (peaks[0].0 - f).abs() < 1e-6 && (peaks[0].1 - 1.0).abs() < 1e-6, "{peaks:?}");
        }
        let r = sine(5.0);
        assert!(r.peaks(&r.spectrum(4).unwrap()).unwrap().is_empty());
    }

    /// One period in the record, where a window's mean of the sine is not zero: its amplitude at every
    /// phase. A sine near the highest frequency has its amplitude too, and that frequency stays below
    /// Nyquist's, where half a sine is lost between the samples.
    #[test]
    fn the_lowest_and_highest_frequencies_have_their_amplitude() {
        for hann in [true, false] {
            for phase in [0.0, 0.7, 0.5 * PI] {
                let sine = |n: i32, periods: f64| -> Vec<(f64, f64)> {
                    (0..=n).map(|i| f64::from(i) / f64::from(n)).map(|t| (t, 5.0 + (2.0 * PI * periods * t + phase).cos())).collect()
                };
                let slow = Record::new(&sine(1000, 1.0), hann).unwrap().spectrum(3).unwrap();
                assert!((slow[0] - 1.0).abs() < 1e-9, "{slow:?} at {phase}");
                let r = Record::new(&sine(8, 3.0), hann).unwrap();
                assert_eq!((r.nyquist, r.count(None), r.count(Some(2.5)), r.count(Some(0.5))), (4.0, 3, 2, 0));
                let fast = r.spectrum(3).unwrap();
                assert!((fast[2] - 1.0).abs() < 1e-9, "{fast:?} at {phase}");
            }
        }
    }

    /// Values far from one have their amplitudes and peaks as any others do.
    #[test]
    fn tiny_and_huge_values_have_a_spectrum() {
        for size in [1e-300, 1e-165, 1e160, 1e300] {
            let points: Vec<(f64, f64)> = two_sines().iter().map(|&(t, v)| (t, size * v)).collect();
            let r = Record::new(&points, true).unwrap();
            let peaks = r.peaks(&r.spectrum(100).unwrap()).unwrap();
            assert!((peaks[0].0 - 5.0).abs() < 2e-2 && (peaks[0].1 / size - 2.0).abs() < 2e-2, "{size:e}: {peaks:?}");
            assert!((peaks[1].0 - 23.0).abs() < 2e-2 && (peaks[1].1 / size - 0.5).abs() < 1e-2, "{size:e}: {peaks:?}");
        }
    }

    /// One sine between two of the frequencies: its side lobes are no peaks with either window. The bounds are
    /// the largest side lobes of the two windows' transforms.
    #[test]
    fn side_lobes_are_no_peaks() {
        let points: Vec<(f64, f64)> = (0..=1000).map(|i| f64::from(i) / 1000.0).map(|t| (t, (2.0 * PI * 40.5 * t).sin())).collect();
        for hann in [true, false] {
            let r = Record::new(&points, hann).unwrap();
            let peaks = r.peaks(&r.spectrum(400).unwrap()).unwrap();
            assert!(peaks.len() == 1 && (peaks[0].0 - 40.5).abs() < 1e-3, "{hann}: {peaks:?}");
        }
        let largest = |from: f64, lobe: fn(f64) -> f64| (1..10_000).map(|i| lobe(from + f64::from(i) / 1e4).abs()).fold(0.0, f64::max);
        let sinc = |x: f64| (PI * x).sin() / (PI * x);
        assert!((largest(1.0, sinc) - SIDE_LOBE[0]).abs() < 1e-4);
        assert!((largest(2.0, |x| (PI * x).sin() / (PI * x * (1.0 - x * x))) - SIDE_LOBE[1]).abs() < 1e-4);
    }

    /// A sine above the side lobes is a peak though it is under them at the frequencies beside it.
    #[test]
    fn a_weak_peak_between_two_frequencies_is_found() {
        for (hann, weak) in [(true, 0.03), (false, 0.25)] {
            let value = |t: f64| (2.0 * PI * 20.0 * t).cos() + weak * (2.0 * PI * 60.5 * t).cos();
            let points: Vec<(f64, f64)> = (0..=2000).map(|i| f64::from(i) / 2000.0).map(|t| (t, value(t))).collect();
            let r = Record::new(&points, hann).unwrap();
            let amplitudes = r.spectrum(120).unwrap();
            assert!(amplitudes[59] < r.least_peak && amplitudes[60] < r.least_peak, "{hann}");
            let peaks = r.peaks(&amplitudes).unwrap();
            assert!(peaks.len() == 2 && (peaks[1].0 - 60.5).abs() < 1e-3 && (peaks[1].1 / weak - 1.0).abs() < 2e-3, "{hann}: {peaks:?}");
        }
    }

    #[test]
    fn a_record_needs_samples_and_time() {
        assert!(Record::new(&[], true).is_none());
        assert!(Record::new(&[(0.0, 1.0); 20], true).is_none());
        assert!(Record::new(&two_sines()[..4], true).is_none());
        let still: Vec<(f64, f64)> = (0..20).map(|i| (f64::from(i), 0.0)).collect();
        let r = Record::new(&still, true).unwrap();
        let spectrum = r.spectrum(9).unwrap();
        assert!(spectrum.iter().all(|a| *a == 0.0) && r.peaks(&spectrum).unwrap().is_empty());
    }

    /// A cantilever ringing about its static deflection: the tip's largest peak is at the first natural
    /// frequency, but for the increment's period error (ωh)²/12 = 0.2 % (Hughes 2000, §9.1), with nearly
    /// the static deflection as its amplitude. The energies ring at twice the frequency.
    #[test]
    fn a_ringing_cantilever_shows_its_first_mode() {
        let mut s = Session::default();
        let period = shaken(&mut s);
        s.execute("solve.implicit_dynamic", &json!({"step": "Shake"})).unwrap();
        let journal = s.journal.len();
        let dir = crate::tests::TempDir::new();
        let file = dir.path().join("spectrum.csv");
        let mut p = json!({"step": "Shake", "y": {"history_node": TIP, "quantity": "displacement_z"}, "path": file.to_str().unwrap()});
        let r = s.execute("results.spectrum", &p).unwrap();
        assert_eq!(s.journal.len(), journal, "a query");
        let first = |r: &Value| (r["peaks"][0]["frequency"].as_f64().unwrap() * period, r["peaks"][0]["amplitude"].as_f64().unwrap());
        let (f, a) = first(&r);
        let mean = r["mean"].as_f64().unwrap();
        assert!((f - 1.0).abs() < 0.01, "{f} of the natural frequency");
        assert!((a / mean.abs() - 1.0).abs() < 0.05, "{a} about {mean}");
        assert_eq!((r["samples"].as_u64(), r["window"].as_str()), (Some(161), Some("hann")));
        assert!((r["resolution"].as_f64().unwrap() * 4.0 * period - 1.0).abs() < 1e-9, "{r}");
        let rows = std::fs::read_to_string(&file).unwrap().lines().count();
        assert_eq!(rows, 1 + r["x"]["values"].as_array().unwrap().len());

        p = json!({"step": "Shake", "y": {"energy": "kinetic"}});
        let (f, _) = first(&s.execute("results.spectrum", &p).unwrap());
        assert!((f - 2.0).abs() < 0.02, "{f} of the natural frequency");
        // Half of the record: half as fine.
        p["to"] = json!(2.0 * period);
        let half = s.execute("results.spectrum", &p).unwrap();
        assert!((half["resolution"].as_f64().unwrap() * 2.0 * period - 1.0).abs() < 0.02, "{half}");
        p["max_frequency"] = json!(5.0 / period);
        let low = s.execute("results.spectrum", &p).unwrap();
        assert!((9..=10).contains(&low["x"]["values"].as_array().unwrap().len()), "{low}");
    }

    #[test]
    fn hostile_params_are_refused() {
        let mut s = Session::default();
        shaken(&mut s);
        s.execute("solve.implicit_dynamic", &json!({"step": "Shake"})).unwrap();
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        let good = json!({"step": "Shake", "y": {"energy": "kinetic"}});
        s.execute("results.spectrum", &good).unwrap();
        for (key, value) in [
            ("y", Value::Null),
            ("y", json!("frequency")),
            ("y", json!({"energy": "nope"})),
            ("y", json!({"history_node": 3, "quantity": "displacement"})),
            ("window", json!("flat")),
            ("from", json!(1e300)),
            ("to", json!(-1)),
            ("max_frequency", json!(0)),
            ("max_frequency", json!(-5)),
            ("max_frequency", json!(1e-6)),
            ("step", json!("Modes")),
            ("step", json!("Nope")),
        ] {
            let mut p = good.clone();
            p[key] = value;
            let e = s.execute("results.spectrum", &p).expect_err("an error");
            assert!(!matches!(e, EngineError::Internal { .. }), "{p} panicked: {e}");
        }
    }
}
