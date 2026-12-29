//! `results.spectrogram`: how the frequencies in a quantity a solved step keeps over time (the series of
//! `results.xy`) change along the record, and when each one arrives.
//!
//! At each frequency f and time t the windowed Fourier integral of the samples is summed by the trapezoidal
//! rule at their own times, so uneven increments need no resampling:
//!
//!   A(t, f) = 2 |Σ g(tᵢ − t) Δᵢ yᵢ e^(−2πi f tᵢ)| / Σ g(tᵢ − t) Δᵢ,
//!
//! the amplitude of a steady sine of frequency f. Two windows g:
//!
//! - **Wavelet.** A Gaussian of standard deviation ω₀/(2πf): the Morlet continuous wavelet transform
//!   (C. Torrence, G. P. Compo, *A practical guide to wavelet analysis*, Bulletin of the American
//!   Meteorological Society 79(1):61–78, 1998), sharp in time at high frequencies and in frequency at low
//!   ones. Within √2 standard deviations of an end of the record (its cone of influence) the end shows, and
//!   nothing is given.
//! - **Fourier.** A Hann window of one length: the short-time Fourier transform (D. Gabor, *Theory of
//!   communication*, Journal of the IEE 93(26):429–457, 1946; F. J. Harris, *On the use of windows for
//!   harmonic analysis with the discrete Fourier transform*, Proc. IEEE 66(1):51–83, 1978).
//!
//! The time at which the amplitude at f is largest is when a wave packet of that frequency passes, so over a
//! known distance it gives the group velocity (K. Kishimoto, H. Inoue, M. Hamada, T. Shibuya, *Time
//! frequency analysis of dispersive waves by means of wavelet transform*, Journal of Applied Mechanics
//! 62(4):841–846, 1995).

use std::f64::consts::{PI, SQRT_2};

use serde_json::{Value, json};

use super::history_spectrum::{finite, over_time, samples_of};
use super::opt;
use super::results::{Cell, Table};
use super::solve::{threads, with_threads};
use super::xy::{Axis, series, shown_as};
use crate::requirement::Requirement;
use crate::results::{Quantity, unit_of, with_unit};
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most frequencies and most times of a diagram.
pub(crate) const MAX_FREQUENCIES: usize = 200;
pub(crate) const MAX_TIMES: usize = 200;
const DEFAULT_FREQUENCIES: usize = 40;
const DEFAULT_TIMES: usize = 100;
const MIN_SAMPLES: usize = 5;
/// The Morlet wavelet's centre frequency: the value at which its mean is zero to round-off for the transform's
/// purposes (Torrence & Compo 1998, §3b, after Farge 1992).
const OMEGA0: f64 = 6.0;
/// Standard deviations of the Gaussian summed on either side: beyond them it is below 4·10⁻⁶.
const GAUSSIAN_REACH: f64 = 5.0;
/// Golden-section steps that narrow an arrival from two scan steps to under a millionth of one.
const ARRIVAL_STEPS: usize = 32;
/// The scan's local maxima refined, the largest first: a narrow packet between scan points can be
/// the largest peak while a broader one is the best scan point.
const ARRIVAL_PEAKS: usize = 4;
/// The part of the record's length that is round-off.
const ROUND_OFF: f64 = 1e-9; // unit-factors: a relative tolerance

pub const SPECTROGRAM: CommandSpec = CommandSpec {
    id: "results.spectrogram",
    label: "Spectrogram",
    params: r#"{"step": "Impact", "y": {"history_node": 21, "quantity": "displacement_z"}, "method": "wavelet", "omega0": 6, "frequencies": 40, "min_frequency"?: 1e4, "max_frequency"?: 2e5, "from"?: 0, "to"?: 1e-3, "at_rest": false, "distance"?: 500, "departure": 0, "map": false, "times": 100, "path"?: "burst.csv"} — how the frequencies in a quantity a solved step keeps over time (explicit and implicit dynamics, transient heat, finite-volume flow; `y` as for results.xy) change along the record, and when each arrives. The amplitude at a time and frequency is that of the sine there under a window: `method` "wavelet" (default) is the Morlet wavelet transform, whose window holds the same number of periods at every frequency (`omega0`, 5 to 100, default 6: larger tells frequencies apart better and times worse), "fourier" the short-time Fourier transform with a Hann window of the length `window` (a time, required). Nothing is resampled. The frequencies run from `min_frequency` to `max_frequency`, by default all that the record and the window show, in even ratios (wavelet) or steps (fourier). Replies, per frequency, the time at which its amplitude is largest (`y`: the arrival of a wave packet) and that `amplitude`, over `x`, the frequencies; the `largest` of them; and with `distance`, the path from the source, the `group_velocity` = distance / (arrival − `departure`), to compare with the curves of guided waves. Close to the ends of the record the window sticks out and nothing is given, unless `at_rest` says that the quantity is zero before the record starts, as in a model hit at time zero. `map: true` adds `map`: the `times` and, per frequency, the `amplitudes` there (null near the ends); `path` writes the map as a CSV of time, frequency and amplitude"#,
    form: Some(super::forms::RESULTS_SPECTROGRAM),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run,
};

/// The window moved along the record.
#[derive(Clone, Copy, Debug)]
enum Window {
    /// A Gaussian of standard deviation ω₀/(2πf).
    Morlet { omega0: f64 },
    /// A Hann window of one length.
    Hann { length: f64 },
}

impl Window {
    /// The standard deviation or the length at frequency `f`.
    fn width(self, f: f64) -> f64 {
        match self {
            Window::Morlet { omega0 } => omega0 / (2.0 * PI * f),
            Window::Hann { length } => length,
        }
    }

    /// How far from its middle the window reaches.
    fn reach(self, width: f64) -> f64 {
        match self {
            Window::Morlet { .. } => GAUSSIAN_REACH * width,
            Window::Hann { .. } => 0.5 * width,
        }
    }

    /// How near to an end of the record its middle may come: the wavelet's e-folding time (Torrence & Compo
    /// 1998, Table 1), or all of the Hann window.
    fn margin(self, width: f64) -> f64 {
        match self {
            Window::Morlet { .. } => SQRT_2 * width,
            Window::Hann { .. } => 0.5 * width,
        }
    }

    /// The step in time that shows every rise and fall of the amplitude.
    fn step(self, width: f64) -> f64 {
        match self {
            Window::Morlet { .. } => 0.5 * width,
            Window::Hann { .. } => 0.125 * width,
        }
    }

    fn weight(self, width: f64, from_middle: f64) -> f64 {
        let u = from_middle / width;
        match self {
            Window::Morlet { .. } => libm::exp(-0.5 * u * u),
            Window::Hann { .. } => 0.5 + 0.5 * libm::cos(2.0 * PI * u),
        }
    }

    /// Its integral.
    fn whole(self, width: f64) -> f64 {
        match self {
            Window::Morlet { .. } => width * (2.0 * PI).sqrt(),
            Window::Hann { .. } => 0.5 * width,
        }
    }
}

/// A frequency's largest amplitude.
#[derive(Clone, Copy, Debug)]
struct Arrival {
    time: f64,
    amplitude: f64,
}

struct Record {
    /// (time from the start, value over `scale`, trapezoid's width).
    samples: Vec<(f64, f64, f64)>,
    scale: f64,
    start: f64,
    duration: f64,
    /// Half of one over the widest gap between samples.
    nyquist: f64,
    window: Window,
    /// The quantity is zero before the record: the window may stick out there.
    at_rest: bool,
}

impl Record {
    /// `points` are (time, value), finite, the times rising strictly.
    fn new(points: &[(f64, f64)], window: Window, at_rest: bool) -> Option<Record> {
        let (&(start, _), &(end, _)) = (points.first()?, points.last()?);
        let duration = end - start;
        let widest = points.windows(2).map(|p| p[1].0 - p[0].0).fold(0.0, f64::max);
        if points.len() < MIN_SAMPLES || !(duration > 0.0 && duration.is_finite() && widest > 0.0) {
            return None;
        }
        let mut samples: Vec<(f64, f64, f64)> = Vec::with_capacity(points.len());
        for (i, &(t, v)) in points.iter().enumerate() {
            let before = i.checked_sub(1).and_then(|k| points.get(k)).map_or(t, |p| p.0);
            let after = points.get(i + 1).map_or(t, |p| p.0);
            samples.push((t - start, v, 0.5 * (after - before)));
        }
        // The mean would leak into the lowest frequencies; from rest it is part of the motion.
        let mean = if at_rest { 0.0 } else { samples.iter().map(|s| s.1 * (s.2 / duration)).sum::<f64>() };
        let largest = samples.iter().map(|s| (s.1 - mean).abs()).fold(0.0, f64::max);
        if !(mean.is_finite() && largest.is_finite()) {
            return None;
        }
        let scale = if largest > 0.0 { largest } else { 1.0 };
        for s in &mut samples {
            s.1 = (s.1 - mean) / scale;
        }
        Some(Record { samples, scale, start, duration, nyquist: 0.5 / widest, window, at_rest })
    }

    /// The lowest and the highest frequency shown. At the lowest the window fits in the record and, for the
    /// Hann window, holds the two periods that part a sine from a drift. At the highest the sine's image
    /// beyond the Nyquist frequency is out of the window's band: four of the Gaussian's standard deviations
    /// f/ω₀ away, or half the Hann window's main lobe, 2 over its length.
    fn range(&self) -> (f64, f64) {
        match self.window {
            Window::Morlet { omega0 } => {
                let ends = if self.at_rest { 1.0 } else { 2.0 };
                (ends * SQRT_2 * omega0 / (2.0 * PI * self.duration), self.nyquist / (1.0 + 2.0 / omega0))
            }
            Window::Hann { length } => (2.0 / length, self.nyquist - 1.0 / length),
        }
    }

    /// [`range`](Self::range), where the record shows any frequency: none when the window does not fit in the
    /// record, or when the record is so short that the sine's phase or the window's width is out of range.
    fn shown(&self) -> Option<(f64, f64)> {
        let (lowest, highest) = self.range();
        let (first, last) = self.span(self.window.width(lowest));
        let held = highest >= lowest && last >= first && (2.0 * PI * highest).is_finite() && self.window.width(highest) > 0.0;
        held.then_some((lowest, highest))
    }

    /// The times from the record's start that a window of `width` may stand at.
    fn span(&self, width: f64) -> (f64, f64) {
        let margin = self.window.margin(width);
        let (low, high) = (if self.at_rest { 0.0 } else { margin }, self.duration - margin);
        // At the lowest frequency the window just fits: round-off must not leave it no place.
        if high < low && low - high <= ROUND_OFF * self.duration { (0.5 * (low + high), 0.5 * (low + high)) } else { (low, high) }
    }

    /// The samples turned back by the frequency's phase: (value · width · cos, value · width · −sin).
    fn turned(&self, f: f64) -> Vec<(f64, f64)> {
        self.samples
            .iter()
            .map(|&(t, v, w)| {
                let (s, c) = libm::sincos(2.0 * PI * f * t);
                (v * w * c, -v * w * s)
            })
            .collect()
    }

    /// The amplitude, over the scale, at time `t` under a window of `width`; `turned` for its frequency.
    fn amplitude(&self, turned: &[(f64, f64)], width: f64, t: f64) -> f64 {
        let reach = self.window.reach(width);
        let first = self.samples.partition_point(|s| s.0 < t - reach);
        let last = self.samples.partition_point(|s| s.0 <= t + reach).max(first);
        let (mut re, mut im, mut held) = (0.0, 0.0, 0.0);
        for (s, z) in self.samples.get(first..last).unwrap_or_default().iter().zip(turned.get(first..last).unwrap_or_default()) {
            let g = self.window.weight(width, s.0 - t);
            re += g * z.0;
            im += g * z.1;
            held += g * s.2;
        }
        let whole = if self.at_rest { self.window.whole(width) } else { held };
        if whole > 0.0 { 2.0 * libm::hypot(re, im) / whole } else { 0.0 }
    }

    /// When the amplitude at `f` is largest, and that amplitude: a scan, then golden section about its best.
    fn arrival(&self, f: f64) -> Option<Arrival> {
        let width = self.window.width(f);
        let (low, high) = self.span(width);
        if !(high >= low) {
            return None;
        }
        let turned = self.turned(f);
        let at = |t: f64| self.amplitude(&turned, width, t);
        let steps = ((high - low) / self.window.step(width)).ceil().max(1.0);
        // Below the Nyquist frequency the scan has at most 2π/5 points to a sample.
        if !(steps <= 2.0 * self.samples.len() as f64) {
            return None;
        }
        let steps = steps as usize;
        let time = |i: usize| low + (high - low) * i as f64 / steps as f64;
        let values: Vec<f64> = (0..=steps).map(|i| at(time(i))).collect();
        let value = |i: usize| values.get(i).copied().unwrap_or(f64::NEG_INFINITY);
        // The scan's local maxima, the largest first; the largest value is one of them.
        let mut peaks: Vec<usize> = (0..=steps).filter(|&i| value(i) >= value(i.wrapping_sub(1)) && value(i) >= value(i + 1)).collect();
        peaks.sort_by(|a, b| value(*b).total_cmp(&value(*a)).then(a.cmp(b)));
        peaks.truncate(ARRIVAL_PEAKS);
        if peaks.is_empty() {
            peaks.push(0);
        }
        let ratio = 0.5 * (5.0_f64.sqrt() - 1.0);
        let mut best: Option<(f64, f64)> = None;
        for &peak in &peaks {
            let scan = (time(peak), value(peak));
            let (mut a, mut b) = (time(peak.saturating_sub(1)), time((peak + 1).min(steps)));
            let (mut c, mut d) = (b - ratio * (b - a), a + ratio * (b - a));
            let (mut at_c, mut at_d) = (at(c), at(d));
            for _ in 0..ARRIVAL_STEPS {
                if at_c < at_d {
                    (a, c, at_c) = (c, d, at_d);
                    d = a + ratio * (b - a);
                    at_d = at(d);
                } else {
                    (b, d, at_d) = (d, c, at_c);
                    c = b - ratio * (b - a);
                    at_c = at(c);
                }
            }
            let refined = if at_c < at_d { (d, at_d) } else { (c, at_c) };
            // At an end of the span the scan's own point is the largest.
            let found = if refined.1 >= scan.1 { refined } else { scan };
            if best.is_none_or(|b| found.1 > b.1) {
                best = Some(found);
            }
        }
        let (t, amplitude) = best?;
        Some(Arrival { time: self.start + t, amplitude: amplitude * self.scale })
    }

    /// The amplitudes at `f` at `times` from the record's start; none where the window sticks out.
    fn row(&self, f: f64, times: &[f64]) -> Vec<Option<f64>> {
        let width = self.window.width(f);
        let (low, high) = self.span(width);
        let turned = self.turned(f);
        times.iter().map(|&t| (t >= low && t <= high).then(|| self.amplitude(&turned, width, t) * self.scale)).collect()
    }
}

/// `f(i)` for `i` below `count` on the threads, stopping when the run is cancelled.
fn each<T: Send>(count: usize, f: impl Fn(usize) -> T + Sync + Send) -> Result<Vec<T>> {
    let run = fieldcraft_model::progress::current();
    let all = fieldcraft_parallel::map(count, |i| {
        if let Some(run) = &run {
            run.check()?;
        }
        Ok(f(i))
    });
    all.into_iter().collect::<fieldcraft_model::Result<Vec<T>>>().map_err(EngineError::from)
}

/// `count` frequencies from `low` to `high`, in even ratios or steps.
fn frequencies(low: f64, high: f64, count: usize, ratios: bool) -> Vec<f64> {
    if count < 2 || high <= low {
        return vec![low];
    }
    let part = |i: usize| i as f64 / (count - 1) as f64;
    (0..count)
        .map(|i| match i {
            0 => low,
            i if i == count - 1 => high,
            i if ratios => low * libm::pow(high / low, part(i)),
            i => low + (high - low) * part(i),
        })
        .collect()
}

/// A whole number between `least` and `most`.
fn whole(p: &Value, key: &'static str, least: usize, most: usize, default: usize) -> Result<usize> {
    match opt::<usize>(p, key)? {
        None => Ok(default),
        Some(n) if (least..=most).contains(&n) => Ok(n),
        Some(_) => Err(EngineError::invalid(key, format!("must be from {least} to {most}"))),
    }
}

fn window_of(p: &Value) -> Result<Window> {
    match opt::<String>(p, "method")?.as_deref() {
        None | Some("wavelet") => {
            let omega0 = finite(p, "omega0")?.unwrap_or(OMEGA0);
            if !(5.0..=100.0).contains(&omega0) {
                return Err(EngineError::invalid("omega0", "must be from 5 to 100"));
            }
            Ok(Window::Morlet { omega0 })
        }
        Some("fourier") => match finite(p, "window")? {
            Some(length) if length > 0.0 => Ok(Window::Hann { length }),
            Some(_) => Err(EngineError::invalid("window", "must be above zero")),
            None => Err(EngineError::param("window", ProblemKind::Required)),
        },
        Some(_) => Err(EngineError::invalid("method", "must be \"wavelet\" or \"fourier\"")),
    }
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let window = window_of(p)?;
    let at_rest = opt::<bool>(p, "at_rest")?.unwrap_or(false);
    let count = whole(p, "frequencies", 1, MAX_FREQUENCIES, DEFAULT_FREQUENCIES)?;
    let times = whole(p, "times", 2, MAX_TIMES, DEFAULT_TIMES)?;
    let (from, to) = (finite(p, "from")?, finite(p, "to")?);
    let (min, max) = (finite(p, "min_frequency")?, finite(p, "max_frequency")?);
    let distance = finite(p, "distance")?;
    if distance.is_some_and(|d| d <= 0.0) {
        return Err(EngineError::invalid("distance", "must be above zero"));
    }
    let departure = finite(p, "departure")?.unwrap_or(0.0);
    let y = p.get("y").filter(|v| !v.is_null()).ok_or_else(|| EngineError::param("y", ProblemKind::Required))?;
    let path = match p.get("path") {
        None | Some(Value::Null) => None,
        Some(_) => Some(super::file_param(s, p, "path", fieldcraft_io::roots::Access::Write)?),
    };
    let wants_map = opt::<bool>(p, "map")?.unwrap_or(false);
    let (step, result) = over_time(s, p, "results.spectrogram")?;
    let units = s.units();
    let series = series(s, units, &step, &result, Axis::Time, y)?;
    let points = samples_of(&series, from, to)?;
    let record = Record::new(&points, window, at_rest).ok_or_else(|| {
        EngineError::Params(format!("a spectrogram needs at least {MIN_SAMPLES} samples over time; step `{step}` has {} there", points.len()))
    })?;

    let shown_frequency = |f: f64| with_unit(&shown_as(units, Quantity::Frequency)(f).to_string(), unit_of(Quantity::Frequency, units).as_deref());
    let (lowest, highest) = record.shown().ok_or_else(|| {
        EngineError::Params("the record shows no frequency under this window: the window must fit in the record and hold enough samples".into())
    })?;
    for (key, value) in [("min_frequency", min), ("max_frequency", max)] {
        if value.is_some_and(|f| !(f >= lowest && f <= highest)) {
            let what = format!("must be from {} to {}, which the record and the window show", shown_frequency(lowest), shown_frequency(highest));
            return Err(EngineError::invalid(key, what));
        }
    }
    let (low, high) = (min.unwrap_or(lowest), max.unwrap_or(highest));
    if low > high {
        return Err(EngineError::invalid("min_frequency", "must not be above the highest frequency"));
    }
    let fs = frequencies(low, high, count, matches!(window, Window::Morlet { .. }));
    let threads = threads(s, p)?;
    let arrivals: Vec<Option<Arrival>> = with_threads(threads, || each(fs.len(), |i| fs.get(i).and_then(|f| record.arrival(*f))))?;
    let grid: Vec<f64> = (0..times).map(|i| record.duration * i as f64 / (times - 1) as f64).collect();
    let map: Vec<Vec<Option<f64>>> = if wants_map || path.is_some() {
        with_threads(threads, || each(fs.len(), |i| fs.get(i).map_or_else(Vec::new, |f| record.row(*f, &grid))))?
    } else {
        Vec::new()
    };

    let shown_units = units.settled(Quantity::Frequency, high);
    let frequency = shown_as(&shown_units, Quantity::Frequency);
    let time = shown_as(units, Quantity::Time);
    // A difference of the quantity: a temperature's amplitude has no offset.
    let zero = (series.y_shown)(0.0);
    let amplitude = |a: f64| (series.y_shown)(a) - zero;
    let labelled = |name: &str, q: Quantity| with_unit(name, unit_of(q, units).as_deref());
    let x_label = with_unit("Frequency", unit_of(Quantity::Frequency, &shown_units).as_deref());
    let y_label = format!("Amplitude of {}", series.y_label);
    let of = |value: &dyn Fn(&Arrival) -> Option<f64>| -> Vec<Option<f64>> { arrivals.iter().map(|a| a.as_ref().and_then(value)).collect() };
    let largest = fs.iter().zip(&arrivals).filter_map(|(f, a)| a.map(|a| (*f, a))).reduce(|m, a| if a.1.amplitude > m.1.amplitude { a } else { m });
    let mut out = json!({
        "step": step,
        "method": if matches!(window, Window::Morlet { .. }) { "wavelet" } else { "fourier" },
        "x": {"axis": "frequency", "label": x_label, "values": fs.iter().map(|f| frequency(*f)).collect::<Vec<_>>()},
        "y": {"label": labelled("Arrival", Quantity::Time), "values": of(&|a| Some(time(a.time)))},
        "amplitude": {"label": y_label, "values": of(&|a| Some(amplitude(a.amplitude)))},
        "largest": largest.map(|(f, a)| json!({"frequency": frequency(f), "time": time(a.time), "amplitude": amplitude(a.amplitude)})),
        "samples": record.samples.len(),
        "lowest_frequency": frequency(lowest),
        "highest_frequency": frequency(highest),
    });
    if let Some(distance) = distance {
        let velocity = shown_as(units, Quantity::Velocity);
        let speed = |a: &Arrival| (a.time > departure).then(|| velocity(distance / (a.time - departure)));
        out["group_velocity"] = json!({"label": labelled("Group velocity", Quantity::Velocity), "values": of(&speed)});
    }
    if wants_map {
        let amplitudes: Vec<Vec<Option<f64>>> = map.iter().map(|row| row.iter().map(|a| a.map(amplitude)).collect()).collect();
        out["map"] = json!({"times": grid.iter().map(|t| time(record.start + t)).collect::<Vec<_>>(), "amplitudes": amplitudes});
    }
    if let Some(path) = path {
        let mut rows = Vec::new();
        for (f, row) in fs.iter().zip(&map) {
            for (t, a) in grid.iter().zip(row) {
                if let Some(a) = a {
                    rows.push(vec![Cell::Number(time(record.start + t)), Cell::Number(frequency(*f)), Cell::Number(amplitude(*a))]);
                }
            }
        }
        // Cancelled during the last frequency: nothing is written.
        fieldcraft_model::progress::check().map_err(EngineError::from)?;
        let header = vec![labelled("Time", Quantity::Time), x_label, y_label];
        fieldcraft_io::fs::write_output(std::path::Path::new(&path), Table { header, rows }.csv().as_bytes())?;
        out["path"] = json!(path);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::super::implicit_dynamic::tests::{TIP, shaken};
    use super::*;

    const WAVELET: Window = Window::Morlet { omega0: OMEGA0 };

    /// `value` at 4001 uneven times over two seconds.
    fn sampled(value: impl Fn(f64) -> f64) -> Vec<(f64, f64)> {
        (0..=4000)
            .map(|i| {
                let even = f64::from(i) / 2000.0;
                let t = even + 1e-4 * (3.0 * PI * even).sin();
                (t, value(t))
            })
            .collect()
    }

    /// A chirp of frequency 50 + 100 t: each frequency arrives when the chirp has it, and its amplitude
    /// under a Gaussian window of standard deviation σ is (1 + (2π c σ²)²)^(−1/4), the transform of a
    /// Gaussian with a quadratic phase.
    #[test]
    fn a_chirp_arrives_at_its_frequencies() {
        let points = sampled(|t| (2.0 * PI * (50.0 * t + 50.0 * t * t)).cos());
        for window in [WAVELET, Window::Hann { length: 0.1 }] {
            let r = Record::new(&points, window, false).unwrap();
            for f in [100.0, 150.0, 200.0] {
                let a = r.arrival(f).unwrap();
                assert!((a.time - (f - 50.0) / 100.0).abs() < 1e-4, "{window:?} {f}: {a:?}");
                if let Window::Morlet { .. } = window {
                    let spread = 2.0 * PI * 100.0 * window.width(f).powi(2);
                    let exact = (1.0 + spread * spread).powf(-0.25);
                    assert!((a.amplitude - exact).abs() < 1e-5, "{f}: {a:?}, not {exact}");
                }
            }
        }
    }

    /// A steady sine about a mean has its amplitude at every time clear of the ends, and nothing nearer.
    #[test]
    fn a_steady_sine_has_its_amplitude_throughout() {
        let points = sampled(|t| 7.0 + 3.0 * (2.0 * PI * 40.0 * t + 0.4).sin());
        for window in [WAVELET, Window::Hann { length: 0.2 }] {
            let r = Record::new(&points, window, false).unwrap();
            let row = r.row(40.0, &[0.0, 0.5, 1.0, 1.5, 2.0]);
            assert!(row[0].is_none() && row[4].is_none(), "{row:?}");
            for a in row[1..4].iter().map(|a| a.unwrap()) {
                assert!((a - 3.0).abs() < 1e-3, "{window:?}: {a}");
            }
        }
    }

    /// A bending wave has k = √(ω/a) and the group velocity 2 √(aω): a pulse of it sent half a metre gives
    /// that velocity from its arrivals.
    #[test]
    fn a_bending_pulse_gives_its_group_velocity() {
        let (a, distance): (f64, f64) = (1.557, 0.5);
        let parts: Vec<(f64, f64)> = (0..2000)
            .map(|i| {
                let f = 1e3 + 100.0 * f64::from(i);
                (2.0 * PI * f, (-0.5 * ((f - 6e4) / 1.5e4).powi(2)).exp())
            })
            .collect();
        let points: Vec<(f64, f64)> = (0..=3000)
            .map(|i| {
                let t = f64::from(i) / 3000.0 * 2e-3;
                (t, parts.iter().map(|(w, s)| s * (w * t - (w / a).sqrt() * distance).cos()).sum())
            })
            .collect();
        let r = Record::new(&points, Window::Morlet { omega0: 20.0 }, true).unwrap();
        for f in [4e4, 6e4, 8e4] {
            let speed = distance / r.arrival(f).unwrap().time;
            let exact = 2.0 * (a * 2.0 * PI * f).sqrt();
            assert!((speed / exact - 1.0).abs() < 0.02, "{f}: {speed}, not {exact}");
        }
    }

    /// From rest, a sine that starts with the record keeps half its amplitude at the start, where half of
    /// the window sees it, instead of being hidden.
    #[test]
    fn a_record_from_rest_is_read_from_its_start() {
        let points = sampled(|t| (2.0 * PI * 50.0 * t).sin());
        let r = Record::new(&points, WAVELET, true).unwrap();
        let row = r.row(50.0, &[0.0, 1.0]);
        assert!((row[0].unwrap() - 0.5).abs() < 0.02 && (row[1].unwrap() - 1.0).abs() < 1e-3, "{row:?}");
    }

    #[test]
    fn a_record_needs_samples_and_time() {
        assert!(Record::new(&[], WAVELET, false).is_none());
        assert!(Record::new(&[(0.0, 1.0); 20], WAVELET, false).is_none());
        let still: Vec<(f64, f64)> = (0..20).map(|i| (f64::from(i), 2.0)).collect();
        let r = Record::new(&still, WAVELET, false).unwrap();
        assert!(r.arrival(0.2).unwrap().amplitude < 1e-12);
    }

    /// A record so short that its frequencies overflow shows none, and a scan of no width is not started.
    #[test]
    fn a_record_of_no_length_to_speak_of_shows_nothing() {
        let record = |gap: f64| {
            let points: Vec<(f64, f64)> = (0..100).map(|i| (f64::from(i) * gap, f64::from(i).sin())).collect();
            Record::new(&points, WAVELET, false).unwrap()
        };
        let short = record(1e-309);
        assert!(short.shown().is_none() && short.arrival(1e308).is_none());
        let usual = record(1e-3);
        assert!(usual.shown().is_some_and(|(low, high)| low < 100.0 && high > 100.0) && usual.arrival(100.0).is_some());
    }

    /// A cantilever rings at its first natural frequency with nearly the static deflection as amplitude;
    /// the reply, the map and the file agree, and a distance gives speeds.
    #[test]
    fn a_ringing_cantilever_keeps_its_first_mode() {
        let mut s = Session::default();
        let period = shaken(&mut s);
        s.execute("solve.implicit_dynamic", &json!({"step": "Shake"})).unwrap();
        let journal = s.journal.len();
        let dir = crate::tests::TempDir::new();
        let file = dir.path().join("spectrogram.csv");
        let p = json!({
            "step": "Shake", "y": {"history_node": TIP, "quantity": "displacement_z"}, "map": true, "times": 9, "frequencies": 30,
            "distance": 100.0, "path": file.to_str().unwrap()
        });
        let r = s.execute("results.spectrogram", &p).unwrap();
        assert_eq!(s.journal.len(), journal, "a query");
        assert_eq!((r["method"].as_str(), r["samples"].as_u64()), (Some("wavelet"), Some(161)));
        let ring = r["largest"]["frequency"].as_f64().unwrap() * period;
        // The frequencies listed are 11 % apart.
        assert!((ring - 1.0).abs() < 0.15, "{ring} of the natural frequency");
        let spectrum = s.execute("results.spectrum", &json!({"step": "Shake", "y": p["y"]})).unwrap();
        let (a, b) = (r["largest"]["amplitude"].as_f64().unwrap(), spectrum["peaks"][0]["amplitude"].as_f64().unwrap());
        assert!((a / b - 1.0).abs() < 0.15, "{a}, {b}");
        for key in ["x", "y", "amplitude", "group_velocity"] {
            assert_eq!(r[key]["values"].as_array().unwrap().len(), 30, "{key}");
        }
        let rows = r["map"]["amplitudes"].as_array().unwrap();
        assert!(rows.len() == 30 && rows.iter().all(|x| x.as_array().unwrap().len() == 9));
        let given = rows.iter().flat_map(|x| x.as_array().unwrap()).filter(|a| !a.is_null()).count();
        assert_eq!(std::fs::read_to_string(&file).unwrap().lines().count(), 1 + given);

        let fourier = json!({"step": "Shake", "y": p["y"], "method": "fourier", "window": 2.0 * period, "frequencies": 5});
        let r = s.execute("results.spectrogram", &fourier).unwrap();
        assert!((r["x"]["values"][0].as_f64().unwrap() * period - 1.0).abs() < 1e-9 && r.get("map").is_none(), "{r}");
    }

    #[test]
    fn hostile_params_are_refused() {
        let mut s = Session::default();
        shaken(&mut s);
        s.execute("solve.implicit_dynamic", &json!({"step": "Shake"})).unwrap();
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        let good = json!({"step": "Shake", "y": {"energy": "kinetic"}});
        s.execute("results.spectrogram", &good).unwrap();
        for (key, value) in [
            ("y", Value::Null),
            ("y", json!({"energy": "nope"})),
            ("method", json!("chirplet")),
            ("method", json!("fourier")),
            ("omega0", json!(0)),
            ("omega0", json!(1e300)),
            ("frequencies", json!(0)),
            ("frequencies", json!(1_000_000)),
            ("times", json!(1)),
            ("min_frequency", json!(1e-9)),
            ("max_frequency", json!(1e30)),
            ("distance", json!(-1)),
            ("from", json!(1e300)),
            ("to", json!(-1)),
            ("step", json!("Modes")),
        ] {
            let mut p = good.clone();
            p[key] = value;
            let e = s.execute("results.spectrogram", &p).expect_err("an error");
            assert!(!matches!(e, EngineError::Internal { .. }), "{p} panicked: {e}");
        }
        for window in [0.0, 1e-300, 1e300] {
            let p = json!({"step": "Shake", "y": {"energy": "kinetic"}, "method": "fourier", "window": window});
            assert!(!matches!(s.execute("results.spectrogram", &p).expect_err("an error"), EngineError::Internal { .. }), "{window}");
        }
    }
}
