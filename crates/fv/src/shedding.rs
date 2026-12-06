//! The shedding frequency of a lift history: the Strouhal number St = f D / U is the frequency f of the lift's
//! fundamental made dimensionless with the body's length D and the free-stream speed U, as Williamson measures it
//! (C. H. K. Williamson, "Oblique and parallel modes of vortex shedding in the wake of a circular cylinder at low
//! Reynolds numbers", J. Fluid Mech. 206:579–627, 1989).

/// Fewest whole periods an estimate rests on: the period is the window's length over the period count, and the
/// window's ends are each interpolated between two samples, so fewer periods leave the period to one or two
/// crossings' interpolation error.
pub const MIN_PERIODS: usize = 3;

/// Single precision's relative resolution: the smallest lift oscillation, relative to the mean force magnitude, that the
/// GPU backend (single precision fields) represents. Below it the oscillation is not a flow feature the backends share.
/// The CPU solver is the reference the GPU result is checked against, so this one floor serves both.
pub const FORCE_RESOLUTION: f64 = f32::EPSILON as f64;

/// A frequency read off a signal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Shedding {
    /// Hz, in the unit of 1 / `times`.
    pub frequency: f64,
    /// Whole periods in the window.
    pub periods: usize,
    /// First and last upward zero crossing.
    pub window: (f64, f64),
    /// The largest deviation of a period from the mean period, relative to the mean (information; not a test).
    pub spread: f64,
}

/// The upward zero crossings of the mean-removed signal from the samples with `t >= from`, each interpolated linearly
/// between the two samples that bracket it, with the largest sample interval of those samples (Δt_s).
struct Crossings {
    times: Vec<f64>,
    dt_sample: f64,
}

/// The crossings of `lift` (see [`Crossings`]); `None` for unequal lengths, a non-finite sample or no samples.
fn crossings(times: &[f64], lift: &[f64], from: f64) -> Option<Crossings> {
    if times.len() != lift.len() || from.is_nan() {
        return None;
    }
    let samples: Vec<(f64, f64)> = times.iter().copied().zip(lift.iter().copied()).filter(|&(t, _)| t >= from).collect();
    if samples.iter().any(|&(t, v)| !(t.is_finite() && v.is_finite())) {
        return None;
    }
    let mean = samples.iter().map(|s| s.1).sum::<f64>() / samples.len().max(1) as f64;
    let mut dt_sample = 0.0_f64;
    let mut found = Vec::new();
    for w in samples.windows(2) {
        let [(t0, v0), (t1, v1)] = w else { continue };
        dt_sample = dt_sample.max(t1 - t0);
        let (a, b) = (v0 - mean, v1 - mean);
        if a < 0.0 && b >= 0.0 {
            found.push(t0 + (t1 - t0) * (-a) / (b - a));
        }
    }
    Some(Crossings { times: found, dt_sample })
}

/// The periods (count, mean, largest deviation from the mean); `None` with fewer than [`MIN_PERIODS`] periods or an
/// empty window.
fn periods_of(c: &Crossings) -> Option<(usize, f64, f64)> {
    let periods = c.times.len().checked_sub(1)?;
    let (first, last) = (*c.times.first()?, *c.times.last()?);
    let length = last - first;
    if periods < MIN_PERIODS || !(length > 0.0 && length.is_finite()) {
        return None;
    }
    let mean = length / periods as f64;
    let deviation = c.times.windows(2).map(|w| (w[1] - w[0] - mean).abs()).fold(0.0_f64, f64::max);
    Some((periods, mean, deviation))
}

/// How far the periods of `lift` (from `from` on) spread from their mean, relative to the mean; `None` when the
/// signal has fewer than [`MIN_PERIODS`] periods. Reported with a shedding estimate, and on a rejected one.
pub fn period_spread(times: &[f64], lift: &[f64], from: f64) -> Option<f64> {
    let (_, mean, deviation) = periods_of(&crossings(times, lift, from)?)?;
    Some(deviation / mean)
}

/// The frequency of the lift force `lift` sampled at `times` (non-decreasing), from the samples with `t >= from`: the
/// signal's mean is removed, its upward zero crossings are found by linear interpolation, and the window runs from the
/// first to the last crossing, a whole number of periods. `total` is the force magnitude at each time (the same length).
///
/// Two conditions must hold, else `None` (no shedding):
/// - Nyquist (Shannon 1949, Proc. IRE 37:10–21): samples Δt_s apart resolve a frequency only below 1/(2Δt_s), so the mean
///   period must exceed 2Δt_s.
/// - Resolution: the lift's amplitude, (max − min)/2 over the window, must exceed [`FORCE_RESOLUTION`] times the mean
///   magnitude of the total force over the window. Below single precision's resolution of the force the oscillation is
///   not representable by the f32 backend, so it is not a flow feature the backends share.
///
/// Also `None` with fewer than [`MIN_PERIODS`] periods, unequal lengths or a non-finite sample.
pub fn shedding(times: &[f64], lift: &[f64], total: &[f64], from: f64) -> Option<Shedding> {
    if total.len() != times.len() {
        return None;
    }
    let c = crossings(times, lift, from)?;
    let (periods, mean, deviation) = periods_of(&c)?;
    if mean <= 2.0 * c.dt_sample {
        return None;
    }
    let window: Vec<(f64, f64)> = times.iter().zip(lift).zip(total).filter(|((t, _), _)| **t >= from).map(|((_, v), m)| (*v, m.abs())).collect();
    let (lo, hi) = window.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), (v, _)| (lo.min(*v), hi.max(*v)));
    let magnitude = window.iter().map(|(_, m)| m).sum::<f64>() / window.len().max(1) as f64;
    if !((hi - lo) / 2.0 > FORCE_RESOLUTION * magnitude) {
        return None;
    }
    let (first, last) = (*c.times.first()?, *c.times.last()?);
    Some(Shedding { frequency: 1.0 / mean, periods, window: (first, last), spread: deviation / mean })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn signal(f: f64, duration: f64, per_period: f64, make: impl Fn(f64) -> f64) -> (Vec<f64>, Vec<f64>) {
        let n = (duration * f * per_period) as usize;
        let t: Vec<f64> = (0..=n).map(|i| i as f64 / (f * per_period)).collect();
        let v = t.iter().map(|&t| make(t)).collect();
        (t, v)
    }

    /// A sine with a mean offset over 7.3 periods gives its frequency and 7 whole periods.
    #[test]
    fn a_sine_with_an_offset_gives_its_frequency() {
        let f = 0.37;
        let w = 2.0 * std::f64::consts::PI * f;
        let (t, v) = signal(f, 7.3 / f, 2000.0, |t| 0.8 + 1.3 * (w * t + 5.65).sin());
        let s = shedding(&t, &v, &ones(&t), 0.0).unwrap();
        assert_eq!(s.periods, 7);
        assert!((s.frequency / f - 1.0).abs() < 1e-9, "{}", s.frequency);
    }

    /// A small second harmonic leaves the fundamental's frequency (the crossings stay one per period).
    #[test]
    fn a_second_harmonic_keeps_the_fundamental() {
        let f = 0.2;
        let w = 2.0 * std::f64::consts::PI * f;
        let (t, v) = signal(f, 10.0 / f, 2000.0, |t| (w * t).sin() + 0.1 * (2.0 * w * t + 1.0).sin());
        let s = shedding(&t, &v, &ones(&t), 0.0).unwrap();
        assert!((s.frequency / f - 1.0).abs() < 1e-3, "{}", s.frequency);
    }

    /// Samples before `from` are ignored; two periods or a NaN give none.
    #[test]
    fn too_short_or_not_finite_gives_none() {
        let f = 1.0;
        let w = 2.0 * std::f64::consts::PI * f;
        let (t, v) = signal(f, 2.4, 500.0, |t| (w * t).sin());
        assert!(shedding(&t, &v, &ones(&t), 0.0).is_none());
        let (t, mut v) = signal(f, 9.0, 500.0, |t| (w * t).sin());
        assert!(shedding(&t, &v, &ones(&t), 0.0).is_some());
        assert!(shedding(&t, &v, &ones(&t), 6.5).is_none(), "from drops the first 6.5 periods");
        v[10] = f64::NAN;
        assert!(shedding(&t, &v, &ones(&t), 0.0).is_none());
        assert!(shedding(&t, &v[1..], &ones(&t[1..]), 0.0).is_none());
    }

    /// A drag of one at every sample: the force magnitude the resolution floor is taken against.
    fn ones(t: &[f64]) -> Vec<f64> {
        vec![1.0; t.len()]
    }

    /// A sine of amplitude 1e-9 on a drag of one (below single precision's resolution of the force) is not shedding.
    #[test]
    fn a_sine_below_single_precision_resolution_is_not_shedding() {
        let f = 0.2;
        let w = 2.0 * std::f64::consts::PI * f;
        let (t, v) = signal(f, 30.0, 500.0, |t| 1e-9 * (w * t).sin());
        assert!(shedding(&t, &v, &ones(&t), 0.0).is_none());
        let (t, v) = signal(f, 30.0, 500.0, |t| 1e-3 * (w * t).sin());
        assert!(shedding(&t, &v, &ones(&t), 0.0).is_some(), "an amplitude of 1e-3 resolves");
    }

    /// Deterministic uniform noise in ±`amplitude` (a fixed linear congruential generator, so the test needs no RNG).
    fn noise(n: usize, amplitude: f64) -> Vec<f64> {
        let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
                let u = (x >> 11) as f64 / (1u64 << 53) as f64;
                amplitude * (2.0 * u - 1.0)
            })
            .collect()
    }

    /// Round-off noise of a signal that does not shed (±1e-12 about zero, 30 s at 1 kHz) has no shedding frequency: its
    /// crossings are irregular by far more than two sample intervals, and the spread is still reported.
    #[test]
    fn round_off_noise_is_not_shedding() {
        let n = 30_000;
        let t: Vec<f64> = (0..n).map(|k| k as f64 / 1000.0).collect();
        let v = noise(n, 1e-12);
        assert!(shedding(&t, &v, &ones(&t), 0.0).is_none());
        assert!(period_spread(&t, &v, 0.0).is_some_and(|s| s > 0.1), "{:?}", period_spread(&t, &v, 0.0));
    }

    /// A signal alternating every sample (the Nyquist frequency, its upward crossings two samples apart) is not resolved:
    /// its mean period is 2Δt_s, not above it.
    #[test]
    fn a_signal_at_the_nyquist_frequency_is_not_shedding() {
        let t: Vec<f64> = (0..200).map(|k| k as f64).collect();
        let v: Vec<f64> = (0..200).map(|k| if k % 2 == 0 { 1.0 } else { -1.0 }).collect();
        assert!(shedding(&t, &v, &ones(&t), 0.0).is_none());
    }

    /// A sine whose amplitude grows tenfold over the window (a start-up onset) keeps its regular crossings and sheds.
    #[test]
    fn a_growing_onset_still_sheds() {
        let f = 0.2;
        let w = 2.0 * std::f64::consts::PI * f;
        let (t, v) = signal(f, 30.0, 500.0, |t| (1.0 + 9.0 * t / 30.0) * (w * t).sin());
        // Accepted: the crossings stay evenly spaced. The window mean of a growing signal is not zero, so removing it
        // shifts the crossings by a fraction of a sample: the frequency is within half a per cent.
        let s = shedding(&t, &v, &ones(&t), 0.0).unwrap();
        assert!((s.frequency / f - 1.0).abs() < 5e-3, "{}", s.frequency);
    }
}
