//! The shedding frequency of a lift history: the Strouhal number St = f D / U is the frequency f of the lift's
//! fundamental made dimensionless with the body's length D and the free-stream speed U, as Williamson measures it
//! (C. H. K. Williamson, "Oblique and parallel modes of vortex shedding in the wake of a circular cylinder at low
//! Reynolds numbers", J. Fluid Mech. 206:579–627, 1989).

/// Fewest whole periods an estimate rests on: the period is the window's length over the period count, and the
/// window's ends are each interpolated between two samples, so fewer periods leave the period to one or two
/// crossings' interpolation error.
pub const MIN_PERIODS: usize = 3;

/// A frequency read off a signal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Shedding {
    /// Hz, in the unit of 1 / `times`.
    pub frequency: f64,
    /// Whole periods in the window.
    pub periods: usize,
    /// First and last upward zero crossing.
    pub window: (f64, f64),
}

/// The frequency of `lift` sampled at `times` (non-decreasing), from the samples with `t >= from`: the signal's mean
/// is removed, its upward zero crossings are found by linear interpolation, and the window runs from the first to the
/// last crossing, a whole number of periods. `None` with fewer than [`MIN_PERIODS`] periods, unequal lengths or a
/// non-finite sample.
pub fn shedding(times: &[f64], lift: &[f64], from: f64) -> Option<Shedding> {
    if times.len() != lift.len() || from.is_nan() {
        return None;
    }
    let samples: Vec<(f64, f64)> = times.iter().copied().zip(lift.iter().copied()).filter(|&(t, _)| t >= from).collect();
    if samples.iter().any(|&(t, v)| !(t.is_finite() && v.is_finite())) {
        return None;
    }
    let mean = samples.iter().map(|s| s.1).sum::<f64>() / samples.len().max(1) as f64;
    let crossings: Vec<f64> = samples
        .windows(2)
        .filter_map(|w| match w {
            [(t0, v0), (t1, v1)] => {
                let (a, b) = (v0 - mean, v1 - mean);
                (a < 0.0 && b >= 0.0).then(|| t0 + (t1 - t0) * (-a) / (b - a))
            }
            _ => None,
        })
        .collect();
    let periods = crossings.len().checked_sub(1)?;
    let (first, last) = (*crossings.first()?, *crossings.last()?);
    let length = last - first;
    if periods < MIN_PERIODS || !(length > 0.0 && length.is_finite()) {
        return None;
    }
    Some(Shedding { frequency: periods as f64 / length, periods, window: (first, last) })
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
        let s = shedding(&t, &v, 0.0).unwrap();
        assert_eq!(s.periods, 7);
        assert!((s.frequency / f - 1.0).abs() < 1e-9, "{}", s.frequency);
    }

    /// A small second harmonic leaves the fundamental's frequency (the crossings stay one per period).
    #[test]
    fn a_second_harmonic_keeps_the_fundamental() {
        let f = 0.2;
        let w = 2.0 * std::f64::consts::PI * f;
        let (t, v) = signal(f, 10.0 / f, 2000.0, |t| (w * t).sin() + 0.1 * (2.0 * w * t + 1.0).sin());
        let s = shedding(&t, &v, 0.0).unwrap();
        assert!((s.frequency / f - 1.0).abs() < 1e-3, "{}", s.frequency);
    }

    /// Samples before `from` are ignored; two periods or a NaN give none.
    #[test]
    fn too_short_or_not_finite_gives_none() {
        let f = 1.0;
        let w = 2.0 * std::f64::consts::PI * f;
        let (t, v) = signal(f, 2.4, 500.0, |t| (w * t).sin());
        assert!(shedding(&t, &v, 0.0).is_none());
        let (t, mut v) = signal(f, 9.0, 500.0, |t| (w * t).sin());
        assert!(shedding(&t, &v, 0.0).is_some());
        assert!(shedding(&t, &v, 6.5).is_none(), "from drops the first 6.5 periods");
        v[10] = f64::NAN;
        assert!(shedding(&t, &v, 0.0).is_none());
        assert!(shedding(&t, &v[1..], 0.0).is_none());
    }
}
