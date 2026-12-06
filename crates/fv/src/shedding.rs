//! The shedding frequency of a lift history: the Strouhal number St = f D / U is the frequency f of the lift's
//! fundamental made dimensionless with the body's length D and the free-stream speed U, as Williamson measures it
//! (C. H. K. Williamson, "Oblique and parallel modes of vortex shedding in the wake of a circular cylinder at low
//! Reynolds numbers", J. Fluid Mech. 206:579–627, 1989).
//!
//! The frequency is the lift's strongest line: the peak of the periodogram of the evenly spaced samples, computed by a
//! discrete Fourier transform at the Fourier frequencies (Bluestein 1970, IEEE Trans. Audio Electroacoust. 18:451) and
//! refined with the least-squares sinusoid fit of the generalised Lomb–Scargle periodogram (Zechmeister & Kürster 2009,
//! Astron. Astrophys. 496:577), whose significance is tested by Fisher's 1929 criterion for a periodicity in white noise.

use libm::{ceil, cos, floor, log, log1p, sin, sqrt};
use std::f64::consts::PI;

/// Fewest whole periods of an estimate: a drift is strongest at one period per window and falls from there, so a
/// line must stand above k = 2 to be told from one.
pub const MIN_PERIODS: usize = 3;

/// Single precision's relative resolution: the smallest lift oscillation, relative to the mean force magnitude, that the
/// GPU backend (single precision fields) represents. Below it the oscillation is not a flow feature the backends share.
/// The CPU solver is the reference the GPU result is checked against, so this one floor serves both.
pub const FORCE_RESOLUTION: f64 = f32::EPSILON as f64;

/// The largest false-alarm probability of a line: ½ erfc(5/√2), a normal deviate beyond five standard deviations.
pub const SIGNIFICANCE: f64 = 2.866_515_718_791_945e-7;

/// Most golden-section steps: the bracket starts within a third of the frequency and 0.618³⁶ / 3 < √ε.
const GOLDEN_STEPS: usize = 36;

/// A frequency read off a signal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Shedding {
    /// Hz, in the unit of 1 / `times`.
    pub frequency: f64,
    /// Whole periods in the window.
    pub periods: usize,
    /// The last whole periods: (end − periods / frequency, end).
    pub window: (f64, f64),
    /// The share of the lift's variance about its mean that the line holds, 0 to 1.
    pub power: f64,
}

/// Why a lift has no shedding frequency.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NotShedding {
    Unusable,
    FewPeriods,
    Edge,
    Noise,
    Unresolved,
}

impl NotShedding {
    /// One sentence for a reply.
    pub fn reason(&self) -> &'static str {
        match self {
            Self::Unusable => "the history is not usable: unequal lengths, a value that is not finite, or samples not evenly spaced",
            Self::FewPeriods => "fewer than three whole periods: the window is too short, or the lift's strongest variation is a drift across it",
            Self::Edge => {
                "the lift's spectrum is still rising at the highest frequency searched (the acoustic limit or the Nyquist frequency): no line below it"
            }
            Self::Noise => "no frequency stands out of the lift's noise at five standard deviations",
            Self::Unresolved => "the oscillation is below single precision's resolution of the force",
        }
    }
}

/// The lowest frequency an acoustic mode of a domain inside the bounding box of `points` can have: the quarter wave
/// along the box's diagonal d, sound_speed / (4 d). NaN without points, for a zero diagonal or a sound speed not above zero.
pub fn acoustic_limit(points: &[[f64; 3]], sound_speed: f64) -> f64 {
    let Some((first, rest)) = points.split_first() else {
        return f64::NAN;
    };
    let (mut lo, mut hi) = (*first, *first);
    for p in rest {
        for ((l, h), c) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
            *l = l.min(*c);
            *h = h.max(*c);
        }
    }
    let diagonal = sqrt(lo.iter().zip(&hi).map(|(l, h)| (h - l) * (h - l)).sum::<f64>());
    if diagonal > 0.0 && sound_speed > 0.0 { sound_speed / (4.0 * diagonal) } else { f64::NAN }
}

/// The frequency of the lift's strongest line below `limit` (Hz, in the unit of 1 / `times`), from the samples with
/// `t >= from`. `total` is the force magnitude at each time (the same length); `limit` is the highest frequency
/// searched (`f64::INFINITY` searches up to the Nyquist frequency).
///
/// The line is the one whose sinusoid explains the largest share of the mean-removed lift's variance, searched on the
/// Fourier frequencies below the Nyquist frequency (Shannon 1949, Proc. IRE 37:10–21) and `limit`, then refined by a
/// golden-section search. It is reported only when five refusals (see [`NotShedding`]) do not apply, in this order: the
/// history is unusable; it spans fewer than [`MIN_PERIODS`] whole periods; the spectrum still rises at the highest
/// frequency searched; the line fails Fisher's test (1929, Proc. R. Soc. A 125:54–59) at [`SIGNIFICANCE`]; its amplitude
/// is below [`FORCE_RESOLUTION`] of the mean force magnitude.
pub fn shedding(times: &[f64], lift: &[f64], total: &[f64], from: f64, limit: f64) -> Result<Shedding, NotShedding> {
    if times.len() != lift.len() || total.len() != times.len() || from.is_nan() {
        return Err(NotShedding::Unusable);
    }
    let (mut t, mut y, mut m) = (Vec::new(), Vec::new(), Vec::new());
    for ((&ti, &yi), &mi) in times.iter().zip(lift).zip(total).filter(|((t, _), _)| **t >= from) {
        if !(ti.is_finite() && yi.is_finite() && mi.is_finite()) {
            return Err(NotShedding::Unusable);
        }
        t.push(ti);
        y.push(yi);
        m.push(mi.abs());
    }
    let n = t.len();
    let (Some(&t_first), Some(&t_last)) = (t.first(), t.last()) else {
        return Err(NotShedding::FewPeriods);
    };
    if n < 2 {
        return Err(NotShedding::FewPeriods);
    }
    let span = t_last - t_first;
    if span.is_nan() || span <= 0.0 || limit.is_nan() || limit <= 0.0 {
        return Err(NotShedding::Unusable);
    }
    let dt = span / (n - 1) as f64;
    if t.iter().enumerate().any(|(i, &ti)| (ti - t_first - i as f64 * dt).abs() >= dt / 2.0) {
        return Err(NotShedding::Unusable);
    }

    // The bins k/record below the Nyquist frequency and below the limit: k < limit · record.
    let record = n as f64 * dt;
    let mut k_max = (n - 1) / 2;
    let below_limit = limit * record;
    if below_limit.is_finite() {
        k_max = k_max.min((ceil(below_limit) - 1.0).max(0.0) as usize);
    }
    if k_max < MIN_PERIODS + 1 {
        return Err(NotShedding::FewPeriods);
    }

    let mean = y.iter().sum::<f64>() / n as f64;
    let yy: f64 = y.iter().map(|v| (v - mean) * (v - mean)).sum();
    if yy.is_nan() || yy <= 0.0 {
        return Err(NotShedding::Noise);
    }
    let centred: Vec<f64> = y.iter().map(|v| v - mean).collect();
    let (re, im) = dft(&centred);
    let mut k_star = 1;
    let mut p_star = f64::NEG_INFINITY;
    for (k, (r, i)) in re.iter().zip(&im).enumerate().take(k_max + 1).skip(1) {
        let p = 2.0 * (r * r + i * i) / (n as f64 * yy);
        if p > p_star {
            k_star = k;
            p_star = p;
        }
    }
    if k_star < MIN_PERIODS {
        return Err(NotShedding::FewPeriods);
    }
    if k_star == k_max {
        return Err(NotShedding::Edge);
    }
    // Fisher's test: the union bound over the k_max frequencies searched of the one-frequency false-alarm probability.
    let significant = p_star >= 1.0 || log(k_max as f64) + 0.5 * (n as f64 - 3.0) * log1p(-p_star) <= log(SIGNIFICANCE);
    if !significant {
        return Err(NotShedding::Noise);
    }

    let power_at = |f: f64| fit(&t, &y, f).0;
    let g = (3.0 - sqrt(5.0)) / 2.0;
    let mut lo = (k_star - 1) as f64 / record;
    let mut hi = (k_star + 1) as f64 / record;
    let mut x1 = lo + g * (hi - lo);
    let mut x2 = hi - g * (hi - lo);
    let mut p1 = power_at(x1);
    let mut p2 = power_at(x2);
    let sqrt_eps = sqrt(f64::EPSILON);
    for _ in 0..GOLDEN_STEPS {
        if hi - lo <= sqrt_eps * (lo + hi) {
            break;
        }
        if p1 < p2 {
            lo = x1;
            x1 = x2;
            p1 = p2;
            x2 = hi - g * (hi - lo);
            p2 = power_at(x2);
        } else {
            hi = x2;
            x2 = x1;
            p2 = p1;
            x1 = lo + g * (hi - lo);
            p1 = power_at(x1);
        }
    }
    let f = (lo + hi) / 2.0;
    let (power, amplitude) = fit(&t, &y, f);
    let periods = floor(span * f) as usize;
    if periods < MIN_PERIODS {
        return Err(NotShedding::FewPeriods);
    }
    let magnitude = m.iter().sum::<f64>() / n as f64;
    if amplitude.is_nan() || amplitude <= FORCE_RESOLUTION * magnitude {
        return Err(NotShedding::Unresolved);
    }
    Ok(Shedding { frequency: f, periods, window: (t_last - periods as f64 / f, t_last), power })
}

/// In-place radix-2 transform of `re`, `im` (length a power of two) with the twiddles `tw` (cos, −sin of 2πj/len,
/// j < len/2); `inverse` conjugates them (unscaled).
fn fft(re: &mut [f64], im: &mut [f64], tw: &[(f64, f64)], inverse: bool) {
    let n = re.len();
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            re.swap(i, j);
            im.swap(i, j);
        }
    }
    let mut len = 2;
    while len <= n {
        let half = len / 2;
        let stride = n / len;
        for (rc, ic) in re.chunks_exact_mut(len).zip(im.chunks_exact_mut(len)) {
            let (r0, r1) = rc.split_at_mut(half);
            let (i0, i1) = ic.split_at_mut(half);
            let pairs = r0.iter_mut().zip(r1.iter_mut()).zip(i0.iter_mut().zip(i1.iter_mut()));
            for (((a_r, b_r), (a_i, b_i)), &(wr, wi)) in pairs.zip(tw.iter().step_by(stride)) {
                let wi = if inverse { -wi } else { wi };
                let (vr, vi) = (*b_r * wr - *b_i * wi, *b_r * wi + *b_i * wr);
                let (ur, ui) = (*a_r, *a_i);
                *a_r = ur + vr;
                *a_i = ui + vi;
                *b_r = ur - vr;
                *b_i = ui - vi;
            }
        }
        len <<= 1;
    }
}

/// X_k = Σ x_n e^(−2πi k n / N) for any N (Bluestein 1970, IEEE Trans. Audio Electroacoust. 18:451–455).
fn dft(x: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let n = x.len();
    if n == 0 {
        return (Vec::new(), Vec::new());
    }
    let p = (2 * n - 1).next_power_of_two();
    let n64 = n as u64;
    let chirp: Vec<(f64, f64)> = (0..n64)
        .map(|k| {
            let theta = PI * ((k * k) % (2 * n64)) as f64 / n as f64;
            (cos(theta), -sin(theta))
        })
        .collect();
    let mut ar = vec![0.0; p];
    let mut ai = vec![0.0; p];
    for ((r, i), (&xk, &(wr, wi))) in ar.iter_mut().zip(ai.iter_mut()).zip(x.iter().zip(&chirp)) {
        *r = xk * wr;
        *i = xk * wi;
    }
    let mut br = vec![0.0; p];
    let mut bi = vec![0.0; p];
    for (k, &(wr, wi)) in chirp.iter().enumerate() {
        if let (Some(r), Some(i)) = (br.get_mut(k), bi.get_mut(k)) {
            *r = wr;
            *i = -wi;
        }
        if let (true, Some(r), Some(i)) = (k > 0, br.get_mut(p - k), bi.get_mut(p - k)) {
            *r = wr;
            *i = -wi;
        }
    }
    let tw: Vec<(f64, f64)> = (0..p / 2)
        .map(|j| {
            let angle = 2.0 * PI * j as f64 / p as f64;
            (cos(angle), -sin(angle))
        })
        .collect();
    fft(&mut ar, &mut ai, &tw, false);
    fft(&mut br, &mut bi, &tw, false);
    for ((r, i), (&cr, &ci)) in ar.iter_mut().zip(ai.iter_mut()).zip(br.iter().zip(bi.iter())) {
        let (xr, xi) = (*r, *i);
        *r = xr * cr - xi * ci;
        *i = xr * ci + xi * cr;
    }
    fft(&mut ar, &mut ai, &tw, true);
    let pf = p as f64;
    let mut re = Vec::with_capacity(n);
    let mut im = Vec::with_capacity(n);
    for (&(wr, wi), (&cr, &ci)) in chirp.iter().zip(ar.iter().zip(ai.iter())) {
        re.push((wr * cr - wi * ci) / pf);
        im.push((wr * ci + wi * cr) / pf);
    }
    (re, im)
}

/// The least-squares fit of a mean and a sinusoid at `f`: (the share of the variance it explains, its amplitude).
fn fit(t: &[f64], y: &[f64], f: f64) -> (f64, f64) {
    let Some(&t0) = t.first() else {
        return (0.0, 0.0);
    };
    let n = t.len() as f64;
    let ym = y.iter().sum::<f64>() / n;
    let (mut c_sum, mut s_sum, mut yy, mut yc, mut ys, mut cc, mut ss, mut cs) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    for (&ti, &yi) in t.iter().zip(y) {
        let phi = 2.0 * PI * f * (ti - t0);
        let (c, s) = (cos(phi), sin(phi));
        let d = yi - ym;
        c_sum += c;
        s_sum += s;
        yy += d * d;
        yc += d * c;
        ys += d * s;
        cc += c * c;
        ss += s * s;
        cs += c * s;
    }
    let (c_mean, s_mean) = (c_sum / n, s_sum / n);
    let (yy, yc, ys) = (yy / n, yc / n, ys / n);
    let cc = cc / n - c_mean * c_mean;
    let ss = ss / n - s_mean * s_mean;
    let cs = cs / n - c_mean * s_mean;
    let d = cc * ss - cs * cs;
    if !(d > 0.0 && yy > 0.0) {
        return (0.0, 0.0);
    }
    let p = (ss * yc * yc + cc * ys * ys - 2.0 * cs * yc * ys) / (yy * d);
    let a = (yc * ss - ys * cs) / d;
    let b = (ys * cc - yc * cs) / d;
    (p, sqrt(a * a + b * b))
}

#[cfg(test)]
mod tests {
    use super::*;
    const INF: f64 = f64::INFINITY;

    /// A sine of `f` sampled `per_period` times per period over `duration`, from t = 0.
    fn signal(f: f64, duration: f64, per_period: f64, make: impl Fn(f64) -> f64) -> (Vec<f64>, Vec<f64>) {
        let n = (duration * f * per_period) as usize;
        let t: Vec<f64> = (0..=n).map(|i| i as f64 / (f * per_period)).collect();
        let v = t.iter().map(|&t| make(t)).collect();
        (t, v)
    }

    /// A drag of one at every sample: the force magnitude the resolution floor is taken against.
    fn ones(t: &[f64]) -> Vec<f64> {
        vec![1.0; t.len()]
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

    /// The cylinder-like lift set: a shedding of 0.165 U/D growing in over 40 D/U, with two acoustic lines.
    /// Returns (times, shedding part, acoustic part).
    fn cylinder_set() -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let fs = 50.0;
        let t: Vec<f64> = (0..=6400).map(|k| 21.6 + k as f64 / fs).collect();
        let env = |t: f64| 0.35 / (1.0 + (-(t - 50.0) / 5.0).exp());
        let shed = t.iter().map(|&t| env(t) * (2.0 * PI * 0.165 * t).sin()).collect();
        let ac = t.iter().map(|&t| 0.0126 * (2.0 * PI * 1.3176 * t + 1.0).sin() + 0.0035 * (2.0 * PI * 3.773 * t + 2.0).sin()).collect();
        (t, shed, ac)
    }

    /// The acoustic limit of the sample's box: 60 × 40 × 0.1 D at c = 100 U.
    fn sample_limit() -> f64 {
        acoustic_limit(&[[0.0; 3], [60.0, 40.0, 0.1]], 100.0)
    }

    /// A sine with a mean offset gives its frequency, the 7 whole periods of its window and the window's ends.
    #[test]
    fn a_sine_with_an_offset_gives_its_frequency() {
        let located = 2.0 * f64::EPSILON.sqrt();
        let f = 0.37;
        let w = 2.0 * PI * f;
        let (t, v) = signal(f, 7.3 / f, 2000.0, |t| 0.8 + 1.3 * (w * t + 5.65).sin());
        let s = shedding(&t, &v, &ones(&t), 0.0, INF).unwrap();
        assert_eq!(s.periods, 7);
        assert!((s.frequency / f - 1.0).abs() < located, "{}", s.frequency);
        assert!(s.power > 1.0 - 1e-9, "{}", s.power);
        assert_eq!(s.window.1, *t.last().unwrap());
        assert!((s.window.1 - s.window.0 - 7.0 / s.frequency).abs() < 1e-12);
    }

    /// A small second harmonic leaves the fundamental's frequency.
    #[test]
    fn a_second_harmonic_keeps_the_fundamental() {
        let f = 0.2;
        let w = 2.0 * PI * f;
        let (t, v) = signal(f, 10.0 / f, 2000.0, |t| (w * t).sin() + 0.1 * (2.0 * w * t + 1.0).sin());
        let s = shedding(&t, &v, &ones(&t), 0.0, INF).unwrap();
        assert!((s.frequency / f - 1.0).abs() < 1e-3, "{}", s.frequency);
    }

    /// Fewer than three whole periods, a window that starts too late, a NaN, unequal lengths and a limit that is not
    /// above zero are refused with their reasons.
    #[test]
    fn too_short_or_not_usable_is_refused() {
        let f = 1.0;
        let w = 2.0 * PI * f;
        let (t, v) = signal(f, 2.4, 500.0, |t| (w * t).sin());
        assert_eq!(shedding(&t, &v, &ones(&t), 0.0, INF), Err(NotShedding::FewPeriods));
        let (t, mut v) = signal(f, 9.0, 500.0, |t| (w * t).sin());
        assert!(shedding(&t, &v, &ones(&t), 0.0, INF).is_ok());
        assert_eq!(shedding(&t, &v, &ones(&t), 6.5, INF), Err(NotShedding::FewPeriods));
        v[10] = f64::NAN;
        assert_eq!(shedding(&t, &v, &ones(&t), 0.0, INF), Err(NotShedding::Unusable));
        assert_eq!(shedding(&t, &v[1..], &ones(&t[1..]), 0.0, INF), Err(NotShedding::Unusable));
        let (t, v) = signal(f, 9.0, 500.0, |t| (w * t).sin());
        assert_eq!(shedding(&t, &v, &ones(&t), 0.0, f64::NAN), Err(NotShedding::Unusable));
        assert_eq!(shedding(&t, &v, &ones(&t), 0.0, 0.0), Err(NotShedding::Unusable));
    }

    /// A sample that is not nearer its own grid time than half an interval makes the history unusable.
    #[test]
    fn uneven_samples_are_refused() {
        let (mut t, v) = signal(1.0, 9.0, 500.0, |t| (2.0 * PI * t).sin());
        let dt = t[1] - t[0];
        t[100] += 0.6 * dt;
        assert_eq!(shedding(&t, &v, &ones(&t), 0.0, INF), Err(NotShedding::Unusable));
    }

    /// A sine of amplitude 1e-9 on a drag of one (below single precision's resolution of the force) is unresolved.
    #[test]
    fn a_sine_below_single_precision_resolution_is_unresolved() {
        let f = 0.2;
        let w = 2.0 * PI * f;
        let (t, v) = signal(f, 30.0, 500.0, |t| 1e-9 * (w * t).sin());
        assert_eq!(shedding(&t, &v, &ones(&t), 0.0, INF), Err(NotShedding::Unresolved));
        let (t, v) = signal(f, 30.0, 500.0, |t| 1e-3 * (w * t).sin());
        assert!(shedding(&t, &v, &ones(&t), 0.0, INF).is_ok(), "an amplitude of 1e-3 resolves");
    }

    /// Noise of ±1e-12 (below the resolution floor) and of ±1e-3 (above it) is refused at 30000 samples.
    #[test]
    fn noise_is_not_shedding() {
        let n = 30_000;
        let t: Vec<f64> = (0..n).map(|k| k as f64 / 1000.0).collect();
        assert_eq!(shedding(&t, &noise(n, 1e-12), &ones(&t), 0.0, INF), Err(NotShedding::Noise));
        assert_eq!(shedding(&t, &noise(n, 1e-3), &ones(&t), 0.0, INF), Err(NotShedding::Noise));
    }

    /// A line of amplitude 0.05 in unit-amplitude noise at 30000 samples is found at 7 Hz; one of 0.01 is noise.
    #[test]
    fn a_line_in_noise_is_found_when_it_is_significant() {
        let n = 30_000;
        let t: Vec<f64> = (0..n).map(|k| k as f64 / 1000.0).collect();
        let z = noise(n, 1.0);
        let strong: Vec<f64> = t.iter().zip(&z).map(|(&t, &z)| 0.05 * (2.0 * PI * 7.0 * t).sin() + z).collect();
        let s = shedding(&t, &strong, &ones(&t), 0.0, INF).unwrap();
        assert!((s.frequency / 7.0 - 1.0).abs() < 1e-3, "{}", s.frequency);
        let weak: Vec<f64> = t.iter().zip(&z).map(|(&t, &z)| 0.01 * (2.0 * PI * 7.0 * t).sin() + z).collect();
        assert_eq!(shedding(&t, &weak, &ones(&t), 0.0, INF), Err(NotShedding::Noise));
    }

    /// A sine at the Nyquist frequency is not shedding; one sample more makes it Edge (the spectrum rises to the last bin).
    #[test]
    fn a_signal_at_the_nyquist_frequency_is_not_shedding() {
        let v: Vec<f64> = (0..200).map(|k| if k % 2 == 0 { 1.0 } else { -1.0 }).collect();
        let t: Vec<f64> = (0..200).map(|k| k as f64).collect();
        assert!(shedding(&t, &v, &ones(&t), 0.0, INF).is_err());
        let t: Vec<f64> = (0..201).map(|k| k as f64).collect();
        let v: Vec<f64> = (0..201).map(|k| if k % 2 == 0 { 1.0 } else { -1.0 }).collect();
        assert_eq!(shedding(&t, &v, &ones(&t), 0.0, INF), Err(NotShedding::Edge));
    }

    /// A sine 2.5 samples per period, just below the Nyquist frequency, is resolved to its frequency and 159 periods.
    #[test]
    fn a_sine_just_below_the_nyquist_frequency_is_resolved() {
        let located = 2.0 * f64::EPSILON.sqrt();
        let t: Vec<f64> = (0..400).map(|k| k as f64).collect();
        let v: Vec<f64> = t.iter().map(|&k| (2.0 * PI * k / 2.5 + 0.3).sin()).collect();
        let s = shedding(&t, &v, &ones(&t), 0.0, INF).unwrap();
        assert!((s.frequency / 0.4 - 1.0).abs() < located, "{}", s.frequency);
        assert_eq!(s.periods, 159);
    }

    /// A sine whose amplitude grows tenfold over the window (a start-up onset) keeps its frequency and sheds.
    #[test]
    fn a_growing_onset_still_sheds() {
        let f = 0.2;
        let w = 2.0 * PI * f;
        let (t, v) = signal(f, 30.0, 500.0, |t| (1.0 + 9.0 * t / 30.0) * (w * t).sin());
        let s = shedding(&t, &v, &ones(&t), 0.0, INF).unwrap();
        assert!((s.frequency / f - 1.0).abs() < 5e-3, "{}", s.frequency);
        assert_eq!(s.periods, 6);
    }

    /// The shedding of 0.165 U/D is the strongest line of a lift that carries two acoustic lines, and sheds over 21 periods.
    #[test]
    fn acoustic_lines_on_a_cylinder_like_lift_leave_the_shedding_frequency() {
        let (t, shed, ac) = cylinder_set();
        let lift: Vec<f64> = shed.iter().zip(&ac).map(|(s, a)| s + a).collect();
        let s = shedding(&t, &lift, &vec![1.3; t.len()], 0.0, sample_limit()).unwrap();
        assert_eq!(s.periods, 21);
        assert!((s.frequency / 0.165 - 1.0).abs() < 1e-3, "{}", s.frequency);
    }

    /// An acoustic-only lift is refused as Edge below the acoustic limit and found at its line without it.
    #[test]
    fn an_acoustic_only_lift_is_not_shedding() {
        let (t, _, ac) = cylinder_set();
        assert_eq!(shedding(&t, &ac, &vec![1.3; t.len()], 0.0, sample_limit()), Err(NotShedding::Edge));
        let s = shedding(&t, &ac, &vec![1.3; t.len()], 0.0, INF).unwrap();
        assert!((s.frequency / 1.3176 - 1.0).abs() < 1e-5, "{}", s.frequency);
    }

    /// Weak shedding under a stronger acoustic line is still the strongest line below the limit.
    #[test]
    fn weak_shedding_under_a_stronger_acoustic_line_is_found() {
        let (t, _, ac) = cylinder_set();
        let lift: Vec<f64> = t.iter().zip(&ac).map(|(&t, a)| 0.01 * (2.0 * PI * 0.165 * t).sin() + a).collect();
        let s = shedding(&t, &lift, &vec![1.3; t.len()], 0.0, sample_limit()).unwrap();
        assert_eq!(s.periods, 21);
        assert!((s.frequency / 0.165 - 1.0).abs() < 1e-3, "{}", s.frequency);
    }

    /// A decaying transient, a linear drift and a constant are not shedding: the transient and the drift have too few
    /// periods, the constant has no variance.
    #[test]
    fn a_drift_is_not_shedding() {
        let (t, _, _) = cylinder_set();
        let total = vec![1.3; t.len()];
        let decay: Vec<f64> = t.iter().map(|&t| 0.05 * (-(t - 21.6) / 10.0).exp()).collect();
        let drift: Vec<f64> = t.iter().map(|&t| 1e-3 * t).collect();
        let constant = vec![0.25; t.len()];
        assert_eq!(shedding(&t, &decay, &total, 0.0, sample_limit()), Err(NotShedding::FewPeriods));
        assert_eq!(shedding(&t, &drift, &total, 0.0, sample_limit()), Err(NotShedding::FewPeriods));
        assert_eq!(shedding(&t, &constant, &total, 0.0, sample_limit()), Err(NotShedding::Noise));
    }

    /// The transform is the direct sum: every output is within 4 N ε Σ|x| of Σ x_m e^(−2πi k m / N).
    #[test]
    fn the_transform_is_the_direct_sum() {
        for n in [37usize, 64] {
            let x: Vec<f64> = (0..n).map(|m| (0.3 * m as f64).sin() + 0.1 * m as f64).collect();
            let (re, im) = dft(&x);
            let bound = 4.0 * n as f64 * f64::EPSILON * x.iter().map(|v| v.abs()).sum::<f64>();
            for k in 0..n {
                let (mut sr, mut si) = (0.0, 0.0);
                for (m, &xm) in x.iter().enumerate() {
                    let a = -2.0 * PI * (k * m % n) as f64 / n as f64;
                    sr += xm * a.cos();
                    si += xm * a.sin();
                }
                let err = ((re[k] - sr).powi(2) + (im[k] - si).powi(2)).sqrt();
                assert!(err <= bound, "n {n} k {k}: {err} > {bound}");
            }
        }
    }

    /// The acoustic limit is the quarter wave of the box's diagonal, and NaN without a diagonal.
    #[test]
    fn the_acoustic_limit_is_the_quarter_wave_of_the_diagonal() {
        assert_eq!(acoustic_limit(&[[0.0, 0.0, 0.0], [3.0, 4.0, 12.0], [1.0, 1.0, 1.0]], 52.0), 1.0);
        assert!(acoustic_limit(&[], 52.0).is_nan());
        assert!(acoustic_limit(&[[1.0, 2.0, 3.0]], 52.0).is_nan());
    }
}
