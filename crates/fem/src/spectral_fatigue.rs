//! Fatigue damage of a stationary random stress from its power spectral density, by the
//! narrow-band approximation.
//!
//! The stress is one signed component at a point: zero-mean, stationary and Gaussian, with the
//! one-sided spectrum S(f) in stress² per hertz. Its spectral moments m_k = ∫ f^k S(f) df
//! ([`moments`]) give
//! - the RMS stress √m₀;
//! - the rate of positive zero crossings ν₀ = √(m₂/m₀) and of peaks ν_p = √(m₄/m₂), per second:
//!   S. O. Rice, *Mathematical analysis of random noise*, Bell Syst. Tech. J. 23 (1944) 282–332
//!   and 24 (1945) 46–156. The moments are in hertz, so no factor of 2π enters;
//! - the irregularity factor γ = ν₀/ν_p = m₂/√(m₀ m₄), from 0 to 1: D. E. Cartwright,
//!   M. S. Longuet-Higgins, *The statistical distribution of the maxima of a random function*,
//!   Proc. R. Soc. Lond. A 237 (1956) 212–232. At γ = 1 every crossing has one peak.
//!
//! In the narrow-band limit γ → 1 each positive crossing is one fully reversed cycle whose
//! amplitude has the Rayleigh density (a/m₀) exp(−a²/2m₀) (J. W. Miles, *On structural fatigue
//! under random loading*, J. Aeronaut. Sci. 21 (1954) 753–762), and the Palmgren–Miner damage of
//! a cycle is the mean of 1/N(a) over it. With u = a²/2m₀ that is ∫ e^(−u) / N(√(2 m₀ u)) du. The
//! S-N curve is a power law 1/N = (a/A)^m / N_A piece by piece, so each piece is an incomplete
//! gamma function of order 1 + m/2 ([`damage`]); for Basquin's relation without an endurance limit
//! it is the closed form 2 (√(2 m₀)/σ_f′)^m Γ(1 + m/2), m = −1/b.
//!
//! For a broad-band stress the narrow-band damage is conservative against rainflow counting
//! (I. Rychlik, *On the "narrow-band" approximation for expected fatigue damage*, Probabilistic
//! Engineering Mechanics 8 (1993) 1–4), by an amount it does not tell. How low a γ is still
//! narrow is the caller's to state.

use fieldcraft_model::{Fatigue, SnCurve};

use crate::fatigue::log_ratio;
use crate::{Error, Result};

/// The most points of a spectrum.
pub const MAX_POINTS: usize = 10_000;
/// Cap on the terms of an incomplete gamma function: about 10 √p are needed at order p.
const MAX_TERMS: usize = 100_000;
/// The steepest S-N slope m = −1/b taken, which keeps the terms needed far below [`MAX_TERMS`].
const MAX_SLOPE: f64 = 1.0e6; // unit-factors: a cap on a dimensionless slope

/// How the spectral density runs between two points of a table.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Interpolation {
    /// A power law (a straight line on log-log axes); linear on a segment that touches zero.
    LogLog,
    Linear,
}

/// The spectral moments m_k = ∫ f^k S(f) df of a spectrum.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Moments {
    pub m0: f64,
    pub m1: f64,
    pub m2: f64,
    pub m4: f64,
}

impl Moments {
    /// The RMS stress √m₀.
    pub fn rms(&self) -> f64 {
        self.m0.sqrt()
    }

    /// Positive zero crossings per unit time, √(m₂/m₀).
    pub fn crossing_rate(&self) -> f64 {
        (self.m2 / self.m0).sqrt()
    }

    /// Peaks per unit time, √(m₄/m₂).
    pub fn peak_rate(&self) -> f64 {
        (self.m4 / self.m2).sqrt()
    }

    /// The irregularity factor γ = m₂/√(m₀ m₄), at most 1 (Cauchy–Schwarz; the bound holds
    /// rounding to it).
    pub fn irregularity(&self) -> f64 {
        (self.crossing_rate() / self.peak_rate()).min(1.0)
    }
}

/// (e^x − 1)/x, 1 at 0.
fn expm1_ratio(x: f64) -> f64 {
    if x == 0.0 { 1.0 } else { libm::expm1(x) / x }
}

/// ln((e^x − 1)/x) for any x, without overflow for large |x| (where (e^x − 1)/x itself would).
fn ln_expm1_ratio(x: f64) -> f64 {
    if x > 1.0 {
        x + libm::log(-libm::expm1(-x)) - libm::log(x)
    } else if x < -1.0 {
        libm::log(-libm::expm1(x)) - libm::log(-x)
    } else {
        libm::log(expm1_ratio(x))
    }
}

/// f^k for the small whole orders of the moments.
fn power(f: f64, k: u8) -> f64 {
    (0..k).fold(1.0, |p, _| p * f)
}

/// ∫ f^k S(f) df over one segment, every term of it positive.
fn segment([f1, s1]: [f64; 2], [f2, s2]: [f64; 2], k: u8, interpolation: Interpolation) -> f64 {
    if interpolation == Interpolation::LogLog && f1 > 0.0 && s1 > 0.0 && s2 > 0.0 {
        // S = s1 (f/f1)^α: s1 f1^(k+1) ∫ e^((α+k+1) t) dt over t = ln(f/f1) from 0 to L.
        let length = log_ratio(f2, f1);
        // The logs of the densities, not their ratio: the ratio of two far-apart densities can overflow.
        let exponent = (libm::log(s2) - libm::log(s1)) + (f64::from(k) + 1.0) * length;
        // The factors are added in log space: f1^(k+1) and the growth term can each overflow or underflow on their own.
        let ln_term = libm::log(s1) + (f64::from(k) + 1.0) * libm::log(f1) + libm::log(length) + ln_expm1_ratio(exponent);
        return libm::exp(ln_term);
    }
    let peak = s1.max(s2);
    if peak == 0.0 {
        return 0.0;
    }
    // Three Gauss points integrate f^4 times a straight line (degree 5) exactly. The frequencies are taken as shares
    // of f2 and the densities of their peak, so the sum itself is of the order of one.
    let (start, from, to) = (f1 / f2, s1 / peak, s2 / peak);
    let at = |x: f64| {
        let t = 0.5 * (1.0 + x);
        power(start + (1.0 - start) * t, k) * (from * (1.0 - t) + to * t)
    };
    let x = 0.6f64.sqrt();
    let mean = (5.0 * at(-x) + 8.0 * at(0.0) + 5.0 * at(x)) / 18.0;
    scaled(mean, [peak, f2 - f1], f2, k)
}

/// `value` times both `factors` and f^k, a large factor onto a small product and a small one onto a large, so that no
/// product on the way leaves the range of a double unless the last one does.
fn scaled(value: f64, factors: [f64; 2], f: f64, k: u8) -> f64 {
    let mut left: std::collections::VecDeque<f64> = factors.into_iter().chain((0..k).map(|_| f)).collect();
    left.make_contiguous().sort_by(f64::total_cmp);
    let mut product = value;
    while let Some(next) = if product >= 1.0 { left.pop_front() } else { left.pop_back() } {
        product *= next;
    }
    product
}

/// The moments of a one-sided spectrum given as `[frequency, density]` points, frequencies rising
/// from 0 or more; the density is zero outside the table.
pub fn moments(spectrum: &[[f64; 2]], interpolation: Interpolation) -> Result<Moments> {
    if spectrum.len() < 2 || spectrum.len() > MAX_POINTS {
        return Err(Error::Invalid(format!("a stress spectrum needs 2 to {MAX_POINTS} points, got {}", spectrum.len())));
    }
    for (i, &[f, s]) in spectrum.iter().enumerate() {
        if !(f >= 0.0 && f.is_finite() && s >= 0.0 && s.is_finite()) {
            return Err(Error::Invalid(format!(
                "spectrum point {}: the frequency and the density must be finite numbers of at least 0, got {f} and {s}",
                i + 1
            )));
        }
    }
    let mut out = [0.0; 4];
    for (i, w) in spectrum.windows(2).enumerate() {
        let [a, b] = w else { continue };
        if !(b[0] > a[0]) {
            return Err(Error::Invalid(format!("spectrum point {}: the frequencies must rise, got {} after {}", i + 2, b[0], a[0])));
        }
        for (m, k) in out.iter_mut().zip([0, 1, 2, 4]) {
            *m += segment(*a, *b, k, interpolation);
        }
    }
    let [m0, m1, m2, m4] = out;
    if !out.iter().all(|m| *m > 0.0 && m.is_finite()) {
        return Err(Error::Invalid("the spectrum holds no stress, or its moments are out of range".into()));
    }
    Ok(Moments { m0, m1, m2, m4 })
}

/// ln γ(p, x), the lower incomplete gamma function, by its series (M. Abramowitz, I. A. Stegun,
/// *Handbook of Mathematical Functions*, NBS, 1964, 6.5.29); for x ≤ p + 1.
fn ln_lower_gamma(p: f64, x: f64) -> Result<f64> {
    if x <= 0.0 {
        return Ok(f64::NEG_INFINITY);
    }
    let mut term = 1.0 / p;
    let mut sum = term;
    for n in 1..=MAX_TERMS {
        term *= x / (p + n as f64);
        sum += term;
        if term <= sum * f64::EPSILON {
            return Ok(p * libm::log(x) - x + libm::log(sum));
        }
    }
    Err(Error::NotSupported(format!("the damage integral does not converge at the S-N slope {}", 2.0 * (p - 1.0))))
}

/// ln Γ(p, x), the upper incomplete gamma function, by its continued fraction (Abramowitz &
/// Stegun, 6.5.31, in its even form) with Lentz's method (W. J. Lentz, Appl. Opt. 15 (1976)
/// 668–671); for x > p + 1, where every denominator is positive.
fn ln_upper_gamma(p: f64, x: f64) -> Result<f64> {
    if x == f64::INFINITY {
        return Ok(f64::NEG_INFINITY);
    }
    let mut b = x + 1.0 - p;
    let mut c = f64::INFINITY;
    let mut d = 1.0 / b;
    let mut h = d;
    for n in 1..=MAX_TERMS {
        let n = n as f64;
        let a = -n * (n - p);
        b += 2.0;
        d = 1.0 / (a * d + b);
        c = b + a / c;
        let step = c * d;
        h *= step;
        if (step - 1.0).abs() <= 2.0 * f64::EPSILON {
            return Ok(p * libm::log(x) - x + libm::log(h));
        }
    }
    Err(Error::NotSupported(format!("the damage integral does not converge at the S-N slope {}", 2.0 * (p - 1.0))))
}

/// Part of an S-N curve: 1/N = (a/amplitude)^slope / cycles for amplitudes a from `low` to `high`.
struct Piece {
    low: f64,
    high: f64,
    amplitude: f64,
    cycles: f64,
    slope: f64,
    /// Beyond a tabulated curve's points: an extended end segment.
    extended: bool,
}

/// The curve in pieces, cut at the endurance limit.
fn pieces(f: &Fatigue) -> Vec<Piece> {
    let mut out = Vec::new();
    match &f.curve {
        SnCurve::Basquin { coefficient, exponent } => {
            out.push(Piece { low: 0.0, high: f64::INFINITY, amplitude: *coefficient, cycles: 0.5, slope: -1.0 / exponent, extended: false });
        }
        SnCurve::Table { points } => {
            let last = points.len().saturating_sub(2);
            for (i, w) in points.windows(2).enumerate() {
                let [a, b] = w else { continue };
                // The same logarithms as `life` reads the curve with, so the two evaluators agree on the slope.
                let slope = log_ratio(b.cycles, a.cycles) / -log_ratio(b.amplitude, a.amplitude);
                let piece = |low: f64, high: f64, extended: bool| Piece { low, high, amplitude: a.amplitude, cycles: a.cycles, slope, extended };
                if i == 0 {
                    out.push(piece(a.amplitude, f64::INFINITY, true));
                }
                out.push(piece(b.amplitude, a.amplitude, false));
                if i == last {
                    out.push(piece(0.0, b.amplitude, true));
                }
            }
        }
    }
    if let Some(limit) = f.endurance_limit {
        out.retain_mut(|p| {
            p.low = p.low.max(limit);
            p.high > p.low
        });
    }
    out
}

/// The narrow-band damage of a random stress.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Damage {
    /// The expected Palmgren–Miner damage of one cycle.
    pub per_cycle: f64,
    /// How much of it, from 0 to 1, comes from amplitudes beyond a tabulated curve's points, read
    /// on its extended end segments (0 for Basquin's relation, and when there is no damage).
    pub extended_share: f64,
    /// The share of cycles whose amplitude is above the curve's short-life end ([`Fatigue::top`]),
    /// where the curve means nothing.
    pub beyond_curve: f64,
}

/// The expected damage per cycle of a narrow-band Gaussian stress of variance `m0`, on the S-N
/// curve `fatigue` (fully reversed amplitudes). Cycles at or below the endurance limit do none.
pub fn damage(fatigue: &Fatigue, m0: f64) -> Result<Damage> {
    fatigue.validate().map_err(|e| Error::Invalid(e.to_string()))?;
    if !(m0 > 0.0 && m0.is_finite()) {
        return Err(Error::Invalid(format!("the variance of the stress must be a positive number, got {m0}")));
    }
    // The amplitude at u = 1.
    // √m0 · √2, not √(2 m0): twice a variance above f64::MAX / 2 is infinite.
    let scale = m0.sqrt() * 2f64.sqrt();
    let u = |amplitude: f64| {
        let r = amplitude / scale;
        r * r
    };
    let (mut total, mut extended) = (0.0, 0.0);
    for piece in pieces(fatigue) {
        if !(piece.slope <= MAX_SLOPE) {
            return Err(Error::NotSupported(format!("an S-N curve as flat as a slope of {:e} (at most {MAX_SLOPE:e})", piece.slope)));
        }
        let order = 1.0 + 0.5 * piece.slope;
        let ln_front = piece.slope * log_ratio(scale, piece.amplitude) - libm::log(piece.cycles);
        let (low, high) = (u(piece.low), u(piece.high));
        // Each function is read on the side where it converges, and there keeps its digits.
        let turn = order + 1.0;
        let lower = |x: f64| ln_lower_gamma(order, x).map(|g| libm::exp(ln_front + g));
        let upper = |x: f64| ln_upper_gamma(order, x).map(|g| libm::exp(ln_front + g));
        let part = if high <= turn {
            lower(high)? - lower(low)?
        } else if low > turn {
            upper(low)? - upper(high)?
        } else {
            libm::exp(ln_front + libm::lgamma(order)) - lower(low)? - upper(high)?
        };
        // Out of range, the difference is not a number: refused, never taken for no damage.
        if !part.is_finite() {
            return Err(Error::Invalid("the damage is out of range: the stress is far beyond the S-N curve".into()));
        }
        let part = part.max(0.0);
        total += part;
        if piece.extended {
            extended += part;
        }
    }
    if !total.is_finite() {
        return Err(Error::Invalid("the damage is out of range: the stress is far beyond the S-N curve".into()));
    }
    let extended_share = if total > 0.0 { extended / total } else { 0.0 };
    Ok(Damage { per_cycle: total, extended_share, beyond_curve: libm::exp(-u(fatigue.top())) })
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::SnPoint;

    use super::*;
    use crate::fatigue::life;

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol * b.abs()
    }

    /// A flat band of variance `m0` and width `width` round `centre`.
    fn band(centre: f64, width: f64, m0: f64) -> Vec<[f64; 2]> {
        vec![[centre - 0.5 * width, m0 / width], [centre + 0.5 * width, m0 / width]]
    }

    fn basquin(exponent: f64) -> Fatigue {
        Fatigue { curve: SnCurve::Basquin { coefficient: 1e9, exponent }, endurance_limit: None }
    }

    /// A flat band has m_k = S (f2^(k+1) − f1^(k+1))/(k+1), and S = c f^α on log-log axes the same
    /// with α added, its logarithm at α + k + 1 = 0 included.
    #[test]
    fn moments_match_their_integrals() {
        let flat = |k: i32| 3.0 * (7f64.powi(k + 1) - 2f64.powi(k + 1)) / f64::from(k + 1);
        for i in [Interpolation::LogLog, Interpolation::Linear] {
            let m = moments(&[[2.0, 3.0], [5.0, 3.0], [7.0, 3.0]], i).unwrap();
            for (got, k) in [(m.m0, 0), (m.m1, 1), (m.m2, 2), (m.m4, 4)] {
                assert!(close(got, flat(k), 1e-13), "{i:?} m{k}: {got}");
            }
        }
        // S = 12/f³ from 2 to 6: m2 = 12 ln 3.
        let m = moments(&[[2.0, 1.5], [6.0, 12.0 / 216.0]], Interpolation::LogLog).unwrap();
        assert!(close(m.m0, 6.0 * (0.25 - 1.0 / 36.0), 1e-13) && close(m.m1, 12.0 * (0.5 - 1.0 / 6.0), 1e-13), "{m:?}");
        assert!(close(m.m2, 12.0 * 3f64.ln(), 1e-13) && close(m.m4, 6.0 * 32.0, 1e-13), "{m:?}");
        // A straight ramp S = f from 0: a log-log table falls back to it where it touches zero.
        for i in [Interpolation::LogLog, Interpolation::Linear] {
            let m = moments(&[[0.0, 0.0], [2.0, 2.0]], i).unwrap();
            assert!(close(m.m0, 2.0, 1e-13) && close(m.m2, 4.0, 1e-13) && close(m.m4, 64.0 / 6.0, 1e-13), "{m:?}");
        }
        // Moments in range whose frequencies or densities alone are not, once raised or added up.
        for i in [Interpolation::LogLog, Interpolation::Linear] {
            let m = moments(&[[1e-85, 1e300], [2e-85, 1e300]], i).unwrap();
            assert!(close(m.m0, 1e215, 1e-12) && close(m.m4, 6.2e-125, 1e-12), "{i:?}: {m:?}");
            let m = moments(&[[0.49, 1e307], [1.0, 1e307]], i).unwrap();
            assert!(close(m.m0, 5.1e306, 1e-12), "{i:?}: {m:?}");
        }
    }

    /// 100 MPa² round 10 Hz and round 20 Hz: 1000 and 2000 positive crossings in 100 s. The same
    /// spectrum per rad/s has the same area, (2π)² the second moment, and √(m₂/m₀)/2π crossings.
    #[test]
    fn crossings_agree_in_hertz_and_in_radians() {
        let turn = std::f64::consts::TAU;
        for (centre, m2, crossings) in [(10.0, 1e16, 1000.0), (20.0, 4e16, 2000.0)] {
            let hertz = band(centre, 1e-3, 1e14);
            let radians: Vec<[f64; 2]> = hertz.iter().map(|[f, s]| [f * turn, s / turn]).collect();
            let (a, b) = (moments(&hertz, Interpolation::Linear).unwrap(), moments(&radians, Interpolation::Linear).unwrap());
            assert!(close(a.m0, 1e14, 1e-9) && close(a.m2, m2, 1e-7), "{a:?}");
            assert!(close(100.0 * a.crossing_rate(), crossings, 1e-8), "{a:?}");
            assert!(close(b.m0, a.m0, 1e-9) && close(b.m2, turn * turn * a.m2, 1e-9), "{b:?}");
            assert!(close(b.crossing_rate() / turn, a.crossing_rate(), 1e-9), "{b:?}");
            assert!(a.irregularity() <= 1.0 && a.irregularity() > 1.0 - 1e-7, "{a:?}");
        }
    }

    /// Moving a spectrum to twice the frequency, S₂(f) = S₁(f/2)/2, keeps m₀ and the damage of a
    /// cycle and doubles the rate; at a finite bandwidth too.
    #[test]
    fn twice_the_frequency_doubles_the_rate_and_not_the_damage_of_a_cycle() {
        let first = [[8.0, 0.0], [10.0, 4e13], [13.0, 1e13]];
        let second = first.map(|[f, s]| [2.0 * f, 0.5 * s]);
        for i in [Interpolation::LogLog, Interpolation::Linear] {
            let (a, b) = (moments(&first, i).unwrap(), moments(&second, i).unwrap());
            assert!(close(b.m0, a.m0, 1e-13) && close(b.m2, 4.0 * a.m2, 1e-13), "{a:?} {b:?}");
            assert!(close(b.crossing_rate(), 2.0 * a.crossing_rate(), 1e-13) && close(b.irregularity(), a.irregularity(), 1e-13));
            let f = basquin(-0.1);
            assert!(close(damage(&f, b.m0).unwrap().per_cycle, damage(&f, a.m0).unwrap().per_cycle, 1e-11));
        }
    }

    /// Ideal low-pass noise from 0 has γ = √5/3 (m_k ∝ 1/(k+1)): broad.
    #[test]
    fn low_pass_noise_is_broad() {
        let m = moments(&[[0.0, 1.0], [100.0, 1.0]], Interpolation::Linear).unwrap();
        assert!(close(m.irregularity(), 5f64.sqrt() / 3.0, 1e-13), "{m:?}");
    }

    /// Basquin with b = −0.1 (m = 10): 2 (√2 σ/σf′)^10 Γ(6), Γ(6) = 120.
    #[test]
    fn basquin_damage_is_its_closed_form() {
        for rms in [1e6, 1e7, 5e7, 2e8] {
            let d = damage(&basquin(-0.1), rms * rms).unwrap();
            assert!(close(d.per_cycle, 240.0 * 32.0 * (rms / 1e9f64).powi(10), 1e-11), "{rms}: {d:?}");
            assert_eq!(d.extended_share, 0.0);
            assert!(close(d.beyond_curve, (-0.5 * (1e9 / rms).powi(2)).exp(), 1e-9) || d.beyond_curve == 0.0, "{d:?}");
        }
    }

    /// With an endurance limit at u₀ = S_e²/2m₀ and m = 4 the rest is Γ(3, u₀) = e^(−u₀)(u₀² + 2u₀ + 2),
    /// on both sides of the turn between the series and the fraction.
    #[test]
    fn an_endurance_limit_leaves_the_upper_tail() {
        let rms = 1e8;
        for limit in [1e6, 1e8, 2.5e8, 2.9e8, 4e8, 9e8] {
            let f = Fatigue { endurance_limit: Some(limit), ..basquin(-0.25) };
            let u = 0.5 * (limit / rms) * (limit / rms);
            let theory = 2.0 * 4.0 * (rms / 1e9f64).powi(4) * (-u).exp() * (u * u + 2.0 * u + 2.0);
            let d = damage(&f, rms * rms).unwrap();
            assert!(close(d.per_cycle, theory, 1e-11), "{limit}: {} against {theory}", d.per_cycle);
        }
    }

    /// A table of points on Basquin's line is that line; a kinked one is the integral of the life
    /// [`life`] reads, summed by the midpoint rule.
    #[test]
    fn a_table_integrates_the_life_it_reads() {
        let on_line = |n: f64| SnPoint { cycles: n, amplitude: 1e9 * (2.0 * n).powf(-0.1) };
        let table = |points: Vec<SnPoint>, endurance_limit| Fatigue { curve: SnCurve::Table { points }, endurance_limit };
        let rms = 1e8;
        let line = damage(&table(vec![on_line(1e3), on_line(1e5), on_line(1e8)], None), rms * rms).unwrap();
        assert!(close(line.per_cycle, damage(&basquin(-0.1), rms * rms).unwrap().per_cycle, 1e-10), "{line:?}");
        assert!(line.extended_share > 0.0 && line.extended_share < 1.0, "{line:?}");

        let kinked = |limit| {
            let p = |cycles, amplitude| SnPoint { cycles, amplitude };
            table(vec![p(1e3, 5e8), p(1e5, 3e8), p(1e7, 1.8e8), p(1e8, 1.75e8)], limit)
        };
        for limit in [None, Some(1.6e8)] {
            let f = kinked(limit);
            let (steps, top) = (400_000, 60.0);
            let h = top / f64::from(steps);
            let sum: f64 = (0..steps)
                .map(|i| {
                    let u = (f64::from(i) + 0.5) * h;
                    h * (-u).exp() / life(&f, rms * (2.0 * u).sqrt()).cycles
                })
                .sum();
            let d = damage(&f, rms * rms).unwrap();
            assert!(close(d.per_cycle, sum, 1e-5), "{limit:?}: {} against {sum}", d.per_cycle);
        }
    }

    /// Stresses so far from the curve's points that their quotient is out of range. Both points on one power law of
    /// slope k = log₁₀2/100 per decade: √2σ over the first point's amplitude to the power k, times Γ(1 + k/2).
    #[test]
    fn a_stress_hundreds_of_decades_from_the_curve_keeps_its_damage() {
        let p = |cycles, amplitude| SnPoint { cycles, amplitude };
        for (points, m0, decades) in [
            (vec![p(1.0, 1e300), p(2.0, 1e200)], 1e-200, -400.0), // the quotient is 0
            (vec![p(1.0, 1e-180), p(2.0, 1e-280)], 1e300, 330.0), // and here infinite
        ] {
            let k = 0.01 * 2f64.log10();
            let theory = 2f64.powf(0.01 * (decades + 0.5 * 2f64.log10())) * libm::tgamma(1.0 + 0.5 * k);
            let d = damage(&Fatigue { curve: SnCurve::Table { points }, endurance_limit: None }, m0).unwrap();
            assert!(close(d.per_cycle, theory, 1e-11), "{m0:e}: {} against {theory}", d.per_cycle);
        }
    }

    #[test]
    fn hostile_spectra_and_curves_are_refused() {
        for bad in [
            vec![],
            vec![[1.0, 1.0]],
            vec![[1.0, 0.0], [2.0, 0.0]],
            vec![[2.0, 1.0], [1.0, 1.0]],
            vec![[1.0, 1.0], [1.0, 1.0]],
            vec![[-1.0, 1.0], [1.0, 1.0]],
            vec![[1.0, -1.0], [2.0, 1.0]],
            vec![[1.0, f64::NAN], [2.0, 1.0]],
            vec![[1.0, 1.0], [f64::INFINITY, 1.0]],
            vec![[1.0, 1.0], [1e200, 1.0]],
            vec![[1.0, 1.0]; MAX_POINTS + 1],
        ] {
            for i in [Interpolation::LogLog, Interpolation::Linear] {
                assert!(moments(&bad, i).is_err(), "{:?}", bad.get(..2));
            }
        }
        for m0 in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(damage(&basquin(-0.1), m0).is_err(), "{m0}");
        }
        assert!(damage(&basquin(-1e-9), 1e14).is_err());
        assert!(damage(&basquin(0.0), 1e14).is_err());
        // Far beyond the curve the integral overflows, with a limit to take off it as well.
        assert!(damage(&basquin(-0.001), 1e300).is_err());
        assert!(damage(&Fatigue { endurance_limit: Some(5e8), ..basquin(-1.1e-6) }, 1e15).is_err());
        // The flattest curve taken still converges.
        assert_eq!(damage(&basquin(-1.1e-6), 1e10).unwrap().per_cycle, 0.0);
    }
}
