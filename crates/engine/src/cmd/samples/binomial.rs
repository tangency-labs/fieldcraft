//! Exact (Clopper–Pearson) limits of a binomial proportion: C. J. Clopper and E. S. Pearson,
//! "The use of confidence or fiducial limits illustrated in the case of the binomial",
//! *Biometrika* 26(4):404–413, 1934.
//!
//! With k failures in n independent trials the one-sided upper limit p at confidence γ solves
//! P(X ≤ k | n, p) = 1 − γ, the lower one P(X ≥ k | n, p) = 1 − γ. Both tails are regularised
//! incomplete beta functions, P(X ≥ k) = I_p(k, n − k + 1) (NIST *Digital Library of Mathematical
//! Functions*, eq. 8.17.5), here by the continued fraction 8.17.22 with W. J. Lentz's algorithm
//! (*Applied Optics* 15(3):668–671, 1976) in the form of I. J. Thompson and A. R. Barnett (*J.
//! Comput. Phys.* 64:490–509, 1986), and solved for p by bisection.

/// The most terms of the continued fraction: it needs some multiple of √max(a, b) of them, and the
/// samples are capped far below what this allows.
const MAX_TERMS: u32 = 100_000;

/// The continued fraction 8.17.22 of I_x(a, b), for x below (a + 1) / (a + b + 2).
fn fraction(a: f64, b: f64, x: f64) -> Option<f64> {
    // Stands in for a zero denominator (Thompson and Barnett §2).
    let tiny = f64::MIN_POSITIVE / f64::EPSILON;
    let kept = |v: f64| if v.abs() < tiny { tiny } else { v };
    let mut c = 1.0;
    let mut d = 1.0 / kept(1.0 - (a + b) * x / (a + 1.0));
    let mut h = d;
    for m in 1..=MAX_TERMS {
        let m = f64::from(m);
        let even = m * (b - m) * x / ((a + 2.0 * m - 1.0) * (a + 2.0 * m));
        d = 1.0 / kept(1.0 + even * d);
        c = kept(1.0 + even / c);
        h *= d * c;
        let odd = -(a + m) * (a + b + m) * x / ((a + 2.0 * m) * (a + 2.0 * m + 1.0));
        d = 1.0 / kept(1.0 + odd * d);
        c = kept(1.0 + odd / c);
        let step = d * c;
        h *= step;
        if (step - 1.0).abs() <= 4.0 * f64::EPSILON {
            return Some(h);
        }
    }
    None
}

/// The regularised incomplete beta function I_x(a, b), a and b positive.
fn incomplete_beta(a: f64, b: f64, x: f64) -> Option<f64> {
    if x <= 0.0 {
        return Some(0.0);
    }
    if x >= 1.0 {
        return Some(1.0);
    }
    let front = libm::exp(libm::lgamma(a + b) - libm::lgamma(a) - libm::lgamma(b) + a * libm::log(x) + b * libm::log1p(-x));
    if x < (a + 1.0) / (a + b + 2.0) { Some(front * fraction(a, b, x)? / a) } else { Some(1.0 - front * fraction(b, a, 1.0 - x)? / b) }
}

/// The halvings that reach neighbouring numbers for any limit down to the smallest positive one:
/// about 1074 for the exponent of 2^-1074 and 53 for the precision of each.
const BISECTIONS: usize = 1200;

/// The p where I_p(a, b) = `level` (`tail` is 1 − level, computed without rounding), by bisection
/// down to neighbouring numbers. Near one, the lower tail is too close to one to tell apart, so
/// the search compares the upper tail, I_{1−p}(b, a), which is exact there. `None` when the
/// bisection does not settle within its budget.
fn quantile(a: f64, b: f64, level: f64, tail: f64) -> Option<f64> {
    let (mut low, mut high) = (0.0, 1.0);
    for _ in 0..BISECTIONS {
        let middle = 0.5 * (low + high);
        if middle <= low || middle >= high {
            return Some(middle);
        }
        let below = if level <= 0.5 { incomplete_beta(a, b, middle)? < level } else { incomplete_beta(b, a, 1.0 - middle)? > tail };
        if below {
            low = middle;
        } else {
            high = middle;
        }
    }
    None
}

/// The one-sided upper limit at `confidence` (within 0 and 1) of the failure rate behind
/// `failures` in `trials`. `None` when the series does not settle.
pub(super) fn upper(failures: usize, trials: usize, confidence: f64) -> Option<f64> {
    if failures >= trials {
        return Some(1.0);
    }
    if failures == 0 {
        // (1 − p)ⁿ = 1 − γ.
        return Some(-libm::expm1(libm::log1p(-confidence) / trials as f64));
    }
    quantile(failures as f64 + 1.0, (trials - failures) as f64, confidence, 1.0 - confidence)
}

/// The one-sided lower limit at `confidence`, as [`upper`].
pub(super) fn lower(failures: usize, trials: usize, confidence: f64) -> Option<f64> {
    if failures == 0 || trials == 0 {
        return Some(0.0);
    }
    if failures >= trials {
        // pⁿ = 1 − γ.
        return Some(libm::exp(libm::log1p(-confidence) / trials as f64));
    }
    quantile(failures as f64, (trials - failures) as f64 + 1.0, 1.0 - confidence, confidence)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// P(X ≤ k) summed term by term, for few trials.
    fn at_most(k: usize, n: usize, p: f64) -> f64 {
        let mut term = (1.0 - p).powi(n as i32);
        let mut sum = term;
        for i in 0..k {
            term *= (n - i) as f64 / (i + 1) as f64 * p / (1.0 - p);
            sum += term;
        }
        sum
    }

    /// No failure in 10 000: 1 − 0.05^(1/10 000), about 300 per million (#1877).
    #[test]
    fn no_failure_still_leaves_a_rate() {
        assert!((upper(0, 10_000, 0.95).unwrap() - 0.000_299_528_36).abs() < 1e-11);
        assert_eq!(lower(0, 10_000, 0.95), Some(0.0));
    }

    /// The limits put the tail they are defined by at 1 − γ, by the binomial sum itself.
    #[test]
    fn the_limits_leave_the_tails_they_promise() {
        for (k, n, g) in [(1, 10, 0.95), (3, 20, 0.9), (10, 20, 0.95), (19, 20, 0.99), (30, 400, 0.95)] {
            let (u, l) = (upper(k, n, g).unwrap(), lower(k, n, g).unwrap());
            assert!((at_most(k, n, u) - (1.0 - g)).abs() < 1e-10, "{k} of {n}: upper {u}");
            assert!((1.0 - at_most(k - 1, n, l) - (1.0 - g)).abs() < 1e-10, "{k} of {n}: lower {l}");
            assert!(l < k as f64 / n as f64 && u > k as f64 / n as f64);
        }
    }

    /// Failure and success swapped mirror the limits, up to the largest study.
    #[test]
    fn the_limits_are_symmetric_and_settle_for_many_trials() {
        for (k, n) in [(0, 7), (2, 7), (7, 7), (1, 100_000), (50_000, 100_000), (99_999, 100_000)] {
            let (u, l) = (upper(k, n, 0.95).unwrap(), lower(n - k, n, 0.95).unwrap());
            assert!((u + l - 1.0).abs() < 1e-9, "{k} of {n}: {u} and {l}");
        }
    }
}
