//! Life data of specimens tested at one level: a two-parameter Weibull model of failures and
//! runouts (specimens still whole when their test stopped).
//!
//! The fraction of specimens that survive n cycles is S(n) = exp(−(n/η)^β), with the shape β and
//! the scale η (the life 63.2 % have failed by): W. Weibull, *A statistical distribution function
//! of wide applicability*, J. Appl. Mech. 18 (1951) 293–297.
//!
//! - **Likelihood.** A failure at n contributes the density f(n) and a runout at n, which only says
//!   the life is longer, S(n) (right censoring). That holds when a test stops for reasons that say
//!   nothing about how close its specimen was to failing: W. Q. Meeker, L. A. Escobar, *Statistical
//!   Methods for Reliability Data*, Wiley, 1998, chapters 2, 7 and 8; J. F. Lawless, *Statistical
//!   Models and Methods for Lifetime Data*, 2nd ed., Wiley, 2003, chapter 5.
//! - **Estimate.** The parameters of greatest likelihood. With z = β (ln n − ln η), r failures and
//!   sums over failures (F) and all specimens, ln L = r ln β + Σ_F z − Σ eᶻ (less Σ_F ln n, which
//!   no parameter moves). For a given β the scale is η^β = Σ n^β / r; then β is the only root of a
//!   falling function. ln L is concave in (β, β ln η), so the maximum is the only one.
//! - **Intervals.** By likelihood ratio (Meeker & Escobar, section 8.3): the values of a quantity
//!   whose profile likelihood L_p has 2 (ln L_max − ln L_p) at most the χ² quantile of one degree of
//!   freedom, the square of the normal quantile. A life or a survival held at a value is a straight
//!   line in (β, β ln η), so its profile is the maximum of a concave function of β alone. The
//!   confidence is approximate, better the more failures there are.

use crate::{Error, Result};

/// Most specimens of one analysis.
pub const MAX_SPECIMENS: usize = 1000;
/// The longest life read, in cycles.
pub const MAX_CYCLES: f64 = 1e15;
/// The range of a shape that is given.
pub const SHAPE_RANGE: [f64; 2] = [0.01, 100.0];

/// Steps that bracket a root by doubling, and that halve the bracket.
const BRACKET_STEPS: usize = 200;
const HALVINGS: usize = 200;
/// Terms of the series of [`past_line`], past what a number holds.
const MAX_TERMS: u32 = 40;

/// One specimen: the cycles it failed at, or ran to without failing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Observation {
    pub cycles: f64,
    pub failed: bool,
}

/// A value and its two-sided confidence interval. A side is `None` where there is none: for
/// parameters that were given and not estimated, or when the data do not bound that side.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Estimate {
    pub value: f64,
    pub lower: Option<f64>,
    pub upper: Option<f64>,
}

impl Estimate {
    fn given(value: f64) -> Estimate {
        Estimate { value, lower: None, upper: None }
    }

    /// Through a function that rises.
    fn map(self, f: impl Fn(f64) -> f64) -> Estimate {
        Estimate { value: f(self.value), lower: self.lower.map(&f), upper: self.upper.map(&f) }
    }

    /// Through a function that falls: the sides change places.
    fn map_falling(self, f: impl Fn(f64) -> f64) -> Estimate {
        let e = self.map(f);
        Estimate { value: e.value, lower: e.upper, upper: e.lower }
    }
}

/// Why the data give no estimate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoEstimate {
    /// Every specimen ran out: the likelihood only rises with the scale.
    NoFailures,
    /// Every failure is at the longest life of the set: the likelihood only rises with the shape.
    ShapeUnbounded,
}

impl NoEstimate {
    pub fn why(self) -> &'static str {
        match self {
            NoEstimate::NoFailures => {
                "every specimen is a runout: the lives are longer than the tests, and no finite scale can be estimated from them"
            }
            NoEstimate::ShapeUnbounded => {
                "every failure is at the longest life of the set, so no finite shape can be estimated: give the `shape`, or test more specimens"
            }
        }
    }
}

/// ln(`cycles` / `unit`), of two lives or two shapes, from their difference when they are close: the logarithms of two nearly
/// equal lives round to the same number, and a shape is found from how far apart they are.
fn log_cycles(cycles: f64, unit: f64) -> f64 {
    if cycles >= 0.5 * unit && cycles <= 2.0 * unit { libm::log1p((cycles - unit) / unit) } else { libm::log(cycles) - libm::log(unit) }
}

/// The specimens' lives, as logarithms of their ratio to the longest.
struct Data {
    /// The longest life, in cycles.
    unit: f64,
    /// ln(cycles / unit), at most 0, and whether it is a failure.
    lives: Vec<(f64, bool)>,
    failures: f64,
    /// Σ_F ln(cycles / unit).
    failed_sum: f64,
}

impl Data {
    fn new(observations: &[Observation]) -> Data {
        let unit = observations.iter().fold(0.0f64, |m, o| m.max(o.cycles));
        let lives: Vec<(f64, bool)> = observations.iter().map(|o| (log_cycles(o.cycles, unit), o.failed)).collect();
        let failed = || lives.iter().filter(|(_, f)| *f);
        Data { failures: failed().count() as f64, failed_sum: failed().map(|(y, _)| y).sum(), lives, unit }
    }

    /// The shape of greatest likelihood.
    fn best_shape(&self) -> Option<f64> {
        falling_root(1.0, |shape| {
            // The lives' weights e^(shape·y), 1 at the longest.
            let (sum, moment) = self.lives.iter().fold((0.0, 0.0), |(sum, moment), (y, _)| {
                let w = libm::exp(shape * y);
                (sum + w, moment + w * y)
            });
            self.failures / shape + self.failed_sum - self.failures * moment / sum
        })
    }

    /// ln(η / unit) of greatest likelihood for a given shape.
    fn best_log_scale(&self, shape: f64) -> f64 {
        let sum: f64 = self.lives.iter().map(|(y, _)| libm::exp(shape * y)).sum();
        libm::log(sum / self.failures) / shape
    }

    /// ln L (less its constant) with z = `at` + `shape` (y − `y0`).
    fn log_likelihood(&self, shape: f64, y0: f64, at: f64) -> f64 {
        let sum: f64 = self
            .lives
            .iter()
            .map(|(y, failed)| {
                let z = at + shape * (y - y0);
                (if *failed { z } else { 0.0 }) - libm::exp(z)
            })
            .sum();
        self.failures * libm::log(shape) + sum
    }

    /// Twice how far ln L is below its greatest, which the shape b and ln(η / unit) in `best` give, for the line
    /// z = b (`y0` − ln η) + `off` + `shape` (y − `y0`). Each z is d = `off` + (`shape` − b)(y − `y0`) from its best ẑ. Where
    /// ln L is greatest Σ e^ẑ = r and Σ e^ẑ y = r/b + Σ_F y, and with them the difference is
    /// r (t + e^(−t) − 1) + Σ e^ẑ (e^d − 1 − d), t = −ln(`shape`/b): small terms that are not lost in large ones.
    fn deviance(&self, best: [f64; 2], shape: f64, y0: f64, off: f64) -> f64 {
        let [b, scale] = best;
        let raised = |y: f64| {
            let (z, d) = (b * (y - scale), off + (shape - b) * (y - y0));
            if d.abs() < 0.5 { libm::exp(z) * past_line(-d) } else { libm::exp(z + d) - libm::exp(z) * (1.0 + d) }
        };
        2.0 * (self.failures * past_line(-log_cycles(shape, b)) + self.lives.iter().map(|(y, _)| raised(*y)).sum::<f64>())
    }

    /// The least [`deviance`](Self::deviance) of the lines through z = b (`y0` − ln η) + `off` at the life `unit` e^`y0`: that of
    /// the profile likelihood of that life at that survival.
    fn profile(&self, best: [f64; 2], y0: f64, off: f64) -> f64 {
        let at = best[0] * (y0 - best[1]) + off;
        let shape = falling_root(best[0], |shape| {
            self.lives.iter().fold(self.failures / shape, |sum, (y, failed)| {
                let d = y - y0;
                let pull = if d == 0.0 { 0.0 } else { d * libm::exp(at + shape * d) };
                sum + if *failed { d } else { 0.0 } - pull
            })
        });
        shape.map_or(f64::INFINITY, |shape| self.deviance(best, shape, y0, off))
    }
}

/// The root above zero of a function that falls from +∞ at 0, searched from `start`; `None` when
/// it stays above zero.
fn falling_root(start: f64, f: impl Fn(f64) -> f64) -> Option<f64> {
    let (mut low, mut high) = (start, start);
    for _ in 0..BRACKET_STEPS {
        if f(low) > 0.0 {
            break;
        }
        low *= 0.5;
    }
    let mut above = true;
    for _ in 0..BRACKET_STEPS {
        above = f(high) > 0.0;
        if !above {
            break;
        }
        high *= 2.0;
    }
    if above {
        return None;
    }
    for _ in 0..HALVINGS {
        let mid = (low * high).sqrt();
        if mid <= low || mid >= high {
            break;
        }
        if f(mid) > 0.0 { low = mid } else { high = mid }
    }
    Some((low * high).sqrt())
}

/// Where `deviance`, 0 at `x` and rising away from it, passes `limit` on the side of `step`.
fn edge(x: f64, mut step: f64, limit: f64, deviance: &impl Fn(f64) -> f64) -> Option<f64> {
    let (mut inside, mut outside) = (x, None);
    for _ in 0..BRACKET_STEPS {
        let next = x + step;
        // Not a number is outside too.
        if !(deviance(next) <= limit) {
            outside = Some(next);
            break;
        }
        inside = next;
        step *= 2.0;
    }
    let mut outside = outside?;
    for _ in 0..HALVINGS {
        let mid = 0.5 * (inside + outside);
        if mid == inside || mid == outside {
            break;
        }
        if deviance(mid) <= limit { inside = mid } else { outside = mid }
    }
    Some(0.5 * (inside + outside)).filter(|v| v.is_finite())
}

/// `value` with the interval of the points whose `deviance` is at most `limit`.
fn interval(value: f64, step: f64, limit: f64, deviance: impl Fn(f64) -> f64) -> Estimate {
    Estimate { value, lower: edge(value, -step, limit, &deviance), upper: edge(value, step, limit, &deviance) }
}

/// The χ² quantile of one degree of freedom at `confidence`: the square of the z with
/// erf(z/√2) = confidence, or erfc(z/√2) = 1 − confidence where that is the smaller of the two.
fn chi_square_1(confidence: f64) -> f64 {
    let (mut low, mut high) = (0.0f64, 40.0f64);
    for _ in 0..HALVINGS {
        let mid = 0.5 * (low + high);
        if mid == low || mid == high {
            break;
        }
        let x = mid / std::f64::consts::SQRT_2;
        let inside = if confidence < 0.5 { libm::erf(x) < confidence } else { libm::erfc(x) > 1.0 - confidence };
        if inside { low = mid } else { high = mid }
    }
    low * low
}

/// The survival S whose ln(−ln S) is `z`.
fn survival_of_z(z: f64) -> f64 {
    libm::exp(-libm::exp(z))
}

/// v + e^(−v) − 1, by its Taylor series Σ (−v)ⁿ/n! from n = 2 where the sum would lose it.
fn past_line(v: f64) -> f64 {
    if v.abs() >= 0.5 {
        return v + libm::exp(-v) - 1.0;
    }
    let (mut term, mut sum) = (0.5 * v * v, 0.0);
    for n in 3..=MAX_TERMS {
        let next = sum + term;
        if next == sum {
            break;
        }
        sum = next;
        term *= -v / f64::from(n);
    }
    sum
}

/// How the parameters were found.
enum Source {
    /// Both given: nothing is estimated.
    Given,
    /// The shape given, the scale estimated.
    Scale(Data),
    /// Both estimated.
    Both(Data),
}

/// A Weibull model: given, or fitted to specimens.
pub struct Weibull {
    shape: f64,
    /// The life, in cycles, that the logarithms are relative to.
    unit: f64,
    /// ln(η / unit).
    log_scale: f64,
    /// The χ² quantile of the intervals.
    limit: f64,
    source: Source,
}

impl Weibull {
    /// The model with both parameters given.
    pub fn given(shape: f64, scale: f64) -> Result<Weibull> {
        check_shape(shape)?;
        check_cycles("the scale", scale)?;
        Ok(Weibull { shape, unit: scale, log_scale: 0.0, limit: 0.0, source: Source::Given })
    }

    /// The model of greatest likelihood, its shape estimated too unless it is given; `confidence`
    /// (between 0 and 1) is that of the intervals. The inner error says why there is no estimate.
    pub fn fit(observations: &[Observation], shape: Option<f64>, confidence: f64) -> Result<std::result::Result<Weibull, NoEstimate>> {
        if observations.len() > MAX_SPECIMENS {
            return Err(Error::Invalid(format!("{} specimens; at most {MAX_SPECIMENS} are analysed together", observations.len())));
        }
        for o in observations {
            check_cycles("a specimen's cycles", o.cycles)?;
        }
        if !(confidence > 0.0 && confidence < 1.0) {
            return Err(Error::Invalid(format!("the confidence {confidence} is not between 0 and 1")));
        }
        if let Some(shape) = shape {
            check_shape(shape)?;
        }
        let data = Data::new(observations);
        if data.failures == 0.0 {
            return Ok(Err(NoEstimate::NoFailures));
        }
        let limit = chi_square_1(confidence);
        if let Some(shape) = shape {
            return Ok(Ok(Weibull { shape, unit: data.unit, log_scale: data.best_log_scale(shape), limit, source: Source::Scale(data) }));
        }
        if data.lives.iter().all(|(y, failed)| !failed || *y == 0.0) {
            return Ok(Err(NoEstimate::ShapeUnbounded));
        }
        let Some(shape) = data.best_shape() else { return Ok(Err(NoEstimate::ShapeUnbounded)) };
        let log_scale = data.best_log_scale(shape);
        Ok(Ok(Weibull { shape, unit: data.unit, log_scale, limit, source: Source::Both(data) }))
    }

    pub fn shape(&self) -> Estimate {
        let Source::Both(data) = &self.source else { return Estimate::given(self.shape) };
        // For each shape, by the logarithm of its ratio to the best, the best scale: z = 0 at ln η.
        let deviance = |x: f64| {
            let shape = self.shape * libm::exp(x);
            let scale = data.best_log_scale(shape);
            data.deviance(self.best(), shape, scale, -self.shape * (scale - self.log_scale))
        };
        interval(0.0, 0.25, self.limit, deviance).map(|x| self.shape * libm::exp(x))
    }

    /// The shape and ln(η / unit).
    fn best(&self) -> [f64; 2] {
        [self.shape, self.log_scale]
    }

    /// ln(η / unit) for a given shape. With v the change of β ln η from its best, the deviance is
    /// 2 r (v + e^(−v) − 1).
    fn log_scale_of(&self, data: &Data) -> Estimate {
        let v = interval(0.0, 0.5, self.limit, |v| 2.0 * data.failures * past_line(v));
        v.map(|v| self.log_scale + v / self.shape)
    }

    /// The cycles of a logarithm.
    fn cycles(&self, log: f64) -> f64 {
        let ratio = libm::exp(log);
        if ratio.is_normal() {
            return self.unit * ratio;
        }
        // A ratio beyond the range of a number may still be of a life within it.
        let half = libm::exp(0.5 * log);
        self.unit * half * half
    }

    /// The logarithm of the life with z = `at`.
    fn log_life(&self, at: f64) -> Estimate {
        let y = self.log_scale + at / self.shape;
        match &self.source {
            Source::Given => Estimate::given(y),
            Source::Scale(data) => self.log_scale_of(data).map(|scale| scale + at / self.shape),
            // By how much longer the life is, its z staying what it is.
            Source::Both(data) => interval(0.0, 0.25 / self.shape, self.limit, |d| data.profile(self.best(), y + d, -self.shape * d)).map(|d| y + d),
        }
    }

    pub fn scale(&self) -> Estimate {
        let scale = self.log_life(0.0).map(|y| self.cycles(y));
        // The best scale itself, not rounded through z.
        Estimate { value: self.cycles(self.log_scale), ..scale }
    }

    /// The life by which the fraction `probability` (between 0 and 1) has failed.
    pub fn life(&self, probability: f64) -> Result<Estimate> {
        // ln(1 − p) without losing a small p.
        let at = libm::log(-libm::log1p(-probability));
        if !(probability > 0.0 && probability < 1.0 && at.is_finite()) {
            return Err(Error::Invalid(format!("the failure probability {probability} is not between 0 and 1")));
        }
        Ok(self.log_life(at).map(|y| self.cycles(y)))
    }

    /// The fraction that survives `cycles`.
    pub fn survival(&self, cycles: f64) -> Result<Estimate> {
        check_cycles("the life", cycles)?;
        let y = log_cycles(cycles, self.unit);
        let at = self.shape * (y - self.log_scale);
        // A longer scale gives a smaller z, and a smaller z a larger survival.
        let z = match &self.source {
            Source::Given => Estimate::given(at),
            Source::Scale(data) => self.log_scale_of(data).map_falling(|scale| self.shape * (y - scale)),
            Source::Both(data) => interval(0.0, 1.0, self.limit, |d| data.profile(self.best(), y, d)).map(|d| at + d),
        };
        Ok(z.map_falling(survival_of_z))
    }

    /// ln L of the specimens, their lives in cycles; `None` for a model that was given.
    pub fn log_likelihood(&self) -> Option<f64> {
        match &self.source {
            Source::Given => None,
            Source::Scale(data) | Source::Both(data) => {
                Some(data.log_likelihood(self.shape, self.log_scale, 0.0) - data.failed_sum - data.failures * libm::log(self.unit))
            }
        }
    }
}

fn check_cycles(what: &str, cycles: f64) -> Result<()> {
    if cycles > 0.0 && cycles <= MAX_CYCLES {
        Ok(())
    } else {
        Err(Error::Invalid(format!("{what} ({cycles}) must be above 0 and at most {MAX_CYCLES:e} cycles")))
    }
}

fn check_shape(shape: f64) -> Result<()> {
    let [low, high] = SHAPE_RANGE;
    if shape >= low && shape <= high { Ok(()) } else { Err(Error::Invalid(format!("the shape {shape} is not between {low} and {high}"))) }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol * b.abs()
    }

    fn of(failures: &[f64], runouts: &[f64]) -> Vec<Observation> {
        let all = |cycles: &[f64], failed| cycles.iter().map(|c| Observation { cycles: *c, failed }).collect::<Vec<_>>();
        [all(failures, true), all(runouts, false)].concat()
    }

    fn fit(o: &[Observation], shape: Option<f64>, confidence: f64) -> Weibull {
        Weibull::fit(o, shape, confidence).unwrap().unwrap_or_else(|e| panic!("{}", e.why()))
    }

    /// #1902's hand values: S(50,000) = e^(−1/4) and B10 = 10⁵ √(−ln 0.9) for β = 2, η = 10⁵.
    #[test]
    fn a_given_model_reads_survival_and_life() {
        let w = Weibull::given(2.0, 1e5).unwrap();
        let s = w.survival(5e4).unwrap();
        assert!(close(s.value, 0.7788007831, 1e-9) && s.lower.is_none() && s.upper.is_none(), "{s:?}");
        assert!(close(w.life(0.1).unwrap().value, 32459.285, 1e-7));
        assert!(close(w.scale().value, 1e5, 1e-12) && w.shape().value == 2.0 && w.log_likelihood().is_none());
        // The scale is the life 63.2 % fail by, and life and survival are inverses.
        assert!(close(w.life(1.0 - libm::exp(-1.0)).unwrap().value, 1e5, 1e-12));
        assert!(close(w.survival(w.life(0.02).unwrap().value).unwrap().value, 0.98, 1e-12));
    }

    /// A life is a number where its ratio to the unit is none.
    #[test]
    fn a_life_far_from_the_scale_is_still_read() {
        let w = Weibull::given(0.01, 1e15).unwrap();
        assert!(close(w.life(0.0005).unwrap().value, 8.0883523e-316, 1e-6));
        let runouts = vec![1e-300; 999];
        let upper = fit(&of(&[1e-300], &runouts), Some(0.01), 0.95).scale().upper.unwrap();
        assert!(upper.is_finite() && upper > 1e100, "{upper:e}");
    }

    /// One failure at 100 cycles and a runout at 200 with β = 2: η = √(100² + 200²), not the
    /// 158.114 of two failures. The interval's ends have the deviance of the confidence.
    #[test]
    fn a_runout_lengthens_the_estimated_scale() {
        let o = of(&[100.0], &[200.0]);
        let w = fit(&o, Some(2.0), 0.95);
        let scale = w.scale();
        assert!(close(scale.value, 50000f64.sqrt(), 1e-12) && w.shape() == Estimate::given(2.0));
        assert!(close(fit(&of(&[100.0, 200.0], &[]), Some(2.0), 0.95).scale().value, 25000f64.sqrt(), 1e-12));
        let log_l = |eta: f64| libm::log(2.0 * 100.0 / (eta * eta)) - (100f64.powi(2) + 200f64.powi(2)) / (eta * eta);
        assert!(close(w.log_likelihood().unwrap(), log_l(scale.value), 1e-12));
        for end in [scale.lower.unwrap(), scale.upper.unwrap()] {
            // The square of the normal quantile 1.959963985.
            assert!(close(2.0 * (log_l(scale.value) - log_l(end)), 3.841458821, 1e-8), "{end}");
        }
        assert!(scale.lower.unwrap() < scale.value && scale.value < scale.upper.unwrap());
        // Life and survival carry the same interval.
        let life = w.life(0.1).unwrap();
        let k = (-libm::log(0.9)).sqrt();
        assert!(close(life.lower.unwrap(), k * scale.lower.unwrap(), 1e-10) && close(life.upper.unwrap(), k * scale.upper.unwrap(), 1e-10));
        let s = w.survival(150.0).unwrap();
        let at = |eta: f64| libm::exp(-(150.0 / eta).powi(2));
        assert!(close(s.lower.unwrap(), at(scale.lower.unwrap()), 1e-10) && close(s.upper.unwrap(), at(scale.upper.unwrap()), 1e-10));
    }

    /// Near its best the deviance is r v², v the change of β ln η: an interval of very low confidence
    /// reaches √(χ²/r) either way, and χ² is (c √(π/2))² there.
    #[test]
    fn a_narrow_interval_of_the_scale_keeps_its_width() {
        for v in [1e-9f64, -1e-9, 1e-3, -0.4999, 0.4999] {
            let series = v * v / 2.0 - v * v * v / 6.0 + v.powi(4) / 24.0 - v.powi(5) / 120.0;
            assert!(close(past_line(v), series, if v.abs() > 0.1 { 1e-2 } else { 1e-11 }), "{v}");
        }
        assert!(close(past_line(0.5 - 1e-15), 0.5 + libm::exp(-0.5) - 1.0, 1e-12) && past_line(0.0) == 0.0);
        let scale = |confidence| fit(&of(&[100.0], &[200.0]), Some(2.0), confidence).scale();
        let wide = scale(1e-8);
        let half = 1e-8 * (std::f64::consts::PI / 2.0).sqrt() / 2.0 * wide.value;
        for end in [wide.value - wide.lower.unwrap(), wide.upper.unwrap() - wide.value] {
            assert!(close(end, half, 1e-4), "{end} {half}");
        }
        // z is c √(π/2) for a small confidence c, below the rounding of 1 too.
        for c in [1e-8, 5e-17, 1e-20] {
            assert!(close(chi_square_1(c), c * c * std::f64::consts::PI / 2.0, 1e-7), "{c}");
        }
    }

    /// So it is with the shape estimated: the widths go as the confidence, down to where they are the rounding of the values.
    #[test]
    fn narrow_intervals_of_a_free_shape_keep_their_width() {
        let widths = |confidence| {
            let w = fit(&of(&[100.0, 200.0], &[]), None, confidence);
            [w.shape(), w.life(0.1).unwrap(), w.survival(150.0).unwrap()].map(|e| (e.upper.unwrap() - e.lower.unwrap()) / e.value)
        };
        for (wide, narrow) in widths(1e-6).into_iter().zip(widths(1e-10)) {
            assert!(wide > 1e-7 && close(1e4 * narrow, wide, 1e-4), "{wide} {narrow}");
        }
    }

    /// The shock absorber data of Meeker & Escobar, *Statistical Methods for Reliability Data*, appendix C: 11 failures and 27 runouts, in km.
    const FAILED: [f64; 11] = [6700., 9120., 12200., 13150., 14300., 17520., 20100., 20900., 22700., 26510., 27490.];
    const RAN_ON: [f64; 27] = [
        6950., 7820., 8790., 9660., 9820., 11310., 11690., 11850., 11880., 12140., 12870., 13330., 13470., 14040., 17540., 17890., 18450., 18960.,
        18980., 19410., 20100., 20150., 20320., 23490., 27410., 27890., 28100.,
    ];

    /// The published fit of the shock absorber data: shape 3.16047 and scale 27,718.7 km
    /// (Statgraphics, *Weibull Analysis*, for the same 11 failures among 38), μ = 10.2299 and
    /// σ = 0.3164 as a smallest extreme value distribution (the R package weibulltools, *Life Data
    /// Analysis Part II*).
    /// The intervals' ends are where a direct search over the shape puts the profile likelihood at
    /// the χ² quantile.
    #[test]
    fn the_shock_absorber_data_give_their_published_estimates() {
        let o = of(&FAILED, &RAN_ON);
        let w = fit(&o, None, 0.95);
        let (shape, scale) = (w.shape(), w.scale());
        assert!(close(shape.value, 3.16047, 2e-6) && close(scale.value, 27718.7, 2e-6), "{shape:?} {scale:?}");
        // ln L in full, from the density and the survival.
        let log_l = |b: f64, eta: f64| -> f64 {
            let one = |o: &Observation| {
                let t = o.cycles / eta;
                -t.powf(b) + if o.failed { (b / eta).ln() + (b - 1.0) * t.ln() } else { 0.0 }
            };
            o.iter().map(one).sum()
        };
        let best = w.log_likelihood().unwrap();
        assert!(close(best, log_l(shape.value, scale.value), 1e-10));
        for (b, eta) in [(1.01, 1.0), (0.99, 1.0), (1.0, 1.01), (1.0, 0.99)] {
            assert!(log_l(shape.value * b, scale.value * eta) < best, "a maximum");
        }
        // The greatest ln L over the shape with the life at probability p held at t.
        let profile = |p: f64, t: f64| {
            let shapes = (0..40_000).map(|k| 0.5 * 1.0001f64.powi(k));
            shapes.map(|b| log_l(b, t / (-(1.0 - p).ln()).powf(1.0 / b))).fold(f64::NEG_INFINITY, f64::max)
        };
        let life = w.life(0.1).unwrap();
        for end in [life.lower.unwrap(), life.upper.unwrap()] {
            assert!(close(2.0 * (best - profile(0.1, end)), 3.841458821, 1e-5), "{life:?}");
        }
        let s = w.survival(1e4).unwrap();
        for end in [s.lower.unwrap(), s.upper.unwrap()] {
            assert!(close(2.0 * (best - profile(1.0 - end, 1e4)), 3.841458821, 1e-5), "{s:?}");
        }
        for e in [shape, scale, life, s] {
            assert!(e.lower.unwrap() < e.value && e.value < e.upper.unwrap(), "{e:?}");
        }
        // A wider confidence contains the narrower, and the order of the specimens is nothing.
        let wide = fit(&o, None, 0.99).life(0.1).unwrap();
        assert!(wide.lower < life.lower && wide.upper > life.upper && close(wide.value, life.value, 1e-12));
        let mut reversed = o.clone();
        reversed.reverse();
        assert!(close(fit(&reversed, None, 0.95).life(0.1).unwrap().value, life.value, 1e-10));
    }

    /// Two lives whose logarithms round to the same number have a shape: a fit depends on the lives'
    /// ratio alone, so the shape times ln(ratio) is that of any two failures.
    #[test]
    fn nearly_equal_lives_keep_their_difference() {
        let apart = fit(&of(&[100.0, 200.0], &[]), None, 0.95).shape().value * std::f64::consts::LN_2;
        let w = fit(&of(&[999_999_999_999_999.0, 1e15], &[]), None, 0.95);
        let shape = w.shape();
        assert!(close(shape.value * -libm::log1p(-1e-15), apart, 1e-9), "{shape:?} {apart}");
        assert!(shape.lower.unwrap() < shape.value && shape.value < shape.upper.unwrap(), "{shape:?}");
        assert!(close(w.scale().value, 1e15, 1e-14));
    }

    #[test]
    fn data_without_an_estimate_say_so_and_hostile_input_is_refused() {
        let none = |o: &[Observation], shape| Weibull::fit(o, shape, 0.95).unwrap().err();
        for shape in [None, Some(2.0)] {
            assert_eq!(none(&of(&[], &[1e6, 1e7]), shape), Some(NoEstimate::NoFailures));
            assert_eq!(none(&[], shape), Some(NoEstimate::NoFailures));
        }
        assert_eq!(none(&of(&[100.0], &[]), None), Some(NoEstimate::ShapeUnbounded));
        assert_eq!(none(&of(&[100.0, 100.0], &[50.0, 100.0]), None), Some(NoEstimate::ShapeUnbounded));
        assert_eq!(none(&of(&[100.0], &[]), Some(2.0)), None);
        for bad in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e16] {
            assert!(Weibull::fit(&of(&[100.0, bad], &[]), None, 0.95).is_err(), "{bad}");
            assert!(Weibull::given(2.0, bad).is_err() && Weibull::given(bad, 1e5).is_err(), "{bad}");
            assert!(Weibull::given(2.0, 1e5).unwrap().survival(bad).is_err(), "{bad}");
        }
        let o = of(&[100.0, 300.0], &[]);
        for bad in [0.0, 1.0, -0.5, f64::NAN] {
            assert!(Weibull::fit(&o, None, bad).is_err() && fit(&o, None, 0.95).life(bad).is_err(), "{bad}");
        }
        assert!(Weibull::fit(&vec![o[0]; MAX_SPECIMENS + 1], None, 0.95).is_err());
        // Lives at both ends of the range, and nearly equal ones, stay finite.
        for o in [of(&[1e-300, 1e15], &[1e15]), of(&[100.0, 100.0 * (1.0 + 1e-12)], &[]), of(&[1.0], &[1e15])] {
            if let Ok(w) = Weibull::fit(&o, None, 0.95).unwrap() {
                assert!(w.shape().value.is_finite() && !w.scale().value.is_nan() && !w.life(0.1).unwrap().value.is_nan());
                assert!(!w.survival(1e3).unwrap().value.is_nan());
            }
        }
    }
}
