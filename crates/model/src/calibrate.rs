//! Fitting the constants of the hyperelastic materials ([`Hyperelastic`]) to test data: nominal
//! stress (force per undeformed area) against stretch in uniaxial, equibiaxial and planar (pure
//! shear) tension, in any combination.
//!
//! **Stress.** The rubber is taken for incompressible, as is usual in reading these tests
//! (L. R. G. Treloar, *The Physics of Rubber Elasticity*, 3rd ed., Oxford 1975, ch. 5 and 10;
//! G. A. Holzapfel, *Nonlinear Solid Mechanics*, Wiley 2000, §6.5). With the stretches λ₁, λ₂,
//! λ₃ = 1/(λ₁λ₂), no stress across the sheet (σ₃ = 0) and W₁ = ∂W/∂I₁, W₂ = ∂W/∂I₂, the Cauchy
//! stress is σ₁ = 2 (λ₁² − λ₃²)(W₁ + λ₂² W₂), and the nominal stress P = σ₁/λ₁ is
//!
//! - uniaxial, λ₂ = λ^(−1/2): P = 2 (λ − λ⁻²)(W₁ + W₂/λ), I₁ = λ² + 2/λ;
//! - equibiaxial, λ₂ = λ: P = 2 (λ − λ⁻⁵)(W₁ + λ² W₂), I₁ = 2λ² + λ⁻⁴;
//! - planar, λ₂ = 1: P = 2 (λ − λ⁻³)(W₁ + W₂), I₁ = λ² + λ⁻² + 1.
//!
//! A stretch below 1 is compression by the same formulas.
//!
//! **Fit.** W₁ = C₁₀ + 2 C₂₀ (I₁ − 3) + 3 C₃₀ (I₁ − 3)² and W₂ = C₀₁, so P is linear in the
//! constants of all three models and the fit is one linear least-squares problem in the nominal
//! stress, every point weighing the same (R. W. Ogden, G. Saccomandi, I. Sgura, *Fitting
//! hyperelastic models to experimental data*, Comput. Mech. 34:484–502, 2004, who also show why
//! one kind of test does not settle the response in the others). It is solved without iterating
//! by the modified Gram–Schmidt factorisation of the matrix with the stresses as its last
//! column, which is backward stable (Å. Björck, *Solving linear least squares problems by
//! Gram–Schmidt orthogonalization*, BIT 7:1–21, 1967), its columns scaled to unit length first.
//!
//! **Compressibility.** Such data say nothing about the bulk modulus: it follows from the
//! Poisson's ratio the caller gives ([`Fit::material`]), as in every hyperelastic material here.
//!
//! **Stability.** Drucker's condition dτ : dε > 0 (D. C. Drucker, *A definition of stable
//! inelastic material*, J. Appl. Mech. 26:101–106, 1959), τ the Kirchhoff stress and ε the
//! logarithmic strain, holds when the tangent dτᵢ = Dᵢⱼ dεⱼ of the sheet (i, j = 1, 2) is positive
//! definite. Differentiating the stress above, with W₁₁ = ∂²W/∂I₁² = 2 C₂₀ + 6 C₃₀ (I₁ − 3),
//!
//! - D₁₁ = 4 (λ₁² + λ₃²)(W₁ + λ₂² W₂) + 4 W₁₁ (λ₁² − λ₃²)², D₂₂ the same with 1 and 2 exchanged;
//! - D₁₂ = 4 λ₃² W₁ + 4 λ₁² λ₂² W₂ + 4 W₁₁ (λ₁² − λ₃²)(λ₂² − λ₃²).

use std::collections::BTreeSet;

use crate::{Elastic, Error, Hyperelastic, Result, finite};

/// The most points one kind of test takes (what a form's table shows).
pub const MAX_POINTS: usize = 1000;

/// The stretches a data point may have: a cap on hostile input, far beyond what rubber bears.
pub const MIN_STRETCH: f64 = 0.01;
pub const MAX_STRETCH: f64 = 100.0;

/// The least part of a unit column of the least-squares matrix that may lie outside the columns
/// before it: the square root of the unit round-off of `f64` (2⁻²⁶). Below it round-off leaves
/// less than half the digits of the constants, and the columns are taken for dependent.
const DEPENDENT: f64 = 1.4901161193847656e-8;

/// How many stretches the stability check looks at in each mode.
const STABILITY_SAMPLES: usize = 401;

/// The kind of test: how the sheet is stretched.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum TestMode {
    Uniaxial,
    Equibiaxial,
    /// Planar tension of a wide strip, a pure shear.
    Planar,
}

/// What the stress at one stretch is made of: P = `first` W₁ + `second` W₂.
struct Response {
    first: f64,
    second: f64,
    /// I₁ − 3.
    invariant: f64,
}

impl TestMode {
    pub const ALL: [TestMode; 3] = [TestMode::Uniaxial, TestMode::Equibiaxial, TestMode::Planar];

    pub fn name(self) -> &'static str {
        match self {
            TestMode::Uniaxial => "uniaxial",
            TestMode::Equibiaxial => "equibiaxial",
            TestMode::Planar => "planar",
        }
    }

    /// The factors of W₁ and W₂ in the nominal stress and I₁ − 3, with λ − 1 factored out so that
    /// small strains lose no digits.
    fn response(self, stretch: f64) -> Response {
        let (l, l2) = (stretch, stretch * stretch);
        let d = l - 1.0;
        // λ² − 1.
        let d2 = d * (l + 1.0);
        match self {
            TestMode::Uniaxial => {
                let first = 2.0 * d * (l2 + l + 1.0) / l2;
                Response { first, second: first / l, invariant: d * d * (l + 2.0) / l }
            }
            TestMode::Equibiaxial => {
                let l4 = l2 * l2;
                let first = 2.0 * d2 * (l4 + l2 + 1.0) / (l4 * l);
                Response { first, second: first * l2, invariant: d2 * d2 * (2.0 * l2 + 1.0) / l4 }
            }
            TestMode::Planar => {
                let first = 2.0 * d2 * (l2 + 1.0) / (l2 * l);
                Response { first, second: first, invariant: d2 * d2 / l2 }
            }
        }
    }

    /// The squares of the two in-plane stretches.
    fn squares(self, stretch: f64) -> (f64, f64) {
        let l2 = stretch * stretch;
        match self {
            TestMode::Uniaxial => (l2, 1.0 / stretch),
            TestMode::Equibiaxial => (l2, l2),
            TestMode::Planar => (l2, 1.0),
        }
    }
}

/// The hyperelastic model whose constants are fitted.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Law {
    /// C₁₀.
    NeoHookean,
    /// C₁₀ and C₀₁.
    MooneyRivlin,
    /// C₁₀, C₂₀ and C₃₀.
    Yeoh,
}

impl Law {
    pub fn name(self) -> &'static str {
        match self {
            Law::NeoHookean => "neo-Hookean",
            Law::MooneyRivlin => "Mooney–Rivlin",
            Law::Yeoh => "Yeoh",
        }
    }

    /// How many constants it has.
    pub fn count(self) -> usize {
        match self {
            Law::NeoHookean => 1,
            Law::MooneyRivlin => 2,
            Law::Yeoh => 3,
        }
    }

    /// The factor of each constant in the nominal stress.
    fn row(self, r: &Response) -> Vec<f64> {
        match self {
            Law::NeoHookean => vec![r.first],
            Law::MooneyRivlin => vec![r.first, r.second],
            Law::Yeoh => vec![r.first, 2.0 * r.first * r.invariant, 3.0 * r.first * r.invariant * r.invariant],
        }
    }
}

/// One measured point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TestPoint {
    /// Deformed over undeformed length: 1 + the nominal strain.
    pub stretch: f64,
    /// Force over undeformed area.
    pub stress: f64,
}

/// The points of one kind of test.
#[derive(Debug, Clone, PartialEq)]
pub struct TestData {
    pub mode: TestMode,
    pub points: Vec<TestPoint>,
}

/// How far the fitted stress is from the measured one over some points.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Residuals {
    pub points: usize,
    /// The root mean square of the residuals (a stress).
    pub rms: f64,
    /// The largest residual (a stress).
    pub largest: f64,
    /// `rms` over the root mean square of the measured stress; `None` when that is zero.
    pub relative: Option<f64>,
    /// 1 − Σ(P − P_fit)² / Σ(P − P̄)²; `None` when the measured stresses are all the same.
    pub r_squared: Option<f64>,
}

impl Residuals {
    /// Of (measured, fitted) stresses, at least one.
    fn of(pairs: &[(f64, f64)]) -> Residuals {
        let n = pairs.len().max(1) as f64;
        let mean = pairs.iter().map(|(p, _)| p).sum::<f64>() / n;
        let squares = |f: &dyn Fn(f64, f64) -> f64| pairs.iter().map(|&(p, q)| f(p, q) * f(p, q)).sum::<f64>();
        let (residual, measured, spread) = (squares(&|p, q| p - q), squares(&|p, _| p), squares(&|p, _| p - mean));
        Residuals {
            points: pairs.len(),
            rms: (residual / n).sqrt(),
            largest: pairs.iter().map(|(p, q)| (p - q).abs()).fold(0.0, f64::max),
            relative: if measured > 0.0 { Some((residual / measured).sqrt()) } else { None },
            r_squared: if spread > 0.0 { Some(1.0 - residual / spread) } else { None },
        }
    }
}

/// The stability of the fitted material in one mode over the data's range of stretch.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Stability {
    pub mode: TestMode,
    /// The stretch nearest 1 looked at where Drucker's condition fails.
    pub unstable_at: Option<f64>,
    /// The stretch nearest 1 looked at where the nominal stress no longer rises with the stretch.
    pub falling_at: Option<f64>,
}

impl Stability {
    pub fn is_stable(&self) -> bool {
        self.unstable_at.is_none() && self.falling_at.is_none()
    }
}

/// Constants fitted to test data.
#[derive(Debug, Clone, PartialEq)]
pub struct Fit {
    pub law: Law,
    /// C₁₀, C₀₁, C₂₀, C₃₀ (zero for those the model does not have).
    pub constants: [f64; 4],
    /// The residuals over all the points.
    pub overall: Residuals,
    /// The residuals of each test given.
    pub tests: Vec<(TestMode, Residuals)>,
    /// The range of stretch of the data, the undeformed state included.
    pub range: (f64, f64),
}

impl Fit {
    /// The initial shear modulus μ = 2 (C₁₀ + C₀₁).
    pub fn shear_modulus(&self) -> f64 {
        let [c10, c01, _, _] = self.constants;
        2.0 * (c10 + c01)
    }

    /// The nominal stress at a stretch in a mode.
    pub fn stress(&self, mode: TestMode, stretch: f64) -> f64 {
        let r = mode.response(stretch);
        let (w1, w2, _) = self.derivatives(r.invariant);
        r.first * w1 + r.second * w2
    }

    /// W₁, W₂ and W₁₁ at I₁ − 3.
    fn derivatives(&self, i: f64) -> (f64, f64, f64) {
        let [c10, c01, c20, c30] = self.constants;
        (c10 + 2.0 * c20 * i + 3.0 * c30 * i * i, c01, 2.0 * c20 + 6.0 * c30 * i)
    }

    /// Whether Drucker's condition holds at a stretch in a mode.
    fn drucker(&self, mode: TestMode, stretch: f64) -> bool {
        let (a, b) = mode.squares(stretch);
        let [d11, d22, d12] = self.tangent(a, b);
        d11 > 0.0 && d11 * d22 - d12 * d12 > 0.0
    }

    /// D₁₁, D₂₂ and D₁₂ of the module's documentation at the squared in-plane stretches `a`, `b`.
    fn tangent(&self, a: f64, b: f64) -> [f64; 3] {
        let c = 1.0 / (a * b);
        let (w1, w2, w11) = self.derivatives(a + b + c - 3.0);
        let d11 = 4.0 * (a + c) * (w1 + b * w2) + 4.0 * w11 * (a - c) * (a - c);
        let d22 = 4.0 * (b + c) * (w1 + a * w2) + 4.0 * w11 * (b - c) * (b - c);
        let d12 = 4.0 * c * w1 + 4.0 * a * b * w2 + 4.0 * w11 * (a - c) * (b - c);
        [d11, d22, d12]
    }

    /// The stability of each mode, measured or not, at evenly spaced stretches over the data's
    /// range.
    pub fn stability(&self) -> Vec<Stability> {
        let (lo, hi) = self.range;
        let step = (hi - lo) / (STABILITY_SAMPLES - 1) as f64;
        let stretches: Vec<f64> = (0..STABILITY_SAMPLES).map(|i| lo + step * i as f64).collect();
        let nearest = |failing: Vec<f64>| failing.into_iter().min_by(|a, b| (a - 1.0).abs().total_cmp(&(b - 1.0).abs()));
        TestMode::ALL
            .into_iter()
            .map(|mode| Stability {
                mode,
                unstable_at: nearest(stretches.iter().copied().filter(|&l| !self.drucker(mode, l)).collect()),
                falling_at: nearest(
                    stretches
                        .iter()
                        .zip(stretches.iter().skip(1))
                        .filter(|&(&a, &b)| !(self.stress(mode, b) > self.stress(mode, a)))
                        // The end of the interval nearer the undeformed state.
                        .map(|(&a, &b)| if a >= 1.0 { a } else { b })
                        .collect(),
                ),
            })
            .collect()
    }

    /// The material behaviour with these constants and the Poisson's ratio `poisson`, which gives
    /// the bulk modulus: E = 2μ (1 + ν) and the option on it. Refused when the constants are ones
    /// the material does not take (a shear modulus that is not positive, a negative
    /// Mooney–Rivlin constant).
    pub fn material(&self, poisson: f64) -> Result<(Elastic, Hyperelastic)> {
        let [c10, c01, c20, c30] = self.constants;
        let shear = self.shear_modulus();
        if !(shear > 0.0) {
            return Err(Error::Invalid(format!(
                "the {} constants fitted give an initial shear modulus that is not positive, which no material takes: check the signs of the data",
                self.law.name()
            )));
        }
        let hyperelastic = match self.law {
            Law::NeoHookean => Hyperelastic::NeoHookean {},
            Law::MooneyRivlin if c10 < 0.0 || c01 < 0.0 => {
                return Err(Error::Invalid(format!(
                    "the fit gives a negative Mooney–Rivlin {}, which the material does not take (both constants are non-negative): add tests of another kind, or fit another model",
                    if c10 < 0.0 { "C10" } else { "C01" }
                )));
            }
            Law::MooneyRivlin => Hyperelastic::MooneyRivlin { c01 },
            Law::Yeoh => Hyperelastic::Yeoh { c20, c30 },
        };
        let young = 2.0 * shear * (1.0 + poisson);
        let elastic = Elastic::Isotropic { young, poisson };
        elastic.validate()?;
        hyperelastic.validate(Hyperelastic::moduli(young, poisson).0)?;
        Ok((elastic, hyperelastic))
    }
}

/// Fit the constants of `law` to the tests by linear least squares in the nominal stress.
///
/// Refused: a stretch or stress out of range, fewer different stretches than constants, and data
/// that leave a combination of the constants undetermined.
pub fn fit(law: Law, tests: &[TestData]) -> Result<Fit> {
    let mut columns: Vec<Vec<f64>> = vec![Vec::new(); law.count()];
    let mut stresses = Vec::new();
    let mut different = BTreeSet::new();
    let (mut lo, mut hi) = (1.0_f64, 1.0_f64);
    for t in tests {
        if t.points.len() > MAX_POINTS {
            return Err(Error::Limit(format!("a {} test takes at most {MAX_POINTS} points, got {}", t.mode.name(), t.points.len())));
        }
        for (i, p) in t.points.iter().enumerate() {
            let what = |v: &str| format!("the {v} of {} point {}", t.mode.name(), i + 1);
            finite(&what("stress"), p.stress)?;
            if !(p.stretch >= MIN_STRETCH && p.stretch <= MAX_STRETCH) {
                return Err(Error::Invalid(format!(
                    "{} (1 + the nominal strain) must be from {MIN_STRETCH} to {MAX_STRETCH}, got {}",
                    what("stretch"),
                    p.stretch
                )));
            }
            (lo, hi) = (lo.min(p.stretch), hi.max(p.stretch));
            // The undeformed state says nothing: its stress is zero whatever the constants.
            if p.stretch != 1.0 {
                different.insert((t.mode, p.stretch.to_bits()));
            }
            for (column, v) in columns.iter_mut().zip(law.row(&t.mode.response(p.stretch))) {
                column.push(v);
            }
            stresses.push(p.stress);
        }
    }
    if !dot(&stresses, &stresses).is_finite() {
        return Err(Error::Invalid("the stresses are too large to fit".into()));
    }
    let (name, count) = (law.name(), law.count());
    if different.len() < count {
        return Err(Error::Invalid(format!(
            "too few data: the {name} model has {count} constant(s) and needs at least as many points at different stretches other than 1, got {}",
            different.len()
        )));
    }
    let Some(solution) = least_squares(columns, &stresses) else {
        let why = if law == Law::MooneyRivlin && different.iter().all(|(mode, _)| *mode == TestMode::Planar) {
            "in planar tension C10 and C01 act only as their sum; add uniaxial or equibiaxial data"
        } else {
            "the stretches are too close together; add points at others"
        };
        return Err(Error::Invalid(format!("the data do not determine the {count} {name} constants (rank deficient least squares): {why}")));
    };
    let constants = match (law, solution.as_slice()) {
        (Law::NeoHookean, &[c10]) => [c10, 0.0, 0.0, 0.0],
        (Law::MooneyRivlin, &[c10, c01]) => [c10, c01, 0.0, 0.0],
        (Law::Yeoh, &[c10, c20, c30]) => [c10, 0.0, c20, c30],
        _ => return Err(Error::Invalid(format!("the {name} fit gave {} constants", solution.len()))),
    };
    let none = Residuals { points: 0, rms: 0.0, largest: 0.0, relative: None, r_squared: None };
    let mut fit = Fit { law, constants, overall: none, tests: Vec::new(), range: (lo, hi) };
    let mut all = Vec::with_capacity(stresses.len());
    for t in tests.iter().filter(|t| !t.points.is_empty()) {
        let pairs: Vec<(f64, f64)> = t.points.iter().map(|p| (p.stress, fit.stress(t.mode, p.stretch))).collect();
        fit.tests.push((t.mode, Residuals::of(&pairs)));
        all.extend(pairs);
    }
    fit.overall = Residuals::of(&all);
    if !(fit.constants.iter().all(|c| c.is_finite()) && fit.overall.rms.is_finite()) {
        return Err(Error::Invalid("the stresses are too large to fit".into()));
    }
    Ok(fit)
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// `a` − `factor` `b`.
fn subtract(a: &mut [f64], factor: f64, b: &[f64]) {
    for (x, y) in a.iter_mut().zip(b) {
        *x -= factor * y;
    }
}

/// Scale `v` to unit length and return the length it had.
fn normalise(v: &mut [f64]) -> f64 {
    let length = dot(v, v).sqrt();
    if length > 0.0 {
        for x in v {
            *x /= length;
        }
    }
    length
}

/// The x that minimises |A x − b|, A given by its columns: column scaling and modified
/// Gram–Schmidt on (A, b). `None` when the columns are dependent ([`DEPENDENT`]).
fn least_squares(mut columns: Vec<Vec<f64>>, b: &[f64]) -> Option<Vec<f64>> {
    let scales: Vec<f64> = columns.iter_mut().map(|c| normalise(c)).collect();
    let mut rest = b.to_vec();
    // The rows of R: the diagonal, the entries right of it, and the entry of Qᵀb.
    let mut rows = Vec::with_capacity(columns.len());
    while !columns.is_empty() {
        let mut q = columns.remove(0);
        let diagonal = normalise(&mut q);
        if !(diagonal > DEPENDENT) {
            return None;
        }
        let mut right = Vec::with_capacity(columns.len());
        for c in &mut columns {
            let r = dot(&q, c);
            subtract(c, r, &q);
            right.push(r);
        }
        let z = dot(&q, &rest);
        subtract(&mut rest, z, &q);
        rows.push((diagonal, right, z));
    }
    let mut x: Vec<f64> = Vec::with_capacity(rows.len());
    for (diagonal, right, z) in rows.iter().rev() {
        // `x` holds the unknowns after this one, in order.
        x.insert(0, (z - dot(right, &x)) / diagonal);
    }
    Some(x.iter().zip(&scales).map(|(v, scale)| v / scale).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The nominal stress written out from the strain energy, apart from the code under test.
    fn closed_form(mode: TestMode, l: f64, [c10, c01, c20, c30]: [f64; 4]) -> f64 {
        let (i1, f, k) = match mode {
            TestMode::Uniaxial => (l.powi(2) + 2.0 / l, l - l.powi(-2), 1.0 / l),
            TestMode::Equibiaxial => (2.0 * l.powi(2) + l.powi(-4), l - l.powi(-5), l.powi(2)),
            TestMode::Planar => (l.powi(2) + l.powi(-2) + 1.0, l - l.powi(-3), 1.0),
        };
        let w1 = c10 + 2.0 * c20 * (i1 - 3.0) + 3.0 * c30 * (i1 - 3.0).powi(2);
        2.0 * f * (w1 + k * c01)
    }

    fn data(mode: TestMode, stretches: &[f64], c: [f64; 4]) -> TestData {
        TestData { mode, points: stretches.iter().map(|&stretch| TestPoint { stretch, stress: closed_form(mode, stretch, c) }).collect() }
    }

    const STRETCHES: [f64; 9] = [0.7, 0.9, 1.0, 1.1, 1.3, 1.6, 2.0, 2.5, 3.0];
    const NEO: [f64; 4] = [0.2e6, 0.0, 0.0, 0.0];
    const MOONEY: [f64; 4] = [0.16e6, 0.03e6, 0.0, 0.0];
    const YEOH: [f64; 4] = [0.17e6, 0.0, -2.0e3, 45.0];

    fn assert_close(fit: &Fit, expected: [f64; 4]) {
        for (got, want) in fit.constants.iter().zip(expected) {
            assert!((got - want).abs() <= 1e-10 * want.abs(), "{:?} against {expected:?}", fit.constants);
        }
    }

    #[test]
    fn exact_data_give_back_the_constants_in_every_mode() {
        for (law, c) in [(Law::NeoHookean, NEO), (Law::MooneyRivlin, MOONEY), (Law::Yeoh, YEOH)] {
            for mode in TestMode::ALL {
                if law == Law::MooneyRivlin && mode == TestMode::Planar {
                    continue; // refused: see below
                }
                let f = fit(law, &[data(mode, &STRETCHES, c)]).unwrap();
                assert_close(&f, c);
                assert!(f.overall.relative.unwrap() < 1e-12 && f.overall.r_squared.unwrap() > 1.0 - 1e-12, "{f:?}");
                assert_eq!(f.range, (0.7, 3.0));
            }
            let all: Vec<TestData> = TestMode::ALL.into_iter().map(|m| data(m, &STRETCHES, c)).collect();
            let f = fit(law, &all).unwrap();
            assert_close(&f, c);
            assert_eq!(f.tests.len(), 3);
            assert_eq!(f.overall.points, 27);
        }
    }

    /// Three points for two constants, against the normal equations solved by hand. At λ = 2 the
    /// uniaxial factors of (C₁₀, C₀₁) are (3.5, 1.75) and the planar ones (3.75, 3.75); at λ = 1/2
    /// the uniaxial ones are (−7, −14). With P = 2, 3 and −5:
    /// AᵀA = [75.3125, 118.1875; 118.1875, 213.125], Aᵀb = [53.25, 84.75], det = 2082.69140625,
    /// C₁₀ = 1332.515625 / det, C₀₁ = 89.25 / det.
    #[test]
    fn an_overdetermined_fit_solves_the_normal_equations() {
        let point = |stretch, stress| TestPoint { stretch, stress };
        let tests = [
            TestData { mode: TestMode::Uniaxial, points: vec![point(2.0, 2.0), point(0.5, -5.0)] },
            TestData { mode: TestMode::Planar, points: vec![point(2.0, 3.0)] },
        ];
        let f = fit(Law::MooneyRivlin, &tests).unwrap();
        let det = 2082.69140625;
        let (c10, c01) = (1332.515625 / det, 89.25 / det);
        assert!((f.constants[0] - c10).abs() < 1e-13 && (f.constants[1] - c01).abs() < 1e-13, "{:?}", f.constants);
        assert!((f.shear_modulus() - 2.0 * (c10 + c01)).abs() < 1e-13);
        // The residuals of the three points, by hand from the same constants.
        let r = [2.0 - 3.5 * c10 - 1.75 * c01, -5.0 + 7.0 * c10 + 14.0 * c01, 3.0 - 3.75 * (c10 + c01)];
        let rms = ((r[0] * r[0] + r[1] * r[1] + r[2] * r[2]) / 3.0).sqrt();
        assert!((f.overall.rms - rms).abs() < 1e-13, "{} against {rms}", f.overall.rms);
        assert!((f.tests[1].1.largest - r[2].abs()).abs() < 1e-13);
        // One point has no spread to explain.
        assert_eq!(f.tests[1].1.r_squared, None);
        // One constant: Σ f P / Σ f².
        let neo = fit(Law::NeoHookean, &tests).unwrap();
        assert!((neo.constants[0] - 53.25 / 75.3125).abs() < 1e-14);
    }

    #[test]
    fn data_that_leave_constants_open_are_refused() {
        let e = fit(Law::MooneyRivlin, &[data(TestMode::Planar, &STRETCHES, MOONEY)]).unwrap_err().to_string();
        assert!(e.contains("C10 and C01") && e.contains("rank deficient"), "{e}");
        // The same stretch again, and the undeformed state, are no further data.
        let e = fit(Law::Yeoh, &[data(TestMode::Uniaxial, &[1.0, 1.5, 1.5, 2.0], YEOH)]).unwrap_err().to_string();
        assert!(e.contains("too few data") && e.contains("got 2"), "{e}");
        let e = fit(Law::Yeoh, &[data(TestMode::Uniaxial, &[2.0, 2.0 + 1e-10, 2.0 + 2e-10], YEOH)]).unwrap_err().to_string();
        assert!(e.contains("too close together"), "{e}");
        assert!(fit(Law::NeoHookean, &[]).unwrap_err().to_string().contains("too few data"));
    }

    #[test]
    fn hostile_points_are_refused_by_name() {
        for bad in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e300, 1e-300] {
            let t =
                TestData { mode: TestMode::Planar, points: vec![TestPoint { stretch: 2.0, stress: 1.0 }, TestPoint { stretch: bad, stress: 1.0 }] };
            let e = fit(Law::NeoHookean, &[t]).unwrap_err().to_string();
            assert!(e.contains("stretch of planar point 2"), "{bad}: {e}");
        }
        for bad in [f64::NAN, f64::NEG_INFINITY, 1e300] {
            let t = TestData { mode: TestMode::Uniaxial, points: vec![TestPoint { stretch: 2.0, stress: bad }] };
            assert!(fit(Law::NeoHookean, &[t]).is_err(), "{bad}");
        }
        let many = TestData { mode: TestMode::Uniaxial, points: vec![TestPoint { stretch: 2.0, stress: 1.0 }; MAX_POINTS + 1] };
        assert!(matches!(fit(Law::NeoHookean, &[many]), Err(Error::Limit(_))));
    }

    #[test]
    fn stability_follows_the_constants() {
        // Non-negative neo-Hookean and Mooney–Rivlin constants are stable at every stretch.
        for (law, c) in [(Law::NeoHookean, NEO), (Law::MooneyRivlin, MOONEY)] {
            let f = fit(law, &[data(TestMode::Uniaxial, &[0.2, 0.5, 2.0, 7.0], c)]).unwrap();
            assert!(f.stability().iter().all(Stability::is_stable), "{:?}", f.stability());
        }
        // C₁₀ + 2 C₂₀ (I₁ − 3) changes sign at I₁ = 4, before λ = 2 in uniaxial tension (I₁ = 5):
        // the stress has come back to zero there, so it fell before.
        let soft = [1.0e5, 0.0, -0.5e5, 0.0];
        let f = fit(Law::Yeoh, &[data(TestMode::Uniaxial, &[1.2, 1.4, 1.6, 2.0], soft)]).unwrap();
        let uniaxial = f.stability()[0];
        // By hand the nominal stress peaks between λ = 1.3 and 1.4 and the Kirchhoff stress λP at
        // 1.39: past that peak the tangent is not positive along the pull.
        let falls = uniaxial.falling_at.unwrap();
        assert!(falls > 1.3 && falls < 1.4, "{falls}");
        let unstable = uniaxial.unstable_at.unwrap();
        assert!(unstable > 1.0 && unstable < 1.4, "{unstable}");
    }

    /// The tangent of the stability check against central differences of the Kirchhoff stress in
    /// the logarithmic strains.
    #[test]
    fn the_tangent_is_the_derivative_of_the_stress() {
        let none = Residuals { points: 0, rms: 0.0, largest: 0.0, relative: None, r_squared: None };
        let f = Fit { law: Law::Yeoh, constants: [1.0, 0.3, -0.05, 0.01], overall: none, tests: Vec::new(), range: (1.0, 2.0) };
        let stress = |e1: f64, e2: f64| {
            let (a, b) = ((2.0 * e1).exp(), (2.0 * e2).exp());
            let c = 1.0 / (a * b);
            let (w1, w2, _) = f.derivatives(a + b + c - 3.0);
            (2.0 * (a - c) * (w1 + b * w2), 2.0 * (b - c) * (w1 + a * w2))
        };
        let h = 1e-5;
        for (e1, e2) in [(0.0, 0.0), (0.5, -0.25), (0.4, 0.4), (0.6, 0.0), (-0.3, 0.2)] {
            let [d11, d22, d12] = f.tangent((2.0_f64 * e1).exp(), (2.0_f64 * e2).exp());
            let (up, down) = (stress(e1 + h, e2), stress(e1 - h, e2));
            let (right, left) = (stress(e1, e2 + h), stress(e1, e2 - h));
            let differences =
                [(up.0 - down.0) / (2.0 * h), (right.1 - left.1) / (2.0 * h), (right.0 - left.0) / (2.0 * h), (up.1 - down.1) / (2.0 * h)];
            for (exact, difference) in [d11, d22, d12, d12].into_iter().zip(differences) {
                assert!((exact - difference).abs() < 1e-7 * (1.0 + exact.abs()), "({e1}, {e2}): {exact} against {difference}");
            }
        }
    }

    #[test]
    fn the_small_strain_material_is_the_elastic_one() {
        let f = fit(Law::MooneyRivlin, &[data(TestMode::Uniaxial, &STRETCHES, MOONEY)]).unwrap();
        // P ≈ 3 μ e, 6 μ e and 4 μ e at a small strain e of an incompressible material.
        let e = 1e-7;
        for (mode, factor) in [(TestMode::Uniaxial, 3.0), (TestMode::Equibiaxial, 6.0), (TestMode::Planar, 4.0)] {
            let slope = f.stress(mode, 1.0 + e) / e;
            assert!((slope / (factor * f.shear_modulus()) - 1.0).abs() < 1e-6, "{mode:?}: {slope}");
        }
    }

    #[test]
    fn the_material_carries_the_constants() {
        let tests = [data(TestMode::Uniaxial, &STRETCHES, MOONEY), data(TestMode::Equibiaxial, &STRETCHES, MOONEY)];
        let f = fit(Law::MooneyRivlin, &tests).unwrap();
        let (elastic, hyperelastic) = f.material(0.499).unwrap();
        let Elastic::Isotropic { young, poisson } = elastic else { panic!("{elastic:?}") };
        let stored = hyperelastic.constants(Hyperelastic::moduli(young, poisson).0);
        assert!((stored[0] - MOONEY[0]).abs() < 1e-6 && (stored[1] - MOONEY[1]).abs() < 1e-6, "{stored:?}");
        assert!(f.material(0.5).is_err());
        // Constants the material does not take.
        let negative = [0.3e6, -0.05e6, 0.0, 0.0];
        let e = fit(Law::MooneyRivlin, &[data(TestMode::Uniaxial, &STRETCHES, negative)]).unwrap().material(0.49).unwrap_err().to_string();
        assert!(e.contains("negative Mooney–Rivlin C01"), "{e}");
        let e = fit(Law::NeoHookean, &[data(TestMode::Uniaxial, &STRETCHES, [-1.0, 0.0, 0.0, 0.0])]).unwrap().material(0.49).unwrap_err().to_string();
        assert!(e.contains("not positive"), "{e}");
    }
}
