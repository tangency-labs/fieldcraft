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
//!
//! With a, b, c the squares of the three stretches (abc = 1), I₁ = a + b + c and I₂ = ab + bc + ca,
//! the determinant multiplies out to a form symmetric in them, without the terms that cancel:
//!
//! (D₁₁ D₂₂ − D₁₂²)/16 = I₂ W₁² + (I₁ I₂ − 3) W₁ W₂ + I₁ W₂²
//!   + W₁₁ [W₁ (a (b − c)² + b (c − a)² + c (a − b)²) + W₂ (ab (a − b)² + bc (b − c)² + ca (c − a)²)].
//!
//! At the undeformed state D is positive definite when μ > 0, and along a path of stretches from
//! there it stays so until its determinant reaches zero. In each mode the determinant and dP/dλ are
//! polynomials in t over a power of 1 + t, with λ = 1 + t in tension and λ = 1/(1 + t) in
//! compression, so the check covers every stretch of the data's range and not a sample of them: an
//! interval of t is stable when the polynomial's Taylor expansion about its middle, every term but the
//! first taken at its worst, is positive by more than round-off; else it is halved
//! (R. E. Moore, R. B. Kearfott, M. J. Cloud, *Introduction to Interval Analysis*, SIAM 2009, ch. 6).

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

/// The narrowest interval the stability check looks at, over the range on its side of the undeformed state: a
/// millionth (2⁻²⁰), finer than a reply shows. An interval this narrow not shown to be stable counts as unstable.
const RESOLUTION: f64 = 1.0 / 1_048_576.0;

/// The most intervals the check looks at for one condition on one side. Near a stretch where a condition fails, or
/// all but fails, halving leaves a few intervals of every width, and elsewhere an interval about (1 + t)/n long is
/// shown stable for a polynomial of degree n (under 100) in t, some hundreds in all; past the cap the rest counts
/// as unstable.
const MAX_INTERVALS: usize = 10_000;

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

    /// The powers of λ that the squares of the three stretches are.
    fn squares(self) -> [i32; 3] {
        match self {
            TestMode::Uniaxial => [2, -1, -1],
            TestMode::Equibiaxial => [2, 2, -4],
            TestMode::Planar => [2, 0, -2],
        }
    }

    /// The factors of W₁ and W₂ in the nominal stress ([`TestMode::response`]) as sums of c λᵖ, (c, p) each.
    fn factors(self) -> [[(f64, i32); 2]; 2] {
        match self {
            TestMode::Uniaxial => [[(2.0, 1), (-2.0, -2)], [(2.0, 0), (-2.0, -3)]],
            TestMode::Equibiaxial => [[(2.0, 1), (-2.0, -5)], [(2.0, 3), (-2.0, -3)]],
            TestMode::Planar => [[(2.0, 1), (-2.0, -3)]; 2],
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
        // The largest of `f` and its root mean square over that: no square is lost to underflow beside what is far larger.
        let size = |f: &dyn Fn(f64, f64) -> f64| {
            let top = pairs.iter().map(|&(p, q)| f(p, q).abs()).fold(0.0, f64::max);
            let squares = pairs.iter().map(|&(p, q)| f(p, q) / top).map(|x| x * x).sum::<f64>();
            if top > 0.0 { (top, (squares / n).sqrt()) } else { (0.0, 0.0) }
        };
        let over = |a: (f64, f64), b: (f64, f64)| (b.0 > 0.0).then(|| a.0 / b.0 * (a.1 / b.1));
        // From the first, so that equal stresses have no spread at all.
        let first = pairs.first().map_or(0.0, |(p, _)| *p);
        let mean = pairs.iter().map(|(p, _)| (p - first) / n).sum::<f64>();
        let (residual, measured, spread) = (size(&|p, q| p - q), size(&|p, _| p), size(&|p, _| p - first - mean));
        Residuals {
            points: pairs.len(),
            rms: residual.0 * residual.1,
            largest: residual.0,
            relative: over(residual, measured),
            r_squared: over(residual, spread).map(|x| 1.0 - x * x),
        }
    }
}

/// The coefficients of the product of two polynomials.
fn product(a: &[f64], b: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; (a.len() + b.len()).saturating_sub(1)];
    for (i, x) in a.iter().enumerate() {
        for (o, y) in out.iter_mut().skip(i).zip(b) {
            *o += x * y;
        }
    }
    out
}

/// (1 + t)ⁿ.
fn power(n: i32) -> Vec<f64> {
    (0..n).fold(vec![1.0], |p, _| product(&p, &[1.0, 1.0]))
}

/// The polynomial with the coefficients `cs`, the constant first, at `x`.
fn horner(cs: impl DoubleEndedIterator<Item = f64>, x: f64) -> f64 {
    cs.rev().fold(0.0, |sum, c| sum * x + c)
}

/// A function of the stretch on one side of the undeformed state, a polynomial in t ≥ 0 over
/// (1 + t)^`den` (λ = 1 + t in tension, 1/(1 + t) in compression).
#[derive(Clone)]
struct Along {
    /// The coefficients, the constant first.
    num: Vec<f64>,
    /// The sums of the magnitudes each coefficient was added up from: what its round-off is relative to.
    size: Vec<f64>,
    den: i32,
}

impl Along {
    /// The sum of c λᵖ over `terms`, `side` 1 in tension and −1 in compression. Its coefficients are small whole
    /// numbers, without round-off.
    fn of(terms: &[(f64, i32)], side: i32) -> Along {
        let den = terms.iter().map(|(_, p)| -p * side).fold(0, i32::max);
        let mut num = Vec::new();
        for (c, p) in terms {
            add_to(&mut num, &product(&power(p * side + den), &[*c]));
        }
        Along { size: num.iter().map(|c: &f64| c.abs()).collect(), num, den }
    }

    fn constant(c: f64) -> Along {
        Along { num: vec![c], size: vec![c.abs()], den: 0 }
    }

    fn times(&self, other: &Along) -> Along {
        Along { num: product(&self.num, &other.num), size: product(&self.size, &other.size), den: self.den + other.den }
    }

    fn plus(&self, other: &Along) -> Along {
        let den = self.den.max(other.den);
        let (ours, theirs) = (power(den - self.den), power(den - other.den));
        let (mut num, mut size) = (product(&self.num, &ours), product(&self.size, &ours));
        add_to(&mut num, &product(&other.num, &theirs));
        add_to(&mut size, &product(&other.size, &theirs));
        Along { num, size, den }
    }

    /// Whether it is positive for every t from `lo` to `hi`, shown by its Taylor expansion about the middle.
    fn positive(&self, lo: f64, hi: f64) -> bool {
        let (middle, half) = (0.5 * (lo + hi), 0.5 * (hi - lo));
        // The expansion's coefficients, by repeated synthetic division.
        let mut taylor = self.num.clone();
        for k in 0..taylor.len() {
            let mut carry = 0.0;
            for c in taylor.iter_mut().skip(k).rev() {
                *c += middle * carry;
                carry = *c;
            }
        }
        let first = taylor.first().copied().unwrap_or(0.0);
        let rest = half * horner(taylor.iter().skip(1).map(|c| c.abs()), half);
        // A coefficient is made by at most six nested products of sums of n terms and shifted by two more roundings a
        // term, each rounding a unit round-off of the magnitudes added.
        let round_off = 8.0 * (self.num.len() + 1) as f64 * f64::EPSILON * horner(self.size.iter().copied(), hi);
        first - rest > round_off
    }

    /// The first t from 0 to `end` where it is not shown to be positive.
    fn first_failure(&self, end: f64) -> Option<f64> {
        let mut intervals = vec![(0.0, end)];
        let mut looked = 0;
        while let Some((lo, hi)) = intervals.pop() {
            looked += 1;
            if self.positive(lo, hi) {
                continue;
            }
            if hi - lo <= RESOLUTION * end || looked >= MAX_INTERVALS {
                return Some(lo);
            }
            let middle = 0.5 * (lo + hi);
            intervals.push((middle, hi));
            intervals.push((lo, middle));
        }
        None
    }
}

/// Add the polynomial `b` to `a`.
fn add_to(a: &mut Vec<f64>, b: &[f64]) {
    if a.len() < b.len() {
        a.resize(b.len(), 0.0);
    }
    for (x, y) in a.iter_mut().zip(b) {
        *x += y;
    }
}

/// The stability of the fitted material in one mode over the data's range of stretch.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Stability {
    pub mode: TestMode,
    /// The stretch nearest 1 where Drucker's condition is not shown to hold: it fails there, or is within the check's
    /// resolution or round-off of failing.
    pub unstable_at: Option<f64>,
    /// The stretch nearest 1 where the nominal stress is not shown to rise with the stretch, in the same sense.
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

    /// (D₁₁ D₂₂ − D₁₂²)/16 and dP/dλ of the module's documentation, on one side of the undeformed state, for the
    /// constants over the largest of them (their signs are the same, and no power overflows).
    fn conditions(&self, mode: TestMode, side: i32) -> (Along, Along) {
        let largest = self.constants.iter().fold(0.0_f64, |m, c| m.max(c.abs()));
        let scale = if largest > 0.0 { largest } else { 1.0 };
        let [c10, c01, c20, c30] = self.constants.map(|c| c / scale);
        let of = |terms: &[(f64, i32)]| Along::of(terms, side);
        let constant = Along::constant;
        let [a, b, c] = mode.squares();
        // I₁ − 3, W₁, W₂ and W₁₁.
        let i = of(&[(1.0, a), (1.0, b), (1.0, c), (-3.0, 0)]);
        let w1 = constant(c10).plus(&constant(2.0 * c20).times(&i)).plus(&constant(3.0 * c30).times(&i.times(&i)));
        let w2 = constant(c01);
        let w11 = constant(2.0 * c20).plus(&constant(6.0 * c30).times(&i));

        let i1 = of(&[(1.0, a), (1.0, b), (1.0, c)]);
        let i2 = of(&[(1.0, a + b), (1.0, b + c), (1.0, c + a)]);
        let pairs = [(a, b, c), (b, c, a), (c, a, b)];
        // `p` (x − y)² summed over the pairs x, y of the squares.
        let sum = |p: &dyn Fn(i32, i32, i32) -> i32| {
            pairs.iter().fold(constant(0.0), |sum, &(x, y, z)| {
                let d = of(&[(1.0, x), (-1.0, y)]);
                sum.plus(&of(&[(1.0, p(x, y, z))]).times(&d.times(&d)))
            })
        };
        let determinant = i2
            .times(&w1.times(&w1))
            .plus(&i1.times(&i2).plus(&constant(-3.0)).times(&w1.times(&w2)))
            .plus(&i1.times(&w2.times(&w2)))
            .plus(&w11.times(&w1.times(&sum(&|_, _, z| z)).plus(&w2.times(&sum(&|x, y, _| x + y)))));

        let slope = |terms: &[(f64, i32)]| of(&terms.iter().map(|&(c, p)| (c * f64::from(p), p - 1)).collect::<Vec<_>>());
        let [first, second] = mode.factors();
        let rise =
            slope(&first).times(&w1).plus(&slope(&second).times(&w2)).plus(&w11.times(&of(&first).times(&slope(&[(1.0, a), (1.0, b), (1.0, c)]))));
        (determinant, rise)
    }

    /// The stability of each mode, measured or not, over the data's whole range of stretch (see the
    /// module's documentation).
    pub fn stability(&self) -> Vec<Stability> {
        let (lo, hi) = self.range;
        let nearest = |failing: Vec<f64>| failing.into_iter().min_by(|a, b| (a - 1.0).abs().total_cmp(&(b - 1.0).abs()));
        TestMode::ALL
            .into_iter()
            .map(|mode| {
                let (mut unstable, mut falling) = (Vec::new(), Vec::new());
                if self.shear_modulus() <= 0.0 {
                    unstable.push(1.0);
                }
                for (side, end) in [(1, hi - 1.0), (-1, 1.0 / lo - 1.0)] {
                    let stretch = |t: f64| if side == 1 { 1.0 + t } else { 1.0 / (1.0 + t) };
                    let (determinant, rise) = self.conditions(mode, side);
                    unstable.extend(determinant.first_failure(end).map(stretch));
                    falling.extend(rise.first_failure(end).map(stretch));
                }
                Stability { mode, unstable_at: nearest(unstable), falling_at: nearest(falling) }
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
        let young = 2.0 * shear * (1.0 + poisson);
        let hyperelastic = match self.law {
            Law::NeoHookean => Hyperelastic::NeoHookean {},
            Law::MooneyRivlin if c10 < 0.0 || c01 < 0.0 => {
                return Err(Error::Invalid(format!(
                    "the fit gives a negative Mooney–Rivlin {}, which the material does not take (both constants are non-negative): add tests of another kind, or fit another model",
                    if c10 < 0.0 { "C10" } else { "C01" }
                )));
            }
            // The material takes C01 up to half the shear modulus Young's modulus gives, which rounds.
            Law::MooneyRivlin => Hyperelastic::MooneyRivlin { c01: c01.min(0.5 * Hyperelastic::moduli(young, poisson).0) },
            Law::Yeoh => Hyperelastic::Yeoh { c20, c30 },
        };
        let elastic = Elastic::Isotropic { young, poisson };
        elastic.validate()?;
        hyperelastic.validate(Hyperelastic::moduli(young, poisson).0)?;
        Ok((elastic, hyperelastic))
    }
}

/// Fit the constants of `law` to the tests by linear least squares in the nominal stress.
///
/// Refused: a stretch or stress out of range, fewer different points (a stretch in one kind of test) than constants, and data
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
            "too few data: the {name} model has {count} constant(s) and needs at least as many different points (a stretch other than 1 in one kind of test), got {}",
            different.len()
        )));
    }
    let Some((solution, round_off)) = least_squares(columns, &stresses) else {
        let why = if law == Law::MooneyRivlin && different.iter().all(|(mode, _)| *mode == TestMode::Planar) {
            "in planar tension C10 and C01 act only as their sum; add uniaxial or equibiaxial data"
        } else {
            "the stretches are too close together; add points at others"
        };
        return Err(Error::Invalid(format!("the data do not determine the {count} {name} constants (rank deficient least squares): {why}")));
    };
    let constants = match (law, solution.as_slice()) {
        (Law::NeoHookean, &[c10]) => [c10, 0.0, 0.0, 0.0],
        (Law::MooneyRivlin, &[c10, c01]) => {
            // Neither sign of a constant means anything within its round-off.
            let settled = |k: usize, c: f64| if round_off.get(k).is_some_and(|r| c.abs() <= *r) { 0.0 } else { c };
            [settled(0, c10), settled(1, c01), 0.0, 0.0]
        }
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
///
/// With it how far round-off may move each unknown: the method is backward stable (Å. Björck, *Solving linear least
/// squares problems by Gram–Schmidt orthogonalization*, BIT 7, 1967), so the scaled unknowns move by the m rows' round-off
/// of |b|, m ε |b|, over the least diagonal of R, which measures how near the columns are to dependent.
fn least_squares(mut columns: Vec<Vec<f64>>, b: &[f64]) -> Option<(Vec<f64>, Vec<f64>)> {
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
    let least = rows.iter().map(|r| r.0).fold(1.0, f64::min);
    let moved = b.len() as f64 * f64::EPSILON * dot(b, b).sqrt() / least;
    Some((x.iter().zip(&scales).map(|(v, scale)| v / scale).collect(), scales.iter().map(|scale| moved / scale).collect()))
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

    /// Residuals of tiny stresses are not lost to underflow, equal stresses have no R², and a constant at the edge of what
    /// the material takes is not refused for the rounding of the moduli.
    #[test]
    fn residuals_and_constants_survive_round_off() {
        let r = Residuals::of(&[(1e-170, 1.1e-170), (2e-170, 1.9e-170)]);
        assert!((r.rms / 1e-171 - 1.0).abs() < 1e-9, "{r:?}");
        assert!((r.relative.unwrap() - (0.02f64 / 5.0).sqrt()).abs() < 1e-9 && r.r_squared.is_some(), "{r:?}");
        // A tiny residual beside a huge stress.
        let mixed = Residuals::of(&[(3.5e153, 3.5e153), (0.0, 1e-10)]);
        assert!((mixed.rms / (1e-10 / 2f64.sqrt()) - 1.0).abs() < 1e-12 && mixed.largest == 1e-10, "{mixed:?}");
        let same = [1.1, 1.2, 1.3].map(|l| (123456.78, 1e5 * l));
        assert_eq!(Residuals::of(&same).r_squared, None);
        let fit = Fit { law: Law::MooneyRivlin, constants: [0.0, 1000.0, 0.0, 0.0], overall: r, tests: Vec::new(), range: (1.0, 2.0) };
        for poisson in [0.0, 0.3, 0.49, 0.499, 0.4995] {
            fit.material(poisson).unwrap_or_else(|e| panic!("{poisson}: {e}"));
        }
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

    /// D₁₁, D₂₂ and D₁₂ of the module's documentation at the squared in-plane stretches `a`, `b`.
    fn tangent(f: &Fit, a: f64, b: f64) -> [f64; 3] {
        let c = 1.0 / (a * b);
        let (w1, w2, w11) = f.derivatives(a + b + c - 3.0);
        let d11 = 4.0 * (a + c) * (w1 + b * w2) + 4.0 * w11 * (a - c) * (a - c);
        let d22 = 4.0 * (b + c) * (w1 + a * w2) + 4.0 * w11 * (b - c) * (b - c);
        let d12 = 4.0 * c * w1 + 4.0 * a * b * w2 + 4.0 * w11 * (a - c) * (b - c);
        [d11, d22, d12]
    }

    /// The least of dP/dλ of a Yeoh material touches zero at one stretch for one C₂₀: just past it the stress falls
    /// over about a thousandth of the stretch, which is found in a range of 0.01 to 100, and just short of it nowhere.
    #[test]
    fn a_narrow_fall_is_found_in_a_wide_range() {
        let (c10, c30) = (1.0, 0.01);
        // By hand, uniaxial: P = f W₁ with f = 2 (λ − λ⁻²), which is also dI₁/dλ.
        let critical = |l: f64| {
            let (f, df, i) = (2.0 * (l - l.powi(-2)), 2.0 * (1.0 + 2.0 * l.powi(-3)), l * l + 2.0 / l - 3.0);
            -(c10 * df + 3.0 * c30 * (df * i * i + 2.0 * f * i * f)) / (2.0 * (df * i + f * f))
        };
        let (at, c20) = (1..900_000).map(|k| 1.0 + 1e-5 * f64::from(k)).map(|l| (l, critical(l))).max_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
        assert!(c20 < 0.0 && at > 1.1 && at < 9.0, "{c20} at {at}");
        let none = Residuals { points: 0, rms: 0.0, largest: 0.0, relative: None, r_squared: None };
        let falling = |c20: f64| {
            let f = Fit { law: Law::Yeoh, constants: [c10, 0.0, c20, c30], overall: none, tests: Vec::new(), range: (0.01, 100.0) };
            f.stability()[0].falling_at
        };
        assert_eq!(falling(c20 * (1.0 - 1e-3)), None);
        let found = falling(c20 * (1.0 + 1e-6)).unwrap();
        assert!((found - at).abs() < 0.02, "{found} against {at}");
    }

    /// The polynomials of the stability check are the tangent's determinant and the slope of the stress.
    #[test]
    fn the_conditions_are_the_determinant_and_the_slope() {
        let none = Residuals { points: 0, rms: 0.0, largest: 0.0, relative: None, r_squared: None };
        // The largest constant is 1, so the conditions are not scaled.
        let f = Fit { law: Law::Yeoh, constants: [1.0, 0.3, -0.05, 0.01], overall: none, tests: Vec::new(), range: (0.5, 2.0) };
        for mode in TestMode::ALL {
            for (side, t) in [(1, 0.0), (1, 0.3), (1, 1.0), (-1, 0.2), (-1, 0.8)] {
                let l: f64 = if side == 1 { 1.0 + t } else { 1.0 / (1.0 + t) };
                let value = |a: &Along| horner(a.num.iter().copied(), t) / (1.0 + t).powi(a.den);
                let (determinant, rise) = f.conditions(mode, side);
                let [d11, d22, d12] = tangent(&f, l.powi(mode.squares()[0]), l.powi(mode.squares()[1]));
                let exact = (d11 * d22 - d12 * d12) / 16.0;
                assert!((value(&determinant) - exact).abs() < 1e-9 * (d11 * d22).abs(), "{mode:?} {l}: {} against {exact}", value(&determinant));
                let h = 1e-6;
                let slope = (f.stress(mode, l + h) - f.stress(mode, l - h)) / (2.0 * h);
                assert!((value(&rise) - slope).abs() < 1e-7 * (1.0 + slope.abs()), "{mode:?} {l}: {} against {slope}", value(&rise));
            }
        }
    }

    /// A Mooney–Rivlin fit of neo-Hookean data gives C₀₁ = 0, not what round-off leaves with either sign.
    #[test]
    fn a_constant_that_is_round_off_is_zero() {
        for scale in [1.0, 0.7, 1.3, 1.9] {
            let f = fit(Law::MooneyRivlin, &[data(TestMode::Uniaxial, &STRETCHES, NEO.map(|c| scale * c))]).unwrap();
            assert_eq!(f.constants[1], 0.0, "{:?}", f.constants);
            f.material(0.499).unwrap();
        }
        // One the data do determine stays, however small beside the other.
        let small = [0.2e6, 0.2e-3, 0.0, 0.0];
        let f = fit(Law::MooneyRivlin, &[data(TestMode::Uniaxial, &STRETCHES, small)]).unwrap();
        assert!((f.constants[1] / small[1] - 1.0).abs() < 1e-4, "{:?}", f.constants);
    }

    /// The tangent of the module's documentation against central differences of the Kirchhoff stress in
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
            let [d11, d22, d12] = tangent(&f, (2.0_f64 * e1).exp(), (2.0_f64 * e2).exp());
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
