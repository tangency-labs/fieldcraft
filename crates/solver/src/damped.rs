//! Damped natural frequencies: the free vibration of a structure with its dashpots and Rayleigh
//! damping, on the supports of a frequency step.
//!
//! u(t) = Re(U e^{λt}) solves M ü + C u̇ + K u = 0 when
//!
//! ```text
//! (λ² M + λ C + K) U = 0,   C = αM + βK + C_d
//! ```
//!
//! with C_d the dashpots ([`crate::discrete`]). A pair λ = −ζω ± iω√(1 − ζ²) is a mode that swings
//! at the damped frequency Im λ / 2π and dies away with the damping ratio ζ = −Re λ / |λ|; a real λ
//! is a motion that creeps back without swinging, at the rate −λ (F. Tisseur, K. Meerbergen, *The
//! quadratic eigenvalue problem*, SIAM Review 43 (2001) 235–286; L. Meirovitch, *Fundamentals of
//! Vibrations*, McGraw-Hill 2001, §7.15 for the damped modes of a discrete system).
//!
//! **Rayleigh damping alone** leaves the undamped modes φ as they are, each with
//! λ² + (α + βω²) λ + ω² = 0 (T. K. Caughey, *Classical normal modes in damped linear dynamic
//! systems*, J. Appl. Mech. 27 (1960) 269–271), so the roots are exact in the undamped ones.
//!
//! **Dashpots** couple the undamped modes. Two steps find the damped ones:
//!
//! 1. *Reduction.* The problem is projected on the lowest undamped modes φ and, for each, the
//!    static shape (K − σM)⁻¹ C_d φ under the force its dashpots exert: a concentrated force bends
//!    the structure locally, which a truncated sum of modes represents poorly (R. R. Craig, A. J.
//!    Kurdila, *Fundamentals of Structural Dynamics*, 2nd ed., Wiley 2006, §11.4, the
//!    mode-acceleration method). The small problem is linearised to first order (Tisseur &
//!    Meerbergen 2001, §3.4) and solved whole ([`crate::schur`]).
//! 2. *Refinement.* Each pair wanted is improved on the whole matrices by inverse iteration,
//!    Q(λ) w = Q′(λ) u with Q(λ) = λ²M + λC + K, on the complex-symmetric LDLᵀ ([`crate::ldlt`])
//!    (P. Lancaster, *Lambda-Matrices and Vibrating Systems*, Pergamon 1966, ch. 5). λ is then the
//!    nearer root of the real quadratic (wᴴMw) λ² + (wᴴCw) λ + wᴴKw = 0, which every damped mode
//!    satisfies: its kinetic, dissipated and strain energy. So the result does not carry the
//!    reduction's error; how far the reduction was off is reported.
//!
//! Rigid-body motions that no dashpot resists have λ = 0 and are counted, not listed. A prescribed
//! motion is held at zero. The numbers are the same bit for bit on any number of threads.

use fieldcraft_model::{Damping, Model, Procedure, Resolved};
use num_complex::Complex64;

use crate::analysis::{
    Assembled, BLOCK, MassKind, RIGID_SHIFT, Setup, ShiftInvert, TOLERANCE, assemble, budget, factor_error, factor_raw, lanczos_basis, pattern,
    reduction, split,
};
use crate::cholesky::{FactorError, Symbolic, UpperColumns};
use crate::constraints::Reduction;
use crate::eigen::{Wanted, lanczos, symmetric_eigen};
use crate::ldlt::LdltFactor;
use crate::schur::eigen;
use crate::sparse::Csr;
use crate::system::{Mesh, inelastic_warnings};
use crate::{Error, Limits, Result};

/// Most damped modes of one solve: the small problem is dense, with up to 8 × this many unknowns
/// (and a few), and each mode takes a few complex factorizations.
pub const MAX_MODES: usize = 60;

/// Undamped modes taken beyond twice those asked for: damping can reorder modes, and the few above
/// the last one wanted carry most of what the reduction leaves out.
const EXTRA_MODES: usize = 8;

/// Most undamped modes the search goes on to when the lowest are damped beyond critical: as many as
/// the largest request takes, which keeps the dense problem to its size.
const MAX_UNDAMPED: usize = 2 * MAX_MODES + EXTRA_MODES;

/// Steps of inverse iteration one mode may take. It converges quadratically, so two or three are usual.
const MAX_STEPS: usize = 12;

/// Relative change of λ at which the iteration has converged: with quadratic convergence the next
/// change would be below round-off.
const CONVERGED: f64 = 1e-10;

/// How far off an eigenvalue Q is factored, relative to it, when at the eigenvalue it is singular to
/// round-off: the first that factors. A slow or low mode's own terms are small beside the
/// stiffness, so it takes a larger step to leave the round-off of K. The iteration still closes in
/// on the same mode, its error falling by about this factor at each step.
const NUDGES: [f64; 4] = [CONVERGED, 1e-8, 1e-6, 1e-4]; // unit-factors: relative changes, not conversions

/// A change that no longer shrinks has met the round-off of the matrices: accepted below this, and
/// warned of above it.
const STALLED: f64 = 1e-6; // unit-factors: a relative change, not a conversion

/// The largest backward error of a pair that is accepted without a warning: the pair is exact for
/// matrices changed by this share of their size (F. Tisseur, *Backward error and condition of
/// polynomial eigenvalue problems*, Linear Algebra Appl. 309 (2000) 339–361). λ can stand still
/// while the shape has yet to settle, so the iteration goes on until both have.
const SHAPE: f64 = 1e-6; // unit-factors: a relative residual, not a conversion

/// What to solve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DampedInput {
    /// Rayleigh damping; a structural loss factor is refused.
    pub damping: Damping,
    /// Damped modes wanted, lowest |λ| first.
    pub modes: usize,
    pub mass: MassKind,
}

/// A mode that swings while it dies away.
#[derive(Debug, Clone, PartialEq)]
pub struct DampedMode {
    /// Im λ / 2π, cycles per time unit.
    pub frequency: f64,
    /// |λ| / 2π, cycles per time unit.
    pub natural_frequency: f64,
    /// ζ = −Re λ / |λ|.
    pub damping: f64,
    /// −Re λ, per time unit: the amplitude falls as e^{−rate·t}.
    pub decay_rate: f64,
    /// The translations at [`DampedResult::labels`], relative to the largest one, which is 1.
    pub shape: Vec<[Complex64; 3]>,
}

/// The damped modes of a step's supports.
#[derive(Debug, Clone, PartialEq)]
pub struct DampedResult {
    pub step: String,
    /// The labels of the nodes, then of the coupled reference points, as the shapes list them.
    pub labels: Vec<u32>,
    /// Lowest |λ| first.
    pub modes: Vec<DampedMode>,
    /// The rates −λ of the motions that creep back without swinging, slowest first: those found
    /// with |λ| up to the last mode's.
    pub creeping: Vec<f64>,
    /// Rigid-body motions that nothing resists, which are left out.
    pub rigid: usize,
    /// Shapes the reduction used.
    pub basis: usize,
    /// The largest relative difference between a reduced eigenvalue and the refined one.
    pub basis_change: f64,
    pub equations: usize,
    pub warnings: Vec<String>,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn product(a: &Csr, x: &[f64]) -> Vec<f64> {
    let mut y = vec![0.0; a.n];
    a.mul(x, &mut y);
    y
}

/// A u for a real A.
fn apply(a: &Csr, u: &[Complex64]) -> Vec<Complex64> {
    let part = |f: fn(&Complex64) -> f64| product(a, &u.iter().map(f).collect::<Vec<_>>());
    part(|z| z.re).into_iter().zip(part(|z| z.im)).map(|(re, im)| Complex64::new(re, im)).collect()
}

/// aᴴ b.
fn inner(a: &[Complex64], b: &[Complex64]) -> Complex64 {
    a.iter().zip(b).map(|(x, y)| x.conj() * y).sum()
}

fn abs(z: Complex64) -> f64 {
    z.norm_sqr().sqrt()
}

/// |x|ᵀ |A| |x|: the size of the terms xᵀAx sums, so that ε times it is its round-off.
fn size(a: &Csr, x: &[f64]) -> f64 {
    (0..a.n)
        .zip(x)
        .map(|(r, xr)| {
            let (columns, values) = a.row(r);
            xr.abs() * columns.iter().zip(values).map(|(c, v)| v.abs() * x.get(*c).map_or(0.0, |v| v.abs())).sum::<f64>()
        })
        .sum()
}

/// The roots of a λ² + b λ + c for a > 0 and b, c ≥ 0 (energies, so at worst a round-off below
/// zero): a conjugate pair, the one above the real axis first, or two real ones, the slow one
/// first, without cancellation.
fn roots(a: f64, b: f64, c: f64) -> [Complex64; 2] {
    let (b, c) = (b.max(0.0), c.max(0.0));
    let (square, product) = (b * b, 4.0 * a * c);
    let held = |product: f64, factor: f64| product.is_normal() || factor == 0.0;
    let (swings, root) = if held(square, b) && held(product, c) {
        let d = square - product;
        (d < 0.0, d.abs().sqrt())
    } else {
        // The products leave the range of a number where the roots may not: b² − 4ac in two factors.
        let r = 2.0 * a.sqrt() * c.sqrt();
        (b < r, (b - r).abs().sqrt() * (b + r).sqrt())
    };
    if swings {
        let z = Complex64::new(-b / (2.0 * a), root / (2.0 * a));
        return [z, z.conj()];
    }
    let q = -0.5 * (b + root);
    let slow = if q == 0.0 { 0.0 } else { c / q };
    [Complex64::from(slow), Complex64::from(q / a)]
}

/// The matrices over the free equations, on one pattern, with C = αM + βK + C_d whole.
struct Pencil {
    k: Csr,
    m: Csr,
    c: Csr,
}

/// An eigenvalue with its vector, uᴴ M u = 1.
struct Root {
    lambda: Complex64,
    u: Vec<Complex64>,
    /// The relative change of the last step.
    change: f64,
    /// The pair's backward error, [`backward_error`].
    residual: f64,
}

/// The largest row sum of |A|, its ∞-norm.
fn row_norm(a: &Csr) -> f64 {
    (0..a.n).map(|r| a.row(r).1.iter().map(|v| v.abs()).sum::<f64>()).fold(0.0, f64::max)
}

/// ‖(λ²M + λC + K) u‖ / ((|λ|²‖M‖ + |λ|‖C‖ + ‖K‖) ‖u‖) in the ∞-norm (Tisseur 2000, eq. 2.3, with
/// each matrix its own weight); `norms` are those of K, M and C.
fn backward_error(pencil: &Pencil, norms: [f64; 3], lambda: Complex64, u: &[Complex64]) -> f64 {
    let square = lambda * lambda;
    let sums = apply(&pencil.k, u).into_iter().zip(apply(&pencil.m, u)).zip(apply(&pencil.c, u));
    let left = sums.map(|((k, m), c)| abs(square * m + lambda * c + k)).fold(0.0, f64::max);
    let [k, m, c] = norms;
    let size = (abs(square) * m + abs(lambda) * c + k) * u.iter().map(|z| abs(*z)).fold(0.0, f64::max);
    if left == 0.0 { 0.0 } else { left / size }
}

/// The complex factorizations of Q(λ), on one symbolic factorization.
struct Refiner<'a> {
    pencil: &'a Pencil,
    symbolic: Symbolic,
    upper: [UpperColumns; 3],
}

impl Refiner<'_> {
    fn factor(&self, lambda: Complex64) -> std::result::Result<LdltFactor<Complex64>, FactorError> {
        let [k, m, c] = &self.upper;
        let square = lambda * lambda;
        let val = k.val.iter().zip(&m.val).zip(&c.val).map(|((k, m), c)| square * *m + lambda * *c + *k).collect();
        LdltFactor::from_symbolic(&self.symbolic, &UpperColumns { n: k.n, ptr: k.ptr.clone(), idx: k.idx.clone(), val })
    }

    /// Inverse iteration from the reduction's pair.
    fn refine(&self, start: Complex64, mut u: Vec<Complex64>) -> std::result::Result<Root, RefineError> {
        let Pencil { k, m, c } = self.pencil;
        let norms = [k, m, c].map(row_norm);
        let mut residual = f64::INFINITY;
        let mut lambda = start;
        let mut last = f64::INFINITY;
        for _ in 0..MAX_STEPS {
            fieldcraft_model::progress::check().map_err(|e| RefineError::Solver(e.into()))?;
            // At critical damping the two roots of a shape meet, and Q′(λ)u vanishes with Q(λ)u: what is left of it
            // points anywhere. Mu then stands in for it, the right side of plain inverse iteration.
            let inertia = apply(m, &u);
            let largest = |sizes: &mut dyn Iterator<Item = f64>| sizes.fold(0.0, f64::max);
            let terms: Vec<[Complex64; 2]> = inertia.iter().zip(apply(c, &u)).map(|(m, c)| [2.0 * lambda * m, c]).collect();
            let mut w: Vec<Complex64> = terms.iter().map(|[m, c]| m + c).collect();
            if largest(&mut w.iter().map(|z| abs(*z))) <= STALLED * largest(&mut terms.iter().map(|[m, c]| abs(*m) + abs(*c))) {
                w = inertia;
            }
            // At an eigenvalue to the last digit Q is singular; one a hair off it serves as well,
            // since the solution is along the eigenvector all the same.
            let mut factor = self.factor(lambda);
            for nudge in NUDGES {
                if !matches!(factor, Err(FactorError::Singular { .. })) {
                    break;
                }
                factor = self.factor(lambda * (1.0 + nudge));
            }
            let factor = factor.map_err(RefineError::Factor)?;
            factor.solve(&mut w).map_err(RefineError::Solver)?;
            drop(factor);
            // The solution is as large as λ is close: scaled before it is squared.
            let largest = w.iter().fold(0.0f64, |a, z| a.max(z.re.abs()).max(z.im.abs()));
            if !(largest.is_finite() && largest > 0.0) || w.iter().any(|z| !(z.re.is_finite() && z.im.is_finite())) {
                return Err(RefineError::Lost);
            }
            for z in &mut w {
                *z /= largest;
            }
            let energy = |a: &Csr| inner(&w, &apply(a, &w)).re;
            let mass = energy(m);
            if !(mass > 0.0) {
                return Err(RefineError::Lost);
            }
            let [p, q] = roots(mass, energy(c), energy(k));
            let next = if abs(q - lambda) < abs(p - lambda) { q } else { p };
            if !(next.re.is_finite() && next.im.is_finite()) {
                return Err(RefineError::Lost);
            }
            let scale = mass.sqrt();
            for z in &mut w {
                *z /= scale;
            }
            u = w;
            let change = if next == lambda { 0.0 } else { abs(next - lambda) / abs(next).max(f64::MIN_POSITIVE) };
            lambda = next;
            residual = backward_error(self.pencil, norms, lambda, &u);
            let done = (change <= CONVERGED || (change <= STALLED && change >= last)) && residual <= SHAPE;
            last = change;
            if done {
                break;
            }
        }
        Ok(Root { lambda, u, change: last, residual })
    }
}

enum RefineError {
    Factor(FactorError),
    Solver(Error),
    /// The iteration lost its vector.
    Lost,
}

/// Add `x` to the basis, made M-orthogonal to it (Gram–Schmidt, twice) and of unit mass; a vector
/// the basis already holds, to about half the digits, is left out.
fn extend(basis: &mut Vec<Vec<f64>>, masses: &mut Vec<Vec<f64>>, m: &Csr, mut x: Vec<f64>) {
    let before = dot(&x, &product(m, &x)).max(0.0).sqrt();
    for _ in 0..2 {
        for (v, mv) in basis.iter().zip(masses.iter()) {
            let h = dot(&x, mv);
            for (a, b) in x.iter_mut().zip(v) {
                *a -= h * b;
            }
        }
    }
    let length = dot(&x, &product(m, &x)).max(0.0).sqrt();
    if !(length > 1e-8 * before) || !length.is_finite() {
        return;
    }
    for a in &mut x {
        *a /= length;
    }
    masses.push(product(m, &x));
    basis.push(x);
}

/// The translations of `u` at every node and coupled reference point, over the largest of them (or,
/// when only rotations move, over the largest rotation).
fn shape(u: &[Complex64], red: &Reduction, mesh: &Mesh) -> Vec<[Complex64; 3]> {
    let part = |f: fn(&Complex64) -> f64| split(&red.expand(&u.iter().map(f).collect::<Vec<_>>(), false), mesh);
    let ((tr, rr, pr), (ti, ri, pi)) = (part(|z| z.re), part(|z| z.im));
    let join = |re: &[f64; 3], im: &[f64; 3]| std::array::from_fn::<_, 3, _>(|i| Complex64::new(re[i], im[i]));
    let head = |v: &[f64; 6]| [v[0], v[1], v[2]];
    let tail = |v: &[f64; 6]| [v[3], v[4], v[5]];
    let mut moved: Vec<[Complex64; 3]> = tr.iter().zip(&ti).map(|(a, b)| join(a, b)).collect();
    moved.extend(pr.iter().zip(&pi).map(|(a, b)| join(&head(a), &head(b))));
    let largest =
        |v: &mut dyn Iterator<Item = [Complex64; 3]>| v.flatten().fold(Complex64::ZERO, |a, z| if z.norm_sqr() > a.norm_sqr() { z } else { a });
    let mut by = largest(&mut moved.iter().copied());
    if by == Complex64::ZERO {
        let mut turned = rr.iter().zip(&ri).map(|(a, b)| join(a, b)).chain(pr.iter().zip(&pi).map(|(a, b)| join(&tail(a), &tail(b))));
        by = largest(&mut turned);
    }
    if by != Complex64::ZERO {
        for z in moved.iter_mut().flatten() {
            *z /= by;
        }
    }
    moved
}

/// The undamped modes the reduction starts from.
struct Undamped {
    /// ω² and φ of the elastic modes, lowest first, φᵀMφ = 1.
    elastic: Vec<(f64, Vec<f64>)>,
    rigid: Vec<Vec<f64>>,
}

/// Part the modes that strain the structure from rigid-body motions: those whose strain energy is
/// within the error of the Lanczos eigenvalue (a relative [`TOLERANCE`] of its distance from the
/// shift, which is all there is for a rigid motion) or the round-off of the product itself.
fn undamped(k: &Csr, shift: f64, values: Vec<f64>, vectors: Vec<Vec<f64>>) -> Undamped {
    let mut out = Undamped { elastic: Vec::new(), rigid: Vec::new() };
    for (value, phi) in values.into_iter().zip(vectors) {
        let noise = 100.0 * (TOLERANCE * shift.abs() + f64::EPSILON * size(k, &phi));
        if shift != 0.0 && value.abs() <= noise { out.rigid.push(phi) } else { out.elastic.push((value.max(0.0), phi)) }
    }
    out
}

/// How many of the undamped modes swing under the damping of their own shape, c = φᵀCφ: c² < 4ω². And whether a
/// mode above the last of them still may: c is no less than α + βω², which stays above 2ω from the second root of
/// βω² − 2ω + α on.
fn swing(elastic: &[(f64, Vec<f64>)], dashpots: &Csr, alpha: f64, beta: f64) -> (usize, bool) {
    let rayleigh = |square: f64| alpha + beta * square;
    let count = elastic.iter().filter(|(square, phi)| rayleigh(*square) + dot(phi, &product(dashpots, phi)) < 2.0 * square.sqrt()).count();
    let past = elastic.last().is_some_and(|(square, _)| beta * square.sqrt() >= 1.0 && rayleigh(*square) >= 2.0 * square.sqrt());
    (count, !past)
}

/// Refuse a reduction whose vectors would not fit the store: `shapes` and the static shapes under the forces of up
/// to `loaded` of them, each with its mass product.
fn check_store(neq: usize, shapes: usize, loaded: usize, limits: &Limits) -> Result<()> {
    let entries = neq.saturating_mul(2).saturating_mul(shapes.saturating_add(loaded));
    if entries > limits.max_store_entries() {
        return Err(Error::Limit(format!(
            "the damped modes are reduced to {} shapes of {neq} equations, {entries} entries with their mass products; the limit is {} (ask for fewer modes, or raise max_factor_entries)",
            shapes.saturating_add(loaded),
            limits.max_store_entries()
        )));
    }
    Ok(())
}

/// Turn the rigid-body motions so that each is either resisted by the dashpots or not at all, and
/// return the resisted ones with how many are not: those are exactly uncoupled from everything else,
/// and their double λ = 0 would be the one ill-conditioned eigenvalue of the small problem.
fn resisted(rigid: &[Vec<f64>], c: &Csr) -> Result<(Vec<Vec<f64>>, usize)> {
    let n = rigid.len();
    if n == 0 {
        return Ok((Vec::new(), 0));
    }
    let products: Vec<Vec<f64>> = rigid.iter().map(|x| product(c, x)).collect();
    let work: Vec<f64> = rigid.iter().flat_map(|x| products.iter().map(|y| dot(x, y))).collect();
    // The round-off of the products and of the eigenvalues ([`undamped`]): a dashpot weaker than
    // another by less than that still resists its motion.
    let noise = 100.0 * f64::EPSILON * rigid.iter().map(|x| size(c, x)).fold(0.0, f64::max);
    let (values, turns) = symmetric_eigen(&work, n)?;
    let mut out = Vec::new();
    for (j, value) in values.iter().enumerate() {
        if *value > noise {
            let mut x = vec![0.0; c.n];
            for (i, phi) in rigid.iter().enumerate() {
                let t = turns.get(i * n + j).copied().unwrap_or(0.0);
                for (a, b) in x.iter_mut().zip(phi) {
                    *a += t * b;
                }
            }
            out.push(x);
        }
    }
    let free = n - out.len();
    Ok((out, free))
}

/// Whether the shape in the first `m` terms of `y`, an eigenvector of the linearised matrix `a` =
/// [0 I; −K −C] (unit mass), swings by its own energies: (qᴴCq)² < 4 (qᴴq)(qᴴKq), by more than the
/// relative round-off `error`.
fn swinging(a: &[f64], m: usize, y: &[Complex64], error: f64) -> bool {
    let q = y.get(..m).unwrap_or_default();
    let energy = |from: usize| -> f64 {
        let rows = a.chunks_exact(2 * m).skip(m).zip(q);
        rows.map(|(row, qi)| -(qi.conj() * row.iter().skip(from).zip(q).map(|(a, qj)| *a * *qj).sum::<Complex64>()).re).sum()
    };
    let (mass, stiffness, damping) = (q.iter().map(|z| z.norm_sqr()).sum::<f64>(), energy(0), energy(m));
    let (critical, damped) = (4.0 * mass * stiffness, damping * damping);
    critical - damped > error * (critical + damped)
}

/// The eigenvalues above the real axis and the real ones of the problem reduced to `basis`, whose
/// first `rigid` vectors are rigid-body motions, each with its vector over the free equations.
fn reduced(pencil: &Pencil, basis: &[Vec<f64>], rigid: usize) -> Result<Vec<(Complex64, Vec<Complex64>)>> {
    let m = basis.len();
    let project = |a: &Csr| -> Vec<f64> {
        let products: Vec<Vec<f64>> = basis.iter().map(|x| product(a, x)).collect();
        let mut out = vec![0.0; m * m];
        for i in 0..m {
            for j in 0..=i {
                let v = dot(&basis[i], &products[j]);
                out[i * m + j] = v;
                out[j * m + i] = v;
            }
        }
        out
    };
    let (mut k, c) = (project(&pencil.k), project(&pencil.c));
    // Rigid motions strain nothing: the products are round-off.
    for i in 0..m {
        for j in 0..m {
            if i < rigid || j < rigid {
                k[i * m + j] = 0.0;
            }
        }
    }
    // Time in units of the fastest shape's, so that both halves of the matrix are of one size.
    let rate = (0..m).map(|i| k[i * m + i]).fold(0.0, f64::max).sqrt();
    let rate = if rate > 0.0 { rate } else { (0..m).map(|i| c[i * m + i]).fold(0.0, f64::max) };
    if !(rate.is_finite() && rate > 0.0) {
        return Err(Error::Singular("the model has neither stiffness nor damping on what moves".into()));
    }
    // d/dt [q, q̇/rate] = rate · A [q, q̇/rate].
    let n = 2 * m;
    let mut a = vec![0.0; n * n];
    for i in 0..m {
        a[i * n + m + i] = 1.0;
        for j in 0..m {
            a[(m + i) * n + j] = -k[i * m + j] / (rate * rate);
            a[(m + i) * n + m + j] = -c[i * m + j] / rate;
        }
    }
    let mut pairs = eigen(&a, n)?;
    pairs.sort_by(|x, y| x.0.norm_sqr().total_cmp(&y.0.norm_sqr()).then(x.0.re.total_cmp(&y.0.re)).then(x.0.im.total_cmp(&y.0.im)));
    // Each resisted rigid motion has the simple eigenvalue 0 (stay displaced) besides its decay.
    // An imaginary part within the QR algorithm's error is a real eigenvalue's, unless the shape's
    // own energies say it swings: one stiff dashpot makes that error larger than a whole mode
    // that it does not touch.
    let error = 10.0 * f64::EPSILON * n as f64;
    let real = error * a.iter().map(|x| x * x).sum::<f64>().sqrt();
    let swings = |mu: Complex64, y: &[Complex64]| mu.im.abs() > real || (mu.im != 0.0 && swinging(&a, m, y, error));
    Ok(pairs
        .into_iter()
        .skip(rigid)
        .filter_map(|(mu, y)| match swings(mu, &y) {
            true => (mu.im > 0.0).then_some((mu, y)),
            false => Some((Complex64::from(mu.re), y)),
        })
        .map(|(mu, y)| {
            let lambda = rate * mu;
            let mut u = vec![Complex64::ZERO; pencil.k.n];
            for (x, t) in basis.iter().zip(&y) {
                for (a, b) in u.iter_mut().zip(x) {
                    *a += *t * *b;
                }
            }
            (lambda, u)
        })
        .collect())
}

fn check_input(input: &DampedInput) -> Result<()> {
    input.damping.validate()?;
    if input.damping.structural != 0.0 {
        return Err(Error::NotSupported(
            "a structural loss factor in damped modes: it is defined for a steady vibration, not one that dies away; use the harmonic step, or Rayleigh damping".into(),
        ));
    }
    if !(1..=MAX_MODES).contains(&input.modes) {
        return Err(Error::Invalid(format!("the number of damped modes is 1 to {MAX_MODES}, got {}", input.modes)));
    }
    Ok(())
}

/// The damped modes of the model on the supports of a frequency step (the step named `step`, or the
/// model's only one). The step's own number of modes and range are not used.
pub fn solve_damped(model: &Model, step: Option<&str>, input: &DampedInput, limits: &Limits) -> Result<DampedResult> {
    fieldcraft_model::progress::check()?;
    check_input(input)?;
    let resolved: Resolved = model.resolve()?;
    let step = model.select_step(step, |p| matches!(p, Procedure::Frequency { .. }), "frequency")?;
    crate::system::refuse_contact(model, "damped frequency")?;
    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    let mut warnings: Vec<String> = resolved.warnings.iter().map(ToString::to_string).chain(mesh.warnings.iter().cloned()).collect();
    warnings.extend(inelastic_warnings(model));
    warnings.extend(fieldcraft_model::initial::left_out(model, step));
    let labels: Vec<u32> = mesh.labels.iter().copied().chain(mesh.points.iter().map(|p| p.label)).collect();
    let values = labels.len().saturating_mul(6).saturating_mul(input.modes);
    if values > limits.max_result_values {
        return Err(Error::Limit(format!(
            "{} damped mode shapes keep {values} values; the limit is {} (ask for fewer modes or raise max_result_values)",
            input.modes, limits.max_result_values
        )));
    }

    let graph = pattern(&mesh);
    let setup = Setup { model, resolved: &resolved, mesh: &mesh, step, sector: None };
    let red = reduction(&setup, false, &graph, budget(limits, &mesh, &graph, 3), &mut warnings)?;
    let neq = red.neq();
    if neq == 0 {
        return Err(Error::Invalid("every degree of freedom is held; there is nothing to vibrate".into()));
    }
    let Assembled { k, m } = assemble(&mesh, &graph, Some(input.mass))?;
    let m = m.ok_or_else(|| Error::Internal("mass matrix".into()))?;
    let mut c = graph.zero_matrix(&mesh.layout);
    mesh.discrete.add_damping(&mut c)?;
    let [k, m, dashpots] = red.reduce([&k, &m, &c])?;
    drop(c);
    if [&m, &dashpots].iter().any(|x| x.ptr != k.ptr || x.idx != k.idx) {
        return Err(Error::Internal("the stiffness, mass and damping patterns differ".into()));
    }
    fieldcraft_model::progress::check()?;

    // The undamped modes, as `solve_frequency` finds them.
    let (shift, factor) = match factor_raw(&k, limits) {
        Ok(f) => (0.0, f),
        Err(FactorError::NotPositiveDefinite { .. }) => {
            let (tk, tm): (f64, f64) = (k.diagonal().iter().sum(), m.diagonal().iter().sum());
            if !(tk > 0.0 && tm > 0.0) {
                return Err(Error::Singular("the stiffness or mass has no positive diagonal".into()));
            }
            let s = -RIGID_SHIFT * tk / tm;
            (s, factor_raw(&k.add_scaled(-s, &m)?, limits).map_err(|e| factor_error(e, &mesh, &red))?)
        }
        Err(e) => return Err(factor_error(e, &mesh, &red)),
    };
    let Damping { alpha, beta, .. } = input.damping;
    let space = lanczos_basis(limits, neq);
    let mut count = (2 * input.modes + EXTRA_MODES).min(neq);
    // Half the Lanczos space, which the last ones converge in.
    let most = MAX_UNDAMPED.min(neq).min(space / 2).max(count);
    // Mass-proportional damping holds the lowest modes most: where too few swing, the ones above them may.
    let (Undamped { elastic, rigid }, more) = loop {
        let wanted = Wanted { count, min: f64::NEG_INFINITY, max: f64::INFINITY };
        let pairs = lanczos(&ShiftInvert { m: &m, factor: &factor }, shift, wanted, BLOCK, space, TOLERANCE)?;
        let found = undamped(&k, shift, pairs.values, pairs.vectors);
        let (swinging, above) = swing(&found.elastic, &dashpots, alpha, beta);
        let more = swinging < input.modes && above && count < neq;
        if !more || count >= most {
            break (found, more);
        }
        count = (2 * count).min(most);
    };
    if more {
        warnings.push(format!(
            "the lowest {count} undamped modes were searched, and damping holds too many of them from swinging: modes above them may still swing"
        ));
    }

    let coupled = dashpots.val.iter().any(|v| *v != 0.0);
    if !coupled && input.damping.is_undamped() {
        warnings.push("the model has no dashpots and the command no alpha or beta: these are the undamped modes".into());
    }
    let mut found: Vec<Root> = Vec::new();
    let (basis_size, mut basis_change, free) = if coupled {
        let (moving, free) = resisted(&rigid, &dashpots)?;
        let shapes = moving.len() + elastic.len();
        let touched = (0..neq).filter(|r| dashpots.row(*r).1.iter().any(|v| *v != 0.0)).count();
        check_store(neq, shapes, shapes.min(touched), limits)?;
        let mut basis: Vec<Vec<f64>> = Vec::new();
        let mut masses: Vec<Vec<f64>> = Vec::new();
        for x in moving {
            extend(&mut basis, &mut masses, &m, x);
        }
        let kept_rigid = basis.len();
        for (_, phi) in elastic {
            extend(&mut basis, &mut masses, &m, phi);
        }
        // The static shape under the force the dashpots exert in each.
        let mut forced: Vec<Vec<f64>> = basis.iter().map(|x| product(&dashpots, x)).filter(|f| f.iter().any(|v| *v != 0.0)).collect();
        factor.solve_many(&mut forced.iter_mut().map(Vec::as_mut_slice).collect::<Vec<_>>())?;
        for x in forced {
            extend(&mut basis, &mut masses, &m, x);
        }
        drop((factor, masses));
        let mut c = dashpots;
        for ((c, m), k) in c.val.iter_mut().zip(&m.val).zip(&k.val) {
            *c += alpha * m + beta * k;
        }
        let pencil = Pencil { k, m, c };
        let candidates = reduced(&pencil, &basis, kept_rigid)?;
        let size = basis.len();
        drop(basis);
        // The lowest that swing, and of those that do not, the ones no faster than the last of them.
        let swinging = candidates.iter().filter(|(l, _)| l.im > 0.0).take(input.modes);
        let limit = match swinging.clone().count() {
            n if n == input.modes => swinging.last().map_or(f64::INFINITY, |(l, _)| abs(*l)),
            _ => f64::INFINITY,
        };
        let (mut swings, mut creeps) = (0, 0);
        let chosen: Vec<_> = candidates
            .into_iter()
            .filter(|(l, _)| {
                let count = if l.im > 0.0 { &mut swings } else { &mut creeps };
                *count += 1;
                *count <= input.modes && abs(*l) <= limit
            })
            .collect();
        let upper = [&pencil.k, &pencil.m, &pencil.c].map(UpperColumns::from_symmetric);
        let symbolic = Symbolic::new(&upper[0], limits.max_factor_entries / 2).map_err(|e| match e {
            FactorError::TooLarge { entries, .. } => Error::factor_limit(entries.saturating_mul(2), limits.max_factor_entries),
            e => factor_error(e, &mesh, &red),
        })?;
        let refiner = Refiner { pencil: &pencil, symbolic, upper };
        fieldcraft_model::progress::stage("Damped mode", Some(chosen.len() as f64), "");
        let mut change = 0.0f64;
        for (i, (start, u)) in chosen.into_iter().enumerate() {
            let root = refiner.refine(start, u).map_err(|e| match e {
                RefineError::Factor(e) => factor_error(e, &mesh, &red),
                RefineError::Solver(e) => e,
                RefineError::Lost => Error::NotConverged(format!("the damped mode near {} Hz lost its shape", abs(start) / std::f64::consts::TAU)),
            })?;
            change = change.max(abs(root.lambda - start) / abs(root.lambda).max(f64::MIN_POSITIVE));
            if !(root.change <= STALLED) {
                warnings.push(format!(
                    "the damped mode near {} Hz still moved by {:.1e} of itself after {MAX_STEPS} steps: it is close to critical damping, or to another mode of the same shape",
                    abs(root.lambda) / std::f64::consts::TAU,
                    root.change
                ));
            } else if !(root.residual <= SHAPE) {
                warnings.push(format!(
                    "the shape of the damped mode near {} Hz leaves {:.1e} of the forces it is balanced from after {MAX_STEPS} steps: its frequency has settled, its shape is approximate",
                    abs(root.lambda) / std::f64::consts::TAU,
                    root.residual
                ));
            }
            // Two starts that end at one mode are that mode once, unless its own two roots meet there: they are
            // |2λ + uᴴCu| apart.
            let mu = apply(&pencil.m, &root.u);
            let near = STALLED * abs(root.lambda);
            let same = found.iter().filter(|r| abs(r.lambda - root.lambda) <= near && inner(&r.u, &mu).norm_sqr() > 1.0 - STALLED).count();
            let critical = abs(2.0 * root.lambda + inner(&root.u, &apply(&pencil.c, &root.u))) <= near;
            if same > usize::from(critical) {
                warnings.push(format!(
                    "two reduced modes near {} Hz refined to the same one: another mode near it may be missing; ask for more modes",
                    abs(root.lambda) / std::f64::consts::TAU
                ));
            } else {
                found.push(root);
            }
            fieldcraft_model::progress::count((i + 1) as f64);
        }
        (size, change, free)
    } else {
        let size = elastic.len();
        for (square, phi) in elastic {
            let [p, q] = roots(1.0, alpha + beta * square, square);
            if [p, q].iter().any(|z| !(z.re.is_finite() && z.im.is_finite())) {
                return Err(Error::NotConverged(format!(
                    "the damped mode of the undamped one at {} Hz is beyond the range of a number",
                    square.sqrt() / std::f64::consts::TAU
                )));
            }
            let u: Vec<Complex64> = phi.into_iter().map(Complex64::from).collect();
            if p.im == 0.0 {
                found.push(Root { lambda: q, u: u.clone(), change: 0.0, residual: 0.0 });
            }
            found.push(Root { lambda: p, u, change: 0.0, residual: 0.0 });
        }
        (size, 0.0, rigid.len())
    };
    if !basis_change.is_finite() {
        basis_change = f64::MAX;
    }

    found.sort_by(|x, y| x.lambda.norm_sqr().total_cmp(&y.lambda.norm_sqr()));
    let (swinging, creeping): (Vec<Root>, Vec<Root>) = found.into_iter().partition(|r| r.lambda.im > 0.0);
    let modes: Vec<DampedMode> = swinging
        .into_iter()
        .take(input.modes)
        .map(|r| {
            let size = abs(r.lambda);
            DampedMode {
                frequency: r.lambda.im / std::f64::consts::TAU,
                natural_frequency: size / std::f64::consts::TAU,
                // Undamped is 0, not −0.
                damping: (-r.lambda.re / size).max(0.0),
                decay_rate: (-r.lambda.re).max(0.0),
                shape: shape(&r.u, &red, &mesh),
            }
        })
        .collect();
    let limit =
        if modes.len() == input.modes { modes.last().map_or(f64::INFINITY, |m| m.natural_frequency * std::f64::consts::TAU) } else { f64::INFINITY };
    let creeping: Vec<f64> = creeping.into_iter().map(|r| (-r.lambda.re).max(0.0)).filter(|r| *r <= limit).take(input.modes).collect();
    if free > 0 {
        warnings.push(format!("the structure is not fully supported: {free} rigid-body motions that no dashpot resists are left out"));
    }
    if modes.len() < input.modes {
        warnings.push(format!("found {} of the {} damped modes asked for", modes.len(), input.modes));
    }
    Ok(DampedResult { step: step.name.clone(), labels, modes, creeping, rigid: free, basis: basis_size, basis_change, equations: neq, warnings })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// λ² + 2λ + 5 has −1 ± 2i; λ² + 5λ + 4 has −1 and −4; the slow root of a heavily damped one
    /// keeps its digits: λ² + 10⁹λ + 1 has −10⁻⁹; a free mass with a damper has 0 and −c/m.
    #[test]
    fn the_energy_quadratic_gives_its_roots() {
        assert_eq!(roots(1.0, 2.0, 5.0), [Complex64::new(-1.0, 2.0), Complex64::new(-1.0, -2.0)]);
        assert_eq!(roots(1.0, 5.0, 4.0), [Complex64::from(-1.0), Complex64::from(-4.0)]);
        let [slow, fast] = roots(1.0, 1e9, 1.0);
        assert!((slow.re * 1e9 + 1.0).abs() < 1e-15 && (fast.re / 1e9 + 1.0).abs() < 1e-15);
        assert_eq!(roots(2.0, 6.0, 0.0).map(|z| z.re.abs()), [0.0, 3.0]);
        assert_eq!(roots(1.0, 0.0, 0.0).map(abs), [0.0, 0.0]);
        // Where b² is beyond the range of a number, or ac below it.
        let [slow, fast] = roots(1.0, 1e155, 1e125);
        assert!((slow.re * 1e30 + 1.0).abs() < 1e-14 && (fast.re / 1e155 + 1.0).abs() < 1e-14, "{slow} {fast}");
        let [up, _] = roots(1e-200, 1e-200, 1e-200);
        assert!((up.re + 0.5).abs() < 1e-14 && (up.im - 0.75f64.sqrt()).abs() < 1e-14, "{up}");
    }

    /// A search goes on past modes that α holds, and not past the band in which α and β let a mode swing.
    #[test]
    fn the_search_knows_which_modes_swing() {
        let modes = |squares: &[f64]| squares.iter().map(|s| (*s, vec![1.0])).collect::<Vec<_>>();
        let none = diagonal(vec![0.0]);
        // c = 2√10.5 is critical at ω² = 10.5.
        let alpha = 2.0 * 10.5f64.sqrt();
        assert_eq!(swing(&modes(&[1.0, 10.0]), &none, alpha, 0.0), (0, true));
        assert_eq!(swing(&modes(&[1.0, 10.0, 11.0]), &none, alpha, 0.0), (1, true));
        assert_eq!(swing(&modes(&[11.0]), &diagonal(vec![1.0]), alpha, 0.0), (0, true));
        // β alone holds every mode from ω = 2/β on.
        assert_eq!(swing(&modes(&[1.0, 9.0]), &none, 0.0, 1.0), (1, false));
    }

    #[test]
    fn a_reduction_beyond_the_store_is_refused() {
        let limits = Limits { max_factor_entries: 1000, ..Limits::default() };
        assert!(check_store(10, 30, 20, &limits).is_ok());
        assert!(matches!(check_store(10, 30, 21, &limits), Err(Error::Limit(_))));
        assert!(matches!(check_store(usize::MAX, 2, 2, &Limits::default()), Err(Error::Limit(_))));
    }

    /// Two free masses on dashpots 10¹² apart are both resisted; one on none is not.
    #[test]
    fn a_weak_dashpot_beside_a_strong_one_still_resists() {
        let along = |i: usize| (0..3).map(|j| f64::from(u8::from(i == j))).collect::<Vec<_>>();
        let c = diagonal(vec![1.0, 1e12, 0.0]);
        let (held, free) = resisted(&[along(0), along(1)], &c).unwrap();
        assert_eq!((held.len(), free), (2, 0));
        let (held, free) = resisted(&[along(0), along(1), along(2)], &c).unwrap();
        assert_eq!((held.len(), free), (2, 1));
    }

    fn diagonal(val: Vec<f64>) -> Csr {
        let n = val.len();
        Csr { n, ptr: (0..=n).collect(), idx: (0..n).collect(), val }
    }

    /// Two oscillators of their own, one with a dashpot 10¹⁵ times its mass: the other still swings
    /// at −0.05 ± i√(4 − 0.05²), and the damped one creeps at −10⁻¹⁵ and −10¹⁵.
    #[test]
    fn a_stiff_dashpot_elsewhere_leaves_a_mode_swinging() {
        let pencil = Pencil { k: diagonal(vec![1.0, 4.0]), m: diagonal(vec![1.0; 2]), c: diagonal(vec![1e15, 0.1]) };
        let found = reduced(&pencil, &[vec![1.0, 0.0], vec![0.0, 1.0]], 0).unwrap();
        let swings: Vec<Complex64> = found.iter().map(|(l, _)| *l).filter(|l| l.im != 0.0).collect();
        assert_eq!((found.len(), swings.len()), (3, 1), "{swings:?}");
        assert!(abs(swings[0] - Complex64::new(-0.05, (4.0f64 - 0.0025).sqrt())) < 1e-9, "{swings:?}");
    }

    /// A pair is exact for its own matrices; a shape off by δ leaves a residual of δ's size.
    #[test]
    fn the_backward_error_sees_a_shape_that_is_off() {
        let pencil = Pencil { k: diagonal(vec![1.0, 4.0]), m: diagonal(vec![1.0; 2]), c: diagonal(vec![0.0; 2]) };
        let norms = [&pencil.k, &pencil.m, &pencil.c].map(row_norm);
        assert_eq!(norms, [4.0, 1.0, 0.0]);
        let error = |off: f64| backward_error(&pencil, norms, Complex64::I, &[Complex64::ONE, Complex64::from(off)]);
        assert_eq!(error(0.0), 0.0);
        // Q(i) = diag(0, 3), and the matrices' size is 1 + 4.
        assert!((error(1e-2) - 0.6e-2).abs() < 1e-15);
    }

    #[test]
    fn a_vector_the_basis_holds_is_left_out() {
        let m = Csr { n: 2, ptr: vec![0, 1, 2], idx: vec![0, 1], val: vec![4.0, 1.0] };
        let (mut basis, mut masses) = (Vec::new(), Vec::new());
        for x in [vec![1.0, 0.0], vec![3.0, 0.0], vec![1.0, 1.0], vec![0.0, 0.0]] {
            extend(&mut basis, &mut masses, &m, x);
        }
        assert_eq!(basis, [vec![0.5, 0.0], vec![0.0, 1.0]]);
    }
}
