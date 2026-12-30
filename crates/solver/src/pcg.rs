//! Preconditioned conjugate gradient (PCG) linear solver and nodal block-Jacobi preconditioner
//! for symmetric positive definite (SPD) sparse finite element systems.
//!
//! Solves `A x = b` where `A` is a symmetric positive definite sparse matrix ([`Csr`]) using
//! preconditioned conjugate gradients (M. R. Hestenes, E. Stiefel, *Methods of Conjugate Gradients
//! for Solving Linear Systems*, 1952; Y. Saad, *Iterative Methods for Sparse Linear Systems*, 2nd
//! ed., SIAM, 2003; G. H. Golub, C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins
//! University Press, 2013).
//!
//! # Convergence and finite precision
//! Stopping requires the **true unpreconditioned relative Euclidean residual** to satisfy
//! `‖b − A x‖₂ / ‖b‖₂ ≤ tol`. Because the recursive residual `r_k` can drift from `b − A x_k` in
//! finite precision on ill-conditioned meshes (A. Greenbaum, *Iterative Methods for Solving Linear
//! Systems*, 1997), reaching `‖r_k‖₂ / ‖b‖₂ ≤ tol` triggers an explicit computation of
//! `r_true = b − A x_k`; if `‖r_true‖₂ / ‖b‖₂ > tol`, the residual is replaced by `r_true` and
//! the search direction is restarted (up to [`MAX_RESTARTS`] times). A run that never satisfies
//! the true residual check returns [`PcgError::NotConverged`].
//!
//! # Scaling, indefiniteness and singularity
//! Before iteration, `b` is scaled by a power of two (`libm::ilogb` / `libm::scalbn`) so its
//! largest entry lies in `[1, 2)`, avoiding overflow or underflow in inner products without
//! introducing binary rounding error; `x` is rescaled back by the inverse power of two on exit.
//!
//! [`BlockJacobi`] factors each contiguous nodal diagonal block `A[b, b]` by dense Cholesky
//! (`L_b L_bᵀ`) using [`PIVOT_TOLERANCE`], stopping on the first non-positive or rank-deficient
//! diagonal block in equation order. During PCG, a non-positive preconditioner energy `rᵀ M⁻¹ r`
//! or non-positive / numerically singular curvature `pᵀ A p ≤ SINGULAR_CURVATURE · pᵀ diag(A) p`
//! (a scale-invariant check under arbitrary diagonal congruence) stops immediately with
//! [`PcgError::Indefinite`].
//!
//! # Determinism
//! All matrix–vector products ([`Csr::mul`]), preconditioner applications ([`BlockJacobi::apply`]),
//! vector updates and inner products run in fixed-size blocks ([`VEC_BLOCK`], [`BLOCK_GROUP`])
//! independent of thread count, with block partial sums reduced strictly in block index order.
//! Every thread count therefore yields bit-for-bit identical iterates, residuals and solutions.

use std::ops::Range;

use fieldcraft_fem::{DofKind, DofLayout};
use fieldcraft_parallel as parallel;

use crate::cholesky::PIVOT_TOLERANCE;
use crate::sparse::Csr;
use crate::{Error, Result};

/// Default relative residual tolerance `‖b − A x‖₂ / ‖b‖₂` (`1e-10`).
///
/// In IEEE 754 `f64` (`ε ≈ 2.22e-16`), the attainable true relative residual of conjugate gradients
/// degrades with condition number `κ` as `O(ε κ)` (Greenbaum 1997, §4; Saad 2003, §6.7). Choosing
/// `1e-10 ≈ 4.5e5 ε` enforces equilibrium to roughly ten digits while leaving headroom for meshes
/// with `κ ≲ 10⁵` after block-Jacobi preconditioning, and sits well below typical finite-element
/// discretization error.
pub const DEFAULT_TOLERANCE: f64 = 1e-10;

/// Tightest relative residual tolerance accepted (`~45 ε` in IEEE 754 `f64`, near the attainable
/// finite-precision true-residual floor of conjugate gradients; Greenbaum 1997).
pub const MIN_TOLERANCE: f64 = 1e-14;

/// Loosest relative residual tolerance accepted (`1e-3`, 0.1% relative equilibrium residual).
///
/// Engineering acceptance ceiling: looser residuals fail to enforce equilibrium to even three
/// significant digits (Saad 2003, §6.7, advises tightening tolerances well below `1e-3` for
/// engineering accuracy), so larger values are refused rather than returning unbalanced fields.
pub const MAX_TOLERANCE: f64 = 1e-3; // unit-factors: upper bound on relative residual tolerance

/// Default cap on PCG iterations per linear solve (bounded iterative work; users may lower or
/// raise up to [`MAX_ITERATIONS_CAP`]).
pub const DEFAULT_MAX_ITERATIONS: usize = 10_000;

/// Hard hostile-input ceiling on PCG iterations per linear solve.
pub const MAX_ITERATIONS_CAP: usize = 1_000_000;

/// Maximum number of true-residual replacements (restarts) per solve.
///
/// Each replacement resets accumulated drift `r_k − (b − A x_k)` back to `O(ε (‖b‖ + ‖A‖ ‖x‖))`
/// (Greenbaum 1997, §4.2; Sleijpen & van der Vorst 1996). On a well-posed SPD system at a
/// reachable tolerance, zero to two replacements suffice after `‖r_k‖` first dips below `tol`;
/// eight gives headroom near the attainable residual floor before declaring the run stalled by
/// rounding error instead of looping until `max_iterations`.
const MAX_RESTARTS: usize = 8;

/// Vector entries per deterministic parallel block (matches [`crate::sparse`] row blocks: 32 KiB
/// of `f64`, fixed independently of thread count for bit-identical block reduction).
const VEC_BLOCK: usize = 4096;

/// Nodal blocks per deterministic parallel group in [`BlockJacobi`] (fixed independently of thread
/// count; diagonal blocks are independent so output bits do not depend on group size).
const BLOCK_GROUP: usize = 1024;

/// Scale-invariant curvature floor `pᵀ A p / (pᵀ diag(A) p)`, reusing [`crate::heat::ROUND_OFF`]
/// (`16 ε ≈ 3.55e-15`): detects search directions in a numerical nullspace (rigid-body mode or
/// unconstrained mechanism) where `pᵀ A p` cancels to floating-point round-off, while staying
/// orders of magnitude below physical conditioning.
const SINGULAR_CURVATURE: f64 = crate::heat::ROUND_OFF;

/// Rayleigh-quotient floor `λ_min(Qᵀ A Q, Qᵀ diag(A) Q)` below which a connected component is
/// treated as having a zero-energy rigid or constant mode.
///
/// Unlike a Cholesky pivot ratio (`PIVOT_TOLERANCE = 1e-10`), this compares global rigid-mode
/// strain energy against `∑ q_i² diag(A)_i`. For a clamped cantilever of `N` Euler–Bernoulli beam
/// elements, rotation about the clamp yields `λ_min = (4 E I θ² / h) / (≈ 8 E I θ² N³ / h) =
/// 1 / (2 N³)` (`6.25e-11` at `N = 2000`, which `1e-10` falsely rejects). In IEEE 754 `f64`, the
/// cancellation noise of `qᵀ (A q)` relative to `qᵀ diag(A) q` is bounded by a small multiple of
/// unit round-off `ε` (Higham 2002, §3.1, §3.5): `64 * ROUND_OFF` (`1024 ε ≈ 2.27e-13`) stays
/// well above assembled element/reduction round-off for unrestrained modes while leaving over two
/// orders of magnitude of margin below a 2000-element clamped beam (valid up to `N ≈ 13 000`).
const NULLSPACE_RAYLEIGH_TOL: f64 = 64.0 * crate::heat::ROUND_OFF;

/// Squared relative norm floor for keeping a candidate rigid-body column after two passes of
/// modified Gram–Schmidt (`ε`, so `norm1 > √ε · norm0` with `√ε ≈ 1.49e-8` in IEEE 754 `f64`;
/// Golub & Van Loan 2013, §5.2.8; Giraud, Langou & Rozložník 2005). A column whose orthogonal
/// remainder shrinks below half the working precision is numerically dependent on the kept basis.
const MGS_RANK_TOL_SQ: f64 = f64::EPSILON;

/// Relative pivot floor for dense Cholesky of the unit-diagonal `m × m` (`m ≤ 6`) Gram matrix
/// `D = Qᵀ diag(A) Q` in [`min_generalized_eigen`]: `4 * ROUND_OFF` (`64 ε ≈ 1.42e-14`), leaving
/// margin above the `γ_m ≈ 6 ε` rounding error bound for a 6×6 factor (Higham 2002, Theorem 10.3).
const GRAM_CHOLESKY_PIVOT_TOL: f64 = 4.0 * crate::heat::ROUND_OFF;

/// Maximum cyclic Jacobi sweeps for the `m × m` (`m ≤ 6`) symmetric eigenproblem in
/// [`min_generalized_eigen`]. Cyclic Jacobi converges quadratically once off-diagonal entries are
/// small (Golub & Van Loan 2013, §8.5.3; Wilkinson 1965, ch. 5), typically reaching machine
/// precision in 5–10 sweeps for `m ≤ 6`; 32 gives over 3× headroom while bounding worst-case work.
const MAX_JACOBI_SWEEPS: usize = 32;

/// Scale floor for the Jacobi off-diagonal convergence test in [`min_generalized_eigen`]:
/// `f64::MIN_POSITIVE` (`≈ 2.23e-308`, smallest positive normal IEEE 754 `f64`), avoiding
/// subnormal underflow when diagonal entries vanish.
const JACOBI_SCALE_FLOOR: f64 = f64::MIN_POSITIVE;

/// Relative off-diagonal stopping tolerance for cyclic Jacobi sweeps in [`min_generalized_eigen`]:
/// `f64::EPSILON` (`≈ 2.22e-16`; Golub & Van Loan 2013, §8.5.3), stopping once `|s_pq|` reaches
/// working-precision round-off of `|s_pp| + |s_qq|`.
const JACOBI_OFFDIAG_TOL: f64 = f64::EPSILON;

/// Which linear solver an implicit static or heat analysis uses.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LinearSolver {
    /// Direct sparse Cholesky factorization (default).
    #[default]
    Direct,
    /// Preconditioned conjugate gradient iterative solver.
    Iterative,
    /// Automatic selection between direct and iterative (not yet implemented; refused by name).
    Auto,
}

impl LinearSolver {
    /// Wire name of the solver choice.
    pub fn name(self) -> &'static str {
        match self {
            LinearSolver::Direct => "direct",
            LinearSolver::Iterative => "iterative",
            LinearSolver::Auto => "auto",
        }
    }
}

/// Preconditioner for iterative PCG solves.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PreconditionerKind {
    /// Nodal block-Jacobi preconditioner (exact dense Cholesky of each node's diagonal block).
    #[default]
    BlockJacobi,
    /// Algebraic multigrid preconditioner (not yet implemented; refused by name).
    Amg,
}

impl PreconditionerKind {
    /// Wire name of the preconditioner choice.
    pub fn name(self) -> &'static str {
        match self {
            PreconditionerKind::BlockJacobi => "block_jacobi",
            PreconditionerKind::Amg => "amg",
        }
    }
}

/// Options controlling the iterative PCG solver when selected by a static or heat step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IterativeOptions {
    pub preconditioner: PreconditionerKind,
    pub tolerance: f64,
    pub max_iterations: usize,
}

impl Default for IterativeOptions {
    fn default() -> IterativeOptions {
        IterativeOptions { preconditioner: PreconditionerKind::BlockJacobi, tolerance: DEFAULT_TOLERANCE, max_iterations: DEFAULT_MAX_ITERATIONS }
    }
}

impl IterativeOptions {
    /// Validate preconditioner availability, tolerance bounds and iteration cap.
    pub fn validate(&self) -> Result<()> {
        if self.preconditioner == PreconditionerKind::Amg {
            return Err(Error::NotSupported(
                "algebraic multigrid preconditioner (`preconditioner: \"amg\"`) is not supported yet; use \"block_jacobi\"".into(),
            ));
        }
        self.pcg_options().validate().map_err(Error::from)
    }

    /// Convert into low-level [`PcgOptions`].
    pub fn pcg_options(&self) -> PcgOptions {
        PcgOptions { tolerance: self.tolerance, max_iterations: self.max_iterations }
    }
}

/// Convergence diagnostics reported for an iterative linear solve.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct IterativeStats {
    pub preconditioner: PreconditionerKind,
    /// Total PCG iterations (summed across linear solves for transient/nonlinear heat steps).
    pub iterations: usize,
    /// Verified true relative Euclidean residual `‖b − A x‖₂ / ‖b‖₂` of the final linear solve
    /// (worst across solves when multiple solves run in one step).
    pub residual: f64,
    /// Number of `f64` entries stored in the preconditioner.
    pub preconditioner_entries: usize,
}

/// Options for [`solve_pcg`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PcgOptions {
    /// Required true relative residual `‖b − A x‖₂ / ‖b‖₂ ≤ tolerance`.
    pub tolerance: f64,
    /// Maximum number of PCG iterations.
    pub max_iterations: usize,
}

impl Default for PcgOptions {
    fn default() -> PcgOptions {
        PcgOptions { tolerance: DEFAULT_TOLERANCE, max_iterations: DEFAULT_MAX_ITERATIONS }
    }
}

impl PcgOptions {
    /// Validate tolerance range and iteration cap.
    pub fn validate(&self) -> std::result::Result<(), PcgError> {
        if !(self.tolerance.is_finite() && (MIN_TOLERANCE..=MAX_TOLERANCE).contains(&self.tolerance)) {
            return Err(PcgError::Invalid(format!(
                "iterative solver tolerance must be finite and between {MIN_TOLERANCE:.0e} and {MAX_TOLERANCE:.0e} (got {})",
                self.tolerance
            )));
        }
        if !(1..=MAX_ITERATIONS_CAP).contains(&self.max_iterations) {
            return Err(PcgError::Invalid(format!(
                "iterative solver max_iterations must be between 1 and {MAX_ITERATIONS_CAP} (got {})",
                self.max_iterations
            )));
        }
        Ok(())
    }
}

/// Statistics returned by [`solve_pcg`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PcgStats {
    /// PCG iterations performed (0 when the right-hand side is zero).
    pub iterations: usize,
    /// Verified true relative Euclidean residual `‖b − A x‖₂ / ‖b‖₂`.
    pub residual: f64,
    /// Number of `f64` entries stored in the preconditioner.
    pub preconditioner_entries: usize,
    /// Number of true-residual replacements performed.
    pub restarts: usize,
}

/// Failure modes of [`BlockJacobi`] construction and [`solve_pcg`].
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum PcgError {
    #[error("invalid iterative solver input: {0}")]
    Invalid(String),
    #[error("matrix diagonal block is not positive definite at equation {equation}")]
    NotPositiveDefinite { equation: usize },
    #[error("matrix is not symmetric positive definite: {detail}")]
    Indefinite { detail: String },
    #[error("PCG did not converge in {iterations} iterations (relative residual {residual:.3e} > tolerance {tolerance:.3e})")]
    NotConverged { iterations: usize, residual: f64, tolerance: f64 },
    #[error("cancelled")]
    Cancelled,
    #[error("internal iterative solver error: {0}")]
    Internal(String),
}

impl PcgError {
    /// Map to [`crate::Error`], formatting a failing diagonal-block equation with `locate`.
    pub fn into_error(self, locate: impl FnOnce(usize) -> String) -> Error {
        match self {
            PcgError::Invalid(what) => Error::Invalid(what),
            PcgError::NotPositiveDefinite { equation } => Error::Singular(locate(equation)),
            PcgError::Indefinite { detail } => Error::Singular(format!(
                "the matrix is not symmetric positive definite ({detail}): the model may have an unconstrained mechanism, a disconnected part, or an indefinite constraint"
            )),
            PcgError::NotConverged { iterations, residual, tolerance } => Error::NotConverged(format!(
                "PCG did not converge in {iterations} iterations (relative residual {residual:.3e} > tolerance {tolerance:.3e})"
            )),
            PcgError::Cancelled => Error::Model(fieldcraft_model::Error::Cancelled),
            PcgError::Internal(what) => Error::Internal(what),
        }
    }
}

impl From<PcgError> for Error {
    fn from(err: PcgError) -> Error {
        err.into_error(|equation| format!("the matrix diagonal block is not positive definite at equation {equation}"))
    }
}

/// Symmetric positive definite preconditioner `M ≈ A` applied as `z = M⁻¹ r`.
pub trait Preconditioner: Sync {
    /// Write `z = M⁻¹ r`. Both slices must have length equal to the matrix dimension.
    fn apply(&self, r: &[f64], z: &mut [f64]) -> std::result::Result<(), PcgError>;

    /// Number of `f64` entries stored in the preconditioner.
    fn entries(&self) -> usize;
}

/// Group consecutive free equations belonging to the same layout slot (node or reference point)
/// into contiguous equation ranges partitioning `0..eq_dof.len()`.
///
/// [`crate::constraints::Reduction::ordered`] numbers free equations slot by slot, so every node
/// or reference point's free degrees of freedom appear contiguously (1–3 for solids, 1–6 for
/// shells, beams and reference points, 1 for heat transfer). Returns [`PcgError::Internal`] if
/// any equation maps outside `layout`.
pub fn nodal_blocks(eq_dof: &[usize], layout: &DofLayout) -> std::result::Result<Vec<Range<usize>>, PcgError> {
    let mut blocks: Vec<Range<usize>> = Vec::new();
    let mut current_slot: Option<usize> = None;
    for (eq, &dof) in eq_dof.iter().enumerate() {
        let (slot, _) = layout.locate(dof).ok_or_else(|| PcgError::Internal(format!("equation {eq} maps to unknown DOF {dof}")))?;
        match (current_slot, blocks.last_mut()) {
            (Some(prev), Some(last)) if prev == slot => {
                last.end = eq + 1;
            }
            _ => {
                blocks.push(eq..eq + 1);
                current_slot = Some(slot);
            }
        }
    }
    Ok(blocks)
}

#[inline]
fn entry(slice: &[f64], idx: usize, what: &str) -> std::result::Result<f64, PcgError> {
    slice.get(idx).copied().ok_or_else(|| PcgError::Internal(format!("PCG index out of bounds in {what}")))
}

#[inline]
fn entry_mut<'a>(slice: &'a mut [f64], idx: usize, what: &str) -> std::result::Result<&'a mut f64, PcgError> {
    slice.get_mut(idx).ok_or_else(|| PcgError::Internal(format!("PCG index out of bounds in {what}")))
}

fn check_csr(a: &Csr) -> std::result::Result<(), PcgError> {
    if a.ptr.len() != a.n + 1 || a.idx.len() != a.val.len() || a.ptr.last().copied() != Some(a.idx.len()) {
        return Err(PcgError::Internal("CSR structure does not match matrix dimension".into()));
    }
    Ok(())
}

/// Nodal block-Jacobi preconditioner: exact dense Cholesky factor `L_b L_bᵀ` of each contiguous
/// diagonal block `A[b, b]` of a symmetric positive definite sparse matrix.
#[derive(Debug, Clone)]
pub struct BlockJacobi {
    n: usize,
    /// Equation boundaries: block `b` covers `starts[b]..starts[b + 1]`.
    starts: Vec<usize>,
    /// Start index of block `b`'s packed lower triangle inside `factors`.
    factor_offsets: Vec<usize>,
    /// Packed row-major lower-triangular Cholesky factors of all blocks.
    factors: Vec<f64>,
}

impl BlockJacobi {
    /// Scalar (1 × 1) Jacobi preconditioner over `0..a.n`.
    pub fn scalar(a: &Csr) -> std::result::Result<BlockJacobi, PcgError> {
        let blocks: Vec<Range<usize>> = (0..a.n).map(|i| i..i + 1).collect();
        BlockJacobi::from_blocks(a, &blocks)
    }

    /// Build a block-Jacobi preconditioner over contiguous `blocks` partitioning `0..a.n`.
    ///
    /// Returns [`PcgError::NotPositiveDefinite`] for the first equation (in ascending order,
    /// independent of thread count) whose diagonal block has a non-positive or singular pivot.
    pub fn from_blocks(a: &Csr, blocks: &[Range<usize>]) -> std::result::Result<BlockJacobi, PcgError> {
        fieldcraft_model::progress::check().map_err(|_| PcgError::Cancelled)?;
        check_csr(a)?;
        let mut starts = Vec::with_capacity(blocks.len() + 1);
        starts.push(0);
        let mut factor_offsets = Vec::with_capacity(blocks.len());
        let mut expected = 0usize;
        let mut total_entries = 0usize;
        for block in blocks {
            if block.start != expected || block.is_empty() || block.end > a.n {
                return Err(PcgError::Internal("block-Jacobi ranges do not partition 0..n contiguously".into()));
            }
            let k = block.end - block.start;
            let tri = k.checked_mul(k + 1).map(|v| v / 2).ok_or_else(|| PcgError::Internal("block size overflow".into()))?;
            factor_offsets.push(total_entries);
            total_entries = total_entries.checked_add(tri).ok_or_else(|| PcgError::Internal("preconditioner size overflow".into()))?;
            expected = block.end;
            starts.push(expected);
        }
        if expected != a.n {
            return Err(PcgError::Internal("block-Jacobi ranges do not cover 0..n".into()));
        }
        let mut factors = vec![0.0; total_entries];
        let n_blocks = blocks.len();
        if n_blocks == 0 {
            return Ok(BlockJacobi { n: a.n, starts, factor_offsets, factors });
        }
        if n_blocks <= BLOCK_GROUP {
            if let Some(equation) = factor_block_range(a, &starts, &factor_offsets, 0..n_blocks, 0, &mut factors)? {
                return Err(PcgError::NotPositiveDefinite { equation });
            }
            return Ok(BlockJacobi { n: a.n, starts, factor_offsets, factors });
        }
        let n_groups = n_blocks.div_ceil(BLOCK_GROUP);
        let mut rest = factors.as_mut_slice();
        let mut groups: Vec<(Range<usize>, usize, &mut [f64], std::result::Result<Option<usize>, PcgError>)> = Vec::with_capacity(n_groups);
        for g in 0..n_groups {
            let b0 = g * BLOCK_GROUP;
            let b1 = (b0 + BLOCK_GROUP).min(n_blocks);
            let f0 = *factor_offsets.get(b0).ok_or_else(|| PcgError::Internal("preconditioner block start offset out of bounds".into()))?;
            let f1 = if b1 < n_blocks {
                *factor_offsets.get(b1).ok_or_else(|| PcgError::Internal("preconditioner block end offset out of bounds".into()))?
            } else {
                total_entries
            };
            let len = f1.checked_sub(f0).ok_or_else(|| PcgError::Internal("preconditioner block offsets not monotonic".into()))?;
            let Some((mine, tail)) = std::mem::take(&mut rest).split_at_mut_checked(len) else {
                return Err(PcgError::Internal("preconditioner slice split failed".into()));
            };
            groups.push((b0..b1, f0, mine, Ok(None)));
            rest = tail;
        }
        parallel::for_each_mut(&mut groups, |_, (b_range, f0, buf, outcome)| {
            *outcome = factor_block_range(a, &starts, &factor_offsets, b_range.clone(), *f0, buf);
        });
        for (_, _, _, outcome) in groups {
            if let Some(equation) = outcome? {
                return Err(PcgError::NotPositiveDefinite { equation });
            }
        }
        Ok(BlockJacobi { n: a.n, starts, factor_offsets, factors })
    }

    /// Number of diagonal blocks.
    pub fn block_count(&self) -> usize {
        self.factor_offsets.len()
    }
}

impl Preconditioner for BlockJacobi {
    fn apply(&self, r: &[f64], z: &mut [f64]) -> std::result::Result<(), PcgError> {
        if r.len() != self.n || z.len() != self.n {
            return Err(PcgError::Internal(format!("preconditioner vector length mismatch: expected {}, got r={}, z={}", self.n, r.len(), z.len())));
        }
        let n_blocks = self.factor_offsets.len();
        if n_blocks == 0 {
            return Ok(());
        }
        if n_blocks <= BLOCK_GROUP {
            return apply_block_range(&self.starts, &self.factor_offsets, &self.factors, 0..n_blocks, 0, r, z);
        }
        let n_groups = n_blocks.div_ceil(BLOCK_GROUP);
        let mut rest = z;
        let mut groups: Vec<(Range<usize>, usize, &mut [f64], std::result::Result<(), PcgError>)> = Vec::with_capacity(n_groups);
        for g in 0..n_groups {
            let b0 = g * BLOCK_GROUP;
            let b1 = (b0 + BLOCK_GROUP).min(n_blocks);
            let eq0 = *self.starts.get(b0).ok_or_else(|| PcgError::Internal("preconditioner equation start out of bounds".into()))?;
            let eq1 = *self.starts.get(b1).ok_or_else(|| PcgError::Internal("preconditioner equation end out of bounds".into()))?;
            let len = eq1.checked_sub(eq0).ok_or_else(|| PcgError::Internal("preconditioner equation ranges not monotonic".into()))?;
            let Some((mine, tail)) = std::mem::take(&mut rest).split_at_mut_checked(len) else {
                return Err(PcgError::Internal("preconditioner output slice split failed".into()));
            };
            groups.push((b0..b1, eq0, mine, Ok(())));
            rest = tail;
        }
        parallel::for_each_mut(&mut groups, |_, (b_range, eq0, z_group, outcome)| {
            *outcome = apply_block_range(&self.starts, &self.factor_offsets, &self.factors, b_range.clone(), *eq0, r, z_group);
        });
        for (_, _, _, outcome) in groups {
            outcome?;
        }
        Ok(())
    }

    fn entries(&self) -> usize {
        self.factors.len()
    }
}

/// Extract the lower triangle of `a[start..start+k, start..start+k]` into packed `l` and factor
/// it in-place as `L Lᵀ`. Returns `Ok(Some(equation))` on the first non-finite or non-positive
/// pivot, or `Err(PcgError::Internal)` on a broken buffer invariant.
fn factor_one_block(a: &Csr, start: usize, k: usize, l: &mut [f64]) -> std::result::Result<Option<usize>, PcgError> {
    let expected = k.checked_mul(k + 1).map(|v| v / 2).ok_or_else(|| PcgError::Internal("block triangle size overflow".into()))?;
    if l.len() != expected {
        return Err(PcgError::Internal(format!("block factor slice length {} does not match {expected}", l.len())));
    }
    l.fill(0.0);
    for i in 0..k {
        let row = start + i;
        let row_off = i * (i + 1) / 2;
        let (cols, vals) = a.row(row);
        if cols.len() != vals.len() {
            return Err(PcgError::Internal("CSR row column and value lengths differ".into()));
        }
        let mut pos = cols.partition_point(|&c| c < start);
        while let (Some(&c), Some(&v)) = (cols.get(pos), vals.get(pos)) {
            if c > row {
                break;
            }
            if !v.is_finite() {
                return Ok(Some(row));
            }
            *entry_mut(l, row_off + (c - start), "block extract")? = v;
            pos += 1;
        }
    }
    for i in 0..k {
        let row_i = i * (i + 1) / 2;
        for j in 0..i {
            let row_j = j * (j + 1) / 2;
            let mut sum = entry(l, row_i + j, "block factor")?;
            for m in 0..j {
                sum -= entry(l, row_i + m, "block factor")? * entry(l, row_j + m, "block factor")?;
            }
            let ljj = entry(l, row_j + j, "block factor")?;
            if !(ljj > 0.0 && ljj.is_finite()) {
                return Ok(Some(start + i));
            }
            *entry_mut(l, row_i + j, "block factor")? = sum / ljj;
        }
        let diag = entry(l, row_i + i, "block factor")?;
        if !(diag > 0.0 && diag.is_finite()) {
            return Ok(Some(start + i));
        }
        let mut pivot = diag;
        for m in 0..i {
            let v = entry(l, row_i + m, "block factor")?;
            pivot -= v * v;
        }
        if !(pivot > PIVOT_TOLERANCE * diag && pivot.is_finite()) {
            return Ok(Some(start + i));
        }
        *entry_mut(l, row_i + i, "block factor")? = pivot.sqrt();
    }
    Ok(None)
}

fn factor_block_range(
    a: &Csr,
    starts: &[usize],
    factor_offsets: &[usize],
    blocks: Range<usize>,
    base_offset: usize,
    buf: &mut [f64],
) -> std::result::Result<Option<usize>, PcgError> {
    for b in blocks {
        let s = *starts.get(b).ok_or_else(|| PcgError::Internal("block start index out of bounds".into()))?;
        let e = *starts.get(b + 1).ok_or_else(|| PcgError::Internal("block end index out of bounds".into()))?;
        let k = e.checked_sub(s).ok_or_else(|| PcgError::Internal("block start exceeds end".into()))?;
        let offset = *factor_offsets.get(b).ok_or_else(|| PcgError::Internal("block factor offset out of bounds".into()))?;
        let rel = offset.checked_sub(base_offset).ok_or_else(|| PcgError::Internal("block offset precedes group base".into()))?;
        let tri = k * (k + 1) / 2;
        let l = buf.get_mut(rel..rel + tri).ok_or_else(|| PcgError::Internal("block factor buffer slice out of bounds".into()))?;
        if let Some(eq) = factor_one_block(a, s, k, l)? {
            return Ok(Some(eq));
        }
    }
    Ok(None)
}

fn apply_block_range(
    starts: &[usize],
    factor_offsets: &[usize],
    factors: &[f64],
    blocks: Range<usize>,
    base_eq: usize,
    r: &[f64],
    z_group: &mut [f64],
) -> std::result::Result<(), PcgError> {
    for b in blocks {
        let s = *starts.get(b).ok_or_else(|| PcgError::Internal("apply block start out of bounds".into()))?;
        let e = *starts.get(b + 1).ok_or_else(|| PcgError::Internal("apply block end out of bounds".into()))?;
        let k = e.checked_sub(s).ok_or_else(|| PcgError::Internal("apply block start exceeds end".into()))?;
        let local_s = s.checked_sub(base_eq).ok_or_else(|| PcgError::Internal("apply block start precedes group base".into()))?;
        let local_e = e.checked_sub(base_eq).ok_or_else(|| PcgError::Internal("apply block end precedes group base".into()))?;
        let l_off = *factor_offsets.get(b).ok_or_else(|| PcgError::Internal("apply block offset out of bounds".into()))?;
        let tri = k * (k + 1) / 2;
        let r_blk = r.get(s..e).ok_or_else(|| PcgError::Internal("apply input slice out of bounds".into()))?;
        let z_blk = z_group.get_mut(local_s..local_e).ok_or_else(|| PcgError::Internal("apply output slice out of bounds".into()))?;
        let l = factors.get(l_off..l_off + tri).ok_or_else(|| PcgError::Internal("apply factor slice out of bounds".into()))?;
        // Forward substitution: L y = r_blk.
        for i in 0..k {
            let mut sum = entry(r_blk, i, "forward substitution rhs")?;
            let row = i * (i + 1) / 2;
            for j in 0..i {
                sum -= entry(l, row + j, "forward substitution factor")? * entry(z_blk, j, "forward substitution state")?;
            }
            let diag = entry(l, row + i, "forward substitution diagonal")?;
            if !(diag > 0.0 && diag.is_finite()) {
                return Err(PcgError::Internal("non-positive diagonal in factored preconditioner block".into()));
            }
            *entry_mut(z_blk, i, "forward substitution output")? = sum / diag;
        }
        // Backward substitution: Lᵀ z_blk = y.
        for i in (0..k).rev() {
            let mut sum = entry(z_blk, i, "backward substitution rhs")?;
            for j in (i + 1)..k {
                sum -= entry(l, j * (j + 1) / 2 + i, "backward substitution factor")? * entry(z_blk, j, "backward substitution state")?;
            }
            let diag = entry(l, i * (i + 1) / 2 + i, "backward substitution diagonal")?;
            if !(diag > 0.0 && diag.is_finite()) {
                return Err(PcgError::Internal("non-positive diagonal in factored preconditioner block".into()));
            }
            *entry_mut(z_blk, i, "backward substitution output")? = sum / diag;
        }
    }
    Ok(())
}

/// Deterministic parallel dot product: fixed blocks of [`VEC_BLOCK`], reduced in block order.
fn dot(a: &[f64], b: &[f64]) -> std::result::Result<f64, PcgError> {
    if a.len() != b.len() {
        return Err(PcgError::Internal(format!("dot product length mismatch: {} vs {}", a.len(), b.len())));
    }
    let n = a.len();
    if n <= VEC_BLOCK {
        return Ok(a.iter().zip(b).map(|(x, y)| *x * *y).sum());
    }
    let blocks = n.div_ceil(VEC_BLOCK);
    let partials: Vec<std::result::Result<f64, PcgError>> = parallel::map(blocks, |k| {
        let start = k * VEC_BLOCK;
        let end = (start + VEC_BLOCK).min(n);
        let sa = a.get(start..end).ok_or_else(|| PcgError::Internal("dot block a out of bounds".into()))?;
        let sb = b.get(start..end).ok_or_else(|| PcgError::Internal("dot block b out of bounds".into()))?;
        Ok(sa.iter().zip(sb).map(|(x, y)| *x * *y).sum::<f64>())
    });
    let mut total = 0.0;
    for part in partials {
        total += part?;
    }
    Ok(total)
}

/// Deterministic squared Euclidean norm `‖a‖₂²`.
fn norm_sq(a: &[f64]) -> std::result::Result<f64, PcgError> {
    dot(a, a)
}

/// Deterministic `(pᵀ A p, pᵀ diag(A) p)` in one fixed-block parallel pass.
fn curvature_and_diag(p: &[f64], ap: &[f64], diag: &[f64]) -> std::result::Result<(f64, f64), PcgError> {
    if p.len() != ap.len() || p.len() != diag.len() {
        return Err(PcgError::Internal(format!("curvature vector length mismatch: p={}, ap={}, diag={}", p.len(), ap.len(), diag.len())));
    }
    let n = p.len();
    if n <= VEC_BLOCK {
        let mut pap = 0.0;
        let mut pdp = 0.0;
        for ((&pi, &api), &di) in p.iter().zip(ap).zip(diag) {
            pap += pi * api;
            pdp += (pi * di) * pi;
        }
        return Ok((pap, pdp));
    }
    let blocks = n.div_ceil(VEC_BLOCK);
    let partials: Vec<std::result::Result<(f64, f64), PcgError>> = parallel::map(blocks, |k| {
        let start = k * VEC_BLOCK;
        let end = (start + VEC_BLOCK).min(n);
        let sp = p.get(start..end).ok_or_else(|| PcgError::Internal("curvature block p out of bounds".into()))?;
        let sap = ap.get(start..end).ok_or_else(|| PcgError::Internal("curvature block ap out of bounds".into()))?;
        let sd = diag.get(start..end).ok_or_else(|| PcgError::Internal("curvature block diag out of bounds".into()))?;
        let mut pap = 0.0;
        let mut pdp = 0.0;
        for ((&pi, &api), &di) in sp.iter().zip(sap).zip(sd) {
            pap += pi * api;
            pdp += (pi * di) * pi;
        }
        Ok((pap, pdp))
    });
    let mut pap = 0.0;
    let mut pdp = 0.0;
    for part in partials {
        let (a, d) = part?;
        pap += a;
        pdp += d;
    }
    Ok((pap, pdp))
}

/// `y += alpha * x` in fixed parallel blocks.
fn axpy(y: &mut [f64], alpha: f64, x: &[f64]) -> std::result::Result<(), PcgError> {
    if y.len() != x.len() {
        return Err(PcgError::Internal(format!("axpy length mismatch: {} vs {}", y.len(), x.len())));
    }
    if y.len() <= VEC_BLOCK {
        for (yi, &xi) in y.iter_mut().zip(x) {
            *yi += alpha * xi;
        }
        return Ok(());
    }
    let mut pairs: Vec<(&mut [f64], &[f64])> = y.chunks_mut(VEC_BLOCK).zip(x.chunks(VEC_BLOCK)).collect();
    parallel::for_each_mut(&mut pairs, |_, (yb, xb)| {
        for (yi, &xi) in yb.iter_mut().zip(*xb) {
            *yi += alpha * xi;
        }
    });
    Ok(())
}

/// `p = z + beta * p` in fixed parallel blocks.
fn xpby(p: &mut [f64], z: &[f64], beta: f64) -> std::result::Result<(), PcgError> {
    if p.len() != z.len() {
        return Err(PcgError::Internal(format!("xpby length mismatch: {} vs {}", p.len(), z.len())));
    }
    if p.len() <= VEC_BLOCK {
        for (pi, &zi) in p.iter_mut().zip(z) {
            *pi = zi + beta * *pi;
        }
        return Ok(());
    }
    let mut pairs: Vec<(&mut [f64], &[f64])> = p.chunks_mut(VEC_BLOCK).zip(z.chunks(VEC_BLOCK)).collect();
    parallel::for_each_mut(&mut pairs, |_, (pb, zb)| {
        for (pi, &zi) in pb.iter_mut().zip(*zb) {
            *pi = zi + beta * *pi;
        }
    });
    Ok(())
}

/// `r = b - ax` in fixed parallel blocks.
fn residual_vec(b: &[f64], ax: &[f64], r: &mut [f64]) -> std::result::Result<(), PcgError> {
    if r.len() != b.len() || r.len() != ax.len() {
        return Err(PcgError::Internal(format!("residual vector length mismatch: r={}, b={}, ax={}", r.len(), b.len(), ax.len())));
    }
    if r.len() <= VEC_BLOCK {
        for ((ri, &bi), &axi) in r.iter_mut().zip(b).zip(ax) {
            *ri = bi - axi;
        }
        return Ok(());
    }
    let mut triples: Vec<((&mut [f64], &[f64]), &[f64])> = r.chunks_mut(VEC_BLOCK).zip(b.chunks(VEC_BLOCK)).zip(ax.chunks(VEC_BLOCK)).collect();
    parallel::for_each_mut(&mut triples, |_, ((rb, bb), axb)| {
        for ((ri, &bi), &axi) in rb.iter_mut().zip(*bb).zip(*axb) {
            *ri = bi - axi;
        }
    });
    Ok(())
}

/// Solve the symmetric positive definite linear system `a x = b` with preconditioned conjugate
/// gradients, verifying the true relative residual `‖b − a x‖₂ / ‖b‖₂ ≤ opts.tolerance`.
pub fn solve_pcg(a: &Csr, b: &[f64], precond: &dyn Preconditioner, opts: &PcgOptions) -> std::result::Result<(Vec<f64>, PcgStats), PcgError> {
    opts.validate()?;
    let n = a.n;
    if b.len() != n {
        return Err(PcgError::Internal(format!("right-hand side length {} does not match matrix dimension {n}", b.len())));
    }
    check_csr(a)?;
    if b.iter().any(|v| !v.is_finite()) {
        return Err(PcgError::Invalid("right-hand side contains non-finite values".into()));
    }
    fieldcraft_model::progress::check().map_err(|_| PcgError::Cancelled)?;
    let preconditioner_entries = precond.entries();
    if n == 0 {
        return Ok((Vec::new(), PcgStats { iterations: 0, residual: 0.0, preconditioner_entries, restarts: 0 }));
    }
    let diag = a.diagonal();
    for (eq, &d) in diag.iter().enumerate() {
        if !(d > 0.0 && d.is_finite()) {
            return Err(PcgError::NotPositiveDefinite { equation: eq });
        }
    }
    let b_max = b.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    if b_max == 0.0 {
        return Ok((vec![0.0; n], PcgStats { iterations: 0, residual: 0.0, preconditioner_entries, restarts: 0 }));
    }
    // Scale `b` by a power of two so its largest entry lies in [1, 2): zero rounding error,
    // and inner products neither overflow nor underflow across extreme load magnitudes.
    let exp = libm::ilogb(b_max);
    let b_scaled: Vec<f64> = b.iter().map(|&v| libm::scalbn(v, -exp)).collect();
    let b_norm = norm_sq(&b_scaled)?.sqrt();
    if !(b_norm > 0.0 && b_norm.is_finite()) {
        return Err(PcgError::Invalid("right-hand side norm is not finite".into()));
    }

    let mut x = vec![0.0; n];
    let mut r = b_scaled.clone();
    let mut z = vec![0.0; n];
    precond.apply(&r, &mut z)?;
    let mut rz = dot(&r, &z)?;
    if !(rz > 0.0 && rz.is_finite()) {
        return Err(PcgError::Indefinite { detail: "preconditioner produced non-positive initial energy rᵀ M⁻¹ r".into() });
    }
    let mut p = z.clone();
    let mut ap = vec![0.0; n];
    let mut restarts = 0usize;
    let mut last_rel = 1.0_f64;

    for iter in 1..=opts.max_iterations {
        fieldcraft_model::progress::check().map_err(|_| PcgError::Cancelled)?;
        a.mul(&p, &mut ap);
        let (pap, pdp) = curvature_and_diag(&p, &ap, &diag)?;
        if !(pap > 0.0 && pap.is_finite() && pdp.is_finite()) || pap <= SINGULAR_CURVATURE * pdp {
            return Err(PcgError::Indefinite {
                detail: format!("non-positive or numerically singular curvature at iteration {iter} (pᵀ A p = {pap:.3e}, pᵀ D p = {pdp:.3e})"),
            });
        }
        let alpha = rz / pap;
        if !alpha.is_finite() {
            return Err(PcgError::Indefinite { detail: format!("non-finite step length at iteration {iter}") });
        }
        axpy(&mut x, alpha, &p)?;
        axpy(&mut r, -alpha, &ap)?;
        let r_norm_sq = norm_sq(&r)?;
        if !r_norm_sq.is_finite() {
            return Err(PcgError::Indefinite { detail: format!("non-finite residual at iteration {iter}") });
        }
        let rec_rel = r_norm_sq.sqrt() / b_norm;
        last_rel = rec_rel;

        if rec_rel <= opts.tolerance {
            // Verify true unpreconditioned residual before accepting (Greenbaum 1997).
            a.mul(&x, &mut ap);
            residual_vec(&b_scaled, &ap, &mut r)?;
            let true_norm_sq = norm_sq(&r)?;
            if !true_norm_sq.is_finite() {
                return Err(PcgError::Indefinite { detail: format!("non-finite true residual at iteration {iter}") });
            }
            let true_rel = true_norm_sq.sqrt() / b_norm;
            last_rel = true_rel;
            if true_rel <= opts.tolerance {
                for xi in &mut x {
                    *xi = libm::scalbn(*xi, exp);
                }
                if x.iter().any(|v| !v.is_finite()) {
                    return Err(PcgError::Indefinite { detail: "solution overflowed finite floating-point range".into() });
                }
                let final_rel = if exp != 0 {
                    // Re-verify the rounded output in the scaled residual space so underflow to
                    // subnormals or zero cannot report convergence for an inaccurate vector.
                    let x_check: Vec<f64> = x.iter().map(|&v| libm::scalbn(v, -exp)).collect();
                    if x_check.iter().any(|v| !v.is_finite()) {
                        return Err(PcgError::Indefinite { detail: "rescaled solution left finite floating-point range".into() });
                    }
                    a.mul(&x_check, &mut ap);
                    residual_vec(&b_scaled, &ap, &mut r)?;
                    let check_norm_sq = norm_sq(&r)?;
                    if !check_norm_sq.is_finite() {
                        return Err(PcgError::Indefinite { detail: "non-finite residual after rescaling".into() });
                    }
                    let rescaled_rel = check_norm_sq.sqrt() / b_norm;
                    if rescaled_rel > opts.tolerance {
                        return Err(PcgError::NotConverged { iterations: iter, residual: rescaled_rel, tolerance: opts.tolerance });
                    }
                    rescaled_rel
                } else {
                    true_rel
                };
                return Ok((x, PcgStats { iterations: iter, residual: final_rel, preconditioner_entries, restarts }));
            }
            if restarts >= MAX_RESTARTS {
                return Err(PcgError::NotConverged { iterations: iter, residual: true_rel, tolerance: opts.tolerance });
            }
            restarts += 1;
            precond.apply(&r, &mut z)?;
            let rz_new = dot(&r, &z)?;
            if !(rz_new > 0.0 && rz_new.is_finite()) {
                return Err(PcgError::Indefinite {
                    detail: format!("preconditioner produced non-positive energy after restart at iteration {iter}"),
                });
            }
            p.copy_from_slice(&z);
            rz = rz_new;
            continue;
        }

        precond.apply(&r, &mut z)?;
        let rz_new = dot(&r, &z)?;
        if !(rz_new > 0.0 && rz_new.is_finite()) {
            return Err(PcgError::Indefinite { detail: format!("preconditioner produced non-positive energy at iteration {iter}") });
        }
        let beta = rz_new / rz;
        if !beta.is_finite() {
            return Err(PcgError::Indefinite { detail: format!("non-finite search direction weight at iteration {iter}") });
        }
        xpby(&mut p, &z, beta)?;
        rz = rz_new;
    }

    // Report the verified true relative residual on non-convergence.
    a.mul(&x, &mut ap);
    residual_vec(&b_scaled, &ap, &mut r)?;
    let final_sq = norm_sq(&r)?;
    let final_rel = if final_sq.is_finite() { final_sq.sqrt() / b_norm } else { last_rel };
    Err(PcgError::NotConverged { iterations: opts.max_iterations, residual: final_rel, tolerance: opts.tolerance })
}

/// Equation role passed to connected-component nullspace detection before PCG iterates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum NullSpaceDof {
    /// Scalar constant temperature mode (`1.0` per connected component).
    Scalar,
    /// Structural translation or rotation degree of freedom at `xyz`.
    Structural { xyz: [f64; 3], kind: DofKind },
    /// Non-structural or non-rigid unknown (excluded from rigid-body modes).
    None,
}

/// Verify that each connected component of the symmetric positive semidefinite scalar matrix `a`
/// has strictly positive stiffness against its constant mode (`λ_min > NULLSPACE_RAYLEIGH_TOL`).
pub fn check_constant_null_modes(a: &Csr) -> std::result::Result<(), PcgError> {
    check_component_nullspace(a, None)
}

/// Verify that each connected component of the symmetric positive semidefinite structural matrix
/// `a` resists all candidate rigid-body translations and rotations
/// (`λ_min > NULLSPACE_RAYLEIGH_TOL`).
pub fn check_rigid_null_modes(a: &Csr, dofs: &[NullSpaceDof]) -> std::result::Result<(), PcgError> {
    if dofs.len() != a.n {
        return Err(PcgError::Internal(format!("nullspace DOF slice length {} does not match matrix dimension {}", dofs.len(), a.n)));
    }
    check_component_nullspace(a, Some(dofs))
}

/// Find connected components of `a`'s nonzero symmetric graph in deterministic ascending equation
/// order.
fn connected_components(a: &Csr) -> std::result::Result<Vec<Vec<usize>>, PcgError> {
    let n = a.n;
    let mut visited = vec![false; n];
    let mut comps = Vec::new();
    let mut queue = Vec::new();
    for start in 0..n {
        if *visited.get(start).ok_or_else(|| PcgError::Internal("component start out of bounds".into()))? {
            continue;
        }
        *visited.get_mut(start).ok_or_else(|| PcgError::Internal("component visit out of bounds".into()))? = true;
        queue.clear();
        queue.push(start);
        let mut head = 0usize;
        while let Some(&u) = queue.get(head) {
            head += 1;
            let (cols, vals) = a.row(u);
            if cols.len() != vals.len() {
                return Err(PcgError::Internal("CSR row column and value lengths differ".into()));
            }
            for (&c, &v) in cols.iter().zip(vals) {
                if v == 0.0 || c >= n {
                    continue;
                }
                let seen = visited.get_mut(c).ok_or_else(|| PcgError::Internal("component neighbor out of bounds".into()))?;
                if !*seen {
                    *seen = true;
                    queue.push(c);
                }
            }
        }
        let mut comp = queue.clone();
        comp.sort_unstable();
        comps.push(comp);
    }
    Ok(comps)
}

fn fill_structural_candidates(nodes: &[usize], dofs: &[NullSpaceDof], cols: &mut [Vec<f64>]) -> std::result::Result<bool, PcgError> {
    let mut sum_p = [0.0_f64; 3];
    let mut count = 0usize;
    for &eq in nodes {
        if let Some(NullSpaceDof::Structural { xyz, kind }) = dofs.get(eq)
            && kind.direction().is_some()
        {
            sum_p[0] += xyz[0];
            sum_p[1] += xyz[1];
            sum_p[2] += xyz[2];
            count += 1;
        }
    }
    if count == 0 {
        return Ok(false);
    }
    let inv_n = 1.0 / (count as f64);
    let center = [sum_p[0] * inv_n, sum_p[1] * inv_n, sum_p[2] * inv_n];
    let mut max_r = 0.0_f64;
    for &eq in nodes {
        if let Some(NullSpaceDof::Structural { xyz, kind }) = dofs.get(eq)
            && kind.direction().is_some()
        {
            let dx = xyz[0] - center[0];
            let dy = xyz[1] - center[1];
            let dz = xyz[2] - center[2];
            let r = (dx * dx + dy * dy + dz * dz).sqrt();
            if r.is_finite() {
                max_r = max_r.max(r);
            }
        }
    }
    let rot_scale = if max_r > 0.0 { 1.0 / max_r } else { 1.0 };
    for &eq in nodes {
        let Some(NullSpaceDof::Structural { xyz, kind }) = dofs.get(eq) else { continue };
        let rx = (xyz[0] - center[0]) * rot_scale;
        let ry = (xyz[1] - center[1]) * rot_scale;
        let rz = (xyz[2] - center[2]) * rot_scale;
        let vals = match kind {
            DofKind::Ux => [1.0, 0.0, 0.0, 0.0, rz, -ry],
            DofKind::Uy => [0.0, 1.0, 0.0, -rz, 0.0, rx],
            DofKind::Uz => [0.0, 0.0, 1.0, ry, -rx, 0.0],
            DofKind::Rx => [0.0, 0.0, 0.0, rot_scale, 0.0, 0.0],
            DofKind::Ry => [0.0, 0.0, 0.0, 0.0, rot_scale, 0.0],
            DofKind::Rz => [0.0, 0.0, 0.0, 0.0, 0.0, rot_scale],
            _ => continue,
        };
        for (col, val) in cols.iter_mut().zip(vals) {
            *entry_mut(col, eq, "nullspace fill")? = val;
        }
    }
    Ok(true)
}

/// Orthonormalize `0..num_cand` columns over `nodes` in place using twice-orthogonalized Modified
/// Gram-Schmidt, dropping linearly dependent candidates. Returns kept basis vector count `m`.
fn orthonormalize_component(nodes: &[usize], num_cand: usize, cols: &mut [Vec<f64>]) -> std::result::Result<usize, PcgError> {
    let mut kept = 0usize;
    for cand in 0..num_cand {
        let mut n0_sq = 0.0_f64;
        for &eq in nodes {
            let v = entry(cols.get(cand).ok_or_else(|| PcgError::Internal("cand col out of bounds".into()))?, eq, "norm0")?;
            n0_sq += v * v;
        }
        let norm0 = n0_sq.sqrt();
        if !(norm0 > 0.0 && norm0.is_finite()) {
            for &eq in nodes {
                if let Some(col) = cols.get_mut(cand) {
                    *entry_mut(col, eq, "zero cand")? = 0.0;
                }
            }
            continue;
        }
        // Two passes of MGS keep near-collinear rotation columns orthogonal to translations.
        for _pass in 0..2 {
            for prev in 0..kept {
                let mut d = 0.0_f64;
                for &eq in nodes {
                    let a_v = entry(&cols[prev], eq, "mgs dot prev")?;
                    let b_v = entry(&cols[cand], eq, "mgs dot cand")?;
                    d += a_v * b_v;
                }
                let (left, right) = cols.split_at_mut(cand);
                let prev_col = &left[prev];
                let cand_col = &mut right[0];
                for &eq in nodes {
                    *entry_mut(cand_col, eq, "mgs sub")? -= d * entry(prev_col, eq, "mgs prev")?;
                }
            }
        }
        let mut n1_sq = 0.0_f64;
        for &eq in nodes {
            let v = entry(&cols[cand], eq, "norm1")?;
            n1_sq += v * v;
        }
        let norm1 = n1_sq.sqrt();
        let rank_tol = MGS_RANK_TOL_SQ.sqrt();
        if !(norm1 > rank_tol * norm0 && norm1.is_finite()) {
            for &eq in nodes {
                *entry_mut(&mut cols[cand], eq, "drop cand")? = 0.0;
            }
            continue;
        }
        let inv = 1.0 / norm1;
        if kept == cand {
            for &eq in nodes {
                *entry_mut(&mut cols[kept], eq, "scale kept")? *= inv;
            }
        } else {
            let (left, right) = cols.split_at_mut(cand);
            let dst_col = &mut left[kept];
            let src_col = &mut right[0];
            for &eq in nodes {
                *entry_mut(dst_col, eq, "move kept")? = entry(src_col, eq, "read src")? * inv;
                *entry_mut(src_col, eq, "clear src")? = 0.0;
            }
        }
        kept += 1;
    }
    Ok(kept)
}

enum EigenError {
    NonSpdGram(usize),
    DidNotConverge,
}

/// Minimum generalized eigenvalue `λ_min` and generalized eigenvector `c` of `H c = λ D c`
/// (`D` SPD, dimension `m <= 6`).
fn min_generalized_eigen(h: &[[f64; 6]; 6], d: &[[f64; 6]; 6], m: usize) -> std::result::Result<(f64, [f64; 6]), EigenError> {
    let mut scale = [0.0_f64; 6];
    for i in 0..m {
        let dii = d[i][i];
        if !(dii > 0.0 && dii.is_finite()) {
            return Err(EigenError::NonSpdGram(i));
        }
        scale[i] = 1.0 / dii.sqrt();
    }
    let mut l = [[0.0_f64; 6]; 6];
    for i in 0..m {
        for j in 0..i {
            let mut sum = scale[i] * d[i][j] * scale[j];
            for k in 0..j {
                sum -= l[i][k] * l[j][k];
            }
            l[i][j] = sum / l[j][j];
        }
        let mut piv = 1.0_f64;
        for k in 0..i {
            piv -= l[i][k] * l[i][k];
        }
        if !(piv > GRAM_CHOLESKY_PIVOT_TOL && piv.is_finite()) {
            return Err(EigenError::NonSpdGram(i));
        }
        l[i][i] = piv.sqrt();
    }
    // Transform S = L⁻¹ (diag(scale) H diag(scale)) L⁻ᵀ in two triangular solves.
    let mut z = [[0.0_f64; 6]; 6];
    for col in 0..m {
        for i in 0..m {
            let mut sum = scale[i] * h[i][col] * scale[col];
            for k in 0..i {
                sum -= l[i][k] * z[k][col];
            }
            z[i][col] = sum / l[i][i];
        }
    }
    let mut s_mat = [[0.0_f64; 6]; 6];
    for i in 0..m {
        for j in 0..m {
            let mut sum = z[i][j];
            for k in 0..j {
                sum -= s_mat[i][k] * l[j][k];
            }
            s_mat[i][j] = sum / l[j][j];
        }
    }
    for i in 0..m {
        for j in (i + 1)..m {
            let sym = 0.5 * (s_mat[i][j] + s_mat[j][i]);
            s_mat[i][j] = sym;
            s_mat[j][i] = sym;
        }
    }
    // Classical cyclic Jacobi sweeps on small symmetric m × m matrix (m <= 6).
    let mut v = [[0.0_f64; 6]; 6];
    for i in 0..m {
        v[i][i] = 1.0;
    }
    let mut converged = false;
    for _sweep in 0..MAX_JACOBI_SWEEPS {
        let mut changed = false;
        for p in 0..m {
            for q in (p + 1)..m {
                let apq = s_mat[p][q];
                let scale_pq = (s_mat[p][p].abs() + s_mat[q][q].abs()).max(JACOBI_SCALE_FLOOR);
                if apq.abs() <= JACOBI_OFFDIAG_TOL * scale_pq {
                    continue;
                }
                changed = true;
                let tau = (s_mat[q][q] - s_mat[p][p]) / (2.0 * apq);
                let t = if tau >= 0.0 { 1.0 / (tau + libm::hypot(1.0, tau)) } else { -1.0 / (-tau + libm::hypot(1.0, tau)) };
                let c = 1.0 / libm::hypot(1.0, t);
                let s = t * c;
                s_mat[p][p] -= t * apq;
                s_mat[q][q] += t * apq;
                s_mat[p][q] = 0.0;
                s_mat[q][p] = 0.0;
                for r in 0..m {
                    if r != p && r != q {
                        let arp = s_mat[r][p];
                        let arq = s_mat[r][q];
                        let np = c * arp - s * arq;
                        let nq = s * arp + c * arq;
                        s_mat[r][p] = np;
                        s_mat[p][r] = np;
                        s_mat[r][q] = nq;
                        s_mat[q][r] = nq;
                    }
                    let vrp = v[r][p];
                    let vrq = v[r][q];
                    v[r][p] = c * vrp - s * vrq;
                    v[r][q] = s * vrp + c * vrq;
                }
            }
        }
        if !changed {
            converged = true;
            break;
        }
    }
    if !converged {
        return Err(EigenError::DidNotConverge);
    }
    let mut k_min = 0usize;
    for k in 1..m {
        if !s_mat[k][k].is_finite() || (s_mat[k_min][k_min].is_finite() && s_mat[k][k] < s_mat[k_min][k_min]) {
            k_min = k;
        }
    }
    let min_val = s_mat[k_min][k_min];
    let mut u_hat = [0.0_f64; 6];
    for i in (0..m).rev() {
        let mut sum = v[i][k_min];
        for k in (i + 1)..m {
            sum -= l[k][i] * u_hat[k];
        }
        u_hat[i] = sum / l[i][i];
    }
    let mut coeff = [0.0_f64; 6];
    for i in 0..m {
        coeff[i] = scale[i] * u_hat[i];
    }
    Ok((min_val, coeff))
}

fn dominant_equation(nodes: &[usize], m: usize, coeff: &[f64; 6], cols: &[Vec<f64>]) -> std::result::Result<usize, PcgError> {
    let mut best_eq = *nodes.first().ok_or_else(|| PcgError::Internal("empty component in nullspace check".into()))?;
    let mut best_abs = -1.0_f64;
    for &eq in nodes {
        let mut val = 0.0_f64;
        for j in 0..m {
            val += coeff[j] * entry(&cols[j], eq, "nullmode amp")?;
        }
        let mag = val.abs();
        if mag > best_abs {
            best_abs = mag;
            best_eq = eq;
        }
    }
    Ok(best_eq)
}

fn check_component_nullspace(a: &Csr, structural: Option<&[NullSpaceDof]>) -> std::result::Result<(), PcgError> {
    check_csr(a)?;
    fieldcraft_model::progress::check().map_err(|_| PcgError::Cancelled)?;
    let n = a.n;
    if n == 0 {
        return Ok(());
    }
    let diag = a.diagonal();
    for (eq, &d) in diag.iter().enumerate() {
        if !(d > 0.0 && d.is_finite()) {
            return Err(PcgError::NotPositiveDefinite { equation: eq });
        }
    }
    let num_cand = if structural.is_some() { 6 } else { 1 };
    let comps = connected_components(a)?;
    let mut cols: Vec<Vec<f64>> = (0..num_cand).map(|_| vec![0.0_f64; n]).collect();
    let mut comp_kept = Vec::with_capacity(comps.len());
    let mut max_kept = 0usize;

    for nodes in &comps {
        let kept = match structural {
            Some(dofs) => {
                if fill_structural_candidates(nodes, dofs, &mut cols)? {
                    orthonormalize_component(nodes, 6, &mut cols)?
                } else {
                    0
                }
            }
            None => {
                for &eq in nodes {
                    *entry_mut(&mut cols[0], eq, "const fill")? = 1.0;
                }
                orthonormalize_component(nodes, 1, &mut cols)?
            }
        };
        max_kept = max_kept.max(kept);
        comp_kept.push(kept);
    }
    if max_kept == 0 {
        return Ok(());
    }

    let mut h_mats = vec![[[0.0_f64; 6]; 6]; comps.len()];
    let mut d_mats = vec![[[0.0_f64; 6]; 6]; comps.len()];
    let mut aw = vec![0.0_f64; n];
    for j in 0..max_kept {
        fieldcraft_model::progress::check().map_err(|_| PcgError::Cancelled)?;
        a.mul(&cols[j], &mut aw);
        for (c, (nodes, &m_c)) in comps.iter().zip(&comp_kept).enumerate() {
            if j >= m_c {
                continue;
            }
            for i in j..m_c {
                let mut hij = 0.0_f64;
                let mut dij = 0.0_f64;
                for &eq in nodes {
                    let qi = entry(&cols[i], eq, "h/d qi")?;
                    let qj = entry(&cols[j], eq, "h/d qj")?;
                    hij += qi * entry(&aw, eq, "h aw")?;
                    dij += qi * entry(&diag, eq, "d diag")? * qj;
                }
                h_mats[c][i][j] = hij;
                h_mats[c][j][i] = hij;
                d_mats[c][i][j] = dij;
                d_mats[c][j][i] = dij;
            }
        }
    }

    for (c, (nodes, &m_c)) in comps.iter().zip(&comp_kept).enumerate() {
        if m_c == 0 {
            continue;
        }
        match min_generalized_eigen(&h_mats[c], &d_mats[c], m_c) {
            Err(EigenError::NonSpdGram(fail_col)) => {
                let mut single = [0.0_f64; 6];
                single[fail_col] = 1.0;
                let equation = dominant_equation(nodes, m_c, &single, &cols)?;
                return Err(PcgError::NotPositiveDefinite { equation });
            }
            Err(EigenError::DidNotConverge) => {
                return Err(PcgError::Internal("cyclic Jacobi eigensolver did not converge during component nullspace check".into()));
            }
            Ok((min_val, coeff)) => {
                if !(min_val > NULLSPACE_RAYLEIGH_TOL && min_val.is_finite()) {
                    let equation = dominant_equation(nodes, m_c, &coeff, &cols)?;
                    return Err(PcgError::NotPositiveDefinite { equation });
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cholesky::{Factor, UpperColumns};

    /// Build a symmetric CSR from a dense n × n matrix (keeping nonzeros and all diagonals).
    fn csr_from_dense(n: usize, a: &[f64]) -> Csr {
        let mut ptr = Vec::with_capacity(n + 1);
        let mut idx = Vec::new();
        let mut val = Vec::new();
        ptr.push(0);
        for i in 0..n {
            for j in 0..n {
                let v = a.get(i * n + j).copied().unwrap_or(0.0);
                if v != 0.0 || i == j {
                    idx.push(j);
                    val.push(v);
                }
            }
            ptr.push(idx.len());
        }
        Csr { n, ptr, idx, val }
    }

    /// 1D SPD tridiagonal Laplacian with diagonal `diag_val` and off-diagonal `-1`.
    fn tridiagonal(n: usize, diag_val: f64) -> Csr {
        let mut ptr = Vec::with_capacity(n + 1);
        let mut idx = Vec::new();
        let mut val = Vec::new();
        ptr.push(0);
        for i in 0..n {
            if i > 0 {
                idx.push(i - 1);
                val.push(-1.0);
            }
            idx.push(i);
            val.push(diag_val);
            if i + 1 < n {
                idx.push(i + 1);
                val.push(-1.0);
            }
            ptr.push(idx.len());
        }
        Csr { n, ptr, idx, val }
    }

    /// Block-coupled SPD sparse matrix over `nodes` blocks of size `blk`: strong intra-block
    /// coupling plus nearest-neighbor inter-block stiffness (mimics a 3D solid or shell nodal graph).
    fn block_spd(nodes: usize, blk: usize) -> Csr {
        let n = nodes * blk;
        let mut ptr = Vec::with_capacity(n + 1);
        let mut idx = Vec::new();
        let mut val = Vec::new();
        ptr.push(0);
        for node in 0..nodes {
            for r in 0..blk {
                if node > 0 {
                    let prev = node - 1;
                    for c in 0..blk {
                        let v = if c == r { -1.0 } else { -0.15 };
                        idx.push(prev * blk + c);
                        val.push(v);
                    }
                }
                for c in 0..blk {
                    let v = if c == r { 4.0 + 0.5 * (r as f64) + if node == 0 || node + 1 == nodes { 1.0 } else { 0.0 } } else { 0.4 };
                    idx.push(node * blk + c);
                    val.push(v);
                }
                if node + 1 < nodes {
                    let next = node + 1;
                    for c in 0..blk {
                        let v = if c == r { -1.0 } else { -0.15 };
                        idx.push(next * blk + c);
                        val.push(v);
                    }
                }
                ptr.push(idx.len());
            }
        }
        Csr { n, ptr, idx, val }
    }

    #[test]
    fn matches_direct_cholesky_on_scalar_and_block_spd_systems() -> std::result::Result<(), Box<dyn std::error::Error>> {
        // Scalar SPD system.
        let a = tridiagonal(120, 2.0);
        let b: Vec<f64> = (0..a.n).map(|i| libm::sin(0.37 * (i as f64 + 1.0))).collect();
        let precond = BlockJacobi::scalar(&a)?;
        assert_eq!(precond.entries(), a.n);
        let (x_pcg, stats) = solve_pcg(&a, &b, &precond, &PcgOptions::default())?;
        assert!(stats.iterations > 0 && stats.iterations <= a.n);
        assert!(stats.residual <= DEFAULT_TOLERANCE, "residual {}", stats.residual);

        let chol = Factor::new(&UpperColumns::from_symmetric(&a), 1_000_000).map_err(|e| format!("cholesky failed: {e:?}"))?;
        let mut x_dir = b.clone();
        chol.solve(&mut x_dir)?;
        let diff = x_pcg.iter().zip(&x_dir).map(|(p, d)| (p - d).abs()).fold(0.0_f64, f64::max);
        let scale = x_dir.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        assert!(diff <= 1e-8 * scale, "diff={diff:.3e}, scale={scale:.3e}");

        // Coupled 3-DOF block SPD system: block-Jacobi beats scalar Jacobi and matches Cholesky.
        let ab = block_spd(80, 3);
        let bb: Vec<f64> = (0..ab.n).map(|i| libm::cos(0.23 * (i as f64 + 1.0))).collect();
        let blocks: Vec<Range<usize>> = (0..80).map(|k| 3 * k..3 * (k + 1)).collect();
        let bj = BlockJacobi::from_blocks(&ab, &blocks)?;
        assert_eq!(bj.entries(), 80 * 6);
        let sj = BlockJacobi::scalar(&ab)?;
        let (x_bj, stats_bj) = solve_pcg(&ab, &bb, &bj, &PcgOptions::default())?;
        let (_, stats_sj) = solve_pcg(&ab, &bb, &sj, &PcgOptions::default())?;
        assert!(stats_bj.residual <= DEFAULT_TOLERANCE);
        assert!(
            stats_bj.iterations <= stats_sj.iterations,
            "block-Jacobi ({}) should not take more iterations than scalar Jacobi ({})",
            stats_bj.iterations,
            stats_sj.iterations
        );

        let chol_b = Factor::new(&UpperColumns::from_symmetric(&ab), 1_000_000).map_err(|e| format!("cholesky failed: {e:?}"))?;
        let mut x_dir_b = bb.clone();
        chol_b.solve(&mut x_dir_b)?;
        let diff_b = x_bj.iter().zip(&x_dir_b).map(|(p, d)| (p - d).abs()).fold(0.0_f64, f64::max);
        let scale_b = x_dir_b.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        assert!(diff_b <= 1e-8 * scale_b, "diff_b={diff_b:.3e}, scale_b={scale_b:.3e}");
        Ok(())
    }

    #[test]
    fn zero_rhs_empty_and_one_by_one_work() -> std::result::Result<(), Box<dyn std::error::Error>> {
        // Empty 0x0.
        let empty = Csr { n: 0, ptr: vec![0], idx: Vec::new(), val: Vec::new() };
        let bj0 = BlockJacobi::from_blocks(&empty, &[])?;
        let (x0, s0) = solve_pcg(&empty, &[], &bj0, &PcgOptions::default())?;
        assert!(x0.is_empty());
        assert_eq!(s0.iterations, 0);
        assert_eq!(s0.residual, 0.0);

        // 1x1 SPD.
        let one = csr_from_dense(1, &[4.0]);
        let bj1 = BlockJacobi::scalar(&one)?;
        let (x1, s1) = solve_pcg(&one, &[10.0], &bj1, &PcgOptions::default())?;
        assert!((x1.first().copied().unwrap_or(0.0) - 2.5).abs() <= 1e-14);
        assert_eq!(s1.iterations, 1);

        // Zero RHS fast path on an SPD matrix.
        let a = tridiagonal(25, 2.0);
        let bj = BlockJacobi::scalar(&a)?;
        let (xz, sz) = solve_pcg(&a, &[0.0; 25], &bj, &PcgOptions::default())?;
        assert!(xz.iter().all(|&v| v == 0.0));
        assert_eq!(sz.iterations, 0);
        assert_eq!(sz.residual, 0.0);

        // Zero RHS on a matrix with a zero diagonal still reports NotPositiveDefinite.
        let bad_diag = csr_from_dense(2, &[2.0, 0.0, 0.0, 0.0]);
        let ok_precond = BlockJacobi::scalar(&csr_from_dense(2, &[2.0, 0.0, 0.0, 2.0]))?;
        assert_eq!(solve_pcg(&bad_diag, &[0.0, 0.0], &ok_precond, &PcgOptions::default()).err(), Some(PcgError::NotPositiveDefinite { equation: 1 }));
        Ok(())
    }

    #[test]
    fn power_of_two_rhs_scaling_is_bit_identical() -> std::result::Result<(), Box<dyn std::error::Error>> {
        let a = block_spd(40, 3);
        let blocks: Vec<Range<usize>> = (0..40).map(|k| 3 * k..3 * (k + 1)).collect();
        let precond = BlockJacobi::from_blocks(&a, &blocks)?;
        let b: Vec<f64> = (0..a.n).map(|i| libm::sin(0.19 * (i as f64 + 1.0))).collect();
        let (x_ref, s_ref) = solve_pcg(&a, &b, &precond, &PcgOptions::default())?;
        for exp in [-300, -40, 40, 300] {
            let b_scaled: Vec<f64> = b.iter().map(|&v| libm::scalbn(v, exp)).collect();
            let (x_s, s_s) = solve_pcg(&a, &b_scaled, &precond, &PcgOptions::default())?;
            assert_eq!(s_s.iterations, s_ref.iterations, "exp={exp}");
            assert_eq!(s_s.residual.to_bits(), s_ref.residual.to_bits(), "exp={exp}");
            assert!(x_s.iter().zip(&x_ref).all(|(&xs, &xr)| xs.to_bits() == libm::scalbn(xr, exp).to_bits()), "bit mismatch at exp={exp}");
        }
        Ok(())
    }

    #[test]
    fn bit_identical_across_thread_counts_above_parallel_threshold() -> std::result::Result<(), Box<dyn std::error::Error>> {
        // > VEC_BLOCK (4096) unknowns and > BLOCK_GROUP (1024) blocks to exercise all parallel paths.
        let nodes = 1500;
        let a = block_spd(nodes, 3);
        let blocks: Vec<Range<usize>> = (0..nodes).map(|k| 3 * k..3 * (k + 1)).collect();
        let b: Vec<f64> = (0..a.n).map(|i| libm::sin(0.013 * (i as f64 + 1.0))).collect();
        let run = || -> std::result::Result<(Vec<f64>, PcgStats), PcgError> {
            let bj = BlockJacobi::from_blocks(&a, &blocks)?;
            solve_pcg(&a, &b, &bj, &PcgOptions::default())
        };
        let (x1, s1) = parallel::with_threads(1, run)?;
        assert!(s1.residual <= DEFAULT_TOLERANCE);
        for threads in [2, 7] {
            let (xt, st) = parallel::with_threads(threads, run)?;
            assert_eq!(st.iterations, s1.iterations, "threads={threads}");
            assert_eq!(st.residual.to_bits(), s1.residual.to_bits(), "threads={threads}");
            assert_eq!(st.restarts, s1.restarts, "threads={threads}");
            assert!(x1.iter().zip(&xt).all(|(u, v)| u.to_bits() == v.to_bits()), "solution bits differ on {threads} threads");
        }
        Ok(())
    }

    #[test]
    fn refuses_indefinite_saddle_point_and_singular_matrices() -> std::result::Result<(), Box<dyn std::error::Error>> {
        // 1. Indefinite saddle-point matrix with zero diagonal (Lagrange multiplier block).
        let saddle = csr_from_dense(3, &[4.0, 0.0, 1.0, 0.0, 4.0, 1.0, 1.0, 1.0, 0.0]);
        assert_eq!(BlockJacobi::scalar(&saddle).err(), Some(PcgError::NotPositiveDefinite { equation: 2 }));
        assert_eq!(BlockJacobi::from_blocks(&saddle, std::slice::from_ref(&(0..3))).err(), Some(PcgError::NotPositiveDefinite { equation: 2 }));

        // 2. Positive diagonal blocks but globally indefinite (off-diagonal coupling causes negative eigenvalue).
        // A = [[2, 3], [3, 2]] has eigenvalues 5 and -1; scalar diagonal blocks are positive (2, 2).
        let indef = csr_from_dense(2, &[2.0, 3.0, 3.0, 2.0]);
        let sj = BlockJacobi::scalar(&indef)?;
        let err = solve_pcg(&indef, &[1.0, -1.0], &sj, &PcgOptions::default());
        assert!(matches!(err, Err(PcgError::Indefinite { .. })), "expected Indefinite, got {err:?}");

        // 3. Singular free Laplacian (constant vector is a nullspace mode) with unbalanced RHS.
        let lap = csr_from_dense(
            4,
            &[
                1.0, -1.0, 0.0, 0.0, //
                -1.0, 2.0, -1.0, 0.0, //
                0.0, -1.0, 2.0, -1.0, //
                0.0, 0.0, -1.0, 1.0,
            ],
        );
        let lap_j = BlockJacobi::scalar(&lap)?;
        let err = solve_pcg(&lap, &[1.0, 0.0, 0.0, 0.0], &lap_j, &PcgOptions::default());
        assert!(matches!(err, Err(PcgError::Indefinite { .. })), "expected singular curvature refusal, got {err:?}");
        Ok(())
    }

    #[test]
    fn refuses_non_positive_preconditioner_and_max_iterations_exhaustion() -> std::result::Result<(), Box<dyn std::error::Error>> {
        struct BadPrecond;
        impl Preconditioner for BadPrecond {
            fn apply(&self, r: &[f64], z: &mut [f64]) -> std::result::Result<(), PcgError> {
                for (zi, &ri) in z.iter_mut().zip(r) {
                    *zi = -ri;
                }
                Ok(())
            }
            fn entries(&self) -> usize {
                0
            }
        }
        let a = tridiagonal(10, 2.0);
        let b = vec![1.0; 10];
        let err = solve_pcg(&a, &b, &BadPrecond, &PcgOptions::default());
        assert!(matches!(err, Err(PcgError::Indefinite { .. })), "expected Indefinite, got {err:?}");

        // Exhaust max_iterations on a 100-DOF tridiagonal system.
        let big = tridiagonal(100, 2.0);
        let bj = BlockJacobi::scalar(&big)?;
        let opts = PcgOptions { tolerance: DEFAULT_TOLERANCE, max_iterations: 2 };
        let err = solve_pcg(&big, &[1.0; 100], &bj, &opts);
        assert!(matches!(err, Err(PcgError::NotConverged { iterations: 2, .. })), "expected NotConverged, got {err:?}");
        Ok(())
    }

    #[test]
    fn refuses_hostile_inputs_and_respects_cancellation() -> std::result::Result<(), Box<dyn std::error::Error>> {
        let a = tridiagonal(8, 2.0);
        let bj = BlockJacobi::scalar(&a)?;
        let b = vec![1.0; 8];

        // Bad tolerances and iteration caps.
        for bad_tol in [0.0, -0.01, f64::NAN, f64::INFINITY, 1e-16, 0.5] {
            let opts = PcgOptions { tolerance: bad_tol, max_iterations: 100 };
            assert!(matches!(solve_pcg(&a, &b, &bj, &opts), Err(PcgError::Invalid(_))), "tol={bad_tol}");
        }
        for bad_cap in [0, MAX_ITERATIONS_CAP + 1] {
            let opts = PcgOptions { tolerance: DEFAULT_TOLERANCE, max_iterations: bad_cap };
            assert!(matches!(solve_pcg(&a, &b, &bj, &opts), Err(PcgError::Invalid(_))), "cap={bad_cap}");
        }

        // Non-finite RHS.
        let mut nan_b = b.clone();
        if let Some(v) = nan_b.get_mut(3) {
            *v = f64::NAN;
        }
        assert!(matches!(solve_pcg(&a, &nan_b, &bj, &PcgOptions::default()), Err(PcgError::Invalid(_))));
        let mut inf_b = b.clone();
        if let Some(v) = inf_b.get_mut(1) {
            *v = f64::INFINITY;
        }
        assert!(matches!(solve_pcg(&a, &inf_b, &bj, &PcgOptions::default()), Err(PcgError::Invalid(_))));

        // Dimension mismatch & bad block partition.
        assert!(matches!(solve_pcg(&a, &[1.0; 3], &bj, &PcgOptions::default()), Err(PcgError::Internal(_))));
        assert!(matches!(BlockJacobi::from_blocks(&a, std::slice::from_ref(&(0..4))), Err(PcgError::Internal(_))));
        assert!(matches!(BlockJacobi::from_blocks(&a, &[0..5, 4..8]), Err(PcgError::Internal(_))));

        // Cooperative cancellation.
        let progress = fieldcraft_model::progress::Progress::new();
        progress.cancel();
        let cancelled = fieldcraft_model::progress::scoped(Some(progress), || solve_pcg(&a, &b, &bj, &PcgOptions::default()));
        assert_eq!(cancelled, Err(PcgError::Cancelled));

        // Option validation refuses deferred AMG by name.
        let amg = IterativeOptions { preconditioner: PreconditionerKind::Amg, ..IterativeOptions::default() };
        assert!(matches!(amg.validate(), Err(Error::NotSupported(msg)) if msg.contains("amg")));

        // Connected-component constant nullspace check catches an isolated singular block while passing SPD blocks.
        let spd = tridiagonal(4, 2.0);
        assert!(check_constant_null_modes(&spd).is_ok());
        // Build 7x7 block-diagonal: rows 0..4 SPD tridiagonal, rows 4..7 singular 1D Neumann Laplacian [1,-1,0; -1,2,-1; 0,-1,1].
        let mut mixed = vec![0.0_f64; 49];
        for i in 0..4 {
            mixed[i * 7 + i] = 2.0;
            if i > 0 {
                mixed[i * 7 + i - 1] = -1.0;
            }
            if i + 1 < 4 {
                mixed[i * 7 + i + 1] = -1.0;
            }
        }
        let neumann = [[1.0, -1.0, 0.0], [-1.0, 2.0, -1.0], [0.0, -1.0, 1.0]];
        for r in 0..3 {
            for c in 0..3 {
                mixed[(4 + r) * 7 + (4 + c)] = neumann[r][c];
            }
        }
        let mixed_csr = csr_from_dense(7, &mixed);
        assert!(matches!(check_constant_null_modes(&mixed_csr), Err(PcgError::NotPositiveDefinite { equation }) if (4..7).contains(&equation)));
        Ok(())
    }

    #[test]
    fn handles_extreme_scale_curvature_without_overflow() -> std::result::Result<(), Box<dyn std::error::Error>> {
        // Sequential path: A = [1e-200], b = [1] gives p = [1e200]; (p * d) * p avoids p * p overflow.
        let tiny = csr_from_dense(1, &[1e-200]);
        let bj = BlockJacobi::scalar(&tiny)?;
        let (x, stats) = solve_pcg(&tiny, &[1.0], &bj, &PcgOptions::default())?;
        assert!(stats.residual <= DEFAULT_TOLERANCE);
        assert!((x[0] - 1e200).abs() <= 1e-12 * 1e200, "x={}", x[0]);

        // Parallel path (n > VEC_BLOCK): diagonal matrix of 1e-200 with unit RHS.
        let n = VEC_BLOCK + 16;
        let ptr: Vec<usize> = (0..=n).collect();
        let idx: Vec<usize> = (0..n).collect();
        let val = vec![1e-200; n];
        let big_tiny = Csr { n, ptr, idx, val };
        let bj_big = BlockJacobi::scalar(&big_tiny)?;
        let (xb, stats_b) = solve_pcg(&big_tiny, &vec![1.0; n], &bj_big, &PcgOptions::default())?;
        assert!(stats_b.residual <= DEFAULT_TOLERANCE);
        assert!((xb[0] - 1e200).abs() <= 1e-12 * 1e200, "xb[0]={}", xb[0]);
        Ok(())
    }

    #[test]
    fn verifies_rescaled_solution_in_scaled_space() -> std::result::Result<(), Box<dyn std::error::Error>> {
        // A = [2], b = [f64::from_bits(1)]: scaled solution is 0.5, which rounds to 0.0 on rescaling.
        let two = csr_from_dense(1, &[2.0]);
        let bj2 = BlockJacobi::scalar(&two)?;
        let err = solve_pcg(&two, &[f64::from_bits(1)], &bj2, &PcgOptions::default());
        assert!(matches!(err, Err(PcgError::NotConverged { .. })), "expected NotConverged on underflow to zero, got {err:?}");

        // A = [4], b = [f64::from_bits(1)]: scaled solution is 0.25, which rounds to 0.0 on rescaling.
        let four = csr_from_dense(1, &[4.0]);
        let bj4 = BlockJacobi::scalar(&four)?;
        let err4 = solve_pcg(&four, &[f64::from_bits(1)], &bj4, &PcgOptions::default());
        assert!(matches!(err4, Err(PcgError::NotConverged { .. })), "expected NotConverged for A=[4], got {err4:?}");

        // Adjacent input b = f64::from_bits(2) rescales cleanly to representable f64::from_bits(1).
        let (x, stats) = solve_pcg(&two, &[f64::from_bits(2)], &bj2, &PcgOptions::default())?;
        assert_eq!(x[0].to_bits(), 1);
        assert_eq!(stats.residual, 0.0);
        Ok(())
    }
}
