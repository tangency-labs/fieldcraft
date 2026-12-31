//! Inertia relief for linear static analysis of free and partly supported structures.
//!
//! When a connected structure has fewer supports than rigid-body motions (or none at all), its
//! stiffness matrix is singular on the remaining rigid-body subspace `Z` (`K_ff Z = 0`). Following
//! M. Géradin and D. J. Rixen, *Mechanical Vibrations: Theory and Application to Structural
//! Dynamics*, 3rd ed., Wiley, 2015 (elastic flexibility of neutrally stable systems and solution
//! of singular systems via temporary constraints and generalized inverses):
//!
//! 1. Solve `(Zᵀ M_ff Z) a_z = Zᵀ f_f` for the rigid-body acceleration `a`, giving the balanced
//!    load `g = f_f − M_ff Z a_z` orthogonal to `Z`.
//! 2. Pick a minimal set `S` of temporary supports that makes `Z_S` nonsingular, solve
//!    `K_ff q = g` with `q_S = 0`, verify that the reactions at `S` vanish to round-off, and
//!    project out the rigid-body component (`Zᵀ M_ff q = 0`) so the elastic displacements do not
//!    depend on which temporary supports were chosen.

use fieldcraft_fem::DofKind;
use fieldcraft_fem::plane::Theory;

use crate::analysis::{InertiaReliefResult, RigidBasis, factor_error, factor_raw, rigid_body_basis};
use crate::cholesky::{Factor, FactorError};
use crate::constraints::Reduction;
use crate::sparse::Csr;
use crate::system::{BALANCE_TOLERANCE, Mesh};
use crate::{Error, Limits, Result};

/// Maximum sweeps for the `<= 6 × 6` classical symmetric Jacobi eigensolver.
///
/// One sweep of an `n × n` symmetric matrix visits `n (n − 1) / 2` off-diagonal pairs (`3` for
/// `3 × 3`, `15` for `6 × 6`). Classical Jacobi converges quadratically and reaches IEEE 754 `f64`
/// precision in 5–10 sweeps in practice (G. H. Golub and C. F. Van Loan, *Matrix Computations*,
/// 4th ed., Johns Hopkins University Press, 2013); 50 sweeps gives a wide safety margin
/// before reporting non-convergence.
const JACOBI_MAX_SWEEPS: usize = 50;

/// Relative off-diagonal convergence tolerance for `<= 6 × 6` classical Jacobi.
///
/// Each plane rotation introduces rounding error of `O(u)` relative to the matrix scale, where
/// `u = f64::EPSILON / 2` is the unit round-off (N. J. Higham, *Accuracy and Stability of
/// Numerical Algorithms*, 2nd ed., SIAM, 2002; Golub & Van Loan). `16 * f64::EPSILON`
/// (`≈ 3.55e-15`, a small multiple of `n * u` for `n <= 6`) stops once off-diagonal entries are at
/// rounding level without stalling on repeated or clustered eigenvalues.
const JACOBI_OFF_DIAG_TOL: f64 = 16.0 * f64::EPSILON;

/// Relative inertia threshold below which a geometric rigid direction is treated as massless (e.g.
/// rotation of a collinear truss about its axis), applied independently to the translational block
/// (mass, kg) and to the rotational block about the free centre of mass (rotary inertia, kg·m²).
/// Derived as `10⁴ × u` above IEEE 754 `f64` eigenvalue perturbation (`u ≈ 1.1e-16` after assembly
/// and centre-of-mass parallel-axis shifts; Golub & Van Loan 2013, §8.1), so cancellation noise in
/// zero-inertia axes is suppressed while physical slenderness ratios well below `1e-10` remain kept.
const ZERO_MASS_MODE: f64 = 1e-12; // unit-factors: relative eigenvalue ratio tolerance (10^4 * u)

/// Relative stiffness residual below which a rigid vector is a candidate for the nullspace of
/// `K_ff`, measured in the diagonally equilibrated energy norm `‖D⁻¹/² K_ff z‖₂ ≤ tol · ‖D¹/² z‖₂`
/// (`D = diag(K_ff)`), which is dimensionless across translational and rotational rows.
/// Derived at `~√ε_mach` (`≈ 1.5e-8`, rounded to `1e-8`; Higham *Accuracy and Stability of
/// Numerical Algorithms*, 2nd ed., SIAM, 2002) so assembly cancellation errors up to `O(κ u)` in
/// moderately ill-conditioned meshes stay in the nullspace. Before any rigid mode is accepted,
/// `solve_inertia_relief` first attempts `factor_raw(&kff, limits)` (`PIVOT_TOLERANCE = 1e-10`) so
/// finite soft elastic restraints (e.g. a grounded spring with `k_spring / k_member = 1e-9`) solve
/// directly as already supported with zero rigid-body acceleration.
const RIGID_NULLSPACE_TOL: f64 = 1e-8;

/// Relative pivot threshold below which the temporary support matrix `Z_S` is considered singular,
/// matching the `10⁴ × u` linear-elimination conditioning margin above IEEE 754 `f64` rounding so
/// near-dependent temporary supports are rejected before Cholesky factorization.
const SUPPORT_PIVOT_TOL: f64 = 1e-12; // unit-factors: relative QR pivot tolerance (10^4 * u)

/// Solution of an inertia-relief static step.
pub(crate) struct SolvedInertiaRelief {
    pub(crate) u: Vec<f64>,
    pub(crate) a_full: Vec<f64>,
    pub(crate) ma_full: Vec<f64>,
    pub(crate) summary: InertiaReliefResult,
    pub(crate) factor_entries: usize,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn row_dot(a: &Csr, row: usize, x: &[f64]) -> f64 {
    let (cols, vals) = a.row(row);
    cols.iter().zip(vals).map(|(c, v)| v * x.get(*c).copied().unwrap_or(0.0)).sum()
}

/// Disjoint-set union-find over `0..n`.
struct DisjointSet {
    parent: Vec<usize>,
    rank: Vec<u8>,
}

impl DisjointSet {
    fn new(n: usize) -> Self {
        Self { parent: (0..n).collect(), rank: vec![0; n] }
    }

    fn find(&mut self, mut x: usize) -> usize {
        while let Some(&p) = self.parent.get(x) {
            if p == x {
                break;
            }
            let gp = self.parent.get(p).copied().unwrap_or(p);
            if let Some(slot) = self.parent.get_mut(x) {
                *slot = gp;
            }
            x = gp;
        }
        x
    }

    fn union(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra == rb {
            return;
        }
        let rank_a = self.rank.get(ra).copied().unwrap_or(0);
        let rank_b = self.rank.get(rb).copied().unwrap_or(0);
        if rank_a < rank_b {
            if let Some(p) = self.parent.get_mut(ra) {
                *p = rb;
            }
        } else if rank_a > rank_b {
            if let Some(p) = self.parent.get_mut(rb) {
                *p = ra;
            }
        } else {
            if let Some(p) = self.parent.get_mut(rb) {
                *p = ra;
            }
            if let Some(r) = self.rank.get_mut(ra) {
                *r = r.saturating_add(1);
            }
        }
    }
}

/// Verify that all free equations in `kff` belong to one structurally connected component (at
/// the layout-slot level, unioning over both the unreduced stiffness matrix `k` so elements sharing a
/// fully prescribed node stay connected, and `kff` so coupled/tied parts stay connected).
fn check_connected(mesh: &Mesh, red: &Reduction, k: &Csr, kff: &Csr) -> Result<()> {
    let neq = red.neq();
    let total_slots = mesh.layout.slots();
    let mut slot_to_compact = vec![usize::MAX; total_slots];
    let mut first_dof_of_compact = Vec::new();
    for e in 0..neq {
        let dof = red.eq_dof.get(e).copied().ok_or_else(|| Error::Internal("equation dof".into()))?;
        let (slot, _) = mesh.layout.locate(dof).ok_or_else(|| Error::Internal("dof slot".into()))?;
        let mapped = slot_to_compact.get_mut(slot).ok_or_else(|| Error::Internal("slot index".into()))?;
        if *mapped == usize::MAX {
            *mapped = first_dof_of_compact.len();
            first_dof_of_compact.push((slot, dof));
        }
    }
    if first_dof_of_compact.len() <= 1 || total_slots <= 1 {
        return Ok(());
    }
    let mut dsu = DisjointSet::new(total_slots);
    for d1 in 0..k.n {
        let Some((s1, _)) = mesh.layout.locate(d1) else { continue };
        let (cols, vals) = k.row(d1);
        for (&d2, &val) in cols.iter().zip(vals) {
            if val != 0.0
                && let Some((s2, _)) = mesh.layout.locate(d2)
            {
                dsu.union(s1, s2);
            }
        }
    }
    for e1 in 0..neq {
        let Some(&d1) = red.eq_dof.get(e1) else { continue };
        let Some((s1, _)) = mesh.layout.locate(d1) else { continue };
        let (cols, vals) = kff.row(e1);
        for (&e2, &val) in cols.iter().zip(vals) {
            if val != 0.0
                && let Some(&d2) = red.eq_dof.get(e2)
                && let Some((s2, _)) = mesh.layout.locate(d2)
            {
                dsu.union(s1, s2);
            }
        }
    }
    let mut root_dofs: Vec<(usize, usize)> = Vec::new();
    for &(slot, dof) in &first_dof_of_compact {
        let root = dsu.find(slot);
        if !root_dofs.iter().any(|(r, _)| *r == root) {
            root_dofs.push((root, dof));
        }
    }
    if root_dofs.len() > 1 {
        let first = root_dofs.first().map_or(0, |x| x.1);
        let second = root_dofs.get(1).map_or(0, |x| x.1);
        return Err(Error::Invalid(format!(
            "the model has {} disconnected parts (e.g., {} and {}); inertia relief requires one connected structure (tie or couple the parts together)",
            root_dofs.len(),
            mesh.describe_dof(first),
            mesh.describe_dof(second),
        )));
    }
    Ok(())
}

/// Diagonalize a symmetric `n × n` matrix (`n <= 6`) with classical Jacobi rotations
/// (Golub & Van Loan, 4th ed.). Returns `(eigenvalues, eigenvectors)` where
/// `eigenvectors[row][mode]` is component `row` of `mode`, or [`Error::NotConverged`] when the
/// matrix is non-finite or the off-diagonal residual stays above [`JACOBI_OFF_DIAG_TOL`] after
/// [`JACOBI_MAX_SWEEPS`] sweeps.
fn jacobi_symmetric(n: usize, a_in: &[[f64; 6]; 6]) -> Result<([f64; 6], [[f64; 6]; 6])> {
    let pairs = n.saturating_mul(n.saturating_sub(1)) / 2;
    jacobi_symmetric_with_cap(n, a_in, JACOBI_MAX_SWEEPS * pairs.max(1))
}

fn jacobi_symmetric_with_cap(n: usize, a_in: &[[f64; 6]; 6], max_rotations: usize) -> Result<([f64; 6], [[f64; 6]; 6])> {
    if n > 6 {
        return Err(Error::Internal("jacobi_symmetric size exceeds 6".into()));
    }
    for i in 0..n {
        for j in 0..n {
            if !a_in[i][j].is_finite() {
                return Err(Error::NotConverged("the rigid-body Jacobi eigensolver received a non-finite entry".into()));
            }
        }
    }
    let mut a = [[0.0; 6]; 6];
    for i in 0..n {
        a[i][i] = a_in[i][i];
        for j in (i + 1)..n {
            let sym = 0.5 * (a_in[i][j] + a_in[j][i]);
            a[i][j] = sym;
            a[j][i] = sym;
        }
    }
    let mut v = [[0.0; 6]; 6];
    for i in 0..n {
        v[i][i] = 1.0;
    }
    if n <= 1 {
        let evals = [if n == 1 { a[0][0] } else { 0.0 }, 0.0, 0.0, 0.0, 0.0, 0.0];
        return Ok((evals, v));
    }
    let scale = (0..n).flat_map(|i| (0..n).map(move |j| a[i][j].abs())).fold(0.0f64, f64::max);
    if scale == 0.0 {
        return Ok(([0.0; 6], v));
    }
    for i in 0..n {
        for j in 0..n {
            a[i][j] /= scale;
        }
    }
    let largest_off = |mat: &[[f64; 6]; 6]| -> (usize, usize, f64) {
        let (mut p, mut q, mut max_rel) = (0usize, 1usize, 0.0f64);
        for i in 0..n {
            for j in (i + 1)..n {
                let val = mat[i][j].abs();
                if val <= f64::MIN_POSITIVE && val.is_finite() {
                    continue;
                }
                // Demmel & Veselić (1992) relative off-diagonal criterion so small coupled
                // subspaces (e.g. a rotated bushing with stiffness [1, 0, 1e16]) are resolved
                // accurately alongside much stiffer orthogonal modes while keeping eigenvectors
                // strictly orthonormal.
                let pair = mat[i][i].abs().sqrt() * mat[j][j].abs().sqrt();
                let denom = if pair > 0.0 { pair } else { mat[i][i].abs().max(mat[j][j].abs()) };
                let rel = if !val.is_finite() {
                    f64::INFINITY
                } else if denom > 0.0 {
                    val / denom
                } else {
                    f64::INFINITY
                };
                if rel > max_rel {
                    max_rel = rel;
                    p = i;
                    q = j;
                }
            }
        }
        (p, q, max_rel)
    };
    for _ in 0..max_rotations {
        let (p, q, max_off) = largest_off(&a);
        if max_off <= JACOBI_OFF_DIAG_TOL {
            break;
        }
        let app = a[p][p];
        let aqq = a[q][q];
        let apq = a[p][q];
        let tau = (aqq - app) / (2.0 * apq);
        let hyp = libm::hypot(1.0, tau);
        let t = if tau >= 0.0 { 1.0 / (tau + hyp) } else { -1.0 / (-tau + hyp) };
        let c = 1.0 / libm::hypot(1.0, t);
        let s = t * c;
        a[p][p] = app - t * apq;
        a[q][q] = aqq + t * apq;
        a[p][q] = 0.0;
        a[q][p] = 0.0;
        for r in 0..n {
            if r == p || r == q {
                continue;
            }
            let arp = a[r][p];
            let arq = a[r][q];
            a[r][p] = c * arp - s * arq;
            a[p][r] = a[r][p];
            a[r][q] = s * arp + c * arq;
            a[q][r] = a[r][q];
        }
        for r in 0..n {
            let vrp = v[r][p];
            let vrq = v[r][q];
            v[r][p] = c * vrp - s * vrq;
            v[r][q] = s * vrp + c * vrq;
        }
    }
    let (_, _, max_off) = largest_off(&a);
    if !(max_off <= JACOBI_OFF_DIAG_TOL) {
        return Err(Error::NotConverged(format!(
            "the {n}×{n} symmetric Jacobi eigensolver did not converge within {max_rotations} rotations (relative off-diagonal residual {max_off:.3e}, tolerance {JACOBI_OFF_DIAG_TOL:.3e})"
        )));
    }
    let mut evals = [0.0; 6];
    for i in 0..n {
        let ev = a[i][i] * scale;
        if !ev.is_finite() {
            return Err(Error::NotConverged("the rigid-body Jacobi eigensolver produced a non-finite eigenvalue".into()));
        }
        evals[i] = ev;
    }
    Ok((evals, v))
}

/// Solve an `n × n` linear system (`n <= 6`) with partial-pivoting Gaussian elimination.
fn solve_small(n: usize, a_in: &[[f64; 6]; 6], b_in: &[f64; 6]) -> Result<[f64; 6]> {
    if n > 6 {
        return Err(Error::Internal("solve_small size exceeds 6".into()));
    }
    let mut a = *a_in;
    let mut b = *b_in;
    for k in 0..n {
        let mut pivot_row = k;
        let mut pivot_abs = a[k][k].abs();
        for r in (k + 1)..n {
            let v = a[r][k].abs();
            if v > pivot_abs {
                pivot_abs = v;
                pivot_row = r;
            }
        }
        if !(pivot_abs > 0.0 && pivot_abs.is_finite()) {
            return Err(Error::Singular("the rigid-body mass matrix is singular".into()));
        }
        if pivot_row != k {
            a.swap(k, pivot_row);
            b.swap(k, pivot_row);
        }
        let piv = a[k][k];
        for r in (k + 1)..n {
            let factor = a[r][k] / piv;
            if factor != 0.0 {
                for c in k..n {
                    a[r][c] -= factor * a[k][c];
                }
                b[r] -= factor * b[k];
            }
        }
    }
    let mut x = [0.0; 6];
    for r in (0..n).rev() {
        let sum: f64 = ((r + 1)..n).map(|c| a[r][c] * x[c]).sum();
        x[r] = (b[r] - sum) / a[r][r];
        if !x[r].is_finite() {
            return Err(Error::Singular("the rigid-body acceleration is not finite".into()));
        }
    }
    Ok(x)
}

/// Test `K_ff z ≈ 0` in the diagonally equilibrated (energy) norm
/// `‖D⁻¹/² K_ff z‖₂ ≤ RIGID_NULLSPACE_TOL · ‖D¹/² z‖₂`, where `D = diag(K_ff)`.
///
/// Scaling row `i` by `D_i⁻¹/²` and column `j` by `D_j⁻¹/²` makes every entry of
/// `D⁻¹/² K_ff D⁻¹/²` dimensionless (bounded in `[−1, 1]` for positive semidefinite stiffness)
/// and gives `D¹/² z` and `D⁻¹/² K_ff z` identical physical units across translational and
/// rotational degrees of freedom, so the check does not depend on the model's length scale.
fn is_in_stiffness_nullspace(z: &[f64], kz: &[f64], k_sqrt_diag: &[f64]) -> bool {
    let mut u_peak = 0.0f64;
    let mut r_peak = 0.0f64;
    for ((&zi, &kzi), &sd) in z.iter().zip(kz).zip(k_sqrt_diag) {
        if sd > 0.0 {
            let u = (sd * zi).abs();
            let r = (kzi / sd).abs();
            if !u.is_finite() || !r.is_finite() {
                return false;
            }
            u_peak = u_peak.max(u);
            r_peak = r_peak.max(r);
        } else if kzi != 0.0 {
            return false;
        }
    }
    if u_peak == 0.0 {
        return r_peak == 0.0;
    }
    if r_peak == 0.0 {
        return true;
    }
    let mut u_sq = 0.0f64;
    let mut r_sq = 0.0f64;
    for ((&zi, &kzi), &sd) in z.iter().zip(kz).zip(k_sqrt_diag) {
        if sd > 0.0 {
            let u = (sd * zi) / u_peak;
            let r = (kzi / sd) / r_peak;
            u_sq += u * u;
            r_sq += r * r;
        }
    }
    let u_norm = u_peak * u_sq.sqrt();
    let r_norm = r_peak * r_sq.sqrt();
    r_norm.is_finite() && u_norm.is_finite() && r_norm <= RIGID_NULLSPACE_TOL * u_norm
}

/// Choose `r = modes.len()` (`1 <= r <= 6`) temporary support equations in `0..neq` that make
/// `Z_S` well-conditioned, preferring positive-stiffness equations weighted by `k_sqrt_diag` and
/// falling back to unweighted `modes` columns when a remaining rigid direction has zero stiffness
/// (e.g., an unrestrained zero-stiffness bushing axis).
fn select_temporary_supports(modes: &[Vec<f64>], k_sqrt_diag: &[f64]) -> Result<Vec<usize>> {
    let r = modes.len();
    let neq = k_sqrt_diag.len();
    let mut raw_work = modes.to_vec();
    let max_weighted = raw_work.iter().flat_map(|row| row.iter().zip(k_sqrt_diag).map(|(zi, w)| (w * zi).abs())).fold(0.0f64, f64::max);
    let max_raw = raw_work.iter().flat_map(|row| row.iter()).fold(0.0f64, |m, v| m.max(v.abs()));
    if !(max_raw > 0.0 && max_raw.is_finite()) {
        return Err(Error::Singular("could not find temporary supports for inertia relief: rigid-body modes vanish".into()));
    }
    let mut supports = Vec::with_capacity(r);
    let mut used = vec![false; neq];
    for step in 0..r {
        let mut best_w: Option<(usize, usize, f64)> = None;
        let mut best_u: Option<(usize, usize, f64)> = None;
        for (row_idx, row) in raw_work.iter().enumerate().skip(step) {
            for (col_idx, (&val, &w)) in row.iter().zip(k_sqrt_diag).enumerate() {
                if used.get(col_idx).copied().unwrap_or(true) {
                    continue;
                }
                let raw_mag = val.abs();
                if !raw_mag.is_finite() {
                    continue;
                }
                if best_u.is_none_or(|(_, _, b)| raw_mag > b) {
                    best_u = Some((row_idx, col_idx, raw_mag));
                }
                if w > 0.0 {
                    let w_mag = w * raw_mag;
                    if w_mag.is_finite() && best_w.is_none_or(|(_, _, b)| w_mag > b) {
                        best_w = Some((row_idx, col_idx, w_mag));
                    }
                }
            }
        }
        let chosen = if max_weighted > 0.0
            && max_weighted.is_finite()
            && let Some((row_idx, col_idx, mag)) = best_w
            && mag > SUPPORT_PIVOT_TOL * max_weighted
        {
            Some((row_idx, col_idx))
        } else if let Some((row_idx, col_idx, mag)) = best_u
            && mag > SUPPORT_PIVOT_TOL * max_raw
        {
            Some((row_idx, col_idx))
        } else {
            None
        };
        let Some((best_row, best_col)) = chosen else {
            return Err(Error::Singular(
                "singular system: could not select independent temporary supports for inertia relief (near-dependent rigid-body modes or mechanism)"
                    .into(),
            ));
        };
        raw_work.swap(step, best_row);
        if let Some(flag) = used.get_mut(best_col) {
            *flag = true;
        }
        supports.push(best_col);
        let pivot = raw_work.get(step).and_then(|row| row.get(best_col)).copied().unwrap_or(0.0);
        let pivot_row = raw_work.get(step).cloned().unwrap_or_default();
        for row in raw_work.iter_mut().skip(step + 1) {
            let entry = row.get(best_col).copied().unwrap_or(0.0);
            let factor = entry / pivot;
            if factor != 0.0 {
                for (dst, &src) in row.iter_mut().zip(&pivot_row) {
                    *dst -= factor * src;
                }
            }
            if let Some(slot) = row.get_mut(best_col) {
                *slot = 0.0;
            }
        }
    }
    Ok(supports)
}

/// Restrict `a` (`n × n`) to rows and columns with `keep_map[i] != usize::MAX`.
fn restrict_csr(a: &Csr, keep_map: &[usize], m: usize) -> Csr {
    let mut ptr = Vec::with_capacity(m + 1);
    ptr.push(0);
    let mut idx = Vec::new();
    let mut val = Vec::new();
    for (row, &new_row) in keep_map.iter().enumerate() {
        if new_row == usize::MAX {
            continue;
        }
        let (cols, vals) = a.row(row);
        for (&col, &v) in cols.iter().zip(vals) {
            if let Some(&new_col) = keep_map.get(col)
                && new_col != usize::MAX
            {
                idx.push(new_col);
                val.push(v);
            }
        }
        ptr.push(idx.len());
    }
    Csr { n: m, ptr, idx, val }
}

fn remap_factor_error(e: FactorError, inv_keep: &[usize], mesh: &Mesh, red: &Reduction) -> Error {
    let mapped = match e {
        FactorError::NotPositiveDefinite { column } => FactorError::NotPositiveDefinite { column: inv_keep.get(column).copied().unwrap_or(column) },
        FactorError::Singular { column } => FactorError::Singular { column: inv_keep.get(column).copied().unwrap_or(column) },
        other => other,
    };
    factor_error(mapped, mesh, red)
}

fn verify_temporary_reactions(
    kff: &Csr,
    q: &[f64],
    g_q: &[f64],
    f_eff_q: &[f64],
    m_a_q: &[f64],
    supports: &[usize],
    mesh: &Mesh,
    red: &Reduction,
) -> Result<()> {
    let neq = q.len();
    let (mut trans_scale, mut rot_scale) = (0.0f64, 0.0f64);
    for i in 0..neq {
        let is_rot = red.eq_dof.get(i).and_then(|d| mesh.kind(*d)).and_then(DofKind::direction).is_some_and(|dir| dir >= 3);
        let (cols, vals) = kff.row(i);
        let abs_kq: f64 = cols.iter().zip(vals).map(|(c, v)| (v * q.get(*c).copied().unwrap_or(0.0)).abs()).sum();
        let s = abs_kq + f_eff_q.get(i).copied().unwrap_or(0.0).abs() + m_a_q.get(i).copied().unwrap_or(0.0).abs();
        if is_rot {
            rot_scale = rot_scale.max(s);
        } else {
            trans_scale = trans_scale.max(s);
        }
    }
    for &s_eq in supports {
        let dof = red.eq_dof.get(s_eq).copied().ok_or_else(|| Error::Internal("support eq_dof".into()))?;
        let is_rot = mesh.kind(dof).and_then(DofKind::direction).is_some_and(|dir| dir >= 3);
        let react = row_dot(kff, s_eq, q) - g_q.get(s_eq).copied().unwrap_or(0.0);
        let scale = if is_rot { rot_scale } else { trans_scale };
        let bad = !react.is_finite() || (scale > 0.0 && react.abs() > BALANCE_TOLERANCE * scale) || (scale == 0.0 && react != 0.0);
        if bad {
            return Err(Error::Singular(format!(
                "inertia relief failed equilibrium check: temporary support at {} carried reaction {react:.3e} (scale {scale:.3e})",
                mesh.describe_dof(dof),
            )));
        }
    }
    Ok(())
}

/// Solve a normal supported system from an already-computed Cholesky factor.
fn solve_already_supported_with_factor(
    chol: Factor,
    f_eff_q: Vec<f64>,
    mesh: &Mesh,
    red: &Reduction,
    basis: &RigidBasis,
    warnings: &mut Vec<String>,
) -> Result<SolvedInertiaRelief> {
    let mut q = f_eff_q;
    chol.solve(&mut q)?;
    let u = red.expand(&q, true);
    if u.iter().any(|x| !x.is_finite()) {
        return Err(Error::Singular("the solution is not finite; the model is ill-conditioned".into()));
    }
    warnings.push(
        "the model is already supported against rigid-body motion; inertia relief added no supports and rigid-body acceleration is zero".into(),
    );
    Ok(SolvedInertiaRelief {
        u,
        a_full: vec![0.0; mesh.dofs()],
        ma_full: vec![0.0; mesh.dofs()],
        summary: InertiaReliefResult { linear: [0.0; 3], angular: [0.0; 3], center_of_mass: basis.center_of_mass },
        factor_entries: chol.entries(),
    })
}

/// Factor a normal system when `r == 0` (the structure is already fully supported).
fn solve_already_supported(
    kff: &Csr,
    f_eff_q: Vec<f64>,
    mesh: &Mesh,
    red: &Reduction,
    basis: &RigidBasis,
    limits: &Limits,
    warnings: &mut Vec<String>,
) -> Result<SolvedInertiaRelief> {
    let chol: Factor = factor_raw(kff, limits).map_err(|e| factor_error(e, mesh, red))?;
    solve_already_supported_with_factor(chol, f_eff_q, mesh, red, basis, warnings)
}

/// Build an `M_ff`-orthonormal basis for the massive rigid-body directions in `red.eq_dof`,
/// evaluating the translational mass block (kg) and the rotational inertia block about the free
/// centre of mass (kg·m²) separately so the massless-mode test [`ZERO_MASS_MODE`] never compares
/// kilograms against kilogram-metres squared.
struct MassBasis {
    phi: Vec<Vec<f64>>,
}

fn build_mass_basis(mesh: &Mesh, red: &Reduction, mff: &Csr, basis: &RigidBasis) -> Result<MassBasis> {
    let neq = red.neq();
    let slot_xyz = |slot: usize| -> Result<[f64; 3]> {
        mesh.xyz
            .get(slot)
            .copied()
            .or_else(|| slot.checked_sub(mesh.labels.len()).and_then(|k| mesh.points.get(k)).map(|p| p.xyz))
            .ok_or_else(|| Error::Internal(format!("degree of freedom slot {slot} has no position")))
    };

    let trans_dirs: Vec<usize> = (0..3).filter(|&d| basis.active[d]).collect();
    let rot_dirs: Vec<usize> = (3..6).filter(|&d| basis.active[d]).collect();
    let nt = trans_dirs.len();
    let nr = rot_dirs.len();
    let mut active_dirs = Vec::with_capacity(nt + nr);
    active_dirs.extend_from_slice(&trans_dirs);
    active_dirs.extend_from_slice(&rot_dirs);
    let m_dirs = active_dirs.len();

    // 1. Translational block G_tt = R_tᵀ M_ff R_t (units: kg).
    let mut r_t: Vec<Vec<f64>> = Vec::with_capacity(nt);
    let mut m_rt: Vec<Vec<f64>> = Vec::with_capacity(nt);
    for &dir in &trans_dirs {
        let col: Vec<f64> = red.eq_dof.iter().map(|&dof| basis.r_full[dir].get(dof).copied().unwrap_or(0.0)).collect();
        let mut prod = vec![0.0; neq];
        mff.mul(&col, &mut prod);
        r_t.push(col);
        m_rt.push(prod);
    }
    let mut g_tt = [[0.0; 6]; 6];
    for i in 0..nt {
        for j in i..nt {
            let v = 0.5 * (dot(&r_t[i], &m_rt[j]) + dot(&r_t[j], &m_rt[i]));
            g_tt[i][j] = v;
            g_tt[j][i] = v;
        }
    }

    // Centre of mass of the free DOFs, so rotations are formed directly around the free body's
    // centre of mass without cancellation from distant fixed parts.
    let mut moment = [0.0; 3];
    let mut weight_sum = 0.0;
    for i in 0..nt {
        let mass_d = g_tt[i][i];
        if !(mass_d > 0.0 && mass_d.is_finite()) {
            continue;
        }
        weight_sum += mass_d;
        for e in 0..neq {
            let rv = r_t[i][e];
            if rv != 0.0
                && let Some(&dof) = red.eq_dof.get(e)
                && let Some((slot, _)) = mesh.layout.locate(dof)
            {
                let p = slot_xyz(slot)?;
                let w = rv * m_rt[i][e];
                for (acc, x) in moment.iter_mut().zip(p) {
                    *acc += w * x;
                }
            }
        }
    }
    let mut x_ref = if weight_sum > 0.0 && weight_sum.is_finite() { moment.map(|v| v / weight_sum) } else { basis.center_of_mass };
    if mesh.theory == Some(Theory::Axisymmetric) {
        x_ref[0] = 0.0;
        x_ref[2] = 0.0;
    }

    let (evals_t, evecs_t) = jacobi_symmetric(nt, &g_tt)?;
    let max_m = (0..nt).map(|i| evals_t[i]).fold(0.0f64, f64::max);

    let mut phi: Vec<Vec<f64>> = Vec::with_capacity(m_dirs);
    let mut coeff_m: Vec<[f64; 6]> = Vec::with_capacity(m_dirs);
    if max_m > 0.0 && max_m.is_finite() {
        for mode in 0..nt {
            if evals_t[mode] <= ZERO_MASS_MODE * max_m {
                continue;
            }
            let inv_sqrt = 1.0 / evals_t[mode].sqrt();
            let mut c = [0.0; 6];
            let mut vec = vec![0.0; neq];
            for a in 0..nt {
                let w = evecs_t[a][mode] * inv_sqrt;
                c[a] = w;
                for (dst, &src) in vec.iter_mut().zip(&r_t[a]) {
                    *dst += w * src;
                }
            }
            phi.push(vec);
            coeff_m.push(c);
        }
    }
    let nt_kept = phi.len();

    // 2. Rotational block about x_ref, M_ff-orthogonalized against the kept translations (units: kg·m²).
    let mut r_r: Vec<Vec<f64>> = Vec::with_capacity(nr);
    let mut m_rr: Vec<Vec<f64>> = Vec::with_capacity(nr);
    for &dir in &rot_dirs {
        let mut col = vec![0.0; neq];
        for (e, &dof) in red.eq_dof.iter().enumerate() {
            let Some((slot, kind)) = mesh.layout.locate(dof) else { continue };
            let p = slot_xyz(slot)?;
            let [dx, dy, dz] = [p[0] - x_ref[0], p[1] - x_ref[1], p[2] - x_ref[2]];
            col[e] = match dir {
                3 => match kind {
                    DofKind::Uy => -dz,
                    DofKind::Uz => dy,
                    DofKind::Rx => 1.0,
                    _ => 0.0,
                },
                4 => match kind {
                    DofKind::Ux => dz,
                    DofKind::Uz => -dx,
                    DofKind::Ry => 1.0,
                    _ => 0.0,
                },
                5 => match kind {
                    DofKind::Ux => -dy,
                    DofKind::Uy => dx,
                    DofKind::Rz => 1.0,
                    _ => 0.0,
                },
                _ => 0.0,
            };
        }
        let mut prod = vec![0.0; neq];
        mff.mul(&col, &mut prod);
        r_r.push(col);
        m_rr.push(prod);
    }

    let rot_raw_max = (0..nr).map(|j| dot(&r_r[j], &m_rr[j])).fold(0.0f64, f64::max);
    let mut r_r_perp: Vec<Vec<f64>> = Vec::with_capacity(nr);
    let mut m_rr_perp: Vec<Vec<f64>> = Vec::with_capacity(nr);
    let mut rot_coeff: Vec<[f64; 6]> = Vec::with_capacity(nr);
    for j in 0..nr {
        let mut col = r_r[j].clone();
        let mut c = [0.0; 6];
        c[nt + j] = 1.0;
        for k in 0..nt_kept {
            let alpha = dot(&phi[k], &m_rr[j]);
            if alpha != 0.0 {
                for (dst, &src) in col.iter_mut().zip(&phi[k]) {
                    *dst -= alpha * src;
                }
                for a in 0..nt {
                    c[a] -= alpha * coeff_m[k][a];
                }
            }
        }
        let mut prod = vec![0.0; neq];
        mff.mul(&col, &mut prod);
        r_r_perp.push(col);
        m_rr_perp.push(prod);
        rot_coeff.push(c);
    }

    let mut g_rr = [[0.0; 6]; 6];
    for i in 0..nr {
        for j in i..nr {
            let v = 0.5 * (dot(&r_r_perp[i], &m_rr_perp[j]) + dot(&r_r_perp[j], &m_rr_perp[i]));
            g_rr[i][j] = v;
            g_rr[j][i] = v;
        }
    }
    let (evals_r, evecs_r) = jacobi_symmetric(nr, &g_rr)?;
    let rot_scale = rot_raw_max.max((0..nr).map(|i| evals_r[i]).fold(0.0f64, f64::max));
    if rot_scale > 0.0 && rot_scale.is_finite() {
        for mode in 0..nr {
            if evals_r[mode] <= ZERO_MASS_MODE * rot_scale {
                continue;
            }
            let inv_sqrt = 1.0 / evals_r[mode].sqrt();
            let mut c = [0.0; 6];
            let mut vec = vec![0.0; neq];
            for j in 0..nr {
                let w = evecs_r[j][mode] * inv_sqrt;
                for (dst, &src) in vec.iter_mut().zip(&r_r_perp[j]) {
                    *dst += w * src;
                }
                for a in 0..m_dirs {
                    c[a] += w * rot_coeff[j][a];
                }
            }
            phi.push(vec);
            coeff_m.push(c);
        }
    }

    if phi.is_empty() {
        return Err(Error::Invalid("the free degrees of freedom have no mass; inertia relief requires material densities or point masses".into()));
    }
    let _ = (active_dirs, x_ref, coeff_m);
    Ok(MassBasis { phi })
}

/// Project a full-space vector `u_full` onto the global 6-DOF rigid-body basis `basis.r_full`
/// over the movable-slot degrees of freedom `active_dof` in the `M`-inner product, scaling the
/// translational (kg) and rotational (kg·m²) blocks separately for scale invariance. Completely
/// fixed parts (`!active_dof`) are excluded, while any slot with at least one movable DOF keeps
/// all of its DOFs active so internal mechanisms between independently moving parts are caught.
/// Returns `(a_6, residual_fraction)` where `a_6 = [ax, ay, az, rx, ry, rz]` at
/// `basis.center_of_mass` and `residual_fraction = ‖u_act − R_act a_6‖_M² / ‖u_act‖_M²`.
fn project_global_rigid(basis: &RigidBasis, m: &Csr, active_dof: &[bool], u_full: &[f64]) -> Result<([f64; 6], f64)> {
    let dirs: Vec<usize> = (0..6).filter(|&d| basis.active[d]).collect();
    let n = dirs.len();
    let mut a_6 = [0.0; 6];
    let u_act: Vec<f64> = u_full.iter().zip(active_dof).map(|(&v, &act)| if act { v } else { 0.0 }).collect();
    let mut mu_act = vec![0.0; m.n];
    m.mul(&u_act, &mut mu_act);
    let norm_m = dot(&u_act, &mu_act);
    if n == 0 || !(norm_m > 0.0 && norm_m.is_finite()) {
        return Ok((a_6, 0.0));
    }
    let mut r_act: Vec<Vec<f64>> = Vec::with_capacity(n);
    let mut mr_act: Vec<Vec<f64>> = Vec::with_capacity(n);
    for &d in &dirs {
        let col: Vec<f64> = basis.r_full[d].iter().zip(active_dof).map(|(&v, &act)| if act { v } else { 0.0 }).collect();
        let mut prod = vec![0.0; m.n];
        m.mul(&col, &mut prod);
        r_act.push(col);
        mr_act.push(prod);
    }
    let max_m = dirs.iter().enumerate().filter(|&(_, &d)| d < 3).map(|(i, _)| dot(&r_act[i], &mr_act[i])).fold(0.0f64, f64::max);
    let max_i = dirs.iter().enumerate().filter(|&(_, &d)| d >= 3).map(|(i, _)| dot(&r_act[i], &mr_act[i])).fold(0.0f64, f64::max);
    let scale: Vec<f64> = dirs
        .iter()
        .map(|&d| {
            let block_max = if d < 3 { max_m } else { max_i };
            if block_max > 0.0 && block_max.is_finite() { 1.0 / block_max.sqrt() } else { 0.0 }
        })
        .collect();
    let mut g_norm = [[0.0; 6]; 6];
    let mut rhs = [0.0; 6];
    for i in 0..n {
        rhs[i] = scale[i] * dot(&r_act[i], &mu_act);
        for j in i..n {
            let v = 0.5 * scale[i] * scale[j] * (dot(&r_act[i], &mr_act[j]) + dot(&r_act[j], &mr_act[i]));
            g_norm[i][j] = v;
            g_norm[j][i] = v;
        }
    }
    let (evals, evecs) = jacobi_symmetric(n, &g_norm)?;
    let max_ev = (0..n).map(|i| evals[i]).fold(0.0f64, f64::max);
    let mut proj_m = 0.0;
    if max_ev > 0.0 && max_ev.is_finite() {
        for mode in 0..n {
            if evals[mode] <= ZERO_MASS_MODE * max_ev {
                continue;
            }
            let mut c_mode = 0.0;
            for i in 0..n {
                c_mode += evecs[i][mode] * rhs[i];
            }
            let alpha = c_mode / evals[mode];
            proj_m += c_mode * alpha;
            for (i, &di) in dirs.iter().enumerate() {
                a_6[di] += alpha * scale[i] * evecs[i][mode];
            }
        }
    }
    let res = (norm_m - proj_m).max(0.0) / norm_m;
    Ok((a_6, res))
}

/// Solve `K u = f − M R a` with `(Rᵀ M R) a = Rᵀ f` over the reduced free space.
pub(crate) fn solve_inertia_relief(
    mesh: &Mesh,
    red: &Reduction,
    k: &Csr,
    m: &Csr,
    f: &[f64],
    limits: &Limits,
    warnings: &mut Vec<String>,
) -> Result<SolvedInertiaRelief> {
    let neq = red.neq();
    if neq == 0 {
        return Err(Error::Invalid("every degree of freedom is prescribed; there is nothing to solve".into()));
    }
    let [kff, mff] = red.reduce([k, m])?;
    let f_eff_q = red.rhs(f, k);
    let basis = rigid_body_basis(mesh, m)?;

    let MassBasis { phi, .. } = build_mass_basis(mesh, red, &mff, &basis)?;
    let p_dirs = phi.len();

    let mut movable_slot = vec![false; mesh.layout.slots()];
    for &dof in &red.eq_dof {
        if let Some((slot, _)) = mesh.layout.locate(dof) {
            movable_slot[slot] = true;
        }
    }
    for p_vec in &phi {
        let p_full = red.expand(p_vec, false);
        for (dof, &v) in p_full.iter().enumerate() {
            if v != 0.0
                && let Some((slot, _)) = mesh.layout.locate(dof)
            {
                movable_slot[slot] = true;
            }
        }
    }
    let active_dof: Vec<bool> = (0..m.n).map(|dof| mesh.layout.locate(dof).is_some_and(|(s, _)| movable_slot[s])).collect();

    let mut k_phi: Vec<Vec<f64>> = vec![vec![0.0; neq]; p_dirs];
    for (p_vec, kp_vec) in phi.iter().zip(&mut k_phi) {
        kff.mul(p_vec, kp_vec);
    }
    let mut hk = [[0.0; 6]; 6];
    for i in 0..p_dirs {
        for j in i..p_dirs {
            let v = 0.5 * (dot(&phi[i], &k_phi[j]) + dot(&phi[j], &k_phi[i]));
            hk[i][j] = v;
            hk[j][i] = v;
        }
    }
    let (_, evecs_k) = jacobi_symmetric(p_dirs, &hk)?;
    let k_diag = kff.diagonal();
    let k_sqrt_diag: Vec<f64> = k_diag.iter().map(|&d| if d > 0.0 && d.is_finite() { d.sqrt() } else { 0.0 }).collect();
    let k_has_stiffness = k_diag.iter().any(|&d| d != 0.0) || kff.val.iter().any(|&v| v != 0.0);

    let mut modes_z: Vec<Vec<f64>> = Vec::new();
    for mode in 0..p_dirs {
        let mut z = vec![0.0; neq];
        let mut kz = vec![0.0; neq];
        for j in 0..p_dirs {
            let w = evecs_k[j][mode];
            for (dst, &src) in z.iter_mut().zip(&phi[j]) {
                *dst += w * src;
            }
            for (dst, &src) in kz.iter_mut().zip(&k_phi[j]) {
                *dst += w * src;
            }
        }
        let is_rigid = !k_has_stiffness || is_in_stiffness_nullspace(&z, &kz, &k_sqrt_diag);
        if is_rigid {
            // Each accepted rigid mode must expand to one global rigid-body motion of the movable
            // structure rather than an internal mechanism moving parts independently.
            let u_full = red.expand(&z, false);
            let (_, res_m) = project_global_rigid(&basis, m, &active_dof, &u_full)?;
            if res_m > RIGID_NULLSPACE_TOL {
                return Err(Error::Singular(
                    "inertia relief requires one rigid-body motion of the whole model; the model has an internal mechanism or uncoupled rigid part"
                        .into(),
                ));
            }
            modes_z.push(z);
        }
    }

    let r = modes_z.len();
    if r == 0 {
        return solve_already_supported(&kff, f_eff_q, mesh, red, &basis, limits, warnings);
    }
    // Verify that `K_ff` is actually singular before accepting rigid modes: a soft finite elastic
    // restraint (e.g. a grounded spring with `k_spring / k_member = 1e-9`) can slip under the
    // aggregate nullspace threshold while factoring cleanly above `PIVOT_TOLERANCE = 1e-10`.
    if k_has_stiffness && let Ok(chol) = factor_raw(&kff, limits) {
        return solve_already_supported_with_factor(chol, f_eff_q, mesh, red, &basis, warnings);
    }
    check_connected(mesh, red, k, &kff)?;

    // Step 1: (Zᵀ M_ff Z) a_z = Zᵀ f_eff_q.
    let mut m_z: Vec<Vec<f64>> = vec![vec![0.0; neq]; r];
    for (z, mz) in modes_z.iter().zip(&mut m_z) {
        mff.mul(z, mz);
    }
    let mut am = [[0.0; 6]; 6];
    let mut rhs_a = [0.0; 6];
    for i in 0..r {
        rhs_a[i] = dot(&modes_z[i], &f_eff_q);
        for j in i..r {
            let v = dot(&modes_z[i], &m_z[j]);
            am[i][j] = v;
            am[j][i] = v;
        }
    }
    let a_z = solve_small(r, &am, &rhs_a)?;
    let mut a_field_q = vec![0.0; neq];
    for (&ai, z) in a_z.iter().zip(&modes_z) {
        for (dst, &src) in a_field_q.iter_mut().zip(z) {
            *dst += ai * src;
        }
    }

    let a_full = red.expand(&a_field_q, false);
    let mut ma_full = vec![0.0; m.n];
    m.mul(&a_full, &mut ma_full);

    // Recover all 6 global acceleration components at `basis.center_of_mass` from the expanded
    // rigid-body acceleration field so inclined constraints (e.g. diagonal sliders or hinges)
    // preserve their dependent components in the reported summary.
    let (a_6, _) = project_global_rigid(&basis, m, &active_dof, &a_full)?;
    let linear = [a_6[0], a_6[1], a_6[2]];
    let angular = [a_6[3], a_6[4], a_6[5]];
    if linear.iter().chain(&angular).any(|x| !x.is_finite()) {
        return Err(Error::Singular("the rigid-body acceleration is not finite".into()));
    }

    let mut m_a_q = vec![0.0; neq];
    mff.mul(&a_field_q, &mut m_a_q);
    let g_q: Vec<f64> = f_eff_q.iter().zip(&m_a_q).map(|(fv, ma)| fv - ma).collect();

    // Step 2: temporary supports S, solve K_supp q_supp = g_supp, check reactions at S == 0.
    let (mut q, factor_entries) = if !k_has_stiffness {
        if neq > r {
            let err = factor_raw(&kff, limits).err().unwrap_or(FactorError::Singular { column: 0 });
            return Err(factor_error(err, mesh, red));
        }
        let (mut trans_scale_f, mut rot_scale_f) = (0.0f64, 0.0f64);
        for (i, &fv) in f_eff_q.iter().enumerate() {
            let is_rot = red.eq_dof.get(i).and_then(|d| mesh.kind(*d)).and_then(DofKind::direction).is_some_and(|dir| dir >= 3);
            if is_rot {
                rot_scale_f = rot_scale_f.max(fv.abs());
            } else {
                trans_scale_f = trans_scale_f.max(fv.abs());
            }
        }
        for (i, &g_val) in g_q.iter().enumerate() {
            let dof = red.eq_dof.get(i).copied().unwrap_or(0);
            let is_rot = mesh.kind(dof).and_then(DofKind::direction).is_some_and(|dir| dir >= 3);
            let scale_f = if is_rot { rot_scale_f } else { trans_scale_f };
            let bad = !g_val.is_finite() || (scale_f > 0.0 && g_val.abs() > BALANCE_TOLERANCE * scale_f) || (scale_f == 0.0 && g_val != 0.0);
            if bad {
                return Err(Error::Singular(format!(
                    "inertia relief failed equilibrium check at {}: residual force {g_val:.3e}",
                    mesh.describe_dof(dof),
                )));
            }
        }
        (vec![0.0; neq], 0)
    } else {
        let supports = select_temporary_supports(&modes_z, &k_sqrt_diag)?;
        let mut keep_map = vec![0usize; neq];
        for &s_eq in &supports {
            if let Some(slot) = keep_map.get_mut(s_eq) {
                *slot = usize::MAX;
            }
        }
        let m_kept = neq - r;
        let mut inv_keep = Vec::with_capacity(m_kept);
        for (orig, slot) in keep_map.iter_mut().enumerate() {
            if *slot != usize::MAX {
                *slot = inv_keep.len();
                inv_keep.push(orig);
            }
        }
        let (q, entries) = if m_kept == 0 {
            (vec![0.0; neq], 0)
        } else {
            let k_supp = restrict_csr(&kff, &keep_map, m_kept);
            let chol = factor_raw(&k_supp, limits).map_err(|e| remap_factor_error(e, &inv_keep, mesh, red))?;
            let mut rhs_supp: Vec<f64> = inv_keep.iter().map(|&orig| g_q.get(orig).copied().unwrap_or(0.0)).collect();
            chol.solve(&mut rhs_supp)?;
            let mut q = vec![0.0; neq];
            for (&orig, &val) in inv_keep.iter().zip(&rhs_supp) {
                if let Some(slot) = q.get_mut(orig) {
                    *slot = val;
                }
            }
            (q, chol.entries())
        };
        verify_temporary_reactions(&kff, &q, &g_q, &f_eff_q, &m_a_q, &supports, mesh, red)?;
        (q, entries)
    };

    // Project out the arbitrary rigid-body part left by the temporary supports: Zᵀ M_ff q = 0.
    let mut mq = vec![0.0; neq];
    mff.mul(&q, &mut mq);
    let mut proj_rhs = [0.0; 6];
    for (dst, z) in proj_rhs.iter_mut().zip(&modes_z) {
        *dst = dot(z, &mq);
    }
    let c = solve_small(r, &am, &proj_rhs)?;
    for (&ci, z) in c.iter().zip(&modes_z) {
        for (dst, &src) in q.iter_mut().zip(z) {
            *dst -= ci * src;
        }
    }

    let u = red.expand(&q, true);
    if u.iter().any(|x| !x.is_finite()) {
        return Err(Error::Singular("the solution is not finite; the model is ill-conditioned".into()));
    }

    Ok(SolvedInertiaRelief {
        u,
        a_full,
        ma_full,
        summary: InertiaReliefResult { linear, angular, center_of_mass: basis.center_of_mass },
        factor_entries,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn jacobi_symmetric_converges_across_scales() {
        let base = [
            [4.0, 1.2, -0.7, 0.3, -0.5, 0.8],
            [1.2, 3.5, 0.9, -0.4, 0.2, -0.6],
            [-0.7, 0.9, 2.8, 1.1, -0.3, 0.4],
            [0.3, -0.4, 1.1, 5.1, 0.6, -0.2],
            [-0.5, 0.2, -0.3, 0.6, 1.9, 0.7],
            [0.8, -0.6, 0.4, -0.2, 0.7, 3.2],
        ];
        for scale in [1.0e-26, 1.0, 1.0e26] {
            let mut a = [[0.0; 6]; 6];
            for i in 0..6 {
                for j in 0..6 {
                    a[i][j] = base[i][j] * scale;
                }
            }
            let (evals, evecs) = jacobi_symmetric(6, &a).expect("6x6 Jacobi should converge");
            for k in 0..6 {
                for i in 0..6 {
                    let av: f64 = (0..6).map(|j| a[i][j] * evecs[j][k]).sum();
                    assert!((av - evals[k] * evecs[i][k]).abs() <= 1e-12 * scale, "scale={scale:e} k={k} i={i}");
                }
                for m in 0..6 {
                    let inner: f64 = (0..6).map(|i| evecs[i][k] * evecs[i][m]).sum();
                    let want = if k == m { 1.0 } else { 0.0 };
                    assert!((inner - want).abs() <= 1e-13, "scale={scale:e} ({k},{m})={inner}");
                }
            }
        }
    }

    #[test]
    fn jacobi_symmetric_reports_early_stop_and_non_finite_input() {
        let mut a = [[0.0; 6]; 6];
        a[0][0] = 4.0;
        a[1][1] = 3.0;
        a[2][2] = 2.0;
        a[0][1] = 1.0;
        a[1][0] = 1.0;
        a[0][2] = 0.8;
        a[2][0] = 0.8;
        a[1][2] = -0.6;
        a[2][1] = -0.6;
        // One rotation clears only one of the three off-diagonal pairs, so the loop hits its cap.
        let err = jacobi_symmetric_with_cap(3, &a, 1).unwrap_err();
        assert!(matches!(err, Error::NotConverged(_)), "{err:?}");
        // Non-finite input is rejected as non-converged rather than returned unrotated.
        let mut bad = a;
        bad[0][1] = f64::NAN;
        assert!(matches!(jacobi_symmetric(3, &bad), Err(Error::NotConverged(_))));
    }
}
