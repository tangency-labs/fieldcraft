//! Rigid bodies and finite-rotation kinematic couplings in explicit dynamics.
//!
//! Each reference point linked to one or more mesh sets by [`fieldcraft_model::CouplingKind::Kinematic`]
//! forms a nodal rigid body (D. J. Benson, J. O. Hallquist, *A simple rigid body algorithm for
//! structural dynamics programs*, Int. J. Numer. Meth. Eng., 1986; J. O. Hallquist, *LS-DYNA Theory
//! Manual*, 2006; T. Belytschko, W. K. Liu, B. Moran, K. Elkhodary, *Nonlinear Finite Elements
//! for Continua and Structures*, 2nd ed., Wiley, 2014):
//!
//! - **Mass and inertia.** Lumped translational masses and rotary inertias (for rotation-coupled
//!   beam/shell slave nodes) plus any reference-point [`fieldcraft_model::PointMass`] are summed
//!   into the body's total mass `M_B`, center of mass `X_c`, and body-frame symmetric 3 × 3
//!   inertia tensor `J_0` about `X_c` by Steiner's parallel-axis theorem.
//! - **Rigid elements.** Elements whose nodes all belong to the same rigid body (including
//!   rotational coupling when the element carries rotational degrees of freedom) experience zero
//!   strain and are excluded from internal-force evaluation, mass scaling, and the CFL critical
//!   time-step estimate. Deformable elements bordering a rigid body keep their own element
//!   critical increment, which remains conservative under kinematic elimination by the subspace
//!   Rayleigh quotient `max_{v = T q} (vᵀ K v)/(vᵀ M v) ≤ λ_max(M⁻¹ K)`.
//! - **Equations of motion.** Under `nonlinear_geometry: true`, CoM translation advances by
//!   central differences (`M_B v̇_c = F_tot`) and body-frame Euler equations
//!   `J_0 Ω̇ + Ω × (J_0 Ω) = Qᵀ M_c,tot` advance via a two-stage explicit midpoint (RK2) step
//!   with multiplicative `SO(3)` update `Q ← orthonormalize(exp([Δt ω]×) Q)` (J. C. Simo,
//!   K. K. Wong, *Int. J. Numer. Meth. Eng.* 31(1):19–52, 1991; E. Hairer, C. Lubich, G. Wanner,
//!   *Geometric Numerical Integration*, 2nd ed., Springer, 2006), reusing the spin-rate time-step
//!   guard. Under `nonlinear_geometry: false`, the linear equations `M_B v̇_c = F_tot`,
//!   `J_0 ω̇ = M_c,tot` use constant reference lever arms.
//! - **Constraints and kinematic enforcement.** Slave-node positions
//!   `u_s = u_c + Q (X_s − X_c) − (X_s − X_c)`, velocities `v_s = v_c + ω × r_s^c`, and coupled
//!   rotational triads `R_s = Q` are enforced directly each increment with zero drift. Reference-
//!   point boundary conditions with all three translations held constantly use exact Steiner-shifted
//!   pivot dynamics about `X_r` (`J_pivot`); partial translational, amplitude-scaled, or symmetry
//!   constraints use exact 6 × 6 mass-weighted projection `Δw = M⁻¹ Cᵀ (C M⁻¹ Cᵀ)⁻¹ (b − C w_free)`
//!   with position-closure velocity targets on held translations.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::dense::inverse3;
use fieldcraft_fem::rotation::{IDENTITY, Mat3, apply, exp_so3, log_so3, mul, transpose};
use fieldcraft_fem::{DofKind, DofLayout, DofSet};
use fieldcraft_model::{Amplitude, CouplingKind, ExplicitDynamic, Model, Resolved};

use crate::{Error, Result};

/// Normalized pivot tolerance for equilibrated small symmetric/linear constraint solves (`n ≤ 6`),
/// derived from machine epsilon (`10⁴ ε ≈ 2.2e-12`, bounding pivot loss under `‖D S D‖_∞ ≤ 6`).
const SMALL_LINEAR_TOL: f64 = 1e4 * f64::EPSILON;

/// Collinearity tolerance for dimensionless `R^3` Gram–Schmidt row deduplication and `SO(3)` row
/// orthonormalization (`10⁴ ε ≈ 2.2e-12`).
const COLLINEAR_TOL: f64 = 1e4 * f64::EPSILON;

/// Relative round-off tolerance for comparing initial velocities or redundant constraint targets
/// (`10⁶ ε ≈ 2.2e-10`).
const ROUND_OFF: f64 = 1e6 * f64::EPSILON; // unit-factors: dimensionless epsilon multiplier for relative round-off comparisons

/// Maximum spin angle turned per increment, `Δt |Ω| · anisotropy`: for explicit midpoint, the
/// amplification factor on a pure oscillation `y' = i ν y` is `√(1 + (Δt ν)⁴/4)`, which at
/// `Δt ν = 0.2` is approximately `1 + 2.0e-4` per increment.
pub const SPIN_STEPS: f64 = 0.2;

/// Minimum increments across a pure-rigid step when no elastic element or spring bounds `Δt`:
/// chosen as a default accuracy floor (`Δt ≤ T / 1000`) for second-order central differences.
const PURE_RIGID_MIN_STEPS: f64 = 1000.0; // unit-factors: dimensionless minimum step count for pure-rigid fallback increment

/// A mesh node kinematically slaved to a rigid body.
#[derive(Debug, Clone)]
pub struct SlaveNode {
    /// Index in `System::labels`.
    pub node: usize,
    /// Mesh node label.
    pub label: u32,
    /// Whether this node's rotational DOFs (beam/shell) are tied to the rigid body's rotation.
    pub rot_coupled: bool,
    /// Reference lever arm from the body's center of mass: `R_s^c = X_s − X_c`.
    pub lever: [f64; 3],
    /// Transferred lumped translational mass of this slave node.
    pub mass: f64,
    /// Transferred lumped 3 × 3 rotary inertia of this slave node (zero unless `rot_coupled`).
    pub rotary: Mat3,
    /// Mass-scaling added translational mass transferred from this slave node.
    pub added_mass: f64,
    /// Mass-scaling added 3 × 3 rotary inertia transferred from this slave node.
    pub added_rotary: Mat3,
}

/// One nodal rigid body driven by a coupled reference point.
#[derive(Debug, Clone)]
pub struct RigidBody {
    /// Reference point name.
    pub name: String,
    /// Reference point node label.
    pub label: u32,
    /// First kinematic coupling name targeting this reference point (for diagnostics).
    pub coupling_name: String,
    /// Reference point undeformed position `X_r`.
    pub rp_xyz: [f64; 3],
    /// Center of mass undeformed position `X_c`.
    pub com_xyz: [f64; 3],
    /// Reference lever arm from center of mass to reference point: `R_r^c = X_r − X_c`.
    pub rp_lever: [f64; 3],
    /// Coupled mesh nodes, sorted by `node`.
    pub slaves: Vec<SlaveNode>,
    /// Whether couplings on this reference point couple rotational DOFs (`4..=6` in 3D, `6` in 2D).
    pub rot_coupled: bool,
    /// Total translational mass `M_B` (RP point mass + slave nodal masses).
    pub mass: f64,
    /// Translational point mass directly attached to the reference point (for gravity).
    pub rp_point_mass: f64,
    /// Rotary inertia tensor directly attached to the reference point.
    pub rp_point_inertia: Mat3,
    /// Body-frame symmetric 3 × 3 inertia tensor about `X_c`.
    pub j0: Mat3,
    /// Inverse of `j0` when `j0` is 3 × 3 symmetric positive definite.
    pub j0_inv: Option<Mat3>,
    /// Body-frame symmetric 3 × 3 inertia tensor about `X_r` (`J_0 + M_B (‖d‖² I − d ⊗ d)`).
    pub j_pivot: Mat3,
    /// Inverse of `j_pivot` when `j_pivot` is 3 × 3 symmetric positive definite.
    pub j_pivot_inv: Option<Mat3>,
    /// When only one fixed global rotation axis (`0..3`) is free (e.g. 2D planar Z or 3D hinge).
    pub single_free_rot_axis: Option<usize>,
    /// Whether all three translational DOFs are prescribed/held (by BCs and/or symmetry planes).
    pub all_trans_held: bool,
    /// Whether all three rotational DOFs are prescribed/held.
    pub all_rot_held: bool,
    /// When all three translations of the RP are constantly prescribed (no amplitudes, no symmetry),
    /// the constant velocity `v_r*` of the pivot `X_r`.
    pub fixed_pivot: Option<[f64; 3]>,
    /// Bound on the principal-inertia ratio `‖J‖∞ ‖J⁻¹‖∞` (at least 1.0), used by `spin_limit`.
    pub anisotropy: f64,
    /// Mass added to this body by mass scaling on attached deformable boundary elements.
    pub added_mass: f64,
    /// Body-frame first moment `s = Σ m_add,i R_i` about `X_c` of mass-scaling additions.
    pub added_first_moment: [f64; 3],
    /// Body-frame inertia about `X_c` added by mass scaling on attached deformable boundary elements.
    pub added_j0: Mat3,
    /// Constant external `[fx, fy, fz, mx, my, mz]` directly on the reference point.
    pub rp_external: [f64; 6],
    /// Amplitude-scaled external forces/moments directly on the reference point: `(amplitude_slot, [6])`.
    pub rp_scaled_external: Vec<(usize, [f64; 6])>,
    /// Constant prescribed velocity on each local DOF `0..6` (`[vx, vy, vz, wx, wy, wz]`).
    pub prescribed: [Option<f64>; 6],
    /// Amplitude-scaled prescribed displacements on local DOFs `0..6`: `(local_dof, amplitude_slot, U)`.
    pub scaled_prescribed: Vec<(usize, usize, f64)>,
    /// Orthonormalized translational symmetry plane unit normals on the reference point.
    pub sym_trans: Vec<[f64; 3]>,
    /// Orthonormalized rotational symmetry constraint unit vectors on the reference point.
    pub sym_rot: Vec<[f64; 3]>,
    /// Uniform initial translational velocity from `ExplicitDynamic::initial_velocities`.
    pub initial_velocity: [f64; 3],
}

/// All rigid bodies and slave-node ownership of an explicit dynamic system.
#[derive(Debug, Clone, Default)]
pub struct RigidSystem {
    /// Coupled reference points, sorted by reference point name.
    pub bodies: Vec<RigidBody>,
    /// Per mesh node index (`0..labels.len()`): `Some((body_index, rot_coupled))` if slaved.
    pub slave_of: Vec<Option<(usize, bool)>>,
}

/// Runtime kinematic and reaction state of one rigid body during explicit time integration.
#[derive(Debug, Clone)]
pub struct RigidBodyState {
    /// Center-of-mass displacement `u_c = x_c − X_c`.
    pub u_c: [f64; 3],
    /// Reference-point displacement `u_r = x_r − X_r`.
    pub u_r: [f64; 3],
    /// Reference-point displacement/rotation increment over the last step: `[Δu_r; Δt_half ω^{n−½}]`.
    pub du_r: [f64; 6],
    /// Orientation matrix `Q ∈ SO(3)` (`IDENTITY` at `t = 0`).
    pub q: Mat3,
    /// Accumulated rotation vector (exact in linear mode and in 2D planar about Z).
    pub theta: [f64; 3],
    /// Half-step CoM velocity `v_c^{n−½}`.
    pub v_c_half: [f64; 3],
    /// Half-step spatial angular velocity `ω^{n−½}`.
    pub w_half: [f64; 3],
    /// Full-step CoM velocity `v_c^n`.
    pub v_c_now: [f64; 3],
    /// Full-step spatial angular velocity `ω^n`.
    pub w_now: [f64; 3],
    /// Constraint reaction at the reference point `[R_Fx, R_Fy, R_Fz, R_Mx, R_My, R_Mz]`.
    pub reaction: [f64; 6],
}

impl Default for RigidBodyState {
    fn default() -> RigidBodyState {
        RigidBodyState {
            u_c: [0.0; 3],
            u_r: [0.0; 3],
            du_r: [0.0; 6],
            q: IDENTITY,
            theta: [0.0; 3],
            v_c_half: [0.0; 3],
            w_half: [0.0; 3],
            v_c_now: [0.0; 3],
            w_now: [0.0; 3],
            reaction: [0.0; 6],
        }
    }
}

/// Output of one rigid-body velocity update step (`step_velocities`).
#[derive(Debug, Clone, Copy)]
pub struct RigidStepOutcome {
    pub v_c_new: [f64; 3],
    pub w_new: [f64; 3],
    /// Reaction force and moment at the reference point `[R_F; R_Mr]`.
    pub reaction: [f64; 6],
    /// Constraint impulse work over the increment.
    pub constraint_work: f64,
}

/// Mass and inertia inputs gathered from mesh elements and discrete elements before finalizing bodies.
pub struct MassTransfer<'a> {
    pub node_mass: &'a [f64],
    pub discrete_mass: &'a [f64],
    pub node_offset: &'a [usize],
    pub node_rotary: &'a [Mat3],
    pub has_rotations: &'a [bool],
    pub added_mass: &'a mut [f64],
    pub added_rot_inertia: &'a mut [Mat3],
    pub rp_masses: &'a [(usize, f64, Mat3)],
    pub xyz: &'a [[f64; 3]],
}

/// Mesh force buffers passed into [`reduce_forces`] for one rigid body.
pub struct MeshForceSlice<'a> {
    pub node_offset: &'a [usize],
    pub has_rotations: &'a [bool],
    pub external: &'a [f64],
    pub stress: &'a [f64],
    pub hourglass: &'a [f64],
    pub viscous: &'a [f64],
    pub contact: &'a [f64],
}

/// Step timing and amplitude parameters for [`step_velocities`].
pub struct StepClock<'a> {
    pub dt_n: f64,
    pub dt_next: f64,
    pub t_now: f64,
    pub amplitudes: &'a [(String, Amplitude)],
    pub rates: &'a [f64],
    pub nonlinear: bool,
    pub planar: bool,
}

/// Convert `[I11, I22, I33, I12, I13, I23]` into a symmetric 3 × 3 matrix.
pub fn inertia_mat3(i: [f64; 6]) -> Mat3 {
    [[i[0], i[3], i[4]], [i[3], i[1], i[5]], [i[4], i[5], i[2]]]
}

/// Steiner's parallel-axis contribution `m (‖r‖² I − r ⊗ r)` for a point mass `m` at lever arm `r`.
pub fn steiner_tensor(m: f64, r: [f64; 3]) -> Mat3 {
    let [x, y, z] = r;
    [[m * (y * y + z * z), -m * x * y, -m * x * z], [-m * x * y, m * (x * x + z * z), -m * y * z], [-m * x * z, -m * y * z, m * (x * x + y * y)]]
}

#[inline]
pub fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
pub fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

#[inline]
pub fn add_mat3(a: &mut Mat3, b: &Mat3) {
    for r in 0..3 {
        for c in 0..3 {
            a[r][c] += b[r][c];
        }
    }
}

/// Skew-symmetric cross-product matrix `[r]_×` such that `[r]_× v = r × v`.
#[inline]
fn skew3(r: [f64; 3]) -> Mat3 {
    [[0.0, -r[2], r[1]], [r[2], 0.0, -r[0]], [-r[1], r[0], 0.0]]
}

/// Exact largest eigenvalue of the symmetric positive-semidefinite rank-≤2 matrix
/// `C = [r]_× Θ [r]_×^T`, which equals `max_{‖d‖=1} (r × d)^T Θ (r × d)` and is invariant under
/// all `SO(3)` rotations of the rigid body.
pub fn max_rotational_compliance(lever: [f64; 3], theta: &Mat3) -> f64 {
    let s = skew3(lever);
    let c = mul(&s, &mul(theta, &transpose(&s)));
    let trace = c[0][0] + c[1][1] + c[2][2];
    let mut frob2 = 0.0;
    for r in 0..3 {
        for col in 0..3 {
            frob2 += c[r][col] * c[r][col];
        }
    }
    let disc = (2.0 * frob2 - trace * trace).max(0.0);
    0.5 * (trace + disc.sqrt())
}
/// Largest absolute row sum `‖m‖∞` of a 3 × 3 matrix.
pub fn max_row_sum(m: &Mat3) -> f64 {
    m.iter().map(|row| row.iter().map(|c| c.abs()).sum::<f64>()).fold(0.0, f64::max)
}

/// Invert a symmetric 3 × 3 matrix if it is strictly positive definite (Sylvester criterion).
pub fn spd_inverse3(j: &Mat3) -> Option<Mat3> {
    let minor2 = j[0][0] * j[1][1] - j[0][1] * j[0][1];
    if !(j[0][0] > 0.0 && minor2 > 0.0) {
        return None;
    }
    inverse3(j).filter(|&(_, det)| det > 0.0 && det.is_finite()).map(|(inv, _)| inv)
}

/// Project a 3 × 3 matrix back onto `SO(3)` via modified Gram–Schmidt on its rows.
pub fn orthonormalize_so3(r: &Mat3) -> Option<Mat3> {
    let norm = |v: [f64; 3]| dot3(v, v).sqrt();
    let n0 = norm(r[0]);
    if !(n0 > 0.0 && n0.is_finite()) {
        return None;
    }
    let e0 = r[0].map(|c| c / n0);
    let proj = dot3(r[1], e0);
    let r1 = [r[1][0] - proj * e0[0], r[1][1] - proj * e0[1], r[1][2] - proj * e0[2]];
    let n1 = norm(r1);
    let r1_norm = norm(r[1]);
    if !(n1 > 0.0 && n1.is_finite() && r1_norm.is_finite()) || n1 <= COLLINEAR_TOL * r1_norm {
        return None;
    }
    let e1 = r1.map(|c| c / n1);
    let e2 = cross3(e0, e1);
    Some([e0, e1, e2])
}

/// Solve an `n × n` (`1 ≤ n ≤ 6`) linear system stored in the leading block of `a` and `b`
/// by partial-pivoting Gaussian elimination normalized by the largest matrix entry.
pub fn solve_small_linear6(a: &[[f64; 6]; 6], b: &[f64; 6], n: usize) -> Option<[f64; 6]> {
    if n == 0 || n > 6 {
        return None;
    }
    let mut scale = 0.0_f64;
    for i in 0..n {
        for j in 0..n {
            let v = a[i][j].abs();
            if !v.is_finite() {
                return None;
            }
            scale = scale.max(v);
        }
        if !b[i].is_finite() {
            return None;
        }
    }
    if scale == 0.0 {
        return None;
    }
    let mut m = [[0.0; 6]; 6];
    let mut rhs = [0.0; 6];
    for i in 0..n {
        rhs[i] = b[i] / scale;
        if !rhs[i].is_finite() {
            return None;
        }
        for j in 0..n {
            m[i][j] = a[i][j] / scale;
        }
    }
    for col in 0..n {
        let mut piv = col;
        let mut best = m[col][col].abs();
        for row in (col + 1)..n {
            let cand = m[row][col].abs();
            if cand > best {
                best = cand;
                piv = row;
            }
        }
        if !(best > SMALL_LINEAR_TOL && best.is_finite()) {
            return None;
        }
        if piv != col {
            m.swap(col, piv);
            rhs.swap(col, piv);
        }
        let diag = m[col][col];
        for row in (col + 1)..n {
            let factor = m[row][col] / diag;
            m[row][col] = 0.0;
            for k in (col + 1)..n {
                m[row][k] -= factor * m[col][k];
            }
            rhs[row] -= factor * rhs[col];
        }
    }
    let mut x = [0.0; 6];
    for col in (0..n).rev() {
        let mut sum = rhs[col];
        for k in (col + 1)..n {
            sum -= m[col][k] * x[k];
        }
        x[col] = sum / m[col][col];
        if !x[col].is_finite() {
            return None;
        }
    }
    Some(x)
}

/// Solve an `n × n` (`1 ≤ n ≤ 6`) symmetric positive-definite Schur system `S λ = b` with
/// diagonal congruence equilibration `D S D (D⁻¹ λ) = D b`, `D_ii = 1 / √S_ii`.
///
/// Equilibration makes the solve invariant to physical length scale when translational (`1/M`,
/// `kg⁻¹`) and rotational (`1/J`, `kg⁻¹·m⁻²`) rows are combined in one projection matrix.
fn solve_equilibrated_spd6(s: &[[f64; 6]; 6], b: &[f64; 6], n: usize) -> Option<[f64; 6]> {
    if n == 0 || n > 6 {
        return None;
    }
    let mut inv_sqrt = [0.0; 6];
    for i in 0..n {
        let diag = s[i][i];
        if !(diag > 0.0 && diag.is_finite()) {
            return None;
        }
        inv_sqrt[i] = 1.0 / diag.sqrt();
        if !inv_sqrt[i].is_finite() {
            return None;
        }
    }
    let mut eq_a = [[0.0; 6]; 6];
    let mut eq_b = [0.0; 6];
    for i in 0..n {
        eq_b[i] = inv_sqrt[i] * b[i];
        if !eq_b[i].is_finite() {
            return None;
        }
        for j in 0..n {
            let v = inv_sqrt[i] * s[i][j] * inv_sqrt[j];
            if !v.is_finite() {
                return None;
            }
            eq_a[i][j] = v;
        }
    }
    let y = solve_small_linear6(&eq_a, &eq_b, n)?;
    let mut x = [0.0; 6];
    for i in 0..n {
        x[i] = inv_sqrt[i] * y[i];
        if !x[i].is_finite() {
            return None;
        }
    }
    Some(x)
}

/// Deduplicate unit 3-vectors via Gram–Schmidt, discarding repeated/collinear rows.
fn orthonormalize_rows3(rows: &[[f64; 3]]) -> Vec<[f64; 3]> {
    let mut out: Vec<[f64; 3]> = Vec::new();
    for &r in rows {
        let mut c = r;
        for q in &out {
            let p = dot3(c, *q);
            for k in 0..3 {
                c[k] -= p * q[k];
            }
        }
        let len = dot3(c, c).sqrt();
        if len > COLLINEAR_TOL && len.is_finite() {
            out.push(c.map(|v| v / len));
        }
    }
    out
}

/// Lower bound on the smallest positive eigenvalue of a 3 × 3 symmetric positive-definite tensor,
/// matching `System::link_mass`.
fn min_eigenvalue_bound(j: &Mat3, j_inv: Option<&Mat3>) -> Option<f64> {
    if let Some(inv) = j_inv {
        let sum = max_row_sum(inv);
        if sum > 0.0 && sum.is_finite() {
            return Some(1.0 / sum);
        }
    }
    let smallest = (0..3).map(|k| j[k][k]).fold(f64::INFINITY, f64::min);
    (smallest > 0.0 && smallest.is_finite()).then_some(smallest)
}

/// Reaction-coupled holding of free rotational axes through products of inertia (mirrors
/// `integrate::hold_components`).
fn hold_rot_components(inv: &Mat3, held: &[Option<f64>; 3], w: &mut [f64; 3]) {
    let mut axes = [0usize; 3];
    let mut h = 0;
    for (k, target) in held.iter().enumerate() {
        if target.is_some() {
            axes[h] = k;
            h += 1;
        }
    }
    if h == 0 || h == 3 {
        return;
    }
    let coupled = (0..3).any(|a| held[a].is_none() && axes[..h].iter().any(|&b| inv[a][b] != 0.0));
    if !coupled {
        return;
    }
    let mut a = [[0.0; 6]; 6];
    let mut b = [0.0; 6];
    for i in 0..h {
        let Some(target) = held[axes[i]] else { continue };
        b[i] = target - w[axes[i]];
        for j in 0..h {
            a[i][j] = inv[axes[i]][axes[j]];
        }
    }
    let Some(x) = solve_small_linear6(&a, &b, h) else { return };
    for k in 0..3 {
        if held[k].is_none() {
            w[k] += (0..h).map(|j| inv[k][axes[j]] * x[j]).sum::<f64>();
        }
    }
}

impl RigidBody {
    /// Whether local rotational DOF `k` (`0..3`) is held (constant or amplitude-scaled).
    pub fn rot_held(&self, k: usize) -> bool {
        let dof = 3 + k;
        self.prescribed.get(dof).is_some_and(Option::is_some) || self.scaled_prescribed.iter().any(|&(d, _, _)| d == dof)
    }

    /// Whether local translational DOF `k` (`0..3`) is held (constant or amplitude-scaled).
    pub fn trans_held(&self, k: usize) -> bool {
        self.prescribed.get(k).is_some_and(Option::is_some) || self.scaled_prescribed.iter().any(|&(d, _, _)| d == k)
    }

    /// Prescribed angular velocities on local axes `0..3` over the coming increment (`None`: free).
    pub fn held_rotations(&self, rates: &[f64]) -> [Option<f64>; 3] {
        [0, 1, 2].map(|k| {
            let dof = 3 + k;
            match self.prescribed.get(dof).copied().flatten() {
                Some(rate) => Some(rate),
                None => self.scaled_prescribed.iter().find(|&&(d, _, _)| d == dof).and_then(|&(_, slot, value)| rates.get(slot).map(|r| value * r)),
            }
        })
    }

    /// Target RP translational velocity on local axis `k` (`0..3`) over `[t_now, t_now + dt_next]`:
    /// uses exact position closure over uniform or growing increments and scales drift correction
    /// by `(dt_next / dt_prev)^2` when the coming increment shrinks so a short final remainder
    /// cannot cause a `1 / dt_next` reaction spike.
    fn target_trans_velocity(&self, k: usize, u_r: &[f64; 3], clock: &StepClock<'_>) -> Option<f64> {
        if let Some(v_const) = self.prescribed.get(k).copied().flatten() {
            if clock.dt_next > 0.0 {
                let err = v_const * clock.t_now - u_r[k];
                return Some(v_const + position_stabilization(err, clock));
            }
            return Some(v_const);
        }
        if let Some(&(_, slot, value)) = self.scaled_prescribed.iter().find(|&&(d, _, _)| d == k) {
            if clock.dt_next > 0.0
                && let Some((_, amp)) = clock.amplitudes.get(slot)
            {
                let u_now = value * (amp.value(clock.t_now) - amp.value(0.0));
                let u_next = value * (amp.value(clock.t_now + clock.dt_next) - amp.value(0.0));
                let v_secant = (u_next - u_now) / clock.dt_next;
                return Some(v_secant + position_stabilization(u_now - u_r[k], clock));
            }
            return clock.rates.get(slot).map(|r| value * r);
        }
        None
    }

    /// Solve the rank-3 combined rotational constraints (prescribed axes plus symmetry rows) when
    /// `all_rot_held` is true, rejecting inconsistent targets.
    fn solve_all_held_rotation(&self, held_rot: &[Option<f64>; 3]) -> Result<[f64; 3]> {
        if self.sym_rot.is_empty() {
            return Ok([0, 1, 2].map(|k| held_rot[k].unwrap_or(0.0)));
        }
        let mut raw: Vec<([f64; 3], f64)> = Vec::with_capacity(3 + self.sym_rot.len());
        for k in 0..3 {
            if let Some(target) = held_rot[k] {
                let mut e = [0.0; 3];
                e[k] = 1.0;
                raw.push((e, target));
            }
        }
        for &t in &self.sym_rot {
            raw.push((t, 0.0));
        }
        let basis = orthonormalize_rows3_rhs(raw, self, "rotational")?;
        let mut w = [0.0; 3];
        for (q, b) in &basis {
            for k in 0..3 {
                w[k] += b * q[k];
            }
        }
        Ok(w)
    }

    /// Active rotational inertia tensor (`j_pivot` when `fixed_pivot` is active, else `j0`).
    pub fn active_inertia(&self) -> (&Mat3, Option<&Mat3>) {
        if self.fixed_pivot.is_some() { (&self.j_pivot, self.j_pivot_inv.as_ref()) } else { (&self.j0, self.j0_inv.as_ref()) }
    }

    /// External force and moment `[fx, fy, fz, mx, my, mz]` directly on the RP at time `t`.
    pub fn applied_rp_force(&self, t: f64, amplitudes: &[(String, Amplitude)]) -> [f64; 6] {
        let mut out = self.rp_external;
        for (slot, f) in &self.rp_scaled_external {
            let a = amplitudes.get(*slot).map_or(0.0, |(_, amp)| amp.value(t));
            for k in 0..6 {
                out[k] += a * f[k];
            }
        }
        out
    }

    /// Lower bound on the smallest free rotational inertia of this body (for spring/dashpot stability).
    pub fn min_rot_inertia(&self, planar: bool) -> Option<f64> {
        if self.all_rot_held {
            return None;
        }
        let (j, j_inv) = self.active_inertia();
        if planar {
            return (j[2][2] > 0.0 && j[2][2].is_finite()).then_some(j[2][2]);
        }
        if let Some(a) = self.single_free_rot_axis {
            return (j[a][a] > 0.0 && j[a][a].is_finite()).then_some(j[a][a]);
        }
        min_eigenvalue_bound(j, j_inv)
    }

    /// Whether this rigid body has any free translational DOF (computed from the rank of the
    /// combined prescribed and symmetry constraint rows so redundant rows never hide a free axis).
    pub fn has_free_translation(&self, planar: bool) -> bool {
        let axes = if planar { 2 } else { 3 };
        let mut rows: Vec<[f64; 3]> = Vec::with_capacity(axes + self.sym_trans.len());
        for k in 0..axes {
            if self.trans_held(k) {
                let mut e = [0.0; 3];
                e[k] = 1.0;
                rows.push(e);
            }
        }
        for &n in &self.sym_trans {
            rows.push(if planar { [n[0], n[1], 0.0] } else { n });
        }
        orthonormalize_rows3(&rows).len() < axes
    }
    /// Orientation-independent upper bound on the translational contact compliance
    /// `max_{‖d‖=1} g_d^T M_B⁻¹ g_d` of a point at reference lever arm `lever_from_com = X − X_c`
    /// on this rigid body (`0.0` when all active degrees of freedom of the body are prescribed).
    pub fn point_contact_compliance(&self, lever_from_com: [f64; 3], planar: bool) -> Result<f64> {
        let trans_held = self.all_trans_held || self.fixed_pivot.is_some();
        let (c_trans, lever, j, j_inv) = if trans_held {
            let r_piv = [0, 1, 2].map(|k| lever_from_com[k] - self.rp_lever[k]);
            (0.0, r_piv, &self.j_pivot, self.j_pivot_inv.or(self.j0_inv))
        } else {
            if !(self.mass > 0.0 && self.mass.is_finite()) {
                return Err(Error::Internal(format!("rigid body `{}` has non-positive mass {} on free translation", self.name, self.mass)));
            }
            (1.0 / self.mass, lever_from_com, &self.j0, self.j0_inv)
        };
        if self.all_rot_held {
            return Ok(c_trans);
        }
        let theta = if planar {
            let jz = j[2][2];
            if !(jz > 0.0 && jz.is_finite()) {
                return Err(Error::Internal(format!("rigid body `{}` has non-positive planar inertia {}", self.name, jz)));
            }
            [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 1.0 / jz]]
        } else if let Some(a) = self.single_free_rot_axis {
            let ja = j[a][a];
            if !(ja > 0.0 && ja.is_finite()) {
                return Err(Error::Internal(format!("rigid body `{}` has non-positive axis-{} inertia {}", self.name, a + 1, ja)));
            }
            let mut m = [[0.0; 3]; 3];
            m[a][a] = 1.0 / ja;
            m
        } else {
            j_inv.ok_or_else(|| Error::Internal(format!("rigid body `{}` missing inverse inertia on free rotation", self.name)))?
        };
        let c_rot = max_rotational_compliance(lever, &theta);
        if !(c_rot >= 0.0 && c_rot.is_finite()) {
            return Err(Error::Internal(format!("rigid body `{}` has non-finite rotational compliance", self.name)));
        }
        Ok(c_trans + c_rot)
    }
}

impl RigidSystem {
    pub fn is_empty(&self) -> bool {
        self.bodies.is_empty()
    }

    pub fn body_by_name(&self, rp_name: &str) -> Option<usize> {
        self.bodies.binary_search_by(|b| b.name.as_str().cmp(rp_name)).ok()
    }

    pub fn body_by_label(&self, rp_label: u32) -> Option<usize> {
        self.bodies.iter().position(|b| b.label == rp_label)
    }

    pub fn slave_body(&self, node: usize) -> Option<(usize, bool)> {
        self.slave_of.get(node).copied().flatten()
    }

    pub fn is_slave_trans(&self, node: usize) -> bool {
        self.slave_body(node).is_some()
    }

    pub fn is_slave_rot(&self, node: usize) -> bool {
        self.slave_body(node).is_some_and(|(_, rot)| rot)
    }

    /// Orientation-independent translational contact compliance of slave mesh node `node` on rigid
    /// body `bi`.
    pub fn slave_contact_compliance(&self, bi: usize, node: usize, planar: bool) -> Result<f64> {
        let body = self.bodies.get(bi).ok_or_else(|| Error::Internal(format!("rigid body index {bi}")))?;
        let idx = body
            .slaves
            .binary_search_by_key(&node, |s| s.node)
            .map_err(|_| Error::Internal(format!("node {node} is not in slave list of rigid body `{}`", body.name)))?;
        let slave = body.slaves.get(idx).ok_or_else(|| Error::Internal(format!("slave index {idx} on rigid body `{}`", body.name)))?;
        body.point_contact_compliance(slave.lever, planar)
    }
    /// Whether an element with node indices `nodes` lies wholly inside a single rigid body
    /// (requiring rotational coupling as well when `has_rot_dofs` is true, i.e. beams and shells).
    pub fn element_is_rigid(&self, nodes: &[usize], has_rot_dofs: bool) -> bool {
        let Some(&first) = nodes.first() else { return false };
        let Some((bi, first_rot)) = self.slave_body(first) else { return false };
        if has_rot_dofs && !first_rot {
            return false;
        }
        nodes[1..].iter().all(|&n| match self.slave_body(n) {
            Some((b, rot)) => b == bi && (!has_rot_dofs || rot),
            None => false,
        })
    }

    /// Validate all kinematic couplings and assemble rigid-body topology and slave ownership.
    pub fn validate(model: &Model, resolved: &Resolved, labels: &[u32], layout: &DofLayout, planar: bool, axisymmetric: bool) -> Result<RigidSystem> {
        if model.couplings().is_empty() {
            return Ok(RigidSystem { bodies: Vec::new(), slave_of: vec![None; labels.len()] });
        }
        if axisymmetric && let Some(first) = model.couplings().keys().next() {
            return Err(Error::NotSupported(format!("couplings (coupling `{first}`) in axisymmetric explicit dynamics")));
        }

        // Group kinematic couplings by reference point name (BTreeMap keeps deterministic order).
        struct Group {
            first_coupling: String,
            rot_coupled: bool,
            slaves: BTreeSet<usize>,
        }
        let mut by_rp: BTreeMap<String, Group> = BTreeMap::new();
        let mut owner: BTreeMap<usize, (String, String)> = BTreeMap::new();

        for (name, c) in model.couplings() {
            match c.kind {
                CouplingKind::Kinematic => {}
                CouplingKind::Distributing => {
                    return Err(Error::NotSupported(format!(
                        "distributing coupling `{name}` in explicit dynamics (kinematic couplings are supported; distributing couplings are not supported yet)"
                    )));
                }
            }
            if planar {
                if !c.dofs.contains(1) || !c.dofs.contains(2) {
                    return Err(Error::NotSupported(format!(
                        "partial translational coupling `{name}` (dofs {:?}) in 2D explicit dynamics (couple both in-plane translations 1 and 2)",
                        c.dofs.list()
                    )));
                }
            } else if !(1..=3).all(|d| c.dofs.contains(d)) {
                return Err(Error::NotSupported(format!(
                    "partial translational coupling `{name}` (dofs {:?}) in explicit dynamics (couple all three translations 1–3)",
                    c.dofs.list()
                )));
            }
            let set = resolved.sets.get(&c.set).ok_or_else(|| Error::Invalid(format!("coupling `{name}`: set `{}` is not resolved", c.set)))?;
            if set.nodes.is_empty() {
                return Err(Error::Invalid(format!("coupling `{name}`: set `{}` has no nodes", c.set)));
            }
            let (rot_coupled, partial_rot) = if planar {
                (c.dofs.contains(6), false)
            } else {
                let count = (4..=6).filter(|&d| c.dofs.contains(d)).count();
                (count == 3, count == 1 || count == 2)
            };

            let mut node_indices = Vec::with_capacity(set.nodes.len());
            for &lbl in &set.nodes {
                let idx =
                    labels.binary_search(&lbl).map_err(|_| Error::Invalid(format!("coupling `{name}`: node {lbl} is not in the explicit system")))?;
                let has_rot = layout.kinds(idx).includes(DofSet::ROTATIONS) || layout.kinds(idx).contains(DofKind::Rz);
                if partial_rot && has_rot {
                    return Err(Error::NotSupported(format!(
                        "partial rotational coupling `{name}` (dofs {:?}) on rotational node {lbl} in explicit dynamics (couple all three rotations 4–6 or none)",
                        c.dofs.list()
                    )));
                }
                if let Some((other_rp, other_coup)) = owner.get(&idx)
                    && other_rp != &c.reference_point
                {
                    return Err(Error::NotSupported(format!(
                        "node {lbl} is coupled to multiple reference points (`{other_rp}` by `{other_coup}` and `{}` by `{name}`) in explicit dynamics",
                        c.reference_point
                    )));
                }
                owner.insert(idx, (c.reference_point.clone(), name.clone()));
                node_indices.push(idx);
            }

            let rp_def = model
                .reference_point(&c.reference_point)
                .ok_or_else(|| Error::Invalid(format!("coupling `{name}`: reference point `{}` is missing", c.reference_point)))?;
            if planar && rp_def.xyz[2] != 0.0 {
                return Err(Error::Invalid(format!(
                    "reference point `{}` has z = {} in a 2D plane model (must lie in z = 0)",
                    c.reference_point, rp_def.xyz[2]
                )));
            }

            match by_rp.get_mut(&c.reference_point) {
                Some(g) => {
                    if g.rot_coupled != rot_coupled {
                        return Err(Error::NotSupported(format!(
                            "couplings `{}` and `{name}` on reference point `{}` disagree on rotational DOF coupling",
                            g.first_coupling, c.reference_point
                        )));
                    }
                    g.slaves.extend(node_indices);
                }
                None => {
                    let mut slaves = BTreeSet::new();
                    slaves.extend(node_indices);
                    by_rp.insert(c.reference_point.clone(), Group { first_coupling: name.clone(), rot_coupled, slaves });
                }
            }
        }

        let mut bodies = Vec::with_capacity(by_rp.len());
        let mut slave_of = vec![None; labels.len()];
        for (rp_name, group) in by_rp {
            let rp_def = model.reference_point(&rp_name).ok_or_else(|| Error::Invalid(format!("reference point `{rp_name}` is missing")))?;
            let rp_label = resolved.reference_point_nodes.get(&rp_name).copied().unwrap_or(rp_def.label);
            let bi = bodies.len();
            let mut slaves = Vec::with_capacity(group.slaves.len());
            for node in group.slaves {
                let label = labels.get(node).copied().ok_or_else(|| Error::Internal(format!("slave node label index {node}")))?;
                let node_has_rot = layout.kinds(node).includes(DofSet::ROTATIONS) || layout.kinds(node).contains(DofKind::Rz);
                let node_rot_coupled = group.rot_coupled && node_has_rot;
                if let Some(slot) = slave_of.get_mut(node) {
                    *slot = Some((bi, node_rot_coupled));
                }
                slaves.push(SlaveNode {
                    node,
                    label,
                    rot_coupled: node_rot_coupled,
                    lever: [0.0; 3],
                    mass: 0.0,
                    rotary: [[0.0; 3]; 3],
                    added_mass: 0.0,
                    added_rotary: [[0.0; 3]; 3],
                });
            }
            bodies.push(RigidBody {
                name: rp_name,
                label: rp_label,
                coupling_name: group.first_coupling,
                rp_xyz: rp_def.xyz,
                com_xyz: rp_def.xyz,
                rp_lever: [0.0; 3],
                slaves,
                rot_coupled: group.rot_coupled,
                mass: 0.0,
                rp_point_mass: 0.0,
                rp_point_inertia: [[0.0; 3]; 3],
                j0: [[0.0; 3]; 3],
                j0_inv: None,
                j_pivot: [[0.0; 3]; 3],
                j_pivot_inv: None,
                single_free_rot_axis: None,
                all_trans_held: false,
                all_rot_held: false,
                fixed_pivot: None,
                anisotropy: 1.0,
                added_mass: 0.0,
                added_first_moment: [0.0; 3],
                added_j0: [[0.0; 3]; 3],
                rp_external: [0.0; 6],
                rp_scaled_external: Vec::new(),
                prescribed: [None; 6],
                scaled_prescribed: Vec::new(),
                sym_trans: Vec::new(),
                sym_rot: Vec::new(),
                initial_velocity: [0.0; 3],
            });
        }
        Ok(RigidSystem { bodies, slave_of })
    }

    /// Transfer lumped nodal masses, rotary inertias, mass-scaling additions, and reference-point
    /// point masses into each rigid body's `M_B`, `X_c`, `J_0`, and `J_pivot`.
    pub fn finalize_mass(&mut self, t: MassTransfer<'_>) -> Result<()> {
        if self.bodies.is_empty() {
            return Ok(());
        }
        for &(bi, m_rp, j_rp) in t.rp_masses {
            if let Some(body) = self.bodies.get_mut(bi) {
                body.rp_point_mass += m_rp;
                add_mat3(&mut body.rp_point_inertia, &j_rp);
            }
        }
        for body in &mut self.bodies {
            let mut total_mass = body.rp_point_mass;
            let mut weighted_pos = body.rp_xyz.map(|c| body.rp_point_mass * c);
            let mut total_added_mass = 0.0;

            for slave in &mut body.slaves {
                let n = slave.node;
                let off = t.node_offset.get(n).copied().ok_or_else(|| Error::Internal(format!("slave node {} offset", slave.label)))?;
                let mt_elem = t.node_mass.get(n).copied().ok_or_else(|| Error::Internal(format!("slave node {} mass", slave.label)))?;
                let mut dm = [0.0; 3];
                for k in 0..3 {
                    dm[k] =
                        t.discrete_mass.get(off + k).copied().ok_or_else(|| Error::Internal(format!("slave node {} discrete mass", slave.label)))?;
                }
                if dm[0] != dm[1] || dm[1] != dm[2] {
                    return Err(Error::NotSupported(format!(
                        "anisotropic point mass at coupled node {} (coupling `{}`): explicit rigid bodies require isotropic translational mass",
                        slave.label, body.coupling_name
                    )));
                }
                let m_s = mt_elem + dm[0];
                slave.mass = m_s;
                let mut j_s = [[0.0; 3]; 3];
                let has_rot = t.has_rotations.get(n).copied().ok_or_else(|| Error::Internal(format!("slave node {} rotation flag", slave.label)))?;
                if slave.rot_coupled && has_rot {
                    if let Some(elem_j) = t.node_rotary.get(n) {
                        add_mat3(&mut j_s, elem_j);
                    }
                    for k in 0..3 {
                        j_s[k][k] += t
                            .discrete_mass
                            .get(off + 3 + k)
                            .copied()
                            .ok_or_else(|| Error::Internal(format!("slave node {} discrete rotary inertia", slave.label)))?;
                    }
                }
                slave.rotary = j_s;

                if let Some(am) = t.added_mass.get_mut(n) {
                    slave.added_mass = *am;
                    total_added_mass += *am;
                    *am = 0.0;
                }
                if slave.rot_coupled
                    && let Some(aj) = t.added_rot_inertia.get_mut(n)
                {
                    slave.added_rotary = *aj;
                    *aj = [[0.0; 3]; 3];
                }

                let p = t.xyz.get(n).copied().ok_or_else(|| Error::Internal(format!("slave node {} coordinates", slave.label)))?;
                total_mass += m_s;
                for k in 0..3 {
                    weighted_pos[k] += m_s * p[k];
                }
            }

            body.mass = total_mass;
            body.added_mass = total_added_mass;
            body.com_xyz = if total_mass > 0.0 { weighted_pos.map(|c| c / total_mass) } else { body.rp_xyz };
            body.rp_lever = [0, 1, 2].map(|k| body.rp_xyz[k] - body.com_xyz[k]);

            let mut j0 = body.rp_point_inertia;
            add_mat3(&mut j0, &steiner_tensor(body.rp_point_mass, body.rp_lever));
            let mut added_first_moment = [0.0; 3];
            let mut added_j0 = [[0.0; 3]; 3];

            for slave in &mut body.slaves {
                let p = t.xyz.get(slave.node).copied().ok_or_else(|| Error::Internal(format!("slave node {} coordinates", slave.label)))?;
                let r = [0, 1, 2].map(|k| p[k] - body.com_xyz[k]);
                slave.lever = r;
                add_mat3(&mut j0, &slave.rotary);
                add_mat3(&mut j0, &steiner_tensor(slave.mass, r));
                if slave.added_mass > 0.0 {
                    for k in 0..3 {
                        added_first_moment[k] += slave.added_mass * r[k];
                    }
                    add_mat3(&mut added_j0, &steiner_tensor(slave.added_mass, r));
                }
                if slave.rot_coupled {
                    add_mat3(&mut added_j0, &slave.added_rotary);
                }
            }

            body.j0 = j0;
            body.j0_inv = spd_inverse3(&j0);
            body.added_first_moment = added_first_moment;
            body.added_j0 = added_j0;

            let d_com_from_rp = [0, 1, 2].map(|k| body.com_xyz[k] - body.rp_xyz[k]);
            let mut j_pivot = j0;
            add_mat3(&mut j_pivot, &steiner_tensor(total_mass, d_com_from_rp));
            body.j_pivot = j_pivot;
            body.j_pivot_inv = spd_inverse3(&j_pivot);
        }
        Ok(())
    }

    /// Finalize reference-point constraints after `prescribe`: classify fixed-pivot / single-axis
    /// modes, validate mass and inertia definiteness on all free DOFs, and compute `anisotropy`.
    pub fn finalize_constraints(&mut self, planar: bool, nonlinear: bool) -> Result<()> {
        for body in &mut self.bodies {
            if planar {
                body.prescribed[2] = Some(0.0);
                body.prescribed[3] = Some(0.0);
                body.prescribed[4] = Some(0.0);
                body.scaled_prescribed.retain(|&(d, _, _)| !matches!(d, 2..=4));
            }
            body.sym_trans = orthonormalize_rows3(&body.sym_trans);
            body.sym_rot = orthonormalize_rows3(&body.sym_rot);
            if planar && body.sym_rot.iter().any(|t| t[2].abs() > COLLINEAR_TOL) {
                if let Some(old) = body.prescribed[5]
                    && old != 0.0
                {
                    return Err(Error::Invalid(format!(
                        "coupled reference point `{}` (coupling `{}`): prescribed Rz conflicts with symmetry constraint",
                        body.name, body.coupling_name
                    )));
                }
                if body.scaled_prescribed.iter().any(|&(d, _, v)| d == 5 && v != 0.0) {
                    return Err(Error::Invalid(format!(
                        "coupled reference point `{}` (coupling `{}`): amplitude-scaled Rz conflicts with symmetry constraint",
                        body.name, body.coupling_name
                    )));
                }
                body.prescribed[5] = Some(0.0);
                body.scaled_prescribed.retain(|&(d, _, _)| d != 5);
                body.sym_rot.clear();
            }

            body.fixed_pivot = match (body.prescribed[0], body.prescribed[1], body.prescribed[2]) {
                (Some(vx), Some(vy), Some(vz)) if !body.scaled_prescribed.iter().any(|&(d, _, _)| d < 3) && body.sym_trans.is_empty() => {
                    Some([vx, vy, vz])
                }
                _ => None,
            };

            let mut trans_constraint_rows: Vec<[f64; 3]> = Vec::new();
            for k in 0..3 {
                if body.trans_held(k) {
                    let mut e = [0.0; 3];
                    e[k] = 1.0;
                    trans_constraint_rows.push(e);
                }
            }
            trans_constraint_rows.extend_from_slice(&body.sym_trans);
            body.all_trans_held = orthonormalize_rows3(&trans_constraint_rows).len() >= 3;
            let held_rot = [body.rot_held(0), body.rot_held(1), body.rot_held(2)];
            let free_rot_axes: Vec<usize> = (0..3).filter(|&k| !held_rot[k]).collect();
            let mut rot_constraint_rows: Vec<[f64; 3]> = Vec::new();
            for k in 0..3 {
                if held_rot[k] {
                    let mut e = [0.0; 3];
                    e[k] = 1.0;
                    rot_constraint_rows.push(e);
                }
            }
            rot_constraint_rows.extend_from_slice(&body.sym_rot);
            let rot_constrained_dim = orthonormalize_rows3(&rot_constraint_rows).len();
            body.all_rot_held = free_rot_axes.is_empty() || rot_constrained_dim >= 3;

            // Under nonlinear_geometry in 3D, reject partial non-zero prescribed rotations on a coupled RP
            // (e.g. Rx = 0.5 with Ry or Rz free) — ambiguous Euler-angle semantics, matching nonlinear static.
            if nonlinear && !planar && !body.all_rot_held {
                for k in 0..3 {
                    if !held_rot[k] {
                        continue;
                    }
                    let nonzero_const = body.prescribed[3 + k].is_some_and(|v| v != 0.0);
                    let nonzero_scaled = body.scaled_prescribed.iter().any(|&(d, _, v)| d == 3 + k && v != 0.0);
                    if nonzero_const || nonzero_scaled {
                        return Err(Error::NotSupported(format!(
                            "partial non-zero prescribed rotation on coupled reference point `{}` (coupling `{}`) under nonlinear geometry (prescribe all three rotations, or hold the constrained axes at zero)",
                            body.name, body.coupling_name
                        )));
                    }
                }
            }

            body.single_free_rot_axis = if free_rot_axes.len() == 1 && body.sym_rot.is_empty() { Some(free_rot_axes[0]) } else { None };

            // Mass check whenever any translation is free.
            if body.has_free_translation(planar) && !(body.mass > 0.0 && body.mass.is_finite()) {
                return Err(Error::Invalid(format!(
                    "coupled reference point `{}` (coupling `{}`) has no translational mass; give its coupled elements a density or attach a point mass",
                    body.name, body.coupling_name
                )));
            }

            // Inertia check on free rotational DOFs.
            let (j_act, j_act_inv) = if body.fixed_pivot.is_some() { (&body.j_pivot, body.j_pivot_inv) } else { (&body.j0, body.j0_inv) };
            if !body.all_rot_held {
                if let Some(a) = body.single_free_rot_axis {
                    if !(j_act[a][a] > 0.0 && j_act[a][a].is_finite()) {
                        return Err(Error::Invalid(format!(
                            "coupled reference point `{}` (coupling `{}`) has zero rotary inertia about axis {}; add rotary inertia at the reference point or restrain that rotation",
                            body.name,
                            body.coupling_name,
                            a + 1
                        )));
                    }
                    body.anisotropy = if let Some(inv) = j_act_inv { (max_row_sum(j_act) * max_row_sum(&inv)).max(1.0) } else { 1.0 };
                } else {
                    let Some(inv) = j_act_inv else {
                        return Err(Error::Invalid(format!(
                            "coupled reference point `{}` (coupling `{}`) has singular or zero 3 × 3 rotary inertia (for example collinear or single coupled nodes); add rotary inertia at the reference point or restrain the zero-inertia rotation axis",
                            body.name, body.coupling_name
                        )));
                    };
                    body.anisotropy = (max_row_sum(j_act) * max_row_sum(&inv)).max(1.0);
                }
            } else {
                body.anisotropy = 1.0;
            }
        }
        Ok(())
    }

    /// Validate and assign initial translational velocities on rigid bodies from `ExplicitDynamic::initial_velocities`.
    /// All slave nodes of a rigid body must share the same initial velocity.
    pub fn check_initial_velocities(
        &mut self,
        resolved: &Resolved,
        settings: &ExplicitDynamic,
        node_lookup: impl Fn(u32) -> Option<usize>,
    ) -> Result<()> {
        if self.bodies.is_empty() || settings.initial_velocities.is_empty() {
            return Ok(());
        }
        let mut nodal_v: BTreeMap<usize, [f64; 3]> = BTreeMap::new();
        for iv in &settings.initial_velocities {
            let Some(set) = resolved.sets.get(&iv.set) else { continue };
            for &lbl in &set.nodes {
                if let Some(node) = node_lookup(lbl)
                    && self.is_slave_trans(node)
                {
                    nodal_v.insert(node, iv.velocity);
                }
            }
        }
        for body in &mut self.bodies {
            let first = body.slaves.first().and_then(|s| nodal_v.get(&s.node).copied()).unwrap_or([0.0; 3]);
            let scale = first.iter().map(|c| c.abs()).fold(0.0_f64, f64::max);
            for slave in &body.slaves {
                let v = nodal_v.get(&slave.node).copied().unwrap_or([0.0; 3]);
                let local_scale = scale.max(v.iter().map(|c| c.abs()).fold(0.0_f64, f64::max));
                let diff = (0..3).map(|k| (v[k] - first[k]).abs()).fold(0.0_f64, f64::max);
                if diff > ROUND_OFF * local_scale && diff > 0.0 {
                    return Err(Error::Invalid(format!(
                        "initial velocities disagree across nodes of rigid body `{}` (coupling `{}`): every node of a coupled rigid body must share the same initial velocity",
                        body.name, body.coupling_name
                    )));
                }
            }
            body.initial_velocity = first;
        }
        Ok(())
    }

    /// Refuse any `RigidWall` set containing a coupled slave node.
    pub fn check_rigid_walls(&self, resolved: &Resolved, settings: &ExplicitDynamic, node_lookup: impl Fn(u32) -> Option<usize>) -> Result<()> {
        if self.bodies.is_empty() || settings.rigid_walls.is_empty() {
            return Ok(());
        }
        for w in &settings.rigid_walls {
            let Some(set) = resolved.sets.get(&w.set) else { continue };
            for &lbl in &set.nodes {
                if let Some(node) = node_lookup(lbl)
                    && let Some((bi, _)) = self.slave_body(node)
                    && let Some(body) = self.bodies.get(bi)
                {
                    return Err(Error::NotSupported(format!(
                        "rigid wall on set `{}` touches node {lbl} of kinematic coupling `{}` (reference point `{}`); rigid-body wall contact is not supported in explicit dynamics yet",
                        w.set, body.coupling_name, body.name
                    )));
                }
            }
        }
        Ok(())
    }
}

/// Fallback stable increment when a model contains rigid bodies and zero deformable elements or springs.
pub fn pure_rigid_fallback_increment(end_time: f64, output_interval: f64, history_interval: f64) -> f64 {
    output_interval.min(history_interval).min(end_time / PURE_RIGID_MIN_STEPS)
}

/// Initialize rigid-body runtime states at `t = 0`, honoring prescribed BCs and symmetry planes,
/// and project initial velocities onto slave mesh nodes.
pub fn init_bodies(
    rigid: &RigidSystem,
    node_offset: &[usize],
    has_rotations: &[bool],
    v0: &mut [f64],
    amplitudes: &[(String, Amplitude)],
    nonlinear: bool,
    planar: bool,
) -> Result<Vec<RigidBodyState>> {
    let mut states = Vec::with_capacity(rigid.bodies.len());
    let zero_rates = vec![0.0; amplitudes.len()];
    let clock = StepClock { dt_n: 0.0, dt_next: 0.0, t_now: 0.0, amplitudes, rates: &zero_rates, nonlinear, planar };

    for body in &rigid.bodies {
        let mut st = RigidBodyState { v_c_half: body.initial_velocity, v_c_now: body.initial_velocity, ..RigidBodyState::default() };
        // Apply initial prescribed velocities / symmetry at t = 0.
        let mut v_init = body.initial_velocity;
        let mut w_init = [0.0; 3];
        if let Some(v_piv) = body.fixed_pivot {
            let held_rot = body.held_rotations(&zero_rates);
            if body.all_rot_held {
                w_init = body.solve_all_held_rotation(&held_rot)?;
            } else if held_rot.iter().any(Option::is_some) || !body.sym_rot.is_empty() {
                let mut raw: Vec<([f64; 3], f64)> = Vec::new();
                for k in 0..3 {
                    if let Some(rate) = held_rot[k] {
                        let mut e = [0.0; 3];
                        e[k] = 1.0;
                        raw.push((e, rate));
                    }
                }
                for &t in &body.sym_rot {
                    raw.push((t, 0.0));
                }
                let basis = orthonormalize_rows3_rhs(raw, body, "rotational")?;
                for (q, b) in &basis {
                    let corr = b - dot3(*q, w_init);
                    for k in 0..3 {
                        w_init[k] += corr * q[k];
                    }
                }
            }
            let r_c_from_r = body.rp_lever.map(|c| -c);
            let rot_vel = cross3(w_init, r_c_from_r);
            v_init = [0, 1, 2].map(|k| v_piv[k] + rot_vel[k]);
        } else {
            let (vc_proj, w_proj, _, _) = project_general_constraints(body, &st, v_init, w_init, [0.0; 3], &clock, true)?;
            v_init = vc_proj;
            w_init = w_proj;
        }
        st.v_c_half = v_init;
        st.v_c_now = v_init;
        st.w_half = w_init;
        st.w_now = w_init;
        states.push(st);
    }
    project_slave_velocities(rigid, &states, node_offset, has_rotations, nonlinear, v0)?;
    Ok(states)
}

/// Advance all rigid bodies' positions and orientations over `dt_half` and enforce exact
/// slave-node displacements, displacement increments, and coupled rotational triads.
pub fn advance_positions(
    rigid: &RigidSystem,
    states: &mut [RigidBodyState],
    dt_half: f64,
    nonlinear: bool,
    planar: bool,
    node_offset: &[usize],
    has_rotations: &[bool],
    u: &mut [f64],
    du: &mut [f64],
    triads: &mut [Mat3],
) -> Result<()> {
    if states.len() != rigid.bodies.len() {
        return Err(Error::Internal("rigid body state count mismatch".into()));
    }
    for (body, st) in rigid.bodies.iter().zip(states.iter_mut()) {
        let dtheta = st.w_half.map(|w| dt_half * w);
        if !dtheta.iter().all(|c| c.is_finite()) || !st.v_c_half.iter().all(|c| c.is_finite()) {
            return Err(Error::Unstable(format!("rigid body `{}`: non-finite motion increment", body.name)));
        }
        for k in 0..3 {
            st.theta[k] += dtheta[k];
        }
        if nonlinear {
            if planar {
                st.q = exp_so3([0.0, 0.0, st.theta[2]]);
            } else if dtheta != [0.0; 3] {
                let dq = exp_so3(dtheta);
                st.q = orthonormalize_so3(&mul(&dq, &st.q))
                    .ok_or_else(|| Error::Unstable(format!("rigid body `{}`: degenerate rotation matrix", body.name)))?;
            }
        }

        let u_r_prev = st.u_r;
        if let Some(v_piv) = body.fixed_pivot {
            // Exact pivot translation: zero drift at X_r.
            for k in 0..3 {
                st.u_r[k] += dt_half * v_piv[k];
            }
            let delta_rp_arm = if nonlinear {
                let r_now = apply(&st.q, &body.rp_lever);
                [0, 1, 2].map(|k| r_now[k] - body.rp_lever[k])
            } else {
                cross3(st.theta, body.rp_lever)
            };
            for k in 0..3 {
                st.u_c[k] = st.u_r[k] - delta_rp_arm[k];
            }
        } else {
            for k in 0..3 {
                st.u_c[k] += dt_half * st.v_c_half[k];
            }
            let delta_rp_arm = if nonlinear {
                let r_now = apply(&st.q, &body.rp_lever);
                [0, 1, 2].map(|k| r_now[k] - body.rp_lever[k])
            } else {
                cross3(st.theta, body.rp_lever)
            };
            for k in 0..3 {
                st.u_r[k] = st.u_c[k] + delta_rp_arm[k];
            }
        }

        st.du_r = [st.u_r[0] - u_r_prev[0], st.u_r[1] - u_r_prev[1], st.u_r[2] - u_r_prev[2], dtheta[0], dtheta[1], dtheta[2]];

        // Enforce exact slave-node positions, increments, and coupled triads.
        for slave in &body.slaves {
            let off = node_offset.get(slave.node).copied().ok_or_else(|| Error::Internal(format!("slave node {} offset", slave.label)))?;
            let delta_arm = if nonlinear {
                let r_now = apply(&st.q, &slave.lever);
                [0, 1, 2].map(|k| r_now[k] - slave.lever[k])
            } else {
                cross3(st.theta, slave.lever)
            };
            for k in 0..3 {
                let u_new = st.u_c[k] + delta_arm[k];
                let u_slot = u.get_mut(off + k).ok_or_else(|| Error::Internal(format!("slave node {} displacement dof", slave.label)))?;
                let du_slot = du.get_mut(off + k).ok_or_else(|| Error::Internal(format!("slave node {} increment dof", slave.label)))?;
                *du_slot = u_new - *u_slot;
                *u_slot = u_new;
            }
            let has_rot =
                has_rotations.get(slave.node).copied().ok_or_else(|| Error::Internal(format!("slave node {} rotation flag", slave.label)))?;
            if slave.rot_coupled && has_rot {
                for k in 0..3 {
                    let th_new = st.theta[k];
                    let du_slot =
                        du.get_mut(off + 3 + k).ok_or_else(|| Error::Internal(format!("slave node {} rotation increment dof", slave.label)))?;
                    let u_slot = u.get_mut(off + 3 + k).ok_or_else(|| Error::Internal(format!("slave node {} rotation dof", slave.label)))?;
                    *du_slot = dtheta[k];
                    *u_slot = th_new;
                }
                if nonlinear {
                    let tri = triads.get_mut(slave.node).ok_or_else(|| Error::Internal(format!("slave node {} triad", slave.label)))?;
                    *tri = st.q;
                }
            }
        }
    }
    Ok(())
}

/// Project every rigid body's velocity (`v_c`, `ω`) onto its slave mesh nodes in `v`.
/// Uses `use_now = false` for `v_half` (`v_c_half`, `w_half`) or `use_now = true` for `v_now`.
pub fn project_slave_velocities_mode(
    rigid: &RigidSystem,
    states: &[RigidBodyState],
    node_offset: &[usize],
    has_rotations: &[bool],
    nonlinear: bool,
    use_now: bool,
    v: &mut [f64],
) -> Result<()> {
    if states.len() != rigid.bodies.len() {
        return Err(Error::Internal("rigid body state count mismatch".into()));
    }
    for (body, st) in rigid.bodies.iter().zip(states) {
        let (vc, w) = if use_now { (st.v_c_now, st.w_now) } else { (st.v_c_half, st.w_half) };
        for slave in &body.slaves {
            let off = node_offset.get(slave.node).copied().ok_or_else(|| Error::Internal(format!("slave node {} offset", slave.label)))?;
            let arm = if nonlinear { apply(&st.q, &slave.lever) } else { slave.lever };
            let rot_v = cross3(w, arm);
            for k in 0..3 {
                let slot = v.get_mut(off + k).ok_or_else(|| Error::Internal(format!("slave node {} velocity dof", slave.label)))?;
                *slot = vc[k] + rot_v[k];
            }
            let has_rot =
                has_rotations.get(slave.node).copied().ok_or_else(|| Error::Internal(format!("slave node {} rotation flag", slave.label)))?;
            if slave.rot_coupled && has_rot {
                for k in 0..3 {
                    let slot = v.get_mut(off + 3 + k).ok_or_else(|| Error::Internal(format!("slave node {} angular velocity dof", slave.label)))?;
                    *slot = w[k];
                }
            }
        }
    }
    Ok(())
}

/// Project half-step rigid-body velocities onto slave mesh nodes.
pub fn project_slave_velocities(
    rigid: &RigidSystem,
    states: &[RigidBodyState],
    node_offset: &[usize],
    has_rotations: &[bool],
    nonlinear: bool,
    v: &mut [f64],
) -> Result<()> {
    project_slave_velocities_mode(rigid, states, node_offset, has_rotations, nonlinear, false, v)
}

/// Reduce all external, contact, spring/dashpot, and internal nodal forces/moments acting on
/// `body` to its center of mass `X_c`, returning `(F_tot, M_c_tot)`.
pub fn reduce_forces(
    body: &RigidBody,
    state: &RigidBodyState,
    nonlinear: bool,
    rp_ext: &[f64; 6],
    rp_spring: &[f64; 6],
    rp_visc: &[f64; 6],
    mesh: &MeshForceSlice<'_>,
) -> Result<([f64; 3], [f64; 3])> {
    let rp_f = [0, 1, 2].map(|k| rp_ext[k] - rp_spring[k] - rp_visc[k]);
    let rp_m = [0, 1, 2].map(|k| rp_ext[3 + k] - rp_spring[3 + k] - rp_visc[3 + k]);
    let r_rp = if nonlinear { apply(&state.q, &body.rp_lever) } else { body.rp_lever };
    let torque_rp = cross3(r_rp, rp_f);
    let mut f_tot = rp_f;
    let mut m_tot = [0, 1, 2].map(|k| rp_m[k] + torque_rp[k]);

    let net_at = |d: usize, label: u32| -> Result<f64> {
        let ext = mesh.external.get(d).copied().ok_or_else(|| Error::Internal(format!("slave node {label} external force dof")))?;
        let con = if mesh.contact.is_empty() {
            0.0
        } else {
            mesh.contact.get(d).copied().ok_or_else(|| Error::Internal(format!("slave node {label} contact force dof")))?
        };
        let s = mesh.stress.get(d).copied().ok_or_else(|| Error::Internal(format!("slave node {label} stress force dof")))?;
        let h = mesh.hourglass.get(d).copied().ok_or_else(|| Error::Internal(format!("slave node {label} hourglass force dof")))?;
        let q = mesh.viscous.get(d).copied().ok_or_else(|| Error::Internal(format!("slave node {label} viscous force dof")))?;
        Ok(ext + con - (s + h + q))
    };

    for slave in &body.slaves {
        let off = mesh.node_offset.get(slave.node).copied().ok_or_else(|| Error::Internal(format!("slave node {} offset", slave.label)))?;
        let f_s = [net_at(off, slave.label)?, net_at(off + 1, slave.label)?, net_at(off + 2, slave.label)?];
        let r_s = if nonlinear { apply(&state.q, &slave.lever) } else { slave.lever };
        let t_s = cross3(r_s, f_s);
        for k in 0..3 {
            f_tot[k] += f_s[k];
            m_tot[k] += t_s[k];
        }
        let has_rot =
            mesh.has_rotations.get(slave.node).copied().ok_or_else(|| Error::Internal(format!("slave node {} rotation flag", slave.label)))?;
        if slave.rot_coupled && has_rot {
            for k in 0..3 {
                m_tot[k] += net_at(off + 3 + k, slave.label)?;
            }
        }
    }
    Ok((f_tot, m_tot))
}

/// Integrate body-frame Euler equations `J Ω̇ = Qᵀ M − Ω × (J Ω)` over `dt` using the two-stage
/// explicit midpoint (RK2) step when `nonlinear && !planar`, or linear `J ω̇ = M` otherwise.
fn integrate_rotation(
    j: &Mat3,
    j_inv: Option<&Mat3>,
    single_axis: Option<usize>,
    all_rot_held: bool,
    q: &Mat3,
    w_in: [f64; 3],
    m_net: [f64; 3],
    held: &[Option<f64>; 3],
    dt: f64,
    nonlinear: bool,
    planar: bool,
) -> [f64; 3] {
    if all_rot_held {
        return [0, 1, 2].map(|k| held[k].unwrap_or(w_in[k]));
    }
    if let Some(a) = single_axis {
        // Fixed single-axis rotation: include inertia coupling −Σ_{b ≠ a} J_sp[a][b] Δω_b
        // from held axes so driven held axes preserve free-axis angular momentum.
        let mut w_out = [0, 1, 2].map(|k| held[k].unwrap_or(0.0));
        let j_sp = if nonlinear { mul(q, &mul(j, &transpose(q))) } else { *j };
        let mut coupled = 0.0;
        for b in 0..3 {
            if b != a {
                coupled += j_sp[a][b] * (w_out[b] - w_in[b]);
            }
        }
        w_out[a] = w_in[a] + (dt * m_net[a] - coupled) / j_sp[a][a];
        return w_out;
    }
    let Some(inv) = j_inv else {
        return w_in;
    };
    if nonlinear && !planar {
        let qt = transpose(q);
        let om0 = apply(&qt, &w_in);
        let mb = apply(&qt, &m_net);
        let rhs = |om: [f64; 3]| {
            let gyro = cross3(om, apply(j, &om));
            [mb[0] - gyro[0], mb[1] - gyro[1], mb[2] - gyro[2]]
        };
        let a0 = apply(inv, &rhs(om0));
        let mut om_mid = [0, 1, 2].map(|k| om0[k] + 0.5 * dt * a0[k]);
        if held.iter().any(Option::is_some) {
            let mid = [0, 1, 2].map(|k| held[k].map(|target| w_in[k] + 0.5 * (target - w_in[k])));
            let mut w_mid = apply(q, &om_mid);
            hold_rot_components(&mul(q, &mul(inv, &qt)), &mid, &mut w_mid);
            for k in 0..3 {
                if let Some(target) = mid[k] {
                    w_mid[k] = target;
                }
            }
            om_mid = apply(&qt, &w_mid);
        }
        let a1 = apply(inv, &rhs(om_mid));
        let om1 = [0, 1, 2].map(|k| om0[k] + dt * a1[k]);
        apply(q, &om1)
    } else {
        let alpha = apply(inv, &m_net);
        [0, 1, 2].map(|k| w_in[k] + dt * alpha[k])
    }
}

/// Velocity correction for accumulated translational constraint drift `err = u_target(t_now) - u_r(t_now)`.
/// Over uniform or growing increments (`dt_next >= dt_prev`) this equals exact position closure
/// `err / dt_next`; when the coming increment shrinks (`dt_next < dt_prev`, e.g. a short final
/// remainder), scaling by `(dt_next / dt_prev)^2` keeps the correction `O(dt_next)` so neither
/// this step nor the closing `dt_next = 0` projection suffers a `1 / dt_next` reaction spike.
fn position_stabilization(err: f64, clock: &StepClock<'_>) -> f64 {
    if !(clock.dt_next > 0.0) {
        return 0.0;
    }
    let dt_prev = (2.0 * clock.dt_n - clock.dt_next).max(clock.dt_next);
    if clock.dt_next < dt_prev { (err / dt_prev) * (clock.dt_next / dt_prev) } else { err / clock.dt_next }
}

/// Orthonormalize dimensionless 3-vector constraint rows `(row, rhs)` via Gram–Schmidt on `R^3`,
/// deduplicating consistent redundant rows and refusing conflicting collinear rows.
fn orthonormalize_rows3_rhs(raw: Vec<([f64; 3], f64)>, body: &RigidBody, kind: &str) -> Result<Vec<([f64; 3], f64)>> {
    let mut basis: Vec<([f64; 3], f64)> = Vec::new();
    for (mut c, mut b) in raw {
        let mut scale = b.abs();
        for (q, qb) in &basis {
            let p = dot3(c, *q);
            for k in 0..3 {
                c[k] -= p * q[k];
            }
            b -= p * qb;
            scale = scale.max((p * qb).abs());
        }
        let len = dot3(c, c).sqrt();
        if len > COLLINEAR_TOL && len.is_finite() {
            basis.push((c.map(|v| v / len), b / len));
        } else if b.abs() > ROUND_OFF * scale && b.abs() > 0.0 {
            return Err(Error::Invalid(format!(
                "rigid body `{}` (coupling `{}`): conflicting {kind} boundary conditions on reference point",
                body.name, body.coupling_name
            )));
        }
    }
    Ok(basis)
}

/// Apply general 6 × 6 mass-weighted constraint projection `Δw = M⁻¹ Cᵀ (C M⁻¹ Cᵀ)⁻¹ (b − C w)`
/// on a non-fixed-pivot rigid body. Returns `(v_c_new, w_new, reaction_at_rp, constraint_work)`.
fn project_general_constraints(
    body: &RigidBody,
    state: &RigidBodyState,
    v_c_free: [f64; 3],
    w_free: [f64; 3],
    m_c_tot: [f64; 3],
    clock: &StepClock<'_>,
    initial: bool,
) -> Result<([f64; 3], [f64; 3], [f64; 6], f64)> {
    let r_rp = if clock.nonlinear { apply(&state.q, &body.rp_lever) } else { body.rp_lever };
    let held_rot = body.held_rotations(clock.rates);

    // Special case: all three rotations are held (may have singular J_0).
    if body.all_rot_held {
        let w_new = body.solve_all_held_rotation(&held_rot)?;
        // Build translational rows on v_c: n · v_c = b − (r_rp × n) · w_new.
        let mut t_rows: Vec<([f64; 3], f64)> = Vec::new();
        for k in 0..3 {
            if let Some(target) = body.target_trans_velocity(k, &state.u_r, clock) {
                let mut e = [0.0; 3];
                e[k] = 1.0;
                let rhs = target - dot3(cross3(r_rp, e), w_new);
                t_rows.push((e, rhs));
            }
        }
        for &n in &body.sym_trans {
            let target = if !initial { position_stabilization(-dot3(n, state.u_r), clock) } else { 0.0 };
            let rhs = target - dot3(cross3(r_rp, n), w_new);
            t_rows.push((n, rhs));
        }
        let mut v_c_new = v_c_free;
        let mut r_f = [0.0; 3];
        if !t_rows.is_empty() {
            let basis = orthonormalize_rows3_rhs(t_rows, body, "translational")?;
            for (q, rhs) in &basis {
                let corr = rhs - dot3(*q, v_c_new);
                for k in 0..3 {
                    v_c_new[k] += corr * q[k];
                }
            }
            if clock.dt_n > 0.0 {
                for k in 0..3 {
                    r_f[k] = body.mass * (v_c_new[k] - v_c_free[k]) / clock.dt_n;
                }
            }
        }
        // Reaction moment at CoM from Euler's equation when rotations are fully prescribed.
        let r_mr = if clock.dt_n > 0.0 {
            let j_sp = if clock.nonlinear { mul(&state.q, &mul(&body.j0, &transpose(&state.q))) } else { body.j0 };
            let dw = [0, 1, 2].map(|k| w_new[k] - state.w_half[k]);
            let j_dw = apply(&j_sp, &dw);
            let gyro = if clock.nonlinear { cross3(w_new, apply(&j_sp, &w_new)) } else { [0.0; 3] };
            let r_mc = [0, 1, 2].map(|k| j_dw[k] / clock.dt_n + gyro[k] - m_c_tot[k]);
            let rf_torque = cross3(r_rp, r_f);
            [0, 1, 2].map(|k| r_mc[k] - rf_torque[k])
        } else {
            [0.0; 3]
        };
        let r_mc = {
            let t = cross3(r_rp, r_f);
            [0, 1, 2].map(|k| r_mr[k] + t[k])
        };
        let work = if clock.dt_n > 0.0 {
            let v_mid = [0, 1, 2].map(|k| 0.5 * (state.v_c_half[k] + v_c_new[k]));
            let w_mid = [0, 1, 2].map(|k| 0.5 * (state.w_half[k] + w_new[k]));
            clock.dt_n * (dot3(r_f, v_mid) + dot3(r_mc, w_mid))
        } else {
            0.0
        };
        return Ok((v_c_new, w_new, [r_f[0], r_f[1], r_f[2], r_mr[0], r_mr[1], r_mr[2]], work));
    }

    // Collect translational (dimensionless normal n ∈ R^3) and rotational (dimensionless axis t ∈ R^3)
    // constraints separately so Gram–Schmidt never mixes metres (r_rp × n) with radians.
    // Because r_rp × (n₂ − p n₁) = r_rp × n₂ − p (r_rp × n₁), row operations on n are exact on the
    // full 6-component translational equations, and the resulting block-triangular rows are
    // guaranteed linearly independent in R^6 at any physical length scale.
    let mut raw_trans: Vec<([f64; 3], f64)> = Vec::new();
    for k in 0..3 {
        if let Some(target) = body.target_trans_velocity(k, &state.u_r, clock) {
            let mut e = [0.0; 3];
            e[k] = 1.0;
            raw_trans.push((e, target));
        }
    }
    for &n in &body.sym_trans {
        let target = if !initial { position_stabilization(-dot3(n, state.u_r), clock) } else { 0.0 };
        raw_trans.push((n, target));
    }
    let mut raw_rot: Vec<([f64; 3], f64)> = Vec::new();
    for k in 0..3 {
        if let Some(target) = held_rot[k] {
            let mut e = [0.0; 3];
            e[k] = 1.0;
            raw_rot.push((e, target));
        }
    }
    for &t in &body.sym_rot {
        raw_rot.push((t, 0.0));
    }

    if raw_trans.is_empty() && raw_rot.is_empty() {
        return Ok((v_c_free, w_free, [0.0; 6], 0.0));
    }

    let t_basis = orthonormalize_rows3_rhs(raw_trans, body, "translational")?;
    let r_basis = orthonormalize_rows3_rhs(raw_rot, body, "rotational")?;
    let mut rows: Vec<([f64; 6], f64)> = Vec::with_capacity(t_basis.len() + r_basis.len());
    for (n, b) in t_basis {
        let lever_row = cross3(r_rp, n);
        rows.push(([n[0], n[1], n[2], lever_row[0], lever_row[1], lever_row[2]], b));
    }
    for (t, b) in r_basis {
        rows.push(([0.0, 0.0, 0.0, t[0], t[1], t[2]], b));
    }
    if rows.is_empty() {
        return Ok((v_c_free, w_free, [0.0; 6], 0.0));
    }

    // Spatial inverse rotational inertia Θ_sp (full 3 × 3 SPD or rank-1 single free axis).
    let theta_sp: Mat3 = if let Some(inv) = body.j0_inv {
        if clock.nonlinear { mul(&state.q, &mul(&inv, &transpose(&state.q))) } else { inv }
    } else if let Some(a) = body.single_free_rot_axis {
        let mut m = [[0.0; 3]; 3];
        m[a][a] = 1.0 / body.j0[a][a];
        m
    } else {
        [[0.0; 3]; 3]
    };

    // If a single free axis has singular J_0, snap the two held axes first and exclude their zero-inverse rows.
    let mut w_work = w_free;
    if body.j0_inv.is_none() && body.single_free_rot_axis.is_some() {
        for k in 0..3 {
            if let Some(target) = held_rot[k] {
                w_work[k] = target;
            }
        }
        rows.retain(|(c, _)| {
            let m_inv_c = [
                if body.mass > 0.0 { c[0] / body.mass } else { 0.0 },
                if body.mass > 0.0 { c[1] / body.mass } else { 0.0 },
                if body.mass > 0.0 { c[2] / body.mass } else { 0.0 },
                theta_sp[0][0] * c[3] + theta_sp[0][1] * c[4] + theta_sp[0][2] * c[5],
                theta_sp[1][0] * c[3] + theta_sp[1][1] * c[4] + theta_sp[1][2] * c[5],
                theta_sp[2][0] * c[3] + theta_sp[2][1] * c[4] + theta_sp[2][2] * c[5],
            ];
            let diag: f64 = (0..6).map(|i| c[i] * m_inv_c[i]).sum();
            diag > 0.0
        });
        if rows.is_empty() {
            return Ok((v_c_free, w_work, [0.0; 6], 0.0));
        }
    }

    let m = rows.len().min(6);
    let inv_m = if body.mass > 0.0 { 1.0 / body.mass } else { 0.0 };
    let apply_m_inv = |c: &[f64; 6]| -> [f64; 6] {
        let rt = apply(&theta_sp, &[c[3], c[4], c[5]]);
        [inv_m * c[0], inv_m * c[1], inv_m * c[2], rt[0], rt[1], rt[2]]
    };

    let mut m_inv_ct = [[0.0; 6]; 6];
    let mut s_mat = [[0.0; 6]; 6];
    let mut rhs = [0.0; 6];
    let w6 = [v_c_free[0], v_c_free[1], v_c_free[2], w_work[0], w_work[1], w_work[2]];
    for i in 0..m {
        m_inv_ct[i] = apply_m_inv(&rows[i].0);
        let cw: f64 = (0..6).map(|k| rows[i].0[k] * w6[k]).sum();
        rhs[i] = rows[i].1 - cw;
    }
    for i in 0..m {
        for j in 0..m {
            s_mat[i][j] = (0..6).map(|k| rows[i].0[k] * m_inv_ct[j][k]).sum();
        }
    }
    let lam = solve_equilibrated_spd6(&s_mat, &rhs, m)
        .ok_or_else(|| Error::Unstable(format!("rigid body `{}`: constraint projection matrix is singular", body.name)))?;

    let mut v_c_new = v_c_free;
    let mut w_new = w_work;
    let mut imp_f = [0.0; 3];
    let mut imp_mc = [0.0; 3];
    for i in 0..m {
        for k in 0..3 {
            v_c_new[k] += lam[i] * m_inv_ct[i][k];
            w_new[k] += lam[i] * m_inv_ct[i][3 + k];
            imp_f[k] += lam[i] * rows[i].0[k];
            imp_mc[k] += lam[i] * rows[i].0[3 + k];
        }
    }
    // Snap exact held rotational components to avoid rounding drift.
    for k in 0..3 {
        if let Some(target) = held_rot[k] {
            w_new[k] = target;
        }
    }

    let (reaction, work) = if clock.dt_n > 0.0 {
        let r_f = imp_f.map(|v| v / clock.dt_n);
        let mut r_mc = imp_mc.map(|v| v / clock.dt_n);
        if body.single_free_rot_axis.is_some() {
            // Recover held-axis moments from the full Euler residual so pre-snapped axes report
            // their balancing and dynamic-coupling reactions regardless of whether J_0 is invertible.
            let j_sp = if clock.nonlinear { mul(&state.q, &mul(&body.j0, &transpose(&state.q))) } else { body.j0 };
            let dw = [0, 1, 2].map(|k| w_new[k] - state.w_half[k]);
            let j_dw = apply(&j_sp, &dw);
            let gyro = if clock.nonlinear { cross3(w_new, apply(&j_sp, &w_new)) } else { [0.0; 3] };
            for k in 0..3 {
                if held_rot[k].is_some() {
                    r_mc[k] = j_dw[k] / clock.dt_n + gyro[k] - m_c_tot[k];
                }
            }
        }
        let torque = cross3(r_rp, r_f);
        let r_mr = [0, 1, 2].map(|k| r_mc[k] - torque[k]);
        let v_mid = [0, 1, 2].map(|k| 0.5 * (state.v_c_half[k] + v_c_new[k]));
        let w_mid = [0, 1, 2].map(|k| 0.5 * (state.w_half[k] + w_new[k]));
        let work = clock.dt_n * (dot3(r_f, v_mid) + dot3(r_mc, w_mid));
        ([r_f[0], r_f[1], r_f[2], r_mr[0], r_mr[1], r_mr[2]], work)
    } else {
        ([0.0; 6], 0.0)
    };
    Ok((v_c_new, w_new, reaction, work))
}

/// Advance one rigid body's velocities `(v_c^{n−½}, ω^{n−½}) → (v_c^{n+½}, ω^{n+½})` over `clock.dt_n`,
/// returning the new half-step velocities, RP reaction `[R_F; R_Mr]`, and constraint work.
pub fn step_velocities(
    body: &RigidBody,
    state: &RigidBodyState,
    f_tot: [f64; 3],
    m_c_tot: [f64; 3],
    clock: &StepClock<'_>,
) -> Result<RigidStepOutcome> {
    let dt = clock.dt_n;
    let r_rp = if clock.nonlinear { apply(&state.q, &body.rp_lever) } else { body.rp_lever };
    let held_rot = body.held_rotations(clock.rates);

    // Exact fixed/constant-velocity pivot path: integrate rotation directly about X_r using J_pivot.
    if let Some(v_piv) = body.fixed_pivot {
        let torque_shift = cross3(r_rp, f_tot);
        let m_r_tot = [0, 1, 2].map(|k| m_c_tot[k] - torque_shift[k]);
        let w_free = integrate_rotation(
            &body.j_pivot,
            body.j_pivot_inv.as_ref(),
            body.single_free_rot_axis,
            body.all_rot_held,
            &state.q,
            state.w_half,
            m_r_tot,
            &held_rot,
            dt,
            clock.nonlinear,
            clock.planar,
        );
        // Project rotational constraints on ω with respect to J_pivot_sp.
        let mut w_new = w_free;
        let mut r_mr = [0.0; 3];
        if body.all_rot_held {
            w_new = body.solve_all_held_rotation(&held_rot)?;
            if dt > 0.0 {
                let j_sp = if clock.nonlinear { mul(&state.q, &mul(&body.j_pivot, &transpose(&state.q))) } else { body.j_pivot };
                let dw = [0, 1, 2].map(|k| w_new[k] - state.w_half[k]);
                let j_dw = apply(&j_sp, &dw);
                let gyro = if clock.nonlinear { cross3(w_new, apply(&j_sp, &w_new)) } else { [0.0; 3] };
                r_mr = [0, 1, 2].map(|k| j_dw[k] / dt + gyro[k] - m_r_tot[k]);
            }
        } else if body.single_free_rot_axis.is_some() {
            for k in 0..3 {
                if let Some(target) = held_rot[k] {
                    w_new[k] = target;
                }
            }
            if dt > 0.0 {
                let j_sp = if clock.nonlinear { mul(&state.q, &mul(&body.j_pivot, &transpose(&state.q))) } else { body.j_pivot };
                let dw = [0, 1, 2].map(|k| w_new[k] - state.w_half[k]);
                let j_dw = apply(&j_sp, &dw);
                let gyro = if clock.nonlinear { cross3(w_new, apply(&j_sp, &w_new)) } else { [0.0; 3] };
                for k in 0..3 {
                    if held_rot[k].is_some() {
                        r_mr[k] = j_dw[k] / dt + gyro[k] - m_r_tot[k];
                    }
                }
            }
        } else if held_rot.iter().any(Option::is_some) || !body.sym_rot.is_empty() {
            // Project rotational constraints via 3 × 3 Schur complement with J_pivot_sp⁻¹.
            let mut raw: Vec<([f64; 3], f64)> = Vec::new();
            for k in 0..3 {
                if let Some(target) = held_rot[k] {
                    let mut e = [0.0; 3];
                    e[k] = 1.0;
                    raw.push((e, target));
                }
            }
            for &t in &body.sym_rot {
                raw.push((t, 0.0));
            }
            let rows = orthonormalize_rows3_rhs(raw, body, "rotational")?;
            if !rows.is_empty()
                && let Some(inv) = body.j_pivot_inv
            {
                let theta_sp = if clock.nonlinear { mul(&state.q, &mul(&inv, &transpose(&state.q))) } else { inv };
                let m = rows.len().min(3);
                let mut m_inv_ct = [[0.0; 3]; 3];
                let mut s_mat = [[0.0; 6]; 6];
                let mut rhs = [0.0; 6];
                for i in 0..m {
                    m_inv_ct[i] = apply(&theta_sp, &rows[i].0);
                    rhs[i] = rows[i].1 - dot3(rows[i].0, w_free);
                }
                for i in 0..m {
                    for j in 0..m {
                        s_mat[i][j] = dot3(rows[i].0, m_inv_ct[j]);
                    }
                }
                let lam = solve_equilibrated_spd6(&s_mat, &rhs, m)
                    .ok_or_else(|| Error::Unstable(format!("rigid body `{}`: rotational constraint projection is singular", body.name)))?;
                let mut imp = [0.0; 3];
                for i in 0..m {
                    for k in 0..3 {
                        w_new[k] += lam[i] * m_inv_ct[i][k];
                        imp[k] += lam[i] * rows[i].0[k];
                    }
                }
                for k in 0..3 {
                    if let Some(target) = held_rot[k] {
                        w_new[k] = target;
                    }
                }
                if dt > 0.0 {
                    r_mr = imp.map(|v| v / dt);
                }
            }
        }

        // Exact CoM velocity from the pivot velocity: v_c = v_r* − ω × r_rp.
        let rot_shift = cross3(w_new, r_rp);
        let v_c_new = [0, 1, 2].map(|k| v_piv[k] - rot_shift[k]);
        let w_mid = [0, 1, 2].map(|k| 0.5 * (state.w_half[k] + w_new[k]));
        let r_f = if dt > 0.0 {
            let alpha = [0, 1, 2].map(|k| (w_new[k] - state.w_half[k]) / dt);
            let tangential = cross3(alpha, r_rp);
            let centripetal = if clock.nonlinear { cross3(w_mid, cross3(w_mid, r_rp)) } else { [0.0; 3] };
            [0, 1, 2].map(|k| body.mass * (-tangential[k] - centripetal[k]) - f_tot[k])
        } else {
            [0.0; 3]
        };
        let work = if dt > 0.0 { dt * (dot3(r_f, v_piv) + dot3(r_mr, w_mid)) } else { 0.0 };
        return Ok(RigidStepOutcome { v_c_new, w_new, reaction: [r_f[0], r_f[1], r_f[2], r_mr[0], r_mr[1], r_mr[2]], constraint_work: work });
    }

    // General CoM integration + 6 × 6 mass-weighted constraint projection.
    let v_c_free = if body.mass > 0.0 { [0, 1, 2].map(|k| state.v_c_half[k] + dt * (f_tot[k] / body.mass)) } else { state.v_c_half };
    let w_free = integrate_rotation(
        &body.j0,
        body.j0_inv.as_ref(),
        body.single_free_rot_axis,
        body.all_rot_held,
        &state.q,
        state.w_half,
        m_c_tot,
        &held_rot,
        dt,
        clock.nonlinear,
        clock.planar,
    );
    let (v_c_new, w_new, reaction, constraint_work) = project_general_constraints(body, state, v_c_free, w_free, m_c_tot, clock, false)?;
    Ok(RigidStepOutcome { v_c_new, w_new, reaction, constraint_work })
}

/// Apply the spin-rate increment cap across all rigid bodies under nonlinear geometry.
pub fn spin_limit(crit: f64, rigid: &RigidSystem, states: &[RigidBodyState]) -> f64 {
    if crit.is_nan() {
        return crit;
    }
    let fastest = rigid
        .bodies
        .iter()
        .zip(states)
        .map(|(b, st)| {
            let speed = dot3(st.w_half, st.w_half).sqrt();
            speed * b.anisotropy
        })
        .fold(0.0_f64, f64::max);
    if fastest > 0.0 { crit.min(SPIN_STEPS / fastest) } else { crit }
}

/// Total and mass-scaling-added kinetic energy of all rigid bodies at their full-step velocities (`v_c_now`, `w_now`).
pub fn kinetic_energy(rigid: &RigidSystem, states: &[RigidBodyState], nonlinear: bool) -> (f64, f64) {
    let mut total = 0.0;
    let mut added = 0.0;
    for (body, st) in rigid.bodies.iter().zip(states) {
        let v2 = dot3(st.v_c_now, st.v_c_now);
        let om = if nonlinear { apply(&transpose(&st.q), &st.w_now) } else { st.w_now };
        let rot = dot3(om, apply(&body.j0, &om));
        total += 0.5 * (body.mass * v2 + rot);
        if body.added_mass > 0.0 || body.added_j0 != [[0.0; 3]; 3] {
            let s_sp = if nonlinear { apply(&st.q, &body.added_first_moment) } else { body.added_first_moment };
            let cross_add = 2.0 * dot3(st.v_c_now, cross3(st.w_now, s_sp));
            let rot_add = dot3(om, apply(&body.added_j0, &om));
            added += 0.5 * (body.added_mass * v2 + cross_add + rot_add);
        }
    }
    (total, added)
}

/// Total linear momentum `Σ M_B v_c^n` of all rigid bodies.
pub fn linear_momentum(rigid: &RigidSystem, states: &[RigidBodyState]) -> [f64; 3] {
    let mut p = [0.0; 3];
    for (body, st) in rigid.bodies.iter().zip(states) {
        for k in 0..3 {
            p[k] += body.mass * st.v_c_now[k];
        }
    }
    p
}

/// Current 6-DOF displacement `[ux, uy, uz, rx, ry, rz]` of a rigid body's reference point
/// (principal rotation vector `log_so3(Q)` in 3D nonlinear mode, accumulated `theta` otherwise).
pub fn rp_displacement(state: &RigidBodyState, nonlinear: bool, planar: bool) -> [f64; 6] {
    let rot = if nonlinear && !planar { log_so3(&state.q) } else { state.theta };
    [state.u_r[0], state.u_r[1], state.u_r[2], rot[0], rot[1], rot[2]]
}

/// Reconstruct the centre-of-mass velocity `v_c = v_piv − ω × r_r^c` consistent with the
/// current orientation `state.q` for a body with prescribed pivot velocity `v_piv`.
pub fn com_velocity_from_pivot(body: &RigidBody, state: &RigidBodyState, v_piv: [f64; 3], w: [f64; 3], nonlinear: bool) -> [f64; 3] {
    let r_rp = if nonlinear { apply(&state.q, &body.rp_lever) } else { body.rp_lever };
    let rot_shift = cross3(w, r_rp);
    [0, 1, 2].map(|k| v_piv[k] - rot_shift[k])
}

/// Current translational velocity `v_r = v_c + ω × r_r^c` of a rigid body's reference point.
/// For fixed-pivot bodies, returns the prescribed pivot velocity directly so staggered
/// orientation/velocity updates never produce spurious pivot velocity.
pub fn rp_velocity(body: &RigidBody, state: &RigidBodyState, nonlinear: bool, use_now: bool) -> [f64; 3] {
    if let Some(v_piv) = body.fixed_pivot {
        return v_piv;
    }
    let (vc, w) = if use_now { (state.v_c_now, state.w_now) } else { (state.v_c_half, state.w_half) };
    let r_rp = if nonlinear { apply(&state.q, &body.rp_lever) } else { body.rp_lever };
    let rot_v = cross3(w, r_rp);
    [0, 1, 2].map(|k| vc[k] + rot_v[k])
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_body(rp_xyz: [f64; 3], mass: f64, com_xyz: [f64; 3], j0: Mat3) -> RigidBody {
        let rp_lever = [0, 1, 2].map(|k| rp_xyz[k] - com_xyz[k]);
        let d = [0, 1, 2].map(|k| com_xyz[k] - rp_xyz[k]);
        let mut j_pivot = j0;
        add_mat3(&mut j_pivot, &steiner_tensor(mass, d));
        let j0_inv = spd_inverse3(&j0);
        let j_pivot_inv = spd_inverse3(&j_pivot);
        let anisotropy = j0_inv.map_or(1.0, |inv| (max_row_sum(&j0) * max_row_sum(&inv)).max(1.0));
        RigidBody {
            name: "RP".into(),
            label: 99_999_999,
            coupling_name: "C1".into(),
            rp_xyz,
            com_xyz,
            rp_lever,
            slaves: Vec::new(),
            rot_coupled: true,
            mass,
            rp_point_mass: mass,
            rp_point_inertia: j0,
            j0,
            j0_inv,
            j_pivot,
            j_pivot_inv,
            single_free_rot_axis: None,
            all_trans_held: false,
            all_rot_held: false,
            fixed_pivot: None,
            anisotropy,
            added_mass: 0.0,
            added_first_moment: [0.0; 3],
            added_j0: [[0.0; 3]; 3],
            rp_external: [0.0; 6],
            rp_scaled_external: Vec::new(),
            prescribed: [None; 6],
            scaled_prescribed: Vec::new(),
            sym_trans: Vec::new(),
            sym_rot: Vec::new(),
            initial_velocity: [0.0; 3],
        }
    }

    #[test]
    fn steiner_tensor_and_small_linear6_are_exact() {
        // Two equal unit masses at (±a, 0, 0): I_xx = 0, I_yy = I_zz = 2 a^2.
        let a = 3.0;
        let mut j = steiner_tensor(1.0, [a, 0.0, 0.0]);
        add_mat3(&mut j, &steiner_tensor(1.0, [-a, 0.0, 0.0]));
        assert_eq!(j, [[0.0, 0.0, 0.0], [0.0, 18.0, 0.0], [0.0, 0.0, 18.0]]);

        // 6x6 SPD system check.
        let mut m = [[0.0; 6]; 6];
        let want = [1.0, -2.0, 3.5, -0.5, 4.0, -1.25];
        for i in 0..6 {
            m[i][i] = 10.0 + i as f64;
            if i + 1 < 6 {
                m[i][i + 1] = -1.5;
                m[i + 1][i] = -1.5;
            }
        }
        let mut rhs = [0.0; 6];
        for i in 0..6 {
            rhs[i] = (0..6).map(|j| m[i][j] * want[j]).sum();
        }
        let got = solve_small_linear6(&m, &rhs, 6).unwrap();
        for i in 0..6 {
            assert!((got[i] - want[i]).abs() < 1e-13, "i={i}: {} vs {}", got[i], want[i]);
        }
    }

    /// Torque-free symmetric top (J_1 = J_2 != J_3): RK2 Euler integration conserves kinetic energy
    /// and spatial angular momentum magnitude, and matches the analytical body-frame precession
    /// frequency Ω_p = ((J_3 − J_1) / J_1) Ω_3 (Goldstein, Poole & Safko 2002).
    #[test]
    fn torque_free_symmetric_top_conserves_energy_momentum_and_precession_rate() {
        let (j1, j3) = (2.0, 5.0);
        let j0 = [[j1, 0.0, 0.0], [0.0, j1, 0.0], [0.0, 0.0, j3]];
        let body = test_body([0.0; 3], 1.0, [0.0; 3], j0);
        let w0 = [1.0, 0.0, 4.0];
        let mut st = RigidBodyState { w_half: w0, w_now: w0, ..RigidBodyState::default() };
        let ke0 = 0.5 * dot3(w0, apply(&j0, &w0));
        let h0 = apply(&j0, &w0);
        let h0_norm = dot3(h0, h0).sqrt();

        let dt = 1.0e-3;
        let steps = 2000;
        let amps: Vec<(String, Amplitude)> = Vec::new();
        let rates: Vec<f64> = Vec::new();
        let half0 = StepClock { dt_n: 0.5 * dt, dt_next: dt, t_now: 0.0, amplitudes: &amps, rates: &rates, nonlinear: true, planar: false };
        st.w_half = step_velocities(&body, &st, [0.0; 3], [0.0; 3], &half0).unwrap().w_new;
        for step in 0..steps {
            let t = step as f64 * dt;
            let dq = exp_so3(st.w_half.map(|w| dt * w));
            st.q = orthonormalize_so3(&mul(&dq, &st.q)).unwrap();
            let clock = StepClock { dt_n: dt, dt_next: dt, t_now: t + dt, amplitudes: &amps, rates: &rates, nonlinear: true, planar: false };
            let out = step_velocities(&body, &st, [0.0; 3], [0.0; 3], &clock).unwrap();
            st.w_now = [0, 1, 2].map(|k| 0.5 * (st.w_half[k] + out.w_new[k]));
            st.w_half = out.w_new;
        }
        let om_end = apply(&transpose(&st.q), &st.w_now);
        let ke_end = 0.5 * dot3(om_end, apply(&j0, &om_end));
        let h_sp = apply(&st.q, &apply(&j0, &om_end));
        let h_err = [0, 1, 2].map(|k| h_sp[k] - h0[k]);
        assert!((ke_end - ke0).abs() / ke0 < 1e-6, "KE drift: {ke_end} vs {ke0}");
        assert!(dot3(h_err, h_err).sqrt() / h0_norm < 1e-5, "H drift: {h_sp:?} vs {h0:?}");

        // Analytical body-frame transverse precession: Ω_x(T) = Ω_x0 cos(Ω_p T), Ω_y(T) = Ω_x0 sin(Ω_p T).
        let t_end = steps as f64 * dt;
        let omega_p = ((j3 - j1) / j1) * w0[2];
        let want_ox = w0[0] * libm::cos(omega_p * t_end);
        let want_oy = w0[0] * libm::sin(omega_p * t_end);
        assert!((om_end[0] - want_ox).abs() < 1e-4, "Ω_x: {} vs {want_ox}", om_end[0]);
        assert!((om_end[1] - want_oy).abs() < 1e-4, "Ω_y: {} vs {want_oy}", om_end[1]);
        assert!((om_end[2] - w0[2]).abs() < 1e-8, "Ω_z: {} vs {}", om_end[2], w0[2]);
    }

    /// Off-CoM pinned rigid rod (mass M, length L, CoM at L/2, I_c = M L²/12, pivot at origin)
    /// released horizontally from rest under gravity: checks exact initial reaction M g / 4,
    /// bottom-dead-center speed ω_max = √(3 g / L), reaction 5 M g / 2, and zero pivot drift.
    #[test]
    fn fixed_pivot_compound_pendulum_matches_exact_mechanics() {
        let (mass, length, g) = (3.0, 2.0, 10.0);
        let ic = mass * length * length / 12.0;
        let j0 = [[1.0, 0.0, 0.0], [0.0, ic, 0.0], [0.0, 0.0, ic]];
        let mut body = test_body([0.0, 0.0, 0.0], mass, [0.5 * length, 0.0, 0.0], j0);
        body.prescribed = [Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0), None];
        body.fixed_pivot = Some([0.0; 3]);
        body.single_free_rot_axis = Some(2);

        // Exact quarter period T_{1/4} = K(1/sqrt(2)) * sqrt(I_O / (M g L/2)), I_O = M L² / 3.
        let io = mass * length * length / 3.0;
        let k_elliptic = 1.854_074_677_301_372;
        let t_quarter = k_elliptic * (io / (mass * g * 0.5 * length)).sqrt();
        let steps = 2000usize;
        let dt = t_quarter / steps as f64;
        let f_grav = [0.0, -mass * g, 0.0];
        let amps: Vec<(String, Amplitude)> = Vec::new();
        let rates: Vec<f64> = Vec::new();

        let mut st = RigidBodyState::default();
        // Initial half step at t = 0.
        let clock0 = StepClock { dt_n: 0.5 * dt, dt_next: dt, t_now: 0.0, amplitudes: &amps, rates: &rates, nonlinear: true, planar: false };
        let out0 = step_velocities(&body, &st, f_grav, [0.0; 3], &clock0).unwrap();
        assert!((out0.reaction[1] - 0.25 * mass * g).abs() / (mass * g) < 1e-12, "t=0 pin reaction: {}", out0.reaction[1]);
        assert!(out0.constraint_work.abs() < 1e-15);
        st.v_c_half = out0.v_c_new;
        st.w_half = out0.w_new;

        let mut last_react = out0.reaction;
        for step in 0..steps {
            let t = (step + 1) as f64 * dt;
            let dq = exp_so3(st.w_half.map(|w| dt * w));
            st.q = orthonormalize_so3(&mul(&dq, &st.q)).unwrap();
            st.theta[2] += dt * st.w_half[2];
            let r_now = apply(&st.q, &body.rp_lever);
            for k in 0..3 {
                st.u_c[k] = -(r_now[k] - body.rp_lever[k]);
            }
            let dt_next = if step + 1 == steps { 0.0 } else { dt };
            let dt_n = 0.5 * (dt + dt_next);
            let clock = StepClock { dt_n, dt_next, t_now: t, amplitudes: &amps, rates: &rates, nonlinear: true, planar: false };
            let out = step_velocities(&body, &st, f_grav, [0.0; 3], &clock).unwrap();
            let weight = 0.5 * dt / dt_n;
            for k in 0..3 {
                st.v_c_now[k] = st.v_c_half[k] + weight * (out.v_c_new[k] - st.v_c_half[k]);
                st.w_now[k] = st.w_half[k] + weight * (out.w_new[k] - st.w_half[k]);
            }
            st.v_c_half = out.v_c_new;
            st.w_half = out.w_new;
            last_react = out.reaction;
            assert_eq!(st.u_r, [0.0; 3], "fixed pivot must have zero drift");
        }

        let want_omega = -(3.0 * g / length).sqrt();
        assert!((st.theta[2] + std::f64::consts::FRAC_PI_2).abs() < 1e-4, "bottom angle: {}", st.theta[2]);
        assert!((st.w_now[2] - want_omega).abs() / want_omega.abs() < 1e-4, "bottom ω: {} vs {want_omega}", st.w_now[2]);
        assert!((last_react[1] - 2.5 * mass * g).abs() / (2.5 * mass * g) < 2e-3, "bottom pin reaction: {}", last_react[1]);
    }

    /// General 6 × 6 projection on a sliding off-CoM rigid body (`u_y = 0`, `u_z = 0` at `X_r != X_c`)
    /// produces zero pivot transverse drift and zero constraint work.
    #[test]
    fn general_6x6_projection_keeps_slider_on_rail_and_workless() {
        let mut body = test_body([0.0, 0.0, 0.0], 2.0, [1.0, 0.0, 0.0], [[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]]);
        body.prescribed = [None, Some(0.0), Some(0.0), Some(0.0), Some(0.0), None];
        body.single_free_rot_axis = Some(2);
        let amps: Vec<(String, Amplitude)> = Vec::new();
        let rates: Vec<f64> = Vec::new();
        let mut st = RigidBodyState::default();
        let dt = 1.0e-3;
        let f = [0.0, -5.0, 0.0];
        for step in 0..500 {
            let t = step as f64 * dt;
            let clock = StepClock { dt_n: dt, dt_next: dt, t_now: t, amplitudes: &amps, rates: &rates, nonlinear: true, planar: false };
            let out = step_velocities(&body, &st, f, [0.0; 3], &clock).unwrap();
            st.v_c_half = out.v_c_new;
            st.w_half = out.w_new;
            for k in 0..3 {
                st.u_c[k] += dt * st.v_c_half[k];
            }
            st.theta[2] += dt * st.w_half[2];
            st.q = exp_so3([0.0, 0.0, st.theta[2]]);
            let r_now = apply(&st.q, &body.rp_lever);
            for k in 0..3 {
                st.u_r[k] = st.u_c[k] + (r_now[k] - body.rp_lever[k]);
            }
        }
        assert!(st.u_r[1].abs() < 1e-6, "slider drifted off rail: u_r = {:?}", st.u_r);
        assert!(st.u_r[2].abs() < 1e-12, "slider drifted in z: u_r = {:?}", st.u_r);
        assert!(st.theta[2] < -0.1, "body should swing under gravity while sliding: θ_z = {}", st.theta[2]);
    }

    /// Equilibrated 6 × 6 projection remains well-conditioned on a micrometre-scale rigid body
    /// where `1/J` exceeds `1/M` by ~10¹² (so an unequilibrated pivot check would falsely fail).
    #[test]
    fn general_6x6_projection_is_length_scale_invariant() {
        let l = 2.0e-6;
        let mass = 1.0e-12;
        let j0 = [[mass * l * l, 0.0, 0.0], [0.0, 2.0 * mass * l * l, 0.0], [0.0, 0.0, 2.0 * mass * l * l]];
        let mut body = test_body([0.0, 0.0, 0.0], mass, [0.5 * l, 0.0, 0.0], j0);
        body.prescribed = [None, Some(0.0), Some(0.0), Some(0.0), Some(0.0), None];
        body.single_free_rot_axis = Some(2);
        let amps: Vec<(String, Amplitude)> = Vec::new();
        let rates: Vec<f64> = Vec::new();
        let st = RigidBodyState::default();
        let dt = 1.0e-9;
        let clock = StepClock { dt_n: dt, dt_next: dt, t_now: 0.0, amplitudes: &amps, rates: &rates, nonlinear: true, planar: false };
        let out = step_velocities(&body, &st, [0.0, -1.0e-9, 0.0], [1.0e-15, 0.0, 0.0], &clock).unwrap();
        let v_rp = [
            out.v_c_new[0] + cross3(out.w_new, body.rp_lever)[0],
            out.v_c_new[1] + cross3(out.w_new, body.rp_lever)[1],
            out.v_c_new[2] + cross3(out.w_new, body.rp_lever)[2],
        ];
        assert!(v_rp[1].abs() < 1e-12, "micro-scale v_rp_y = {}", v_rp[1]);
        assert!(v_rp[2].abs() < 1e-15, "micro-scale v_rp_z = {}", v_rp[2]);
        assert!(out.w_new[0].abs() < 1e-15 && out.w_new[1].abs() < 1e-15);
        assert!(out.w_new[2] < 0.0, "micro-scale body should swing under transverse load: w_z = {}", out.w_new[2]);
        assert!(out.constraint_work.abs() < 1e-24, "workless constraint: {}", out.constraint_work);
    }

    /// With non-singular inertia and one free rotation axis, held axes report their full Euler
    /// reaction moment (balancing applied moments, inertial coupling, and gyroscopic torque) on
    /// both the general and fixed-pivot paths.
    #[test]
    fn held_axis_moment_reaction_with_nonsingular_inertia() {
        let amps: Vec<(String, Amplitude)> = Vec::new();
        let rates: Vec<f64> = Vec::new();
        let dt = 1.0e-3;

        // Centered cube with diagonal SPD inertia: hold Rx and Ry, leave Rz free, apply Mx = 1.
        let diag = [[2.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.0]];
        let m_ext = [1.0, -0.5, 2.0];
        let st = RigidBodyState::default();
        for fixed_pivot in [None, Some([0.0; 3])] {
            let mut body = test_body([0.0; 3], 5.0, [0.0; 3], diag);
            body.fixed_pivot = fixed_pivot;
            body.prescribed = if fixed_pivot.is_some() {
                [Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0), None]
            } else {
                [None, None, None, Some(0.0), Some(0.0), None]
            };
            body.single_free_rot_axis = Some(2);
            let clock = StepClock { dt_n: dt, dt_next: dt, t_now: 0.0, amplitudes: &amps, rates: &rates, nonlinear: true, planar: false };
            let out = step_velocities(&body, &st, [0.0; 3], m_ext, &clock).unwrap();
            assert!((out.reaction[3] + 1.0).abs() < 1e-12, "pivot={fixed_pivot:?} Mx={}", out.reaction[3]);
            assert!((out.reaction[4] - 0.5).abs() < 1e-12, "pivot={fixed_pivot:?} My={}", out.reaction[4]);
            assert!(out.reaction[5].abs() < 1e-12, "pivot={fixed_pivot:?} Mz={}", out.reaction[5]);
            assert_eq!(out.w_new[0], 0.0);
            assert_eq!(out.w_new[1], 0.0);
            assert!((out.w_new[2] - dt * 0.5).abs() < 1e-15);
        }

        // Non-diagonal SPD inertia (J_xz = 0.5): linear inertial coupling and nonlinear gyroscopic reaction.
        let coupled = [[2.0, 0.0, 0.5], [0.0, 3.0, 0.0], [0.5, 0.0, 4.0]];
        for fixed_pivot in [None, Some([0.0; 3])] {
            let mut body = test_body([0.0; 3], 5.0, [0.0; 3], coupled);
            body.fixed_pivot = fixed_pivot;
            body.prescribed = if fixed_pivot.is_some() {
                [Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0), None]
            } else {
                [None, None, None, Some(0.0), Some(0.0), None]
            };
            body.single_free_rot_axis = Some(2);

            let lin = StepClock { dt_n: dt, dt_next: dt, t_now: 0.0, amplitudes: &amps, rates: &rates, nonlinear: false, planar: false };
            let out_lin = step_velocities(&body, &st, [0.0; 3], [1.0, 0.0, 2.0], &lin).unwrap();
            assert!((out_lin.reaction[3] + 0.75).abs() < 1e-12, "pivot={fixed_pivot:?} lin Mx={}", out_lin.reaction[3]);
            assert!(out_lin.reaction[4].abs() < 1e-12, "pivot={fixed_pivot:?} lin My={}", out_lin.reaction[4]);

            let spinning = RigidBodyState { w_half: [0.0, 0.0, 2.0], w_now: [0.0, 0.0, 2.0], ..RigidBodyState::default() };
            let nl = StepClock { dt_n: dt, dt_next: dt, t_now: 0.0, amplitudes: &amps, rates: &rates, nonlinear: true, planar: false };
            let out_nl = step_velocities(&body, &spinning, [0.0; 3], [1.0, 0.0, 0.0], &nl).unwrap();
            assert!((out_nl.reaction[3] + 1.0).abs() < 1e-12, "pivot={fixed_pivot:?} nl Mx={}", out_nl.reaction[3]);
            assert!((out_nl.reaction[4] - 2.0).abs() < 1e-12, "pivot={fixed_pivot:?} nl My={}", out_nl.reaction[4]);
            assert!(out_nl.reaction[5].abs() < 1e-12, "pivot={fixed_pivot:?} nl Mz={}", out_nl.reaction[5]);
        }
    }

    /// Asymmetric added mass off the body's centre of mass contributes the translation-rotation
    /// cross term `v_c · (ω × Q s)` to the reported added kinetic energy.
    #[test]
    fn added_kinetic_energy_includes_translation_rotation_cross_term() {
        // Two unit masses at R = [-1, 0, 0] (unscaled) and R = [+1, 0, 0] (added by mass scaling):
        // true centre of mass sits at the origin, total mass is 2, and J_0 = diag(0, 2, 2).
        let r_base = [-1.0, 0.0, 0.0];
        let r_add = [1.0, 0.0, 0.0];
        let j_add = steiner_tensor(1.0, r_add);
        let mut j0 = steiner_tensor(1.0, r_base);
        add_mat3(&mut j0, &j_add);
        let mut body = test_body([0.0; 3], 2.0, [0.0; 3], j0);
        body.added_mass = 1.0;
        body.added_first_moment = r_add;
        body.added_j0 = j_add;
        let rigid = RigidSystem { bodies: vec![body], slave_of: Vec::new() };

        // Identity orientation: v_c = [0, 1, 0], w = [0, 0, 1].
        // Unscaled mass at [-1, 0, 0] has v = [0, 0, 0] (KE = 0); added mass at [+1, 0, 0] has v = [0, 2, 0] (KE = 2).
        let st_id = RigidBodyState { v_c_now: [0.0, 1.0, 0.0], w_now: [0.0, 0.0, 1.0], ..RigidBodyState::default() };
        let (total, added) = kinetic_energy(&rigid, &[st_id], true);
        assert!((total - 2.0).abs() < 1e-14, "total KE = {total}");
        assert!((added - 2.0).abs() < 1e-14, "added KE = {added}");

        // Rotated 90° about Z: Q s = [0, 1, 0], v_c = [-1, 0, 0], w = [0, 0, 1].
        // Unscaled mass is at rest (KE = 0); added mass has v = [-2, 0, 0] (KE = 2).
        let st_rot = RigidBodyState {
            q: exp_so3([0.0, 0.0, std::f64::consts::FRAC_PI_2]),
            v_c_now: [-1.0, 0.0, 0.0],
            w_now: [0.0, 0.0, 1.0],
            ..RigidBodyState::default()
        };
        let (total_r, added_r) = kinetic_energy(&rigid, &[st_rot], true);
        assert!((total_r - 2.0).abs() < 1e-14, "rotated total KE = {total_r}");
        assert!((added_r - 2.0).abs() < 1e-14, "rotated added KE = {added_r}");
    }

    /// Driven held rotation axes couple into a single free axis via `−Σ J[a][b] Δω_b` in linear
    /// geometry on both the general and fixed-pivot paths.
    #[test]
    fn single_free_axis_includes_held_axis_inertia_coupling() {
        let coupled = [[2.0, 0.0, 0.5], [0.0, 3.0, 0.0], [0.5, 0.0, 4.0]];
        let amps = Vec::new();
        let rates = vec![1.0];
        let clock = StepClock { dt_n: 0.01, dt_next: 0.01, t_now: 0.0, amplitudes: &amps, rates: &rates, nonlinear: false, planar: false };
        let st = RigidBodyState::default();
        for fixed_pivot in [None, Some([0.0; 3])] {
            let mut body = test_body([0.0; 3], 5.0, [0.0; 3], coupled);
            body.fixed_pivot = fixed_pivot;
            body.prescribed = if fixed_pivot.is_some() {
                [Some(0.0), Some(0.0), Some(0.0), None, Some(0.0), None]
            } else {
                [None, None, None, None, Some(0.0), None]
            };
            body.scaled_prescribed.push((3, 0, 1.0));
            body.single_free_rot_axis = Some(2);
            let out = step_velocities(&body, &st, [0.0; 3], [0.0; 3], &clock).unwrap();
            assert!((out.w_new[0] - 1.0).abs() < 1e-14, "pivot={fixed_pivot:?} wx={}", out.w_new[0]);
            assert!(out.w_new[1].abs() < 1e-14, "pivot={fixed_pivot:?} wy={}", out.w_new[1]);
            assert!((out.w_new[2] + 0.125).abs() < 1e-14, "pivot={fixed_pivot:?} wz={}", out.w_new[2]);
        }
    }

    /// When symmetry rows plus prescribed components have rank 3 (`all_rot_held`), solve the
    /// combined linear system instead of zeroing unspecified global components, and reject
    /// inconsistent targets.
    #[test]
    fn all_rot_held_solves_combined_symmetry_and_prescribed_rows() {
        let s2 = std::f64::consts::FRAC_1_SQRT_2;
        let amps = Vec::new();
        let rates = Vec::new();
        let clock = StepClock { dt_n: 0.01, dt_next: 0.01, t_now: 0.0, amplitudes: &amps, rates: &rates, nonlinear: false, planar: false };
        let st = RigidBodyState::default();
        for fixed_pivot in [None, Some([0.0; 3])] {
            let mut body = test_body([0.0; 3], 1.0, [0.0; 3], [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
            body.fixed_pivot = fixed_pivot;
            body.prescribed = if fixed_pivot.is_some() {
                [Some(0.0), Some(0.0), Some(0.0), Some(1.0), None, None]
            } else {
                [None, None, None, Some(1.0), None, None]
            };
            // Symmetry plane normal [1, 1, 0]/sqrt(2) holds tangent rotations [1, -1, 0]/sqrt(2) and [0, 0, 1].
            body.sym_rot = vec![[s2, -s2, 0.0], [0.0, 0.0, 1.0]];
            body.all_rot_held = true;
            let out = step_velocities(&body, &st, [0.0; 3], [0.0; 3], &clock).unwrap();
            assert!((out.w_new[0] - 1.0).abs() < 1e-14 && (out.w_new[1] - 1.0).abs() < 1e-14 && out.w_new[2].abs() < 1e-14, "{:?}", out.w_new);

            let rigid = RigidSystem { bodies: vec![body.clone()], slave_of: Vec::new() };
            let mut v0 = Vec::new();
            let states = init_bodies(&rigid, &[], &[], &mut v0, &amps, false, false).unwrap();
            assert!((states[0].w_now[0] - 1.0).abs() < 1e-14 && (states[0].w_now[1] - 1.0).abs() < 1e-14 && states[0].w_now[2].abs() < 1e-14);

            // Inconsistent prescribed Ry = 2 with Rx = 1 and symmetry wx == wy must be refused.
            body.prescribed[4] = Some(2.0);
            assert!(step_velocities(&body, &st, [0.0; 3], [0.0; 3], &clock).is_err());
        }
    }

    /// A shortened final increment must not divide accumulated nonlinear RP chord drift by a tiny
    /// `dt_next` and spike the final reaction force.
    #[test]
    fn short_final_increment_does_not_spike_held_rp_reaction() {
        let mut body = test_body([0.0; 3], 1.0, [-1.0, 0.0, 0.0], [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        body.prescribed = [Some(0.0), None, None, Some(0.0), Some(0.0), Some(1.0)];
        body.all_rot_held = true;
        let amps = Vec::new();
        let rates = Vec::new();
        let dt = 0.001;
        let run_final_rx = |dt_last: f64| -> f64 {
            let rigid = RigidSystem { bodies: vec![body.clone()], slave_of: Vec::new() };
            let mut v0 = Vec::new();
            let mut states = init_bodies(&rigid, &[], &[], &mut v0, &amps, true, true).unwrap();
            let mut u = Vec::new();
            let mut du = Vec::new();
            let mut triads = Vec::new();
            let steps = [dt, dt, dt, dt_last];
            let mut t = 0.0;
            let mut dt_prev = 0.0;
            for (i, &dt_step) in steps.iter().enumerate() {
                let clock = StepClock {
                    dt_n: if i == 0 { 0.5 * dt_step } else { 0.5 * (dt_prev + dt_step) },
                    dt_next: dt_step,
                    t_now: t,
                    amplitudes: &amps,
                    rates: &rates,
                    nonlinear: true,
                    planar: true,
                };
                let out = step_velocities(&body, &states[0], [0.0; 3], [0.0; 3], &clock).unwrap();
                states[0].v_c_half = out.v_c_new;
                states[0].w_half = out.w_new;
                states[0].reaction = out.reaction;
                advance_positions(&rigid, &mut states, dt_step, true, true, &[], &[], &mut u, &mut du, &mut triads).unwrap();
                t += dt_step;
                dt_prev = dt_step;
            }
            let close = StepClock { dt_n: 0.5 * dt_prev, dt_next: 0.0, t_now: t, amplitudes: &amps, rates: &rates, nonlinear: true, planar: true };
            step_velocities(&body, &states[0], [0.0; 3], [0.0; 3], &close).unwrap().reaction[0]
        };
        let rx_uniform = run_final_rx(dt);
        let rx_short = run_final_rx(1e-5);
        assert!((rx_uniform - 1.0).abs() < 5e-2, "uniform final Rx={rx_uniform}");
        assert!((rx_short - 1.0).abs() < 5e-2, "short final Rx={rx_short} (uniform={rx_uniform})");
    }

    /// Contact compliance of a rigid body point: zero when fully fixed (even at zero mass),
    /// exact `1/M + λ_max([r]_× J⁻¹ [r]_×^T)` when free (tight on slender bars and invariant
    /// under `SO(3)` rotation), and pure pivot compliance `‖r_piv × e_a‖² / J_pivot_aa` on a hinge.
    #[test]
    fn rigid_point_contact_compliance_is_exact_and_rotation_invariant() {
        // 1. Fully fixed body with zero mass must return 0.0 without dividing by zero.
        let mut fixed = test_body([0.0; 3], 0.0, [0.0; 3], [[0.0; 3]; 3]);
        fixed.fixed_pivot = Some([0.0; 3]);
        fixed.all_trans_held = true;
        fixed.all_rot_held = true;
        assert_eq!(fixed.point_contact_compliance([1.0, 2.0, 3.0], false).unwrap(), 0.0);

        // 2. Slender free bar along X (L = 1, w = 0.04, M = 2): exact rotational compliance at tip
        //    (0.5, 0.02, 0.02) matches max eigenvalue of [r]_× J⁻¹ [r]_×^T and stays invariant under Q.
        let m = 2.0;
        let (jx, jy, jz) = (m * 0.04 * 0.04 / 6.0, m * (1.0 + 0.04 * 0.04) / 12.0, m * (1.0 + 0.04 * 0.04) / 12.0);
        let j0 = [[jx, 0.0, 0.0], [0.0, jy, 0.0], [0.0, 0.0, jz]];
        let free = test_body([0.0; 3], m, [0.0; 3], j0);
        let r = [0.5, 0.02, 0.02];
        let c_got = free.point_contact_compliance(r, false).unwrap();
        let inv = free.j0_inv.unwrap();
        // Exact analytical maximum over unit directions d: d = (0, 1/√2, -1/√2) gives r×d = (0, 0.5/√2, 0.5/√2) + (-0.02√2, 0, 0).
        let c_want = 1.0 / m + (2.0 * 0.02 * 0.02 / jx + 0.5 * 0.5 / jy);
        assert!((c_got - c_want).abs() < 1e-12 * c_want, "got {c_got} vs want {c_want}");
        // Verify SO(3) invariance of max_rotational_compliance.
        let q = exp_so3([0.7, -1.1, 0.4]);
        let rq = apply(&q, &r);
        let inv_q = mul(&q, &mul(&inv, &transpose(&q)));
        assert!((max_rotational_compliance(r, &inv) - max_rotational_compliance(rq, &inv_q)).abs() < 1e-12);

        // 3. Fixed-pivot hinge about Z at origin, CoM at (0.5, 0, 0): zero mass division, exact r_piv_xy² / J_pivot_zz.
        let mut hinge = test_body([0.0, 0.0, 0.0], m, [0.5, 0.0, 0.0], j0);
        hinge.fixed_pivot = Some([0.0; 3]);
        hinge.all_trans_held = true;
        hinge.single_free_rot_axis = Some(2);
        let lever_from_com = [0.5, 0.0, 3.0]; // X_s = (1.0, 0.0, 3.0) => r_piv = (1.0, 0.0, 3.0), r_piv × e_z = (0, -1, 0)
        let c_hinge = hinge.point_contact_compliance(lever_from_com, false).unwrap();
        assert!((c_hinge - 1.0 / hinge.j_pivot[2][2]).abs() < 1e-14);
    }

    /// A redundant symmetry row must not mask a free translational axis in `has_free_translation`.
    #[test]
    fn has_free_translation_uses_constraint_rank() {
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let mut body = test_body([0.0; 3], 1.0, [0.0; 3], [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        body.prescribed = [Some(0.0), Some(0.0), None, None, None, None];
        body.sym_trans = vec![[s, s, 0.0]];
        assert!(body.has_free_translation(false), "Uz remains free when [1,1,0] symmetry is redundant with Ux=Uy=0");
        assert!(!body.has_free_translation(true), "all planar translations Ux, Uy are held");
    }

    /// Fixed-pivot bodies return the prescribed pivot velocity directly and reconstruct a
    /// configuration-consistent CoM velocity at any interpolated full-step spin.
    #[test]
    fn fixed_pivot_rp_and_com_velocities_stay_consistent_after_rotation() {
        let mut body = test_body([0.0; 3], 1.0, [1.0, 0.0, 0.0], [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        let v_piv = [0.0; 3];
        body.fixed_pivot = Some(v_piv);
        let q = exp_so3([0.0, 0.0, 0.1]);
        let w = [0.0, 0.0, 1.0];
        // Stale v_c_half from orientation Q = I combined with updated Q = exp(0.1 e_z).
        let mut st = RigidBodyState { q, v_c_half: [0.0, -1.0, 0.0], w_half: w, w_now: w, ..RigidBodyState::default() };
        assert_eq!(rp_velocity(&body, &st, true, false), v_piv);
        st.v_c_now = com_velocity_from_pivot(&body, &st, v_piv, w, true);
        let r_rp = apply(&q, &body.rp_lever);
        let check = [0, 1, 2].map(|k| st.v_c_now[k] + cross3(w, r_rp)[k]);
        assert!(dot3(check, check) < 1e-30, "pivot velocity drift: {check:?}");
    }
}
