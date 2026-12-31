//! The time loop: central differences with variable increments, kinematic constraints, the
//! energy account and output.
//!
//! One increment (Belytschko, Liu, Moran, Elkhodary 2014, Box 6.1, with Δt^n = ½(Δt^{n−½} +
//! Δt^{n+½})):
//! 1. u^n = u^{n−1} + Δt^{n−½} v^{n−½}; t^n = t^{n−1} + Δt^{n−½};
//! 2. internal forces f^n from u^n (stresses, hourglass stiffness) and v^{n−½} (hourglass and
//!    bulk viscosity), and the next increment Δt^{n+½} = scale · min_e Δt_e;
//! 3. the contact forces c^n at u^n ([`crate::contact`], with the stable increment Δt^{n+½});
//!    v^{n+½} = v^{n−½} + Δt^n M⁻¹(f_ext + c^n − f^n), and for rotational degrees of freedom in
//!    nonlinear geometry the body-frame Euler equations `J₀ Ω̇ = Rᵀ M − Ω × (J₀ Ω)` integrated by a
//!    two-stage explicit midpoint (RK2) step with `SO(3)` triad update `R ← exp(Δθ) R`
//!    (Belytschko, Liu, Moran & Elkhodary 2014, §6.2 and §9.4; Simo & Wong, *Int. J. Numer. Meth.
//!    Eng.* 31(1):19–52, 1991; Hairer, Lubich & Wanner, *Geometric Numerical Integration*, 2nd ed.,
//!    Springer 2006, §IV.8), then the constraints: prescribed degrees of
//!    freedom (including 2D `u_z = 0` and the axisymmetric `u_r = 0` symmetry-axis condition) take
//!    their velocity first; rigid walls then set the normal velocity of a node that would cross
//!    its wall so it lands on it, projecting the correction onto the node's free degrees of
//!    freedom so constrained nodes (such as axisymmetric `r = 0` nodes against an inclined conical
//!    wall) stay on their constraint without pushing through the wall (a kinematic contact
//!    condition: T. J. R. Hughes, R. L. Taylor, J. L. Sackman, A. Curnier, W. Kanoknukulchai,
//!    *A finite element method for a class of contact-impact problems*, CMAME 8(3):249–276,
//!    1976), with Coulomb friction as a tangential impulse at most μ times the normal one (the
//!    free tangential velocity stops, or loses μ Δv_n when it slides); and a symmetry plane not
//!    normal to an axis removes its nodes' velocity along its normal (from their free components:
//!    the lumped mass is the same on a node's three translations, so this is the mass-weighted
//!    projection onto the constraint). The change a constraint makes is the impulse of its
//!    reaction, r^n = M Δv / Δt^n;
//! 4. energies: the works of the internal, contact and external forces by the trapezoidal rule,
//!    W += ½ Δu · (f^{n−1} + f^n) (exactly the strain energy for a linear elastic material),
//!    the constraints' work Δt^n r^n · ½(v^{n−½} + v^{n+½}) (exactly the kinetic energy their
//!    impulses add or remove), and the kinetic energy of v^n = v^{n−½} + ½Δt^{n−½} a^n.
//!
//! The run starts from u = 0 and the initial velocities with the half increment
//! v^{½} = v^0 + ½Δt^{½} a^0.
//!
//! Loads that follow an amplitude ([`fieldcraft_model::amplitudes`]) act as a(tⁿ) times their
//! value in f_ext at tⁿ (their work by the same trapezoidal rule); a prescribed displacement U
//! that follows one moves at U (a(tⁿ⁺¹) − a(tⁿ)) / Δt^{n+½} over each increment, so its
//! displacement is U (a(tⁿ) − a(0)) at every tⁿ (to round-off), from rest at the start.

/// Increments between progress reports (each takes a lock).
const PROGRESS_EVERY: u64 = 64;

use fieldcraft_fem::dense::inverse3;
use fieldcraft_fem::rotation::{IDENTITY, Mat3, apply, mul, transpose};
use fieldcraft_model::{ExplicitDynamic, Model, OutputVariable, Procedure, Step};

use crate::contact::{Evaluation, Interface};
use crate::elements::{Motion, State, Workspace, internal_forces, update_rotational_triads};
use crate::result::{
    BeamFrame, ContactSummary, ControllingElement, Energies, ErodedElement, ExplicitResult, Frame, History, ReferencePointFrame,
    ReferencePointResult, ShellFrame,
};
use crate::rigid::{self, MeshForceSlice, StepClock};
use crate::system::{RotSymmetry, System};
use crate::{Error, Limits, Result};

/// How many elements the result names as controlling the time increment.
pub const CONTROLLING: usize = 10;

/// Relative energy balance error above which a run warns.
pub const BALANCE_TOLERANCE: f64 = 0.01;

/// Hourglass energy as a fraction of the largest internal energy of the run above which it warns
/// (the internal energy may fall back to zero, as in a rebound).
pub const HOURGLASS_TOLERANCE: f64 = 0.1;

/// Times this close to another, as a fraction of it, are the same time (the schedule's next
/// output, the step's end): what is left of summing time increments.
const SAME_TIME: f64 = 1e-12; // unit-factors: relative to the time compared with

/// Hourglass energy below this fraction of the run's largest energy is round-off.
const HOURGLASS_ROUND_OFF: f64 = 1e-9; // unit-factors: relative to the largest energy

/// Squared length of a rigid wall normal's free projection below which every component along the
/// wall normal is held by prescribed degrees of freedom.
const FREE_NORMAL_FLOOR: f64 = 1e-20;

/// The step named `name`, or the model's only explicit dynamic step (an implicit dynamic step
/// beside it is not a candidate: [`Procedure::is_dynamic`] covers both).
fn select_step<'m>(model: &'m Model, name: Option<&str>) -> Result<(&'m Step, &'m ExplicitDynamic)> {
    let step = model.select_step(name, |p| matches!(p, Procedure::ExplicitDynamic(_)), "explicit dynamic")?;
    match &step.procedure {
        Procedure::ExplicitDynamic(e) => Ok((step, e)),
        _ => Err(Error::Internal("an explicit dynamic step".into())),
    }
}

/// Times at a fixed interval: whether `t` has reached the next one.
struct Schedule {
    interval: f64,
    next: f64,
}

impl Schedule {
    fn due(&mut self, t: f64) -> bool {
        if t < self.next * (1.0 - SAME_TIME) {
            return false;
        }
        self.next = ((t / self.interval).floor() + 1.0) * self.interval;
        true
    }
}

/// What the run writes.
struct Output {
    displacement: bool,
    stress: bool,
    strain: bool,
    /// The equivalent plastic strain of inelastic elements, also kept with `stress`.
    plastic: bool,
}

/// Precomputed body-frame 3 × 3 rotary inertia tensor and its inverse for one rotational node.
#[derive(Debug, Clone, Copy)]
struct RotNode {
    node: usize,
    roff: usize,
    j0: Mat3,
    j0_inv: Mat3,
    /// A bound on the ratio of the largest to the smallest principal inertia: `‖J₀‖∞ ‖J₀⁻¹‖∞` (at least 1).
    anisotropy: f64,
}

/// The largest absolute row sum of a 3 × 3 matrix (its ∞-norm).
fn max_row_sum(m: &Mat3) -> f64 {
    m.iter().map(|row| row.iter().map(|c| c.abs()).sum::<f64>()).fold(0.0, f64::max)
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// The velocities the prescribed rotations of node `rn` take over the coming increment (`None`: free): a
/// constant prescribed rate, or a scaled one's value times its amplitude's `rates`.
fn held_rotation(sys: &System, rn: &RotNode, rates: &[f64]) -> [Option<f64>; 3] {
    [0, 1, 2].map(|k| {
        let dof = rn.roff + k;
        match sys.prescribed.get(dof).copied().flatten() {
            Some(rate) => Some(rate),
            None => sys.scaled_prescribed.iter().find(|&&(d, _, _)| d == dof).and_then(|&(_, slot, value)| rates.get(slot).map(|r| value * r)),
        }
    })
}

/// The increment bound of a spinning rotational node under nonlinear geometry. The explicit midpoint step of the
/// body-frame equations `J Ω̇ = M − Ω × J Ω` multiplies a transverse perturbation of the angular velocity by
/// √(1 + z⁴/4) per increment, z = ½ Δt ν (the gyroscopic term is not part of the elastic bounds): at
/// Δt ν ≤ 0.2 that is less than 1 + 2·10⁻⁵ per increment. ν is the frequency of the free rotation's nutation,
/// which is |Ω| for a symmetric body and up to |Ω| √((J₃ − J₁)(J₃ − J₂) / (J₁ J₂)) for an unequal one: it is
/// bounded here by |Ω| times the ratio of the largest to the smallest principal inertia (`anisotropy`). `crit` is
/// the elastic bound; a NaN stays NaN.
fn spin_limited(crit: f64, rot_inertias: &[RotNode], v: &[f64]) -> f64 {
    if crit.is_nan() {
        return crit;
    }
    let fastest = rot_inertias
        .iter()
        .map(|rn| {
            let w = [0, 1, 2].map(|k| v.get(rn.roff + k).copied().unwrap_or(0.0));
            (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt() * rn.anisotropy
        })
        .fold(0.0, f64::max);
    if fastest > 0.0 { crit.min(crate::rigid::SPIN_STEPS / fastest) } else { crit }
}

fn spatial_inertia(j0: &Mat3, triad: Option<&Mat3>, nonlinear: bool) -> Mat3 {
    if nonlinear && let Some(r) = triad { mul(r, &mul(j0, &transpose(r))) } else { *j0 }
}

/// Minimum magnitude of the normalized pivot (`n = 1`) or determinant (`n = 2`) in
/// [`solve_small_linear`], relative to the matrix's largest entry (squared for `det`).
const SMALL_LINEAR_TOL: f64 = 1e-12; // unit-factors: dimensionless normalized pivot/determinant tolerance

/// Solve an `n × n` (`n <= 3`) general linear system stored in the leading block of `a` and `b`,
/// normalized by the largest entry magnitude to avoid determinant underflow/overflow.
fn solve_small_linear(a: &Mat3, b: &[f64; 3], n: usize) -> Option<[f64; 3]> {
    let mut scale = 0.0_f64;
    for i in 0..n {
        for j in 0..n {
            let v = a[i][j].abs();
            if !v.is_finite() {
                return None;
            }
            scale = scale.max(v);
        }
    }
    if scale == 0.0 {
        return None;
    }
    let mut an = [[0.0; 3]; 3];
    let mut bn = [0.0; 3];
    for i in 0..n {
        bn[i] = b[i] / scale;
        if !bn[i].is_finite() {
            return None;
        }
        for j in 0..n {
            an[i][j] = a[i][j] / scale;
        }
    }
    match n {
        1 => (an[0][0].abs() > SMALL_LINEAR_TOL).then_some([bn[0] / an[0][0], 0.0, 0.0]),
        2 => {
            let det = an[0][0] * an[1][1] - an[0][1] * an[1][0];
            (det.abs() > SMALL_LINEAR_TOL && det.is_finite()).then_some([
                (an[1][1] * bn[0] - an[0][1] * bn[1]) / det,
                (-an[1][0] * bn[0] + an[0][0] * bn[1]) / det,
                0.0,
            ])
        }
        3 => inverse3(&an).map(|(inv, _)| apply(&inv, &bn)),
        _ => None,
    }
}

/// Solve an `n × n` (`n <= 3`) symmetric positive-definite system stored in the leading block of
/// `a` and `b`, normalized by its largest diagonal entry to avoid determinant underflow/overflow.
fn solve_small_spd(a: &Mat3, b: &[f64; 3], n: usize) -> Option<[f64; 3]> {
    let mut scale = 0.0_f64;
    for i in 0..n {
        let d = a[i][i];
        if !(d > 0.0 && d.is_finite()) {
            return None;
        }
        scale = scale.max(d);
    }
    let mut an = [[0.0; 3]; 3];
    let mut bn = [0.0; 3];
    for i in 0..n {
        bn[i] = b[i] / scale;
        if !bn[i].is_finite() {
            return None;
        }
        for j in 0..n {
            an[i][j] = a[i][j] / scale;
        }
    }
    match n {
        1 => Some([bn[0] / an[0][0], 0.0, 0.0]),
        2 => {
            let det = an[0][0] * an[1][1] - an[0][1] * an[1][0];
            (det > 0.0 && det.is_finite()).then_some([(an[1][1] * bn[0] - an[0][1] * bn[1]) / det, (-an[1][0] * bn[0] + an[0][0] * bn[1]) / det, 0.0])
        }
        3 => inverse3(&an).filter(|&(_, det)| det > 0.0 && det.is_finite()).map(|(inv, _)| apply(&inv, &bn)),
        _ => None,
    }
}

/// Project a rotational node's spatial angular velocity onto its symmetry constraints with respect
/// to the spatial inertia tensor `j_spatial`, leaving prescribed components (`plane.held`) intact.
fn project_rot_symmetry(plane: &RotSymmetry, v: &mut [f64], j_spatial: &Mat3) -> Result<()> {
    let mut free = [0usize; 3];
    let mut f = 0usize;
    for k in 0..3 {
        if !plane.held[k] {
            free[f] = k;
            f += 1;
        }
    }
    let m = plane.rows.len().min(3);
    if f == 0 || m == 0 {
        return Ok(());
    }
    let mut w = [0, 1, 2].map(|k| v.get(plane.roff + k).copied().unwrap_or(0.0));
    let mut c_f = [[0.0; 3]; 3];
    let mut rhs = [0.0; 3];
    for (a, row) in plane.rows.iter().take(m).enumerate() {
        rhs[a] = row[0] * w[0] + row[1] * w[1] + row[2] * w[2];
        for j in 0..f {
            c_f[a][j] = row[free[j]];
        }
    }
    // When the symmetry rows determine all free components directly (`m >= f`), solve `C_f Δw_f = C w`
    // directly without forming the inverse-inertia projection system.
    if m >= f {
        let mut a_mat = [[0.0; 3]; 3];
        let mut b_vec = [0.0; 3];
        if m == f {
            a_mat = c_f;
            b_vec = rhs;
        } else {
            for i in 0..f {
                b_vec[i] = (0..m).map(|a| c_f[a][i] * rhs[a]).sum();
                for j in 0..f {
                    a_mat[i][j] = (0..m).map(|a| c_f[a][i] * c_f[a][j]).sum();
                }
            }
        }
        let delta =
            solve_small_linear(&a_mat, &b_vec, f).ok_or_else(|| Error::Unstable("rotational symmetry constraint projection is singular".into()))?;
        for j in 0..f {
            w[free[j]] -= delta[j];
        }
        for k in 0..3 {
            if let Some(slot) = v.get_mut(plane.roff + k) {
                *slot = w[k];
            }
        }
        return Ok(());
    }
    let mut j_ff = [[0.0; 3]; 3];
    for i in 0..f {
        for j in 0..f {
            j_ff[i][j] = j_spatial[free[i]][free[j]];
        }
    }
    let mut v_a = [[0.0; 3]; 3];
    for a in 0..m {
        v_a[a] = solve_small_spd(&j_ff, &c_f[a], f).ok_or_else(|| Error::Unstable("rotational symmetry inertia tensor is singular".into()))?;
    }
    let mut s = [[0.0; 3]; 3];
    for a in 0..m {
        for b in 0..m {
            s[a][b] = (0..f).map(|j| c_f[a][j] * v_a[b][j]).sum();
        }
    }
    let lam = solve_small_spd(&s, &rhs, m).ok_or_else(|| Error::Unstable("rotational symmetry constraint projection is singular".into()))?;
    for j in 0..f {
        let delta: f64 = (0..m).map(|a| lam[a] * v_a[a][j]).sum();
        w[free[j]] -= delta;
    }
    for k in 0..3 {
        if let Some(slot) = v.get_mut(plane.roff + k) {
            *slot = w[k];
        }
    }
    Ok(())
}

/// Moves the free components of a node's spatial angular velocity `w` as the reaction of its held ones does:
/// an impulse on the held axes only (`held`: their prescribed velocities) gives them the velocities `held`, and
/// accelerates the free axes through the products of the spatial inverse inertia `inv = R J₀⁻¹ Rᵀ`. So
/// `Θ_HH x = w*_H − w_H` and `w_F += Θ_FH x`, with `H` the held axes. With no product of inertia between a
/// free and a held axis `Θ_FH = 0` and nothing moves: a moment about a held axis then only loads its reaction.
/// The held components themselves are left to the caller to set.
fn hold_components(inv: &Mat3, held: &[Option<f64>; 3], w: &mut [f64; 3]) {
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
    let mut a = [[0.0; 3]; 3];
    let mut b = [0.0; 3];
    for i in 0..h {
        b[i] = held[axes[i]].unwrap_or(0.0) - w[axes[i]];
        for j in 0..h {
            a[i][j] = inv[axes[i]][axes[j]];
        }
    }
    let Some(x) = solve_small_spd(&a, &b, h) else { return };
    for k in 0..3 {
        if held[k].is_none() {
            w[k] += (0..h).map(|j| inv[k][axes[j]] * x[j]).sum::<f64>();
        }
    }
}

/// A rotational node with some of its rotations prescribed and the others free: the constraint's reaction moment
/// (on the held axes only) accelerates the free axes through the products of inertia ([`hold_components`]). The
/// held components are overwritten with their prescribed values after this, by [`constrain`].
fn project_held_rotations(sys: &System, v: &mut [f64], rates: &[f64], rot_inertias: &[RotNode], triads: &[Mat3]) {
    for rn in rot_inertias {
        let held = held_rotation(sys, rn, rates);
        if held.iter().all(Option::is_none) {
            continue;
        }
        let r = if sys.nonlinear { triads.get(rn.node).copied().unwrap_or(IDENTITY) } else { IDENTITY };
        let inv = mul(&r, &mul(&rn.j0_inv, &transpose(&r)));
        let mut w = [0, 1, 2].map(|k| v.get(rn.roff + k).copied().unwrap_or(0.0));
        hold_components(&inv, &held, &mut w);
        for k in 0..3 {
            if held[k].is_none()
                && let Some(slot) = v.get_mut(rn.roff + k)
            {
                *slot = w[k];
            }
        }
    }
}

/// Rotational quadratic form `Σ_I ω_Iᵀ J_I(t) ω_I` (twice the rotational kinetic energy).
fn rot_kinetic_quad(rot_inertias: &[RotNode], triads: &[Mat3], nonlinear: bool, v: &[f64]) -> f64 {
    let mut sum = 0.0;
    for rn in rot_inertias {
        let w = [0, 1, 2].map(|k| v.get(rn.roff + k).copied().unwrap_or(0.0));
        let om = if nonlinear {
            let r = triads.get(rn.node).copied().unwrap_or(IDENTITY);
            apply(&transpose(&r), &w)
        } else {
            w
        };
        let j_om = apply(&rn.j0, &om);
        sum += om[0] * j_om[0] + om[1] * j_om[1] + om[2] * j_om[2];
    }
    sum
}

/// Velocity constraints over an increment of length `dt` (prescribed degrees of freedom first —
/// including 2D `u_z = 0` and the axisymmetric `u_r = 0` axis condition — then rigid walls
/// projected onto each node's free degrees of freedom when dt > 0, then inclined translational and
/// rotational symmetry planes); returns the kinetic energy the walls' friction took (`mass` per
/// degree of freedom; `rates` each amplitude's mean rate over the increment,
/// [`System::amplitude_rates`]).
#[allow(clippy::too_many_arguments)]
fn constrain(sys: &System, u: &[f64], v: &mut [f64], dt: f64, mass: &[f64], rates: &[f64], rot_inertias: &[RotNode], triads: &[Mat3]) -> Result<f64> {
    project_held_rotations(sys, v, rates, rot_inertias, triads);
    for (c, p) in v.iter_mut().zip(&sys.prescribed) {
        if let Some(p) = p {
            *c = *p;
        }
    }
    for &(dof, k, value) in &sys.scaled_prescribed {
        if let (Some(c), Some(rate)) = (v.get_mut(dof), rates.get(k)) {
            *c = value * rate;
        }
    }
    let mut dissipated = 0.0;
    if dt > 0.0 && !sys.walls.is_empty() {
        let is_held = |dof: usize| {
            sys.prescribed.get(dof).is_some_and(Option::is_some)
                || (!sys.scaled_prescribed.is_empty() && sys.scaled_prescribed.iter().any(|&(d, _, _)| d == dof))
        };
        for w in &sys.walls {
            for &node in &w.nodes {
                let x = sys.xyz.get(node).copied().unwrap_or_default();
                let off = sys.trans_offset(node);
                let at = |k: usize| off + k;
                let gap: f64 = (0..3).map(|k| (x[k] + u.get(at(k)).copied().unwrap_or(0.0) - w.point[k]) * w.normal[k]).sum();
                let normal: f64 = (0..3).map(|k| v.get(at(k)).copied().unwrap_or(0.0) * w.normal[k]).sum();
                if gap + dt * normal < 0.0 {
                    let held = [0, 1, 2].map(|k| is_held(at(k)));
                    let n_free = [0, 1, 2].map(|k| if held[k] { 0.0 } else { w.normal[k] });
                    let denom: f64 = n_free.iter().map(|c| c * c).sum();
                    if denom <= FREE_NORMAL_FLOOR {
                        continue;
                    }
                    let impulse = (-gap / dt - normal) / denom;
                    for k in 0..3 {
                        if !held[k]
                            && let Some(c) = v.get_mut(at(k))
                        {
                            *c += impulse * n_free[k];
                        }
                    }
                    if !w.friction.is_frictionless() {
                        dissipated += wall_friction(v, off, w, &held, &n_free, denom, impulse, mass.get(at(0)).copied().unwrap_or(0.0));
                    }
                }
            }
        }
    }
    for row in &sys.planes {
        row.project(v);
    }
    for rp in &sys.rot_planes {
        let j0 = rot_inertias.binary_search_by_key(&rp.node, |rn| rn.node).ok().and_then(|i| rot_inertias.get(i)).map_or(IDENTITY, |rn| rn.j0);
        let j_sp = spatial_inertia(&j0, triads.get(rp.node), sys.nonlinear);
        project_rot_symmetry(rp, v, &j_sp)?;
    }
    Ok(dissipated)
}

/// Coulomb friction of a node (whose translations start at `offset`) stopped by the wall `w` with
/// normal impulse per unit mass `impulse`: its free tangential velocity (orthogonal to the wall
/// normal with `held` components kept fixed) changes by at most μ · impulse (stick when that stops
/// it); returns the kinetic energy taken, ½ m (|v_t|² − |v_t′|²).
#[allow(clippy::too_many_arguments)]
fn wall_friction(
    v: &mut [f64],
    offset: usize,
    w: &crate::system::Wall,
    held: &[bool; 3],
    n_free: &[f64; 3],
    denom: f64,
    impulse: f64,
    mass: f64,
) -> f64 {
    let at = |k: usize| offset + k;
    let vel = [0, 1, 2].map(|k| if held[k] { 0.0 } else { v.get(at(k)).copied().unwrap_or(0.0) });
    let vn = (0..3).map(|k| vel[k] * n_free[k]).sum::<f64>() / denom;
    let tangential = [0, 1, 2].map(|k| vel[k] - vn * n_free[k]);
    let slide = tangential.iter().map(|c| c * c).sum::<f64>().sqrt();
    if slide == 0.0 {
        return 0.0;
    }
    let cap = w.friction.coefficient(slide) * impulse;
    let keep = if slide <= cap { 0.0 } else { 1.0 - cap / slide };
    for k in 0..3 {
        if !held[k]
            && let Some(c) = v.get_mut(at(k))
        {
            *c = vn * n_free[k] + keep * tangential[k];
        }
    }
    0.5 * mass * slide * slide * (1.0 - keep * keep)
}

/// v_out = v_in + dt M⁻¹ (f_ext + f_contact − f_int), f_ext = `external`.
///
/// For rotational nodes (`rot_inertias`), solves the 3 × 3 rotational equations of motion in body
/// coordinates (`J₀ Ω̇ = Rᵀ M − Ω × (J₀ Ω)`) via a two-stage explicit midpoint (RK2) step when
/// `nonlinear` (Belytschko, Liu, Moran & Elkhodary 2014, §6.2 and §9.4; Simo & Wong, *Int. J.
/// Numer. Meth. Eng.* 31(1):19–52, 1991; Hairer, Lubich & Wanner, *Geometric Numerical
/// Integration*, 2nd ed., Springer 2006, §IV.8), or constant `J₀ ω̇ = M` for small displacements. `held` lists,
/// per rotational node, the velocities of its prescribed rotations (empty: none): the midpoint stage keeps them.
#[allow(clippy::too_many_arguments)]
fn accelerate(
    external: &[f64],
    ws: &Workspace,
    mass: &[f64],
    v_in: &[f64],
    dt: f64,
    rot_inertias: &[RotNode],
    triads: &[Mat3],
    nonlinear: bool,
    held: &[[Option<f64>; 3]],
    v_out: &mut [f64],
) {
    let internal = ws.stress_force.iter().zip(&ws.hourglass_force).zip(&ws.viscous_force);
    for ((((out, v), m), e), ((s, h), q)) in v_out.iter_mut().zip(v_in).zip(mass).zip(external).zip(internal) {
        *out = v + dt * ((e - (s + h + q)) / m);
    }
    // Contact adds its forces (a separate pass, so a model without contact runs the same sums).
    if !ws.contact_force.is_empty() {
        for ((out, m), c) in v_out.iter_mut().zip(mass).zip(&ws.contact_force) {
            *out += dt * (c / m);
        }
    }
    for (index, rn) in rot_inertias.iter().enumerate() {
        let hold = held.get(index).copied().unwrap_or([None; 3]);
        let m_net = [0, 1, 2].map(|k| {
            let d = rn.roff + k;
            let ext = external.get(d).copied().unwrap_or(0.0);
            let con = ws.contact_force.get(d).copied().unwrap_or(0.0);
            let s = ws.stress_force.get(d).copied().unwrap_or(0.0);
            let h = ws.hourglass_force.get(d).copied().unwrap_or(0.0);
            let q = ws.viscous_force.get(d).copied().unwrap_or(0.0);
            ext + con - (s + h + q)
        });
        let w_in = [0, 1, 2].map(|k| v_in.get(rn.roff + k).copied().unwrap_or(0.0));
        let w_out = if nonlinear {
            let r = triads.get(rn.node).copied().unwrap_or(IDENTITY);
            let rt = transpose(&r);
            let om0 = apply(&rt, &w_in);
            let mb = apply(&rt, &m_net);
            let rhs = |om: [f64; 3]| {
                let gyro = cross3(om, apply(&rn.j0, &om));
                [mb[0] - gyro[0], mb[1] - gyro[1], mb[2] - gyro[2]]
            };
            let a0 = apply(&rn.j0_inv, &rhs(om0));
            let mut om_mid = [0, 1, 2].map(|k| om0[k] + 0.5 * dt * a0[k]);
            if hold.iter().any(Option::is_some) {
                // The prescribed spatial components go linearly from their velocity to the prescribed one, and
                // the free ones move with the reaction that holds them: the midpoint stage carries both, so a
                // moment about a held axis cannot spin it up and kick the free ones through the gyroscopic term.
                let mid = [0, 1, 2].map(|k| hold[k].map(|target| w_in[k] + 0.5 * (target - w_in[k])));
                let mut w_mid = apply(&r, &om_mid);
                hold_components(&mul(&r, &mul(&rn.j0_inv, &rt)), &mid, &mut w_mid);
                for k in 0..3 {
                    if let Some(target) = mid[k] {
                        w_mid[k] = target;
                    }
                }
                om_mid = apply(&rt, &w_mid);
            }
            let a1 = apply(&rn.j0_inv, &rhs(om_mid));
            let om1 = [0, 1, 2].map(|k| om0[k] + dt * a1[k]);
            apply(&r, &om1)
        } else {
            let alpha = apply(&rn.j0_inv, &m_net);
            [0, 1, 2].map(|k| w_in[k] + dt * alpha[k])
        };
        for k in 0..3 {
            if let Some(slot) = v_out.get_mut(rn.roff + k) {
                *slot = w_out[k];
            }
        }
    }
}

/// The contacts' forces at `u` (with the increment `du` over `dt_prev` that led there, and the
/// stable increment `dt`) into `ws.contact_force`, and what each found.
#[allow(clippy::too_many_arguments)]
fn contact_forces(
    contacts: &mut [Interface],
    sys: &System,
    u: &[f64],
    du: &[f64],
    dt_prev: f64,
    dt: f64,
    state: &State,
    ws: &mut Workspace,
) -> Result<Vec<Evaluation>> {
    ws.contact_force.fill(0.0);
    contacts.iter_mut().map(|c| c.forces(&sys.xyz, &sys.node_offset, u, du, dt_prev, dt, state, &mut ws.contact_force)).collect()
}

/// A contact's record over the run.
fn track(summary: &mut ContactSummary, e: &Evaluation, t: f64) {
    if e.active > 0 {
        summary.first_contact.get_or_insert(t);
        summary.last_contact = Some(t);
    }
    if e.normal_force > summary.peak_force {
        summary.peak_force = e.normal_force;
        summary.peak_time = t;
    }
    summary.max_penetration = summary.max_penetration.max(e.penetration);
    summary.friction += e.dissipation;
}

/// The constraint reactions M (v_constrained − v_free) / Δt, into `r`.
#[allow(clippy::too_many_arguments)]
fn impulses(mass: &[f64], free: &[f64], constrained: &[f64], dt: f64, rot_inertias: &[RotNode], triads: &[Mat3], nonlinear: bool, r: &mut [f64]) {
    for (r, (m, (f, c))) in r.iter_mut().zip(mass.iter().zip(free.iter().zip(constrained))) {
        *r = if c == f { 0.0 } else { m * (c - f) / dt };
    }
    for rn in rot_inertias {
        let dw = [0, 1, 2].map(|k| constrained.get(rn.roff + k).copied().unwrap_or(0.0) - free.get(rn.roff + k).copied().unwrap_or(0.0));
        if dw == [0.0; 3] {
            for k in 0..3 {
                if let Some(slot) = r.get_mut(rn.roff + k) {
                    *slot = 0.0;
                }
            }
        } else {
            let imp = if nonlinear {
                let tri = triads.get(rn.node).copied().unwrap_or(IDENTITY);
                apply(&tri, &apply(&rn.j0, &apply(&transpose(&tri), &dw)))
            } else {
                apply(&rn.j0, &dw)
            };
            for k in 0..3 {
                if let Some(slot) = r.get_mut(rn.roff + k) {
                    *slot = imp[k] / dt;
                }
            }
        }
    }
}

fn per_node_trans(sys: &System, x: &[f64]) -> Vec<[f64; 3]> {
    (0..sys.labels.len())
        .map(|node| {
            let off = sys.trans_offset(node);
            [0, 1, 2].map(|k| x.get(off + k).copied().unwrap_or(0.0))
        })
        .collect()
}

fn node_rotation(sys: &System, node: usize, state: &State, u: &[f64]) -> [f64; 3] {
    if !sys.has_rotations.get(node).copied().unwrap_or(false) {
        return [0.0; 3];
    }
    if sys.nonlinear {
        state.triads.get(node).map(fieldcraft_fem::rotation::log_so3).unwrap_or_default()
    } else {
        let off = sys.rot_offset(node).unwrap_or(0);
        [0, 1, 2].map(|k| u.get(off + k).copied().unwrap_or(0.0))
    }
}

fn node_angular_velocity(sys: &System, node: usize, v: &[f64]) -> [f64; 3] {
    match sys.rot_offset(node) {
        Some(off) => [0, 1, 2].map(|k| v.get(off + k).copied().unwrap_or(0.0)),
        None => [0.0; 3],
    }
}

/// Solve an explicit dynamic step: the step named `step`, or the model's only one.
pub fn solve_explicit(model: &Model, step: Option<&str>, limits: &Limits) -> Result<ExplicitResult> {
    let resolved = model.resolve()?;
    let (step, settings) = select_step(model, step)?;
    let mut sys = System::new(model, &resolved, step, settings, limits)?;
    let end = settings.end_time;
    let scale = settings.dt_scale;
    let bulk = settings.bulk_viscosity;
    let max_increments = settings.max_increments.min(limits.max_increments);
    let mut warnings = sys.warnings.clone();

    // The controlling elements: the smallest critical increments at rest (excluding wholly rigid elements).
    let mut critical: Vec<ControllingElement> = sys
        .hexes
        .iter()
        .filter(|h| !h.rigid)
        .map(|h| (h.label, h.length, h.material, h.mass_factor, None))
        .chain(sys.tets.iter().filter(|t| !t.rigid).map(|t| (t.label, t.length, t.material, t.mass_factor, None)))
        .chain(sys.quads.iter().filter(|q| !q.rigid).map(|q| (q.label, q.length, q.material, q.mass_factor, Some(q.theory))))
        .chain(sys.tris.iter().filter(|t| !t.rigid).map(|t| (t.label, t.length, t.material, t.mass_factor, Some(t.theory))))
        .chain(sys.rods.iter().filter(|r| !r.rigid).map(|r| (r.label, r.length, r.material, 1.0, None)))
        .map(|(label, length, m, f, theory)| {
            let c = sys.materials.get(m).map_or(f64::INFINITY, |mat| match theory {
                Some(t) => mat.plane_wave_speed(t),
                None => mat.wave_speed,
            });
            ControllingElement {
                label,
                // Mass scaling slows the element's waves by √f.
                increment: length * f.sqrt() / c,
            }
        })
        .chain(
            sys.beams.iter().filter(|b| !b.rigid).map(|b| ControllingElement {
                label: b.label,
                increment: crate::discrete::damped_increment(b.omega2 + b.link_omega2, b.link_damping),
            }),
        )
        .chain(sys.shells.iter().filter(|s| !s.rigid).map(|s| ControllingElement { label: s.label, increment: s.with_links(2.0 / s.omega2.sqrt()) }))
        .collect();
    critical.sort_by(|a, b| a.increment.total_cmp(&b.increment).then(a.label.cmp(&b.label)));
    critical.truncate(CONTROLLING);
    let n = sys.dofs();
    let mut mass = sys.dof_mass();
    let mut is_slave_dof = vec![false; n];
    for node in 0..sys.labels.len() {
        let Some((_, rot_coupled)) = sys.rigid.slave_body(node) else { continue };
        let off = sys.trans_offset(node);
        for k in 0..3 {
            if let Some(flag) = is_slave_dof.get_mut(off + k) {
                *flag = true;
            }
        }
        if rot_coupled && let Some(roff) = sys.rot_offset(node) {
            for k in 0..3 {
                if let Some(flag) = is_slave_dof.get_mut(roff + k) {
                    *flag = true;
                }
            }
        }
    }
    for d in 0..n {
        if is_slave_dof[d] {
            // Keep slave DOF mass finite and positive in the scratch vector so free-node passes never divide by zero.
            if !(mass[d] > 0.0 && mass[d].is_finite()) {
                mass[d] = 1.0;
            }
            continue;
        }
        if !(mass[d] > 0.0 && mass[d].is_finite()) {
            let (label, dir) = match sys.layout.locate(d) {
                Some((node, kind)) => (sys.labels.get(node).copied().unwrap_or(0), kind.number().unwrap_or(1)),
                None => (0, 1),
            };
            return Err(Error::Invalid(format!(
                "node {label} has no mass in direction {dir}; explicit dynamics needs a mass at every node (give the nodes only springs or dashpots use a point mass)"
            )));
        }
    }
    let mut rot_inertias: Vec<RotNode> = Vec::new();
    if !sys.rotary_inertia.is_empty() {
        for node in 0..sys.labels.len() {
            if sys.rigid.is_slave_rot(node) {
                continue;
            }
            let Some(roff) = sys.rot_offset(node) else { continue };
            let j0 = sys.node_rotary_inertia(node).ok_or_else(|| Error::Internal(format!("rotary inertia at node {node}")))?;
            let minor2 = j0[0][0] * j0[1][1] - j0[0][1] * j0[0][1];
            let Some((j0_inv, det)) = inverse3(&j0).filter(|&(_, d)| j0[0][0] > 0.0 && minor2 > 0.0 && d > 0.0 && d.is_finite()) else {
                let label = sys.labels.get(node).copied().unwrap_or(0);
                return Err(Error::Invalid(format!(
                    "node {label} has no positive-definite rotary inertia; explicit dynamics needs rotary inertia at every rotational node"
                )));
            };
            let _ = det;
            let anisotropy = (max_row_sum(&j0) * max_row_sum(&j0_inv)).max(1.0);
            rot_inertias.push(RotNode { node, roff, j0, j0_inv, anisotropy });
        }
    }
    let ke_mass: Vec<f64> = {
        let mut m = mass.clone();
        for (slot, &slave) in m.iter_mut().zip(&is_slave_dof) {
            if slave {
                *slot = 0.0;
            }
        }
        for rn in &rot_inertias {
            for k in 0..3 {
                if let Some(slot) = m.get_mut(rn.roff + k) {
                    *slot = 0.0;
                }
            }
        }
        m
    };
    // Springs and dashpots have their own stable increment on the lumped mass.
    let elements_smallest = critical.first().map(|c| c.increment);
    if let Some((l, name)) = &sys.discrete_increment
        && elements_smallest.is_none_or(|e| *l < e)
    {
        warnings.push(format!("spring or dashpot `{name}` limits the time increment to {l:.3e} (before the scale factor)"));
    }
    let rigid_dt_cap = if !sys.rigid.is_empty() && elements_smallest.is_none() && sys.discrete_increment.is_none() {
        rigid::pure_rigid_fallback_increment(end, settings.output_interval(), settings.history_interval())
    } else {
        f64::INFINITY
    };
    let smallest = elements_smallest
        .into_iter()
        .chain(sys.discrete_increment.as_ref().map(|l| l.0))
        .chain(rigid_dt_cap.is_finite().then_some(rigid_dt_cap))
        .reduce(f64::min)
        .filter(|d| *d > 0.0 && d.is_finite())
        .ok_or_else(|| Error::Invalid("no element has a finite, positive critical time increment (check the material constants)".into()))?;
    let estimate = end / (scale * smallest);
    if estimate > max_increments as f64 {
        let first = critical.first().map_or(0, |c| c.label);
        return Err(Error::Limit(format!(
            "the step needs about {estimate:.3e} increments of {:.3e} (element {first} controls it), more than the cap of {max_increments}",
            scale * smallest
        )));
    }

    // Output sizes: the inelastic fields only with a material that flows.
    let inelastic = sys.materials.iter().any(|m| m.j2.as_ref().is_some_and(|j| j.flow.is_some()));
    let output = Output {
        displacement: step.output.contains(&OutputVariable::Displacement),
        stress: step.output.contains(&OutputVariable::Stress),
        strain: step.output.contains(&OutputVariable::Strain),
        plastic: step.output.contains(&OutputVariable::Stress) || step.output.contains(&OutputVariable::PlasticStrain),
    };
    let (nodes, elements) = (sys.labels.len(), sys.elements.len());
    let frames = (end / settings.output_interval()).ceil() + 2.0;
    let samples = (end / settings.history_interval()).ceil() + 2.0;
    // A frame also keeps the rotation and angular velocity of every node (with rotational nodes, when displacements are
    // output) and, for each beam, its label and its two end axes and end forces (3 × 3 × 2 + 2 × 6 numbers); a history
    // sample the constraint moment and its history nodes' rotation and angular velocity. None of it without beams. With stress
    // output a frame also keeps, for each shell, its label, its axes and, at each node, its 8 section forces and 3 × 6 stresses
    // (10 numbers and 26 more per node).
    let has_mesh_rot = sys.has_rotations.iter().any(|&r| r);
    let has_moment_hist = !rot_inertias.is_empty() || !sys.rigid.is_empty();
    let per_frame = (if output.displacement { 6 * nodes } else { 0 })
        + (if output.displacement && has_mesh_rot { 6 * nodes } else { 0 })
        + 31 * sys.beams.len()
        + (if output.stress { sys.shells.iter().map(|s| 10 + 26 * s.node_count).sum::<usize>() } else { 0 })
        + 6 * elements * (usize::from(output.stress) + usize::from(output.strain))
        + elements * usize::from(output.plastic && inelastic)
        + 18 * sys.rigid.bodies.len();
    let per_sample = 16
        + 6 * sys.history_nodes.len()
        + if has_moment_hist { 3 } else { 0 }
        + if has_mesh_rot { 6 * sys.history_nodes.len() } else { 0 }
        + 18 * sys.rigid.bodies.len();
    let values = frames * per_frame as f64 + samples * per_sample as f64;
    if values > limits.max_output_values as f64 {
        return Err(Error::Limit(format!(
            "the output would hold {values:.3e} numbers; the limit is {} (lengthen the output or history interval, or request less output)",
            limits.max_output_values
        )));
    }

    // Point masses count with their mean over the three translational directions (plus coupled RP point masses).
    let point_mass: f64 = (0..sys.labels.len())
        .map(|node| {
            let off = sys.trans_offset(node);
            (0..3).map(|k| sys.discrete.mass.get(off + k).copied().unwrap_or(0.0)).sum::<f64>() / 3.0
        })
        .sum();
    let rp_point_mass: f64 = sys.rigid.bodies.iter().map(|b| b.rp_point_mass).sum();
    let total_mass: f64 = sys.mass.iter().sum::<f64>() + point_mass + rp_point_mass;
    let mut ws = Workspace::new(&sys);
    let mut previous = Workspace::new(&sys);
    let mut contacts = std::mem::take(&mut sys.contacts);
    crate::contact::prepare_penalties(&mut contacts, &sys.rigid, &mass, &sys.node_offset, sys.planar)?;
    let mut summaries: Vec<ContactSummary> =
        contacts.iter().map(|c| ContactSummary { name: c.name.clone(), adjusted: c.adjusted.clone(), ..ContactSummary::default() }).collect();
    let mut state = State::new(&sys);
    let mut eroded: Vec<ErodedElement> = Vec::new();
    let mut u = vec![0.0; n];
    let mut du = vec![0.0; n];
    // The initial angular velocity already satisfies the rotational symmetry rows (the prescribed components kept): a
    // prescribed rate about one axis of a plane's tangent drags the other.
    let mut v0 = sys.initial_velocity.clone();
    for rp in &sys.rot_planes {
        let j0 = rot_inertias.binary_search_by_key(&rp.node, |rn| rn.node).ok().and_then(|i| rot_inertias.get(i)).map_or(IDENTITY, |rn| rn.j0);
        project_rot_symmetry(rp, &mut v0, &j0)?;
    }
    if !sys.rigid.is_empty() {
        state.rigid = rigid::init_bodies(&sys.rigid, &sys.node_offset, &sys.has_rotations, &mut v0, &sys.amplitudes, sys.nonlinear, sys.planar)?;
    }
    let (rigid_ke0, rigid_added_ke0) = rigid::kinetic_energy(&sys.rigid, &state.rigid, sys.nonlinear);
    let initial_kinetic = 0.5
        * (v0.iter().zip(&ke_mass).map(|(v, m)| m * v * v).sum::<f64>() + rot_kinetic_quad(&rot_inertias, &state.triads, sys.nonlinear, &v0))
        + rigid_ke0;

    // The kinetic energy of the mass that mass scaling added, translational and rotational, at the velocities `v`.
    let added_kinetic = |v: &[f64], triads: &[Mat3]| -> f64 {
        let mut added = 0.0;
        for (node, m) in sys.added_mass.iter().enumerate() {
            let off = sys.trans_offset(node);
            let v2: f64 = (0..3).map(|k| v.get(off + k).copied().unwrap_or(0.0).powi(2)).sum();
            added += m * v2;
        }
        for rn in &rot_inertias {
            if let Some(j_add) = sys.added_rot_inertia.get(rn.node) {
                let w = [0, 1, 2].map(|k| v.get(rn.roff + k).copied().unwrap_or(0.0));
                let om = if sys.nonlinear {
                    let r = triads.get(rn.node).copied().unwrap_or(IDENTITY);
                    apply(&transpose(&r), &w)
                } else {
                    w
                };
                let j_om = apply(j_add, &om);
                added += om[0] * j_om[0] + om[1] * j_om[1] + om[2] * j_om[2];
            }
        }
        0.5 * added
    };

    // Start: forces at rest with the initial velocities, then the half increment.
    let start = Motion { u: &u, du: &du, v: &v0, dt: 0.0, time: 0.0, bulk: &bulk };
    let crit = internal_forces(&sys, &start, &mut state, &mut ws)?.min(rigid_dt_cap);
    let crit = if sys.nonlinear { rigid::spin_limit(spin_limited(crit, &rot_inertias, &v0), &sys.rigid, &state.rigid) } else { crit };
    let mut dt_half = (scale * crit).min(end);
    let initial_increment = dt_half;
    let mut found = contact_forces(&mut contacts, &sys, &u, &du, 0.0, scale * crit, &state, &mut ws)?;
    for (summary, e) in summaries.iter_mut().zip(&found) {
        track(summary, e, 0.0);
    }
    // The external force at the current and the last time: they differ only when loads follow
    // amplitudes; `rates` are the amplitudes' rates over the coming increment.
    let timed = !sys.scaled_external.is_empty();
    let rp_timed = sys.rigid.bodies.iter().any(|b| !b.rp_scaled_external.is_empty());
    let mut force = sys.external.clone();
    sys.applied_force(0.0, &mut force);
    let mut force_before = force.clone();
    let mut rp_force: Vec<[f64; 6]> = sys.rigid.bodies.iter().map(|b| b.applied_rp_force(0.0, &sys.amplitudes)).collect();
    let mut rp_force_before = rp_force.clone();
    let mut rates = Vec::with_capacity(sys.amplitudes.len());
    sys.amplitude_rates(0.0, dt_half, 0.0, &mut rates);
    // The prescribed rotations of the rotational nodes, for the midpoint stages (empty when none is prescribed).
    let holds_rotation = rot_inertias.iter().any(|rn| held_rotation(&sys, rn, &rates).iter().any(Option::is_some));
    let mut held: Vec<[Option<f64>; 3]> = Vec::new();
    if holds_rotation {
        held.extend(rot_inertias.iter().map(|rn| held_rotation(&sys, rn, &rates)));
    }
    let mut v_half = vec![0.0; n];
    accelerate(&force, &ws, &mass, &v0, 0.5 * dt_half, &rot_inertias, &state.triads, sys.nonlinear, &held, &mut v_half);
    if !sys.rigid.is_empty() {
        for ((out, inp), &slave) in v_half.iter_mut().zip(&v0).zip(&is_slave_dof) {
            if slave {
                *out = *inp;
            }
        }
    }
    let mut free = v_half.clone();
    let wall_friction = constrain(&sys, &u, &mut v_half, dt_half, &mass, &rates, &rot_inertias, &state.triads)?;
    let mut reaction = vec![0.0; n];
    impulses(&mass, &free, &v_half, 0.5 * dt_half, &rot_inertias, &state.triads, sys.nonlinear, &mut reaction);
    for (r, &slave) in reaction.iter_mut().zip(&is_slave_dof) {
        if slave {
            *r = 0.0;
        }
    }
    let mut rigid_constraint_work0 = 0.0;
    if !sys.rigid.is_empty() {
        let mesh_forces = MeshForceSlice {
            node_offset: &sys.node_offset,
            has_rotations: &sys.has_rotations,
            external: &force,
            stress: &ws.stress_force,
            hourglass: &ws.hourglass_force,
            viscous: &ws.viscous_force,
            contact: &ws.contact_force,
        };
        let clock0 = StepClock {
            dt_n: 0.5 * dt_half,
            dt_next: dt_half,
            t_now: 0.0,
            amplitudes: &sys.amplitudes,
            rates: &rates,
            nonlinear: sys.nonlinear,
            planar: sys.planar,
        };
        for (bi, body) in sys.rigid.bodies.iter().enumerate() {
            let st = state.rigid.get_mut(bi).ok_or_else(|| Error::Internal("rigid body state".into()))?;
            let rp_ext = rp_force.get(bi).copied().ok_or_else(|| Error::Internal("rigid body external force".into()))?;
            let rp_sp = ws.rigid_stress_force.get(bi).copied().ok_or_else(|| Error::Internal("rigid body stress force".into()))?;
            let rp_vi = ws.rigid_viscous_force.get(bi).copied().ok_or_else(|| Error::Internal("rigid body viscous force".into()))?;
            let (f_tot, m_c_tot) = rigid::reduce_forces(body, st, sys.nonlinear, &rp_ext, &rp_sp, &rp_vi, &mesh_forces)?;
            let out = rigid::step_velocities(body, st, f_tot, m_c_tot, &clock0)?;
            st.v_c_half = out.v_c_new;
            st.w_half = out.w_new;
            st.reaction = out.reaction;
            rigid_constraint_work0 += out.constraint_work;
        }
        rigid::project_slave_velocities(&sys.rigid, &state.rigid, &sys.node_offset, &sys.has_rotations, sys.nonlinear, &mut v_half)?;
    }
    // The constraints' work is that of their impulses on the mean of the velocities before
    // and after the increment, Δt r · ½(v^{n−½} + v^{n+½}): exact for the kinetic energy a
    // kinematic constraint removes or adds (a node stopped by a wall loses ½ m v²).
    let impulse_work = |r: &[f64], before: &[f64], after: &[f64], dt: f64| -> f64 {
        dt * r.iter().zip(before.iter().zip(after)).map(|(r, (a, b))| r * 0.5 * (a + b)).sum::<f64>()
    };
    let mut energy = Energies {
        kinetic: initial_kinetic,
        constraint: impulse_work(&reaction, &v0, &v_half, 0.5 * dt_half) + rigid_constraint_work0,
        friction: wall_friction,
        added_kinetic: if sys.added_mass.is_empty() && rigid_added_ke0 == 0.0 { 0.0 } else { added_kinetic(&v0, &state.triads) + rigid_added_ke0 },
        ..Energies::default()
    };

    let mut history = History { nodes: sys.history_nodes.iter().filter_map(|i| sys.labels.get(*i).copied()).collect(), ..History::default() };
    let mut out_frames = Vec::new();
    let rp_frames = |state: &State| -> Vec<ReferencePointFrame> {
        sys.rigid
            .bodies
            .iter()
            .zip(&state.rigid)
            .map(|(body, st)| ReferencePointFrame {
                displacement: rigid::rp_displacement(st, sys.nonlinear, sys.planar),
                velocity: rigid::rp_velocity(body, st, sys.nonlinear, true),
                angular_velocity: st.w_now,
                reaction: st.reaction,
            })
            .collect()
    };
    let sample = |history: &mut History, t: f64, dt: f64, e: Energies, u: &[f64], v: &[f64], r: &[f64], state: &State, found: &[Evaluation]| {
        history.time.push(t);
        history.contact_force.push(found.iter().map(|e| e.normal_force).collect());
        history.increment.push(dt);
        history.energies.push(e);
        let sum_trans = |x: &[f64], weight: &dyn Fn(usize) -> f64| {
            let mut s = [0.0; 3];
            for node in 0..sys.labels.len() {
                let off = sys.trans_offset(node);
                for k in 0..3 {
                    let d = off + k;
                    s[k] += weight(d) * x.get(d).copied().unwrap_or(0.0);
                }
            }
            s
        };
        let mut p_tot = sum_trans(v, &|d| ke_mass.get(d).copied().unwrap_or(0.0));
        let p_rigid = rigid::linear_momentum(&sys.rigid, &state.rigid);
        let mut cf_tot = sum_trans(r, &|_| 1.0);
        for st in &state.rigid {
            for k in 0..3 {
                cf_tot[k] += st.reaction[k];
            }
        }
        for k in 0..3 {
            p_tot[k] += p_rigid[k];
        }
        history.momentum.push(p_tot);
        history.constraint_force.push(cf_tot);
        let pick_trans =
            |x: &[f64]| sys.history_nodes.iter().map(|&i| [0, 1, 2].map(|k| x.get(sys.trans_offset(i) + k).copied().unwrap_or(0.0))).collect();
        history.displacement.push(pick_trans(u));
        history.velocity.push(pick_trans(v));
        if has_moment_hist {
            let mut m_react = [0.0; 3];
            for rn in &rot_inertias {
                for k in 0..3 {
                    m_react[k] += r.get(rn.roff + k).copied().unwrap_or(0.0);
                }
            }
            for st in &state.rigid {
                for k in 0..3 {
                    m_react[k] += st.reaction[3 + k];
                }
            }
            history.constraint_moment.push(m_react);
        }
        if has_mesh_rot {
            history.rotation.push(sys.history_nodes.iter().map(|&i| node_rotation(&sys, i, state, u)).collect());
            history.angular_velocity.push(sys.history_nodes.iter().map(|&i| node_angular_velocity(&sys, i, v)).collect());
        }
        if !sys.rigid.is_empty() {
            history.reference_points.push(rp_frames(state));
        }
    };
    let frame = |t: f64, u: &[f64], v: &[f64], state: &State| {
        let each = |on: bool, f: &dyn Fn(&crate::elements::ElementState) -> f64| -> Vec<f64> {
            if on { state.elements.iter().map(f).collect() } else { Vec::new() }
        };
        let plastic = output.plastic && inelastic;
        let inelastic = output.stress && inelastic;
        let has_beams = !sys.beams.is_empty();
        let has_shells = !sys.shells.is_empty();
        Frame {
            time: t,
            displacement: if output.displacement { per_node_trans(&sys, u) } else { Vec::new() },
            velocity: if output.displacement { per_node_trans(&sys, v) } else { Vec::new() },
            rotation: if output.displacement && has_mesh_rot {
                (0..sys.labels.len()).map(|i| node_rotation(&sys, i, state, u)).collect()
            } else {
                Vec::new()
            },
            angular_velocity: if output.displacement && has_mesh_rot {
                (0..sys.labels.len()).map(|i| node_angular_velocity(&sys, i, v)).collect()
            } else {
                Vec::new()
            },
            beams: if has_beams {
                sys.beams.iter().zip(&state.beams).map(|(b, &forces)| BeamFrame { label: b.label, forces }).collect()
            } else {
                Vec::new()
            },
            shells: if output.stress && has_shells {
                sys.shells.iter().zip(&state.shells).map(|(s, stress)| ShellFrame { label: s.label, stress: stress.clone() }).collect()
            } else {
                Vec::new()
            },
            stress: if output.stress { state.elements.iter().map(|e| e.point.stress).collect() } else { Vec::new() },
            strain: if output.strain { state.elements.iter().map(|e| e.strain).collect() } else { Vec::new() },
            plastic_strain: each(plastic, &|e| e.point.plastic_strain),
            damage: each(inelastic, &|e| e.point.damage),
            // An element whose material has no temperature reports none (not 0 K).
            temperature: each(inelastic, &|e| if e.has_temperature { e.point.temperature } else { f64::NAN }),
            failed: if output.stress { state.elements.iter().map(|e| e.failed.is_some()).collect() } else { Vec::new() },
            reference_points: if sys.rigid.is_empty() { Vec::new() } else { rp_frames(state) },
        }
    };
    let plastic = |state: &State| state.elements.iter().map(|e| e.plastic_work).sum::<f64>();
    let mut histories = Schedule { interval: settings.history_interval(), next: settings.history_interval() };
    let mut frames_due = Schedule { interval: settings.output_interval(), next: settings.output_interval() };
    sample(&mut history, 0.0, dt_half, energy, &u, &v0, &reaction, &state, &found);
    out_frames.push(frame(0.0, &u, &v0, &state));

    let mut t = 0.0;
    let mut increments = 0u64;
    let mut peak_internal: f64 = 0.0;
    let mut v_now = v0;
    let mut completed = true;
    let mut v_new = vec![0.0; n];
    fieldcraft_model::progress::stage("Time", Some(end), "");
    loop {
        if increments.is_multiple_of(PROGRESS_EVERY) {
            fieldcraft_model::progress::count(t);
            fieldcraft_model::progress::check()?;
        }
        if increments >= max_increments {
            completed = false;
            warnings.push(format!("stopped at time {t:.6e} after {increments} increments (the cap); the step ends at {end:.6e}"));
            break;
        }
        if sys.rigid.is_empty() {
            for ((x, dx), v) in u.iter_mut().zip(du.iter_mut()).zip(&v_half) {
                *dx = dt_half * v;
                *x += *dx;
            }
        } else {
            for (((x, dx), v), &slave) in u.iter_mut().zip(du.iter_mut()).zip(&v_half).zip(&is_slave_dof) {
                if !slave {
                    *dx = dt_half * v;
                    *x += *dx;
                }
            }
        }
        t += dt_half;
        increments += 1;
        std::mem::swap(&mut ws, &mut previous);
        if !sys.rigid.is_empty() {
            rigid::advance_positions(
                &sys.rigid,
                &mut state.rigid,
                dt_half,
                sys.nonlinear,
                sys.planar,
                &sys.node_offset,
                &sys.has_rotations,
                &mut u,
                &mut du,
                &mut state.triads,
            )?;
        }
        update_rotational_triads(&sys, &du, &mut state)?;
        let motion = Motion { u: &u, du: &du, v: &v_half, dt: dt_half, time: t, bulk: &bulk };
        let crit = internal_forces(&sys, &motion, &mut state, &mut ws)?.min(rigid_dt_cap);
        let crit = if sys.nonlinear { rigid::spin_limit(spin_limited(crit, &rot_inertias, &v_half), &sys.rigid, &state.rigid) } else { crit };
        for &(index, failure) in &state.eroded {
            let element = state.elements.get(index);
            let internal = element.map_or(0.0, |e| e.energy);
            energy.eroded += internal;
            eroded.push(ErodedElement { label: sys.elements.get(index).copied().unwrap_or(0), time: t, failure, internal_energy: internal });
        }
        let remaining = end - t;
        let last = remaining <= SAME_TIME * end;
        let dt_next = if last { 0.0 } else { (scale * crit).min(remaining) };
        let dt_n = 0.5 * (dt_half + dt_next);
        if !contacts.is_empty() {
            found = contact_forces(&mut contacts, &sys, &u, &du, dt_half, scale * crit, &state, &mut ws)?;
            for (summary, e) in summaries.iter_mut().zip(&found) {
                track(summary, e, t);
                energy.friction += e.dissipation;
            }
        }
        if timed {
            std::mem::swap(&mut force, &mut force_before);
            sys.applied_force(t, &mut force);
        }
        if rp_timed {
            std::mem::swap(&mut rp_force, &mut rp_force_before);
            for (slot, body) in rp_force.iter_mut().zip(&sys.rigid.bodies) {
                *slot = body.applied_rp_force(t, &sys.amplitudes);
            }
        }
        sys.amplitude_rates(t, dt_next, dt_half, &mut rates);
        if holds_rotation {
            held.clear();
            held.extend(rot_inertias.iter().map(|rn| held_rotation(&sys, rn, &rates)));
        }
        accelerate(&force, &ws, &mass, &v_half, dt_n, &rot_inertias, &state.triads, sys.nonlinear, &held, &mut v_new);
        if !sys.rigid.is_empty() {
            for ((out, inp), &slave) in v_new.iter_mut().zip(&v_half).zip(&is_slave_dof) {
                if slave {
                    *out = *inp;
                }
            }
        }
        free.clone_from(&v_new);
        energy.friction += constrain(&sys, &u, &mut v_new, dt_next, &mass, &rates, &rot_inertias, &state.triads)?;
        impulses(&mass, &free, &v_new, dt_n, &rot_inertias, &state.triads, sys.nonlinear, &mut reaction);
        for (r, &slave) in reaction.iter_mut().zip(&is_slave_dof) {
            if slave {
                *r = 0.0;
            }
        }
        // One pass over the degrees of freedom: v^n = v^{n−½} + ½Δt^{n−½} a^n with the constrained
        // a^n = (v^{n+½} − v^{n−½}) / Δt^n, and the works (trapezoidal over the displacement for
        // the internal and external forces).
        let weight = 0.5 * dt_half / dt_n;
        let [mut internal, mut hourglass, mut viscous, mut external, mut constraint, mut kinetic] = [0.0; 6];
        let forces = ws.stress_force.iter().zip(&ws.hourglass_force).zip(&ws.viscous_force);
        let before = previous.stress_force.iter().zip(&previous.hourglass_force).zip(&previous.viscous_force);
        // The external work by the trapezoidal rule, ½ Δu · (f_ext^{n−1} + f_ext^n): Δu · f_ext
        // bit for bit when the loads are constant.
        let per_dof = v_now.iter_mut().zip(&v_half).zip(&v_new).zip(&ke_mass).zip(&du).zip(force.iter().zip(&force_before)).zip(&reaction);
        for ((((((((now, vh), vn), m), dx), (e, e0)), r), ((s, h), q)), ((s0, h0), q0)) in per_dof.zip(forces).zip(before) {
            *now = vh + weight * (vn - vh);
            internal += dx * (s0 + s);
            hourglass += dx * (h0 + h);
            viscous += dx * (q0 + q);
            external += dx * (0.5 * (e0 + e));
            constraint += r * 0.5 * (vh + vn);
            kinetic += m * *now * *now;
        }
        kinetic += rot_kinetic_quad(&rot_inertias, &state.triads, sys.nonlinear, &v_now);
        let mut rigid_constraint_work = 0.0;
        let mut rigid_next: Vec<([f64; 3], [f64; 3])> = Vec::with_capacity(sys.rigid.bodies.len());
        if !sys.rigid.is_empty() {
            let mesh_forces = MeshForceSlice {
                node_offset: &sys.node_offset,
                has_rotations: &sys.has_rotations,
                external: &force,
                stress: &ws.stress_force,
                hourglass: &ws.hourglass_force,
                viscous: &ws.viscous_force,
                contact: &ws.contact_force,
            };
            let clock =
                StepClock { dt_n, dt_next, t_now: t, amplitudes: &sys.amplitudes, rates: &rates, nonlinear: sys.nonlinear, planar: sys.planar };
            for (bi, body) in sys.rigid.bodies.iter().enumerate() {
                let st = state.rigid.get_mut(bi).ok_or_else(|| Error::Internal("rigid body state".into()))?;
                let rp_ext = rp_force.get(bi).copied().ok_or_else(|| Error::Internal("rigid body external force".into()))?;
                let rp_ext0 = rp_force_before.get(bi).copied().ok_or_else(|| Error::Internal("rigid body previous external force".into()))?;
                let rp_sp = ws.rigid_stress_force.get(bi).copied().ok_or_else(|| Error::Internal("rigid body stress force".into()))?;
                let rp_sp0 =
                    previous.rigid_stress_force.get(bi).copied().ok_or_else(|| Error::Internal("rigid body previous stress force".into()))?;
                let rp_vi = ws.rigid_viscous_force.get(bi).copied().ok_or_else(|| Error::Internal("rigid body viscous force".into()))?;
                let rp_vi0 =
                    previous.rigid_viscous_force.get(bi).copied().ok_or_else(|| Error::Internal("rigid body previous viscous force".into()))?;
                let (f_tot, m_c_tot) = rigid::reduce_forces(body, st, sys.nonlinear, &rp_ext, &rp_sp, &rp_vi, &mesh_forces)?;
                let out = rigid::step_velocities(body, st, f_tot, m_c_tot, &clock)?;
                for k in 0..3 {
                    st.w_now[k] = st.w_half[k] + weight * (out.w_new[k] - st.w_half[k]);
                }
                if let Some(v_piv) = body.fixed_pivot {
                    st.v_c_now = rigid::com_velocity_from_pivot(body, st, v_piv, st.w_now, sys.nonlinear);
                } else {
                    for k in 0..3 {
                        st.v_c_now[k] = st.v_c_half[k] + weight * (out.v_c_new[k] - st.v_c_half[k]);
                    }
                }
                st.reaction = out.reaction;
                rigid_constraint_work += out.constraint_work;
                for k in 0..6 {
                    let dx = st.du_r[k];
                    internal += dx * (rp_sp0[k] + rp_sp[k]);
                    viscous += dx * (rp_vi0[k] + rp_vi[k]);
                    external += dx * (0.5 * (rp_ext0[k] + rp_ext[k]));
                }
                rigid_next.push((out.v_c_new, out.w_new));
            }
            rigid::project_slave_velocities_mode(&sys.rigid, &state.rigid, &sys.node_offset, &sys.has_rotations, sys.nonlinear, true, &mut v_now)?;
        }
        let (rigid_ke, rigid_added_ke) = rigid::kinetic_energy(&sys.rigid, &state.rigid, sys.nonlinear);
        energy.internal += 0.5 * internal;
        energy.hourglass += 0.5 * hourglass;
        energy.viscous += 0.5 * viscous;
        energy.external += external;
        energy.constraint += dt_n * constraint + rigid_constraint_work;
        energy.kinetic = 0.5 * kinetic + rigid_ke;
        if !sys.added_mass.is_empty() || rigid_added_ke > 0.0 {
            energy.added_kinetic = added_kinetic(&v_now, &state.triads) + rigid_added_ke;
        }
        if !ws.contact_force.is_empty() {
            let work: f64 = du.iter().zip(ws.contact_force.iter().zip(&previous.contact_force)).map(|(d, (c, c0))| d * (c0 + c)).sum();
            energy.contact -= 0.5 * work;
        }
        peak_internal = peak_internal.max(energy.internal.abs());
        energy.balance = energy.kinetic + energy.internal + energy.hourglass + energy.viscous + energy.contact
            - energy.external
            - energy.constraint
            - initial_kinetic;
        // Every element eroded leaves an infinite critical increment: the nodes fly freely.
        if !(energy.balance.is_finite() && !crit.is_nan()) {
            return Err(Error::Unstable(format!("the solution is not finite at time {t:.6e} (increment {increments})")));
        }
        if histories.due(t) || last {
            energy.plastic = plastic(&state);
            sample(&mut history, t, dt_half, energy, &u, &v_now, &reaction, &state, &found);
        }
        if frames_due.due(t) || last {
            out_frames.push(frame(t, &u, &v_now, &state));
        }
        std::mem::swap(&mut v_half, &mut v_new);
        if !sys.rigid.is_empty() {
            for (st, (vc, w)) in state.rigid.iter_mut().zip(rigid_next) {
                st.v_c_half = vc;
                st.w_half = w;
            }
            rigid::project_slave_velocities(&sys.rigid, &state.rigid, &sys.node_offset, &sys.has_rotations, sys.nonlinear, &mut v_half)?;
        }
        dt_half = dt_next;
        if last {
            break;
        }
    }
    if !completed {
        if history.time.last() != Some(&t) {
            sample(&mut history, t, dt_half, energy, &u, &v_now, &reaction, &state, &found);
        }
        if out_frames.last().map(|f| f.time) != Some(t) {
            out_frames.push(frame(t, &u, &v_now, &state));
        }
    }
    energy.plastic = plastic(&state);
    if !eroded.is_empty() {
        warnings.push(format!(
            "{} elements eroded (their material failed); their internal energy at erosion was {:.4e}",
            eroded.len(),
            energy.eroded
        ));
    }

    let error = energy.relative_error(initial_kinetic);
    if error > BALANCE_TOLERANCE {
        warnings.push(format!("the energy balance is off by {:.2}% of the largest energy (kinetic, internal or work)", 100.0 * error));
    }
    // Round-off hourglass energy in a model at rest or in rigid motion is not worth a warning.
    let floor = HOURGLASS_ROUND_OFF
        * [initial_kinetic, energy.kinetic, peak_internal, energy.external.abs(), energy.constraint.abs()].into_iter().fold(0.0, f64::max);
    if energy.hourglass.abs() > HOURGLASS_TOLERANCE * peak_internal && energy.hourglass.abs() > floor {
        warnings.push(format!(
            "hourglass energy is {:.1}% of the largest internal energy; refine the mesh or change the hourglass control",
            100.0 * energy.hourglass.abs() / peak_internal.max(f64::MIN_POSITIVE)
        ));
    }
    let reference_points: Vec<ReferencePointResult> = sys
        .rigid
        .bodies
        .iter()
        .zip(&state.rigid)
        .map(|(body, st)| ReferencePointResult {
            name: body.name.clone(),
            label: body.label,
            mass: body.mass,
            center_of_mass: body.com_xyz,
            displacement: rigid::rp_displacement(st, sys.nonlinear, sys.planar),
            velocity: rigid::rp_velocity(body, st, sys.nonlinear, true),
            angular_velocity: st.w_now,
            reaction: st.reaction,
        })
        .collect();
    Ok(ExplicitResult {
        step: step.name.clone(),
        nodes: sys.labels.clone(),
        elements: sys.elements.clone(),
        frames: out_frames,
        history,
        controlling: critical,
        initial_increment,
        increments,
        time: t,
        completed,
        total_mass,
        energy,
        initial_kinetic,
        eroded,
        contacts: summaries,
        mass_scaling: sys.mass_scaling.clone(),
        reference_points,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::steps::ImplicitDynamic;

    use super::*;

    /// With no step named, the model's only explicit dynamic step is taken, though an implicit
    /// dynamic step (also dynamic) sits beside it in either order; naming the implicit one is
    /// refused as a step of the wrong kind.
    #[test]
    fn an_implicit_dynamic_step_beside_is_not_selected() {
        for implicit_first in [false, true] {
            let mut model = Model::default();
            let explicit = Step::new("Impact", Procedure::ExplicitDynamic(ExplicitDynamic::new(1e-3)));
            let implicit = Step::new("Shake", Procedure::ImplicitDynamic(ImplicitDynamic::new(1.0, 0.01)));
            let (first, second) = if implicit_first { (implicit, explicit) } else { (explicit, implicit) };
            model.add_step(first, None).unwrap();
            model.add_step(second, None).unwrap();
            let (step, settings) = select_step(&model, None).unwrap();
            assert_eq!(step.name, "Impact");
            assert_eq!(settings.end_time, 1e-3);
            let e = select_step(&model, Some("Shake")).unwrap_err().to_string();
            assert!(e.contains("step `Shake` is a implicit_dynamic step"), "{e}");
        }
    }

    /// A fast spin limits the increment to a fixed angle per increment; a slow one, a NaN and a body at rest leave the
    /// elastic bound alone.
    #[test]
    fn a_fast_spin_limits_the_increment() {
        let rn = RotNode { node: 0, roff: 0, j0: IDENTITY, j0_inv: IDENTITY, anisotropy: 1.0 };
        let spin = [0.0, 30.0, 40.0];
        assert!((spin_limited(1.0, &[rn], &spin) - crate::rigid::SPIN_STEPS / 50.0).abs() < 1.0e-15);
        // An unequal inertia (here 1 : 4) nutates faster than the spin: the bound follows.
        let j0 = [[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 4.0]];
        let j0_inv = [[1.0, 0.0, 0.0], [0.0, 0.5, 0.0], [0.0, 0.0, 0.25]];
        let unequal = RotNode { node: 0, roff: 0, j0, j0_inv, anisotropy: max_row_sum(&j0) * max_row_sum(&j0_inv) };
        assert!((spin_limited(1.0, &[unequal], &spin) - crate::rigid::SPIN_STEPS / (50.0 * 4.0)).abs() < 1.0e-15);
        assert_eq!(spin_limited(1.0e-3, &[rn], &spin), 1.0e-3);
        assert_eq!(spin_limited(1.0, &[rn], &[0.0; 3]), 1.0);
        assert!(spin_limited(f64::NAN, &[rn], &spin).is_nan());
    }
}
