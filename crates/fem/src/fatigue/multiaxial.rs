//! Multiaxial stress-life (S-N) fatigue at a material point under non-proportional multi-channel
//! load histories, evaluated with the Findley critical-plane criterion.
//!
//! Given $K$ linear static reference stress tensors $\boldsymbol{\sigma}_0, \dots,
//! \boldsymbol{\sigma}_{K-1}$ and time-ordered load-factor channels $c_k[m]$ ($m = 0, \dots,
//! M-1$), the instantaneous stress tensor is reconstructed by linear superposition:
//!
//! $$\boldsymbol{\sigma}(m) = \sum_{k=0}^{K-1} c_k[m]\,\boldsymbol{\sigma}_k.$$
//!
//! On any material plane with unit normal $\mathbf{n} \in S^2/\{\pm 1\}$ and in-plane unit shear
//! direction $\mathbf{s} \perp \mathbf{n}$, the resolved normal and shear stress histories are
//! $\sigma_n(m) = \mathbf{n}^T \boldsymbol{\sigma}(m)\,\mathbf{n}$ and $\tau_{ns}(m) =
//! \mathbf{s}^T \boldsymbol{\sigma}(m)\,\mathbf{n}$. Cycles of $\tau_{ns}$ are counted by
//! rainflow while tracking the concurrent peak normal stress $\sigma_{n,\max}$ over each cycle
//! interval (including instants that are not shear turning points, and splitting return branches
//! at loop closure so outer-cycle peaks do not contaminate inner cycles).
//!
//! Candidate planes are searched deterministically over the hemisphere $S^2/\{\pm 1\}$ in two
//! stages: a level-3 regular octahedron geodesic grid ([`HEMISPHERE_NORMALS`] = 129 unique
//! normals, swept across [`SHEAR_DIRECTIONS`] = 18 in-plane shear directions when shear is
//! two-dimensional) followed by bounded compass refinement around the top [`REFINE_SEEDS`] = 3
//! well-separated local maxima. Below the endurance limit ($D = 0$ everywhere), planes are ranked
//! by governing equivalent amplitude $\sigma_{ar}$ using the same search. This yields the best
//! plane of the level-3 grid refined locally: a local optimum, not a proven global maximum.
//!
//! Sources, each formula as stated there:
//! - **Findley critical-plane criterion.** W. N. Findley, *A Theory for the Effect of Mean Stress
//!   on Fatigue of Metals Under Combined Torsion and Axial Load or Bending*, Trans. ASME, J. Eng.
//!   Ind., 1959; D. F. Socie & G. B. Marquis, *Multiaxial Fatigue*, SAE International, 2000. On
//!   candidate plane $(\mathbf{n}, \mathbf{s})$, each
//!   counted cycle of shear amplitude $\tau_a = \frac{1}{2}\Delta\tau$ and concurrent peak normal
//!   stress $\sigma_{n,\max}$ has Findley parameter $FP = \tau_a + k\,\sigma_{n,\max}$ ($k \ge
//!   0$). Under fully reversed uniaxial loading ($R = -1$) of amplitude $\sigma_a$,
//!   $\max_{\mathbf{n}} FP = C_F(k)\,\sigma_a$ with $C_F(k) = \frac{1}{2}(k + \sqrt{1 + k^2})$,
//!   attained at $\theta^* = \frac{1}{2}\arctan(1/k)$. Dividing $FP$ by $C_F(k)$ maps the cycle to
//!   the equivalent fully reversed uniaxial stress amplitude $\sigma_{ar}$ read on the material's
//!   S-N curve ([`super::life`]; O. H. Basquin, Proc. ASTM 10:625–630, 1910), so pure uniaxial
//!   $R = -1$ loading matches single-step stress-life fatigue identically for every $k \ge 0$. Under
//!   pure reversed torsion ($R = -1$), $\max_{\mathbf{n}} FP = \sqrt{1 + k^2}\,\tau_a$, implying
//!   the axial-to-torsion fatigue strength ratio $f_{-1}/t_{-1} = 2\sqrt{1+k^2}/(k + \sqrt{1+k^2})$.
//! - **Rainflow counting.** ASTM E1049-85 (reapproved 2017), *Standard Practices for Cycle
//!   Counting in Fatigue Analysis* (three-point rule for a history counted once); S. D. Downing &
//!   D. F. Socie, *Simple rainflow counting algorithms*, Int. J. Fatigue 4(1):31–40, 1982 (rotated
//!   and closed block for a repeating history).
//! - **Cumulative damage.** Palmgren–Miner linear rule $D(\mathbf{n}, \mathbf{s}) = \sum n_i / N_i$
//!   maximized over candidate planes: M. A. Miner, *Cumulative damage in fatigue*, J. Appl. Mech.
//!   12(3):A159–A164, 1945.

use std::f64::consts::{FRAC_PI_8, PI};

use fieldcraft_model::FatigueAssessment;
use fieldcraft_model::fatigue::{Counting, MAX_FACTOR, MAX_HISTORY};

use super::{MIN_LIFE, Properties, life};
use crate::{Error, Result, principal, von_mises};

/// Largest Findley normal-stress sensitivity parameter $k$ accepted: covers Tresca ($k = 0$),
/// ductile steels ($k \approx 0.2$–$0.3$) and brittle cast irons ($k \approx 0.5$–$1.0$) with a
/// generous cap against hostile input.
pub const MAX_FINDLEY_K: f64 = 10.0;

/// Regular octahedron geodesic subdivision level for Stage 1 hemisphere coverage. Level 3 gives
/// $2 \cdot 4^3 + 1 = 129$ unique unit normals including all three coordinate axes and all six
/// $45^\circ$ coordinate-plane shear bisectors, with adjacent vertex spacing at most $\pi/16$.
pub const OCTAHEDRON_LEVEL: u32 = 3;

/// Number of unique hemisphere normals at [`OCTAHEDRON_LEVEL`] ($2 \cdot 4^L + 1$).
pub const HEMISPHERE_NORMALS: usize = 2 * (1 << (2 * OCTAHEDRON_LEVEL)) + 1;

/// Number of equally spaced in-plane shear directions $\alpha_j = j\pi / N_\alpha$ evaluated on a
/// plane with genuinely two-dimensional shear ($10^\circ$ spacing, worst-case half-step projection
/// loss $1 - \cos 5^\circ \approx 0.38\%$ before Stage 2 local refinement).
pub const SHEAR_DIRECTIONS: usize = 18;

/// Number of well-separated Stage 1 local maxima carried into Stage 2 bounded tangent-plane
/// refinement (captures distinct conjugate shear-plane and normal-dominated basins while staying
/// separated by at least $2 \cdot (\pi/16) = \pi/8$, twice the Stage 1 octahedron vertex spacing).
pub const REFINE_SEEDS: usize = 3;

/// Number of angular step halvings in Stage 2 refinement, shrinking from $\delta_0 = \pi/16$ to
/// $\delta_{\text{end}} = \pi / (16 \cdot 2^{22}) \approx 4.68 \times 10^{-8}\text{ rad}$ (comparable
/// to $\sqrt{\varepsilon_{\text{mach}}}$, giving $O(10^{-15})$ quadratic accuracy at smooth
/// maxima).
pub const REFINE_HALVINGS: usize = 22;

/// Maximum improving compass moves at one angular step size before halving: across the three
/// local coordinates $(u, v, \alpha)$, a smooth maximum lies within one step along each axis from
/// the prior iterate, so 8 moves provides > 2.5× margin while bounding refinement cost
/// deterministically.
pub const MAX_MOVES_PER_STEP: usize = 8;

/// Upper bound on plane-direction rainflow evaluations per node and material (Stage 1 grid plus
/// bounded Stage 2 refinement), used for upfront work-budget checks.
pub const WORST_CASE_PLANE_EVALS: usize = HEMISPHERE_NORMALS * SHEAR_DIRECTIONS + REFINE_SEEDS * REFINE_HALVINGS * MAX_MOVES_PER_STEP * 6;

/// Rounding-noise band (in units of [`f64::EPSILON`] of the dominant shear component) below which
/// the orthogonal in-plane shear component is treated as zero (planar shear, needing only one
/// shear direction). Reuses [`super::SIGN_TIE_ULPS`].
const PLANAR_SHEAR_ULPS: f64 = super::SIGN_TIE_ULPS;

/// Rounding-noise band for canonicalising hemisphere plane normals so $\mathbf{n}$ and
/// $-\mathbf{n}$ map consistently without flipping on floating-point zeros.
const CANONICAL_NORMAL_ULPS: f64 = super::SIGN_TIE_ULPS;

/// A counted shear cycle on a candidate plane with its concurrent peak normal stress.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NormalCycle {
    /// Shear stress range $\Delta\tau$ (twice the shear amplitude $\tau_a$).
    pub range: f64,
    /// Largest normal stress $\sigma_{n,\max}$ reached during the cycle interval.
    pub normal_max: f64,
    /// Cycle count: `1.0` for a closed full cycle, `0.5` for an unclosed half cycle.
    pub count: f64,
}

/// Multiaxial critical-plane fatigue result at one material point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MultiaxialPoint {
    /// Palmgren–Miner damage of one block on the critical plane.
    pub damage: f64,
    /// Blocks to failure (`1.0 / damage`): infinite with zero damage, `0.0` for a static failure.
    pub life: f64,
    /// Safety factor of the damage-governing critical plane against the endurance limit $S_e$ (at
    /// most [`MultiaxialPoint::strength_factor`] on static failure); `None` without an endurance
    /// limit. Other candidate planes may have a smaller factor and are not reported here.
    pub safety_factor: Option<f64>,
    /// Ultimate tensile strength over the history's peak tensile principal stress when the peak
    /// reaches $S_u$ (at most `1.0`); `None` elsewhere.
    pub strength_factor: Option<f64>,
    /// Canonical unit normal $\mathbf{n}^*$ of the governing critical plane.
    pub critical_plane: [f64; 3],
    /// Unit in-plane shear direction $\mathbf{s}^* \perp \mathbf{n}^*$ on the critical plane.
    pub shear_direction: [f64; 3],
    /// Governing cycle shear stress amplitude $\tau_a$ (with `stress_factor` applied).
    pub tau_amplitude: f64,
    /// Governing cycle concurrent peak normal stress $\sigma_{n,\max}$ (with `stress_factor`
    /// applied).
    pub normal_stress_max: f64,
    /// Governing cycle Findley parameter $FP = \tau_a + k\,\sigma_{n,\max}$.
    pub findley_parameter: f64,
    /// Governing cycle equivalent fully reversed uniaxial stress amplitude $\sigma_{ar}$.
    pub equivalent: f64,
    /// Largest von Mises stress across all samples in the history (with `stress_factor` applied).
    pub peak_von_mises: f64,
    /// Largest tensile principal stress across all samples (with `stress_factor` applied).
    pub peak_tensile: f64,
    /// Number of distinct rainflow cycles counted on the critical plane.
    pub cycles: usize,
    /// Sum of cycle counts (full + half) on the critical plane per block.
    pub cycles_per_block: f64,
    /// Static failure: an equivalent amplitude reached the curve's short-life end or the history's
    /// peak tensile principal stress reached $S_u$.
    pub static_failure: bool,
    /// Some cycle read a tabulated S-N curve beyond its given points.
    pub extrapolated: bool,
}

impl MultiaxialPoint {
    /// $\log_{10}$ of the life for display, matching [`super::Point::log10_life`].
    pub fn log10_life(&self) -> f64 {
        libm::log10(if self.static_failure { MIN_LIFE } else { self.life })
    }
}

/// Error from [`assess_findley_history_with_progress`]: either invalid input or early stop from
/// the caller's progress callback.
#[derive(Debug, Clone, PartialEq)]
pub enum EvalError<C> {
    Fem(Error),
    Stopped(C),
}

/// Exact uniaxial $R = -1$ calibration factor $C_F(k) = \frac{1}{2}(k + \sqrt{1 + k^2})$ relating
/// the Findley parameter to uniaxial stress amplitude: $FP_{\text{uniaxial}, R=-1} = C_F(k)\,\sigma_a$.
pub fn findley_calibration(k: f64) -> f64 {
    0.5 * (k + (1.0 + k * k).sqrt())
}

/// Axial-to-torsion fully reversed fatigue strength ratio implied by Findley parameter $k$:
/// $f_{-1}/t_{-1} = 2\sqrt{1 + k^2} / (k + \sqrt{1 + k^2}) \in (1, 2]$.
pub fn findley_axial_to_torsion_ratio(k: f64) -> f64 {
    (1.0 + k * k).sqrt() / findley_calibration(k)
}

/// Deterministic unit normals covering the hemisphere $S^2/\{\pm 1\}$ via regular octahedron
/// geodesic subdivision at [`OCTAHEDRON_LEVEL`]. Includes all three coordinate axes and all six
/// $45^\circ$ coordinate-plane shear bisectors, with zero antipodal duplicates.
pub fn hemisphere_normals() -> Vec<[f64; 3]> {
    let n = 1i32 << OCTAHEDRON_LEVEL;
    let mut out = Vec::with_capacity(HEMISPHERE_NORMALS);
    for k in 0..=n {
        let rem = n - k;
        for i in -rem..=rem {
            let j_abs = rem - i.abs();
            let pair = [-j_abs, j_abs];
            let js: &[i32] = if j_abs == 0 { &[0] } else { &pair };
            for &j in js {
                if k == 0 && (j < 0 || (j == 0 && i <= 0)) {
                    continue;
                }
                let v = [f64::from(i), f64::from(j), f64::from(k)];
                let len = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                out.push(canonical_normal([v[0] / len, v[1] / len, v[2] / len]));
            }
        }
    }
    out
}

/// Canonical unit normal on the hemisphere: the first component above [`CANONICAL_NORMAL_ULPS`]
/// rounding noise is positive, and tiny zero components are cleaned of negative zero.
fn canonical_normal(n: [f64; 3]) -> [f64; 3] {
    let eps = CANONICAL_NORMAL_ULPS * f64::EPSILON;
    let flip = if n[0].abs() > eps {
        n[0] < 0.0
    } else if n[1].abs() > eps {
        n[1] < 0.0
    } else {
        n[2] < 0.0
    };
    let signed = if flip { [-n[0], -n[1], -n[2]] } else { n };
    signed.map(|c| if c == 0.0 { 0.0 } else { c })
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn normalize(v: [f64; 3]) -> Option<[f64; 3]> {
    let len = dot(v, v).sqrt();
    (len > 0.0 && len.is_finite()).then_some([v[0] / len, v[1] / len, v[2] / len])
}

/// Deterministic right-handed orthonormal tangent basis $(\mathbf{u}, \mathbf{v})$ of
/// $\mathbf{n}^\perp$, built from the coordinate axis least aligned with $\mathbf{n}$.
fn tangent_basis(n: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let [ax, ay, az] = [n[0].abs(), n[1].abs(), n[2].abs()];
    let axis = if ax <= ay && ax <= az {
        [1.0, 0.0, 0.0]
    } else if ay <= az {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let d = dot(axis, n);
    let proj = [axis[0] - d * n[0], axis[1] - d * n[1], axis[2] - d * n[2]];
    let u = normalize(proj).unwrap_or([0.0, 1.0, 0.0]);
    let v = cross(n, u);
    (u, v)
}

/// Traction vector $\mathbf{t} = \boldsymbol{\sigma}\,\mathbf{n}$ for stress 6-vector
/// `[xx, yy, zz, xy, xz, yz]`.
fn traction(s: &[f64; 6], n: [f64; 3]) -> [f64; 3] {
    let [xx, yy, zz, xy, xz, yz] = *s;
    let [nx, ny, nz] = n;
    [xx * nx + xy * ny + xz * nz, xy * nx + yy * ny + yz * nz, xz * nx + yz * ny + zz * nz]
}

/// Indices of the turning points of `tau` while keeping every intermediate sample inside the span
/// between consecutive returned indices (including trailing plateaus).
fn reversals_indexed(tau: &[f64]) -> Vec<usize> {
    let mut out: Vec<usize> = Vec::with_capacity(tau.len());
    for (i, &x) in tau.iter().enumerate() {
        let len = out.len();
        if len == 0 {
            out.push(i);
            continue;
        }
        let Some(&last_v) = out.last().and_then(|&last_i| tau.get(last_i)) else { continue };
        if x == last_v {
            continue;
        }
        let prev_v = len.checked_sub(2).and_then(|p| out.get(p)).and_then(|&prev_i| tau.get(prev_i)).copied();
        if let Some(pv) = prev_v
            && ((pv < last_v && last_v < x) || (pv > last_v && last_v > x))
            && let Some(slot) = out.last_mut()
        {
            *slot = i;
            continue;
        }
        out.push(i);
    }
    if out.len() >= 2
        && let Some(last) = out.last_mut()
        && *last + 1 < tau.len()
    {
        *last = tau.len() - 1;
    }
    out
}

/// One monotonic sub-segment of the (rotated) sample sequence together with an optional fractional
/// start `(tau, sigma_n)` inside segment `start..start+1` (from an earlier crossing split) and any
/// interpolated crossing or engulfed-loop normal stress maximum attached to it.
#[derive(Debug, Clone, Copy)]
struct Span {
    start: usize,
    end: usize,
    head: Option<(f64, f64)>,
    extra_normal: f64,
}

fn edge_max_normal(spans: &[Span], norm_seq: &[f64]) -> f64 {
    let mut best = f64::NEG_INFINITY;
    for span in spans {
        if span.extra_normal > best {
            best = span.extra_normal;
        }
        let first = if let Some((_, n_head)) = span.head {
            if n_head > best {
                best = n_head;
            }
            span.start.saturating_add(1)
        } else {
            span.start
        };
        if let Some(slice) = norm_seq.get(first..=span.end) {
            for &v in slice {
                if v > best {
                    best = v;
                }
            }
        }
    }
    if best.is_finite() { best } else { 0.0 }
}

/// Split edge `b -> c` at the first crossing of `a_tau`, returning `(cycle_prefix_max_normal,
/// remaining_tail_spans)`. Linearly interpolates $\sigma_n$ at the exact crossing instant and
/// preserves the remaining fractional segment start in [`Span::head`] so subsequent closures
/// interpolate from the crossing rather than the full original sample.
fn split_edge_at_crossing(spans: &[Span], a_tau: f64, b_tau: f64, tau_seq: &[f64], norm_seq: &[f64]) -> (f64, Vec<Span>) {
    let going_down = b_tau > a_tau;
    let mut cycle_max = f64::NEG_INFINITY;
    let mut tail: Vec<Span> = Vec::new();
    let mut crossed = false;
    for &span in spans {
        if crossed {
            tail.push(span);
            continue;
        }
        if span.extra_normal > cycle_max {
            cycle_max = span.extra_normal;
        }
        let mut i = span.start;
        while i < span.end {
            let (t0, n0) = if i == span.start
                && let Some(h) = span.head
            {
                h
            } else if let (Some(&t), Some(&n)) = (tau_seq.get(i), norm_seq.get(i)) {
                (t, n)
            } else {
                break;
            };
            let (Some(&t1), Some(&n1)) = (tau_seq.get(i + 1), norm_seq.get(i + 1)) else {
                break;
            };
            if n0 > cycle_max {
                cycle_max = n0;
            }
            let hit = if going_down { t1 <= a_tau } else { t1 >= a_tau };
            if hit {
                let denom = t1 - t0;
                let frac = if denom == 0.0 { 1.0 } else { ((a_tau - t0) / denom).clamp(0.0, 1.0) };
                let t_cross = t0 + frac * denom;
                let n_cross = n0 + frac * (n1 - n0);
                if n_cross > cycle_max {
                    cycle_max = n_cross;
                }
                if frac < 1.0 {
                    tail.push(Span { start: i, end: span.end, head: Some((t_cross, n_cross)), extra_normal: n_cross });
                } else {
                    tail.push(Span { start: i + 1, end: span.end, head: None, extra_normal: n_cross });
                }
                crossed = true;
                break;
            }
            i += 1;
        }
        if !crossed
            && let Some(&ne) = norm_seq.get(span.end)
            && ne > cycle_max
        {
            cycle_max = ne;
        }
    }
    (if cycle_max.is_finite() { cycle_max } else { 0.0 }, tail)
}

/// Rainflow cycle counting of a resolved shear stress series `tau` paired with its concurrent
/// normal stress series `normal` (same length).
///
/// Follows the ASTM E1049-85 three-point rule (`Counting::Once`) or Downing & Socie's 1982
/// repeating-block closure (`Counting::Repeated`) while tracking the concurrent peak normal
/// stress $\sigma_{n,\max}$ over every sample in each cycle interval (non-turning shear instants
/// included). When a small inner cycle closes inside a larger outer cycle, the return branch is
/// split at loop closure so peaks beyond closure stay on the outer cycle.
pub fn rainflow_with_normal(tau: &[f64], normal: &[f64], counting: Counting) -> Vec<NormalCycle> {
    let m = tau.len();
    if m < 2 || normal.len() != m {
        return Vec::new();
    }
    let (tau_seq, norm_seq): (Vec<f64>, Vec<f64>) = match counting {
        Counting::Repeated => {
            let start = tau.iter().enumerate().fold(0usize, |best, (i, &v)| {
                let best_abs = tau.get(best).map_or(0.0, |x| x.abs());
                if v.abs() > best_abs { i } else { best }
            });
            let mut ts = Vec::with_capacity(m + 1);
            let mut ns = Vec::with_capacity(m + 1);
            if let (Some(t_tail), Some(t_head), Some(&t_first)) = (tau.get(start..), tau.get(..start), tau.get(start)) {
                ts.extend_from_slice(t_tail);
                ts.extend_from_slice(t_head);
                ts.push(t_first);
            }
            if let (Some(n_tail), Some(n_head), Some(&n_first)) = (normal.get(start..), normal.get(..start), normal.get(start)) {
                ns.extend_from_slice(n_tail);
                ns.extend_from_slice(n_head);
                ns.push(n_first);
            }
            (ts, ns)
        }
        Counting::Once => (tau.to_vec(), normal.to_vec()),
    };

    let revs = reversals_indexed(&tau_seq);
    if revs.len() < 2 {
        return Vec::new();
    }

    let half_at_start = counting == Counting::Once;
    let global_range = if counting == Counting::Repeated {
        let (mut t_min, mut t_max) = (f64::INFINITY, f64::NEG_INFINITY);
        for &v in &tau_seq {
            if v < t_min {
                t_min = v;
            }
            if v > t_max {
                t_max = v;
            }
        }
        (t_max - t_min).max(0.0)
    } else {
        0.0
    };
    let outer_range_floor = global_range * (1.0 - 4.0 * f64::EPSILON);
    let mut outer_carry = f64::NEG_INFINITY;
    let mut first_outer_idx: Option<usize> = None;
    let mut stack: Vec<(f64, Vec<Span>)> = Vec::with_capacity(revs.len());
    let mut cycles: Vec<NormalCycle> = Vec::new();

    for (r_idx, &idx) in revs.iter().enumerate() {
        let Some(&tau_val) = tau_seq.get(idx) else { continue };
        let incoming = if r_idx == 0 {
            Vec::new()
        } else if let Some(&prev_idx) = revs.get(r_idx - 1) {
            vec![Span { start: prev_idx, end: idx, head: None, extra_normal: f64::NEG_INFINITY }]
        } else {
            Vec::new()
        };
        stack.push((tau_val, incoming));

        while stack.len() >= 3 {
            let n = stack.len();
            let (Some((a_tau, _)), Some((b_tau, _)), Some((c_tau, _))) = (stack.get(n - 3), stack.get(n - 2), stack.get(n - 1)) else {
                break;
            };
            let (a_tau, b_tau, c_tau) = (*a_tau, *b_tau, *c_tau);
            let x = (c_tau - b_tau).abs();
            let y = (b_tau - a_tau).abs();
            if x < y {
                break;
            }
            if half_at_start && n == 3 {
                let n_max = stack.get(1).map_or(0.0, |(_, sp)| edge_max_normal(sp, &norm_seq));
                if y > 0.0 {
                    cycles.push(NormalCycle { range: y, normal_max: n_max, count: 0.5 });
                }
                stack.remove(0);
                if let Some(first) = stack.first_mut() {
                    first.1.clear();
                }
            } else {
                let Some((_, c_spans)) = stack.pop() else { break };
                let Some((_, b_spans)) = stack.pop() else { break };
                let Some((_, mut a_spans)) = stack.pop() else { break };
                let ab_max = edge_max_normal(&b_spans, &norm_seq);
                let (bc_max, mut bc_tail) = split_edge_at_crossing(&c_spans, a_tau, b_tau, &tau_seq, &norm_seq);
                let inner_max = ab_max.max(bc_max);
                let merged = if !stack.is_empty() {
                    if y > 0.0 {
                        cycles.push(NormalCycle { range: y, normal_max: inner_max, count: 1.0 });
                    }
                    // The outer cycle physically traversed this inner loop, so its peak normal
                    // stress is at least the inner loop's peak.
                    if let Some(first_tail) = bc_tail.first_mut() {
                        first_tail.extra_normal = first_tail.extra_normal.max(inner_max);
                    } else {
                        bc_tail.push(Span { start: idx, end: idx, head: None, extra_normal: inner_max });
                    }
                    a_spans.extend(bc_tail);
                    a_spans
                } else {
                    if y > 0.0 {
                        let tail_max = if bc_tail.is_empty() { inner_max } else { inner_max.max(edge_max_normal(&bc_tail, &norm_seq)) };
                        if counting == Counting::Repeated && y < outer_range_floor {
                            // A minor loop closed at the repeating-block starting extremum: carry
                            // its peak normal stress to the enclosing outermost cycle so the
                            // result is invariant under cyclic rotation of the repeating block.
                            cycles.push(NormalCycle { range: y, normal_max: inner_max, count: 1.0 });
                            outer_carry = outer_carry.max(tail_max);
                        } else {
                            // Closing an outermost repeating cycle back to the starting extremum:
                            // absorb any carried boundary minor-loop peaks and trailing plateau.
                            let normal_max = tail_max.max(outer_carry);
                            first_outer_idx.get_or_insert(cycles.len());
                            cycles.push(NormalCycle { range: y, normal_max, count: 1.0 });
                            outer_carry = f64::NEG_INFINITY;
                        }
                    }
                    Vec::new()
                };
                stack.push((c_tau, merged));
            }
        }
    }

    if counting == Counting::Repeated
        && outer_carry.is_finite()
        && let Some(outer_idx) = first_outer_idx
        && let Some(outer) = cycles.get_mut(outer_idx)
    {
        outer.normal_max = outer.normal_max.max(outer_carry);
    }

    for j in 1..stack.len() {
        let (Some((prev_tau, _)), Some((cur_tau, spans))) = (stack.get(j - 1), stack.get(j)) else {
            continue;
        };
        let range = (*cur_tau - *prev_tau).abs();
        if range > 0.0 {
            cycles.push(NormalCycle { range, normal_max: edge_max_normal(spans, &norm_seq), count: 0.5 });
        }
    }

    cycles
}

/// Evaluation of one candidate plane and shear direction.
#[derive(Debug, Clone, Copy)]
struct PlaneEval {
    static_failure: bool,
    damage: f64,
    safety_factor: Option<f64>,
    tau_amplitude: f64,
    normal_stress_max: f64,
    findley_parameter: f64,
    equivalent: f64,
    cycles: usize,
    cycles_per_block: f64,
    extrapolated: bool,
    normal: [f64; 3],
    shear_dir: [f64; 3],
}

impl PlaneEval {
    fn empty(normal: [f64; 3], shear_dir: [f64; 3], endurance: bool) -> Self {
        Self {
            static_failure: false,
            damage: 0.0,
            safety_factor: endurance.then_some(f64::INFINITY),
            tau_amplitude: 0.0,
            normal_stress_max: 0.0,
            findley_parameter: 0.0,
            equivalent: 0.0,
            cycles: 0,
            cycles_per_block: 0.0,
            extrapolated: false,
            normal: canonical_normal(normal),
            shear_dir,
        }
    }

    /// Strict ranking: static failure first, then larger Miner damage, then larger governing
    /// equivalent amplitude (decisive below the endurance limit where damage is zero everywhere).
    fn is_worse_than(&self, other: &Self) -> bool {
        if self.static_failure != other.static_failure {
            return self.static_failure;
        }
        if self.damage != other.damage {
            return self.damage > other.damage;
        }
        self.equivalent > other.equivalent
    }
}

/// Return `true` when projecting individual channel tensors before superposition (or multiplying
/// by the channel factors) could overflow IEEE 754 `f64`.
fn projection_overflow_risk(tensors: &[[f64; 6]], channels: &[&[f64]]) -> bool {
    let mut bound = 0.0f64;
    for (tensor, ch) in tensors.iter().zip(channels) {
        let sum_abs: f64 = tensor.iter().map(|x| x.abs()).sum();
        let max_f = ch.iter().fold(0.0f64, |acc, &x| acc.max(x.abs()));
        bound += sum_abs * max_f;
        if !bound.is_finite() || bound > 1e300 {
            return true;
        }
    }
    false
}

/// Fill `a_buf` and `b_buf` with the histories of `aᵀ σ(m) n` and `bᵀ σ(m) n` multiplied by
/// `pre_sf` (`stress_factor.min(1.0)`). When `safe_proj` is `false`, each channel tensor is
/// projected once before summing across samples; when `true`, the finite superposed tensor is
/// reconstructed and normalized per sample first so extreme cancelling tensors or reducing stress
/// factors never overflow intermediate projections.
#[allow(clippy::too_many_arguments)]
fn fill_projections(
    tensors: &[[f64; 6]],
    channels: &[&[f64]],
    normal: [f64; 3],
    a: [f64; 3],
    b: [f64; 3],
    pre_sf: f64,
    safe_proj: bool,
    a_buf: &mut Vec<f64>,
    b_buf: &mut Vec<f64>,
) {
    let m = channels.first().map_or(0, |c| c.len());
    a_buf.clear();
    a_buf.resize(m, 0.0);
    b_buf.clear();
    b_buf.resize(m, 0.0);
    if safe_proj {
        for (sample, (dst_a, dst_b)) in a_buf.iter_mut().zip(b_buf.iter_mut()).enumerate() {
            let mut s = [0.0f64; 6];
            for (tensor, ch) in tensors.iter().zip(channels) {
                let Some(&f) = ch.get(sample) else { continue };
                for (dst, &src) in s.iter_mut().zip(tensor) {
                    *dst += f * src;
                }
            }
            let max_s = s.iter().fold(0.0f64, |acc, x| acc.max(x.abs()));
            if max_s > 0.0 && max_s.is_finite() {
                let unit = s.map(|x| x / max_s);
                let t = traction(&unit, normal);
                let scale = max_s * pre_sf;
                *dst_a = dot(a, t) * scale;
                *dst_b = dot(b, t) * scale;
            }
        }
    } else {
        for (tensor, ch) in tensors.iter().zip(channels) {
            let t = traction(tensor, normal);
            let ak = dot(a, t);
            let bk = dot(b, t);
            for ((dst_a, dst_b), &f) in a_buf.iter_mut().zip(b_buf.iter_mut()).zip(*ch) {
                *dst_a += f * ak;
                *dst_b += f * bk;
            }
        }
    }
}

/// Evaluate Findley damage and governing cycle along resolved shear direction `shear_dir` on
/// plane `normal`, reusing pre-allocated scratch buffers `sn_buf` and `ts_buf`.
#[allow(clippy::too_many_arguments)]
fn evaluate_direction(
    props: &Properties,
    k: f64,
    cal: f64,
    pre_sf: f64,
    post_sf: f64,
    safe_proj: bool,
    counting: Counting,
    tensors: &[[f64; 6]],
    channels: &[&[f64]],
    normal: [f64; 3],
    shear_dir: [f64; 3],
    sn_buf: &mut Vec<f64>,
    ts_buf: &mut Vec<f64>,
) -> PlaneEval {
    fill_projections(tensors, channels, normal, normal, shear_dir, pre_sf, safe_proj, sn_buf, ts_buf);
    // Normalize extreme finite histories before rainflow so `|a - b|` cannot overflow inside the
    // cycle counter even when `stress_factor >= 1.0`.
    let hist_max = sn_buf.iter().chain(ts_buf.iter()).fold(0.0f64, |acc, &x| acc.max(x.abs()));
    let rainflow_scale = if hist_max > 1e300 && hist_max.is_finite() {
        let inv = 1.0 / hist_max;
        for x in sn_buf.iter_mut() {
            *x *= inv;
        }
        for x in ts_buf.iter_mut() {
            *x *= inv;
        }
        hist_max
    } else {
        1.0
    };
    let scale = rainflow_scale * post_sf;
    let counted = rainflow_with_normal(ts_buf, sn_buf, counting);
    let mut out = PlaneEval::empty(normal, shear_dir, props.fatigue.endurance_limit.is_some());
    out.cycles = counted.len();
    for c in counted {
        let tau_a = (0.5 * c.range) * scale;
        let norm_max = c.normal_max * scale;
        let fp = tau_a + k * norm_max;
        let eq = if fp > 0.0 { fp / cal } else { 0.0 };
        let l = life(&props.fatigue, eq);
        out.damage += c.count / l.cycles;
        out.cycles_per_block += c.count;
        out.static_failure |= l.static_failure;
        out.extrapolated |= l.extrapolated;
        if let (Some(se), Some(worst_sf)) = (props.fatigue.endurance_limit, out.safety_factor.as_mut()) {
            let n_sf = if eq > 0.0 { se / eq } else { f64::INFINITY };
            *worst_sf = worst_sf.min(n_sf);
        }
        if eq > out.equivalent || (out.equivalent == 0.0 && fp > out.findley_parameter) {
            out.tau_amplitude = tau_a;
            out.normal_stress_max = norm_max;
            out.findley_parameter = fp;
            out.equivalent = eq;
        }
    }
    out
}

/// Precomputed `(cos(alpha_j), sin(alpha_j))` pairs for Stage 1 shear sweep.
fn shear_angles() -> [(f64, f64); SHEAR_DIRECTIONS] {
    let mut out = [(1.0, 0.0); SHEAR_DIRECTIONS];
    for (j, slot) in out.iter_mut().enumerate() {
        let a = (j as f64) * PI / (SHEAR_DIRECTIONS as f64);
        *slot = (libm::cos(a), libm::sin(a));
    }
    out
}

/// Evaluate all needed in-plane shear directions on `normal` during Stage 1. When shear on the
/// plane is purely 1D (planar stress state on an in-plane normal), only the single active shear
/// direction is evaluated.
#[allow(clippy::too_many_arguments)]
fn evaluate_normal<C>(
    props: &Properties,
    k: f64,
    cal: f64,
    pre_sf: f64,
    post_sf: f64,
    safe_proj: bool,
    counting: Counting,
    tensors: &[[f64; 6]],
    channels: &[&[f64]],
    normal: [f64; 3],
    angles: &[(f64, f64); SHEAR_DIRECTIONS],
    sn_buf: &mut Vec<f64>,
    ts_buf: &mut Vec<f64>,
    on_work: &mut dyn FnMut(usize) -> std::result::Result<(), C>,
) -> std::result::Result<PlaneEval, C> {
    let m = channels.first().map_or(0, |c| c.len());
    let (u, v) = tangent_basis(normal);
    let (mut max_u, mut max_v) = (0.0f64, 0.0f64);
    fill_projections(tensors, channels, normal, u, v, pre_sf, safe_proj, sn_buf, ts_buf);
    for (&su, &sv) in sn_buf.iter().zip(ts_buf.iter()) {
        max_u = max_u.max(su.abs());
        max_v = max_v.max(sv.abs());
    }
    let scale = max_u.max(max_v);
    let tol = PLANAR_SHEAR_ULPS * f64::EPSILON * scale;
    let single: Option<[f64; 3]> = if scale == 0.0 {
        return Ok(PlaneEval::empty(normal, u, props.fatigue.endurance_limit.is_some()));
    } else if max_v <= tol {
        Some(u)
    } else if max_u <= tol {
        Some(v)
    } else {
        None
    };

    let work_per_eval = m.saturating_mul(channels.len());
    if let Some(dir) = single {
        on_work(work_per_eval)?;
        return Ok(evaluate_direction(props, k, cal, pre_sf, post_sf, safe_proj, counting, tensors, channels, normal, dir, sn_buf, ts_buf));
    }

    let mut best = PlaneEval::empty(normal, u, props.fatigue.endurance_limit.is_some());
    for &(ca, sa) in angles {
        on_work(work_per_eval)?;
        let dir = [ca * u[0] + sa * v[0], ca * u[1] + sa * v[1], ca * u[2] + sa * v[2]];
        let cand = evaluate_direction(props, k, cal, pre_sf, post_sf, safe_proj, counting, tensors, channels, normal, dir, sn_buf, ts_buf);
        if cand.is_worse_than(&best) {
            best = cand;
        }
    }
    Ok(best)
}

/// Evaluate Findley multiaxial critical-plane fatigue at one material point across multiple linear
/// static stress tensors and their discrete time-ordered load-factor channels.
pub fn assess_findley_history(
    props: &Properties,
    k: f64,
    stress_factor: f64,
    counting: Counting,
    tensors: &[[f64; 6]],
    channels: &[&[f64]],
) -> Result<MultiaxialPoint> {
    match assess_findley_history_with_progress(props, k, stress_factor, counting, tensors, channels, &mut |_| Ok::<(), std::convert::Infallible>(()))
    {
        Ok(p) => Ok(p),
        Err(EvalError::Fem(e)) => Err(e),
        Err(EvalError::Stopped(never)) => match never {},
    }
}

/// [`assess_findley_history`] with a deterministic progress/cancellation callback invoked as work
/// units (`samples * channels.len()` per plane-direction rainflow evaluation) are dispatched.
pub fn assess_findley_history_with_progress<C>(
    props: &Properties,
    k: f64,
    stress_factor: f64,
    counting: Counting,
    tensors: &[[f64; 6]],
    channels: &[&[f64]],
    on_work: &mut dyn FnMut(usize) -> std::result::Result<(), C>,
) -> std::result::Result<MultiaxialPoint, EvalError<C>> {
    if !(k.is_finite() && (0.0..=MAX_FINDLEY_K).contains(&k)) {
        return Err(EvalError::Fem(Error::Invalid(format!("the Findley parameter k must be finite and within [0, {MAX_FINDLEY_K}], got {k}"))));
    }
    if !(stress_factor.is_finite() && stress_factor > 0.0 && stress_factor <= FatigueAssessment::MAX_STRESS_FACTOR) {
        return Err(EvalError::Fem(Error::Invalid(format!(
            "the stress factor must be above 0 and at most {}, got {stress_factor}",
            FatigueAssessment::MAX_STRESS_FACTOR
        ))));
    }
    if tensors.is_empty() || tensors.len() != channels.len() {
        return Err(EvalError::Fem(Error::Invalid("at least one channel is required and each channel must match a stress tensor".into())));
    }
    let m = channels.first().map_or(0, |c| c.len());
    if !(2..=MAX_HISTORY).contains(&m) {
        return Err(EvalError::Fem(Error::Invalid(format!("a multiaxial load history needs 2 to {MAX_HISTORY} samples, got {m}"))));
    }
    for (ci, (tensor, ch)) in tensors.iter().zip(channels).enumerate() {
        if ch.len() != m {
            return Err(EvalError::Fem(Error::Invalid(format!("channel {} has {} samples, expected {m} to match channel 1", ci + 1, ch.len()))));
        }
        if tensor.iter().any(|x| !x.is_finite()) {
            return Err(EvalError::Fem(Error::Invalid(format!("channel {} carries a non-finite stress component", ci + 1))));
        }
        for &f in *ch {
            if !(f.is_finite() && f.abs() <= MAX_FACTOR) {
                return Err(EvalError::Fem(Error::Invalid(format!("channel {} carries an invalid load factor {f}", ci + 1))));
            }
        }
    }

    let pre_sf = stress_factor.min(1.0);
    let post_sf = stress_factor.max(1.0);
    let safe_proj = pre_sf < 1.0 || projection_overflow_risk(tensors, channels);

    // Reconstruct the instantaneous stress tensor at every sample for the peak von Mises (yield)
    // and peak tensile principal stress (static overload) checks, and detect a steady load.
    let mut peak_vm = 0.0f64;
    let mut peak_tensile = f64::NEG_INFINITY;
    let mut first_tensor = [0.0f64; 6];
    let mut steady = true;
    for sample in 0..m {
        let mut s = [0.0f64; 6];
        for (tensor, ch) in tensors.iter().zip(channels) {
            let Some(&f) = ch.get(sample) else {
                return Err(EvalError::Fem(Error::Invalid(format!("load-factor sample {sample} out of range"))));
            };
            for (dst, &src) in s.iter_mut().zip(tensor) {
                *dst += f * src;
            }
        }
        if s.iter().any(|x| !x.is_finite()) {
            return Err(EvalError::Fem(Error::Invalid(format!("the superposed stress is non-finite at sample {sample}"))));
        }
        if sample == 0 {
            first_tensor = s;
        } else if s != first_tensor {
            steady = false;
        }
        let max_s = s.iter().fold(0.0f64, |acc, x| acc.max(x.abs()));
        let (vm, s1) = if max_s > 0.0 && max_s.is_finite() {
            let unit = s.map(|x| x / max_s);
            // Apply any reducing stress factor before restoring normalized peaks so scaled finite
            // tensors never overflow to infinity.
            let scaled_max = max_s * pre_sf;
            (von_mises(&unit) * scaled_max * post_sf, principal(&unit)[0] * scaled_max * post_sf)
        } else {
            (0.0, 0.0)
        };
        if vm > peak_vm {
            peak_vm = vm;
        }
        if s1 > peak_tensile {
            peak_tensile = s1;
        }
    }

    let cal = findley_calibration(k);
    let endurance = props.fatigue.endurance_limit.is_some();

    let mut best = PlaneEval::empty([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], endurance);
    if !steady {
        let normals = hemisphere_normals();
        let angles = shear_angles();
        let mut sn_buf = Vec::with_capacity(m);
        let mut ts_buf = Vec::with_capacity(m);
        let mut scored: Vec<PlaneEval> = Vec::with_capacity(normals.len());

        for n in normals {
            let eval = evaluate_normal(
                props,
                k,
                cal,
                pre_sf,
                post_sf,
                safe_proj,
                counting,
                tensors,
                channels,
                n,
                &angles,
                &mut sn_buf,
                &mut ts_buf,
                on_work,
            )
            .map_err(EvalError::Stopped)?;
            scored.push(eval);
        }

        // Deterministic sort: worst first, breaking exact ties lexicographically by canonical
        // plane normal so results never depend on order noise.
        scored.sort_by(|a, b| {
            if a.is_worse_than(b) {
                std::cmp::Ordering::Less
            } else if b.is_worse_than(a) {
                std::cmp::Ordering::Greater
            } else {
                a.normal[0]
                    .total_cmp(&b.normal[0])
                    .then_with(|| a.normal[1].total_cmp(&b.normal[1]))
                    .then_with(|| a.normal[2].total_cmp(&b.normal[2]))
            }
        });

        let sep = libm::cos(FRAC_PI_8);
        let mut seeds: Vec<PlaneEval> = Vec::with_capacity(REFINE_SEEDS);
        for item in &scored {
            if seeds.iter().all(|s| dot(item.normal, s.normal).abs() < sep) {
                seeds.push(*item);
                if seeds.len() == REFINE_SEEDS {
                    break;
                }
            }
        }
        if let Some(&top) = seeds.first() {
            best = top;
        }

        // Stage 2: bounded compass tangent-plane and in-plane shear-angle refinement around each
        // distinct local maximum seed.
        for seed in seeds {
            let mut cur = seed;
            let mut step = PI / (2.0 * f64::from(1u32 << OCTAHEDRON_LEVEL));
            for _ in 0..REFINE_HALVINGS {
                let c_step = libm::cos(step);
                let s_step = libm::sin(step);
                for _ in 0..MAX_MOVES_PER_STEP {
                    let mut improved = false;
                    let (u, v) = tangent_basis(cur.normal);
                    let w = cross(cur.normal, cur.shear_dir);
                    let mut candidates: [([f64; 3], [f64; 3]); 6] = [([0.0; 3], [0.0; 3]); 6];
                    let mut count = 0usize;
                    for (du, dv) in [(step, 0.0), (-step, 0.0), (0.0, step), (0.0, -step)] {
                        let raw_n =
                            [cur.normal[0] + du * u[0] + dv * v[0], cur.normal[1] + du * u[1] + dv * v[1], cur.normal[2] + du * u[2] + dv * v[2]];
                        if let Some(nn) = normalize(raw_n) {
                            let ds = dot(cur.shear_dir, nn);
                            let raw_s = [cur.shear_dir[0] - ds * nn[0], cur.shear_dir[1] - ds * nn[1], cur.shear_dir[2] - ds * nn[2]];
                            if let Some(ps) = normalize(raw_s)
                                && let Some(slot) = candidates.get_mut(count)
                            {
                                *slot = (nn, ps);
                                count += 1;
                            }
                        }
                    }
                    for sign in [1.0, -1.0] {
                        let raw_s = [
                            c_step * cur.shear_dir[0] + sign * s_step * w[0],
                            c_step * cur.shear_dir[1] + sign * s_step * w[1],
                            c_step * cur.shear_dir[2] + sign * s_step * w[2],
                        ];
                        if let Some(ps) = normalize(raw_s)
                            && let Some(slot) = candidates.get_mut(count)
                        {
                            *slot = (cur.normal, ps);
                            count += 1;
                        }
                    }
                    if let Some(slice) = candidates.get(..count) {
                        let work_per_eval = m.saturating_mul(channels.len());
                        for &(nn, ps) in slice {
                            on_work(work_per_eval).map_err(EvalError::Stopped)?;
                            let cand = evaluate_direction(
                                props,
                                k,
                                cal,
                                pre_sf,
                                post_sf,
                                safe_proj,
                                counting,
                                tensors,
                                channels,
                                nn,
                                ps,
                                &mut sn_buf,
                                &mut ts_buf,
                            );
                            if cand.is_worse_than(&cur) {
                                cur = cand;
                                improved = true;
                            }
                        }
                    }
                    if !improved {
                        break;
                    }
                }
                step *= 0.5;
            }
            if cur.is_worse_than(&best) {
                best = cur;
            }
        }
    }

    let mut damage = best.damage;
    let mut static_failure = best.static_failure;
    let mut safety_factor = best.safety_factor;
    let mut strength_factor = None;

    if let Some(su) = props.ultimate()
        && peak_tensile >= su
    {
        static_failure = true;
        let n_str = su / peak_tensile;
        strength_factor = Some(n_str);
        safety_factor = safety_factor.map(|sf| sf.min(n_str));
    }
    if static_failure {
        damage = damage.max(1.0 / MIN_LIFE);
    }
    let life_out = if static_failure {
        0.0
    } else if damage > 0.0 {
        1.0 / damage
    } else {
        f64::INFINITY
    };

    Ok(MultiaxialPoint {
        damage,
        life: life_out,
        safety_factor,
        strength_factor,
        critical_plane: canonical_normal(best.normal),
        shear_direction: best.shear_dir,
        tau_amplitude: best.tau_amplitude,
        normal_stress_max: best.normal_stress_max,
        findley_parameter: best.findley_parameter,
        equivalent: best.equivalent,
        peak_von_mises: peak_vm,
        peak_tensile,
        cycles: best.cycles,
        cycles_per_block: best.cycles_per_block,
        static_failure,
        extrapolated: best.extrapolated,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fatigue::{Cycle, assess};
    use fieldcraft_model::{Fatigue, MeanStress, SnCurve, Strength};

    const STRENGTH: Strength = Strength { yield_strength: 600.0, ultimate: Some(800.0) };

    fn basquin(endurance: Option<f64>) -> Properties {
        Properties {
            fatigue: Fatigue { curve: SnCurve::Basquin { coefficient: 1000.0, exponent: -0.1 }, endurance_limit: endurance },
            strength: Some(STRENGTH),
        }
    }

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol * b.abs().max(1e-300)
    }

    fn rot_matrix(a: f64, b: f64, g: f64) -> [[f64; 3]; 3] {
        let (ca, sa) = (libm::cos(a), libm::sin(a));
        let (cb, sb) = (libm::cos(b), libm::sin(b));
        let (cg, sg) = (libm::cos(g), libm::sin(g));
        [
            [ca * cb, ca * sb * sg - sa * cg, ca * sb * cg + sa * sg],
            [sa * cb, sa * sb * sg + ca * cg, sa * sb * cg - ca * sg],
            [-sb, cb * sg, cb * cg],
        ]
    }

    fn rotate_tensor(s: &[f64; 6], q: &[[f64; 3]; 3]) -> [f64; 6] {
        let m = [[s[0], s[3], s[4]], [s[3], s[1], s[5]], [s[4], s[5], s[2]]];
        let mut qm = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                qm[i][j] = (0..3).map(|k| q[i][k] * m[k][j]).sum();
            }
        }
        let mut r = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                r[i][j] = (0..3).map(|k| qm[i][k] * q[j][k]).sum();
            }
        }
        [r[0][0], r[1][1], r[2][2], r[0][1], r[0][2], r[1][2]]
    }

    #[test]
    fn hemisphere_has_exact_octahedron_count_and_axes() {
        let normals = hemisphere_normals();
        assert_eq!(normals.len(), HEMISPHERE_NORMALS);
        assert_eq!(normals.len(), 129);
        for n in &normals {
            assert!((dot(*n, *n) - 1.0).abs() < 1e-14);
        }
        for axis in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] {
            assert!(normals.iter().any(|n| dot(*n, axis).abs() > 1.0 - 1e-14), "missing axis {axis:?}");
        }
        let s2 = std::f64::consts::FRAC_1_SQRT_2;
        assert!(normals.iter().any(|n| dot(*n, [s2, s2, 0.0]).abs() > 1.0 - 1e-14), "missing 45-degree plane");
        for i in 0..normals.len() {
            for j in (i + 1)..normals.len() {
                assert!(dot(normals[i], normals[j]).abs() < 1.0 - 1e-9, "antipodal or duplicate pair {i}/{j}");
            }
        }
    }

    #[test]
    fn findley_uniaxial_and_torsion_match_closed_form() {
        let props = basquin(Some(150.0));
        let axial = [200.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let shear = [0.0, 0.0, 0.0, 100.0, 0.0, 0.0];
        let rev = [1.0, -1.0];
        let single =
            assess(&props, MeanStress::Uncorrected, 1.0, (200.0, false), &[Cycle { range: 2.0, mean: 0.0, count: 1.0 }], (-1.0, 1.0)).unwrap();

        for k in [0.0, 0.2, 0.3, 0.5, 1.0] {
            let uni = assess_findley_history(&props, k, 1.0, Counting::Repeated, &[axial], &[&rev]).unwrap();
            assert!(close(uni.equivalent, 200.0, 1e-11), "k={k}: {uni:?}");
            assert!(close(uni.life, single.life, 1e-10), "k={k}: {uni:?}");
            assert!(close(uni.safety_factor.unwrap(), 0.75, 1e-11), "k={k}: {uni:?}");

            let tor = assess_findley_history(&props, k, 1.0, Counting::Repeated, &[shear], &[&rev]).unwrap();
            let expected_tor_eq = 100.0 * findley_axial_to_torsion_ratio(k);
            assert!(close(tor.equivalent, expected_tor_eq, 1e-11), "k={k}: {tor:?}");
            assert!(close(tor.findley_parameter, 100.0 * (1.0 + k * k).sqrt(), 1e-11), "k={k}: {tor:?}");
        }
    }

    #[test]
    fn findley_in_phase_and_out_of_phase_match_closed_form() {
        let props = basquin(Some(150.0));
        let axial = [200.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let shear = [0.0, 0.0, 0.0, 100.0, 0.0, 0.0];
        let k = 0.3;
        let cal = findley_calibration(k);

        // In-phase (phi = 0): FP = 100 (k + sqrt(2(1 + k^2))).
        let in_phase = assess_findley_history(&props, k, 1.0, Counting::Repeated, &[axial, shear], &[&[1.0, -1.0], &[1.0, -1.0]]).unwrap();
        let fp_in = 100.0 * (k + (2.0 * (1.0 + k * k)).sqrt());
        assert!(close(in_phase.findley_parameter, fp_in, 1e-11), "{in_phase:?}");
        assert!(close(in_phase.equivalent, fp_in / cal, 1e-11), "{in_phase:?}");

        // 90-degree out-of-phase: exact critical plane n* = (1, 0, 0), tau_a = 100, sigma_n,max = 200, FP = 160.
        let out_phase =
            assess_findley_history(&props, k, 1.0, Counting::Repeated, &[axial, shear], &[&[1.0, 0.0, -1.0, 0.0], &[0.0, 1.0, 0.0, -1.0]]).unwrap();
        assert!(dot(out_phase.critical_plane, [1.0, 0.0, 0.0]).abs() > 1.0 - 1e-12, "{out_phase:?}");
        assert!(close(out_phase.tau_amplitude, 100.0, 1e-12));
        assert!(close(out_phase.normal_stress_max, 200.0, 1e-12));
        assert!(close(out_phase.findley_parameter, 160.0, 1e-12));
        assert!(close(out_phase.equivalent, 160.0 / cal, 1e-12));
        let expected_life = 0.5 * libm::pow((160.0 / cal) / 1000.0, -10.0);
        assert!(close(out_phase.life, expected_life, 1e-11));

        // 90-degree out-of-phase + static tensile mean 100 MPa: exact n* = (1, 0, 0), FP = 190.
        let with_mean =
            assess_findley_history(&props, k, 1.0, Counting::Repeated, &[axial, shear], &[&[1.5, 0.5, -0.5, 0.5], &[0.0, 1.0, 0.0, -1.0]]).unwrap();
        assert!(dot(with_mean.critical_plane, [1.0, 0.0, 0.0]).abs() > 1.0 - 1e-12, "{with_mean:?}");
        assert!(close(with_mean.findley_parameter, 190.0, 1e-12));
        assert!(close(with_mean.equivalent, 190.0 / cal, 1e-12));
    }

    #[test]
    fn findley_is_invariant_under_3d_rotations() {
        let props = basquin(Some(150.0));
        let axial = [200.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let shear = [0.0, 0.0, 0.0, 100.0, 0.0, 0.0];
        let k = 0.3;
        let q = rot_matrix(0.65, 0.92, 0.33);
        let r_axial = rotate_tensor(&axial, &q);
        let r_shear = rotate_tensor(&shear, &q);

        let base =
            assess_findley_history(&props, k, 1.0, Counting::Repeated, &[axial, shear], &[&[1.0, 0.0, -1.0, 0.0], &[0.0, 1.0, 0.0, -1.0]]).unwrap();
        let rot = assess_findley_history(&props, k, 1.0, Counting::Repeated, &[r_axial, r_shear], &[&[1.0, 0.0, -1.0, 0.0], &[0.0, 1.0, 0.0, -1.0]])
            .unwrap();
        assert!(close(rot.equivalent, base.equivalent, 1e-11), "{rot:?} vs {base:?}");
        assert!(close(rot.life, base.life, 1e-10), "{rot:?} vs {base:?}");
        // The rotated critical plane is Q * (1, 0, 0) = first column of Q.
        let expected_n = [q[0][0], q[1][0], q[2][0]];
        assert!(dot(rot.critical_plane, expected_n).abs() > 1.0 - 1e-10, "{:?} vs {expected_n:?}", rot.critical_plane);
    }

    #[test]
    fn rainflow_with_normal_captures_out_of_phase_peaks_without_leaking_outer_peaks() {
        // Non-turning shear instants carrying the normal-stress peak.
        let cycs = rainflow_with_normal(&[0.0, 100.0, 0.0, -100.0], &[200.0, 0.0, -200.0, 0.0], Counting::Repeated);
        assert_eq!(cycs, vec![NormalCycle { range: 200.0, normal_max: 200.0, count: 1.0 }]);

        // Trailing shear plateau carrying the normal-stress peak (Once mode).
        let plateau = rainflow_with_normal(&[0.0, 100.0, 100.0], &[0.0, 0.0, 250.0], Counting::Once);
        assert_eq!(plateau, vec![NormalCycle { range: 100.0, normal_max: 250.0, count: 0.5 }]);

        // Inner cycle (20 <-> 40) must NOT inherit the outer cycle's normal peak (300 at tau = -100).
        let nested = rainflow_with_normal(&[0.0, 100.0, 20.0, 40.0, -100.0, 0.0], &[0.0, 50.0, 50.0, 50.0, 300.0, 0.0], Counting::Repeated);
        assert_eq!(nested.len(), 2, "{nested:?}");
        let inner = nested.iter().find(|c| close(c.range, 20.0, 1e-12)).unwrap();
        let outer = nested.iter().find(|c| close(c.range, 200.0, 1e-12)).unwrap();
        assert!(close(inner.normal_max, 50.0 + 250.0 / 7.0, 1e-12), "{inner:?}");
        assert!(close(outer.normal_max, 300.0, 1e-12), "{outer:?}");

        // Multiple inner cycles closing inside the same final descending segment (70 -> -100):
        // the fractional return segment must be preserved so the range-60 cycle interpolates from
        // the range-40 crossing (30, 300*40/170) to 20 -> 300*50/170, not the full sample at -100.
        let multi_split = rainflow_with_normal(&[100.0, 20.0, 80.0, 30.0, 70.0, -100.0], &[0.0, 0.0, 0.0, 0.0, 0.0, 300.0], Counting::Repeated);
        assert_eq!(multi_split.len(), 3, "{multi_split:?}");
        let c40 = multi_split.iter().find(|c| close(c.range, 40.0, 1e-12)).unwrap();
        let c60 = multi_split.iter().find(|c| close(c.range, 60.0, 1e-12)).unwrap();
        let c200 = multi_split.iter().find(|c| close(c.range, 200.0, 1e-12)).unwrap();
        assert!(close(c40.normal_max, 300.0 * 40.0 / 170.0, 1e-12), "{c40:?}");
        assert!(close(c60.normal_max, 300.0 * 50.0 / 170.0, 1e-12), "{c60:?}");
        assert!(close(c200.normal_max, 300.0, 1e-12), "{c200:?}");

        // Repeating block with a boundary plateau peak must be rotation-invariant.
        let rot_a = rainflow_with_normal(&[100.0, -100.0, 100.0, 100.0], &[0.0, 0.0, 0.0, 300.0], Counting::Repeated);
        let rot_b = rainflow_with_normal(&[100.0, 100.0, -100.0, 100.0], &[300.0, 0.0, 0.0, 0.0], Counting::Repeated);
        assert_eq!(rot_a, vec![NormalCycle { range: 200.0, normal_max: 300.0, count: 1.0 }]);
        assert_eq!(rot_b, vec![NormalCycle { range: 200.0, normal_max: 300.0, count: 1.0 }]);

        // Nested minor loop touching the repeating-block starting extremum must preserve its
        // normal-stress peak in the enclosing outermost cycle across every cyclic rotation.
        let base_tau = [100.0, -100.0, 0.0, -100.0];
        let base_norm = [0.0, 0.0, 300.0, 0.0];
        for shift in 0..base_tau.len() {
            let mut t = base_tau;
            let mut n = base_norm;
            t.rotate_left(shift);
            n.rotate_left(shift);
            let mut cycs = rainflow_with_normal(&t, &n, Counting::Repeated);
            cycs.sort_by(|a, b| a.range.total_cmp(&b.range));
            assert_eq!(
                cycs,
                vec![NormalCycle { range: 100.0, normal_max: 300.0, count: 1.0 }, NormalCycle { range: 200.0, normal_max: 300.0, count: 1.0 }],
                "shift={shift}: {cycs:?}"
            );
        }

        // Two sibling minor loops touching the starting extremum must not leak normal peaks into
        // each other, while the enclosing outermost cycle inherits the peak from both.
        let sib_tau = [100.0, -100.0, 0.0, -100.0, 50.0, -100.0];
        let sib_norm = [0.0, 0.0, 300.0, 0.0, 0.0, 0.0];
        for shift in 0..sib_tau.len() {
            let mut t = sib_tau;
            let mut n = sib_norm;
            t.rotate_left(shift);
            n.rotate_left(shift);
            let mut cycs = rainflow_with_normal(&t, &n, Counting::Repeated);
            cycs.sort_by(|a, b| a.range.total_cmp(&b.range));
            assert_eq!(
                cycs,
                vec![
                    NormalCycle { range: 100.0, normal_max: 300.0, count: 1.0 },
                    NormalCycle { range: 150.0, normal_max: 0.0, count: 1.0 },
                    NormalCycle { range: 200.0, normal_max: 300.0, count: 1.0 },
                ],
                "sib shift={shift}: {cycs:?}"
            );
        }

        // Two distinct outermost cycles in one block must keep their own normal-stress peaks.
        let two_outer = rainflow_with_normal(&[100.0, -100.0, 100.0, -100.0], &[0.0, 300.0, 0.0, 0.0], Counting::Repeated);
        assert_eq!(
            two_outer,
            vec![NormalCycle { range: 200.0, normal_max: 300.0, count: 1.0 }, NormalCycle { range: 200.0, normal_max: 0.0, count: 1.0 }]
        );

        // Purely compressive cycle with no trailing plateau must keep its negative normal_max.
        let comp = rainflow_with_normal(&[100.0, -100.0, 100.0], &[-50.0, -50.0, -50.0], Counting::Repeated);
        assert_eq!(comp, vec![NormalCycle { range: 200.0, normal_max: -50.0, count: 1.0 }]);

        // Two-block out-of-phase history: 2 cycles at 1.5x + 3 cycles at 1.0x.
        let props = basquin(Some(150.0));
        let axial = [200.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let shear = [0.0, 0.0, 0.0, 100.0, 0.0, 0.0];
        let mut ch_s = Vec::new();
        let mut ch_a = Vec::new();
        for _ in 0..2 {
            ch_s.extend([1.5, 0.0, -1.5, 0.0]);
            ch_a.extend([0.0, 1.5, 0.0, -1.5]);
        }
        for _ in 0..3 {
            ch_s.extend([1.0, 0.0, -1.0, 0.0]);
            ch_a.extend([0.0, 1.0, 0.0, -1.0]);
        }
        let two_block = assess_findley_history(&props, 0.3, 1.0, Counting::Repeated, &[axial, shear], &[&ch_a, &ch_s]).unwrap();
        let s90 = 160.0 / findley_calibration(0.3);
        let hand_damage = 2.0 / life(&props.fatigue, 1.5 * s90).cycles + 3.0 / life(&props.fatigue, s90).cycles;
        assert!(close(two_block.damage, hand_damage, 1e-11), "{two_block:?} vs {hand_damage}");
        assert!(close(two_block.life, 1.0 / hand_damage, 1e-11));
        assert!(close(two_block.cycles_per_block, 5.0, 1e-12));
    }

    #[test]
    fn steady_load_endurance_safety_factor_and_static_overload_work() {
        let props = basquin(Some(300.0));
        let axial = [200.0, 0.0, 0.0, 0.0, 0.0, 0.0];

        // Steady load below S_u: zero fatigue damage, infinite life, no phantom cycles.
        let steady = assess_findley_history(&props, 0.3, 1.0, Counting::Repeated, &[axial], &[&[2.0, 2.0, 2.0]]).unwrap();
        assert_eq!(steady.damage, 0.0);
        assert_eq!(steady.life, f64::INFINITY);
        assert!(!steady.static_failure);
        assert!(close(steady.peak_von_mises, 400.0, 1e-12));

        // Steady static overload past S_u = 800: static failure, life 0, damage >= 2, strength_factor = 0.8.
        let overload = assess_findley_history(&props, 0.3, 1.0, Counting::Repeated, &[axial], &[&[5.0, 5.0]]).unwrap();
        assert!(overload.static_failure && overload.life == 0.0 && overload.damage >= 2.0);
        assert!(close(overload.strength_factor.unwrap(), 0.8, 1e-12));
        assert!(close(overload.safety_factor.unwrap(), 0.8, 1e-12));

        // Below endurance limit (S_e = 300, sigma_a = 200): zero damage everywhere, still finds
        // the critical plane and safety factor 300 / 200 = 1.5.
        let safe = assess_findley_history(&props, 0.3, 1.0, Counting::Repeated, &[axial], &[&[1.0, -1.0]]).unwrap();
        assert_eq!(safe.damage, 0.0);
        assert_eq!(safe.life, f64::INFINITY);
        assert!(close(safe.equivalent, 200.0, 1e-11));
        assert!(close(safe.safety_factor.unwrap(), 1.5, 1e-11));
    }

    #[test]
    fn hostile_kernel_inputs_are_refused() {
        let props = basquin(None);
        let axial = [200.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let rev = [1.0, -1.0];
        assert!(assess_findley_history(&props, -0.1, 1.0, Counting::Repeated, &[axial], &[&rev]).is_err());
        assert!(assess_findley_history(&props, f64::NAN, 1.0, Counting::Repeated, &[axial], &[&rev]).is_err());
        assert!(assess_findley_history(&props, MAX_FINDLEY_K + 1.0, 1.0, Counting::Repeated, &[axial], &[&rev]).is_err());
        assert!(assess_findley_history(&props, 0.3, 0.0, Counting::Repeated, &[axial], &[&rev]).is_err());
        assert!(assess_findley_history(&props, 0.3, 101.0, Counting::Repeated, &[axial], &[&rev]).is_err());
        assert!(assess_findley_history(&props, 0.3, 1.0, Counting::Repeated, &[], &[]).is_err());
        assert!(assess_findley_history(&props, 0.3, 1.0, Counting::Repeated, &[axial], &[&[1.0]]).is_err());
        assert!(assess_findley_history(&props, 0.3, 1.0, Counting::Repeated, &[axial, axial], &[&[1.0, -1.0], &[1.0, 0.0, -1.0]]).is_err());
        assert!(assess_findley_history(&props, 0.3, 1.0, Counting::Repeated, &[[f64::NAN; 6]], &[&rev]).is_err());
        assert!(assess_findley_history(&props, 0.3, 1.0, Counting::Repeated, &[axial], &[&[f64::INFINITY, 0.0]]).is_err());
        // Overflowing superposed stress must be refused instead of clamping to zero.
        let overflow = assess_findley_history(&props, 0.3, 1.0, Counting::Repeated, &[[1e300, 0.0, 0.0, 0.0, 0.0, 0.0]], &[&[1e9, 1e9]]);
        assert!(matches!(overflow, Err(Error::Invalid(_))), "{overflow:?}");
        let huge = assess_findley_history(&props, 0.3, 1.0, Counting::Repeated, &[[1e300, 0.0, 0.0, 1e300, 0.0, 0.0]], &[&rev]).unwrap();
        assert!(huge.static_failure && huge.damage >= 2.0 && huge.life == 0.0);
    }

    #[test]
    fn extreme_cancelling_and_scaled_stress_inputs_stay_accurate() {
        let props = basquin(Some(300.0));
        let rev = [1.0, -1.0];

        // 1. Extreme cancelling tensors must yield the same damage as the residual single tensor
        // instead of producing NaN projections and zero damage.
        let big = [1e308, 1e308, 0.0, 1e308, 0.0, 0.0];
        let neg_big = [-1e308, -1e308, 0.0, -1e308, 0.0, 0.0];
        let axial = [200.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let cancelling = assess_findley_history(&props, 0.3, 1.0, Counting::Repeated, &[big, neg_big, axial], &[&rev, &rev, &rev]).unwrap();
        let single = assess_findley_history(&props, 0.3, 1.0, Counting::Repeated, &[axial], &[&rev]).unwrap();
        assert!(close(cancelling.equivalent, single.equivalent, 1e-11), "{cancelling:?} vs {single:?}");
        assert!(close(cancelling.safety_factor.unwrap(), single.safety_factor.unwrap(), 1e-11));

        // 2. Reducing stress_factor must apply before peak von Mises / principal scaling overflows.
        let scaled_steady = assess_findley_history(&props, 0.3, 1e-306, Counting::Repeated, &[[1e308; 6]], &[&[1.0, 1.0]]).unwrap();
        assert!(!scaled_steady.static_failure, "{scaled_steady:?}");
        assert_eq!(scaled_steady.damage, 0.0);
        assert_eq!(scaled_steady.life, f64::INFINITY);
        assert!(close(scaled_steady.peak_tensile, 300.0, 1e-12), "{scaled_steady:?}");

        // 3. Reducing stress_factor must apply before rainflow computes `|tau_max - tau_min|`.
        let scaled_shear = assess_findley_history(&props, 0.3, 1e-306, Counting::Repeated, &[[0.0, 0.0, 0.0, 1e308, 0.0, 0.0]], &[&rev]).unwrap();
        let eq_shear = assess_findley_history(&props, 0.3, 1.0, Counting::Repeated, &[[0.0, 0.0, 0.0, 100.0, 0.0, 0.0]], &[&rev]).unwrap();
        assert!(!scaled_shear.static_failure, "{scaled_shear:?}");
        assert_eq!(scaled_shear.damage, 0.0);
        assert_eq!(scaled_shear.life, f64::INFINITY);
        assert!(close(scaled_shear.tau_amplitude, eq_shear.tau_amplitude, 1e-12), "{scaled_shear:?} vs {eq_shear:?}");
        assert!(close(scaled_shear.equivalent, eq_shear.equivalent, 1e-12));

        // 4. Extreme finite history with stress_factor = 1.0 must not overflow rainflow range.
        // For Findley k = 0.3 under pure shear τ = 1e308, the critical plane rotates by atan(k)/2,
        // giving τ_amp = τ / √(1 + k²) and F = √(1 + k²) · τ.
        let max_shear = assess_findley_history(&props, 0.3, 1.0, Counting::Repeated, &[[0.0, 0.0, 0.0, 1e308, 0.0, 0.0]], &[&rev]).unwrap();
        let findley_scale = (1.0_f64 + 0.3_f64 * 0.3_f64).sqrt();
        assert!(max_shear.static_failure && max_shear.damage >= 2.0 && max_shear.life == 0.0);
        assert!(max_shear.tau_amplitude.is_finite() && close(max_shear.tau_amplitude, 1e308 / findley_scale, 1e-6), "{max_shear:?}");
        assert!(max_shear.findley_parameter.is_finite() && close(max_shear.findley_parameter, 1e308 * findley_scale, 1e-9), "{max_shear:?}");
    }
}
