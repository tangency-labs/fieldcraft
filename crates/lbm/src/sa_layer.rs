//! The first link of the Spalart–Allmaras wall law on Han's on-node wall ([`crate::Flow::set_sa_first_link`]): the
//! first fluid node's momentum viscosity set so that the lattice steps the velocity from the first node to the
//! second by the law's own layer, not by the trapezoid rule on the two nodes' values.
//!
//! # Sources
//! - P. R. Spalart, S. R. Allmaras, *A one-equation turbulence model for aerodynamic flows*, AIAA-92-0439, 1992
//!   (doi:10.2514/6.1992-439): the model and its constants; the layer's ν̃ = κ u_τ y at constant stress
//!   ([`crate::sa_law`]).
//! - The lattice's steady link identity below is derived here for the regularized collision with Guo forcing (the
//!   same derivation, for the whole column, is in `tests/sa_wall_channel.rs`). For constant stress it is the
//!   harmonic mean of the two nodes' viscosities, the face diffusivity of two control volumes in series
//!   (S. V. Patankar, *Numerical Heat Transfer and Fluid Flow*, Hemisphere, 1980, §4.2-3).
//! - The first-order taper of ν̃ in a layer whose stress varies, and the rule built on it, are due to the
//!   contributor of #1131; the taper is derived below from the model's equation.
//!
//! # The steady link identity
//! In a steady layer along x (u = (u, 0, 0), body force F = ρ a along x, ρ uniform) number the rows j from the
//! wall node (j = 0). Let `a_j = f(1,1,0) − f(−1,1,0)` and `b_j = f(1,−1,0) − f(−1,−1,0)`, `Π = a − b = Σ c_x c_y f`
//! and `Q = a + b`. The regularized collision rebuilds the non-equilibrium part from Π alone, so `Π* = (1 − ω_j) Π`
//! and `Q* = ρ u/3 + F/6` (in the steady layer the force's u_x F_y + u_y F_x and the third-order part
//! u_x Π_yy + 2 u_y Π_xy are 0). The x-momentum flux up through the plane j + ½ is `a*_j − b*_{j+1}`
//! `= −(ρ/6)(u_{j+1} − u_j) + ½ (Π*_j + Π*_{j+1})`. Steady, it is `−ρ T_{j+½}`, the total stress, which falls by
//! `a` per row; the two plane fluxes of row j sum to `Π_j + Π*_j`, so `(1 − ω_j/2)(−Π_j) = ρ T_j` and
//! `Π*_j = −ρ T_j (1 − 1/(6 ν_j))`, `ν_j = (1/ω_j − ½)/3` the row's viscosity ν + ν_t. Then
//!
//! ```text
//! u_{j+1} − u_j = ½ (T_j / ν_j + T_{j+1} / ν_{j+1})
//! ```
//!
//! the trapezoid rule on the node values of the shear T/ν, exactly, for any ν_j. At the wall node Han's eq. 14
//! closes row 1 with the same form, so the link from node 1 to node 2 is `½ (T₁/ν₁ + T₂/ν₂)` with
//! `T_y = u_τ² − a_∥ y` (y in cells from the node plane, u_τ² the wall's stress per unit density, a_∥ the body
//! acceleration along it). Where ν_t ≫ ν the layer has ν ∝ y and the trapezoid rule on 1/y is high by 8.2, 2.8 and
//! 1.4 % on the links 1, 2 and 3: an error per row, not per Δx, which refinement does not remove while node 1 lies
//! above the viscous sublayer.
//!
//! # The rule
//! The law's own increment over the first link is ΔU* = ∫₁² T(y) / (ν + ν_t(y)) dy, ν_t the model's on the
//! layer's ν̃. Setting the first node's viscosity to
//!
//! ```text
//! ν₁* = T₁ / (2 ΔU* − T₂ / ν₂)
//! ```
//!
//! makes the identity's step equal ΔU*. ν̃ (its transport and the wall law's ν̃₁ = κ u_τ), the traction and every
//! other node are untouched; the first node relaxes with ν₁*.
//!
//! **The layer's ν̃.** At constant stress ν̃ = κ u_τ y solves the model's equation to the wall ([`crate::sa_law`]).
//! With the stress u_τ² (1 + β y), β = −a_∥/u_τ², the model's ν̃ follows it: at large χ (ν_t = ν̃, S̃ = Ω =
//! T/ν̃, f_t2 = 0) ν̃ = κ u_τ y (1 + a β y) + O(y³) solves the steady equation, order y⁰ being the identity
//! c_w1 = c_b1/κ² + (1 + c_b2)/σ and order y¹
//!
//! ```text
//! c_b1 − c_w1 κ² [f_w'(1) (2a − 1) + 2a] + (κ²/σ) [4a (1 + c_b2) + 2a] = 0
//! ```
//!
//! (r = ν̃²/(T κ² y²) = 1 + (2a − 1) β y; f_w'(1) = (1 + 5 c_w2) c_w3⁶/(1 + c_w3⁶)), linear in a:
//! a = 0.9058 from the model's constants alone ([`taper`]). Where χ is small βy is y⁺/Re_τ-small and the taper
//! does not matter.
//!
//! **The integral.** The integrand is analytic on the link; its nearest singularities are the zeros of
//! ν + ν_t, χ⁴ + χ³ + c_v1³ = 0 at κ y⁺ = 6.93 ± 7.47 i and −8.15 ± 7.46 i (the law's quartic, [`crate::sa_law`]).
//! For the interval [y₁, 2 y₁] they lie outside the Bernstein ellipse of parameter ρ = 4.38 at worst (at y₁⁺ ≈
//! 11), so the n-point Gauss–Legendre error falls as ρ^(−2n) (L. N. Trefethen, *Approximation Theory and
//! Approximation Practice*, SIAM 2013, Theorem 19.3): [`GAUSS_POINTS`].
//!
//! # Where it holds
//! Steady, unidirectional flow along plane walls under a body force, the regularized collision: the identity's
//! premises. The on-node wall runs only on box faces with the box periodic along them, so the mean pressure gradient
//! along the wall is 0 and the body force is the layer's whole stress gradient; it refuses heat, so the first node's
//! viscosity never reaches an eddy thermal diffusivity. A node keeps the model's own ν_t where the rule has no
//! positive answer: no wall stress, a stress that changes sign by node 2, a taper that does (1 + 2aβ ≤ 0), or
//! 2ΔU* ≤ T₂/ν₂ (counted, [`crate::Flow::sa_first_link_report`]).

use crate::sa::{C_B1, C_B2, C_W2, C_W3, KAPPA, SIGMA, c_w1};
use std::sync::OnceLock;

/// Gauss–Legendre points of the link's integral: ρ^(−2n) ≤ ε needs n ≥ ln(1/ε) / (2 ln 4.38) = 12.2 at the worst ρ
/// (module docs); four more leave 4.38⁸ ≈ 1.4·10⁵ for the theorem's factor (64/15) M / (ρ² − 1).
pub const GAUSS_POINTS: usize = 16;

/// a of the taper ν̃ = κ u_τ y (1 + a β y) (module docs), from the model's constants: 0.9058.
pub fn taper() -> f64 {
    let k2 = KAPPA * KAPPA;
    let c6 = fieldcraft_model::powi(C_W3, 6);
    // f_w'(1): g = r + c_w2 (r⁶ − r) has g'(1) = 1 + 5 c_w2, and f_w = g ((1 + c⁶)/(g⁶ + c⁶))^(1/6) has df_w/dg = c⁶/(1 + c⁶) at g = 1.
    let fw_slope = (1.0 + 5.0 * C_W2) * c6 / (1.0 + c6);
    let destruction = c_w1() * k2;
    // c_b1 − D [f_w'(1) (2a − 1) + 2a] + (κ²/σ) [4a (1 + c_b2) + 2a] = 0, D = c_w1 κ², solved for a.
    (C_B1 + destruction * fw_slope) / (destruction * (2.0 * fw_slope + 2.0) - k2 / SIGMA * (4.0 * (1.0 + C_B2) + 2.0))
}

/// The Gauss–Legendre nodes and weights on [−1, 1], by Newton's method on P_n from x = cos(π (i − ¼)/(n + ½))
/// (P. J. Davis, P. Rabinowitz, *Methods of Numerical Integration*, 2nd ed., Academic Press 1984, §2.7). Each root
/// is refined until a step is below ε or after [`f64::MANTISSA_DIGITS`] steps (the start lies in the root's
/// basin of quadratic convergence, so far fewer are needed).
fn gauss_legendre() -> &'static [(f64, f64); GAUSS_POINTS] {
    static NODES: OnceLock<[(f64, f64); GAUSS_POINTS]> = OnceLock::new();
    NODES.get_or_init(|| {
        let n = GAUSS_POINTS;
        let legendre = |x: f64| {
            // P_n(x) and P_n'(x) by the three-term recurrence.
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let k = k as f64;
                (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
            }
            (p1, n as f64 * (x * p1 - p0) / (x * x - 1.0))
        };
        std::array::from_fn(|i| {
            let mut x = libm::cos(std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5));
            for _ in 0..f64::MANTISSA_DIGITS {
                let (p, dp) = legendre(x);
                let step = p / dp;
                x -= step;
                if step.abs() <= f64::EPSILON {
                    break;
                }
            }
            let (_, dp) = legendre(x);
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
    })
}

/// The law's step over the first link, ΔU* = ∫₁² T(y) / (ν + ν_t(ν̃(y))) dy (lattice units, y in cells from the node
/// plane; module docs): `u_tau` the wall's friction velocity, `along` the body acceleration along the wall's
/// stress, `nu` the fluid's viscosity. `None` for numbers that are not usable, no stress, or a stress or taper that
/// changes sign on the link.
pub fn first_link_step(u_tau: f64, along: f64, nu: f64) -> Option<f64> {
    if !(u_tau > 0.0 && u_tau.is_finite() && along.is_finite() && nu > 0.0 && nu.is_finite()) {
        return None;
    }
    let s = u_tau * u_tau;
    let stress = |y: f64| s - along * y;
    let slope = -taper() * along / s;
    // Both are linear in y: positive on [1, 2] iff at both ends.
    if !(stress(2.0) > 0.0 && stress(1.0) > 0.0 && 1.0 + slope > 0.0 && 1.0 + 2.0 * slope > 0.0) {
        return None;
    }
    let step: f64 = gauss_legendre()
        .iter()
        .map(|&(x, w)| {
            let y = 1.5 + 0.5 * x;
            0.5 * w * stress(y) / (nu + crate::sa::nu_t(KAPPA * u_tau * y * (1.0 + slope * y), nu))
        })
        .sum();
    (step.is_finite() && step > 0.0).then_some(step)
}

/// The first node's viscosity ν₁* = T₁ / (2 ΔU* − T₂ / ν₂) (lattice units; module docs) for the wall's friction
/// velocity `u_tau`, the body acceleration `along` its stress, the fluid's `nu` and the second node's ν + ν_t
/// `second`. `None` where the rule has no positive answer.
pub fn first_node_viscosity(u_tau: f64, along: f64, nu: f64, second: f64) -> Option<f64> {
    let step = first_link_step(u_tau, along, nu)?;
    let s = u_tau * u_tau;
    let denominator = 2.0 * step - (s - 2.0 * along) / second;
    let viscosity = (s - along) / denominator;
    (second > 0.0 && denominator > 0.0 && viscosity.is_finite() && viscosity > 0.0).then_some(viscosity)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sa::{f_w, nu_t};
    use crate::sa_law::u_plus;

    /// a by a route that shares no code with [`taper`]: f_w'(1) by a central difference of [`f_w`] (error of order
    /// h² ≈ 1e-12 at h = 1e-6) and the order-y¹ balance solved by bisection.
    #[test]
    fn the_taper_is_recomputed_from_the_constants() {
        let (k2, h) = (KAPPA * KAPPA, 1e-6);
        let slope = (f_w(1.0 + h) - f_w(1.0 - h)) / (2.0 * h);
        let balance = |a: f64| C_B1 - c_w1() * k2 * (slope * (2.0 * a - 1.0) + 2.0 * a) + k2 / SIGMA * (4.0 * a * (1.0 + C_B2) + 2.0 * a);
        let (mut lo, mut hi) = (0.0, 2.0);
        assert!(balance(lo) * balance(hi) < 0.0);
        for _ in 0..f64::MANTISSA_DIGITS {
            let mid = 0.5 * (lo + hi);
            if balance(lo) * balance(mid) <= 0.0 { hi = mid } else { lo = mid }
        }
        assert!((0.5 * (lo + hi) - taper()).abs() < 1e-9, "{} against {}", 0.5 * (lo + hi), taper());
        assert!((taper() - 0.9058).abs() < 5e-5, "{}", taper());
    }

    /// The nodes integrate x^k exactly for k ≤ 2n − 1 (the weights sum to 2).
    #[test]
    fn the_gauss_legendre_rule_is_exact_to_its_degree() {
        for k in 0..2 * GAUSS_POINTS as i32 {
            let sum: f64 = gauss_legendre().iter().map(|&(x, w)| w * x.powi(k)).sum();
            let exact = if k % 2 == 1 { 0.0 } else { 2.0 / (k + 1) as f64 };
            assert!((sum - exact).abs() <= 64.0 * f64::EPSILON, "x^{k}: {sum} against {exact}");
        }
    }

    /// The link's step against an independent quadrature of the same integrand (composite Simpson, 2¹⁴ panels), over
    /// first nodes from the sublayer to y⁺ 10⁵ (11.2 is the worst ρ) and stress gradients up to a fifth of the wall
    /// stress per cell; with no gradient, the closed-form law's u_τ (u⁺(2y⁺) − u⁺(y⁺)).
    #[test]
    fn the_first_link_step_is_the_layers_integral() {
        let nu = 1e-3;
        let taper = taper();
        for y_plus in [0.05, 1.0, 5.0, 11.2, 30.0, 100.0, 1e3, 1e5] {
            let u_tau = y_plus * nu;
            let s = u_tau * u_tau;
            for along in [0.0, s / 1000.0, s / 30.0, s / 5.0, -s / 30.0] {
                let step = first_link_step(u_tau, along, nu).unwrap();
                let f = |y: f64| (s - along * y) / (nu + nu_t(KAPPA * u_tau * y * (1.0 - taper * along / s * y), nu));
                let panels = 1 << 14;
                let h = 1.0 / panels as f64;
                let inner: f64 = (1..panels).map(|k| f(1.0 + k as f64 * h) * if k % 2 == 1 { 4.0 } else { 2.0 }).sum();
                let simpson = h / 3.0 * (f(1.0) + inner + f(2.0));
                assert!((step / simpson - 1.0).abs() < 1e-12, "y⁺ {y_plus}, a {along}: {step} against {simpson}");
                if along == 0.0 {
                    let law = u_tau * (u_plus(2.0 * y_plus) - u_plus(y_plus));
                    assert!((step / law - 1.0).abs() < 1e-12, "y⁺ {y_plus}: {step} against the law's {law}");
                }
            }
        }
    }

    /// With ν₁*, the link identity's step ½ (T₁/ν₁* + T₂/ν₂) is the law's step; outside the rule's domain, no answer;
    /// hostile numbers give no answer or a finite positive one.
    #[test]
    fn the_first_node_viscosity_gives_the_laws_step() {
        let nu = 1e-3;
        for (u_tau, along, second) in [(0.03, 0.0, 0.01), (0.03, 9e-4 / 32.0, 0.012), (0.01, 1e-4 / 16.0, 0.003)] {
            let s = u_tau * u_tau;
            let v = first_node_viscosity(u_tau, along, nu, second).unwrap();
            let step = 0.5 * ((s - along) / v + (s - 2.0 * along) / second);
            let law = first_link_step(u_tau, along, nu).unwrap();
            assert!((step / law - 1.0).abs() < 1e-14, "{step} against {law}");
        }
        assert_eq!(first_node_viscosity(0.0, 0.0, nu, 0.01), None);
        // The stress changes sign by node 2.
        assert_eq!(first_node_viscosity(0.03, 0.9e-3 / 1.5, nu, 0.01), None);
        // The second node's shear alone exceeds twice the step.
        assert_eq!(first_node_viscosity(0.03, 0.0, nu, 1e-9), None);
        for bad in [f64::NAN, f64::INFINITY, -1.0, 0.0, f64::MAX, f64::MIN_POSITIVE] {
            for v in [
                first_node_viscosity(bad, 0.0, nu, 0.01),
                first_node_viscosity(0.03, bad, nu, 0.01),
                first_node_viscosity(0.03, 0.0, bad, 0.01),
                first_node_viscosity(0.03, 0.0, nu, bad),
            ] {
                assert!(v.is_none_or(|v| v.is_finite() && v > 0.0), "{bad}: {v:?}");
            }
        }
    }
}
