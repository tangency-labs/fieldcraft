//! A polymer mode's stress and how it changes, from the logarithm of its conformation tensor.
//!
//! With c the conformation of [`fieldcraft_model::PolymerMode`] and s = log c, c stays positive definite
//! whatever is done to s, and its exponential growth near walls and stagnation points becomes a linear
//! one, which polynomials follow (R. Fattal, R. Kupferman, *Constitutive laws for the matrix-logarithm of
//! the conformation tensor*, J. Non-Newtonian Fluid Mech. 123:281–285, 2004). On the axes nᵢ of c, with
//! values cᵢ = e^{sᵢ} and Mᵢⱼ = nᵢ·(L nⱼ), L_ij = ∂u_i/∂x_j, its change along the flow is
//!
//! ds/dt = Σᵢ (2Mᵢᵢ − g(cᵢ)/(λcᵢ)) nᵢnᵢ + Σ_{i≠j} (sᵢ − sⱼ)/(cᵢ − cⱼ) (cⱼMᵢⱼ + cᵢMⱼᵢ) nᵢnⱼ,
//!
//! g(c) = Y(c − 1) + α(c − 1)² (M. A. Hulsen, R. Fattal, R. Kupferman, *Flow of viscoelastic fluids past
//! a cylinder at high Weissenberg number: stabilized simulations using matrix logarithms*,
//! J. Non-Newtonian Fluid Mech. 127:27–39, 2005). Two equal values have the quotient 1/c.
//!
//! Symmetric tensors are kept as [`crate::creeping`] keeps D: (xx, yy, zz, √2 xy, √2 yz, √2 zx).

use std::f64::consts::{FRAC_1_SQRT_2, SQRT_2};

use fieldcraft_model::PolymerMode;

use crate::frame::dot;

/// A symmetric tensor as the module docs keep it.
pub type Symmetric = [f64; 6];

/// Most rounds of Jacobi's rotations: each squares what is left off the diagonal, so a handful do.
const MAX_ROUNDS: usize = 32;

/// The values and the axes of a symmetric tensor, by Jacobi's rotations (G. H. Golub, C. F. Van Loan,
/// *Matrix Computations*, 4th ed., §8.5).
pub fn axes(t: &Symmetric) -> ([f64; 3], [[f64; 3]; 3]) {
    let [xx, yy, zz, xy, yz, zx] = *t;
    let [xy, yz, zx] = [xy, yz, zx].map(|v| v * FRAC_1_SQRT_2);
    let mut a = [[xx, xy, zx], [xy, yy, yz], [zx, yz, zz]];
    // The axes are its rows.
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let size: f64 = t.iter().map(|x| x * x).sum();
    for _ in 0..MAX_ROUNDS {
        let off = a[0][1] * a[0][1] + a[0][2] * a[0][2] + a[1][2] * a[1][2];
        if !(off > f64::EPSILON * f64::EPSILON * size) {
            break;
        }
        for [p, q] in [[0, 1], [0, 2], [1, 2]] {
            if a[p][q] == 0.0 {
                continue;
            }
            let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
            let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
            let c = 1.0 / (t * t + 1.0).sqrt();
            let s = t * c;
            for row in &mut a {
                let (x, y) = (row[p], row[q]);
                (row[p], row[q]) = (c * x - s * y, s * x + c * y);
            }
            for k in 0..3 {
                let (x, y) = (a[p][k], a[q][k]);
                (a[p][k], a[q][k]) = (c * x - s * y, s * x + c * y);
                let (x, y) = (v[p][k], v[q][k]);
                (v[p][k], v[q][k]) = (c * x - s * y, s * x + c * y);
            }
        }
    }
    ([a[0][0], a[1][1], a[2][2]], v)
}

/// Add f(ab + ba)/2 to `t`.
fn add_pair(t: &mut Symmetric, a: &[f64; 3], b: &[f64; 3], f: f64) {
    for (k, x) in t.iter_mut().take(3).enumerate() {
        *x += f * a[k] * b[k];
    }
    for (k, (i, j)) in [(0, 1), (1, 2), (2, 0)].into_iter().enumerate() {
        t[3 + k] += f * FRAC_1_SQRT_2 * (a[i] * b[j] + a[j] * b[i]);
    }
}

/// τ = (η/λ)(e^s − I).
pub fn stress(mode: &PolymerMode, s: &Symmetric) -> Symmetric {
    let (values, axes) = axes(s);
    let mut out = [0.0; 6];
    for (value, axis) in values.iter().zip(&axes) {
        add_pair(&mut out, axis, axis, mode.viscosity / mode.relaxation_time * libm::expm1(*value));
    }
    out
}

/// How fast s changes along the flow.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Change {
    pub rate: Symmetric,
    /// A bound of the rate at which the relaxation answers to a change of s, 1/s.
    pub stiffness: f64,
}

/// ds/dt of the module docs in the velocity gradient `l`, l\[i\]\[j\] = ∂u_i/∂x_j.
pub fn change(mode: &PolymerMode, s: &Symmetric, l: &[[f64; 3]; 3]) -> Change {
    let (e, n) = axes(s);
    let c = e.map(libm::exp);
    let trace: f64 = e.iter().map(|e| libm::expm1(*e)).sum();
    let (y, steep) = if mode.exponential {
        let y = libm::exp(mode.elongation * trace);
        (y, mode.elongation * y)
    } else {
        (1.0 + mode.elongation * trace, mode.elongation)
    };
    let pulled = n.map(|b| [dot(l[0], b), dot(l[1], b), dot(l[2], b)]);
    let m = |i: usize, j: usize| dot(n[i], pulled[j]);
    let mut rate = [0.0; 6];
    for i in 0..3 {
        // (c − 1)/c and (c − 1)²/c.
        let part = -libm::expm1(-e[i]);
        let relaxed = y * part + mode.mobility * part * libm::expm1(e[i]);
        add_pair(&mut rate, &n[i], &n[i], 2.0 * m(i, i) - relaxed / mode.relaxation_time);
    }
    for [i, j] in [[0, 1], [0, 2], [1, 2]] {
        let half = 0.5 * (e[i] - e[j]);
        let quotient = libm::exp(-0.5 * (e[i] + e[j])) * if half.abs() < 1e-4 { 1.0 - half * half / 6.0 } else { half / libm::sinh(half) };
        add_pair(&mut rate, &n[i], &n[j], 2.0 * quotient * (c[j] * m(i, j) + c[i] * m(j, i)));
    }
    let (least, most) = (c.iter().copied().fold(f64::INFINITY, f64::min), c.iter().copied().fold(0.0, f64::max));
    Change { rate, stiffness: (y / least + (3.0 * steep + mode.mobility) * most) / mode.relaxation_time }
}

/// A symmetric tensor's (xx, yy, zz, xy, xz, yz), as a stress is given.
pub fn components(t: &Symmetric) -> [f64; 6] {
    [t[0], t[1], t[2], t[3] * FRAC_1_SQRT_2, t[5] * FRAC_1_SQRT_2, t[4] * FRAC_1_SQRT_2]
}

/// The velocity gradient's part of a unit velocity along `component` whose D is `mode`.
pub(crate) fn add_gradient(l: &mut [[f64; 3]; 3], mode: &Symmetric, component: usize, u: f64) {
    for k in 0..3 {
        l[k][k] += u * mode[k];
    }
    let [xy, yz, zx] = [mode[3], mode[4], mode[5]].map(|v| u * SQRT_2 * v);
    match component {
        0 => {
            l[0][1] += xy;
            l[0][2] += zx;
        }
        1 => {
            l[1][0] += xy;
            l[1][2] += yz;
        }
        _ => {
            l[2][0] += zx;
            l[2][1] += yz;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const MAXWELL: PolymerMode = PolymerMode { viscosity: 3.0, relaxation_time: 0.7, mobility: 0.0, elongation: 0.0, exponential: false };

    fn full(t: &Symmetric) -> [[f64; 3]; 3] {
        let [xx, yy, zz, xy, xz, yz] = components(t);
        [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]
    }

    fn kept(m: &[[f64; 3]; 3]) -> Symmetric {
        [m[0][0], m[1][1], m[2][2], SQRT_2 * m[0][1], SQRT_2 * m[1][2], SQRT_2 * m[2][0]]
    }

    fn times(a: &[[f64; 3]; 3], b: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
        std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
    }

    /// e^s.
    fn conformation(s: &Symmetric) -> [[f64; 3]; 3] {
        let unit = PolymerMode { viscosity: 1.0, relaxation_time: 1.0, ..MAXWELL };
        let mut c = full(&stress(&unit, s));
        (0..3).for_each(|k| c[k][k] += 1.0);
        c
    }

    fn logarithm(c: &[[f64; 3]; 3]) -> Symmetric {
        let (values, axes) = axes(&kept(c));
        let mut s = [0.0; 6];
        values.iter().zip(&axes).for_each(|(v, a)| add_pair(&mut s, a, a, v.ln()));
        s
    }

    #[test]
    fn the_axes_make_the_tensor_again() {
        for t in [[3.0, -1.0, 2.0, 0.4, -1.3, 0.9], [1.0, 1.0, 1.0, 0.0, 0.0, 0.0], [2.0, 2.0, 5.0, 1e-9, 0.0, 0.0], [0.0; 6]] {
            let (values, axes) = axes(&t);
            let mut again = [0.0; 6];
            values.iter().zip(&axes).for_each(|(v, a)| add_pair(&mut again, a, a, *v));
            assert!(t.iter().zip(&again).all(|(a, b)| (a - b).abs() < 1e-14), "{t:?} {again:?}");
            for i in 0..3 {
                for j in 0..3 {
                    assert!((dot(axes[i], axes[j]) - f64::from(u8::from(i == j))).abs() < 1e-14);
                }
            }
        }
    }

    /// The change of s is that of c: c(t + h) from s + h ds/dt is c + h (Lc + cLᵀ − g(c)/λ).
    #[test]
    fn the_logarithm_changes_as_the_conformation_does() {
        let l = [[0.3, 1.2, -0.4], [0.7, -0.5, 0.2], [-0.9, 0.1, 0.2]];
        for mode in [
            MAXWELL,
            PolymerMode { mobility: 0.3, ..MAXWELL },
            PolymerMode { elongation: 0.25, ..MAXWELL },
            PolymerMode { elongation: 0.25, exponential: true, ..MAXWELL },
        ] {
            for s in [[0.9, -0.3, 0.2, 0.5, -0.7, 0.3], [0.4, 0.4, 0.4, 0.0, 0.0, 0.0], [0.4, 0.4 + 1e-6, 0.1, 0.0, 0.0, 0.0], [0.0; 6]] {
                let ds = change(&mode, &s, &l).rate;
                let h = 1e-5;
                let at = |k: f64| conformation(&std::array::from_fn(|i| s[i] + k * h * ds[i]));
                let (plus, minus, c) = (at(1.0), at(-1.0), conformation(&s));
                let lc = times(&l, &c);
                let mut less = c;
                (0..3).for_each(|k| less[k][k] -= 1.0);
                let trace = less[0][0] + less[1][1] + less[2][2];
                let y = if mode.exponential { (mode.elongation * trace).exp() } else { 1.0 + mode.elongation * trace };
                let square = times(&less, &less);
                for i in 0..3 {
                    for j in 0..3 {
                        let want = lc[i][j] + lc[j][i] - (y * less[i][j] + mode.mobility * square[i][j]) / mode.relaxation_time;
                        let got = (plus[i][j] - minus[i][j]) / (2.0 * h);
                        assert!((got - want).abs() < 1e-8, "{mode:?} {s:?} {i}{j}: {got} vs {want}");
                    }
                }
            }
        }
    }

    /// An Oldroyd-B mode is steady in a shear g with c_xx = 1 + 2(λg)², c_xy = λg, and in a planar stretch e
    /// with c_xx = 1/(1 − 2λe), c_yy = 1/(1 + 2λe).
    #[test]
    fn a_maxwell_mode_settles_at_its_closed_forms() {
        let w = MAXWELL.relaxation_time * 4.0;
        let shear = logarithm(&[[1.0 + 2.0 * w * w, w, 0.0], [w, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        let e = 0.45 / MAXWELL.relaxation_time;
        let stretch = logarithm(&[[1.0 / 0.1, 0.0, 0.0], [0.0, 1.0 / 1.9, 0.0], [0.0, 0.0, 1.0]]);
        for (s, l) in [(shear, [[0.0, 4.0, 0.0], [0.0; 3], [0.0; 3]]), (stretch, [[e, 0.0, 0.0], [0.0, -e, 0.0], [0.0; 3]])] {
            let c = change(&MAXWELL, &s, &l);
            assert!(c.rate.iter().all(|r| r.abs() < 1e-11), "{c:?}");
            assert!(c.stiffness >= 1.0 / MAXWELL.relaxation_time);
        }
        // The shear stress is ηg and the first normal stress difference 2ηλg².
        let t = components(&stress(&MAXWELL, &shear));
        assert!((t[3] / 12.0 - 1.0).abs() < 1e-12 && ((t[0] - t[1]) / (2.0 * 3.0 * 0.7 * 16.0) - 1.0).abs() < 1e-12, "{t:?}");
    }
}
