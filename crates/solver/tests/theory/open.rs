// Closed forms for open problems, the references of the radiation and scattering tests
// (docs/rfc/0001-electromagnetics.md, "Verification"). Included by
// `crates/solver/tests/open_theory.rs`, which checks them against published values, and by the
// tests of the open problems that compare with them.
//
// - Hertzian dipole of moment I·l in free space: far field |r E_θ| = η₀ k I l sin θ/(4π),
//   power P = η₀ (k I l)²/(12π) (C. A. Balanis, *Antenna Theory*, 4th ed., Wiley 2016, §4.2).
// - Thin centre-fed dipole with a sinusoidal current: its input impedance by the induced-EMF
//   method (Balanis eqs. 8-60a and 8-60b at the current's maximum, moved to the feed by
//   1/sin²(kl/2)) and the half-wave dipole's directivity (Balanis §4.6, eqs. 4-84 to 4-91).
// - Centre-fed dipole of finite radius: its current from Hallén's integral equation (Balanis §8.3.2)
//   with the exact kernel of a tube, and the directivity that current gives.
// - Mie series: a plane wave scattered by a sphere of size parameter x = ka, of real relative
//   refractive index m (μr = 1) or perfectly conducting, by Bohren and Huffman's algorithm (C. F.
//   Bohren, D. R. Huffman, *Absorption and Scattering of Light by Small Particles*, Wiley 1983,
//   §4.4 and Appendix A): aₙ, bₙ from the logarithmic derivative Dₙ(mx) by downward recurrence
//   and the Riccati–Bessel functions ψₙ, ξₙ of x by upward recurrence; the amplitudes S₁, S₂
//   from the angular functions πₙ, τₙ. Their time dependence is e^{−iωt} (FieldCraft's is
//   e^{jωt}: the amplitudes are each other's conjugates), so only magnitudes are compared. The
//   perfect conductor is the limit m → ∞: aₙ = ψₙ'/ξₙ', bₙ = ψₙ/ξₙ (J. A. Stratton,
//   *Electromagnetic Theory*, McGraw-Hill 1941, §9.25).

use std::f64::consts::{EULER_GAMMA, PI};

use fieldcraft_solver::cavity::SPEED_OF_LIGHT;
use fieldcraft_solver::radiation::FREE_SPACE_IMPEDANCE;
use num_complex::Complex64;

/// The free-space wavenumber at `hz`, 1/m.
pub fn wavenumber(hz: f64) -> f64 {
    2.0 * PI * hz / SPEED_OF_LIGHT
}

/// The power (W) a Hertzian dipole of moment `il` (A·m, peak) radiates at `hz`.
pub fn dipole_power(il: f64, hz: f64) -> f64 {
    FREE_SPACE_IMPEDANCE * (wavenumber(hz) * il).powi(2) / (12.0 * PI)
}

/// |r e^{jkr} E_θ| (V) of a Hertzian dipole at polar angle θ from its axis.
pub fn dipole_far_field(il: f64, hz: f64, theta: f64) -> f64 {
    FREE_SPACE_IMPEDANCE * wavenumber(hz) * il.abs() * theta.sin().abs() / (4.0 * PI)
}

/// The sine and cosine integrals Si(x), Ci(x) for 0 < x ≤ 30 by their power series (M.
/// Abramowitz, I. A. Stegun, *Handbook of Mathematical Functions*, 1964, eqs. 5.2.14 and
/// 5.2.16). The terms grow to about e^x/√x before they fall, so at x = 30 the sums keep about
/// 3 digits fewer than f64's; the dipoles here need x ≤ 4π.
pub fn si_ci(x: f64) -> (f64, f64) {
    assert!(x > 0.0 && x <= 30.0, "si_ci: {x} outside (0, 30]");
    let (mut si, mut ci) = (0.0, EULER_GAMMA + x.ln());
    // t = x^(2k+1)/(2k+1)!: Si's term t/(2k+1), Ci's x^(2k+2)/((2k+2)(2k+2)!).
    let mut t = x;
    for k in 0..200 {
        let n = (2 * k + 1) as f64;
        let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
        let u = t * x / (n + 1.0);
        si += sign * t / n;
        ci -= sign * u / (n + 1.0);
        t = u * x / (n + 2.0);
        if t < f64::EPSILON * f64::EPSILON {
            return (si, ci);
        }
    }
    panic!("si_ci: the series of {x} did not converge in 200 terms");
}

/// Cin(x) = γ + ln x − Ci(x) (Abramowitz and Stegun eq. 5.2.2).
pub fn cin(x: f64) -> f64 {
    EULER_GAMMA + x.ln() - si_ci(x).1
}

/// The input impedance (Ω) of a centre-fed dipole of total `length` and wire `radius` at `hz`,
/// by the induced-EMF method with a sinusoidal current (Balanis eqs. 8-60a, 8-60b, referred to
/// the feed by 1/sin²(kl/2)).
pub fn dipole_impedance(length: f64, radius: f64, hz: f64) -> Complex64 {
    let k = wavenumber(hz);
    let kl = k * length;
    let eta = FREE_SPACE_IMPEDANCE;
    let (si1, ci1) = si_ci(kl);
    let (si2, ci2) = si_ci(2.0 * kl);
    let (_, ci3) = si_ci(2.0 * k * radius * radius / length);
    let (s, c) = kl.sin_cos();
    let r = eta / (2.0 * PI)
        * (EULER_GAMMA + kl.ln() - ci1 + 0.5 * s * (si2 - 2.0 * si1) + 0.5 * c * (EULER_GAMMA + (kl / 2.0).ln() + ci2 - 2.0 * ci1));
    let x = eta / (4.0 * PI) * (2.0 * si1 + c * (2.0 * si1 - si2) - s * (2.0 * ci1 - ci2 - ci3));
    let feed = (kl / 2.0).sin().powi(2);
    Complex64::new(r / feed, x / feed)
}

/// The directivity of a thin half-wave dipole at polar angle θ from its axis:
/// D = (4/Cin(2π)) [cos(π/2 cos θ)/sin θ]² (Balanis eqs. 4-84 to 4-91), zero along the axis.
pub fn halfwave_directivity(theta: f64) -> f64 {
    let s = theta.sin();
    if s == 0.0 {
        return 0.0;
    }
    4.0 / cin(2.0 * PI) * ((PI / 2.0 * theta.cos()).cos() / s).powi(2)
}

/// Directivity at each polar angle of `thetas` of a centre-fed, perfectly conducting tube `length`
/// long and `radius` thick at wavenumber `k`, from Hallén's integral equation (Balanis §8.3.2) for
/// its current,
///
///   ∫ I(z') K(z − z') dz' ∝ C cos kz + sin k|z|,
///   K(z) = (1/π) ∫₀^π e^{−jkR}/R dφ, R² = z² + 4 a² sin²(φ/2),
///
/// matched at the middles of `segments` equal pieces of constant current; C is fixed by the
/// current's fall to zero at the ends, as the root of the distance to them (a tube's edge). The
/// pattern is U ∝ sin²θ |∫ I e^{jkz cos θ} dz|².
pub fn tube_dipole_directivity(length: f64, radius: f64, k: f64, segments: usize, thetas: &[f64]) -> Vec<f64> {
    const AROUND: usize = 48;
    const ALONG: usize = 16;
    let h = length / segments as f64;
    let z: Vec<f64> = (0..segments).map(|i| (i as f64 + 0.5) * h - 0.5 * length).collect();
    // ∫ K over a piece whose middle is d pieces away: 1/R in closed form, the smooth rest by midpoints.
    let kernel = |d: usize| -> Complex64 {
        let (from, to) = ((d as f64 - 0.5) * h, (d as f64 + 0.5) * h);
        let around = (0..AROUND).map(|p| {
            let c = 2.0 * radius * ((p as f64 + 0.5) * PI / (2 * AROUND) as f64).sin();
            let singular = (to / c).asinh() - (from / c).asinh();
            let step = h / ALONG as f64;
            let rest: Complex64 = (0..ALONG)
                .map(|q| (from + (q as f64 + 0.5) * step).hypot(c))
                .map(|r| (Complex64::from_polar(1.0, -k * r) - 1.0) / r * step)
                .sum();
            rest + singular
        });
        around.sum::<Complex64>() / AROUND as f64
    };
    let kernels: Vec<Complex64> = (0..segments).map(kernel).collect();
    // The unknowns are the currents and C; the last row is I₀ √3 = I₁, the root's ratio at h/2 and 3h/2.
    let n = segments + 1;
    let mut rows: Vec<Vec<Complex64>> = (0..segments)
        .map(|m| {
            let mut row: Vec<Complex64> = (0..segments).map(|i| kernels[m.abs_diff(i)]).collect();
            row.extend([-(k * z[m]).cos(), (k * z[m].abs()).sin()].map(Complex64::from));
            row
        })
        .collect();
    let mut end = vec![Complex64::ZERO; n + 1];
    end[0] = 3f64.sqrt().into();
    end[1] = (-1.0).into();
    rows.push(end);
    for c in 0..n {
        let pivot = (c..n).max_by(|a, b| rows[*a][c].norm().total_cmp(&rows[*b][c].norm())).unwrap();
        rows.swap(c, pivot);
        let (top, below) = rows.split_at_mut(c + 1);
        for row in below {
            let factor = row[c] / top[c][c];
            for (x, t) in row[c..].iter_mut().zip(&top[c][c..]) {
                *x -= factor * t;
            }
        }
    }
    let mut current = vec![Complex64::ZERO; n];
    for r in (0..n).rev() {
        let known: Complex64 = (r + 1..n).map(|i| rows[r][i] * current[i]).sum();
        current[r] = (rows[r][n] - known) / rows[r][r];
    }
    let intensity = |theta: f64| {
        let sum: Complex64 = z.iter().zip(&current).map(|(z, i)| i * Complex64::from_polar(1.0, k * z * theta.cos())).sum();
        (theta.sin() * sum.norm()).powi(2)
    };
    let steps = 400;
    let mean = (0..steps).map(|i| (i as f64 + 0.5) * PI / steps as f64).map(|t| intensity(t) * t.sin()).sum::<f64>() * PI / (2 * steps) as f64;
    thetas.iter().map(|t| intensity(*t) / mean).collect()
}

/// The Mie coefficients aₙ, bₙ, n = 1 … nstop, of a sphere of size parameter `x` and real
/// relative index `m`, `None` for a perfect conductor. nstop = x + 4x^{1/3} + 2 terms
/// (W. J. Wiscombe, "Improved Mie scattering algorithms", Appl. Opt. 19:1505–1509, 1980) and
/// Dₙ started at zero from max(nstop, |mx|) + 15 (Bohren and Huffman, Appendix A), where its
/// error has fallen below rounding by the time it reaches nstop.
pub fn mie_coefficients(x: f64, m: Option<f64>) -> Vec<(Complex64, Complex64)> {
    assert!(x > 0.0 && x.is_finite(), "mie_coefficients: size parameter {x}");
    let nstop = (x + 4.0 * x.cbrt() + 2.0) as usize;
    // Dₙ(mx) = ψₙ'(mx)/ψₙ(mx), downward: D_{n−1} = n/(mx) − 1/(Dₙ + n/(mx)).
    let d = m.map(|m| {
        let mx = m * x;
        let start = nstop.max(mx.abs() as usize) + 15;
        let mut d = vec![0.0; start + 1];
        for n in (1..=start).rev() {
            let q = n as f64 / mx;
            d[n - 1] = q - 1.0 / (d[n] + q);
        }
        d
    });
    // ψ₋₁ = cos x, ψ₀ = sin x; χ₋₁ = −sin x, χ₀ = cos x; ξₙ = ψₙ − iχₙ; upward
    // fₙ = (2n − 1)/x f_{n−1} − f_{n−2} for both.
    let (s, c) = x.sin_cos();
    let (mut psi0, mut psi1) = (c, s);
    let (mut chi0, mut chi1) = (-s, c);
    (1..=nstop)
        .map(|n| {
            let f = n as f64;
            let psi = (2.0 * f - 1.0) / x * psi1 - psi0;
            let chi = (2.0 * f - 1.0) / x * chi1 - chi0;
            let xi = Complex64::new(psi, -chi);
            let xi1 = Complex64::new(psi1, -chi1);
            let (a, b) = match (&d, m) {
                (Some(d), Some(m)) => {
                    let ta = d[n] / m + f / x;
                    let tb = m * d[n] + f / x;
                    ((ta * psi - psi1) / (ta * xi - xi1), (tb * psi - psi1) / (tb * xi - xi1))
                }
                // m → ∞: aₙ = ψₙ'/ξₙ' with ψₙ' = ψ_{n−1} − n ψₙ/x, bₙ = ψₙ/ξₙ.
                _ => ((f / x * psi - psi1) / (f / x * xi - xi1), Complex64::new(psi, 0.0) / xi),
            };
            (psi0, psi1) = (psi1, psi);
            (chi0, chi1) = (chi1, chi);
            (a, b)
        })
        .collect()
}

/// The amplitudes S₁(θ), S₂(θ) at scattering angle θ from the forward direction (Bohren and
/// Huffman eq. 4.74), the angular functions by π₀ = 0, π₁ = 1,
/// πₙ = (2n − 1)/(n − 1) μ π_{n−1} − n/(n − 1) π_{n−2}, τₙ = n μ πₙ − (n + 1) π_{n−1} (eq. 4.47).
pub fn mie_amplitudes(coefficients: &[(Complex64, Complex64)], theta: f64) -> (Complex64, Complex64) {
    let mu = theta.cos();
    let (mut s1, mut s2) = (Complex64::new(0.0, 0.0), Complex64::new(0.0, 0.0));
    let (mut pi0, mut pi1) = (0.0, 1.0);
    for (i, &(a, b)) in coefficients.iter().enumerate() {
        let n = (i + 1) as f64;
        let tau = n * mu * pi1 - (n + 1.0) * pi0;
        let f = (2.0 * n + 1.0) / (n * (n + 1.0));
        s1 += f * (a * pi1 + b * tau);
        s2 += f * (a * tau + b * pi1);
        let next = ((2.0 * n + 1.0) * mu * pi1 - (n + 1.0) * pi0) / n;
        (pi0, pi1) = (pi1, next);
    }
    (s1, s2)
}

/// The efficiencies Q_sca, Q_ext and Q_back (cross-sections over πa²; Bohren and Huffman eqs.
/// 4.61, 4.62 and the back-scattering sum of §4.6).
pub fn mie_efficiencies(x: f64, coefficients: &[(Complex64, Complex64)]) -> (f64, f64, f64) {
    let terms = || coefficients.iter().enumerate().map(|(i, ab)| ((2 * i + 3) as f64, ab));
    let sca: f64 = terms().map(|(w, (a, b))| w * (a.norm_sqr() + b.norm_sqr())).sum();
    let ext: f64 = terms().map(|(w, (a, b))| w * (a.re + b.re)).sum();
    let back: Complex64 = terms().enumerate().map(|(i, (w, (a, b)))| if i % 2 == 0 { -w * (a - b) } else { w * (a - b) }).sum();
    (2.0 * sca / (x * x), 2.0 * ext / (x * x), back.norm_sqr() / (x * x))
}

/// The bistatic radar cross-section (m²) at wavenumber `k` and scattering angle θ: 4π|S₂|²/k²
/// in the E-plane (the incident E's plane), 4π|S₁|²/k² in the H-plane (Bohren and Huffman
/// §3.4 and eq. 4.74).
pub fn sphere_rcs(coefficients: &[(Complex64, Complex64)], k: f64, theta: f64, e_plane: bool) -> f64 {
    let (s1, s2) = mie_amplitudes(coefficients, theta);
    4.0 * PI * if e_plane { s2.norm_sqr() } else { s1.norm_sqr() } / (k * k)
}
