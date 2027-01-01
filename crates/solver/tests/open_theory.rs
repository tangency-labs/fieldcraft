//! The closed forms of open problems (`theory/open.rs`) against published values and their own
//! identities, before the radiation and scattering tests rely on them.

mod theory {
    #![allow(dead_code)]
    include!("theory/open.rs");
}

use std::f64::consts::PI;

use fieldcraft_fem::quadrature::gauss_legendre;
use fieldcraft_solver::cavity::SPEED_OF_LIGHT;
use fieldcraft_solver::radiation::FREE_SPACE_IMPEDANCE;
use theory::*;

/// Rounding in a sum of `n` terms of one sign, each from a few operations: n·ε per operation
/// (N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM 2002, §4.2),
/// 16 n ε for all of them.
fn rounding(n: usize) -> f64 {
    16.0 * n as f64 * f64::EPSILON
}

#[test]
fn a_hertzian_dipole() {
    // P = 40π² (Il/λ)² with η = 120π (Balanis, Antenna Theory, eq. 4-19); ours is η₀ = μ₀c.
    let (il, hz) = (1e-3, 1e9);
    let lambda = SPEED_OF_LIGHT / hz;
    let balanis = 40.0 * PI * PI * (il / lambda).powi(2) * FREE_SPACE_IMPEDANCE / (120.0 * PI);
    assert!((dipole_power(il, hz) / balanis - 1.0).abs() < rounding(1));
    // The pattern carries the power: P = (1/2η₀) ∮ |r E|² dΩ, with sin²θ dΩ = (1 − μ²) dμ dφ a
    // polynomial of degree 2 in μ = cos θ, which two Gauss points integrate exactly.
    let total: f64 = gauss_legendre(2).iter().map(|&(mu, w)| dipole_far_field(il, hz, mu.acos()).powi(2) * w * 2.0 * PI).sum();
    let p = total / (2.0 * FREE_SPACE_IMPEDANCE);
    assert!((p / dipole_power(il, hz) - 1.0).abs() < rounding(2), "{p}");
}

#[test]
fn sine_and_cosine_integrals_meet_their_table() {
    // Abramowitz and Stegun, Table 5.1, to its 12 figures; at x = 10 the series' terms reach
    // about e¹⁰/√10 ≈ 7000 times the result, which costs 4 of f64's 16 figures.
    let (s, c) = si_ci(1.0);
    assert!((s - 0.946_083_070_367).abs() < 1e-12 && (c - 0.337_403_922_901).abs() < 1e-12, "{s} {c}");
    let (s, c) = si_ci(10.0);
    assert!((s - 1.658_347_594_219).abs() < 1e-11 && (c + 0.045_456_433_005).abs() < 1e-11, "{s} {c}");
}

#[test]
fn the_half_wave_dipole() {
    // Its directivity 4/Cin(2π) against its pattern integrated directly, ∫₀^π cos²(π/2 cos θ)/sin θ dθ
    // = ∫₋₁¹ cos²(πμ/2)/(1 − μ²) dμ, an analytic integrand, by 4-point Gauss on 64 panels (their
    // error ∝ h⁸ falls far below rounding).
    let panels = 64;
    let h = 2.0 / panels as f64;
    let integral: f64 = (0..panels)
        .flat_map(|p| gauss_legendre(4).iter().map(move |&(t, w)| (-1.0 + h * (p as f64 + 0.5 + 0.5 * t), 0.5 * h * w)))
        .map(|(mu, w)| w * (PI / 2.0 * mu).cos().powi(2) / (1.0 - mu * mu))
        .sum();
    let broadside = halfwave_directivity(PI / 2.0);
    assert!((broadside - 2.0 / integral).abs() < rounding(4 * panels), "{broadside} {}", 2.0 / integral);
    // Balanis gives 1.643 from Cin(2π) ≈ 2.435 (eq. 4-91); Abramowitz and Stegun's Ci(2π) =
    // −0.02256 gives 2.4377 and 1.6409.
    assert!((broadside - 1.643).abs() < 0.003 && halfwave_directivity(0.0) == 0.0);
    // Its impedance: R = η₀ Cin(2π)/(4π), X = η₀ Si(2π)/(4π), about 73 + j42.5 Ω (Balanis eqs.
    // 4-93 and 8-61). At kl = π the wire's radius drops out of eq. 8-60b.
    let hz = 1e9;
    let z = dipole_impedance(SPEED_OF_LIGHT / hz / 2.0, 1e-6, hz);
    let eta = FREE_SPACE_IMPEDANCE;
    let want = (eta * cin(2.0 * PI) / (4.0 * PI), eta * si_ci(2.0 * PI).0 / (4.0 * PI));
    assert!((z.re - want.0).abs() < rounding(8) * want.0 && (z.im - want.1).abs() < rounding(8) * want.1, "{z} {want:?}");
    assert!((z.re - 73.0).abs() < 0.5 && (z.im - 42.5).abs() < 0.05, "{z}");
}

#[test]
fn mie_series_meets_bohren_and_huffmans_example() {
    // Their BHMIE listing (Appendix A): m = 1.55, a = 0.525 µm, λ = 0.6328 µm gives
    // Q_ext = Q_sca = 3.10543 and Q_back = 2.92534, to the half of their last figure.
    let x = 2.0 * PI * 0.525 / 0.6328;
    let ab = mie_coefficients(x, Some(1.55));
    let (sca, ext, back) = mie_efficiencies(x, &ab);
    for (got, want) in [(sca, 3.10543), (ext, 3.10543), (back, 2.92534)] {
        assert!((got - want).abs() < 5e-6, "{got} {want}");
    }
}

#[test]
fn mie_series_keeps_its_identities() {
    // A lossless sphere: each aₙ is A/(A − iB) with A, B real, so |aₙ|² = Re aₙ however
    // accurate A and B are, and Q_sca = Q_ext to the sums' rounding (likewise bₙ). The optical
    // theorem Q_ext = 4 Re S(0)/x² and Q_back = 4|S(π)|²/x² (Bohren and Huffman eqs. 4.76 and
    // §4.6) tie the amplitudes to the coefficients, and S₁ = S₂ forwards and S₁ = −S₂ backwards.
    for (x, m) in [(0.3, Some(1.5)), (1.0, Some(2.0)), (2.5, Some(1.33)), (4.0, Some(3.0)), (0.5, None), (3.0, None)] {
        let ab = mie_coefficients(x, m);
        let tol = rounding(ab.len());
        let (sca, ext, back) = mie_efficiencies(x, &ab);
        assert!((sca / ext - 1.0).abs() < tol, "{x} {m:?}: {sca} {ext}");
        let (f1, f2) = mie_amplitudes(&ab, 0.0);
        let (b1, b2) = mie_amplitudes(&ab, PI);
        assert!((4.0 * f1.re / (x * x) / ext - 1.0).abs() < tol, "{x} {m:?}");
        assert!((4.0 * b1.norm_sqr() / (x * x) / back - 1.0).abs() < tol, "{x} {m:?}");
        assert!((f1 - f2).norm() < tol * f1.norm() && (b1 + b2).norm() < tol * b1.norm(), "{x} {m:?}");
    }
}

#[test]
fn small_spheres_scatter_as_rayleigh_says() {
    // Q_sca → (8/3) x⁴ L² with L = (m² − 1)/(m² + 2) and σ_back → 4π k⁴ a⁶ L² for a dielectric
    // (Bohren and Huffman §5.2); Q_sca → (10/3) x⁴ and σ_back → 9πa² x⁴ for a perfect conductor
    // (J. J. Bowman, T. B. A. Senior, P. L. E. Uslenghi, *Electromagnetic and Acoustic
    // Scattering by Simple Shapes*, North-Holland 1969, §10.2). The next terms are of relative
    // order x²: at x = 0.01 they stay below 10 x² = 1e-3.
    let (hz, a) = (3e9, 1e-4);
    let k = wavenumber(hz);
    let x = k * a;
    let tol = 10.0 * x * x;
    let m = 2.0;
    let l = (m * m - 1.0) / (m * m + 2.0);
    let ab = mie_coefficients(x, Some(m));
    assert!((mie_efficiencies(x, &ab).0 / (8.0 / 3.0 * x.powi(4) * l * l) - 1.0).abs() < tol);
    assert!((sphere_rcs(&ab, k, PI, true) / (4.0 * PI * k.powi(4) * a.powi(6) * l * l) - 1.0).abs() < tol);
    let pec = mie_coefficients(x, None);
    assert!((mie_efficiencies(x, &pec).0 / (10.0 / 3.0 * x.powi(4)) - 1.0).abs() < tol);
    assert!((sphere_rcs(&pec, k, PI, false) / (9.0 * PI * a * a * x.powi(4)) - 1.0).abs() < tol);
}

/// Hallén's equation gives the references of the oracle's `em-half-wave-dipole`: a square rod 0.02 λ
/// across, as thick as a tube of radius 0.59 of its side (Balanis table 9.3). It settles as the
/// pieces shrink, and a thinner wire comes nearer to the sinusoidal current's closed form.
#[test]
fn a_thick_half_wave_dipole_is_more_directive_than_a_thin_one() {
    let angles = [PI / 2.0, PI / 4.0];
    let tube = |radius: f64, segments| tube_dipole_directivity(0.5, radius, 2.0 * PI, segments, &angles);
    let thin = angles.map(halfwave_directivity);
    let (coarse, fine) = (tube(0.0118, 80), tube(0.0118, 160));
    for ((c, f), reference) in coarse.iter().zip(&fine).zip([1.6705, 0.6260]) {
        assert!((f / reference - 1.0).abs() < 3e-4 && (c / reference - 1.0).abs() < 1e-3, "{c} {f} {reference}");
    }
    let off = |radius| -> [f64; 2] { std::array::from_fn(|i| tube(radius, 160)[i] / thin[i] - 1.0) };
    let [thick, thinner, thinnest] = [0.0118, 0.00118, 0.000118].map(off);
    assert!(thick[0] > thinner[0] && thinner[0] > thinnest[0] && thinnest[0] > 0.0, "{thick:?} {thinner:?} {thinnest:?}");
    assert!(thick[1] < thinner[1] && thinner[1] < thinnest[1] && thinnest[1] < 0.0, "{thick:?} {thinner:?} {thinnest:?}");
}
