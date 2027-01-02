//! The Vlasov–Poisson solver ([`fieldcraft_solver::vlasov`]) against linear theory. A small wave
//! e^{i(kx − ωt)} on Maxwellian beams of thermal speeds s and drifts u has
//!
//! 1 + Σ (n/n₀) ω_p²/(k²s²) [1 + ζ Z(ζ)] = 0, ζ = (ω/k − u)/(√2 s),
//!
//! with Z the plasma dispersion function (B. D. Fried, S. D. Conte, *The Plasma Dispersion Function*,
//! Academic Press 1961): Z = i√π e^{−ζ²} − 2ζ Σ (−2ζ²)ⁿ/(2n + 1)!!.
//!
//! - **Landau damping** of a wave on electrons at rest (L. Landau, J. Phys. USSR 10:25–34, 1946).
//! - **The two-stream instability** of two equal beams.

use std::f64::consts::PI;

use fieldcraft_model::VACUUM_PERMITTIVITY;
use fieldcraft_solver::Error;
use fieldcraft_solver::beam::{ELECTRON_MASS, ELEMENTARY_CHARGE};
use fieldcraft_solver::vlasov::*;
use num_complex::Complex64 as C;

fn z(x: C) -> C {
    let (mut term, mut sum) = (C::new(1.0, 0.0), C::new(0.0, 0.0));
    for n in 0..200 {
        sum += term;
        term *= -2.0 * x * x / (2 * n + 3) as f64;
    }
    C::new(0.0, PI.sqrt()) * (-x * x).exp() - 2.0 * x * sum
}

/// ω/ω_p for beams of a share, a drift and a thermal speed, in units of ω_p/k.
fn root(beams: &[(f64, f64, f64)], mut w: C) -> C {
    let left = |w: C| {
        let of = |&(n, u, s): &(f64, f64, f64)| {
            let x = (w - u) / (s * 2f64.sqrt());
            n / (s * s) * (1.0 + x * z(x))
        };
        1.0 + beams.iter().map(of).sum::<C>()
    };
    for _ in 0..50 {
        let d = 1e-6;
        w -= left(w) * 2.0 * d / (left(w + d) - left(w - d));
    }
    assert!(left(w).norm() < 1e-9, "{w}");
    w
}

const DENSITY: f64 = 1e16;
const TEMPERATURE: f64 = 2.0;

fn rate() -> f64 {
    ELEMENTARY_CHARGE * (DENSITY / VACUUM_PERMITTIVITY / ELECTRON_MASS).sqrt()
}

fn thermal() -> f64 {
    (ELEMENTARY_CHARGE * TEMPERATURE / ELECTRON_MASS).sqrt()
}

/// At a wave number times the Debye length of electrons at rest, for some 1/ω_p.
fn plasma(k: f64, beams: Vec<Beam>, amplitude: f64, time: f64) -> VlasovInput {
    VlasovInput {
        beams,
        wavelength: 2.0 * PI * thermal() / (rate() * k),
        amplitude,
        duration: time / rate(),
        steps_per_period: 64,
        cells: [32, 128],
        velocities: None,
        fit: None,
        picture: 0,
    }
}

fn beam(share: f64, drift: f64) -> Beam {
    Beam { density: share * DENSITY, temperature: TEMPERATURE, velocity: drift * thermal() }
}

fn close(got: f64, want: f64, tolerance: f64) {
    assert!((got / want - 1.0).abs() < tolerance, "{got} vs {want}");
}

#[test]
fn landau_damps_a_wave() {
    // The theory's own check: Landau damping at kλ = 0.5, as tabled everywhere.
    let w = root(&[(1.0, 0.0, 0.5)], C::new(1.4, -0.1));
    assert!((w - C::new(1.4157, -0.1534)).norm() < 1e-4, "{w}");
    for k in [0.3, 0.4, 0.5] {
        let w = root(&[(1.0, 0.0, k)], C::new(1.3, -0.1));
        let mut i = plasma(k, vec![beam(1.0, 0.0)], 1e-3, 30.0);
        i.fit = Some([3.0 / rate(), 30.0 / rate()]);
        let r = solve_vlasov(&i).unwrap();
        close(r.plasma_frequency, rate(), 1e-12);
        close(r.debye_length, thermal() / rate(), 1e-9);
        close(r.growth.unwrap(), w.im * rate(), 1e-2);
        close(r.frequency.unwrap(), w.re * rate() / (2.0 * PI), 2e-3);
        assert!(r.number_error < 1e-12 && r.energy_error < 1e-6 && r.edge < 1e-6, "{} {} {}", r.number_error, r.energy_error, r.edge);
        assert!(r.recurrence * rate() > 30.0, "{}", r.recurrence * rate());
        // E at the start is that of the charge −a e n₀ cos kx.
        close(r.history[0].amplitude, 1e-3 * ELEMENTARY_CHARGE * DENSITY * i.wavelength / (2.0 * PI * VACUUM_PERMITTIVITY), 1e-5);
        // Its waves have half the energy of a peak, on n₀kT/2 of electrons.
        let field = 0.25 * VACUUM_PERMITTIVITY * r.history[0].amplitude.powi(2);
        close(r.history[0].field_energy, field / (0.5 * DENSITY * ELEMENTARY_CHARGE * TEMPERATURE), 1e-3);
    }
}

/// A thin beam through electrons at rest makes a wave grow that travels with it: its size does not swing, and its
/// frequency is that of its phase.
#[test]
fn a_wave_that_travels_has_its_frequency() {
    let (k, u) = (0.3, 4.5);
    let w = root(&[(0.9, 0.0, k), (0.1, u * k, k)], C::new(1.0, 0.1));
    assert!(w.re > 0.9 && w.im > 0.05, "{w}");
    let mut i = plasma(k, vec![beam(0.9, 0.0), beam(0.1, u)], 1e-5, 70.0);
    i.fit = Some([30.0 / rate(), 60.0 / rate()]);
    let r = solve_vlasov(&i).unwrap();
    close(r.frequency.unwrap(), w.re * rate() / (2.0 * PI), 2e-3);
    close(r.growth.unwrap(), w.im * rate(), 2e-2);
}

#[test]
fn two_streams_make_a_wave_grow_until_it_traps_them() {
    let (k, u) = (0.2, 2.4);
    let w = root(&[(0.5, u * k, k), (0.5, -u * k, k)], C::new(0.0, 0.25));
    assert!(w.re.abs() < 1e-9 && w.im > 0.2, "{w}");
    let mut i = plasma(k, vec![beam(0.5, u), beam(0.5, -u)], 1e-4, 60.0);
    i.fit = Some([20.0 / rate(), 35.0 / rate()]);
    i.picture = 40;
    let r = solve_vlasov(&i).unwrap();
    close(r.growth.unwrap(), w.im * rate(), 1.5e-2);
    assert_eq!(r.frequency, None);
    assert!(r.number_error < 1e-12 && r.energy_error < 1e-3, "{} {}", r.number_error, r.energy_error);
    // It stops growing with a share of the beams' energy.
    let most = r.history.iter().map(|m| m.field_energy).fold(0.0, f64::max);
    assert!(most > 0.01 && most < 0.5, "{most}");
    let p = r.picture.unwrap();
    assert_eq!((p.x.len(), p.v.len(), p.density.len()), (32, 32, 32));
    // What it traps fills the middle, which was nearly empty between the beams.
    let middle = p.density.iter().zip(&p.v).filter(|(_, v)| v.abs() < 0.5 * thermal()).flat_map(|(r, _)| r).copied().fold(0.0, f64::max);
    assert!(middle > 0.2, "{middle}");
}

#[test]
fn the_threads_change_nothing() {
    let i = plasma(0.4, vec![beam(1.0, 0.5)], 0.05, 3.0);
    let run = |threads| fieldcraft_parallel::with_threads(threads, || solve_vlasov(&i).unwrap());
    assert_eq!(run(1), run(3));
}

/// The low end of these velocities holds more electrons than the high one. Where the field moves them
/// inwards they cross nothing, and count for nothing.
#[test]
fn electrons_that_move_away_from_an_end_do_not_cross_it() {
    let s = thermal();
    let i = VlasovInput { velocities: Some([-5.0 * s, 6.0 * s]), steps_per_period: 10, ..plasma(0.1, vec![beam(1.0, 0.0)], 0.1, 2.5) };
    solve_vlasov(&i).unwrap();
}

#[test]
fn what_is_no_plasma_is_refused() {
    let good = plasma(0.4, vec![beam(1.0, 0.0)], 0.01, 1.0);
    solve_vlasov(&good).unwrap();
    let of = |b: Beam| VlasovInput { beams: vec![b], ..good.clone() };
    for i in [
        VlasovInput { beams: Vec::new(), ..good.clone() },
        VlasovInput { beams: vec![beam(0.1, 0.0); MAX_BEAMS + 1], ..good.clone() },
        of(Beam { density: 0.0, ..beam(1.0, 0.0) }),
        of(Beam { density: f64::MAX, ..beam(1.0, 0.0) }),
        of(Beam { temperature: -1.0, ..beam(1.0, 0.0) }),
        of(Beam { temperature: 1e4, ..beam(1.0, 0.0) }),
        of(Beam { velocity: f64::NAN, ..beam(1.0, 0.0) }),
        of(Beam { velocity: 1e8, ..beam(1.0, 0.0) }),
        VlasovInput { wavelength: 0.0, ..good.clone() },
        VlasovInput { wavelength: 1e-300, ..good.clone() },
        VlasovInput { amplitude: 0.0, ..good.clone() },
        VlasovInput { amplitude: 1.0, ..good.clone() },
        VlasovInput { duration: f64::INFINITY, ..good.clone() },
        VlasovInput { duration: 1.0, ..good.clone() },
        VlasovInput { steps_per_period: 1, ..good.clone() },
        VlasovInput { cells: [8, 128], ..good.clone() },
        VlasovInput { cells: [32, 1 << 20], ..good.clone() },
        VlasovInput { velocities: Some([1.0, 0.0]), ..good.clone() },
        // Cut off, and too coarse.
        VlasovInput { velocities: Some([-thermal(), thermal()]), ..good.clone() },
        VlasovInput { velocities: Some([-1e3 * thermal(), 1e3 * thermal()]), ..good.clone() },
        // A field beyond any number.
        VlasovInput { wavelength: 1e165, duration: f64::from_bits(1), ..of(Beam { density: 1e155, temperature: 2.0, velocity: 0.0 }) },
        VlasovInput { fit: Some([2.0, 1.0]), ..good.clone() },
        VlasovInput { picture: 1, ..good.clone() },
        VlasovInput { picture: MAX_PICTURE + 1, ..good.clone() },
    ] {
        let e = solve_vlasov(&i).unwrap_err();
        assert!(!matches!(e, Error::Internal(_)), "{i:?}: {e}");
    }
}
