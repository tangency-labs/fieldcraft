//! Implicit dynamic steps against closed-form solutions. Run with `--nocapture` to see the
//! errors.
//!
//! - The undamped oscillator by the average acceleration method (HHT α = 0): its energy is kept
//!   to round-off over fifty periods, its period is lengthened by exactly
//!   T̄/T = (ωh/2)/atan(ωh/2) ≈ 1 + (ωh)²/12 (Hughes, *The Finite Element Method*, §9.3.2), and its
//!   error falls as h².
//! - The damped oscillator under a step force, u(t) = (F/k)[1 − e^{−ζωt}(cos ω_d t +
//!   ζ/√(1 − ζ²) sin ω_d t)] (Chopra, *Dynamics of Structures*, §4.3), damped by a dashpot and by
//!   Rayleigh's mass-proportional term alike; its energy account closes to round-off.
//! - HHT-α (α = −0.1) on two masses with frequencies 2000 times apart: the mode the increment does
//!   not resolve (ωh = 70.7) is damped away, the resolved one (ωh = 0.035) keeps its amplitude;
//!   α = 0 keeps both.
//! - A cantilever under a tip step load: fast smoke assertions on a coarse hex8 mesh (downward
//!   deflection, energy balance, support impulse equilibrium) plus the full 4-period hex20
//!   benchmark (`#[ignore = "heavy: ..."]`) against Craig & Kurdila §12.4 and Chopra §9.1–§9.3.
//! - The constraint force: a load on a held reference point is in it, and with α < 0 or under
//!   generalised-α a frictionless inclined plane takes no tangential force (the reactions come from
//!   the scheme's weighted equilibrium).
//! - Generalised-α (Chung & Hulbert 1993): the solve follows the scalar recurrence of the paper's
//!   equations; its amplification matrix has the spectral radius ρ∞ at ωh → ∞; the decay and
//!   phase per increment of a free oscillation are those of the matrix's principal roots, with
//!   less low-frequency damping than HHT-α at the same ρ∞; ρ∞ = 1 is the average acceleration
//!   method (energy kept) and ρ∞ = ½ is HHT-α at α = −⅓, bit for bit; a step response converges
//!   as h²; the unresolved mode of the two-mass chain is damped away.
//! - Loads that follow an amplitude: the undamped oscillator under a ramp to a held force (the
//!   closed form of Chopra, *Dynamics of Structures*, §4.5) and the damped one under a harmonic
//!   force from rest (the complete solution of Chopra §3.2, transient and steady state, the
//!   steady amplitude (F₀/k)/√((1 − r²)² + (2ζr)²)) follow the closed forms with second-order
//!   errors, by Newmark's method and by generalised-α, whose load is taken at tₙ₊₁₋α_f (at tₙ₊₁
//!   the prototype's error fell only as h); the energy account closes with the trapezoidal work;
//!   a time-varying load on a held reference point is in the constraint force at the scheme's
//!   load time.
//! - Prescribed motions: an oscillator whose support moves as G sin Ωt from rest follows the closed
//!   form (Chopra §3.2, with the force kG sin Ωt) with second-order errors by both methods, and
//!   the support's force is the spring's; a block carried along at a constant velocity stays
//!   unstrained with the momentum and energy of its whole mass.
//! - Shells and beams keep no stresses in the frames, with a warning.
//! - The same bits on 1 and 4 threads; every refusal and limit.
#![allow(clippy::needless_range_loop)]

mod common;

use std::f64::consts::{FRAC_1_SQRT_2, PI};

use common::*;
use fieldcraft_model::steps::{Damping, ImplicitDynamic, Integrator};
use fieldcraft_model::*;
use fieldcraft_solver::{
    DynamicResult, Error, FrequencyOptions, ImplicitDynamicOptions, Limits, MassKind, solve_frequency, solve_implicit_dynamic, solve_static,
};

/// One node on a spring to the ground along X with a point mass, held in Y and Z: an oscillator
/// of stiffness `k` and mass `m`, with set `n` on its node.
fn oscillator(k: f64, m: f64, step: ImplicitDynamic) -> Model {
    let mut model = Model::default();
    model.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    model.add_set("n", Set { nodes: vec![1], ..Set::default() }).unwrap();
    model.add_step(Step::new("Step", Procedure::ImplicitDynamic(step)), None).unwrap();
    let n = Target::Set("n".into());
    model.add_spring("k", Spring::Spring { first: n.clone(), second: None, direction: Direction::Dof(1), stiffness: k }).unwrap();
    model.add_mass("m", PointMass { target: n.clone(), mass: Some(Mass::Isotropic(m)), inertia: None }).unwrap();
    model
        .add_boundary_condition("yz", BoundaryCondition::Displacement { target: n, values: [None, Some(0.0), Some(0.0), None, None, None] })
        .unwrap();
    model.set_boundary_condition_active("Step", "yz", true).unwrap();
    model
}

fn solve(model: &Model) -> DynamicResult {
    solve_implicit_dynamic(model, None, &ImplicitDynamicOptions::default(), &Limits::default()).unwrap()
}

/// The X displacement of the first history node at every sample.
fn history_x(r: &DynamicResult) -> Vec<f64> {
    r.history.displacement.iter().map(|d| d[0][0]).collect()
}

/// A free undamped oscillator (k = 400, m = 4: ω = 10) started at v₀ = 1.5 from rest, `per`
/// increments per period for fifty periods, sampled at every increment.
fn free_oscillation(per: usize) -> (DynamicResult, f64, f64) {
    let (k, m, v0) = (400.0_f64, 4.0_f64, 1.5_f64);
    let omega = (k / m).sqrt();
    let period = 2.0 * PI / omega;
    let h = period / per as f64;
    let step = ImplicitDynamic {
        history_interval: Some(h),
        history_nodes: Some("n".into()),
        initial_velocities: vec![InitialVelocity { set: "n".into(), velocity: [v0, 0.0, 0.0] }],
        ..ImplicitDynamic::new(50.0 * period, h)
    };
    (solve(&oscillator(k, m, step)), omega, v0)
}

/// Average acceleration on the undamped oscillator: the energy ½mv² + ½ku² is kept to round-off
/// at every increment; the discrete solution is uₙ = C sin(nθ) with θ = 2 atan(ωh/2) exactly (so
/// cos θ = (uₙ₊₁ + uₙ₋₁)/(2uₙ) at any n), which lengthens the period by
/// T̄/T = (ωh/2)/atan(ωh/2) = 1.0081712426 at 20 increments per period, 1 + (ωh)²/12 − (ωh)⁴/180
/// …; and the error at t = 5T falls by 4 (3.92 measured in the prototype: 0.0378 → 0.00965)
/// when h is halved.
#[test]
fn the_undamped_oscillator_keeps_its_energy_and_lengthens_its_period_by_h_squared() {
    let mut errors = Vec::new();
    for per in [20usize, 40] {
        let (r, omega, v0) = free_oscillation(per);
        assert_eq!(r.increments, 50 * per as u64);
        assert_eq!(r.history.time.len(), r.increments as usize + 1);
        let e0 = r.history.energies[0];
        assert_eq!(e0.kinetic, 0.5 * 4.0 * v0 * v0);
        for e in &r.history.energies {
            let total = e.kinetic + e.internal;
            assert!((total / e0.kinetic - 1.0).abs() < 1e-12, "energy {total} vs {}", e0.kinetic);
            assert!(e.balance.abs() < 1e-12 * e0.kinetic, "{e:?}");
            assert_eq!((e.damping, e.external), (0.0, 0.0));
        }
        let u = history_x(&r);
        // The phase per increment from the three-term recurrence, where |uₙ| is largest.
        let i = (1..u.len() - 1).max_by(|a, b| u[*a].abs().total_cmp(&u[*b].abs())).unwrap();
        let theta = ((u[i + 1] + u[i - 1]) / (2.0 * u[i])).acos();
        let big = omega * r.increment;
        let exact = 2.0 * (big / 2.0).atan();
        let elongation = big / theta;
        eprintln!(
            "average acceleration, {per} increments per period: θ {theta:.15} vs 2 atan(ωh/2) {exact:.15}; T̄/T {elongation:.12} vs {:.12} (1 + (ωh)²/12 = {:.12})",
            (big / 2.0) / (big / 2.0).atan(),
            1.0 + big * big / 12.0
        );
        assert!((theta - exact).abs() < 1e-9, "{theta} vs {exact}");
        assert!((elongation - (big / 2.0) / (big / 2.0).atan()).abs() < 1e-8, "{elongation}");
        assert!((elongation - (1.0 + big * big / 12.0)).abs() < big.powi(4) / 100.0, "{elongation}");
        // The error at five periods, against v₀/ω sin ωt.
        let j = 5 * per;
        let t = r.history.time[j];
        errors.push((u[j] - v0 / omega * (omega * t).sin()).abs());
    }
    let ratio = errors[0] / errors[1];
    eprintln!("error at 5T: {:.4e} (h), {:.4e} (h/2), ratio {ratio:.3}", errors[0], errors[1]);
    assert!((3.8..4.2).contains(&ratio), "second order: {ratio}");
}

/// u(t) = (F/k)[1 − e^{−ζωt}(cos ω_d t + ζ/√(1 − ζ²) sin ω_d t)], ω_d = ω √(1 − ζ²).
fn step_response(f: f64, k: f64, omega: f64, zeta: f64, t: f64) -> f64 {
    let wd = omega * (1.0 - zeta * zeta).sqrt();
    f / k * (1.0 - (-zeta * omega * t).exp() * ((wd * t).cos() + zeta / (1.0 - zeta * zeta).sqrt() * (wd * t).sin()))
}

/// The damped oscillator (k = 400, m = 4, ζ = 0.05) under a force F = 8 from t = 0⁺, damped by
/// a dashpot c = 2ζ√(km) = 4 or by Rayleigh's α = 2ζω = 1: both follow the closed form to 1e-4 of
/// F/k at h = 2e-4 (2.4e-6 in the prototype), the error falls as h² (2.43e-4 at h = 2e-3, 6.07e-5
/// at 1e-3: a ratio of 4.00), and the energy account (kinetic + internal + dissipated − work)
/// closes to round-off.
#[test]
fn the_damped_oscillator_follows_its_step_response() {
    let (k, m, zeta, f) = (400.0_f64, 4.0_f64, 0.05_f64, 8.0_f64);
    let omega = (k / m).sqrt();
    for damper in ["dashpot", "rayleigh"] {
        let mut errors = Vec::new();
        for h in [2e-4, 2e-3, 1e-3] {
            let mut step = ImplicitDynamic { history_interval: Some(h), history_nodes: Some("n".into()), ..ImplicitDynamic::new(2.0, h) };
            if damper == "rayleigh" {
                step.damping = Damping::rayleigh(2.0 * zeta * omega, 0.0);
            }
            let mut model = oscillator(k, m, step);
            if damper == "dashpot" {
                let n = Target::Set("n".into());
                model
                    .add_spring(
                        "c",
                        Spring::Dashpot { first: n, second: None, direction: Direction::Dof(1), coefficient: 2.0 * zeta * (k * m).sqrt() },
                    )
                    .unwrap();
            }
            model.add_load("F", Load::Force { target: Target::Set("n".into()), vector: [f, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
            model.set_load_active("Step", "F", true).unwrap();
            let r = solve(&model);
            let u = history_x(&r);
            let worst = r.history.time.iter().zip(&u).map(|(t, x)| (x - step_response(f, k, omega, zeta, *t)).abs()).fold(0.0, f64::max) / (f / k);
            eprintln!("{damper}, h = {h}: largest error {worst:.3e} of F/k");
            errors.push(worst);
            let last = r.energy;
            assert!(last.damping > 0.0 && last.external > 0.0, "{last:?}");
            // kinetic + internal + dissipated = the work of the force, to round-off.
            assert!(last.balance.abs() < 1e-9 * last.external, "{last:?}");
        }
        assert!(errors[0] < 1e-4, "{damper}: {errors:?}");
        let ratio = errors[1] / errors[2];
        assert!((3.9..4.1).contains(&ratio), "{damper}: second order {ratio}");
    }
}

/// Two unit masses, the first on a spring k₁ = 1 to the ground and joined to the second by a
/// spring k₂ = 10⁶: modes ω₁ = 0.70711 (both together) and ω₂ = 1414.2 (against each other). The
/// second mass starts at v = 1, so both modes move; h = 0.05 resolves the first (ω₁h = 0.035) and
/// not the second (ω₂h = 70.7). Over two periods of the first mode the modal energies
/// E = ½(q̇² + ω²q²) of α = 0 stay (to 1e-10 in the prototype); with α = −0.1 the second falls
/// below 1e-12 of its start (3e-30 in the prototype: the spectral radius at ωh → ∞ is
/// (1 + α)/(1 − α) = 0.818 per increment) while the first keeps its energy to 1e-3 (0.99989).
#[test]
fn hht_damps_the_mode_the_increment_does_not_resolve() {
    let (k1, k2) = (1.0_f64, 1e6_f64);
    // The modes of K = [[k1 + k2, −k2], [−k2, k2]] with M = I.
    let (s, p) = (k1 + 2.0 * k2, k1 * k2);
    let lambda = [(s - (s * s - 4.0 * p).sqrt()) / 2.0, (s + (s * s - 4.0 * p).sqrt()) / 2.0];
    let shape = lambda.map(|l| {
        let x = [k2, k1 + k2 - l];
        let n = (x[0] * x[0] + x[1] * x[1]).sqrt();
        [x[0] / n, x[1] / n]
    });
    let omega = lambda.map(f64::sqrt);
    let h = 0.05;
    let end = 2.0 * 2.0 * PI / omega[0];
    let energies = |alpha: f64, rho_infinity: Option<f64>| -> ([f64; 2], [f64; 2]) {
        let step = ImplicitDynamic {
            hht_alpha: alpha,
            rho_infinity,
            history_interval: Some(h),
            history_nodes: Some("both".into()),
            initial_velocities: vec![InitialVelocity { set: "second".into(), velocity: [1.0, 0.0, 0.0] }],
            ..ImplicitDynamic::new(end, h)
        };
        let mut model = Model::default();
        model.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        model.set_node(2, [1.0, 0.0, 0.0]).unwrap();
        for (name, nodes) in [("first", vec![1]), ("second", vec![2]), ("both", vec![1, 2])] {
            model.add_set(name, Set { nodes, ..Set::default() }).unwrap();
        }
        model.add_step(Step::new("Step", Procedure::ImplicitDynamic(step)), None).unwrap();
        let set = |n: &str| Target::Set(n.into());
        model.add_spring("k1", Spring::Spring { first: set("first"), second: None, direction: Direction::Dof(1), stiffness: k1 }).unwrap();
        model
            .add_spring("k2", Spring::Spring { first: set("first"), second: Some(set("second")), direction: Direction::Line, stiffness: k2 })
            .unwrap();
        model.add_mass("m", PointMass { target: set("both"), mass: Some(Mass::Isotropic(1.0)), inertia: None }).unwrap();
        model
            .add_boundary_condition(
                "yz",
                BoundaryCondition::Displacement { target: set("both"), values: [None, Some(0.0), Some(0.0), None, None, None] },
            )
            .unwrap();
        model.set_boundary_condition_active("Step", "yz", true).unwrap();
        let r = solve(&model);
        let modal = |i: usize| -> [f64; 2] {
            let (u, v) = (&r.history.displacement[i], &r.history.velocity[i]);
            [0, 1].map(|j| {
                let q = shape[j][0] * u[0][0] + shape[j][1] * u[1][0];
                let qd = shape[j][0] * v[0][0] + shape[j][1] * v[1][0];
                0.5 * (qd * qd + lambda[j] * q * q)
            })
        };
        (modal(0), modal(r.history.time.len() - 1))
    };
    let (start, end_newmark) = energies(0.0, None);
    let (_, end_hht) = energies(-0.1, None);
    // Generalised-α at HHT-α's ρ∞ = (1 + α)/(1 − α) = 0.9/1.1.
    let (_, end_generalised) = energies(0.0, Some(0.9 / 1.1));
    let ratio = |end: [f64; 2]| [end[0] / start[0], end[1] / start[1]];
    eprintln!("ω {omega:?}, ωh {:?}: modal energy kept, α = 0: {:?}; α = −0.1: {:?}", omega.map(|w| w * h), ratio(end_newmark), ratio(end_hht));
    for r in ratio(end_newmark) {
        assert!((r - 1.0).abs() < 1e-8, "average acceleration keeps both modes: {r}");
    }
    let [low, high] = ratio(end_hht);
    assert!(high < 1e-12, "HHT-α damps the unresolved mode: {high}");
    assert!((low - 1.0).abs() < 1e-3, "and keeps the resolved one: {low}");
    let [low, high] = ratio(end_generalised);
    eprintln!("generalised-α, ρ∞ = 0.818: {:?}", [low, high]);
    assert!(high < 1e-12, "generalised-α damps the unresolved mode: {high}");
    assert!((low - 1.0).abs() < 1e-3, "and keeps the resolved one: {low}");
}

/// One increment of the generalised-α method on the scalar m ü + c u̇ + k u = f, written from
/// Chung & Hulbert's equations as they stand (1993): the weighted balance
/// m aₙ₊₁₋α_m + c vₙ₊₁₋α_f + k uₙ₊₁₋α_f = f with xₙ₊₁₋α = (1 − α) xₙ₊₁ + α xₙ and Newmark's
/// uₙ₊₁ and vₙ₊₁. The balance is affine in aₙ₊₁, so aₙ₊₁ = −R(0)/(R(1) − R(0)) from its residual
/// R at two trial accelerations: no effective stiffness is formed, unlike the solver.
fn generalised_alpha_increment(p: Integrator, [m, c, k, f]: [f64; 4], h: f64, [u, v, a]: [f64; 3]) -> [f64; 3] {
    let state = |a1: f64| [u + h * v + h * h * ((0.5 - p.beta) * a + p.beta * a1), v + h * ((1.0 - p.gamma) * a + p.gamma * a1)];
    let residual = |a1: f64| {
        let [u1, v1] = state(a1);
        let mix = |w: f64, now: f64, then: f64| (1.0 - w) * now + w * then;
        m * mix(p.alpha_m, a1, a) + c * mix(p.alpha_f, v1, v) + k * mix(p.alpha_f, u1, u) - f
    };
    let (r0, r1) = (residual(0.0), residual(1.0));
    let a1 = -r0 / (r1 - r0);
    let [u1, v1] = state(a1);
    [u1, v1, a1]
}

/// The eigenvalues (re, im) of a real 3 × 3 matrix, from its characteristic polynomial
/// λ³ − tr λ² + s λ − det: a real root by bisection on [−4, 4] (the spectral radii here are at
/// most 1), the other two from the quadratic left.
fn eigenvalues(a: [[f64; 3]; 3]) -> [(f64, f64); 3] {
    let tr = a[0][0] + a[1][1] + a[2][2];
    let s = a[0][0] * a[1][1] - a[0][1] * a[1][0] + a[0][0] * a[2][2] - a[0][2] * a[2][0] + a[1][1] * a[2][2] - a[1][2] * a[2][1];
    let det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    let p = |l: f64| ((l - tr) * l + s) * l - det;
    let (mut lo, mut hi) = (-4.0_f64, 4.0_f64);
    assert!(p(lo) < 0.0 && p(hi) > 0.0, "roots within ±4");
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if p(mid) < 0.0 { lo = mid } else { hi = mid }
    }
    let r = 0.5 * (lo + hi);
    // (λ − r)(λ² + b λ + c): b = r − tr, c = s + r b.
    let b = r - tr;
    let c = s + r * b;
    let disc = b * b - 4.0 * c;
    if disc < 0.0 {
        let im = 0.5 * (-disc).sqrt();
        [(r, 0.0), (-0.5 * b, im), (-0.5 * b, -im)]
    } else {
        [(r, 0.0), (0.5 * (-b + disc.sqrt()), 0.0), (0.5 * (-b - disc.sqrt()), 0.0)]
    }
}

/// The amplification matrix of an increment on the free undamped unit oscillator with ωh = `big`
/// (h = 1, m = 1, k = Ω²): its columns are the increments of the unit states (u, v, a).
fn amplification(p: Integrator, big: f64) -> [[f64; 3]; 3] {
    let columns = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|x| generalised_alpha_increment(p, [1.0, 0.0, big * big, 0.0], 1.0, x));
    [0, 1, 2].map(|i| [0, 1, 2].map(|j| columns[j][i]))
}

/// The scheme of a step with generalised-α ρ∞ (`Some`) or HHT-α α (`None` and `hht`).
fn scheme(rho_infinity: Option<f64>, hht: f64) -> ImplicitDynamic {
    ImplicitDynamic { hht_alpha: hht, rho_infinity, ..ImplicitDynamic::new(1.0, 0.1) }
}

/// Generalised-α against Chung & Hulbert (1993):
///
/// - the solve of the oscillator (k = 400, m = 4, v₀ = 1.5) is the paper's scalar recurrence
///   ([`generalised_alpha_increment`]) at every increment, for ρ∞ = 0, ½, 0.8 and 1 and ωh = 0.3
///   and 100, to 1e-10 of the response's size;
/// - the spectral radius of the amplification matrix at ωh = 10⁹ is ρ∞ (the definition of ρ∞, and
///   of HHT-α's (1 + α)/(1 − α) for α = −1/9: 0.8), to 1e-4 (the roots meet in a triple root
///   there, which round-off splits by about ε^⅓);
/// - the free oscillation's decay r and phase θ per increment, read from the solve's history by
///   uₙ₊₁ = 2r cos θ uₙ − r² uₙ₋₁ once the spurious root has died out, are the modulus and argument
///   of the matrix's principal roots (to 1e-9): the algorithmic damping ratio ξ̄ = −ln r/θ and the
///   period ratio T̄/T = ωh/θ of Hughes 2000, §9.3.2. At ωh = 0.3 the prototype measured
///   ξ̄ = 1.82e-5 for ρ∞ = 0.8 against HHT-α's 2.84e-4 at the same ρ∞ (α = −1/9): generalised-α
///   damps the resolved modes less for the same high-frequency damping, the paper's point;
///   ρ∞ = 1 damps nothing (r = 1) and has the average acceleration's θ = 2 atan(ωh/2).
#[test]
fn generalised_alpha_follows_chung_and_hulbert_s_recurrence_and_spectrum() {
    let (k, m, v0) = (400.0_f64, 4.0_f64, 1.5_f64);
    let omega = (k / m).sqrt();
    let run = |step: ImplicitDynamic, big: f64, n: usize| -> DynamicResult {
        let h = big / omega;
        let step = ImplicitDynamic {
            history_interval: Some(h),
            history_nodes: Some("n".into()),
            initial_velocities: vec![InitialVelocity { set: "n".into(), velocity: [v0, 0.0, 0.0] }],
            ..ImplicitDynamic { end_time: n as f64 * h, increment: h, ..step }
        };
        let r = solve(&oscillator(k, m, step));
        assert_eq!(r.increments, n as u64);
        r
    };

    // The solve is the scalar recurrence.
    for rho in [0.0, 0.5, 0.8, 1.0] {
        let p = scheme(Some(rho), 0.0).integrator();
        for big in [0.3, 100.0] {
            let r = run(scheme(Some(rho), 0.0), big, 200);
            assert_eq!(r.rho_infinity, Some(rho));
            let h = r.increment;
            let mut x = [0.0, v0, 0.0];
            let mut expected = vec![x];
            for _ in 0..200 {
                x = generalised_alpha_increment(p, [m, 0.0, k, 0.0], h, x);
                expected.push(x);
            }
            let size = expected.iter().map(|x| x[0].abs()).fold(0.0, f64::max);
            for (i, (e, (u, v))) in expected.iter().zip(r.history.displacement.iter().zip(&r.history.velocity)).enumerate() {
                assert!((u[0][0] - e[0]).abs() <= 1e-10 * size, "ρ∞ {rho}, ωh {big}, increment {i}: u {} vs {}", u[0][0], e[0]);
                assert!((v[0][0] - e[1]).abs() <= 1e-10 * size * omega, "ρ∞ {rho}, ωh {big}, increment {i}: v {} vs {}", v[0][0], e[1]);
            }
        }
    }

    // The spectral radius at ωh → ∞.
    let radius = |p: Integrator, big: f64| eigenvalues(amplification(p, big)).iter().map(|(re, im)| re.hypot(*im)).fold(0.0, f64::max);
    for rho in [0.0, 0.5, 0.8, 1.0] {
        let at_infinity = radius(scheme(Some(rho), 0.0).integrator(), 1e9);
        eprintln!("generalised-α ρ∞ = {rho}: spectral radius {at_infinity:.8} at ωh = 1e9");
        assert!((at_infinity - rho).abs() < 1e-4, "ρ∞ {rho}: {at_infinity}");
    }
    let hht = radius(scheme(None, -1.0 / 9.0).integrator(), 1e9);
    assert!((hht - 0.8).abs() < 1e-4, "HHT-α α = −1/9: {hht}");

    // Decay and phase per increment at ωh = 0.3, measured against the principal roots.
    let big = 0.3;
    let measured = |step: ImplicitDynamic| -> (f64, f64, (f64, f64)) {
        let p = step.integrator();
        let r = run(step, big, 200);
        let u = history_x(&r);
        // uₙ₊₁ = P uₙ − Q uₙ₋₁ at n = 150 and 151: P = 2r cos θ, Q = r².
        let n = 150;
        let (a11, a12, b1) = (u[n], -u[n - 1], u[n + 1]);
        let (a21, a22, b2) = (u[n + 1], -u[n], u[n + 2]);
        let det = a11 * a22 - a12 * a21;
        let (pp, q) = ((b1 * a22 - a12 * b2) / det, (a11 * b2 - b1 * a21) / det);
        let decay = q.sqrt();
        let theta = (pp / (2.0 * decay)).acos();
        let principal = eigenvalues(amplification(p, big)).into_iter().find(|(_, im)| *im > 0.0).unwrap();
        (decay, theta, principal)
    };
    let mut damping = Vec::new();
    for (label, step) in [
        ("generalised-α ρ∞ = 0.8", scheme(Some(0.8), 0.0)),
        ("HHT-α α = −1/9", scheme(None, -1.0 / 9.0)),
        ("generalised-α ρ∞ = 1", scheme(Some(1.0), 0.0)),
    ] {
        let (decay, theta, (re, im)) = measured(step);
        let xi = -decay.ln() / theta;
        eprintln!("{label}, ωh = {big}: r = {decay:.12}, θ = {theta:.12}; ξ̄ = {xi:.4e}, T̄/T = {:.8}", big / theta);
        assert!((decay - re.hypot(im)).abs() < 1e-9, "{label}: r {decay} vs |λ| {}", re.hypot(im));
        assert!((theta - im.atan2(re)).abs() < 1e-9, "{label}: θ {theta} vs arg λ {}", im.atan2(re));
        damping.push(xi);
        if label.ends_with("= 1") {
            assert!((decay - 1.0).abs() < 1e-10, "ρ∞ = 1 damps nothing: {decay}");
            assert!((theta - 2.0 * (big / 2.0).atan()).abs() < 1e-9, "ρ∞ = 1 has the average acceleration's phase: {theta}");
        }
    }
    assert!(damping[0] > 0.0 && damping[0] < damping[1] / 5.0, "generalised-α damps the resolved mode less than HHT-α: {damping:?}");
}

/// ρ∞ = 1 (α_m = α_f = ½, β = ¼, γ = ½) is the average acceleration method: on the free undamped
/// oscillator of [`free_oscillation`] (20 increments per period, fifty periods) its response is
/// Newmark's to round-off (the weighted balance holds for the sequence that satisfies the balance
/// at every time) and keeps the energy ½mv² + ½ku² exactly. ρ∞ = ½ is α_m = 0, α_f = ⅓: HHT-α at
/// α = −⅓ with the same β = 4/9 and γ = 5/6, so the two give the same bits.
#[test]
fn generalised_alpha_at_one_is_average_acceleration_and_at_one_half_is_hht() {
    let (newmark, _, v0) = free_oscillation(20);
    let h = newmark.increment;
    let step = |rho: Option<f64>, hht: f64| ImplicitDynamic {
        hht_alpha: hht,
        rho_infinity: rho,
        history_interval: Some(h),
        history_nodes: Some("n".into()),
        initial_velocities: vec![InitialVelocity { set: "n".into(), velocity: [v0, 0.0, 0.0] }],
        ..ImplicitDynamic::new(newmark.time, h)
    };
    let one = solve(&oscillator(400.0, 4.0, step(Some(1.0), 0.0)));
    let size = v0 / 10.0;
    for (a, b) in history_x(&one).iter().zip(history_x(&newmark)) {
        assert!((a - b).abs() < 1e-10 * size, "{a} vs {b}");
    }
    let e0 = one.history.energies[0].kinetic;
    for e in &one.history.energies {
        assert!(((e.kinetic + e.internal) / e0 - 1.0).abs() < 1e-10, "{e:?}");
        assert!(e.balance.abs() < 1e-10 * e0, "{e:?}");
    }
    let half = solve(&oscillator(400.0, 4.0, step(Some(0.5), 0.0)));
    let hht = solve(&oscillator(400.0, 4.0, step(None, -1.0 / 3.0)));
    assert_eq!(half.history, hht.history);
    assert_eq!(half.frames, hht.frames);
    assert!(half.energy.balance < -1e-3 * e0, "ρ∞ = ½ dissipates: {:?}", half.energy);
}

/// The damped oscillator of [`the_damped_oscillator_follows_its_step_response`] (dashpot,
/// ζ = 0.05, F = 8 from t = 0⁺) by generalised-α with ρ∞ = 0.8 follows the closed-form step
/// response to 1e-4 of F/k at h = 2e-4 and its error falls as h² (Chung & Hulbert's second
/// order, γ = ½ − α_m + α_f): 2.56e-6 at h = 2e-4, 2.56e-4 at 2e-3 and 6.41e-5 at 1e-3 (a ratio
/// of 4.00) in a scalar prototype of the scheme. The energy account's balance, the method's own
/// dissipation, is 2.5e-8 of the work at h = 2e-4 there.
#[test]
fn generalised_alpha_follows_the_step_response_to_second_order() {
    let (k, m, zeta, f) = (400.0_f64, 4.0_f64, 0.05_f64, 8.0_f64);
    let omega = (k / m).sqrt();
    let mut errors = Vec::new();
    for h in [2e-4, 2e-3, 1e-3] {
        let step =
            ImplicitDynamic { rho_infinity: Some(0.8), history_interval: Some(h), history_nodes: Some("n".into()), ..ImplicitDynamic::new(2.0, h) };
        let mut model = oscillator(k, m, step);
        let n = Target::Set("n".into());
        model
            .add_spring(
                "c",
                Spring::Dashpot { first: n.clone(), second: None, direction: Direction::Dof(1), coefficient: 2.0 * zeta * (k * m).sqrt() },
            )
            .unwrap();
        model.add_load("F", Load::Force { target: n, vector: [f, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
        model.set_load_active("Step", "F", true).unwrap();
        let r = solve(&model);
        let u = history_x(&r);
        let worst = r.history.time.iter().zip(&u).map(|(t, x)| (x - step_response(f, k, omega, zeta, *t)).abs()).fold(0.0, f64::max) / (f / k);
        eprintln!(
            "generalised-α ρ∞ = 0.8, h = {h}: largest error {worst:.3e} of F/k, energy balance {:.3e} of the work",
            r.energy.balance / r.energy.external
        );
        errors.push(worst);
        assert!(r.energy.damping > 0.0 && r.energy.balance.abs() < 1e-5 * r.energy.external, "{:?}", r.energy);
    }
    assert!(errors[0] < 1e-4, "{errors:?}");
    let ratio = errors[1] / errors[2];
    assert!((3.8..4.2).contains(&ratio), "second order: {ratio}");
}

/// The oscillator of `oscillator` with a force `f` along X on its node that follows `amplitude`.
fn with_amplitude_force(mut model: Model, f: f64, amplitude: Amplitude) -> Model {
    model.add_amplitude("a", amplitude).unwrap();
    model.add_load("F", Load::Force { target: Target::Set("n".into()), vector: [f, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    model.set_load_amplitude("F", Some("a")).unwrap();
    model.set_load_active("Step", "F", true).unwrap();
    model
}

/// The undamped oscillator (k = 400, m = 4: ω = 10) under a force rising linearly from 0 to
/// F₀ = 8 over t_r = 0.3 and held (a tabular amplitude), from rest. Chopra, *Dynamics of
/// Structures*, §4.5:
///
/// ```text
/// u(t) = (F₀/k) (t/t_r − sin ωt/(ω t_r))                       t ≤ t_r
/// u(t) = (F₀/k) (1 − (sin ωt − sin ω(t − t_r))/(ω t_r))        t ≥ t_r
/// ```
///
/// Over 1.5 s by Newmark's method and by generalised-α (ρ∞ = 0.8) the largest error is under
/// 1e-4 of F₀/k at h = 5e-4 (1.5e-5 and 1.6e-5 in the prototype) and falls as h² (ratio 4.00
/// for 2e-3 → 1e-3 in both: generalised-α takes the load at tₙ₊₁₋α_f; at tₙ₊₁ its error fell
/// only as h, 5.9e-3 → 2.9e-3). The work Σ ½(F(tₙ) + F(tₙ₊₁))(uₙ₊₁ − uₙ) closes Newmark's energy
/// account to round-off (2e-15 of the work in the prototype); generalised-α's balance is its own
/// dissipation, small and negative (−1.9e-7 of the work at h = 5e-4).
#[test]
fn a_ramped_force_follows_the_closed_form_to_second_order() {
    let (k, m, f, rise) = (400.0_f64, 4.0_f64, 8.0_f64, 0.3_f64);
    let omega = (k / m).sqrt();
    let exact = |t: f64| {
        if t <= rise {
            f / k * (t / rise - (omega * t).sin() / (omega * rise))
        } else {
            f / k * (1.0 - ((omega * t).sin() - (omega * (t - rise)).sin()) / (omega * rise))
        }
    };
    let ramp = Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: 0.0 }, AmplitudePoint { time: rise, value: 1.0 }].into() };
    for rho_infinity in [None, Some(0.8)] {
        let mut errors = Vec::new();
        for h in [5e-4, 2e-3, 1e-3] {
            let step = ImplicitDynamic { rho_infinity, history_interval: Some(h), history_nodes: Some("n".into()), ..ImplicitDynamic::new(1.5, h) };
            let r = solve(&with_amplitude_force(oscillator(k, m, step), f, ramp.clone()));
            assert_eq!(r.history.time.len(), r.increments as usize + 1);
            let u = history_x(&r);
            assert_eq!((u[0], r.history.energies[0].external), (0.0, 0.0));
            let worst = r.history.time.iter().zip(&u).map(|(t, x)| (x - exact(*t)).abs()).fold(0.0, f64::max) / (f / k);
            let e = r.energy;
            eprintln!("ramp, ρ∞ {rho_infinity:?}, h = {h}: largest error {worst:.3e} of F/k, balance {:.3e} of the work", e.balance / e.external);
            errors.push(worst);
            assert!(e.external > 0.0, "{e:?}");
            if rho_infinity.is_none() {
                assert!(e.balance.abs() < 1e-9 * e.external, "{e:?}");
            } else {
                assert!(e.balance <= 0.0 && e.balance.abs() < 1e-5 * e.external, "{e:?}");
            }
        }
        assert!(errors[0] < 1e-4, "ρ∞ {rho_infinity:?}: {errors:?}");
        let ratio = errors[1] / errors[2];
        assert!((3.8..4.2).contains(&ratio), "ρ∞ {rho_infinity:?}: second order {ratio}");
    }
}

/// The damped oscillator (k = 400, m = 4, ω = 10, ζ = 0.05 by Rayleigh's α = 2ζω) under
/// F₀ sin Ωt, F₀ = 8, Ω = 6 (r = 0.6; a periodic amplitude), from rest. Chopra, *Dynamics of
/// Structures*, §3.2, the complete solution:
///
/// ```text
/// u(t) = e^{−ζωt} (A cos ω_D t + B sin ω_D t) + C sin Ωt + D cos Ωt
/// C = (F₀/k)(1 − r²)/Δ,   D = −(F₀/k) 2ζr/Δ,   Δ = (1 − r²)² + (2ζr)²
/// A = −D,   B = (ζωA − ΩC)/ω_D             (u(0) = 0, u̇(0) = 0)
/// ```
///
/// with the steady amplitude u₀ = √(C² + D²) = (F₀/k)/√Δ = 0.0311136. Over 40 s (the transient
/// falls to e^{−20}) the largest error is under 5e-4 of u₀ at h = 2e-3 (1.5e-4 by Newmark's
/// method, 1.8e-4 by generalised-α at ρ∞ = 0.8 in the prototype) and Newmark's falls as h²
/// (ratio 4.0 to h = 1e-3); the largest |u| over t ≥ 35 s is u₀ to 1e-4 (1.3e-5 and 3.2e-5).
/// Newmark's energy account closes to round-off: the trapezoidal work equals the kinetic and
/// strain energy plus what the damping took.
#[test]
fn a_harmonic_force_reaches_the_closed_form_steady_amplitude() {
    let (k, m, zeta, f, big) = (400.0_f64, 4.0_f64, 0.05_f64, 8.0_f64, 6.0_f64);
    let omega = (k / m).sqrt();
    let wd = omega * (1.0 - zeta * zeta).sqrt();
    let r = big / omega;
    let delta = (1.0 - r * r).powi(2) + (2.0 * zeta * r).powi(2);
    let (c, d) = (f / k * (1.0 - r * r) / delta, -f / k * 2.0 * zeta * r / delta);
    let (a, b) = (-d, (zeta * omega * -d - big * c) / wd);
    let exact = |t: f64| (-zeta * omega * t).exp() * (a * (wd * t).cos() + b * (wd * t).sin()) + c * (big * t).sin() + d * (big * t).cos();
    let u0 = f / k / delta.sqrt();
    assert!((u0 - c.hypot(d)).abs() < 1e-15 && (u0 - 0.031_113_6).abs() < 1e-7, "{u0}");
    let sine = Amplitude::Periodic { frequency: big, start_time: 0.0, a0: 0.0, terms: vec![PeriodicTerm { a: 0.0, b: 1.0 }] };
    let mut newmark = Vec::new();
    for (rho_infinity, h) in [(None, 2e-3), (None, 1e-3), (Some(0.8), 2e-3)] {
        let step = ImplicitDynamic {
            rho_infinity,
            damping: Damping::rayleigh(2.0 * zeta * omega, 0.0),
            history_interval: Some(h),
            history_nodes: Some("n".into()),
            output_interval: Some(10.0),
            ..ImplicitDynamic::new(40.0, h)
        };
        let result = solve(&with_amplitude_force(oscillator(k, m, step), f, sine.clone()));
        let u = history_x(&result);
        let time = &result.history.time;
        let worst = time.iter().zip(&u).map(|(t, x)| (x - exact(*t)).abs()).fold(0.0, f64::max) / u0;
        let late = time.iter().zip(&u).filter(|(t, _)| **t >= 35.0).map(|(_, x)| x.abs()).fold(0.0, f64::max);
        let e = result.energy;
        eprintln!(
            "harmonic, ρ∞ {rho_infinity:?}, h = {h}: largest error {worst:.3e} of u₀, steady peak {:.3e} off u₀, balance {:.3e} of the dissipation",
            late / u0 - 1.0,
            e.balance / e.damping
        );
        assert!(worst < 5e-4, "ρ∞ {rho_infinity:?}, h = {h}: {worst}");
        assert!((late / u0 - 1.0).abs() < 1e-4, "ρ∞ {rho_infinity:?}, h = {h}: steady peak {late} vs {u0}");
        assert!(e.damping > 0.0 && e.external > 0.0, "{e:?}");
        if rho_infinity.is_none() {
            assert!(e.balance.abs() < 1e-8 * e.damping, "{e:?}");
            newmark.push(worst);
        }
    }
    let ratio = newmark[0] / newmark[1];
    assert!((3.8..4.2).contains(&ratio), "second order: {ratio}");
}

/// A load along a held direction moves nothing, so only the constraint force shows that its
/// factor times the force (1e308 · 2) is not a number: the solve refuses it. At 1e307 it is kept.
#[test]
fn a_held_load_too_large_to_scale_is_refused() {
    let solve_at = |factor: f64| {
        let mut model = oscillator(1.0, 1.0, ImplicitDynamic::new(1.0, 0.1));
        model.add_amplitude("a", Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: factor }].into() }).unwrap();
        let load = Load::Force { target: Target::Set("n".into()), vector: [0.0, 2.0, 0.0], distribution: Distribution::Total };
        model.add_load("F", load).unwrap();
        model.set_load_amplitude("F", Some("a")).unwrap();
        model.set_load_active("Step", "F", true).unwrap();
        solve_implicit_dynamic(&model, None, &ImplicitDynamicOptions::default(), &Limits::default())
    };
    let refused = solve_at(1e308).unwrap_err().to_string();
    assert!(refused.contains("constraint force"), "{refused}");
    let kept = solve_at(1e307).unwrap();
    assert!((kept.history.constraint_force[0][1] / -2e307 - 1.0).abs() < 1e-12, "{:?}", kept.history.constraint_force[0]);
}

/// Fast smoke test on a 4 × 1 × 1 hex8 (incompatible modes) cantilever (L = 10, 1 × 1, E = 1000,
/// ν = 0, ρ = 1) under a unit tip traction applied at t = 0⁺: 20 increments over half of the
/// Euler–Bernoulli fundamental period T₁ = 2π L² / (1.875104² √(EI/(ρA))) ≈ 19.573 s (Craig &
/// Kurdila, *Fundamentals of Structural Dynamics*, §12.4; static tip deflection F L³/(3EI) = 4.0,
/// with Timoshenko shear FL/(κGA) = 0.024 → 4.024). Checks downward swing, energy conservation
/// to round-off, frame/stress recovery, and support momentum-impulse equilibrium.
#[test]
fn a_cantilever_smoke_test_checks_swing_and_support_equilibrium() {
    let (l, young) = (10.0, 1000.0);
    let mut g = grid([4, 1, 1], ElementKind::Hex8, |q| [l * q[0], q[1], q[2]]);
    g.node_set("tip", |q| near(q[0], 1.0));
    let step = ImplicitDynamic {
        history_nodes: Some("tip".into()),
        history_interval: Some(0.5),
        output_interval: Some(2.5),
        ..ImplicitDynamic::new(10.0, 0.5)
    };
    g.define(iso(young, 0.0), Some(1.0), incompatible(), Procedure::ImplicitDynamic(step));
    g.fixed("root", |q| near(q[0], 0.0));
    g.face_set("end", |q| near(q[0], 1.0));
    g.load("shear", Load::Traction { set: "end".into(), vector: [0.0, 0.0, -1.0] });
    let r = solve_implicit_dynamic(&g.model, Some("Step"), &ImplicitDynamicOptions::default(), &Limits::default()).unwrap();
    assert_eq!((r.increments, r.frames.len(), r.history.time.len()), (20, 5, 21));
    assert_eq!(r.elements.len(), 4);
    assert!(r.frames.iter().all(|f| f.stress.len() == 4 && f.strain.is_empty() && f.displacement.len() == r.nodes.len()));
    let tip_z: Vec<f64> = r.history.displacement.iter().map(|d| d.iter().map(|x| x[2]).sum::<f64>() / d.len() as f64).collect();
    // Near half a period (~9.8 s), the cantilever approaches its peak deflection (~2 × static ≈ −8).
    let lowest = tip_z.iter().copied().fold(f64::INFINITY, f64::min);
    assert!(lowest < -6.0 && lowest > -9.0, "tip swings towards 2 × static (−8.05): {lowest}");
    let scale = [r.energy.kinetic, r.energy.internal, r.energy.external.abs()].into_iter().fold(0.0, f64::max);
    assert!(r.energy.balance.abs() < 1e-10 * scale, "{:?}", r.energy);
    let support: Vec<f64> = r.history.constraint_force.iter().map(|c| c[2]).collect();
    let end = *r.history.time.last().unwrap();
    let mean_support =
        (1..support.len()).map(|i| 0.5 * (support[i] + support[i - 1]) * (r.history.time[i] - r.history.time[i - 1])).sum::<f64>() / end;
    let momentum = r.history.momentum.last().unwrap()[2];
    assert!((mean_support - (1.0 + momentum / end)).abs() < 1e-8, "{mean_support} vs {momentum}");
}

/// Textbook cantilever benchmark (Craig & Kurdila, *Fundamentals of Structural Dynamics*, 2nd ed.,
/// §12.4; Chopra, *Dynamics of Structures*, §9.1–§9.3): a cantilever of hex20 (L = 10, 1 × 1,
/// E = 1000, ν = 0, ρ = 1, I = 1/12, A = 1) under a unit tip traction applied at t = 0⁺,
/// undamped.
///
/// Closed-form Euler–Bernoulli reference:
/// - First natural frequency: f₁ = (β₁ L)² / (2π L²) √(EI / (ρA)) with β₁ L = 1.87510407 →
///   f₁ = 0.0510903 Hz (T₁ = 19.5732 s); with Timoshenko shear (κ = 5/6, G = 500, L/h = 10) and
///   3D elasticity the hex20 mesh gives f₁ ≈ 0.0507 Hz.
/// - Static tip deflection: δ_EB = F L³ / (3 E I) = 4.000, plus Timoshenko shear
///   F L / (κ G A) = 0.024 → δ_st = 4.024 (the `cantilever-hex20` oracle benchmark).
/// - Under a step load from rest, the fundamental mode oscillates as δ_st (1 − cos ω₁ t) between
///   0 and 2 δ_st ≈ 8.048: the mean over four periods is the static deflection (within 1 %), and
///   the upward crossings give the first natural period (within 1 %; average acceleration lengthens
///   it by 0.2 % at 40 increments per period).
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn a_cantilever_swings_about_its_static_deflection_at_its_first_frequency() {
    let (l, young) = (10.0, 1000.0);
    let mut g = grid([10, 1, 1], ElementKind::Hex20, |q| [l * q[0], q[1], q[2]]);
    g.define(iso(young, 0.0), Some(1.0), full(), Procedure::Static {});
    g.fixed("root", |q| near(q[0], 0.0));
    g.face_set("end", |q| near(q[0], 1.0));
    g.node_set("tip", |q| near(q[0], 1.0));
    g.load("shear", Load::Traction { set: "end".into(), vector: [0.0, 0.0, -1.0] });
    let tip = |r: &[[f64; 3]], labels: &[u32], nodes: &[u32]| -> f64 {
        nodes.iter().map(|n| r[labels.binary_search(n).unwrap()][2]).sum::<f64>() / nodes.len() as f64
    };
    let tip_nodes = g.nodes_where(|q| near(q[0], 1.0));
    let statics = solve_static(&g.model, Some("Step"), &Limits::default()).unwrap();
    let static_tip = tip(&statics.displacement, &statics.nodes, &tip_nodes);

    let mut modes = Step::new("Modes", Procedure::Frequency { modes: 1, min_hz: None, max_hz: None });
    modes.boundary_conditions.insert("root".into());
    g.model.add_step(modes, None).unwrap();
    let f1 =
        solve_frequency(&g.model, Some("Modes"), &FrequencyOptions { mass: MassKind::Consistent, shift: None }, &Limits::default()).unwrap().modes[0]
            .frequency;
    // Euler–Bernoulli reference: β₁L = 1.875104068711961, f₁_EB = 0.0510903 Hz.
    let eb_f1 = (1.875_104_068_711_961_f64.powi(2)) / (2.0 * PI * l * l) * (young / 12.0).sqrt();
    assert!((f1 / eb_f1 - 1.0).abs() < 0.02, "hex20 f₁ {f1:.6} vs Euler–Bernoulli {eb_f1:.6}");
    let period = 1.0 / f1;
    let h = period / 40.0;
    let mut shake = Step::new(
        "Shake",
        Procedure::ImplicitDynamic(ImplicitDynamic {
            history_interval: Some(h),
            history_nodes: Some("tip".into()),
            ..ImplicitDynamic::new(4.0 * period, h)
        }),
    );
    shake.boundary_conditions.insert("root".into());
    shake.loads.insert("shear".into());
    g.model.add_step(shake, None).unwrap();
    let r = solve_implicit_dynamic(&g.model, Some("Shake"), &ImplicitDynamicOptions::default(), &Limits::default()).unwrap();
    let z: Vec<f64> = r.history.displacement.iter().map(|d| d.iter().map(|x| x[2]).sum::<f64>() / d.len() as f64).collect();
    let time = &r.history.time;
    // The mean over the run (trapezoidal), and the upward crossings of the static deflection.
    let mean = (1..z.len()).map(|i| 0.5 * (z[i] + z[i - 1]) * (time[i] - time[i - 1])).sum::<f64>() / time[time.len() - 1];
    let mut ups = Vec::new();
    for (zs, ts) in z.windows(2).zip(time.windows(2)) {
        let (a, b) = (zs[0] - static_tip, zs[1] - static_tip);
        if a < 0.0 && b >= 0.0 {
            ups.push(ts[0] + (ts[1] - ts[0]) * (-a) / (b - a));
        }
    }
    let swing = (ups[ups.len() - 1] - ups[0]) / (ups.len() - 1) as f64;
    let lowest = z.iter().copied().fold(f64::INFINITY, f64::min);
    eprintln!(
        "cantilever: static tip {static_tip:.6}, mean {mean:.6} ({:+.3}%), lowest {lowest:.6} (twice static {:.6}); period {swing:.6} vs 1/f₁ {period:.6} ({:+.3}%)",
        100.0 * (mean / static_tip - 1.0),
        2.0 * static_tip,
        100.0 * (swing / period - 1.0)
    );
    assert!(ups.len() >= 3, "{ups:?}");
    assert!((mean / static_tip - 1.0).abs() < 0.01, "{mean} vs {static_tip}");
    assert!((swing / period - 1.0).abs() < 0.01, "{swing} vs {period}");
    assert!((lowest / (2.0 * static_tip) - 1.0).abs() < 0.05, "{lowest}");
    // The step's frames: a twentieth of the step apart, and stresses by default.
    assert_eq!(r.frames.len(), 21);
    assert_eq!(r.elements.len(), 10);
    assert!(r.frames.iter().all(|f| f.stress.len() == 10 && f.strain.is_empty() && f.displacement.len() == r.nodes.len()));
    // The support carries the load and what the motion's momentum p changes: R = 1 + dp/dt
    // along Z (the load is 1 down). With α = 0 the trapezoidal mean of R over the run is
    // 1 + p(end)/end exactly, since the trapezoidal rule integrates the accelerations into the
    // velocities.
    let support: Vec<f64> = r.history.constraint_force.iter().map(|c| c[2]).collect();
    let end = time[time.len() - 1];
    let mean_support = (1..support.len()).map(|i| 0.5 * (support[i] + support[i - 1]) * (time[i] - time[i - 1])).sum::<f64>() / end;
    let momentum = r.history.momentum[r.history.momentum.len() - 1][2];
    eprintln!("cantilever: mean support force {mean_support:.12} vs 1 + p/T {:.12}", 1.0 + momentum / end);
    assert!((mean_support - (1.0 + momentum / end)).abs() < 1e-8, "{mean_support} vs {momentum}");
}

/// A block of 2 × 1 × 1 hex8 clamped at x = 0, its face x = 1 tied by a kinematic coupling to a
/// reference point that a boundary condition holds, which carries the only load,
/// F = (3, −2, 5). The load reaches no free equation, so nothing moves (u = v = a = 0 exactly)
/// and the reference point's condition carries it alone: by hand, the constraint force is −F at
/// every sample, as a static step reports it. The matrices' rows stop at the mesh nodes (only a
/// coupling ties the point), so a residual built on their rows alone left it out (zero).
#[test]
fn a_load_on_a_held_reference_point_is_in_the_constraint_force() {
    let mut g = grid([2, 1, 1], ElementKind::Hex8, |q| q);
    g.define(iso(1000.0, 0.3), Some(1.0), full(), Procedure::ImplicitDynamic(ImplicitDynamic::new(0.1, 0.01)));
    g.fixed("root", |q| near(q[0], 0.0));
    g.couple("Hold", [1.0, 0.5, 0.5], CouplingKind::Kinematic, &[1, 2, 3, 4, 5, 6], |q| near(q[0], 1.0));
    g.bc("held", BoundaryCondition::Fixed { target: Target::ReferencePoint("Hold".into()) });
    let force = [3.0, -2.0, 5.0];
    g.load("pull", Load::Force { target: Target::ReferencePoint("Hold".into()), vector: force, distribution: Distribution::Total });
    let r = solve(&g.model);
    assert_eq!(r.history.constraint_force.len(), 11);
    for (c, p) in r.history.constraint_force.iter().zip(&r.history.momentum) {
        for k in 0..3 {
            assert!((c[k] + force[k]).abs() < 1e-12, "constraint force {c:?}, expected −F = {:?}", force.map(|x| -x));
            assert_eq!(p[k], 0.0, "{p:?}");
        }
    }
    assert!(r.frames.iter().all(|f| f.displacement.iter().flatten().all(|x| *x == 0.0)));

    // The same load following a ramp a(t) = t / 0.1, by HHT-α with α = −0.1: still nothing moves,
    // and the constraint force is −a(t − α_f h) F at each sample after the first (α_f = −α = 0.1,
    // the time the scheme balances the load: 0.09 at t = 0.01, 0.99 at the end), −a(0) F = 0 at
    // the first.
    let ramp = Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: 0.0 }, AmplitudePoint { time: 0.1, value: 1.0 }].into() };
    g.model.add_amplitude("ramp", ramp.clone()).unwrap();
    g.model.set_load_amplitude("pull", Some("ramp")).unwrap();
    let mut step = g.model.step("Step").unwrap().clone();
    step.procedure = Procedure::ImplicitDynamic(ImplicitDynamic { hht_alpha: -0.1, ..ImplicitDynamic::new(0.1, 0.01) });
    g.model.replace_step(step).unwrap();
    let r = solve(&g.model);
    assert_eq!(r.history.constraint_force.len(), 11);
    for (j, (c, t)) in r.history.constraint_force.iter().zip(&r.history.time).enumerate() {
        let factor = if j == 0 { 0.0 } else { ramp.value(t - 0.1 * r.increment) };
        for k in 0..3 {
            assert!((c[k] + factor * force[k]).abs() < 1e-12, "t = {t}: constraint force {c:?}, expected −{factor} F");
        }
    }
    assert!((ramp.value(r.history.time[1] - 0.1 * r.increment) - 0.09).abs() < 1e-12);
    assert!(r.frames.iter().all(|f| f.displacement.iter().flatten().all(|x| *x == 0.0)));
}

/// One node of mass m = 2 on ground springs k_x = 300 (X) and k_y = 100 (Y), sliding without
/// friction on the inclined plane through it normal to n = (1, 1, 0)/√2 (a symmetry condition),
/// pulled by F = (6, 0, 0) from t = 0⁺, by HHT-α with α = −0.1 and h = 0.01 over 1 s. It moves
/// along t = (1, −1, 0)/√2 only, s = u·t, with m s̈ + k_t s = F·t, k_t = tᵀKt = (k_x + k_y)/2 = 200
/// (ω = 10, ωh = 0.1). The scheme holds m aₙ₊₁ + (1 + α) k_t sₙ₊₁ − α k_t sₙ = F·t on the free
/// equation, so the plane's reaction R (the constraint force) has by hand
///
/// - no tangential part: R·t = 0;
/// - the normal part R·n = (1 + α) nᵀKt sₙ₊₁ − α nᵀKt sₙ − F·n, nᵀKt = (k_x − k_y)/2 = 100 and
///   F·n = 6/√2 (the inertia m a ∥ t has none), −6/√2 = −4.2426 at t = 0.
///
/// The unweighted residual M a + K u − F would leave R·t = α k_t (sₙ₊₁ − sₙ), up to
/// |α| k_t (F·t/k_t) ωh = 0.1 · 200 · 0.02121 · 0.1 = 0.042 per increment.
#[test]
fn hht_reactions_leave_no_tangential_force_on_a_frictionless_inclined_plane() {
    let alpha = -0.1_f64;
    let step = ImplicitDynamic { hht_alpha: alpha, ..ImplicitDynamic::new(1.0, 0.01) };
    let scheme = step.integrator();
    assert_eq!((scheme.alpha_m, scheme.alpha_f), (0.0, -alpha));
    let r = inclined_plane(step);
    assert_eq!((r.hht_alpha, r.rho_infinity), (alpha, None));
    let unweighted = check_inclined_plane_reactions(&r, scheme);
    eprintln!("inclined plane, α = {alpha}: the unweighted residual's tangential reaction would reach {unweighted:.4} (by hand 0.042)");
    assert!(unweighted > 0.02, "the case moves enough to tell the two residuals apart: {unweighted}");
}

/// The same plane and load under generalised-α (ρ∞ = 0.8: α_m = 1/3, α_f = 4/9), whose
/// equilibrium weights the inertia too: m aₙ₊₁₋α_m + k_t sₙ₊₁₋α_f = F·t on the free equation. The
/// inertia m a ∥ t has no normal part, so by hand R·t = 0 and
/// R·n = nᵀKt ((1 − α_f) sₙ₊₁ + α_f sₙ) − F·n. A reaction that took the inertia at tₙ₊₁ alone
/// would leave R·t = α_m m (aₙ − aₙ₊₁) ≠ 0.
#[test]
fn generalised_alpha_reactions_leave_no_tangential_force_on_a_frictionless_inclined_plane() {
    let step = ImplicitDynamic { rho_infinity: Some(0.8), ..ImplicitDynamic::new(1.0, 0.01) };
    let scheme = step.integrator();
    let r = inclined_plane(step);
    assert_eq!(r.rho_infinity, Some(0.8));
    let unweighted = check_inclined_plane_reactions(&r, scheme);
    assert!(unweighted > 0.02, "the case moves enough to tell the residuals apart: {unweighted}");
}

/// The case of [`hht_reactions_leave_no_tangential_force_on_a_frictionless_inclined_plane`]
/// solved with `step`'s method, sampled at every increment.
fn inclined_plane(step: ImplicitDynamic) -> DynamicResult {
    let (m, kx, ky, f) = (2.0_f64, 300.0_f64, 100.0_f64, 6.0_f64);
    let h = step.time_increment();
    let step = ImplicitDynamic { history_interval: Some(h), history_nodes: Some("n".into()), ..step };
    let mut model = Model::default();
    model.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    model.add_set("n", Set { nodes: vec![1], ..Set::default() }).unwrap();
    model.add_step(Step::new("Step", Procedure::ImplicitDynamic(step)), None).unwrap();
    let n = Target::Set("n".into());
    model.add_spring("kx", Spring::Spring { first: n.clone(), second: None, direction: Direction::Dof(1), stiffness: kx }).unwrap();
    model.add_spring("ky", Spring::Spring { first: n.clone(), second: None, direction: Direction::Dof(2), stiffness: ky }).unwrap();
    model.add_mass("m", PointMass { target: n.clone(), mass: Some(Mass::Isotropic(m)), inertia: None }).unwrap();
    let plane = Symmetry::from_normal([1.0, 1.0, 0.0]).unwrap();
    assert!(plane.inclined().is_some());
    model.add_boundary_condition("slide", BoundaryCondition::Symmetry { target: n.clone(), plane }).unwrap();
    model.set_boundary_condition_active("Step", "slide", true).unwrap();
    model.add_load("F", Load::Force { target: n, vector: [f, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    model.set_load_active("Step", "F", true).unwrap();
    let r = solve(&model);
    assert_eq!(r.history.time.len(), 101);
    r
}

/// The plane's reactions of [`inclined_plane`] against the hand values for the method's α_f;
/// returns the largest α_f k_t |sₙ₊₁ − sₙ|, by which the elastic force at tₙ₊₁ differs from the
/// weighted one along the plane (under HHT-α, the tangential reaction an unweighted residual
/// M aₙ₊₁ + K uₙ₊₁ − F would leave).
fn check_inclined_plane_reactions(r: &DynamicResult, scheme: Integrator) -> f64 {
    let (kx, ky, f) = (300.0_f64, 100.0_f64, 6.0_f64);
    let alpha_f = scheme.alpha_f;
    let (kt, knt, fn_) = ((kx + ky) / 2.0, (kx - ky) / 2.0, f * FRAC_1_SQRT_2);
    let along = |d: &[f64; 3]| (d[0] - d[1]) * FRAC_1_SQRT_2;
    let s: Vec<f64> = r.history.displacement.iter().map(|d| along(&d[0])).collect();
    let mut unweighted: f64 = 0.0;
    for (i, c) in r.history.constraint_force.iter().enumerate() {
        let (now, before) = (s[i], if i == 0 { s[0] } else { s[i - 1] });
        let tangential = along(c);
        let normal = (c[0] + c[1]) * FRAC_1_SQRT_2;
        let expected = knt * ((1.0 - alpha_f) * now + alpha_f * before) - fn_;
        assert!(tangential.abs() < 1e-10 * f, "sample {i}: tangential reaction {tangential:e}");
        assert!((normal - expected).abs() < 1e-10 * f, "sample {i}: normal reaction {normal} vs {expected}");
        assert_eq!(c[2], 0.0);
        unweighted = unweighted.max((alpha_f * kt * (now - before)).abs());
    }
    // The motion: the static slide F·t/k_t = 0.02121 is reached and passed.
    let static_slide = fn_ / kt;
    assert!(s.iter().any(|x| *x > 1.5 * static_slide), "{static_slide}");
    unweighted
}

/// A point mass m = 2 (no stiffness) on the frictionless plane through it normal to
/// n = (1, 1, 0)/√2, its X coupled kinematically to a reference point at the same place that
/// nothing holds, loaded by +1 along X on the node and −1 on the point. The coupling makes
/// u_x = u_r and the plane u_y = −u_x, so the one free unknown q = u_r moves the node by
/// q (1, −1, 0) and the point by q, with mass 2m and load 1 − 0 − 1 = 0: by hand nothing moves
/// (u = v = a = 0 exactly; along Z the node has mass and no load) and the plane carries nothing,
/// its multiplier is 0, so the constraint force is (0, 0, 0) at every sample. Before, it was the
/// node's whole residual, −F = (−1, 0, 0), the coupling's force to the point included.
///
/// The control, without the coupling and the point's load: the node slides along
/// t = (1, −1, 0)/√2 with a = (F·t/m) t = (¼, −¼, 0), and the plane's reaction is
/// M a − F = (½ − 1, −½, 0) = (−½, −½, 0) at every sample (n·R = −F·n = −1/√2), as before.
#[test]
fn a_coupling_s_force_is_not_an_inclined_plane_s_reaction() {
    let model = |coupled: bool| {
        let step = ImplicitDynamic { history_nodes: Some("n".into()), ..ImplicitDynamic::new(0.1, 0.01) };
        let mut model = Model::default();
        model.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        model.add_set("n", Set { nodes: vec![1], ..Set::default() }).unwrap();
        model.add_step(Step::new("Step", Procedure::ImplicitDynamic(step)), None).unwrap();
        let n = Target::Set("n".into());
        model.add_mass("m", PointMass { target: n.clone(), mass: Some(Mass::Isotropic(2.0)), inertia: None }).unwrap();
        let plane = Symmetry::from_normal([1.0, 1.0, 0.0]).unwrap();
        model.add_boundary_condition("slide", BoundaryCondition::Symmetry { target: n.clone(), plane }).unwrap();
        model.set_boundary_condition_active("Step", "slide", true).unwrap();
        model.add_load("F", Load::Force { target: n, vector: [1.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
        model.set_load_active("Step", "F", true).unwrap();
        if coupled {
            model.add_reference_point("R", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 0 }).unwrap();
            let dofs = Dofs::try_from(vec![1u8]).unwrap();
            model.add_coupling("grip", Coupling { reference_point: "R".into(), set: "n".into(), kind: CouplingKind::Kinematic, dofs }).unwrap();
            let back = Load::Force { target: Target::ReferencePoint("R".into()), vector: [-1.0, 0.0, 0.0], distribution: Distribution::Total };
            model.add_load("back", back).unwrap();
            model.set_load_active("Step", "back", true).unwrap();
        }
        model
    };
    let r = solve(&model(true));
    assert_eq!(r.history.constraint_force.len(), 11);
    for (i, (c, p)) in r.history.constraint_force.iter().zip(&r.history.momentum).enumerate() {
        assert_eq!(*c, [0.0; 3], "sample {i}: the plane carries nothing");
        assert_eq!(*p, [0.0; 3], "sample {i}: {p:?}");
    }
    assert!(r.history.displacement.iter().chain(&r.history.velocity).flatten().all(|d| *d == [0.0; 3]));
    assert!(r.frames.iter().all(|f| f.displacement.iter().chain(&f.velocity).flatten().all(|x| *x == 0.0)));

    let r = solve(&model(false));
    assert_eq!(r.history.constraint_force.len(), 11);
    for (i, c) in r.history.constraint_force.iter().enumerate() {
        for (k, want) in [-0.5, -0.5, 0.0].into_iter().enumerate() {
            assert!((c[k] - want).abs() < 1e-12, "sample {i}: {c:?}, by hand (−½, −½, 0)");
        }
    }
    // It slides: u = ½ a t² along t, (¼, −¼, 0) · ½ · 0.1² = (0.00125, −0.00125, 0) at the end.
    let end = r.history.displacement.last().unwrap()[0];
    assert!((end[0] - 0.00125).abs() < 1e-12 && (end[1] + 0.00125).abs() < 1e-12 && end[2] == 0.0, "{end:?}");
}

/// A cantilever of two beam elements under a tip load, with stress and strain asked for: the solve
/// runs and keeps the motion, but the frames keep no stress or strain for the beams (an implicit
/// dynamic step recovers them for solid, 2D and truss elements only), and a warning says so
/// rather than leaving the fields empty in silence.
#[test]
fn shells_and_beams_keep_no_stress_and_say_so() {
    let mut model = Model::default();
    for (label, x) in [(1, 0.0), (2, 1.0), (3, 2.0)] {
        model.set_node(label, [x, 0.0, 0.0]).unwrap();
    }
    model.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
    model.set_element(2, ElementKind::Beam2, vec![2, 3]).unwrap();
    model.add_set("beam", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
    model.add_material("Mat", Material { elastic: Some(iso(1000.0, 0.3)), density: Some(1.0), ..Material::default() }).unwrap();
    let kind = SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.1, height: 0.1 }, orientation: [0.0, 0.0, 1.0] };
    model
        .add_section("beam", Section { set: "beam".into(), material: "Mat".into(), kind, formulation: Formulation::default(), reference_point: None })
        .unwrap();
    model.add_set("clamp", Set { nodes: vec![1], ..Set::default() }).unwrap();
    model.add_set("tip", Set { nodes: vec![3], ..Set::default() }).unwrap();
    let mut step = Step::new("Step", Procedure::ImplicitDynamic(ImplicitDynamic::new(0.1, 0.01)));
    step.output.insert(OutputVariable::Strain);
    assert!(step.output.contains(&OutputVariable::Stress));
    model.add_step(step, None).unwrap();
    model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("clamp".into()) }).unwrap();
    model.set_boundary_condition_active("Step", "clamp", true).unwrap();
    model.add_load("push", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.0, -1.0], distribution: Distribution::Total }).unwrap();
    model.set_load_active("Step", "push", true).unwrap();
    let r = solve(&model);
    assert!(r.elements.is_empty(), "{:?}", r.elements);
    assert!(r.frames.iter().all(|f| f.stress.is_empty() && f.strain.is_empty() && f.displacement.len() == 3));
    let tip = r.frames.last().unwrap().displacement[2][2];
    assert!(tip < 0.0, "the tip moves down: {tip}");
    assert!(
        r.warnings
            .iter()
            .any(|w| w.contains("no stress or strain for the 2 shell and beam elements") && w.contains("solid, 2D and truss elements only")),
        "{:?}",
        r.warnings
    );
    // Without stress or strain asked for, nothing is said.
    let mut quiet = model.step("Step").cloned().unwrap();
    quiet.output.remove(&OutputVariable::Stress);
    quiet.output.remove(&OutputVariable::Strain);
    model.replace_step(quiet).unwrap();
    let r = solve(&model);
    assert!(!r.warnings.iter().any(|w| w.contains("shell and beam")), "{:?}", r.warnings);
}

/// A model large enough for every parallel path (element rounds, row blocks of the products, the
/// factorization's tasks), damped and dissipative, with stress output: the same bits on 1 and 4
/// threads.
#[test]
fn the_result_does_not_depend_on_the_thread_count() {
    let mut g = grid([30, 6, 6], ElementKind::Hex8, |q| [10.0 * q[0], 2.0 * q[1], 2.0 * q[2]]);
    let step = ImplicitDynamic {
        hht_alpha: -0.1,
        damping: Damping::rayleigh(0.5, 1e-4),
        output_interval: Some(0.1),
        history_interval: Some(0.05),
        history_nodes: Some("tip".into()),
        ..ImplicitDynamic::new(0.2, 0.01)
    };
    g.node_set("tip", |q| near(q[0], 1.0));
    g.define(iso(1000.0, 0.3), Some(1.0), full(), Procedure::ImplicitDynamic(step));
    g.fixed("root", |q| near(q[0], 0.0));
    g.face_set("end", |q| near(q[0], 1.0));
    g.load("shear", Load::Traction { set: "end".into(), vector: [0.0, 0.3, -1.0] });
    let mut s = g.model.step("Step").cloned().unwrap();
    s.output.insert(OutputVariable::Strain);
    g.model.replace_step(s).unwrap();
    let run = |threads| fieldcraft_parallel::with_threads(threads, || solve(&g.model));
    let one = run(1);
    assert!(one.stats.equations > 4096, "{} equations: more than one block of rows", one.stats.equations);
    assert!(one.frames.iter().all(|f| !f.stress.is_empty() && !f.strain.is_empty()));
    assert_eq!(run(4), one);
}

/// What the step cannot take is refused before anything is solved, naming why.
#[test]
fn refusals_and_limits() {
    let base = || {
        let mut m = oscillator(400.0, 4.0, ImplicitDynamic { history_nodes: Some("n".into()), ..ImplicitDynamic::new(1.0, 0.01) });
        m.add_load("F", Load::Force { target: Target::Set("n".into()), vector: [8.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
        m.set_load_active("Step", "F", true).unwrap();
        m
    };
    let err = |m: &Model, options: &ImplicitDynamicOptions, limits: &Limits| -> String {
        solve_implicit_dynamic(m, None, options, limits).unwrap_err().to_string()
    };
    let defaults = (ImplicitDynamicOptions::default(), Limits::default());
    assert!(solve_implicit_dynamic(&base(), None, &defaults.0, &defaults.1).is_ok());

    // A prescribed motion that follows no amplitude: the model check refuses it by name.
    let mut m = base();
    m.add_boundary_condition(
        "push",
        BoundaryCondition::Displacement { target: Target::Set("n".into()), values: [Some(0.1), None, None, None, None, None] },
    )
    .unwrap();
    m.set_boundary_condition_active("Step", "push", true).unwrap();
    let e = err(&m, &defaults.0, &defaults.1);
    assert!(e.contains("boundary condition `push` prescribes a motion that follows no amplitude"), "{e}");
    // One that follows an amplitude is taken; here it moves the only node there is.
    m.add_amplitude(
        "ramp",
        Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: 0.0 }, AmplitudePoint { time: 1.0, value: 1.0 }].into() },
    )
    .unwrap();
    m.set_boundary_condition_amplitude("push", Some("ramp")).unwrap();
    let e = err(&m, &defaults.0, &defaults.1);
    assert!(e.contains("every degree of freedom is held"), "{e}");

    // A temperature load.
    let mut m = base();
    m.add_load("hot", Load::Temperature { target: Target::Set("n".into()), value: 400.0 }).unwrap();
    m.set_load_active("Step", "hot", true).unwrap();
    let e = err(&m, &defaults.0, &defaults.1);
    assert!(e.contains("temperature load `hot`") && e.contains("not supported yet"), "{e}");

    // A node with no mass cannot start from M a₀ = F.
    let mut m = base();
    m.remove_mass("m").unwrap();
    let e = err(&m, &defaults.0, &defaults.1);
    assert!(e.contains("the mass is singular at node 1"), "{e}");

    // A plastic material in use.
    let mut g = grid([1, 1, 1], ElementKind::Hex8, |q| q);
    g.define(iso(1000.0, 0.3), Some(1.0), full(), Procedure::ImplicitDynamic(ImplicitDynamic::new(1.0, 0.1)));
    g.fixed("root", |q| near(q[0], 0.0));
    let mut steel = g.model.material("Mat").cloned().unwrap();
    steel.plastic = Some(Plastic::Bilinear { yield_stress: 10.0, hardening_modulus: 0.0, hardening: Hardening::default() });
    g.model.replace_material("Mat", steel).unwrap();
    let e = err(&g.model, &defaults.0, &defaults.1);
    assert!(e.contains("material `Mat` is plastic, damaged or hyperelastic"), "{e}");

    // Too many values kept, too many degrees of freedom, and a step of another kind.
    let few = ImplicitDynamicOptions { max_output_values: 100, ..ImplicitDynamicOptions::default() };
    let e = err(&base(), &few, &defaults.1);
    assert!(e.contains("limit is 100") && e.contains("max_output_values"), "{e}");
    let e = err(&base(), &defaults.0, &Limits { max_dofs: 1, ..Limits::default() });
    assert!(e.contains("limit"), "{e}");
    // Each amplitude keeps its loads for the whole solve: a thousand of them on one node keep
    // more values than max_factor_entries 2000 allows (1000 × (degrees of freedom + equations)),
    // refused before anything is assembled; one fits in the same limit.
    let small = Limits { max_factor_entries: 2_000, ..Limits::default() };
    let mut m = base();
    for i in 0..1000 {
        let (amplitude, load) = (format!("a{i}"), format!("G{i}"));
        m.add_amplitude(&amplitude, Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: 1.0 }].into() }).unwrap();
        m.add_load(&load, Load::Force { target: Target::Set("n".into()), vector: [1e-3, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
        m.set_load_amplitude(&load, Some(amplitude.as_str())).unwrap();
        m.set_load_active("Step", &load, true).unwrap();
    }
    let e = err(&m, &defaults.0, &small);
    assert!(e.contains("follow 1000 amplitudes") && e.contains("max_factor_entries"), "{e}");
    let ramp = Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: 0.0 }, AmplitudePoint { time: 1.0, value: 1.0 }].into() };
    let one = with_amplitude_force(oscillator(400.0, 4.0, ImplicitDynamic::new(1.0, 0.01)), 8.0, ramp);
    assert!(solve_implicit_dynamic(&one, None, &defaults.0, &small).is_ok());
    let mut m = base();
    m.add_step(Step::new("Bend", Procedure::Static {}), None).unwrap();
    m.set_boundary_condition_active("Bend", "yz", true).unwrap();
    m.set_load_active("Bend", "F", true).unwrap();
    let e = solve_implicit_dynamic(&m, Some("Bend"), &defaults.0, &defaults.1).unwrap_err();
    assert!(matches!(e, Error::Model(_)) && e.to_string().contains("step `Bend` is a static step"), "{e}");
}

/// A free unknown without mass is refused when nothing loads the step too, with the loaded case's
/// message word for word: the oscillator without its point mass (k = 400 alone, no damping), set
/// going by v₀ = 1.5 with no load, has F − C v₀ = 0, so M a₀ = 0 needs no substitution, yet M is
/// factored all the same and refused; A = M + βh² K, positive definite through the spring, would
/// otherwise let a massless spring "move". Started at rest, the same. With its mass (m = 4) the
/// start from rest is valid and unchanged: nothing loads or moves it, so by hand a₀ = 0 and
/// u = v = 0 at every sample; the start from v₀ alone is
/// `the_undamped_oscillator_keeps_its_energy_and_lengthens_its_period_by_h_squared`.
#[test]
fn a_massless_free_unknown_is_refused_without_a_load() {
    let oscillating = |mass: bool, v0: f64| {
        let initial_velocities = if v0 != 0.0 { vec![InitialVelocity { set: "n".into(), velocity: [v0, 0.0, 0.0] }] } else { Vec::new() };
        let mut m =
            oscillator(400.0, 4.0, ImplicitDynamic { history_nodes: Some("n".into()), initial_velocities, ..ImplicitDynamic::new(1.0, 0.01) });
        if !mass {
            m.remove_mass("m").unwrap();
        }
        m
    };
    let err = |m: &Model| solve_implicit_dynamic(m, None, &ImplicitDynamicOptions::default(), &Limits::default()).unwrap_err().to_string();
    let mut loaded = oscillating(false, 0.0);
    loaded.add_load("F", Load::Force { target: Target::Set("n".into()), vector: [8.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    loaded.set_load_active("Step", "F", true).unwrap();
    let refused = err(&loaded);
    assert!(refused.contains("the mass is singular at node 1"), "{refused}");
    for v0 in [1.5, 0.0] {
        assert_eq!(err(&oscillating(false, v0)), refused, "v₀ = {v0}");
    }
    let r = solve(&oscillating(true, 0.0));
    assert_eq!(r.history.time.len(), r.increments as usize + 1);
    assert!(r.history.displacement.iter().chain(&r.history.velocity).flatten().all(|d| *d == [0.0; 3]));
    assert_eq!(r.energy, fieldcraft_solver::DynamicEnergy::default());
}

/// NAFEMS benchmark R0016 Test 5T (forced harmonic/transient response — deep simply supported
/// square beam under a suddenly applied uniform load with 2% Rayleigh damping): L = 10 m,
/// 2 m × 2 m square cross-section (L/h = 5), E = 200 GPa, ν = 0.3, ρ = 8000 kg/m³,
/// q = −1 MN/m (`BodyForce` = −250 kN/m³ on A = 4 m²), α = 5.36 s⁻¹, β = 7.46×10⁻⁵ s.
/// Reference (NAFEMS R0016 Test 5T): static δ_z = −0.538 mm, f₁ = 42.65 Hz, first peak
/// deflection δ_peak = −1.043 mm at t = 0.0117 s.
#[test]
fn nafems_test_5t_simply_supported_deep_beam_step_response() {
    let length = 10.0;
    let width = 2.0;
    let height = 2.0;
    let area = width * height;
    let n_elem = 10usize;
    let mid_label = (n_elem + 1) as u32;

    let build = |procedure: Procedure| -> Model {
        let mut model = Model::default();
        for i in 0..=2 * n_elem {
            model.set_node(i as u32 + 1, [length * i as f64 / (2 * n_elem) as f64, 0.0, 0.0]).unwrap();
        }
        let mut elems = Vec::with_capacity(n_elem);
        for e in 0..n_elem as u32 {
            let label = e + 1;
            model.set_element(label, ElementKind::Beam3, vec![2 * e + 1, 2 * e + 3, 2 * e + 2]).unwrap();
            elems.push(label);
        }
        let all_nodes: Vec<u32> = (1..=(2 * n_elem + 1) as u32).collect();
        model.add_set("beam", Set { elements: elems, ..Set::default() }).unwrap();
        model.add_set("all", Set { nodes: all_nodes, ..Set::default() }).unwrap();
        model.add_set("ends", Set { nodes: vec![1, (2 * n_elem + 1) as u32], ..Set::default() }).unwrap();
        model.add_set("mid", Set { nodes: vec![mid_label], ..Set::default() }).unwrap();
        model
            .add_material(
                "Steel",
                Material { elastic: Some(Elastic::Isotropic { young: 200.0e9, poisson: 0.3 }), density: Some(8000.0), ..Material::default() },
            )
            .unwrap();
        model
            .add_section(
                "beam",
                Section {
                    set: "beam".into(),
                    material: "Steel".into(),
                    kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width, height }, orientation: [0.0, 0.0, 1.0] },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model
            .add_boundary_condition(
                "plane",
                BoundaryCondition::Displacement {
                    target: Target::Set("all".into()),
                    values: [Some(0.0), Some(0.0), None, Some(0.0), None, Some(0.0)],
                },
            )
            .unwrap();
        model
            .add_boundary_condition(
                "pins",
                BoundaryCondition::Displacement { target: Target::Set("ends".into()), values: [None, None, Some(0.0), None, None, None] },
            )
            .unwrap();
        model.add_load("q", Load::BodyForce { set: "beam".into(), vector: [0.0, 0.0, -1.0e6 / area] }).unwrap();
        model.add_step(Step::new("Step", procedure), None).unwrap();
        model.set_boundary_condition_active("Step", "plane", true).unwrap();
        model.set_boundary_condition_active("Step", "pins", true).unwrap();
        model.set_load_active("Step", "q", true).unwrap();
        model
    };

    // 1. Static check against NAFEMS R0016 static value (−0.538 mm) and closed-form Timoshenko beam.
    let stat = solve_static(&build(Procedure::Static {}), Some("Step"), &Limits::default()).unwrap();
    let mid_idx = stat.nodes.iter().position(|&l| l == mid_label).unwrap();
    let uz_stat = stat.displacement[mid_idx][2];
    let inertia = width * height * height * height / 12.0;
    let kappa = 10.0 * (1.0 + 0.3) / (12.0 + 11.0 * 0.3);
    let g = 200.0e9 / (2.0 * 1.3);
    let exact_timoshenko = -(5.0 * 1.0e6 * length.powi(4) / (384.0 * 200.0e9 * inertia) + 1.0e6 * length * length / (8.0 * kappa * g * area));
    assert!((uz_stat - exact_timoshenko).abs() / exact_timoshenko.abs() < 1e-4, "static {uz_stat} vs Timoshenko {exact_timoshenko}");
    assert!((uz_stat - (-0.538e-3)).abs() / 0.538e-3 < 5e-3, "static {uz_stat} vs NAFEMS -0.538e-3");

    // 2. First natural frequency check against NAFEMS R0016 f₁ = 42.65 Hz.
    let freq = solve_frequency(
        &build(Procedure::Frequency { modes: 1, min_hz: None, max_hz: None }),
        None,
        &FrequencyOptions { mass: MassKind::Consistent, ..FrequencyOptions::default() },
        &Limits::default(),
    )
    .unwrap();
    let f1 = freq.modes[0].frequency;
    assert!((f1 - 42.65).abs() / 42.65 < 2e-3, "f₁ = {f1} Hz vs NAFEMS 42.65 Hz");

    // 3. Implicit dynamic (Newmark α = 0, h = 1e-4 s) with 2% Rayleigh damping (α = 5.36, β = 7.46e-5).
    let dyn_proc = Procedure::ImplicitDynamic(ImplicitDynamic {
        damping: Damping::rayleigh(5.36, 7.46e-5),
        history_interval: Some(1.0e-4),
        history_nodes: Some("mid".into()),
        output_interval: Some(0.0117),
        ..ImplicitDynamic::new(0.0234, 1.0e-4)
    });
    let r = solve(&build(dyn_proc));
    let (peak_i, peak_u) = r.history.displacement.iter().enumerate().map(|(i, d)| (i, d[0][2])).min_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
    let t_peak = r.history.time[peak_i];
    // Published NAFEMS R0016 Test 5T target: δ_peak = −1.043 mm at t = 0.0117 s.
    assert!((t_peak - 0.0117).abs() <= 4.0e-4, "t_peak = {t_peak} s vs 0.0117 s");
    assert!((peak_u - (-1.043e-3)).abs() / 1.043e-3 < 1.5e-2, "peak u_z = {peak_u} m vs NAFEMS -1.043e-3 m");
    assert!(r.energy.balance.abs() <= 1e-10 * r.energy.external, "energy balance {:?}", r.energy);
}

/// The oscillator (k = 400, m = 4) with step `Step` of `first` and step `Ring` of `second`, held
/// in Y and Z in both, with force `f` along X in `Step`, and in `Ring` too when `f_in_ring`.
fn two_steps(first: ImplicitDynamic, second: ImplicitDynamic, f: f64, f_in_ring: bool) -> Model {
    let mut model = oscillator(400.0, 4.0, first);
    model.add_step(Step::new("Ring", Procedure::ImplicitDynamic(second)), None).unwrap();
    model.set_boundary_condition_active("Ring", "yz", true).unwrap();
    model.add_load("F", Load::Force { target: Target::Set("n".into()), vector: [f, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    model.set_load_active("Step", "F", true).unwrap();
    if f_in_ring {
        model.set_load_active("Ring", "F", true).unwrap();
    }
    model
}

fn solve_step(model: &Model, step: &str) -> DynamicResult {
    solve_implicit_dynamic(model, Some(step), &ImplicitDynamicOptions::default(), &Limits::default()).unwrap()
}

/// Step → Ring → Rest: `Ring` holds what moves at the end of `Step`, and `Rest`, which holds it
/// too, starts from rest with nothing of its own to say of it. Its result still tells of the
/// motion `Ring` stopped, naming that step.
#[test]
fn a_continued_step_keeps_the_warnings_of_the_steps_before_it() {
    let after = |from: &str| ImplicitDynamic { continues_from: Some(from.into()), ..ImplicitDynamic::new(0.05, 0.01) };
    let mut model = two_steps(ImplicitDynamic::new(0.05, 0.01), after("Step"), 8.0, false);
    model.add_step(Step::new("Rest", Procedure::ImplicitDynamic(after("Ring"))), None).unwrap();
    let hold = BoundaryCondition::Displacement { target: Target::Set("n".into()), values: [Some(0.0), None, None, None, None, None] };
    model.add_boundary_condition("x", hold).unwrap();
    // A second node on a spring of its own keeps a free unknown in every step.
    model.set_node(2, [1.0, 0.0, 0.0]).unwrap();
    model.add_set("free", Set { nodes: vec![2], ..Set::default() }).unwrap();
    let free = Target::Set("free".into());
    model.add_spring("k2", Spring::Spring { first: free.clone(), second: None, direction: Direction::Dof(1), stiffness: 400.0 }).unwrap();
    model.add_mass("m2", PointMass { target: free.clone(), mass: Some(Mass::Isotropic(4.0)), inertia: None }).unwrap();
    model
        .add_boundary_condition("yz2", BoundaryCondition::Displacement { target: free, values: [None, Some(0.0), Some(0.0), None, None, None] })
        .unwrap();
    for (step, bc) in [("Step", "yz2"), ("Ring", "yz2"), ("Ring", "x"), ("Rest", "yz"), ("Rest", "yz2"), ("Rest", "x")] {
        model.set_boundary_condition_active(step, bc, true).unwrap();
    }
    let told = |r: &DynamicResult| r.warnings.iter().filter(|w| w.contains("at the end of step `Step`")).cloned().collect::<Vec<_>>();
    let ring = told(&solve_step(&model, "Ring"));
    assert_eq!(ring.len(), 1, "{ring:?}");
    let rest = solve_step(&model, "Rest");
    assert_eq!(told(&rest), vec![format!("step `Ring`: {}", ring[0])], "{:?}", rest.warnings);
}

/// Starts so far out that squares overflow. From u₀ = 1e200 the motion is finite and its strain
/// energy ½ k u₀² is not: refused. From u₀ = 1e150 the energies are finite, and a force of 1e200
/// scaled to 1 by its amplitude does finite work on it, though 1e200 · u₀ is not a number.
#[test]
fn energies_too_large_to_account_for_are_refused_and_the_rest_kept() {
    let released = |u0: f64| ImplicitDynamic {
        initial_displacements: vec![InitialDisplacement { set: "n".into(), displacement: [u0, 0.0, 0.0] }],
        ..ImplicitDynamic::new(1.0, 1.0)
    };
    let refused =
        solve_implicit_dynamic(&oscillator(1.0, 1.0, released(1e200)), None, &ImplicitDynamicOptions::default(), &Limits::default()).unwrap_err();
    assert!(refused.to_string().contains("energies"), "{refused}");
    let small = Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: 1e-200 }].into() };
    let e = solve(&with_amplitude_force(oscillator(1.0, 1.0, released(1e150)), 1e200, small)).energy;
    // cos θ = (1 − ¼)/(1 + ¼) = 0.6, so u₁ − u₀ = −0.4 u₀, the work of the unit force.
    assert!((e.external / -0.4e150 - 1.0).abs() < 1e-9, "{e:?}");
    assert!(e.balance.abs() < 1e-9 * e.internal, "{e:?}");
}

/// Two steps are one long step: the damped oscillator (k = 400, m = 4, ζ = 0.05 from Rayleigh's
/// mass term, and a dashpot as much again) under a force F = 8 from t = 0⁺ and started at
/// v₀ = 1.5, over 2 s in increments of 1 ms, against the same in two steps of 1 s, the second
/// continuing from the first. The second starts from the first's final displacement and velocity
/// exactly, and takes its acceleration from M a₀ = F − C v₀ − K u₀. Under Newmark's method each
/// increment's equation is that equilibrium at tₙ₊₁ (Newmark 1959; Hughes 2000, §9.3), so the
/// acceleration the first step ends with is the same to round-off and the second step follows the
/// long one's second half to round-off (1e-10 of the response, far below any truncation error).
/// Its energy account, which starts from the kinetic and strain energy it inherits and counts the
/// force's work from the displacement it starts at, closes to round-off (the trapezoidal rule's
/// energy identity). Under generalised-α (ρ∞ = 0.8) the restart from equilibrium differs from
/// carrying on only by the scheme's truncation error, which is far below 1e-5 of the response at
/// ωh = 0.01.
#[test]
fn a_continued_step_is_the_rest_of_one_long_step() {
    let (k, m, f, v0, zeta) = (400.0_f64, 4.0_f64, 8.0_f64, 1.5_f64, 0.05_f64);
    let omega = (k / m).sqrt();
    let h = 1e-3;
    let size = f / k + v0 / omega;
    for (rho, tolerance) in [(None, 1e-10), (Some(0.8), 1e-5)] {
        let common = ImplicitDynamic {
            history_interval: Some(h),
            history_nodes: Some("n".into()),
            damping: Damping::rayleigh(2.0 * zeta * omega, 0.0),
            rho_infinity: rho,
            ..ImplicitDynamic::new(1.0, h)
        };
        let started = ImplicitDynamic { initial_velocities: vec![InitialVelocity { set: "n".into(), velocity: [v0, 0.0, 0.0] }], ..common.clone() };
        let damped = |mut model: Model| {
            let n = Target::Set("n".into());
            model
                .add_spring("c", Spring::Dashpot { first: n, second: None, direction: Direction::Dof(1), coefficient: 2.0 * zeta * (k * m).sqrt() })
                .unwrap();
            model
        };
        let long = damped({
            let mut model = oscillator(k, m, ImplicitDynamic { end_time: 2.0, ..started.clone() });
            model.add_load("F", Load::Force { target: Target::Set("n".into()), vector: [f, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
            model.set_load_active("Step", "F", true).unwrap();
            model
        });
        let split = damped(two_steps(started.clone(), ImplicitDynamic { continues_from: Some("Step".into()), ..common.clone() }, f, true));
        let whole = solve(&long);
        let (first, second) = (solve_step(&split, "Step"), solve_step(&split, "Ring"));
        assert_eq!((whole.increments, first.increments, second.increments), (2000, 1000, 1000));
        // The start is the first step's end, bit for bit.
        assert_eq!(second.history.displacement[0], *first.history.displacement.last().unwrap());
        assert_eq!(second.history.velocity[0], *first.history.velocity.last().unwrap());
        let (u_whole, u_second) = (history_x(&whole), history_x(&second));
        let mut worst = 0.0_f64;
        for (j, x) in u_second.iter().enumerate() {
            worst = worst.max((x - u_whole[1000 + j]).abs());
            let (vs, vw) = (second.history.velocity[j][0][0], whole.history.velocity[1000 + j][0][0]);
            worst = worst.max((vs - vw).abs() / omega);
        }
        eprintln!("ρ∞ {rho:?}: two steps against one, largest difference {:.3e} of the response", worst / size);
        assert!(worst < tolerance * size, "{rho:?}: {worst}");
        assert!(second.initial_internal > 0.0 && second.initial_kinetic >= 0.0, "{second:?}");
        if rho.is_none() {
            let e = second.energy;
            let scale = second.initial_kinetic + second.initial_internal + e.damping + e.external.abs();
            assert!(e.balance.abs() < 1e-9 * scale, "{e:?}");
            assert!(second.history.energies[0].balance.abs() < 1e-12 * scale, "{:?}", second.history.energies[0]);
        }
    }
}

/// A force that stops between two steps: the undamped oscillator (ω = 10) under F = 8 from rest
/// for 1 s, then free for 1 s in a step that continues from the first without the force. By
/// superposition the closed form is u = (F/k)(1 − cos ωt) up to t₁ = 1 and
/// u = (F/k)(cos ω(t − t₁) − cos ωt) after (Chopra, *Dynamics of Structures*, §4.7: a rectangular
/// pulse). The continued step starts with the acceleration of its own equilibrium, −ω² u, the
/// jump the force's removal makes, and follows the closed form within Newmark's period error
/// (about ωt (ωh)²/12 of the amplitude 2F/k: 1.3e-5 F/k at h = 2e-4); its energy, which no force
/// works on, stays what it inherited to round-off.
#[test]
fn a_force_removed_by_the_next_step_leaves_the_free_vibration_of_a_pulse() {
    let (k, f) = (400.0_f64, 8.0_f64);
    let omega = 10.0_f64;
    let h = 2e-4;
    let first = ImplicitDynamic { history_interval: Some(h), history_nodes: Some("n".into()), ..ImplicitDynamic::new(1.0, h) };
    let second = ImplicitDynamic { continues_from: Some("Step".into()), ..first.clone() };
    let model = two_steps(first, second, f, false);
    let r = solve_step(&model, "Ring");
    let u = history_x(&r);
    let worst =
        r.history.time.iter().zip(&u).map(|(t, x)| (x - f / k * ((omega * t).cos() - (omega * (t + 1.0)).cos())).abs()).fold(0.0, f64::max) / (f / k);
    eprintln!("pulse, free vibration after it: largest error {worst:.3e} of F/k");
    assert!(worst < 1e-4, "{worst}");
    let start = r.initial_kinetic + r.initial_internal;
    assert!(start > 0.0);
    for e in &r.history.energies {
        assert_eq!(e.external, 0.0);
        assert!(((e.kinetic + e.internal) / start - 1.0).abs() < 1e-11, "{e:?}");
        assert!(e.balance.abs() < 1e-11 * start, "{e:?}");
    }
}

/// An oscillator released from an initial displacement u₀ follows u₀ cos ωt, damped:
/// u₀ e^{−ζωt}(cos ω_d t + ζ/√(1 − ζ²) sin ω_d t), ω_d = ω√(1 − ζ²) (Chopra, *Dynamics of
/// Structures*, §2.2). Undamped by the average acceleration method the discrete motion is
/// exactly uₙ = u₀ cos(nθ) with θ = 2 atan(ωh/2): the trapezoidal rule maps (ωu, v) by a rotation
/// of θ (Hughes 2000, §9.3.2), and from rest it starts at the crest; to 1e-9 of u₀ over five
/// periods at twenty increments a period. The account starts with ½ k u₀² of strain energy and no
/// kinetic energy and stays balanced to round-off. Damped (ζ = 0.05 by Rayleigh's mass term) at
/// h = 1e-4 over 1 s, the closed form is followed within the period error (about
/// ωt (ωh)²/12 = 8e-7 of u₀): to 1e-5 of u₀ by Newmark's method and 1e-4 by generalised-α
/// (ρ∞ = 0.8).
#[test]
fn an_oscillator_released_from_an_initial_displacement_follows_the_closed_form() {
    let (k, m, u0) = (400.0_f64, 4.0_f64, 0.02_f64);
    let omega = (k / m).sqrt();
    let period = 2.0 * PI / omega;
    let h = period / 20.0;
    let released = vec![InitialDisplacement { set: "n".into(), displacement: [u0, 0.0, 0.0] }];
    let step = ImplicitDynamic {
        history_interval: Some(h),
        history_nodes: Some("n".into()),
        initial_displacements: released.clone(),
        ..ImplicitDynamic::new(5.0 * period, h)
    };
    let r = solve(&oscillator(k, m, step));
    let theta = 2.0 * (omega * r.increment / 2.0).atan();
    for (n, x) in history_x(&r).iter().enumerate() {
        assert!((x - u0 * (n as f64 * theta).cos()).abs() < 1e-9 * u0, "increment {n}: {x}");
    }
    let e0 = r.history.energies[0];
    assert_eq!((e0.kinetic, e0.balance), (0.0, 0.0));
    assert!((e0.internal / (0.5 * k * u0 * u0) - 1.0).abs() < 1e-14, "{e0:?}");
    assert_eq!(r.initial_internal, e0.internal);
    for e in &r.history.energies {
        assert!(e.balance.abs() < 1e-12 * e0.internal, "{e:?}");
    }

    let zeta = 0.05_f64;
    let wd = omega * (1.0 - zeta * zeta).sqrt();
    let exact = |t: f64| u0 * (-zeta * omega * t).exp() * ((wd * t).cos() + zeta / (1.0 - zeta * zeta).sqrt() * (wd * t).sin());
    for (rho, tolerance) in [(None, 1e-5), (Some(0.8), 1e-4)] {
        let h = 1e-4;
        let step = ImplicitDynamic {
            history_interval: Some(h),
            history_nodes: Some("n".into()),
            initial_displacements: released.clone(),
            damping: Damping::rayleigh(2.0 * zeta * omega, 0.0),
            rho_infinity: rho,
            ..ImplicitDynamic::new(1.0, h)
        };
        let r = solve(&oscillator(k, m, step));
        let worst = r.history.time.iter().zip(history_x(&r)).map(|(t, x)| (x - exact(*t)).abs()).fold(0.0, f64::max) / u0;
        eprintln!("released, damped, ρ∞ {rho:?}: largest error {worst:.3e} of u₀");
        assert!(worst < tolerance, "{rho:?}: {worst}");
    }
}

/// An oscillator on a spring from node 2, its support, which moves along X by `motion` times
/// `amplitude`; Y and Z are held at both. The history nodes are both, 1 first.
fn on_a_moving_support(k: f64, m: f64, motion: f64, amplitude: Amplitude, step: ImplicitDynamic) -> Model {
    let mut model = oscillator(k, m, step.clone());
    model.remove_spring("k").unwrap();
    model.set_node(2, [-1.0, 0.0, 0.0]).unwrap();
    model.add_set("base", Set { nodes: vec![2], ..Set::default() }).unwrap();
    model.add_set("both", Set { nodes: vec![1, 2], ..Set::default() }).unwrap();
    let mut whole = model.steps()[0].clone();
    whole.procedure = Procedure::ImplicitDynamic(ImplicitDynamic { history_nodes: Some("both".into()), ..step });
    model.replace_step(whole).unwrap();
    let (n, base) = (Target::Set("n".into()), Target::Set("base".into()));
    model.add_spring("k", Spring::Spring { first: n, second: Some(base.clone()), direction: Direction::Dof(1), stiffness: k }).unwrap();
    model
        .add_boundary_condition(
            "shake",
            BoundaryCondition::Displacement { target: base, values: [Some(motion), Some(0.0), Some(0.0), None, None, None] },
        )
        .unwrap();
    model.set_boundary_condition_active("Step", "shake", true).unwrap();
    model.add_amplitude("motion", amplitude).unwrap();
    model.set_boundary_condition_amplitude("shake", Some("motion")).unwrap();
    model
}

/// m ü + k u = k G sin Ωt from rest: u = G/(1 − r²) (sin Ωt − r sin ωt), r = Ω/ω (Chopra §3.1).
/// The largest error, and the largest energy balance over the largest energy, fall by about 4
/// when h is halved. By Newmark's method the support's force is k (u_g − u) at every sample.
#[test]
fn a_moving_support_follows_the_closed_form_to_second_order() {
    let (k, m, g, big) = (400.0_f64, 4.0_f64, 0.02_f64, 6.0_f64);
    let omega = (k / m).sqrt();
    let r = big / omega;
    for rho in [None, Some(0.5)] {
        let mut errors = Vec::new();
        for n in [100u32, 200, 400] {
            let h = 2.0 / f64::from(n);
            let step = ImplicitDynamic { rho_infinity: rho, history_interval: Some(h), ..ImplicitDynamic::new(2.0, h) };
            let shake = Amplitude::Periodic { frequency: big, start_time: 0.0, a0: 0.0, terms: vec![PeriodicTerm { a: 0.0, b: 1.0 }] };
            let res = solve(&on_a_moving_support(k, m, g, shake, step));
            let (mut worst, mut balance, mut most) = (0.0_f64, 0.0_f64, 0.0_f64);
            for (i, t) in res.history.time.iter().enumerate() {
                let (u, base) = (res.history.displacement[i][0][0], res.history.displacement[i][1][0]);
                assert!((base - g * (big * t).sin()).abs() < 1e-12 * g, "{base} at {t}");
                worst = worst.max((u - g / (1.0 - r * r) * ((big * t).sin() - r * (omega * t).sin())).abs());
                let e = res.history.energies[i];
                (balance, most) = (balance.max(e.balance.abs()), most.max(e.kinetic + e.internal));
                if rho.is_none() {
                    let force = res.history.constraint_force[i][0];
                    assert!((force - k * (base - u)).abs() < 1e-9 * k * g, "{force} vs {} at {t}", k * (base - u));
                }
            }
            eprintln!("moving support, rho {rho:?}, h {h}: error {worst:.3e} of {g}, balance {balance:.3e} of {most:.3e}");
            errors.push(worst);
            if rho.is_none() {
                assert!(balance < 0.01 * most, "{balance} of {most}");
            }
        }
        for pair in errors.windows(2) {
            assert!((3.0..5.0).contains(&(pair[0] / pair[1])), "rho {rho:?}: {errors:?}");
        }
        assert!(errors[2] < 0.01 * g, "{errors:?}");
    }
}

/// A dashpot from the moving support to the ground, where nothing else is damped, dissipates
/// ∫ c u̇_g² dt = c G² Ω² (T/2 + sin 2ΩT / 4Ω) under G sin Ωt, and the energy account takes it in.
#[test]
fn a_dashpot_on_a_moving_support_dissipates() {
    let (k, m, g, big, c, end) = (400.0_f64, 4.0_f64, 0.02_f64, 6.0_f64, 50.0_f64, 2.0_f64);
    let shake = Amplitude::Periodic { frequency: big, start_time: 0.0, a0: 0.0, terms: vec![PeriodicTerm { a: 0.0, b: 1.0 }] };
    let mut model = on_a_moving_support(k, m, g, shake, ImplicitDynamic::new(end, 0.005));
    let base = Target::Set("base".into());
    model.add_spring("c", Spring::Dashpot { first: base, second: None, direction: Direction::Dof(1), coefficient: c }).unwrap();
    let e = solve(&model).energy;
    let lost = c * (g * big).powi(2) * (end / 2.0 + (2.0 * big * end).sin() / (4.0 * big));
    assert!((e.damping / lost - 1.0).abs() < 0.01, "{} vs {lost}", e.damping);
    assert!(e.balance.abs() < 0.01 * (lost + e.kinetic + e.internal), "{e:?}");
}

/// A block whose root moves at the constant velocity the rest starts with is carried along: every
/// node at v t, no strain, and the momentum and kinetic energy of the whole mass, the root's share
/// of the consistent mass included.
#[test]
fn a_block_carried_along_by_its_root_stays_unstrained() {
    let v = 3.0;
    let mut g = grid([3, 1, 1], ElementKind::Hex8, |q| q);
    let nodes: Vec<u32> = g.model.nodes().keys().copied().collect();
    g.model.add_set("everything", Set { nodes, ..Set::default() }).unwrap();
    let step = ImplicitDynamic {
        rho_infinity: Some(0.5),
        damping: Damping { alpha: 0.0, beta: 1e-3, ..Damping::default() },
        initial_velocities: vec![InitialVelocity { set: "everything".into(), velocity: [v, 0.0, 0.0] }],
        ..ImplicitDynamic::new(0.1, 0.01)
    };
    g.define(iso(1000.0, 0.3), Some(2.0), full(), Procedure::ImplicitDynamic(step));
    g.node_set("root", |q| near(q[0], 0.0));
    let values = [Some(v), Some(0.0), Some(0.0), None, None, None];
    g.model.add_boundary_condition("carry", BoundaryCondition::Displacement { target: Target::Set("root".into()), values }).unwrap();
    let step_name = g.model.steps()[0].name.clone();
    g.model.set_boundary_condition_active(&step_name, "carry", true).unwrap();
    let points = vec![AmplitudePoint { time: 0.0, value: 0.0 }, AmplitudePoint { time: 1.0, value: 1.0 }].into();
    g.model.add_amplitude("steady", Amplitude::Tabular { points }).unwrap();
    g.model.set_boundary_condition_amplitude("carry", Some("steady")).unwrap();
    let r = solve(&g.model);
    let last = r.frames.last().unwrap();
    for (d, w) in last.displacement.iter().zip(&last.velocity) {
        assert!((d[0] - v * r.time).abs() < 1e-9 && (w[0] - v).abs() < 1e-9, "{d:?} {w:?}");
    }
    let energy = 0.5 * r.total_mass * v * v;
    for (e, p) in r.history.energies.iter().zip(&r.history.momentum) {
        assert!((e.kinetic / energy - 1.0).abs() < 1e-9 && e.internal.abs() < 1e-9 * energy, "{e:?}");
        assert!(e.balance.abs() < 1e-9 * energy && e.damping.abs() < 1e-9 * energy, "{e:?}");
        assert!((p[0] / (r.total_mass * v) - 1.0).abs() < 1e-9, "{p:?}");
    }
}

/// Two boundary conditions that move one node by different amplitudes, and an amplitude that
/// jumps after the start, are refused by name.
#[test]
fn motions_no_support_can_follow_are_refused() {
    let ramp = || Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: 0.0 }, AmplitudePoint { time: 1.0, value: 1.0 }].into() };
    let refusal = |m: &Model| solve_implicit_dynamic(m, None, &ImplicitDynamicOptions::default(), &Limits::default()).unwrap_err().to_string();
    let mut m = on_a_moving_support(400.0, 4.0, 0.1, ramp(), ImplicitDynamic::new(1.0, 0.1));
    m.add_amplitude("other", ramp()).unwrap();
    let again = BoundaryCondition::Displacement { target: Target::Set("base".into()), values: [Some(0.1), None, None, None, None, None] };
    m.add_boundary_condition("again", again).unwrap();
    m.set_boundary_condition_active("Step", "again", true).unwrap();
    m.set_boundary_condition_amplitude("again", Some("other")).unwrap();
    let e = refusal(&m);
    assert!(e.contains("does not follow the same amplitude"), "{e}");

    // Within the step, and at its last increment.
    for start_time in [0.5, 1.0] {
        let late = Amplitude::Periodic { frequency: 6.0, start_time, a0: 0.0, terms: vec![PeriodicTerm { a: 1.0, b: 0.0 }] };
        let e = refusal(&on_a_moving_support(400.0, 4.0, 0.1, late, ImplicitDynamic::new(1.0, 0.1)));
        assert!(e.contains("amplitude `motion` jumps"), "{start_time}: {e}");
    }
}

/// Listed times get a frame and a history sample at the nearest increment, the same as a step
/// that keeps every increment has there; without an interval only those, the start and the end.
#[test]
fn listed_times_get_a_frame_and_a_history_sample() {
    let release = |step: ImplicitDynamic| {
        let initial = vec![InitialVelocity { set: "n".into(), velocity: [1.5, 0.0, 0.0] }];
        solve(&oscillator(400.0, 4.0, ImplicitDynamic { history_nodes: Some("n".into()), initial_velocities: initial, ..step }))
    };
    let every = release(ImplicitDynamic { output_interval: Some(0.01), history_interval: Some(0.01), ..ImplicitDynamic::new(1.0, 0.01) });
    assert_eq!((every.frames.len(), every.history.time.len()), (101, 101));
    let listed = release(ImplicitDynamic { output_times: vec![0.5, 0.123, 0.124], history_interval: Some(1.0), ..ImplicitDynamic::new(1.0, 0.01) });
    let at = [0usize, 12, 50, 100];
    assert_eq!((listed.frames.len(), listed.history.time.len()), (at.len(), at.len()));
    for (k, i) in at.into_iter().enumerate() {
        assert_eq!(listed.frames[k], every.frames[i]);
        assert_eq!(listed.history.time[k], every.history.time[i]);
        assert_eq!(listed.history.displacement[k], every.history.displacement[i]);
        assert_eq!(listed.history.energies[k], every.history.energies[i]);
    }
}

/// A block that swings from an initial velocity, with Rayleigh damping `step` on the step and
/// `material` on its material.
fn swinging_block(step: Damping, material: Option<Damping>) -> DynamicResult {
    let mut g = grid([3, 1, 1], ElementKind::Hex8, |q| q);
    let nodes: Vec<u32> = g.model.nodes().keys().copied().collect();
    g.model.add_set("everything", Set { nodes, ..Set::default() }).unwrap();
    let settings = ImplicitDynamic {
        rho_infinity: Some(0.8),
        damping: step,
        initial_velocities: vec![InitialVelocity { set: "everything".into(), velocity: [0.0, 0.0, 1.0] }],
        ..ImplicitDynamic::new(0.5, 0.01)
    };
    g.define(iso(1000.0, 0.3), Some(2.0), full(), Procedure::ImplicitDynamic(settings));
    g.fixed("root", |q| near(q[0], 0.0));
    let mut m = g.model.material("Mat").cloned().unwrap();
    m.damping = material;
    g.model.replace_material("Mat", m).unwrap();
    solve(&g.model)
}

/// The one material's damping is the step's: the same motion, reactions and energy account, to
/// round-off; and the two add up.
#[test]
fn a_material_s_damping_is_the_step_s_over_its_elements() {
    let (d, half) = (Damping::rayleigh(0.6, 4e-3), Damping::rayleigh(0.3, 2e-3));
    let step = swinging_block(d, None);
    let lost = step.energy.damping;
    assert!(lost > 0.01 * step.initial_kinetic, "{:?}", step.energy);
    for r in [swinging_block(Damping::default(), Some(d)), swinging_block(half, Some(half))] {
        assert!((r.energy.damping / lost - 1.0).abs() < 1e-9, "{:?} vs {:?}", r.energy, step.energy);
        assert_eq!(r.frames.len(), step.frames.len());
        for (a, b) in r.frames.iter().zip(&step.frames) {
            for (x, y) in a.displacement.iter().flatten().zip(b.displacement.iter().flatten()) {
                assert!((x - y).abs() < 1e-9, "{x} vs {y}");
            }
        }
        assert_eq!(r.history.constraint_force.len(), step.history.constraint_force.len());
        let most = step.history.constraint_force.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
        assert!(most > 0.0);
        for (x, y) in r.history.constraint_force.iter().flatten().zip(step.history.constraint_force.iter().flatten()) {
            assert!((x - y).abs() < 1e-9 * most, "{x} vs {y}");
        }
    }
}

/// A structural loss factor on a material is refused: it is a harmonic step's.
#[test]
fn a_material_takes_no_structural_loss_factor() {
    let m = Material { density: Some(1.0), damping: Some(Damping { structural: 0.02, ..Damping::default() }), ..Material::default() };
    let e = m.validate().unwrap_err().to_string();
    assert!(e.contains("structural loss factor"), "{e}");
}

/// A support that accelerates at a constant A from rest: the mass lags it by (A/ω²)(1 − cos ωt),
/// u = ½At² − (A/ω²)(1 − cos ωt) (Chopra §3.1 for the relative motion), with second-order errors,
/// and the support itself is at ½At² exactly.
#[test]
fn a_support_s_acceleration_table_moves_it() {
    let (k, m, a) = (400.0_f64, 4.0_f64, 3.0_f64);
    let omega = (k / m).sqrt();
    let mut errors = Vec::new();
    for n in [100u32, 200] {
        let h = 1.0 / f64::from(n);
        let points = vec![AmplitudePoint { time: 0.0, value: a }, AmplitudePoint { time: 2.0, value: a }].into();
        let step = ImplicitDynamic { history_interval: Some(h), ..ImplicitDynamic::new(1.0, h) };
        let r = solve(&on_a_moving_support(k, m, 1.0, Amplitude::Acceleration { points }, step));
        let mut worst = 0.0_f64;
        for (t, d) in r.history.time.iter().zip(&r.history.displacement) {
            let base = 0.5 * a * t * t;
            assert!((d[1][0] - base).abs() < 1e-12, "{} vs {base}", d[1][0]);
            worst = worst.max((d[0][0] - (base - a / (omega * omega) * (1.0 - (omega * t).cos()))).abs());
        }
        errors.push(worst);
    }
    eprintln!("accelerated support: errors {errors:?}");
    assert!((3.0..5.0).contains(&(errors[0] / errors[1])) && errors[1] < 0.01 * a / (omega * omega), "{errors:?}");
}
