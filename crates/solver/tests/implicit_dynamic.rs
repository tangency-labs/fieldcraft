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
//! - The constraint force: a load on a held reference point is in it, and with α < 0 a frictionless
//!   inclined plane takes no tangential force (the reactions come from the HHT-α equilibrium).
//! - Shells and beams keep no stresses in the frames, with a warning.
//! - A bent bar one element thick shows a small part of its stress, since a frame keeps an element's
//!   mean: the run says how small, measured against the static step the damped motion settles to.
//! - The same bits on 1 and 4 threads; every refusal and limit.
#![allow(clippy::needless_range_loop)]

mod common;

use std::f64::consts::{FRAC_1_SQRT_2, PI};

use common::*;
use fieldcraft_model::steps::{Damping, ImplicitDynamic};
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
    let energies = |alpha: f64| -> ([f64; 2], [f64; 2]) {
        let step = ImplicitDynamic {
            hht_alpha: alpha,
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
    let (start, end_newmark) = energies(0.0);
    let (_, end_hht) = energies(-0.1);
    let ratio = |end: [f64; 2]| [end[0] / start[0], end[1] / start[1]];
    eprintln!("ω {omega:?}, ωh {:?}: modal energy kept, α = 0: {:?}; α = −0.1: {:?}", omega.map(|w| w * h), ratio(end_newmark), ratio(end_hht));
    for r in ratio(end_newmark) {
        assert!((r - 1.0).abs() < 1e-8, "average acceleration keeps both modes: {r}");
    }
    let [low, high] = ratio(end_hht);
    assert!(high < 1e-12, "HHT-α damps the unresolved mode: {high}");
    assert!((low - 1.0).abs() < 1e-3, "and keeps the resolved one: {low}");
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
    let (m, kx, ky, f, alpha, h) = (2.0_f64, 300.0_f64, 100.0_f64, 6.0_f64, -0.1_f64, 0.01_f64);
    let step = ImplicitDynamic { hht_alpha: alpha, history_interval: Some(h), history_nodes: Some("n".into()), ..ImplicitDynamic::new(1.0, h) };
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
    assert_eq!(r.hht_alpha, alpha);
    assert_eq!(r.history.time.len(), 101);

    let (kt, knt, fn_) = ((kx + ky) / 2.0, (kx - ky) / 2.0, f * FRAC_1_SQRT_2);
    let along = |d: &[f64; 3]| (d[0] - d[1]) * FRAC_1_SQRT_2;
    let s: Vec<f64> = r.history.displacement.iter().map(|d| along(&d[0])).collect();
    let mut unweighted: f64 = 0.0;
    for (i, c) in r.history.constraint_force.iter().enumerate() {
        let (now, before) = (s[i], if i == 0 { s[0] } else { s[i - 1] });
        let tangential = along(c);
        let normal = (c[0] + c[1]) * FRAC_1_SQRT_2;
        let expected = knt * ((1.0 + alpha) * now - alpha * before) - fn_;
        assert!(tangential.abs() < 1e-10 * f, "sample {i}: tangential reaction {tangential:e}");
        assert!((normal - expected).abs() < 1e-10 * f, "sample {i}: normal reaction {normal} vs {expected}");
        assert_eq!(c[2], 0.0);
        unweighted = unweighted.max((alpha * kt * (now - before)).abs());
    }
    eprintln!("inclined plane, α = {alpha}: the unweighted residual's tangential reaction would reach {unweighted:.4} (by hand 0.042)");
    assert!(unweighted > 0.02, "the case moves enough to tell the two residuals apart: {unweighted}");
    // The motion: the static slide F·t/k_t = 0.02121 is reached and passed.
    let static_slide = fn_ / kt;
    assert!(s.iter().any(|x| *x > 1.5 * static_slide), "{static_slide}");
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

/// A cantilever 10 × 1 × 1 of hex20, `layers` thick, its end pushed sideways or pulled, damped so
/// that it settles without overshoot: the last frame is the static state.
fn settled(layers: usize, traction: [f64; 3]) -> (f64, f64, Vec<String>) {
    let mut g = grid([10, 1, layers], ElementKind::Hex20, |q| [10.0 * q[0], q[1], q[2]]);
    // Three times critical for the first mode, ω₁ = 0.321 (Craig & Kurdila §12.4), over ten of its periods;
    // HHT-α for the modes the increment does not resolve.
    let step = ImplicitDynamic { hht_alpha: -0.3, damping: Damping { alpha: 2.0, beta: 0.0, structural: 0.0 }, ..ImplicitDynamic::new(200.0, 0.5) };
    g.define(iso(1000.0, 0.0), Some(1.0), full(), Procedure::ImplicitDynamic(step));
    g.fixed("root", |q| near(q[0], 0.0));
    g.face_set("end", |q| near(q[0], 1.0));
    g.load("push", Load::Traction { set: "end".into(), vector: traction });
    let r = solve_implicit_dynamic(&g.model, Some("Step"), &ImplicitDynamicOptions::default(), &Limits::default()).unwrap();
    // What the means show at the nodes, as a contour draws them.
    let mut at = std::collections::BTreeMap::<u32, ([f64; 6], f64)>::new();
    for (label, s) in r.elements.iter().zip(&r.frames.last().unwrap().stress) {
        for n in &g.model.element(*label).unwrap().nodes {
            let (sum, count) = at.entry(*n).or_default();
            sum.iter_mut().zip(s).for_each(|(a, b)| *a += b);
            *count += 1.0;
        }
    }
    let shown = at.values().map(|(s, n)| fieldcraft_fem::material::von_mises(&s.map(|x| x / n))).fold(0.0, f64::max);
    let mut still = g.model.step("Step").cloned().unwrap();
    still.name = "Still".into();
    still.procedure = Procedure::Static {};
    g.model.add_step(still, None).unwrap();
    let truth = solve_static(&g.model, Some("Still"), &Limits::default()).unwrap().von_mises.into_iter().fold(0.0, f64::max);
    (shown, truth, r.warnings)
}

#[test]
fn a_bent_part_says_how_much_of_its_stress_the_means_hide() {
    let said = |warnings: &[String]| -> Option<f64> {
        let w = warnings.iter().find(|w| w.contains("the stresses of this step are too low"))?;
        w.split(" times the largest one shown").next()?.rsplit(' ').next()?.parse().ok()
    };
    for (layers, least) in [(1, 5.0), (2, 1.8)] {
        let (shown, truth, warnings) = settled(layers, [0.0, 0.0, -1.0]);
        let times = said(&warnings).unwrap_or_else(|| panic!("{layers} layers: {warnings:?}"));
        eprintln!("{layers} layers: shown {shown:.2}, static {truth:.2}, said {times}");
        assert!(times > least && (times * shown / truth - 1.0).abs() < 1e-2, "{layers} layers: {times} × {shown} for {truth}");
        // It is highest at the root.
        let node: u32 = warnings.iter().find_map(|w| w.split("at node ").nth(1)?.split('.').next()?.parse().ok()).unwrap();
        assert!(near(grid([10, 1, layers], ElementKind::Hex20, |q| q).model.node(node).unwrap().xyz[0], 0.0), "{node}: {warnings:?}");
    }
    // Stress that does not vary inside an element is not hidden.
    let (shown, truth, warnings) = settled(1, [1.0, 0.0, 0.0]);
    assert!((shown / truth - 1.0).abs() < 1e-2 && !warnings.iter().any(|w| w.contains("too low")), "{shown} for {truth}: {warnings:?}");
}

/// A free part thrown as a whole has no stress to hide; the round-off of its strains is not taken
/// for some. Distorted, since a cube's strains cancel to the last digit.
#[test]
fn a_part_that_flies_freely_hides_no_stress() {
    for i in 0..20 {
        let s = 0.02 * f64::from(i);
        let mut g = grid([3, 2, 1], ElementKind::Hex8, |q| [3.0 * q[0] + s * q[1] * q[2], q[1] + 0.7 * s * q[0], q[2] + 1.3 * s * q[0] * q[1]]);
        g.node_set("body", |_| true);
        let step = ImplicitDynamic {
            initial_velocities: vec![InitialVelocity { set: "body".into(), velocity: [1.0, 0.3 + s, -2.0] }],
            ..ImplicitDynamic::new(1.0, 0.05)
        };
        g.define(iso(1000.0, 0.3), Some(1.0), full(), Procedure::ImplicitDynamic(step));
        let r = solve_implicit_dynamic(&g.model, Some("Step"), &ImplicitDynamicOptions::default(), &Limits::default()).unwrap();
        assert!(r.frames.last().unwrap().displacement.iter().all(|u| (u[0] - 1.0).abs() < 1e-9), "it moves by one");
        assert!(!r.warnings.iter().any(|w| w.contains("too low")), "{s}: {:?}", r.warnings);
    }
    // It does not hide the stress of another part, which bends where it is.
    let mut g = grid([10, 1, 1], ElementKind::Hex20, |q| [10.0 * q[0], q[1], q[2]]);
    let (n, e) = (*g.model.nodes().keys().last().unwrap(), *g.model.elements().keys().last().unwrap());
    let flier = grid([1, 1, 1], ElementKind::Hex8, |q| [q[0], 5.0 + q[1], q[2]]);
    for (l, x) in flier.model.nodes() {
        g.model.set_node(l + n, x.xyz).unwrap();
    }
    for (l, x) in flier.model.elements() {
        g.model.set_element(l + e, x.kind, x.nodes.iter().map(|k| k + n).collect()).unwrap();
    }
    g.model.add_set("thrown", Set { nodes: flier.model.nodes().keys().map(|l| l + n).collect(), ..Set::default() }).unwrap();
    let step = ImplicitDynamic {
        initial_velocities: vec![InitialVelocity { set: "thrown".into(), velocity: [0.0, 1e12, 0.0] }],
        ..ImplicitDynamic::new(20.0, 0.5)
    };
    g.define(iso(1000.0, 0.0), Some(1.0), full(), Procedure::ImplicitDynamic(step));
    g.fixed("root", |q| near(q[0], 0.0));
    g.model.add_load("weight", Load::Gravity { acceleration: [0.0, 0.0, -0.01], set: None }).unwrap();
    g.model.set_load_active("Step", "weight", true).unwrap();
    let r = solve_implicit_dynamic(&g.model, Some("Step"), &ImplicitDynamicOptions::default(), &Limits::default()).unwrap();
    assert!(r.warnings.iter().any(|w| w.contains("too low")), "{:?}", r.warnings);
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

    // A prescribed motion: the model check refuses it.
    let mut m = base();
    m.add_boundary_condition(
        "push",
        BoundaryCondition::Displacement { target: Target::Set("n".into()), values: [Some(0.1), None, None, None, None, None] },
    )
    .unwrap();
    m.set_boundary_condition_active("Step", "push", true).unwrap();
    let e = err(&m, &defaults.0, &defaults.1);
    assert!(e.contains("a prescribed motion is not supported yet"), "{e}");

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
