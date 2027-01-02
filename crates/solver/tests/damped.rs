//! Damped natural frequencies ([`fieldcraft_solver::damped`]) against closed forms.
//!
//! - An oscillator with a dashpot: f_d = f_n √(1 − ζ²), ζ = c / (2√(km)); above critical damping,
//!   two real rates (L. Meirovitch, *Fundamentals of Vibrations*, McGraw-Hill 2001, §2.2).
//! - Chains of masses whose dashpots couple the undamped modes: each eigenvalue is a root of the
//!   characteristic polynomial written here, with the shape it gives; free ones have their
//!   rigid-body motion left out, or slowed by a dashpot to the ground.
//! - A fixed–free bar with a dashpot on its end. With u = sinh(λx/a), a = √(E/ρ), the end's balance
//!   EA u′ + cλu = 0 is coth(λL/a) = −r, r = c/(ρAa) the dashpot's share of the bar's impedance
//!   (K. F. Graff, *Wave Motion in Elastic Solids*, Dover 1991, §2.2 for the bar), so
//!   λL/a = ½ ln|(1 − r)/(1 + r)| + iπ(n + ½) for r < 1 and + iπn for r > 1: every mode dies away
//!   at one rate, and above r = 1 the lowest does not swing.
//! - Rayleigh damping: ζ = α/(2ω) + βω/2 of the undamped modes.

use std::f64::consts::{PI, TAU};

use fieldcraft_model::*;
use fieldcraft_solver::{DampedInput, DampedMode, DampedResult, Error, FrequencyOptions, Limits, MassKind, solve_damped, solve_frequency};
use num_complex::Complex64;

fn input(modes: usize) -> DampedInput {
    DampedInput { damping: Damping::default(), modes, mass: MassKind::Consistent }
}

fn solve(m: &Model, i: &DampedInput) -> DampedResult {
    let r = solve_damped(m, None, i, &Limits::default()).unwrap();
    eprintln!("basis {} moved by {:e}; {:?} {:?}", r.basis, r.basis_change, r.modes.iter().map(lambda).collect::<Vec<_>>(), r.creeping);
    r
}

fn lambda(m: &DampedMode) -> Complex64 {
    Complex64::new(-m.decay_rate, TAU * m.frequency)
}

/// Masses along X that move along X only, with springs and dashpots (first, second or the ground,
/// value) between them, and a frequency step.
fn chain(masses: &[f64], springs: &[(u32, Option<u32>, f64)], dashpots: &[(u32, Option<u32>, f64)]) -> Model {
    let mut m = Model::default();
    let at = |n: u32| Target::Set(format!("n{n}"));
    for (n, mass) in (1u32..).zip(masses) {
        m.set_node(n, [f64::from(n), 0.0, 0.0]).unwrap();
        m.add_set(&format!("n{n}"), Set { nodes: vec![n], ..Set::default() }).unwrap();
        m.add_mass(&format!("m{n}"), PointMass { target: at(n), mass: Some(Mass::Isotropic(*mass)), inertia: None }).unwrap();
    }
    let all = (1u32..).zip(masses).map(|(n, _)| n).collect();
    m.add_set("all", Set { nodes: all, ..Set::default() }).unwrap();
    for (i, (first, second, stiffness)) in springs.iter().enumerate() {
        let spring = Spring::Spring { first: at(*first), second: second.map(at), direction: Direction::Dof(1), stiffness: *stiffness };
        m.add_spring(&format!("k{i}"), spring).unwrap();
    }
    for (i, (first, second, coefficient)) in dashpots.iter().enumerate() {
        let dashpot = Spring::Dashpot { first: at(*first), second: second.map(at), direction: Direction::Dof(1), coefficient: *coefficient };
        m.add_spring(&format!("c{i}"), dashpot).unwrap();
    }
    let guide = BoundaryCondition::Displacement { target: Target::Set("all".into()), values: [None, Some(0.0), Some(0.0), None, None, None] };
    m.add_boundary_condition("guide", guide).unwrap();
    let mut step = Step::new("Modes", Procedure::Frequency { modes: 1, min_hz: None, max_hz: None });
    step.boundary_conditions.insert("guide".into());
    m.add_step(step, None).unwrap();
    m
}

#[test]
fn an_oscillator_swings_below_critical_damping_and_creeps_above_it() {
    let (k, m) = (400.0_f64, 2.5_f64);
    let natural = (k / m).sqrt();
    for ratio in [0.05_f64, 0.6] {
        let c = 2.0 * ratio * (k * m).sqrt();
        let r = solve(&chain(&[m], &[(1, None, k)], &[(1, None, c)]), &input(1));
        let mode = &r.modes[0];
        assert!((mode.natural_frequency * TAU / natural - 1.0).abs() < 1e-10);
        assert!((mode.frequency * TAU / natural - (1.0 - ratio * ratio).sqrt()).abs() < 1e-10);
        assert!((mode.damping - ratio).abs() < 1e-10 && (mode.decay_rate / natural - ratio).abs() < 1e-10);
        assert_eq!((r.creeping.len(), r.rigid, r.labels.as_slice()), (0, 0, &[1][..]));
        assert!((mode.shape[0][0] - 1.0).norm_sqr() < 1e-24);
        assert!(r.warnings.is_empty(), "{:?}", r.warnings);
    }
    let ratio = 3.0_f64;
    let r = solve(&chain(&[m], &[(1, None, k)], &[(1, None, 2.0 * ratio * (k * m).sqrt())]), &input(1));
    assert!(r.modes.is_empty());
    let root = (ratio * ratio - 1.0).sqrt();
    // Only one motion was asked for: the slow one.
    assert_eq!(r.creeping.len(), 1);
    assert!((r.creeping[0] / (natural * (ratio - root)) - 1.0).abs() < 1e-10);
    assert!(r.warnings.iter().any(|w| w.contains("found 0 of the 1")), "{:?}", r.warnings);
}

/// At critical damping both roots are −ω and Q(−ω) is zero: the motion is listed as one that creeps. Both roots are,
/// when there is room for them, and the oscillator beside it still swings.
#[test]
fn a_critically_damped_oscillator_creeps_at_its_natural_rate() {
    let r = solve(&chain(&[1.0], &[(1, None, 1.0)], &[(1, None, 2.0)]), &input(1));
    assert_eq!((r.modes.len(), r.creeping.len()), (0, 1));
    assert!((r.creeping[0] - 1.0).abs() < 1e-10, "{:?}", r.creeping);

    let r = solve(&chain(&[1.0, 1.0], &[(1, None, 1.0), (2, None, 9.0)], &[(1, None, 2.0), (2, None, 0.6)]), &input(2));
    assert_eq!(r.modes.len(), 1);
    assert!((r.modes[0].natural_frequency * TAU / 3.0 - 1.0).abs() < 1e-10 && (r.modes[0].damping - 0.1).abs() < 1e-10);
    assert!(!r.creeping.is_empty() && r.creeping.iter().all(|c| (c - 1.0).abs() < 1e-7), "{:?}", r.creeping);
    assert!(!r.warnings.iter().any(|w| w.contains("refined to the same")), "{:?}", r.warnings);
}

/// Eleven oscillators on springs of 1 to 11 N/m, and α = 2√10.5: the ten slowest creep, and only the last, past the
/// modes one request starts from, swings, at −√10.5 ± i√0.5. The same when dashpots give that damping.
#[test]
fn the_search_goes_on_past_modes_damped_beyond_critical() {
    let springs: Vec<(u32, Option<u32>, f64)> = (1u32..=11).map(|n| (n, None, f64::from(n))).collect();
    let c = 2.0 * 10.5_f64.sqrt();
    let dashpots: Vec<(u32, Option<u32>, f64)> = (1u32..=11).map(|n| (n, None, c)).collect();
    let rayleigh = DampedInput { damping: Damping::rayleigh(c, 0.0), ..input(1) };
    for (dashpots, input) in [(Vec::new(), rayleigh), (dashpots, input(1))] {
        let r = solve(&chain(&[1.0; 11], &springs, &dashpots), &input);
        assert_eq!(r.modes.len(), 1, "{:?}", r.warnings);
        let l = lambda(&r.modes[0]);
        assert!((l - Complex64::new(-(10.5_f64.sqrt()), 0.5_f64.sqrt())).norm_sqr().sqrt() < 1e-8, "{l}");
        assert!(!r.warnings.iter().any(|w| w.contains("searched")), "{:?}", r.warnings);
    }
}

/// Two masses with a dashpot on the first alone: (m₁λ² + cλ + k₁ + k₂)(m₂λ² + k₂) = k₂², and the
/// second mass moves k₂/(m₂λ² + k₂) times the first.
#[test]
fn a_dashpot_on_one_of_two_masses_couples_their_modes() {
    let ([m1, m2], [k1, k2], c) = ([2.0, 1.0], [900.0, 400.0], 12.0);
    let r = solve(&chain(&[m1, m2], &[(1, None, k1), (1, Some(2), k2)], &[(1, None, c)]), &input(2));
    assert_eq!(r.modes.len(), 2);
    for mode in &r.modes {
        let l = lambda(mode);
        let (first, second) = (m1 * l * l + c * l + k1 + k2, m2 * l * l + k2);
        assert!((first * second - k2 * k2).norm_sqr().sqrt() < 1e-9 * k2 * k2, "{l}");
        let ratio = mode.shape[1][0] / mode.shape[0][0];
        assert!((ratio - k2 / second).norm_sqr().sqrt() < 1e-7 * ratio.norm_sqr().sqrt(), "{ratio}");
        // Not one of the two moves in step with the other, as they would without the dashpot.
        assert!(ratio.im.abs() > 1e-3);
    }
    // The four roots λ sum to −c/m₁, and two pairs hold them all.
    let sum: f64 = r.modes.iter().map(|m| 2.0 * m.decay_rate).sum();
    assert!((sum * m1 / c - 1.0).abs() < 1e-9);
}

/// Two free masses with a spring between them. A dashpot beside it damps their relative motion
/// alone, on the reduced mass; one to the ground slows the rigid-body motion too:
/// m₁m₂λ³ + cm₂λ² + k(m₁ + m₂)λ + ck = 0.
#[test]
fn free_masses_leave_their_rigid_motion_out_or_have_it_slowed() {
    let ([m1, m2], k, c) = ([2.0, 3.0], 500.0, 4.0);
    let r = solve(&chain(&[m1, m2], &[(1, Some(2), k)], &[(1, Some(2), c)]), &input(1));
    let reduced = m1 * m2 / (m1 + m2);
    assert_eq!((r.modes.len(), r.creeping.len(), r.rigid), (1, 0, 1));
    assert!((r.modes[0].natural_frequency * TAU / (k / reduced).sqrt() - 1.0).abs() < 1e-9);
    assert!((r.modes[0].damping / (c / (2.0 * (k * reduced).sqrt())) - 1.0).abs() < 1e-9);

    let r = solve(&chain(&[m1, m2], &[(1, Some(2), k)], &[(1, None, c)]), &input(1));
    assert_eq!((r.modes.len(), r.creeping.len(), r.rigid), (1, 1, 0));
    for l in [lambda(&r.modes[0]), Complex64::from(-r.creeping[0])] {
        let terms = [m1 * m2 * l * l * l, c * m2 * l * l, k * (m1 + m2) * l, Complex64::from(c * k)];
        let size: f64 = terms.iter().map(|z| z.norm_sqr().sqrt()).sum();
        assert!(terms.iter().sum::<Complex64>().norm_sqr().sqrt() < 1e-9 * size, "{l}");
    }
}

const L: f64 = 2.0;
const E: f64 = 2.0e11;
const AREA: f64 = 1e-4;
const RHO: f64 = 7800.0;
const ELEMENTS: u32 = 100;

/// The bar along X, fixed at x = 0, with a dashpot of `r` times its impedance at x = L.
fn bar(r: f64) -> Model {
    let mut m = Model::default();
    for i in 0..=ELEMENTS {
        m.set_node(i + 1, [L * f64::from(i) / f64::from(ELEMENTS), 0.0, 0.0]).unwrap();
    }
    for i in 1..=ELEMENTS {
        m.set_element(i, ElementKind::Rod2, vec![i, i + 1]).unwrap();
    }
    m.add_set("bar", Set { elements: (1..=ELEMENTS).collect(), ..Set::default() }).unwrap();
    m.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_set("line", Set { nodes: (1..=ELEMENTS + 1).collect(), ..Set::default() }).unwrap();
    m.add_set("tip", Set { nodes: vec![ELEMENTS + 1], ..Set::default() }).unwrap();
    let steel = Material { elastic: Some(Elastic::Isotropic { young: E, poisson: 0.3 }), density: Some(RHO), ..Material::default() };
    m.add_material("Steel", steel).unwrap();
    let section = Section {
        set: "bar".into(),
        material: "Steel".into(),
        kind: SectionKind::Rod { area: AREA },
        formulation: Formulation::default(),
        reference_point: None,
    };
    m.add_section("bar", section).unwrap();
    m.add_boundary_condition("root", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    let line = BoundaryCondition::Displacement { target: Target::Set("line".into()), values: [None, Some(0.0), Some(0.0), None, None, None] };
    m.add_boundary_condition("line", line).unwrap();
    if r > 0.0 {
        let coefficient = r * RHO * AREA * (E / RHO).sqrt();
        let end = Spring::Dashpot { first: Target::Set("tip".into()), second: None, direction: Direction::Dof(1), coefficient };
        m.add_spring("end", end).unwrap();
    }
    let mut step = Step::new("Modes", Procedure::Frequency { modes: 3, min_hz: None, max_hz: None });
    step.boundary_conditions = ["root".to_string(), "line".to_string()].into();
    m.add_step(step, None).unwrap();
    m
}

/// Three modes of the bar below and above the matching impedance r = 1, to 5·10⁻⁴: linear elements
/// raise mode n's frequency by (κh)²/24, 2.6·10⁻⁴ for the third.
#[test]
fn a_bar_with_a_dashpot_on_its_end_loses_every_mode_at_one_rate() {
    let unit = (E / RHO).sqrt() / L;
    for (ratio, first) in [(0.5_f64, 0.5), (2.0, 1.0)] {
        let r = solve(&bar(ratio), &input(3));
        let rate = -0.5 * ((1.0 - ratio) / (1.0 + ratio)).abs().ln();
        assert_eq!(r.modes.len(), 3);
        for (n, mode) in r.modes.iter().enumerate() {
            let want = Complex64::new(-rate, PI * (n as f64 + first));
            let error = (lambda(mode) / unit - want).norm_sqr().sqrt() / want.norm_sqr().sqrt();
            assert!(error < 5e-4, "r {ratio}, mode {n}: {error:e}");
        }
        assert_eq!(r.creeping.len(), usize::from(ratio > 1.0), "{:?}", r.creeping);
        if let Some(c) = r.creeping.first() {
            assert!((c / unit / rate - 1.0).abs() < 5e-4, "{c}");
        }
        assert!(r.basis_change < 1e-2, "{}", r.basis_change);
        assert!(r.warnings.is_empty(), "{:?}", r.warnings);
        let again = fieldcraft_parallel::with_threads(1, || solve(&bar(ratio), &input(3)));
        assert_eq!(r, again);
    }
}

#[test]
fn rayleigh_damping_keeps_the_undamped_modes() {
    let m = bar(0.0);
    let (alpha, beta) = (150.0, 2e-6);
    let undamped = solve_frequency(&m, None, &FrequencyOptions::default(), &Limits::default()).unwrap();
    let r = solve(&m, &DampedInput { damping: Damping::rayleigh(alpha, beta), ..input(3) });
    assert_eq!((r.modes.len(), r.basis_change), (3, 0.0));
    for (d, u) in r.modes.iter().zip(&undamped.modes) {
        let w = TAU * u.frequency;
        assert!((d.natural_frequency / u.frequency - 1.0).abs() < 1e-9);
        assert!((d.damping / (alpha / (2.0 * w) + beta * w / 2.0) - 1.0).abs() < 1e-9);
    }
    // The same α and β beside a dashpot go through the coupled solution: a dashpot too small to
    // matter changes nothing.
    let with = solve(&bar(1e-12), &DampedInput { damping: Damping::rayleigh(alpha, beta), ..input(3) });
    assert_eq!(with.modes.len(), r.modes.len(), "the mixed path must find the same modes");
    for (a, b) in with.modes.iter().zip(&r.modes) {
        assert!((lambda(a) - lambda(b)).norm_sqr().sqrt() < 1e-8 * lambda(b).norm_sqr().sqrt());
    }
    let none = solve(&m, &input(1));
    assert!(none.modes[0].damping == 0.0 && none.warnings.iter().any(|w| w.contains("undamped")), "{:?}", none.warnings);
}

#[test]
fn what_it_cannot_do_is_refused() {
    let m = bar(0.5);
    let run = |i: DampedInput, limits: Limits| solve_damped(&m, None, &i, &limits);
    let limits = Limits::default();
    for modes in [0, 61, usize::MAX] {
        assert!(matches!(run(input(modes), limits), Err(Error::Invalid(_))));
    }
    let structural = Damping { structural: 0.02, ..Damping::default() };
    assert!(matches!(run(DampedInput { damping: structural, ..input(1) }, limits), Err(Error::NotSupported(_))));
    assert!(run(DampedInput { damping: Damping::rayleigh(f64::NAN, 0.0), ..input(1) }, limits).is_err());
    assert!(matches!(run(input(3), Limits { max_result_values: 10, ..limits }), Err(Error::Limit(_))));
    assert!(solve_damped(&Model::default(), None, &input(1), &limits).is_err());
}
