//! Secondary creep and stress relaxation in nonlinear static steps (#1876) against the closed
//! forms of a uniform bar: E = 100 000 MPa and dε_c/dt = A σ with A = 1e-7 MPa⁻¹ s⁻¹, loaded to
//! 100 MPa at once and held by the next step. Under a held stress the creep strain is A σ t;
//! under a held strain the stress is 100 exp(−E A t). The laws that follow the temperature are held
//! to the closed forms of the same bar.

mod common;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Limits, StaticResult, solve_nonlinear, solve_nonlinear_from, solve_static};

const E: f64 = 1.0e11;
const NU: f64 = 0.3;
const SIGMA: f64 = 1.0e8;
/// ε̇₀ at σ₀ = 100 MPa: A σ₀.
const RATE: f64 = 1.0e-5;

fn norton(reference_rate: f64, exponent: f64) -> Creep {
    Creep::Norton { reference_stress: SIGMA, reference_rate, exponent }
}

/// What the hold keeps.
#[derive(Clone, Copy, PartialEq)]
enum Held {
    Stress,
    Strain,
}

fn hold(duration: f64, increments: u32) -> NonlinearStatic {
    let size = 1.0 / f64::from(increments);
    NonlinearStatic {
        nonlinear_geometry: false,
        initial_increment: size,
        max_increment: size,
        max_increments: 10_000,
        duration: Some(duration),
        continues_from: Some("Step".into()),
        ..NonlinearStatic::default()
    }
}

/// A unit cube on three symmetry planes brought to 100 MPa along x at once by the step `Step`
/// (by its traction or its stretch), and held by the steps `holds`, each from the one before.
fn bar(kind: ElementKind, formulation: Formulation, held: Held, law: Creep, holds: &[(&str, NonlinearStatic)]) -> Grid {
    let mut g = grid([1, 1, 1], kind, |x| x);
    let at_once = NonlinearStatic { nonlinear_geometry: false, initial_increment: 1.0, ..NonlinearStatic::default() };
    g.define(iso(E, NU), None, formulation, Procedure::NonlinearStatic(at_once));
    g.model.replace_material("Mat", Material { elastic: Some(iso(E, NU)), creep: Some(law), ..Material::default() }).unwrap();
    g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
    match held {
        Held::Stress => {
            g.face_set("x1", |x| near(x[0], 1.0));
            g.load("pull", Load::Pressure { set: "x1".into(), magnitude: -SIGMA });
        }
        Held::Strain => {
            g.node_set("x1", |x| near(x[0], 1.0));
            g.bc(
                "pull",
                BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(SIGMA / E), None, None, None, None, None] },
            );
        }
    }
    let first = g.model.step("Step").unwrap().clone();
    for (name, settings) in holds {
        let procedure = Procedure::NonlinearStatic(settings.clone());
        g.model.add_step(Step { name: (*name).into(), procedure, ..first.clone() }, None).unwrap();
    }
    g
}

fn solve(g: &Grid, step: &str) -> StaticResult {
    solve_nonlinear(&g.model, Some(step), &Limits::default()).unwrap()
}

/// The axial stress, the same at every integration point, and the equivalent creep strain.
fn state(r: &StaticResult) -> (f64, f64) {
    let creep = r.nonlinear.as_ref().unwrap().creep.as_ref().unwrap();
    let (stress, strain) = (r.elements[0].points[0].stress[0], creep.end_points[0][0]);
    for (e, points) in r.elements.iter().zip(&creep.end_points) {
        assert_eq!(e.points.len(), points.len());
        for (p, c) in e.points.iter().zip(points) {
            assert!((p.stress[0] - stress).abs() < 1e-6 * SIGMA && p.stress[1].abs() < 1e-6 * SIGMA, "{:?}", p.stress);
            assert!((c - strain).abs() < 1e-6 * SIGMA / E, "{c} vs {strain}");
        }
    }
    (stress, strain)
}

fn hybrid() -> Formulation {
    Formulation { hybrid: true, ..Formulation::default() }
}

/// Held stress: ε_c = A σ t, 0.001 at 100 s, exact in time because the rate is constant; the bar
/// is 0.002 longer, creep keeps its volume.
#[test]
fn a_held_stress_creeps_at_a_constant_rate() {
    for (kind, formulation, name) in [
        (ElementKind::Hex8, full(), "hex8"),
        (ElementKind::Hex8, incompatible(), "hex8 incompatible"),
        (ElementKind::Hex8, hybrid(), "hex8 hybrid"),
        (ElementKind::Hex20, reduced(), "hex20 reduced"),
        (ElementKind::Tet10, full(), "tet10"),
    ] {
        let g = bar(kind, formulation, Held::Stress, norton(RATE, 1.0), &[("Hold", hold(100.0, 4))]);
        let r = solve(&g, "Hold");
        let (stress, strain) = state(&r);
        assert!((stress - SIGMA).abs() < 1e-6 * SIGMA, "{name}: {stress}");
        assert!((strain - 1e-3).abs() < 1e-9, "{name}: {strain}");
        let h = r.nonlinear.as_ref().unwrap();
        let end: Vec<[f64; 3]> = r.nodes.iter().zip(&r.displacement).filter(|(n, _)| near(g.param[n][0], 1.0)).map(|(_, u)| *u).collect();
        for u in &end {
            assert!((u[0] - 2e-3).abs() < 1e-8, "{name}: {u:?}");
        }
        assert_eq!(h.times(), Some(&[0.0, 25.0, 50.0, 75.0, 100.0][..]), "{name}");
        for (k, t) in [0.0, 25.0, 50.0, 75.0, 100.0].iter().enumerate() {
            for c in h.creep_strain(Some(k)).unwrap() {
                assert!((c - RATE * t).abs() < 1e-9, "{name}, {t} s: {c}");
            }
        }
        // The step's rate is constant, so the estimate is round-off.
        assert!(h.creep.as_ref().unwrap().error < 1e-9, "{name}");
    }
}

/// Held strain: σ = 100 exp(−E A t) MPa, 36.7879 at 100 s. N equal increments of backward Euler
/// give exactly 100/(1 + E A t/N)^N, so the error halves with the increment.
#[test]
fn a_held_strain_relaxes_exponentially_to_first_order_in_time() {
    let exact = SIGMA * libm::exp(-1.0);
    let mut errors = Vec::new();
    for n in [10u32, 20, 40, 80] {
        let r = solve(&bar(ElementKind::Hex8, full(), Held::Strain, norton(RATE, 1.0), &[("Hold", hold(100.0, n))]), "Hold");
        let (stress, strain) = state(&r);
        let backward = SIGMA / (1.0 + 1.0 / f64::from(n)).powi(i32::try_from(n).unwrap());
        assert!((stress - backward).abs() < 1e-6 * SIGMA, "{n}: {stress} vs {backward}");
        // The strain stays: what the stress loses, creep takes.
        assert!((stress / E + strain - SIGMA / E).abs() < 1e-6 * SIGMA / E, "{n}: {strain}");
        errors.push((stress - exact).abs());
    }
    for w in errors.windows(2) {
        assert!((1.9..2.1).contains(&(w[0] / w[1])), "{errors:?}");
    }
    assert!(errors[3] < 3e-3 * SIGMA, "{errors:?}");
}

/// A power law relaxes as σ^(1−n) = σ₀^(1−n) + (n − 1) E A t: with n = 3, E ε̇₀ t/σ₀ = 1 leaves
/// σ₀/√3.
#[test]
fn a_power_law_relaxes_to_its_closed_form() {
    let exact = SIGMA / 3f64.sqrt();
    let errors: Vec<f64> = [40u32, 80]
        .iter()
        .map(|n| {
            let g = bar(ElementKind::Hex8, full(), Held::Strain, norton(RATE, 3.0), &[("Hold", hold(100.0, *n))]);
            (state(&solve(&g, "Hold")).0 - exact).abs()
        })
        .collect();
    assert!(errors[1] < 5e-3 * SIGMA && (1.8..2.2).contains(&(errors[0] / errors[1])), "{errors:?}");
}

/// Stopped at 50 s and continued to 100 s, whether the first half is solved again or taken from
/// its stored result: the same state as in one step, for both holds.
#[test]
fn a_restart_at_half_time_continues_the_creep() {
    for held in [Held::Stress, Held::Strain] {
        let second = NonlinearStatic { continues_from: Some("Half".into()), ..hold(50.0, 10) };
        let halves = [("Half", hold(50.0, 10)), ("Rest", second), ("Whole", hold(100.0, 20))];
        let g = bar(ElementKind::Hex8, full(), held, norton(RATE, 2.0), &halves);
        let whole = state(&solve(&g, "Whole"));
        let half = solve(&g, "Half");
        let restarted = solve_nonlinear_from(&g.model, Some("Rest"), &Limits::default(), Some(&half)).unwrap();
        assert_eq!(restarted, solve(&g, "Rest"));
        // Frame 0 is the state at 50 s, creep strain included.
        let (from, to) = (half.nonlinear.as_ref().unwrap(), restarted.nonlinear.as_ref().unwrap());
        for (a, b) in from.creep_strain(None).unwrap().iter().zip(to.creep_strain(Some(0)).unwrap()) {
            assert!((a - b).abs() < 1e-15, "{a} vs {b}");
        }
        let rest = state(&restarted);
        assert!((rest.0 - whole.0).abs() < 1e-6 * SIGMA, "{rest:?} vs {whole:?}");
        assert!((rest.1 - whole.1).abs() < 1e-6 * SIGMA / E, "{rest:?} vs {whole:?}");
    }
}

/// With A = 0, or with no duration, a held strain keeps its stress.
#[test]
fn without_creep_the_stress_stays() {
    let g = bar(ElementKind::Hex8, full(), Held::Strain, norton(0.0, 1.0), &[("Hold", hold(100.0, 4))]);
    let (stress, strain) = state(&solve(&g, "Hold"));
    assert!((stress - SIGMA).abs() < 1e-6 * SIGMA && strain == 0.0, "{stress} {strain}");
    let still = NonlinearStatic { duration: None, ..hold(1.0, 4) };
    let r = solve(&bar(ElementKind::Hex8, full(), Held::Strain, norton(RATE, 1.0), &[("Hold", still)]), "Hold");
    let (stress, strain) = state(&r);
    assert!((stress - SIGMA).abs() < 1e-6 * SIGMA && strain == 0.0, "{stress} {strain}");
    assert_eq!(r.nonlinear.as_ref().unwrap().times(), None);
    assert!(r.warnings.iter().any(|w| w.contains("does not creep") && w.contains("no duration")), "{:?}", r.warnings);
}

/// The creep tolerance cuts back increments whose estimated error is above it and holds every
/// accepted one to it; a tighter one lands closer to the closed form.
#[test]
fn the_creep_tolerance_controls_the_increments() {
    let exact = SIGMA * libm::exp(-1.0);
    let run = |tol: Option<f64>| {
        let settings = NonlinearStatic { initial_increment: 0.5, max_increment: 1.0, creep_tolerance: tol, ..hold(100.0, 1) };
        let r = solve(&bar(ElementKind::Hex8, full(), Held::Strain, norton(RATE, 1.0), &[("Hold", settings)]), "Hold");
        let h = r.nonlinear.as_ref().unwrap();
        let cut = h.increments.iter().any(|i| i.cutback.as_deref().is_some_and(|c| c.contains("creep tolerance")));
        ((state(&r).0 - exact).abs(), h.creep.as_ref().unwrap().error, cut)
    };
    let (free, _, cut) = run(None);
    assert!(!cut);
    let (loose, loose_error, loose_cut) = run(Some(1e-5));
    let (tight, tight_error, _) = run(Some(1e-6));
    assert!(loose_cut && loose_error <= 1e-5 && tight_error <= 1e-6, "{loose_error} {tight_error}");
    assert!(tight < loose && loose < free, "{tight} {loose} {free}");
}

/// A for which the rate at σ is `rate` at `temperature`, with Q/R = 9000 K and σ₀ = 50 MPa.
fn sine(rate: f64, exponent: f64, temperature: f64) -> Creep {
    let activation_temperature = 9000.0;
    let rate = rate * (activation_temperature / temperature).exp() / 2f64.sinh().powf(exponent);
    Creep::HyperbolicSine { reference_stress: 0.5 * SIGMA, rate, exponent, activation_temperature, temperature }
}

/// Held stress: the hyperbolic sine law creeps at its constant rate A e^(−Q/(R T)) sinh(σ/σ₀)ⁿ, at
/// the law's own temperature and at that of a temperature load, whether or not the material
/// expands with it.
#[test]
fn the_hyperbolic_sine_follows_the_temperature_of_the_step() {
    let own = 400.0;
    let run = |heated: Option<f64>, expands: bool| {
        let law = sine(RATE, 3.0, own);
        let mut g = bar(ElementKind::Hex8, full(), Held::Stress, law, &[("Hold", hold(100.0, 4))]);
        if expands {
            let thermal =
                Thermal { conductivity: None, specific_heat: None, expansion: Some(Directional::Isotropic(1e-5)), reference_temperature: own };
            let material = Material { elastic: Some(iso(E, NU)), creep: Some(law), thermal: Some(thermal), ..Material::default() };
            g.model.replace_material("Mat", material).unwrap();
        }
        if let Some(temperature) = heated {
            g.node_set("heated", |_| true);
            g.load("hot", Load::Temperature { target: Target::Set("heated".into()), value: temperature });
            g.model.set_load_active("Hold", "hot", true).unwrap();
        }
        let r = solve(&g, "Hold");
        assert!(!r.warnings.iter().any(|w| w.contains("do not follow")), "{:?}", r.warnings);
        state(&r).1
    };
    assert!((run(None, false) - 100.0 * RATE).abs() < 1e-9);
    for expands in [false, true] {
        for t in [380.0f64, 420.0] {
            let exact = 100.0 * RATE * (9000.0 / own - 9000.0 / t).exp();
            let strain = run(Some(t), expands);
            assert!((strain - exact).abs() < 1e-6 * exact, "{t} K: {strain} vs {exact}");
        }
    }
}

/// Held strain with n = 1: dσ/dt = −E A′ sinh(σ/σ₀) has tanh(σ/(2 σ₀)) = tanh(1) exp(−E A′ t/σ₀),
/// 47.07 MPa at 100 s, to first order in time.
#[test]
fn the_hyperbolic_sine_relaxes_to_its_closed_form() {
    let scale = 0.5 * SIGMA;
    let factor = RATE / 2f64.sinh();
    let exact = 2.0 * scale * (1f64.tanh() * (-E * factor * 100.0 / scale).exp()).atanh();
    let errors: Vec<f64> = [40u32, 80]
        .iter()
        .map(|n| {
            let g = bar(ElementKind::Hex8, full(), Held::Strain, sine(RATE, 1.0, 350.0), &[("Hold", hold(100.0, *n))]);
            (state(&solve(&g, "Hold")).0 - exact).abs()
        })
        .collect();
    assert!(errors[1] < 3e-3 * SIGMA && (1.8..2.2).contains(&(errors[0] / errors[1])), "{errors:?}");
}

/// Stretched at a constant rate, Anand's resistance saturates (here within 0.001 of strain) and
/// the stress is (ŝ/ξ) yⁿ asinh(yᵐ), y = ε̇ e^(Q/(R T))/A: 3.357 MPa.
#[test]
fn anand_reaches_its_saturation_stress_at_a_constant_rate() {
    let law = Creep::Anand {
        initial_resistance: 2.0e7,
        rate: 1.0e3,
        activation_temperature: 5000.0,
        stress_multiplier: 2.0,
        rate_sensitivity: 0.25,
        hardening_modulus: 5.0e11,
        saturation_resistance: 4.0e7,
        saturation_exponent: 0.05,
        hardening_exponent: 1.0,
        temperature: 400.0,
    };
    let y = 1.0e-5 * 12.5f64.exp() / 1.0e3;
    let exact = 2.0e7 * y.powf(0.05) * y.powf(0.25).asinh();
    let stretch = NonlinearStatic { continues_from: None, ..hold(100.0, 40) };
    for (kind, formulation) in [(ElementKind::Hex8, full()), (ElementKind::Hex8, hybrid()), (ElementKind::Tet10, full())] {
        let (stress, strain) = state(&solve(&bar(kind, formulation, Held::Strain, law, &[("Stretch", stretch.clone())]), "Stretch"));
        assert!((stress - exact).abs() < 1e-4 * exact, "{kind:?}: {stress} vs {exact}");
        assert!((strain - (SIGMA - exact) / E).abs() < 1e-8, "{kind:?}: {strain}");
    }
}

#[test]
fn what_creep_cannot_take_yet_is_refused_by_name() {
    let large = NonlinearStatic { nonlinear_geometry: true, continues_from: None, ..hold(100.0, 4) };
    let g = bar(ElementKind::Hex8, full(), Held::Strain, norton(RATE, 1.0), &[("Hold", large)]);
    let e = solve_nonlinear(&g.model, Some("Hold"), &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("creep") && e.contains("nonlinear geometry"), "{e}");
}

#[test]
fn a_linear_step_says_it_leaves_creep_out() {
    let mut g = bar(ElementKind::Hex8, full(), Held::Strain, norton(RATE, 1.0), &[]);
    g.model.add_step(Step { name: "Linear".into(), procedure: Procedure::Static {}, ..g.model.step("Step").unwrap().clone() }, None).unwrap();
    let r = solve_static(&g.model, Some("Linear"), &Limits::default()).unwrap();
    assert!(r.warnings.iter().any(|w| w.contains("material `Mat`: it does not creep")), "{:?}", r.warnings);
}
