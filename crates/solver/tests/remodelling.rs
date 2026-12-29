//! Strain-adaptive bone remodelling ([`fieldcraft_solver::remodelling`]) against its rate equation
//! where the stress is known.
//!
//! In uniaxial stress σ the energy per mass is S = σ² ρ₀^γ/(2 E₀ ρ^(γ+1)), so the density follows one
//! ordinary differential equation, solved here by fourth-order Runge–Kutta steps, and comes to
//! balance at ρ = (σ² ρ₀^γ/(2 E₀ k))^(1/(γ+1)). At a held strain S grows with the density instead,
//! and for γ > 1 the balance is unstable (H. Weinans, R. Huiskes, H. J. Grootenboer, *J. Biomech.*
//! 25:1425–1441, 1992).

mod common;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Error, Limits, LoadCase, RemodellingInput, RemodellingResult, solve_remodelling};

const YOUNG: f64 = 5e9;
const REFERENCE: f64 = 1000.0;
const EXPONENT: f64 = 3.0;
const BALANCE: f64 = 4.0;
const RATE: f64 = 1.0;
const SIZE: [f64; 3] = [0.02, 0.01, 0.01];

fn case(step: &str, weight: f64) -> LoadCase {
    LoadCase { step: step.into(), weight }
}

fn input(duration: f64, increments: usize) -> RemodellingInput {
    RemodellingInput {
        set: "all".into(),
        cases: vec![case("Step", 1.0)],
        reference_density: REFERENCE,
        exponent: EXPONENT,
        start_density: 800.0,
        least_density: 10.0,
        most_density: 1740.0,
        stimulus: BALANCE,
        lazy: 0.0,
        rate: RATE,
        duration,
        increments,
    }
}

fn solve(m: &Model, input: &RemodellingInput) -> RemodellingResult {
    solve_remodelling(m, input, &Limits::default()).unwrap()
}

fn close(got: f64, want: f64, tolerance: f64) {
    assert!((got / want - 1.0).abs() < tolerance, "{got} against {want}");
}

/// A block free to strain evenly from the origin.
fn block(n: [usize; 3], kind: ElementKind, poisson: f64, density: Option<f64>) -> Grid {
    let mut g = grid(n, kind, |p| [0, 1, 2].map(|k| SIZE[k] * p[k]));
    g.define(iso(YOUNG, poisson), density, full(), Procedure::Static {});
    g.symmetry("x", Symmetry::X, |p| near(p[0], 0.0));
    g.symmetry("y", Symmetry::Y, |p| near(p[1], 0.0));
    g.symmetry("z", Symmetry::Z, |p| near(p[2], 0.0));
    g.face_set("end", |p| near(p[0], 1.0));
    g
}

fn pushed(stress: f64) -> Grid {
    let mut g = block([2, 1, 1], ElementKind::Hex8, 0.3, None);
    g.load("push", Load::Traction { set: "end".into(), vector: [-stress, 0.0, 0.0] });
    g
}

/// S at the density `rho` for the mean square stress `square`.
fn stimulus(square: f64, rho: f64) -> f64 {
    square * REFERENCE.powf(EXPONENT) / (2.0 * YOUNG * rho.powf(EXPONENT + 1.0))
}

/// The density in balance with the stimulus `k`.
fn balanced(square: f64, k: f64) -> f64 {
    (square * REFERENCE.powf(EXPONENT) / (2.0 * YOUNG * k)).powf(1.0 / (EXPONENT + 1.0))
}

/// The density after `duration`, by Runge–Kutta steps.
fn followed(square: f64, start: f64, duration: f64) -> f64 {
    let slope = |rho: f64| RATE * (stimulus(square, rho) - BALANCE);
    let steps = 20_000;
    let h = duration / f64::from(steps);
    (0..steps).fold(start, |r, _| {
        let a = slope(r);
        let b = slope(r + 0.5 * h * a);
        let c = slope(r + 0.5 * h * b);
        let d = slope(r + h * c);
        r + h / 6.0 * (a + 2.0 * b + 2.0 * c + d)
    })
}

/// Both ways to balance, on the way there and at the end, on linear and quadratic elements.
#[test]
fn an_even_stress_gives_the_density_of_its_rate_equation() {
    // Strong enough for 1200 kg/m³, and weak enough for 500.
    for want in [1200.0_f64, 500.0] {
        let stress = (2.0 * YOUNG * BALANCE * want.powi(4) / REFERENCE.powi(3)).sqrt();
        close(balanced(stress * stress, BALANCE), want, 1e-12);
        let g = pushed(stress);
        let on_the_way = 60.0;
        let r = solve(&g.model, &input(on_the_way, 200));
        assert!(!r.settled);
        assert_eq!(r.increments.len(), 200);
        let rho = followed(stress * stress, 800.0, on_the_way);
        assert!((rho - want).abs() > 20.0, "{rho}");
        for d in &r.density {
            close(*d, rho, 5e-3);
        }
        let volume = SIZE[0] * SIZE[1] * SIZE[2];
        close(r.start_mass, 800.0 * volume, 1e-9);
        close(r.increments[199].mass, r.density[0] * volume, 1e-6);

        let r = solve(&g.model, &input(1e4, 300));
        assert!(r.settled && r.increments.len() < 300, "{:?}", r.increments.last());
        for (d, s) in r.density.iter().zip(&r.stimulus) {
            close(*d, want, 5e-3);
            close(*s, BALANCE, 0.011);
        }
        assert!(r.warnings.is_empty(), "{:?}", r.warnings);
    }
    let mut g = block([1, 1, 1], ElementKind::Tet10, 0.3, None);
    let stress = (2.0 * YOUNG * BALANCE * 1200f64.powi(4) / REFERENCE.powi(3)).sqrt();
    g.load("push", Load::Traction { set: "end".into(), vector: [-stress, 0.0, 0.0] });
    for d in solve(&g.model, &input(1e4, 300)).density {
        close(d, 1200.0, 5e-3);
    }
}

/// Two load cases count by their weights: the mean of σ² decides.
#[test]
fn load_cases_count_by_their_weight() {
    let mut g = pushed(10e6);
    g.model.add_step(Step::new("Rest", Procedure::Static {}), None).unwrap();
    g.model.add_load("light", Load::Traction { set: "end".into(), vector: [4e6, 0.0, 0.0] }).unwrap();
    for name in ["x", "y", "z"] {
        g.model.set_boundary_condition_active("Rest", name, true).unwrap();
    }
    g.model.set_load_active("Rest", "push", false).unwrap();
    g.model.set_load_active("Rest", "light", true).unwrap();
    let square = (1.0 * 100e12 + 3.0 * 16e12) / 4.0;
    let r = solve(&g.model, &RemodellingInput { cases: vec![case("Step", 2.0), case("Rest", 6.0)], ..input(1e4, 300) });
    assert!(r.settled);
    for d in r.density {
        close(d, balanced(square, BALANCE), 5e-3);
    }
}

/// Bone pulled evenly along its length, σ = w (L − x): in balance the density follows √σ. Its own weight, which would
/// follow the density, is refused.
#[test]
fn a_hanging_bar_thins_towards_its_end() {
    let cells = 40;
    let mut g = block([cells, 1, 1], ElementKind::Hex8, 0.0, Some(1500.0));
    let top = (2.0 * YOUNG * BALANCE * 1400f64.powi(4) / REFERENCE.powi(3)).sqrt();
    // The pull of each element, half on the nodes at either end of it.
    let pull = top * SIZE[1] * SIZE[2] / cells as f64;
    for i in 1..=cells {
        let (at, share) = (i as f64 / cells as f64, if i == cells { 0.5 } else { 1.0 });
        let name = format!("layer{i}");
        g.node_set(&name, |p| near(p[0], at));
        g.load(&name, Load::Force { target: Target::Set(name.clone()), vector: [share * pull, 0.0, 0.0], distribution: Distribution::Total });
    }
    let r = solve(&g.model, &input(1e5, 1000));
    assert!(r.settled, "{:?}", r.increments.last());
    for (n, d) in r.nodes.iter().zip(&r.density) {
        let x = g.param[n][0];
        // One element has one stress, so the last ones follow the curve less well.
        if (0.02..0.85).contains(&x) {
            close(*d, 1400.0 * (1.0 - x).sqrt(), 0.01);
        }
    }
    g.load("weight", Load::Gravity { acceleration: [1.0, 0.0, 0.0], set: None });
    assert!(solve_remodelling(&g.model, &input(1e5, 1000), &Limits::default()).unwrap_err().to_string().contains("gravity"));
    g.model.set_load_active("Step", "weight", false).unwrap();
    g.load("spin", Load::Centrifugal { angular_velocity: 1.0, point: [0.0; 3], axis: [0.0, 1.0, 0.0], set: None });
    assert!(solve_remodelling(&g.model, &input(1e5, 1000), &Limits::default()).unwrap_err().to_string().contains("centrifugal"));
}

/// The largest rates and times that their increments can hold are taken, and those beyond are refused.
#[test]
fn huge_rates_and_times_stay_numbers() {
    let g = pushed(1e4);
    let of = |rate: f64, duration: f64| RemodellingInput { rate, duration, ..input(1.0, 10) };
    let r = solve(&g.model, &of(1e-304, 1e308));
    assert!(r.increments.iter().all(|i| i.time.is_finite()) && r.density.iter().all(|d| d.is_finite()));
    solve(&g.model, &of(1e308, 10.0));
    assert!(matches!(solve_remodelling(&g.model, &of(1e308, 1e3), &Limits::default()), Err(Error::Invalid(_))));
}

/// Between the edges of the lazy zone nothing happens; from outside the bone stops at the edge.
#[test]
fn a_lazy_zone_leaves_the_bone_alone() {
    let lazy = 0.3;
    let stress_at = |s: f64| (2.0 * YOUNG * s * 800f64.powi(4) / REFERENCE.powi(3)).sqrt();
    for (s, edge) in [(1.2 * BALANCE, None), (0.8 * BALANCE, None), (3.0 * BALANCE, Some(1.3 * BALANCE)), (0.2 * BALANCE, Some(0.7 * BALANCE))] {
        let stress = stress_at(s);
        let r = solve(&pushed(stress).model, &RemodellingInput { lazy, ..input(1e4, 300) });
        assert!(r.settled);
        for d in &r.density {
            match edge {
                None => assert_eq!(*d, 800.0),
                Some(edge) => close(*d, balanced(stress * stress, edge), 5e-3),
            }
        }
        assert_eq!(r.increments.is_empty(), edge.is_none());
    }
}

/// Bone at a held strain has no stable balance: it fills up or melts away.
#[test]
fn a_held_strain_runs_to_a_bound() {
    for (over, end) in [(1.1, 1740.0), (0.9, 10.0)] {
        let mut g = block([2, 1, 1], ElementKind::Hex8, 0.0, None);
        // S = E₀ (ρ/ρ₀)³ ε²/(2ρ) at the start.
        let strain = (2.0 * BALANCE * over * 800.0 / (YOUNG * 0.8f64.powi(3))).sqrt();
        g.node_set("moved", |p| near(p[0], 1.0));
        let values = [Some(-strain * SIZE[0]), None, None, None, None, None];
        g.bc("move", BoundaryCondition::Displacement { target: Target::Set("moved".into()), values });
        let r = solve(&g.model, &input(1e4, 1000));
        assert!(r.settled, "{:?}", r.increments.last());
        for d in &r.density {
            assert_eq!(*d, end);
        }
    }
}

#[test]
fn what_it_cannot_do_is_an_error() {
    let g = pushed(1e6);
    let good = input(1.0, 1);
    solve(&g.model, &good);
    for bad in [
        RemodellingInput { set: "absent".into(), ..good.clone() },
        RemodellingInput { set: "x".into(), ..good.clone() },
        RemodellingInput { cases: Vec::new(), ..good.clone() },
        RemodellingInput { cases: vec![case("absent", 1.0)], ..good.clone() },
        RemodellingInput { cases: vec![case("Step", 0.0)], ..good.clone() },
        RemodellingInput { cases: vec![case("Step", 1.0); 51], ..good.clone() },
        RemodellingInput { reference_density: 0.0, ..good.clone() },
        RemodellingInput { exponent: f64::NAN, ..good.clone() },
        RemodellingInput { start_density: 5.0, ..good.clone() },
        RemodellingInput { most_density: 700.0, ..good.clone() },
        RemodellingInput { least_density: 0.0, ..good.clone() },
        RemodellingInput { stimulus: -1.0, ..good.clone() },
        RemodellingInput { lazy: 1.0, ..good.clone() },
        RemodellingInput { rate: f64::INFINITY, ..good.clone() },
        RemodellingInput { duration: 0.0, ..good.clone() },
        RemodellingInput { increments: 0, ..good.clone() },
        RemodellingInput { increments: usize::MAX, ..good.clone() },
    ] {
        assert!(solve_remodelling(&g.model, &bad, &Limits::default()).is_err(), "{bad:?}");
    }
    let small = Limits { max_dofs: 5, ..Limits::default() };
    assert!(solve_remodelling(&g.model, &good, &small).is_err());
}
