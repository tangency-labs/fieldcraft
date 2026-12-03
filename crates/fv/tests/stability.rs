//! Stability of the explicit viscous term: the time step is refused past its limit, and a run at
//! the limit does not grow.

mod common;

use common::*;
use fieldcraft_fv::Error;
use fieldcraft_fv::Limits;
use fieldcraft_fv::boundary::{Boundaries, Condition};
use fieldcraft_fv::step::{Fluid, Solver};
use fieldcraft_model::ElementKind;

const NU: f64 = 0.05;

fn walled_fluid(viscosity: f64) -> Fluid {
    Fluid { density: 1.0, sound_speed: 20.0, viscosity, bulk_viscosity: 2.0 * viscosity / 3.0, body_force: [0.0; 3] }
}

/// The unit cavity walls on X0, X1, Y0 and Y1 of an 8-cell mesh, periodic in z (one layer).
fn walled_box(n: usize) -> (fieldcraft_fv::mesh::Mesh, Boundaries) {
    let h = 1.0 / n as f64;
    let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, h], [n, n, 1], Wrap { x: false, y: false, z: true }, 0.0);
    let conditions =
        vec![(X0, Condition::wall([0.0; 3])), (X1, Condition::wall([0.0; 3])), (Y0, Condition::wall([0.0; 3])), (Y1, Condition::wall([0.0; 3]))];
    let bounds = Boundaries::new(&mesh, conditions).expect("boundaries");
    (mesh, bounds)
}

/// A time step past the viscous limit is refused; one at the limit is accepted.
#[test]
fn time_step_past_the_viscous_limit_is_refused() {
    let n = 8;
    let (mesh, bounds) = walled_box(n);
    let fluid = walled_fluid(NU);
    let dt_max = Solver::viscous_time_step(&mesh, &bounds, &fluid).expect("limit");

    // The corner cell has six stress-carrying faces of Σ a_f/V = 6/h²; λ = 2·(4ν/3 + ν_b)·6/h² = 4ν·6/h².
    let h = 1.0 / n as f64;
    let expected = h * h / (2.0 * 2.0 * NU * 6.0);
    assert!((dt_max - expected).abs() <= 1e-12 * expected, "dt_max {dt_max} vs {expected}");

    let refused = Solver::new(&mesh, &bounds, walled_fluid(NU), 1.01 * dt_max, &|_| (1.0, [0.0; 3]), &Limits::default());
    match refused {
        Err(Error::Invalid(m)) => assert!(m.contains("viscous"), "message: {m}"),
        other => panic!("expected a refusal past the limit, got {:?}", other.map(|_| ())),
    }
    Solver::new(&mesh, &bounds, walled_fluid(NU), dt_max, &|_| (1.0, [0.0; 3]), &Limits::default()).expect("at the limit");
}

/// Without viscosity the explicit viscous term has no limit.
#[test]
fn viscous_limit_is_infinite_without_viscosity() {
    let (mesh, bounds) = walled_box(8);
    let fluid = walled_fluid(0.0);
    let dt_max = Solver::viscous_time_step(&mesh, &bounds, &fluid).expect("limit");
    assert!(dt_max.is_infinite());
    Solver::new(&mesh, &bounds, fluid, 1.0, &|_| (1.0, [0.0; 3]), &Limits::default()).expect("any step");
}

/// A checkerboard velocity at the viscous limit on a periodic box does not grow over 200 steps.
#[test]
fn time_step_at_the_viscous_limit_is_stable() {
    let n = 16;
    let h = 1.0 / n as f64;
    let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, h], [n, n, 1], ALL, 0.0);
    let bounds = Boundaries::new(&mesh, Vec::new()).expect("boundaries");
    let fluid = walled_fluid(0.01);
    let dt = Solver::viscous_time_step(&mesh, &bounds, &fluid).expect("limit");

    let checker = |x: [f64; 3]| {
        let i = (x[0] * n as f64 - 0.5).round() as i64;
        let j = (x[1] * n as f64 - 0.5).round() as i64;
        let sign = if (i + j).rem_euclid(2) == 0 { 1.0 } else { -1.0 };
        (1.0, [sign * 1e-6, 0.0, 0.0])
    };
    let mut s = Solver::new(&mesh, &bounds, fluid, dt, &checker, &Limits::default()).expect("solver");
    for _ in 0..200 {
        s.step().expect("step");
    }
    let peak = max_abs((0..mesh.cells()).map(|c| s.state().velocity(c)[0]));
    assert!(peak <= 1e-6, "the checkerboard grew to {peak}");
}
