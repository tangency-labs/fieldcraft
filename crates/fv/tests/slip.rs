//! Slip walls: half of a symmetric flow, a closed-form vortex between planes of symmetry, and a uniform stream.

mod common;

use common::*;
use fieldcraft_fv::Limits;
use fieldcraft_fv::boundary::{Boundaries, Condition};
use fieldcraft_fv::step::{Fluid, Solver};
use fieldcraft_model::ElementKind;
use libm::{cos, exp, sin};
use std::f64::consts::PI;

/// Half of a plane channel started from rest by a body force, its centreline a slip wall, has the whole channel's
/// velocity in every cell while the flow develops, and no force along the slip wall.
#[test]
fn half_a_channel_is_the_whole_channel() {
    let wrap = Wrap { x: true, y: false, z: true };
    let f = Fluid { body_force: [0.8, 0.0, 0.3], ..fluid(20.0, 0.1) };
    let whole_mesh = box_mesh(ElementKind::Hex8, [0.5, 1.0, 0.25], [2, 16, 1], wrap, 0.0);
    let half_mesh = box_mesh(ElementKind::Hex8, [0.5, 0.5, 0.25], [2, 8, 1], wrap, 0.0);
    let whole_bounds = Boundaries::new(&whole_mesh, vec![(Y0, Condition::wall([0.0; 3])), (Y1, Condition::wall([0.0; 3]))]).expect("boundaries");
    let half_bounds = Boundaries::new(&half_mesh, vec![(Y0, Condition::wall([0.0; 3])), (Y1, Condition::Slip)]).expect("boundaries");
    let dt = 0.9 * Solver::viscous_time_step(&whole_mesh, &whole_bounds, &f).expect("limit");
    let start = |_: [f64; 3]| (1.0, [0.0; 3]);
    let mut whole = Solver::new(&whole_mesh, &whole_bounds, f, dt, &start, &Limits::default()).expect("whole");
    let mut half = Solver::new(&half_mesh, &half_bounds, f, dt, &start, &Limits::default()).expect("half");

    // Each half cell's twin in the whole channel: the same centre.
    let twins: Vec<usize> = half_mesh
        .centres()
        .iter()
        .map(|a| {
            let near = |b: &[f64; 3]| (0..3).all(|k| (a[k] - b[k]).abs() < 1e-9);
            whole_mesh.centres().iter().position(near).expect("a twin cell")
        })
        .collect();
    let peak = 0.8 / (8.0 * 0.1);
    for round in 0..10 {
        for _ in 0..40 {
            whole.step().expect("whole step");
            half.step().expect("half step");
        }
        let gap = max_abs(twins.iter().enumerate().flat_map(|(c, &twin)| {
            let (a, b) = (half.state().velocity(c), whole.state().velocity(twin));
            [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
        }));
        assert!(gap < 1e-11 * peak, "round {round}: half and whole differ by {gap:e}");
    }
    let fastest = max_abs((0..half_mesh.cells()).map(|c| half.state().velocity(c)[0]));
    assert!(fastest > 0.1 * peak, "the flow has started: {fastest}");
    let force = half.wall_force(&[Y1], [0.0; 3]).expect("force").friction;
    assert!(force[0].abs() < 1e-15 && force[2].abs() < 1e-15, "shear on the slip wall: {force:?}");
}

/// A quarter of the periodic Taylor–Green vortex, cut at its planes of symmetry x, y = π, has the whole vortex's velocity
/// and pressure in every cell, though the pressure varies along the normals of all four planes.
#[test]
fn a_quarter_of_a_vortex_is_the_whole_vortex() {
    let (n, sound_speed) = (8, 10.0);
    let h = PI / n as f64;
    let whole_mesh = box_mesh(ElementKind::Hex8, [2.0 * PI, 2.0 * PI, h], [2 * n, 2 * n, 1], ALL, 0.0);
    let quarter_mesh = box_mesh(ElementKind::Hex8, [PI, PI, h], [n, n, 1], Wrap { x: false, y: false, z: true }, 0.0);
    let whole_bounds = Boundaries::new(&whole_mesh, vec![]).expect("boundaries");
    let quarter_bounds = Boundaries::new(&quarter_mesh, [X0, X1, Y0, Y1].map(|p| (p, Condition::Slip)).into()).expect("boundaries");
    let start = |x: [f64; 3]| {
        let p = 0.25 * (cos(2.0 * x[0]) + cos(2.0 * x[1]));
        (1.0 + p / (sound_speed * sound_speed), [sin(x[0]) * cos(x[1]), -cos(x[0]) * sin(x[1]), 0.0])
    };
    let f = fluid(sound_speed, 0.1);
    let limit = |mesh, bounds| Solver::viscous_time_step(mesh, bounds, &f).expect("limit");
    let dt = (0.25 * h).min(0.9 * limit(&whole_mesh, &whole_bounds).min(limit(&quarter_mesh, &quarter_bounds)));
    let mut whole = Solver::new(&whole_mesh, &whole_bounds, f, dt, &start, &Limits::default()).expect("whole");
    let mut quarter = Solver::new(&quarter_mesh, &quarter_bounds, f, dt, &start, &Limits::default()).expect("quarter");
    let twins: Vec<usize> = quarter_mesh
        .centres()
        .iter()
        .map(|a| whole_mesh.centres().iter().position(|b| (0..3).all(|k| (a[k] - b[k]).abs() < 1e-9)).expect("a twin cell"))
        .collect();
    for _ in 0..40 {
        whole.step().expect("whole step");
        quarter.step().expect("quarter step");
    }
    let (a, b) = (quarter.state(), whole.state());
    let du = max_abs(twins.iter().enumerate().flat_map(|(c, &t)| {
        let (a, b) = (a.velocity(c), b.velocity(t));
        [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    }));
    let dp = max_abs(twins.iter().enumerate().map(|(c, &t)| f.pressure(a.density[c]) - f.pressure(b.density[t])));
    // Unit speed, and half a unit of pressure along each normal: rounding is some 1e-14 of the pressure's c² = 100.
    assert!(du < 1e-11 && dp < 1e-11, "quarter and whole differ by {du:e} in velocity and {dp:e} in pressure");
}

/// The Taylor–Green vortex has planes of symmetry at x, y = 0 and π. Between slip walls there it decays as e^(−2νt).
/// The cells beside a slip wall have the scheme of the cells inside, so the order is the scheme's two (the bound is the
/// periodic vortex's, tests/vortex.rs).
#[test]
fn taylor_green_between_slip_walls() {
    let (nu, sound_speed) = (0.1, 1000.0);
    let error = |n: usize| {
        let h = PI / n as f64;
        let mesh = box_mesh(ElementKind::Hex8, [PI, PI, h], [n, n, 1], Wrap { x: false, y: false, z: true }, 0.0);
        let bounds = Boundaries::new(&mesh, [X0, X1, Y0, Y1].map(|p| (p, Condition::Slip)).into()).expect("boundaries");
        let init = |x: [f64; 3]| {
            let p = 0.25 * (cos(2.0 * x[0]) + cos(2.0 * x[1]));
            (1.0 + p / (sound_speed * sound_speed), [sin(x[0]) * cos(x[1]), -cos(x[0]) * sin(x[1]), 0.0])
        };
        let f = fluid(sound_speed, nu);
        let dt = (0.25 * h).min(Solver::viscous_time_step(&mesh, &bounds, &f).expect("limit"));
        let mut s = Solver::new(&mesh, &bounds, f, dt, &init, &Limits::default()).expect("solver");
        let mass = s.mass();
        for _ in 0..(1.0 / dt).round() as usize {
            s.step().expect("step");
        }
        assert!((s.mass() - mass).abs() < 1e-12 * mass, "mass changed from {mass} to {}", s.mass());
        let decay = exp(-2.0 * nu * s.state().time);
        let square: f64 = (0..mesh.cells())
            .map(|c| {
                let (x, u) = (mesh.centres()[c], s.state().velocity(c));
                let e = [u[0] - sin(x[0]) * cos(x[1]) * decay, u[1] + cos(x[0]) * sin(x[1]) * decay, u[2]];
                e[0] * e[0] + e[1] * e[1] + e[2] * e[2]
            })
            .sum();
        (square / mesh.cells() as f64).sqrt() / decay
    };
    let errors = [error(16), error(32)];
    let p = order(errors[0], errors[1]);
    eprintln!("Taylor–Green between slip walls: errors {errors:?}, order {p:.3}");
    assert!(p >= 1.8, "errors {errors:?}, order {p:.2}");
}

/// A uniform stream along slip walls stays uniform to rounding on distorted hexahedra and wedges.
#[test]
fn a_stream_along_slip_walls_stays_uniform() {
    for kind in [ElementKind::Hex8, ElementKind::Wedge6] {
        let mesh = box_mesh(kind, [1.0, 1.0, 1.0], [6, 5, 4], Wrap { x: true, y: false, z: false }, 0.25);
        let bounds = Boundaries::new(&mesh, [Y0, Y1, Z0, Z1].map(|p| (p, Condition::Slip)).into()).expect("boundaries");
        let u0 = [0.3, 0.0, 0.0];
        let mut s = Solver::new(&mesh, &bounds, fluid(3.0, 1e-3), 0.02, &|_| (1.0, u0), &Limits::default()).expect("solver");
        for _ in 0..50 {
            s.step().expect("step");
        }
        let du = max_abs((0..mesh.cells()).flat_map(|c| {
            let u = s.state().velocity(c);
            [u[0] - u0[0], u[1], u[2]]
        }));
        assert!(du < 1e-13, "{kind:?}: velocity off by {du:e}");
    }
}
