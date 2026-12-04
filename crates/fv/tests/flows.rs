//! Closed-form flows: a uniform stream, plane Couette and Poiseuille flow, and the Taylor–Green
//! vortex viscous and inviscid.

mod common;

use common::*;
use fieldcraft_fv::Limits;
use fieldcraft_fv::boundary::{Boundaries, Condition};
use fieldcraft_fv::mesh::Mesh;
use fieldcraft_fv::step::{Fluid, Solver};
use fieldcraft_model::ElementKind;
use libm::{cos, exp, log2, sin};
use std::f64::consts::PI;

fn run(solver: &mut Solver, steps: usize) {
    for _ in 0..steps {
        solver.step().expect("step");
    }
}

/// A uniform stream stays uniform to rounding on randomly distorted hexahedra and wedges.
#[test]
fn uniform_stream_is_preserved_on_distorted_cells() {
    for kind in [ElementKind::Hex8, ElementKind::Wedge6] {
        let mesh = box_mesh(kind, [1.0, 1.0, 1.0], [6, 5, 4], ALL, 0.25);
        assert!(mesh.max_non_orthogonality() > 0.1, "{kind:?}: the mesh is distorted");
        let bounds = Boundaries::new(&mesh, vec![]).expect("boundaries");
        let u0 = [0.3, -0.2, 0.1];
        let mut s = Solver::new(&mesh, &bounds, fluid(3.0, 1e-3), 0.02, &|_| (1.0, u0), &Limits::default()).expect("solver");
        run(&mut s, 50);
        let st = s.state();
        let du = max_abs((0..mesh.cells()).flat_map(|c| {
            let u = st.velocity(c);
            [u[0] - u0[0], u[1] - u0[1], u[2] - u0[2]]
        }));
        let dr = max_abs(st.density.iter().map(|r| r - 1.0));
        assert!(du < 1e-13 && dr < 1e-13, "{kind:?}: velocity off by {du:e}, density by {dr:e}");
    }
}

/// Channel between y = 0 and y = 1, periodic in x and z, walls on y.
fn channel(ny: usize, top: [f64; 3]) -> (Mesh, Vec<(u16, Condition)>) {
    let mesh = box_mesh(ElementKind::Hex8, [0.5, 1.0, 0.25], [2, ny, 1], Wrap { x: true, y: false, z: true }, 0.0);
    (mesh, vec![(Y0, Condition::wall([0.0; 3])), (Y1, Condition::wall(top))])
}

/// Plane Couette flow reaches its linear profile, which the scheme holds exactly.
#[test]
fn couette_profile_is_exact() {
    let (mesh, conditions) = channel(8, [1.0, 0.0, 0.0]);
    let bounds = Boundaries::new(&mesh, conditions).expect("boundaries");
    // ν π²/H² sets the slowest decay: e^(−π² · 2.5) at t = 25 is below 1e-10.
    let nu = 0.1;
    let dt = Solver::viscous_time_step(&mesh, &bounds, &fluid(10.0, nu)).expect("limit");
    let mut s = Solver::new(&mesh, &bounds, fluid(10.0, nu), dt, &|_| (1.0, [0.0; 3]), &Limits::default()).expect("solver");
    run(&mut s, (25.0 / dt).ceil() as usize);
    let err = max_abs((0..mesh.cells()).flat_map(|c| {
        let u = s.state().velocity(c);
        [u[0] - mesh.centres()[c][1], u[1], u[2]]
    }));
    assert!(err < 1e-9, "Couette: velocity off the line by {err:e}");
}

/// Plane Poiseuille flow driven by a body force: the parabola, second order in the spacing.
#[test]
fn poiseuille_profile_is_second_order() {
    let (nu, g) = (0.1, 0.8);
    let exact = |y: f64| g / (2.0 * nu) * y * (1.0 - y);
    let mut errors = Vec::new();
    for ny in [8, 16] {
        let (mesh, conditions) = channel(ny, [0.0; 3]);
        let bounds = Boundaries::new(&mesh, conditions).expect("boundaries");
        let f = Fluid { body_force: [g, 0.0, 0.0], ..fluid(20.0, nu) };
        let dt = Solver::viscous_time_step(&mesh, &bounds, &f).expect("limit");
        let steps = (25.0 / dt).ceil() as usize;
        let mut s = Solver::new(&mesh, &bounds, f, dt, &|_| (1.0, [0.0; 3]), &Limits::default()).expect("solver");
        run(&mut s, steps);
        let err = max_abs((0..mesh.cells()).map(|c| s.state().velocity(c)[0] - exact(mesh.centres()[c][1])));
        errors.push(err / exact(0.5));
    }
    let p = order(errors[0], errors[1]);
    assert!(p > 1.8, "Poiseuille: relative errors {errors:?}, order {p:.2}");
}

/// Taylor–Green vortex in the periodic square [0, 2π]², one cell thick.
/// Runs it to `end`; returns the mesh, the cell velocities, the time reached and the kinetic
/// energy after every step.
/// The step is `courant` cells' crossing at unit speed, or the viscous limit if smaller.
fn taylor_green(n: usize, sound_speed: f64, nu: f64, courant: f64, end: f64) -> (Mesh, Vec<[f64; 3]>, f64, Vec<f64>) {
    let l = 2.0 * PI;
    let mesh = box_mesh(ElementKind::Hex8, [l, l, l / n as f64], [n, n, 1], ALL, 0.0);
    let bounds = Boundaries::new(&mesh, vec![]).expect("boundaries");
    let c2 = sound_speed * sound_speed;
    // The incompressible pressure, ¼(cos 2x + cos 2y), set as the density p/c_s² so the start
    // emits no sound beyond O(Ma²).
    let init = |x: [f64; 3]| {
        let p = 0.25 * (cos(2.0 * x[0]) + cos(2.0 * x[1]));
        (1.0 + p / c2, [sin(x[0]) * cos(x[1]), -cos(x[0]) * sin(x[1]), 0.0])
    };
    let dt = (courant * l / n as f64).min(Solver::viscous_time_step(&mesh, &bounds, &fluid(sound_speed, nu)).expect("limit"));
    let mut s = Solver::new(&mesh, &bounds, fluid(sound_speed, nu), dt, &init, &Limits::default()).expect("solver");
    let steps = (end / dt).round() as usize;
    let mut energy = vec![s.kinetic_energy()];
    let mass0 = s.mass();
    for _ in 0..steps {
        s.step().expect("step");
        energy.push(s.kinetic_energy());
    }
    assert!((s.mass() - mass0).abs() < 1e-12 * mass0, "mass changed from {mass0} to {}", s.mass());
    let u = (0..mesh.cells()).map(|c| s.state().velocity(c)).collect();
    let t = s.state().time;
    (mesh, u, t, energy)
}

/// The viscous Taylor–Green decay error at `ns` cells across, relative to the decayed amplitude.
fn taylor_green_errors(nu: f64, ns: &[usize]) -> Vec<f64> {
    let mut errors = Vec::new();
    for &n in ns {
        let (mesh, u, t, _) = taylor_green(n, 1000.0, nu, 0.25, 1.0);
        let decay = exp(-2.0 * nu * t);
        let err = max_abs((0..mesh.cells()).flat_map(|c| {
            let x = mesh.centres()[c];
            [u[c][0] - sin(x[0]) * cos(x[1]) * decay, u[c][1] + cos(x[0]) * sin(x[1]) * decay]
        }));
        errors.push(err / decay);
    }
    errors
}

/// The viscous Taylor–Green vortex decays as e^(−2νt): the velocity error falls at order 2 with the spacing and the
/// step together, 16 to 32 cells (the heavy test adds 64). Ma = 0.001, so compressibility, O(Ma²), is far below the error.
#[test]
fn taylor_green_decays_at_second_order_coarse() {
    let nu = 0.1;
    let errors = taylor_green_errors(nu, &[16, 32]);
    let p1 = order(errors[0], errors[1]);
    eprintln!("Taylor–Green, ν = {nu}: errors {errors:?}, order {p1:.3}");
    assert!(p1 > 1.8, "Taylor–Green: errors {errors:?}, order {p1:.2}");
}

/// The viscous Taylor–Green vortex decays as e^(−2νt): the velocity error falls at order 2 with
/// the spacing and the step together (Ma = 0.001, so compressibility, O(Ma²), is far below the error).
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn taylor_green_decays_at_second_order() {
    let nu = 0.1;
    let errors = taylor_green_errors(nu, &[16, 32, 64]);
    let (p1, p2) = (order(errors[0], errors[1]), order(errors[1], errors[2]));
    eprintln!("Taylor–Green, ν = {nu}: errors {errors:?}, orders {p1:.3}, {p2:.3}");
    assert!(p1 > 1.8 && p2 > 1.8, "Taylor–Green: errors {errors:?}, orders {p1:.2}, {p2:.2}");
}

/// Inviscid Taylor–Green: the kinetic energy drifts by the collocated pressure error alone. Each step
/// the face fluxes differ from the interpolated cell momentum by Δt times the gap between the two-point
/// and the interpolated Green–Gauss pressure gradients, whose symbol on a uniform grid is
/// sin⁴(kh/2) (O(h⁴); O(h²) on general grids): the drift over a fixed time is first order in Δt, as
/// for any time-step-dependent momentum interpolation (Felten & Lund 2006), and fourth order in h
/// here.
#[test]
fn inviscid_taylor_green_energy_drift_and_its_order() {
    let drift = |n: usize, courant: f64| {
        let (_, _, _, energy) = taylor_green(n, 100.0, 0.0, courant, 2.0);
        (energy[energy.len() - 1] - energy[0]) / energy[0]
    };
    let in_dt: Vec<f64> = [0.4, 0.2, 0.1].iter().map(|k| drift(16, *k)).collect();
    // The same Δt on 32 cells.
    let in_h = drift(32, 0.2);
    let p_dt = order(in_dt[1].abs(), in_dt[2].abs());
    let p_h = order(in_dt[2].abs(), in_h.abs());
    // The pressure, ¼(cos 2x + cos 2y), has k = 2: the symbol's ratio between h = 2π/16 and 2π/32.
    let gap = |n: f64| libm::pow(sin(2.0 * PI / n), 4.0);
    let predicted = log2(gap(16.0) / gap(32.0));
    eprintln!(
        "inviscid Taylor–Green, t = 2: drift at n = 16 and Δt/h = 0.4, 0.2, 0.1: {in_dt:?}; at n = 32, same Δt: {in_h:e}; order in Δt {p_dt:.3}, in h {p_h:.3} (symbol {predicted:.3})"
    );
    // First order in Δt; in h close to the symbol's 3.89, which an O(h²) face pressure (½(p_P + p_N): order 2) is far from.
    assert!(p_dt > 0.9 && p_h > 3.6, "drift {in_dt:?}, {in_h:e}: order in Δt {p_dt:.2}, in h {p_h:.2}, symbol {predicted:.2}");
}
