//! The convected vortex of an isothermal fluid, p = c_s²ρ (Suss, Mary, Le Garrec & Marié, AIAA 2023-3433, §III.C): a
//! periodic run for order of accuracy, and a run through receiver ports for the reflection at the boundary.

mod common;

use common::*;
use fieldcraft_fv::Limits;
use fieldcraft_fv::boundary::{Boundaries, Condition};
use fieldcraft_fv::mesh::{Mesh, Side};
use fieldcraft_fv::step::{Fluid, Solver};
use fieldcraft_model::ElementKind;
use libm::exp;

const L: f64 = 1.0;
const C_S: f64 = 1.0;
const U_INF: f64 = 0.1;
const U_V: f64 = 0.07;
const R: f64 = 0.1 * L;

/// Amplitude of the vortex's density dip, 1 − ρ(0) for ρ_∞ = 1.
fn dip() -> f64 {
    1.0 - exp(-(U_V * U_V / (2.0 * C_S * C_S)) * std::f64::consts::E)
}

/// The vortex at `t`, centred at `centre` at t = 0 and carried by the stream. `periodic` takes
/// the nearest image of the centre (the box is L wide); otherwise the vortex is the free one.
/// Returns (ρ, u) with the velocity's z component zero.
fn vortex(x: [f64; 3], t: f64, centre: [f64; 2], periodic: bool) -> (f64, [f64; 3]) {
    let mut dx = x[0] - centre[0] - U_INF * t;
    let mut dy = x[1] - centre[1];
    if periodic {
        dx -= L * (dx / L).round();
        dy -= L * (dy / L).round();
    }
    let r2 = dx * dx + dy * dy;
    let shape = exp(0.5 * (1.0 - r2 / (R * R)));
    let rho = exp(-(U_V * U_V / (2.0 * C_S * C_S)) * exp(1.0 - r2 / (R * R)));
    // u_θ / r = (U_v / R) exp((1 − r²/R²)/2), which is finite at the centre.
    let w = U_V / R * shape;
    (rho, [U_INF - w * dy, w * dx, 0.0])
}

fn fluid() -> Fluid {
    common::fluid(C_S, 0.0)
}

/// Density error over the computed cells: √(Σ V (ρ − ρ_exact)² / Σ V), and the largest
/// |ρ − ρ_exact| over the computed cells beside a receiver.
fn errors(mesh: &Mesh, s: &Solver, t: f64, centre: [f64; 2], periodic: bool) -> (f64, f64) {
    let (mut sum, mut vol, mut edge_max) = (0.0, 0.0, 0.0_f64);
    let mut beside = vec![false; mesh.cells()];
    for f in mesh.faces() {
        if let Side::Cell { cell, .. } = f.side {
            let (o, n) = (f.owner as usize, cell as usize);
            if s.is_receiver(o) && !s.is_receiver(n) {
                beside[n] = true;
            }
            if s.is_receiver(n) && !s.is_receiver(o) {
                beside[o] = true;
            }
        }
    }
    for (c, near_port) in beside.iter().enumerate() {
        if s.is_receiver(c) {
            continue;
        }
        let (rho_e, _) = vortex(mesh.centres()[c], t, centre, periodic);
        let d = (s.state().density[c] - rho_e).abs();
        sum += mesh.volumes()[c] * d * d;
        vol += mesh.volumes()[c];
        if *near_port {
            edge_max = edge_max.max(d);
        }
    }
    ((sum / vol).sqrt(), edge_max)
}

/// Runs the vortex at `n` cells per L to `end`. Periodic on every axis, or with ports on the four
/// lateral faces. Returns the density error and the largest error beside a port, over the amplitude.
fn run(n: usize, end: f64, centre: [f64; 2], ports: bool) -> (f64, f64) {
    let dt = 0.25 * L / n as f64;
    let mesh = if ports {
        box_mesh(ElementKind::Hex8, [L, L, L / n as f64], [n, n, 1], Wrap { x: false, y: false, z: true }, 0.0)
    } else {
        box_mesh(ElementKind::Hex8, [L, L, L / n as f64], [n, n, 1], ALL, 0.0)
    };
    let conditions = if ports { vec![(X0, Condition::Port), (X1, Condition::Port), (Y0, Condition::Port), (Y1, Condition::Port)] } else { vec![] };
    let bounds = Boundaries::new(&mesh, conditions).expect("boundaries");
    let mut s = Solver::new(&mesh, &bounds, fluid(), dt, &|x| vortex(x, 0.0, centre, !ports), &Limits::default()).expect("solver");
    let steps = (end / dt).round() as usize;
    for _ in 0..steps {
        let t_new = s.state().time + dt;
        if ports {
            s.step_with(&|c: usize| vortex(mesh.centres()[c], t_new, centre, false)).expect("step");
        } else {
            s.step().expect("step");
        }
    }
    let t = s.state().time;
    let (err, edge) = errors(&mesh, &s, t, centre, !ports);
    (err / dip(), edge / dip())
}

/// The vortex returns to its start after one flow-through on the periodic box, second order from 25 to 50 cells per L
/// (moved by its radius only, the pair gives 1.78: the start's transient is not yet second order at 2.5 cells per R).
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn convected_vortex_periodic_is_second_order() {
    let errs: Vec<f64> = [25, 50].iter().map(|&n| run(n, L / U_INF, [0.5, 0.5], false).0).collect();
    let p = order(errs[0], errs[1]);
    eprintln!("convected vortex, one flow-through: errors {errs:?}, order {p:.3}");
    assert!(p >= 1.8, "convected vortex: errors {errs:?}, order {p:.3}");
}

/// The convected vortex over one flow-through at 50 and 100 cells per L keeps second order (the nightly five flow-throughs' representative).
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn convected_vortex_one_flow_through_finer() {
    let errs: Vec<f64> = [50, 100].iter().map(|&n| run(n, L / U_INF, [0.5, 0.5], false).0).collect();
    let p = order(errs[0], errs[1]);
    eprintln!("convected vortex, one flow-through: errors {errs:?} (50, 100 cells per L), order {p:.3}");
    assert!(p >= 1.8, "convected vortex: errors {errs:?}, order {p:.3}");
}

/// The convected vortex after five flow-throughs keeps second order on the periodic box.
#[test]
#[ignore = "nightly: cargo xtask test --nightly (Nightly tests workflow)"]
fn nightly_convected_vortex_five_flow_throughs() {
    let end = 5.0 * L / U_INF;
    // 25 and 50 cells per L put 2.5 and 5 cells across the vortex's radius: measured orders 0.73 and 1.67 there,
    // 1.67 and 1.95 from 50 to 100 to 200, so the order is held on the finest pair.
    let errs: Vec<f64> = [50, 100, 200].iter().map(|&n| run(n, end, [0.5, 0.5], false).0).collect();
    let (p1, p2) = (order(errs[0], errs[1]), order(errs[1], errs[2]));
    eprintln!("convected vortex, five flow-throughs: errors {errs:?} (50, 100, 200 cells per L), orders {p1:.3} {p2:.3}");
    assert!(p2 >= 1.8, "convected vortex: errors {errs:?}, orders {p1:.3} {p2:.3}");
}

/// The vortex half out through a receiver port at `n` cells per L, and the same vortex on the periodic box: (port
/// run's density error, periodic run's, largest error beside the port), each over the amplitude.
fn through_port(n: usize) -> (f64, f64, f64) {
    let (t_end, start) = (6.0, [0.3, 0.5]);
    let (e_port, edge) = run(n, t_end, start, true);
    let (e_periodic, _) = run(n, t_end, start, false);
    eprintln!("port n = {n}: density error {e_port:e}, periodic {e_periodic:e}, ratio {:.4}, largest beside the port {edge:e}", e_port / e_periodic);
    (e_port, e_periodic, edge)
}

/// The recorded port error of the vortex half out through a receiver port at 25 cells per L (a ceiling).
const PORT_ERROR_25: f64 = 5.6861e-2;
/// The recorded port error at 50 cells per L (a ceiling).
const PORT_ERROR_50: f64 = 1.371e-2;

/// The vortex half out through a receiver port at 25 cells per L has at most the recorded port error.
#[test]
fn vortex_through_a_receiver_port_reflects_nothing() {
    let (e_port, _, _) = through_port(25);
    assert!(e_port <= PORT_ERROR_25, "port {e_port:e} above the recorded {PORT_ERROR_25:e}");
}

/// The vortex half out through a receiver port is second order from 25 to 50 cells per L, has at most the recorded port
/// error at 50, and on 100 cells is no further from the exact solution than on the periodic box.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn vortex_through_a_receiver_port_is_second_order() {
    let runs = [through_port(25), through_port(50)];
    let p = order(runs[0].0, runs[1].0);
    eprintln!("port run: {runs:?}, order {p:.3}");
    assert!(p >= 1.8, "port run: {runs:?}, order {p:.3}");
    assert!(runs[1].0 <= PORT_ERROR_50, "port at 50 {:e} above the recorded {PORT_ERROR_50:e}", runs[1].0);
    let (e_port, e_periodic, _) = through_port(100);
    assert!(e_port <= e_periodic, "port {e_port:e}, periodic {e_periodic:e}");
}
