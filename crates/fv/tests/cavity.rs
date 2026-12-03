//! The lid-driven cavity at Re 100 against Ghia, Ghia & Shin (1982), Table I.

mod common;

use common::*;
use fieldcraft_fv::Limits;
use fieldcraft_fv::boundary::{Boundaries, Condition};
use fieldcraft_fv::step::Solver;
use fieldcraft_model::ElementKind;

/// Ghia, Ghia & Shin 1982, Table I: the smallest u/U on the vertical centreline and its height.
const GHIA_UMIN: f64 = -0.21090;
const GHIA_Y: f64 = 0.4531;
const NU: f64 = 0.01;
const LID: f64 = 1.0;
const END: f64 = 30.0;

struct Cavity {
    umin: f64,
    y: f64,
    mass_drift: f64,
    time: f64,
}

/// Runs the unit cavity on `n` cells (even) to `END` and finds the centreline minimum.
fn run_cavity(n: usize) -> Cavity {
    let h = 1.0 / n as f64;
    let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, h], [n, n, 1], Wrap { x: false, y: false, z: true }, 0.0);
    let conditions = vec![
        (X0, Condition::wall([0.0; 3])),
        (X1, Condition::wall([0.0; 3])),
        (Y0, Condition::wall([0.0; 3])),
        (Y1, Condition::wall([LID, 0.0, 0.0])),
    ];
    let bounds = Boundaries::new(&mesh, conditions).expect("boundaries");
    // Ma = U / c_s = 0.05; bulk viscosity 2ν/3 as in the other flow cases.
    let fluid = fluid(20.0, NU);
    let dt = Solver::viscous_time_step(&mesh, &bounds, &fluid).expect("viscous limit").min(0.25 * h / LID);
    let mut s = Solver::new(&mesh, &bounds, fluid, dt, &|_| (1.0, [0.0; 3]), &Limits::default()).expect("solver");
    let mass0 = s.mass();
    let steps = (END / dt).round() as usize;
    for _ in 0..steps {
        s.step().expect("step");
    }
    let mass_drift = ((s.mass() - mass0) / mass0).abs();
    let st = s.state();

    // The centreline x = 0.5 lies between cell columns n/2 − 1 and n/2: their mean u per row.
    let mut sum = vec![0.0; n];
    let mut count = vec![0usize; n];
    for c in 0..mesh.cells() {
        let x = mesh.centres()[c];
        let col = (x[0] * n as f64 - 0.5).round() as usize;
        if col == n / 2 - 1 || col == n / 2 {
            let row = (x[1] * n as f64 - 0.5).round() as usize;
            sum[row] += st.velocity(c)[0];
            count[row] += 1;
        }
    }
    let u: Vec<f64> = sum.iter().zip(&count).map(|(s, &k)| s / k as f64).collect();

    // The smallest row, interior so that it has both neighbours, and a parabola through it.
    let j = (1..n - 1).fold(1, |best, j| if u[j] < u[best] { j } else { best });
    let (a, b, c) = (u[j - 1], u[j], u[j + 1]);
    let shift = 0.5 * (a - c) / (a - 2.0 * b + c);
    let umin = b - 0.25 * (a - c) * shift;
    let y = (j as f64 + 0.5 + shift) * h;
    Cavity { umin, y, mass_drift, time: st.time }
}

/// The Re 100 cavity's centreline minimum on 32 cells is nearer Ghia's than on 16 (the nightly 64-cell check's
/// representative).
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn cavity_re100_approaches_ghia() {
    let (coarse, fine) = (run_cavity(16), run_cavity(32));
    let miss = |c: &Cavity| (c.umin - GHIA_UMIN).abs();
    eprintln!("cavity Re 100: u_min = {:.5} on 16 cells, {:.5} on 32 (Ghia {GHIA_UMIN})", coarse.umin, fine.umin);
    assert!(miss(&fine) < miss(&coarse), "u_min {} on 16 cells, {} on 32, Ghia {GHIA_UMIN}", coarse.umin, fine.umin);
}

/// The Re 100 cavity's centreline minimum on 64 cells is within 2 % of Ghia's u and 0.02 of its height.
#[test]
#[ignore = "nightly: cargo xtask test --nightly (Nightly tests workflow)"]
fn nightly_cavity_re100_centreline_minimum() {
    let coarse = run_cavity(32);
    eprintln!("cavity Re 100, 32 cells: u_min = {:.5} at y = {:.4} (t = {:.3})", coarse.umin, coarse.y, coarse.time);
    let fine = run_cavity(64);
    eprintln!("cavity Re 100, 64 cells: u_min = {:.5} at y = {:.4} (t = {:.3})", fine.umin, fine.y, fine.time);
    assert!((fine.umin / GHIA_UMIN - 1.0).abs() < 0.02, "u_min {} against Ghia {GHIA_UMIN}", fine.umin);
    assert!((fine.y - GHIA_Y).abs() < 0.02, "height {} against Ghia {GHIA_Y}", fine.y);
}

/// The Re 100 cavity on 16 cells runs to t = 30 with mass conserved and a primary vortex below the centre.
#[test]
fn cavity_re100_coarse_runs() {
    let c = run_cavity(16);
    eprintln!("cavity Re 100, 16 cells: u_min = {:.5} at y = {:.4} (t = {:.3}, mass drift {:e})", c.umin, c.y, c.time, c.mass_drift);
    assert!(c.mass_drift < 1e-12, "mass drifted by {:e}", c.mass_drift);
    assert!(c.umin < 0.0, "centreline minimum {} is not negative", c.umin);
    assert!(c.y > 0.3 && c.y < 0.6, "centreline minimum at y = {}", c.y);
}
