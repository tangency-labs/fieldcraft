//! Refined runs with three levels and the hybrid collision: the spent ghost layer's velocity held in time, the hybrid
//! collision's finite differences across an interface, and the exact and second-order checks of the flows (Schukmann
//! et al. 2023, §3.2 and §4; Schornbaum & Rüde 2016, §5.1).

mod common;

use common::refined::*;
use common::*;
use fieldcraft_model::{Collision, FaceCondition};

/// A uniform stream crosses three levels unchanged with the hybrid collision. Each owned cell's density and velocity are
/// within one unit in the last place per step and per level of the exact state; the mass drift is within the finest
/// level's factor times the same round-off. Without the hold of the spent ghost layer's velocity the inner ghost layer's
/// centred difference reads that layer, and the stream is disturbed at first order.
#[test]
fn a_uniform_stream_crosses_three_levels_unchanged_with_finite_differences() {
    let u0 = [0.03, -0.02, 0.01];
    let mut d = periodic_all(domain([0.0; 3], [16.0; 3], 1.0));
    d.initial_velocity = u0;
    d.refinement = vec![level(1, [4.0; 3], [12.0; 3]), level(2, [6.0; 3], [10.0; 3])];
    let m = model(1.0, 1.0 / 30.0, d, collide(50.0, 1.0, None, Collision::Hrr));
    let (setups, mut r) = refined(&m, &[]);
    r.synchronise().unwrap();
    let mass0 = r.mass();
    let steps = setups[0].steps as f64;
    for _ in 0..setups[0].steps {
        r.step().unwrap();
    }
    let eps = f64::EPSILON * steps;
    for (l, c) in owned(&r) {
        let bar = eps * 2f64.powi(l as i32);
        let (u, rho) = model_velocity(&setups, &r, l, c);
        assert!((rho - 1.0).abs() <= bar, "level {l} cell {c}: density {rho}");
        for a in 0..3 {
            assert!((u[a] - u0[a]).abs() <= bar, "level {l} cell {c}: u{a} {} vs {}", u[a], u0[a]);
        }
    }
    let finest = 2f64.powi(r.levels().len() as i32 - 1);
    let drift = ((r.mass() - mass0) / mass0).abs();
    println!("three levels, HRR: mass drift {drift:e}");
    assert!(drift <= eps * finest + 2.0 * mass_round_off(&r), "mass drift {drift:e}");
}

/// Couette flow is linear on three levels with the TRT, regularised and hybrid collisions, the lower wall and then the
/// upper wall each under two nested boxes. Bars as `verification.rs`'s Couette: the profile to 1e-10 relative, the
/// wall shears to 1e-6 of μU/h.
#[test]
fn couette_flow_is_linear_on_three_levels() {
    let dx = 1.0 / 8.0;
    let strip = |l: u32, y0: f64, y1: f64| level(l, [0.0, y0, 0.0], [2.0 * dx, y1, 2.0 * dx]);
    let halves = [vec![strip(1, 0.0, 0.5), strip(2, 0.0, 0.25)], vec![strip(1, 0.5, 1.0), strip(2, 0.75, 1.0)]];
    for (collision, boxes) in
        [Collision::Trt, Collision::Regularized, Collision::Hrr].into_iter().flat_map(|c| halves.iter().map(move |h| (c, h.clone())))
    {
        let mut d = domain([0.0; 3], [2.0 * dx, 1.0, 2.0 * dx], dx);
        d.faces.x_min = FaceCondition::Periodic {};
        d.faces.x_max = FaceCondition::Periodic {};
        d.faces.z_min = FaceCondition::Periodic {};
        d.faces.z_max = FaceCondition::Periodic {};
        d.faces.y_max = FaceCondition::MovingWall { velocity: [0.4, 0.0, 0.0] };
        d.refinement = boxes.clone();
        let m = model(2.0, 0.1, d, collide(5.0 / 0.1, dx * dx, None, collision));
        let (setups, mut r) = refined(&m, &[]);
        r.synchronise().unwrap();
        for _ in 0..setups[0].steps {
            r.step().unwrap();
        }
        for (l, c) in owned(&r) {
            let y = r.levels()[l].grid().centre(c)[1];
            let (u, _) = model_velocity(&setups, &r, l, c);
            assert!((u[0] - 0.4 * y).abs() / 0.4 < 1e-10, "{collision:?}: profile at y {y}: {}", u[0]);
        }
        let tau = 2.0 * 0.1 * 0.4 * (2.0 * dx) * (2.0 * dx);
        let fs = setups[0].force_scale();
        let g = |name: &str| r.groups().iter().position(|gr| gr.name == name).expect("a box face group");
        let f = r.forces();
        assert!((f[g("y_min")][0] * fs - tau).abs() < 1e-6 * tau, "{collision:?}: lower wall shear {}", f[g("y_min")][0] * fs);
        assert!((f[g("y_max")][0] * fs + tau).abs() < 1e-6 * tau, "{collision:?}: upper wall shear {}", f[g("y_max")][0] * fs);
    }
}

/// Plane Poiseuille is exact to round-off on three levels with the TRT, the lower plate and the middle covered by
/// nested strips (Schornbaum & Rüde 2016 §5.1; the bars of `verification.rs`).
#[test]
fn plane_poiseuille_is_exact_on_three_levels() {
    let dx = 1.0 / 8.0;
    let strip = |l: u32, y0: f64, y1: f64| level(l, [0.0, y0, 0.0], [2.0 * dx, y1, 2.0 * dx]);
    for (place, boxes) in [
        ("lower plate", vec![strip(1, 0.0, 4.0 * dx), strip(2, 0.0, 2.0 * dx)]),
        ("middle", vec![strip(1, 2.0 * dx, 6.0 * dx), strip(2, 3.0 * dx, 5.0 * dx)]),
    ] {
        let (streamwise, cross) = poiseuille_errors(boxes, dx, 0.1, 0.4, Collision::Trt);
        println!("three-level poiseuille, {place}: streamwise {streamwise:e}, cross {cross:e}");
        assert!(streamwise < 1e-10, "{place}: streamwise error {streamwise}");
        assert!(cross < 1e-14, "{place}: cross velocity {cross}");
    }
}

/// The hybrid collision's Poiseuille on three levels converges second order at the lower plate (heavy: grids of 8 and
/// 16 cells). The hybrid collision's wall cells are second order, not exact (`tests/hrr.rs`).
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn hybrid_poiseuille_converges_on_three_levels() {
    let error = |n: usize| {
        let dx = 1.0 / n as f64;
        let boxes = vec![level(1, [0.0, 0.0, 0.0], [2.0 * dx, 0.5, 2.0 * dx]), level(2, [0.0, 0.0, 0.0], [2.0 * dx, 0.25, 2.0 * dx])];
        poiseuille_errors(boxes, dx, 0.1, 0.4, Collision::Hrr).0
    };
    let (e8, e16) = (error(8), error(16));
    println!("three-level hybrid poiseuille: e8 {e8:e} e16 {e16:e} order {:.2}", orders(&[e8, e16], 2.0)[0]);
    assert!(orders(&[e8, e16], 2.0)[0] > 1.8, "order {:?}", orders(&[e8, e16], 2.0));
}

/// Taylor–Green is second order across three levels with the TRT, regularised and hybrid collisions, and the mass drift
/// falls with it. Errors within 0.2 of order 2 (`tests/hrr.rs`'s bar).
#[test]
fn taylor_green_is_second_order_across_three_levels() {
    let l = 2.0 * std::f64::consts::PI;
    for collision in [Collision::Trt, Collision::Regularized, Collision::Hrr] {
        let mut errors = Vec::new();
        let mut drifts = Vec::new();
        for n in [16usize, 32] {
            let dx = l / n as f64;
            let boxes = vec![level(1, [l / 4.0, 0.0, 0.0], [3.0 * l / 4.0, l, dx]), level(2, [3.0 * l / 8.0, 0.0, 0.0], [5.0 * l / 8.0, l, dx])];
            let (error, drift) = taylor_green(boxes, n, collision);
            errors.push(error);
            drifts.push(drift);
        }
        println!("taylor-green three levels {collision:?}: errors {errors:?} drifts {drifts:?}");
        assert!((orders(&errors, 2.0)[0] - 2.0).abs() < 0.2, "{collision:?}: order {:?}", orders(&errors, 2.0));
        assert!(orders(&drifts, 2.0)[0] > 1.8, "{collision:?}: drift order {:?}", orders(&drifts, 2.0));
    }
}
