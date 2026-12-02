//! Refined levels run together (`fieldcraft_lbm::refine::Refined`): the transfers between levels, the time loop and the
//! exact and second-order checks of the refined flows (Qi, Klimach & Roller 2019; Schornbaum & Rüde 2016).

mod common;

use common::*;
use fieldcraft_lbm::refine::Refined;
use fieldcraft_lbm::{Error, Limits, Obstacle, Setup};
use fieldcraft_model::{BoxFaces, Collision, FaceCondition, FluidDomain, Model, Refinement};

const PERIODIC: FaceCondition = FaceCondition::Periodic {};

fn periodic_all(mut d: FluidDomain) -> FluidDomain {
    d.faces = BoxFaces { x_min: PERIODIC, x_max: PERIODIC, y_min: PERIODIC, y_max: PERIODIC, z_min: PERIODIC, z_max: PERIODIC };
    d
}

fn level(l: u32, min: [f64; 3], max: [f64; 3]) -> Refinement {
    Refinement { level: l, min, max }
}

fn refined(m: &Model, obstacles: &[Obstacle]) -> (Vec<Setup>, Refined) {
    let setups = Setup::levels(m, None, obstacles, &Limits::default()).expect("the refined setup");
    let r = Refined::new(&setups, obstacles).expect("the refined flow");
    (setups, r)
}

/// Every owned fluid cell of every level, as (level, cell).
fn owned(r: &Refined) -> Vec<(usize, usize)> {
    r.levels()
        .iter()
        .enumerate()
        .flat_map(|(l, f)| (0..f.grid().len()).filter(move |&c| f.is_fluid(c) && f.is_owned(c)).map(move |c| (l, c)))
        .collect()
}

/// A level's velocity in model units at a cell.
fn model_velocity(setups: &[Setup], r: &Refined, l: usize, c: usize) -> ([f64; 3], f64) {
    let (rho, u) = r.levels()[l].moments(c).expect("a fluid cell has moments");
    let s = setups[l].velocity_scale();
    (u.map(|v| v * s), rho)
}

/// The relative round-off of one [`Refined::mass`]: on each level a running sum of the 19 populations of every owned
/// cell, then a sum over the levels scaled by exact powers of two. A recursive sum of k non-negative terms is within
/// γ_(k−1) ≈ (k − 1) ε/2 of their total (Higham, *Accuracy and Stability of Numerical Algorithms*, 2002, §4.2).
fn mass_round_off(r: &Refined) -> f64 {
    let largest = r.levels().iter().map(|f| (0..f.grid().len()).filter(|&c| f.is_fluid(c) && f.is_owned(c)).count()).max().unwrap_or(0);
    (19 * largest + r.levels().len()) as f64 * f64::EPSILON / 2.0
}

fn run_uniform(collision: Collision, steps: f64, side: f64, boxes: Vec<Refinement>) {
    let mut d = periodic_all(domain([0.0; 3], [side; 3], 1.0));
    d.initial_velocity = [0.03, -0.02, 0.01];
    d.refinement = boxes;
    let m = model(1.0, 1.0 / 30.0, d, collide(steps, 1.0, None, collision));
    let (setups, mut r) = refined(&m, &[]);
    r.synchronise().unwrap();
    let mass0 = r.mass();
    // Each level's mass counts only the cells it owns: together they are the box's volume in level-0 cells, once.
    let volume = side * side * side;
    assert!(((mass0 - volume) / volume).abs() <= mass_round_off(&r), "starting mass {mass0} vs the box's {volume} cells");
    let n = steps as usize;
    let u0 = [0.03, -0.02, 0.01];
    let bar = f64::EPSILON * steps;
    for _ in 0..n {
        r.step().unwrap();
    }
    for (l, c) in owned(&r) {
        let (u, rho) = model_velocity(&setups, &r, l, c);
        assert!((rho - 1.0).abs() <= bar, "level {l} cell {c}: density {rho}");
        for a in 0..3 {
            assert!((u[a] - u0[a]).abs() <= bar, "level {l} cell {c}: u{a} {} vs {}", u[a], u0[a]);
        }
    }
    // The owned densities moved at most `bar` (checked above), so the mass did; its two evaluations add their round-off.
    let drift = ((r.mass() - mass0) / mass0).abs();
    assert!(drift <= bar + 2.0 * mass_round_off(&r), "mass drift {drift:e}");
}

/// A uniform stream crosses a refined box unchanged, on both collision operators (bar: one unit in the last place per
/// step, as `laminar_exact.rs`'s DRIFT_ROUND_OFF; the mass adds its evaluation's round-off).
#[test]
fn a_uniform_stream_crosses_a_refined_box_unchanged() {
    for collision in COLLISIONS {
        run_uniform(collision, 200.0, 8.0, vec![level(1, [2.0; 3], [6.0; 3])]);
    }
}

/// Three levels keep a uniform stream (TRT), the same bar over 100 steps.
#[test]
fn three_levels_keep_a_uniform_stream() {
    run_uniform(Collision::Trt, 100.0, 16.0, vec![level(1, [4.0; 3], [12.0; 3]), level(2, [6.0; 3], [10.0; 3])]);
}

/// The plane Poiseuille profile of a channel with the refined box parallel to the plates. Returns the largest errors
/// over the owned cells (streamwise relative to umax, cross components in lattice units).
fn poiseuille_errors(refined_box: [[f64; 3]; 2], dx: f64, nu: f64, umax: f64, collision: Collision) -> (f64, f64) {
    let a = 8.0 * nu * umax;
    let mut d = domain([0.0; 3], [2.0 * dx, 1.0, 2.0 * dx], dx);
    d.faces.x_min = PERIODIC;
    d.faces.x_max = PERIODIC;
    d.faces.z_min = PERIODIC;
    d.faces.z_max = PERIODIC;
    d.acceleration = [a, 0.0, 0.0];
    d.refinement = vec![level(1, refined_box[0], refined_box[1])];
    let m = model(1.0, nu, d, collide(4.0 / nu, dx * dx, None, collision));
    let (setups, mut r) = refined(&m, &[]);
    r.synchronise().unwrap();
    for _ in 0..setups[0].steps {
        r.step().unwrap();
    }
    let (mut streamwise, mut cross) = (0.0f64, 0.0f64);
    for (l, c) in owned(&r) {
        let y = r.levels()[l].grid().centre(c)[1];
        let exact = a / (2.0 * nu) * y * (1.0 - y);
        let (u, _) = model_velocity(&setups, &r, l, c);
        streamwise = streamwise.max((u[0] - exact).abs() / umax);
        let (_, lattice) = r.levels()[l].moments(c).expect("a fluid cell has moments");
        cross = cross.max(lattice[1].abs()).max(lattice[2].abs());
    }
    (streamwise, cross)
}

/// Plane Poiseuille is exact to round-off on both levels with the box parallel to the plates, at the lower plate, at the
/// upper plate and in the middle (TRT, default Λ; Schornbaum & Rüde 2016 §5.1; the bar of `verification.rs`).
#[test]
fn plane_poiseuille_is_exact_on_both_levels_with_the_box_parallel_to_the_plates() {
    let dx = 1.0 / 8.0;
    for (place, refined_box) in [
        ("lower plate", [[0.0, 0.0, 0.0], [2.0 * dx, 2.0 * dx, 2.0 * dx]]),
        ("upper plate", [[0.0, 6.0 * dx, 0.0], [2.0 * dx, 1.0, 2.0 * dx]]),
        ("middle", [[0.0, 3.0 * dx, 0.0], [2.0 * dx, 5.0 * dx, 2.0 * dx]]),
    ] {
        let (streamwise, cross) = poiseuille_errors(refined_box, dx, 0.1, 0.4, Collision::Trt);
        println!("poiseuille, box at the {place}: streamwise {streamwise:e}, cross {cross:e}");
        assert!(streamwise < 1e-10, "{place}: streamwise error {streamwise}");
        assert!(cross < 1e-14, "{place}: cross velocity {cross}");
    }
}

/// Poiseuille converges second order where the interface is not parallel to the plates (heavy: two grids of 8 and 16 cells,
/// two geometries).
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn plane_poiseuille_converges_where_the_interface_is_not_parallel_to_the_plates() {
    let run = |n: usize| {
        let dx = 1.0 / n as f64;
        // (i) the box touches both plates; (ii) the flow crosses the box.
        let e = |bx: [[f64; 3]; 2], dom: [f64; 3]| -> f64 {
            let a = 8.0 * 0.1 * 0.4;
            let mut d = domain([0.0; 3], dom, dx);
            d.faces.x_min = PERIODIC;
            d.faces.x_max = PERIODIC;
            d.faces.z_min = PERIODIC;
            d.faces.z_max = PERIODIC;
            d.acceleration = [a, 0.0, 0.0];
            d.refinement = vec![level(1, bx[0], bx[1])];
            let m = model(1.0, 0.1, d, collide(4.0 / 0.1, dx * dx, None, Collision::Trt));
            let (setups, mut r) = refined(&m, &[]);
            r.synchronise().unwrap();
            for _ in 0..setups[0].steps {
                r.step().unwrap();
            }
            owned(&r)
                .into_iter()
                .map(|(l, c)| {
                    let y = r.levels()[l].grid().centre(c)[1];
                    let (u, _) = model_velocity(&setups, &r, l, c);
                    (u[0] - a / (2.0 * 0.1) * y * (1.0 - y)).abs() / 0.4
                })
                .fold(0.0, f64::max)
        };
        let i = e([[0.0, 0.0, 0.25], [0.25, 1.0, 0.5]], [0.25, 1.0, 0.75]);
        let ii = e([[0.25, 0.0, 0.0], [0.75, 1.0, 0.25]], [1.0, 1.0, 0.25]);
        (i, ii)
    };
    let (i8, ii8) = run(8);
    let (i16, ii16) = run(16);
    println!("touching: e8 {i8:e} e16 {i16:e} order {:.2}", orders(&[i8, i16], 2.0)[0]);
    println!("crossing: e8 {ii8:e} e16 {ii16:e} order {:.2}", orders(&[ii8, ii16], 2.0)[0]);
    assert!(orders(&[i8, i16], 2.0)[0] > 1.8, "touching order");
    assert!(orders(&[ii8, ii16], 2.0)[0] > 1.8, "crossing order");
}

/// Couette flow is linear and its wall shears are μU/h on both levels (the refined copy of `verification.rs`'s Couette).
#[test]
fn couette_flow_is_linear_and_the_wall_shear_is_mu_u_over_h_on_both_levels() {
    let dx = 1.0 / 8.0;
    // The lower half, then the upper half refined: each wall in turn wholly on level 1.
    let halves = [[[0.0, 0.0, 0.0], [2.0 * dx, 0.5, 2.0 * dx]], [[0.0, 0.5, 0.0], [2.0 * dx, 1.0, 2.0 * dx]]];
    for (collision, half) in COLLISIONS.into_iter().flat_map(|c| halves.map(|h| (c, h))) {
        let mut d = domain([0.0; 3], [2.0 * dx, 1.0, 2.0 * dx], dx);
        d.faces.x_min = PERIODIC;
        d.faces.x_max = PERIODIC;
        d.faces.z_min = PERIODIC;
        d.faces.z_max = PERIODIC;
        d.faces.y_max = FaceCondition::MovingWall { velocity: [0.4, 0.0, 0.0] };
        d.refinement = vec![level(1, half[0], half[1])];
        let m = model(2.0, 0.1, d, collide(5.0 / 0.1, dx * dx, None, collision));
        let (setups, mut r) = refined(&m, &[]);
        r.synchronise().unwrap();
        for _ in 0..setups[0].steps {
            r.step().unwrap();
        }
        for (l, c) in owned(&r) {
            let y = r.levels()[l].grid().centre(c)[1];
            let (u, _) = model_velocity(&setups, &r, l, c);
            assert!((u[0] - 0.4 * y).abs() / 0.4 < 1e-10, "{collision:?} {half:?}: profile at y {y}: {}", u[0]);
        }
        let tau = 2.0 * 0.1 * 0.4 * (2.0 * dx) * (2.0 * dx);
        let fs = setups[0].force_scale();
        let g = |name: &str| r.groups().iter().position(|gr| gr.name == name).expect("a box face group");
        let f = r.forces();
        assert!((f[g("y_min")][0] * fs - tau).abs() < 1e-6 * tau, "{collision:?} {half:?}: lower wall shear {}", f[g("y_min")][0] * fs);
        assert!((f[g("y_max")][0] * fs + tau).abs() < 1e-6 * tau, "{collision:?} {half:?}: upper wall shear {}", f[g("y_max")][0] * fs);
    }
}

/// Taylor–Green flow with half the box refined on the grids `ns`: the weighted velocity error (Qi et al. eq. 21) and the
/// relative mass drift of each.
fn taylor_green(collision: Collision, ns: &[usize]) -> (Vec<f64>, Vec<f64>) {
    let l = 2.0 * std::f64::consts::PI;
    let (nu, u0) = (0.1, 0.1);
    let mut errors = Vec::new();
    let mut drifts = Vec::new();
    for &n in ns {
        let dx = l / n as f64;
        let dt = dx * dx;
        let mut d = periodic_all(domain([0.0; 3], [l, l, dx], dx));
        d.refinement = vec![level(1, [l / 4.0, 0.0, 0.0], [3.0 * l / 4.0, l, dx])];
        let m = model(1.0, nu, d, collide(1.0 / (2.0 * nu), dt, None, collision));
        let (setups, mut r) = refined(&m, &[]);
        let k = dt / dx;
        for lv in 0..r.levels().len() {
            let grid = *r.levels()[lv].grid();
            r.level_mut(lv).expect("a level").set_equilibrium(|c| {
                let p = grid.centre(c);
                let (x, y): (f64, f64) = (p[0], p[1]);
                let u = [-u0 * k * x.cos() * y.sin(), u0 * k * x.sin() * y.cos(), 0.0];
                let rho = 1.0 - 3.0 * (u0 * k).powi(2) * ((2.0 * x).cos() + (2.0 * y).cos()) / 4.0;
                (rho, u)
            });
        }
        r.synchronise().unwrap();
        let mass0 = r.mass();
        for _ in 0..setups[0].steps {
            r.step().unwrap();
        }
        let t = setups[0].steps as f64 * dt;
        let decay = (-2.0 * nu * t).exp();
        let (mut num, mut den) = (0.0, 0.0);
        for (lv, c) in owned(&r) {
            let p = r.levels()[lv].grid().centre(c);
            let exact = -u0 * decay * p[0].cos() * p[1].sin();
            let w = 0.125f64.powi(lv as i32);
            let (u, _) = model_velocity(&setups, &r, lv, c);
            num += w * (u[0] - exact).powi(2);
            den += w * exact * exact;
        }
        errors.push((num / den).sqrt());
        drifts.push(((r.mass() - mass0) / mass0).abs());
    }
    (errors, drifts)
}

/// Every order within 0.2 of 2 (`hrr.rs`'s bar) and the mass drift falling at least as fast as the error.
fn assert_second_order(collision: Collision, errors: &[f64], drifts: &[f64]) {
    let (order, drift_order) = (orders(errors, 2.0), orders(drifts, 2.0));
    println!("taylor-green {collision:?}: errors {errors:?} orders {order:?} drifts {drifts:?} drift orders {drift_order:?}");
    assert!(order.iter().all(|o| (o - 2.0).abs() < 0.2), "{collision:?} order {order:?}");
    assert!(drift_order.iter().all(|o| *o > 1.8), "{collision:?} drift order {drift_order:?}");
}

/// Taylor–Green flow is second order with half the box refined, and the mass drift falls with it (n 16, 32).
#[test]
fn taylor_green_is_second_order_with_half_the_box_refined() {
    for collision in COLLISIONS {
        let (errors, drifts) = taylor_green(collision, &[16, 32]);
        assert_second_order(collision, &errors, &drifts);
    }
}

/// The same on three grids (n 16, 32, 64): the order holds into the asymptotic range.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn taylor_green_is_second_order_on_three_grids() {
    for collision in COLLISIONS {
        let (errors, drifts) = taylor_green(collision, &[16, 32, 64]);
        assert_second_order(collision, &errors, &drifts);
    }
}

/// A refined level's mean velocity is over the cells it owns: its ghost and covered cells, set to another stream here,
/// do not enter it.
#[test]
fn a_levels_mean_velocity_is_over_its_owned_cells() {
    use fieldcraft_lbm::backend::Backend;
    let mut d = periodic_all(domain([0.0; 3], [8.0; 3], 1.0));
    d.refinement = vec![level(1, [2.0; 3], [6.0; 3])];
    let m = model(1.0, 1.0 / 30.0, d, collide(1.0, 1.0, None, Collision::Trt));
    let (_, mut r) = refined(&m, &[]);
    for lv in 0..r.levels().len() {
        let owned: Vec<bool> = (0..r.levels()[lv].grid().len()).map(|c| r.levels()[lv].is_owned(c)).collect();
        assert!(owned.iter().any(|o| !o), "level {lv} has cells it does not own");
        let flow = r.level_mut(lv).expect("a level");
        flow.set_equilibrium(|c| (1.0, [if owned[c] { 0.03 } else { 0.3 }, 0.0, 0.0]));
        let mean = flow.mean_velocity(0).expect("a mean velocity");
        // Each cell's velocity is within round-off of populations of size ρ = 1 (64 ε, as the transfer tests), and the
        // sum of n of them adds γ_(n−1) relative (Higham 2002, §4.2).
        let n = owned.iter().filter(|o| **o).count() as f64;
        let bar = 64.0 * f64::EPSILON + 0.03 * n * f64::EPSILON / 2.0;
        assert!((mean - 0.03).abs() <= bar, "level {lv}: mean {mean}");
    }
}

/// The refined run is the same bit for bit on one thread and on several.
#[test]
fn a_refined_run_is_the_same_on_one_and_many_threads() {
    let dx = 1.0 / 8.0;
    let run = |threads: usize| {
        fieldcraft_parallel::with_threads(threads, || {
            let mut d = domain([0.0; 3], [2.0 * dx, 1.0, 2.0 * dx], dx);
            d.faces.x_min = PERIODIC;
            d.faces.x_max = PERIODIC;
            d.faces.z_min = PERIODIC;
            d.faces.z_max = PERIODIC;
            d.acceleration = [0.32, 0.0, 0.0];
            d.refinement = vec![level(1, [0.0, 0.0, 0.0], [2.0 * dx, 2.0 * dx, 2.0 * dx])];
            let m = model(1.0, 0.1, d, collide(60.0 / 64.0, dx * dx, None, Collision::Trt));
            let (_, mut r) = refined(&m, &[]);
            r.synchronise().unwrap();
            for _ in 0..60 {
                r.step().unwrap();
            }
            r
        })
    };
    let state = |r: &Refined| -> Vec<u64> {
        r.levels().iter().flat_map(|f| (0..f.grid().len()).flat_map(move |c| (0..19).map(move |q| f.population(q, c).to_bits()))).collect()
    };
    let reference = state(&run(1));
    for threads in [2, 3, 7] {
        assert!(state(&run(threads)) == reference, "{threads} threads differ from one");
    }
}

/// The refusals of a refined run that PR 5 lifts one by one.
#[test]
fn refined_runs_refuse_what_is_not_supported_yet() {
    assert!(matches!(Refined::new(&[], &[]), Err(Error::Invalid(_))));
    let boxed = |collision: Collision, turbulence: Option<fieldcraft_model::Turbulence>| {
        let mut d = periodic_all(domain([0.0; 3], [8.0; 3], 1.0));
        d.refinement = vec![level(1, [2.0; 3], [6.0; 3])];
        model(1.0, 0.1, d, {
            let mut p = collide(1.0, 1.0, None, collision);
            if let fieldcraft_model::Procedure::Fluid { turbulence: t, .. } = &mut p {
                *t = turbulence;
            }
            p
        })
    };
    for (what, m) in [
        ("HRR", boxed(Collision::Hrr, None)),
        ("a turbulence model", boxed(Collision::Trt, Some(fieldcraft_model::Turbulence::Vreman { constant: 0.1, prandtl: 0.9, wall_model: None }))),
    ] {
        let setups = Setup::levels(&m, None, &[], &Limits::default()).expect("setup");
        match Refined::new(&setups, &[]) {
            Err(Error::Invalid(msg)) => assert!(msg.contains("not supported yet"), "{what}: {msg}"),
            other => panic!("{what}: expected a refusal, got {:?}", other.map(|_| ())),
        }
    }
    let mut d = periodic_all(domain([0.0; 3], [8.0; 3], 1.0));
    d.refinement = vec![level(1, [2.0; 3], [6.0; 3])];
    let mut p = collide(1.0, 1.0, None, Collision::Trt);
    if let fieldcraft_model::Procedure::Fluid { walls, .. } = &mut p {
        *walls = fieldcraft_model::WallTreatment::Interpolated;
    }
    let setups = Setup::levels(&model(1.0, 0.1, d, p), None, &[], &Limits::default()).expect("setup");
    match Refined::new(&setups, &[]) {
        Err(Error::Invalid(msg)) => assert!(msg.contains("not supported yet"), "interpolated walls: {msg}"),
        other => panic!("interpolated walls: expected a refusal, got {:?}", other.map(|_| ())),
    }
    // An obstacle two level-0 cells clear of the box (the 6-cube box's inner face at 6, the block from 8).
    let mut d = periodic_all(domain([0.0; 3], [12.0; 3], 1.0));
    d.refinement = vec![level(1, [2.0; 3], [6.0; 3])];
    d.obstacles = vec!["Block".into()];
    let m = model(1.0, 0.1, d, collide(1.0, 1.0, None, Collision::Trt));
    let block = obstacle("Block", cuboid([8.0; 3], [9.0; 3]), &CUBOID_FACES);
    let setups = Setup::levels(&m, None, std::slice::from_ref(&block), &Limits::default()).expect("setup");
    match Refined::new(&setups, std::slice::from_ref(&block)) {
        Err(Error::Invalid(msg)) => assert!(msg.contains("not supported yet"), "obstacles: {msg}"),
        other => panic!("obstacles: expected a refusal, got {:?}", other.map(|_| ())),
    }
}

/// A run without levels is the flow itself, bit for bit.
#[test]
fn a_run_without_levels_is_the_flow_itself() {
    let m = model(1.0, 0.1, domain([0.0; 3], [8.0; 3], 1.0), collide(20.0, 1.0, None, Collision::Trt));
    let (setups, mut r) = refined(&m, &[]);
    let mut flow = fieldcraft_lbm::Flow::new(&Setup::new(&m, None, &[], &Limits::default()).expect("setup"), &[]).expect("flow");
    for _ in 0..setups[0].steps.min(20) {
        r.step().unwrap();
        flow.step().unwrap();
    }
    for c in 0..flow.grid().len() {
        for q in 0..19 {
            assert_eq!(r.levels()[0].population(q, c).to_bits(), flow.population(q, c).to_bits());
        }
    }
}
