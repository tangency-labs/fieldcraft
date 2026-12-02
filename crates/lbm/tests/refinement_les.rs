//! Refined runs with three levels and the hybrid collision: the spent ghost layer's velocity held in time, the hybrid
//! collision's finite differences across an interface, and the exact and second-order checks of the flows (Schukmann
//! et al. 2023, §3.2 and §4; Schornbaum & Rüde 2016, §5.1).

mod common;

use common::refined::*;
use common::*;
use fieldcraft_lbm::lattice::Q;
use fieldcraft_lbm::refine::Refined;
use fieldcraft_lbm::{Error, Limits, Setup};
use fieldcraft_model::{Collision, FaceCondition, Outflow, Profile, Refinement, Turbulence, WallModel, WallTreatment};

/// Smagorinsky with Van Driest's damping at A⁺ = 26 (E. R. Van Driest, J. Aeronaut. Sci. 23:1007, 1956).
fn smagorinsky_van_driest() -> Turbulence {
    Turbulence::Smagorinsky { constant: 0.17, prandtl: 0.9, van_driest: Some(26.0), wall_model: None }
}

/// Smagorinsky with Musker's wall model (Malaspinas & Sagaut 2014).
fn smagorinsky_musker() -> Turbulence {
    Turbulence::Smagorinsky { constant: 0.17, prandtl: 0.9, van_driest: None, wall_model: Some(WallModel::Musker) }
}

/// A uniform stream crosses three levels unchanged with the hybrid, regularised and TRT collisions, with and without Vreman's
/// eddy viscosity and dynamic σ. Each owned cell's density and velocity are within one unit in the last place per step
/// and per level of the exact state; the mass drift is within the finest level's factor times the same round-off. Without
/// the hold of the spent ghost layer's velocity the inner ghost layer's centred difference reads that layer, and the
/// stream is disturbed at first order.
#[test]
fn a_uniform_stream_crosses_three_levels_unchanged_with_finite_differences() {
    let u0 = [0.03, -0.02, 0.01];
    let cases = [
        (Collision::Hrr, None, false),
        (Collision::Hrr, Some(vreman()), false),
        (Collision::Regularized, Some(vreman()), false),
        (Collision::Trt, Some(vreman()), false),
        (Collision::Hrr, Some(vreman()), true),
    ];
    for (collision, turbulence, dynamic) in cases {
        let mut d = periodic_all(domain([0.0; 3], [16.0; 3], 1.0));
        d.initial_velocity = u0;
        d.refinement = vec![level(1, [4.0; 3], [12.0; 3]), level(2, [6.0; 3], [10.0; 3])];
        let m = model(1.0, 1.0 / 30.0, d, les(collide(50.0, 1.0, None, collision), turbulence, dynamic));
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
            assert!((rho - 1.0).abs() <= bar, "{collision:?} dynamic {dynamic}: level {l} cell {c}: density {rho}");
            for a in 0..3 {
                assert!((u[a] - u0[a]).abs() <= bar, "{collision:?} dynamic {dynamic}: level {l} cell {c}: u{a} {} vs {}", u[a], u0[a]);
            }
        }
        let finest = 2f64.powi(r.levels().len() as i32 - 1);
        let drift = ((r.mass() - mass0) / mass0).abs();
        println!("three levels, {collision:?}, subgrid {}, dynamic {dynamic}: mass drift {drift:e}", turbulence.is_some());
        assert!(drift <= eps * finest + 2.0 * mass_round_off(&r), "{collision:?} dynamic {dynamic}: mass drift {drift:e}");
    }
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
    for (collision, turbulence) in [(Collision::Trt, None), (Collision::Regularized, None), (Collision::Hrr, None), (Collision::Hrr, Some(vreman()))]
    {
        let mut errors = Vec::new();
        let mut drifts = Vec::new();
        for n in [16usize, 32] {
            let dx = l / n as f64;
            let boxes = vec![level(1, [l / 4.0, 0.0, 0.0], [3.0 * l / 4.0, l, dx]), level(2, [3.0 * l / 8.0, 0.0, 0.0], [5.0 * l / 8.0, l, dx])];
            let (error, drift) = taylor_green(boxes, n, collision, turbulence);
            errors.push(error);
            drifts.push(drift);
        }
        println!("taylor-green three levels {collision:?}, subgrid {}: errors {errors:?} drifts {drifts:?}", turbulence.is_some());
        assert!((orders(&errors, 2.0)[0] - 2.0).abs() < 0.2, "{collision:?}: order {:?}", orders(&errors, 2.0));
        assert!(orders(&drifts, 2.0)[0] > 1.8, "{collision:?}: drift order {:?}", orders(&drifts, 2.0));
    }
}

/// A refined run with Vreman's eddy viscosity is the same bit for bit on one thread and on several: a Taylor–Green field at
/// lattice speed 0.02 on two nested levels (so the eddy viscosity is not zero), 12 steps.
#[test]
fn a_refined_les_run_is_the_same_on_one_and_many_threads() {
    let l = 2.0 * std::f64::consts::PI;
    let (nu, u0) = (0.1, 0.02);
    let n = 16usize;
    let dx = l / n as f64;
    let run = |threads: usize| {
        fieldcraft_parallel::with_threads(threads, || {
            let mut d = periodic_all(domain([0.0; 3], [l, l, dx], dx));
            d.refinement = vec![level(1, [l / 4.0, 0.0, 0.0], [3.0 * l / 4.0, l, dx]), level(2, [3.0 * l / 8.0, 0.0, 0.0], [5.0 * l / 8.0, l, dx])];
            let m = model(1.0, nu, d, les(collide(12.0, dx * dx, None, Collision::Hrr), Some(vreman()), false));
            let (_, mut r) = refined(&m, &[]);
            for lv in 0..r.levels().len() {
                let grid = *r.levels()[lv].grid();
                r.level_mut(lv).expect("a level").set_equilibrium(|c| {
                    let p = grid.centre(c);
                    let u = [-u0 * p[0].cos() * p[1].sin(), u0 * p[0].sin() * p[1].cos(), 0.0];
                    let rho = 1.0 - 3.0 * u0 * u0 * ((2.0 * p[0]).cos() + (2.0 * p[1]).cos()) / 4.0;
                    (rho, u)
                });
            }
            r.synchronise().unwrap();
            for _ in 0..12 {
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

/// A refined channel with walls, a body force and Smagorinsky's, Vreman's or the dynamic σ's eddy viscosity runs 100 steps
/// with every step, density and eddy viscosity finite and positive (a smoke test; Schornbaum & Rüde 2016 §5.1 for the box).
#[test]
fn a_refined_les_channel_runs() {
    let cases = [(Collision::Hrr, vreman(), false), (Collision::Regularized, smagorinsky(), false), (Collision::Hrr, vreman(), true)];
    for (collision, turbulence, dynamic) in cases {
        let mut d = domain([0.0; 3], [4.0, 16.0, 4.0], 1.0);
        d.faces.x_min = PERIODIC;
        d.faces.x_max = PERIODIC;
        d.faces.z_min = PERIODIC;
        d.faces.z_max = PERIODIC;
        d.acceleration = [1e-6, 0.0, 0.0];
        d.initial_velocity = [0.05, 0.0, 0.0];
        d.refinement = vec![level(1, [0.0, 0.0, 0.0], [4.0, 6.0, 4.0]), level(2, [0.0, 0.0, 0.0], [4.0, 2.0, 4.0])];
        let m = model(1.0, 5e-4 / 3.0, d, les(collide(100.0, 1.0, None, collision), Some(turbulence), dynamic));
        let (setups, mut r) = refined(&m, &[]);
        r.synchronise().unwrap();
        let mass0 = r.mass();
        for step in 0..setups[0].steps {
            r.step().unwrap_or_else(|e| panic!("{collision:?} dynamic {dynamic}: step {step}: {e:?}"));
        }
        for (l, c) in owned(&r) {
            let (_, rho) = model_velocity(&setups, &r, l, c);
            assert!(rho.is_finite() && rho > 0.0, "{collision:?} dynamic {dynamic}: level {l} cell {c}: density {rho}");
        }
        let ratios: Vec<f64> = r.levels().iter().map(|f| f.eddy_viscosity_ratio()).collect();
        println!(
            "refined channel {collision:?}, {turbulence:?}, dynamic {dynamic}: mass drift {:e}, eddy ratios {ratios:?}",
            ((r.mass() - mass0) / mass0).abs()
        );
        if matches!(turbulence, fieldcraft_model::Turbulence::Smagorinsky { .. }) {
            assert!(ratios.iter().all(|&e| e > 0.0), "{collision:?}: eddy ratios {ratios:?}");
        }
    }
}

/// Fluid at rest around a sphere inside the finest level stays at rest on levels 0 and 1, with halfway and interpolated
/// walls under TRT and HRR; the sphere's group sums to no force within the round-off of its links.
#[test]
fn a_fluid_at_rest_around_an_obstacle_stays_at_rest() {
    let cases = [
        (Collision::Trt, WallTreatment::Halfway),
        (Collision::Trt, WallTreatment::Interpolated),
        (Collision::Hrr, WallTreatment::Halfway),
        (Collision::Hrr, WallTreatment::Interpolated),
    ];
    for (collision, walls) in cases {
        let mut d = periodic_all(domain([0.0; 3], [12.0; 3], 1.0));
        d.refinement = vec![level(1, [2.0; 3], [10.0; 3]), level(2, [4.0; 3], [8.0; 3])];
        d.obstacles = vec!["Ball".into()];
        let ball = obstacle("Ball", sphere([6.0; 3], 1.0, 2), &["skin"]);
        let m = model(1.0, 0.1, d, with_walls(collide(40.0, 1.0, None, collision), walls));
        let (setups, mut r) = refined(&m, std::slice::from_ref(&ball));
        let mass0 = r.mass();
        for _ in 0..setups[0].steps {
            r.step().unwrap();
        }
        let eps = f64::EPSILON * setups[0].steps as f64;
        for (l, f) in r.levels().iter().enumerate().take(2) {
            let bar = eps * (1u64 << l) as f64;
            for c in (0..f.grid().len()).filter(|&c| f.is_fluid(c)) {
                let (rho, u) = f.moments(c).expect("a fluid cell has moments");
                assert!(
                    (rho - 1.0).abs() <= bar && u.iter().all(|v| v.abs() <= bar),
                    "{collision:?} {walls:?}: level {l} cell {c}: rho {rho}, u {u:?}, bar {bar:e}"
                );
            }
        }
        let drift = ((r.mass() - mass0) / mass0).abs();
        let mass_bar = eps * 4.0 + 2.0 * mass_round_off(&r);
        assert!(drift <= mass_bar, "{collision:?} {walls:?}: mass drift {drift:e} over {mass_bar:e}");
        let g = r.groups().iter().position(|g| g.body.as_deref() == Some("Ball")).expect("the sphere's group");
        let finest = r.levels().last().expect("a level");
        let links = finest.links().iter().filter(|k| k.rule.wall_group() == Some(g as u32) && finest.is_owned(k.cell as usize)).count();
        let force_bar = eps * 4.0 * links as f64;
        for a in 0..3 {
            let force = r.forces()[g][a];
            assert!(force.abs() <= force_bar, "{collision:?} {walls:?}: force {a} {force:e} over {force_bar:e} ({links} links)");
        }
    }
}

/// A level that covers the whole domain is the uniform fine run: its populations and its sphere's forces are those of the
/// same model on the finer grid without refinement, bit for bit (no interface, so no transfer and no ghost layer).
#[test]
fn a_level_that_covers_the_domain_is_the_uniform_fine_run_bit_for_bit() {
    let cases: [(Collision, fn() -> Turbulence, WallTreatment, bool); 6] = [
        (Collision::Trt, vreman, WallTreatment::Interpolated, false),
        (Collision::Hrr, vreman, WallTreatment::Interpolated, false),
        (Collision::Hrr, vreman, WallTreatment::Halfway, true),
        (Collision::Regularized, smagorinsky, WallTreatment::Halfway, false),
        (Collision::Hrr, smagorinsky_van_driest, WallTreatment::Halfway, false),
        (Collision::Hrr, smagorinsky_musker, WallTreatment::Halfway, false),
    ];
    for (collision, turbulence, walls, dynamic) in cases {
        let ball = obstacle("Ball", sphere([4.0; 3], 1.5, 2), &["skin"]);
        let with_boxes = |spacing: f64, dt: f64, boxes: Vec<Refinement>| {
            let mut d = domain([0.0; 3], [8.0; 3], spacing);
            d.faces.x_min = PERIODIC;
            d.faces.x_max = PERIODIC;
            d.faces.z_min = PERIODIC;
            d.faces.z_max = PERIODIC;
            d.acceleration = [1.0 / 65536.0, 0.0, 0.0];
            d.obstacles = vec!["Ball".into()];
            d.refinement = boxes;
            let p = with_walls(les(collide(10.0, dt, None, collision), Some(turbulence()), dynamic), walls);
            model(1.0, 0.03125, d, p)
        };
        let m = with_boxes(1.0, 1.0, vec![level(1, [0.0; 3], [8.0; 3])]);
        let (_, mut r) = refined(&m, std::slice::from_ref(&ball));
        let (_, mut reference) = prepare(&with_boxes(0.5, 0.5, Vec::new()), std::slice::from_ref(&ball));
        for k in 0..10 {
            r.step().unwrap();
            reference.step().unwrap();
            let first = reference.forces().to_vec();
            reference.step().unwrap();
            let second = reference.forces();
            for (g, (f1, f2)) in first.iter().zip(second).enumerate() {
                for a in 0..3 {
                    assert!(
                        r.forces()[g][a] == (f1[a] + f2[a]) * 0.125,
                        "{collision:?} {walls:?} dynamic {dynamic}: step {k} group {g} axis {a}: {} against {}",
                        r.forces()[g][a],
                        (f1[a] + f2[a]) * 0.125
                    );
                }
            }
        }
        let fine = &r.levels()[1];
        for c in 0..fine.grid().len() {
            for q in 0..Q {
                let (got, want) = (fine.population(q, c), reference.population(q, c));
                assert!(got == want, "{collision:?} {walls:?} dynamic {dynamic}: cell {c} direction {q}: {got:e} against {want:e}");
            }
        }
    }
}

/// Obstacles outside the finest level are refused by name: one level below the last that owns part of an obstacle's
/// wall; an obstacle across an interface is refused by the setup.
#[test]
fn obstacles_outside_the_finest_level_and_across_an_interface_are_refused() {
    // (a) A block outside the one refined box.
    let mut d = periodic_all(domain([0.0; 3], [12.0; 3], 1.0));
    d.refinement = vec![level(1, [2.0; 3], [6.0; 3])];
    d.obstacles = vec!["Block".into()];
    let m = model(1.0, 0.1, d, collide(1.0, 1.0, None, Collision::Trt));
    let block = obstacle("Block", cuboid([8.0; 3], [9.0; 3]), &CUBOID_FACES);
    let setups = Setup::levels(&m, None, std::slice::from_ref(&block), &Limits::default()).expect("setup");
    refused_outside_the_finest(&setups, std::slice::from_ref(&block), "(a)");

    // (b) A sphere inside level 1 and outside level 2, with level 2 the finest.
    let mut d = periodic_all(domain([0.0; 3], [16.0; 3], 1.0));
    d.refinement = vec![level(1, [2.0; 3], [14.0; 3]), level(2, [4.0; 3], [8.0; 3])];
    d.obstacles = vec!["Ball".into()];
    let m = model(1.0, 0.1, d, collide(1.0, 1.0, None, Collision::Trt));
    let ball = obstacle("Ball", sphere([6.0, 10.5, 6.0], 0.5, 2), &["skin"]);
    let setups = Setup::levels(&m, None, std::slice::from_ref(&ball), &Limits::default()).expect("setup");
    refused_outside_the_finest(&setups, std::slice::from_ref(&ball), "(b)");

    // (c) A sphere across level 1's face.
    let mut d = periodic_all(domain([0.0; 3], [12.0; 3], 1.0));
    d.refinement = vec![level(1, [2.0; 3], [10.0; 3])];
    d.obstacles = vec!["Ball".into()];
    let m = model(1.0, 0.1, d, collide(1.0, 1.0, None, Collision::Trt));
    let ball = obstacle("Ball", sphere([2.0, 6.0, 6.0], 1.0, 2), &["skin"]);
    match Setup::levels(&m, None, std::slice::from_ref(&ball), &Limits::default()) {
        Err(Error::Invalid(msg)) => assert!(msg.contains("crosses the interface of refinement level 1"), "(c): {msg}"),
        other => panic!("(c): expected a refusal, got {:?}", other.map(|_| ())),
    }
}

/// The refusal of an obstacle the finest level does not own: level l < the last owns a link into its surface.
fn refused_outside_the_finest(setups: &[Setup], obstacles: &[fieldcraft_lbm::Obstacle], case: &str) {
    match Refined::new(setups, obstacles) {
        Err(Error::Invalid(msg)) => {
            assert!(msg.contains("not supported yet") && msg.contains("outside the finest refinement level"), "{case}: {msg}")
        }
        other => panic!("{case}: expected a refusal, got {:?}", other.map(|_| ())),
    }
}

/// A refined cylinder with interpolated walls and the hybrid collision runs 200 steps with every owned density finite
/// and positive (a smoke test; the box's clearance is two parent cells on each side).
#[test]
fn a_refined_les_cylinder_runs() {
    let mut d = domain([0.0; 3], [24.0, 12.0, 2.0], 1.0);
    d.faces.x_min = FaceCondition::Velocity { velocity: [0.05, 0.0, 0.0], profile: Profile::Uniform };
    d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None };
    d.faces.y_min = FaceCondition::Slip {};
    d.faces.y_max = FaceCondition::Slip {};
    d.faces.z_min = PERIODIC;
    d.faces.z_max = PERIODIC;
    d.initial_velocity = [0.05, 0.0, 0.0];
    d.obstacles = vec!["Cylinder".into()];
    d.refinement = vec![level(1, [4.0, 2.0, 0.0], [14.0, 10.0, 2.0]), level(2, [6.0, 4.0, 0.0], [12.0, 8.0, 2.0])];
    let m = model(
        1.0,
        1.3077e-4 / 3.0,
        d,
        with_walls(les(collide(200.0, 1.0, None, Collision::Hrr), Some(vreman()), false), WallTreatment::Interpolated),
    );
    let body = obstacle("Cylinder", cylinder([8.0, 6.0], 1.0, -1.0, 3.0, 256), &["side", "bottom", "top"]);
    let (setups, mut r) = refined(&m, std::slice::from_ref(&body));
    let g = r.groups().iter().position(|g| g.body.as_deref() == Some("Cylinder")).expect("the cylinder's group");
    let mut drag = Vec::new();
    for step in 0..setups[0].steps {
        r.step().unwrap_or_else(|e| panic!("step {step}: {e:?}"));
        drag.push(r.forces()[g][0]);
    }
    for (l, c) in owned(&r) {
        let (_, rho) = model_velocity(&setups, &r, l, c);
        assert!(rho.is_finite() && rho > 0.0, "level {l} cell {c}: density {rho}");
    }
    let densities: Vec<f64> = (0..r.levels()[0].grid().len())
        .filter(|&c| r.levels()[0].is_fluid(c) && r.levels()[0].is_owned(c))
        .map(|c| r.levels()[0].moments(c).map_or(f64::NAN, |m| m.0))
        .collect();
    let ratios: Vec<f64> = r.levels().iter().map(|f| f.eddy_viscosity_ratio()).collect();
    let tail = &drag[drag.len().saturating_sub(50)..];
    println!(
        "refined cylinder: level 0 density [{:e}, {:e}], eddy ratios {ratios:?}, mean drag of the last {} steps {:e}",
        densities.iter().copied().fold(f64::INFINITY, f64::min),
        densities.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        tail.len(),
        tail.iter().sum::<f64>() / tail.len().max(1) as f64
    );
}

/// Malformed refined inputs are refused as errors: spliced setups of two domains, a domain naming an obstacle that is not
/// given, reversed levels, and a cell cap below the refined total.
#[test]
fn hostile_refined_inputs_are_refused_without_panic() {
    let mut da = periodic_all(domain([0.0; 3], [12.0; 3], 1.0));
    da.refinement = vec![level(1, [2.0; 3], [6.0; 3])];
    let ma = model(1.0, 0.1, da, collide(1.0, 1.0, None, Collision::Trt));
    let mut db = periodic_all(domain([0.0; 3], [12.0; 3], 1.0));
    db.refinement = vec![level(1, [2.0; 3], [8.0; 3])];
    let mb = model(1.0, 0.1, db, collide(1.0, 1.0, None, Collision::Trt));
    let a = Setup::levels(&ma, None, &[], &Limits::default()).expect("setup a");
    let b = Setup::levels(&mb, None, &[], &Limits::default()).expect("setup b");
    assert!(Refined::new(&[a[0].clone(), b[1].clone()], &[]).is_err(), "spliced domains");
    let mut reversed = a.clone();
    reversed.reverse();
    assert!(matches!(Refined::new(&reversed, &[]), Err(Error::Invalid(_))), "reversed levels");

    let mut dn = periodic_all(domain([0.0; 3], [12.0; 3], 1.0));
    dn.refinement = vec![level(1, [2.0; 3], [6.0; 3])];
    dn.obstacles = vec!["Ghost".into()];
    let mn = model(1.0, 0.1, dn, collide(1.0, 1.0, None, Collision::Trt));
    let named = Setup::levels(&mn, None, &[], &Limits::default());
    let outcome = named.and_then(|s| Refined::new(&s, &[]).map(|_| ()));
    assert!(matches!(outcome, Err(Error::NotFound(_))), "a named obstacle not given: {outcome:?}");

    let capped = Limits { max_cells: 10, ..Limits::default() };
    assert!(matches!(Setup::levels(&ma, None, &[], &capped), Err(Error::Limit(_))), "the cell cap");
}
