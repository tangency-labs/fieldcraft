//! Verification of the lattice Boltzmann solver against analytic solutions: plane Poiseuille
//! (exact with Λ = 3/16, second order otherwise), Couette (exact, with the wall shear force),
//! Taylor–Green vortex decay (second order), Poiseuille pipe flow on a staircase wall, Stokes drag
//! of a periodic array of spheres (Hasimoto 1959), inlet/outlet and pressure-driven channel flow, backflow at a short outlet, the wake-at-outlet limitation, mass conservation
//! to round-off, and the stability limits.
//!
//! Each test prints its errors and measured orders (`cargo test -p fieldcraft-lbm -- --nocapture`).

mod common;

use common::*;
use fieldcraft_lbm::{Error, Limits, Setup, solve_fluid};
use fieldcraft_mesh::tet::geometry::AnalyticSurface;
use fieldcraft_model::{FaceCondition, Outflow, Profile, WallTreatment};

const PERIODIC: FaceCondition = FaceCondition::Periodic {};

/// Plane Poiseuille flow between walls at y = 0 and y = 1, driven by a body force; periodic in x
/// and z (one cell each). τ = 1; returns the largest error of the velocity over its peak.
fn plane_poiseuille(n: usize, magic: f64) -> f64 {
    let (h, nu, umax) = (1.0, 1.0 / 6.0, 0.1);
    let dx = h / n as f64;
    let a = 8.0 * nu * umax / (h * h);
    let mut d = domain([0.0; 3], [dx, h, dx], dx);
    d.faces.x_min = PERIODIC;
    d.faces.x_max = PERIODIC;
    d.faces.z_min = PERIODIC;
    d.faces.z_max = PERIODIC;
    d.acceleration = [a, 0.0, 0.0];
    let m = model(1.0, nu, d, step(4.0 * h * h / nu, dx * dx, Some(magic)));
    let (setup, mut flow) = prepare(&m, &[]);
    assert!((setup.tau_plus - 1.0).abs() < 1e-12);
    run_all(&setup, &mut flow);
    let mut err: f64 = 0.0;
    for j in 0..n {
        let y = (j as f64 + 0.5) * dx;
        let exact = a / (2.0 * nu) * y * (h - y);
        let (_, u) = flow.moments(j).unwrap();
        err = err.max((u[0] * setup.velocity_scale() - exact).abs() / umax);
        assert!(u[1].abs() < 1e-14 && u[2].abs() < 1e-14);
    }
    err
}

#[test]
fn plane_poiseuille_is_exact_with_the_magic_parameter_and_second_order_otherwise() {
    // Λ = 3/16: halfway bounce-back is exact for the parabola (Ginzburg et al. 2008).
    for n in [4, 8, 16] {
        let e = plane_poiseuille(n, 3.0 / 16.0);
        println!("Poiseuille channel, Λ = 3/16, {n} cells: max error {e:.2e}");
        assert!(e < 1e-10, "{n}: {e}");
    }
    // Λ = 1/4 (BGK at τ = 1): the wall moves off the halfway point by O(Δx²).
    let errors: Vec<f64> = [8, 16, 32, 64].iter().map(|&n| plane_poiseuille(n, 0.25)).collect();
    let p = orders(&errors, 2.0);
    println!("Poiseuille channel, Λ = 1/4, 8 → 64 cells: errors {}, orders {p:.3?}", sci(&errors));
    assert!(errors[0] > 1e-6, "the error is real at Λ = 1/4");
    for o in p {
        assert!((o - 2.0).abs() < 0.05, "second order: {o}");
    }
}

#[test]
fn couette_flow_is_linear_and_the_wall_shear_is_mu_u_over_h() {
    let (h, nu, rho, u_wall, n) = (1.0, 1.0 / 6.0, 2.0, 0.1, 16);
    let dx = h / n as f64;
    let mut d = domain([0.0; 3], [dx, h, dx], dx);
    d.faces.x_min = PERIODIC;
    d.faces.x_max = PERIODIC;
    d.faces.z_min = PERIODIC;
    d.faces.z_max = PERIODIC;
    d.faces.y_max = FaceCondition::MovingWall { velocity: [u_wall, 0.0, 0.0] };
    let m = model(rho, nu, d, step(5.0 * h * h / nu, dx * dx, None));
    let (setup, mut flow) = prepare(&m, &[]);
    run_all(&setup, &mut flow);
    let mut err: f64 = 0.0;
    for j in 0..n {
        let y = (j as f64 + 0.5) * dx;
        let (_, u) = flow.moments(j).unwrap();
        err = err.max((u[0] * setup.velocity_scale() - u_wall * y / h).abs() / u_wall);
    }
    // The shear stress μ U / H on each wall, over its area Δx · Δx.
    let tau = rho * nu * u_wall / h * dx * dx;
    let g = |name: &str| flow.groups().iter().position(|g| g.name == name).unwrap();
    let fs = setup.force_scale();
    let bottom = flow.forces()[g("y_min")][0] * fs;
    let top = flow.forces()[g("y_max")][0] * fs;
    println!("Couette, {n} cells: max error {err:.2e}; wall shear {bottom:.6e} and {top:.6e}, expected ±{tau:.6e}");
    assert!(err < 1e-10, "{err}");
    assert!((bottom - tau).abs() < 1e-6 * tau, "{bottom} vs {tau}");
    assert!((top + tau).abs() < 1e-6 * tau, "{top} vs {tau}");
}

/// The decaying Taylor–Green vortex on [0, 2π]², periodic: returns the relative error of the
/// velocity amplitude after its half-life, and the relative change of the total mass.
fn taylor_green(n: usize) -> (f64, f64) {
    let (nu, u0, l) = (0.1, 0.1, 2.0 * std::f64::consts::PI);
    let dx = l / n as f64;
    let mut d = domain([0.0; 3], [l, l, dx], dx);
    for f in fieldcraft_model::BoxFace::ALL {
        *d.faces.get_mut(f) = PERIODIC;
    }
    // τ = 0.8: Δt = 0.3 Δx² / (3 ν).
    let dt = 0.3 * dx * dx / (3.0 * nu);
    let half_life = std::f64::consts::LN_2 / (2.0 * nu);
    let m = model(1.0, nu, d, step(half_life, dt, None));
    let (setup, mut flow) = prepare(&m, &[]);
    let grid = *flow.grid();
    let mode = |c: usize| {
        let [x, y, _] = grid.centre(c);
        [-x.cos() * y.sin(), x.sin() * y.cos()]
    };
    let to_lattice = 1.0 / setup.velocity_scale();
    flow.set_equilibrium(|c| {
        let [x, y, _] = grid.centre(c);
        let p = -u0 * u0 / 4.0 * ((2.0 * x).cos() + (2.0 * y).cos());
        let m = mode(c);
        (setup.lattice_density(p), [u0 * m[0] * to_lattice, u0 * m[1] * to_lattice, 0.0])
    });
    let mass0 = flow.mass();
    run_all(&setup, &mut flow);
    let (mut num, mut den) = (0.0, 0.0);
    for c in 0..grid.len() {
        let (_, u) = flow.moments(c).unwrap();
        let m = mode(c);
        num += u[0] * m[0] + u[1] * m[1];
        den += m[0] * m[0] + m[1] * m[1];
    }
    let amplitude = num / den * setup.velocity_scale();
    let t = setup.steps as f64 * setup.time_step;
    let exact = u0 * (-2.0 * nu * t).exp();
    ((amplitude / exact - 1.0).abs(), (flow.mass() - mass0).abs() / mass0)
}

#[test]
fn taylor_green_vortex_decays_at_the_viscous_rate_to_second_order_and_conserves_mass() {
    let runs: Vec<(f64, f64)> = [16, 32, 64].iter().map(|&n| taylor_green(n)).collect();
    let errors: Vec<f64> = runs.iter().map(|r| r.0).collect();
    let p = orders(&errors, 2.0);
    println!(
        "Taylor–Green, 16 → 64 cells: amplitude errors {}, orders {p:.3?}; mass drift {}",
        sci(&errors),
        sci(&runs.iter().map(|r| r.1).collect::<Vec<_>>())
    );
    assert!(errors[2] < 2e-3, "{errors:?}");
    for o in p {
        assert!(o > 1.8, "second order: {o}");
    }
    for (_, drift) in runs {
        assert!(drift < 1e-13, "mass is conserved to round-off: {drift}");
    }
}

/// Poiseuille flow in a pipe of radius 1 along x (a tube obstacle, staircase wall), driven by a
/// body force; `k` cells per radius. Returns the relative L2 error of the velocity over the pipe's
/// cross-section and the relative error of the flow rate.
fn pipe(k: usize) -> (f64, f64) {
    let (r, nu, umax) = (1.0, 1.0 / 6.0, 0.1);
    let dx = r / k as f64;
    let half = r + 2.0 * dx;
    let mut d = domain([0.0, -half, -half], [dx, half, half], dx);
    d.faces.x_min = PERIODIC;
    d.faces.x_max = PERIODIC;
    let a = 4.0 * nu * umax / (r * r);
    d.acceleration = [a, 0.0, 0.0];
    d.obstacles = vec!["Tube".into()];
    let tube = obstacle("Tube", tube(-1.0, dx + 1.0, [0.0, 0.0], r, 3.0 * half, 512), &["inner", "outer", "start", "end"]);
    let m = model(1.0, nu, d, step(5.0 * r * r / nu, dx * dx, None));
    let (setup, mut flow) = prepare(&m, std::slice::from_ref(&tube));
    run_all(&setup, &mut flow);
    let grid = *flow.grid();
    let (mut e2, mut u2, mut q) = (0.0, 0.0, 0.0);
    for c in 0..grid.len() {
        let [_, y, z] = grid.centre(c);
        let rr = y * y + z * z;
        let exact = if rr < r * r { a / (4.0 * nu) * (r * r - rr) } else { 0.0 };
        let u = flow.moments(c).map_or(0.0, |(_, u)| u[0] * setup.velocity_scale());
        e2 += (u - exact) * (u - exact);
        u2 += exact * exact;
        q += u * dx * dx;
    }
    let q_exact = std::f64::consts::PI * a * r.powi(4) / (8.0 * nu);
    // Momentum balance: the wall takes the whole driving force.
    let wall: f64 = flow.groups().iter().zip(flow.forces()).filter(|(g, _)| g.body.is_some()).map(|(_, f)| f[0]).sum::<f64>() * setup.force_scale();
    let drive = a * flow.fluid_cells() as f64 * dx.powi(3);
    assert!((wall - drive).abs() < 1e-6 * drive, "{wall} vs {drive}");
    ((e2 / u2).sqrt(), (q / q_exact - 1.0).abs())
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn pipe_poiseuille_on_a_staircase_wall_converges() {
    let runs: Vec<(f64, f64)> = [4, 8, 16].iter().map(|&k| pipe(k)).collect();
    let l2: Vec<f64> = runs.iter().map(|r| r.0).collect();
    let flow: Vec<f64> = runs.iter().map(|r| r.1).collect();
    println!(
        "Poiseuille pipe, 4 → 16 cells per radius: L2 errors {} (orders {:.2?}), flow-rate errors {} (orders {:.2?})",
        sci(&l2),
        orders(&l2, 2.0),
        sci(&flow),
        orders(&flow, 2.0)
    );
    assert!(l2[2] < l2[0] && l2[2] < 0.05, "{l2:?}");
}

/// The relaxation times of the mean flow a sphere array run lasts.
const SETTLE: f64 = 12.0;

/// One periodic Stokes sphere run: a sphere of radius `r` cells in a periodic box of `l` cells,
/// the fluid driven by a small body force.
#[derive(Clone, Copy)]
struct SphereCase {
    r: f64,
    l: usize,
    /// How far the sphere moves from the box centre, in cells. The cells have their centres at
    /// half-integer positions, so a shift of 0 puts the sphere's centre on a cell corner and a
    /// shift of (½, ½, ½) puts it on a cell centre. The box is periodic, so a shift moves the
    /// sphere against the grid and nothing else.
    shift: [f64; 3],
    /// The icosahedron subdivisions of the sphere's surface.
    levels: u32,
    /// Halfway bounce-back or linear interpolation to the exact sphere.
    walls: WallTreatment,
    /// The kinematic viscosity in lattice units (τ = 3ν + ½).
    nu: f64,
    /// The TRT magic parameter Λ (`None`: the solver's 3/16).
    magic: Option<f64>,
    /// The body acceleration in lattice units; the Reynolds number grows with a L³ / ν².
    a: f64,
}

impl SphereCase {
    /// The sphere at 3/16 of the box side, so the solid fraction is 0.0276 at every radius, on a
    /// cell corner, with τ = 3 and a body force that keeps the Reynolds number at about 3e-4.
    /// `r` is a multiple of 3, so the box side 16 R / 3 is a whole number of cells.
    fn new(r: usize) -> Self {
        assert_eq!(r % 3, 0, "R = {r}: the box side 16 R / 3 must be whole cells");
        Self {
            r: r as f64,
            l: 16 * r / 3,
            shift: [0.0; 3],
            levels: 5,
            walls: WallTreatment::Halfway,
            nu: 5.0 / 6.0,
            magic: None,
            a: 1e-6 * (3.0 / r as f64).powi(3),
        }
    }

    /// `SETTLE` relaxation times ρ V / (6 π μ R K) of the mean flow, which starts at rest: the
    /// error left in a steady state is about e^-SETTLE, far below the errors the study measures.
    fn steps(&self) -> u64 {
        let cells = (self.l * self.l * self.l) as f64;
        let c = 4.0 / 3.0 * std::f64::consts::PI * self.r.powi(3) / cells;
        (SETTLE * cells / (6.0 * std::f64::consts::PI * self.nu * self.r * hasimoto(c))).ceil() as u64
    }
}

/// What one periodic Stokes sphere run measured.
struct SphereRun {
    /// The drag coefficient K = F / (6 π μ R U) of the sphere, from the momentum exchange.
    k: f64,
    /// The solid fraction of the sphere as designed, 4π R³ / (3 L³): the one Hasimoto's K is for.
    c: f64,
    /// The solid fraction of the voxelised sphere: the cells that are not fluid, over all cells.
    c_voxel: f64,
    /// The Reynolds number 2 R U / ν of the mean velocity U.
    re: f64,
    /// The largest speed of any cell over the lattice speed of sound.
    mach: f64,
    /// The relative change of the total mass.
    mass_drift: f64,
}

/// A sphere of radius `r` cells at a cell corner in a periodic box of `l` cells, the fluid driven
/// by a small body force (Re ≪ 1), τ = 3; returns the measured K over Hasimoto's, and the relative
/// mass drift.
fn sphere_drag(r: f64, l: usize, steps: u64) -> (f64, f64) {
    // τ = 3: with Λ = 3/16 the steady solution does not depend on τ, and a high viscosity
    // reaches it sooner.
    let case = SphereCase { r, l, shift: [0.0; 3], levels: 4, walls: WallTreatment::Halfway, nu: 5.0 / 6.0, magic: None, a: 1e-6 };
    let run = sphere_drag_run(&case, steps);
    (run.k / hasimoto(run.c), run.mass_drift)
}

/// Runs `case` for `steps` steps and measures its drag.
fn sphere_drag_run(case: &SphereCase, steps: u64) -> SphereRun {
    let SphereCase { r, l, shift, levels, walls, nu, magic, a } = *case;
    let side = l as f64;
    let mut d = domain([0.0; 3], [side; 3], 1.0);
    for f in fieldcraft_model::BoxFace::ALL {
        *d.faces.get_mut(f) = PERIODIC;
    }
    d.acceleration = [a, 0.0, 0.0];
    d.obstacles = vec!["Ball".into()];
    let centre = [side / 2.0 + shift[0], side / 2.0 + shift[1], side / 2.0 + shift[2]];
    let mut ball = obstacle("Ball", sphere(centre, r, levels), &["skin"]);
    if walls == WallTreatment::Interpolated {
        ball.exact = vec![Some(AnalyticSurface::Sphere { center: centre, radius: r })];
    }
    let m = model(
        1.0,
        nu,
        d,
        fieldcraft_model::Procedure::Fluid {
            domain: "Flow".into(),
            end_time: None,
            steps: Some(steps),
            time_step: Some(1.0),
            frames: 1,
            magic,
            sigma: None,
            collision: None,
            turbulence: None,
            steady: None,
            walls,
            inlet_ramp: None,
            trace_bulk_one: false,
        },
    );
    let (setup, mut flow) = prepare(&m, std::slice::from_ref(&ball));
    if walls == WallTreatment::Interpolated {
        let links = flow.wall_links().unwrap();
        // The sphere has an exact surface and enough space on every side for the second fluid cell.
        assert!(links.interpolated > 0 && links.halfway() == 0, "R = {r}, shift {shift:?}: {links:?}");
        println!("{} interpolated links, {} halfway fallbacks", links.interpolated, links.halfway());
    }
    let mass0 = flow.mass();
    run_all(&setup, &mut flow);
    let cells = (l * l * l) as f64;
    let mut sum = 0.0;
    let mut max_sq = 0.0_f64;
    for (_, u) in (0..l * l * l).filter_map(|c| flow.moments(c)) {
        sum += u[0];
        max_sq = max_sq.max(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
    }
    let u = sum / cells;
    let u_max = max_sq.sqrt();
    let skin = flow.groups().iter().position(|g| g.name == "skin").unwrap();
    let force = flow.forces()[skin][0];
    let fluid = flow.fluid_cells() as f64;
    // At steady state the wall takes the force on the fluid's mass. Interpolation can move that mass.
    let mass = flow.mass();
    let drive = a * mass;
    let imbalance = (force - drive).abs() / drive;
    assert!(imbalance < 1e-3, "{force} vs {drive} at R = {r}, shift {shift:?}");
    let k = sphere_array_drag(force, cells, mass, nu, r, u);
    let c = 4.0 / 3.0 * std::f64::consts::PI * r.powi(3) / cells;
    let re = u * 2.0 * r / nu;
    println!("sphere array, R = {r}, L = {l}: {fluid} fluid cells, force imbalance {imbalance:.3e}, K = {k:.9}, Hasimoto {:.9}", hasimoto(c));
    assert!(re < 0.1);
    SphereRun { k, c, c_voxel: 1.0 - fluid / cells, re, mach: u_max * 3f64.sqrt(), mass_drift: (mass - mass0).abs() / mass0 }
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn stokes_drag_of_a_sphere_array_matches_hasimoto() {
    let coarse = sphere_drag(3.0, 16, 1500);
    let fine = sphere_drag(6.0, 32, 3000);
    println!("sphere drag over Hasimoto: R = 3: {:.4}, R = 6: {:.4}", coarse.0, fine.0);
    assert!((fine.0 - 1.0).abs() < (coarse.0 - 1.0).abs(), "refining approaches the analytic drag");
    assert!((fine.0 - 1.0).abs() < 0.05, "{}", fine.0);
    // Round-off: each step's rounding moves the sum by a few ulps at most.
    assert!(coarse.1 < 1500.0 * 1e-14 && fine.1 < 3000.0 * 1e-14, "mass is conserved to round-off with bounce-back walls: {} {}", coarse.1, fine.1);
}

/// `n` offsets in [0, 1)³ from a fixed xorshift sequence, so every run moves the sphere to the
/// same places.
fn grid_phases(n: usize) -> Vec<[f64; 3]> {
    let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..n).map(|_| [next(), next(), next()]).collect()
}

/// Where the sphere sits on the grid: on a cell corner, on a cell centre, then the first `random`
/// offsets of `grid_phases`.
fn sphere_positions(random: usize) -> Vec<[f64; 3]> {
    let mut positions = vec![[0.0; 3], [0.5; 3]];
    positions.extend(grid_phases(random));
    positions
}

/// Halfway walls conserve mass to round-off. For interpolation report the drift instead:
/// the reflected populations do not sum to the outgoing ones (Bouzidi et al. 2001).
fn sphere_case(case: &SphereCase) -> SphereRun {
    let run = sphere_drag_run(case, case.steps());
    let s = case.shift;
    println!(
        "R = {:>2}, L = {}, shift ({:.3}, {:.3}, {:.3}), levels {}, ν = {:.4}, Λ = {:?}: K = {:.9}, {:+.3} % of Hasimoto's ({:+.3} % against the voxelised solid fraction), Re = {:.3e}, Ma = {:.3e}, mass drift {:.3e}",
        case.r,
        case.l,
        s[0],
        s[1],
        s[2],
        case.levels,
        case.nu,
        case.magic,
        run.k,
        100.0 * (run.k / hasimoto(run.c) - 1.0),
        100.0 * (run.k / hasimoto(run.c_voxel) - 1.0),
        run.re,
        run.mach,
        run.mass_drift
    );
    if case.walls == WallTreatment::Halfway {
        assert!(run.mass_drift < 1e-9, "mass drift {}", run.mass_drift);
    }
    run
}

/// The periodic Stokes sphere array (halfway walls, τ = 3, Λ = 3/16, c = 0.0276) at R = 3 to 15
/// cells and eight positions on the grid: prints K's error per position, the mean, its standard
/// error, the range and the observed order of the mean error; asserts the runs are Stokes flow and
/// the range over the positions falls at least as 1/R, the order of the halfway wall, whose
/// position is within half a cell of the surface (Ladd 1994).
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn stokes_drag_of_a_sphere_array_over_radii_and_grid_phase() {
    sphere_phase_study(&[3, 6, 9, 12, 15], WallTreatment::Halfway);
}

/// Reflecting in y and translating by one cell maps the periodic lattice onto itself and
/// leaves the force along x unchanged. Neither sphere has a cell centre on its surface.
#[test]
fn reflecting_a_shifted_sphere_preserves_the_interpolated_drag() {
    let drag = |y| sphere_case(&SphereCase { shift: [0.25, y, 0.375], walls: WallTreatment::Interpolated, ..SphereCase::new(3) }).k;
    let (a, b) = (drag(0.125), drag(0.875));
    assert!((a / b - 1.0).abs() < 1e-9, "reflected sphere: K = {a} vs {b}");
}

/// The same eight positions and τ as the halfway series, with link distances to the exact sphere.
/// Linear interpolation depends on τ: this isolates the wall change at τ = 3, not the τ = 1
/// study in `interpolated.rs`. Report the order; a finite set of phases cannot establish it.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn stokes_drag_of_a_sphere_array_over_grid_phase_with_interpolated_walls() {
    sphere_phase_study(&[3, 6, 9, 12], WallTreatment::Interpolated);
}

fn sphere_phase_study(radii: &[usize], walls: WallTreatment) {
    let positions = sphere_positions(6);
    let n = positions.len() as f64;
    // (R, errors per position, mean, standard error of the mean, range)
    let mut rows = vec![];
    for &r in radii {
        let errors: Vec<f64> = positions
            .iter()
            .map(|&shift| {
                let run = sphere_case(&SphereCase { shift, walls, ..SphereCase::new(r) });
                assert!(run.re < 1e-3 && run.mach < 1e-3, "Stokes flow: Re {}, Ma {}", run.re, run.mach);
                run.k / hasimoto(run.c) - 1.0
            })
            .collect();
        let mean = errors.iter().sum::<f64>() / n;
        let se = (errors.iter().map(|e| (e - mean) * (e - mean)).sum::<f64>() / (n - 1.0) / n).sqrt();
        let range = errors.iter().fold(f64::MIN, |a, &e| a.max(e)) - errors.iter().fold(f64::MAX, |a, &e| a.min(e));
        rows.push((r as f64, errors, mean, se, range));
    }
    println!("| R | corner | centre | mean of {n} | standard error | range |\n|---|---|---|---|---|---|");
    for (r, errors, mean, se, range) in &rows {
        println!(
            "| {r} | {:+.2} % | {:+.2} % | {:+.2} % | {:.2} points | {:.2} points |",
            100.0 * errors[0],
            100.0 * errors[1],
            100.0 * mean,
            100.0 * se,
            100.0 * range
        );
    }
    let pair_orders: Vec<f64> = rows.windows(2).map(|w| orders(&[w[0].2.abs(), w[1].2.abs()], w[1].0 / w[0].0)[0]).collect();
    let radii: Vec<f64> = rows.iter().map(|row| row.0).collect();
    let means: Vec<f64> = rows.iter().map(|row| row.2).collect();
    println!(
        "{}: observed order of the mean error between successive R: {pair_orders:.2?}; fitted over R = {} to {}: {:.2}",
        walls.name(),
        radii[0],
        radii.last().unwrap(),
        fitted_order(&radii, &means)
    );
    if walls == WallTreatment::Halfway {
        let (r0, range0) = (rows[0].0, rows[0].4);
        for (r, _, _, _, range) in &rows[1..] {
            assert!(range * r <= range0 * r0, "range {range} at R = {r} against {range0} at R = {r0}");
        }
    }
}

/// One factor at a time at R = 9 on a cell corner, a cell centre and one pseudo-random position:
/// τ = 1 and 2 against 3, a fixed body force (Re 27 times higher), 6 surface subdivisions against 5,
/// and Λ = 1/4 and 1/12 against 3/16. Asserts that τ leaves K unchanged at a fixed Λ (Ginzburg &
/// d'Humières 2003), to the transient the run leaves; the other factors are reported.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn stokes_drag_of_a_sphere_array_one_factor_at_a_time() {
    const R: usize = 9;
    let base = SphereCase::new(R);
    for shift in sphere_positions(1) {
        let case = SphereCase { shift, ..base };
        let k = sphere_case(&case).k;
        let relative = |other: SphereCase| sphere_case(&other).k / k - 1.0;
        // The force scales with ν so the mean velocity, Re and every lattice field stay the same.
        let tau: Vec<f64> = [1.0 / 6.0, 0.5].iter().map(|&nu| relative(SphereCase { nu, a: case.a * nu / case.nu, ..case })).collect();
        let fixed_force = relative(SphereCase { a: 1e-6, ..case });
        let finer_surface = relative(SphereCase { levels: case.levels + 1, ..case });
        let magic: Vec<f64> = [0.25, 1.0 / 12.0].iter().map(|&m| relative(SphereCase { magic: Some(m), ..case })).collect();
        println!(
            "shift {shift:.3?}: K moves by τ = 1, 2: {}; fixed force: {fixed_force:.1e}; 6 subdivisions: {finer_surface:.1e}; Λ = 1/4, 1/12: {}",
            sci(&tau),
            sci(&magic)
        );
        // Each run stops SETTLE relaxation times after starting at rest, so each K carries a
        // transient of about e^-SETTLE and two of them differ by at most twice that.
        let transient = 2.0 * (-SETTLE).exp();
        assert!(tau.iter().all(|d| d.abs() < transient), "τ moves K by {tau:?}, transient {transient:.1e}");
    }
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn channel_with_a_parabolic_inlet_and_a_pressure_outlet_develops_poiseuille_flow() {
    // Plates 1 apart, 6 long; inlet peak 0.1; outlet at gauge pressure 0.
    let (h, l, nu, umax, n) = (1.0, 3.0, 0.05, 0.1, 16);
    let dx = h / n as f64;
    let mut d = domain([0.0; 3], [l, h, dx], dx);
    d.faces.x_min = FaceCondition::Velocity { velocity: [umax, 0.0, 0.0], profile: Profile::Parabolic };
    d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None };
    d.faces.z_min = PERIODIC;
    d.faces.z_max = PERIODIC;
    // τ = 0.6. The pressure drop changes the density along the channel by Δp / (ρ c_s²) in lattice
    // units (the weakly compressible error), here 0.07%; the automatic time step would give 1.6%.
    let dt = 0.1 / 3.0 * dx * dx / nu;
    let procedure = fieldcraft_model::Procedure::Fluid {
        domain: "Flow".into(),
        end_time: Some(4.0 * h * h / nu),
        steps: None,
        time_step: Some(dt),
        frames: 4,
        magic: None,
        sigma: None,
        collision: None,
        turbulence: None,
        steady: None,
        walls: Default::default(),
        inlet_ramp: None,
        trace_bulk_one: false,
    };
    let m = model(1.0, nu, d, procedure);
    let r = solve_fluid(&m, Some("Run"), &[], &Limits::default()).unwrap();
    println!("inlet/outlet channel: {:?}", r.stats);
    assert_eq!(r.frames.len(), 5);
    assert!((r.stats.tau_plus - 0.6).abs() < 1e-12, "{:?}", r.stats);
    let last = r.frames.last().unwrap();
    // The profile at mid-length, against the parabola with the inlet's peak.
    let i = r.grid.cells[0] / 2;
    let mut err: f64 = 0.0;
    for j in 0..n {
        let y = (j as f64 + 0.5) * dx;
        let exact = 4.0 * umax * y * (h - y) / (h * h);
        let c = r.grid.index([i, j, 0]);
        err = err.max((f64::from(last.velocity[c][0]) - exact).abs() / umax);
    }
    // The pressure gradient of plane Poiseuille flow, −12 μ Ū / H² with Ū = 2/3 of the peak.
    let p = |i: usize| f64::from(last.pressure[r.grid.index([i, n / 2, 0])]);
    let (i0, i1) = (r.grid.cells[0] / 4, 3 * r.grid.cells[0] / 4);
    let gradient = (p(i1) - p(i0)) / ((i1 - i0) as f64 * dx);
    let expected = -12.0 * nu * (2.0 / 3.0 * umax) / (h * h);
    println!("inlet/outlet channel: profile error {err:.2e}, pressure gradient {gradient:.5} vs {expected:.5}");
    assert!(err < 5e-3, "{err}");
    assert!((gradient / expected - 1.0).abs() < 0.01, "{gradient} vs {expected}");
    // The walls take the pressure drop: their drag balances it.
    let wall: f64 = r.forces.iter().filter(|f| f.name == "y_min" || f.name == "y_max").map(|f| f.force.last().unwrap()[0]).sum();
    assert!(wall > 0.0);
}

/// Plane Poiseuille flow driven by the pressures alone: Zou–He pressure faces at both ends
/// (Δp = 12 μ Ū L / H²), plates 1 apart, 3 long, 16 cells across. The profile is the parabola
/// within 3 % and each end holds its pressure: a guard for any later change of the open
/// boundaries (an anti-bounce-back outlet tried in #598 doubled the error and shifted both ends).
#[test]
fn pressure_driven_poiseuille_holds_its_end_pressures() {
    let (h, l, nu, umax, n) = (1.0, 3.0, 0.05, 0.1, 16);
    let dx = h / n as f64;
    let dp = 12.0 * nu * (2.0 / 3.0 * umax) * l / (h * h);
    let mut d = domain([0.0; 3], [l, h, dx], dx);
    d.faces.x_min = FaceCondition::Pressure { pressure: dp, outflow: Outflow::Uniform, sigma: None };
    d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None };
    d.faces.z_min = PERIODIC;
    d.faces.z_max = PERIODIC;
    let dt = 0.1 / 3.0 * dx * dx / nu;
    let procedure = fieldcraft_model::Procedure::Fluid {
        domain: "Flow".into(),
        end_time: Some(4.0 * h * h / nu),
        steps: None,
        time_step: Some(dt),
        frames: 1,
        magic: None,
        sigma: None,
        steady: None,
        walls: Default::default(),
        inlet_ramp: None,
        trace_bulk_one: false,
        collision: None,
        turbulence: None,
    };
    let r = solve_fluid(&model(1.0, nu, d, procedure), Some("Run"), &[], &Limits::default()).unwrap();
    let last = r.frames.last().unwrap();
    let nx = r.grid.cells[0];
    let mut err: f64 = 0.0;
    for j in 0..n {
        let y = (j as f64 + 0.5) * dx;
        let exact = 4.0 * umax * y * (h - y) / (h * h);
        err = err.max((f64::from(last.velocity[r.grid.index([nx / 2, j, 0])][0]) - exact).abs() / umax);
    }
    let p = |i: usize| f64::from(last.pressure[r.grid.index([i, n / 2, 0])]);
    println!("pressure-driven Poiseuille: profile error {err:.3e}, end pressures {:.5} / {:.5} of {dp:.5} / 0", p(0), p(nx - 1));
    assert!(err < 0.03, "{err}");
    assert!((p(0) / dp - 1.0).abs() < 1e-3 && (p(nx - 1) / dp).abs() < 1e-3, "{} {}", p(0), p(nx - 1));
    // The derived face measurement uses every fluid cell, not a centreline probe.
    let ports = r.ports(r.frames.len() - 1).unwrap();
    let measured = ports[0].mean.unwrap().pressure - ports[1].mean.unwrap().pressure;
    println!("area-mean pressure drop {measured:.8} vs Poiseuille {dp:.8}");
    assert!((measured / dp - 1.0).abs() < 1e-3);
}

/// Schäfer–Turek's channel at Re = 100, cut 1 diameter behind the cylinder (l = 0.3): the
/// shedding wake reaches the pressure outlet with reversed flow in some of its cells, and the run
/// stays stable and conserves mass (an anti-bounce-back outlet tried in #598 diverged here).
#[test]
fn a_short_channel_at_re_100_survives_backflow_at_the_outlet() {
    let (h, l, d, um, nu, dx) = (0.41, 0.3, 0.1, 1.5, 1e-3, 0.01);
    let mut dom = domain([0.0; 3], [l, h, dx], dx);
    dom.faces.x_min = FaceCondition::Velocity { velocity: [um, 0.0, 0.0], profile: Profile::Parabolic };
    dom.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None };
    dom.faces.z_min = PERIODIC;
    dom.faces.z_max = PERIODIC;
    dom.obstacles = vec!["Cylinder".into()];
    let cyl = obstacle("Cylinder", cylinder([0.2, 0.2], d / 2.0, -0.1, 0.1, 256), &["side", "bottom", "top"]);
    let procedure = fieldcraft_model::Procedure::Fluid {
        domain: "Flow".into(),
        end_time: Some(4.0),
        steps: None,
        time_step: Some(0.05 * dx / um),
        frames: 8,
        magic: None,
        sigma: None,
        steady: None,
        walls: Default::default(),
        inlet_ramp: None,
        trace_bulk_one: false,
        collision: None,
        turbulence: None,
    };
    let r = solve_fluid(&model(1.0, nu, dom, procedure), None, std::slice::from_ref(&cyl), &Limits::default()).unwrap();
    let [nx, ny, _] = r.grid.cells;
    let reversed = r.frames.iter().map(|f| (0..ny).filter(|j| f.velocity[r.grid.index([nx - 1, *j, 0])][0] < 0.0).count()).max().unwrap_or(0);
    let (m0, m1) = (r.frames[0].mass, r.frames.last().unwrap().mass);
    println!("Re 100 short channel: up to {reversed} reversed outlet cells, mass change {:.2e}", m1 / m0 - 1.0);
    // The case must actually reverse flow at the outlet, or the test passes vacuously.
    assert!(reversed > 0, "no reversed outlet cells: the wake no longer reaches the outlet");
    assert!((m1 / m0 - 1.0).abs() < 0.01);
}

/// Known limitation (#590): a Zou–He pressure outlet forces its layer to one pressure, so where a
/// wake has not recovered (Schäfer–Turek 2D-1 cut 1.5 diameters behind the cylinder) the last
/// layer departs from the profile of the layers inside it: the speed rises through that one-cell
/// pressure step. The reported extremes leave the open-boundary layers out for this reason. The
/// interior must stay smooth; the outlet layer's departure is printed, not checked.
#[test]
fn a_wake_at_a_pressure_outlet_distorts_only_the_last_layer() {
    let (h, l, d, um, nu, dx) = (0.41, 0.4, 0.1, 0.3, 1e-3, 0.01);
    let mut dom = domain([0.0; 3], [l, h, dx], dx);
    dom.faces.x_min = FaceCondition::Velocity { velocity: [um, 0.0, 0.0], profile: Profile::Parabolic };
    dom.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None };
    dom.faces.z_min = PERIODIC;
    dom.faces.z_max = PERIODIC;
    dom.obstacles = vec!["Cylinder".into()];
    let cyl = obstacle("Cylinder", cylinder([0.2, 0.2], d / 2.0, -0.1, 0.1, 256), &["side", "bottom", "top"]);
    let procedure = fieldcraft_model::Procedure::Fluid {
        domain: "Flow".into(),
        end_time: Some(4.0),
        steps: None,
        time_step: Some(0.025 * dx / um),
        frames: 1,
        magic: None,
        sigma: None,
        steady: None,
        walls: Default::default(),
        inlet_ramp: None,
        trace_bulk_one: false,
        collision: None,
        turbulence: None,
    };
    let r = solve_fluid(&model(1.0, nu, dom, procedure), None, std::slice::from_ref(&cyl), &Limits::default()).unwrap();
    let last = r.frames.last().unwrap();
    let [nx, ny, _] = r.grid.cells;
    let ux = |i: usize, j: usize| f64::from(last.velocity[r.grid.index([i, j, 0])][0]);
    let departure = |i: usize| (0..ny).map(|j| (ux(i, j) - (2.0 * ux(i - 1, j) - ux(i - 2, j))).abs()).fold(0.0, f64::max);
    println!("wake at the outlet: interior departure {:.2e}, outlet layer {:.2e} (of {um})", departure(nx - 2), departure(nx - 1));
    assert!(ux(nx - 1, ny / 2) < 0.5 * um, "the wake reaches the outlet");
    assert!(departure(nx - 2) < 0.03 * um, "{}", departure(nx - 2));
    assert!(r.in_open_layer(r.grid.index([nx - 1, 0, 0])) && !r.in_open_layer(r.grid.index([nx - 2, 0, 0])));
}

/// #650: the memory a run is refused or admitted on is the memory it allocates: the arrays the
/// CPU flow holds once it steps, one frame's fields and the frames, within 1% (measured +0.5%
/// for the channel, +0.2% with heat and buoyancy, −0.1% with a sphere, whose links the
/// estimate cannot know before voxelising). The frames and the fields are exact. A turbulence
/// model with heat adds each cell's eddy viscosity (8 bytes), on the CPU and while a flow is
/// prepared for the GPU; without heat it adds nothing, and with the model off the estimate is
/// what it always was. The hybrid collision and Vreman's model add each cell's velocity (24
/// bytes) on the CPU, as the flow allocates it, and nothing on the host for the GPU.
#[test]
fn the_memory_estimate_matches_what_a_run_allocates() {
    use fieldcraft_lbm::{Backend, Choice, Memory};
    use fieldcraft_model::Procedure;
    let channel = |heat: bool, sphere: bool, turbulence: bool| {
        let mut d = domain([0.0; 3], [3.0, 1.5, 1.5], 0.0625);
        d.faces.x_min = FaceCondition::Velocity { velocity: [0.05, 0.0, 0.0], profile: Profile::Uniform };
        d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Convective, sigma: None };
        let mut obstacles = Vec::new();
        if sphere {
            d.obstacles = vec!["Ball".into()];
            obstacles.push(obstacle("Ball", common::sphere([1.0, 0.75, 0.75], 0.4, 3), &["surface"]));
        }
        let mut procedure = step(0.4, 0.01, None);
        if let (Procedure::Fluid { turbulence: t, .. }, true) = (&mut procedure, turbulence) {
            *t = Some(fieldcraft_model::Turbulence::Smagorinsky { constant: 0.1, prandtl: 0.9, van_driest: None, wall_model: None });
        }
        let m = if heat {
            d.thermal = Some(fieldcraft_model::FluidThermal {
                initial_temperature: kelvin(20.0),
                gravity: [0.0, 0.0, -9.81],
                expansion: Some(1e-3),
                ..Default::default()
            });
            hot_model(1.0, 0.01, 0.01, d, procedure)
        } else {
            model(1.0, 0.01, d, procedure)
        };
        (m, obstacles)
    };
    for (heat, sphere, turbulence) in [(false, false, false), (true, false, false), (false, true, false), (true, false, true), (false, false, true)] {
        let (m, obstacles) = channel(heat, sphere, turbulence);
        let setup = Setup::new(&m, None, &obstacles, &Limits::default()).unwrap();
        let memory = Memory::of(&setup, Choice::Cpu).unwrap();
        // From the model alone (what a form shows) it is the same.
        assert_eq!(Memory::estimate(&m, None, Choice::Cpu).unwrap(), memory);
        let mut flow = fieldcraft_lbm::Flow::new(&setup, &obstacles).unwrap();
        flow.advance(1).unwrap();
        let n = setup.grid.len() as u64;
        // The flow and the result's solid flags.
        let held = flow.heap_bytes() + n;
        let fields = flow.fields().unwrap();
        let readback = (fields.density.capacity() * 8 + fields.velocity.capacity() * 24 + fields.temperature.capacity() * 8) as u64;
        let r = solve_fluid(&m, None, &obstacles, &Limits::default()).unwrap();
        let frames: u64 =
            r.frames.iter().map(|f| (f.velocity.capacity() * 12 + f.pressure.capacity() * 4 + f.temperature.capacity() * 4) as u64).sum();
        assert_eq!((memory.frames, memory.frame_bytes), (r.frames.len() as u64, frames), "heat {heat}");
        assert_eq!(memory.readback, readback, "heat {heat}");
        let diagnostics = r.stats.validity.as_ref().map_or(0, |r| r.samples.capacity() * std::mem::size_of::<fieldcraft_lbm::validity::Sample>());
        let measured = held + readback + frames + diagnostics as u64;
        let over = memory.total() as f64 / measured as f64 - 1.0;
        assert!(memory.state >= held || sphere, "heat {heat}: {} below {held}", memory.state);
        assert!(over.abs() < 0.01, "heat {heat} sphere {sphere}: estimate {} vs {measured} allocated ({over:+.3})", memory.total());
    }
    // The model's own share, on both backends: the eddy viscosities only with heat.
    for heat in [false, true] {
        let (off, _) = channel(heat, false, false);
        let (on, _) = channel(heat, false, true);
        let n = Setup::new(&off, None, &[], &Limits::default()).unwrap().grid.len() as u64;
        let eddy = if heat { 8 * n } else { 0 };
        let [cpu_off, cpu_on, gpu_off, gpu_on] = [(&off, Choice::Cpu), (&on, Choice::Cpu), (&off, Choice::Device), (&on, Choice::Device)]
            .map(|(m, c)| Memory::estimate(m, None, c).unwrap());
        assert_eq!((cpu_on.setup - cpu_off.setup, cpu_on.state - cpu_off.state), (eddy, eddy), "heat {heat}");
        assert_eq!(cpu_on.total() - cpu_off.total(), eddy, "heat {heat}");
        // The GPU backend's flow is prepared on the host and dropped before the steps.
        assert_eq!((gpu_on.setup - gpu_off.setup, gpu_on.state, gpu_on.device), (eddy, gpu_off.state, gpu_off.device), "heat {heat}");
        // Model off, to the byte (the 48 × 24 × 24 channel): state also reserves the
        // maximum 14,448-byte validity sample payload independently of frame count, setup
        // 80 bytes per open row for TRT inlet stencils/scratch and the construction lookup (#820),
        // and the CPU flow's shares of its 28,800 wall links in their groups' forces (691,200 bytes).
        let frozen = if heat { [14_985_216, 14_999_664, 1_658_880, 1_105_920] } else { [10_340_352, 10_354_800, 1_327_104, 884_736] };
        assert_eq!([cpu_off.setup, cpu_off.state, cpu_off.frame_bytes, cpu_off.readback], frozen, "heat {heat}");
    }
    // The hybrid collision and Vreman's model hold each cell's velocity for the finite-difference
    // gradient on the CPU (24 bytes, allocated as the estimate says); on the GPU that is a device
    // buffer smaller than the populations', nothing on the host.
    let with = |collision: fieldcraft_model::Collision, vreman: bool| {
        let mut d = domain([0.0; 3], [3.0, 1.5, 1.5], 0.0625);
        // Periodic x isolates gradient storage from the TRT-only inlet scratch.
        d.faces.x_min = FaceCondition::Periodic {};
        d.faces.x_max = FaceCondition::Periodic {};
        let mut p = fieldcraft_model::Procedure::Fluid {
            domain: "Flow".into(),
            end_time: Some(0.4),
            steps: None,
            time_step: Some(0.01),
            frames: 2,
            magic: None,
            sigma: None,
            collision: Some(collision),
            turbulence: None,
            steady: None,
            walls: Default::default(),
            inlet_ramp: None,
            trace_bulk_one: false,
        };
        if let (fieldcraft_model::Procedure::Fluid { turbulence: t, .. }, true) = (&mut p, vreman) {
            *t = Some(fieldcraft_model::Turbulence::Vreman { constant: 0.18, prandtl: 0.9, wall_model: None });
        }
        model(1.0, 0.01, d, p)
    };
    let n = Setup::new(&with(fieldcraft_model::Collision::Trt, false), None, &[], &Limits::default()).unwrap().grid.len() as u64;
    let heap = |m: &fieldcraft_model::Model| {
        let setup = Setup::new(m, None, &[], &Limits::default()).unwrap();
        let mut flow = fieldcraft_lbm::Flow::new(&setup, &[]).unwrap();
        flow.advance(1).unwrap();
        flow.heap_bytes()
    };
    let trt = with(fieldcraft_model::Collision::Trt, false);
    for m in [with(fieldcraft_model::Collision::Hrr, false), with(fieldcraft_model::Collision::Trt, true)] {
        let [cpu, cpu_trt, gpu, gpu_trt] = [(&m, Choice::Cpu), (&trt, Choice::Cpu), (&m, Choice::Device), (&trt, Choice::Device)]
            .map(|(m, c)| Memory::estimate(m, None, c).unwrap());
        assert_eq!(cpu.state - cpu_trt.state, 24 * n);
        assert_eq!((gpu.setup, gpu.state, gpu.device), (gpu_trt.setup, gpu_trt.state, gpu_trt.device));
        assert_eq!(heap(&m) - heap(&trt), 24 * n);
    }
}

/// #650: the caps refuse with what to change: the frames that fit, the value to raise a cap
/// to and how far this machine allows it, or coarsening when even the machine's bound is
/// exceeded; a raised cap is checked against the bound before anything is allocated.
#[test]
fn caps_refuse_with_what_to_change_and_raised_caps_fit_the_machine() {
    use fieldcraft_lbm::{Choice, Memory};
    let mut d = domain([0.0; 3], [4.0, 1.0, 0.25], 0.25);
    d.faces.x_min = FaceCondition::Velocity { velocity: [0.01, 0.0, 0.0], profile: Profile::Uniform };
    d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None };
    let m = model(1.0, 0.1, d, step(0.1, 0.01, None));
    let machine = Limits { max_memory: 64_000_000_000, ..Limits::default() };
    let setup = Setup::new(&m, None, &[], &machine).unwrap();
    let memory = Memory::of(&setup, Choice::Cpu).unwrap();
    // 16 × 4 × 1 cells, 3 frames of 16 bytes per cell.
    assert_eq!((memory.cells, memory.frames, memory.frame_bytes), (64, 3, 3 * 64 * 16));

    let e = memory.check(&Limits { max_frame_bytes: 2100, ..machine }).unwrap_err().to_string();
    assert!(e.contains("2 frames fit: set the step's `frames` to at most 1, or raise `max_frame_bytes` to 3072 (this machine allows up to"), "{e}");
    let e = memory.check(&Limits { max_frame_bytes: 100, ..machine }).unwrap_err().to_string();
    assert!(e.contains("not even two frames fit: coarsen the spacing"), "{e}");
    // Without a bound (no machine known to the solver), no ceiling is named.
    let e = memory.check(&Limits { max_frame_bytes: 2100, ..Limits::default() }).unwrap_err().to_string();
    assert!(e.ends_with("or raise `max_frame_bytes` to 3072"), "{e}");

    // The cells: raise to what is needed, or coarsen when the machine cannot hold them.
    let e = Setup::new(&m, None, &[], &Limits { max_cells: 10, ..machine }).unwrap_err().to_string();
    assert!(e.contains("coarsen the spacing, or raise `max_cells` to 64 (this machine allows up to"), "{e}");
    let small = Limits { max_memory: 1_000_000_000, ..Limits::default() };
    assert_eq!(small.max_cells_ceiling(), Limits::MAX_CELLS, "never below the default");
    let e = small.check_cells([1000, 1000, 1000]).unwrap_err().to_string();
    assert!(e.ends_with("coarsen the spacing"), "{e}");
    assert!(machine.check_cells([1000, 400, 200]).unwrap_err().to_string().contains("raise `max_cells` to 80000000"));
    assert!(machine.max_cells_ceiling() > 80_000_000);
    let e = Setup::new(&m, None, &[], &Limits { max_cell_updates: 100, ..machine }).unwrap_err().to_string();
    assert!(e.contains("coarsen the spacing or shorten the step, or raise `max_cell_updates` to 640"), "{e}");

    // A raised cap admits the run while it fits the machine's bound, and refuses it, before
    // anything is allocated, once it does not.
    let raised = Limits { max_frame_bytes: Limits::MAX_FRAME_BYTES + 1, ..machine };
    assert!(raised.raised() && memory.check(&raised).is_ok());
    let tight = Limits { max_memory: memory.total() - 1, ..raised };
    let e = memory.check(&tight).unwrap_err().to_string();
    assert!(e.contains("above this machine's bound") && e.contains("frames fit: set the step's `frames` to at most"), "{e}");
    let e = solve_fluid(&m, None, &[], &tight).unwrap_err().to_string();
    assert!(e.contains("above this machine's bound"), "{e}");
    // Within the default caps the bound does not apply: such runs solve as they always have.
    assert!(memory.check(&Limits { max_memory: 1, ..Limits::default() }).is_ok());
}

#[test]
fn stability_limits_are_enforced_with_clear_errors() {
    let channel = |u: f64, dt: f64, nu: f64| {
        let mut d = domain([0.0; 3], [4.0, 1.0, 0.25], 0.25);
        d.faces.x_min = FaceCondition::Velocity { velocity: [u, 0.0, 0.0], profile: Profile::Uniform };
        d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None };
        model(1.0, nu, d, step(10.0 * dt, dt, None))
    };
    let limits = Limits::default();
    // Mach: u Δt / Δx = 0.4 → Ma = 0.69.
    let e = Setup::new(&channel(1.0, 0.1, 1.0), None, &[], &limits).unwrap_err();
    assert!(e.to_string().contains("Mach") && e.to_string().contains("lower the time step"), "{e}");
    // τ: ν Δt / Δx² = 1e-4 → τ = 0.5003.
    let e = Setup::new(&channel(0.01, 0.1, 6.25e-5), None, &[], &limits).unwrap_err();
    assert!(e.to_string().contains("τ") && e.to_string().contains("refine the spacing"), "{e}");
    // Caps.
    let tight = Limits { max_cells: 10, ..limits };
    assert!(matches!(Setup::new(&channel(0.01, 0.01, 0.1), None, &[], &tight), Err(Error::Limit(_))));
    let tight = Limits { max_steps: 5, ..limits };
    assert!(matches!(Setup::new(&channel(0.01, 0.01, 0.1), None, &[], &tight), Err(Error::Limit(_))));
    let tight = Limits { max_cell_updates: 100, ..limits };
    assert!(matches!(Setup::new(&channel(0.01, 0.01, 0.1), None, &[], &tight), Err(Error::Limit(_))));
    let tight = Limits { max_frame_bytes: 100, ..limits };
    assert!(matches!(solve_fluid(&channel(0.01, 0.01, 0.1), None, &[], &tight), Err(Error::Limit(_))));
    // A flow pushed beyond the stable speed stops with an error, never a panic or NaNs.
    let (setup, mut flow) = prepare(&channel(0.01, 0.01, 0.1), &[]);
    flow.set_equilibrium(|_| (1.0, [0.6, 0.0, 0.0]));
    assert!(matches!(flow.step(), Err(Error::Unstable(_))));
    let _ = setup;
    // An obstacle the domain lists but the caller did not prepare.
    let mut m = channel(0.01, 0.01, 0.1);
    let mut d = m.fluid_domain("Flow").unwrap().clone();
    d.obstacles = vec!["Ghost".into()];
    m.replace_fluid_domain("Flow", d).unwrap();
    assert!(matches!(Setup::new(&m, None, &[], &limits), Err(Error::NotFound(_))));
}

#[test]
fn results_are_bit_for_bit_reproducible() {
    let mut d = domain([0.0; 3], [2.0, 1.0, 1.0], 0.125);
    d.faces.x_min = FaceCondition::Velocity { velocity: [0.1, 0.02, 0.0], profile: Profile::Parabolic };
    d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None };
    d.faces.z_max = FaceCondition::Slip {};
    d.obstacles = vec!["Ball".into()];
    let ball = obstacle("Ball", sphere([0.7, 0.5, 0.45], 0.2, 3), &["skin"]);
    let m = model(
        1.0,
        0.01,
        d,
        fieldcraft_model::Procedure::Fluid {
            domain: "Flow".into(),
            end_time: Some(1.0),
            steps: None,
            time_step: None,
            frames: 3,
            magic: None,
            sigma: None,
            collision: None,
            turbulence: None,
            steady: None,
            walls: Default::default(),
            inlet_ramp: None,
            trace_bulk_one: false,
        },
    );
    let a = solve_fluid(&m, None, std::slice::from_ref(&ball), &Limits::default()).unwrap();
    let b = solve_fluid(&m, None, std::slice::from_ref(&ball), &Limits::default()).unwrap();
    assert_eq!(a, b);
    let skin = a.forces.iter().find(|f| f.name == "skin").unwrap();
    assert_eq!(skin.body.as_deref(), Some("Ball"));
    assert!(skin.force.last().unwrap()[0] > 0.0, "the flow drags the ball downstream");
    assert!(a.solid.iter().any(|s| *s));
    let probe = a.probe(3, [1.8, 0.5, 0.5]).unwrap();
    assert!(probe.1[0] > 0.0);
}
