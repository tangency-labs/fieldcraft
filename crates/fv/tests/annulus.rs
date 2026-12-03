//! Annular Couette flow between a rotating inner and a fixed outer cylinder: the torque converges at
//! second order to the closed form (Schlichting & Gersten, Boundary-Layer Theory, 9th ed., §5.2) and
//! the azimuthal profile matches it.

mod common;

use std::f64::consts::PI;

use common::{fluid, max_abs, order};
use fieldcraft_fv::Limits;
use fieldcraft_fv::boundary::{Boundaries, Condition};
use fieldcraft_fv::force::WallForce;
use fieldcraft_fv::mesh::{Mesh, Periodic, Side};
use fieldcraft_fv::step::Solver;
use fieldcraft_mesh::block::{Block, BlockMesh, Curve, block};
use fieldcraft_model::ElementKind;
use libm::{cos, sin};

const R1: f64 = 1.0;
const R2: f64 = 2.0;
const OMEGA: f64 = 1.0;
const DENSITY: f64 = 1.0;
const NU: f64 = 1.0;
const SOUND_SPEED: f64 = 20.0;
/// Run time: the slowest viscous mode decays by exp(-NU (pi / (R2 - R1))^2 T_END), about e^-39.
const T_END: f64 = 4.0;
/// Circumferential divisions per radial division.
const AZIMUTHAL_PER_RADIAL: usize = 8;
const QUARTERS: usize = 4;
const QUARTER_TURN: f64 = PI / 2.0;
/// Patch tags of the inner and outer arcs; 9 tags the radial cuts, which are welded between blocks.
const INNER: u16 = 5;
const OUTER: u16 = 3;
const CUT: u16 = 9;
const Z_LOW: u16 = 0;
const Z_HIGH: u16 = 1;
/// A boundary face's centre lies within this fraction of its radius on its arc.
const RADIUS_TOL: f64 = 0.02;
const MIN_ORDER: f64 = 1.8;
/// Pressure part of the inner moment, relative to its friction part: each wall face is a chord whose
/// normal passes through the axis, so the pressure's moment vanishes to rounding.
const PRESSURE_SHARE_TOL: f64 = 1e-12;

/// Closed-form torque of the fluid on the inner cylinder per unit length (opposes the spin).
fn exact_inner_torque() -> f64 {
    -4.0 * PI * DENSITY * NU * OMEGA * R1 * R1 * R2 * R2 / (R2 * R2 - R1 * R1)
}

/// Closed-form azimuthal velocity u_theta(r) = A r + B / r.
fn exact_profile(r: f64) -> f64 {
    let gap = R2 * R2 - R1 * R1;
    let a = -OMEGA * R1 * R1 / gap;
    let b = OMEGA * R1 * R1 * R2 * R2 / gap;
    a * r + b / r
}

/// One quarter of the annulus, as a hex8 block of `divisions` cells, with z in [0, length].
fn quarter(k: usize, divisions: [usize; 3], length: f64) -> Block {
    let angle = QUARTER_TURN * k as f64;
    let (s, c) = (sin(angle), cos(angle));
    let rot = |p: [f64; 3]| [p[0] * c - p[1] * s, p[0] * s + p[1] * c, p[2]];
    let corners =
        [[R1, 0.0, 0.0], [R2, 0.0, 0.0], [0.0, R2, 0.0], [0.0, R1, 0.0], [R1, 0.0, length], [R2, 0.0, length], [0.0, R2, length], [0.0, R1, length]];
    Block {
        kind: ElementKind::Hex8,
        corners: corners.map(rot),
        divisions,
        bias: [1.0; 3],
        curves: vec![
            ([1, 2], Curve::Arc { center: [0.0; 3] }),
            ([0, 3], Curve::Arc { center: [0.0; 3] }),
            ([5, 6], Curve::Arc { center: [0.0, 0.0, length] }),
            ([4, 7], Curve::Arc { center: [0.0, 0.0, length] }),
        ],
    }
}

/// The annulus of `n_r` radial cells, one cell thick in z and periodic in z. Asserts that the inner
/// and outer arcs carry the patch tags, so the wall conditions land on the right cylinders.
fn annulus_mesh(n_r: usize, length: f64) -> Mesh {
    let per_quarter = AZIMUTHAL_PER_RADIAL * n_r / QUARTERS;
    let meshes: Vec<BlockMesh> = (0..QUARTERS).map(|k| block(&quarter(k, [n_r, per_quarter, 1], length)).expect("annulus block")).collect();
    let patch_of = vec![[Z_LOW, Z_HIGH, CUT, OUTER, CUT, INNER]; QUARTERS];
    let periodic = [Periodic { a: Z_LOW, b: Z_HIGH, shift: [0.0, 0.0, length] }];
    let mesh = Mesh::from_blocks(&meshes, ElementKind::Hex8, &patch_of, &periodic, &Limits::default()).expect("annulus mesh");
    for face in mesh.faces() {
        let Side::Patch(tag) = face.side else { continue };
        let r = face.centre[0].hypot(face.centre[1]);
        if tag == INNER {
            assert!((r - R1).abs() < RADIUS_TOL * R1, "inner face centre at radius {r}");
        } else if tag == OUTER {
            assert!((r - R2).abs() < RADIUS_TOL * R2, "outer face centre at radius {r}");
        }
    }
    mesh
}

/// The steady state of one grid, as owned values.
struct Steady {
    /// Per unit length (N per m): torque and its pressure and friction moments on the inner cylinder.
    torque_inner: f64,
    torque_outer: f64,
    pressure_z: f64,
    friction_z: f64,
    centres: Vec<[f64; 3]>,
    velocities: Vec<[f64; 3]>,
}

/// Runs the annulus of `n_r` radial cells to T_END and reads the wall forces and the velocity field.
fn solve(n_r: usize) -> Steady {
    let length = (R2 - R1) / n_r as f64;
    let mesh = annulus_mesh(n_r, length);
    let fluid = fluid(SOUND_SPEED, NU);
    let bounds = Boundaries::new(&mesh, vec![(INNER, Condition::rotating_wall([0.0, 0.0, OMEGA], [0.0; 3])), (OUTER, Condition::wall([0.0; 3]))])
        .expect("annulus boundaries");
    // Viscous-limited: the convective number Ω r₁ Δt/h is far below it.
    let dt = Solver::viscous_time_step(&mesh, &bounds, &fluid).expect("viscous limit");
    let steps = (T_END / dt).ceil() as usize;
    let mut solver = Solver::new(&mesh, &bounds, fluid, dt, &|_| (DENSITY, [0.0; 3]), &Limits::default()).expect("annulus solver");
    for _ in 0..steps {
        solver.step().expect("annulus step");
    }
    let inner: WallForce = solver.wall_force(&[INNER], [0.0; 3]).expect("inner wall force");
    let outer: WallForce = solver.wall_force(&[OUTER], [0.0; 3]).expect("outer wall force");
    let velocities = (0..mesh.cells()).map(|c| solver.state().velocity(c)).collect();
    Steady {
        torque_inner: inner.total_moment()[2] / length,
        torque_outer: outer.total_moment()[2] / length,
        pressure_z: inner.pressure_moment[2] / length,
        friction_z: inner.friction_moment[2] / length,
        centres: mesh.centres().to_vec(),
        velocities,
    }
}

/// The inner torque's signed error relative to the closed form.
fn torque_error(torque: f64) -> f64 {
    torque / exact_inner_torque() - 1.0
}

/// The largest azimuthal velocity error over the cell centres, relative to the wall speed.
fn profile_error(state: &Steady) -> f64 {
    max_abs(state.centres.iter().zip(&state.velocities).map(|(c, v)| {
        let r = c[0].hypot(c[1]);
        let u_theta = (-c[1] * v[0] + c[0] * v[1]) / r;
        (u_theta - exact_profile(r)) / (OMEGA * R1)
    }))
}

/// The order from consecutive signed errors, which must keep their sign.
fn signed_orders(errors: &[f64], what: &str) -> Vec<f64> {
    assert!(errors.iter().all(|e| e.signum() == errors[0].signum()), "{what}: errors change sign {errors:?}");
    errors.windows(2).map(|w| order(w[0].abs(), w[1].abs())).collect()
}

/// On the coarsest grid the pressure has no moment about the axis, and the inner and outer torques oppose each other.
#[test]
fn annular_couette_pressure_has_no_moment() {
    let s = solve(4);
    eprintln!(
        "annulus n_r=4: torque_inner {}, torque_outer {}, pressure_z {}, friction_z {}",
        s.torque_inner, s.torque_outer, s.pressure_z, s.friction_z
    );
    assert!(s.pressure_z.abs() < PRESSURE_SHARE_TOL * s.friction_z.abs(), "pressure moment {}", s.pressure_z);
    assert!(s.torque_inner * s.torque_outer < 0.0, "torques {} and {}", s.torque_inner, s.torque_outer);
}

/// Over n_r = 4, 8, 16 the inner torque and the steady azimuthal velocity (A r + B / r) converge at second order, and
/// so, from n_r = 8, does the gap between the inner and outer torques: Cartesian momentum conserves linear momentum,
/// not angular momentum on curved cells, so the two torques differ by a discretization error.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn annular_couette_torque_and_profile_three_grids() {
    let runs = [solve(4), solve(8), solve(16)];
    let e: Vec<f64> = runs.iter().map(|s| torque_error(s.torque_inner)).collect();
    let b: Vec<f64> = runs.iter().map(|s| (s.torque_inner + s.torque_outer) / s.torque_inner).collect();
    let w: Vec<f64> = runs.iter().map(profile_error).collect();
    let (pe, pb, pw) = (signed_orders(&e, "torque"), signed_orders(&b, "inner plus outer"), [order(w[0], w[1]), order(w[1], w[2])]);
    eprintln!("annulus n_r=4,8,16: torque errors {e:?} orders {pe:?}; inner plus outer {b:?} orders {pb:?}; profile {w:?} orders {pw:?}");
    for p in pe.iter().chain(&pw) {
        assert!(*p >= MIN_ORDER, "torque orders {pe:?}, profile orders {pw:?}");
    }
    assert!(pb[1] >= MIN_ORDER, "inner plus outer, order 8-16 {}", pb[1]);
}
