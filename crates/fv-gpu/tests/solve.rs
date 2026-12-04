//! The device's line-Chebyshev pressure solve against the f64 operator and the CPU solve (x3 §5 T2).
mod common;

#[path = "../../fv/tests/common/mod.rs"]
mod fv_common;

use std::f64::consts::PI;

use common::cases::walls_and_outflow;
use common::matrix::{apply, diagonal, mass};
use fieldcraft_fv::Limits;
use fieldcraft_fv::boundary::{Boundaries, Condition};
use fieldcraft_fv::mesh::Mesh;
use fieldcraft_fv::pressure::{SolveWork, for_zone};
use fieldcraft_fv_gpu::layout::{Layout, NO_CELL};
use fieldcraft_fv_gpu::native::{Device, Dispatch, Field, Options, Over};
use fieldcraft_fv_gpu::tables::{TAU, Tables};
use fieldcraft_model::ElementKind;
use fv_common::{ALL, Wrap, Z0, Z1, box_mesh};

/// The f32 unit round-off: the device's arithmetic.
const U: f64 = 1.0 / (1u64 << 24) as f64;
/// Roundings of one sweep's residual: three on a coupling term, its rounded coefficient, difference and product; seven
/// adds of eight terms; one subtraction (x3 §5 T2).
const RESIDUAL_ROUNDINGS: f64 = 11.0;
/// Roundings of one sweep's update (x3 §5 T2).
const UPDATE_ROUNDINGS: f64 = 3.0;
/// The CPU reference's own agreement with the exact solution, relative to its largest value.
const REFERENCE_AGREEMENT: f64 = 1.0 / (1u64 << 40) as f64;
/// The speed of sound of every case: M_c = 4 V_c / (c² Δt²).
const SOUND_SPEED: f64 = 2.0;
/// The two time steps of every case.
const STEPS: [f64; 2] = [0.02, 0.08];

/// A mesh with its boundary conditions, named for the printed report.
struct Setup {
    name: &'static str,
    mesh: Mesh,
    boundaries: Boundaries,
}

/// Walls on the given patches and nothing else.
fn walled(mesh: &Mesh, patches: &[u16]) -> Boundaries {
    let conditions: Vec<(u16, Condition)> = patches.iter().map(|&p| (p, Condition::wall([0.0; 3]))).collect();
    Boundaries::new(mesh, conditions).expect("walls")
}

/// The jittered Hex8 and Wedge6 cases of the twin (walls and a pressure outflow), the periodic [3, 3, 1] slab, the thin
/// walled Wrap box of ten layers.
fn setups() -> Vec<Setup> {
    let mut out = Vec::new();
    for kind in [ElementKind::Hex8, ElementKind::Wedge6] {
        let case = walls_and_outflow(kind);
        let boundaries = case.boundaries();
        out.push(Setup { name: case.name, mesh: case.mesh, boundaries });
    }
    let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 0.2], [3, 3, 1], ALL, 0.0);
    let boundaries = Boundaries::new(&mesh, Vec::new()).expect("boundaries");
    out.push(Setup { name: "periodic slab 3x3x1", mesh, boundaries });
    let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 0.05], [4, 4, 10], Wrap { x: true, y: true, z: false }, 0.0);
    let boundaries = walled(&mesh, &[Z0, Z1]);
    out.push(Setup { name: "thin walled box 4x4x10", mesh, boundaries });
    out
}

/// One line of six cells, periodic in x and y with walls at both ends: its self-periodic faces give the gradients
/// their x and y points and add nothing to the pressure matrix, so the line is the whole matrix (ρ = 0, one sweep).
fn line_setup() -> Setup {
    let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 6.0], [1, 1, 6], Wrap { x: true, y: true, z: false }, 0.0);
    let boundaries = walled(&mesh, &[Z0, Z1]);
    Setup { name: "one line 1x1x6", mesh, boundaries }
}

/// A fixed-seed stream of values in [−1, 1), rounded to f32 as the device holds them.
fn random_rhs(count: usize) -> Vec<f64> {
    let mut s: u64 = 7;
    (0..count)
        .map(|_| {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let v = ((s >> 40) as f32) / (1u32 << 23) as f32 - 1.0;
            f64::from(v)
        })
        .collect()
}

/// sin(2πx) cos(2πy) at the cell centres, rounded to f32.
fn smooth_rhs(mesh: &Mesh) -> Vec<f64> {
    mesh.centres().iter().map(|x| f64::from(((2.0 * PI * x[0]).sin() * (2.0 * PI * x[1]).cos()) as f32)).collect()
}

/// The two right sides of every case: a random one and a smooth one.
fn right_sides(mesh: &Mesh) -> [(&'static str, Vec<f64>); 2] {
    [("random", random_rhs(mesh.cells())), ("smooth", smooth_rhs(mesh))]
}

fn tables_for(s: &Setup, dt: f64) -> Tables {
    Tables::new(&s.mesh, &s.boundaries, fv_common::fluid(SOUND_SPEED, 0.0), dt, &Limits::default()).expect("tables")
}

/// Device solve of A x = b (b per cell): the sweeps of the tables, the result read back per cell.
fn solve(device: &Device, tables: &Tables, b: &[f64]) -> Vec<f64> {
    let slots = tables.layout.cell_of_slot();
    let rhs: Vec<f32> = slots.iter().map(|&c| if c == NO_CELL { 0.0 } else { b[c as usize] as f32 }).collect();
    device.write(Field::Rhs, &rhs).expect("write the right side");
    let sweeps: Vec<Dispatch> = (0..tables.iterations).map(|i| Dispatch { kernel: "sweep", bind: i, over: Over::Chunks }).collect();
    device.run(&sweeps).expect("run the sweeps");
    let x = device.read(Field::Xa).expect("read the solution");
    let mut out = vec![0.0; tables.cells];
    for (&c, &v) in slots.iter().zip(&x) {
        if c != NO_CELL {
            out[c as usize] = f64::from(v);
        }
    }
    out
}

/// The CPU line solve at τ = u² (the reference) and the bound of its agreement with the exact solution, for the
/// device's solution `x`: max_c |r_c| / M_c with r = b − A x, plus REFERENCE_AGREEMENT × max |x_ref|.
fn reference(s: &Setup, dt: f64, b: &[f64], x: &[f64]) -> (Vec<f64>, f64) {
    let limits = Limits::default();
    let (_, cpu) = for_zone(&s.mesh, &s.boundaries, SOUND_SPEED, dt, f64::EPSILON / 2.0, &limits).expect("zone");
    let mut work = SolveWork::new(&cpu);
    let mut x_ref = vec![0.0; s.mesh.cells()];
    cpu.solve(b, &mut x_ref, &mut work).expect("reference solve");
    let m = mass(&s.mesh, SOUND_SPEED, dt);
    let ax = apply(&s.mesh, &s.boundaries, &m, x);
    let residual = (0..b.len()).map(|c| (b[c] - ax[c]).abs() / m[c]).fold(0.0, f64::max);
    let largest = x_ref.iter().fold(0.0, |a: f64, v| a.max(v.abs()));
    (x_ref, residual + REFERENCE_AGREEMENT * largest)
}

/// The residual is at rounding level: ‖r‖_{D⁻¹} ≤ u ‖b‖_{M⁻¹} + (11 + 3) u (√κ + 1)/2 ‖x̂‖_D (x3 §5 T2).
#[test]
fn the_residual_is_at_rounding_level() {
    for s in setups().iter() {
        for dt in STEPS {
            let tables = tables_for(s, dt);
            let Some(device) = common::open(&tables, Options::default()) else { return };
            let m = mass(&s.mesh, SOUND_SPEED, dt);
            let d = diagonal(&s.mesh, &s.boundaries, &m);
            let rho = tables.rho;
            let kappa = (1.0 + rho) / (1.0 - rho);
            for (side, b) in right_sides(&s.mesh) {
                let x = solve(&device, &tables, &b);
                let ax = apply(&s.mesh, &s.boundaries, &m, &x);
                let residual = (0..b.len()).map(|c| (b[c] - ax[c]).powi(2) / d[c]).sum::<f64>().sqrt();
                let b_norm = (0..b.len()).map(|c| b[c].powi(2) / m[c]).sum::<f64>().sqrt();
                let x_norm = (0..b.len()).map(|c| d[c] * x[c].powi(2)).sum::<f64>().sqrt();
                let bound = U * b_norm + (RESIDUAL_ROUNDINGS + UPDATE_ROUNDINGS) * U * (kappa.sqrt() + 1.0) / 2.0 * x_norm;
                println!(
                    "{} {side} dt {dt}: rho {rho:.4} k {} residual {residual:.3e} bound {bound:.3e} ratio {:.3}",
                    s.name,
                    tables.iterations,
                    residual / bound
                );
                assert!(residual <= bound, "{} {side} dt {dt}: residual {residual:e} above the bound {bound:e}", s.name);
            }
        }
    }
}

/// The device solution is the CPU reference within the reference's residual (Varah 1975: M⁻¹A is diagonally dominant
/// by rows with excess 1).
#[test]
fn the_solution_is_the_reference_within_its_residual() {
    for s in setups().iter() {
        for dt in STEPS {
            let tables = tables_for(s, dt);
            let Some(device) = common::open(&tables, Options::default()) else { return };
            for (side, b) in right_sides(&s.mesh) {
                let x = solve(&device, &tables, &b);
                let (x_ref, bound) = reference(s, dt, &b, &x);
                let error = x.iter().zip(&x_ref).map(|(a, r)| (a - r).abs()).fold(0.0, f64::max);
                println!("{} {side} dt {dt}: error {error:.3e} bound {bound:.3e} ratio {:.3}", s.name, error / bound);
                assert!(error <= bound, "{} {side} dt {dt}: error {error:e} above the bound {bound:e}", s.name);
            }
        }
    }
}

/// About twice the sweeps change the solution by at most twice the reference bound.
#[test]
fn more_sweeps_change_nothing() {
    for s in setups().iter() {
        for dt in STEPS {
            let tables = tables_for(s, dt);
            let Some(device) = common::open(&tables, Options::default()) else { return };
            // The lines do not depend on τ: the tables of the same layout with the solve at τ².
            let (lines, more) = for_zone(&s.mesh, &s.boundaries, SOUND_SPEED, dt, TAU * TAU, &Limits::default()).expect("zone");
            let layout = Layout::new(&s.mesh, &lines).expect("layout");
            let more_tables = Tables::with_layout(&s.mesh, &s.boundaries, fv_common::fluid(SOUND_SPEED, 0.0), dt, &Limits::default(), &more, layout)
                .expect("tables with more sweeps");
            let Some(more_device) = common::open(&more_tables, Options::default()) else { return };
            for (side, b) in right_sides(&s.mesh) {
                let x = solve(&device, &tables, &b);
                let x_more = solve(&more_device, &more_tables, &b);
                let (_, bound) = reference(s, dt, &b, &x);
                let change = x.iter().zip(&x_more).map(|(a, r)| (a - r).abs()).fold(0.0, f64::max);
                println!(
                    "{} {side} dt {dt}: k {} -> {}, change {change:.3e} bound {:.3e} ratio {:.3}",
                    s.name,
                    tables.iterations,
                    more_tables.iterations,
                    2.0 * bound,
                    change / (2.0 * bound)
                );
                assert!(change <= 2.0 * bound, "{} {side} dt {dt}: change {change:e} above twice the bound {bound:e}", s.name);
            }
        }
    }
}

/// Two solves of the same right side are bit-identical, also after another right side in between.
#[test]
fn two_solves_are_bit_identical() {
    for s in setups().iter() {
        let dt = STEPS[0];
        let tables = tables_for(s, dt);
        let Some(device) = common::open(&tables, Options::default()) else { return };
        let [(_, first), (_, other)] = right_sides(&s.mesh);
        let x1 = solve(&device, &tables, &first);
        solve(&device, &tables, &other);
        let x2 = solve(&device, &tables, &first);
        assert!(x1.iter().zip(&x2).all(|(a, b)| a.to_bits() == b.to_bits()), "{}: the second solve differs", s.name);
    }
}

/// A line of six cells alone: one sweep, ρ = 0, and the reference bound holds.
#[test]
fn a_line_alone_is_solved_in_one_sweep() {
    let s = line_setup();
    let dt = STEPS[1];
    let tables = tables_for(&s, dt);
    assert_eq!(tables.iterations, 1, "one sweep");
    assert_eq!(tables.rho, 0.0, "one line is the whole matrix");
    let Some(device) = common::open(&tables, Options::default()) else { return };
    for (side, b) in right_sides(&s.mesh) {
        let x = solve(&device, &tables, &b);
        let (x_ref, bound) = reference(&s, dt, &b, &x);
        let error = x.iter().zip(&x_ref).map(|(a, r)| (a - r).abs()).fold(0.0, f64::max);
        println!("{} {side}: error {error:.3e} bound {bound:.3e} ratio {:.3}", s.name, error / bound);
        assert!(error <= bound, "{side}: error {error:e} above the bound {bound:e}");
    }
}
