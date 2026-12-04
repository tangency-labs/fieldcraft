//! Measured cost: wall time per cell-step on a periodic box, and on a shell 30 cells thick (the zone's
//! shape) with the pressure solve's line bound ρ and iteration count. Numbers only: printed for the
//! record, nothing to hold them to.

mod common;

use common::*;
use fieldcraft_fv::Limits;
use fieldcraft_fv::boundary::{Boundaries, Condition};
use fieldcraft_fv::mesh::{Mesh, Periodic};
use fieldcraft_fv::step::{Fluid, Solver};
use fieldcraft_mesh::block::{Block, Curve, block};
use fieldcraft_model::ElementKind;
use libm::{cos, sin};
use std::f64::consts::PI;
use std::time::Instant;

fn fluid() -> Fluid {
    common::fluid(10.0, 1e-3)
}

/// Microseconds per cell-step of a 3-D Taylor–Green start on an n³ periodic box, over `steps` steps.
fn per_cell_step(n: usize, steps: usize) -> (f64, usize) {
    let l = 2.0 * PI;
    let mesh = box_mesh(ElementKind::Hex8, [l, l, l], [n, n, n], ALL, 0.0);
    let bounds = Boundaries::new(&mesh, vec![]).expect("boundaries");
    let dt = 0.1 * l / n as f64;
    let init = |x: [f64; 3]| (1.0, [sin(x[0]) * cos(x[1]) * cos(x[2]), -cos(x[0]) * sin(x[1]) * cos(x[2]), 0.0]);
    let mut s = Solver::new(&mesh, &bounds, fluid(), dt, &init, &Limits::default()).expect("solver");
    s.step().expect("first step");
    let start = Instant::now();
    for _ in 0..steps {
        s.step().expect("step");
    }
    (start.elapsed().as_secs_f64() * 1e6 / (steps * mesh.cells()) as f64, mesh.cells())
}

/// A full annulus r ∈ [1, 2], `layers` cells across, `around` around, `deep` along z (periodic), of
/// four quarter blocks.
fn shell(layers: usize, around: usize, deep: usize) -> Mesh {
    let lz = 1.0 / layers as f64 * deep as f64;
    let quarter = |k: usize| {
        let rot = |p: [f64; 3]| {
            let a = k as f64 * PI / 2.0;
            [p[0] * cos(a) - p[1] * sin(a), p[0] * sin(a) + p[1] * cos(a), p[2]]
        };
        let base = [[1.0, 0.0], [2.0, 0.0], [0.0, 2.0], [0.0, 1.0]];
        let corners: [[f64; 3]; 8] = std::array::from_fn(|i| rot([base[i % 4][0], base[i % 4][1], if i < 4 { 0.0 } else { lz }]));
        let b = Block {
            kind: ElementKind::Hex8,
            corners,
            divisions: [layers, around / 4, deep],
            bias: [1.0; 3],
            curves: vec![
                ([1, 2], Curve::Arc { center: [0.0, 0.0, 0.0] }),
                ([0, 3], Curve::Arc { center: [0.0, 0.0, 0.0] }),
                ([5, 6], Curve::Arc { center: [0.0, 0.0, lz] }),
                ([4, 7], Curve::Arc { center: [0.0, 0.0, lz] }),
            ],
        };
        block(&b).expect("quarter block")
    };
    let blocks: Vec<_> = (0..4).map(quarter).collect();
    let patch_of = vec![[0, 1, 9, 3, 9, 5]; 4];
    Mesh::from_blocks(&blocks, ElementKind::Hex8, &patch_of, &[Periodic { a: 0, b: 1, shift: [0.0, 0.0, lz] }], &Limits::default()).expect("shell")
}

/// Cost per cell-step on 32³ and 48³ boxes and on a 30-cell shell, with its line bound and iteration count.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn measured_cost() {
    // Both thread counts run inside a pool, so each pays the same price for a parallel call.
    let threads = fieldcraft_parallel::current_threads();
    for n in [32, 48] {
        let (us, cells) = fieldcraft_parallel::with_threads(threads, || per_cell_step(n, 20));
        eprintln!("cost: {cells} cells ({n}³ periodic box), {us:.3} µs per cell-step on {threads} threads");
    }
    let (us, cells) = fieldcraft_parallel::with_threads(1, || per_cell_step(32, 10));
    eprintln!("cost: {cells} cells (32³ periodic box), {us:.3} µs per cell-step on one thread (µs·core)");
    for (around, deep) in [(256, 8), (512, 16)] {
        let mesh = shell(30, around, deep);
        let bounds = Boundaries::new(&mesh, vec![(3, Condition::wall([0.0; 3])), (5, Condition::rotating_wall([0.0, 0.0, 1.0], [0.0; 3]))])
            .expect("boundaries");
        let start = Instant::now();
        let mut s = Solver::new(&mesh, &bounds, fluid(), 1e-3, &|_| (1.0, [0.0; 3]), &Limits::default()).expect("solver");
        let setup = start.elapsed().as_secs_f64();
        let start = Instant::now();
        for _ in 0..10 {
            s.step().expect("step");
        }
        let step = start.elapsed().as_secs_f64() / 10.0;
        let (rho, k) = s.pressure_solve();
        eprintln!(
            "cost: shell 30 × {around} × {deep} = {} cells: line bound ρ {rho:.4}, {k} Chebyshev iterations per solve, set-up {setup:.2} s, {:.3} µs per cell-step",
            mesh.cells(),
            step * 1e6 / mesh.cells() as f64
        );
    }
}
