//! Stability of the explicit viscous term: the time step is refused past its limit, and a run at
//! the limit does not grow.

mod common;

use common::*;
use fieldcraft_fv::Error;
use fieldcraft_fv::Limits;
use fieldcraft_fv::boundary::{Boundaries, Condition};
use fieldcraft_fv::flux::filtered_difference_flux;
use fieldcraft_fv::gradient::DifferenceFit;
use fieldcraft_fv::mesh::{Mesh, Periodic};
use fieldcraft_fv::step::{Fluid, Solver, VISCOUS_NUMBER_LIMIT};
use fieldcraft_mesh::block::{Block, block};
use fieldcraft_model::ElementKind;

const NU: f64 = 0.05;

fn walled_fluid(viscosity: f64) -> Fluid {
    fluid(20.0, viscosity)
}

/// The unit cavity walls on X0, X1, Y0 and Y1 of an 8-cell mesh, periodic in z (one layer).
fn walled_box(n: usize) -> (fieldcraft_fv::mesh::Mesh, Boundaries) {
    let h = 1.0 / n as f64;
    let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, h], [n, n, 1], Wrap { x: false, y: false, z: true }, 0.0);
    let conditions =
        vec![(X0, Condition::wall([0.0; 3])), (X1, Condition::wall([0.0; 3])), (Y0, Condition::wall([0.0; 3])), (Y1, Condition::wall([0.0; 3]))];
    let bounds = Boundaries::new(&mesh, conditions).expect("boundaries");
    (mesh, bounds)
}

/// A time step past the viscous limit is refused; one at the limit is accepted.
#[test]
fn time_step_past_the_viscous_limit_is_refused() {
    let n = 8;
    let (mesh, bounds) = walled_box(n);
    let fluid = walled_fluid(NU);
    let dt_max = Solver::viscous_time_step(&mesh, &bounds, &fluid).expect("limit");

    // The corner cell has six stress-carrying faces of Σ a_f/V = 6/h²; λ = 2·(4ν/3 + ν_b)·6/h² = 4ν·6/h².
    let h = 1.0 / n as f64;
    let expected = VISCOUS_NUMBER_LIMIT * h * h / (2.0 * 2.0 * NU * 6.0);
    assert!((dt_max - expected).abs() <= 1e-12 * expected, "dt_max {dt_max} vs {expected}");

    let refused = Solver::new(&mesh, &bounds, walled_fluid(NU), 1.01 * dt_max, &|_| (1.0, [0.0; 3]), &Limits::default());
    match refused {
        Err(Error::Invalid(m)) => assert!(m.contains("viscous"), "message: {m}"),
        other => panic!("expected a refusal past the limit, got {:?}", other.map(|_| ())),
    }
    Solver::new(&mesh, &bounds, walled_fluid(NU), dt_max, &|_| (1.0, [0.0; 3]), &Limits::default()).expect("at the limit");
}

/// Without viscosity the explicit viscous term has no limit.
#[test]
fn viscous_limit_is_infinite_without_viscosity() {
    let (mesh, bounds) = walled_box(8);
    let fluid = walled_fluid(0.0);
    let dt_max = Solver::viscous_time_step(&mesh, &bounds, &fluid).expect("limit");
    assert!(dt_max.is_infinite());
    Solver::new(&mesh, &bounds, fluid, 1.0, &|_| (1.0, [0.0; 3]), &Limits::default()).expect("any step");
}

/// A checkerboard velocity at the viscous limit on a periodic box does not grow over 200 steps.
#[test]
fn time_step_at_the_viscous_limit_is_stable() {
    let n = 16;
    let h = 1.0 / n as f64;
    let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, h], [n, n, 1], ALL, 0.0);
    let bounds = Boundaries::new(&mesh, Vec::new()).expect("boundaries");
    let fluid = walled_fluid(0.01);
    let dt = Solver::viscous_time_step(&mesh, &bounds, &fluid).expect("limit");

    let checker = |x: [f64; 3]| {
        let i = (x[0] * n as f64 - 0.5).round() as i64;
        let j = (x[1] * n as f64 - 0.5).round() as i64;
        let sign = if (i + j).rem_euclid(2) == 0 { 1.0 } else { -1.0 };
        (1.0, [sign * 1e-6, 0.0, 0.0])
    };
    let mut s = Solver::new(&mesh, &bounds, fluid, dt, &checker, &Limits::default()).expect("solver");
    for _ in 0..200 {
        s.step().expect("step");
    }
    let peak = max_abs((0..mesh.cells()).map(|c| s.state().velocity(c)[0]));
    assert!(peak <= 1e-6, "the checkerboard grew to {peak}");
}

/// Each window's peak is at most the one before it, from the second window on.
fn assert_no_growth(peaks: &[f64], what: &str) {
    for w in peaks.windows(2).skip(1) {
        assert!(w[1] <= w[0], "{what}: window peaks {peaks:?}");
    }
}

/// The window peaks of a density ripple of 16 modes on a uniform stream at convective number 1/4 (Δt u/h = 1/4).
fn ripple_peaks(sound_speed: f64) -> Vec<f64> {
    let h = 1.0 / 32.0;
    let mesh = box_mesh(ElementKind::Hex8, [1.0, h, h], [32, 1, 1], ALL, 0.0);
    let bounds = Boundaries::new(&mesh, Vec::new()).expect("boundaries");
    let ripple = |x: f64| -> f64 { (1..=16).map(|k| libm::cos(2.0 * std::f64::consts::PI * k as f64 * x + (k * k) as f64)).sum() };
    let initial = |x: [f64; 3]| (1.0 + 1e-9 * ripple(x[0]), [1.0, 0.0, 0.0]);
    let mut s = Solver::new(&mesh, &bounds, walled_fluid_at(sound_speed), 0.0078125, &initial, &Limits::default()).expect("solver");
    window_peaks(&mut s, 1000, 3)
}

fn walled_fluid_at(sound_speed: f64) -> Fluid {
    fluid(sound_speed, 0.0)
}

/// A sound ripple on a uniform stream at convective number 1/4 does not grow for sound speeds 5, 20 and 80.
#[test]
fn ripple_on_a_stream_does_not_grow() {
    for c in [5.0, 20.0, 80.0] {
        let peaks = ripple_peaks(c);
        eprintln!("ripple on a stream, c = {c}: window peaks {peaks:?} (1000 steps each)");
        assert_no_growth(&peaks, &format!("ripple on a stream, c = {c}"));
    }
}

/// The periodic 16 × 16 mesh with its interior points moved by `jitter` cell (non-orthogonal cells).
fn skewed_mesh(jitter: f64) -> Mesh {
    let n = 16;
    let hz = 1.0 / n as f64;
    let b0 = Block {
        kind: ElementKind::Hex8,
        corners: [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, hz], [1.0, 0.0, hz], [1.0, 1.0, hz], [0.0, 1.0, hz]],
        divisions: [n, n, 1],
        bias: [1.0; 3],
        curves: vec![],
    };
    let mut bm = block(&b0).expect("block");
    for p in bm.points.iter_mut() {
        if p[0] > 1e-9 && p[0] < 1.0 - 1e-9 && p[1] > 1e-9 && p[1] < 1.0 - 1e-9 {
            let (x, y) = (p[0], p[1]);
            p[0] += jitter * hz * libm::sin(37.0 * x + 91.0 * y);
            p[1] += jitter * hz * libm::cos(53.0 * x - 29.0 * y);
        }
    }
    let periodic = [
        Periodic { a: 5, b: 3, shift: [1.0, 0.0, 0.0] },
        Periodic { a: 2, b: 4, shift: [0.0, 1.0, 0.0] },
        Periodic { a: 0, b: 1, shift: [0.0, 0.0, hz] },
    ];
    Mesh::from_block(&bm, ElementKind::Hex8, [0, 1, 2, 3, 4, 5], &periodic, &Limits::default()).expect("mesh")
}

/// The window peaks of a density ripple at rest on skewed periodic cells at acoustic CFL `cfl`, in windows of 1000
/// steps (at least 15 acoustic periods of the box each).
fn skewed_peaks(jitter: f64, cfl: f64) -> Vec<f64> {
    let mesh = skewed_mesh(jitter);
    let bounds = Boundaries::new(&mesh, Vec::new()).expect("boundaries");
    let c = 100.0;
    let h = 1.0 / 16.0;
    let init = |x: [f64; 3]| (1.0 + 1e-9 * libm::sin(7.0 * x[0] + 3.0 * x[1]) * libm::cos(11.0 * x[1]), [0.0; 3]);
    let mut s = Solver::new(&mesh, &bounds, fluid(c, 1e-3), cfl * h / c, &init, &Limits::default()).expect("solver");
    let peaks = window_peaks(&mut s, 1000, 3);
    eprintln!("skewed cells, {:.1}°, acoustic CFL {cfl}: window peaks {peaks:?}", mesh.max_non_orthogonality().to_degrees());
    peaks
}

/// A density ripple at rest on 42° skewed periodic cells does not grow at acoustic CFL 2.5 (the six-case check's
/// representative in the gate).
#[test]
fn skewed_cells_at_rest_are_stable() {
    assert_no_growth(&skewed_peaks(0.25, 2.5), "skewed cells, jitter 0.25, CFL 2.5");
}

/// A density ripple at rest on skewed periodic cells (13° and 42°) does not grow at acoustic CFL 0.25, 2.5 and 25.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn skewed_cells_at_rest_are_stable_at_every_courant_number() {
    for (jitter, cfl) in [(0.1, 0.25), (0.1, 2.5), (0.1, 25.0), (0.25, 0.25), (0.25, 2.5), (0.25, 25.0)] {
        assert_no_growth(&skewed_peaks(jitter, cfl), &format!("skewed cells, jitter {jitter}, CFL {cfl}"));
    }
}

/// A row of `n` cells along x, the last `bias` times the first, one cell in y and z (both periodic).
fn graded_row(n: usize, bias: f64) -> Mesh {
    let w = 1.0 / n as f64;
    let b = Block {
        kind: ElementKind::Hex8,
        corners: [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, w, 0.0], [0.0, w, 0.0], [0.0, 0.0, w], [1.0, 0.0, w], [1.0, w, w], [0.0, w, w]],
        divisions: [n, 1, 1],
        bias: [bias, 1.0, 1.0],
        curves: vec![],
    };
    let bm = block(&b).expect("block");
    let periodic = [Periodic { a: Y0, b: Y1, shift: [0.0, w, 0.0] }, Periodic { a: Z0, b: Z1, shift: [0.0, 0.0, w] }];
    Mesh::from_block(&bm, ElementKind::Hex8, [0, 1, 2, 3, 4, 5], &periodic, &Limits::default()).expect("mesh")
}

/// Window peaks (4 × 2000 steps) of a density ripple at rest, inviscid, between two walls, at acoustic CFL `cfl` of the
/// smallest cell of a `graded_row(n, bias)`.
fn graded_peaks(n: usize, bias: f64, cfl: f64) -> Vec<f64> {
    let mesh = graded_row(n, bias);
    let bounds = Boundaries::new(&mesh, vec![(X0, Condition::wall([0.0; 3])), (X1, Condition::wall([0.0; 3]))]).expect("boundaries");
    let h_min = mesh.volumes().iter().fold(f64::INFINITY, |a, v| a.min(*v)) * (n * n) as f64;
    let init = |x: [f64; 3]| (1.0 + 1e-9 * libm::sin(7.0 * x[0]) * libm::cos(31.0 * x[0] * x[0]), [0.0; 3]);
    let mut s = Solver::new(&mesh, &bounds, fluid(1.0, 0.0), cfl * h_min, &init, &Limits::default()).expect("solver");
    window_peaks(&mut s, 2000, 4)
}

/// A density ripple at rest on a 20:1 graded row between walls does not grow at acoustic CFL 8 (the flux must be the
/// transpose of the pressure integral).
#[test]
fn graded_cells_between_walls_are_stable() {
    let peaks = graded_peaks(16, 20.0, 8.0);
    eprintln!("graded row, 16 cells, 20:1, acoustic CFL 8: window peaks {peaks:?}");
    assert!(peaks[3] <= peaks[1], "graded row, 16 cells, 20:1, CFL 8: window peaks {peaks:?}");
}

/// Density ripples at rest on graded rows between walls (16–32 cells, 10:1 and 20:1) do not grow at acoustic CFL 0.5 to 8.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn graded_cells_between_walls_are_stable_at_every_courant_number() {
    for (n, bias, cfl) in [(16, 20.0, 8.0), (16, 20.0, 2.0), (16, 20.0, 0.5), (16, 10.0, 2.0), (24, 20.0, 2.0), (32, 20.0, 2.0)] {
        let peaks = graded_peaks(n, bias, cfl);
        assert!(peaks[3] <= peaks[1], "graded row, {n} cells, {bias}:1, CFL {cfl}: window peaks {peaks:?}");
    }
}

/// Growth of one ratio q that fills `length` with `n` cells, the first `first` long: first·(qⁿ − 1)/(q − 1) = length.
fn ratio(length: f64, first: f64, n: usize) -> f64 {
    let fill = |q: f64| if (q - 1.0).abs() < 1e-12 { first * n as f64 } else { first * (q.powi(n as i32) - 1.0) / (q - 1.0) };
    let (mut lo, mut hi) = (1e-3, 10.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if fill(mid) < length { lo = mid } else { hi = mid }
    }
    0.5 * (lo + hi)
}

/// Cells and ratio of a graded segment of `length` from a cell `first` long, growing by at most `growth`.
fn graded_segment(length: f64, first: f64, growth: f64) -> (usize, f64) {
    let n = ((1.0 + length * (growth - 1.0) / first).ln() / growth.ln()).ceil().max(1.0) as usize;
    (n, ratio(length, first, n))
}

/// The Re 200 open cylinder's y spacing as a mesh: 20 cells of 0.075 to |y| = 1.5, growth 1.03 to |y| = 5, then 1.1 to
/// |y| = 20, mirrored; one cell across in x and z (both periodic). Blocks: one per segment, ascending in y.
fn open_cylinder_row() -> Mesh {
    const SHARED: u16 = 9;
    let (n2, q2) = graded_segment(3.5, ROW_CELL, 1.03);
    let last2 = ROW_CELL * q2.powi(n2 as i32 - 1);
    let (n3, q3) = graded_segment(15.0, last2, 1.1);
    // (y0, y1, cells, last over first) for the upper half, from the axis outwards.
    let upper = [(0.0, 1.5, 20, 1.0), (1.5, 5.0, n2, q2.powi(n2 as i32 - 1)), (5.0, 20.0, n3, q3.powi(n3 as i32 - 1))];
    let mut segments: Vec<(f64, f64, usize, f64)> = upper.iter().rev().map(|&(a, b, n, bias)| (-b, -a, n, 1.0 / bias)).collect();
    segments.extend(upper.iter().copied());
    let last = segments.len() - 1;
    let mut blocks = Vec::new();
    let mut patch_of = Vec::new();
    for (k, &(y0, y1, n, bias)) in segments.iter().enumerate() {
        let (x, z) = (ROW_CELL, ROW_CELL);
        blocks.push(Block {
            kind: ElementKind::Hex8,
            corners: [[0.0, y0, 0.0], [x, y0, 0.0], [x, y1, 0.0], [0.0, y1, 0.0], [0.0, y0, z], [x, y0, z], [x, y1, z], [0.0, y1, z]],
            divisions: [1, n, 1],
            bias: [1.0, bias, 1.0],
            curves: vec![],
        });
        let bottom = if k == 0 { Y0 } else { SHARED };
        let top = if k == last { Y1 } else { SHARED };
        patch_of.push([Z0, Z1, bottom, X1, top, X0]);
    }
    let meshes: Vec<_> = blocks.iter().map(|b| block(b).expect("block")).collect();
    let periodic = [Periodic { a: X0, b: X1, shift: [ROW_CELL, 0.0, 0.0] }, Periodic { a: Z0, b: Z1, shift: [0.0, 0.0, ROW_CELL] }];
    Mesh::from_blocks(&meshes, ElementKind::Hex8, &patch_of, &periodic, &Limits::default()).expect("mesh")
}

/// The open cylinder row's smallest cell along y, its cross-section ROW_CELL², and its acoustic Courant number.
const ROW_CELL: f64 = 0.075;
const ROW_ACOUSTIC_CFL: f64 = 2.0;

/// The open cylinder's y row at rest, inviscid, between its walls at acoustic CFL [`ROW_ACOUSTIC_CFL`] of its smallest
/// cell: the window peaks do not grow.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn open_cylinder_row_at_rest_is_stable() {
    let mesh = open_cylinder_row();
    let bounds = Boundaries::new(&mesh, vec![(Y0, Condition::wall([0.0; 3])), (Y1, Condition::wall([0.0; 3]))]).expect("boundaries");
    let init = |x: [f64; 3]| (1.0 + 1e-9 * libm::sin(7.0 * x[1]) * libm::cos(31.0 * x[1] * x[1]), [0.0; 3]);
    let c = 100.0;
    let h_min = min_edge_along_y(&mesh);
    let mut s = Solver::new(&mesh, &bounds, fluid(c, 0.0), ROW_ACOUSTIC_CFL * h_min / c, &init, &Limits::default()).expect("solver");
    let peaks = window_peaks(&mut s, 8000, 4);
    eprintln!("open cylinder row at rest, {} cells, c = 100: window peaks {peaks:?}", mesh.cells());
    assert!(peaks[3] <= peaks[1], "open cylinder row at rest: window peaks {peaks:?}");
}

/// The smallest cell's length along y of a row from [`open_cylinder_row`] (its cross-section is ROW_CELL²).
fn min_edge_along_y(mesh: &Mesh) -> f64 {
    mesh.volumes().iter().fold(f64::INFINITY, |a, v| a.min(*v)) / (ROW_CELL * ROW_CELL)
}

/// A checkerboard pressure has no fit, so the filtered flux keeps each face's two-point difference on a periodic box.
#[test]
fn checkerboard_pressure_passes_the_filter() {
    let n = 8;
    let mesh = box_mesh(ElementKind::Hex8, [1.0; 3], [n, n, n], ALL, 0.0);
    let fit = DifferenceFit::new(&mesh, &[false; 6], &[false; 6]).expect("fit");
    let p: Vec<f64> = mesh
        .centres()
        .iter()
        .map(|x| {
            let i = (x[0] * n as f64 - 0.5).round() as i64 + (x[1] * n as f64 - 0.5).round() as i64 + (x[2] * n as f64 - 0.5).round() as i64;
            if i.rem_euclid(2) == 0 { 1.0 } else { -1.0 }
        })
        .collect();
    let none = |_: usize| f64::NAN;
    let flux = filtered_difference_flux(&mesh, &fit, &p, &none, 2).expect("filtered flux");
    for (f, face) in mesh.faces().iter().enumerate() {
        if let Some(nb) = face.neighbour() {
            let want = face.coeff * (p[nb] - p[face.owner as usize]);
            assert!((flux[f] - want).abs() <= 1e-12 * face.coeff, "face {f}: {} vs {want}", flux[f]);
        }
    }
}

/// The two passes on the scalar model y' = (iΩ + ia − d) y/Δt: Crank–Nicolson on the acoustic iΩ, the
/// predictor Adams–Bashforth 2 on the convective ia and the viscous −d, the corrector trapezoidal on ia and
/// Adams–Bashforth 2 on −d. The largest root of ξ² − Q₁ξ − Q₀ = 0 over the acoustic phases Ω.
fn pair_growth(a: f64, d: f64) -> f64 {
    type C = (f64, f64);
    let mul = |x: C, y: C| (x.0 * y.0 - x.1 * y.1, x.0 * y.1 + x.1 * y.0);
    let div = |x: C, y: C| {
        let n = y.0 * y.0 + y.1 * y.1;
        ((x.0 * y.0 + x.1 * y.1) / n, (x.1 * y.0 - x.0 * y.1) / n)
    };
    let add = |x: C, y: C| (x.0 + y.0, x.1 + y.1);
    let sqrt = |x: C| {
        let r = libm::sqrt(x.0 * x.0 + x.1 * x.1);
        let re = libm::sqrt(0.5 * (r + x.0));
        let im = libm::sqrt(0.5 * (r - x.0)).copysign(x.1);
        (re, im)
    };
    let mut worst = 0.0f64;
    for k in 0..=4000 {
        // Ω from 0 to 200: Crank–Nicolson's phase per step saturates long before.
        let omega = 0.05 * k as f64;
        let c = (0.0, 0.5 * omega);
        let (one_m_c, one_p_c) = ((1.0, -c.1), (1.0, c.1));
        let ex = (-d, a);
        let p1 = div(add(one_p_c, mul((1.5, 0.0), ex)), one_m_c);
        let p0 = div(mul((-0.5, 0.0), ex), one_m_c);
        let ia = (0.0, a);
        let q1 = div(add(add(one_p_c, (-1.5 * d, 0.0)), mul(mul((0.5, 0.0), ia), add((1.0, 0.0), p1))), one_m_c);
        let q0 = div(add((0.5 * d, 0.0), mul(mul((0.5, 0.0), ia), p0)), one_m_c);
        // ξ = (Q₁ ± √(Q₁² + 4Q₀))/2
        let disc = sqrt(add(mul(q1, q1), mul((4.0, 0.0), q0)));
        for s in [1.0, -1.0] {
            let xi = (0.5 * (q1.0 + s * disc.0), 0.5 * (q1.1 + s * disc.1));
            worst = worst.max(libm::sqrt(xi.0 * xi.0 + xi.1 * xi.1));
        }
    }
    worst
}

/// The accepted viscous number, three quarters of the limit, keeps the two passes stable for convective numbers up
/// to ½ at every acoustic phase, and a viscous number of 0.9 at convective number ½ is past the pair's region.
#[test]
fn the_viscous_number_limit_is_inside_the_pair_region() {
    let mut worst = 0.0f64;
    for i in 0..=10 {
        for j in 0..=10 {
            let (a, d) = (0.05 * i as f64, VISCOUS_NUMBER_LIMIT * 0.1 * j as f64);
            worst = worst.max(pair_growth(a, d));
        }
    }
    let outside = pair_growth(0.5, 0.9);
    eprintln!("two-pass scalar model: largest root {worst} for a ≤ ½, d ≤ {VISCOUS_NUMBER_LIMIT}; {outside} at a = ½, d = 0.9");
    assert!(worst <= 1.0 + 1e-12, "largest root {worst}");
    assert!(outside > 1.0, "a = ½, d = 0.9: {outside}");
}
