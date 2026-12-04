//! A Wedge6 box walled on x and y (z periodic) has corner cells whose face stencils span two directions.

mod common;

use common::*;
use fieldcraft_fv::Limits;
use fieldcraft_fv::boundary::{Boundaries, Condition};
use fieldcraft_fv::gradient::DifferenceFit;
use fieldcraft_fv::mesh::{Mesh, Side};
use fieldcraft_fv::step::Solver;
use fieldcraft_model::ElementKind;

/// A uniform stream along z keeps its velocity over 20 steps on a jittered walled wedge box with free walls.
#[test]
fn walled_wedge_box_solves_and_keeps_a_uniform_stream() {
    let mesh = box_mesh(ElementKind::Wedge6, [1.0; 3], [4, 4, 3], Wrap { x: false, y: false, z: true }, 0.2);
    // Slip-free walls would damp the stream; walls moving with it leave it uniform.
    let stream = [0.0, 0.0, 0.1];
    let walls = [X0, X1, Y0, Y1].into_iter().map(|p| (p, Condition::wall(stream))).collect();
    let bounds = Boundaries::new(&mesh, walls).expect("boundaries");
    let fluid = fluid(2.0, 0.01);
    let dt = 0.5 * Solver::viscous_time_step(&mesh, &bounds, &fluid).expect("limit").min(0.1);
    let mut solver = Solver::new(&mesh, &bounds, fluid, dt, &|_| (1.0, stream), &Limits::default()).expect("the walled wedge box");
    for _ in 0..20 {
        solver.step().expect("step");
    }
    let worst = max_abs((0..mesh.cells()).flat_map(|c| {
        let v = solver.state().velocity(c);
        [v[0] - stream[0], v[1] - stream[1], v[2] - stream[2]]
    }));
    assert!(worst <= 1e-12, "the stream drifted by {worst}");
}

/// Cells with a wall face on an x patch and another on a y patch: the corner cells whose difference fit adds wall rows.
fn corner_cells(mesh: &Mesh) -> Vec<usize> {
    let on = |c: usize, patches: [u16; 2]| {
        mesh.faces_of(c).iter().any(|&f| mesh.faces().get(f as usize).is_some_and(|face| matches!(face.side, Side::Patch(p) if patches.contains(&p))))
    };
    (0..mesh.cells()).filter(|&c| on(c, [X0, X1]) && on(c, [Y0, Y1])).collect()
}

/// The face differences of the linear field with gradient `g`: g·delta on a face between cells, 0 on a boundary face.
fn linear_differences(mesh: &Mesh, g: [f64; 3]) -> Vec<f64> {
    mesh.faces()
        .iter()
        .map(|f| if matches!(f.side, Side::Cell { .. }) { g[0] * f.delta[0] + g[1] * f.delta[1] + g[2] * f.delta[2] } else { 0.0 })
        .collect()
}

/// On the walled jittered wedge box (x and y walls, z periodic) the fit recovers the gradient of a pressure that varies
/// along z only (zero normal derivative on both wall pairs) exactly, at the six corner cells the wall rows extend.
#[test]
fn corner_cells_recover_a_linear_pressure_gradient() {
    let mesh = box_mesh(ElementKind::Wedge6, [1.0; 3], [4, 4, 3], Wrap { x: false, y: false, z: true }, 0.2);
    let include = [false; 6];
    let walls: Vec<bool> = (0..6).map(|p| [X0, X1, Y0, Y1].contains(&p)).collect();
    assert_eq!(corner_cells(&mesh), [6, 25, 38, 57, 70, 89]);
    assert!(DifferenceFit::new(&mesh, &include, &[false; 6]).is_err(), "the corner cells need the wall rows");
    let fit = DifferenceFit::new(&mesh, &include, &walls).expect("fit");
    let g = [0.0, 0.0, 3.0];
    let grad = fit.gradient(&mesh, &linear_differences(&mesh, g)).expect("gradient");
    for (c, gc) in grad.iter().enumerate() {
        let err = max_abs((0..3).map(|k| gc[k] - g[k]));
        assert!(err <= 1e-12 * 3.0, "cell {c}: the gradient is off by {err}");
    }
}

/// A corner cell next to a non-wall patch (here Y0) adds only its wall faces: flagging that patch a wall too changes the three cells at its corner.
#[test]
fn only_wall_faces_extend_a_corner() {
    let mesh = box_mesh(ElementKind::Wedge6, [1.0; 3], [4, 4, 3], Wrap { x: false, y: false, z: true }, 0.2);
    let include = [false; 6];
    let flag = |patches: &[u16]| -> Vec<bool> { (0..6).map(|p| patches.contains(&p)).collect() };
    let wall_only = DifferenceFit::new(&mesh, &include, &flag(&[X0, X1, Y1]));
    let with_inflow = DifferenceFit::new(&mesh, &include, &flag(&[X0, X1, Y0, Y1])).expect("fit");
    let wall_only = wall_only.expect("a corner next to a non-wall patch still fits");
    let differ: Vec<usize> = (0..mesh.cells()).filter(|&c| wall_only.inverse()[c] != with_inflow.inverse()[c]).collect();
    assert_eq!(differ, [6, 38, 70]);
}
