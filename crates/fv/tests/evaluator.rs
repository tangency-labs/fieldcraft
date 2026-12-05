//! The host evaluator, the stepper interface and the result type: the evaluator reads any state of its mesh the way the
//! solver does, the stepper advances as `step` does, and a result refuses arrays that do not fit its cells and times.

mod common;

use common::{Wrap, Y1, box_mesh, fluid};
use fieldcraft_fv::backend::{Choice, Stepper};
use fieldcraft_fv::boundary::{Boundaries, Condition};
use fieldcraft_fv::result::{FvFrame, FvHistory, FvResult, FvStats, Reference, StopReason};
use fieldcraft_fv::step::{Evaluator, Solver, State};
use fieldcraft_fv::{Error, Limits};
use fieldcraft_model::ElementKind;

const LID: f64 = 1.0;
const N: usize = 8;

/// A lid-driven unit cavity on N × N cells, one cell thick and periodic in z, with its time step.
fn cavity() -> (fieldcraft_fv::mesh::Mesh, Boundaries, fieldcraft_fv::step::Fluid, f64) {
    let h = 1.0 / N as f64;
    let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, h], [N, N, 1], Wrap { x: false, y: false, z: true }, 0.0);
    let bounds = Boundaries::new(
        &mesh,
        vec![
            (common::X0, Condition::wall([0.0; 3])),
            (common::X1, Condition::wall([0.0; 3])),
            (common::Y0, Condition::wall([0.0; 3])),
            (Y1, Condition::wall([LID, 0.0, 0.0])),
        ],
    )
    .expect("boundaries");
    let fluid = fluid(20.0, 0.01);
    let dt = Solver::viscous_time_step(&mesh, &bounds, &fluid).expect("viscous limit").min(0.25 * h / LID);
    (mesh, bounds, fluid, dt)
}

/// A result with `cells` cells, two times and one frame of the same length, as the solver keeps it.
fn result(cells: usize) -> FvResult {
    FvResult {
        step: "fluid".into(),
        cells: (0..cells as u32).collect(),
        frames: vec![FvFrame { time: 0.0, velocity: vec![[0.0; 3]; cells], pressure: vec![0.0; cells] }],
        history: FvHistory { times: vec![0.0, 0.1], groups: Vec::new(), probes: Vec::new() },
        reference: Some(Reference { density: 1.0, speed: 1.0, length: 1.0, depth: 1.0, drag: [1.0, 0.0, 0.0], lift: [0.0, 1.0, 0.0] }),
        stats: FvStats {
            cells: cells as u64,
            steps: 2,
            dt: 0.05,
            sound_speed: 20.0,
            mach: 0.05,
            line_bound: 1.0,
            sweeps: 1,
            backend: "cpu".into(),
            seconds: 0.0,
            ns_per_cell_step: 0.0,
        },
        monitors: Vec::new(),
        warnings: Vec::new(),
        stop: StopReason::Completed {},
    }
}

#[test]
fn the_evaluator_gives_the_solvers_wall_force_bit_for_bit() {
    let (mesh, bounds, fluid, dt) = cavity();
    let mut solver = Solver::new(&mesh, &bounds, fluid, dt, &|_| (1.0, [0.0; 3]), &Limits::default()).expect("solver");
    for _ in 0..20 {
        solver.step().expect("step");
    }
    let about = [0.0; 3];
    let from_solver = solver.wall_force(&[Y1], about).expect("solver force");
    let evaluator = Evaluator::new(&mesh, &bounds, fluid).expect("evaluator");
    let from_evaluator = evaluator.wall_force(solver.state(), &[Y1], about).expect("evaluator force");
    assert_eq!(from_solver, from_evaluator);
    assert!(from_solver.total()[0] != 0.0, "the lid must drag the fluid");
}

#[test]
fn a_state_of_another_mesh_is_refused() {
    let (mesh, bounds, fluid, _) = cavity();
    let evaluator = Evaluator::new(&mesh, &bounds, fluid).expect("evaluator");
    let cells = mesh.cells() - 1;
    let short = State { time: 0.0, density: vec![1.0; cells], momentum: vec![[0.0; 3]; cells], flux: vec![0.0; mesh.faces().len()] };
    assert!(matches!(evaluator.face_pressures(&short), Err(Error::Invalid(_))));
}

#[test]
fn the_cpu_stepper_advances_as_the_solver() {
    let (mesh, bounds, fluid, dt) = cavity();
    let mut stepped = Solver::new(&mesh, &bounds, fluid, dt, &|_| (1.0, [0.0; 3]), &Limits::default()).expect("solver");
    let mut advanced = Solver::new(&mesh, &bounds, fluid, dt, &|_| (1.0, [0.0; 3]), &Limits::default()).expect("solver");
    for _ in 0..10 {
        stepped.step().expect("step");
    }
    Stepper::advance(&mut advanced, 10).expect("advance");
    assert_eq!(Stepper::steps_done(&advanced), 10);
    assert_eq!(&Stepper::state(&mut advanced).expect("state"), stepped.state());
}

#[test]
fn a_result_with_mismatched_arrays_is_refused() {
    let valid = result(3);
    assert!(valid.check().is_ok());
    let mut short = result(3);
    short.frames[0].pressure.pop();
    assert!(matches!(short.check(), Err(Error::Invalid(_))));
}

#[test]
fn choice_parses_exactly() {
    assert_eq!(Choice::parse("cpu"), Some(Choice::Cpu));
    assert_eq!(Choice::parse("gpu"), Some(Choice::Device));
    assert_eq!(Choice::parse("GPU"), None);
    assert_eq!(Choice::parse(" cpu"), None);
}
