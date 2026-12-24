//! The calibration's caps, and its projection against a real run.

mod common;

use common::*;
use fieldcraft_lbm::calibrate::{Budget, MAX_STEPS, calibrate};
use fieldcraft_lbm::{Choice, Limits, solve_fluid};
use fieldcraft_model::{BoxFace, FaceCondition, Model, Procedure};

/// A periodic box of `side`³ cells pushed by a body force.
fn periodic(side: usize, steps: u64) -> Model {
    let l = side as f64;
    let mut d = domain([0.0; 3], [l; 3], 1.0);
    for f in BoxFace::ALL {
        *d.faces.get_mut(f) = FaceCondition::Periodic {};
    }
    d.acceleration = [1e-6, 0.0, 0.0];
    let mut p = step(steps as f64, 1.0, None);
    if let Procedure::Fluid { frames, .. } = &mut p {
        *frames = 4;
    }
    model(1.0, 1.0 / 6.0, d, p)
}

#[test]
fn a_calibration_stops_at_its_steps_and_at_its_seconds() {
    let m = periodic(6, 500);
    let run = |budget| calibrate(&m, None, &[], &Limits::default(), Choice::Cpu, budget, false);
    let c = run(Budget { steps: 5, seconds: 60.0 }).unwrap();
    assert_eq!((c.steps, c.planned_steps, c.fluid_cells), (5, 500, 216));
    // The history samples every step, so each step's forces are read once; the first frame and four outputs.
    assert_eq!((c.forces.count, c.history.count, c.frames.count, c.density.count, c.monitor.count), (500, 500, 5, 1, 0));
    // The validity is measured on those five frames.
    assert_eq!(c.validity.count, 5);
    assert_eq!(c.checkpoint_state_bytes, None);
    assert!(c.projected_seconds() >= 500.0 * c.step_seconds && c.cell_updates_per_second() > 0.0);
    // Out of time at once: one step is the measurement.
    assert_eq!(run(Budget { steps: MAX_STEPS, seconds: 0.0 }).unwrap().steps, 1);
    for steps in [0, MAX_STEPS + 1, u64::MAX] {
        assert!(run(Budget { steps, seconds: 1.0 }).is_err(), "{steps}");
    }
    // Refused where the run is.
    assert!(calibrate(&m, None, &[], &Limits { max_steps: 100, ..Limits::default() }, Choice::Cpu, Budget::default(), false).is_err());
}

/// The projection is within a factor of 2 of the run's wall time: a bound on how far two timings of one machine may
/// drift, not a fitted figure.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn the_projection_is_within_a_factor_of_two_of_the_run() {
    let m = periodic(48, 600);
    let c = calibrate(&m, None, &[], &Limits::default(), Choice::Cpu, Budget::default(), false).unwrap();
    let start = std::time::Instant::now();
    solve_fluid(&m, None, &[], &Limits::default()).unwrap();
    let ratio = c.projected_seconds() / start.elapsed().as_secs_f64();
    assert!((0.5..=2.0).contains(&ratio), "projected over real: {ratio}");
}
