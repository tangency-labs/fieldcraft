//! A finite-volume fluid step solved: its case stepped on the GPU when one is registered and the case runs there,
//! else on the CPU, to its end time, keeping evenly spaced frames of the cell fields and, at a fixed interval, the
//! force on every wall patch and the fields at the probe points. Forces are evaluated on the host from the state at
//! each sample (`fieldcraft_fv::step::Evaluator`), so both backends report them the same way.

use fieldcraft_fv::Limits;
use fieldcraft_fv::backend::{Choice, Stepper, backend_factory};
use fieldcraft_fv::result::{ForceGroup, FvFrame, FvHistory, FvResult, FvStats, ProbeHistory, StopReason};
use fieldcraft_fv::step::{Evaluator, Solver, State};
use fieldcraft_model::Model;

use super::case::{FvCase, PatchKind, case};
use crate::{EngineError, Result};

/// History samples per convective time L/U of the reference (the cylinder example's SAMPLES_PER_TIME): a shedding
/// period at St 0.2 is 250 samples.
pub const SAMPLES_PER_CONVECTIVE_TIME: f64 = 50.0;
/// Most history samples one run keeps: a work and memory cap (at most a few dozen bytes per sample and group).
pub const MAX_HISTORY_SAMPLES: u64 = 1_000_000;

/// How a run is asked for.
#[derive(Debug, Clone, Default)]
pub struct Options {
    /// The backend asked for; None: the GPU when the case runs there, else the CPU.
    pub backend: Option<Choice>,
    /// A cap on the time steps below the solver's own.
    pub max_steps: Option<u64>,
}

/// A run: the result and what chose its backend (a notice when the GPU was wanted and could not take the case).
pub struct Run {
    pub result: FvResult,
    pub notice: Option<String>,
}

/// Solves finite-volume step `step` of `model`.
pub fn solve(model: &Model, step: &str, options: &Options) -> Result<Run> {
    let mut limits = Limits::default();
    if let Some(n) = options.max_steps {
        limits.max_steps = limits.max_steps.min(usize::try_from(n).unwrap_or(usize::MAX));
    }
    let c = case(model, step, &limits)?;
    let dt = c.dt.value;
    let steps = steps_to(c.end_time, dt)?;
    if steps > limits.max_steps as u64 {
        return Err(EngineError::Params(format!(
            "step `{step}` needs {steps} time steps of {dt:e} s to reach {} s, more than the limit of {}",
            c.end_time, limits.max_steps
        )));
    }
    let initial = |_: [f64; 3]| (c.fluid.density, c.initial_velocity);
    let (mut stepper, notice) = stepper(&c, &initial, &limits, options.backend)?;
    let evaluator = Evaluator::new(&c.mesh, &c.boundaries, c.fluid)?;
    let schedule = Schedule::new(&c, steps)?;
    let walls: Vec<(String, u16)> = c
        .patches
        .iter()
        .enumerate()
        .filter(|(_, p)| matches!(p.kind, PatchKind::Wall | PatchKind::MovingWall | PatchKind::RotatingWall))
        .filter_map(|(k, p)| u16::try_from(k).ok().map(|k| (p.name.clone(), k)))
        .collect();
    let probes = probe_cells(&c);

    let mut history = FvHistory {
        times: Vec::new(),
        groups: walls.iter().map(|(name, _)| ForceGroup { name: name.clone(), about: [0.0; 3], forces: Vec::new(), moments: Vec::new() }).collect(),
        probes: probes
            .iter()
            .map(|&(at, cell)| ProbeHistory { at, cell: cell.and_then(|i| c.cells.get(i).copied()), velocity: Vec::new(), pressure: Vec::new() })
            .collect(),
    };
    let mut frames = Vec::new();
    fieldcraft_model::progress::stage("Fluid steps", Some(steps as f64), "");
    let mut stop = StopReason::Completed {};
    let mut done = 0u64;
    // The initial field: sampled, and kept as a frame when the frames start at 0.
    let start = stepper.state()?;
    record(&evaluator, &start, &walls, &probes, &mut history)?;
    if schedule.is_frame(0) {
        frames.push(frame_of(&start, &c.fluid));
    }
    while done < steps {
        let next = schedule.next_event(done).min(steps);
        match stepper.advance(next - done) {
            Ok(()) => {}
            Err(fieldcraft_fv::Error::Cancelled) => return Err(EngineError::FiniteVolume(fieldcraft_fv::Error::Cancelled)),
            Err(e) => {
                stop = StopReason::Unstable { step: stepper.steps_done(), detail: e.to_string() };
                break;
            }
        }
        done = next;
        fieldcraft_model::progress::count(done as f64);
        let sample = schedule.is_sample(done);
        let frame = schedule.is_frame(done);
        if !(sample || frame) {
            continue;
        }
        let state = stepper.state()?;
        if sample {
            record(&evaluator, &state, &walls, &probes, &mut history)?;
        }
        if frame {
            frames.push(frame_of(&state, &c.fluid));
        }
    }
    let stats = FvStats {
        cells: c.cells.len() as u64,
        steps: stepper.steps_done(),
        dt,
        sound_speed: c.fluid.sound_speed,
        mach: c.reference.map_or(f64::NAN, |r| r.speed / c.fluid.sound_speed),
        line_bound: f64::NAN,
        sweeps: 0,
        backend: stepper.name(),
        seconds: f64::NAN,
        ns_per_cell_step: f64::NAN,
    };
    let result = FvResult {
        step: step.to_string(),
        cells: c.cells.clone(),
        frames,
        history,
        reference: c.reference,
        stats,
        monitors: Vec::new(),
        warnings: Vec::new(),
        stop,
    };
    result.check()?;
    Ok(Run { result, notice })
}

/// Whole time steps to reach `end`: ⌈end/dt⌉, at least one.
fn steps_to(end: f64, dt: f64) -> Result<u64> {
    let n = (end / dt).ceil();
    if !(n.is_finite() && n >= 1.0 && n <= u64::MAX as f64) {
        return Err(EngineError::Params(format!("an end time of {end} s at a time step of {dt:e} s is not a whole number of steps")));
    }
    Ok(n as u64)
}

/// The stepper `choice` asks for, or the GPU when one is registered and takes the case, else the CPU; with the notice of
/// a fallback.
fn stepper<'a>(
    c: &'a FvCase,
    initial: &dyn Fn([f64; 3]) -> (f64, [f64; 3]),
    limits: &Limits,
    choice: Option<Choice>,
) -> Result<(Box<dyn Stepper + 'a>, Option<String>)> {
    let cpu = || -> Result<Box<dyn Stepper + 'a>> { Ok(Box::new(Solver::new(&c.mesh, &c.boundaries, c.fluid, c.dt.value, initial, limits)?)) };
    match (choice, backend_factory()) {
        (Some(Choice::Cpu), _) => Ok((cpu()?, None)),
        (Some(Choice::Device), None) => {
            Err(EngineError::Params("this build has no GPU backend for finite-volume fluid steps: solve on the CPU (`backend: \"cpu\"`)".into()))
        }
        (Some(Choice::Device), Some(make)) => Ok((make(&c.mesh, &c.boundaries, c.fluid, c.dt.value, initial, limits)?, None)),
        (None, None) => Ok((cpu()?, None)),
        (None, Some(make)) => match make(&c.mesh, &c.boundaries, c.fluid, c.dt.value, initial, limits) {
            Ok(s) => Ok((s, None)),
            Err(e @ (fieldcraft_fv::Error::NotSupported(_) | fieldcraft_fv::Error::Limit(_))) => {
                Ok((cpu()?, Some(format!("solved on the CPU: the GPU cannot take this case ({e})"))))
            }
            Err(e) => Err(e.into()),
        },
    }
}

/// When the history is sampled and the frames are kept, in steps.
struct Schedule {
    every: u64,
    frames: Vec<u64>,
}

impl Schedule {
    fn new(c: &FvCase, steps: u64) -> Result<Schedule> {
        let dt = c.dt.value;
        // Samples per convective time of the reference, or evenly over the run without one.
        let by_reference = c.reference.map(|r| ((r.length / r.speed) / (SAMPLES_PER_CONVECTIVE_TIME * dt)).floor());
        let every = match by_reference {
            Some(k) if k.is_finite() && k >= 1.0 => k as u64,
            Some(_) => 1,
            None => steps.div_ceil(MAX_HISTORY_SAMPLES).max(1),
        }
        .max(steps.div_ceil(MAX_HISTORY_SAMPLES));
        let (count, from) = (u64::from(c.frames), c.frames_from);
        let first = (from / dt).round().clamp(0.0, steps as f64) as u64;
        let mut frames: Vec<u64> = (0..=count).map(|i| first + (steps - first) * i / count.max(1)).collect();
        frames.dedup();
        Ok(Schedule { every, frames })
    }

    /// The next step after `done` with a sample or a frame.
    fn next_event(&self, done: u64) -> u64 {
        let sample = (done / self.every + 1) * self.every;
        let frame = self.frames.iter().copied().find(|&f| f > done).unwrap_or(u64::MAX);
        sample.min(frame)
    }

    fn is_sample(&self, step: u64) -> bool {
        step.is_multiple_of(self.every)
    }

    fn is_frame(&self, step: u64) -> bool {
        self.frames.binary_search(&step).is_ok()
    }
}

/// Each probe point and the cell whose centre is nearest it.
fn probe_cells(c: &FvCase) -> Vec<([f64; 3], Option<usize>)> {
    let centres = c.mesh.centres();
    c.probes
        .iter()
        .map(|&p| {
            let d2 = |x: &[f64; 3]| (0..3).map(|i| (x[i] - p[i]) * (x[i] - p[i])).sum::<f64>();
            let nearest = centres.iter().enumerate().min_by(|a, b| d2(a.1).total_cmp(&d2(b.1))).map(|(i, _)| i);
            (p, nearest)
        })
        .collect()
}

/// One history sample: the force on every wall group and the fields at the probes.
fn record(e: &Evaluator, state: &State, walls: &[(String, u16)], probes: &[([f64; 3], Option<usize>)], h: &mut FvHistory) -> Result<()> {
    h.times.push(state.time);
    for ((_, patch), group) in walls.iter().zip(&mut h.groups) {
        let f = e.wall_force(state, &[*patch], group.about)?;
        group.forces.push(f.total());
        group.moments.push(f.total_moment());
    }
    let fluid = e.fluid();
    for ((_, cell), probe) in probes.iter().zip(&mut h.probes) {
        let (u, p) = match cell {
            Some(i) => (state.velocity(*i), fluid.pressure(state.density.get(*i).copied().unwrap_or(f64::NAN))),
            None => ([f64::NAN; 3], f64::NAN),
        };
        probe.velocity.push(u.map(|x| x as f32));
        probe.pressure.push(p as f32);
    }
    Ok(())
}

/// A frame of the cell fields in single precision: velocity and gauge pressure.
fn frame_of(state: &State, fluid: &fieldcraft_fv::step::Fluid) -> FvFrame {
    let n = state.density.len();
    FvFrame {
        time: state.time,
        velocity: (0..n).map(|i| state.velocity(i).map(|x| x as f32)).collect(),
        pressure: state.density.iter().map(|r| fluid.pressure(*r) as f32).collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fv::case::tests::{channel, flow, region, row, wake, with_flow};
    use fieldcraft_model::RegionCondition;
    use serde_json::json;

    /// A 2D channel runs on the CPU to its end: every step taken, the frames from t = 0, the walls' force sampled
    /// from t = 0, all finite.
    #[test]
    fn a_channel_runs_to_its_end_on_the_cpu() {
        let s = channel([8, 4, 1]);
        let run = solve(&s.model, "Flow", &Options { backend: Some(Choice::Cpu), max_steps: None }).unwrap();
        let r = &run.result;
        assert_eq!(r.stop, StopReason::Completed {});
        assert_eq!(r.stats.backend, "cpu");
        let dt = r.stats.dt;
        assert_eq!(r.stats.steps, (1.0 / dt).ceil() as u64);
        assert_eq!(r.frames.len(), 11);
        assert_eq!(r.frames.first().map(|f| f.time), Some(0.0));
        assert!((r.frames.last().map_or(0.0, |f| f.time) - r.stats.steps as f64 * dt).abs() <= dt * 1e-9);
        assert_eq!(r.history.groups.len(), 1, "{:?}", r.history.groups.iter().map(|g| &g.name).collect::<Vec<_>>());
        assert_eq!(r.history.times.first(), Some(&0.0));
        assert!(r.history.groups.iter().all(|g| g.forces.iter().flatten().all(|x| x.is_finite())));
        assert!(r.frames.iter().all(|f| f.velocity.iter().flatten().all(|x| x.is_finite())));
        assert!(r.reference.is_some(), "a 2D channel with an inflow has a reference");
    }

    /// A probe takes the cell whose centre is nearest it, and its history follows the samples.
    #[test]
    fn a_probe_follows_its_nearest_cell() {
        let mut f = flow(None, None);
        f.probes = vec![[1.1, 0.9, 0.05]];
        let r = region(vec![
            row("left", RegionCondition::Inflow { velocity: [1.0, 0.0, 0.0], gust: None }),
            row("right", RegionCondition::Outflow { pressure: 0.0 }),
        ]);
        let s = with_flow(wake([8, 4, 1]), r, f);
        let run = solve(&s.model, "Flow", &Options { backend: Some(Choice::Cpu), max_steps: None }).unwrap();
        let p = &run.result.history.probes[0];
        assert!(p.cell.is_some());
        assert_eq!(p.velocity.len(), run.result.history.times.len());
    }

    /// solve.fluid routes a finite-volume step to this solver; a step cap below the run's need is refused before it starts.
    #[test]
    fn solve_fluid_runs_a_finite_volume_step() {
        let mut s = channel([8, 4, 1]);
        let reply = s.execute("solve.fluid", &json!({"step": "Flow", "backend": "cpu"})).unwrap();
        assert_eq!(reply["solver"], "finite_volume", "{reply}");
        assert_eq!(reply["stop"]["reason"], "completed", "{reply}");
        let (stored, _) = s.latest_result("Flow").expect("the run is kept");
        assert!(matches!(stored.as_ref(), crate::StepResult::FluidFv(r) if r.stop == StopReason::Completed {}));
        assert!(s.execute("solve.fluid", &json!({"step": "Flow", "backend": "cpu", "max_steps": 1})).is_err());
        assert!(s.execute("solve.fluid", &json!({"step": "Flow", "backend": "warp"})).is_err());
    }
}
