//! A short run that measures what a whole one will take: a few steps on the backend the run would use, timed, and one
//! of each kind of read the run makes (history sample, frame, monitor sample), then everything is discarded.
//!
//! The projection is a sum: preparing the flow, the steps at the measured rate, and every read at its measured cost.
//! Nothing is fitted and no speed is assumed. The size of the last checkpoint needs no timing: it follows from the
//! setup, and [`crate::checkpoint`] and [`crate::steady`] count it beside the code that writes it.

use web_time::Instant;

use crate::backend::{Backend, Choice, backend};
use crate::checkpoint::{Counter, final_state_bytes};
use crate::flow::Flow;
use crate::setup::{Obstacle, Setup};
use crate::solve::{CHUNK, MAX_HISTORY, checkpointable, frame};
use crate::steady::Monitor;
use crate::validity::{Sample, Sampler};
use crate::{Error, Limits, Result};

/// Steps measured when the caller names no number: one full chunk of the time loop.
pub const DEFAULT_STEPS: u64 = CHUNK;
/// Most steps a calibration may be asked for.
pub const MAX_STEPS: u64 = 1000;
/// Most wall time its steps may take, in seconds: past it the rate comes from the steps done.
pub const MAX_SECONDS: f64 = 20.0;
/// Steps taken before the measured ones: they fill the caches and wake the threads or the device.
const WARM_UP: u64 = 4;

/// What a calibration may spend.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Budget {
    /// Steps to measure, 1 to [`MAX_STEPS`].
    pub steps: u64,
    /// Wall time for the steps, in seconds; no further chunk starts once the next would pass it.
    pub seconds: f64,
}

impl Default for Budget {
    fn default() -> Self {
        Budget { steps: DEFAULT_STEPS, seconds: MAX_SECONDS }
    }
}

/// How often the whole run makes one kind of read, and what one took (seconds).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Read {
    pub count: u64,
    pub seconds: f64,
}

impl Read {
    fn total(&self) -> f64 {
        self.count as f64 * self.seconds
    }
}

/// What a calibration measured, and the whole run it stands for.
#[derive(Debug, Clone, PartialEq)]
pub struct Calibration {
    /// What stepped the flow, as [`crate::FluidStats::backend`].
    pub backend: String,
    /// Steps measured: fewer than asked when the time ran out.
    pub steps: u64,
    pub fluid_cells: usize,
    /// One time step, in seconds.
    pub step_seconds: f64,
    /// Preparing the flow and the backend, in seconds.
    pub prepare_seconds: f64,
    /// The steps the whole run plans; a steady rule may stop it sooner.
    pub planned_steps: u64,
    /// Readings of the wall forces, of two consecutive steps for every history and monitor sample; a step that is in
    /// two samples is read once. With a steady rule, one more before the first step.
    pub forces: Read,
    /// History samples: the zones' flows, the heats and the free surface's extent.
    pub history: Read,
    /// Output frames, the initial one included.
    pub frames: Read,
    /// The fields read once more at the end, for the spread of the density.
    pub density: Read,
    /// Samples of the steady rule's monitors.
    pub monitor: Read,
    /// Measurements of the density and Mach extrema on the fields read for the others.
    pub validity: Read,
    /// The solver state in the last checkpoint of a run that goes to its planned end, in bytes; none unless asked for.
    pub checkpoint_state_bytes: Option<u64>,
}

impl Calibration {
    pub fn cell_updates_per_second(&self) -> f64 {
        self.fluid_cells as f64 / self.step_seconds
    }

    /// The whole run's wall time, without what a checkpoint's disk takes.
    pub fn projected_seconds(&self) -> f64 {
        let reads =
            self.forces.total() + self.history.total() + self.frames.total() + self.density.total() + self.monitor.total() + self.validity.total();
        self.prepare_seconds + self.planned_steps as f64 * self.step_seconds + reads
    }
}

/// Measure the fluid step `step` as [`crate::solve_fluid_on`] would solve it, refused where that is. With `checkpoint`,
/// size its checkpoints too (CPU only, as they are).
pub fn calibrate(
    model: &fieldcraft_model::Model,
    step: Option<&str>,
    obstacles: &[Obstacle],
    limits: &Limits,
    choice: Choice,
    budget: Budget,
    checkpoint: bool,
) -> Result<Calibration> {
    if !(1..=MAX_STEPS).contains(&budget.steps) {
        return Err(Error::Invalid(format!("a calibration takes 1 to {MAX_STEPS} steps, not {}", budget.steps)));
    }
    let start = Instant::now();
    let setup = Setup::new(model, step, obstacles, limits)?;
    crate::memory::Memory::of(&setup, choice)?.check(limits)?;
    if checkpoint {
        checkpointable(&setup)?;
    }
    let flow = Flow::new(&setup, obstacles)?;
    if flow.fluid_cells() == 0 {
        return Err(Error::Invalid("there is nothing to calibrate: no cell of the box is fluid".into()));
    }
    let mut flow = backend(choice, flow, &setup)?;
    let prepare_seconds = start.elapsed().as_secs_f64();
    measure(&setup, flow.as_mut(), budget, prepare_seconds, checkpoint)
}

fn timed<R>(f: impl FnOnce() -> Result<R>) -> Result<(f64, R)> {
    let start = Instant::now();
    let r = f()?;
    Ok((start.elapsed().as_secs_f64(), r))
}

fn measure(setup: &Setup, flow: &mut dyn Backend, budget: Budget, prepare_seconds: f64, checkpoint: bool) -> Result<Calibration> {
    let total = setup.steps;
    let every = total.div_ceil(MAX_HISTORY).max(1);
    let frames = u64::from(setup.frames).min(total).max(1);
    let mut monitor = Monitor::new(setup, flow)?;
    let sample = monitor.as_ref().map(|m| m.setup.sample);
    // The chunks the run would take, up to its next event.
    let chunk = CHUNK.min(every).min((total / frames).max(1)).min(sample.unwrap_or(CHUNK));

    fieldcraft_model::progress::stage("Calibration", Some((WARM_UP + budget.steps) as f64), "");
    let start = Instant::now();
    let left = || budget.seconds - start.elapsed().as_secs_f64();
    let mut one = 0.0;
    for k in 1..=WARM_UP {
        fieldcraft_model::progress::check()?;
        one = timed(|| flow.advance(1))?.0;
        fieldcraft_model::progress::count(k as f64);
        if left() < one {
            break;
        }
    }
    // The steps between the run's readings of the wall forces, each of which it reaches by a step of its own.
    let sampled = every.min(sample.unwrap_or(every)).max(1);
    let (mut steps, mut seconds) = (0, 0.0);
    while steps < budget.steps {
        fieldcraft_model::progress::check()?;
        let per_step = if steps > 0 { seconds / steps as f64 } else { one };
        let fits = if per_step > 0.0 { (left() / per_step).max(0.0) as u64 } else { u64::MAX };
        let n = chunk.min(sampled - steps % sampled).min(budget.steps - steps).min(fits);
        if n == 0 {
            break;
        }
        let split = n > 1 && (steps + n).is_multiple_of(sampled);
        let advance = || {
            if split {
                flow.advance(n - 1)?;
            }
            flow.advance(if split { 1 } else { n })
        };
        seconds += timed(advance)?.0;
        steps += n;
        fieldcraft_model::progress::count((WARM_UP + steps) as f64);
    }
    // Out of time before a measured chunk: the last warm-up step is the measurement.
    if steps == 0 {
        (steps, seconds) = (1, one);
    }
    let step_seconds = seconds / steps as f64;
    if step_seconds <= 0.0 {
        return Err(Error::Invalid(format!("the clock did not see {steps} steps pass: calibrate with more of them (at most {MAX_STEPS})")));
    }

    // The reads after the last step, which take no further one. The forces come first: a device keeps what it read for them.
    let (force_seconds, forces) = timed(|| flow.forces())?;
    let (history_seconds, ()) = timed(|| {
        flow.zones()?;
        flow.heat()?;
        flow.radiated()?;
        flow.liquid_extent();
        Ok(())
    })?;
    // The run measures the validity of only some of the fields it reads, so that is timed on its own: a frame is read here
    // with a sampler that has its step already.
    let mut measured = Sampler::new(total);
    measured.samples.push(Sample::default());
    let (frame_seconds, _) = timed(|| frame(setup, flow, 0, &mut measured))?;
    let (density_seconds, end) = timed(|| flow.fields())?;
    let mut validity = Sampler::new(total);
    let (validity_seconds, ()) = timed(|| validity.observe(0, &end, &|c| flow.is_fluid(c), true))?;
    // With no liquid to measure nothing is recorded, and every read is looked through again.
    let validity_count =
        if validity.samples.is_empty() { frames + 2 + sample.map_or(0, |s| total / s + 1) } else { Sampler::planned(total, frames, sample, true) };
    let mut monitor_seconds = 0.0;
    if let Some(m) = monitor.as_mut() {
        // The first sample only fills the window.
        m.sample(setup, flow, 0, &forces)?;
        let at = m.setup.sample;
        monitor_seconds = timed(|| m.sample(setup, flow, at, &forces))?.0;
    }
    let checkpoint_state_bytes = if checkpoint {
        let mut counter = Counter::default();
        flow.checkpoint(&mut counter)?;
        Some(counter.bytes.saturating_add(final_state_bytes(setup, flow, monitor.as_ref(), !validity.samples.is_empty())))
    } else {
        None
    };
    Ok(Calibration {
        backend: flow.name(),
        steps,
        fluid_cells: flow.fluid_cells(),
        step_seconds,
        prepare_seconds,
        planned_steps: total,
        forces: Read { count: force_reads(total, every, sample) + u64::from(sample.is_some()), seconds: force_seconds },
        history: Read { count: total.div_ceil(every), seconds: history_seconds },
        frames: Read { count: frames + 1, seconds: frame_seconds },
        density: Read { count: 1, seconds: density_seconds },
        monitor: Read { count: sample.map_or(0, |s| total / s + 1), seconds: monitor_seconds },
        validity: Read { count: validity_count, seconds: validity_seconds },
        checkpoint_state_bytes,
    })
}

/// The steps whose wall forces the run reads: each step from 1 to `total` that is a multiple of `every` or of `sample`,
/// or the last, and the step before it. A step read as both is read once: the backend keeps what it read.
fn force_reads(total: u64, every: u64, sample: Option<u64>) -> u64 {
    let due = |k: u64| k == total || k.is_multiple_of(every.max(1)) || sample.is_some_and(|s| k.is_multiple_of(s.max(1)));
    (1..=total).filter(|k| due(*k) || (*k < total && due(k + 1))).count() as u64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_step_read_for_two_samples_is_read_once() {
        // Every step sampled: one read each. Every second one: each has its own step before it.
        assert_eq!((force_reads(60, 1, None), force_reads(60, 2, None)), (60, 60));
        // Two reads for each of six samples; the last step, no multiple of ten, adds two more.
        assert_eq!((force_reads(60, 10, None), force_reads(67, 10, None)), (12, 14));
        // Steps 4, 5, 8, 10, 12, 15, 16 and 20 of 20, and the steps before them.
        assert_eq!(force_reads(20, 5, Some(4)), 14);
        // The first step has none before it.
        assert_eq!(force_reads(1, 1, Some(1)), 1);
    }
}
