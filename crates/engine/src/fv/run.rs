//! A finite-volume fluid step solved: its case stepped on the GPU when one is registered and the case runs there,
//! else on the CPU, to its end time, keeping evenly spaced frames of the cell fields and, at a fixed interval, the
//! force on every wall patch and the fields at the probe points. Forces are evaluated on the host from the state at
//! each sample (`fieldcraft_fv::step::Evaluator`), so both backends report them the same way.

use std::sync::Arc;

use fieldcraft_fv::Limits;
use fieldcraft_fv::backend::{Choice, Stepper, backend_factory};
use fieldcraft_fv::result::{ForceGroup, FvFrame, FvHistory, FvResult, FvStats, MonitorSeries, ProbeHistory, StopReason};
use fieldcraft_fv::shedding::shedding;
use fieldcraft_fv::step::{Evaluator, Solver, State, VISCOUS_NUMBER_LIMIT};
use fieldcraft_model::Model;
use fieldcraft_model::progress::{self, MAX_LIVE_ITEMS, Series};

use super::case::{CONVECTIVE_NUMBER, FvCase, PatchKind, SPEED_FACTOR, TwoD, case};
use crate::{EngineError, Result};

/// History samples per convective time L/U of the reference (the cylinder example's SAMPLES_PER_TIME): a shedding
/// period at St 0.2 is 250 samples.
pub const SAMPLES_PER_CONVECTIVE_TIME: f64 = 50.0;
/// Most history samples one run keeps: a work and memory cap (at most a few dozen bytes per sample and group).
pub const MAX_HISTORY_SAMPLES: u64 = 1_000_000;

/// Strouhal estimates one run makes at most: each is a pass over the history so far.
pub const STROUHAL_ESTIMATES: u64 = 200;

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
    /// Wall time of the run (s) and per cell-step (ns): reported, never stored (the stored result is bit-reproducible).
    pub seconds: f64,
    pub ns_per_cell_step: f64,
    pub notice: Option<String>,
}

/// Solves finite-volume step `step` of `model`, reporting its progress on the thread's live channel
/// (`fieldcraft_model::progress`).
pub fn solve(model: &Model, step: &str, options: &Options) -> Result<Run> {
    let started = web_time::Instant::now();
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
    let pressure_solve = stepper.pressure_solve();
    let mut watch = Watch::new(&c, steps, schedule.every, &stepper.name(), pressure_solve)?;
    let labels = Arc::new(c.cells.clone());
    let mut frames = Vec::new();
    progress::stage("Fluid steps", Some(steps as f64), "");
    let mut stop = StopReason::Completed {};
    let mut done = 0u64;
    // The initial field: sampled, and kept as a frame when the frames start at 0.
    let start = stepper.state()?;
    record(&evaluator, &start, &walls, &probes, &mut history)?;
    watch.sample(&start, &history, false);
    if schedule.is_frame(0) {
        frames.push(frame_of(&evaluator, &start, &c)?);
        watch.preview(&evaluator, &start, &labels);
    }
    while done < steps {
        let next = schedule.next_event(done).min(steps);
        match stepper.advance(next - done) {
            Ok(()) => {}
            Err(fieldcraft_fv::Error::Cancelled) => {
                progress::live_stop("cancelled", watch.time, None);
                return Err(EngineError::FiniteVolume(fieldcraft_fv::Error::Cancelled));
            }
            Err(e) => {
                stop = StopReason::Unstable { step: stepper.steps_done(), detail: e.to_string() };
                break;
            }
        }
        done = next;
        progress::count(done as f64);
        let sample = schedule.is_sample(done);
        let frame = schedule.is_frame(done);
        if !(sample || frame) {
            continue;
        }
        let state = stepper.state()?;
        watch.advanced(done, state.time);
        if sample {
            record(&evaluator, &state, &walls, &probes, &mut history)?;
            watch.sample(&state, &history, done == steps);
        }
        if frame {
            frames.push(frame_of(&evaluator, &state, &c)?);
            watch.preview(&evaluator, &state, &labels);
        }
    }
    let taken = stepper.steps_done();
    let seconds = started.elapsed().as_secs_f64();
    let stats = FvStats {
        cells: c.cells.len() as u64,
        steps: taken,
        dt,
        sound_speed: c.fluid.sound_speed,
        mach: c.reference.map_or(f64::NAN, |r| r.speed / c.fluid.sound_speed),
        line_bound: pressure_solve.0,
        sweeps: pressure_solve.1 as u64,
        backend: stepper.name(),
    };
    let ns_per_cell_step = if taken > 0 && !c.cells.is_empty() { seconds * 1e9 / (c.cells.len() as f64 * taken as f64) } else { f64::NAN };
    let (reason, detail) = match &stop {
        StopReason::Unstable { detail, .. } => (stop.name(), Some(detail.as_str())),
        other => (other.name(), None),
    };
    progress::live_stop(reason, watch.time, detail);
    let result = FvResult {
        step: step.to_string(),
        cells: c.cells.clone(),
        nodes: corner_nodes(model, &c.cells),
        frames,
        history,
        reference: c.reference,
        stats,
        monitors: watch.monitors(),
        warnings: watch.warnings,
        stop,
    };
    result.check()?;
    Ok(Run { result, seconds, ns_per_cell_step, notice })
}

/// What the run reports as it goes (series, facts, warnings, the vorticity preview) on the live channel, and keeps for
/// the result: the same series and the same thinning, each warning once.
struct Watch<'a> {
    case: &'a FvCase,
    series: Vec<Series>,
    warnings: Vec<String>,
    /// Convective number, mass drift and kinetic energy past their limits, warned once each.
    warned: [bool; 3],
    /// Cell size for the convective number: volume over the largest face area.
    size: Vec<f64>,
    mass0: f64,
    volume: f64,
    /// The first wall group's lift force and force magnitude per sample (the Strouhal estimate).
    lift: Vec<f64>,
    magnitude: Vec<f64>,
    /// History samples between Strouhal estimates (each costs a pass over the history).
    strouhal_every: u64,
    samples: u64,
    time: f64,
}

impl<'a> Watch<'a> {
    fn new(c: &'a FvCase, steps: u64, every: u64, device: &str, (rho, k): (f64, usize)) -> Result<Watch<'a>> {
        let mesh = &c.mesh;
        let size = (0..mesh.cells())
            .map(|i| {
                let largest = mesh
                    .faces_of(i)
                    .iter()
                    .filter_map(|&f| mesh.faces().get(f as usize))
                    .map(|f| f.area.iter().map(|x| x * x).sum::<f64>().sqrt())
                    .fold(0.0, f64::max);
                mesh.volumes().get(i).copied().unwrap_or(f64::NAN) / largest
            })
            .collect();
        let volume: f64 = mesh.volumes().iter().sum();
        let mass0 = mesh.volumes().iter().map(|v| v * c.fluid.density).sum();
        let viscous = Solver::viscous_time_step(mesh, &c.boundaries, &c.fluid)?;
        let viscous_number = if viscous.is_finite() { c.dt.value / viscous * VISCOUS_NUMBER_LIMIT } else { 0.0 };
        let cells = c.cells.len() as u64;
        progress::live_set(|l| {
            (l.time, l.end_time, l.steps, l.total_steps, l.cells) = (0.0, c.end_time, 0, steps, cells);
            l.device = device.to_string();
        });
        progress::live_fact("line_bound", "Line bound ρ", rho, None);
        progress::live_fact("sweeps", "Sweeps per solve", k as f64, None);
        progress::live_fact("viscous_number", "Viscous number", viscous_number, None);
        progress::live_fact("mach", "Mach number", c.reference.map_or(f64::NAN, |r| r.speed / c.fluid.sound_speed), None);
        progress::live_fact("time_step", "Time step", c.dt.value, Some("time"));
        let samples = steps.div_ceil(every).max(1);
        Ok(Watch {
            case: c,
            series: Vec::new(),
            warnings: Vec::new(),
            warned: [false; 3],
            size,
            mass0,
            volume,
            lift: Vec::new(),
            magnitude: Vec::new(),
            strouhal_every: samples.div_ceil(STROUHAL_ESTIMATES).max(1),
            samples: 0,
            time: 0.0,
        })
    }

    fn advanced(&mut self, steps: u64, time: f64) {
        self.time = time;
        progress::live_set(|l| (l.steps, l.time) = (steps, time));
    }

    fn point(&mut self, id: &str, label: &str, quantity: Option<&str>, t: f64, v: f64) {
        progress::live_point(id, label, quantity, t, v);
        let at = match self.series.iter().position(|s| s.id == id) {
            Some(at) => at,
            None if self.series.len() < MAX_LIVE_ITEMS => {
                self.series.push(Series::new(id, label, quantity));
                self.series.len() - 1
            }
            None => return,
        };
        if let Some(s) = self.series.get_mut(at) {
            s.push(t, v);
        }
    }

    fn warn(&mut self, which: usize, t: f64, text: String) {
        if !self.warned.get(which).copied().unwrap_or(true) {
            self.warned[which] = true;
            progress::live_warn(t, &text);
            self.warnings.push(format!("t = {t:.6} s: {text}"));
        }
    }

    /// The newest history sample: coefficients per wall group, kinetic energy, mass drift, the convective number and,
    /// at a fixed spacing of samples and at the last, the Strouhal number.
    fn sample(&mut self, state: &State, history: &FvHistory, last: bool) {
        let (c, t) = (self.case, state.time);
        self.time = t;
        if let Some(r) = &c.reference {
            let mut lift_taken = false;
            for g in &history.groups {
                let Some(force) = g.forces.last() else { continue };
                let (cd, cl) = r.coefficients(*force);
                self.point(&format!("c_d:{}", g.name), &format!("C_d {}", g.name), None, t, cd);
                self.point(&format!("c_l:{}", g.name), &format!("C_l {}", g.name), None, t, cl);
                if !lift_taken {
                    lift_taken = true;
                    self.lift.push(force.iter().zip(r.lift).map(|(a, b)| a * b).sum());
                    self.magnitude.push(force.iter().map(|a| a * a).sum::<f64>().sqrt());
                }
            }
        }
        let (mut energy, mut mass, mut cfl) = (0.0, 0.0, 0.0_f64);
        for (i, ((rho, m), v)) in state.density.iter().zip(&state.momentum).zip(c.mesh.volumes()).enumerate() {
            let speed2 = m.iter().map(|x| x * x).sum::<f64>() / (rho * rho);
            energy += 0.5 * rho * speed2 * v;
            mass += rho * v;
            cfl = cfl.max(speed2.sqrt() * c.dt.value / self.size.get(i).copied().unwrap_or(f64::NAN));
        }
        let drift = (mass - self.mass0) / self.mass0;
        self.point("kinetic_energy", "Kinetic energy", Some("energy"), t, energy);
        self.point("mass_drift", "Mass drift", None, t, drift);
        self.point("cfl", "Convective number", None, t, cfl);
        if cfl > CONVECTIVE_NUMBER {
            self.warn(0, t, format!("the convective number {cfl:.3} is above {CONVECTIVE_NUMBER}, outside the stability region of the step pair"));
        }
        if let Some(r) = &c.reference {
            let mach2 = (r.speed / c.fluid.sound_speed).powi(2);
            if drift.abs() > mach2 {
                self.warn(
                    1,
                    t,
                    format!(
                        "the mass drifted by {drift:.3e} of its start, more than Ma² = {mach2:.3e}: density variations of the weakly compressible model are O(Ma²), so mass is leaving or entering"
                    ),
                );
            }
            let peak = 0.5 * c.fluid.density * (SPEED_FACTOR * r.speed).powi(2) * self.volume;
            if energy > peak {
                self.warn(
                    2,
                    t,
                    format!(
                        "the kinetic energy {energy:.3e} J is above {peak:.3e} J: every cell is faster than {SPEED_FACTOR} times the reference speed"
                    ),
                );
            }
            if self.lift.len() == history.times.len()
                && self.magnitude.len() == history.times.len()
                && (self.samples.is_multiple_of(self.strouhal_every) || last)
                && let Some(s) = shedding(&history.times, &self.lift, &self.magnitude, c.ramp.value)
            {
                self.point("strouhal", "Strouhal number", None, t, s.frequency * r.length / r.speed);
            }
        }
        self.samples += 1;
    }

    /// The vorticity per cell (2D: the component along the normal of the one-cell-deep mesh; 3D: the magnitude) as the
    /// live preview. A state the evaluator refuses leaves the last preview.
    fn preview(&mut self, e: &Evaluator, state: &State, labels: &Arc<Vec<u32>>) {
        let Ok(values) = vorticity(e, state, self.case.two_dimensional.as_ref()) else { return };
        progress::live_preview("vorticity", state.time, labels, values);
    }

    fn monitors(&self) -> Vec<MonitorSeries> {
        self.series
            .iter()
            .map(|s| MonitorSeries {
                id: s.id.clone(),
                times: s.points.iter().map(|p| p[0]).collect(),
                values: s.points.iter().map(|p| p[1]).collect(),
            })
            .collect()
    }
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
    /// Steps between history samples.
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

/// The labels of the nodes of `cells` (model element labels), ascending and without repeats.
fn corner_nodes(model: &Model, cells: &[u32]) -> Vec<u32> {
    let mut nodes: Vec<u32> = cells.iter().filter_map(|l| model.element(*l)).flat_map(|e| e.nodes.iter().copied()).collect();
    nodes.sort_unstable();
    nodes.dedup();
    nodes
}

/// The vorticity per cell (2D: the component along the normal of the one-cell-deep mesh; else the magnitude).
fn vorticity(e: &Evaluator, state: &State, two_d: Option<&TwoD>) -> Result<Vec<f32>> {
    let gradients = e.velocity_gradients(state)?;
    // g[k] is ∇u_k, so ω = ∇×u has the components below.
    Ok(gradients
        .iter()
        .map(|g| {
            let w = [g[2][1] - g[1][2], g[0][2] - g[2][0], g[1][0] - g[0][1]];
            match two_d {
                Some(d) => (0..3).map(|i| w[i] * d.normal[i]).sum::<f64>() as f32,
                None => w.iter().map(|x| x * x).sum::<f64>().sqrt() as f32,
            }
        })
        .collect())
}

/// A frame of the cell fields in single precision: velocity, gauge pressure and vorticity.
fn frame_of(e: &Evaluator, state: &State, c: &FvCase) -> Result<FvFrame> {
    let n = state.density.len();
    Ok(FvFrame {
        time: state.time,
        velocity: (0..n).map(|i| state.velocity(i).map(|x| x as f32)).collect(),
        pressure: state.density.iter().map(|r| c.fluid.pressure(*r) as f32).collect(),
        vorticity: vorticity(e, state, c.two_dimensional.as_ref())?,
    })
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

    /// A run reports on the live channel: its facts, series, a preview of one value per cell and its stop; the result keeps
    /// the same series.
    #[test]
    fn a_run_reports_live() {
        let s = channel([8, 4, 1]);
        let p = progress::Progress::new();
        let run = progress::scoped(Some(p.clone()), || solve(&s.model, "Flow", &Options { backend: Some(Choice::Cpu), max_steps: None })).unwrap();
        let (live, r) = (p.live(), &run.result);
        assert_eq!((live.steps, live.device.as_str()), (live.total_steps, "cpu"));
        assert_eq!(live.steps, r.stats.steps);
        assert_eq!(live.cells, r.cells.len() as u64);
        for id in ["kinetic_energy", "mass_drift", "cfl"] {
            assert!(live.series.iter().any(|s| s.id == id && !s.points.is_empty()), "{id}");
        }
        assert!(live.facts.iter().any(|f| f.id == "line_bound" && f.value > 0.0) && live.facts.iter().any(|f| f.id == "sweeps"));
        let preview = live.preview.as_ref().unwrap();
        assert_eq!((preview.field.as_str(), preview.values.len(), preview.labels.len()), ("vorticity", r.cells.len(), r.cells.len()));
        assert_eq!(live.stop.as_ref().map(|s| s.reason.as_str()), Some("completed"));
        assert_eq!(r.monitors.len(), live.series.len());
        for (m, l) in r.monitors.iter().zip(&live.series) {
            let points: Vec<[f64; 2]> = m.times.iter().zip(&m.values).map(|(t, v)| [*t, *v]).collect();
            assert_eq!((&m.id, &points), (&l.id, &l.points));
        }
        assert!(run.seconds > 0.0 && run.ns_per_cell_step > 0.0 && r.stats.line_bound > 0.0 && r.stats.sweeps > 0);
    }

    /// Two runs of one case store the same result, bit for bit (wall time stays out of it).
    #[test]
    fn two_runs_store_equal_results() {
        let s = channel([8, 4, 1]);
        let o = Options { backend: Some(Choice::Cpu), max_steps: None };
        assert_eq!(solve(&s.model, "Flow", &o).unwrap().result, solve(&s.model, "Flow", &o).unwrap().result);
    }
}
