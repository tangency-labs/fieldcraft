//! Running a fluid step: the time loop, output frames and force histories, in model units.

use fieldcraft_model::Model;

use crate::backend::{Backend, Choice, Fields};
use crate::flow::Flow;
use crate::setup::{Obstacle, Setup};
use crate::steady::{Monitor, SteadyReport, StopReason};
use crate::voxel::Grid;
use crate::{Error, Limits, Result};

/// Most samples a force history keeps; longer runs record every k-th step.
pub const MAX_HISTORY: u64 = 10_000;

/// A relative density variation above this at the end of a run is reported.
pub const COMPRESSIBILITY_WARNING: f64 = 0.01;

/// A free surface's relative mass error above this at the end of a run is reported (the scheme
/// conserves mass to round-off: a few 1e-13 over a long run).
pub const MASS_ERROR_WARNING: f64 = 1.0e-9; // unit-factors: a relative mass error, not a conversion

/// The velocity and pressure field at one time, per cell (index `i + nx (j + ny k)`; zero in
/// solid cells). Stored in single precision: output for display and probing.
#[derive(Debug, Clone, Default, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Frame {
    pub time: f64,
    pub step: u64,
    pub velocity: Vec<[f32; 3]>,
    /// Gauge pressure.
    pub pressure: Vec<f32>,
    /// Temperature above [`FluidResult::temperature_reference`] (the lattice's scale, see
    /// [`crate::setup::ThermalSetup`]; [`FluidResult::temperatures`] gives kelvin), when the flow
    /// carries heat (empty otherwise).
    pub temperature: Vec<f32>,
    /// The fill level of every cell, 1 liquid to 0 gas, when the flow has a free surface (empty
    /// otherwise).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub fill: Vec<f32>,
    /// The density of every cell (kg/m³) when the result carries one: a compressible flow read
    /// from another solver. Empty otherwise: the fluid's reference density
    /// ([`crate::PortProperties::density`]) holds in every cell.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub density: Vec<f32>,
    /// The total fluid mass (density times volume): with a free surface the liquid's.
    pub mass: f64,
}

/// The heat the fluid gives one wall over time (power; positive into the wall).
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct HeatHistory {
    pub name: String,
    pub body: Option<String>,
    /// One value per [`FluidResult::history_times`].
    pub power: Vec<f64>,
}

/// A fan's, porous zone's or actuator disk's flow and pressure over time (model units).
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct ZoneHistory {
    pub name: String,
    /// Whether it is a fan (else a porous zone or actuator disk).
    pub fan: bool,
    /// Whether it is an actuator disk (else a fan when `fan` is true, or a porous zone).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub actuator_disk: bool,
    /// One value per [`FluidResult::history_times`]: the volume flow through it (along its axis;
    /// a fan's or actuator disk's along its thrust direction).
    pub flow: Vec<f64>,
    /// The static-pressure difference between the fluid cell layers just outside it (so it
    /// includes the wall friction over its thickness plus one cell): the drop across a porous
    /// zone, the rise across a fan or actuator disk.
    pub pressure: Vec<f64>,
    /// A fan's pressure rise from its curve or an actuator disk's imposed pressure rise
    /// `Δp = T / A_eff` at that time (empty for a porous zone).
    pub fan_rise: Vec<f64>,
    /// Its share of one zone of the whole model: ½ per symmetry plane it reaches, else 1.
    #[serde(default = "whole", skip_serializing_if = "is_whole")]
    pub share: f64,
}

/// A share of one part of the whole model: 1 for a part clear of every symmetry plane (and in
/// results saved before symmetry planes).
fn whole() -> f64 {
    1.0
}

/// Whether a saved part can omit its default share of one.
fn is_whole(share: &f64) -> bool {
    *share == 1.0
}

/// The liquid's extent and volume over time, with a free surface (one entry per
/// [`FluidResult::history_times`]).
#[derive(Debug, Clone, Default, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct SurfaceHistory {
    /// The lowest and highest cell-face coordinates along each axis of the cells at least half
    /// full: the liquid's bounding box (the box's lower corner twice when no cell is half full).
    pub min: Vec<[f64; 3]>,
    pub max: Vec<[f64; 3]>,
    /// The liquid's volume: the fill levels summed, times the cell volume.
    pub volume: Vec<f64>,
}

/// The force the fluid exerts on one wall over time.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct ForceHistory {
    /// `x_min` … for box faces, the face's persistent name for obstacle faces.
    pub name: String,
    /// The obstacle body, for obstacle faces.
    pub body: Option<String>,
    /// One value per [`FluidResult::history_times`].
    pub force: Vec<[f64; 3]>,
}

/// An obstacle that conducts heat: its cells, its power and how its heat capacity was scaled.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct SolidResult {
    pub body: String,
    /// Its cells (grid indices), in cell order.
    pub cells: Vec<u32>,
    /// The heat it generates in the box (model units): its power times `power_share`.
    pub power: f64,
    /// Its share of one body of the whole model, which its entered power is for: ½ per symmetry
    /// plane it reaches (it continues across the plane as its mirror image), else 1.
    #[serde(default = "whole", skip_serializing_if = "is_whole")]
    pub power_share: f64,
    /// The factor its heat capacity was scaled by for a steady state (1 otherwise).
    pub capacity_scale: f64,
    /// The highest temperature it may reach (kelvin), when the model gives one.
    pub limit: Option<f64>,
    /// The heat it radiates to the surroundings (power, positive leaving it), one value per
    /// [`FluidResult::history_times`]; empty when it does not radiate.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub radiated: Vec<f64>,
}

/// A conducting solid's highest temperature: the steady value of a run that reached steady
/// state (its last frame), else the highest over the run's frames.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Peak {
    /// Kelvin.
    pub temperature: f64,
    /// The time of the frame it is from.
    pub time: f64,
    /// Whether it is the steady value.
    pub steady: bool,
}

/// A conducting solid against its temperature limit.
#[derive(Debug, Clone, PartialEq)]
pub struct ComponentCheck {
    pub body: String,
    /// None without heat or without a cell.
    pub peak: Option<Peak>,
    /// Kelvin.
    pub limit: Option<f64>,
    /// The limit less the peak (negative: over the limit), with both.
    pub margin: Option<f64>,
    /// Whether the peak stays at or under the limit, with both.
    pub ok: Option<bool>,
}

/// A shear-dependent fluid's relaxation times in the run statistics.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ShearDependentTau {
    /// τ⁺ at the flow's characteristic shear rate (unbounded).
    pub characteristic: f64,
    /// `[τ_min, τ_max]`, the range each cell's own τ⁺ is held in.
    pub range: [f64; 2],
}

/// Run statistics.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct FluidStats {
    /// Sampled runtime diagnostics, not a validation certificate. Not encoded in legacy results.
    #[serde(skip)]
    pub validity: Option<Box<crate::validity::Report>>,
    pub cells: usize,
    pub fluid_cells: usize,
    pub steps: u64,
    pub time_step: f64,
    pub end_time: f64,
    /// τ⁺: the fluid's, or with a shear-dependent fluid the reference τ⁺ that sets τ⁻ (the one at
    /// the characteristic shear rate held within the cells' range), while each cell relaxes with
    /// its own.
    pub tau_plus: f64,
    pub tau_minus: f64,
    pub magic: f64,
    pub collision: fieldcraft_model::Collision,
    /// With a shear-dependent fluid: τ⁺ at the flow's characteristic shear rate, and the range
    /// `[τ_min, τ_max]` each cell's own τ⁺ is held in. Reported by the solve, not saved: the
    /// results encoding skips it (none when read back), so results saved before it read unchanged.
    #[serde(skip)]
    pub shear_dependent_tau: Option<ShearDependentTau>,
    /// The characteristic velocity (model units) and its lattice value.
    pub velocity: f64,
    pub lattice_velocity: f64,
    /// A Mach number, and which one it is. A lattice run holds its characteristic velocity's
    /// lattice Mach number (an estimate). A case read back from OpenFOAM has no lattice, so it holds
    /// the largest physical Mach number U/c over the cells read (c the local speed of sound).
    pub mach: f64,
    /// Fluid cells times steps.
    pub cell_updates: u64,
    /// What stepped the flow: `cpu`, or `gpu: <adapter>`.
    pub backend: String,
    /// The scalar lattice's relaxation time, with heat.
    pub tau_thermal: Option<f64>,
    /// With a turbulence model: the largest eddy viscosity over the fluid's own in the last step.
    pub eddy_viscosity_ratio: Option<f64>,
    /// With a phase change: the share of the fluid's volume frozen at the end (the mean over the
    /// fluid cells of the solid fraction). Reported by the solve, not saved: the results encoding
    /// skips it (none when read back), so results saved before it read unchanged.
    #[serde(skip)]
    pub frozen: Option<f64>,
    /// With a free surface: its mass balance and cell counts at the end, in model units of mass.
    /// Reported by the solve, not saved, like `frozen`.
    #[serde(skip)]
    pub free_surface: Option<FreeSurfaceStats>,
    /// With interpolated walls: how the obstacles' wall links bounced back. Reported by the solve,
    /// not saved, like `frozen`.
    #[serde(skip)]
    pub wall_links: Option<crate::flow::WallLinks>,
}

/// How a free surface fared over the run (masses in model units).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FreeSurfaceStats {
    pub initial_mass: f64,
    pub mass: f64,
    /// What the inlets injected over the run.
    pub injected: f64,
    /// `(mass − initial_mass − injected)` over the larger of the initial and injected mass: what
    /// the scheme lost or made, round-off when all is well.
    pub mass_error: f64,
    /// The share of the fluid cells' volume that is liquid at the end.
    pub fill: f64,
    pub liquid_cells: usize,
    pub interface_cells: usize,
    pub gas_cells: usize,
    /// Cells that filled and cells that emptied over the run.
    pub filled: u64,
    pub emptied: u64,
}

/// The result of a fluid step.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct FluidResult {
    /// Material properties when solved, for open-face transport.
    pub port_properties: Option<crate::PortProperties>,
    pub step: String,
    pub grid: Grid,
    /// Per cell: not fluid (inside an obstacle).
    pub solid: Vec<bool>,
    /// Per box face (in [`fieldcraft_model::BoxFace::ALL`] order): an inlet or outlet.
    pub open_faces: [bool; 6],
    /// The initial field and `frames` more, evenly spaced to the end.
    pub frames: Vec<Frame>,
    pub history_times: Vec<f64>,
    /// Every box wall and every obstacle face.
    pub forces: Vec<ForceHistory>,
    /// The heat every wall receives, with heat (empty otherwise), the same walls and times.
    pub heat: Vec<HeatHistory>,
    /// Final surface temperatures and heat flux on each side of every thin wall, saved with the
    /// results (format 7). Boxed to keep the result (and the results file's `Solved` enum) its size.
    #[serde(skip)]
    #[allow(clippy::box_collection)]
    pub baffles: Box<Vec<crate::baffle::BaffleResult>>,
    /// Every fan and porous zone, the same times.
    pub zones: Vec<ZoneHistory>,
    pub stats: FluidStats,
    pub warnings: Vec<String>,
    /// How the run to steady state went, when the step has a stop rule.
    pub steady: Option<SteadyReport>,
    /// What the frames' temperatures are above, in kelvin: the lattice's zero
    /// ([`crate::setup::ThermalSetup::zero`]) with heat, 0 without.
    pub temperature_reference: f64,
    /// The obstacles that conduct heat.
    pub solids: Vec<SolidResult>,
    /// The liquid's extent over time, with a free surface.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub surface: Option<SurfaceHistory>,
}

impl FluidResult {
    /// Whether a cell lies in the layer of an inlet or outlet face. A uniform (Zou–He) pressure
    /// outlet sets its layer's velocity from one pressure; where a wake still carries its
    /// pressure field there, the speed in that layer is distorted (#590; a convective outlet,
    /// [`crate::outlet`], carries the wake out), so the reported extremes leave these out.
    pub fn in_open_layer(&self, cell: usize) -> bool {
        let ijk = self.grid.coords(cell);
        fieldcraft_model::BoxFace::ALL.iter().zip(self.open_faces).any(|(f, open)| {
            let a = f.axis();
            open && ijk[a] == if f.is_max() { self.grid.cells[a].saturating_sub(1) } else { 0 }
        })
    }

    /// How many samples of the histories are evenly spaced: all of them, but for the one a steady rule's stop adds
    /// between two that were due. A mean that gives every sample the same weight takes these; that last sample stands
    /// for less time than the others.
    pub fn even_samples(&self) -> usize {
        let n = self.history_times.len();
        // The first sample is due after one interval.
        let every = self.history_times.first().map_or(0.0, |t| (t / self.stats.time_step).round()) as u64;
        let stopped = self.steady.as_ref().is_some_and(|s| s.reason == StopReason::Steady);
        if stopped && n > 1 && every > 0 && !self.stats.steps.is_multiple_of(every) { n - 1 } else { n }
    }

    /// The cell containing a point and the frame's velocity, pressure and temperature (`None`
    /// without heat) there (`None` outside the grid; zeros in a solid cell).
    pub fn probe(&self, frame: usize, p: [f64; 3]) -> Option<(usize, [f32; 3], f32, Option<f64>)> {
        let cell = self.grid.cell_at(p)?;
        let f = self.frames.get(frame)?;
        let temperature = f.temperature.get(cell).map(|t| fieldcraft_model::units::kelvin_from(f64::from(*t), self.temperature_reference));
        Some((cell, *f.velocity.get(cell)?, *f.pressure.get(cell)?, temperature))
    }

    /// The temperature of every cell in `frame` (empty without heat).
    pub fn temperatures(&self, frame: &Frame) -> Vec<f64> {
        frame.temperature.iter().map(|t| fieldcraft_model::units::kelvin_from(f64::from(*t), self.temperature_reference)).collect()
    }

    /// The highest temperature of `solid`'s cells in `frame` (kelvin), when the frame has them.
    fn hottest(&self, solid: &SolidResult, frame: &Frame) -> Option<f64> {
        let top = solid.cells.iter().filter_map(|c| frame.temperature.get(*c as usize)).fold(f32::NEG_INFINITY, |a, t| a.max(*t));
        top.is_finite().then(|| fieldcraft_model::units::kelvin_from(f64::from(top), self.temperature_reference))
    }

    /// `solid`'s peak temperature ([`Peak`]): from the frames already kept, so a transient peak
    /// between two frames is not seen (more frames resolve it).
    pub fn peak(&self, solid: &SolidResult) -> Option<Peak> {
        if self.steady.as_ref().is_some_and(|s| s.reason == StopReason::Steady) {
            let last = self.frames.last()?;
            return self.hottest(solid, last).map(|temperature| Peak { temperature, time: last.time, steady: true });
        }
        self.frames
            .iter()
            .filter_map(|f| self.hottest(solid, f).map(|temperature| Peak { temperature, time: f.time, steady: false }))
            .fold(None, |best: Option<Peak>, p| if best.is_some_and(|b| b.temperature >= p.temperature) { best } else { Some(p) })
    }

    /// Every conducting solid's peak against its limit, in the order of the model.
    pub fn components(&self) -> Vec<ComponentCheck> {
        self.solids
            .iter()
            .map(|s| {
                let peak = self.peak(s);
                let margin = peak.zip(s.limit).map(|(p, limit)| limit - p.temperature);
                ComponentCheck { body: s.body.clone(), peak, limit: s.limit, margin, ok: margin.map(|m| m >= 0.0) }
            })
            .collect()
    }

    /// Whether every conducting solid with a limit stays under it: None when none has one, or
    /// when one with a limit has no peak (no heat in the result).
    pub fn components_ok(&self) -> Option<bool> {
        let checks = self.components();
        let limited: Vec<&ComponentCheck> = checks.iter().filter(|c| c.limit.is_some()).collect();
        if limited.is_empty() {
            return None;
        }
        limited.iter().map(|c| c.ok).try_fold(true, |all, ok| ok.map(|ok| all && ok))
    }
}

/// Solve the fluid step named `step` (or the model's only fluid step) with the obstacles' surfaces
/// prepared by the caller, on the CPU.
pub fn solve_fluid(model: &Model, step: Option<&str>, obstacles: &[Obstacle], limits: &Limits) -> Result<FluidResult> {
    solve_fluid_on(model, step, obstacles, limits, Choice::Cpu)
}

/// Ends a run early on request. `ask` is called between chunks of steps, once the run has taken
/// one; a name it returns ends the run there as a normal, partial result. With a checkpoint the
/// state is saved at that step first, so a resumed run continues with the uninterrupted run's bits.
pub struct Halt<'a> {
    pub ask: &'a mut (dyn FnMut() -> Option<&'static str> + Send),
    pub halted: Option<Halted>,
}

/// Where a [`Halt`] ended a run: what `ask` named, the steps taken and the steps planned.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Halted {
    pub by: &'static str,
    pub step: u64,
    pub planned: u64,
}

impl<'a> Halt<'a> {
    pub fn new(ask: &'a mut (dyn FnMut() -> Option<&'static str> + Send)) -> Self {
        Halt { ask, halted: None }
    }
}

/// [`solve_fluid`] on the backend `choice` names (the registered device backend, or the CPU).
pub fn solve_fluid_on(model: &Model, step: Option<&str>, obstacles: &[Obstacle], limits: &Limits, choice: Choice) -> Result<FluidResult> {
    solve_fluid_until(model, step, obstacles, limits, choice, None)
}

/// [`solve_fluid_on`], ended early when `halt` asks for it.
pub fn solve_fluid_until(
    model: &Model,
    step: Option<&str>,
    obstacles: &[Obstacle],
    limits: &Limits,
    choice: Choice,
    halt: Option<&mut Halt>,
) -> Result<FluidResult> {
    let setup = Setup::new(model, step, obstacles, limits)?;
    crate::memory::Memory::of(&setup, choice)?.check(limits)?;
    let flow = Flow::new(&setup, obstacles)?;
    let mut backend = crate::backend::backend(choice, flow, &setup)?;
    run_checkpointed(&setup, backend.as_mut(), limits, None, halt, None)
}

/// An explicit CPU checkpoint/resume run. The store checks model/settings identity and owns
/// atomic persistence; GPU state is deliberately not interchangeable with CPU populations.
pub fn solve_fluid_checkpointed(
    model: &Model,
    step: Option<&str>,
    obstacles: &[Obstacle],
    limits: &Limits,
    store: &mut dyn crate::checkpoint::Store,
) -> Result<FluidResult> {
    solve_restartable(model, step, obstacles, limits, store, None, None).map(|(r, _)| r)
}

/// [`solve_fluid_checkpointed`], saved and ended early when `halt` asks for it.
pub fn solve_fluid_checkpointed_until(
    model: &Model,
    step: Option<&str>,
    obstacles: &[Obstacle],
    limits: &Limits,
    store: &mut dyn crate::checkpoint::Store,
    halt: Option<&mut Halt>,
) -> Result<FluidResult> {
    solve_restartable(model, step, obstacles, limits, store, halt, None).map(|(r, _)| r)
}

/// [`solve_fluid`] on the CPU, with checkpoints when a `store` is given, sampling the run's health as `health` says
/// ([`crate::health`]). A checkpoint holds the samples so far, so a run resumed with the same `health` stops where the
/// uninterrupted one does.
pub fn solve_fluid_watched(
    model: &Model,
    step: Option<&str>,
    obstacles: &[Obstacle],
    limits: &Limits,
    store: Option<&mut dyn crate::checkpoint::Store>,
    health: &crate::health::Health,
) -> Result<(FluidResult, crate::health::Report)> {
    solve_fluid_watched_until(model, step, obstacles, limits, store, None, health)
}

/// [`solve_fluid_watched`], saved and ended early when `halt` asks for it. An unhealthy run ends as one: `halt` is
/// asked only while the samples are sound.
pub fn solve_fluid_watched_until(
    model: &Model,
    step: Option<&str>,
    obstacles: &[Obstacle],
    limits: &Limits,
    store: Option<&mut dyn crate::checkpoint::Store>,
    halt: Option<&mut Halt>,
    health: &crate::health::Health,
) -> Result<(FluidResult, crate::health::Report)> {
    let (result, report) = match store {
        Some(store) => solve_restartable(model, step, obstacles, limits, store, halt, Some(health))?,
        None => {
            let setup = Setup::new(model, step, obstacles, limits)?;
            crate::memory::Memory::of(&setup, Choice::Cpu)?.check(limits)?;
            let mut flow = Flow::new(&setup, obstacles)?;
            let mut watch = crate::health::Watch::new(health, &setup, &mut flow)?;
            let result = run_checkpointed(&setup, &mut flow, limits, None, halt, Some(&mut watch))?;
            let report = watch.report();
            (result, Some(report))
        }
    };
    let report = report.ok_or_else(|| Error::Invalid("a watched run without its health report".into()))?;
    Ok((result, report))
}

/// [`run`], sampling the run's health as `health` says.
pub fn run_watched(
    setup: &Setup,
    flow: &mut dyn Backend,
    limits: &Limits,
    health: &crate::health::Health,
) -> Result<(FluidResult, crate::health::Report)> {
    let mut watch = crate::health::Watch::new(health, setup, flow)?;
    let result = run_checkpointed(setup, flow, limits, None, None, Some(&mut watch))?;
    Ok((result, watch.report()))
}

fn solve_restartable(
    model: &Model,
    step: Option<&str>,
    obstacles: &[Obstacle],
    limits: &Limits,
    store: &mut dyn crate::checkpoint::Store,
    halt: Option<&mut Halt>,
    health: Option<&crate::health::Health>,
) -> Result<(FluidResult, Option<crate::health::Report>)> {
    let setup = Setup::new(model, step, obstacles, limits)?;
    let memory = crate::memory::Memory::of(&setup, Choice::Cpu)?;
    memory.check(limits)?;
    if memory.total().saturating_add(64 * 1024) > limits.max_memory {
        return Err(Error::Limit("CPU checkpoint run plus streaming buffer exceeds the memory bound".into()));
    }
    let mut flow = Flow::new(&setup, obstacles)?;
    // A restart fills one rebuilt flow in place, never keeps a second snapshot or file buffer.
    // Include retained histories and monitor windows, which the ordinary frame estimate omits.
    let groups = flow.groups().len() as u64;
    let histories = MAX_HISTORY
        .saturating_add(1)
        .saturating_mul(8 + groups.saturating_mul(if setup.thermal.is_some() { 32 } else { 24 }) + (setup.zones.len() as u64).saturating_mul(24));
    let monitoring = setup.steady.as_ref().map_or(0, |s| {
        let q = 1 + u64::from(setup.thermal.is_some()) + s.rule.monitors.len() as u64;
        // Retained low/high fields plus the live sample's fluid indices/current quantity
        // (32 bytes/cell); Fields is already in readback. Reports allow doubled Vec capacity.
        (setup.grid.len() as u64)
            .saturating_mul(if setup.thermal.is_some() { 96 } else { 80 })
            .saturating_add((setup.steps / s.window + 1).saturating_mul(q.saturating_mul(80).saturating_add(64)).saturating_mul(2))
            // Up to three components per quantity, four running-statistic arrays, and their
            // final mean/RMS report. Allow doubled Vec capacity as for the history above.
            .saturating_add(if s.average_from.is_some() { q.saturating_mul(6 * 3 * 8 * 2) } else { 0 })
    });
    let needed = flow
        .checkpoint_heap_bytes()?
        .max(memory.state)
        .saturating_add(memory.frame_bytes)
        .saturating_add(memory.readback)
        .saturating_add(histories.saturating_mul(2))
        .saturating_add(monitoring)
        .saturating_add(64 * 1024);
    if needed > limits.max_memory {
        return Err(Error::Limit(format!(
            "CPU checkpoint run needs up to {needed} bytes including restored flow, histories, monitor windows and streaming buffer; memory bound is {}",
            limits.max_memory
        )));
    }
    store.checked_memory(needed);
    let mut watch = health.map(|h| crate::health::Watch::new(h, &setup, &mut flow)).transpose()?;
    let result = run_checkpointed(&setup, &mut flow, limits, Some(store), halt, watch.as_mut())?;
    Ok((result, watch.map(crate::health::Watch::report)))
}

/// Advance `steps` (at least 1) to a step whose wall forces are sampled, and return the forces of the step before
/// it (`None` when no step came before: the very first step of a run). A wall's force near τ⁺ = ½ alternates step
/// by step (the non-equilibrium stress at a bounce-back wall relaxes by 1 − ω → −1), so a sample is the mean of two
/// consecutive steps (A. J. C. Ladd, J. Fluid Mech. 271:285–309, 1994).
fn advance_to_force_sample(flow: &mut dyn Backend, steps: u64) -> Result<Option<Vec<[f64; 3]>>> {
    if steps > 1 {
        flow.advance(steps - 1)?;
    }
    let before = if flow.steps_done() > 0 { Some(flow.forces()?) } else { None };
    flow.advance(1)?;
    Ok(before)
}

/// The mean of the forces of two consecutive steps; the last step's alone when there is no step before it.
/// The two readings come from one backend, so they have one entry per wall: a mismatch is an error.
fn two_step_forces(before: Option<Vec<[f64; 3]>>, last: Vec<[f64; 3]>) -> Result<Vec<[f64; 3]>> {
    let Some(before) = before else { return Ok(last) };
    if before.len() != last.len() {
        return Err(Error::Invalid(format!("wall forces of two steps differ in count ({} and {})", before.len(), last.len())));
    }
    Ok(last.iter().zip(&before).map(|(l, p)| [0, 1, 2].map(|a| 0.5 * (l[a] + p[a]))).collect())
}

fn frame(setup: &Setup, flow: &mut dyn Backend, step: u64, validity: &mut crate::validity::Sampler) -> Result<Frame> {
    let n = setup.grid.len();
    let mut velocity = Vec::new();
    let mut pressure = Vec::new();
    velocity.try_reserve_exact(n).map_err(|_| Error::Limit("not enough memory for an output frame".into()))?;
    pressure.try_reserve_exact(n).map_err(|_| Error::Limit("not enough memory for an output frame".into()))?;
    let vs = setup.velocity_scale();
    let fields = flow.fields()?;
    validity.observe(step, &fields, &|c| flow.is_fluid(c), false)?;
    let Fields { density, velocity: u, temperature: t, fill: e } = fields;
    let mut temperature = Vec::new();
    if !t.is_empty() {
        temperature.try_reserve_exact(n).map_err(|_| Error::Limit("not enough memory for an output frame".into()))?;
    }
    let mut fill = Vec::new();
    if !e.is_empty() {
        fill.try_reserve_exact(n).map_err(|_| Error::Limit("not enough memory for an output frame".into()))?;
        fill.extend(e.iter().map(|v| *v as f32));
    }
    for cell in 0..n {
        if flow.is_fluid(cell) {
            velocity.push(u.get(cell).copied().unwrap_or([0.0; 3]).map(|c| (c * vs) as f32));
            pressure.push(setup.gauge_pressure(density.get(cell).copied().unwrap_or(1.0)) as f32);
        } else {
            velocity.push([0.0; 3]);
            pressure.push(0.0);
        }
        if !t.is_empty() {
            let v = t.get(cell).copied().unwrap_or(0.0);
            // Single precision holds about ±3.4e38: a temperature beyond it cannot be stored.
            let stored = v as f32;
            if v.is_finite() && !stored.is_finite() {
                return Err(Error::Limit(format!(
                    "a temperature of {v:.3e} °C at time step {step} is beyond what the results can hold; check the heat fluxes"
                )));
            }
            temperature.push(stored);
        }
    }
    let mass = flow.mass()? * setup.density * setup.grid.spacing.powi(3);
    Ok(Frame { time: step as f64 * setup.time_step, step, velocity, pressure, temperature, fill, density: Vec::new(), mass })
}

/// Run a prepared flow (fresh from [`Flow::new`], possibly with its own initial state, on any
/// backend) through the setup's steps, recording frames and force histories. The steps go to
/// the backend in chunks, up to the next frame, history sample, monitor sample or progress
/// check. With a stop rule ([`crate::steady`]) the run may end early: steady, or diverged
/// (an unstable flow then ends the run with the frames saved so far instead of an error); a
/// frame is added at the stop when the flow is still sound.
pub fn run(setup: &Setup, flow: &mut dyn Backend, limits: &Limits) -> Result<FluidResult> {
    run_checkpointed(setup, flow, limits, None, None, None)
}

fn run_checkpointed(
    setup: &Setup,
    flow: &mut dyn Backend,
    limits: &Limits,
    mut store: Option<&mut dyn crate::checkpoint::Store>,
    mut halt: Option<&mut Halt>,
    mut watch: Option<&mut crate::health::Watch>,
) -> Result<FluidResult> {
    if store.is_some() && setup.domain.has_baffles() {
        return Err(Error::Invalid("baffles do not support checkpoint/resume yet".into()));
    }
    if let Some((face, _)) = setup.domain.characteristic_outlet().filter(|_| store.is_some()) {
        return Err(Error::Invalid(format!("not supported yet: a checkpoint of a characteristic outflow (box face {})", face.name())));
    }
    let checkpoint_every = store.as_ref().map_or(0, |s| s.every());
    if store.is_some() && (checkpoint_every == 0 || flow.name() != "cpu") {
        return Err(Error::Invalid("checkpointing needs a positive step interval and the CPU backend".into()));
    }
    let mut run = Run::start(setup, flow, limits)?;
    // A `Halt` used for an earlier run still holds its stop.
    if let Some(h) = halt.as_mut() {
        h.halted = None;
    }
    if let Some(s) = store.as_mut() {
        run.load(flow, &mut **s, watch.as_deref_mut())?;
    }
    while !run.done() {
        fieldcraft_model::progress::check()?;
        let k = run.step();
        // Up to the next event, or a checkpoint or health sample before it.
        let reporting_event = run.next_event();
        let mut next = reporting_event;
        if let Some(period) = k.checked_div(checkpoint_every) {
            next = next.min((period + 1).saturating_mul(checkpoint_every));
        }
        if let Some(w) = &watch {
            next = next.min(w.next(k));
        }
        let mut before = None;
        let advanced = if run.samples_forces(next) { advance_to_force_sample(flow, next - k).map(|b| before = b) } else { flow.advance(next - k) };
        if let Err(e) = advanced {
            if store.is_some() || watch.is_some() {
                // An added save or health boundary may lie inside the chunk the ordinary loop
                // would have attempted. Preserve its last completed reporting event.
                run.k = run.last_event;
            }
            run.fail(e, flow)?;
            break;
        }
        if let Some(reason) = run.record(flow, next, before, next == reporting_event)? {
            run.stop(flow, &reason)?;
        }
        // A sound finish takes the sample its step is due as any other step does; a diverged one has nothing to sample.
        if run.sound
            && let Some(w) = watch.as_deref_mut().filter(|w| w.samples_at(next))
            && let Some(stop) = w.sample(flow, next)?
        {
            run.unhealthy(flow, stop)?;
        }
        let halted = if run.done() { None } else { halt.as_mut().and_then(|h| (h.ask)()) };
        // An unhealthy state is not saved: the last checkpoint stays.
        if run.sound
            && run.unhealthy.is_none()
            && let Some(s) = store.as_mut()
            && (next.is_multiple_of(checkpoint_every) || run.done() || halted.is_some())
        {
            run.save(flow, &mut **s, watch.as_deref_mut())?;
        }
        if let (Some(by), Some(h)) = (halted, halt.as_mut()) {
            h.halted = Some(run.halt(flow, by)?);
            break;
        }
    }
    let watched = watch.map(|w| w.warnings()).unwrap_or_default();
    run.finish(flow, watched)
}

/// The id and label of a live series, those of the flow of `step` when it is one of two.
fn own_series(step: Option<&str>, id: &str, label: &str) -> (String, String) {
    step.map_or_else(|| (id.to_string(), label.to_string()), |s| (format!("{id} [{s}]"), format!("{label} ({s})")))
}

/// A fluid run in progress: what it records of a flow that something else steps, so that one loop can step a flow
/// alone ([`run`]) or two together ([`crate::shared`]).
pub(crate) struct Run<'a> {
    setup: &'a Setup,
    total: u64,
    frames: u64,
    /// Steps between the samples of the histories.
    every: u64,
    validity: crate::validity::Sampler,
    out_frames: Vec<Frame>,
    history_times: Vec<f64>,
    forces: Vec<Vec<[f64; 3]>>,
    heats: Vec<Vec<f64>>,
    radiated: Vec<Vec<f64>>,
    zones: Vec<ZoneHistory>,
    surface: Option<SurfaceHistory>,
    next_frame: u64,
    monitor: Option<Monitor>,
    /// Validity samples already reported as `max_mach`.
    mach_reported: usize,
    /// This flow's step, when it runs with another: its live series are its own.
    series: Option<String>,
    sound: bool,
    k: u64,
    last_event: u64,
    finished: bool,
    /// Why the health samples stopped the run, if they did.
    unhealthy: Option<crate::health::Stop>,
    halted: Option<Halted>,
    /// The wall forces of the last step recorded, when they were sampled there.
    sampled: Option<Vec<[f64; 3]>>,
}

impl<'a> Run<'a> {
    /// The run of `flow` through `setup`'s steps, its first frame taken.
    pub(crate) fn start(setup: &'a Setup, flow: &mut dyn Backend, limits: &Limits) -> Result<Run<'a>> {
        let total = setup.steps;
        let frames = u64::from(setup.frames).min(total).max(1);
        crate::memory::Memory::of(setup, Choice::Cpu)?.check_frames(limits)?;
        let every = total.div_ceil(MAX_HISTORY).max(1);
        let mut validity = crate::validity::Sampler::new(total);

        let out_frames = vec![frame(setup, flow, 0, &mut validity)?];
        let forces: Vec<Vec<[f64; 3]>> = vec![Vec::new(); flow.groups().len()];
        let heats: Vec<Vec<f64>> = vec![Vec::new(); if setup.thermal.is_some() { flow.groups().len() } else { 0 }];
        // Every solid's radiation, when one radiates.
        let radiates = setup.thermal.as_ref().is_some_and(|t| t.solids.iter().any(|s| s.radiation.is_some()));
        let radiated: Vec<Vec<f64>> = vec![Vec::new(); if radiates { setup.thermal.as_ref().map_or(0, |t| t.solids.len()) } else { 0 }];
        let zones: Vec<ZoneHistory> = setup
            .zones
            .iter()
            .map(|z| ZoneHistory {
                name: z.name.clone(),
                fan: z.is_fan(),
                actuator_disk: z.is_actuator_disk(),
                flow: Vec::new(),
                pressure: Vec::new(),
                fan_rise: Vec::new(),
                share: z.share,
            })
            .collect();
        let surface: Option<SurfaceHistory> = setup.surface.as_ref().map(|_| SurfaceHistory::default());
        fieldcraft_model::progress::stage("Fluid steps", Some(total as f64), "");
        let mut monitor = Monitor::new(setup, flow)?;
        if let Some(m) = monitor.as_mut() {
            // Before the first step: the backend's initial wall forces (no step has been taken).
            let initial = flow.forces()?;
            m.sample_observed(setup, flow, 0, Some(&mut validity), &initial)?;
        }
        fieldcraft_model::progress::live_set(|l| {
            (l.time, l.end_time, l.steps, l.total_steps, l.cells) = (0.0, total as f64 * setup.time_step, 0, total, flow.fluid_cells() as u64);
            l.device = flow.name();
        });
        Ok(Run {
            setup,
            total,
            frames,
            every,
            validity,
            out_frames,
            history_times: Vec::new(),
            forces,
            heats,
            radiated,
            zones,
            surface,
            next_frame: 1,
            monitor,
            mach_reported: 0,
            series: None,
            sound: true,
            k: 0,
            last_event: 0,
            finished: false,
            unhealthy: None,
            halted: None,
            sampled: None,
        })
    }

    /// The run's step so far, and whether it has reached its last one or stopped before.
    pub(crate) fn step(&self) -> u64 {
        self.k
    }

    pub(crate) fn done(&self) -> bool {
        self.finished || self.unhealthy.is_some() || self.k >= self.total
    }

    /// Frame `j` (1 to `frames`) is at step round(j · total / frames).
    fn frame_step(&self, j: u64) -> u64 {
        (j * self.total + self.frames / 2) / self.frames
    }

    fn live_time(&self) -> f64 {
        self.k as f64 * self.setup.time_step
    }

    /// The step of the next event: a history sample, a frame, a monitor sample, a progress count.
    pub(crate) fn next_event(&self) -> u64 {
        let k = self.k;
        let mut next = self.total.min(k + 64 - k % 64);
        next = next.min((k / self.every + 1) * self.every);
        if self.next_frame <= self.frames {
            next = next.min(self.frame_step(self.next_frame).max(k + 1));
        }
        if let Some(m) = &self.monitor {
            next = next.min((k / m.setup.sample + 1) * m.setup.sample);
        }
        next
    }

    /// Whether the wall forces of step `k` are recorded.
    pub(crate) fn samples_forces(&self, k: u64) -> bool {
        k.is_multiple_of(self.every) || k == self.total || self.monitor.as_ref().is_some_and(|m| m.samples_at(k))
    }

    /// The liquid's extent now, with a free surface.
    fn sample_surface(&mut self, flow: &dyn Backend) {
        let h = self.setup.grid.spacing;
        let origin = self.setup.grid.origin;
        let (Some(history), Some((extent, cells))) = (self.surface.as_mut(), flow.liquid_extent()) else { return };
        let (lo, hi) = match extent {
            Some((lo, hi)) => ([0, 1, 2].map(|a| origin[a] + lo[a] as f64 * h), [0, 1, 2].map(|a| origin[a] + (hi[a] + 1) as f64 * h)),
            None => (origin, origin),
        };
        history.min.push(lo);
        history.max.push(hi);
        history.volume.push(cells * h * h * h);
    }

    /// Record step `next`, which the flow has just reached: histories, frames and the monitor, whose answer it
    /// gives. `before` are the wall forces one step before, when this step's are sampled; `reporting` whether the step
    /// is an event of the run's own (not one a checkpoint added).
    pub(crate) fn record(&mut self, flow: &mut dyn Backend, next: u64, before: Option<Vec<[f64; 3]>>, reporting: bool) -> Result<Option<StopReason>> {
        let force_sample = self.samples_forces(next);
        let setup = self.setup;
        self.k = next;
        let k = next;
        let live_time = self.live_time();
        if reporting {
            self.last_event = k;
        }
        if k.is_multiple_of(64) || k == self.total {
            fieldcraft_model::progress::count(k as f64);
            fieldcraft_model::progress::live_set(|l| (l.steps, l.time) = (k, live_time));
        }
        self.sampled = if force_sample { Some(two_step_forces(before, flow.forces()?)?) } else { None };
        // Before the histories, whose reads it does not depend on.
        let answer = match self.monitor.as_mut().filter(|m| m.samples_at(k)) {
            Some(m) => {
                // A monitor sample is a force sample (see `samples_forces`): its wall forces were read with the chunk.
                let forces = self.sampled.as_deref().ok_or_else(|| Error::Invalid("a monitor sample without its wall forces".into()))?;
                m.sample_observed(setup, flow, k, Some(&mut self.validity), forces)?
            }
            None => None,
        };
        if k.is_multiple_of(self.every) || k == self.total {
            self.sample_histories(flow)?;
        }
        while self.next_frame <= self.frames && k == self.frame_step(self.next_frame) {
            let f = frame(setup, flow, k, &mut self.validity)?;
            self.out_frames.push(f);
            self.next_frame += 1;
        }
        for sample in self.validity.samples.iter().skip(self.mach_reported).filter(|s| !s.invalid) {
            let (id, label) = own_series(self.series.as_deref(), "max_mach", "Largest local Mach number");
            fieldcraft_model::progress::live_point(&id, &label, None, sample.step as f64 * setup.time_step, sample.mach_max);
        }
        self.mach_reported = self.validity.samples.len();
        Ok(answer)
    }

    /// Add the present step to the histories.
    fn sample_histories(&mut self, flow: &mut dyn Backend) -> Result<()> {
        let (setup, k, live_time) = (self.setup, self.k, self.live_time());
        let (fs, hs) = (setup.force_scale(), setup.thermal.as_ref().map_or(0.0, |t| t.heat_scale));
        let (qs, ps) = (setup.volume_flow_scale(), setup.pressure_scale());
        self.history_times.push(k as f64 * setup.time_step);
        // The force sample of this step (read with the chunk: `samples_forces` holds at every history and monitor sample).
        let wall_forces = self.sampled.as_deref().ok_or_else(|| Error::Invalid("a history sample without its wall forces".into()))?;
        for ((h, f), g) in self.forces.iter_mut().zip(wall_forces).zip(flow.groups()) {
            h.push(f.map(|c| c * fs));
            let id = g.body.as_ref().map_or_else(|| format!("force:{}", g.name), |b| format!("force:{b}/{}", g.name));
            let magnitude = f.iter().map(|c| c * c).sum::<f64>().sqrt() * fs;
            let (id, label) = own_series(self.series.as_deref(), &id, &format!("Force on {}", g.name));
            fieldcraft_model::progress::live_point(&id, &label, Some("force"), live_time, magnitude);
        }
        if !self.zones.is_empty() {
            for (h, z) in self.zones.iter_mut().zip(flow.zones()?) {
                h.flow.push(z.flow * qs);
                h.pressure.push(z.pressure * ps);
                if h.fan || h.actuator_disk {
                    h.fan_rise.push(z.fan_rise * ps);
                }
            }
        }
        if !self.heats.is_empty() {
            for (h, q) in self.heats.iter_mut().zip(flow.heat()?) {
                h.push(q * hs);
            }
        }
        if !self.radiated.is_empty() {
            for (h, q) in self.radiated.iter_mut().zip(flow.radiated()?) {
                h.push(q * hs);
            }
        }
        self.sample_surface(&*flow);
        Ok(())
    }

    /// Whether step `k` ends one of the monitor's windows: what [`Run::record`] answers there is a decision.
    pub(crate) fn decides_at(&self, k: u64) -> bool {
        self.monitor.as_ref().is_some_and(|m| k.is_multiple_of(m.setup.window))
    }

    /// End the run at its present step, for `reason`: a sound flow's last frame is kept, and its histories reach it
    /// wherever the run stops, not only where a sample is due.
    pub(crate) fn stop(&mut self, flow: &mut dyn Backend, reason: &StopReason) -> Result<()> {
        self.sound = *reason != StopReason::Diverged;
        if self.sound && !(self.k.is_multiple_of(self.every) || self.k == self.total) {
            self.sample_histories(flow)?;
        }
        if self.sound && self.out_frames.last().is_some_and(|f| f.step != self.k) {
            let f = frame(self.setup, flow, self.k, &mut self.validity)?;
            self.out_frames.push(f);
        }
        self.finished = true;
        Ok(())
    }

    /// End the run at its present step because `by` asked for it, after any save: a resumed run has no frame here.
    fn halt(&mut self, flow: &mut dyn Backend, by: &'static str) -> Result<Halted> {
        let halted = Halted { by, step: self.k, planned: self.total };
        self.halted = Some(halted);
        self.end_here(flow)?;
        Ok(halted)
    }

    /// End the run at its present step because its health samples say so.
    fn unhealthy(&mut self, flow: &mut dyn Backend, stop: crate::health::Stop) -> Result<()> {
        self.end_here(flow)?;
        if let Some(m) = self.monitor.as_mut() {
            m.unstable(stop.message());
        }
        self.unhealthy = Some(stop);
        Ok(())
    }

    /// Bring the live counts, which are of every 64th step, to the present one, and keep its frame.
    fn end_here(&mut self, flow: &mut dyn Backend) -> Result<()> {
        let live_time = self.live_time();
        fieldcraft_model::progress::count(self.k as f64);
        fieldcraft_model::progress::live_set(|l| (l.steps, l.time) = (self.k, live_time));
        if self.out_frames.last().is_some_and(|f| f.step != self.k) {
            let f = frame(self.setup, flow, self.k, &mut self.validity)?;
            self.out_frames.push(f);
        }
        Ok(())
    }

    /// The flow failed: with a stop rule an unstable flow ends the run as diverged, with what it has recorded.
    pub(crate) fn fail(&mut self, e: Error, flow: &dyn Backend) -> Result<()> {
        match (e, self.monitor.as_mut()) {
            (Error::Unstable(e), Some(m)) => {
                m.unstable(e);
                self.sound = false;
                self.finished = true;
                Ok(())
            }
            // Damping takes the eddy viscosity away at a wall the grid may not resolve.
            (Error::Unstable(e), None) => Err(Error::Unstable(match flow.wall_y_plus().and_then(crate::wall::unresolved_wall) {
                Some(wall) => format!("{e}; {wall}"),
                None => e,
            })),
            (e, _) => Err(e),
        }
    }

    fn load(&mut self, flow: &mut dyn Backend, store: &mut dyn crate::checkpoint::Store, mut watch: Option<&mut crate::health::Watch>) -> Result<()> {
        let setup = self.setup;
        store.load(&mut |reader| {
            let a = &mut crate::checkpoint::Reader(reader);
            crate::checkpoint::RunState {
                k: &mut self.k,
                last_event: &mut self.last_event,
                next_frame: &mut self.next_frame,
                finished: &mut self.finished,
                frames: &mut self.out_frames,
                times: &mut self.history_times,
                forces: &mut self.forces,
                heats: &mut self.heats,
                radiated: &mut self.radiated,
                zones: &mut self.zones,
                monitor: &mut self.monitor,
                surface: &mut self.surface,
                watch: watch.as_deref_mut(),
                validity: &mut self.validity.samples,
            }
            .archive(a, setup)?;
            flow.checkpoint(a)?;
            if flow.steps_done() != self.k {
                return Err(Error::Invalid("checkpoint population and history steps differ".into()));
            }
            Ok(self.k)
        })?;
        Ok(())
    }

    fn save(&mut self, flow: &mut dyn Backend, store: &mut dyn crate::checkpoint::Store, mut watch: Option<&mut crate::health::Watch>) -> Result<()> {
        let setup = self.setup;
        store.save(self.k, &mut |writer| {
            let a = &mut crate::checkpoint::Writer(writer);
            crate::checkpoint::RunState {
                k: &mut self.k,
                last_event: &mut self.last_event,
                next_frame: &mut self.next_frame,
                finished: &mut self.finished,
                frames: &mut self.out_frames,
                times: &mut self.history_times,
                forces: &mut self.forces,
                heats: &mut self.heats,
                radiated: &mut self.radiated,
                zones: &mut self.zones,
                monitor: &mut self.monitor,
                surface: &mut self.surface,
                watch: watch.as_deref_mut(),
                validity: &mut self.validity.samples,
            }
            .archive(a, setup)?;
            flow.checkpoint(a)
        })
    }

    /// Name this flow's live series by its step: it runs with another.
    pub(crate) fn own_series(&mut self) {
        self.series = Some(self.setup.step.clone());
    }

    /// End as diverged: the flow this one exchanges heat with did.
    pub(crate) fn partner_diverged(&mut self) {
        if let Some(m) = self.monitor.as_mut() {
            m.partner_diverged();
        }
    }

    /// Take back a steady verdict: what this flow is run with has not reached it.
    pub(crate) fn not_steady(&mut self) {
        if let Some(m) = self.monitor.as_mut() {
            m.not_steady();
        }
    }

    /// The result of the run, with the warnings its end shows and those of its health samples, `watched`.
    pub(crate) fn finish(self, flow: &mut dyn Backend, watched: Vec<String>) -> Result<FluidResult> {
        let Run {
            setup,
            every,
            mut validity,
            out_frames,
            history_times,
            forces,
            heats,
            radiated,
            zones,
            surface,
            monitor,
            mach_reported,
            series,
            sound,
            k,
            unhealthy,
            halted,
            ..
        } = self;
        let n = setup.grid.len();
        let hs = setup.thermal.as_ref().map_or(0.0, |t| t.heat_scale);
        let live_time = |k: u64| k as f64 * setup.time_step;
        let mut warnings = setup.warnings.clone();
        if let Some(h) = halted {
            warnings.push(format!("the run was stopped early by `{}` after {} of {} steps: its results end there", h.by, h.step, h.planned));
        }
        let steady = monitor.map(Monitor::report);
        if let Some(stop) = &unhealthy
            && steady.is_none()
        {
            warnings.push(format!("the run was stopped at time {}: {}; the frames end there", live_time(k), stop.message()));
        }
        warnings.extend(watched);
        if let Some(r) = &steady {
            match r.reason {
                StopReason::Diverged => warnings.push(format!(
                    "the run diverged at time {}: {}; the frames end there",
                    k as f64 * setup.time_step,
                    r.message.as_deref().unwrap_or("a monitored quantity blew up")
                )),
                StopReason::MaxTime if halted.is_some() => {}
                StopReason::MaxTime => warnings.push(format!(
                    "the flow did not reach steady state (relative changes below {:e}) within the step's length; run longer or loosen the tolerance",
                    r.tolerance
                )),
                StopReason::Steady => {}
            }
        }
        // The weakly compressible scheme turns pressure differences into density differences of
        // Δp / (ρ c_s²) in lattice units; large ones show the time step is too long for the flow.
        let spread = if sound {
            let end = flow.fields()?;
            validity.observe(k, &end, &|c| flow.is_fluid(c), true)?;
            (0..n).filter(|c| flow.is_fluid(*c)).filter_map(|c| end.density.get(c)).map(|rho| (rho - 1.0).abs()).fold(0.0, f64::max)
        } else {
            0.0
        };
        // A stop's frame and the read above may each have added a validity sample.
        for sample in validity.samples.iter().skip(mach_reported).filter(|s| !s.invalid) {
            let (id, label) = own_series(series.as_deref(), "max_mach", "Largest local Mach number");
            fieldcraft_model::progress::live_point(&id, &label, None, live_time(sample.step), sample.mach_max);
        }
        if spread > COMPRESSIBILITY_WARNING {
            warnings.push(format!(
                "the density varies by {:.1}% at the end: the weakly compressible error is visible; a shorter time step reduces it (quadratically)",
                100.0 * spread
            ));
        }
        warnings.extend(flow.wall_y_plus().and_then(crate::wall::unresolved_wall));
        if let (Some(clamps), Some(r)) = (flow.viscosity_clamps(), &setup.rheology) {
            warnings.extend(clamps.warning(flow.fluid_cells(), r.tau));
        }
        let held = flow.characteristic_held();
        if held > 0 {
            warnings.push(format!(
                "the characteristic outlet did not absorb in {held} cell updates: there its balance was not finite and positive (check the run for divergence) or the cell has no fluid cell inside it (an obstacle in the outlet's inner layer)"
            ));
        }
        for body in flow.empty_obstacles() {
            warnings.push(format!("obstacle `{body}` covers no cell centre: it is smaller than the spacing or outside the box"));
        }
        if let Some(w) = flow.wall_links().filter(|w| w.halfway() > 0) {
            warnings.push(format!(
                "interpolated walls: {} of {} wall links kept halfway bounce-back ({} with the surface nearer than half a link and no fluid cell behind them to interpolate from, {} with no crossing of the surface found); refine the spacing where obstacles nearly touch",
                w.halfway(),
                w.halfway() + w.interpolated,
                w.no_second_node,
                w.no_crossing
            ));
        }
        if let Some(w) = flow.wall_links().filter(|w| w.linear() > 0) {
            warnings.push(format!(
                "quadratic interpolated walls: {} of {} interpolated wall links kept the linear form ({} on a moving wall, which the quadratic form has no term for, {} without the fluid cells in line it reads)",
                w.linear(),
                w.interpolated,
                w.linear_moving_wall,
                w.linear_too_few_nodes
            ));
        }
        if flow.name() != "cpu" {
            warnings.push(format!(
                "solved on {}: single precision, deterministic on this device, within the backend's tolerance of the CPU",
                flow.name()
            ));
        }
        // A free surface's mass balance: the scheme conserves mass to round-off, so a loss shows a
        // fault.
        let mass_scale = setup.density * setup.grid.spacing.powi(3);
        let free_surface = flow.surface_report().map(|r| FreeSurfaceStats {
            initial_mass: r.initial_mass * mass_scale,
            mass: r.mass * mass_scale,
            injected: r.injected * mass_scale,
            mass_error: r.mass_error,
            fill: r.fill,
            liquid_cells: r.liquid_cells,
            interface_cells: r.interface_cells,
            gas_cells: r.gas_cells,
            filled: r.filled,
            emptied: r.emptied,
        });
        if let Some(fs) = &free_surface
            && fs.mass_error.abs() > MASS_ERROR_WARNING
        {
            warnings.push(format!(
                "the free surface lost or made {:.2e} of the liquid's mass (the balance of what it started with and what the inlets injected): the surface scheme broke down; refine the spacing or shorten the time step",
                fs.mass_error
            ));
        }
        let solid: Vec<bool> = (0..n).map(|c| !flow.is_fluid(c)).collect();
        let open_faces = fieldcraft_model::BoxFace::ALL.map(|f| {
            matches!(setup.domain.faces.get(f), fieldcraft_model::FaceCondition::Velocity { .. } | fieldcraft_model::FaceCondition::Pressure { .. })
        });
        let solids = setup
            .thermal
            .iter()
            .flat_map(|t| t.solids.iter().enumerate())
            .map(|(k, s)| SolidResult {
                radiated: if s.radiation.is_some() { radiated.get(k).cloned().unwrap_or_default() } else { Vec::new() },
                body: s.body.clone(),
                cells: flow.conducting().get(k).cloned().unwrap_or_default(),
                power: s.power * hs * flow.power_share().get(k).copied().unwrap_or(1.0),
                power_share: flow.power_share().get(k).copied().unwrap_or(1.0),
                capacity_scale: s.capacity_scale,
                limit: s.limit,
            })
            .collect();
        let forces: Vec<_> =
            flow.groups().iter().zip(forces).map(|(g, force)| ForceHistory { name: g.name.clone(), body: g.body.clone(), force }).collect();
        let validity = crate::validity::Report::new(validity.samples, validity.every, every, &forces)?;
        // The setup's Mach number is an estimate from the characteristic velocity; the sampled fields
        // give the true largest speed over every fluid cell, open layers included.
        if let Some(peak) = validity.peak_mach()
            && peak.mach_max > crate::setup::MACH_WARNING
        {
            warnings.push(format!(
                "the largest local Mach number over the fluid cells is {:.3} (lattice speed {:.3}), above {:.1}: the compressibility error, of order Ma² ≈ {:.0}%, is visible; the setup estimated {:.3} from the characteristic velocity; lower the time step",
                peak.mach_max,
                peak.mach_max * crate::lattice::CS2.sqrt(),
                crate::setup::MACH_WARNING,
                100.0 * peak.mach_max * peak.mach_max,
                setup.mach
            ));
        }
        if validity.within_study_envelope == Some(false) {
            warnings.push("sampled fields exceed the proposed low-Mach study envelope (density departure 0.02, local Mach 0.2); execution completion does not establish validity".into());
        }
        if validity.invalid_field_samples > 0 {
            warnings.push("some sampled fields were unusable; the numerical validity envelope is unassessed (see the backend guard or steady monitor for divergence)".into());
        }
        for w in &warnings {
            fieldcraft_model::progress::live_warn(live_time(k), w);
        }
        let reason = match steady.as_ref().map(|r| &r.reason) {
            Some(StopReason::Steady) => "steady",
            Some(StopReason::Diverged) => "diverged",
            Some(StopReason::MaxTime) | None if unhealthy.is_some() => "diverged",
            _ if halted.is_some() => "stopped",
            Some(StopReason::MaxTime) | None => "completed",
        };
        fieldcraft_model::progress::live_stop(reason, live_time(k), None);
        Ok(FluidResult {
            baffles: Box::new(flow.baffles()),
            port_properties: Some(crate::PortProperties { density: setup.density, specific_heat: setup.thermal.as_ref().map(|t| t.specific_heat) }),
            step: setup.step.clone(),
            grid: setup.grid,
            solid,
            open_faces,
            frames: out_frames,
            history_times,
            forces,
            zones,
            heat: flow.groups().iter().zip(heats).map(|(g, power)| HeatHistory { name: g.name.clone(), body: g.body.clone(), power }).collect(),
            stats: FluidStats {
                validity: Some(Box::new(validity)),
                cells: n,
                fluid_cells: flow.fluid_cells(),
                steps: k,
                time_step: setup.time_step,
                end_time: k as f64 * setup.time_step,
                tau_plus: setup.tau_plus,
                tau_minus: setup.tau_minus,
                magic: setup.magic,
                collision: setup.collision,
                shear_dependent_tau: setup.shear_dependent_tau,
                velocity: setup.velocity,
                lattice_velocity: setup.lattice_velocity,
                mach: setup.mach,
                cell_updates: (flow.fluid_cells() as u64).saturating_mul(k),
                backend: flow.name(),
                tau_thermal: setup.thermal.as_ref().map(|t| t.tau),
                eddy_viscosity_ratio: setup.turbulent().then(|| flow.eddy_viscosity_ratio()),
                frozen: flow.frozen(),
                free_surface,
                wall_links: flow.wall_links(),
            },
            warnings,
            steady,
            temperature_reference: setup.thermal.as_ref().map_or(0.0, |t| t.zero),
            solids,
            surface,
        })
    }
}
