//! The zone stepping on the device: `fieldcraft_fv::step::Solver`'s step in single precision.

use fieldcraft_fv::boundary::Boundaries;
use fieldcraft_fv::mesh::Mesh;
use fieldcraft_fv::step::{Fluid, State, initial_state};
use fieldcraft_fv::{Error as FvError, Limits};
use fieldcraft_gpu::select::Policy;
use std::collections::VecDeque;

use crate::layout::Layout;
use crate::native::{CLOCK_STEPS, Device, Dispatch, Field, Options, Over, Pending, Resolved, Staging, sweeps};
use crate::tables::{Constants, Tables, clock, unpack_state};
use crate::{Error, Result};

/// Steps per submission: the stability check and a cancel take effect between submissions.
const MAX_CHUNK: u64 = CLOCK_STEPS as u64;

/// Slots of each staging ring. A ring holds the copies in flight: at most one status per chunk of the lag plus the one
/// just submitted, and one state at a time.
const RING: usize = 2;

/// Submissions a status check may trail: [`GpuZone::advance_ahead`] reads the status of chunk k after it submitted
/// chunk k + 1, [`GpuZone::advance`] after chunk k itself. A lag past `RING - 1` would reuse a slot still in flight.
const AHEAD: usize = 1;

/// A finite-volume zone stepping on the device. The host tables are dropped once uploaded: the zone keeps the
/// layout (to pack and unpack states), the constants and what the sweeps need.
pub struct GpuZone {
    layout: Layout,
    constants: Constants,
    rho: f64,
    /// The ramp time of the started inflows; None without one.
    ramp: Option<f64>,
    /// The time of the state on the device, accumulated as the CPU's.
    time: f64,
    iterations: usize,
    /// Dispatches of one step.
    per_step: usize,
    device: Device,
    /// Per starting parity, the dispatches of [`MAX_CHUNK`] steps in order.
    steps: [Vec<Resolved>; 2],
    /// Per parity of a chunk's last step, the state check.
    check: [Vec<Resolved>; 2],
    done: u64,
    max_steps: u64,
    /// The status copies of submitted chunks not yet read, oldest first, each with the step its chunk ended at.
    watching: VecDeque<(u64, Pending)>,
    status_ring: [Staging; RING],
    /// Chunks submitted: the next status slot is this modulo [`RING`].
    chunks: u64,
    state_ring: [Staging; RING],
    /// The state copy in flight, with the step and the time it was taken at.
    requested: Option<(Pending, u64, f64)>,
    /// State copies requested: the next ring slot is this modulo [`RING`].
    requests: usize,
}

fn stencil(kernel: &'static str, bind: usize) -> Dispatch {
    Dispatch { kernel, bind, over: Over::Slots }
}

/// The dispatches of step `step` of a submission, of state parity `parity`. The kernels that impose a boundary
/// velocity read the clock of their step.
fn step_dispatches(parity: usize, step: usize, iterations: usize) -> Vec<Dispatch> {
    let clocked = parity + 2 * step;
    let mut commands = Vec::new();
    commands.extend([stencil("gradients", clocked), stencil("forces", clocked), stencil("flux_moments", clocked), stencil("flux_rhs", clocked)]);
    commands.extend(sweeps(iterations));
    commands.extend([
        stencil("pass_gradients", parity),
        stencil("pass_predict", parity),
        stencil("pass_convect", clocked),
        stencil("flux_moments", clocked),
        stencil("flux_rhs", clocked),
    ]);
    commands.extend(sweeps(iterations));
    commands.extend([stencil("final_flux", parity), stencil("final_state", parity)]);
    commands
}

impl GpuZone {
    /// The zone of `Solver::new`'s arguments on the device `policy` picks. Refuses what `Solver::new` refuses, a
    /// receiver port and inflows of different start-up times ("not supported yet"), and a mesh whose buffers exceed
    /// the device's.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        mesh: &Mesh,
        boundaries: &Boundaries,
        fluid: Fluid,
        dt: f64,
        initial: &dyn Fn([f64; 3]) -> (f64, [f64; 3]),
        limits: &Limits,
        policy: Policy,
        options: Options,
    ) -> Result<GpuZone> {
        let tables = Tables::new(mesh, boundaries, fluid, dt, limits)?;
        let state = initial_state(mesh, boundaries, initial)?;
        GpuZone::with_tables(tables, &state, limits, policy, options)
    }

    /// The same from prepared tables and a state.
    pub fn with_tables(tables: Tables, state: &State, limits: &Limits, policy: Policy, options: Options) -> Result<GpuZone> {
        let device = Device::open(&tables, policy, options)?;
        let (cells, flux) = tables.pack(state)?;
        let cells: Vec<f32> = cells.iter().flatten().map(|&x| x as f32).collect();
        // The device sees f32: values past its range, or a density that rounds to zero, are refused here.
        let rho_ref = tables.constants.rho_ref as f32;
        let sound = cells.iter().enumerate().all(|(i, v)| v.is_finite() && (i % 4 != 3 || rho_ref + v > 0.0));
        if !sound {
            return Err(Error::Invalid("the state is not finite, or its density is not positive, in single precision".into()));
        }
        let flux: Vec<f32> = flux.iter().map(|&x| x as f32).collect();
        if !flux.iter().all(|v| v.is_finite()) {
            return Err(Error::Invalid("a face flux is not finite in single precision".into()));
        }
        // The density at tⁿ⁻¹ starts as the density.
        device.write(Field::State(0), &cells)?;
        device.copy(Field::State(0), Field::State(1))?;
        device.write(Field::Flux(0), &flux)?;
        let max_steps = u64::try_from(limits.max_steps).map_err(|_| Error::Limit("the step limit does not fit 64 bits".into()))?;
        let iterations = tables.iterations();
        let per_step = step_dispatches(0, 0, iterations).len();
        let chunk = usize::try_from(MAX_CHUNK).map_err(|_| Error::Limit("the chunk does not fit the address space".into()))?;
        let resolve_steps = |first: usize| {
            let commands: Vec<Dispatch> = (0..chunk).flat_map(|k| step_dispatches((first + k) % 2, k, iterations)).collect();
            if commands.len() != chunk * per_step {
                return Err(Error::Invalid("a step's dispatch count depends on its parity".into()));
            }
            device.resolve(&commands)
        };
        let steps = [resolve_steps(0)?, resolve_steps(1)?];
        let check = [device.resolve(&[stencil("check_state", 0)])?, device.resolve(&[stencil("check_state", 1)])?];
        let status_ring = [device.status_staging(), device.status_staging()];
        let fields = [Field::State(0), Field::Flux(0)];
        let state_ring = [device.staging(&fields)?, device.staging(&fields)?];
        Ok(GpuZone {
            layout: tables.layout,
            constants: tables.constants,
            rho: tables.rho,
            ramp: tables.ramp,
            time: state.time,
            iterations,
            per_step,
            device,
            steps,
            check,
            done: 0,
            max_steps,
            watching: VecDeque::new(),
            status_ring,
            chunks: 0,
            state_ring,
            requested: None,
            requests: 0,
        })
    }

    /// Advance `steps` steps in submissions of at most [`MAX_CHUNK`]; the solution is checked after each, a cancel is
    /// honoured between them, and the call returns with every check done.
    pub fn advance(&mut self, steps: u64) -> Result<()> {
        self.run(steps, 0)?;
        self.settle(u64::MAX)
    }

    /// [`GpuZone::advance`] without waiting for the last chunks: the check of a chunk is read after the next is
    /// submitted, so the device never idles for it, and the last chunk's stays pending until the next call or
    /// [`GpuZone::state`]. A run that went non-finite is reported up to one chunk later than `advance` reports it.
    pub fn advance_ahead(&mut self, steps: u64) -> Result<()> {
        self.run(steps, AHEAD)
    }

    fn run(&mut self, steps: u64, lag: usize) -> Result<()> {
        if self.done.checked_add(steps).is_none_or(|end| end > self.max_steps) {
            return Err(Error::Fv(FvError::Limit(format!("the run reached its limit of {} steps", self.max_steps))));
        }
        let per_step = self.per_step;
        let mut left = steps;
        while left > 0 {
            let first = self.done == 0;
            let chunk = if first { 1 } else { left.min(MAX_CHUNK) };
            self.device.set_first_step(first);
            let start = usize::from(self.done % 2 == 1);
            let count = usize::try_from(chunk).map_err(|_| Error::Limit("too many dispatches in one submission".into()))? * per_step;
            let body = self.steps[start].get(..count).ok_or_else(|| Error::Invalid("a chunk is longer than the command list".into()))?;
            let last = usize::from((self.done + chunk - 1) % 2 == 1);
            let mut t = self.time;
            let mut records = Vec::with_capacity(usize::try_from(chunk).unwrap_or(0));
            for _ in 0..chunk {
                records.push(clock(self.ramp, self.constants.dt, t).map(|x| x as f32));
                t += self.constants.dt;
            }
            self.device.set_clock(&records)?;
            let slot =
                usize::try_from(self.chunks % RING as u64).map_err(|_| Error::Invalid("the status slot does not fit the address space".into()))?;
            let status = self.status_ring.get(slot).ok_or_else(|| Error::Invalid("the status ring has no such slot".into()))?;
            let pending = self.device.submit_watched(&[body, &self.check[last]], status)?;
            self.chunks += 1;
            self.done += chunk;
            self.time = t;
            left -= chunk;
            self.watching.push_back((self.done, pending));
            while self.watching.len() > lag {
                self.read_status()?;
            }
            fieldcraft_model::progress::check()?;
        }
        Ok(())
    }

    /// Reads the oldest pending status; an error when the chunk it checked left the solution unsound.
    fn read_status(&mut self) -> Result<()> {
        let Some((ended, pending)) = self.watching.pop_front() else { return Ok(()) };
        if Device::status_word(&self.device.collect(pending)?)? != 0 {
            // The later copies still hold their slots: free them before the zone is looked at again.
            while let Some((_, later)) = self.watching.pop_front() {
                let _ = self.device.collect(later);
            }
            return Err(Error::Fv(FvError::Unstable(format!(
                "the solution stopped being finite with a positive density by step {ended} (the time step is past the stability limit of the viscous or convective terms)"
            ))));
        }
        Ok(())
    }

    /// Reads every pending status of a chunk that ended at step `upto` or before.
    fn settle(&mut self, upto: u64) -> Result<()> {
        while self.watching.front().is_some_and(|(ended, _)| *ended <= upto) {
            self.read_status()?;
        }
        Ok(())
    }

    /// Starts the copy of the state now into the next slot of a ring, without waiting: [`GpuZone::take_state`]
    /// returns it. One request at a time.
    pub fn request_state(&mut self) -> Result<()> {
        if self.requested.is_some() {
            return Err(Error::Invalid("a state is already requested and not yet taken".into()));
        }
        let parity = usize::from(self.done % 2 == 1);
        let staging = self.state_ring.get(self.requests % RING).ok_or_else(|| Error::Invalid("the state ring has no such slot".into()))?;
        let pending = self.device.request(&[Field::State(parity), Field::Flux(parity)], staging)?;
        self.requests += 1;
        self.requested = Some((pending, self.done, self.time));
        Ok(())
    }

    /// The state of the pending [`GpuZone::request_state`], or else the state now, after the checks of the chunks up to it
    /// (`Error::Fv(FvError::Unstable)` when one failed). The chunks submitted since a request keep running.
    pub fn take_state(&mut self) -> Result<State> {
        let Some((pending, at, time)) = self.requested.take() else {
            self.settle(u64::MAX)?;
            return self.state();
        };
        self.settle(at)?;
        let mut parts = self.device.collect(pending)?.into_iter();
        let (Some(cells), Some(flux)) = (parts.next(), parts.next()) else {
            return Err(Error::Device("the state readback returned too few fields".into()));
        };
        let floats = |bytes: &[u8]| -> Vec<f32> { bytes.as_chunks::<4>().0.iter().map(|b| f32::from_le_bytes(*b)).collect() };
        let record = |bytes: &[u8; 16]| {
            let mut out = [0.0f32; 4];
            for (o, b) in out.iter_mut().zip(bytes.as_chunks::<4>().0) {
                *o = f32::from_le_bytes(*b);
            }
            out
        };
        let records: Vec<[f32; 4]> = cells.as_chunks::<16>().0.iter().map(record).collect();
        unpack_state(&self.layout, self.constants.rho_ref, &records, &floats(&flux), time)
    }

    /// The state now, read back (ρ = ρ_ref + ρ′ in f64; time: Δt added per step).
    pub fn state(&self) -> Result<State> {
        let parity = usize::from(self.done % 2 == 1);
        let mut fields = self.device.read_fields(&[Field::State(parity), Field::Flux(parity)])?.into_iter();
        let (Some(cells), Some(flux)) = (fields.next(), fields.next()) else {
            return Err(Error::Device("the state readback returned too few fields".into()));
        };
        unpack_state(&self.layout, self.constants.rho_ref, cells.as_chunks::<4>().0, &flux, self.time)
    }

    pub fn steps_done(&self) -> u64 {
        self.done
    }

    /// Sweeps per pressure solve.
    pub fn iterations(&self) -> usize {
        self.iterations
    }

    /// The line bound ρ the sweep count comes from.
    pub fn rho(&self) -> f64 {
        self.rho
    }

    /// Dispatches of one step: its stencil kernels and the sweeps of both solves.
    pub fn dispatches_per_step(&self) -> usize {
        self.per_step
    }

    pub fn layout(&self) -> &Layout {
        &self.layout
    }

    pub fn device(&self) -> &Device {
        &self.device
    }
}
