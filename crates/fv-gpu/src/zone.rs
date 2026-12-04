//! The zone stepping on the device: `fieldcraft_fv::step::Solver`'s step in single precision.

use fieldcraft_fv::boundary::Boundaries;
use fieldcraft_fv::mesh::Mesh;
use fieldcraft_fv::step::{Fluid, State, initial_state};
use fieldcraft_fv::{Error as FvError, Limits};
use fieldcraft_gpu::select::Policy;

use crate::native::{Device, Dispatch, Field, Options, Over};
use crate::tables::Tables;
use crate::{Error, Result};

/// Steps per submission: the stability check and a cancel take effect between submissions.
const MAX_CHUNK: u64 = 64;
/// Dispatches of a step besides the sweeps (the two solves run `iterations` sweeps each): gradients, forces, flux_rhs,
/// pass_gradients, pass_predict, pass_convect, flux_rhs, final_flux, final_state.
const STENCIL_DISPATCHES: usize = 9;

/// A finite-volume zone stepping on the device.
pub struct GpuZone {
    tables: Tables,
    device: Device,
    steps: u64,
    max_steps: u64,
}

fn stencil(kernel: &'static str, bind: usize) -> Dispatch {
    Dispatch { kernel, bind, over: Over::Slots }
}

impl GpuZone {
    /// The zone of `Solver::new`'s arguments on the device `policy` picks. Refuses what `Solver::new` refuses, an
    /// inflow or a port ("not supported yet"), and a mesh whose buffers exceed the device's.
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
        let flux: Vec<f32> = flux.iter().map(|&x| x as f32).collect();
        // The density at tⁿ⁻¹ starts as the density.
        device.write(Field::State(0), &cells)?;
        device.write(Field::State(1), &cells)?;
        device.write(Field::Flux(0), &flux)?;
        let max_steps = u64::try_from(limits.max_steps).map_err(|_| Error::Limit("the step limit does not fit 64 bits".into()))?;
        Ok(GpuZone { tables, device, steps: 0, max_steps })
    }

    /// Advance `steps` steps. One 16-byte readback at the end tells whether the solution stayed finite.
    pub fn advance(&mut self, steps: u64) -> Result<()> {
        if self.steps.checked_add(steps).is_none_or(|end| end > self.max_steps) {
            return Err(Error::Fv(FvError::Limit(format!("the run reached its limit of {} steps", self.max_steps))));
        }
        let mut left = steps;
        while left > 0 {
            let first = self.steps == 0;
            let chunk = if first { 1 } else { left.min(MAX_CHUNK) };
            self.device.set_first_step(first);
            let commands = self.commands(chunk)?;
            self.device.run(&commands)?;
            self.steps += chunk;
            left -= chunk;
        }
        if self.device.take_status()? != 0 {
            return Err(Error::Fv(FvError::Invalid(format!(
                "the solution stopped being finite with a positive density by step {} (the time step is past the stability limit of the viscous or convective terms)",
                self.steps
            ))));
        }
        Ok(())
    }

    /// The command list of `chunk` steps from the current parity, ending in the state check.
    fn commands(&self, chunk: u64) -> Result<Vec<Dispatch>> {
        let iterations = self.tables.iterations;
        let per_step = STENCIL_DISPATCHES + 2 * iterations;
        let count = usize::try_from(chunk).ok().and_then(|c| c.checked_mul(per_step)).and_then(|n| n.checked_add(1));
        let mut commands = Vec::new();
        commands
            .try_reserve(count.ok_or_else(|| Error::Limit("too many dispatches in one submission".into()))?)
            .map_err(|_| Error::Limit("the command list does not fit in memory".into()))?;
        let sweeps =
            |commands: &mut Vec<Dispatch>| commands.extend((0..iterations).map(|i| Dispatch { kernel: "sweep", bind: i, over: Over::Chunks }));
        let mut parity = 0;
        for k in 0..chunk {
            parity = usize::from((self.steps + k) % 2 == 1);
            commands.extend([stencil("gradients", parity), stencil("forces", parity), stencil("flux_rhs", parity)]);
            sweeps(&mut commands);
            commands.extend([
                stencil("pass_gradients", parity),
                stencil("pass_predict", parity),
                stencil("pass_convect", parity),
                stencil("flux_rhs", parity),
            ]);
            sweeps(&mut commands);
            commands.extend([stencil("final_flux", parity), stencil("final_state", parity)]);
        }
        commands.push(stencil("check_state", parity));
        Ok(commands)
    }

    /// The state now, read back (ρ = ρ_ref + ρ′ in f64; time = steps · Δt).
    pub fn state(&self) -> Result<State> {
        let parity = usize::from(self.steps % 2 == 1);
        let cells = self.device.read(Field::State(parity))?;
        let flux = self.device.read(Field::Flux(parity))?;
        let records: Vec<[f32; 4]> = cells.as_chunks::<4>().0.to_vec();
        self.tables.unpack(&records, &flux, self.steps as f64 * self.tables.constants.dt)
    }

    pub fn steps_done(&self) -> u64 {
        self.steps
    }

    /// Sweeps per pressure solve.
    pub fn iterations(&self) -> usize {
        self.tables.iterations
    }

    /// The line bound ρ the sweep count comes from.
    pub fn rho(&self) -> f64 {
        self.tables.rho
    }

    /// Dispatches of one step: 10 + 2 · iterations.
    pub fn dispatches_per_step(&self) -> usize {
        STENCIL_DISPATCHES + 2 * self.tables.iterations
    }

    pub fn tables(&self) -> &Tables {
        &self.tables
    }

    pub fn device(&self) -> &Device {
        &self.device
    }
}
