//! What steps a finite-volume zone: the CPU [`Solver`], or a device backend an application registers at start
//! (`fieldcraft-fv-gpu`, above this layer, implements [`Stepper`] and calls [`register_backend`]). As
//! `fieldcraft_lbm::backend`.

use std::sync::OnceLock;

use fieldcraft_model::progress;

use crate::boundary::Boundaries;
use crate::mesh::Mesh;
use crate::step::{Fluid, Solver, State};
use crate::{Error, Limits, Result};

/// Advances one zone's state in time steps.
pub trait Stepper {
    /// `cpu` or `gpu: <adapter>`.
    fn name(&self) -> String;
    /// Advance `steps` time steps; stops with `Error::Limit` past the run's step cap and `Error::Cancelled` when the
    /// caller cancelled it between steps. A device stepper may return before the steps are done and report an
    /// `Error::Unstable` from them at a later `advance`, or at the `state` that follows them.
    fn advance(&mut self, steps: u64) -> Result<()>;
    /// Starts the copy of the state now, to come from the next [`Stepper::state`] while later steps run; `None` then.
    /// A stepper with nothing to overlap returns the state itself.
    fn request_state(&mut self) -> Result<Option<State>> {
        self.state().map(Some)
    }
    /// The state of the last [`Stepper::request_state`] not yet returned, else the state now (a copy).
    /// `Error::Unstable` when a step up to that state left the solution not finite.
    fn state(&mut self) -> Result<State>;
    fn steps_done(&self) -> u64;
    /// The pressure solve's line bound ρ and its Chebyshev iterations per solve.
    fn pressure_solve(&self) -> (f64, usize);
}

impl Stepper for Solver<'_> {
    fn name(&self) -> String {
        "cpu".into()
    }

    fn advance(&mut self, steps: u64) -> Result<()> {
        for _ in 0..steps {
            progress::check().map_err(|_| Error::Cancelled)?;
            self.step()?;
        }
        Ok(())
    }

    fn state(&mut self) -> Result<State> {
        Ok(Solver::state(self).clone())
    }

    fn steps_done(&self) -> u64 {
        self.steps() as u64
    }

    fn pressure_solve(&self) -> (f64, usize) {
        Solver::pressure_solve(self)
    }
}

/// Makes a device stepper for (mesh, boundaries, fluid, time step, initial field, limits); refuses what it does not support.
pub type StepperFactory = dyn for<'a> Fn(&'a Mesh, &'a Boundaries, Fluid, f64, &dyn Fn([f64; 3]) -> (f64, [f64; 3]), &Limits) -> Result<Box<dyn Stepper + 'a>>
    + Send
    + Sync;

static FACTORY: OnceLock<Box<StepperFactory>> = OnceLock::new();

/// Registers the process's device stepper factory (an application does this once at start; a second registration is
/// ignored).
pub fn register_backend(factory: Box<StepperFactory>) {
    let _ = FACTORY.set(factory);
}

/// The registered device factory, if an application registered one.
pub fn backend_factory() -> Option<&'static StepperFactory> {
    FACTORY.get().map(|f| f.as_ref())
}

/// Which backend a solve asks for.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Choice {
    /// The CPU scheme: the reference, bit for bit reproducible.
    #[default]
    Cpu,
    /// The registered device backend; an error when none is registered.
    Device,
}

impl Choice {
    /// `cpu` or `gpu`, exactly.
    pub fn parse(s: &str) -> Option<Choice> {
        match s {
            "cpu" => Some(Choice::Cpu),
            "gpu" => Some(Choice::Device),
            _ => None,
        }
    }
}
