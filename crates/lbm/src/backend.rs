//! What steps a prepared flow: the CPU scheme in [`crate::flow::Flow`], or a device backend an
//! application registers (a GPU crate above this layer implements the trait and hands a factory
//! to [`register_backend`]; `solve.fluid` picks it when asked). Every backend takes its grid,
//! links and open cells from the [`Flow`] that prepared them, so voxelisation and every boundary
//! rule exist once, here.
//!
//! The CPU result is the reference: a device backend is deterministic on its device and agrees
//! with the CPU within a stated tolerance (its tests say which).

use std::sync::OnceLock;

use crate::flow::{Flow, Group};
use crate::setup::Setup;
use crate::{Error, Result};

/// The density and velocity of every cell (lattice units; zero in solid cells), the
/// temperature (model units) when the flow carries heat (empty otherwise), and the fill level
/// (1 liquid, 0 gas) when it has a free surface (empty otherwise).
#[derive(Debug, Clone, PartialEq)]
pub struct Fields {
    pub density: Vec<f64>,
    pub velocity: Vec<[f64; 3]>,
    pub temperature: Vec<f64>,
    pub fill: Vec<f64>,
}

/// A stepper of one prepared flow.
pub trait Backend {
    /// Final baffle side diagnostics (SI); unsupported backends refuse sheets at setup.
    fn baffles(&self) -> Vec<crate::baffle::BaffleResult> {
        Vec::new()
    }
    /// CPU restart state; device backends deliberately do not support this format.
    #[doc(hidden)]
    fn checkpoint(&mut self, _archive: &mut dyn crate::checkpoint::Archive) -> Result<()> {
        Err(Error::Invalid("checkpoint/resume currently supports only CPU fluid solves".into()))
    }
    /// What steps the flow, for reports: `cpu`, `gpu: <adapter>`.
    fn name(&self) -> String;
    /// Advance `steps` time steps. Fails with [`Error::Unstable`] when a density stops being a
    /// positive number or a lattice speed exceeds [`crate::setup::MAX_LATTICE_SPEED`] (a device
    /// backend may notice at the end of the chunk rather than the step).
    fn advance(&mut self, steps: u64) -> Result<()>;
    fn steps_done(&self) -> u64;
    /// The density and velocity (with the half force) of every cell.
    fn fields(&mut self) -> Result<Fields>;
    /// The total mass of the fluid cells (the sum of every population).
    fn mass(&mut self) -> Result<f64>;
    /// The momentum each force group received in the last step (lattice units: force per step).
    fn forces(&mut self) -> Result<Vec<[f64; 3]>>;
    /// The heat each force group received in the last step (lattice units: temperature times
    /// cell faces per step); empty without heat.
    fn heat(&mut self) -> Result<Vec<f64>>;
    /// The heat each conducting solid radiated to the surroundings in the last step (lattice
    /// units), when one radiates. A backend without radiation refuses such a flow when it is
    /// made, so the default has none.
    fn radiated(&mut self) -> Result<Vec<f64>> {
        Ok(Vec::new())
    }
    /// Each fan's and porous zone's flow and pressure now (lattice units). A backend that does
    /// not step zones refuses a flow with any when it is made, so the default has none.
    fn zones(&mut self) -> Result<Vec<crate::flow::ZoneSample>> {
        Ok(Vec::new())
    }
    /// The largest eddy viscosity over the fluid's own viscosity in the last step. A backend
    /// without a turbulence model refuses a flow with one when it is made, so the default is 0.
    fn eddy_viscosity_ratio(&self) -> f64 {
        0.0
    }
    /// With the Spalart–Allmaras model: ν̃ per cell (lattice units, 0 outside the fluid); `None`
    /// without it. A backend without the model refuses a flow with one when it is made.
    fn nu_tilde(&mut self) -> Result<Option<Vec<f64>>> {
        Ok(None)
    }
    /// With a phase change: the mean over the fluid cells of the solid fraction now. A backend
    /// without melting and freezing refuses a flow with them when it is made, so the default is
    /// none.
    fn frozen(&self) -> Option<f64> {
        None
    }
    /// With a free surface: its mass balance and cell counts now. A backend without free
    /// surfaces refuses a flow with one when it is made, so the default is none.
    fn surface_report(&self) -> Option<crate::surface::SurfaceReport> {
        None
    }
    /// With a free surface: the liquid's extent now, the lowest and highest cell index along each
    /// axis of the cells at least half full (none when no cell is), and its volume in cells.
    fn liquid_extent(&self) -> Option<(Option<([usize; 3], [usize; 3])>, f64)> {
        None
    }
    /// The mean over the fluid cells of the velocity along `axis` (0, 1, 2; lattice units, with
    /// the half force): what a flow held at a constant flow rate controls.
    fn mean_velocity(&mut self, axis: usize) -> Result<f64> {
        let _ = axis;
        Err(Error::Invalid(format!("{} does not report its mean velocity", self.name())))
    }
    /// Set the body acceleration (lattice units) for the steps that follow: a flow held at a
    /// constant flow rate adjusts its driving force as it runs.
    fn set_acceleration(&mut self, a: [f64; 3]) -> Result<()> {
        let _ = a;
        Err(Error::Invalid(format!("{} cannot change its body acceleration while it runs", self.name())))
    }
    /// With Van Driest's damping: the largest y⁺ of a wall cell's centre in the last step. A
    /// backend without damping refuses a flow with it when it is made, so the default is none.
    fn wall_y_plus(&self) -> Option<f64> {
        None
    }
    /// With a shear-dependent fluid: how many cells' relaxation times were clamped. A backend
    /// without shear-dependent viscosity refuses such a flow when it is made, so the default is
    /// none.
    fn viscosity_clamps(&self) -> Option<crate::rheology::Clamps> {
        None
    }
    /// With a characteristic outlet: how many cell updates did not advance its state, because its
    /// balance was not finite and positive or the cell has no fluid cell inside it. A backend without one refuses such a flow when it is
    /// made, so the default is none.
    fn characteristic_held(&self) -> u64 {
        0
    }
    fn groups(&self) -> &[Group];
    fn fluid_cells(&self) -> usize;
    fn is_fluid(&self, cell: usize) -> bool;
    /// The cells of each obstacle that conducts heat (in the setup's order of solids), in cell
    /// order; a backend that does not conduct refuses such a flow when it is made and has none.
    fn conducting(&self) -> &[Vec<u32>];
    /// Per conducting solid, the share of its power generated in the box (less than 1 when a
    /// symmetry plane cuts it); empty without conducting solids.
    fn power_share(&self) -> &[f64];
    /// Obstacles that cover no cell centre.
    fn empty_obstacles(&self) -> &[String];
    /// With interpolated walls, how the obstacles' links bounce back (a backend runs the links
    /// of the flow it was made from).
    fn wall_links(&self) -> Option<crate::flow::WallLinks> {
        None
    }
}

/// Makes a device backend from a prepared flow (its initial state included) and its setup.
pub type BackendFactory = dyn Fn(&Flow, &Setup) -> Result<Box<dyn Backend>> + Send + Sync;

/// The most bytes one buffer may hold on the device the backend would use (`None` when there is
/// no device or it cannot tell): what [`crate::Memory`] checks the population buffer against
/// before a flow is prepared.
pub type BufferLimit = dyn Fn() -> Option<u64> + Send + Sync;

struct Registered {
    make: Box<BackendFactory>,
    buffer_limit: Box<BufferLimit>,
}

static FACTORY: OnceLock<Registered> = OnceLock::new();

/// Register the process's device backend and its device's buffer limit (an application does
/// this once at start; a second registration is ignored).
pub fn register_backend(factory: Box<BackendFactory>, buffer_limit: Box<BufferLimit>) {
    let _ = FACTORY.set(Registered { make: factory, buffer_limit });
}

/// The registered device backend's factory, if an application registered one.
pub fn backend_factory() -> Option<&'static BackendFactory> {
    FACTORY.get().map(|b| b.make.as_ref())
}

/// The registered device's limit on one buffer, when there is one and it tells.
pub fn device_buffer_limit() -> Option<u64> {
    FACTORY.get().and_then(|b| (b.buffer_limit)())
}

/// Whether this machine has a device backend to solve on: one registered, with a device the
/// `FIELDCRAFT_GPU` policy picks; else why not.
pub fn device_available() -> std::result::Result<(), String> {
    if backend_factory().is_none() {
        return Err("this build has no GPU backend".into());
    }
    match device_buffer_limit() {
        Some(_) => Ok(()),
        None => Err("no GPU the FIELDCRAFT_GPU policy accepts was found".into()),
    }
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

/// Allocation-independent capability checks for running `setup` on `choice`, shared by both
/// `solve.fluid` estimates and actual backend creation.
pub fn check_backend(choice: Choice, setup: &Setup) -> Result<()> {
    match choice {
        Choice::Cpu => Ok(()),
        // No device backend has the sheets' exchange or actuator disks yet: refused before one is asked for.
        Choice::Device if setup.domain.has_baffles() => Err(Error::Invalid("baffles are not supported on the GPU yet: solve on the CPU".into())),
        Choice::Device if !setup.domain.actuator_disks.is_empty() => {
            Err(Error::Invalid("actuator disks are not supported on the GPU yet: solve on the CPU (`backend: \"cpu\"`)".into()))
        }
        Choice::Device if setup.domain.characteristic_outlet().is_some() => {
            Err(Error::Invalid("the characteristic outflow is not supported on the GPU yet: solve on the CPU".into()))
        }
        Choice::Device if backend_factory().is_none() => {
            Err(Error::Backend("no GPU backend is available in this build: solve on the CPU (`backend: \"cpu\"`)".into()))
        }
        Choice::Device => Ok(()),
    }
}

/// The backend `choice` names for `flow`.
pub fn backend(choice: Choice, flow: Flow, setup: &Setup) -> Result<Box<dyn Backend>> {
    check_backend(choice, setup)?;
    match choice {
        Choice::Cpu => Ok(Box::new(flow)),
        Choice::Device => match backend_factory() {
            Some(make) => make(&flow, setup),
            None => Err(Error::Backend("no GPU backend is available in this build: solve on the CPU (`backend: \"cpu\"`)".into())),
        },
    }
}
