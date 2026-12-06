//! The device zone as the finite-volume stepper an application registers with `fieldcraft_fv::backend`.

use fieldcraft_fv::backend::{Stepper, register_backend};
use fieldcraft_fv::boundary::Boundaries;
use fieldcraft_fv::mesh::Mesh;
use fieldcraft_fv::step::{Fluid, State};
use fieldcraft_fv::{Error as FvError, Limits};
use fieldcraft_gpu::select::Policy;

use crate::native::Options;
use crate::{Error, GpuZone};

/// Maps a zone error to the stepper's: a refusal of the case or of the device is `NotSupported` (the automatic choice
/// falls back to the CPU); a failed run is `Invalid`.
fn to_fv(e: Error) -> FvError {
    match e {
        Error::Fv(e) => e,
        Error::Cancelled(fieldcraft_model::Error::Cancelled) => FvError::Cancelled,
        Error::Cancelled(e) => FvError::Invalid(e.to_string()),
        Error::NoDevice => FvError::NotSupported("no GPU device the FIELDCRAFT_GPU policy accepts".into()),
        Error::Limit(s) => FvError::Limit(s),
        Error::Invalid(s) => FvError::Invalid(s),
        Error::Device(s) => FvError::Invalid(format!("GPU: {s}")),
    }
}

/// Opening a zone: a device that cannot take it is `NotSupported`, so the automatic choice falls back.
fn open_error(e: Error) -> FvError {
    match e {
        Error::Device(s) => FvError::NotSupported(format!("the GPU cannot open this zone: {s}")),
        e => to_fv(e),
    }
}

impl Stepper for GpuZone {
    fn name(&self) -> String {
        format!("gpu: {}", self.device().adapter_name())
    }

    fn advance(&mut self, steps: u64) -> Result<(), FvError> {
        GpuZone::advance_ahead(self, steps).map_err(to_fv)
    }

    fn request_state(&mut self) -> Result<Option<State>, FvError> {
        GpuZone::request_state(self).map_err(to_fv)?;
        Ok(None)
    }

    fn state(&mut self) -> Result<State, FvError> {
        GpuZone::take_state(self).map_err(to_fv)
    }

    fn steps_done(&self) -> u64 {
        GpuZone::steps_done(self)
    }

    fn pressure_solve(&self) -> (f64, usize) {
        (self.rho(), self.iterations())
    }
}

/// Registers the device stepper with `fieldcraft_fv` (an application does this once at start): finite-volume steps run
/// on the device `FIELDCRAFT_GPU` picks.
pub fn register() {
    register_backend(Box::new(
        |mesh: &Mesh, boundaries: &Boundaries, fluid: Fluid, dt: f64, initial: &dyn Fn([f64; 3]) -> (f64, [f64; 3]), limits: &Limits| {
            let policy = Policy::from_env().map_err(|e| FvError::NotSupported(e.to_string()))?;
            let zone = GpuZone::new(mesh, boundaries, fluid, dt, initial, limits, policy, Options::default()).map_err(open_error)?;
            Ok(Box::new(zone) as Box<dyn Stepper + '_>)
        },
    ));
}
