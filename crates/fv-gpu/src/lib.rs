//! FieldCraft's finite-volume zone on the GPU: the fv step as wgpu compute shaders in single
//! precision, checked against the CPU f64 reference. The device comes from `fieldcraft_gpu::compute`.
//!
//! Modules: `layout` (the device order of cells and lines), `tables` (the host tables), `native` (the device and its
//! dispatches), `zone` (`GpuZone`, the stepping zone).
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]
#![forbid(unsafe_code)]

// `common.wgsl`'s `SHARE` is the CPU's.
const _: () = assert!(fieldcraft_fv::flux::EXTRAPOLATION_SHARE == 0.5);

#[cfg(not(target_arch = "wasm32"))]
pub mod backend;
pub mod layout;
#[cfg(not(target_arch = "wasm32"))]
pub mod native;
pub mod tables;
#[cfg(not(target_arch = "wasm32"))]
mod zone;
#[cfg(not(target_arch = "wasm32"))]
pub use backend::register;
#[cfg(not(target_arch = "wasm32"))]
pub use zone::GpuZone;

/// In the browser there is no device backend yet: registering is a no-op and finite-volume steps stay on the CPU.
#[cfg(target_arch = "wasm32")]
pub fn register() {}

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("invalid input: {0}")]
    Invalid(String),
    #[error("limit reached: {0}")]
    Limit(String),
    #[error("no GPU device")]
    NoDevice,
    #[error("GPU: {0}")]
    Device(String),
    #[error(transparent)]
    Fv(#[from] fieldcraft_fv::Error),
    /// The command was cancelled between submissions.
    #[error(transparent)]
    Cancelled(#[from] fieldcraft_model::Error),
}

pub type Result<T> = std::result::Result<T, Error>;

/// A count or index as a 32-bit device word, or a limit error naming `what`.
pub(crate) fn to_u32(n: usize, what: &str) -> Result<u32> {
    u32::try_from(n).map_err(|_| Error::Limit(format!("{what}: {n} does not fit the device's 32-bit indices")))
}
