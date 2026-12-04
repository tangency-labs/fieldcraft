//! FieldCraft's finite-volume zone on the GPU: the fv step as wgpu compute shaders in single
//! precision, checked against the CPU f64 reference. The device comes from `fieldcraft_gpu::compute`.
//!
//! Modules: `layout` (the device order of cells and lines), `tables` (the host tables), `native` (the device and its
//! dispatches), `zone` (`GpuZone`, the stepping zone).
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]
#![forbid(unsafe_code)]

pub mod layout;
#[cfg(not(target_arch = "wasm32"))]
pub mod native;
pub mod tables;
#[cfg(not(target_arch = "wasm32"))]
mod zone;
#[cfg(not(target_arch = "wasm32"))]
pub use zone::GpuZone;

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
}

pub type Result<T> = std::result::Result<T, Error>;
