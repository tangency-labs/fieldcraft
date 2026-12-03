//! FieldCraft's finite-volume flow solver: the body-fitted wall zone of the zonal hybrid with the
//! lattice Boltzmann solver (docs/solvers/literature.md, Part U), and the core of M26.
//!
//! It solves the isothermal, weakly compressible Navier–Stokes equations with the lattice's
//! equation of state p = c_s²ρ, cell-centred and collocated (ρ and ρu at cell centres) on meshes
//! of hex8 and wedge6 cells (from the block mesher) through a face list.
//!
//! - [`mesh`]: the face list (owner, neighbour or boundary patch, area vector, centre), cell
//!   volumes and centroids, periodic face pairs, and the per-face geometry the operators share.
//! - [`gradient`]: least-squares cell gradients, exact for linear fields.
//! - [`flux`]: the face operators: mass balance, kinetic-energy-conserving convection, viscous
//!   stress, face pressures and the filtered pressure-difference flux.
//! - [`boundary`]: walls, inflow, outflow and receiver ports, and the port's two cell layers.
//! - [`step`]: the fractional-step solver: predictor, Helmholtz equation of the pressure
//!   increment factored once, correction of cells and face fluxes.
//! - [`force`]: the force and moment of the fluid on wall patches, pressure and friction apart.
//!
//! # Determinism
//! Double precision. Every per-cell sum is gathered by its cell over its faces in face order, and
//! threads run through [`fieldcraft_parallel`] on fixed blocks, so the same input gives the same
//! numbers bit for bit on any number of threads and on every platform.
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]
#![forbid(unsafe_code)]
// Small dense kernels read as the textbook formulas with index loops.
#![allow(clippy::needless_range_loop)]

pub mod boundary;
pub mod flux;
pub mod force;
pub mod gradient;
pub mod mesh;
pub mod step;
#[cfg(test)]
mod testing;
mod vec3;

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum Error {
    #[error("invalid input: {0}")]
    Invalid(String),
    #[error("not supported yet: {0}")]
    NotSupported(String),
    #[error("limit reached: {0}")]
    Limit(String),
    #[error(transparent)]
    Solver(#[from] fieldcraft_solver::Error),
    #[error(transparent)]
    Mesh(#[from] fieldcraft_mesh::Error),
    /// A broken internal invariant (a bug), reported instead of a panic.
    #[error("internal error: {0}")]
    Internal(String),
}

pub type Result<T> = std::result::Result<T, Error>;

/// Caps on the size and length of a solution.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Limits {
    /// Cells of the mesh.
    pub max_cells: usize,
    /// Entries of the pressure equation's Cholesky factor (8 bytes each).
    pub max_factor_entries: usize,
    /// Time steps of one run.
    pub max_steps: usize,
}

impl Limits {
    /// One pressure unknown per cell: the implicit solver's cap on unknowns.
    pub const MAX_CELLS: usize = fieldcraft_solver::Limits::MAX_DOFS;
    pub const MAX_FACTOR_ENTRIES: usize = fieldcraft_solver::Limits::MAX_FACTOR_ENTRIES;
    /// The lattice solver's cap on steps (`fieldcraft_lbm::Limits::MAX_STEPS`): the coupled zone runs
    /// in step with it.
    pub const MAX_STEPS: usize = 10_000_000;
}

impl Default for Limits {
    fn default() -> Limits {
        Limits { max_cells: Limits::MAX_CELLS, max_factor_entries: Limits::MAX_FACTOR_ENTRIES, max_steps: Limits::MAX_STEPS }
    }
}
