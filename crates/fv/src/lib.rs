//! FieldCraft's finite-volume flow solver: the body-fitted wall zone of the zonal hybrid with the
//! lattice Boltzmann solver (docs/solvers/literature.md, Part U), and the core of M26.
//!
//! It solves the isothermal, weakly compressible Navier–Stokes equations with the lattice's
//! equation of state p = c_s²ρ, cell-centred and collocated (ρ and ρu at cell centres) on meshes
//! of hex8 and wedge6 cells (from the block mesher) through a face list.
//!
//! - [`mesh`]: the face list (owner, neighbour or boundary patch, area vector, centre), cell
//!   volumes and centroids, periodic face pairs, and the per-face geometry the operators share.
//! - [`geometry`]: the face geometry as flat arrays, computed once per mesh.
//! - [`gradient`]: least-squares cell gradients, exact for linear fields.
//! - [`lines`]: lines of cells from the walls, the line preconditioner's bound and the Chebyshev
//!   iteration count of the pressure solve.
//! - [`pressure`]: the pressure Helmholtz solve: line-preconditioned Chebyshev iteration, f64 and
//!   parallel over fixed blocks of lines.
//! - [`flux`]: the face operators: mass balance, kinetic-energy-conserving convection, viscous
//!   stress, face pressures and the filtered pressure-difference flux.
//! - [`boundary`]: walls, inflow, outflow and receiver ports, and the port's two cell layers.
//! - [`absorb`]: absorbing layers next to open boundaries.
//! - [`step`]: the fractional-step solver: predictor, Helmholtz equation of the pressure
//!   increment by line-preconditioned Chebyshev iteration, correction of cells and face fluxes.
//! - [`force`]: the force and moment of the fluid on wall patches, pressure and friction apart.
//! - [`backend`]: the stepper interface the CPU solver implements, and the device backend registration.
//! - [`shedding`]: the shedding frequency of a lift history, for the Strouhal number.
//! - [`result`]: a solved step as the application keeps and saves it.
//!
//! # Determinism
//! Double precision. Every per-cell sum is gathered by its cell over its faces in face order, and
//! threads run through [`fieldcraft_parallel`] on fixed blocks, so the same input gives the same
//! numbers bit for bit on any number of threads and on every platform.
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]
#![forbid(unsafe_code)]
// Small dense kernels read as the textbook formulas with index loops.
#![allow(clippy::needless_range_loop)]

pub mod absorb;
pub mod backend;
pub mod boundary;
pub mod flux;
pub mod force;
pub mod geometry;
pub mod gradient;
pub mod lines;
pub mod mesh;
pub mod pressure;
pub mod result;
pub mod shedding;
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
    Mesh(#[from] fieldcraft_mesh::Error),
    /// The solution stopped being finite or its density stopped being positive.
    #[error("{0}")]
    Unstable(String),
    /// The run was cancelled between steps (the caller's progress reported it).
    #[error("cancelled")]
    Cancelled,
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
    /// Time steps of one run.
    pub max_steps: usize,
    /// Cells of one line: one device thread solves a line in sequence; a longer walk is split, which
    /// costs only the coupling across the cut (the bound counts it).
    pub max_line_cells: usize,
    /// Chebyshev iterations of one pressure solve, fixed at set-up from the line bound.
    pub max_solve_iterations: usize,
}

impl Limits {
    /// A memory cap on the CPU reference: it holds about 3 kB per hex cell (the face records and the flat
    /// geometry, the gradient and fit inverses, the line solve and the step's buffers), so 6 M cells take about
    /// 16 GB. A device backend caps its own zone from its buffer limit.
    pub const MAX_CELLS: usize = 6_000_000;
    /// The lattice solver's cap on steps (`fieldcraft_lbm::Limits::MAX_STEPS`): the coupled zone runs
    /// in step with it.
    pub const MAX_STEPS: usize = 10_000_000;
    /// A work cap on one line thread's sequential sweep, not an accuracy setting (a split line stays valid,
    /// at the cost of its cut in ρ). A wall layer graded from aspect ratio 1000 to the lattice spacing has
    /// ⌈ln 1000/ln r⌉ cells at growth r, then the zone's uniform cells (6 in the design): 38 + 6 = 44 at r = 1.2; 1024
    /// keeps such a column whole down to growth 1.007 (991 + 6 cells), gentler than any layer mesher grows.
    pub const MAX_LINE_CELLS: usize = 1024;
    /// A work cap on one pressure solve; a mesh and time step needing more are refused at set-up. At full f64
    /// precision (τ = 2⁻⁵³, ln(2/τ) ≈ 37.4) k ≈ 18.7√κ, so the cap admits κ up to about 2.9·10⁵: an
    /// across-line acoustic CFL of about 380 (κ = 1 + 2σ²), past every step the zone takes (CFL ≤ 25).
    pub const MAX_SOLVE_ITERATIONS: usize = 10_000;
}

impl Default for Limits {
    fn default() -> Limits {
        Limits {
            max_cells: Limits::MAX_CELLS,
            max_steps: Limits::MAX_STEPS,
            max_line_cells: Limits::MAX_LINE_CELLS,
            max_solve_iterations: Limits::MAX_SOLVE_ITERATIONS,
        }
    }
}
