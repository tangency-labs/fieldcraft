//! Meshing on the GPU, two devices `fieldcraft_mesh` drives through its seams:
//!
//! - **Projection smoothing.** [`GpuSweep`] runs the free (interior) nodes of `fieldcraft_mesh`'s
//!   coloured Winslow sweeps with the compute shader of `sweep.wgsl`, the CPU sweep's update and
//!   guarded step written for the device; `fieldcraft_mesh::project` drives it through its sweep
//!   device ([`fieldcraft_mesh::project::device`]) colour by colour and moves the boundary nodes
//!   on the geometry itself.
//!
//!   Single precision, positions relative to the mesh's centre: the CPU's coloured sweeps are the
//!   reference. The device is deterministic on itself and gives the same verdicts as they do with
//!   a smallest scaled Jacobian within 0.02 of theirs: near the guard's thresholds a step accepted
//!   in double precision can be refused in single (or the reverse), and over many sweeps the grids
//!   part (the meshing skill's corpus: up to ±0.015 on one part, on a GB10 and an M4 Max). On
//!   curved analytic parts the nodes agree within a few millionths of an element
//!   (`tests/agreement.rs`). The mesh is certified on the CPU in double precision afterwards, as
//!   always.
//!
//! - **The shell's fields** (#1463). [`GpuField`] runs the colour phases of the orientation and
//!   position fields of `mesh.shell`'s field method (Instant Meshes, Jakob et al. 2015) with the
//!   kernels of `field.wgsl`, the CPU's updates written for the device, one dispatch per phase
//!   and one readback of the summed moves per sweep; `fieldcraft_mesh::shell::field` drives it
//!   through its field device ([`fieldcraft_mesh::shell::field::device`]) level by level and keeps
//!   the hierarchy, the starts and the carry between levels, the sweep caps and cancelling, and
//!   the levels too small to pay for a dispatch.
//!
//!   Single precision, each lattice point and each link relative to its vertex, so the precision is
//!   relative to the element, not the model: the CPU field is the reference. The device is
//!   deterministic on itself; its field agrees with the CPU's within the tolerances
//!   `tests/fields.rs` states (the turn between the two crosses, the singularities, the lattice
//!   points in steps), and the mesh made on it is made and certified on the CPU in double precision.
//!   The mesh can still differ from one device to another, where a small difference in the field
//!   moves a lattice point across the boundary of a triangle or of the clearance.
//!
//! Both use the device `fieldcraft_gpu`'s adapter policy picks (`FIELDCRAFT_GPU`).
//!
//! Sources: the projection smoother's (Winslow 1967; Thompson, Warsi and Mastin 1985; Thomas and
//! Middlecoff 1980; Knupp 2001 for the scaled Jacobian) and the fields' (W. Jakob, M. Tarini,
//! D. Panozzo, O. Sorkine-Hornung, *Instant field-aligned meshes*, ACM TOG 34(6), 2015, §3.4 for
//! the parallel colour phases; J. Huang, Y. Zhou, M. Nießner, J. R. Shewchuk, L. J. Guibas,
//! *QuadriFlow*, Computer Graphics Forum 37(5), 2018, for the same field steps on a GPU).
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]
#![forbid(unsafe_code)]

#[cfg(not(target_arch = "wasm32"))]
mod adapter;
#[cfg(not(target_arch = "wasm32"))]
mod field;
#[cfg(not(target_arch = "wasm32"))]
mod native;
#[cfg(not(target_arch = "wasm32"))]
pub use field::GpuField;
#[cfg(not(target_arch = "wasm32"))]
pub use native::GpuSweep;

/// Register the GPU as the process's projection-smoothing and shell-field device (an application
/// does this once at start).
#[cfg(not(target_arch = "wasm32"))]
pub fn register() {
    native::register();
    field::register();
}

/// In the browser there is no device yet (WebGPU later): registering is a no-op, and a projection
/// or a shell field with the GPU backend reports that none is registered.
#[cfg(target_arch = "wasm32")]
pub fn register() {}
