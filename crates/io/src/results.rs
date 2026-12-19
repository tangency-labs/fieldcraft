//! The solved results of a model file: per solved step what its solver reported, with the hash of the
//! definition it was solved from, so a model opens with its results and shows them without solving again.
//!
//! Format 7 packs them as a results store ([`crate::packed`]); formats 3 to 6 kept them in `results.bin`, read by
//! [`legacy`]. Every result is checked by its kind's check ([`crate::rstore::kinds::check_solved`]) before it is
//! written, and a result read back from format 7 is checked the same way before it is used.

pub mod legacy;

use fieldcraft_explicit::ExplicitResult;
use fieldcraft_lbm::FluidResult;
use fieldcraft_model::Model;
use fieldcraft_solver::StepResult;
use sha2::{Digest, Sha256};

use crate::{Geometry, MAX_FILE_BYTES};

/// The part's name in a format 3 to 6 file.
pub const PART: &str = "results.bin";

/// Largest results part read or written.
pub const MAX_BYTES: u64 = MAX_FILE_BYTES;

/// Most steps a results part holds.
pub const MAX_STEPS: usize = 10_000;

/// Most cells of a stored fluid grid: a bound of the format, the same on every target, so it is a
/// `u64` (as a `usize` it would be no bound on a 32-bit target). [`cell_count`] checks it.
pub const MAX_CELLS: u64 = u32::MAX as u64;

/// The cells of a grid of `cells` along each axis: 1 to [`MAX_CELLS`], counted in `u64`, and as
/// many as this target can hold; `None` otherwise.
pub(crate) fn cell_count(cells: [usize; 3]) -> Option<usize> {
    cells
        .iter()
        .try_fold(1u64, |n, &c| u64::try_from(c).ok().filter(|&c| c > 0).and_then(|c| n.checked_mul(c)))
        .filter(|&n| n <= MAX_CELLS)
        .and_then(|n| usize::try_from(n).ok())
}

/// A step's result as a solver reported it.
#[derive(Debug, Clone, PartialEq)]
pub enum Solved {
    /// A static, frequency, buckling, heat transfer, cavity, harmonic, magnetostatic or driven step.
    Implicit(StepResult),
    Explicit(ExplicitResult),
    Fluid(Box<FluidResult>),
    FluidFv(Box<fieldcraft_fv::result::FvResult>),
}

/// A step's result to write, borrowed.
#[derive(Debug, Clone, Copy)]
pub enum SolvedRef<'a> {
    Implicit(&'a StepResult),
    Explicit(&'a ExplicitResult),
    Fluid(&'a FluidResult),
    FluidFv(&'a fieldcraft_fv::result::FvResult),
}

impl Solved {
    pub fn as_ref(&self) -> SolvedRef<'_> {
        match self {
            Solved::Implicit(r) => SolvedRef::Implicit(r),
            Solved::Explicit(r) => SolvedRef::Explicit(r),
            Solved::Fluid(r) => SolvedRef::Fluid(r),
            Solved::FluidFv(r) => SolvedRef::FluidFv(r),
        }
    }

    pub fn step(&self) -> &str {
        self.as_ref().step()
    }
}

impl<'a> SolvedRef<'a> {
    pub fn step(&self) -> &'a str {
        match self {
            SolvedRef::Implicit(r) => r.step(),
            SolvedRef::Explicit(r) => &r.step,
            SolvedRef::Fluid(r) => &r.step,
            SolvedRef::FluidFv(r) => &r.step,
        }
    }
}

/// A step's result as a file holds it: the definition it was solved from, by its hash.
#[derive(Debug, Clone, PartialEq)]
pub struct Stored {
    /// [`definition_hash`] when the step was solved.
    pub definition: [u8; 32],
    pub result: Solved,
}

/// A step's result to write.
#[derive(Debug, Clone, Copy)]
pub struct StoredRef<'a> {
    pub definition: [u8; 32],
    pub result: SolvedRef<'a>,
}

/// The SHA-256 of what solving step `step` of `model` reads ([`Model::step_inputs`]: the mesh,
/// the definitions the step uses and the step itself) and of the geometry files the model is
/// built on (by their content's hash; a fluid step's obstacles come from them), or `None` when
/// there is no such step. A result whose step's hash is the same describes the model as it is.
pub fn definition_hash(model: &Model, step: &str, geometry: &Geometry) -> Option<[u8; 32]> {
    /// Hashes what is written to it.
    struct HashWriter(Sha256);
    impl std::io::Write for HashWriter {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            self.0.update(buf);
            Ok(buf.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let inputs = model.step_inputs(step)?;
    let mut h = HashWriter(Sha256::new());
    serde_json::to_writer(&mut h, &inputs).ok()?;
    for source in geometry.design.iter().chain(&geometry.meshes) {
        h.0.update(b"\0");
        h.0.update(source.sha256().as_bytes());
    }
    Some(h.0.finalize().into())
}

#[cfg(test)]
mod tests {
    use super::{MAX_CELLS, cell_count};

    /// A grid counts 1 to `MAX_CELLS` cells; an empty axis or one cell past the bound is refused.
    #[test]
    fn a_grid_counts_up_to_the_formats_cells() {
        assert_eq!(cell_count([2, 3, 4]), Some(24));
        assert_eq!(cell_count([0, 3, 4]), None);
        let past = usize::try_from(MAX_CELLS / 2 + 1).ok();
        assert_eq!(past.and_then(|n| cell_count([n, 2, 1])), None);
    }
}
