//! FieldCraft's implicit solver: linear static, frequency and harmonic analysis of a model's steps.
//!
//! The pipeline, for one step of a [`fieldcraft_model::Model`]:
//! 1. **System** ([`system`]): the model is resolved; every section's elements become solid
//!    elements with their material's elasticity and the section's formulation
//!    ([`fieldcraft_fem`] kernels); the step's boundary conditions give the prescribed degrees of
//!    freedom, its loads the load vector (forces and tractions as the model distributes them,
//!    consistent pressure loads, gravity and body forces).
//! 2. **Assembly** ([`sparse`]) on the node graph, elements in label order.
//! 3. **Ordering** ([`ordering`]): nested dissection of the nodes; the free degrees of freedom
//!    are numbered in that order and the prescribed ones eliminated (u_p moved to the right-hand
//!    side), with no penalty numbers.
//! 4. **Solution** ([`cholesky`]): sparse Cholesky; reactions K u − f at the prescribed degrees
//!    of freedom; stresses at the integration points, extrapolated and averaged at the nodes, and
//!    von Mises. Frequency analysis ([`eigen`]) runs shift-invert block Lanczos on the same
//!    kind of factorization; implicit dynamic steps ([`implicit_dynamic`]) step through time on
//!    one factorization of M + (1 + α) γ h C + (1 + α) β h² K. Indefinite matrices (tangents past
//!    a limit point, strained mixed elements, shifted operators) are factored by the symmetric
//!    indefinite LDLᵀ ([`ldlt`]) on the same symbolic factorization, which also counts their
//!    negative eigenvalues.
//!
//! Element matrices and stresses, the factorization's subtrees and dense tiles, the Lanczos
//! block solves and matrix products run on threads ([`fieldcraft_parallel`]), but every number
//! is computed by one task in an order fixed by the model alone and sums are taken in a fixed
//! order, so the same model gives the same numbers bit for bit on any number of threads and on
//! every platform; sizes and iterations are capped by [`Limits`].
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]
#![forbid(unsafe_code)]
// Matrix kernels read as the textbook formulas with index loops.
#![allow(clippy::needless_range_loop)]

pub mod analysis;
pub mod buckle;
pub mod cavity;
pub mod cholesky;
pub mod constraints;
pub mod contact;
mod cyclic;
pub mod discrete;
pub mod driven;
pub(crate) mod edges;
pub mod eigen;
pub mod excitation;
pub mod harmonic;
pub mod heat;
pub mod implicit_dynamic;
pub mod ldlt;
pub mod magnetostatic;
pub mod mass;
pub mod nonlinear;
pub mod ordering;
pub mod psd;
pub mod radiation;
pub mod scalar;
pub mod section;
pub mod sparse;
pub mod system;
mod tem;
pub mod tie;

pub use analysis::{
    ElementStress, FrequencyOptions, FrequencyResult, Location, MassKind, Mode, PointResult, StaticResult, Stats, StepResult, solve_frequency,
    solve_static,
};
pub use buckle::{Buckling, BucklingResult, solve_buckle};
pub use cavity::{CavityMode, CavityResult, solve_cavity};
pub use driven::{
    DrivenField, DrivenPoint, DrivenResult, FarFieldPoint, FarFieldRequest, LUMPED, PatternPoint, PortMode, decibels_and_phase, magnitude_and_phase,
    solve_driven, solve_driven_fields, solve_driven_with,
};
pub use harmonic::{HarmonicFrame, HarmonicOptions, HarmonicResult, solve_harmonic};
pub use heat::{HeatResult, solve_heat};
pub use implicit_dynamic::{DynamicEnergy, DynamicFrame, DynamicHistory, DynamicResult, ImplicitDynamicOptions, solve_implicit_dynamic};
pub use magnetostatic::{BodyForce, ElementB, MagnetostaticResult, solve_magnetostatic};
pub use mass::{ElementGroup, MassBy, MissingMembers, ModelMass, PointMasses, Principal, RigidMass, model_mass};
pub use nonlinear::{solve_nonlinear, solve_nonlinear_chain, solve_nonlinear_from};
pub use psd::{PsdDamping, PsdInput, PsdInterpolation, PsdResult, solve_psd};

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum Error {
    #[error(transparent)]
    Model(#[from] fieldcraft_model::Error),
    #[error("invalid input: {0}")]
    Invalid(String),
    #[error("not supported yet: {0}")]
    NotSupported(String),
    /// An element kernel failed (inverted geometry, a formulation it lacks, …).
    #[error("element {label}: {source}")]
    Element { label: u32, source: fieldcraft_fem::Error },
    /// The stiffness (or shifted matrix) is singular.
    #[error("{0}")]
    Singular(String),
    #[error("limit reached: {0}")]
    Limit(String),
    #[error("did not converge: {0}")]
    NotConverged(String),
    /// A broken internal invariant (a bug), reported instead of a panic.
    #[error("internal error: {0}")]
    Internal(String),
}

pub type Result<T> = std::result::Result<T, Error>;

impl Error {
    /// Factor-value bytes alone; indices and numeric workspace need additional memory.
    pub(crate) fn factor_limit(entries: usize, limit: usize) -> Error {
        let bytes = entries as u128 * std::mem::size_of::<f64>() as u128;
        Error::Limit(format!(
            "the factorization needs {entries} entries ({bytes} bytes of factor values alone; indices and workspace are additional); the limit is {limit} entries (refine less or raise max_factor_entries)"
        ))
    }

    /// A kernel error, naming the element.
    pub fn element(label: u32, source: fieldcraft_fem::Error) -> Error {
        Error::Element { label, source }
    }
}

/// Caps on the size of a solution.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Limits {
    /// Degrees of freedom of the mesh.
    pub max_dofs: usize,
    /// Entries of the Cholesky factor (8 bytes each); also bounds the reduced matrices and the
    /// Lanczos basis ([`Limits::max_store_entries`]).
    pub max_factor_entries: usize,
    /// Lanczos vectors (iterations × block size).
    pub max_lanczos_vectors: usize,
    /// Newton iterations of a nonlinear step, over all its increments; in heat transfer, of each
    /// radiation solve (the steady one or one increment's, at most
    /// [`heat::MAX_RADIATION_ITERATIONS`]).
    pub max_newton_iterations: usize,
    /// Numbers a result keeps over all its frames (8 bytes each): a harmonic step's real and
    /// imaginary responses at every frequency.
    pub max_result_values: usize,
}

impl Limits {
    pub const MAX_DOFS: usize = 6_000_000;
    pub const MAX_FACTOR_ENTRIES: usize = 400_000_000;
    /// The most [`Limits::max_store_entries`] allows, however far `max_factor_entries` is raised.
    pub const MAX_STORE_ENTRIES: usize = 2_000_000_000;
    pub const MAX_LANCZOS_VECTORS: usize = 3_000;
    pub const MAX_NEWTON_ITERATIONS: usize = 100_000;
    pub const MAX_RESULT_VALUES: usize = 50_000_000;

    /// Entries (8 bytes each) of each store held beside the factor: the reduced matrices and the
    /// Lanczos basis. The factor's cap up to [`Limits::MAX_STORE_ENTRIES`], so that a factor
    /// allowed half the machine's memory does not allow each of them another half.
    pub fn max_store_entries(&self) -> usize {
        self.max_factor_entries.min(Limits::MAX_STORE_ENTRIES)
    }
}

impl Default for Limits {
    fn default() -> Limits {
        Limits {
            max_dofs: Limits::MAX_DOFS,
            max_factor_entries: Limits::MAX_FACTOR_ENTRIES,
            max_lanczos_vectors: Limits::MAX_LANCZOS_VECTORS,
            max_newton_iterations: Limits::MAX_NEWTON_ITERATIONS,
            max_result_values: Limits::MAX_RESULT_VALUES,
        }
    }
}

/// Register `fieldcraft_model::progress` context isolation across shared `fieldcraft_parallel`
/// worker pools once per process so cancelled commands cannot leak onto peer work via work stealing.
pub fn init_parallel_progress() {
    static ONCE: std::sync::Once = std::sync::Once::new();
    ONCE.call_once(|| {
        fieldcraft_parallel::register_context(fieldcraft_model::progress::capture_context, fieldcraft_model::progress::enter_context);
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn factor_limit_estimates_bytes_without_allocating_the_factor() {
        for (entries, bytes) in [(467_000_000u64, "3736000000"), (2_000_000_000, "16000000000"), (8_000_000_000, "64000000000")] {
            let Ok(entries) = usize::try_from(entries) else {
                continue;
            };
            let e = Error::factor_limit(entries, 400_000_000).to_string();
            assert!(e.contains(&format!("{entries} entries ({bytes} bytes of factor values alone")), "{e}");
            assert!(e.contains("indices and workspace are additional"), "{e}");
            assert!(e.contains("limit is 400000000 entries"), "{e}");
            assert!(e.contains("raise max_factor_entries"), "{e}");
        }
    }

    #[test]
    fn max_store_entries_stops_at_the_fixed_store_cap() {
        for (factor, expected) in [
            (1, 1),
            (Limits::MAX_FACTOR_ENTRIES, Limits::MAX_FACTOR_ENTRIES),
            (Limits::MAX_STORE_ENTRIES, Limits::MAX_STORE_ENTRIES),
            (Limits::MAX_STORE_ENTRIES + 1, Limits::MAX_STORE_ENTRIES),
            (usize::MAX, Limits::MAX_STORE_ENTRIES),
        ] {
            let limits = Limits { max_factor_entries: factor, ..Limits::default() };
            assert_eq!(limits.max_store_entries(), expected, "{factor}");
        }
    }
}
