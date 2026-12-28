//! Craig–Bampton component mode synthesis (CMS) substructure reduction.
//!
//! Partitions the free structural degrees of freedom (after exact elimination of zero-held
//! internal boundary conditions, couplings, ties, supports and connectors via [`Reduction`]) into
//! retained **boundary (interface)** degrees of freedom `b` (`n_b`) and condensed **interior**
//! degrees of freedom `i` (`n_i`), then projects `(K, M)` onto the Craig–Bampton basis
//! (R. R. Craig & M. C. C. Bampton, *Coupling of Substructures for Dynamic Analyses*, 1968;
//! R. R. Craig & A. J. Kurdila, *Fundamentals of Structural Dynamics*, 2006):
//!
//! ```text
//! [ u_b ]   [ I     0   ] [ u_b ]
//! [ u_i ] = [ Φ_c  Φ_n  ] [ q_m ]  = Ψ q_r,   n_r = n_b + n_m
//! ```
//!
//! 1. **Static constraint modes** `Φ_c = -K_ii⁻¹ K_ib` (`n_i × n_b`): unit displacement of each
//!    interface degree of freedom in turn with all other interface degrees of freedom fixed and
//!    zero interior forces. When `n_m = 0`, this reduces exactly to Guyan static condensation
//!    (R. J. Guyan, *Reduction of stiffness and mass matrices*, AIAA J. 3(2):380, 1965,
//!    DOI 10.2514/3.2874).
//! 2. **Fixed-interface normal modes** `Φ_n` (`n_i × n_m`): the lowest `n_m` mass-orthonormal
//!    eigenmodes solving `(K_ii - ω_k² M_ii) φ_k = 0`, `φ_jᵀ M_ii φ_k = δ_jk`, reusing the single
//!    sparse Cholesky factorization of `K_ii` with shift-invert block Lanczos ([`crate::eigen`]).
//! 3. **Reduced symmetric matrices** (`n_r × n_r`):
//!    ```text
//!    K_r = Ψᵀ K Ψ = [ K_bb^s    0       ],   K_bb^s = K_bb + K_ibᵀ Φ_c
//!                   [ 0         diag(ω²) ]
//!
//!    M_r = Ψᵀ M Ψ = [ M_bb^s    M_bm ],   M_bb^s = M_bb + M_ibᵀ Φ_c + Φ_cᵀ M_ib + Φ_cᵀ M_ii Φ_c
//!                   [ M_bmᵀ     I    ]    M_bm   = (M_ib + M_ii Φ_c)ᵀ Φ_n
//!    ```
//!
//! Optional verification steps:
//! - **Reduced modal solve** (`check_modes > 0`): solves the dense symmetric-definite generalized
//!   eigenproblem `K_r z = ω² M_r z` via diagonally pre-scaled dense Cholesky factorization of
//!   `M_r` and Householder/QR diagonalization of `C = L⁻¹ D K_r D L⁻ᵀ` (G. H. Golub & C. F. Van
//!   Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press, 2013).
//! - **Static condensation and recovery** (when mechanical loads are active): projects
//!   `f_r = Ψᵀ f`, solves the decoupled blocks `K_bb^s u_b = f_b + Φ_cᵀ f_i` and
//!   `q_{m,k} = (φ_kᵀ f_i) / ω_k²`, recovers `u = T_f Ψ q_r` on the full mesh, and reports the
//!   full-space equilibrium residual `‖K_ff u_f − f_f‖₂ / ‖f_f‖₂`.
//!
//! All parallel blocks have fixed sizes independent of the thread count and combine results in
//! deterministic index order, guaranteeing bit-for-bit identical reduced matrices across thread
//! counts.

use fieldcraft_fem::DofKind;
use fieldcraft_model::{BoundaryCondition, Dofs, Load, MAX_HZ, Model, Procedure, Resolved, Step, Target};
use fieldcraft_parallel as parallel;
use serde::{Deserialize, Serialize};

use crate::analysis::{
    Assembled, BLOCK, MassKind, Setup, Stats, TOLERANCE, assemble, budget, factor_error, factor_raw, ignored_dashpots, lanczos_basis, pattern,
    reduction, split,
};
use crate::cholesky::{Factor, FactorError, PIVOT_TOLERANCE};
use crate::eigen::{Operator, Wanted, lanczos, symmetric_eigen};
use crate::sparse::Csr;
use crate::system::{Mesh, inelastic_warnings, loads, refuse_contact};
use crate::{Error, Limits, Result};

/// Maximum reduced coordinate count (`n_r = n_b + n_m`) accepted for dense `O(n_r³)` Cholesky
/// and symmetric eigensolves (`check_modes > 0` or dense `K_bb^s` static recovery): at `n_r = 2048`
/// one dense `f64` matrix takes 32 MiB and Householder/QR takes ~10¹⁰ flops, bounding hostile work.
pub const MAX_DENSE_EIGEN_DOFS: usize = 2048;

/// Fixed right-hand side batch width for `K_ii Φ_c = -K_ib` solves: amortizes sparse factor panel
/// reads in cache without scaling temporary memory with `n_b` (fixed independently of thread count).
const CMS_SOLVE_BATCH: usize = 16;

/// Fixed boundary-column block size for parallel mass projection and coupling residual checks
/// (fixed independently of thread count for bit-identical column order).
const COLUMN_GRAIN: usize = 4;

/// One structural degree of freedom axis (1–3 translations, 4–6 rotations).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DofAxis {
    Ux,
    Uy,
    Uz,
    Rx,
    Ry,
    Rz,
}

impl DofAxis {
    /// Convert a finite-element [`DofKind`] to its structural axis, or `None` for non-structural
    /// fields (temperature, pressure, electromagnetic unknowns).
    pub fn from_kind(kind: DofKind) -> Option<DofAxis> {
        match kind {
            DofKind::Ux => Some(DofAxis::Ux),
            DofKind::Uy => Some(DofAxis::Uy),
            DofKind::Uz => Some(DofAxis::Uz),
            DofKind::Rx => Some(DofAxis::Rx),
            DofKind::Ry => Some(DofAxis::Ry),
            DofKind::Rz => Some(DofAxis::Rz),
            DofKind::T | DofKind::P | DofKind::E1 | DofKind::E2 | DofKind::Az => None,
        }
    }

    /// 1-based structural degree of freedom number (`1..=6`).
    pub const fn number(self) -> u8 {
        match self {
            DofAxis::Ux => 1,
            DofAxis::Uy => 2,
            DofAxis::Uz => 3,
            DofAxis::Rx => 4,
            DofAxis::Ry => 5,
            DofAxis::Rz => 6,
        }
    }

    /// Whether this axis is a rotation (`Rx`, `Ry`, `Rz`).
    pub const fn is_rotation(self) -> bool {
        matches!(self, DofAxis::Rx | DofAxis::Ry | DofAxis::Rz)
    }
}

/// What owns a boundary or interior structural degree of freedom.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum BoundaryKind {
    Node { label: u32 },
    ReferencePoint { name: String, label: u32 },
}

/// Metadata identifying one retained boundary (or condensed interior) degree of freedom.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct BoundaryDof {
    #[serde(flatten)]
    pub owner: BoundaryKind,
    pub axis: DofAxis,
    /// 1-based degree of freedom number (`1..=6`).
    pub number: u8,
}

/// One eigenmode (fixed-interface interior mode or reduced-system check mode).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CmsMode {
    /// Eigenvalue λ = ω² in (rad/s)² (SI).
    pub eigenvalue: f64,
    /// Natural frequency `√(max(λ, 0)) / (2π)` in Hz (SI).
    pub frequency: f64,
}

/// Full-space static displacement recovery computed from the reduced Craig–Bampton system.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CmsStaticRecovery {
    /// Mesh node labels in ascending order.
    pub nodes: Vec<u32>,
    /// Nodal translations `[ux, uy, uz]` (SI, metres).
    pub displacement: Vec<[f64; 3]>,
    /// Nodal rotations `[rx, ry, rz]` (radians; zero on nodes without rotational DOFs).
    pub rotation: Vec<[f64; 3]>,
    /// Coupled reference points `(name, label, [ux, uy, uz, rx, ry, rz])`.
    pub reference_points: Vec<(String, u32, [f64; 6])>,
    /// Interface displacements `u_b` in [`CmsResult::boundary_dofs`] order (SI).
    pub boundary_displacements: Vec<f64>,
    /// Largest nodal translational displacement magnitude (SI, metres).
    pub max_displacement: f64,
    /// Node label where [`Self::max_displacement`] occurs.
    pub max_displacement_node: Option<u32>,
    /// Full-space relative equilibrium residual `‖K_ff u_f − f_f‖₂ / ‖f_f‖₂`.
    pub relative_residual: f64,
}

/// Dimensionless numerical integrity diagnostics of the Craig–Bampton reduction.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CmsDiagnostics {
    /// Maximum of the static constraint solve residual `‖K_ii Φ_c + K_ib‖_F / ‖K_ib‖_F` and the
    /// normalized off-diagonal stiffness coupling `|((K_ii Φ_c + K_ib)ᵀ Φ_n)_{b,k}| / √(|K_bb^s[b,b] λ_k|)`.
    pub stiffness_coupling_error: f64,
    /// Maximum mass-orthonormality error `max_{j,k} |φ_jᵀ M_ii φ_k − δ_{jk}|` across retained
    /// fixed-interface normal modes (`0.0` when `n_m = 0`).
    pub mass_orthogonality_error: f64,
    /// Maximum relative asymmetry of `K_bb^s` and `M_bb^s` before exact symmetrization.
    pub symmetry_error: f64,
}

/// Inputs to [`solve_cms`].
#[derive(Debug, Clone, PartialEq)]
pub struct CmsInput {
    /// Named sets and/or reference points defining the retained interface DOFs `b`.
    pub boundary: Vec<Target>,
    /// Optional 1..=6 DOF filter applied to every boundary target (`None` retains all active DOFs).
    pub boundary_dofs: Option<Dofs>,
    /// Number of lowest fixed-interface normal modes `n_m` to retain (`0` = Guyan reduction).
    pub modes: usize,
    /// Optional upper frequency cutoff (Hz, SI) for fixed-interface normal modes.
    pub max_hz: Option<f64>,
    /// Optional existing step supplying active boundary conditions (and static loads if static).
    pub step: Option<String>,
    /// Explicit internal boundary condition names when `step` is `None`.
    pub boundary_conditions: Vec<String>,
    /// Explicit mechanical load names when `step` is `None` (enables static recovery).
    pub loads: Vec<String>,
    /// Mass matrix formulation (consistent or lumped).
    pub mass: MassKind,
    /// Number of reduced eigenmodes to solve from `(K_r, M_r)` as a verification check (`0` = skip).
    pub check_modes: usize,
}

/// Complete output of a Craig–Bampton CMS reduction in SI units.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CmsResult {
    /// Retained interface DOFs `0..n_b` in canonical reduced order.
    pub boundary_dofs: Vec<BoundaryDof>,
    /// Number of condensed interior free equations `n_i`.
    pub interior_dofs: usize,
    /// Retained fixed-interface normal modes `0..n_m` (ascending frequency).
    pub fixed_interface_modes: Vec<CmsMode>,
    /// Reduced symmetric stiffness matrix `K_r` (row-major `n_r × n_r`, SI).
    pub k_reduced: Vec<f64>,
    /// Reduced symmetric mass matrix `M_r` (row-major `n_r × n_r`, SI).
    pub m_reduced: Vec<f64>,
    /// Reduced coordinate count `n_r = n_b + n_m`.
    pub reduced_dofs: usize,
    /// Static constraint modes `Φ_c` on interior free equations (`n_b` columns of length `n_i`).
    pub constraint_modes: Vec<Vec<f64>>,
    /// Fixed-interface normal modes `Φ_n` on interior free equations (`n_m` columns of length `n_i`).
    pub normal_modes: Vec<Vec<f64>>,
    /// Interior free DOF descriptors in row order of `Φ_c` and `Φ_n` (for full-space recovery).
    pub interior_dof_info: Vec<BoundaryDof>,
    /// Reduced eigenmodes solving `K_r z = ω² M_r z` (empty when `check_modes == 0`).
    pub reduced_modes: Vec<CmsMode>,
    /// Full-space static condensation and recovery when mechanical loads are active.
    pub static_recovery: Option<CmsStaticRecovery>,
    /// Projected reduced load vector `f_r = Ψᵀ f` (length `n_r`; empty when no loads are active).
    pub reduced_load: Vec<f64>,
    /// Dimensionless mathematical integrity diagnostics.
    pub diagnostics: CmsDiagnostics,
    /// Solution size and factorization statistics.
    pub stats: Stats,
    /// Solver warnings.
    pub warnings: Vec<String>,
}

struct InteriorShiftInvert<'a> {
    m: &'a Csr,
    factor: &'a Factor,
}

impl Operator for InteriorShiftInvert<'_> {
    fn n(&self) -> usize {
        self.m.n
    }
    fn mass(&self, x: &[f64], y: &mut [f64]) {
        self.m.mul(x, y);
    }
    fn solve(&self, x: &mut [f64]) -> Result<()> {
        self.factor.solve(x)
    }
    fn solve_many(&self, xs: &mut [Vec<f64>]) -> Result<()> {
        self.factor.solve_many(&mut xs.iter_mut().map(Vec::as_mut_slice).collect::<Vec<_>>())
    }
}

/// Resolve either an existing step or synthetic step from explicit `boundary_conditions`/`loads`.
fn resolve_step(model: &Model, input: &CmsInput) -> Result<(Step, bool)> {
    if input.step.is_some() && (!input.boundary_conditions.is_empty() || !input.loads.is_empty()) {
        return Err(Error::Invalid("specify either `step` or explicit `boundary_conditions`/`loads`, not both".into()));
    }
    if let Some(name) = &input.step {
        let step = model.step(name).ok_or_else(|| Error::Invalid(format!("step `{name}` does not exist")))?;
        match &step.procedure {
            Procedure::Static {}
            | Procedure::Frequency { .. }
            | Procedure::Harmonic(_)
            | Procedure::Buckle { .. }
            | Procedure::ImplicitDynamic(_) => {}
            other @ (Procedure::ExplicitDynamic(_)
            | Procedure::Fluid { .. }
            | Procedure::FluidFv(_)
            | Procedure::HeatTransfer { .. }
            | Procedure::Cavity { .. }
            | Procedure::Driven { .. }
            | Procedure::CoupledTemperatureDisplacement {}
            | Procedure::NonlinearStatic(_)
            | Procedure::Magnetostatic {}) => {
                return Err(Error::NotSupported(format!(
                    "Craig-Bampton CMS reduction on {} step `{name}`: select a linear structural step or omit `step` and pass `boundary_conditions` directly",
                    other.name()
                )));
            }
        }
        check_structural_bcs(model, &step.boundary_conditions)?;
        let has_loads = matches!(step.procedure, Procedure::Static {}) && !step.loads.is_empty();
        if has_loads {
            check_mechanical_loads(model, &step.loads)?;
        }
        return Ok((step.clone(), has_loads));
    }
    let has_loads = !input.loads.is_empty();
    let procedure = if has_loads {
        Procedure::Static {}
    } else {
        // Frequency permits load-free / free-free validation even when the model defines unused BCs or loads.
        Procedure::Frequency { modes: 1, min_hz: None, max_hz: None }
    };
    let mut step = Step::new("Cms", procedure);
    for name in &input.boundary_conditions {
        if model.boundary_condition(name).is_none() {
            return Err(Error::Invalid(format!("boundary condition `{name}` does not exist")));
        }
        step.boundary_conditions.insert(name.clone());
    }
    check_structural_bcs(model, &step.boundary_conditions)?;
    for name in &input.loads {
        if model.load(name).is_none() {
            return Err(Error::Invalid(format!("load `{name}` does not exist")));
        }
        step.loads.insert(name.clone());
    }
    if has_loads {
        check_mechanical_loads(model, &step.loads)?;
    }
    Ok((step, has_loads))
}

fn check_structural_bcs(model: &Model, bc_names: &std::collections::BTreeSet<String>) -> Result<()> {
    for name in bc_names {
        let bc = model.boundary_condition(name).ok_or_else(|| Error::Invalid(format!("boundary condition `{name}` is missing")))?;
        match bc {
            BoundaryCondition::Fixed { .. }
            | BoundaryCondition::Displacement { .. }
            | BoundaryCondition::Symmetry { .. }
            | BoundaryCondition::Frictionless { .. }
            | BoundaryCondition::Cylindrical { .. } => {}
            BoundaryCondition::Temperature { .. }
            | BoundaryCondition::MagneticPotential { .. }
            | BoundaryCondition::PerfectConductor { .. }
            | BoundaryCondition::Conductor { .. }
            | BoundaryCondition::WaveguidePort { .. }
            | BoundaryCondition::Absorbing { .. }
            | BoundaryCondition::MatchedLayer { .. } => {
                return Err(Error::NotSupported(format!(
                    "boundary condition `{name}` in Craig-Bampton CMS reduction: only structural boundary conditions are supported"
                )));
            }
        }
    }
    Ok(())
}

fn check_mechanical_loads(model: &Model, load_names: &std::collections::BTreeSet<String>) -> Result<()> {
    for name in load_names {
        let load = model.load(name).ok_or_else(|| Error::Invalid(format!("load `{name}` is missing")))?;
        match load {
            Load::Force { .. }
            | Load::Moment { .. }
            | Load::Traction { .. }
            | Load::Pressure { .. }
            | Load::Gravity { .. }
            | Load::BodyForce { .. }
            | Load::Centrifugal { .. }
            | Load::PipePressure { .. }
            | Load::HydrostaticPressure { .. }
            | Load::BearingLoad { .. }
            | Load::RemoteLoad { .. } => {}
            Load::Temperature { .. }
            | Load::TemperatureField { .. }
            | Load::SurfaceFlux { .. }
            | Load::Convection { .. }
            | Load::Radiation { .. }
            | Load::HeatSource { .. }
            | Load::CurrentDensity { .. }
            | Load::Dipole { .. }
            | Load::PlaneWave { .. } => {
                return Err(Error::NotSupported(format!(
                    "load `{name}` in Craig-Bampton CMS static recovery: only mechanical structural loads are supported"
                )));
            }
        }
    }
    Ok(())
}

/// Describe a global mesh DOF as a [`BoundaryDof`].
fn describe_boundary_dof(mesh: &Mesh, dof: usize) -> Result<BoundaryDof> {
    let (slot, kind) = mesh.layout.locate(dof).ok_or_else(|| Error::Internal(format!("unknown degree of freedom {dof}")))?;
    let axis = DofAxis::from_kind(kind).ok_or_else(|| Error::Internal(format!("non-structural degree of freedom {dof} ({kind:?})")))?;
    let owner = match mesh.labels.get(slot) {
        Some(&label) => BoundaryKind::Node { label },
        None => {
            let p_idx = slot
                .checked_sub(mesh.layout.nodes() + mesh.layout.edges() + mesh.layout.faces())
                .ok_or_else(|| Error::Internal(format!("slot {slot} is neither node nor reference point")))?;
            let point = mesh.points.get(p_idx).ok_or_else(|| Error::Internal(format!("reference point slot {p_idx} is missing")))?;
            BoundaryKind::ReferencePoint { name: point.name.clone(), label: point.label }
        }
    };
    Ok(BoundaryDof { owner, axis, number: axis.number() })
}

struct BoundaryEntry {
    sort_key: (u8, u32, String, DofAxis),
    eq: usize,
    info: BoundaryDof,
}

/// Collect, validate and deterministically sort the interface DOFs `b`.
fn collect_boundary_dofs(
    model: &Model,
    resolved: &Resolved,
    mesh: &Mesh,
    red: &crate::constraints::Reduction,
    input: &CmsInput,
    warnings: &mut Vec<String>,
) -> Result<Vec<BoundaryEntry>> {
    let mut entries: Vec<BoundaryEntry> = Vec::new();
    let mut skipped_held = 0usize;
    let mut skipped_non_mesh_nodes = 0usize;

    for target in &input.boundary {
        match target {
            Target::Set(name) => {
                if model.set(name).is_none() {
                    return Err(Error::Invalid(format!("boundary target set `{name}` does not exist")));
                }
                let nodes = resolved.target_nodes(target);
                if nodes.is_empty() {
                    return Err(Error::Invalid(format!("boundary target set `{name}` resolves to no mesh nodes")));
                }
                for &label in nodes {
                    let Some(slot) = mesh.node(label) else {
                        skipped_non_mesh_nodes += 1;
                        continue;
                    };
                    for kind in mesh.layout.kinds(slot).iter() {
                        let Some(axis) = DofAxis::from_kind(kind) else { continue };
                        if let Some(mask) = input.boundary_dofs
                            && !mask.contains(axis.number())
                        {
                            continue;
                        }
                        let Some(dof) = mesh.layout.dof(slot, kind) else { continue };
                        let is_active = red.active.get(dof).copied().ok_or_else(|| Error::Internal("active dof mask index out of bounds".into()))?;
                        if let Some(eq) = red.equation_of(dof) {
                            entries.push(BoundaryEntry {
                                sort_key: (0, label, String::new(), axis),
                                eq,
                                info: BoundaryDof { owner: BoundaryKind::Node { label }, axis, number: axis.number() },
                            });
                        } else if red.is_dependent(dof) {
                            return Err(Error::Invalid(format!(
                                "boundary target set `{name}` includes {}, which is a dependent (slave) degree of freedom of a coupling, tie, support, symmetry or connector constraint; select the independent reference point or uncoupled degrees of freedom as the CMS boundary instead",
                                mesh.describe_dof(dof)
                            )));
                        } else if is_active {
                            skipped_held += 1;
                        }
                    }
                }
            }
            Target::ReferencePoint(name) => {
                if model.reference_point(name).is_none() {
                    return Err(Error::Invalid(format!("boundary target reference point `{name}` does not exist")));
                }
                let p_idx = mesh.point(name).ok_or_else(|| {
                    Error::Invalid(format!("boundary target reference point `{name}` is not coupled to the mesh or attached to a discrete element"))
                })?;
                let point = mesh.points.get(p_idx).ok_or_else(|| Error::Internal(format!("reference point `{name}` slot missing")))?;
                let slot = mesh.layout.point_slot(p_idx);
                for kind in mesh.layout.kinds(slot).iter() {
                    let Some(axis) = DofAxis::from_kind(kind) else { continue };
                    if let Some(mask) = input.boundary_dofs
                        && !mask.contains(axis.number())
                    {
                        continue;
                    }
                    let Some(dof) = mesh.layout.dof(slot, kind) else { continue };
                    let is_active = red.active.get(dof).copied().ok_or_else(|| Error::Internal("active dof mask index out of bounds".into()))?;
                    if !is_active {
                        continue;
                    }
                    if let Some(eq) = red.equation_of(dof) {
                        entries.push(BoundaryEntry {
                            sort_key: (1, 0, point.name.clone(), axis),
                            eq,
                            info: BoundaryDof {
                                owner: BoundaryKind::ReferencePoint { name: point.name.clone(), label: point.label },
                                axis,
                                number: axis.number(),
                            },
                        });
                    } else if red.is_dependent(dof) {
                        return Err(Error::Invalid(format!(
                            "boundary target reference point `{name}` includes {}, which is a dependent (slave) degree of freedom of a constraint; select the independent degrees of freedom as the CMS boundary instead",
                            mesh.describe_dof(dof)
                        )));
                    } else {
                        skipped_held += 1;
                    }
                }
            }
        }
    }

    if skipped_non_mesh_nodes > 0 {
        warnings.push(format!("skipped {skipped_non_mesh_nodes} boundary target node(s) that belong to no structural element"));
    }
    if skipped_held > 0 {
        warnings.push(format!(
            "skipped {skipped_held} prescribed boundary degree(s) of freedom from the CMS interface (already held at zero by active boundary conditions)"
        ));
    }

    entries.sort_by(|a, b| a.sort_key.cmp(&b.sort_key));
    entries.dedup_by_key(|e| e.eq);
    Ok(entries)
}

#[inline]
fn at(slice: &[f64], idx: usize, what: &str) -> Result<f64> {
    slice.get(idx).copied().ok_or_else(|| Error::Internal(format!("CMS index out of bounds in {what}")))
}

#[inline]
fn at_mut<'a>(slice: &'a mut [f64], idx: usize, what: &str) -> Result<&'a mut f64> {
    slice.get_mut(idx).ok_or_else(|| Error::Internal(format!("CMS index out of bounds in {what}")))
}

/// Sparse dot product between a sparse column `(row, value)` and a dense vector `v`.
fn sparse_dot(col: &[(usize, f64)], v: &[f64]) -> Result<f64> {
    let mut sum = 0.0;
    for &(i, a) in col {
        sum += a * at(v, i, "sparse_dot")?;
    }
    Ok(sum)
}

/// Dense dot product of two equally sized slices.
fn dense_dot(a: &[f64], b: &[f64]) -> Result<f64> {
    if a.len() != b.len() {
        return Err(Error::Internal(format!("CMS dense dot length mismatch: {} vs {}", a.len(), b.len())));
    }
    Ok(a.iter().zip(b).map(|(x, y)| x * y).sum())
}

/// Diagonally pre-scaled dense Cholesky factorization of a symmetric positive definite `n × n`
/// matrix `A` (row-major): computes diagonal scale `D = diag(1 / √A_jj)` and lower-triangular `L`
/// such that `D A D = L Lᵀ`, checking scaled pivots against [`PIVOT_TOLERANCE`] (dimensionless and
/// unit-scale invariant).
fn scaled_dense_cholesky(a: &[f64], n: usize, label: &str) -> Result<(Vec<f64>, Vec<f64>)> {
    if a.len() != n * n {
        return Err(Error::Internal(format!("{label}: dense matrix size mismatch")));
    }
    let mut scale = vec![0.0; n];
    for j in 0..n {
        let diag = at(a, j * n + j, "dense Cholesky diagonal")?;
        if !diag.is_finite() || diag <= 0.0 {
            return Err(Error::Singular(format!("{label} is not positive definite at index {j} (diagonal {diag:e})")));
        }
        *at_mut(&mut scale, j, "dense Cholesky scale")? = 1.0 / diag.sqrt();
    }
    let mut l = vec![0.0; n * n];
    for j in 0..n {
        let sj = at(&scale, j, "dense Cholesky scale")?;
        let mut sum_sq = 0.0;
        for k in 0..j {
            let ljk = at(&l, j * n + k, "dense Cholesky factor")?;
            sum_sq += ljk * ljk;
        }
        let scaled_diag = sj * at(a, j * n + j, "dense Cholesky diagonal")? * sj;
        let pivot = scaled_diag - sum_sq;
        if !pivot.is_finite() || pivot <= PIVOT_TOLERANCE {
            return Err(Error::Singular(format!("{label} is singular or not positive definite at index {j} (scaled pivot {pivot:e})")));
        }
        let ljj = pivot.sqrt();
        *at_mut(&mut l, j * n + j, "dense Cholesky factor")? = ljj;
        for i in j + 1..n {
            let si = at(&scale, i, "dense Cholesky scale")?;
            let mut sum = 0.0;
            for k in 0..j {
                sum += at(&l, i * n + k, "dense Cholesky factor")? * at(&l, j * n + k, "dense Cholesky factor")?;
            }
            let aij = si * at(a, i * n + j, "dense Cholesky off-diagonal")? * sj;
            *at_mut(&mut l, i * n + j, "dense Cholesky factor")? = (aij - sum) / ljj;
        }
    }
    Ok((scale, l))
}

/// Solve `A x = b` using the diagonally pre-scaled dense Cholesky factor `(scale, L)` where
/// `D A D = L Lᵀ`, so `x = D L⁻ᵀ L⁻¹ D b`.
fn scaled_dense_solve(scale: &[f64], l: &[f64], n: usize, b: &[f64]) -> Result<Vec<f64>> {
    if b.len() != n || scale.len() != n || l.len() != n * n {
        return Err(Error::Internal("dense Cholesky solve dimension mismatch".into()));
    }
    let mut y = vec![0.0; n];
    for i in 0..n {
        let mut s = at(scale, i, "dense solve scale")? * at(b, i, "dense solve rhs")?;
        for k in 0..i {
            s -= at(l, i * n + k, "dense solve forward L")? * at(&y, k, "dense solve forward y")?;
        }
        let lii = at(l, i * n + i, "dense solve forward diagonal")?;
        if !(lii > 0.0 && lii.is_finite()) {
            return Err(Error::Internal("non-positive diagonal in dense Cholesky factor".into()));
        }
        *at_mut(&mut y, i, "dense solve forward y")? = s / lii;
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = at(&y, i, "dense solve backward y")?;
        for k in i + 1..n {
            s -= at(l, k * n + i, "dense solve backward L")? * at(&x, k, "dense solve backward x")?;
        }
        let lii = at(l, i * n + i, "dense solve backward diagonal")?;
        if !(lii > 0.0 && lii.is_finite()) {
            return Err(Error::Internal("non-positive diagonal in dense Cholesky factor".into()));
        }
        *at_mut(&mut x, i, "dense solve backward x")? = s / lii;
    }
    for i in 0..n {
        let si = at(scale, i, "dense solve unscale")?;
        *at_mut(&mut x, i, "dense solve unscale")? *= si;
    }
    if x.iter().any(|v| !v.is_finite()) {
        return Err(Error::Singular("dense static solve produced non-finite displacements".into()));
    }
    Ok(x)
}

/// Solve the dense symmetric-definite generalized eigenproblem `K z = λ M z` (`K` symmetric, `M`
/// symmetric positive definite), returning all `n` eigenvalues ascending (Golub & Van Loan 2013).
/// Works for both positive definite and positive semi-definite `K` (including
/// free–free substructures with zero rigid-body modes).
fn dense_generalized_eigenvalues(k: &[f64], m: &[f64], n: usize) -> Result<Vec<f64>> {
    if n == 0 {
        return Ok(Vec::new());
    }
    if k.len() != n * n || m.len() != n * n {
        return Err(Error::Internal("dense generalized eigenproblem size mismatch".into()));
    }
    let (scale, l) = scaled_dense_cholesky(m, n, "the reduced mass matrix M_r")?;
    // Form K̃ = D K D.
    let mut k_tilde = vec![0.0; n * n];
    for i in 0..n {
        let si = at(&scale, i, "generalized eigen scale")?;
        for j in 0..n {
            let sj = at(&scale, j, "generalized eigen scale")?;
            *at_mut(&mut k_tilde, i * n + j, "generalized eigen K_tilde")? = si * at(k, i * n + j, "generalized eigen K")? * sj;
        }
    }
    // Forward solve L Y = K̃ (column by column).
    let mut y = vec![0.0; n * n];
    for c in 0..n {
        for r in 0..n {
            let mut s = at(&k_tilde, r * n + c, "generalized eigen K_tilde")?;
            for p in 0..r {
                s -= at(&l, r * n + p, "generalized eigen L")? * at(&y, p * n + c, "generalized eigen Y")?;
            }
            let lrr = at(&l, r * n + r, "generalized eigen L diagonal")?;
            if !(lrr > 0.0 && lrr.is_finite()) {
                return Err(Error::Internal("non-positive diagonal in reduced mass Cholesky factor".into()));
            }
            *at_mut(&mut y, r * n + c, "generalized eigen Y")? = s / lrr;
        }
    }
    // Solve C Lᵀ = Y (row by row: L Cᵀ = Yᵀ).
    let mut c_mat = vec![0.0; n * n];
    for r in 0..n {
        for c in 0..n {
            let mut s = at(&y, r * n + c, "generalized eigen Y")?;
            for p in 0..c {
                s -= at(&l, c * n + p, "generalized eigen L")? * at(&c_mat, r * n + p, "generalized eigen C")?;
            }
            let lcc = at(&l, c * n + c, "generalized eigen L diagonal")?;
            if !(lcc > 0.0 && lcc.is_finite()) {
                return Err(Error::Internal("non-positive diagonal in reduced mass Cholesky factor".into()));
            }
            *at_mut(&mut c_mat, r * n + c, "generalized eigen C")? = s / lcc;
        }
    }
    // Enforce exact symmetry of C = L⁻¹ K̃ L⁻ᵀ before tridiagonalization.
    for i in 0..n {
        for j in i + 1..n {
            let a = at(&c_mat, i * n + j, "generalized eigen symmetrize")?;
            let b = at(&c_mat, j * n + i, "generalized eigen symmetrize")?;
            let avg = 0.5 * (a + b);
            *at_mut(&mut c_mat, i * n + j, "generalized eigen symmetrize")? = avg;
            *at_mut(&mut c_mat, j * n + i, "generalized eigen symmetrize")? = avg;
        }
    }
    if c_mat.iter().any(|v| !v.is_finite()) {
        return Err(Error::Singular("reduced eigenproblem transformation produced non-finite entries".into()));
    }
    let (values, _) = symmetric_eigen(&c_mat, n)?;
    Ok(values)
}

/// Run Craig–Bampton component mode synthesis (CMS) reduction on `model`.
pub fn solve_cms(model: &Model, input: &CmsInput, limits: &Limits) -> Result<CmsResult> {
    fieldcraft_model::progress::check()?;
    if input.boundary.is_empty() {
        return Err(Error::Invalid("at least one boundary target is required for Craig-Bampton CMS reduction".into()));
    }
    if let Some(dofs) = input.boundary_dofs
        && dofs.is_empty()
    {
        return Err(Error::Invalid("boundary_dofs must include at least one degree of freedom (1..=6)".into()));
    }
    if let Some(hz) = input.max_hz
        && (!hz.is_finite() || hz <= 0.0 || hz > MAX_HZ)
    {
        return Err(Error::Invalid(format!("max_hz must be finite and in (0, {MAX_HZ:e}], got {hz}")));
    }

    let (step, has_loads) = resolve_step(model, input)?;
    refuse_contact(model, "Craig-Bampton CMS")?;
    let resolved: Resolved = if input.step.is_none() && model.steps().is_empty() {
        let mut with_step = model.clone();
        with_step.add_step(step.clone(), None)?;
        with_step.resolve()?
    } else {
        model.resolve()?
    };

    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    let mut warnings: Vec<String> = resolved.warnings.iter().map(ToString::to_string).chain(mesh.warnings.iter().cloned()).collect();
    warnings.extend(inelastic_warnings(model));
    warnings.extend(fieldcraft_model::initial::left_out(model, &step));
    ignored_dashpots(&mesh, &mut warnings);

    let graph = pattern(&mesh);
    let setup = Setup { model, resolved: &resolved, mesh: &mesh, step: &step, sector: None };
    let red = reduction(&setup, true, &graph, budget(limits, &mesh, &graph, 2), &mut warnings)?;
    let prescribed = red.largest_prescribed();
    if prescribed != 0.0 {
        return Err(Error::NotSupported(format!(
            "nonzero prescribed motion (up to {prescribed:e}) in Craig-Bampton CMS reduction: internal boundary conditions must hold at zero"
        )));
    }
    let neq = red.neq();
    if neq == 0 {
        return Err(Error::Invalid("every degree of freedom is prescribed; there is nothing to reduce".into()));
    }

    let boundary_entries = collect_boundary_dofs(model, &resolved, &mesh, &red, input, &mut warnings)?;
    let n_b = boundary_entries.len();
    if n_b == 0 {
        return Err(Error::Invalid("the selected boundary targets contain no free interface degrees of freedom".into()));
    }
    let n_i = neq.saturating_sub(n_b);
    if n_i == 0 {
        return Err(Error::Invalid(
            "every free degree of freedom is on the CMS boundary; there are no interior degrees of freedom to condense".into(),
        ));
    }

    let n_m_cap = input.modes.min(n_i);
    if input.modes > n_i {
        warnings.push(format!(
            "requested {} fixed-interface modes but the interior has only {n_i} free degrees of freedom; capped at {n_i}",
            input.modes
        ));
    }
    let n_r_cap = n_b.saturating_add(n_m_cap);
    if input.check_modes > 0 && (n_b > MAX_DENSE_EIGEN_DOFS || (input.max_hz.is_none() && n_r_cap > MAX_DENSE_EIGEN_DOFS)) {
        let size = if input.max_hz.is_none() { n_r_cap } else { n_b };
        return Err(Error::Limit(format!(
            "reduced modal check requires a dense {size}×{size} eigensolve; the limit is {MAX_DENSE_EIGEN_DOFS} reduced DOFs (set check_modes = 0 or reduce boundary DOFs/modes)"
        )));
    }
    if has_loads && n_b > MAX_DENSE_EIGEN_DOFS {
        return Err(Error::Limit(format!(
            "static condensation recovery requires a dense {n_b}×{n_b} solve of K_bb^s; the limit is {MAX_DENSE_EIGEN_DOFS} boundary DOFs"
        )));
    }
    let phi_values = n_i.saturating_mul(n_b.saturating_add(n_m_cap));
    let matrix_values = 2usize.saturating_mul(n_r_cap.saturating_mul(n_r_cap));
    let needed_values = phi_values.saturating_add(matrix_values);
    if needed_values > limits.max_result_values {
        return Err(Error::Limit(format!(
            "Craig-Bampton reduction with {n_b} boundary DOFs, {n_i} interior DOFs and up to {n_m_cap} fixed-interface modes needs {needed_values} values; the limit is {} (reduce boundary DOFs/modes or raise max_result_values)",
            limits.max_result_values
        )));
    }

    let mut eq_to_b = vec![usize::MAX; neq];
    let mut b_to_eq = Vec::with_capacity(n_b);
    let mut boundary_dofs = Vec::with_capacity(n_b);
    for (b, entry) in boundary_entries.into_iter().enumerate() {
        let slot = eq_to_b.get_mut(entry.eq).ok_or_else(|| Error::Internal("boundary equation index out of bounds".into()))?;
        *slot = b;
        b_to_eq.push(entry.eq);
        boundary_dofs.push(entry.info);
    }

    // Interior equations retain the fill-reducing nested-dissection order of `red.eq_dof`.
    let mut eq_to_i = vec![usize::MAX; neq];
    let mut i_to_eq = Vec::with_capacity(n_i);
    let mut interior_dof_info = Vec::with_capacity(n_i);
    for eq in 0..neq {
        let b_idx = *eq_to_b.get(eq).ok_or_else(|| Error::Internal("boundary partition map out of bounds".into()))?;
        if b_idx == usize::MAX {
            let i = i_to_eq.len();
            let slot = eq_to_i.get_mut(eq).ok_or_else(|| Error::Internal("interior partition map out of bounds".into()))?;
            *slot = i;
            i_to_eq.push(eq);
            let dof = red.eq_dof.get(eq).copied().ok_or_else(|| Error::Internal("equation dof missing".into()))?;
            interior_dof_info.push(describe_boundary_dof(&mesh, dof)?);
        }
    }

    let Assembled { k, m } = assemble(&mesh, &graph, Some(input.mass))?;
    fieldcraft_model::progress::check()?;
    let m = m.ok_or_else(|| Error::Internal("mass matrix".into()))?;
    let [kff, mff] = red.reduce([&k, &m])?;
    drop((k, m));

    // Partition `(kff, mff)` into `(K_ii, M_ii)` (CSR), `(K_ib, M_ib)` (column-sparse) and
    // `(K_bb, M_bb)` (dense row-major). Because `i_to_eq` is strictly increasing, column indices
    // of `K_ii` and `M_ii` stay sorted without re-sorting.
    let mut ii_ptr = Vec::with_capacity(n_i + 1);
    ii_ptr.push(0usize);
    let mut ii_idx = Vec::new();
    let mut k_ii_val = Vec::new();
    let mut m_ii_val = Vec::new();
    let mut k_ib_cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_b];
    let mut m_ib_cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_b];

    for (i, &eq) in i_to_eq.iter().enumerate() {
        let (cols, k_vals) = kff.row(eq);
        let (m_cols, m_vals) = mff.row(eq);
        if cols.len() != k_vals.len() || cols.len() != m_cols.len() || cols.len() != m_vals.len() {
            return Err(Error::Internal("reduced K_ff and M_ff row patterns differ".into()));
        }
        for ((&c, &kv), &mv) in cols.iter().zip(k_vals).zip(m_vals) {
            let ci = *eq_to_i.get(c).ok_or_else(|| Error::Internal("CSR column index out of bounds in interior partition".into()))?;
            if ci != usize::MAX {
                ii_idx.push(ci);
                k_ii_val.push(kv);
                m_ii_val.push(mv);
            } else {
                let cb = *eq_to_b.get(c).ok_or_else(|| Error::Internal("CSR column index out of bounds in boundary partition".into()))?;
                if cb == usize::MAX {
                    return Err(Error::Internal("free equation belongs to neither interior nor boundary partition".into()));
                }
                if kv != 0.0 {
                    k_ib_cols.get_mut(cb).ok_or_else(|| Error::Internal("K_ib column index out of bounds".into()))?.push((i, kv));
                }
                if mv != 0.0 {
                    m_ib_cols.get_mut(cb).ok_or_else(|| Error::Internal("M_ib column index out of bounds".into()))?.push((i, mv));
                }
            }
        }
        ii_ptr.push(ii_idx.len());
    }

    let k_ii = Csr { n: n_i, ptr: ii_ptr.clone(), idx: ii_idx.clone(), val: k_ii_val };
    let m_ii = Csr { n: n_i, ptr: ii_ptr, idx: ii_idx, val: m_ii_val };

    let mut k_bb = vec![0.0; n_b * n_b];
    let mut m_bb = vec![0.0; n_b * n_b];
    for (a, &eq) in b_to_eq.iter().enumerate() {
        let (cols, k_vals) = kff.row(eq);
        let (m_cols, m_vals) = mff.row(eq);
        if cols.len() != k_vals.len() || cols.len() != m_cols.len() || cols.len() != m_vals.len() {
            return Err(Error::Internal("reduced K_ff and M_ff boundary row patterns differ".into()));
        }
        for ((&c, &kv), &mv) in cols.iter().zip(k_vals).zip(m_vals) {
            let b = *eq_to_b.get(c).ok_or_else(|| Error::Internal("CSR column index out of bounds in K_bb/M_bb".into()))?;
            if b != usize::MAX {
                *at_mut(&mut k_bb, a * n_b + b, "K_bb")? = kv;
                *at_mut(&mut m_bb, a * n_b + b, "M_bb")? = mv;
            }
        }
    }

    let kff_for_recovery = if has_loads { Some(kff) } else { None };
    drop(mff);

    // Factor K_ii once and reuse it for both Φ_c and fixed-interface Lanczos modes.
    fieldcraft_model::progress::check()?;
    let chol_ii = factor_raw(&k_ii, limits).map_err(|e| match e {
        FactorError::NotPositiveDefinite { column } => {
            let at = i_to_eq
                .get(column)
                .and_then(|&eq| red.eq_dof.get(eq))
                .map_or_else(|| format!("interior equation {column}"), |&d| mesh.describe_dof(d));
            Error::Singular(format!(
                "the fixed-interface interior stiffness K_ii is not positive definite at {at}: holding all CMS boundary DOFs at zero still leaves an interior rigid-body mode or mechanism (add boundary conditions or extend the CMS boundary to restrain the interior)"
            ))
        }
        FactorError::Singular { column } => {
            let at = i_to_eq
                .get(column)
                .and_then(|&eq| red.eq_dof.get(eq))
                .map_or_else(|| format!("interior equation {column}"), |&d| mesh.describe_dof(d));
            Error::Singular(format!("the fixed-interface interior stiffness K_ii is singular at {at}"))
        }
        other => factor_error(other, &mesh, &red),
    })?;
    let factor_entries = chol_ii.entries();

    // 1. Static constraint modes: K_ii Φ_c = -K_ib, solved in fixed deterministic batches.
    let mut phi_c: Vec<Vec<f64>> = vec![vec![0.0; n_i]; n_b];
    for (col, entries) in phi_c.iter_mut().zip(&k_ib_cols) {
        for &(i, v) in entries {
            *at_mut(col, i, "Phi_c rhs")? = -v;
        }
    }
    for batch in parallel::blocks(n_b, CMS_SOLVE_BATCH) {
        fieldcraft_model::progress::check()?;
        let slice = phi_c.get_mut(batch).ok_or_else(|| Error::Internal("constraint mode solve batch out of bounds".into()))?;
        let mut refs: Vec<&mut [f64]> = slice.iter_mut().map(Vec::as_mut_slice).collect();
        chol_ii.solve_many(&mut refs)?;
    }
    if phi_c.iter().any(|col| col.iter().any(|v| !v.is_finite())) {
        return Err(Error::Singular("static constraint modes are not finite; the interior stiffness K_ii is ill-conditioned".into()));
    }

    // 2. Fixed-interface normal modes: (K_ii - ω² M_ii) φ = 0, reusing `chol_ii` at shift σ = 0.
    let two_pi = 2.0 * std::f64::consts::PI;
    let (fixed_interface_modes, phi_n, lanczos_vectors) = if n_m_cap > 0 {
        fieldcraft_model::progress::check()?;
        let wanted = Wanted { count: n_m_cap, min: f64::NEG_INFINITY, max: input.max_hz.map_or(f64::INFINITY, |f| (two_pi * f).powi(2)) };
        let max_basis = lanczos_basis(limits, n_i);
        let op = InteriorShiftInvert { m: &m_ii, factor: &chol_ii };
        let pairs = lanczos(&op, 0.0, wanted, BLOCK, max_basis, TOLERANCE)?;
        let modes: Vec<CmsMode> =
            pairs.values.iter().map(|&lambda| CmsMode { eigenvalue: lambda, frequency: lambda.max(0.0).sqrt() / two_pi }).collect();
        if modes.len() < wanted.count && input.max_hz.is_none() {
            warnings.push(format!("found {} of the {} fixed-interface modes requested", modes.len(), input.modes));
        }
        (modes, pairs.vectors, pairs.basis)
    } else {
        (Vec::new(), Vec::new(), 0)
    };
    drop(chol_ii);

    let n_m = fixed_interface_modes.len();
    let n_r = n_b + n_m;

    // 3. Static condensed stiffness K_bb^s = K_bb + K_ibᵀ Φ_c.
    let mut k_bb_s = vec![0.0; n_b * n_b];
    for a in 0..n_b {
        let k_ib_a = k_ib_cols.get(a).ok_or_else(|| Error::Internal("K_ib column missing".into()))?;
        for b in 0..n_b {
            let phi_b = phi_c.get(b).ok_or_else(|| Error::Internal("Phi_c column missing".into()))?;
            let v = at(&k_bb, a * n_b + b, "K_bb")? + sparse_dot(k_ib_a, phi_b)?;
            *at_mut(&mut k_bb_s, a * n_b + b, "K_bb^s")? = v;
        }
    }
    let k_scale = k_bb_s.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let mut k_asym = 0.0_f64;
    for a in 0..n_b {
        for b in a + 1..n_b {
            let ab = at(&k_bb_s, a * n_b + b, "K_bb^s symmetrize")?;
            let ba = at(&k_bb_s, b * n_b + a, "K_bb^s symmetrize")?;
            if k_scale > 0.0 {
                k_asym = k_asym.max((ab - ba).abs() / k_scale);
            }
            let avg = 0.5 * (ab + ba);
            *at_mut(&mut k_bb_s, a * n_b + b, "K_bb^s symmetrize")? = avg;
            *at_mut(&mut k_bb_s, b * n_b + a, "K_bb^s symmetrize")? = avg;
        }
    }

    // 4. Stiffness coupling and constraint-mode residual diagnostic (parallel over fixed column blocks).
    let k_ib_norm_sq: f64 = k_ib_cols.iter().flat_map(|col| col.iter().map(|&(_, v)| v * v)).sum();
    let k_ib_norm = k_ib_norm_sq.sqrt();
    let coupling_cols: Vec<(f64, f64)> = parallel::map_grained(n_b, COLUMN_GRAIN, |b| -> Result<(f64, f64)> {
        let phi_b = phi_c.get(b).ok_or_else(|| Error::Internal("Phi_c column missing in coupling diagnostic".into()))?;
        let k_ib_b = k_ib_cols.get(b).ok_or_else(|| Error::Internal("K_ib column missing in coupling diagnostic".into()))?;
        let mut r_c = vec![0.0; n_i];
        k_ii.mul(phi_b, &mut r_c);
        for &(i, v) in k_ib_b {
            *at_mut(&mut r_c, i, "coupling residual")? += v;
        }
        let r_sq: f64 = r_c.iter().map(|v| v * v).sum();
        let kbb_diag = at(&k_bb_s, b * n_b + b, "K_bb^s diagonal")?.abs();
        let mut max_c = 0.0_f64;
        for (k_idx, mode) in fixed_interface_modes.iter().enumerate() {
            let phi_nk = phi_n.get(k_idx).ok_or_else(|| Error::Internal("Phi_n column missing in coupling diagnostic".into()))?;
            let denom = (kbb_diag * mode.eigenvalue.abs()).sqrt();
            if denom > 0.0 {
                max_c = max_c.max(dense_dot(&r_c, phi_nk)?.abs() / denom);
            }
        }
        Ok((r_sq, max_c))
    })
    .into_iter()
    .collect::<Result<Vec<_>>>()?;
    let r_c_norm = coupling_cols.iter().map(|(sq, _)| *sq).sum::<f64>().sqrt();
    let condensation_err = if k_ib_norm > 0.0 { r_c_norm / k_ib_norm } else { 0.0 };
    let max_coupling_err = coupling_cols.iter().fold(0.0_f64, |acc, &(_, c)| acc.max(c));
    let stiffness_coupling_error = condensation_err.max(max_coupling_err);
    drop(k_ii);

    // 5. Reduced mass projection M_bb^s and M_bm (parallel over fixed boundary column blocks,
    // computing W_c[:, b] = M_ii Φ_c[:, b] on the fly to avoid an extra n_i × n_b allocation).
    let mass_cols: Vec<(Vec<f64>, Vec<f64>)> = parallel::map_grained(n_b, COLUMN_GRAIN, |b| -> Result<(Vec<f64>, Vec<f64>)> {
        let phi_b = phi_c.get(b).ok_or_else(|| Error::Internal("Phi_c column missing in mass projection".into()))?;
        let m_ib_b = m_ib_cols.get(b).ok_or_else(|| Error::Internal("M_ib column missing in mass projection".into()))?;
        let mut w_b = vec![0.0; n_i];
        m_ii.mul(phi_b, &mut w_b);
        let mut col_bb = vec![0.0; n_b];
        for a in 0..n_b {
            let phi_a = phi_c.get(a).ok_or_else(|| Error::Internal("Phi_c column missing in M_bb^s".into()))?;
            let m_ib_a = m_ib_cols.get(a).ok_or_else(|| Error::Internal("M_ib column missing in M_bb^s".into()))?;
            let v = at(&m_bb, a * n_b + b, "M_bb")? + sparse_dot(m_ib_a, phi_b)? + sparse_dot(m_ib_b, phi_a)? + dense_dot(phi_a, &w_b)?;
            *at_mut(&mut col_bb, a, "M_bb^s column")? = v;
        }
        let mut row_bm = vec![0.0; n_m];
        for k_idx in 0..n_m {
            let phi_nk = phi_n.get(k_idx).ok_or_else(|| Error::Internal("Phi_n column missing in M_bm".into()))?;
            *at_mut(&mut row_bm, k_idx, "M_bm row")? = sparse_dot(m_ib_b, phi_nk)? + dense_dot(&w_b, phi_nk)?;
        }
        Ok((col_bb, row_bm))
    })
    .into_iter()
    .collect::<Result<Vec<_>>>()?;

    let mut m_bb_s = vec![0.0; n_b * n_b];
    let mut m_bm = vec![0.0; n_b * n_m];
    for (b, (col_bb, row_bm)) in mass_cols.into_iter().enumerate() {
        for (a, v) in col_bb.into_iter().enumerate() {
            *at_mut(&mut m_bb_s, a * n_b + b, "M_bb^s")? = v;
        }
        for (k_idx, v) in row_bm.into_iter().enumerate() {
            *at_mut(&mut m_bm, b * n_m + k_idx, "M_bm")? = v;
        }
    }
    let m_scale = m_bb_s.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let mut m_asym = 0.0_f64;
    for a in 0..n_b {
        for b in a + 1..n_b {
            let ab = at(&m_bb_s, a * n_b + b, "M_bb^s symmetrize")?;
            let ba = at(&m_bb_s, b * n_b + a, "M_bb^s symmetrize")?;
            if m_scale > 0.0 {
                m_asym = m_asym.max((ab - ba).abs() / m_scale);
            }
            let avg = 0.5 * (ab + ba);
            *at_mut(&mut m_bb_s, a * n_b + b, "M_bb^s symmetrize")? = avg;
            *at_mut(&mut m_bb_s, b * n_b + a, "M_bb^s symmetrize")? = avg;
        }
    }
    let symmetry_error = k_asym.max(m_asym);

    // 6. Verify fixed-interface normal mode M_ii-orthonormality.
    let mode_ortho_errs: Vec<f64> = parallel::map_grained(n_m, COLUMN_GRAIN, |k_idx| -> Result<f64> {
        let phi_nk = phi_n.get(k_idx).ok_or_else(|| Error::Internal("Phi_n column missing in orthogonality check".into()))?;
        let mut m_phi = vec![0.0; n_i];
        m_ii.mul(phi_nk, &mut m_phi);
        let mut worst = 0.0_f64;
        for j in 0..=k_idx {
            let phi_nj = phi_n.get(j).ok_or_else(|| Error::Internal("Phi_n column missing in orthogonality check".into()))?;
            let target = if j == k_idx { 1.0 } else { 0.0 };
            worst = worst.max((dense_dot(phi_nj, &m_phi)? - target).abs());
        }
        Ok(worst)
    })
    .into_iter()
    .collect::<Result<Vec<_>>>()?;
    let mass_orthogonality_error = mode_ortho_errs.into_iter().fold(0.0_f64, f64::max);
    drop(m_ii);

    // 7. Assemble dense symmetric reduced matrices K_r and M_r (row-major n_r × n_r).
    let mut k_reduced = vec![0.0; n_r * n_r];
    let mut m_reduced = vec![0.0; n_r * n_r];
    for a in 0..n_b {
        for b in 0..n_b {
            *at_mut(&mut k_reduced, a * n_r + b, "K_r boundary block")? = at(&k_bb_s, a * n_b + b, "K_bb^s")?;
            *at_mut(&mut m_reduced, a * n_r + b, "M_r boundary block")? = at(&m_bb_s, a * n_b + b, "M_bb^s")?;
        }
        for k_idx in 0..n_m {
            let v = at(&m_bm, a * n_m + k_idx, "M_bm")?;
            *at_mut(&mut m_reduced, a * n_r + (n_b + k_idx), "M_r coupling block")? = v;
            *at_mut(&mut m_reduced, (n_b + k_idx) * n_r + a, "M_r coupling transpose")? = v;
        }
    }
    for (k_idx, mode) in fixed_interface_modes.iter().enumerate() {
        let diag = (n_b + k_idx) * n_r + (n_b + k_idx);
        *at_mut(&mut k_reduced, diag, "K_r modal diagonal")? = mode.eigenvalue;
        *at_mut(&mut m_reduced, diag, "M_r modal diagonal")? = 1.0;
    }

    // 8. Optional reduced modal verification check: solve K_r z = ω² M_r z.
    let reduced_modes = if input.check_modes > 0 {
        fieldcraft_model::progress::check()?;
        if n_r > MAX_DENSE_EIGEN_DOFS {
            return Err(Error::Limit(format!(
                "reduced modal check requires a dense {n_r}×{n_r} eigensolve; the limit is {MAX_DENSE_EIGEN_DOFS} reduced DOFs (set check_modes = 0 or ask for fewer modes)"
            )));
        }
        let all_eigs = dense_generalized_eigenvalues(&k_reduced, &m_reduced, n_r)?;
        all_eigs
            .into_iter()
            .take(input.check_modes.min(n_r))
            .map(|lambda| CmsMode { eigenvalue: lambda, frequency: lambda.max(0.0).sqrt() / two_pi })
            .collect()
    } else {
        Vec::new()
    };

    // 9. Optional static condensation & full-space displacement recovery.
    let (reduced_load, static_recovery) = if let Some(kff) = kff_for_recovery {
        fieldcraft_model::progress::check()?;
        let f_full = loads(model, &resolved, &mesh, &step, &red.active)?;
        let f_f = red.restrict(&f_full);
        let f_b: Vec<f64> = b_to_eq.iter().map(|&eq| at(&f_f, eq, "f_b")).collect::<Result<_>>()?;
        let f_i: Vec<f64> = i_to_eq.iter().map(|&eq| at(&f_f, eq, "f_i")).collect::<Result<_>>()?;

        let mut f_r = vec![0.0; n_r];
        for b in 0..n_b {
            let phi_b = phi_c.get(b).ok_or_else(|| Error::Internal("Phi_c column missing in f_r".into()))?;
            *at_mut(&mut f_r, b, "f_r boundary")? = at(&f_b, b, "f_b")? + dense_dot(phi_b, &f_i)?;
        }
        for k_idx in 0..n_m {
            let phi_nk = phi_n.get(k_idx).ok_or_else(|| Error::Internal("Phi_n column missing in f_r".into()))?;
            *at_mut(&mut f_r, n_b + k_idx, "f_r modal")? = dense_dot(phi_nk, &f_i)?;
        }

        let (scale_k, l_k) = scaled_dense_cholesky(&k_bb_s, n_b, "the statically condensed boundary stiffness K_bb^s").map_err(|e| match e {
            Error::Singular(msg) => Error::Singular(format!("{msg}: static recovery requires boundary supports restraining rigid-body motion")),
            other => other,
        })?;
        let f_r_b = f_r.get(..n_b).ok_or_else(|| Error::Internal("f_r boundary slice out of bounds".into()))?;
        let u_b = scaled_dense_solve(&scale_k, &l_k, n_b, f_r_b)?;
        let mut q_m = vec![0.0; n_m];
        for (k_idx, mode) in fixed_interface_modes.iter().enumerate() {
            if !(mode.eigenvalue > 0.0 && mode.eigenvalue.is_finite()) {
                return Err(Error::Singular(format!("fixed-interface mode {} has non-positive eigenvalue {}", k_idx + 1, mode.eigenvalue)));
            }
            *at_mut(&mut q_m, k_idx, "q_m")? = at(&f_r, n_b + k_idx, "f_r modal")? / mode.eigenvalue;
        }

        let mut u_f = vec![0.0; neq];
        for (b, &eq) in b_to_eq.iter().enumerate() {
            *at_mut(&mut u_f, eq, "u_f boundary")? = at(&u_b, b, "u_b")?;
        }
        for (i, &eq) in i_to_eq.iter().enumerate() {
            let mut val = 0.0;
            for b in 0..n_b {
                let col = phi_c.get(b).ok_or_else(|| Error::Internal("Phi_c column missing in u_f recovery".into()))?;
                val += at(col, i, "Phi_c recovery")? * at(&u_b, b, "u_b recovery")?;
            }
            for k_idx in 0..n_m {
                let col = phi_n.get(k_idx).ok_or_else(|| Error::Internal("Phi_n column missing in u_f recovery".into()))?;
                val += at(col, i, "Phi_n recovery")? * at(&q_m, k_idx, "q_m recovery")?;
            }
            *at_mut(&mut u_f, eq, "u_f interior")? = val;
        }

        let mut ku = vec![0.0; neq];
        kff.mul(&u_f, &mut ku);
        let r_norm = ku.iter().zip(&f_f).map(|(a, b)| (a - b) * (a - b)).sum::<f64>().sqrt();
        let f_norm = f_f.iter().map(|v| v * v).sum::<f64>().sqrt();
        let relative_residual = if f_norm > 0.0 { r_norm / f_norm } else { 0.0 };

        let u_full = red.expand(&u_f, false);
        let (displacement, rotation, point_motion) = split(&u_full, &mesh);
        let reference_points: Vec<(String, u32, [f64; 6])> =
            mesh.points.iter().zip(point_motion).map(|(p, motion)| (p.name.clone(), p.label, motion)).collect();
        let (mut max_displacement, mut max_displacement_node) = (0.0_f64, None);
        for (&label, d) in mesh.labels.iter().zip(&displacement) {
            let mag = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            if mag.is_finite() && (max_displacement_node.is_none() || mag > max_displacement) {
                max_displacement = mag;
                max_displacement_node = Some(label);
            }
        }

        (
            f_r,
            Some(CmsStaticRecovery {
                nodes: mesh.labels.clone(),
                displacement,
                rotation,
                reference_points,
                boundary_displacements: u_b,
                max_displacement,
                max_displacement_node,
                relative_residual,
            }),
        )
    } else {
        (Vec::new(), None)
    };

    Ok(CmsResult {
        boundary_dofs,
        interior_dofs: n_i,
        fixed_interface_modes,
        k_reduced,
        m_reduced,
        reduced_dofs: n_r,
        constraint_modes: phi_c,
        normal_modes: phi_n,
        interior_dof_info,
        reduced_modes,
        static_recovery,
        reduced_load,
        diagnostics: CmsDiagnostics { stiffness_coupling_error, mass_orthogonality_error, symmetry_error },
        stats: Stats { dofs: mesh.dofs(), equations: neq, factor_entries, lanczos_vectors },
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dense_generalized_eigenvalues_handles_extreme_unit_scales_and_rigid_modes() {
        // 2x2 spring-mass pair with one rigid-body mode (lambda = 0) and one elastic mode
        // (lambda = 2 k / m), tested across 24 orders of magnitude in mass/stiffness scale.
        for (k_val, m_val) in [(1e-9, 1e-18), (3.5e6, 2.0), (4.2e15, 7.5e6)] {
            let k = [k_val, -k_val, -k_val, k_val];
            let m = [m_val, 0.0, 0.0, m_val];
            let vals = dense_generalized_eigenvalues(&k, &m, 2).unwrap();
            let exact = 2.0 * k_val / m_val;
            assert!(vals[0].abs() <= 1e-12 * exact, "rigid mode {:?} for k={k_val:e}, m={m_val:e}", vals[0]);
            assert!((vals[1] - exact).abs() / exact < 1e-12, "elastic mode {:?} vs {exact:e}", vals[1]);
        }
    }

    #[test]
    fn scaled_dense_cholesky_refuses_singular_or_indefinite_matrices() {
        let singular = [1.0, 1.0, 1.0, 1.0];
        assert!(matches!(scaled_dense_cholesky(&singular, 2, "test"), Err(Error::Singular(_))));
        let non_pos = [0.0, 0.0, 0.0, 1.0];
        assert!(matches!(scaled_dense_cholesky(&non_pos, 2, "test"), Err(Error::Singular(_))));
        let indefinite = [1.0, 2.0, 2.0, 1.0];
        assert!(matches!(scaled_dense_cholesky(&indefinite, 2, "test"), Err(Error::Singular(_))));
    }
}
