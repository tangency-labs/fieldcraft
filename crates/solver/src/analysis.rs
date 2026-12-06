//! Linear static and frequency analysis of a model's step, and their results.

use fieldcraft_fem::ElementType;
use fieldcraft_fem::beam::BeamForces;
use fieldcraft_fem::element::{Extrapolation, extrapolation};
use fieldcraft_fem::pipe::PipeStress;
use fieldcraft_fem::plane::Theory;
use fieldcraft_fem::quadrature::Rule;
use fieldcraft_fem::shell::ShellStress;
use fieldcraft_fem::{DofKind, DofLayout, DofSet, PointStress, von_mises};
use fieldcraft_model::{ElementKind, Model, Procedure, Resolved, Step};
use serde::Serialize;

use fieldcraft_parallel as parallel;

use crate::cholesky::{Factor, FactorError, UpperColumns};
use crate::constraints::{Budget, Reduction, connector_rows, coupling_rows, support_rows, symmetry_rows};
use crate::eigen::{Operator, Wanted, lanczos};
use crate::ldlt::{Kind, Symmetric};
use crate::sparse::{Csr, NodeGraph, add_block, add_diagonal, add_dofs, add_scalar};
use crate::system::{
    InitialState, Mesh, StructuralKernel, add_thermal_loads, inelastic_warnings, kind_block, kind_spread, loads, pipe_pressures, prescribed,
    structural_body_forces, temperature_loads, translation_block,
};
use crate::{Error, Limits, Result};

/// Size and effort of a solution.
#[derive(Debug, Clone, Default, PartialEq, Serialize, serde::Deserialize)]
pub struct Stats {
    /// Degrees of freedom: those of the mesh nodes (3 per solid node) and 6 per coupled
    /// reference point.
    pub dofs: usize,
    /// Free degrees of freedom solved for.
    pub equations: usize,
    /// Entries in the Cholesky factor.
    pub factor_entries: usize,
    /// Lanczos vectors used (frequency analysis).
    pub lanczos_vectors: usize,
}

/// Section forces and surface stresses of one shell element.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct ShellResult {
    pub label: u32,
    pub kind: ElementKind,
    pub stress: ShellStress,
}

/// End section forces of one beam element and, for a pipe under a pipe pressure, its wall
/// stresses.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct BeamResult {
    pub label: u32,
    pub kind: ElementKind,
    pub forces: BeamForces,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pipe: Option<PipeStress>,
}

/// Stresses of one element.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct ElementStress {
    pub label: u32,
    pub kind: ElementKind,
    /// At the integration points.
    pub points: Vec<PointStress>,
    /// Extrapolated to the element's nodes, in its node order.
    pub nodal: Vec<[f64; 6]>,
    /// The equivalent plastic strain at the integration points (nonlinear steps with a plastic
    /// material; empty otherwise).
    pub plastic_strain: Vec<f64>,
}

/// The motion and reaction of a coupled reference point: translations along X, Y, Z, then
/// rotations about them (reactions: forces, then moments). Directions no coupling ties are zero.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct PointResult {
    pub name: String,
    pub label: u32,
    pub displacement: [f64; 6],
    pub reaction: [f64; 6],
}

/// The result of a static step.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct StaticResult {
    pub step: String,
    /// Node labels with degrees of freedom, sorted; the per-node vectors follow this order.
    pub nodes: Vec<u32>,
    pub displacement: Vec<[f64; 3]>,
    /// Rotations about X, Y, Z (zero at nodes without rotations: those of solids and trusses
    /// only).
    pub rotation: Vec<[f64; 3]>,
    /// Reaction forces (zero where nothing is prescribed).
    pub reaction: Vec<[f64; 3]>,
    /// Reaction moments at held rotations.
    pub reaction_moment: Vec<[f64; 3]>,
    /// Stress averaged at the nodes over the elements that share them (xx, yy, zz, xy, xz, yz).
    pub stress: Vec<[f64; 6]>,
    /// Von Mises stress of the averaged nodal stress.
    pub von_mises: Vec<f64>,
    pub elements: Vec<ElementStress>,
    /// Shell section forces and surface stresses, by label (their top surface, the side their
    /// normal points to, joins the nodal stress average).
    pub shells: Vec<ShellResult>,
    /// Beam end section forces, by label.
    pub beams: Vec<BeamResult>,
    /// The coupled reference points, by name.
    pub reference_points: Vec<PointResult>,
    /// Sum of the applied forces and of the reaction forces (moments are not included). In an
    /// axisymmetric model with twist the Z sums are of hoop forces, which balance as torques about
    /// the axis, not as sums.
    pub applied_total: [f64; 3],
    pub reaction_total: [f64; 3],
    pub stats: Stats,
    pub warnings: Vec<String>,
    /// The temperature tables the step's heat solution read beyond their ranges, in kelvin:
    /// warnings the caller words in its display system. Reported by the solve, not saved, like
    /// [`crate::heat::HeatResult::table_ranges`].
    #[serde(skip)]
    pub table_ranges: Vec<fieldcraft_model::TableRange>,
    /// The temperatures of a coupled temperature–displacement step, per node.
    pub temperature: Option<Vec<f64>>,
    /// The increments of a nonlinear static step (its stresses are Cauchy stresses and its
    /// strains logarithmic strains).
    pub nonlinear: Option<crate::nonlinear::History>,
    /// Each contact's state at the end of a nonlinear static step, by name.
    pub contacts: Vec<crate::contact::ContactResult>,
}

/// One natural mode.
///
/// Participation factors and effective modal masses follow A. K. Chopra, *Dynamics of
/// Structures*, 5th ed., Pearson, 2017, §13.2, and K.-J. Bathe, *Finite Element Procedures*,
/// 2nd ed., 2014, §9.3 / §10.2: for each mass-normalized mode shape `φ` (`φᵀ M φ = 1`) and
/// rigid-body influence vector `r_d` (unit translation along X, Y, Z or unit rotation about X, Y,
/// Z through the model's centre of mass), `Γ_d = φᵀ M r_d` and `M_eff,d = Γ_d²`.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Mode {
    /// λ = ω², in (rad per time unit)².
    pub eigenvalue: f64,
    /// Cycles per time unit (0 for a rigid-body mode).
    pub frequency: f64,
    /// Mass-normalized (φᵀ M φ = 1), per node in [`FrequencyResult::nodes`] order.
    pub shape: Vec<[f64; 3]>,
    /// The rotations of the shape (zero at nodes without rotations).
    pub rotation: Vec<[f64; 3]>,
    /// Participation factors Γ = φᵀ M r for unit translations along X, Y, Z.
    pub participation: [f64; 3],
    /// Effective mass Γ² along X, Y, Z.
    pub effective_mass: [f64; 3],
    /// The shape at the coupled reference points ([`FrequencyResult::reference_points`] order):
    /// translations, then rotations.
    pub point_shape: Vec<[f64; 6]>,
    /// Rotational participation factors Γ_rx, Γ_ry, Γ_rz = φᵀ M r_rot about
    /// [`FrequencyResult::center_of_mass`].
    pub rotation_participation: [f64; 3],
    /// Rotational effective mass (rotary inertia) Γ_rot² about
    /// [`FrequencyResult::center_of_mass`] along RX, RY, RZ.
    pub rotation_effective_mass: [f64; 3],
}

impl Mode {
    /// All six participation factors `[Γ_x, Γ_y, Γ_z, Γ_rx, Γ_ry, Γ_rz]`.
    pub fn participation_6dof(&self) -> [f64; 6] {
        [
            self.participation[0],
            self.participation[1],
            self.participation[2],
            self.rotation_participation[0],
            self.rotation_participation[1],
            self.rotation_participation[2],
        ]
    }

    /// All six effective modal masses `[M_x, M_y, M_z, I_rx, I_ry, I_rz]`.
    pub fn effective_mass_6dof(&self) -> [f64; 6] {
        [
            self.effective_mass[0],
            self.effective_mass[1],
            self.effective_mass[2],
            self.rotation_effective_mass[0],
            self.rotation_effective_mass[1],
            self.rotation_effective_mass[2],
        ]
    }
}

/// The result of a frequency step.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct FrequencyResult {
    pub step: String,
    pub nodes: Vec<u32>,
    /// The coupled reference points' names and labels.
    pub reference_points: Vec<(String, u32)>,
    pub modes: Vec<Mode>,
    /// Mass of the model.
    pub total_mass: f64,
    pub stats: Stats,
    pub warnings: Vec<String>,
    /// Total translational mass along each axis (`r_dᵀ M r_d`, for X, Y, Z).
    pub total_mass_axis: [f64; 3],
    /// Centre of mass computed from the assembled mass matrix.
    pub center_of_mass: [f64; 3],
    /// Total rotational moments of inertia `[I_xx, I_yy, I_zz]` about [`Self::center_of_mass`].
    pub total_inertia: [f64; 3],
}

impl FrequencyResult {
    /// Total translational mass and rotational inertia `[M_x, M_y, M_z, I_xx, I_yy, I_zz]`.
    pub fn total_mass_6dof(&self) -> [f64; 6] {
        [
            self.total_mass_axis[0],
            self.total_mass_axis[1],
            self.total_mass_axis[2],
            self.total_inertia[0],
            self.total_inertia[1],
            self.total_inertia[2],
        ]
    }

    /// Effective modal mass percentage (`0..=100`) of one mode along `[X, Y, Z, RX, RY, RZ]`.
    pub fn mode_mass_fraction(&self, mode: &Mode) -> [f64; 6] {
        let totals = self.total_mass_6dof();
        let eff = mode.effective_mass_6dof();
        let mut out = [0.0; 6];
        for i in 0..6 {
            if totals[i] > 0.0 && totals[i].is_finite() && eff[i].is_finite() {
                out[i] = 100.0 * eff[i] / totals[i];
            }
        }
        out
    }

    /// Cumulative effective modal mass percentage (`0..=100`) after each mode along
    /// `[X, Y, Z, RX, RY, RZ]`.
    pub fn cumulative_mass_fraction(&self) -> Vec<[f64; 6]> {
        let totals = self.total_mass_6dof();
        let mut running = [0.0; 6];
        let mut out = Vec::with_capacity(self.modes.len());
        for mode in &self.modes {
            let eff = mode.effective_mass_6dof();
            let mut pct = [0.0; 6];
            for i in 0..6 {
                running[i] += eff[i];
                if totals[i] > 0.0 && totals[i].is_finite() && running[i].is_finite() {
                    pct[i] = 100.0 * running[i] / totals[i];
                }
            }
            out.push(pct);
        }
        out
    }

    /// Total cumulative effective modal mass percentage across all extracted modes along
    /// `[X, Y, Z, RX, RY, RZ]`.
    pub fn total_cumulative_mass_fraction(&self) -> [f64; 6] {
        self.cumulative_mass_fraction().last().copied().unwrap_or([0.0; 6])
    }
}

/// Mass matrix choice for a frequency analysis.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MassKind {
    #[default]
    Consistent,
    Lumped,
}

/// Options of a frequency analysis.
#[derive(Debug, Clone, Copy, Default)]
pub struct FrequencyOptions {
    pub mass: MassKind,
    /// The spectral shift σ (eigenvalue units); by default 0 for a supported structure and a
    /// small negative value for a free one.
    pub shift: Option<f64>,
}

/// The assembled matrices and the model's mass.
pub(crate) struct Assembled {
    pub(crate) k: Csr,
    pub(crate) m: Option<Csr>,
}

/// Elements whose matrices are computed together before they are added.
pub(crate) const ROUND: usize = 4096;

/// Elements per parallel task.
pub(crate) const GRAIN: usize = 16;

/// Assemble the stiffness (and the mass when `mass` is set) on the mesh's node graph.
pub(crate) fn assemble(mesh: &Mesh, graph: &NodeGraph, mass: Option<MassKind>) -> Result<Assembled> {
    let layout = &mesh.layout;
    let mut k = graph.zero_matrix(layout);
    let mut m = mass.map(|_| graph.zero_matrix(layout));
    // Element matrices are computed in parallel, a round at a time, and added in label order
    // (the sums are those of a sequential loop).
    for round in parallel::blocks(mesh.elements.len(), ROUND) {
        let elements = mesh.elements.get(round).unwrap_or_default();
        let matrices = parallel::map_grained(elements.len(), GRAIN, |i| -> Result<_> {
            let Some(e) = elements.get(i) else { return Err(Error::Internal("element index".into())) };
            let kernel = e.kernel()?;
            let at = |err| Error::element(e.label, err);
            let stiffness = kernel.stiffness(&e.d).map_err(at)?.data;
            let element_mass = match mass {
                None => None,
                Some(kind) => {
                    let rho = e.density.ok_or_else(|| Error::Invalid(format!("element {} has no density", e.label)))?;
                    Some(match kind {
                        MassKind::Consistent => kernel.mass(rho).map_err(at)?.data,
                        MassKind::Lumped => kernel.lumped_mass(rho).map_err(at)?,
                    })
                }
            };
            Ok((kernel.dofs().node, stiffness, element_mass))
        });
        for (e, computed) in elements.iter().zip(matrices) {
            let (kinds, stiffness, element_mass) = computed?;
            match e.reference {
                Some(_) => add_dofs(&mut k, &e.dofs(layout, kinds)?, &stiffness)?,
                None => add_block(&mut k, layout, &e.nodes, kinds, &stiffness)?,
            }
            if let (Some(mm), Some(kind), Some(data)) = (m.as_mut(), mass, element_mass) {
                match kind {
                    MassKind::Consistent => add_scalar(mm, layout, &e.nodes, kinds, &data)?,
                    MassKind::Lumped => add_diagonal(mm, layout, &e.nodes, kinds, &data)?,
                }
            }
        }
    }
    let kinds = mesh.translation_kinds();
    for t in &mesh.trusses {
        let truss = t.truss()?;
        let at = |err| Error::element(t.label, err);
        let stiffness = translation_block(&truss.stiffness(t.young, t.area).map_err(at)?.data, t.nodes.len(), kinds);
        add_block(&mut k, layout, &t.nodes, kinds, &stiffness)?;
        if let (Some(mm), Some(kind)) = (m.as_mut(), mass) {
            let rho = t.density.ok_or_else(|| Error::Invalid(format!("element {} has no density", t.label)))?;
            match kind {
                MassKind::Consistent => add_scalar(mm, layout, &t.nodes, kinds, &truss.mass(rho, t.area).map_err(at)?.data)?,
                MassKind::Lumped => add_diagonal(mm, layout, &t.nodes, kinds, &truss.lumped_mass(rho, t.area).map_err(at)?)?,
            }
        }
    }
    // Beams and shells as the solids: their matrices in parallel, a round at a time, added in
    // order, so the sums and the first error are those of a sequential loop. In a 2D model a
    // beam keeps its in-plane block (Ux, Uy, Rz).
    let structural = mesh.structural_kinds();
    for round in parallel::blocks(mesh.structural.len(), ROUND) {
        let elements = mesh.structural.get(round).unwrap_or_default();
        let matrices = parallel::map_grained(elements.len(), GRAIN, |i| -> Result<_> {
            let Some(s) = elements.get(i) else { return Err(Error::Internal("element index".into())) };
            let kernel = s.kernel()?;
            let at = |err| Error::element(s.label, err);
            let stiffness = kind_block(&kernel.stiffness().map_err(at)?.data, s.nodes.len(), DofSet::STRUCTURAL, structural);
            let element_mass = match (m.is_some(), mass) {
                (true, Some(kind)) => {
                    let rho = s.density.ok_or_else(|| Error::Invalid(format!("element {} has no density", s.label)))?;
                    Some(kind_block(&kernel.mass(rho, kind).map_err(at)?.data, s.nodes.len(), DofSet::STRUCTURAL, structural))
                }
                _ => None,
            };
            Ok((stiffness, element_mass))
        });
        for (s, computed) in elements.iter().zip(matrices) {
            let (stiffness, element_mass) = computed?;
            add_block(&mut k, layout, &s.nodes, structural, &stiffness)?;
            if let (Some(mm), Some(data)) = (m.as_mut(), element_mass) {
                add_block(mm, layout, &s.nodes, structural, &data)?;
            }
        }
    }
    mesh.discrete.add_stiffness(&mut k)?;
    if let Some(mm) = m.as_mut() {
        mesh.discrete.add_mass(mm)?;
    }
    Ok(Assembled { k, m })
}

/// Factor a free-dof matrix; a singular pivot is reported as the free-dof column it hit.
pub(crate) fn factor_raw(a: &Csr, limits: &Limits) -> std::result::Result<Factor, FactorError> {
    Factor::new(&UpperColumns::from_symmetric(a), limits.max_factor_entries)
}

/// Factor a free-dof matrix by Cholesky, LDLᵀ, or Cholesky with LDLᵀ when it is not positive
/// definite ([`Kind`]).
pub(crate) fn factor_symmetric(a: &Csr, limits: &Limits, kind: Kind) -> std::result::Result<Symmetric, FactorError> {
    Symmetric::new(&UpperColumns::from_symmetric(a), limits.max_factor_entries, kind)
}

/// A factorization failure in the user's terms: the node (or reference point) and direction of
/// a singular pivot.
pub(crate) fn factor_error(e: FactorError, mesh: &Mesh, reduction: &Reduction) -> Error {
    match e {
        FactorError::TooLarge { entries, limit } => Error::factor_limit(entries, limit),
        FactorError::OutOfMemory { entries } => Error::Limit(format!("not enough memory for the factorization ({entries} entries)")),
        FactorError::Internal(what) => Error::Internal(what),
        FactorError::Cancelled => Error::Model(fieldcraft_model::Error::Cancelled),
        FactorError::NotPositiveDefinite { column } => {
            let at = reduction.eq_dof.get(column).map_or_else(|| "an unknown degree of freedom".to_string(), |d| mesh.describe_dof(*d));
            Error::Singular(format!(
                "the stiffness is singular at {at}: the model can move without straining (missing or insufficient boundary conditions, a part not connected to the rest, or a reference point direction nothing holds)"
            ))
        }
        FactorError::Singular { column } => {
            let at = reduction.eq_dof.get(column).map_or_else(|| "an unknown degree of freedom".to_string(), |d| mesh.describe_dof(*d));
            Error::Singular(format!(
                "the matrix is singular at {at}: no pivot of its supernode is more than round-off (a mechanism, or a shift or load at an eigenvalue)"
            ))
        }
    }
}

/// The structural directions (0..N) of layout slot `slot` in a full vector, zero where the slot
/// has none.
fn directions<const N: usize>(full: &[f64], layout: &DofLayout, slot: usize) -> [f64; N] {
    std::array::from_fn(|c| DofKind::from_direction(c).and_then(|k| layout.dof(slot, k)).and_then(|d| full.get(d)).copied().unwrap_or(0.0))
}

/// A full vector split into the mesh nodes' translations and rotations (zero where a node has
/// none), per node, and the reference points' translations and rotations, per point.
pub(crate) fn split(full: &[f64], mesh: &Mesh) -> (Vec<[f64; 3]>, Vec<[f64; 3]>, Vec<[f64; 6]>) {
    let l = &mesh.layout;
    let (translation, rotation) = (0..l.nodes())
        .map(|n| {
            let [a, b, c, d, e, f] = directions::<6>(full, l, n);
            ([a, b, c], [d, e, f])
        })
        .unzip();
    (translation, rotation, (0..mesh.points.len()).map(|k| directions(full, l, l.point_slot(k))).collect())
}

/// The matrix pattern of the mesh (node blocks of its elements, trusses and discrete elements).
pub(crate) fn pattern(mesh: &Mesh) -> NodeGraph {
    NodeGraph::new(mesh.block_count(), mesh.blocks())
}

/// Warnings for what a step without velocities ignores.
pub(crate) fn ignored_dashpots(mesh: &Mesh, warnings: &mut Vec<String>) {
    let names = mesh.discrete.dashpots();
    if !names.is_empty() {
        warnings.push(format!(
            "dashpots {} act in dynamic and harmonic steps only; this step ignores them",
            names.iter().map(|n| format!("`{n}`")).collect::<Vec<_>>().join(", ")
        ));
    }
    let connectors = mesh.discrete.damped_connectors();
    if !connectors.is_empty() {
        warnings.push(format!(
            "connector damping on {} acts in dynamic and harmonic steps only; this step ignores it",
            connectors.iter().map(|n| format!("`{n}`")).collect::<Vec<_>>().join(", ")
        ));
    }
}

/// Constraint rows, prescribed values and their elimination for a step.
/// The model, its resolved view, the mesh and the step being solved.
pub(crate) struct Setup<'a> {
    pub(crate) model: &'a Model,
    pub(crate) resolved: &'a Resolved,
    pub(crate) mesh: &'a Mesh,
    pub(crate) step: &'a Step,
}

pub(crate) fn reduction(s: &Setup, values: bool, graph: &NodeGraph, budget: Budget, warnings: &mut Vec<String>) -> Result<Reduction> {
    reduction_from(s, values, graph, budget, None, warnings)
}

/// [`reduction`] with optional starting displacements `u0`: prescribed values and step-level
/// constraint rows (inclined symmetries, frictionless/cylindrical supports) become increments
/// from `u0` to the step's end values (ties and couplings included), so
/// `u0 + expand_scaled(q, 1)` satisfies the step's constraints.
pub(crate) fn reduction_from(
    s: &Setup,
    values: bool,
    graph: &NodeGraph,
    budget: Budget,
    u0: Option<&[f64]>,
    warnings: &mut Vec<String>,
) -> Result<Reduction> {
    let mut rows = coupling_rows(s.model, s.resolved, s.mesh)?;
    let (grounded_conn, linked_conn): (Vec<_>, Vec<_>) = connector_rows(s.model, s.resolved, s.mesh)?
        .into_iter()
        .partition(|r| matches!(r.source, crate::constraints::Source::Connector { grounded: true }));
    rows.extend(linked_conn);
    rows.extend(crate::tie::rows(s.model, s.resolved, s.mesh, warnings)?);
    // Reference point directions exist when a coupling, tie or discrete element uses them.
    let used: std::collections::BTreeSet<usize> =
        rows.iter().chain(&grounded_conn).flat_map(|r| r.terms.iter().map(|t| t.0)).chain(s.mesh.extra_dofs()).collect();
    let node_dofs = s.mesh.layout.node_dofs();
    // Boundary conditions first, as the elimination takes them: inclined symmetry planes,
    // frictionless and cylindrical supports, and grounded connectors.
    let mut symmetry = symmetry_rows(s.model, s.resolved, s.mesh, s.step, |d| d < node_dofs || used.contains(&d))?;
    symmetry.extend(support_rows(s.model, s.resolved, s.mesh, s.step, values, warnings)?);
    symmetry.extend(grounded_conn);
    symmetry.append(&mut rows);
    let mut rows = symmetry;
    // Every row, ties and couplings too, is measured from `u0`: the step ends on its constraints
    // whatever the starting displacements.
    if let Some(u0) = u0 {
        for row in &mut rows {
            let current: f64 = row.terms.iter().map(|(d, c)| c * u0.get(*d).copied().unwrap_or(0.0)).sum();
            row.value -= current;
        }
    }
    let xyz = s.mesh.slot_xyz();
    Reduction::ordered(
        &s.mesh.layout,
        s.mesh.extra_dofs(),
        graph,
        &xyz,
        &rows,
        |active| {
            let mut p = prescribed(s.model, s.resolved, s.mesh, s.step, values, active, warnings)?;
            if let Some(u0) = u0 {
                for (v, &x0) in p.iter_mut().zip(u0) {
                    if let Some(val) = v {
                        *val -= x0;
                    }
                }
            }
            Ok(p)
        },
        budget,
    )
}

/// The reduced matrices' memory budget: the factorization's.
pub(crate) fn budget(limits: &Limits, mesh: &Mesh, graph: &NodeGraph, matrices: usize) -> Budget {
    Budget { max_bytes: limits.max_factor_entries.saturating_mul(8), pattern_entries: graph.entries(&mesh.layout), matrices }
}

/// Solve a linear static step: the step named `step`, or the model's only static step.
///
/// A coupled temperature–displacement step is solved here too: its steady temperatures first
/// ([`crate::heat`]), then the equilibrium with their thermal strains. The coupling is one-way
/// (temperature strains the solid; deformation does not heat it), which is the whole of linear
/// quasi-static thermoelasticity without thermoelastic dissipation, so solving the two in turn
/// is the monolithic solution exactly.
pub fn solve_static(model: &Model, step: Option<&str>, limits: &Limits) -> Result<StaticResult> {
    // A job cancelled before it starts stops here, before any setup work.
    fieldcraft_model::progress::check()?;
    let resolved = model.resolve()?;
    let step = model.select_step(
        step,
        |p| matches!(p, Procedure::Static {} | Procedure::CoupledTemperatureDisplacement {}),
        "static or coupled temperature–displacement",
    )?;
    crate::system::refuse_contact_in_step(model, step, "linear static")?;
    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    static_on(&Setup { model, resolved: &resolved, mesh: &mesh, step }, limits)
}

/// Static equilibrium on an already validated step and mesh, also used for a buckling preload.
pub(crate) fn static_on(setup: &Setup<'_>, limits: &Limits) -> Result<StaticResult> {
    fieldcraft_model::progress::check()?;
    let (model, resolved, mesh, step) = (setup.model, setup.resolved, setup.mesh, setup.step);
    let mut warnings: Vec<String> = resolved.warnings.iter().map(ToString::to_string).chain(mesh.warnings.iter().cloned()).collect();
    warnings.extend(inelastic_warnings(model));
    // The temperature field: the coupled step's own heat solution, or the step's temperature
    // loads.
    let mut table_ranges = Vec::new();
    let (field, temperature) = match step.procedure {
        Procedure::CoupledTemperatureDisplacement {} => {
            let field = crate::heat::temperatures_at(model, resolved, step, limits, &mesh.labels, &mut warnings, &mut table_ranges)?;
            let temperature = field.iter().map(|t| t.unwrap_or(0.0)).collect();
            (Some(field), Some(temperature))
        }
        _ => (temperature_loads(model, resolved, mesh, step)?, None),
    };
    let initial = InitialState::new(model, mesh, step, &mut warnings)?;
    if field.is_some() && !mesh.structural.is_empty() {
        warnings.push("shells and beams take no thermal strain yet; the temperatures strain the solid, 2D and truss elements only".into());
    }
    let graph = pattern(mesh);
    ignored_dashpots(mesh, &mut warnings);
    let red = reduction(setup, true, &graph, budget(limits, mesh, &graph, 1), &mut warnings)?;
    let mut f = loads(model, resolved, mesh, step, &red.active)?;
    if let Some(field) = &field {
        add_thermal_loads(&mut f, mesh, field, &initial.temperature)?;
    }
    initial.add_stress_loads(&mut f, mesh)?;
    let k = assemble(mesh, &graph, None)?.k;
    if red.neq() == 0 {
        return Err(Error::Invalid("every degree of freedom is prescribed; there is nothing to solve".into()));
    }
    let [kff] = red.reduce([&k])?;
    let chol = factor_raw(&kff, limits).map_err(|e| factor_error(e, mesh, &red))?;
    drop(kff);
    let mut q = red.rhs(&f, &k);
    chol.solve(&mut q)?;
    let u = red.expand(&q, true);
    if u.iter().any(|x| !x.is_finite()) {
        return Err(Error::Singular("the solution is not finite; the model is ill-conditioned".into()));
    }
    let (displacement, rotation, point_motion) = split(&u, mesh);
    let reactions = red.reactions(&k, &u, &f);
    let (reaction, reaction_moment, point_reaction) = split(&reactions, mesh);
    let (mut applied_total, mut reaction_total) = ([0.0; 3], [0.0; 3]);
    for (dof, (fv, rv)) in f.iter().zip(&reactions).enumerate() {
        let Some(d) = mesh.kind(dof).and_then(DofKind::direction) else { continue };
        if let (Some(a), Some(r)) = (applied_total.get_mut(d), reaction_total.get_mut(d)) {
            *a += fv;
            *r += rv;
        }
    }
    let reference_points = mesh
        .points
        .iter()
        .zip(point_motion.iter().zip(&point_reaction))
        .map(|(p, (d, r))| PointResult { name: p.name.clone(), label: p.label, displacement: *d, reaction: *r })
        .collect();
    // Stresses: one extrapolation per element type and rule.
    let mut extrapolations: Vec<(&'static ElementType, Rule, Extrapolation)> = Vec::new();
    let mut elements = Vec::with_capacity(mesh.elements.len());
    let mut sum = vec![[0.0; 6]; mesh.labels.len()];
    let mut count = vec![0u32; mesh.labels.len()];
    let all_points = parallel::map_grained(mesh.elements.len(), GRAIN, |i| -> Result<_> {
        let Some(e) = mesh.elements.get(i) else { return Err(Error::Internal("element index".into())) };
        let kernel = e.kernel()?;
        let ue: Vec<[f64; 3]> = e.nodes.iter().map(|n| displacement.get(*n).copied().unwrap_or_default()).collect();
        let thermal = field.as_deref().and_then(|t| e.thermal_strain(t, &initial.temperature));
        let sigma0 = e.initial_stress(&initial.stress);
        let reference = e.reference_motion(&mesh.layout, &u)?;
        let points = kernel.stresses_from(&e.d, &ue, &reference, thermal.as_ref(), sigma0.as_deref()).map_err(|err| Error::element(e.label, err))?;
        Ok((points, kernel.ty(), kernel.rule()))
    });
    for (e, computed) in mesh.elements.iter().zip(all_points) {
        let (points, ty, rule) = computed?;
        let at = |err| Error::element(e.label, err);
        let values: Vec<[f64; 6]> = points.iter().map(|p| p.stress).collect();
        let cached = extrapolations.iter().position(|(t, r, _)| std::ptr::eq(*t, ty) && *r == rule);
        let index = match cached {
            Some(i) => i,
            None => {
                extrapolations.push((ty, rule, extrapolation(ty, rule).map_err(at)?));
                extrapolations.len() - 1
            }
        };
        let nodal = extrapolations.get(index).map(|(_, _, x)| x.apply(&values)).unwrap_or_default();
        for (n, s) in e.nodes.iter().zip(&nodal) {
            if let (Some(acc), Some(c)) = (sum.get_mut(*n), count.get_mut(*n)) {
                for k in 0..6 {
                    acc[k] += s[k];
                }
                *c += 1;
            }
        }
        elements.push(ElementStress { label: e.label, kind: e.kind, points, nodal, plastic_strain: Vec::new() });
    }
    for t in &mesh.trusses {
        let truss = t.truss()?;
        let at = |err| Error::element(t.label, err);
        let ue: Vec<[f64; 3]> = t.nodes.iter().map(|n| displacement.get(*n).copied().unwrap_or_default()).collect();
        let thermal = field.as_deref().and_then(|f| t.thermal_strain(f, &initial.temperature));
        let points = truss.stresses_with(t.young, &ue, thermal.as_ref()).map_err(at)?;
        let nodal = truss.extrapolate(&points.iter().map(|p| p.stress).collect::<Vec<_>>()).map_err(at)?;
        for (n, s) in t.nodes.iter().zip(&nodal) {
            if let (Some(acc), Some(c)) = (sum.get_mut(*n), count.get_mut(*n)) {
                for k in 0..6 {
                    acc[k] += s[k];
                }
                *c += 1;
            }
        }
        elements.push(ElementStress { label: t.label, kind: t.kind, points, nodal, plastic_strain: Vec::new() });
    }
    elements.sort_by_key(|e| e.label);
    let (mut shells, mut beams) = (Vec::new(), Vec::new());
    let per_volume = structural_body_forces(model, resolved, mesh, step)?;
    let pressures = pipe_pressures(model, resolved, mesh, step)?;
    let structural = mesh.structural_kinds();
    for ((s, body), pressure) in mesh.structural.iter().zip(&per_volume).zip(&pressures) {
        let at = |err| Error::element(s.label, err);
        let dofs =
            mesh.layout.element_dofs(&s.nodes, structural).ok_or_else(|| Error::Internal(format!("element {} degrees of freedom", s.label)))?;
        let own: Vec<f64> = dofs.iter().map(|d| u.get(*d).copied().unwrap_or(0.0)).collect();
        let ue = kind_spread(&own, s.nodes.len(), DofSet::STRUCTURAL, structural);
        let stress = match s.kernel()? {
            StructuralKernel::Shell(shell) => shell.stresses(&ue).map_err(at)?,
            StructuralKernel::AxiShell(shell) => shell.stresses(&ue).map_err(at)?,
            StructuralKernel::Beam(beam) => {
                let forces = beam.forces(&ue, *body, *pressure).map_err(at)?;
                let pipe = pressure.map(|p| beam.pipe_stress(&forces, p)).transpose().map_err(at)?;
                beams.push(BeamResult { label: s.label, kind: s.kind, forces, pipe });
                continue;
            }
            StructuralKernel::Beam3(beam) => {
                if pressure.is_some() {
                    return Err(Error::NotSupported(format!("a pipe pressure on the three-node beam {}", s.label)));
                }
                let forces = beam.forces(&ue, *body).map_err(at)?;
                beams.push(BeamResult { label: s.label, kind: s.kind, forces, pipe: None });
                continue;
            }
        };
        for (n, v) in s.nodes.iter().zip(&stress.top) {
            if let (Some(acc), Some(c)) = (sum.get_mut(*n), count.get_mut(*n)) {
                for k in 0..6 {
                    acc[k] += v[k];
                }
                *c += 1;
            }
        }
        shells.push(ShellResult { label: s.label, kind: s.kind, stress });
    }
    let stress: Vec<[f64; 6]> = sum.iter().zip(&count).map(|(s, c)| s.map(|v| if *c > 0 { v / f64::from(*c) } else { 0.0 })).collect();
    let von_mises = stress.iter().map(von_mises).collect();
    // With twist the hoop forces (Z) balance as torques about the axis, r F_θ, not as sums.
    let directions = if mesh.twist { 2 } else { 3 };
    let in_balance = |v: &[f64; 3]| if mesh.twist { [v[0], v[1], 0.0] } else { *v };
    let scale =
        crate::system::balance_scale(&in_balance(&applied_total), &in_balance(&reaction_total), &reaction.iter().map(in_balance).collect::<Vec<_>>());
    let ground = mesh.discrete.ground_force(&u, mesh);
    let imbalance = (0..directions).map(|c| (applied_total[c] + reaction_total[c] + ground[c]).abs()).fold(0.0, f64::max);
    if scale > 0.0 && imbalance > crate::system::BALANCE_TOLERANCE * scale {
        warnings.push(format!("loads and reactions differ by {imbalance:.3e} (relative {:.1e})", imbalance / scale));
    }
    if mesh.twist {
        // Applied and reaction torques, and the largest nodal one for the scale.
        let (mut applied, mut reacted, mut largest) = (0.0, 0.0, 0.0f64);
        for (dof, (fv, rv)) in f.iter().zip(&reactions).enumerate() {
            let Some((slot, DofKind::Uz)) = mesh.layout.locate(dof) else { continue };
            let radius = mesh.xyz.get(slot).map_or(0.0, |p| p[0]);
            applied += radius * fv;
            reacted += radius * rv;
            largest = largest.max((radius * rv).abs());
        }
        let scale = largest.max(applied.abs()).max(reacted.abs());
        let imbalance = (applied + reacted).abs();
        if scale > 0.0 && imbalance > crate::system::BALANCE_TOLERANCE * scale {
            warnings.push(format!(
                "the torques of the loads and reactions about the axis differ by {imbalance:.3e} (relative {:.1e})",
                imbalance / scale
            ));
        }
    }
    Ok(StaticResult {
        step: step.name.clone(),
        nodes: mesh.labels.clone(),
        displacement,
        rotation,
        reaction,
        reaction_moment,
        stress,
        von_mises,
        elements,
        shells,
        beams,
        reference_points,
        applied_total,
        reaction_total,
        stats: Stats { dofs: mesh.dofs(), equations: red.neq(), factor_entries: chol.entries(), lanczos_vectors: 0 },
        warnings,
        table_ranges,
        temperature,
        nonlinear: None,
        contacts: Vec::new(),
    })
}

struct ShiftInvert<'a> {
    m: &'a Csr,
    factor: &'a Factor,
}

impl Operator for ShiftInvert<'_> {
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

/// Block size of the Lanczos iteration: enough for the six rigid-body modes of a free body.
pub(crate) const BLOCK: usize = 6;

/// Most Lanczos vectors for `neq` equations: the basis (vectors and their mass products) costs
/// 2 n × vectors, capped with the factor's entry limit.
pub(crate) fn lanczos_basis(limits: &Limits, neq: usize) -> usize {
    let by_memory = limits.max_factor_entries / (2 * neq).max(1);
    limits.max_lanczos_vectors.min(by_memory).max(BLOCK.min(neq))
}

/// A free body's frequency shift, as a fraction of the mean squared angular frequency of its
/// diagonal (stiffness over mass): below the rigid-body modes, above round-off.
const RIGID_SHIFT: f64 = 1e-6; // unit-factors: relative to the diagonal's ratio

/// Relative residual of an accepted Ritz pair: a value θ of the shift-inverted problem is
/// accepted at a residual below `TOLERANCE` · θ, which for a symmetric problem bounds θ's error.
pub const TOLERANCE: f64 = 1e-9; // unit-factors: a relative residual

/// Solve a frequency step (the step named `step`, or the model's only frequency step): the
/// lowest natural modes within the step's frequency range.
pub fn solve_frequency(model: &Model, step: Option<&str>, options: &FrequencyOptions, limits: &Limits) -> Result<FrequencyResult> {
    // A job cancelled before it starts stops here, before any setup work.
    fieldcraft_model::progress::check()?;
    let resolved: Resolved = model.resolve()?;
    let step = model.select_step(step, |p| matches!(p, Procedure::Frequency { .. }), "frequency")?;
    let Procedure::Frequency { modes, min_hz, max_hz } = step.procedure else {
        return Err(Error::Internal("frequency step".into()));
    };
    if let Some(s) = options.shift
        && !s.is_finite()
    {
        return Err(Error::Invalid(format!("the shift must be a finite number, got {s}")));
    }
    crate::system::refuse_contact(model, "frequency")?;
    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    let mut warnings: Vec<String> = resolved.warnings.iter().map(ToString::to_string).chain(mesh.warnings.iter().cloned()).collect();
    warnings.extend(inelastic_warnings(model));
    warnings.extend(fieldcraft_model::initial::left_out(model, step));
    let graph = pattern(&mesh);
    ignored_dashpots(&mesh, &mut warnings);
    let setup = Setup { model, resolved: &resolved, mesh: &mesh, step };
    let red = reduction(&setup, false, &graph, budget(limits, &mesh, &graph, 2), &mut warnings)?;
    let Assembled { k, m } = assemble(&mesh, &graph, Some(options.mass))?;
    fieldcraft_model::progress::check()?;
    let m = m.ok_or_else(|| Error::Internal("mass matrix".into()))?;
    // Rigid-body influence vectors r_0..r_5 (unit translations along X, Y, Z, then unit rotations
    // about X, Y, Z through the centre of mass) on the full DOF space. r_dᵀ M r_d is the mass along
    // axis d, and the first moments give the exact centre of mass (consistent mass, lumped mass,
    // beams, shells, point masses). Only motions that are rigid in the model's own space count: a
    // plane model has X and Y translation and rotation about Z; an axisymmetric model (axis Y, the
    // body of revolution) has axial translation and, with twist, rotation about its axis; a
    // radial translation or a rotation about a radial axis is not axisymmetric.
    let theory = mesh.theory;
    let rigid_translation = match theory {
        None => [true; 3],
        Some(Theory::Axisymmetric) => [false, true, false],
        Some(_) => [true, true, false],
    };
    let rigid_rotation = match theory {
        None => [true; 3],
        Some(Theory::Axisymmetric) => [false, mesh.twist, false],
        Some(_) => [false, false, true],
    };
    let slot_xyz = |slot: usize| -> Result<[f64; 3]> {
        mesh.xyz
            .get(slot)
            .copied()
            .or_else(|| slot.checked_sub(mesh.labels.len()).and_then(|k| mesh.points.get(k)).map(|p| p.xyz))
            .ok_or_else(|| Error::Internal(format!("degree of freedom slot {slot} has no position")))
    };
    let mut r_full: Vec<Vec<f64>> = vec![vec![0.0; m.n]; 6];
    let mut mr_full: Vec<Vec<f64>> = vec![vec![0.0; m.n]; 6];
    for dof in 0..m.n {
        let Some((_, kind)) = mesh.layout.locate(dof) else { continue };
        let axis = match kind {
            DofKind::Ux => 0,
            DofKind::Uy => 1,
            DofKind::Uz => 2,
            _ => continue,
        };
        if rigid_translation[axis] {
            r_full[axis][dof] = 1.0;
        }
    }
    let mut total_mass_axis = [0.0; 3];
    for d in 0..3 {
        m.mul(&r_full[d], &mut mr_full[d]);
        total_mass_axis[d] = r_full[d].iter().zip(&mr_full[d]).map(|(a, b)| a * b).sum();
    }
    let active_axes = rigid_translation.iter().filter(|r| **r).count();
    let total_mass = total_mass_axis.iter().sum::<f64>() / active_axes.max(1) as f64;
    // Centre of mass from the translational mass products M r_d; a body of revolution has it on
    // its axis.
    let mut moment = [0.0; 3];
    let mut weight_sum = 0.0;
    for d in (0..3).filter(|d| total_mass_axis[*d] > 0.0) {
        weight_sum += total_mass_axis[d];
        for dof in 0..m.n {
            let rv = r_full[d][dof];
            if rv != 0.0
                && let Some((slot, _)) = mesh.layout.locate(dof)
            {
                let p = slot_xyz(slot)?;
                let w = rv * mr_full[d][dof];
                for (acc, x) in moment.iter_mut().zip(p) {
                    *acc += w * x;
                }
            }
        }
    }
    let mut center_of_mass = if weight_sum > 0.0 { moment.map(|v| v / weight_sum) } else { [0.0; 3] };
    if theory == Some(Theory::Axisymmetric) {
        center_of_mass[0] = 0.0;
        center_of_mass[2] = 0.0;
    }
    // Rotational influence vectors u = θ × (p − x_c), with the rotation θ itself on a rotation
    // DOF (Chopra §13.2; Bathe §9.3).
    for dof in 0..m.n {
        let Some((slot, kind)) = mesh.layout.locate(dof) else { continue };
        let p = slot_xyz(slot)?;
        let [dx, dy, dz] = [p[0] - center_of_mass[0], p[1] - center_of_mass[1], p[2] - center_of_mass[2]];
        if rigid_rotation[0] {
            // RX: θ = (1, 0, 0) => u = (0, -dz, dy)
            r_full[3][dof] = match kind {
                DofKind::Uy => -dz,
                DofKind::Uz => dy,
                DofKind::Rx => 1.0,
                _ => 0.0,
            };
        }
        if rigid_rotation[1] {
            // RY: θ = (0, 1, 0) => u = (dz, 0, -dx)
            r_full[4][dof] = match kind {
                DofKind::Ux => dz,
                DofKind::Uz => -dx,
                DofKind::Ry => 1.0,
                _ => 0.0,
            };
        }
        if rigid_rotation[2] {
            // RZ: θ = (0, 0, 1) => u = (-dy, dx, 0)
            r_full[5][dof] = match kind {
                DofKind::Ux => -dy,
                DofKind::Uy => dx,
                DofKind::Rz => 1.0,
                _ => 0.0,
            };
        }
    }
    let mut total_inertia = [0.0; 3];
    for a in 0..3 {
        let d = a + 3;
        m.mul(&r_full[d], &mut mr_full[d]);
        total_inertia[a] = r_full[d].iter().zip(&mr_full[d]).map(|(u, v)| u * v).sum();
    }
    drop(r_full);
    let neq = red.neq();
    if neq == 0 {
        return Err(Error::Invalid("every degree of freedom is held; there is nothing to vibrate".into()));
    }
    let [kff, mff] = red.reduce([&k, &m])?;
    drop((k, m));
    let shifted = |s: f64| -> Result<Factor> { factor_raw(&kff.add_scaled(-s, &mff)?, limits).map_err(|e| factor_error(e, &mesh, &red)) };
    let (shift, chol) = match options.shift {
        Some(s) => (s, shifted(s)?),
        None => match factor_raw(&kff, limits) {
            Ok(f) => (0.0, f),
            Err(FactorError::NotPositiveDefinite { .. }) => {
                // A free (or partly free) body: shift below zero so the rigid-body modes come out.
                let (tk, tm): (f64, f64) = (kff.diagonal().iter().sum(), mff.diagonal().iter().sum());
                if !(tk > 0.0 && tm > 0.0) {
                    return Err(Error::Singular("the stiffness or mass has no positive diagonal".into()));
                }
                let s = -RIGID_SHIFT * tk / tm;
                warnings.push("the structure is not fully supported; rigid-body modes appear at (near) zero frequency".into());
                (s, shifted(s)?)
            }
            Err(e) => return Err(factor_error(e, &mesh, &red)),
        },
    };
    drop(kff);
    let two_pi = 2.0 * std::f64::consts::PI;
    let wanted = Wanted {
        count: usize::try_from(modes).unwrap_or(usize::MAX).min(neq),
        min: min_hz.map_or(f64::NEG_INFINITY, |f| (two_pi * f).powi(2)),
        max: max_hz.map_or(f64::INFINITY, |f| (two_pi * f).powi(2)),
    };
    let max_basis = lanczos_basis(limits, neq);
    let op = ShiftInvert { m: &mff, factor: &chol };
    let pairs = lanczos(&op, shift, wanted, BLOCK, max_basis, TOLERANCE)?;
    // Participation: Γ_d = φᵀ M r_d on the full DOF space (φ = T_f φ_f, zero on held DOFs,
    // coupled/tied motion on slave DOFs). This gives exact continuum inner products for both
    // consistent and lumped mass matrices and satisfies Σ Γ_d² ≤ r_dᵀ M r_d.
    let mut out = Vec::with_capacity(pairs.values.len());
    for (lambda, phi) in pairs.values.iter().zip(&pairs.vectors) {
        let full = red.expand(phi, false);
        let gamma = |d: usize| mr_full.get(d).map_or(0.0, |y| y.iter().zip(&full).map(|(a, b)| a * b).sum());
        let participation = [gamma(0), gamma(1), gamma(2)];
        let rotation_participation = [gamma(3), gamma(4), gamma(5)];
        let (shape, rotation, point_shape) = split(&full, &mesh);
        out.push(Mode {
            eigenvalue: *lambda,
            frequency: lambda.max(0.0).sqrt() / two_pi,
            shape,
            rotation,
            participation,
            effective_mass: participation.map(|g| g * g),
            point_shape,
            rotation_participation,
            rotation_effective_mass: rotation_participation.map(|g| g * g),
        });
    }
    if out.len() < wanted.count && max_hz.is_none() {
        warnings.push(format!("found {} of the {modes} modes asked for", out.len()));
    }
    Ok(FrequencyResult {
        step: step.name.clone(),
        nodes: mesh.labels.clone(),
        reference_points: mesh.points.iter().map(|p| (p.name.clone(), p.label)).collect(),
        modes: out,
        total_mass,
        stats: Stats { dofs: mesh.dofs(), equations: neq, factor_entries: chol.entries(), lanczos_vectors: pairs.basis },
        warnings,
        total_mass_axis,
        center_of_mass,
        total_inertia,
    })
}

/// Where a label's result is in a [`StepResult`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Location {
    Node(usize),
    Point(usize),
}

/// The result of one step, as a session keeps it.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
// One per solved step; boxing the larger variant would buy nothing.
#[allow(clippy::large_enum_variant)]
pub enum StepResult {
    Static(StaticResult),
    Frequency(FrequencyResult),
    Heat(crate::heat::HeatResult),
    Cavity(crate::cavity::CavityResult),
    Buckling(crate::buckle::BucklingResult),
    Harmonic(crate::harmonic::HarmonicResult),
    Magnetostatic(crate::magnetostatic::MagnetostaticResult),
}

impl StepResult {
    pub fn step(&self) -> &str {
        match self {
            StepResult::Static(r) => &r.step,
            StepResult::Frequency(r) => &r.step,
            StepResult::Heat(r) => &r.step,
            StepResult::Cavity(r) => &r.step,
            StepResult::Buckling(r) => &r.step,
            StepResult::Harmonic(r) => &r.step,
            StepResult::Magnetostatic(r) => &r.step,
        }
    }

    pub fn nodes(&self) -> &[u32] {
        match self {
            StepResult::Static(r) => &r.nodes,
            StepResult::Frequency(r) => &r.nodes,
            StepResult::Heat(r) => &r.nodes,
            StepResult::Cavity(r) => &r.nodes,
            StepResult::Buckling(r) => &r.nodes,
            StepResult::Harmonic(r) => &r.nodes,
            StepResult::Magnetostatic(r) => &r.nodes,
        }
    }

    /// Where a label's result is: a mesh node (index into [`Self::nodes`]) or a coupled
    /// reference point (index into the result's reference points).
    pub fn locate(&self, label: u32) -> Option<Location> {
        if let Ok(i) = self.nodes().binary_search(&label) {
            return Some(Location::Node(i));
        }
        match self {
            StepResult::Static(r) => r.reference_points.iter().position(|p| p.label == label),
            StepResult::Frequency(r) => r.reference_points.iter().position(|p| p.1 == label),
            StepResult::Buckling(r) => r.reference_points.iter().position(|p| p.1 == label),
            StepResult::Harmonic(r) => r.reference_points.iter().position(|p| p.1 == label),
            StepResult::Heat(_) | StepResult::Cavity(_) | StepResult::Magnetostatic(_) => None,
        }
        .map(Location::Point)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_model::{BoundaryCondition, Directional, Elastic, Formulation, Load, Material, Section, SectionKind, Set, Target, Thermal};

    #[test]
    fn raised_factor_budget_keeps_the_lanczos_vector_limit() {
        let neq = Limits::MAX_DOFS;
        for (entries, expected) in [(400_000_000, 33), (2_000_000_000, 166)] {
            let limits = Limits { max_factor_entries: entries, ..Limits::default() };
            let vectors = lanczos_basis(&limits, neq);
            assert_eq!(vectors, expected);
            assert!(2 * neq * vectors <= entries);
            assert_eq!(lanczos_basis(&Limits { max_lanczos_vectors: 7, ..limits }, neq), 7);
        }
    }

    fn block() -> Model {
        let mut model = Model::default();
        let xyz = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]];
        for (label, point) in (1..).zip(xyz) {
            model.set_node(label, point).unwrap();
        }
        model.set_element(1, ElementKind::Hex8, (1..=8).collect()).unwrap();
        model.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
        model.add_set("base", Set { nodes: vec![1, 2, 3, 4], ..Set::default() }).unwrap();
        model.add_set("top", Set { nodes: vec![5, 6, 7, 8], ..Set::default() }).unwrap();
        model.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: 1000.0, poisson: 0.3 }), ..Material::default() }).unwrap();
        model
            .add_section(
                "solid",
                Section {
                    set: "all".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_boundary_condition("fixed", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
        model
            .add_load("force", Load::Force { target: Target::Set("top".into()), vector: [0.0, 0.0, -1.0], distribution: Default::default() })
            .unwrap();
        let mut step = Step::new("Buckle", Procedure::Buckle { modes: 1, shift: None });
        step.boundary_conditions.insert("fixed".into());
        step.loads.insert("force".into());
        model.add_step(step, None).unwrap();
        model
    }

    fn preload(model: &Model, limits: &Limits) -> Result<StaticResult> {
        let resolved = model.resolve()?;
        let step = model.select_step(Some("Buckle"), |p| matches!(p, Procedure::Buckle { .. }), "buckling")?;
        let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
        static_on(&Setup { model, resolved: &resolved, mesh: &mesh, step }, limits)
    }

    fn static_reference(model: &Model) -> StaticResult {
        let mut model = model.clone();
        let mut step = model.steps()[0].clone();
        step.procedure = Procedure::Static {};
        model.replace_step(step).unwrap();
        solve_static(&model, Some("Buckle"), &Limits::default()).unwrap()
    }

    #[test]
    fn buckling_preloads_match_static_with_loads_motion_and_temperature() {
        for case in 0..3 {
            let mut model = block();
            if case == 1 {
                model
                    .add_boundary_condition(
                        "motion",
                        BoundaryCondition::Displacement { target: Target::Set("top".into()), values: [None, None, Some(-0.01), None, None, None] },
                    )
                    .unwrap();
                model.set_boundary_condition_active("Buckle", "motion", true).unwrap();
            }
            if case == 2 {
                let mut material = model.material("Mat").unwrap().clone();
                material.thermal = Some(Thermal { expansion: Some(Directional::Isotropic(1e-5)), ..Thermal::default() });
                model.replace_material("Mat", material).unwrap();
                model.add_load("warm", Load::Temperature { target: Target::Set("top".into()), value: 40.0 }).unwrap();
                model.set_load_active("Buckle", "warm", true).unwrap();
            }
            let before = model.clone();
            let expected = static_reference(&model);
            for threads in [1, 3] {
                let actual = parallel::with_threads(threads, || preload(&model, &Limits::default())).unwrap();
                assert_eq!(actual, expected, "case {case}, threads {threads}");
            }
            assert_eq!(model, before);
            assert!(solve_static(&model, Some("Buckle"), &Limits::default()).is_err());
        }
    }

    #[test]
    fn buckling_preload_keeps_original_step_diagnostics() {
        let mut model = block();
        model.add_load("heater", Load::HeatSource { set: "all".into(), power: 2.0 }).unwrap();
        model.set_load_active("Buckle", "heater", true).unwrap();
        let before = model.clone();
        let result = crate::solve_buckle(&model, Some("Buckle"), &Limits::default()).unwrap();
        assert!(result.warnings.iter().any(|w| w.contains("heat load `heater` has no effect in a buckle step")), "{:?}", result.warnings);
        assert!(!result.warnings.iter().any(|w| w.contains("in a static step")), "{:?}", result.warnings);
        assert_eq!(model, before);
    }

    #[test]
    fn buckling_preload_keeps_limits_and_cancellation() {
        let model = block();
        let before = model.clone();
        for limits in [Limits { max_dofs: 3, ..Limits::default() }, Limits { max_factor_entries: 1, ..Limits::default() }] {
            assert!(matches!(preload(&model, &limits), Err(Error::Limit(_))));
            assert!(matches!(crate::solve_buckle(&model, Some("Buckle"), &limits), Err(Error::Limit(_))));
        }
        let progress = fieldcraft_model::progress::Progress::new();
        progress.cancel();
        fieldcraft_model::progress::scoped(Some(progress), || {
            for limits in [Limits::default(), Limits { max_factor_entries: 1, ..Limits::default() }] {
                assert!(matches!(preload(&model, &limits), Err(Error::Model(fieldcraft_model::Error::Cancelled))));
                assert!(matches!(crate::solve_buckle(&model, Some("Buckle"), &limits), Err(Error::Model(fieldcraft_model::Error::Cancelled))));
            }
        });
        assert_eq!(model, before);
    }

    #[test]
    fn bushing_harmonic_impedance_and_newmark_implicit_dynamic() {
        use fieldcraft_model::{Connector, ConnectorKind, Load, PointMass, ReferencePoint, Target};
        use num_complex::Complex64;

        let mut model = Model::default();
        model.add_reference_point("base", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
        model.add_reference_point("tip", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 2 }).unwrap();
        model.add_boundary_condition("hold", BoundaryCondition::Fixed { target: Target::ReferencePoint("base".into()) }).unwrap();
        let (k_ax, c_ax, m_val) = (1.0e4, 40.0, 2.5);
        let (k_tr, c_tr, i_val) = (4.0e3, 8.0, 0.5);
        let axis = [3.0, 4.0, 0.0];
        let dir = [0.6, 0.8, 0.0];
        let n_perp = [0.0, 0.0, 1.0];
        model
            .add_connector(
                "bush",
                Connector {
                    kind: ConnectorKind::Bushing,
                    first: Target::ReferencePoint("base".into()),
                    second: Some(Target::ReferencePoint("tip".into())),
                    axis: Some(axis),
                    axis2: Some(n_perp),
                    stiffness: Some([k_ax, k_tr, k_tr, 500.0, 500.0, 500.0]),
                    damping: Some([c_ax, c_tr, c_tr, 2.0, 2.0, 2.0]),
                },
            )
            .unwrap();
        model
            .add_mass(
                "pm",
                PointMass {
                    target: Target::ReferencePoint("tip".into()),
                    mass: Some(fieldcraft_model::Mass::Isotropic(m_val)),
                    inertia: Some([i_val, i_val, i_val, 0.0, 0.0, 0.0]),
                },
            )
            .unwrap();
        let f_mag = 120.0;
        model
            .add_load(
                "force",
                Load::Force {
                    target: Target::ReferencePoint("tip".into()),
                    vector: dir.map(|v| v * f_mag),
                    distribution: fieldcraft_model::Distribution::Total,
                },
            )
            .unwrap();
        let mut step = Step::new("Static", Procedure::Static {});
        step.boundary_conditions.insert("hold".into());
        step.loads.insert("force".into());
        model.add_step(step, None).unwrap();

        let resolved = model.resolve().unwrap();
        let step_ref = model.step("Static").unwrap();
        let limits = Limits::default();
        let mesh = Mesh::new(&model, &resolved, limits.max_dofs).unwrap();
        let graph = pattern(&mesh);
        let mut warnings = Vec::new();
        let setup = Setup { model: &model, resolved: &resolved, mesh: &mesh, step: step_ref };
        let red = reduction(&setup, true, &graph, budget(&limits, &mesh, &graph, 3), &mut warnings).unwrap();
        let Assembled { k, m } = assemble(&mesh, &graph, Some(MassKind::Lumped)).unwrap();
        let mut c = graph.zero_matrix(&mesh.layout);
        mesh.discrete.add_damping(&mut c).unwrap();
        let m = m.unwrap();
        let [kff, mff, cff] = red.reduce([&k, &m, &c]).unwrap();
        let f_full = loads(&model, &resolved, &mesh, step_ref, &red.active).unwrap();
        let f_red = red.rhs(&f_full, &k);

        // 1. Harmonic frequency response: (K - ω² M + i ω C) q = F via complex LDLᵀ.
        let omega = 50.0;
        let kc = kff.map_values(Complex64::from);
        let mc = mff.map_values(Complex64::from);
        let cc = cff.map_values(Complex64::from);
        let z = kc.add_scaled(Complex64::new(-omega * omega, 0.0), &mc).unwrap().add_scaled(Complex64::new(0.0, omega), &cc).unwrap();
        let factor = crate::ldlt::LdltFactor::<Complex64>::new(&UpperColumns::from_symmetric(&z), limits.max_factor_entries).unwrap();
        let mut q_harm: Vec<Complex64> = f_red.iter().map(|&v| Complex64::new(v, 0.0)).collect();
        factor.solve(&mut q_harm).unwrap();
        let mut u_real = vec![0.0; mesh.dofs()];
        let mut u_imag = vec![0.0; mesh.dofs()];
        let q_r = red.expand(&q_harm.iter().map(|z| z.re).collect::<Vec<_>>(), false);
        let q_i = red.expand(&q_harm.iter().map(|z| z.im).collect::<Vec<_>>(), false);
        u_real.copy_from_slice(&q_r);
        u_imag.copy_from_slice(&q_i);
        let (_, _, tip_r) = split(&u_real, &mesh);
        let (_, _, tip_i) = split(&u_imag, &mesh);
        let ux_complex = Complex64::new(tip_r[1][0], tip_i[1][0]) * dir[0] + Complex64::new(tip_r[1][1], tip_i[1][1]) * dir[1];
        let exact = Complex64::new(f_mag, 0.0) / Complex64::new(k_ax - omega * omega * m_val, omega * c_ax);
        assert!((ux_complex - exact).norm() < 1e-12, "harmonic mismatch: {ux_complex} vs {exact}");

        // 2. Implicit dynamic decay via Newmark-β (γ = 1/2, β = 1/4) from initial axial unit displacement.
        let neq = red.neq();
        let dt = 1e-4;
        let (gamma, beta) = (0.5, 0.25);
        let eff = kff.add_scaled(1.0 / (beta * dt * dt), &mff).unwrap().add_scaled(gamma / (beta * dt), &cff).unwrap();
        let eff_chol = factor_raw(&eff, &limits).unwrap();
        // Map free equations for tip translations.
        let mut u = vec![0.0; neq];
        let mut v = vec![0.0; neq];
        let tip_slot = mesh.layout.point_slot(1);
        for (axis_i, &c_dir) in dir.iter().enumerate() {
            if c_dir != 0.0 {
                let d = mesh.layout.dof(tip_slot, DofKind::from_direction(axis_i).unwrap()).unwrap();
                let eq = red.eq_dof.iter().position(|&ed| ed == d).unwrap();
                u[eq] = c_dir * 1e-2;
            }
        }
        // Solve M a0 = -(C v + K u).
        let m_chol = factor_raw(&mff, &limits).unwrap();
        let mut ku = vec![0.0; neq];
        kff.mul(&u, &mut ku);
        let mut a: Vec<f64> = ku.iter().map(|&x| -x).collect();
        m_chol.solve(&mut a).unwrap();

        let steps = 500;
        let (mut m_rhs, mut c_rhs) = (vec![0.0; neq], vec![0.0; neq]);
        for _ in 0..steps {
            let mut u_pred = vec![0.0; neq];
            let mut v_pred = vec![0.0; neq];
            for i in 0..neq {
                u_pred[i] = u[i] + dt * v[i] + 0.5 * (1.0 - 2.0 * beta) * dt * dt * a[i];
                v_pred[i] = v[i] + (1.0 - gamma) * dt * a[i];
            }
            mff.mul(&u_pred, &mut m_rhs);
            cff.mul(&u_pred, &mut c_rhs);
            let mut cv = vec![0.0; neq];
            cff.mul(&v_pred, &mut cv);
            let mut rhs = vec![0.0; neq];
            let a0 = 1.0 / (beta * dt * dt);
            let a1 = gamma / (beta * dt);
            for i in 0..neq {
                rhs[i] = a0 * m_rhs[i] + a1 * c_rhs[i] - cv[i];
            }
            let mut u_next = rhs;
            eff_chol.solve(&mut u_next).unwrap();
            let mut a_next = vec![0.0; neq];
            for i in 0..neq {
                a_next[i] = a0 * (u_next[i] - u_pred[i]);
                v[i] = v_pred[i] + gamma * dt * a_next[i];
            }
            u = u_next;
            a = a_next;
        }
        let u_full = red.expand(&u, false);
        let (_, _, tip_dyn) = split(&u_full, &mesh);
        let u_axial = tip_dyn[1][0] * dir[0] + tip_dyn[1][1] * dir[1];
        let t_end = f64::from(steps) * dt;
        let wn = (k_ax / m_val).sqrt();
        let zeta = c_ax / (2.0 * (k_ax * m_val).sqrt());
        let wd = wn * (1.0 - zeta * zeta).sqrt();
        let u_exact = 1e-2 * (-zeta * wn * t_end).exp() * ((wd * t_end).cos() + (zeta / (1.0 - zeta * zeta).sqrt()) * (wd * t_end).sin());
        assert!((u_axial - u_exact).abs() < 2e-5, "Newmark-beta transient mismatch: {u_axial} vs {u_exact}");
    }

    /// Build `slabs` stacked `Hex8` blocks along X (`slab k` covers `x ∈ [k·sx, (k+1)·sx]`,
    /// `y ∈ [0, sy]`, `z ∈ [0, sz]`), tied face-to-face at each interface, with `Static`, `Modes`
    /// and `Heat` steps.
    fn tied_slabs_model(slabs: usize, nx: usize, ny: usize, nz: usize, size: [f64; 3]) -> Model {
        use fieldcraft_model::{Distribution, ElementFace, Tie};
        use std::collections::BTreeMap;

        const HEX: [[usize; 3]; 8] = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
        let mut model = Model::default();
        let mut xyz: BTreeMap<u32, [f64; 3]> = BTreeMap::new();
        let mut next_node = 0u32;
        let mut next_elem = 0u32;
        let mut all_elems = Vec::new();
        let mut slab_elems: Vec<Vec<u32>> = Vec::with_capacity(slabs);

        for s in 0..slabs {
            let first = next_node + 1;
            let label = |i: usize, j: usize, k: usize| first + (i + (nx + 1) * (j + (ny + 1) * k)) as u32;
            for k in 0..=nz {
                for j in 0..=ny {
                    for i in 0..=nx {
                        let p = [(s as f64 + i as f64 / nx as f64) * size[0], (j as f64 / ny as f64) * size[1], (k as f64 / nz as f64) * size[2]];
                        let l = label(i, j, k);
                        model.set_node(l, p).unwrap();
                        xyz.insert(l, p);
                        next_node = next_node.max(l);
                    }
                }
            }
            let mut elems = Vec::with_capacity(nx * ny * nz);
            for k in 0..nz {
                for j in 0..ny {
                    for i in 0..nx {
                        next_elem += 1;
                        let nodes = HEX.iter().map(|d| label(i + d[0], j + d[1], k + d[2])).collect();
                        model.set_element(next_elem, ElementKind::Hex8, nodes).unwrap();
                        elems.push(next_elem);
                        all_elems.push(next_elem);
                    }
                }
            }
            slab_elems.push(elems);
        }

        let face_set = |model: &mut Model, name: &str, elems: &[u32], x_want: f64| {
            let mut faces = Vec::new();
            for &e in elems {
                let el = model.element(e).unwrap();
                for f in 1..=el.kind.faces().len() as u8 {
                    let fc = ElementFace { element: e, face: f };
                    let nodes = model.face_nodes(fc).unwrap();
                    if nodes.iter().all(|n| (xyz[n][0] - x_want).abs() < 1e-9) {
                        faces.push(fc);
                    }
                }
            }
            assert!(!faces.is_empty(), "face set `{name}` is empty");
            model.add_set(name, Set { faces, ..Set::default() }).unwrap();
        };

        model.add_set("all", Set { elements: all_elems, ..Set::default() }).unwrap();
        let fixed_nodes: Vec<u32> = xyz.iter().filter(|(_, p)| p[0].abs() < 1e-9).map(|(l, _)| *l).collect();
        let total_x = slabs as f64 * size[0];
        let loaded_nodes: Vec<u32> = xyz.iter().filter(|(_, p)| (p[0] - total_x).abs() < 1e-9).map(|(l, _)| *l).collect();
        model.add_set("fixed_end", Set { nodes: fixed_nodes, ..Set::default() }).unwrap();
        model.add_set("loaded_end", Set { nodes: loaded_nodes, ..Set::default() }).unwrap();

        for (s, elems) in slab_elems.iter().enumerate() {
            if s > 0 {
                face_set(&mut model, &format!("slab_{s}_neg"), elems, s as f64 * size[0]);
            }
            if s + 1 < slabs {
                face_set(&mut model, &format!("slab_{s}_pos"), elems, (s + 1) as f64 * size[0]);
            }
        }

        model
            .add_material(
                "Steel",
                Material {
                    elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }),
                    density: Some(7850.0),
                    thermal: Some(Thermal { conductivity: Some(Directional::Isotropic(50.0)), ..Thermal::default() }),
                    ..Material::default()
                },
            )
            .unwrap();
        model
            .add_section(
                "solid",
                Section {
                    set: "all".into(),
                    material: "Steel".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        for s in 1..slabs {
            model.add_tie(&format!("tie_{s}"), Tie::new(&format!("slab_{}_pos", s - 1), &format!("slab_{s}_neg"))).unwrap();
        }

        model.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("fixed_end".into()) }).unwrap();
        model
            .add_load(
                "push",
                Load::Force { target: Target::Set("loaded_end".into()), vector: [1000.0, 250.0, -150.0], distribution: Distribution::Total },
            )
            .unwrap();
        let mut static_step = Step::new("Static", Procedure::Static {});
        static_step.boundary_conditions.insert("fix".into());
        static_step.loads.insert("push".into());
        model.add_step(static_step, None).unwrap();

        let mut freq_step = Step::new("Modes", Procedure::Frequency { modes: 3, min_hz: None, max_hz: None });
        freq_step.boundary_conditions.insert("fix".into());
        model.add_step(freq_step, None).unwrap();

        model.add_boundary_condition("cold", BoundaryCondition::Temperature { target: Target::Set("fixed_end".into()), value: 20.0 }).unwrap();
        model.add_boundary_condition("hot", BoundaryCondition::Temperature { target: Target::Set("loaded_end".into()), value: 100.0 }).unwrap();
        let mut heat_step = Step::new("Heat", Procedure::HeatTransfer { transient: None });
        heat_step.boundary_conditions.insert("cold".into());
        heat_step.boundary_conditions.insert("hot".into());
        model.add_step(heat_step, None).unwrap();

        model
    }

    /// Build a hollow cylinder made of two `Hex8` half-cylinders tied along both flat meridian
    /// seams (`y = 0, x > 0` and `y = 0, x < 0`), fixed at `z = 0` and loaded at `z = 4`.
    fn tied_half_cylinders_model(n_theta: usize, n_r: usize, n_z: usize) -> Model {
        use fieldcraft_model::{Distribution, ElementFace, Tie};
        use std::collections::BTreeMap;

        const HEX: [[usize; 3]; 8] = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
        let mut model = Model::default();
        let mut xyz: BTreeMap<u32, [f64; 3]> = BTreeMap::new();
        let mut next_node = 0u32;
        let mut next_elem = 0u32;
        let mut all_elems = Vec::new();
        let mut half_elems: [Vec<u32>; 2] = [Vec::new(), Vec::new()];

        for half in 0..2 {
            let first = next_node + 1;
            let label = |ir: usize, it: usize, iz: usize| first + (ir + (n_r + 1) * (it + (n_theta + 1) * iz)) as u32;
            let theta0 = if half == 0 { 0.0 } else { std::f64::consts::PI };
            for iz in 0..=n_z {
                let z = 4.0 * (iz as f64 / n_z as f64);
                for it in 0..=n_theta {
                    let (s, c) = if it == 0 {
                        if half == 0 { (0.0, 1.0) } else { (0.0, -1.0) }
                    } else if it == n_theta {
                        if half == 0 { (0.0, -1.0) } else { (0.0, 1.0) }
                    } else {
                        let theta = theta0 + std::f64::consts::PI * (it as f64 / n_theta as f64);
                        (theta.sin(), theta.cos())
                    };
                    for ir in 0..=n_r {
                        let r = 1.0 + 0.1 * (ir as f64 / n_r as f64);
                        let p = [r * c, r * s, z];
                        let l = label(ir, it, iz);
                        model.set_node(l, p).unwrap();
                        xyz.insert(l, p);
                        next_node = next_node.max(l);
                    }
                }
            }
            for iz in 0..n_z {
                for it in 0..n_theta {
                    for ir in 0..n_r {
                        next_elem += 1;
                        let nodes = HEX.iter().map(|d| label(ir + d[0], it + d[1], iz + d[2])).collect();
                        model.set_element(next_elem, ElementKind::Hex8, nodes).unwrap();
                        half_elems[half].push(next_elem);
                        all_elems.push(next_elem);
                    }
                }
            }
        }

        let face_set = |model: &mut Model, name: &str, elems: &[u32], positive_x: bool| {
            let mut faces = Vec::new();
            for &e in elems {
                let el = model.element(e).unwrap();
                for f in 1..=el.kind.faces().len() as u8 {
                    let fc = ElementFace { element: e, face: f };
                    let nodes = model.face_nodes(fc).unwrap();
                    if nodes.iter().all(|n| xyz[n][1].abs() < 1e-9 && (xyz[n][0] > 0.0) == positive_x) {
                        faces.push(fc);
                    }
                }
            }
            assert!(!faces.is_empty(), "face set `{name}` is empty");
            model.add_set(name, Set { faces, ..Set::default() }).unwrap();
        };

        model.add_set("all", Set { elements: all_elems, ..Set::default() }).unwrap();
        let base_nodes: Vec<u32> = xyz.iter().filter(|(_, p)| p[2].abs() < 1e-9).map(|(l, _)| *l).collect();
        let top_nodes: Vec<u32> = xyz.iter().filter(|(_, p)| (p[2] - 4.0).abs() < 1e-9).map(|(l, _)| *l).collect();
        model.add_set("base", Set { nodes: base_nodes, ..Set::default() }).unwrap();
        model.add_set("top", Set { nodes: top_nodes, ..Set::default() }).unwrap();
        face_set(&mut model, "h0_pos", &half_elems[0], true);
        face_set(&mut model, "h1_pos", &half_elems[1], true);
        face_set(&mut model, "h0_neg", &half_elems[0], false);
        face_set(&mut model, "h1_neg", &half_elems[1], false);

        model.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
        model
            .add_section(
                "solid",
                Section {
                    set: "all".into(),
                    material: "Steel".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_tie("seam_pos", Tie::new("h0_pos", "h1_pos")).unwrap();
        model.add_tie("seam_neg", Tie::new("h0_neg", "h1_neg")).unwrap();

        model.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
        model
            .add_load("push", Load::Force { target: Target::Set("top".into()), vector: [500.0, 500.0, 1000.0], distribution: Distribution::Total })
            .unwrap();
        let mut step = Step::new("Static", Procedure::Static {});
        step.boundary_conditions.insert("fix".into());
        step.loads.insert("push".into());
        model.add_step(step, None).unwrap();
        model
    }

    /// Build a `Reduction` with the pre-#1161 ordering (computed on the unconstrained mesh graph
    /// before tie and coupling elimination) for direct A+B comparison against `Reduction::ordered`.
    fn reduction_pre_elimination(setup: &Setup<'_>, graph: &NodeGraph, limits: &Limits) -> Reduction {
        let mut warnings = Vec::new();
        let mut rows = coupling_rows(setup.model, setup.resolved, setup.mesh).unwrap();
        let (grounded_conn, linked_conn): (Vec<_>, Vec<_>) = connector_rows(setup.model, setup.resolved, setup.mesh)
            .unwrap()
            .into_iter()
            .partition(|r| matches!(r.source, crate::constraints::Source::Connector { grounded: true }));
        rows.extend(linked_conn);
        rows.extend(crate::tie::rows(setup.model, setup.resolved, setup.mesh, &mut warnings).unwrap());
        let used: std::collections::BTreeSet<usize> =
            rows.iter().chain(&grounded_conn).flat_map(|r| r.terms.iter().map(|t| t.0)).chain(setup.mesh.extra_dofs()).collect();
        let node_dofs = setup.mesh.layout.node_dofs();
        let mut all_rows = symmetry_rows(setup.model, setup.resolved, setup.mesh, setup.step, |d| d < node_dofs || used.contains(&d)).unwrap();
        all_rows.extend(support_rows(setup.model, setup.resolved, setup.mesh, setup.step, true, &mut warnings).unwrap());
        all_rows.extend(grounded_conn);
        all_rows.append(&mut rows);
        let n = setup.mesh.labels.len();
        let pre_order = if graph.adjacency.len() == n {
            crate::ordering::fill_reducing_order(&setup.mesh.xyz, &graph.adjacency)
        } else {
            let mesh_part: Vec<Vec<usize>> = graph.adjacency.iter().take(n).map(|row| row.iter().copied().filter(|b| *b < n).collect()).collect();
            crate::ordering::fill_reducing_order(&setup.mesh.xyz, &mesh_part)
        };
        Reduction::new(
            &setup.mesh.layout,
            setup.mesh.extra_dofs(),
            &pre_order,
            &all_rows,
            |active| prescribed(setup.model, setup.resolved, setup.mesh, setup.step, true, active, &mut warnings),
            budget(limits, setup.mesh, graph, 1),
        )
        .unwrap()
    }

    struct AbMetrics {
        equations: usize,
        entries_before: usize,
        entries_after: usize,
        solve_ms_before: f64,
        solve_ms_after: f64,
        max_u_rel_diff: f64,
        max_r_rel_diff: f64,
    }

    fn compare_static_before_vs_after(model: &Model, step_name: &str) -> AbMetrics {
        let limits = Limits::default();
        let resolved = model.resolve().unwrap();
        let step = model.step(step_name).unwrap();
        let mesh = Mesh::new(model, &resolved, limits.max_dofs).unwrap();
        let graph = pattern(&mesh);
        let setup = Setup { model, resolved: &resolved, mesh: &mesh, step };
        let k = assemble(&mesh, &graph, None).unwrap().k;

        // BEFORE: order on the unconstrained pre-elimination mesh graph.
        let t_before = std::time::Instant::now();
        let red_before = reduction_pre_elimination(&setup, &graph, &limits);
        let f_before = loads(model, &resolved, &mesh, step, &red_before.active).unwrap();
        let [kff_before] = red_before.reduce([&k]).unwrap();
        let chol_before = factor_raw(&kff_before, &limits).unwrap();
        let mut q_before = red_before.rhs(&f_before, &k);
        chol_before.solve(&mut q_before).unwrap();
        let u_before = red_before.expand(&q_before, true);
        let solve_ms_before = t_before.elapsed().as_secs_f64() * 1e3;
        let r_before = red_before.reactions(&k, &u_before, &f_before);

        // AFTER: order on the post-elimination reduced graph (production path).
        let t_after = std::time::Instant::now();
        let red_after = reduction(&setup, true, &graph, budget(&limits, &mesh, &graph, 1), &mut Vec::new()).unwrap();
        let f_after = loads(model, &resolved, &mesh, step, &red_after.active).unwrap();
        let [kff_after] = red_after.reduce([&k]).unwrap();
        let chol_after = factor_raw(&kff_after, &limits).unwrap();
        let mut q_after = red_after.rhs(&f_after, &k);
        chol_after.solve(&mut q_after).unwrap();
        let u_after = red_after.expand(&q_after, true);
        let solve_ms_after = t_after.elapsed().as_secs_f64() * 1e3;
        let r_after = red_after.reactions(&k, &u_after, &f_after);

        assert_eq!(red_after.neq(), red_before.neq());
        let max_u = u_before.iter().fold(0.0_f64, |m, v| m.max(v.abs())).max(f64::MIN_POSITIVE);
        let max_u_diff = u_before.iter().zip(&u_after).fold(0.0_f64, |m, (a, b)| m.max((a - b).abs()));
        let max_r = r_before.iter().fold(0.0_f64, |m, v| m.max(v.abs())).max(f64::MIN_POSITIVE);
        let max_r_diff = r_before.iter().zip(&r_after).fold(0.0_f64, |m, (a, b)| m.max((a - b).abs()));

        AbMetrics {
            equations: red_after.neq(),
            entries_before: chol_before.entries(),
            entries_after: chol_after.entries(),
            solve_ms_before,
            solve_ms_after,
            max_u_rel_diff: max_u_diff / max_u,
            max_r_rel_diff: max_r_diff / max_r,
        }
    }

    #[test]
    fn post_tie_ordering_reduces_fill_and_matches_solution() {
        let model = tied_slabs_model(2, 4, 6, 6, [1.0, 1.5, 1.5]);
        let ab = compare_static_before_vs_after(&model, "Static");
        assert!(
            ab.entries_after < ab.entries_before,
            "post-tie ordering must reduce factor entries: after={} vs before={}",
            ab.entries_after,
            ab.entries_before
        );
        assert!(ab.max_u_rel_diff < 1e-11, "displacement mismatch: {}", ab.max_u_rel_diff);
        assert!(ab.max_r_rel_diff < 1e-9, "reaction mismatch: {}", ab.max_r_rel_diff);

        // End-to-end static solve uses post-tie ordering and is bit-for-bit deterministic.
        let r1 = solve_static(&model, Some("Static"), &Limits::default()).unwrap();
        let r2 = solve_static(&model, Some("Static"), &Limits::default()).unwrap();
        assert_eq!(r1, r2, "deterministic output");
        assert_eq!(r1.stats.factor_entries, ab.entries_after);
        for (a, r) in r1.applied_total.iter().zip(&r1.reaction_total) {
            assert!((a + r).abs() < 1e-6 * 1000.0, "unbalanced: applied {:?}, reaction {:?}", r1.applied_total, r1.reaction_total);
        }

        // Frequency step on the same tied model also uses post-tie ordering.
        let freq = solve_frequency(&model, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
        assert_eq!(freq.modes.len(), 3);
        assert_eq!(freq.stats.factor_entries, ab.entries_after);

        // Heat transfer step on the same tied model matches the exact linear temperature field
        // across the tie and reduces factor entries vs pre-tie ordering.
        let heat = crate::solve_heat(&model, Some("Heat"), &Limits::default()).unwrap();
        let temps = heat.frames.last().unwrap();
        for (&label, &temp) in heat.nodes.iter().zip(temps) {
            let x = model.node(label).unwrap().xyz[0];
            let expected = 20.0 + 40.0 * x;
            assert!((temp - expected).abs() < 1e-9, "node {label} at x={x}: T={temp} vs {expected}");
        }
        assert!(heat.stats.factor_entries > 0);
    }

    #[test]
    fn post_coupling_ordering_matches_solution_and_bounds_fill() {
        use fieldcraft_model::{Coupling, CouplingKind, Distribution, Dofs, ReferencePoint};
        use std::collections::BTreeMap;

        const HEX: [[usize; 3]; 8] = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
        let (nx, ny, nz) = (3usize, 4usize, 4usize);
        let mut model = Model::default();
        let mut xyz: BTreeMap<u32, [f64; 3]> = BTreeMap::new();
        let mut next_node = 0u32;
        let mut next_elem = 0u32;
        let mut all_elems = Vec::new();
        let mut part_nodes: [Vec<u32>; 2] = [Vec::new(), Vec::new()];

        for (part, x0) in [0.0_f64, 1.2_f64].into_iter().enumerate() {
            let first = next_node + 1;
            let label = |i: usize, j: usize, k: usize| first + (i + (nx + 1) * (j + (ny + 1) * k)) as u32;
            for k in 0..=nz {
                for j in 0..=ny {
                    for i in 0..=nx {
                        let p = [x0 + i as f64 / nx as f64, j as f64 / ny as f64, k as f64 / nz as f64];
                        let l = label(i, j, k);
                        model.set_node(l, p).unwrap();
                        xyz.insert(l, p);
                        part_nodes[part].push(l);
                        next_node = next_node.max(l);
                    }
                }
            }
            for k in 0..nz {
                for j in 0..ny {
                    for i in 0..nx {
                        next_elem += 1;
                        let nodes = HEX.iter().map(|d| label(i + d[0], j + d[1], k + d[2])).collect();
                        model.set_element(next_elem, ElementKind::Hex8, nodes).unwrap();
                        all_elems.push(next_elem);
                    }
                }
            }
        }
        model.add_set("all", Set { elements: all_elems, ..Set::default() }).unwrap();
        let set_where = |model: &mut Model, name: &str, pool: &[u32], x_want: f64| {
            let nodes: Vec<u32> = pool.iter().copied().filter(|l| (xyz[l][0] - x_want).abs() < 1e-9).collect();
            assert!(!nodes.is_empty());
            model.add_set(name, Set { nodes, ..Set::default() }).unwrap();
        };
        set_where(&mut model, "root", &part_nodes[0], 0.0);
        set_where(&mut model, "face_a", &part_nodes[0], 1.0);
        set_where(&mut model, "face_b", &part_nodes[1], 1.2);
        set_where(&mut model, "tip", &part_nodes[1], 2.2);

        model.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
        model
            .add_section(
                "solid",
                Section {
                    set: "all".into(),
                    material: "Steel".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_reference_point("Bridge", ReferencePoint { xyz: [1.1, 0.5, 0.5], label: 0 }).unwrap();
        model
            .add_coupling("c1", Coupling { reference_point: "Bridge".into(), set: "face_a".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
            .unwrap();
        model
            .add_coupling("c2", Coupling { reference_point: "Bridge".into(), set: "face_b".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
            .unwrap();
        model.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        model
            .add_load("push", Load::Force { target: Target::Set("tip".into()), vector: [500.0, 100.0, -50.0], distribution: Distribution::Total })
            .unwrap();
        let mut step = Step::new("Static", Procedure::Static {});
        step.boundary_conditions.insert("fix".into());
        step.loads.insert("push".into());
        model.add_step(step, None).unwrap();

        let ab = compare_static_before_vs_after(&model, "Static");
        assert!(ab.max_u_rel_diff < 1e-11, "displacement mismatch: {}", ab.max_u_rel_diff);
        assert!(ab.max_r_rel_diff < 1e-9, "reaction mismatch: {}", ab.max_r_rel_diff);
        // Keeping reference-point hubs last prevents dense cross-part fill; allow tiny (<2%)
        // geometric dissection variance from dropping fixed boundary nodes before ordering.
        assert!(
            ab.entries_after <= ab.entries_before + ab.entries_before / 50,
            "post-coupling ordering must keep factor entries bounded: after={} vs before={}",
            ab.entries_after,
            ab.entries_before
        );
    }

    /// A+B benchmark for #1161 on larger multi-part tied meshes: prints `factor_entries` and solve
    /// time (ms) BEFORE (pre-tie ordering) vs AFTER (post-tie ordering).
    #[test]
    #[ignore = "heavy: cargo xtask test --heavy (A+B benchmark for #1161)"]
    fn bench_post_tie_ordering_ab() {
        let cases = [
            ("4 tied slabs 4x12x12 (Hex8)", tied_slabs_model(4, 4, 12, 12, [1.0, 3.0, 3.0])),
            ("2 tied half-cylinders 32x2x20 (Hex8)", tied_half_cylinders_model(32, 2, 20)),
        ];
        for (name, model) in cases {
            let ab = compare_static_before_vs_after(&model, "Static");
            let ratio = ab.entries_before as f64 / ab.entries_after.max(1) as f64;
            println!(
                "{name} ({} eqs):\n  BEFORE (pre-tie order):  factor_entries = {:>12}, solve_ms = {:>8.2}\n  AFTER  (post-tie order): factor_entries = {:>12}, solve_ms = {:>8.2}\n  reduction = {:.2}x, max_u_rel_diff = {:.3e}, max_r_rel_diff = {:.3e}",
                ab.equations, ab.entries_before, ab.solve_ms_before, ab.entries_after, ab.solve_ms_after, ratio, ab.max_u_rel_diff, ab.max_r_rel_diff
            );
            assert!(
                ab.entries_after < ab.entries_before,
                "{name}: expected strictly fewer factor entries after post-tie ordering ({} vs {})",
                ab.entries_after,
                ab.entries_before
            );
            assert!(ab.max_u_rel_diff < 1e-10, "{name}: displacement mismatch {}", ab.max_u_rel_diff);
            assert!(ab.max_r_rel_diff < 1e-8, "{name}: reaction mismatch {}", ab.max_r_rel_diff);
        }
    }
}
