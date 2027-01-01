//! Linear static and frequency analysis of a model's step, and their results.
//!
//! A static solve also says how much too stiff its first-order elements make the model, by the
//! principle of minimum potential energy (K.-J. Bathe, *Finite Element Procedures*, 2nd ed., 2014,
//! §4.3.2 and §4.3.4: a formulation with more freedom has the lower energy). Let U = ½ uᵀ K u be
//! the strain energy of the solution and U − R that of the same displacement with the additional
//! freedom. The bound needs either supports that do not move or no loads:
//! - loads f, every prescribed value zero: at the trial displacement s u the potential energy is
//!   s² (U − R) − 2 s U, least at s = U / (U − R), so the loads do at least U / (U − R) times
//!   the work;
//! - prescribed motion, no loads: u is itself a trial displacement, so the reactions do at most
//!   (U − R) / U of the work.
//!
//! With both at once only the sign is known. The additional freedom is that of incompatible modes: in solids and
//! 2D elements those the user can turn on, in quad4 shells the same four in the plane of the membrane.
//!
//! The lowest natural mode φ that is not rigid bounds its own frequency the same way: by Rayleigh's
//! principle (Bathe, §2.6) the additional freedom gives at most ω² (U − R) / U, U and R now those
//! of φ, as the rigid motions take part in neither.
//!
//! So does the lowest buckling shape φ its load factor λ = φᵀ K φ / φᵀ (−K_σ) φ (Bathe, §6.8.2), the
//! least such quotient: at the same preload stress the additional freedom gives at most λ (U − R) / U.

use fieldcraft_fem::ElementType;
use fieldcraft_fem::beam::BeamForces;
use fieldcraft_fem::dense::Matrix;
use fieldcraft_fem::element::{Extrapolation, Formulation, extrapolation};
use fieldcraft_fem::frame::sub;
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
use crate::cyclic::Sector;
use crate::eigen::{Operator, Wanted, lanczos};
use crate::ldlt::{Kind, Symmetric};
use crate::mass::{drilling_products, model_mass, rotated};
use crate::sparse::{Csr, ElementMatrix, NodeGraph, Scatter};
use crate::system::{
    Elem, InitialState, Mesh, StructuralKernel, add_thermal_loads, inelastic_warnings, kind_block, kind_spread, loads, pipe_pressures, prescribed,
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
    /// The equivalent plastic strain at the end of a nonlinear static step, extrapolated from the
    /// integration points of each plastic element ([`ElementStress::plastic_strain`]) and
    /// averaged at the nodes over the plastic elements, per node; empty when no element is
    /// plastic.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub plastic_strain: Vec<f64>,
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
    /// Mass of the model. This, its centre and its inertia are [`crate::model_mass`]'s.
    pub total_mass: f64,
    pub stats: Stats,
    pub warnings: Vec<String>,
    /// Total translational mass along each axis (`r_dᵀ M r_d`, for X, Y, Z).
    pub total_mass_axis: [f64; 3],
    /// Centre of mass.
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
    let mut scatter = Scatter::new(layout.slots());
    // Element matrices are computed in parallel, a round at a time, and scattered by fixed
    // layout-slot ownership in label order (every entry receives the exact sums of a sequential
    // loop, and errors are reported in element order).
    for round in parallel::blocks(mesh.elements.len(), ROUND) {
        let elements = mesh.elements.get(round).unwrap_or_default();
        let computed: Vec<_> = parallel::map_grained(elements.len(), GRAIN, |i| -> Result<_> {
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
        })
        .into_iter()
        .collect::<Result<_>>()?;
        let has_ref = elements.iter().any(|e| e.reference.is_some());
        let ref_dofs: Vec<Option<Vec<usize>>> = if has_ref {
            elements.iter().zip(&computed).map(|(e, (kinds, _, _))| e.reference.map(|_| e.dofs(layout, *kinds)).transpose()).collect::<Result<_>>()?
        } else {
            Vec::new()
        };
        let k_entries: Vec<ElementMatrix<'_>> = if has_ref {
            elements
                .iter()
                .zip(&computed)
                .zip(&ref_dofs)
                .map(|((e, (kinds, stiffness, _)), dofs)| match dofs {
                    Some(dofs) => ElementMatrix::Dofs { dofs, data: stiffness },
                    None => ElementMatrix::Block { nodes: &e.nodes, kinds: *kinds, data: stiffness },
                })
                .collect()
        } else {
            elements
                .iter()
                .zip(&computed)
                .map(|(e, (kinds, stiffness, _))| ElementMatrix::Block { nodes: &e.nodes, kinds: *kinds, data: stiffness })
                .collect()
        };
        scatter.add(&mut k, layout, &k_entries)?;
        if let (Some(mm), Some(kind)) = (m.as_mut(), mass) {
            let m_entries: Vec<ElementMatrix<'_>> = elements
                .iter()
                .zip(&computed)
                .filter_map(|(e, (kinds, _, element_mass))| {
                    let data = element_mass.as_deref()?;
                    Some(match kind {
                        MassKind::Consistent => ElementMatrix::Scalar { nodes: &e.nodes, kinds: *kinds, data },
                        MassKind::Lumped => ElementMatrix::Diagonal { nodes: &e.nodes, kinds: *kinds, data },
                    })
                })
                .collect();
            scatter.add(mm, layout, &m_entries)?;
        }
    }
    let kinds = mesh.translation_kinds();
    for round in parallel::blocks(mesh.trusses.len(), ROUND) {
        let trusses = mesh.trusses.get(round).unwrap_or_default();
        let computed: Vec<_> = parallel::map_grained(trusses.len(), GRAIN, |i| -> Result<_> {
            let Some(t) = trusses.get(i) else { return Err(Error::Internal("element index".into())) };
            let truss = t.truss()?;
            let at = |err| Error::element(t.label, err);
            let stiffness = translation_block(&truss.stiffness(t.young, t.area).map_err(at)?.data, t.nodes.len(), kinds);
            let element_mass = match mass {
                None => None,
                Some(kind) => {
                    let rho = t.density.ok_or_else(|| Error::Invalid(format!("element {} has no density", t.label)))?;
                    Some(match kind {
                        MassKind::Consistent => truss.mass(rho, t.area).map_err(at)?.data,
                        MassKind::Lumped => truss.lumped_mass(rho, t.area).map_err(at)?,
                    })
                }
            };
            Ok((stiffness, element_mass))
        })
        .into_iter()
        .collect::<Result<_>>()?;
        let k_entries: Vec<ElementMatrix<'_>> =
            trusses.iter().zip(&computed).map(|(t, (stiffness, _))| ElementMatrix::Block { nodes: &t.nodes, kinds, data: stiffness }).collect();
        scatter.add(&mut k, layout, &k_entries)?;
        if let (Some(mm), Some(kind)) = (m.as_mut(), mass) {
            let m_entries: Vec<ElementMatrix<'_>> = trusses
                .iter()
                .zip(&computed)
                .filter_map(|(t, (_, element_mass))| {
                    let data = element_mass.as_deref()?;
                    Some(match kind {
                        MassKind::Consistent => ElementMatrix::Scalar { nodes: &t.nodes, kinds, data },
                        MassKind::Lumped => ElementMatrix::Diagonal { nodes: &t.nodes, kinds, data },
                    })
                })
                .collect();
            scatter.add(mm, layout, &m_entries)?;
        }
    }
    // Beams and shells as the solids: their matrices in parallel, a round at a time, scattered in
    // label order, so the sums and the first error are those of a sequential loop. In a 2D model a
    // beam keeps its in-plane block (Ux, Uy, Rz).
    let structural = mesh.structural_kinds();
    for round in parallel::blocks(mesh.structural.len(), ROUND) {
        let elements = mesh.structural.get(round).unwrap_or_default();
        let computed: Vec<_> = parallel::map_grained(elements.len(), GRAIN, |i| -> Result<_> {
            let Some(s) = elements.get(i) else { return Err(Error::Internal("element index".into())) };
            let kernel = s.kernel()?;
            let at = |err| Error::element(s.label, err);
            let stiffness = kind_block(&kernel.stiffness().map_err(at)?.data, s.nodes.len(), DofSet::STRUCTURAL, structural);
            let element_mass = match mass {
                Some(kind) => {
                    let rho = s.density.ok_or_else(|| Error::Invalid(format!("element {} has no density", s.label)))?;
                    Some(kind_block(&kernel.mass(rho, kind).map_err(at)?.data, s.nodes.len(), DofSet::STRUCTURAL, structural))
                }
                None => None,
            };
            Ok((stiffness, element_mass))
        })
        .into_iter()
        .collect::<Result<_>>()?;
        let k_entries: Vec<ElementMatrix<'_>> = elements
            .iter()
            .zip(&computed)
            .map(|(s, (stiffness, _))| ElementMatrix::Block { nodes: &s.nodes, kinds: structural, data: stiffness })
            .collect();
        scatter.add(&mut k, layout, &k_entries)?;
        if let Some(mm) = m.as_mut() {
            let m_entries: Vec<ElementMatrix<'_>> = elements
                .iter()
                .zip(&computed)
                .filter_map(|(s, (_, element_mass))| {
                    let data = element_mass.as_deref()?;
                    Some(ElementMatrix::Block { nodes: &s.nodes, kinds: structural, data })
                })
                .collect();
            scatter.add(mm, layout, &m_entries)?;
        }
    }
    mesh.discrete.add_stiffness(&mut k)?;
    if let Some(mm) = m.as_mut() {
        mesh.discrete.add_mass(mm)?;
    }
    Ok(Assembled { k, m })
}

/// The share of deflection lost to parasitic shear and volume strain that is worth a warning: the
/// 5 % commonly aimed at in the energy norm (O. C. Zienkiewicz, J. Z. Zhu, *A simple error
/// estimator and adaptive procedure for practical engineering analysis*, Int. J. Numer. Methods
/// Eng. 24:337–357, 1987). Taking the same number for a deflection, a frequency or a load factor, which are not in
/// that norm, is a choice of when it is worth a line.
const TOO_STIFF: f64 = 0.05;

/// What drives a static step, which decides what a bound on its energy says (see the module
/// documentation).
#[derive(Debug, Clone, Copy)]
enum Driven {
    Loads,
    Motion,
    Both,
}

impl Driven {
    fn of(moved: bool, loaded: bool) -> Driven {
        match (moved, loaded) {
            (true, true) => Driven::Both,
            (true, false) => Driven::Motion,
            (false, _) => Driven::Loads,
        }
    }

    /// What `better` elements would change, for the lost share R / (U − R).
    fn consequence(self, better: &str, extra: f64) -> String {
        let percent = 100.0 * extra;
        match self {
            Driven::Loads => {
                format!("with {better} the same mesh would deflect at least {percent:.0} % more, on average over the loads by their size")
            }
            Driven::Motion => {
                format!("the reactions are at least {percent:.0} % larger than with {better} on the same mesh, on average over what is moved")
            }
            Driven::Both => format!("with {better} the same mesh would give way more"),
        }
    }
}

/// uᵀ K u, unless it is only round-off: a part moved as a whole has none, but its sum of terms k u² leaves
/// some 10⁻¹⁶ of them. A bar in bending keeps far more.
pub(crate) fn strain_work(k: &Csr, u: &[f64]) -> Option<f64> {
    /// Fifty times the relative precision of a number.
    const ROUND_OFF: f64 = 1e-14;
    let mut ku = vec![0.0; u.len()];
    k.mul(u, &mut ku);
    let work: f64 = u.iter().zip(&ku).map(|(a, b)| a * b).sum();
    let terms: f64 = u.iter().zip(k.diagonal()).map(|(u, k)| k.abs() * u * u).sum();
    (work > ROUND_OFF * terms).then_some(work)
}

/// The first-order elements that parasitic shear makes too stiff, each with what would free them.
#[derive(Debug, Clone, Copy)]
enum Suspects {
    /// Fully integrated hex8 and quad4, which have incompatible modes.
    Solids,
    /// quad4 shells, whose membrane has none: nothing to turn on.
    Shells,
}

impl Suspects {
    const ALL: [Suspects; 2] = [Suspects::Solids, Suspects::Shells];

    /// How the warning begins, for whoever says it of a later analysis on the same step.
    fn opening(self) -> &'static str {
        match self {
            Suspects::Solids => "the first-order elements (hex8 or quad4) with full integration",
            Suspects::Shells => "the quad4 shell elements",
        }
    }

    fn better(self) -> &'static str {
        match self {
            Suspects::Solids => "incompatible modes",
            Suspects::Shells => "shells free to bend in their own plane",
        }
    }

    fn warning(self, consequence: &str) -> String {
        match self {
            Suspects::Solids => format!(
                "{} make the model too stiff, mostly where it bends or the material is nearly incompressible: {consequence}. Turn on incompatible modes in the section's formulation, or mesh with second-order elements; for rubber and the like turn on hybrid",
                self.opening()
            ),
            Suspects::Shells => format!(
                "{} make the model too stiff where they bend in their own plane, as the wall of a pipe or the web of a beam does: {consequence}. Use more and squarer ones there: about as long as they are wide, and several across what bends",
                self.opening()
            ),
        }
    }

    /// 2 R: twice the energy they would give up at `u`.
    fn released(self, mesh: &Mesh, u: &[f64]) -> Result<f64> {
        match self {
            Suspects::Solids => released_energy(mesh, u),
            Suspects::Shells => released_by_shells(mesh, u),
        }
    }
}

/// The warnings about first-order elements that make the model too stiff in bending or near incompressibility:
/// the bound of the module documentation with the incompatible modes as the additional freedom, whose energy at
/// u is lower by R = ½ Σ uᵀ Kᵤₐ Kₐₐ⁻¹ Kₐᵤ u, for each kind of suspect by itself.
fn parasitic_stiffness(mesh: &Mesh, k: &Csr, u: &[f64], driven: Driven) -> Result<Vec<String>> {
    let Some(energy) = strain_work(k, u) else { return Ok(Vec::new()) };
    let mut said = Vec::new();
    for suspects in Suspects::ALL {
        let released = suspects.released(mesh, u)?;
        let extra = released / (energy - released);
        if released < energy && extra > TOO_STIFF {
            said.push(suspects.warning(&driven.consequence(suspects.better(), extra)));
        }
    }
    Ok(said)
}

/// The same warnings of a frequency step, from its lowest mode that is not rigid: `omega2` is its
/// eigenvalue and `phi` its shape, normalised to φᵀ M φ = 1.
fn parasitic_frequency(mesh: &Mesh, mode: usize, omega2: f64, phi: &[f64]) -> Result<Vec<String>> {
    let mut said = Vec::new();
    for suspects in Suspects::ALL {
        let released = suspects.released(mesh, phi)?;
        let extra = (omega2 / (omega2 - released)).sqrt() - 1.0;
        if released < omega2 && extra > TOO_STIFF {
            said.push(suspects.warning(&format!(
                "the frequency of mode {mode} is at least {:.0} % higher than with {} on the same mesh, and those of other modes that bend these elements can be too high as well",
                100.0 * extra,
                suspects.better()
            )));
        }
    }
    Ok(said)
}

/// The same warnings of a buckling step, from its lowest load factor's shape `phi`: `reduced` holds it on
/// the free unknowns, whose stiffness is `k`. They join `warnings`, in the place of the preload's with the same
/// advice, which is given once.
pub(crate) fn parasitic_buckling(mesh: &Mesh, k: &Csr, reduced: &[f64], phi: &[f64], warnings: &mut Vec<String>) -> Result<()> {
    let Some(energy) = strain_work(k, reduced) else { return Ok(()) };
    for suspects in Suspects::ALL {
        let released = suspects.released(mesh, phi)?;
        let extra = released / (energy - released);
        if released < energy && extra > TOO_STIFF {
            warnings.retain(|w| !w.starts_with(suspects.opening()));
            warnings.push(suspects.warning(&format!(
                "the lowest buckling load factor is at least {:.0} % higher than {} would give on the same mesh under the same stress, which is not on the safe side",
                100.0 * extra,
                suspects.better()
            )));
        }
    }
    Ok(())
}

/// [`Suspects::released`] of the quad4 shells.
fn released_by_shells(mesh: &Mesh, u: &[f64]) -> Result<f64> {
    let kinds = mesh.structural_kinds();
    let mut released = 0.0;
    for round in parallel::blocks(mesh.structural.len(), ROUND) {
        fieldcraft_model::progress::check()?;
        let round = mesh.structural.get(round).unwrap_or_default();
        let parts = parallel::map_grained(round.len(), GRAIN, |i| -> Result<f64> {
            let Some(e) = round.get(i) else { return Err(Error::Internal("element index".into())) };
            if e.kind != ElementKind::Quad4 {
                return Ok(0.0);
            }
            let StructuralKernel::Shell(shell) = e.kernel()? else { return Ok(0.0) };
            let dofs = mesh.layout.element_dofs(&e.nodes, kinds).ok_or_else(|| Error::Internal(format!("element {} degrees of freedom", e.label)))?;
            let own: Vec<f64> = dofs.iter().map(|d| u.get(*d).copied().unwrap_or(0.0)).collect();
            let ue = kind_spread(&own, e.nodes.len(), DofSet::STRUCTURAL, kinds);
            shell.released_membrane_energy(&ue).map_err(|err| Error::element(e.label, err))
        });
        for part in parts {
            released += part?;
        }
    }
    Ok(released)
}

/// 2 R: twice the energy the fully integrated hex8 and quad4 elements would give up at `u` with
/// incompatible modes.
fn released_energy(mesh: &Mesh, u: &[f64]) -> Result<f64> {
    let suspects: Vec<_> = mesh
        .elements
        .iter()
        .filter(|e| matches!(e.kind, ElementKind::Hex8 | ElementKind::Quad4) && e.formulation == Formulation::Full && !e.twist)
        .collect();
    let mut released = 0.0;
    for round in parallel::blocks(suspects.len(), ROUND) {
        fieldcraft_model::progress::check()?;
        let round = suspects.get(round).unwrap_or_default();
        let parts = parallel::map_grained(round.len(), GRAIN, |i| -> Result<f64> {
            let Some(e) = round.get(i) else { return Err(Error::Internal("element index".into())) };
            let at = |err| Error::element(e.label, err);
            let kernel = e.kernel()?;
            let softer = Elem { formulation: Formulation::IncompatibleModes, ..(*e).clone() };
            let dofs = e.dofs(&mesh.layout, kernel.dofs().node)?;
            let ue: Vec<f64> = dofs.iter().map(|d| u.get(*d).copied().unwrap_or(0.0)).collect();
            let work = |k: Matrix| k.mul_vec(&ue).iter().zip(&ue).map(|(a, b)| a * b).sum::<f64>();
            // An element too long for its modes' own stiffness to be factored counts for nothing:
            // the estimate never fails a solve that succeeded.
            let Ok(soft) = softer.kernel()?.stiffness(&e.d) else { return Ok(0.0) };
            Ok(work(kernel.stiffness(&e.d).map_err(at)?) - work(soft))
        });
        for part in parts {
            released += part?;
        }
    }
    Ok(released)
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
    /// The sector of a cyclic part the model is (linear static steps only).
    pub(crate) sector: Option<&'a Sector<'a>>,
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
    if let Some(sector) = s.sector {
        // The ties first: they refuse pairs whose nodes do not move alike.
        rows.extend(sector.rows(s.mesh)?);
        symmetry = sector.supports(s.mesh, symmetry)?;
    }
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
    Reduction::ordered(
        &s.mesh.layout,
        s.mesh.extra_dofs(),
        graph,
        &s.mesh.xyz,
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

/// The reduced matrices' memory budget: [`Limits::max_store_entries`] doubles of 8 bytes.
pub(crate) fn budget(limits: &Limits, mesh: &Mesh, graph: &NodeGraph, matrices: usize) -> Budget {
    Budget { max_bytes: limits.max_store_entries().saturating_mul(8), pattern_entries: graph.entries(&mesh.layout), matrices }
}

/// Solve a linear static step: the step named `step`, or the model's only static step.
///
/// A coupled temperature–displacement step is solved here too: its steady temperatures first
/// ([`crate::heat`]), then the equilibrium with their thermal strains. The coupling is one-way
/// (temperature strains the solid; deformation does not heat it), which is the whole of linear
/// quasi-static thermoelasticity without thermoelastic dissipation, so solving the two in turn
/// is the monolithic solution exactly.
///
/// A model that is one sector of a cyclic part ([`fieldcraft_model::CyclicSymmetry`]) is solved as
/// the whole part, in static steps only (`crate::cyclic`).
pub fn solve_static(model: &Model, step: Option<&str>, limits: &Limits) -> Result<StaticResult> {
    // A job cancelled before it starts stops here, before any setup work.
    fieldcraft_model::progress::check()?;
    let resolved = model.resolve_sector()?;
    let step = model.select_step(
        step,
        |p| matches!(p, Procedure::Static {} | Procedure::CoupledTemperatureDisplacement {}),
        "static or coupled temperature–displacement",
    )?;
    crate::system::refuse_contact_in_step(model, step, "linear static")?;
    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    let sector = Sector::new(model, &resolved, &mesh, step)?;
    static_on(&Setup { model, resolved: &resolved, mesh: &mesh, step, sector: sector.as_ref() }, limits)
}

/// Static equilibrium on an already validated step and mesh, also used for a buckling preload.
pub(crate) fn static_on(setup: &Setup<'_>, limits: &Limits) -> Result<StaticResult> {
    fieldcraft_model::progress::check()?;
    let (model, resolved, mesh, step, sector) = (setup.model, setup.resolved, setup.mesh, setup.step, setup.sector);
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
    if let Some(sector) = sector {
        sector.check_fields(mesh, &[field.as_deref().unwrap_or_default(), &initial.temperature], &initial.stress)?;
    }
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
    // The bound holds for loads and prescribed motion; a thermal or initial strain loads the
    // incompatible modes too, which it leaves out.
    if field.is_none() && initial.stress.iter().all(Option::is_none) {
        let driven = Driven::of(red.largest_prescribed() > 0.0, f.iter().any(|x| *x != 0.0));
        warnings.extend(parasitic_stiffness(mesh, &k, &u, driven)?);
    }
    let (displacement, rotation, point_motion) = split(&u, mesh);
    let reactions = match sector {
        None => red.reactions(&k, &u, &f),
        Some(sector) => sector.reactions(mesh, &red, &k, &u, &f),
    };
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
    if let Some(sector) = sector {
        sector.gather_stress(&mut sum, &mut count);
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
    if let Some(sector) = sector {
        warnings.extend(sector.imbalance(mesh, &f, &reactions));
    } else if scale > 0.0 && imbalance > crate::system::BALANCE_TOLERANCE * scale {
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
        plastic_strain: Vec::new(),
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
/// 2 n × vectors, capped with [`Limits::max_store_entries`].
pub(crate) fn lanczos_basis(limits: &Limits, neq: usize) -> usize {
    let by_memory = limits.max_store_entries() / (2 * neq).max(1);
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
    let setup = Setup { model, resolved: &resolved, mesh: &mesh, step, sector: None };
    let red = reduction(&setup, false, &graph, budget(limits, &mesh, &graph, 2), &mut warnings)?;
    let Assembled { k, m } = assemble(&mesh, &graph, Some(options.mass))?;
    fieldcraft_model::progress::check()?;
    let m = m.ok_or_else(|| Error::Internal("mass matrix".into()))?;
    // The mass, centre and inertia of the model, the one calculation the mass check also makes
    // ([`crate::mass`]). Only motions that are rigid in the model's own space count: a plane model
    // has X and Y translation and rotation about Z; an axisymmetric model (axis Y, the body of
    // revolution) has axial translation and, with twist, rotation about its axis; a radial
    // translation or a rotation about a radial axis is not axisymmetric.
    let rigid = match mesh.theory {
        None => [true; 6],
        Some(Theory::Axisymmetric) => [false, true, false, false, mesh.twist, false],
        Some(_) => [true, true, false, false, false, true],
    };
    let body = model_mass(model, &[], options.mass)?.total;
    let total_mass = body.mass();
    let center_of_mass = body.center();
    let inertia = body.inertia_about(center_of_mass);
    let total_mass_axis = std::array::from_fn(|d| if rigid[d] { body.axis()[d] } else { 0.0 });
    let total_inertia = std::array::from_fn(|a| if rigid[a + 3] { inertia[a][a] } else { 0.0 });
    // M r_d of the rigid-body influence vectors r_0..r_5 on the full DOF space: unit translations
    // along X, Y, Z, then unit rotations about X, Y, Z through the centre of mass,
    // u = θ × (p − x_c), with the rotation θ itself on a rotation DOF (Chopra §13.2; Bathe §9.3).
    let mut mr_full: Vec<Vec<f64>> = vec![vec![0.0; m.n]; 6];
    let mut motion = vec![0.0; m.n];
    for (d, products) in mr_full.iter_mut().enumerate().filter(|(d, _)| rigid[*d]) {
        for slot in 0..mesh.layout.slots() {
            let turned = if d < 3 { [0.0; 3] } else { rotated(d - 3, sub(mesh.slot_xyz(slot)?, center_of_mass)) };
            for (dof, kind) in mesh.layout.range(slot).zip(mesh.layout.kinds(slot).iter()) {
                if let (Some(u), Some(along)) = (motion.get_mut(dof), kind.direction()) {
                    *u = if along == d { 1.0 } else { turned.get(along).copied().unwrap_or(0.0) };
                }
            }
        }
        m.mul(&motion, products);
    }
    drop(motion);
    // The drilling inertia of shells is the mass matrix's, not the body's: it takes no part.
    if let Some(drilling) = drilling_products(&mesh, options.mass)? {
        for (a, extra) in drilling.iter().enumerate().filter(|(a, _)| rigid[a + 3]) {
            for (v, x) in mr_full[a + 3].iter_mut().zip(extra) {
                *v -= x;
            }
        }
    }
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
    let highest = pairs.values.iter().map(|l| l.max(0.0).sqrt()).fold(0.0, f64::max);
    // The lowest mode of all, so only without a lower limit or a shift that may leave some out.
    let lowest = if min_hz.is_none() && options.shift.is_none() {
        // With only rigid modes found, the highest is one too: an eigenvalue is known to `TOLERANCE` of its
        // distance to the shift, and a rigid one of a free body lies that near to zero. A thousand times that is
        // far from both.
        let rigid = 1e3 * TOLERANCE * shift.abs(); // unit-factors: a thousand times the error
        pairs.values.iter().position(|l| *l > rigid && !crate::psd::is_rigid_mode(l.max(0.0).sqrt(), highest))
    } else {
        None
    };
    let mut out = Vec::with_capacity(pairs.values.len());
    for (lambda, phi) in pairs.values.iter().zip(&pairs.vectors) {
        let full = red.expand(phi, false);
        if lowest == Some(out.len()) {
            warnings.extend(parasitic_frequency(&mesh, out.len() + 1, *lambda, &full)?);
        }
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
    /// A driven electromagnetic step: its ports' S-matrix and, for one its sources drive, the
    /// far field, per frequency. It holds no nodal field.
    Driven(crate::driven::DrivenResult),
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
            StepResult::Driven(r) => &r.step,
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
            StepResult::Driven(_) => &[],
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
            StepResult::Heat(_) | StepResult::Cavity(_) | StepResult::Magnetostatic(_) | StepResult::Driven(_) => None,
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
        let model = block();
        let resolved = model.resolve().unwrap();
        let mesh = Mesh::new(&model, &resolved, Limits::MAX_DOFS).unwrap();
        let graph = pattern(&mesh);
        // Above 2e9 entries the factor's cap no longer raises the basis's or reduction's budget.
        for (entries, expected) in [(400_000_000, 33), (2_000_000_000, 166), (usize::MAX, 166)] {
            let limits = Limits { max_factor_entries: entries, ..Limits::default() };
            let vectors = lanczos_basis(&limits, neq);
            assert_eq!(vectors, expected);
            assert!(2 * neq * vectors <= limits.max_store_entries());
            assert_eq!(lanczos_basis(&Limits { max_lanczos_vectors: 7, ..limits }, neq), 7);
            assert_eq!(budget(&limits, &mesh, &graph, 1).max_bytes, limits.max_store_entries().saturating_mul(8));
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
        static_on(&Setup { model, resolved: &resolved, mesh: &mesh, step, sector: None }, limits)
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
        let setup = Setup { model: &model, resolved: &resolved, mesh: &mesh, step: step_ref, sector: None };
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
    /// `y ∈ [0, sy]`, `z ∈ [0, sz]`), tied face-to-face at each interface (no ties when
    /// `slabs == 1`), with `Static`, `Modes` and `Heat` steps.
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
            // X-plane-major numbering so dropping the duplicated slave plane at each conforming
            // interface leaves the exact same vertex order as the monolithic untied slab.
            let label = |i: usize, j: usize, k: usize| first + (k + (nz + 1) * (j + (ny + 1) * i)) as u32;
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

    /// Quantized coordinate key for matching coincident nodes between a tied model and its
    /// monolithic untied oracle.
    fn coord_key(p: [f64; 3]) -> [i64; 3] {
        p.map(|v| (v * 1e6).round() as i64)
    }

    /// Maximum relative nodal displacement difference between `actual` (which may have coincident
    /// tied-interface nodes) and `oracle` matched by spatial coordinates.
    fn max_nodal_disp_rel_diff(actual_model: &Model, actual: &StaticResult, oracle_model: &Model, oracle: &StaticResult) -> f64 {
        let oracle_by_xyz: std::collections::BTreeMap<[i64; 3], [f64; 3]> =
            oracle.nodes.iter().zip(&oracle.displacement).map(|(&l, &u)| (coord_key(oracle_model.node(l).unwrap().xyz), u)).collect();
        let max_u = oracle.displacement.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs())).max(f64::MIN_POSITIVE);
        let mut max_diff = 0.0_f64;
        for (&label, &u) in actual.nodes.iter().zip(&actual.displacement) {
            let key = coord_key(actual_model.node(label).unwrap().xyz);
            let want = oracle_by_xyz[&key];
            for k in 0..3 {
                max_diff = max_diff.max((u[k] - want[k]).abs());
            }
        }
        max_diff / max_u
    }

    #[test]
    fn post_tie_ordering_reduces_fill_and_matches_solution() {
        let tied_model = tied_slabs_model(2, 4, 6, 6, [1.0, 1.5, 1.5]);
        let mono_model = tied_slabs_model(1, 8, 6, 6, [2.0, 1.5, 1.5]);

        // Static: matches the untied monolithic 8×6×6 oracle in solution, equations, and exact
        // Cholesky factor fill, and is bit-for-bit deterministic.
        let r1 = solve_static(&tied_model, Some("Static"), &Limits::default()).unwrap();
        let r2 = solve_static(&tied_model, Some("Static"), &Limits::default()).unwrap();
        let mono = solve_static(&mono_model, Some("Static"), &Limits::default()).unwrap();
        assert_eq!(r1, r2, "deterministic output");
        assert_eq!(r1.stats.equations, 3 * 8 * 7 * 7);
        assert_eq!(r1.stats.equations, mono.stats.equations);
        // The tied and monolithic models assemble and eliminate `K_ff` in different summation
        // orders; on this well-conditioned steel block, displacements and reactions agree to
        // double-precision round-off (`1e-11` relative).
        const DISP_TOL: f64 = 1e-11;
        let u_rel = max_nodal_disp_rel_diff(&tied_model, &r1, &mono_model, &mono);
        assert!(u_rel <= DISP_TOL, "displacement mismatch vs monolithic oracle: {u_rel:.3e} > {DISP_TOL:.3e}");
        let load_scale = r1.applied_total.iter().fold(0.0_f64, |m, v| m.max(v.abs())).max(f64::MIN_POSITIVE);
        let reaction_tol = DISP_TOL * load_scale;
        for (a, r) in r1.applied_total.iter().zip(&r1.reaction_total) {
            assert!((a + r).abs() <= reaction_tol, "unbalanced: applied {:?}, reaction {:?}", r1.applied_total, r1.reaction_total);
        }
        for (r_tied, r_mono) in r1.reaction_total.iter().zip(&mono.reaction_total) {
            assert!((r_tied - r_mono).abs() <= reaction_tol, "reaction mismatch: {r_tied} vs {r_mono}");
        }
        // The conforming-tie and monolithic reduced free-slot graphs and coordinates are
        // isomorphic, so nested dissection produces the exact same Cholesky factor fill.
        assert_eq!(
            r1.stats.factor_entries, mono.stats.factor_entries,
            "post-tie static fill must match monolithic oracle exactly: tied={} vs mono={}",
            r1.stats.factor_entries, mono.stats.factor_entries
        );

        // Frequency: matches the monolithic oracle's natural frequencies (within the Lanczos Ritz
        // residual `TOLERANCE`) and shares the static post-tie factor fill.
        let freq_tied = solve_frequency(&tied_model, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
        let freq_mono = solve_frequency(&mono_model, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
        assert_eq!(freq_tied.modes.len(), 3);
        assert_eq!(freq_tied.stats.factor_entries, r1.stats.factor_entries);
        for (m_tied, m_mono) in freq_tied.modes.iter().zip(&freq_mono.modes) {
            let rel = (m_tied.frequency - m_mono.frequency).abs() / m_mono.frequency.max(f64::MIN_POSITIVE);
            assert!(rel <= 2.0 * TOLERANCE, "mode frequency mismatch: {} vs {}", m_tied.frequency, m_mono.frequency);
        }

        // Heat transfer: Hex8 reproduces the linear field `T(x) = 20 + 40 x` (20..100 °C) exactly
        // in exact arithmetic, so every nodal temperature matches to round-off (`1e-11` °C), and
        // the post-tie factor fill matches the monolithic untied heat oracle exactly.
        let heat_tied = crate::solve_heat(&tied_model, Some("Heat"), &Limits::default()).unwrap();
        let heat_mono = crate::solve_heat(&mono_model, Some("Heat"), &Limits::default()).unwrap();
        let temps = heat_tied.frames.last().unwrap();
        const HEAT_TOL: f64 = 1e-11;
        for (&label, &temp) in heat_tied.nodes.iter().zip(temps) {
            let x = tied_model.node(label).unwrap().xyz[0];
            let expected = 20.0 + 40.0 * x;
            assert!((temp - expected).abs() <= HEAT_TOL, "node {label} at x={x}: T={temp} vs {expected}");
        }
        assert_eq!(heat_tied.stats.equations, 7 * 7 * 7);
        assert_eq!(heat_tied.stats.equations, heat_mono.stats.equations);
        assert_eq!(
            heat_tied.stats.factor_entries, heat_mono.stats.factor_entries,
            "post-tie heat fill must match monolithic oracle exactly: tied={} vs mono={}",
            heat_tied.stats.factor_entries, heat_mono.stats.factor_entries
        );
    }

    #[test]
    fn post_coupling_ordering_matches_solution_and_bounds_fill() {
        use fieldcraft_model::{Coupling, CouplingKind, Distribution, Dofs, ElementFace, ReferencePoint, Tie};
        use std::collections::BTreeMap;

        const HEX: [[usize; 3]; 8] = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
        let (nx0, nx1, ny, nz) = (4usize, 4usize, 4usize, 4usize);

        let build = |with_tie: bool| {
            let mut model = Model::default();
            let mut xyz: BTreeMap<u32, [f64; 3]> = BTreeMap::new();
            let mut next_node = 0u32;
            let mut next_elem = 0u32;
            let mut all_elems = Vec::new();

            let mut add_block = |x0: f64, len_x: f64, nx: usize| -> (Vec<u32>, Vec<u32>) {
                let first = next_node + 1;
                // X-plane-major numbering so dropping the conforming tie's slave plane leaves the
                // exact same vertex order as the monolithic Part 1 oracle.
                let label = |i: usize, j: usize, k: usize| first + (k + (nz + 1) * (j + (ny + 1) * i)) as u32;
                let mut nodes = Vec::with_capacity((nx + 1) * (ny + 1) * (nz + 1));
                for k in 0..=nz {
                    for j in 0..=ny {
                        for i in 0..=nx {
                            let p = [x0 + len_x * i as f64 / nx as f64, j as f64 / ny as f64, k as f64 / nz as f64];
                            let l = label(i, j, k);
                            model.set_node(l, p).unwrap();
                            xyz.insert(l, p);
                            nodes.push(l);
                            next_node = next_node.max(l);
                        }
                    }
                }
                let mut elems = Vec::with_capacity(nx * ny * nz);
                for k in 0..nz {
                    for j in 0..ny {
                        for i in 0..nx {
                            next_elem += 1;
                            let en = HEX.iter().map(|d| label(i + d[0], j + d[1], k + d[2])).collect();
                            model.set_element(next_elem, ElementKind::Hex8, en).unwrap();
                            elems.push(next_elem);
                            all_elems.push(next_elem);
                        }
                    }
                }
                (nodes, elems)
            };

            let (p0_nodes, _) = add_block(0.0, 1.0, nx0);
            let (face_b_pool, tip_pool, tie_elems) = if with_tie {
                let (p1a_nodes, p1a_elems) = add_block(1.2, 0.5, nx1 / 2);
                let (p1b_nodes, p1b_elems) = add_block(1.7, 0.5, nx1 / 2);
                (p1a_nodes, p1b_nodes, Some((p1a_elems, p1b_elems)))
            } else {
                let (p1_nodes, _) = add_block(1.2, 1.0, nx1);
                (p1_nodes.clone(), p1_nodes, None)
            };

            model.add_set("all", Set { elements: all_elems, ..Set::default() }).unwrap();
            let set_where = |model: &mut Model, name: &str, pool: &[u32], x_want: f64| {
                let nodes: Vec<u32> = pool.iter().copied().filter(|l| (xyz[l][0] - x_want).abs() < 1e-9).collect();
                assert!(!nodes.is_empty());
                model.add_set(name, Set { nodes, ..Set::default() }).unwrap();
            };
            set_where(&mut model, "root", &p0_nodes, 0.0);
            set_where(&mut model, "face_a", &p0_nodes, 1.0);
            set_where(&mut model, "face_b", &face_b_pool, 1.2);
            set_where(&mut model, "tip", &tip_pool, 2.2);

            if let Some((p1a_elems, p1b_elems)) = tie_elems {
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
                face_set(&mut model, "tie_main", &p1a_elems, 1.7);
                face_set(&mut model, "tie_sec", &p1b_elems, 1.7);
                model.add_tie("mid_tie", Tie::new("tie_main", "tie_sec")).unwrap();
            }

            model
                .add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() })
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
            model.add_reference_point("Bridge", ReferencePoint { xyz: [1.1, 0.5, 0.5], label: 0 }).unwrap();
            model
                .add_coupling(
                    "c1",
                    Coupling { reference_point: "Bridge".into(), set: "face_a".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() },
                )
                .unwrap();
            model
                .add_coupling(
                    "c2",
                    Coupling { reference_point: "Bridge".into(), set: "face_b".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() },
                )
                .unwrap();
            model.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
            model
                .add_load("push", Load::Force { target: Target::Set("tip".into()), vector: [500.0, 100.0, -50.0], distribution: Distribution::Total })
                .unwrap();
            let mut step = Step::new("Static", Procedure::Static {});
            step.boundary_conditions.insert("fix".into());
            step.loads.insert("push".into());
            model.add_step(step, None).unwrap();
            model
        };

        let tied_model = build(true);
        let oracle_model = build(false);
        let tied = solve_static(&tied_model, Some("Static"), &Limits::default()).unwrap();
        let oracle = solve_static(&oracle_model, Some("Static"), &Limits::default()).unwrap();

        // Exact free equation counts: Part 0 has (nx0 - 1) free X-planes (fixed at x = 0, coupled
        // at x = 1), Part 1 has nx1 free X-planes (coupled at x = 1.2, tied at x = 1.7), plus
        // 6 free DOFs on `Bridge`.
        let face_nodes = (ny + 1) * (nz + 1);
        let d0 = 3 * (nx0 - 1) * face_nodes;
        let d1 = 3 * nx1 * face_nodes;
        let d_rp = 6usize;
        assert_eq!(tied.stats.equations, d0 + d1 + d_rp);
        assert_eq!(oracle.stats.equations, d0 + d1 + d_rp);

        // Displacements (all mesh nodes including both sides of `mid_tie`, plus `Bridge`) and
        // reactions match the untied monolithic-Part-1 oracle to double-precision round-off
        // (`1e-11` relative).
        const DISP_TOL: f64 = 1e-11;
        let u_rel = max_nodal_disp_rel_diff(&tied_model, &tied, &oracle_model, &oracle);
        assert!(u_rel <= DISP_TOL, "displacement mismatch vs untied oracle: {u_rel:.3e} > {DISP_TOL:.3e}");
        assert_eq!(tied.reference_points.len(), 1);
        let rp_scale = oracle.reference_points[0].displacement.iter().fold(0.0_f64, |m, v| m.max(v.abs())).max(f64::MIN_POSITIVE);
        let rp_diff =
            tied.reference_points[0].displacement.iter().zip(oracle.reference_points[0].displacement).fold(0.0_f64, |m, (a, b)| m.max((a - b).abs()));
        assert!(rp_diff / rp_scale <= DISP_TOL, "Bridge displacement mismatch: {:.3e} > {DISP_TOL:.3e}", rp_diff / rp_scale);
        let load_scale = tied.applied_total.iter().fold(0.0_f64, |m, v| m.max(v.abs())).max(f64::MIN_POSITIVE);
        let reaction_tol = DISP_TOL * load_scale;
        for (a, r) in tied.applied_total.iter().zip(&tied.reaction_total) {
            assert!((a + r).abs() <= reaction_tol, "unbalanced: applied {:?}, reaction {:?}", tied.applied_total, tied.reaction_total);
        }

        // Derived fill bounds: keeping `Bridge` last as a 6-DOF separator eliminates the entire
        // `d0 * d1` cross-part block (`L_10 == 0`), so total factor entries must stay strictly
        // below the block-decoupled dense bound AND match the isomorphic untied oracle exactly.
        let decoupled_dense_bound = d0 * (d0 + 1) / 2 + d1 * (d1 + 1) / 2 + d_rp * (d0 + d1) + d_rp * (d_rp + 1) / 2;
        assert!(
            tied.stats.factor_entries < decoupled_dense_bound,
            "reference-point hub must keep Part 0 and Part 1 decoupled: entries={} vs decoupled_dense_bound={decoupled_dense_bound}",
            tied.stats.factor_entries
        );
        assert_eq!(
            tied.stats.factor_entries, oracle.stats.factor_entries,
            "tied+coupled fill must match untied coupled oracle exactly: tied={} vs oracle={}",
            tied.stats.factor_entries, oracle.stats.factor_entries
        );
    }

    /// Build a warped structured 3D solid mesh of `cells` cells per side (`Hex8`, `Tet4`, or
    /// `Tet10`) and its node graph, for assembly determinism and speed tests.
    fn solid_grid_mesh(cells: usize, kind: ElementKind) -> (Mesh, NodeGraph) {
        let size = 2 * cells + 1;
        let label = |i: [usize; 3]| (1 + i[0] + size * (i[1] + size * i[2])) as u32;
        let mut model = Model::default();
        let mut seen = std::collections::BTreeSet::new();
        let mut add_node = |model: &mut Model, i: [usize; 3]| -> u32 {
            let l = label(i);
            if seen.insert(l) {
                let x = i[0] as f64 / (2 * cells) as f64;
                let y = i[1] as f64 / (2 * cells) as f64;
                let z = i[2] as f64 / (2 * cells) as f64;
                let p = [x + 0.02 * libm::sin(3.0 * y + z), y + 0.02 * libm::cos(2.0 * z + x), z + 0.02 * libm::sin(2.5 * x - y)];
                model.set_node(l, p).unwrap();
            }
            l
        };
        let mut next = 1u32;
        for cz in 0..cells {
            for cy in 0..cells {
                for cx in 0..cells {
                    let base = [2 * cx, 2 * cy, 2 * cz];
                    let at = |d: [usize; 3]| [base[0] + d[0], base[1] + d[1], base[2] + d[2]];
                    match kind {
                        ElementKind::Hex8 => {
                            let corners = [[0, 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0], [0, 0, 2], [2, 0, 2], [2, 2, 2], [0, 2, 2]];
                            let nodes: Vec<u32> = corners.iter().map(|c| add_node(&mut model, at(*c))).collect();
                            model.set_element(next, kind, nodes).unwrap();
                            next += 1;
                        }
                        ElementKind::Tet4 | ElementKind::Tet10 => {
                            for perm in [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
                                let mut v = [[0usize; 3]; 4];
                                for s in 0..3 {
                                    v[s + 1] = v[s];
                                    v[s + 1][perm[s]] = 2;
                                }
                                let p = v.map(|c| c.map(|x| x as f64));
                                let e = |i: usize| [0, 1, 2].map(|k| p[i][k] - p[0][k]);
                                let (a, b, c) = (e(1), e(2), e(3));
                                let vol =
                                    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
                                if vol < 0.0 {
                                    v.swap(1, 2);
                                }
                                let mut nodes: Vec<u32> = v.iter().map(|c| add_node(&mut model, at(*c))).collect();
                                if kind == ElementKind::Tet10 {
                                    for edge in kind.edges() {
                                        let (va, vb) = (v[edge[0]], v[edge[1]]);
                                        nodes.push(add_node(&mut model, at([0, 1, 2].map(|k| (va[k] + vb[k]) / 2))));
                                    }
                                }
                                model.set_element(next, kind, nodes).unwrap();
                                next += 1;
                            }
                        }
                        _ => panic!("unsupported test kind {kind:?}"),
                    }
                }
            }
        }
        model.add_set("all", Set { elements: (1..next).collect(), ..Set::default() }).unwrap();
        model
            .add_material(
                "Steel",
                Material { elastic: Some(Elastic::Isotropic { young: 210e9, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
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
        model.add_step(Step::new("Static", Procedure::Static {}), None).unwrap();
        let resolved = model.resolve().unwrap();
        let mesh = Mesh::new(&model, &resolved, Limits::default().max_dofs).unwrap();
        let graph = NodeGraph::new(mesh.block_count(), mesh.blocks());
        (mesh, graph)
    }

    fn assert_csr_bits(actual: &Csr, expected: &Csr, label: &str) {
        assert_eq!(actual.ptr, expected.ptr, "{label}: ptr");
        assert_eq!(actual.idx, expected.idx, "{label}: idx");
        assert_eq!(actual.val.len(), expected.val.len(), "{label}: val len");
        for (i, (a, b)) in actual.val.iter().zip(&expected.val).enumerate() {
            assert_eq!(a.to_bits(), b.to_bits(), "{label}: entry {i} ({a:?} vs {b:?})");
        }
    }

    #[test]
    fn parallel_assembly_is_bit_identical_across_threads() {
        for (name, cells, kind) in [("hex8", 8, ElementKind::Hex8), ("tet10", 4, ElementKind::Tet10)] {
            let (mesh, graph) = solid_grid_mesh(cells, kind);
            for mass in [Some(MassKind::Consistent), Some(MassKind::Lumped)] {
                let reference = parallel::with_threads(1, || assemble(&mesh, &graph, mass)).unwrap();
                for threads in [2, 4, 7] {
                    let actual = parallel::with_threads(threads, || assemble(&mesh, &graph, mass)).unwrap();
                    assert_csr_bits(&actual.k, &reference.k, &format!("{name} {mass:?} K ({threads}T)"));
                    assert_csr_bits(actual.m.as_ref().unwrap(), reference.m.as_ref().unwrap(), &format!("{name} {mass:?} M ({threads}T)"));
                }
            }
        }
    }

    /// A+B benchmark of parallel sparse matrix assembly on large 3D solid meshes (13k–16k
    /// elements), comparing 1 thread against N threads and checking bit-for-bit identity.
    #[test]
    #[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
    fn bench_parallel_assembly_3d_solid() {
        let max_threads = parallel::default_threads();
        for (name, cells, kind) in [("hex8", 24, ElementKind::Hex8), ("tet10", 14, ElementKind::Tet10)] {
            let (mesh, graph) = solid_grid_mesh(cells, kind);
            let t1_start = std::time::Instant::now();
            let one = parallel::with_threads(1, || assemble(&mesh, &graph, Some(MassKind::Consistent))).unwrap();
            let ms_1 = t1_start.elapsed().as_secs_f64() * 1e3;

            let tn_start = std::time::Instant::now();
            let many = parallel::with_threads(max_threads, || assemble(&mesh, &graph, Some(MassKind::Consistent))).unwrap();
            let ms_n = tn_start.elapsed().as_secs_f64() * 1e3;

            let speedup = if ms_n > 0.0 { ms_1 / ms_n } else { 0.0 };
            println!(
                "parallel assembly ({name}, {} elems, {} dofs, {} nnz): 1T = {ms_1:.2} ms, {max_threads}T = {ms_n:.2} ms, speedup = {speedup:.2}x",
                mesh.elements.len(),
                one.k.n,
                one.k.val.len(),
            );
            assert_csr_bits(&many.k, &one.k, &format!("bench {name} K ({max_threads}T)"));
            assert_csr_bits(many.m.as_ref().unwrap(), one.m.as_ref().unwrap(), &format!("bench {name} M ({max_threads}T)"));
        }
    }
}
