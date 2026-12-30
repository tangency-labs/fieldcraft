//! Nonlinear static analysis: equilibrium followed in load increments with Newton–Raphson
//! iterations.
//!
//! **Load path.** The step's load factor λ runs from 0 to 1. The dead loads (forces, tractions,
//! gravity, body forces; pressure too without nonlinear geometry) are λ times their values, a
//! follower pressure λ p on the deformed faces, and every prescribed displacement λ times its
//! value (u = T_f q + λ T_p u_p, the constraint elimination of the linear solver,
//! [`crate::constraints`]). λ follows the step fraction t, or the step's load path λ(t). A load
//! with its own load path (`NonlinearStatic::load_paths`) is λ_i(t) times its value instead,
//! while the rest ramp with λ = t: a preload held while a service load grows is one step.
//!
//! **Newton–Raphson** with the full consistent tangent, refactored every iteration (Bathe
//! 2014, §8.4; M. A. Crisfield, *Non-linear Finite Element Analysis of Solids and Structures*,
//! vol. 1, Wiley 1991, ch. 9): K_T δq = r with r = T_fᵀ (λ f_ext(u) − f_int(u)), then, when the
//! step asks for it (it is off by default: on large elastic rotations the full Newton step
//! converges in fewer iterations), a line search on the work of the residual along δq, G(s) = δq · r(q + s δq): s = 1 is taken when
//! |G(1)| ≤ 0.8 |G(0)| (always near the solution, so quadratic convergence is kept), otherwise
//! s is moved to the root of the line through (0, G(0)) and (s, G(s)), within [0.1, 1], at most
//! five times (Crisfield 1991, §9.3). An increment has converged when, at once,
//! - **force**: the largest residual force is at most `force` times the force scale, the largest
//!   force the step has seen (applied, internal, reaction), never less than a round-off floor of
//!   10⁻⁸ of a typical diagonal stiffness times the model's size; and the largest residual
//!   moment is at most `force` times the moment scale, the largest moment the step has seen, never
//!   less than the force scale times the model's size L (the diagonal of its bounding box);
//! - **displacement**: the largest translation of the correction is at most `displacement` times
//!   the largest translation of the increment (at least 10⁻¹² L), and its largest rotation at
//!   most `displacement` times the largest rotation of the increment, never less than that
//!   translation over L (the rotation that moves a point at the model's size by it);
//! - **energy**: the work of the correction against the residual, s δq · r, is at most `energy`
//!   times that of the first iteration (K.-J. Bathe, A. P. Cimento, *Some practical procedures
//!   for the solution of nonlinear finite element equations*, CMAME 22:59–85, 1980);
//!
//! or when the force residual is a thousandth of its tolerance (round-off: no correction can
//! improve it). An increment that starts within the force tolerance (a predictor that already
//! solved it) waives the energy criterion, whose reference would be round-off.
//!
//! **Norms by kind of freedom.** Rotations (those of reference points: coupled ones, and a
//! generalized plane strain section's Rx and Ry, whose Uz is a translation; shells and beams are
//! refused) are radians and their residuals moments, so neither shares a norm with the
//! translations (metres, newtons): a mixed norm would change with the unit system and with the
//! part's size, since a moment scales as a force times a length and a rotation not at all. Each
//! kind is measured against its own scale, as the field-by-field checks of nonlinear finite
//! element practice do, and the measures recorded per iteration are the larger of the two. The
//! work of the energy criterion is consistent across kinds (N·m either way) and stays one sum.
//! A model without rotations converges exactly as with a single norm.
//!
//! **Automatic incrementation.** Each increment starts from the linear extrapolation of the
//! last converged one (the free motion scaled by the ratio of their sizes), which keeps the
//! inner nodes in step with the prescribed ones; from the last converged state when the
//! extrapolation inverts an element. The first increment is the step's `initial_increment`; two
//! increments in a row that converge in at most four iterations let the next grow by half (up
//! to `max_increment`), one that needs more than eight shrinks it by a quarter. An increment is
//! cut back to a quarter of its size when it fails: an element inverts, the residual is not
//! finite, the residual grows in two successive iterations, the tangent is singular, or it does
//! not converge in `max_iterations`. The
//! step fails cleanly, naming the load factor and the last reason, when an increment falls below
//! `min_increment`, when it has taken `max_increments` increments, or when the Newton iterations
//! of the whole step reach [`crate::Limits::max_newton_iterations`].
//!
//! **Indefinite tangents.** A tangent that is not positive definite — a strained mixed element
//! of a nearly incompressible material, an unstable material, a state past a limit or
//! bifurcation point — is factored by the symmetric indefinite LDLᵀ ([`crate::ldlt`]) and Newton
//! goes on: the residual decides convergence, and every iteration records the tangent's negative
//! eigenvalues (its inertia), which the step summary reports when a converged state keeps some
//! (an unstable equilibrium reached under load control). Only the first tangent of a model that
//! can move without straining is an error (the undeformed model's Cholesky factor names where);
//! a singular tangent later is a cutback.
//!
//! **Follower pressure** and the Cholesky factorization: the load stiffness of a pressure on the
//! deformed surface is not symmetric (Schweizerhof & Ramm 1984); its skew part is left out of the
//! tangent (the symmetric part is kept), so the factorization stays the supernodal Cholesky of the
//! linear solver. The residual is always exact, so the converged solution is unchanged; only the
//! rate of convergence can drop where the skew part matters. Over a closed surface, or one whose
//! boundary is held, the skew parts of neighbouring faces cancel and nothing is left out; the
//! result reports the skew part's size relative to the load stiffness when it is not small.
//!
//! **Elements.** Solids (tet4, tet10, wedge6, hex8, hex20 full and reduced, hybrid hex8, hex20
//! and tet10, incompatible-mode hex8) and 2D plane strain, generalized plane strain and axisymmetric
//! elements (quad4 with incompatible modes too), total Lagrangian ([`fieldcraft_fem::finite`]),
//! a generalized plane strain section's reference point (w, θx, θy) being unknowns of the Newton
//! system; pressure and contact on such a section are refused with nonlinear geometry; without nonlinear
//! geometry an element of a plastic material takes the same loops with small strain, and an
//! elastic one its linear stiffness (K u). Incompatible-mode elements keep their enhanced modes
//! after the material history and solve them element by element at every evaluation, so the
//! solver's history contract is unchanged. Springs act along their fixed directions. Trusses,
//! shells and beams (large rotations), plane stress and centrifugal loads are refused by name.
//!
//! **Thermal strain.** The step's temperatures are its temperature loads, or, when it has
//! temperature boundary conditions or heat loads, their steady conduction solved first (one-way
//! coupling, as the linear coupled temperature–displacement step). They ramp with the load
//! factor from each material's reference temperature, ΔT(λ) = λ (T − T_ref). With nonlinear
//! geometry the deformation gradient splits multiplicatively, F = F_m F_θ with
//! F_θ = diag(1 + αᵢ ΔT), the material sees F_m and the stress is J_θ τ_m per reference volume
//! (fem's `Temperature`); with small strain the split is additive, ε_m = ε − α ΔT; elements on
//! their linear stiffness take the equivalent nodal forces, a dead load. A Johnson–Cook material
//! softens at the point's temperature.
//!
//! **Plasticity** (`Material::plastic`, J2 with the radial return explicit dynamics uses,
//! [`fieldcraft_fem::elastoplastic`]): Simo's exponential return map at finite strain, the
//! additive radial return at small strain, both with their consistent tangents, so Newton keeps
//! its quadratic rate. The plastic history is committed when an increment converges and
//! discarded when it is cut back. A static step has no time, so the Johnson–Cook strain-rate term
//! is refused (C = 0 is the rate-independent law). Kinematic hardening at finite strain uses
//! the full tensor return in Lagrangian logarithmic strain space; damage, erosion and adiabatic
//! heating act in explicit dynamics only, with a warning. Results add the equivalent plastic
//! strain at the integration points.
//!
//! **Finite-rotation kinematic couplings** ([`coupling`]): with nonlinear geometry, kinematically
//! coupled reference points follow finite `SO(3)` rigid-body kinematics (Simo & Vu-Quoc 1986;
//! Crisfield 1997, ch. 16), `x_s = X_r + u_r + Q_r (X_s − X_r)`, with Rodrigues exponential-map
//! updates, committed `SO(3)` rotation states restored on cutbacks, spatial moments balancing
//! nodal resultants in the current configuration, and the exact coupling geometric stiffness
//! (symmetric part in `K_T` and rank-3 skew part via Woodbury). Without nonlinear geometry,
//! couplings keep their linear small-rotation form.
//!
//! **Contact** ([`crate::contact`]): the model's contact pairs add their mortar forces to the
//! internal forces and their consistent tangent to the stiffness, whose pattern takes the blocks
//! of the closed nodes' face pairs at every evaluation. Each converged increment is solved again
//! with updated multipliers until the gaps are tight (the augmented Lagrangian's Uzawa loop, the
//! increment's `augmentations`, each iteration tagged with its `augmentation`); an increment whose
//! active set chatters is cut back. With contact the force scale of the convergence test is that
//! of the converged states, the loads and the current state, not the largest force of every
//! trial: a trial state can press a body deep into another before the active set settles.
//!
//! Element forces and tangents are computed in parallel and added in label order, so results are
//! the same bit for bit on any number of threads.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::constitutive::MaterialModel;
use fieldcraft_fem::dense::Matrix;
use fieldcraft_fem::element::{Extrapolation, ThermalStrain, extrapolation};
use fieldcraft_fem::finite::{Kinematics, Temperature};
use fieldcraft_fem::plane::GENERALIZED_DOFS;
use fieldcraft_fem::quadrature::Rule;
use fieldcraft_fem::{DofKind, DofLayout, DofSet, ElementType, PointStress, face, von_mises};
use fieldcraft_model::fluid_zones::curve_value;
use fieldcraft_model::{
    ArcConstraint, ArcLength, BoundaryCondition, ContactSurfaces, Extent, Imperfection, Load, Model, NonlinearStatic, OutputVariable, Plastic,
    Procedure, Resolved, SectionKind, Step,
};
use fieldcraft_parallel as parallel;
use serde::Serialize;

use crate::analysis::factor_symmetric;
use crate::analysis::{
    ElementStress, GRAIN, PointResult, ROUND, Setup, StaticResult, Stats, budget, factor_error, factor_raw, ignored_dashpots, pattern,
    reduction_from, split,
};
use crate::cholesky::FactorError;
use crate::constraints::Reduction;
use crate::contact::{self, ContactResult, Interface};
use crate::ldlt::{Kind, Symmetric};
use crate::sparse::{Csr, ElementMatrix, NodeGraph, Scatter, add_block, add_dofs};
use crate::system::{Elem, Mesh, add_element_thermal_loads, loads, temperature_loads, translation_block, translations};
use crate::{Error, Limits, Result};

#[cfg(test)]
mod band_tests;
mod coupling;

use coupling::{CouplingState, FiniteCouplings, TangentPrep};

/// One Newton iteration of an increment.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, serde::Deserialize)]
pub struct Iteration {
    /// Largest residual force over the force scale, or largest residual moment over the moment
    /// scale, whichever is larger.
    pub force: f64,
    /// Largest translation of the correction over the increment's translation reference, or
    /// largest rotation over its rotation reference, whichever is larger.
    pub displacement: f64,
    /// Work of the correction against the residual over the first iteration's.
    pub energy: f64,
    /// The line search's step along the correction (1: the full Newton step).
    pub line_search: f64,
    /// Negative eigenvalues of the tangent the correction was solved with (an indefinite
    /// tangent is factored by LDLᵀ, [`crate::ldlt`]).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub negative_pivots: usize,
    /// Contact: the augmentation it belongs to (0: the increment's first solution).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub augmentation: usize,
}

fn is_zero(n: &usize) -> bool {
    *n == 0
}

/// One increment (converged, or cut back).
#[derive(Debug, Clone, PartialEq, Serialize, serde::Deserialize)]
pub struct Increment {
    /// From 1, attempts included.
    pub number: usize,
    /// The load factor reached (when converged) or attempted.
    pub load_factor: f64,
    /// Its size, as a fraction of the step.
    pub size: f64,
    pub iterations: Vec<Iteration>,
    pub converged: bool,
    /// Why it was cut back.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cutback: Option<String>,
    /// Negative eigenvalues of the tangent at the converged state (arc-length steps, which
    /// factor it for the next predictor).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub negative_pivots: usize,
    /// Contact: the times the increment was solved again with updated multipliers.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub augmentations: usize,
}

/// Where the tangent's inertia changes along an arc-length path.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CriticalKind {
    /// The load factor turns (snap-through).
    Limit,
    /// The load factor goes on: another branch crosses this one.
    Bifurcation,
}

/// A critical point of an arc-length path: the tangent's count of negative eigenvalues changes
/// between two converged states.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, serde::Deserialize)]
pub struct CriticalPoint {
    pub kind: CriticalKind,
    /// The increment whose converged state has the new count.
    pub increment: usize,
    /// For a limit point the extreme load factor of the converged states around it, for a
    /// bifurcation the last one before it.
    pub load_factor: f64,
    /// Negative eigenvalues before and after.
    pub negative_before: usize,
    pub negative_after: usize,
}

/// The motion and reaction of a reference point at the end of an increment: translations then
/// rotations, forces then moments, as [`crate::analysis::PointResult`].
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct PointFrame {
    pub displacement: [f64; 6],
    pub reaction: [f64; 6],
}

/// The displacements, reactions, stresses and contact state at the end of a converged increment.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Frame {
    pub load_factor: f64,
    /// Per node, in [`StaticResult::nodes`] order.
    pub displacement: Vec<[f64; 3]>,
    /// The reaction forces at the nodes that carry one, as (index in [`StaticResult::nodes`],
    /// force), by index; nodes left out carry none. Sparse: only supported or prescribed nodes
    /// appear, so a frame costs little beyond its displacements.
    pub reaction: Vec<(usize, [f64; 3])>,
    /// The reference points' motion and reaction, in [`StaticResult::reference_points`] order;
    /// empty without reference points.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub reference_points: Vec<PointFrame>,
    /// The stress at the increment's converged and committed state, averaged at the nodes as
    /// [`StaticResult::stress`] is (Cauchy stresses), per node in [`StaticResult::nodes`] order;
    /// empty when the step's output does not request stress or once the step's frames hold
    /// [`MAX_FIELD_VALUES`].
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub stress: Vec<[f64; 6]>,
    /// Each contact's state at the increment, as [`StaticResult::contacts`] (by name); empty
    /// without contact or once the frames hold [`MAX_FIELD_VALUES`].
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub contacts: Vec<ContactResult>,
    /// The equivalent plastic strain at the increment's converged and committed state, averaged
    /// at the nodes as [`StaticResult::plastic_strain`] is, per node in [`StaticResult::nodes`]
    /// order; empty when the step's output does not request plastic strain, no element is
    /// plastic, or once the step's frames hold [`MAX_FIELD_VALUES`].
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub plastic_strain: Vec<f64>,
    /// The same at the integration points, per element in [`StaticResult::elements`] order, as
    /// [`ElementStress::plastic_strain`] (empty for an elastic element); empty when
    /// [`Frame::plastic_strain`] is.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub element_plastic_strain: Vec<Vec<f64>>,
}

impl Frame {
    /// Whether the frame kept its stress (only with stress in the step's output, and not past
    /// [`MAX_FIELD_VALUES`]).
    pub fn has_stress(&self) -> bool {
        !self.stress.is_empty()
    }

    /// Whether the frame kept its contact states (not past [`MAX_FIELD_VALUES`], and only in a
    /// step with contact pairs).
    pub fn has_contacts(&self) -> bool {
        !self.contacts.is_empty()
    }

    /// Whether the frame kept the equivalent plastic strain (only with plastic strain in the
    /// step's output and a plastic element, and not past [`MAX_FIELD_VALUES`]).
    pub fn has_plastic_strain(&self) -> bool {
        !self.plastic_strain.is_empty()
    }

    /// The reaction force at the node of index `i` (zero when it carries none).
    pub fn reaction_at(&self, i: usize) -> [f64; 3] {
        self.reaction.binary_search_by_key(&i, |(k, _)| *k).ok().and_then(|k| self.reaction.get(k)).map_or([0.0; 3], |(_, f)| *f)
    }
}

/// Converged state at the end of a nonlinear static step, carried into any step that continues
/// from it.
#[derive(Debug, Clone, PartialEq, Default, Serialize, serde::Deserialize)]
pub struct EndState {
    /// Total displacements over all mesh and reference-point degrees of freedom.
    pub u: Vec<f64>,
    /// Committed material history (and incompatible modes) per element.
    pub committed: Vec<Vec<f64>>,
    /// Committed contact state per contact interface.
    pub contact: Vec<contact::Committed>,
    /// Total external forces at the end of the step (dead + scheduled + follower).
    pub external: Vec<f64>,
    /// Dead and scheduled load forces only at the end of the step (without follower pressures;
    /// includes linear-element thermal dead loads).
    pub dead_external: Vec<f64>,
    /// Total internal forces at the end of the step.
    pub internal: Vec<f64>,
    /// Active follower pressure magnitudes at the end of the step, by load name.
    pub follower_mags: BTreeMap<String, f64>,
    /// End-of-step nodal temperature representation `(weight_of_t_ref, offset)` per mesh node
    /// (`None` when no temperature field has acted in the chain).
    pub temperatures: Option<(Vec<f64>, Vec<f64>)>,
}

/// The increments of a nonlinear static step and the displacements after each converged one.
#[derive(Debug, Clone, PartialEq, Default, serde::Serialize, serde::Deserialize)]
pub struct History {
    pub increments: Vec<Increment>,
    /// The starting state (load factor 0), then one per converged increment while they fit
    /// [`MAX_FRAME_VALUES`].
    pub frames: Vec<Frame>,
    /// Newton iterations over the step.
    pub iterations: usize,
    /// Arc-length steps: where the tangent's inertia changes along the path.
    pub critical_points: Vec<CriticalPoint>,
    /// End state for continuing subsequent nonlinear static steps.
    pub end_state: EndState,
}

impl History {
    /// Whether frame `k` is the step's final state, whose fields the result holds itself: the
    /// last frame, with every converged increment's frame kept (none dropped at the frame cap),
    /// at the final `displacement`.
    pub fn is_final_frame(&self, k: usize, displacement: &[[f64; 3]]) -> bool {
        k.checked_add(1) == Some(self.frames.len())
            && self.increments.iter().filter(|i| i.converged).count().checked_add(1) == Some(self.frames.len())
            && self.frames.get(k).is_some_and(|f| f.displacement == displacement)
    }

    /// The load factor of every frame.
    pub fn load_factors(&self) -> Vec<f64> {
        self.frames.iter().map(|f| f.load_factor).collect()
    }
}

/// Most values the frames of one step keep (3 per node per frame for the displacements, 4 per
/// reacted node for the reactions).
pub const MAX_FRAME_VALUES: usize = 30_000_000;

/// Most values the frames of one step keep for their fields, apart from [`MAX_FRAME_VALUES`]
/// (6 per node per frame for the stress when the step's output requests it, with a plastic
/// element one per node and one per integration point of a plastic element for the plastic
/// strain when the output requests that, [`CONTACT_FRAME_VALUES`] per secondary node for each
/// contact): past it the frames keep displacements and reactions only, as many as before.
pub const MAX_FIELD_VALUES: usize = 30_000_000;

/// The values a frame keeps per secondary node of a contact: pressure, multiplier, gap and
/// status, and with friction the shear and slip vectors.
const CONTACT_FRAME_VALUES: usize = 10;

/// Line search: accept a step whose residual work is at most this fraction of the first.
const LINE_SEARCH_ACCEPT: f64 = 0.8;
/// Line search: most trial steps, and the range of the step.
const LINE_SEARCH_TRIALS: usize = 5;
const LINE_SEARCH_MIN: f64 = 0.1;
/// Most safeguarded secant-bisection trials when damping connector stop active-set cycling: each
/// trial clamps 10 % inside `[lo, hi]`, shrinking the bracket by at least 0.9 per step and
/// landing on the exact root in one secant step once both endpoints share a linear segment; 20
/// trials cover up to 6 stops per connector crossing both bounds while bounding worst-case work
/// (M. A. Crisfield, *Non-linear Finite Element Analysis of Solids and Structures*, vol. 1, Wiley
/// 1991).
const STOP_LINE_SEARCH_TRIALS: usize = 20;
/// Fallback step-halving trials when `g(1) >= 0` does not bracket a sign change: halving 6 times
/// probes down to `2^-6 = 1/64 ≈ 0.0156`, spanning below [`LINE_SEARCH_MIN`] (`0.1`) and a
/// quarter of a double increment cutback (`CUTBACK² = 1/16`) before deferring to cutback.
const STOP_HALVING_TRIALS: usize = 6;
/// Cutback factor of a failed increment, growth after fast ones and shrinking after slow ones.
const CUTBACK: f64 = 0.25;
const GROWTH: f64 = 1.5;
const SHRINK: f64 = 0.75;
const FAST_ITERATIONS: usize = 4;
const SLOW_ITERATIONS: usize = 8;
/// A force residual this fraction of its tolerance is round-off.
const ROUND_OFF: f64 = 1e-3; // unit-factors: relative to the force tolerance
/// Increments and times within this fraction of each other are the same: what is left of summing
/// increments.
const SAME_TIME: f64 = 1e-9; // unit-factors: relative to the increment
/// The smallest displacement scale, as a fraction of the model's size.
const LENGTH_FLOOR: f64 = 1e-12; // unit-factors: relative to the model's size
/// A follower load's skew stiffness above this fraction of the whole is worth a note.
const NOTABLE_ASYMMETRY: f64 = 1e-6; // unit-factors: a ratio of norms

/// A pressure on element faces (or 2D edges) that follows the deformation.
struct Follower {
    name: String,
    element: u32,
    /// Layout slots of the face's nodes, and their reference positions.
    nodes: Vec<usize>,
    xyz: Vec<[f64; 3]>,
    start_magnitude: f64,
    end_magnitude: f64,
    /// The out-of-plane extent of a 2D edge; `None` for a solid face.
    extent: Option<Extent>,
    /// The translations of its nodes (x, y, z, or x, y per node).
    dofs: Vec<usize>,
}

/// Everything an evaluation of the out-of-balance forces needs.
struct Problem<'a> {
    mesh: &'a Mesh,
    red: Reduction,
    couplings: FiniteCouplings,
    /// Starting total displacements at step fraction 0 (empty when starting undeformed).
    u0: Vec<f64>,
    /// Initial committed material history at step fraction 0.
    committed0: Vec<Vec<f64>>,
    /// Initial committed contact state at step fraction 0.
    contact0: Vec<contact::Committed>,
    /// Dead loads at λ = 0 (from the predecessor's end state; zeros when starting undeformed).
    dead_start: Vec<f64>,
    /// Dead loads at λ = 1.
    dead_end: Vec<f64>,
    /// Out-of-balance forces from the predecessor step restricted to this step's free equations
    /// (`T_fᵀ (f_int0 − f_ext0)`), ramped down as `(1 − λ)` when boundary conditions are removed.
    released_free: Vec<f64>,
    /// The dead loads with their own load path: their nonzero forces at factor 1.
    scheduled: Vec<Scheduled>,
    followers: Vec<Follower>,
    /// Springs (linear along their fixed directions), on the pattern.
    springs: Option<Csr>,
    /// Cached mesh-pattern tangent matrix: either the assembled stiffness of all constant linear
    /// elastic elements (`element_kinematics(finite, m).is_none()`), or a zero template on the
    /// mesh pattern when every element requires nonlinear evaluation.
    mesh_tangent: MeshTangent,
    /// Indices of elements evaluated per iteration (`kinematics(e).is_some()`), in label order.
    nonlinear_elements: Vec<usize>,
    /// Large-deformation kinematics.
    finite: bool,
    /// Each element's global degrees of freedom, in its matrices' order, and the kinds per node.
    element_dofs: Vec<Vec<usize>>,
    element_kinds: Vec<DofSet>,
    /// Each element's material model.
    materials: Vec<MaterialModel>,
    /// Predecessor's nodal temperature state `(weight_of_t_ref, offset)` at λ = 0, if any.
    prev_temps: Option<(Vec<f64>, Vec<f64>)>,
    /// The step's temperature field at λ = 1, per mesh node (`None` where the field leaves a
    /// node at its material's reference temperature); `None` without one.
    field: Option<Vec<Option<f64>>>,
    /// The mesh's node graph (contact extends it with the blocks of its active face pairs).
    graph: NodeGraph,
    /// The contact pairs ([`crate::contact`]).
    contacts: Vec<Interface>,
}

/// Cached mesh-pattern matrix held by [`Problem`]: replaces a duplicate zero template when linear
/// elastic elements are cached so only one mesh-pattern CSR is held in either case.
enum MeshTangent {
    /// Assembled stiffness of all constant linear elastic elements on the mesh pattern.
    Linear(Csr),
    /// Zero template on the mesh pattern when every element is evaluated nonlinearly.
    Zero(Csr),
}

impl MeshTangent {
    fn linear(&self) -> Option<&Csr> {
        match self {
            Self::Linear(k) => Some(k),
            Self::Zero(_) => None,
        }
    }

    /// Tangent seed for evaluations with no contact blocks: clones `K_lin` directly when cached,
    /// or the zero template otherwise.
    fn seed(&self) -> Csr {
        match self {
            Self::Linear(k) | Self::Zero(k) => k.clone(),
        }
    }

    /// Zero matrix on the mesh pattern (clones the cached zero template when present).
    fn zero(&self, graph: &NodeGraph, layout: &DofLayout) -> Csr {
        match self {
            Self::Zero(p) => p.clone(),
            Self::Linear(_) => graph.zero_matrix(layout),
        }
    }
}

/// A dead load with its own load path: the path and its nonzero forces at factor 1, by degree
/// of freedom.
struct Scheduled {
    path: Vec<[f64; 2]>,
    force: Vec<(usize, f64)>,
}

/// The internal and external forces at a state, and the tangent when asked for.
struct Evaluation {
    internal: Vec<f64>,
    external: Vec<f64>,
    tangent: Option<Csr>,
    /// Every element's material history at this state (committed when the increment
    /// converges).
    history: Vec<Vec<f64>>,
    /// Each contact's state.
    contact: Vec<contact::State>,
    /// Active state per connector stop (`0` = open, `1` = lower bound, `2` = upper bound).
    stop_states: Vec<u8>,
    /// Absolute relative travel `|q|` per connector stop at this state.
    stop_motions: Vec<f64>,
}

/// Why an attempt at an increment failed, when that calls for a cutback rather than an error.
#[derive(Debug)]
enum Failure {
    Cutback(String),
    Fatal(Error),
}

impl From<Error> for Failure {
    fn from(e: Error) -> Failure {
        match e {
            // An inverted element or a material that cannot take the deformation: a smaller
            // increment may avoid it.
            Error::Element { label, source: fieldcraft_fem::Error::Degenerate(m) } => Failure::Cutback(format!("element {label}: {m}")),
            Error::NotConverged(m) => Failure::Cutback(m),
            e => Failure::Fatal(e),
        }
    }
}

/// One hash of the contacts' active sets.
fn active_sets(e: &Evaluation) -> u64 {
    e.contact.iter().fold(0u64, |h, s| h.rotate_left(17) ^ s.active_set())
}

fn norm_inf(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |m, x| m.max(x.abs()))
}

/// The largest magnitudes of `v`'s translational and rotational entries (`rotation` marks the
/// rotations; entries past its end are translations): forces and moments of a force vector,
/// translations and rotations of a motion.
fn norm_inf_split(v: &[f64], rotation: &[bool]) -> (f64, f64) {
    v.iter().enumerate().fold(
        (0.0f64, 0.0f64),
        |(t, r), (i, x)| {
            if rotation.get(i).copied().unwrap_or(false) { (t, r.max(x.abs())) } else { (t.max(x.abs()), r) }
        },
    )
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// ½(K + sign Kᵀ) of a row-major m × m matrix: its symmetric (sign 1) or skew (−1) part.
fn half(k: &[f64], m: usize, sign: f64) -> Vec<f64> {
    (0..m * m).map(|i| 0.5 * (k.get(i).copied().unwrap_or(0.0) + sign * k.get((i % m) * m + i / m).copied().unwrap_or(0.0))).collect()
}

/// Add `src` into `dst`, whose pattern must be equal to or a superset of `src`'s.
fn add_csr(dst: &mut Csr, src: &Csr) -> Result<()> {
    if dst.ptr == src.ptr && dst.idx == src.idx {
        dst.val.iter_mut().zip(&src.val).for_each(|(x, v)| *x += v);
        return Ok(());
    }
    for r in 0..src.n {
        let (src_cols, src_vals) = src.row(r);
        let (da, db) = (dst.ptr.get(r).copied().unwrap_or(0), dst.ptr.get(r + 1).copied().unwrap_or(0));
        let dst_cols = dst.idx.get(da..db).ok_or_else(|| Error::Internal("pattern".into()))?;
        let dst_vals = dst.val.get_mut(da..db).ok_or_else(|| Error::Internal("pattern".into()))?;
        if dst_cols == src_cols {
            dst_vals.iter_mut().zip(src_vals).for_each(|(x, v)| *x += v);
            continue;
        }
        let mut j = 0;
        for (&sc, &sv) in src_cols.iter().zip(src_vals) {
            if sv == 0.0 {
                continue;
            }
            while dst_cols.get(j).is_some_and(|&dc| dc < sc) {
                j += 1;
            }
            if dst_cols.get(j) == Some(&sc) {
                if let Some(x) = dst_vals.get_mut(j) {
                    *x += sv;
                }
                j += 1;
            } else {
                return Err(Error::Internal("entry outside the pattern".into()));
            }
        }
    }
    Ok(())
}

/// How an element with material `material` is evaluated under `finite` geometry: total Lagrangian
/// with nonlinear geometry, small strain when its material is path-dependent, and by its constant
/// linear elastic stiffness otherwise (`None`).
fn element_kinematics(finite: bool, material: &MaterialModel) -> Option<Kinematics> {
    if finite { Some(Kinematics::Finite) } else { material.is_path_dependent().then_some(Kinematics::Small) }
}

/// Partition elements using [`element_kinematics`] into constant linear elastic ones (`None`) and
/// those evaluated per iteration (`Some`). For linear elastic elements (`f_int = K_e u_e`,
/// `tangent = K_e`, with any thermal strain already carried in the dead load vector), assemble
/// their constant stiffness matrix once on `graph` in parallel rounds and label order; otherwise
/// return a zero template on `graph`.
fn assemble_linear_stiffness(
    mesh: &Mesh,
    finite: bool,
    materials: &[MaterialModel],
    element_dofs: &[Vec<usize>],
    element_kinds: &[DofSet],
    graph: &NodeGraph,
) -> Result<(MeshTangent, Vec<usize>)> {
    let mut linear_elements = Vec::new();
    let mut nonlinear_elements = Vec::new();
    for e in 0..mesh.elements.len() {
        if materials.get(e).is_some_and(|m| element_kinematics(finite, m).is_none()) {
            linear_elements.push(e);
        } else {
            nonlinear_elements.push(e);
        }
    }
    if linear_elements.is_empty() {
        return Ok((MeshTangent::Zero(graph.zero_matrix(&mesh.layout)), nonlinear_elements));
    }
    let mut k_lin = graph.zero_matrix(&mesh.layout);
    let layout = &mesh.layout;
    for round in parallel::blocks(linear_elements.len(), ROUND) {
        let slice = linear_elements.get(round).unwrap_or_default();
        let matrices = parallel::map_grained(slice.len(), GRAIN, |i| -> Result<Matrix> {
            let e = *slice.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
            let el = mesh.elements.get(e).ok_or_else(|| Error::Internal("element index".into()))?;
            el.kernel()?.stiffness(&el.d).map_err(|err| Error::element(el.label, err))
        });
        for (&e, computed) in slice.iter().zip(matrices) {
            let ke = computed?;
            let el = mesh.elements.get(e).ok_or_else(|| Error::Internal("element index".into()))?;
            match el.reference {
                Some(_) => {
                    let dofs = element_dofs.get(e).ok_or_else(|| Error::Internal("element degrees of freedom".into()))?;
                    add_dofs(&mut k_lin, dofs, &ke.data)?;
                }
                None => {
                    let kinds = element_kinds.get(e).copied().ok_or_else(|| Error::Internal("element kinds".into()))?;
                    add_block(&mut k_lin, layout, &el.nodes, kinds, &ke.data)?;
                }
            }
        }
    }
    Ok((MeshTangent::Linear(k_lin), nonlinear_elements))
}

/// T_fᵀ K T_p (s u_p): the free equations' forces of the prescribed motions scaled by `s`.
fn prescribed_force(red: &Reduction, k: &Csr, s: f64) -> Vec<f64> {
    let jump = red.expand_scaled(&vec![0.0; red.neq()], s);
    let mut kj = vec![0.0; jump.len()];
    k.mul(&jump, &mut kj);
    red.restrict(&kj)
}

/// The out-of-balance forces over the free equations, T_fᵀ (f_ext − f_int).
fn free_residual(red: &Reduction, e: &Evaluation) -> Vec<f64> {
    let r: Vec<f64> = e.external.iter().zip(&e.internal).map(|(a, b)| a - b).collect();
    red.restrict(&r)
}

/// Trial or converged state over the free equations and coupled reference-point rotations.
#[derive(Clone)]
struct NonlinearState {
    q: Vec<f64>,
    couplings: CouplingState,
}

impl Problem<'_> {
    /// Total displacements from `state` at step load factor `lambda`, on top of the starting
    /// displacements of a continued step.
    fn expand_state(&self, state: &NonlinearState, lambda: f64) -> Vec<f64> {
        let mut u = self.couplings.expand(&state.couplings, &self.red, &state.q, lambda);
        for (x, x0) in u.iter_mut().zip(&self.u0) {
            *x += *x0;
        }
        u
    }

    /// The displacements the step starts from: the predecessor's, or zero.
    fn start_displacement(&self) -> Vec<f64> {
        if self.u0.is_empty() { vec![0.0; self.mesh.dofs()] } else { self.u0.clone() }
    }

    /// The out-of-balance forces over the free equations at load factor `lambda`, including the
    /// relaxing reaction of any boundary conditions removed from a predecessor step.
    fn free_residual_at(&self, e: &Evaluation, lambda: f64) -> Vec<f64> {
        let mut out = free_residual(&self.red, e);
        let scale = 1.0 - lambda;
        for (x, rf) in out.iter_mut().zip(&self.released_free) {
            *x += scale * *rf;
        }
        out
    }

    fn advance_state(&self, state: &NonlinearState, dq: &[f64], s: f64, lambda: f64) -> NonlinearState {
        NonlinearState {
            q: state.q.iter().zip(dq).map(|(a, b)| a + s * b).collect(),
            couplings: self.couplings.advance(&state.couplings, &self.red, dq, s, lambda),
        }
    }

    fn diff_state(&self, from: &NonlinearState, to: &NonlinearState) -> Vec<f64> {
        let mut dq: Vec<f64> = to.q.iter().zip(&from.q).map(|(a, b)| a - b).collect();
        self.couplings.diff_rotations(&from.couplings, &to.couplings, &self.red, &mut dq);
        dq
    }

    /// Nodal displacements of an element (3 per node for solids, 2 for 2D elements).
    fn element_vector(&self, e: usize, u: &[f64]) -> Vec<f64> {
        self.element_dofs.get(e).map(|dofs| dofs.iter().map(|d| u.get(*d).copied().unwrap_or(0.0)).collect()).unwrap_or_default()
    }

    /// How element `e` is evaluated: total Lagrangian with nonlinear geometry, with small
    /// strain when its material is inelastic, and by its linear stiffness otherwise (`None`).
    fn kinematics(&self, e: usize) -> Option<Kinematics> {
        self.materials.get(e).and_then(|m| element_kinematics(self.finite, m))
    }

    /// The temperatures of element `e` at load factor λ, interpolating from the predecessor's
    /// end temperatures (the reference temperature without one) to the step's field (J2
    /// Johnson–Cook softening and thermal strain): the material's expansion and reference
    /// temperature, or no expansion from the Johnson–Cook room temperature; `None` without a
    /// field (or predecessor temperatures) or for a material neither affects.
    fn temperature(&self, e: usize, lambda: f64) -> Option<Temperature> {
        if self.field.is_none() && self.prev_temps.is_none() {
            return None;
        }
        let el = self.mesh.elements.get(e)?;
        let softens = el.plastic.as_ref().is_some_and(|j2| j2.is_temperature_dependent());
        let (alpha, reference) = match el.expansion {
            Some(x) => x,
            None if softens => ([0.0; 3], el.plastic.as_ref().map_or(0.0, |j2| j2.initial_temperature())),
            None => return None,
        };
        let nodal: Vec<f64> = el
            .nodes
            .iter()
            .map(|n| {
                let start = match &self.prev_temps {
                    Some((w, o)) => w.get(*n).copied().unwrap_or(1.0) * reference + o.get(*n).copied().unwrap_or(0.0),
                    None => reference,
                };
                let end = self.field.as_ref().and_then(|f| f.get(*n).copied().flatten()).unwrap_or(reference);
                (1.0 - lambda) * start + lambda * end
            })
            .collect();
        (softens || nodal.iter().any(|t| *t != reference)).then_some(Temperature { alpha, reference, nodal })
    }

    /// End-of-step nodal temperature representation `(weight_of_t_ref, offset)` at final `lambda`.
    fn end_temperatures(&self, lambda: f64) -> Option<(Vec<f64>, Vec<f64>)> {
        if self.prev_temps.is_none() && self.field.is_none() {
            return None;
        }
        let n = self.mesh.labels.len();
        let mut weights = Vec::with_capacity(n);
        let mut offsets = Vec::with_capacity(n);
        for i in 0..n {
            let (w0, o0) = match &self.prev_temps {
                Some((w, o)) => (w.get(i).copied().unwrap_or(1.0), o.get(i).copied().unwrap_or(0.0)),
                None => (1.0, 0.0),
            };
            let (w1, o1) = match self.field.as_ref().and_then(|f| f.get(i).copied().flatten()) {
                Some(t) => (0.0, t),
                None => (1.0, 0.0),
            };
            weights.push((1.0 - lambda) * w0 + lambda * w1);
            offsets.push((1.0 - lambda) * o0 + lambda * o1);
        }
        // Every node at its material's reference temperature again: no temperature state to carry.
        if weights.iter().all(|w| *w == 1.0) && offsets.iter().all(|o| *o == 0.0) {
            return None;
        }
        Some((weights, offsets))
    }

    /// Internal forces and the tangent of element `e` at displacements `u` (all degrees of
    /// freedom) and load factor λ.
    fn element(&self, e: usize, u: &[f64], lambda: f64, tangent: bool, committed: &[f64]) -> Result<(Vec<f64>, Option<Matrix>, Vec<f64>)> {
        let el = self.mesh.elements.get(e).ok_or_else(|| Error::Internal("element index".into()))?;
        let at = |err| Error::element(el.label, err);
        let ue = self.element_vector(e, u);
        let kernel = el.kernel()?;
        let kin = self.kinematics(e).ok_or_else(|| Error::Internal("linear elastic element evaluated outside cached linear stiffness".into()))?;
        let material = self.materials.get(e).ok_or_else(|| Error::Internal("element material".into()))?;
        let mut updated = committed.to_vec();
        let (nodal, reference) = split_reference(el, &ue);
        let r =
            kernel.nonlinear(material, nodal, reference, kin, self.temperature(e, lambda).as_ref(), committed, &mut updated, tangent).map_err(at)?;
        Ok((r.force, r.tangent, updated))
    }

    /// The forces of a follower pressure at pressure `p` (on [`Follower::dofs`]) and its load
    /// stiffness (full, not symmetric).
    fn follower_at(&self, f: &Follower, u: &[f64], p: f64) -> Result<(Vec<f64>, Vec<f64>)> {
        let at = |err| Error::element(f.element, err);
        let ue: Vec<f64> = f.dofs.iter().map(|d| u.get(*d).copied().unwrap_or(0.0)).collect();
        let (force, k) = match f.extent {
            None => {
                let (force, k) = face::follower_pressure(&f.xyz, ue.as_chunks::<3>().0, p).map_err(at)?;
                (force.into_iter().flatten().collect(), k)
            }
            Some(extent) => {
                let (force, k) = face::follower_edge_pressure(&f.xyz, ue.as_chunks::<2>().0, extent, p).map_err(at)?;
                (force.into_iter().flatten().collect(), k)
            }
        };
        Ok((force, k))
    }

    /// The forces of a follower pressure at λ (on [`Follower::dofs`]) and its load stiffness
    /// (full, not symmetric).
    fn follower(&self, f: &Follower, u: &[f64], lambda: f64) -> Result<(Vec<f64>, Vec<f64>)> {
        let p = (1.0 - lambda) * f.start_magnitude + lambda * f.end_magnitude;
        self.follower_at(f, u, p)
    }

    /// Dead and scheduled load vector at load factor λ (without follower pressures).
    fn evaluate_dead(&self, lambda: f64) -> Vec<f64> {
        let mut external: Vec<f64> = self.dead_start.iter().zip(&self.dead_end).map(|(a, b)| (1.0 - lambda) * a + lambda * b).collect();
        // With scheduled loads the step has no load path of its own, so λ is the step fraction.
        for s in &self.scheduled {
            let factor = curve_value(&s.path, lambda);
            for (d, v) in &s.force {
                if let Some(x) = external.get_mut(*d) {
                    *x += factor * v;
                }
            }
        }
        external
    }

    /// The forces at displacements `u` and load factor λ, and the tangent (symmetric part of the
    /// load stiffness included) when `tangent`.
    /// `contact` is each contact's state at the last converged increment (augmented Lagrange
    /// multipliers, friction tractions; none: zero) and `reference` the displacements there (the
    /// start of the friction's slip increment; none: zero).
    #[allow(clippy::too_many_arguments)]
    fn evaluate(
        &self,
        u: &[f64],
        lambda: f64,
        tangent: bool,
        committed: &[Vec<f64>],
        contact: &[contact::Committed],
        reference: &[f64],
        band: f64,
        stop_band: f64,
        stop_scale: &[f64],
    ) -> Result<Evaluation> {
        let layout = &self.mesh.layout;
        let n = u.len();
        let mut internal = vec![0.0; n];
        // Contact first: its face pairs extend the tangent's pattern.
        let mut blocks = contact::Blocks::new();
        let mut states = Vec::with_capacity(self.contacts.len());
        for (i, c) in self.contacts.iter().enumerate() {
            let empty = contact::Committed::default();
            states.push(c.evaluate(self.mesh, u, reference, contact.get(i).unwrap_or(&empty), band, tangent, &mut internal, &mut blocks)?);
        }
        let linear_k_seeded = blocks.is_empty() && self.mesh_tangent.linear().is_some();
        let mut k = tangent.then(|| {
            if blocks.is_empty() {
                self.mesh_tangent.seed()
            } else {
                self.graph.with_blocks(blocks.iter().map(|(nodes, _)| nodes.as_slice())).zero_matrix(layout)
            }
        });
        if let Some(k) = k.as_mut() {
            // Contact blocks are over X, Y and Z per node; a 2D model keeps the in-plane rows.
            let kinds = self.mesh.translation_kinds();
            for (nodes, data) in &blocks {
                add_block(k, layout, nodes, kinds, &translation_block(data, nodes.len(), kinds))?;
            }
        }
        let mut history: Vec<Vec<f64>> = if self.mesh_tangent.linear().is_some() {
            (0..self.mesh.elements.len())
                .map(|e| if self.kinematics(e).is_none() { committed.get(e).cloned().unwrap_or_default() } else { Vec::new() })
                .collect()
        } else {
            vec![Vec::new(); self.mesh.elements.len()]
        };
        if !self.nonlinear_elements.is_empty() {
            let mut scatter = k.as_ref().map(|_| Scatter::new(layout.slots()));
            for round in parallel::blocks(self.nonlinear_elements.len(), ROUND) {
                let slice = self.nonlinear_elements.get(round).unwrap_or_default();
                let computed: Vec<_> = parallel::map_grained(slice.len(), GRAIN, |i| {
                    let e = *slice.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
                    self.element(e, u, lambda, tangent, committed.get(e).map(Vec::as_slice).unwrap_or_default())
                })
                .into_iter()
                .collect::<Result<_>>()?;
                let mut tangents = Vec::with_capacity(if k.is_some() { computed.len() } else { 0 });
                for (&e, (f, ke, updated)) in slice.iter().zip(computed) {
                    if let Some(slot) = history.get_mut(e) {
                        *slot = updated;
                    }
                    if self.mesh.elements.get(e).is_none() {
                        return Err(Error::Internal("element index".into()));
                    }
                    for (d, v) in self.element_dofs.get(e).into_iter().flatten().zip(&f) {
                        if let Some(x) = internal.get_mut(*d) {
                            *x += v;
                        }
                    }
                    if let Some(ke) = ke {
                        tangents.push((e, ke));
                    }
                }
                if let (Some(k), Some(scatter)) = (k.as_mut(), scatter.as_mut()) {
                    let entries: Vec<ElementMatrix<'_>> = tangents
                        .iter()
                        .map(|(e, ke)| {
                            let el = self.mesh.elements.get(*e).ok_or_else(|| Error::Internal("element index".into()))?;
                            match el.reference {
                                Some(_) => {
                                    let dofs = self.element_dofs.get(*e).ok_or_else(|| Error::Internal("element degrees of freedom".into()))?;
                                    Ok(ElementMatrix::Dofs { dofs, data: &ke.data })
                                }
                                None => {
                                    let kinds = self.element_kinds.get(*e).copied().ok_or_else(|| Error::Internal("element kinds".into()))?;
                                    Ok(ElementMatrix::Block { nodes: &el.nodes, kinds, data: &ke.data })
                                }
                            }
                        })
                        .collect::<Result<_>>()?;
                    scatter.add(k, layout, &entries)?;
                }
            }
        }
        // Evaluating `(Σ_e K_e)·u` via CSR `mul_add` changes the floating-point summation order
        // relative to element-by-element `Σ_e (K_e u_e)` (differing only within summation
        // rounding), while remaining bit-identical across thread counts because each CSR row sums
        // in sorted column order.
        if let Some(k_lin) = self.mesh_tangent.linear() {
            k_lin.mul_add(u, &mut internal);
            if !linear_k_seeded && let Some(k) = k.as_mut() {
                add_csr(k, k_lin)?;
            }
        }
        if let Some(s) = &self.springs {
            s.mul_add(u, &mut internal);
            // On the mesh's pattern, which contact may have extended.
            if let Some(k) = k.as_mut() {
                add_csr(k, s)?;
            }
        }
        let (stop_states, stop_motions) = if self.mesh.discrete.stops.is_empty() {
            (Vec::new(), Vec::new())
        } else {
            self.mesh.discrete.evaluate_stops(u, stop_band, stop_scale, k.as_mut(), &mut internal)?
        };
        let mut external = self.evaluate_dead(lambda);
        for f in &self.followers {
            let (force, kl) = self.follower(f, u, lambda)?;
            for (d, v) in f.dofs.iter().zip(&force) {
                if let Some(x) = external.get_mut(*d) {
                    *x += v;
                }
            }
            if let Some(k) = k.as_mut() {
                add_block(k, layout, &f.nodes, self.mesh.translation_kinds(), &half(&kl, f.dofs.len(), 1.0))?;
            }
        }
        if internal.iter().chain(&external).any(|v| !v.is_finite()) {
            return Err(Error::NotConverged("the forces are not finite".into()));
        }
        Ok(Evaluation { internal, external, tangent: k, history, contact: states, stop_states, stop_motions })
    }

    /// ∂f_ext/∂λ at displacements `u` (dead loads and follower pressures on the current faces).
    fn reference_load(&self, u: &[f64]) -> Result<Vec<f64>> {
        let mut external: Vec<f64> = self.dead_end.iter().zip(&self.dead_start).map(|(b, a)| b - a).collect();
        for f in &self.followers {
            let (force, _) = self.follower_at(f, u, f.end_magnitude - f.start_magnitude)?;
            for (d, v) in f.dofs.iter().zip(&force) {
                if let Some(x) = external.get_mut(*d) {
                    *x += v;
                }
            }
        }
        Ok(external)
    }

    /// The size of the follower load stiffness's skew part relative to the whole, over the free
    /// degrees of freedom (Frobenius norms), at `u` and λ; `None` without followers.
    fn follower_asymmetry(&self, u: &[f64], lambda: f64) -> Result<Option<f64>> {
        if self.followers.is_empty() {
            return Ok(None);
        }
        let layout = &self.mesh.layout;
        let base = self.mesh_tangent.zero(&self.graph, layout);
        let (mut skew, mut whole) = (base.clone(), base);
        for f in &self.followers {
            let (_, kl) = self.follower(f, u, lambda)?;
            add_block(&mut skew, layout, &f.nodes, self.mesh.translation_kinds(), &half(&kl, f.dofs.len(), -1.0))?;
            add_block(&mut whole, layout, &f.nodes, self.mesh.translation_kinds(), &kl)?;
        }
        let mut free = vec![false; skew.n];
        for d in &self.red.eq_dof {
            if let Some(x) = free.get_mut(*d) {
                *x = true;
            }
        }
        let norm = |a: &Csr| -> f64 {
            let mut sum = 0.0;
            for r in (0..a.n).filter(|r| free.get(*r).copied().unwrap_or(false)) {
                let (cols, vals) = a.row(r);
                for (c, v) in cols.iter().zip(vals) {
                    if free.get(*c).copied().unwrap_or(false) {
                        sum += v * v;
                    }
                }
            }
            sum.sqrt()
        };
        let total = norm(&whole);
        Ok((total > 0.0).then(|| norm(&skew) / total))
    }
}

/// Mutable state of the Newton loop over the step.
struct Run<'a> {
    problem: Problem<'a>,
    settings: &'a NonlinearStatic,
    limits: &'a Limits,
    /// The largest force seen so far (∞-norm over the translations), and the round-off floor of
    /// the force scale.
    force_scale: f64,
    force_floor: Option<f64>,
    /// The largest moment seen so far (∞-norm over the rotations) and its round-off floor when
    /// no characteristic length relates forces and moments ([`Run::moment_scale`]).
    moment_scale: f64,
    moment_floor: f64,
    /// Characteristic length relating moments to forces and rotations to translations: the
    /// bounding-box diagonal when the model has geometric span, or the elastic radius of gyration
    /// `√(mean_kr / mean_kt)` when a zero-span model has both translational and rotational free
    /// DOFs; `None` for a zero-span single-kind model (all translations or all rotations).
    length: Option<f64>,
    /// Which degrees of freedom are rotations (reference points' today; their forces are
    /// moments), over every degree of freedom and over the free equations: the convergence
    /// tests measure them apart from the translations.
    rotation: Vec<bool>,
    rotation_eq: Vec<bool>,
    /// The largest prescribed translation and rotation at load factor 1.
    prescribed: (f64, f64),
    iterations: usize,
    factor_entries: usize,
    /// Every element's material history at the end of the last converged increment
    /// (integration points × the material's history length).
    committed: Vec<Vec<f64>>,
    /// Committed finite-rotation coupling state at the end of the last converged increment.
    couplings_committed: CouplingState,
    /// How the undeformed model's tangent factors (Cholesky), once asked.
    undeformed: Option<std::result::Result<(), FactorError>>,
    /// The contacts' multipliers per secondary node (the last converged increment's, or the
    /// current augmentation's), and the augmentations over the step.
    contact: Vec<contact::Committed>,
    /// The displacements of the last converged increment (all degrees of freedom).
    reference: Vec<f64>,
    /// The band of the engaged contact nodes ([`contact::ENGAGED_BAND`] once an increment's
    /// active set has chattered, through that increment's retries and augmentations; else 0).
    band: f64,
    /// Grazing-tangent stabilization band for connector stops after chattering
    /// ([`contact::ENGAGED_BAND`], cleared on increment commit).
    stop_band: f64,
    /// Largest observed `|q|` per connector stop in the current increment (for scale-invariant
    /// grazing bands on zero-gap or zero-bound stops; cleared on increment commit).
    stop_scale: Vec<f64>,
    augmentations: usize,
    /// The augmentation being solved in the current increment.
    augmentation: usize,
    /// The largest force and moment of the converged states (contact's scales,
    /// [`Run::residual`]).
    converged_scale: f64,
    converged_moment: f64,
}

/// The outcome of a converged increment.
struct Converged {
    state: NonlinearState,
    evaluation: Evaluation,
    /// The work of the increment's first correction (the energy criterion's reference).
    energy: Option<f64>,
}

impl Run<'_> {
    /// Commit a fully converged load-control increment, after its contact augmentations.
    fn commit_increment(&mut self, state: &NonlinearState, lambda: f64, evaluation: &Evaluation) {
        self.committed.clone_from(&evaluation.history);
        self.couplings_committed.clone_from(&state.couplings);
        for (l, s) in self.contact.iter_mut().zip(&evaluation.contact) {
            l.commit(s);
        }
        self.problem.couplings.sync_reduction(&state.couplings, &mut self.problem.red);
        self.reference = self.problem.expand_state(state, lambda);
        let (external, external_moment) = norm_inf_split(&evaluation.external, &self.rotation);
        let (internal, internal_moment) = norm_inf_split(&evaluation.internal, &self.rotation);
        self.converged_scale = self.converged_scale.max(external).max(internal);
        self.converged_moment = self.converged_moment.max(external_moment).max(internal_moment);
        // A near-open node has no force but keeps a penalty tangent while the band is active.
        // That temporary anti-chatter aid must not poison a later increment's predictor/Newton
        // tangent. Only clear it after this increment and every augmentation have committed.
        self.band = 0.0;
        self.stop_band = 0.0;
        self.stop_scale.fill(0.0);
    }

    /// The residual over the free equations, T_fᵀ (f_ext − f_int), and the force scale.
    ///
    /// With contact or connector stops a trial state can be far from equilibrium (a body pressed
    /// deep into another or past a stiff travel stop before the active set settles, its penalty
    /// forces huge), so the scale is not the largest force of every trial but that of the
    /// converged states, the loads and the current state.
    fn residual(&mut self, e: &Evaluation, lambda: f64) -> Vec<f64> {
        let (external, external_moment) = norm_inf_split(&e.external, &self.rotation);
        let (internal, internal_moment) = norm_inf_split(&e.internal, &self.rotation);
        let (current, moment) = (external.max(internal), external_moment.max(internal_moment));
        if self.problem.contacts.is_empty() && self.problem.mesh.discrete.stops.is_empty() {
            self.force_scale = self.force_scale.max(current);
            self.moment_scale = self.moment_scale.max(moment);
        } else {
            self.force_scale = self.converged_scale.max(current);
            self.moment_scale = self.converged_moment.max(moment);
        }
        self.problem.free_residual_at(e, lambda)
    }

    /// The round-off floor of the force and moment scales, from the first tangent's diagonal.
    ///
    /// With a geometric size `L` (`self.length == Some(L)`), translational diagonals and
    /// rotational diagonals over `L²` form one mean stiffness giving `10⁻⁸ · mean · L`. On a
    /// zero-span model (`self.length == None`, e.g. a single or coincident reference-point
    /// model), no arbitrary length is invented: if both translational and rotational free DOFs
    /// exist, their stiffness ratio gives the unit-invariant elastic length
    /// `L_k = √(mean_kr / mean_kt)` and force floor `10⁻⁸ · √(mean_kt · mean_kr)`; otherwise
    /// forces and moments keep independent scales with no cross-coupling length.
    fn seed_force_floor(&mut self, kff: &Csr) {
        if self.force_floor.is_some() {
            return;
        }
        let diagonal = kff.diagonal();
        match self.length {
            Some(length) => {
                let lever = length * length;
                let sum: f64 = diagonal.iter().zip(&self.rotation_eq).map(|(d, &is_rot)| if is_rot { d.abs() / lever } else { d.abs() }).sum();
                let mean = sum / diagonal.len().max(1) as f64;
                self.force_floor = Some(1e-8 * mean * length);
            }
            None => {
                let (mut trans_sum, mut trans_count) = (0.0, 0usize);
                let (mut rot_sum, mut rot_count) = (0.0, 0usize);
                for (&d, &is_rot) in diagonal.iter().zip(&self.rotation_eq) {
                    if is_rot {
                        rot_sum += d.abs();
                        rot_count += 1;
                    } else {
                        trans_sum += d.abs();
                        trans_count += 1;
                    }
                }
                if trans_count > 0 && trans_sum > 0.0 && rot_count > 0 && rot_sum > 0.0 {
                    let mean_t = trans_sum / trans_count as f64;
                    let mean_r = rot_sum / rot_count as f64;
                    let elastic_length = mean_r.sqrt() / mean_t.sqrt();
                    if elastic_length.is_finite() && elastic_length > 0.0 {
                        self.length = Some(elastic_length);
                        self.force_floor = Some(1e-8 * mean_t.sqrt() * mean_r.sqrt());
                        return;
                    }
                }
                self.force_floor = Some(0.0);
                if rot_count > 0 && rot_sum > 0.0 {
                    self.moment_floor = 1e-8 * (rot_sum / rot_count as f64);
                }
            }
        }
    }

    /// The force scale: the largest force seen, at least the round-off floor.
    fn scale(&self) -> f64 {
        let scaled = match self.force_floor {
            Some(floor) => self.force_scale.max(floor),
            None => self.force_scale,
        };
        scaled.max(f64::MIN_POSITIVE)
    }

    /// The moment scale: the largest moment seen, at least the force scale times the
    /// characteristic length when one exists, or the rotational stiffness floor otherwise.
    fn moment_scale(&self) -> f64 {
        let floor = match self.length {
            Some(length) => self.scale() * length,
            None => self.moment_floor,
        };
        self.moment_scale.max(floor).max(f64::MIN_POSITIVE)
    }

    /// The force criterion's measure of a residual over the free equations: its largest force
    /// over the force scale or its largest moment over the moment scale, whichever is larger.
    fn force_measure(&self, r: &[f64]) -> f64 {
        let (force, moment) = norm_inf_split(r, &self.rotation_eq);
        let f_measure = if force > 0.0 { force / self.scale() } else { 0.0 };
        let m_measure = if moment > 0.0 { moment / self.moment_scale() } else { 0.0 };
        f_measure.max(m_measure)
    }

    /// Whether a residual's forces are within `fraction` of the force scale and its moments
    /// within `fraction` of the moment scale.
    fn force_within(&self, r: &[f64], fraction: f64) -> bool {
        let (force, moment) = norm_inf_split(r, &self.rotation_eq);
        force <= fraction * self.scale() && moment <= fraction * self.moment_scale()
    }

    /// The displacement criterion's references from the largest translation and rotation of
    /// the increment so far: with a characteristic length `L`, a translation's is at least
    /// `10⁻¹² L` and a rotation's at least that translation over `L`; without one, translations
    /// and rotations use their own independent references (`10⁻¹² · |u_ref|` and `10⁻¹²` rad).
    fn motion_references(&self, translation: f64, rotation: f64) -> (f64, f64) {
        match self.length {
            Some(length) => {
                let t = translation.max(LENGTH_FLOOR * length);
                (t, rotation.max(t / length))
            }
            None => {
                let (ref_t, _) = norm_inf_split(&self.reference, &self.rotation);
                (translation.max(LENGTH_FLOOR * ref_t), rotation.max(LENGTH_FLOOR))
            }
        }
    }

    /// The displacement criterion's measure of the correction `s · dq`: its largest translation
    /// over the translation reference or its largest rotation over the rotation reference,
    /// whichever is larger.
    fn correction_measure(&self, dq: &[f64], s: f64, (translation, rotation): (f64, f64)) -> f64 {
        let (t, r) = norm_inf_split(dq, &self.rotation_eq);
        let t_measure = if t > 0.0 { if translation > 0.0 { s * t / translation } else { f64::INFINITY } } else { 0.0 };
        let r_measure = if r > 0.0 { if rotation > 0.0 { s * r / rotation } else { f64::INFINITY } } else { 0.0 };
        t_measure.max(r_measure)
    }

    fn state(&mut self, state: &NonlinearState, lambda: f64, tangent: bool) -> std::result::Result<Evaluation, Failure> {
        self.problem.couplings.sync_reduction(&state.couplings, &mut self.problem.red);
        let u = self.problem.expand_state(state, lambda);
        let eval = self.problem.evaluate(
            &u,
            lambda,
            tangent,
            &self.committed,
            &self.contact,
            &self.reference,
            self.band,
            self.stop_band,
            &self.stop_scale,
        )?;
        for (scale, &motion) in self.stop_scale.iter_mut().zip(&eval.stop_motions) {
            if motion.is_finite() {
                *scale = scale.max(motion);
            }
        }
        Ok(eval)
    }

    /// How the tangent of the undeformed, unloaded model factors (Cholesky): a first tangent
    /// that is not positive definite, at a state the first increment has already strained, is
    /// then the material or the geometry, not a model that can move freely (this error).
    fn undeformed(&mut self) -> std::result::Result<std::result::Result<(), FactorError>, Failure> {
        if let Some(u) = &self.undeformed {
            return Ok(u.clone());
        }
        let identity = CouplingState::identity(self.problem.couplings.items.len());
        self.problem.couplings.sync_reduction(&identity, &mut self.problem.red);
        let start = self.problem.start_displacement();
        let mut e = self.problem.evaluate(&start, 0.0, true, &self.problem.committed0, &self.problem.contact0, &start, 0.0, 0.0, &[])?;
        let k = e.tangent.take().ok_or_else(|| Failure::Fatal(Error::Internal("tangent".into())))?;
        let [kff] = self.problem.red.reduce([&k])?;
        // A state inherited from an earlier step is an equilibrium, possibly past a limit point:
        // its tangent may be indefinite, and only a singular one is a model that can move freely.
        let u = if self.problem.u0.is_empty() {
            factor_raw(&kff, self.limits).map(|_| ())
        } else {
            factor_symmetric(&kff, self.limits, Kind::Auto).map(|_| ())
        };
        self.undeformed = Some(u.clone());
        Ok(u)
    }

    /// Factor a tangent: Cholesky, or LDLᵀ when it is not positive definite (an indefinite
    /// tangent: a strained mixed element, an unstable material, a state past a limit or
    /// bifurcation point; Newton proceeds on it and the result counts its negative pivots). A
    /// model that can move freely is an error at its first tangent; a singular tangent later
    /// is a cutback.
    fn factor(&mut self, kff: &Csr, first: bool) -> std::result::Result<Symmetric, Failure> {
        let free_motion = |run: &mut Self| -> std::result::Result<Option<Error>, Failure> {
            if !first {
                return Ok(None);
            }
            Ok(match run.undeformed()? {
                Err(e @ (FactorError::NotPositiveDefinite { .. } | FactorError::Singular { .. })) => {
                    Some(factor_error(e, run.problem.mesh, &run.problem.red))
                }
                _ => None,
            })
        };
        match factor_symmetric(kff, self.limits, Kind::Auto) {
            Ok(f @ Symmetric::Cholesky(_)) => Ok(f),
            Ok(f) => match free_motion(self)? {
                Some(e) => Err(Failure::Fatal(e)),
                None => Ok(f),
            },
            Err(FactorError::NotPositiveDefinite { .. } | FactorError::Singular { .. }) => match free_motion(self)? {
                Some(e) => Err(Failure::Fatal(e)),
                None => Err(Failure::Cutback("the tangent stiffness is singular (a limit point or bifurcation, or an unstable material)".into())),
            },
            Err(e) => Err(Failure::Fatal(factor_error(e, self.problem.mesh, &self.problem.red))),
        }
    }

    /// Reduce, add symmetric coupling geometric stiffness, factor `kff`, and prepare Woodbury skew
    /// corrections for `state`.
    fn assemble_and_factor(
        &mut self,
        state: &NonlinearState,
        eval: &mut Evaluation,
        first: bool,
    ) -> std::result::Result<(Symmetric, TangentPrep), Failure> {
        let k = eval.tangent.take().ok_or_else(|| Failure::Fatal(Error::Internal("tangent".into())))?;
        let out_of_balance: Vec<f64> = eval.internal.iter().zip(&eval.external).map(|(a, b)| a - b).collect();
        let (sym_entries, skew_blocks) = self.problem.couplings.geometric_stiffness(&state.couplings, &self.problem.red, &out_of_balance);
        let [mut kff] = self.problem.red.reduce([&k])?;
        drop(k);
        crate::sparse::add_entries_expanding(&mut kff, &sym_entries)?;
        if first {
            self.seed_force_floor(&kff);
        }
        let factor = self.factor(&kff, first)?;
        self.factor_entries = factor.entries();
        let Some(prep) = TangentPrep::new(&factor, self.problem.red.neq(), &skew_blocks, self.problem.red.max_bytes())? else {
            return Err(Failure::Cutback("the tangent stiffness is singular (coupling geometric stiffness)".into()));
        };
        Ok((factor, prep))
    }

    /// The tangent predictor of an increment from the converged `state0` at load factor `from` to
    /// `to`, and its work δq · r (the increment's reference for the energy criterion, since the
    /// Newton iterations after it only correct it): one linear solve with the tangent of the converged state for the change of the
    /// loads and of the prescribed displacements, K δq = T_fᵀ (f_ext(to) − f_int(u₀) − K T_p Δλ u_p).
    /// It spreads a prescribed motion into the interior before the material sees it, which a
    /// path-dependent material needs: started from the boundary's jump alone, the elements next
    /// to it would flow plastically far beyond the solution. `None` when the tangent cannot be
    /// factored (the increment then starts from `state0`).
    fn tangent_predictor(&mut self, state0: &NonlinearState, from: f64, to: f64) -> std::result::Result<Option<(NonlinearState, f64)>, Failure> {
        self.problem.couplings.sync_reduction(&state0.couplings, &mut self.problem.red);
        let u0 = self.problem.expand_state(state0, from);
        let mut e =
            self.problem.evaluate(&u0, to, true, &self.committed, &self.contact, &self.reference, self.band, self.stop_band, &self.stop_scale)?;
        let k = e.tangent.take().ok_or_else(|| Failure::Fatal(Error::Internal("tangent".into())))?;
        let rf: Vec<f64> =
            self.problem.free_residual_at(&e, to).iter().zip(prescribed_force(&self.problem.red, &k, to - from)).map(|(a, b)| a - b).collect();
        let out_of_balance: Vec<f64> = e.internal.iter().zip(&e.external).map(|(a, b)| a - b).collect();
        let (sym_entries, skew_blocks) = self.problem.couplings.geometric_stiffness(&state0.couplings, &self.problem.red, &out_of_balance);
        let [mut kff] = self.problem.red.reduce([&k])?;
        drop(k);
        crate::sparse::add_entries_expanding(&mut kff, &sym_entries)?;
        let chol = match factor_raw(&kff, self.limits) {
            Ok(chol) => chol,
            Err(FactorError::Cancelled) => return Err(Failure::Fatal(fieldcraft_model::Error::Cancelled.into())),
            Err(_) => return Ok(None),
        };
        let factor = Symmetric::Cholesky(chol);
        let Some(prep) = TangentPrep::new(&factor, self.problem.red.neq(), &skew_blocks, self.problem.red.max_bytes())? else {
            return Ok(None);
        };
        let mut dq = rf.clone();
        prep.solve(&factor, &mut dq)?;
        let energy = dot(&dq, &rf).abs();
        Ok(dq.iter().all(|v| v.is_finite()).then(|| (self.problem.advance_state(state0, &dq, 1.0, to), energy)))
    }

    /// Newton iterations from the converged `state0` (at the previous load factor) to load factor
    /// `lambda`.
    fn increment(
        &mut self,
        state0: &NonlinearState,
        predictor: Option<&NonlinearState>,
        predicted_energy: Option<f64>,
        lambda: f64,
        size: f64,
        iterations: &mut Vec<Iteration>,
    ) -> std::result::Result<Converged, Failure> {
        let tol = self.settings.tolerances;
        let base_state = NonlinearState { q: state0.q.clone(), couplings: self.problem.couplings.with_lambda(&state0.couplings, lambda) };
        // Start from the extrapolated predictor when it is a valid state, else from base_state.
        let start = predictor.map(|p| self.state(p, lambda, true).map(|e| (p.clone(), e, true)));
        let (mut current, mut eval, used_predictor) = match start {
            Some(Ok(s)) => s,
            Some(Err(Failure::Fatal(e))) => return Err(Failure::Fatal(e)),
            Some(Err(Failure::Cutback(_))) | None => (base_state.clone(), self.state(&base_state, lambda, true)?, false),
        };
        let mut r = self.residual(&eval, lambda);
        // An increment that starts within the force tolerance (a predictor that already solved it)
        // has only round-off left for the energy criterion to measure against: it is waived.
        let started_converged = self.force_floor.is_some() && self.force_within(&r, tol.force);
        let prescribed = (size * self.prescribed.0, size * self.prescribed.1);
        // The energy criterion's reference: the first correction's work, or the tangent
        // predictor's when the increment started from one that is still in use.
        let mut first_energy: Option<f64> = predicted_energy.filter(|_| used_predictor);
        let mut history: Vec<f64> = Vec::new();
        // Contact: the active sets of the iterations, and how often they went back to the one
        // before the last (chattering).
        let mut sets = (None, active_sets(&eval));
        let mut flips = 0usize;
        // Connector stops: visited active sets so an oscillating full step triggers bracketed damping.
        let has_stops = !self.problem.mesh.discrete.stops.is_empty();
        let mut seen_stop_sets: Vec<Vec<u8>> = if has_stops { vec![eval.stop_states.clone()] } else { Vec::new() };
        let mut prev_stop_set: Vec<u8> = if has_stops { eval.stop_states.clone() } else { Vec::new() };
        let mut stop_flips = 0usize;
        let max_iterations = usize::try_from(self.settings.max_iterations).unwrap_or(usize::MAX);
        for _ in 0..max_iterations {
            fieldcraft_model::progress::check().map_err(Error::from)?;
            // The round-off rule: nothing left to correct.
            if self.force_within(&r, ROUND_OFF * tol.force) && self.force_floor.is_some() {
                return Ok(Converged { state: current, evaluation: eval, energy: first_energy });
            }
            if self.iterations >= self.limits.max_newton_iterations {
                return Err(Failure::Fatal(Error::Limit(format!(
                    "the step took {} Newton iterations, the limit (raise max_newton_iterations or loosen the tolerances)",
                    self.iterations
                ))));
            }
            self.iterations += 1;
            let first = self.force_floor.is_none();
            let (factor, prep) = self.assemble_and_factor(&current, &mut eval, first)?;
            let mut dq = r.clone();
            prep.solve(&factor, &mut dq)?;
            if dq.iter().any(|v| !v.is_finite()) {
                return Err(Failure::Cutback("the Newton correction is not finite".into()));
            }
            let g0 = dot(&dq, &r);
            let (s, next) = self.line_search_with_stops(&current, &dq, lambda, g0, &prev_stop_set, &seen_stop_sets)?;
            current = self.problem.advance_state(&current, &dq, s, lambda);
            eval = next;
            if has_stops {
                if eval.stop_states != prev_stop_set && seen_stop_sets.contains(&eval.stop_states) {
                    stop_flips += 1;
                    if stop_flips >= contact::CHATTER_LIMIT {
                        self.stop_band = contact::ENGAGED_BAND;
                        return Err(Failure::Cutback(format!(
                            "connector stop status oscillated {stop_flips} times (limit {}, max_iterations {})",
                            contact::CHATTER_LIMIT,
                            self.settings.max_iterations
                        )));
                    }
                }
                if eval.stop_states != prev_stop_set {
                    prev_stop_set.clone_from(&eval.stop_states);
                    if !seen_stop_sets.contains(&prev_stop_set) {
                        seen_stop_sets.push(prev_stop_set.clone());
                    }
                }
            }
            if !self.problem.contacts.is_empty() {
                let set = active_sets(&eval);
                if sets.0 == Some(set) && set != sets.1 {
                    flips += 1;
                    if flips >= contact::CHATTER_LIMIT {
                        // Through this increment's retries/augmentations the nodes about to
                        // touch stay in the tangent; the accepted commit clears the band.
                        self.band = contact::ENGAGED_BAND;
                        return Err(Failure::Cutback("the contact status alternates between two states (chattering)".into()));
                    }
                }
                sets = (Some(sets.1), set);
            }
            let r_old = std::mem::replace(&mut r, self.residual(&eval, lambda));
            let energy = (s * dot(&dq, &r_old)).abs();
            let first = *first_energy.get_or_insert(energy);
            let moved = self.problem.diff_state(state0, &current);
            let (translated, rotated) = norm_inf_split(&moved, &self.rotation_eq);
            let reference = self.motion_references(translated.max(prescribed.0), rotated.max(prescribed.1));
            let it = Iteration {
                force: self.force_measure(&r),
                displacement: self.correction_measure(&dq, s, reference),
                energy: if first > 0.0 { energy / first } else { 0.0 },
                line_search: s,
                negative_pivots: factor.inertia().negative,
                augmentation: self.augmentation,
            };
            iterations.push(it);
            if !it.force.is_finite() {
                return Err(Failure::Cutback("the residual is not finite".into()));
            }
            let energy_met = it.energy <= tol.energy || started_converged;
            if (it.force <= tol.force && it.displacement <= tol.displacement && energy_met) || it.force <= ROUND_OFF * tol.force {
                return Ok(Converged { state: current, evaluation: eval, energy: first_energy });
            }
            history.push(it.force);
            if let [.., a, b, c] = history[..]
                && c > b
                && b > a
            {
                return Err(Failure::Cutback(format!("the residual grows ({a:.2e}, {b:.2e}, {c:.2e} of the force scale)")));
            }
        }
        Err(Failure::Cutback(format!("no convergence in {} iterations", self.settings.max_iterations)))
    }

    /// The augmented Lagrangian loop of a converged increment (Uzawa: the contacts' multipliers
    /// take the converged pressures, and the increment is solved again from its solution) until
    /// the gaps are within [`contact::GAP_TOLERANCE`] ([`Interface::augmentation_error`]), at
    /// most [`contact::MAX_AUGMENTATIONS`] times (then with a warning). Without contact it
    /// returns the increment as it is.
    #[allow(clippy::too_many_arguments)]
    fn augment(
        &mut self,
        mut c: Converged,
        state0: &NonlinearState,
        lambda: f64,
        size: f64,
        iterations: &mut Vec<Iteration>,
        count: &mut usize,
        warnings: &mut Vec<String>,
    ) -> std::result::Result<Converged, Failure> {
        if self.problem.contacts.is_empty() {
            return Ok(c);
        }
        loop {
            let error = self
                .problem
                .contacts
                .iter()
                .zip(&self.contact)
                .zip(&c.evaluation.contact)
                .fold(0.0f64, |m, ((i, l), s)| m.max(i.augmentation_error(&l.multipliers, s)));
            if error <= contact::GAP_TOLERANCE {
                return Ok(c);
            }
            if *count >= contact::MAX_AUGMENTATIONS {
                warnings.push(format!(
                    "contact: at load factor {lambda:.6} a gap is still {error:.1e} of its element's thickness after {} augmentations (the penalty's regularisation)",
                    contact::MAX_AUGMENTATIONS
                ));
                return Ok(c);
            }
            *count += 1;
            self.augmentations += 1;
            self.augmentation = *count;
            for (l, s) in self.contact.iter_mut().zip(&c.evaluation.contact) {
                l.multipliers.clone_from(&s.pressure);
            }
            // From the converged state, measured against the increment's start and its first
            // correction like the increment itself.
            let start = c.state.clone();
            c = self.increment(state0, Some(&start), c.energy, lambda, size, iterations)?;
        }
    }

    /// Line search wrapper that also damps active-set cycling on connector stops via bracketed
    /// secant-bisection when a full Newton step jumps back to a previously visited stop state.
    fn line_search_with_stops(
        &mut self,
        state: &NonlinearState,
        dq: &[f64],
        lambda: f64,
        g0: f64,
        prev_stop_set: &[u8],
        seen_stop_sets: &[Vec<u8>],
    ) -> std::result::Result<(f64, Evaluation), Failure> {
        if self.problem.mesh.discrete.stops.is_empty() {
            return self.line_search(state, dq, lambda, g0);
        }
        let full_state = self.problem.advance_state(state, dq, 1.0, lambda);
        let full = self.state(&full_state, lambda, true);
        let g1 = if let Ok(e_full) = &full
            && g0 > 0.0
            && e_full.stop_states.as_slice() != prev_stop_set
            && seen_stop_sets.contains(&e_full.stop_states)
        {
            dot(dq, &self.problem.free_residual_at(e_full, lambda))
        } else {
            return self.line_search_from(state, dq, lambda, g0, &full_state, full);
        };
        let mut s_chosen = 1.0;
        let mut best_abs_g = g1.abs();
        if g1 < 0.0 {
            let (mut lo, mut g_lo) = (0.0f64, g0);
            let (mut hi, mut g_hi) = (1.0f64, g1);
            for _ in 0..STOP_LINE_SEARCH_TRIALS {
                let sec = lo + (hi - lo) * (g_lo / (g_lo - g_hi));
                let pad = 0.1 * (hi - lo);
                let s_try = sec.clamp(lo + pad, hi - pad);
                let trial = self.problem.advance_state(state, dq, s_try, lambda);
                let e_try = match self.state(&trial, lambda, false) {
                    Ok(e) => e,
                    Err(Failure::Cutback(_)) => {
                        hi = s_try;
                        continue;
                    }
                    Err(f) => return Err(f),
                };
                let gs = dot(dq, &self.problem.free_residual_at(&e_try, lambda));
                if gs.abs() < best_abs_g {
                    best_abs_g = gs.abs();
                    s_chosen = s_try;
                }
                if gs.abs() <= 0.1 * g0.abs() {
                    s_chosen = s_try;
                    break;
                }
                if gs > 0.0 {
                    lo = s_try;
                    g_lo = gs;
                } else {
                    hi = s_try;
                    g_hi = gs;
                }
            }
        } else {
            let mut s = 0.5f64;
            for _ in 0..STOP_HALVING_TRIALS {
                let trial = self.problem.advance_state(state, dq, s, lambda);
                match self.state(&trial, lambda, false) {
                    Ok(e_try) => {
                        let gs = dot(dq, &self.problem.free_residual_at(&e_try, lambda));
                        if gs.abs() < best_abs_g {
                            best_abs_g = gs.abs();
                            s_chosen = s;
                        }
                        if gs < 0.0 {
                            break;
                        }
                    }
                    Err(Failure::Cutback(_)) => {}
                    Err(f) => return Err(f),
                }
                s *= 0.5;
            }
        }
        if s_chosen == 1.0 {
            self.problem.couplings.sync_reduction(&full_state.couplings, &mut self.problem.red);
            return full.map(|e| (1.0, e));
        }
        let chosen_state = self.problem.advance_state(state, dq, s_chosen, lambda);
        self.state(&chosen_state, lambda, true).map(|e| (s_chosen, e))
    }

    /// The line search along `dq` from `state`: the accepted step and the state there (with the
    /// tangent).
    fn line_search(&mut self, state: &NonlinearState, dq: &[f64], lambda: f64, g0: f64) -> std::result::Result<(f64, Evaluation), Failure> {
        let full_state = self.problem.advance_state(state, dq, 1.0, lambda);
        // The full step, with its tangent (taken in most iterations).
        let full = self.state(&full_state, lambda, true);
        self.line_search_from(state, dq, lambda, g0, &full_state, full)
    }

    fn line_search_from(
        &mut self,
        state: &NonlinearState,
        dq: &[f64],
        lambda: f64,
        g0: f64,
        full_state: &NonlinearState,
        full: std::result::Result<Evaluation, Failure>,
    ) -> std::result::Result<(f64, Evaluation), Failure> {
        if !self.settings.line_search {
            return full.map(|e| (1.0, e));
        }
        let mut s = 1.0;
        let mut g = match &full {
            Ok(e) => {
                let g1 = dot(dq, &self.problem.free_residual_at(e, lambda));
                if g1.abs() <= LINE_SEARCH_ACCEPT * g0.abs() {
                    return full.map(|e| (1.0, e));
                }
                Some(g1)
            }
            Err(Failure::Cutback(_)) => None,
            Err(Failure::Fatal(_)) => return full.map(|e| (1.0, e)),
        };
        let mut best: Option<(f64, f64)> = g.map(|g| (1.0, g.abs()));
        for _ in 0..LINE_SEARCH_TRIALS {
            // Root of the line through (0, g0) and (s, g), or half the step after a failure.
            let next = match g {
                Some(gs) if (g0 - gs).abs() > 0.0 => (s * g0 / (g0 - gs)).clamp(LINE_SEARCH_MIN, 1.0),
                Some(_) => break,
                None => (0.5 * s).max(LINE_SEARCH_MIN),
            };
            if next == s {
                break;
            }
            s = next;
            let trial_state = self.problem.advance_state(state, dq, s, lambda);
            g = match self.state(&trial_state, lambda, false) {
                Ok(e) => Some(dot(dq, &self.problem.free_residual_at(&e, lambda))),
                Err(Failure::Cutback(_)) => None,
                Err(f) => return Err(f),
            };
            if let Some(gs) = g {
                if best.is_none_or(|(_, b)| gs.abs() < b) {
                    best = Some((s, gs.abs()));
                }
                if gs.abs() <= LINE_SEARCH_ACCEPT * g0.abs() {
                    break;
                }
            }
        }
        let Some((s, _)) = best else {
            return Err(Failure::Cutback("every step along the Newton correction inverts an element".into()));
        };
        if s == 1.0 {
            self.problem.couplings.sync_reduction(&full_state.couplings, &mut self.problem.red);
            return full.map(|e| (1.0, e));
        }
        let chosen_state = self.problem.advance_state(state, dq, s, lambda);
        self.state(&chosen_state, lambda, true).map(|e| (s, e))
    }
}

/// An element's unknowns split into its nodes' and its reference point's (w, θx, θy), which
/// come last (none for an element without a reference point).
fn split_reference<'u>(el: &Elem, ue: &'u [f64]) -> (&'u [f64], &'u [f64]) {
    let count = if el.reference.is_some() { GENERALIZED_DOFS } else { 0 };
    ue.split_at(ue.len().saturating_sub(count))
}

/// Refuse what nonlinear steps cannot take yet, and warn about what they simplify.
fn check_supported(
    model: &Model,
    resolved: &Resolved,
    mesh: &Mesh,
    step: &Step,
    settings: &NonlinearStatic,
    warnings: &mut Vec<String>,
) -> Result<()> {
    let at = |what: String| Error::NotSupported(format!("{what} in nonlinear steps (step `{}`)", step.name));
    if mesh.twist {
        return Err(at("axisymmetric elements with twist".into()));
    }
    if let Some(t) = mesh.trusses.first() {
        return Err(at(format!("trusses (element {})", t.label)));
    }
    if let Some(s) = mesh.structural.first() {
        return Err(at(format!("shells and beams, whose large rotations are not implemented yet (element {})", s.label)));
    }
    for e in &mesh.elements {
        if !settings.nonlinear_geometry && e.hyperelastic.is_some() {
            return Err(at(format!("a hyperelastic material without nonlinear geometry (element {})", e.label)));
        }
    }
    if let Some(name) = step.loads.iter().find(|n| matches!(model.load(n), Some(Load::Centrifugal { .. }))) {
        return Err(at(format!("centrifugal loads (load `{name}`), which depend on the deformed position")));
    }
    plasticity(model, step, warnings)?;
    if settings.nonlinear_geometry && !mesh.generalized.is_empty() {
        let is_gps = |element: u32| mesh.element(element).is_some_and(|e| e.reference.is_some());
        if let Some(name) = step.loads.iter().find(|n| match model.load(n) {
            Some(Load::Pressure { set, .. }) => resolved.planar_edges(set).iter().any(|g| is_gps(g.element)),
            _ => false,
        }) {
            return Err(at(format!(
                "pressure on generalized plane strain sections with nonlinear geometry, whose loaded area follows the out-of-plane stretch (load `{name}`)"
            )));
        }
        if let Some((name, _)) = model.contacts().iter().find(|(_, c)| match &c.surfaces {
            ContactSurfaces::Pair { main, secondary } => {
                [main, secondary].into_iter().any(|s| resolved.sets.get(s).is_some_and(|set| set.edges.iter().any(|e| is_gps(e.element))))
            }
            ContactSurfaces::General { surface: Some(s) } => resolved.sets.get(s).is_some_and(|set| set.edges.iter().any(|e| is_gps(e.element))),
            ContactSurfaces::General { surface: None } => model.exterior_edges().iter().any(|e| is_gps(e.element)),
        }) {
            return Err(at(format!(
                "contact on generalized plane strain sections with nonlinear geometry, whose contact area follows the out-of-plane stretch (`{name}`)"
            )));
        }
    }
    if let Some(name) = model.contacts().keys().next()
        && settings.arc_length.is_some()
    {
        return Err(at(format!("contact (`{name}`) with arc-length control")));
    }
    if let Some((name, _)) = model.connectors().iter().find(|(_, c)| !c.stops.is_empty())
        && settings.arc_length.is_some()
    {
        return Err(at(format!("connector `{name}` stops with arc-length control")));
    }
    if settings.nonlinear_geometry
        && let Some(name) = model.connectors().keys().next()
    {
        warnings.push(format!("connector `{name}` and the others use linear small-rotation kinematics and stiffness in this nonlinear step"));
    }
    Ok(())
}

/// Refuse the plasticity a static step cannot take, and warn about what it leaves out, for the
/// materials of the solid and 2D sections.
fn plasticity(model: &Model, step: &Step, warnings: &mut Vec<String>) -> Result<()> {
    let at = |what: String| Error::NotSupported(format!("{what} in nonlinear steps (step `{}`)", step.name));
    let used: std::collections::BTreeSet<&str> = model
        .sections()
        .values()
        .filter(|s| matches!(s.kind, SectionKind::Solid {}) || s.kind.is_continuum_2d())
        .map(|s| s.material.as_str())
        .collect();
    for name in used {
        let Some(m) = model.material(name) else { continue };
        if let Some(Plastic::JohnsonCook { c, specific_heat, .. }) = &m.plastic {
            if *c != 0.0 {
                return Err(at(format!(
                    "the Johnson–Cook strain-rate term of material `{name}` (C = {c}): a static step has no time, so no strain rate; set C to 0 or use explicit dynamics"
                )));
            }
            if specific_heat.is_some() {
                warnings.push(format!(
                    "material `{name}`: a static step is isothermal, so plastic work does not heat it (adiabatic heating acts in explicit dynamics)"
                ));
            }
        }
        if m.plastic.is_some() && (m.damage.is_some() || m.erosion.is_some()) {
            warnings.push(format!("material `{name}`: damage and erosion act in explicit dynamics; this static step leaves them out"));
        }
    }
    Ok(())
}

/// The step's temperature field per mesh node: the steady heat solution of its temperature
/// boundary conditions and heat loads when it has some (one-way coupling, as the coupled
/// temperature–displacement step of the linear solver), or its temperature loads.
fn temperatures(
    model: &Model,
    resolved: &fieldcraft_model::Resolved,
    mesh: &Mesh,
    step: &Step,
    limits: &Limits,
    warnings: &mut Vec<String>,
    ranges: &mut Vec<fieldcraft_model::TableRange>,
) -> Result<Option<Vec<Option<f64>>>> {
    let conducts = step.boundary_conditions.iter().any(|b| model.boundary_conditions().get(b).is_some_and(BoundaryCondition::is_thermal))
        || step.loads.iter().any(|l| model.load(l).is_some_and(Load::is_thermal));
    let loads = temperature_loads(model, resolved, mesh, step)?;
    match (conducts, loads) {
        (true, Some(_)) => Err(Error::Invalid(format!(
            "step `{}` gives temperatures both by temperature loads and by heat conditions (temperature boundary conditions, heat loads); use one",
            step.name
        ))),
        (true, None) => Ok(Some(crate::heat::temperatures_at(model, resolved, step, limits, &mesh.labels, warnings, ranges)?)),
        (false, field) => Ok(field),
    }
}

/// The loads with their own load path, each assembled alone, and `dead` (the step's dead
/// loads) without them. Temperature and heat loads (their field ramps with the step) and
/// follower pressures are refused with a load path.
fn scheduled(
    model: &Model,
    resolved: &fieldcraft_model::Resolved,
    mesh: &Mesh,
    step: &Step,
    settings: &NonlinearStatic,
    mut dead: Step,
    active: &[bool],
) -> Result<(Vec<Scheduled>, Step)> {
    let mut out = Vec::with_capacity(settings.load_paths.len());
    let mut alone = step.clone();
    for (name, path) in &settings.load_paths {
        let load = model.load(name).ok_or_else(|| Error::Invalid(format!("load `{name}` is missing")))?;
        let refused = match load {
            l if l.is_temperature() => Some("a temperature load (the step's temperature field ramps as a whole)"),
            l if l.is_thermal() => Some("a heat load (the step's temperature field ramps as a whole)"),
            Load::Pressure { .. } if settings.nonlinear_geometry => Some("a follower pressure"),
            _ => None,
        };
        if let Some(what) = refused {
            return Err(Error::NotSupported(format!("a load path of its own for {what} (load `{name}`, step `{}`)", step.name)));
        }
        dead.loads.remove(name);
        alone.loads = std::iter::once(name.clone()).collect();
        let force = loads(model, resolved, mesh, &alone, active)?.into_iter().enumerate().filter(|(_, v)| *v != 0.0).collect();
        out.push(Scheduled { path: path.clone(), force });
    }
    Ok((out, dead))
}

/// The follower pressures of a step (with nonlinear geometry), and the step without them for
/// the dead loads.
fn followers(
    model: &Model,
    resolved: &fieldcraft_model::Resolved,
    mesh: &Mesh,
    step: &Step,
    prev_mags: &BTreeMap<String, f64>,
) -> Result<(Vec<Follower>, Step)> {
    let mut out = Vec::new();
    let mut dead = step.clone();
    let names: BTreeSet<String> = step.loads.iter().cloned().chain(prev_mags.keys().cloned()).collect();
    for name in &names {
        let Some(Load::Pressure { set, magnitude }) = model.load(name) else { continue };
        let active = step.loads.contains(name);
        if active {
            dead.loads.remove(name);
        }
        let start_magnitude = prev_mags.get(name).copied().unwrap_or(0.0);
        let end_magnitude = if active { *magnitude } else { 0.0 };
        let slots = |labels: Vec<u32>| -> Result<(Vec<usize>, Vec<[f64; 3]>, Vec<usize>)> {
            let idx: Vec<usize> = labels
                .iter()
                .map(|l| mesh.node(*l).ok_or_else(|| Error::Invalid(format!("load `{name}`: node {l} belongs to no solid element"))))
                .collect::<Result<_>>()?;
            let xyz = idx.iter().filter_map(|i| mesh.xyz.get(*i).copied()).collect();
            let mut dofs = Vec::with_capacity(3 * idx.len());
            for n in &idx {
                dofs.extend(translations(mesh, *n)?);
            }
            Ok((idx, xyz, dofs))
        };
        if mesh.theory.is_some() {
            if resolved.sets.get(set).is_some_and(|s| !s.faces.is_empty()) {
                return Err(Error::Invalid(format!("load `{name}`: a 2D model's pressures act on element edges, and set `{set}` has element faces")));
            }
            for g in resolved.planar_edges(set) {
                let extent = resolved
                    .planar
                    .get(&g.element)
                    .copied()
                    .ok_or_else(|| Error::Invalid(format!("load `{name}`: element {} is missing", g.element)))?;
                let labels =
                    model.edge_nodes(g).ok_or_else(|| Error::Invalid(format!("load `{name}`: element {} edge {} is missing", g.element, g.edge)))?;
                let (nodes, xyz, dofs) = slots(labels)?;
                out.push(Follower { name: name.clone(), element: g.element, nodes, xyz, start_magnitude, end_magnitude, extent: Some(extent), dofs });
            }
        } else {
            for fc in resolved.sets.get(set).map(|s| s.faces.as_slice()).unwrap_or_default() {
                let labels = model
                    .face_nodes(*fc)
                    .ok_or_else(|| Error::Invalid(format!("load `{name}`: element {} face {} is missing", fc.element, fc.face)))?;
                let (nodes, xyz, dofs) = slots(labels)?;
                out.push(Follower { name: name.clone(), element: fc.element, nodes, xyz, start_magnitude, end_magnitude, extent: None, dofs });
            }
        }
    }
    Ok((out, dead))
}

/// Solve a nonlinear static step: the step named `step`, or the model's only nonlinear static
/// step.
pub fn solve_nonlinear(model: &Model, step: Option<&str>, limits: &Limits) -> Result<StaticResult> {
    solve_nonlinear_from(model, step, limits, None)
}

/// Solve a nonlinear static step, continuing from `predecessor` when supplied and matching a
/// link in the step's `continues_from` chain (otherwise solving any preceding `continues_from`
/// chain first). The predecessor must have been solved from this model's inputs: its shape is
/// checked, not what produced it (the session reuses only results that are current).
pub fn solve_nonlinear_from(model: &Model, step: Option<&str>, limits: &Limits, predecessor: Option<&StaticResult>) -> Result<StaticResult> {
    chain_results(model, step, limits, predecessor, false)?.pop().ok_or_else(|| Error::Internal("nonlinear static step".into()))
}

/// Solve a nonlinear static step and any unsolved `continues_from` ancestors in chain order,
/// returning every newly solved result (`imperfect` is computed once for the whole chain).
pub fn solve_nonlinear_chain(model: &Model, step: Option<&str>, limits: &Limits, predecessor: Option<&StaticResult>) -> Result<Vec<StaticResult>> {
    chain_results(model, step, limits, predecessor, true)
}

/// The chain's results: every link's with `keep_all`, else only the last (an earlier link is
/// dropped once its successor is solved, so a long chain holds two results, not all of them).
fn chain_results(
    model: &Model,
    step: Option<&str>,
    limits: &Limits,
    predecessor: Option<&StaticResult>,
    keep_all: bool,
) -> Result<Vec<StaticResult>> {
    // A job cancelled before it starts stops here, before any setup work.
    fieldcraft_model::progress::check()?;
    let chosen = model.select_step(step, |p| matches!(p, Procedure::NonlinearStatic(_)), "nonlinear static")?;
    let mut chain: Vec<(&Step, &NonlinearStatic)> = Vec::new();
    let mut cursor = Some(chosen.name.as_str());
    while let Some(name) = cursor {
        let s = model.step(name).ok_or_else(|| Error::Invalid(format!("step `{name}` is missing")))?;
        let Procedure::NonlinearStatic(settings) = &s.procedure else {
            return Err(Error::Invalid(format!("step `{name}` is not a nonlinear static step")));
        };
        settings.validate()?;
        chain.push((s, settings));
        if chain.len() > model.steps().len() {
            return Err(Error::Invalid(format!("step `{name}` continues in a cycle")));
        }
        cursor = settings.continues_from.as_deref();
    }
    chain.reverse();
    let start_idx = predecessor.and_then(|p| chain.iter().position(|(_, ns)| ns.continues_from.as_deref() == Some(p.step.as_str()))).unwrap_or(0);
    let root_imperfection = chain.first().and_then(|(_, ns)| ns.imperfection.as_ref());
    let (perturbed, root_note) = match root_imperfection {
        Some(imperfection) => {
            let (m, note) = imperfect(model, imperfection, limits)?;
            (Some(m), vec![note])
        }
        None => (None, Vec::new()),
    };
    let work_model = perturbed.as_ref().unwrap_or(model);
    let mut out = Vec::with_capacity(chain.len() - start_idx);
    for (idx, (s, _)) in chain.iter().enumerate().skip(start_idx) {
        let prev_ref = if idx == start_idx && start_idx > 0 { predecessor } else { out.last() };
        let notes = if idx == 0 { root_note.clone() } else { Vec::new() };
        let solved = solve_on(work_model, s.name.as_str(), limits, notes, prev_ref)?;
        if !keep_all {
            out.clear();
        }
        out.push(solved);
    }
    Ok(out)
}

/// The model with a buckling mode, scaled to a largest translation of `scale`, added to its node
/// coordinates (the buckling step solved first), and a note saying so.
fn imperfect(model: &Model, imperfection: &Imperfection, limits: &Limits) -> Result<(Model, String)> {
    let Imperfection { step, mode, scale } = imperfection;
    if !matches!(model.step(step).map(|s| &s.procedure), Some(Procedure::Buckle { .. })) {
        return Err(Error::Invalid(format!("the imperfection names step `{step}`, which is not a buckling step")));
    }
    let buckled = crate::buckle::solve_buckle(model, Some(step), limits)?;
    let shape =
        usize::try_from(*mode).ok().and_then(|m| m.checked_sub(1)).and_then(|m| buckled.modes.get(m)).ok_or_else(|| {
            Error::Invalid(format!("the imperfection takes mode {mode} of step `{step}`, which found {} modes", buckled.modes.len()))
        })?;
    let mut out = model.clone();
    for (label, u) in buckled.nodes.iter().zip(&shape.shape) {
        let node = model.node(*label).ok_or_else(|| Error::Internal(format!("node {label}")))?;
        let xyz: [f64; 3] = std::array::from_fn(|k| node.xyz[k] + scale * u[k]);
        out.set_node(*label, xyz)?;
    }
    let note = format!(
        "solved on an imperfect geometry: mode {mode} of buckling step `{step}` (load factor {:.6e}) scaled to {scale} added to the node coordinates",
        shape.eigenvalue
    );
    Ok((out, note))
}

fn check_end_state_dofs(es: &EndState, ndofs: usize, nodes: usize) -> Result<()> {
    for (what, len) in [
        ("displacement", es.u.len()),
        ("external force", es.external.len()),
        ("dead external force", es.dead_external.len()),
        ("internal force", es.internal.len()),
    ] {
        if len != ndofs {
            return Err(Error::Invalid(format!("predecessor step end state has {len} {what} values, current step has {ndofs} degrees of freedom")));
        }
    }
    if let Some((weights, offsets)) = &es.temperatures
        && (weights.len() != nodes || offsets.len() != nodes)
    {
        return Err(Error::Invalid(format!(
            "predecessor step end state has {} temperature weights and {} offsets, current step has {nodes} nodes",
            weights.len(),
            offsets.len()
        )));
    }
    Ok(())
}

fn check_end_state_history(es: &EndState, mesh: &Mesh, materials: &[MaterialModel], contacts: &[Interface]) -> Result<()> {
    if es.committed.len() != mesh.elements.len() {
        return Err(Error::Invalid(format!("predecessor step has {} elements, current step has {}", es.committed.len(), mesh.elements.len())));
    }
    for ((hist, el), mat) in es.committed.iter().zip(&mesh.elements).zip(materials) {
        let want = el.kernel()?.nonlinear_history_len(mat);
        if hist.len() != want {
            return Err(Error::Invalid(format!("predecessor step element {} has {} history values, expected {want}", el.label, hist.len())));
        }
    }
    if es.contact.len() != contacts.len() {
        return Err(Error::Invalid(format!("predecessor step has {} contact pairs, current step has {}", es.contact.len(), contacts.len())));
    }
    for (cc, c) in es.contact.iter().zip(contacts) {
        let expected = c.committed();
        if cc.multipliers.len() != expected.multipliers.len()
            || cc.traction.len() != expected.traction.len()
            || cc.slipping.len() != expected.slipping.len()
        {
            return Err(Error::Invalid(format!(
                "predecessor step contact `{}` state lengths ({}, {}, {}) do not match current mesh ({}, {}, {})",
                c.name,
                cc.multipliers.len(),
                cc.traction.len(),
                cc.slipping.len(),
                expected.multipliers.len(),
                expected.traction.len(),
                expected.slipping.len()
            )));
        }
    }
    Ok(())
}
fn solve_on(model: &Model, step: &str, limits: &Limits, notes: Vec<String>, prev: Option<&StaticResult>) -> Result<StaticResult> {
    let resolved = model.resolve()?;
    let step = model.step(step).ok_or_else(|| Error::Internal("nonlinear static step".into()))?;
    let Procedure::NonlinearStatic(settings) = &step.procedure else {
        return Err(Error::Internal("nonlinear static step".into()));
    };
    let prev_state: Option<&EndState> = match prev {
        Some(r) => {
            let Some(h) = r.nonlinear.as_ref() else {
                return Err(Error::Invalid(format!("predecessor step `{}` has no nonlinear state", r.step)));
            };
            Some(&h.end_state)
        }
        None => None,
    };
    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    let mut warnings: Vec<String> =
        notes.into_iter().chain(resolved.warnings.iter().map(ToString::to_string)).chain(mesh.warnings.iter().cloned()).collect();
    check_supported(model, &resolved, &mesh, step, settings, &mut warnings)?;
    warnings.extend(fieldcraft_model::initial::left_out(model, step));
    let graph = pattern(&mesh);
    ignored_dashpots(&mesh, &mut warnings);
    let ndofs = mesh.dofs();
    let u0: Vec<f64> = match prev_state {
        Some(es) => {
            check_end_state_dofs(es, ndofs, mesh.labels.len())?;
            es.u.clone()
        }
        None => Vec::new(),
    };
    let materials: Vec<MaterialModel> = mesh
        .elements
        .iter()
        .map(|e| match &e.plastic {
            Some(j2) => MaterialModel::Plastic(j2.clone()),
            None => MaterialModel::from_elasticity(&e.d, e.hyperelastic.as_ref()),
        })
        .collect();
    let setup = Setup { model, resolved: &resolved, mesh: &mesh, step, sector: None };
    let red = reduction_from(&setup, true, &graph, budget(limits, &mesh, &graph, 1), prev_state.map(|_| u0.as_slice()), &mut warnings)?;
    let couplings = FiniteCouplings::new(model, &resolved, &mesh, step, &red, settings.nonlinear_geometry)?;
    if prev_state.is_some() && !couplings.is_empty() {
        return Err(Error::NotSupported(format!(
            "continuing step `{}` with finite-rotation kinematic couplings (their rotations are not part of the end state)",
            step.name
        )));
    }
    if red.neq() == 0 {
        return Err(Error::Invalid("every degree of freedom is prescribed; there is nothing to solve".into()));
    }
    let empty_mags = BTreeMap::new();
    let prev_mags = prev_state.map_or(&empty_mags, |es| &es.follower_mags);
    let (follower_loads, dead_step) =
        if settings.nonlinear_geometry { followers(model, &resolved, &mesh, step, prev_mags)? } else { (Vec::new(), step.clone()) };
    let (scheduled, dead_step) = scheduled(model, &resolved, &mesh, step, settings, dead_step, &red.active)?;
    let mut dead_end = loads(model, &resolved, &mesh, &dead_step, &red.active)?;
    let mut table_ranges = Vec::new();
    let field = temperatures(model, &resolved, &mesh, step, limits, &mut warnings, &mut table_ranges)?;
    let springs = if mesh.discrete.has_stiffness() {
        let mut s = graph.zero_matrix(&mesh.layout);
        mesh.discrete.add_stiffness(&mut s)?;
        Some(s)
    } else {
        None
    };
    let contacts = Interface::all(model, &resolved, &mesh, settings.nonlinear_geometry, &mut warnings)?;
    let element_kinds = mesh.elements.iter().map(|e| Ok(e.kernel()?.dofs().node)).collect::<Result<Vec<_>>>()?;
    let element_dofs = mesh.elements.iter().zip(&element_kinds).map(|(e, kinds)| e.dofs(&mesh.layout, *kinds)).collect::<Result<Vec<_>>>()?;
    // Elements on their linear stiffness take the thermal strain as the equivalent nodal
    // forces, a dead load proportional to the load factor like the temperatures.
    if let Some(field) = field.as_ref() {
        add_element_thermal_loads(&mut dead_end, &mesh, field, &[], |i| {
            materials.get(i).is_some_and(|m| element_kinematics(settings.nonlinear_geometry, m).is_none())
        })?;
    }
    let (committed0, contact0): (Vec<Vec<f64>>, Vec<contact::Committed>) = match prev_state {
        Some(es) => {
            check_end_state_history(es, &mesh, &materials, &contacts)?;
            (es.committed.clone(), es.contact.clone())
        }
        None => (
            mesh.elements.iter().zip(&materials).map(|(e, m)| Ok(vec![0.0; e.kernel()?.nonlinear_history_len(m)])).collect::<Result<Vec<_>>>()?,
            contacts.iter().map(Interface::committed).collect(),
        ),
    };
    let dead_start = match prev_state {
        Some(es) => es.dead_external.clone(),
        None => vec![0.0; ndofs],
    };
    let released_free = match prev_state {
        Some(es) => {
            let out_of_balance0: Vec<f64> = es.internal.iter().zip(&es.external).map(|(a, b)| a - b).collect();
            let rf = red.restrict(&out_of_balance0);
            if rf.iter().any(|v| *v != 0.0) { rf } else { Vec::new() }
        }
        None => Vec::new(),
    };
    let prev_temps = prev_state.and_then(|es| es.temperatures.clone());
    let (mesh_tangent, nonlinear_elements) =
        assemble_linear_stiffness(&mesh, settings.nonlinear_geometry, &materials, &element_dofs, &element_kinds, &graph)?;
    let problem = Problem {
        mesh: &mesh,
        red,
        couplings,
        u0,
        committed0: committed0.clone(),
        contact0: contact0.clone(),
        dead_start,
        dead_end,
        released_free,
        scheduled,
        followers: follower_loads,
        springs,
        mesh_tangent,
        nonlinear_elements,
        finite: settings.nonlinear_geometry,
        element_dofs,
        element_kinds,
        materials,
        prev_temps,
        field,
        graph,
        contacts,
    };
    let (lo, hi) = if mesh.xyz.is_empty() {
        mesh.points.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), p| {
            (std::array::from_fn(|k| lo[k].min(p.xyz[k])), std::array::from_fn(|k| hi[k].max(p.xyz[k])))
        })
    } else {
        mesh.xyz.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), p| {
            (std::array::from_fn(|k| lo[k].min(p[k])), std::array::from_fn(|k| hi[k].max(p[k])))
        })
    };
    let span = if lo[0].is_finite() { (0..3).map(|k| (hi[k] - lo[k]).powi(2)).sum::<f64>().sqrt() } else { 0.0 };
    let length = (span > 0.0).then_some(span);
    // The starting state first: an element that is bad before the step moves is an error in
    // the model, not a reason to cut increments back.
    let start_u = problem.start_displacement();
    let undeformed = problem.evaluate(&start_u, 0.0, false, &committed0, &contact0, &start_u, 0.0, 0.0, &[])?;
    let path_dependent = problem.materials.iter().any(MaterialModel::is_path_dependent);
    // Rotations (radians, their forces moments) are measured apart from translations.
    let rotation: Vec<bool> = (0..mesh.dofs()).map(|d| matches!(mesh.layout.locate(d), Some((_, DofKind::Rx | DofKind::Ry | DofKind::Rz)))).collect();
    let is_rotation = |d: usize| rotation.get(d).copied().unwrap_or(false);
    let prescribed = (problem.red.largest_prescribed_where(|d| !is_rotation(d)), problem.red.largest_prescribed_where(is_rotation));
    let rotation_eq: Vec<bool> = problem.red.eq_dof.iter().map(|d| is_rotation(*d)).collect();
    let couplings_committed = CouplingState::identity(problem.couplings.items.len());
    let neq = problem.red.neq();
    let frame_stress = step.output.contains(&OutputVariable::Stress);
    let stress_values = if frame_stress { 6 * mesh.labels.len() } else { 0 };
    // The plastic strain: one value per node, and one per integration point of a plastic element
    // (its history holds `history_len` values per point).
    let plastic_points: usize = problem
        .materials
        .iter()
        .zip(&problem.committed0)
        .filter(|(m, _)| matches!(m, MaterialModel::Plastic(_)))
        .map(|(m, h)| h.len() / m.history_len().max(1))
        .sum();
    let frame_plastic = step.output.contains(&OutputVariable::PlasticStrain) && plastic_points > 0;
    let plastic_values = if frame_plastic { mesh.labels.len() + plastic_points } else { 0 };
    let fields = stress_values + plastic_values + problem.contacts.iter().map(|c| CONTACT_FRAME_VALUES * c.nodes.len()).sum::<usize>();
    let (init_scale, init_moment) = if let Some(es) = prev_state {
        let (ef, em) = norm_inf_split(&es.external, &rotation);
        let (inf, inm) = norm_inf_split(&es.internal, &rotation);
        (ef.max(inf), em.max(inm))
    } else {
        (0.0, 0.0)
    };
    let mut recorder = FrameRecorder {
        start: prev.map(StartFrame::of),
        frame_values: 0,
        frames_full: false,
        field_values: 0,
        fields_full: false,
        values: 3 * mesh.labels.len(),
        frame_stress,
        frame_plastic,
        fields,
    };
    let stop_count = problem.mesh.discrete.stops.len();
    let mut run = Run {
        problem,
        settings,
        limits,
        force_scale: init_scale,
        force_floor: None,
        moment_scale: init_moment,
        moment_floor: 0.0,
        length,
        prescribed,
        rotation_eq,
        rotation,
        iterations: 0,
        factor_entries: 0,
        committed: committed0,
        couplings_committed,
        undeformed: None,
        contact: contact0,
        reference: start_u.clone(),
        band: 0.0,
        stop_band: 0.0,
        stop_scale: vec![0.0; stop_count],
        augmentations: 0,
        augmentation: 0,
        converged_scale: init_scale,
        converged_moment: init_moment,
    };

    let mut history = History::default();
    recorder.push(&run, &mut history, 0.0, &start_u, &run.couplings_committed, &undeformed, false, &mut warnings)?;
    drop(undeformed);
    let (state, lambda, last) = if let Some(arc) = &settings.arc_length {
        if run.problem.field.is_some() || run.problem.prev_temps.is_some() {
            return Err(Error::NotSupported(format!("temperatures in arc-length steps (step `{}`)", step.name)));
        }
        arc_length(&mut run, arc, step, &mut history, &mut warnings, &mut recorder)?
    } else {
        let mut state = NonlinearState { q: vec![0.0; neq], couplings: run.couplings_committed.clone() };
        // The step fraction t and the load factor λ(t) of the step's load path (λ = t without one).
        let (mut t, mut lambda) = (0.0f64, 0.0f64);
        let mut size = settings.initial_increment;
        let mut fast = 0usize;
        let mut last: Option<Evaluation> = None;
        // The last converged increment's free motion and the change of the load factor over it.
        let mut previous: Option<(Vec<f64>, f64)> = None;
        let max_increments = usize::try_from(settings.max_increments).unwrap_or(usize::MAX);
        fieldcraft_model::progress::stage("Load factor", Some(1.0), "");
        while t < 1.0 {
            fieldcraft_model::progress::count(lambda);
            fieldcraft_model::progress::check()?;
            if history.increments.len() >= max_increments {
                return Err(Error::Limit(format!(
                    "step `{}`: {} increments reached the step's cap at load factor {lambda:.6} (raise max_increments)",
                    step.name, settings.max_increments
                )));
            }
            // An increment ends at the next point of the load path at the latest.
            let turn = settings.next_turn(t);
            let remaining = turn - t;
            let (target, this) = if size >= remaining * (1.0 - SAME_TIME) { (turn, remaining) } else { (t + size, size) };
            let target_lambda = settings.load_factor(target);
            let change = if settings.load_path.is_some() { target_lambda - lambda } else { this };
            let mut iterations = Vec::new();
            let number = history.increments.len() + 1;
            // Linear extrapolation of the last converged increment's free motion, in proportion to
            // the change of the load factor (so it turns with the load path).
            let mut predictor: Option<NonlinearState> = previous
                .as_ref()
                .filter(|(_, prev)| *prev != 0.0)
                .map(|(dq, prev): &(Vec<f64>, f64)| run.problem.advance_state(&state, dq, change / prev, target_lambda));
            // Path-dependent materials start without one from the tangent predictor.
            let mut predicted_energy = None;
            if predictor.is_none() && path_dependent {
                match run.tangent_predictor(&state, lambda, target_lambda) {
                    Ok(Some((p, energy))) => (predictor, predicted_energy) = (Some(p), Some(energy)),
                    Ok(None) | Err(Failure::Cutback(_)) => {}
                    Err(Failure::Fatal(e)) => return Err(e),
                }
            }
            let saved = run.contact.clone();
            let mut augmentations = 0;
            run.augmentation = 0;
            let solved = run
                .increment(&state, predictor.as_ref(), predicted_energy, target_lambda, change.abs(), &mut iterations)
                .and_then(|c| run.augment(c, &state, target_lambda, change.abs(), &mut iterations, &mut augmentations, &mut warnings));
            if solved.is_err() {
                run.contact = saved;
            }
            match solved {
                Ok(c) => {
                    // Loads with their own paths turn at their points independently: no
                    // extrapolation across one.
                    previous = (settings.load_paths.is_empty() || target != turn).then(|| (run.problem.diff_state(&state, &c.state), change));
                    // The increment's own Newton iterations size the next one (augmentations
                    // solve the same increment again).
                    let count = iterations.iter().filter(|i| i.augmentation == 0).count();
                    history.increments.push(Increment {
                        number,
                        load_factor: target_lambda,
                        size: this,
                        iterations,
                        converged: true,
                        cutback: None,
                        negative_pivots: 0,
                        augmentations,
                    });
                    (t, lambda) = (target, target_lambda);
                    state = c.state;
                    run.problem.couplings.sync_reduction(&state.couplings, &mut run.problem.red);
                    let u = run.problem.expand_state(&state, lambda);
                    recorder.push(&run, &mut history, lambda, &u, &state.couplings, &c.evaluation, true, &mut warnings)?;
                    run.commit_increment(&state, lambda, &c.evaluation);
                    last = Some(c.evaluation);
                    fast = if count <= FAST_ITERATIONS { fast + 1 } else { 0 };
                    if fast >= 2 {
                        size *= GROWTH;
                    } else if count > SLOW_ITERATIONS {
                        size *= SHRINK;
                    }
                    size = size.clamp(settings.min_increment, settings.max_increment);
                }
                Err(Failure::Fatal(e)) => return Err(e),
                Err(Failure::Cutback(reason)) => {
                    history.increments.push(Increment {
                        number,
                        load_factor: target_lambda,
                        size: this,
                        iterations,
                        converged: false,
                        cutback: Some(reason.clone()),
                        negative_pivots: 0,
                        augmentations: 0,
                    });
                    fast = 0;
                    size = this * CUTBACK;
                    if size < settings.min_increment * (1.0 - SAME_TIME) {
                        return Err(Error::NotConverged(format!(
                            "step `{}` stopped at load factor {lambda:.6} (step fraction {t:.6}): the increment to {target_lambda:.6} failed ({reason}) and a smaller one would be below the minimum increment {}",
                            step.name, settings.min_increment
                        )));
                    }
                }
            }
        }
        (state, lambda, last)
    };
    history.iterations = run.iterations;
    run.problem.couplings.sync_reduction(&state.couplings, &mut run.problem.red);
    let u = run.problem.expand_state(&state, lambda);
    let evaluation = match last {
        Some(e) => e,
        None => run.problem.evaluate(&u, lambda, false, &run.committed, &run.contact, &run.reference, 0.0, 0.0, &[])?,
    };
    if let Some((at, negative)) = history
        .increments
        .iter()
        .filter(|_| settings.arc_length.is_none())
        .filter(|i| i.converged)
        .filter_map(|i| i.iterations.last().map(|it| (i.load_factor, it.negative_pivots)))
        .find(|(_, n)| *n > 0)
    {
        warnings.push(format!(
            "the converged tangent had {negative} negative eigenvalue(s) from load factor {at:.6} on: an unstable equilibrium under load control (past a limit or bifurcation point, or an unstable material)"
        ));
    }
    if let Some(a) = run.problem.follower_asymmetry(&u, lambda)?
        && a > NOTABLE_ASYMMETRY
    {
        warnings.push(format!(
            "follower pressure: the skew part of its load stiffness ({a:.1e} of it, over the free degrees of freedom) is left out of the tangent; the solution is exact, Newton may converge more slowly"
        ));
    }
    let follower_mags: BTreeMap<String, f64> = run
        .problem
        .followers
        .iter()
        .filter_map(|f| {
            let mag = (1.0 - lambda) * f.start_magnitude + lambda * f.end_magnitude;
            (step.loads.contains(&f.name) || mag != 0.0).then(|| (f.name.clone(), mag))
        })
        .collect();
    history.end_state = EndState {
        u: u.clone(),
        committed: run.committed.clone(),
        contact: run.contact.clone(),
        external: evaluation.external.clone(),
        dead_external: run.problem.evaluate_dead(lambda),
        internal: evaluation.internal.clone(),
        follower_mags,
        temperatures: run.problem.end_temperatures(lambda),
    };
    let contacts = run.problem.contacts.iter().zip(&evaluation.contact).map(|(c, s)| c.result(&mesh, s, run.augmentations)).collect();
    let result = finish(
        &mesh,
        step,
        &run.problem.red,
        &run.problem,
        u,
        lambda,
        &state.couplings,
        evaluation,
        &run.committed,
        history,
        run.factor_entries,
        contacts,
        warnings,
    )?;
    Ok(StaticResult { table_ranges, ..result })
}

/// Records converged frames into `History` up to `MAX_FRAME_VALUES` and `MAX_FIELD_VALUES`.
struct FrameRecorder {
    /// The predecessor's final reactions and contact states, kept as they were for frame zero of
    /// a continued step (taken by the first frame).
    start: Option<StartFrame>,
    frame_values: usize,
    frames_full: bool,
    field_values: usize,
    fields_full: bool,
    values: usize,
    frame_stress: bool,
    frame_plastic: bool,
    fields: usize,
}

/// What frame zero of a continued step takes from its predecessor's final state.
struct StartFrame {
    reaction: Vec<(usize, [f64; 3])>,
    points: Vec<[f64; 6]>,
    contacts: Vec<ContactResult>,
}

impl StartFrame {
    fn of(prev: &StaticResult) -> StartFrame {
        StartFrame {
            reaction: prev.reaction.iter().copied().enumerate().filter(|(_, f)| f.iter().any(|c| *c != 0.0)).collect(),
            points: prev.reference_points.iter().map(|p| p.reaction).collect(),
            contacts: prev.contacts.clone(),
        }
    }
}

impl FrameRecorder {
    #[allow(clippy::too_many_arguments)]
    fn push(
        &mut self,
        run: &Run,
        history: &mut History,
        lambda: f64,
        u: &[f64],
        couplings: &CouplingState,
        at: &Evaluation,
        reacted: bool,
        warnings: &mut Vec<String>,
    ) -> Result<()> {
        if self.frames_full {
            return Ok(());
        }
        let mesh = run.problem.mesh;
        let start = self.start.take();
        let (reaction, point_reaction): (Vec<(usize, [f64; 3])>, Vec<[f64; 6]>) = if let Some(s) = &start {
            (s.reaction.clone(), s.points.clone())
        } else if reacted {
            let out_of_balance: Vec<f64> = at.internal.iter().zip(&at.external).map(|(a, b)| a - b).collect();
            let (nodes, _, points) = split(&run.problem.couplings.reactions(couplings, &run.problem.red, &out_of_balance), mesh);
            let reaction = nodes.into_iter().enumerate().filter(|(_, f)| f.iter().any(|c| *c != 0.0)).collect();
            (reaction, points)
        } else {
            (Vec::new(), vec![[0.0; 6]; mesh.points.len()])
        };
        let these = self.values.saturating_add(reaction.len().saturating_mul(4)).saturating_add(12 * mesh.points.len());
        if self.frame_values.saturating_add(these) > MAX_FRAME_VALUES {
            warnings.push(format!("the frames stop at load factor {lambda}: the step keeps at most {MAX_FRAME_VALUES} values"));
            self.frames_full = true;
            return Ok(());
        }
        self.frame_values += these;
        let (displacement, _, point_motion) = split(u, mesh);
        let reference_points =
            point_motion.into_iter().zip(point_reaction).map(|(displacement, reaction)| PointFrame { displacement, reaction }).collect();
        if !self.fields_full && self.field_values.saturating_add(self.fields) > MAX_FIELD_VALUES {
            warnings.push(format!(
                "the frames keep their stress, plastic strain and contact fields up to the one before load factor {lambda}: the step keeps at most {MAX_FIELD_VALUES} field values"
            ));
            self.fields_full = true;
        }
        let (stress, contacts, plastic_strain, element_plastic_strain) = if self.fields_full {
            (Vec::new(), Vec::new(), Vec::new(), Vec::new())
        } else {
            self.field_values += self.fields;
            let augmentations = history.increments.iter().map(|i| i.augmentations).sum();
            let contacts = match start {
                Some(s) => s.contacts,
                None => run.problem.contacts.iter().zip(&at.contact).map(|(c, s)| c.result(mesh, s, augmentations)).collect(),
            };
            let state = if self.frame_stress { Some(stresses(mesh, &run.problem, u, &displacement, lambda, &at.history)?) } else { None };
            let (at_points, plastic) = match (self.frame_plastic, state.as_ref()) {
                (false, _) => (Vec::new(), Vec::new()),
                (true, Some(s)) => (s.elements.iter().map(|e| e.plastic_strain.clone()).collect(), s.plastic_strain.clone()),
                (true, None) => plastic_strains(mesh, &run.problem, &at.history)?,
            };
            (state.map(|s| s.stress).unwrap_or_default(), contacts, plastic, at_points)
        };
        history.frames.push(Frame {
            load_factor: lambda,
            displacement,
            reaction,
            reference_points,
            stress,
            contacts,
            plastic_strain,
            element_plastic_strain,
        });
        Ok(())
    }
}

/// The final state as a static result: displacements, reactions, Cauchy stresses and
/// logarithmic strains.
#[allow(clippy::too_many_arguments)]
fn finish(
    mesh: &Mesh,
    step: &Step,
    red: &Reduction,
    problem: &Problem,
    u: Vec<f64>,
    lambda: f64,
    couplings: &CouplingState,
    e: Evaluation,
    committed: &[Vec<f64>],
    history: History,
    factor_entries: usize,
    contacts: Vec<ContactResult>,
    mut warnings: Vec<String>,
) -> Result<StaticResult> {
    let (displacement, rotation, point_motion) = split(&u, mesh);
    let out_of_balance: Vec<f64> = e.internal.iter().zip(&e.external).map(|(a, b)| a - b).collect();
    let reactions = problem.couplings.reactions(couplings, red, &out_of_balance);
    let (reaction, reaction_moment, point_reaction) = split(&reactions, mesh);
    let (mut applied_total, mut reaction_total) = ([0.0; 3], [0.0; 3]);
    for (dof, (fv, rv)) in e.external.iter().zip(&reactions).enumerate() {
        let Some(d) = mesh.kind(dof).and_then(DofKind::direction) else { continue };
        if let (Some(a), Some(r)) = (applied_total.get_mut(d), reaction_total.get_mut(d)) {
            *a += fv;
            *r += rv;
        }
    }
    // What is left of the reaction of a support the step released still acts on the free
    // equations (not as a load of the step: it is not carried into the next step).
    for (eq, release) in problem.released_free.iter().enumerate() {
        if let Some(d) = red.eq_dof.get(eq).and_then(|dof| mesh.kind(*dof)).and_then(DofKind::direction)
            && let Some(a) = applied_total.get_mut(d)
        {
            *a += (1.0 - lambda) * release;
        }
    }
    let reference_points = mesh
        .points
        .iter()
        .zip(point_motion.iter().zip(&point_reaction))
        .map(|(p, (d, r))| PointResult { name: p.name.clone(), label: p.label, displacement: *d, reaction: *r })
        .collect();
    let State { elements, stress, plastic_strain } = stresses(mesh, problem, &u, &displacement, lambda, committed)?;
    let von_mises = stress.iter().map(von_mises).collect();
    let scale = crate::system::balance_scale(&applied_total, &reaction_total, &reaction);
    let ground = mesh.discrete.ground_force(&u, mesh);
    let imbalance = (0..3).map(|c| (applied_total[c] + reaction_total[c] + ground[c]).abs()).fold(0.0, f64::max);
    if scale > 0.0 && imbalance > crate::system::BALANCE_TOLERANCE * scale {
        warnings.push(format!("loads and reactions differ by {imbalance:.3e} (relative {:.1e})", imbalance / scale));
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
        shells: Vec::new(),
        beams: Vec::new(),
        reference_points,
        applied_total,
        reaction_total,
        stats: Stats { dofs: mesh.dofs(), equations: red.neq(), factor_entries, lanczos_vectors: 0 },
        warnings,
        table_ranges: Vec::new(),
        temperature: None,
        nonlinear: Some(history),
        contacts,
        plastic_strain,
    })
}

/// The element and nodal fields of one state ([`stresses`]).
struct State {
    elements: Vec<ElementStress>,
    /// Averaged at the nodes over the elements that share them.
    stress: Vec<[f64; 6]>,
    /// The equivalent plastic strain averaged at the nodes over the plastic elements that share
    /// them (zero at nodes of elastic elements only); empty when no element is plastic.
    plastic_strain: Vec<f64>,
}

/// The stresses at the state `u`, λ with the material history `committed`: every element's at its
/// integration points and extrapolated to its nodes (with the equivalent plastic strain of a
/// plastic material), and their average at the mesh's nodes (`displacement` is `u` per node).
///
/// The equivalent plastic strain goes to the nodes as the stresses do, by the element's
/// extrapolation from its integration points (Hinton and Campbell 1974), and is then averaged
/// over the plastic elements at each node only. An elastic element's zero would halve the value
/// at the edge of a plastic region and hide it from a strain-limit check. Extrapolation may
/// overshoot below zero near the elastic–plastic boundary; the equivalent plastic strain never
/// decreases from zero (its rate is √(2/3) times the non-negative consistency parameter, Simo and
/// Hughes, *Computational Inelasticity*, Springer 1998, Box 3.2), so a negative extrapolated
/// value is taken as zero.
fn stresses(mesh: &Mesh, problem: &Problem, u: &[f64], displacement: &[[f64; 3]], lambda: f64, committed: &[Vec<f64>]) -> Result<State> {
    let all_points = parallel::map_grained(mesh.elements.len(), GRAIN, |i| -> Result<(Vec<PointStress>, &'static ElementType, Rule)> {
        let el = mesh.elements.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
        let at = |err| Error::element(el.label, err);
        let ue = problem.element_vector(i, u);
        let (nodal, reference) = split_reference(el, &ue);
        let kernel = el.kernel()?;
        let history = committed.get(i).map(Vec::as_slice).unwrap_or_default();
        let material = problem.materials.get(i).ok_or_else(|| Error::Internal("element material".into()))?;
        let points = match problem.kinematics(i) {
            Some(kin) => kernel.nonlinear_stresses(material, nodal, reference, kin, problem.temperature(i, lambda).as_ref(), history),
            None => {
                let per_node: Vec<[f64; 3]> = el.nodes.iter().map(|n| displacement.get(*n).copied().unwrap_or_default()).collect();
                let thermal = problem
                    .temperature(i, lambda)
                    .map(|t| ThermalStrain { alpha: t.alpha, delta: t.nodal.iter().map(|temp| temp - t.reference).collect() });
                kernel.stresses_from(&el.d, &per_node, reference, thermal.as_ref(), None)
            }
        }
        .map_err(at)?;
        Ok((points, kernel.ty(), kernel.rule()))
    });
    let (at_points, plastic_strain) = plastic_strains(mesh, problem, committed)?;
    let mut extrapolations = Extrapolations::default();
    let mut elements = Vec::with_capacity(mesh.elements.len());
    let mut nodal_stress = NodalAverage::new(mesh.labels.len());
    for ((el, computed), plastic_strain) in mesh.elements.iter().zip(all_points).zip(at_points) {
        let (points, ty, rule) = computed?;
        let values: Vec<[f64; 6]> = points.iter().map(|p| p.stress).collect();
        let nodal = extrapolations.of(ty, rule, el.label)?.apply(&values);
        nodal_stress.add(&el.nodes, &nodal);
        elements.push(ElementStress { label: el.label, kind: el.kind, points, nodal, plastic_strain });
    }
    Ok(State { elements, stress: nodal_stress.mean(), plastic_strain })
}

/// The equivalent plastic strain of the material history `committed`: per element at its
/// integration points (empty for an elastic element), and at the nodes as [`stresses`] says
/// (empty when no element is plastic). Only the history is read, so a frame that keeps the
/// plastic strain without the stress costs no stress recovery.
fn plastic_strains(mesh: &Mesh, problem: &Problem, committed: &[Vec<f64>]) -> Result<(Vec<Vec<f64>>, Vec<f64>)> {
    let mut extrapolations = Extrapolations::default();
    let mut at_points = Vec::with_capacity(mesh.elements.len());
    let mut nodal = NodalAverage::new(mesh.labels.len());
    for (i, el) in mesh.elements.iter().enumerate() {
        let material = problem.materials.get(i).ok_or_else(|| Error::Internal("element material".into()))?;
        let len = material.history_len();
        if !matches!(material, MaterialModel::Plastic(_)) || len == 0 {
            at_points.push(Vec::new());
            continue;
        }
        let kernel = el.kernel()?;
        let history = committed.get(i).map(Vec::as_slice).unwrap_or_default();
        let values: Vec<f64> = kernel.points_history(material, history).chunks(len).filter_map(|h| material.plastic_strain(h)).collect();
        let x = extrapolations.of(kernel.ty(), kernel.rule(), el.label)?;
        // One value per integration point, as the stresses.
        if values.len() != x.points {
            return Err(Error::Internal(format!(
                "element {}: {} equivalent plastic strains for the {} integration points its extrapolation takes",
                el.label,
                values.len(),
                x.points
            )));
        }
        let at_nodes = x.apply(&values.iter().map(|v| [*v]).collect::<Vec<_>>());
        nodal.add(&el.nodes, &at_nodes.iter().map(|[v]| [v.max(0.0)]).collect::<Vec<_>>());
        at_points.push(values);
    }
    let any = at_points.iter().any(|p| !p.is_empty());
    let nodal = if any { nodal.mean().into_iter().map(|[v]| v).collect() } else { Vec::new() };
    Ok((at_points, nodal))
}

/// The extrapolations of the element types and rules met so far.
#[derive(Default)]
struct Extrapolations(Vec<(&'static ElementType, Rule, Extrapolation)>);

impl Extrapolations {
    fn of(&mut self, ty: &'static ElementType, rule: Rule, label: u32) -> Result<&Extrapolation> {
        let index = match self.0.iter().position(|(t, r, _)| std::ptr::eq(*t, ty) && *r == rule) {
            Some(i) => i,
            None => {
                self.0.push((ty, rule, extrapolation(ty, rule).map_err(|err| Error::element(label, err))?));
                self.0.len() - 1
            }
        };
        self.0.get(index).map(|(_, _, x)| x).ok_or_else(|| Error::Internal("extrapolation".into()))
    }
}

/// Element values at their nodes, summed and counted per mesh node, then averaged (zero where
/// no element added any).
struct NodalAverage<const N: usize> {
    sum: Vec<[f64; N]>,
    count: Vec<u32>,
}

impl<const N: usize> NodalAverage<N> {
    fn new(nodes: usize) -> Self {
        NodalAverage { sum: vec![[0.0; N]; nodes], count: vec![0; nodes] }
    }

    fn add(&mut self, nodes: &[usize], values: &[[f64; N]]) {
        for (n, v) in nodes.iter().zip(values) {
            if let (Some(acc), Some(c)) = (self.sum.get_mut(*n), self.count.get_mut(*n)) {
                for k in 0..N {
                    acc[k] += v[k];
                }
                *c += 1;
            }
        }
    }

    fn mean(self) -> Vec<[f64; N]> {
        self.sum.into_iter().zip(self.count).map(|(s, c)| if c > 0 { s.map(|v| v / f64::from(c)) } else { [0.0; N] }).collect()
    }
}

/// What one arc-length increment starts from: the tangent at the converged state, factored, and
/// the tangent displacement of the unit load.
struct ArcStart {
    factor: Symmetric,
    load_displacement: Vec<f64>,
}

impl Run<'_> {
    /// The arc length's inner product of two motions over the free equations: translations as
    /// they are, rotations times L² (the translation a rotation gives at the model's size), so
    /// the arc is a length² in any unit system and at any size of the part. Without rotations (or
    /// on a zero-span single-kind model) it is the plain dot product, term for term.
    fn arc_dot(&self, a: &[f64], b: &[f64]) -> f64 {
        match self.length {
            Some(length) => {
                let lever = length * length;
                a.iter().zip(b).zip(&self.rotation_eq).map(|((x, y), &is_rot)| if is_rot { x * y * lever } else { x * y }).sum()
            }
            None => dot(a, b),
        }
    }

    /// The tangent at (state, λ) factored (Cholesky, or LDLᵀ past a critical point), the unit load
    /// ∂r/∂λ at that state over the free equations (the loads at factor 1, less K T_p u_p for
    /// prescribed motions), and the Woodbury skew prep.
    fn arc_tangent(
        &mut self,
        e: &mut Evaluation,
        state: &NonlinearState,
        u: &[f64],
        first: bool,
    ) -> std::result::Result<(Symmetric, TangentPrep, Vec<f64>), Failure> {
        let mut g = self.problem.red.restrict(&self.problem.reference_load(u)?);
        let k = e.tangent.take().ok_or_else(|| Failure::Fatal(Error::Internal("tangent".into())))?;
        if self.problem.red.largest_prescribed() > 0.0 {
            g.iter_mut().zip(prescribed_force(&self.problem.red, &k, 1.0)).for_each(|(a, b)| *a -= b);
        }
        g.iter_mut().zip(&self.problem.released_free).for_each(|(a, b)| *a -= b);
        e.tangent = Some(k);
        let (factor, prep) = self.assemble_and_factor(state, e, first)?;
        Ok((factor, prep, g))
    }

    /// The converged state's tangent (from its evaluation `e`, which keeps its forces) and the
    /// unit load's tangent displacement.
    fn arc_start(&mut self, e: &mut Evaluation, state: &NonlinearState, lambda: f64, first: bool) -> std::result::Result<ArcStart, Failure> {
        self.problem.couplings.sync_reduction(&state.couplings, &mut self.problem.red);
        let u = self.problem.expand_state(state, lambda);
        let (factor, prep, mut g) = self.arc_tangent(e, state, &u, first)?;
        prep.solve(&factor, &mut g)?;
        if g.iter().any(|v| !v.is_finite()) || norm_inf(&g) == 0.0 {
            return Err(Failure::Fatal(Error::Invalid("the step's loads do not move the model, so an arc length cannot be measured".into())));
        }
        Ok(ArcStart { factor, load_displacement: g })
    }

    /// One arc-length increment from the converged (state0, λ0) (M. A. Crisfield, *A fast
    /// incremental/iterative solution procedure that handles "snap-through"*, Computers &
    /// Structures 13:55–62, 1981): the constraint Δqᵀ W Δq + w Δλ² = Δl² (W the identity on
    /// translations and L² on rotations, [`Run::arc_dot`]; w = 0 cylindrical, w = ‖q_f‖²_W
    /// spherical) with the load factor an unknown. Predictor along the tangent, its sign
    /// by the angle with the last increment (M. Feng, D. Perić, D. R. J. Owen, *A new criterion for
    /// determination of initial loading parameter in arc-length methods*, Computers & Structures
    /// 58(3):479–485, 1996); each correction δq = δq_r + δλ δq_g solves the quadratic for δλ and
    /// takes the root whose increment is closest in direction to the previous iterate's (the
    /// angle criterion, Crisfield 1981).
    #[allow(clippy::too_many_arguments)]
    fn arc_increment(
        &mut self,
        state0: &NonlinearState,
        lambda0: f64,
        start: &ArcStart,
        arc: f64,
        weight: f64,
        previous: Option<&(Vec<f64>, f64)>,
        iterations: &mut Vec<Iteration>,
    ) -> std::result::Result<(NonlinearState, f64, Evaluation), Failure> {
        let tol = self.settings.tolerances;
        let qg = &start.load_displacement;
        let sign = match previous {
            Some((dq, dl)) if self.arc_dot(dq, qg) + weight * dl < 0.0 => -1.0,
            _ => 1.0,
        };
        let mut dlam = sign * arc / (self.arc_dot(qg, qg) + weight).sqrt();
        let mut dq: Vec<f64> = qg.iter().map(|g| dlam * g).collect();
        let mut current = self.problem.advance_state(state0, &dq, 1.0, lambda0 + dlam);
        let mut correction = f64::INFINITY;
        let mut first_energy: Option<f64> = None;
        let max_iterations = usize::try_from(self.settings.max_iterations).unwrap_or(usize::MAX);
        for it in 0..=max_iterations {
            let mut e = self.state(&current, lambda0 + dlam, true)?;
            let r = self.residual(&e, lambda0 + dlam);
            let force = self.force_measure(&r);
            if !force.is_finite() {
                return Err(Failure::Cutback("the residual is not finite".into()));
            }
            if it > 0 && ((force <= tol.force && correction <= tol.displacement) || force <= ROUND_OFF * tol.force) {
                return Ok((current, lambda0 + dlam, e));
            }
            if it == max_iterations {
                break;
            }
            if self.iterations >= self.limits.max_newton_iterations {
                return Err(Failure::Fatal(Error::Limit(format!(
                    "the step took {} Newton iterations, the limit (raise max_newton_iterations or loosen the tolerances)",
                    self.iterations
                ))));
            }
            self.iterations += 1;
            let u = self.problem.expand_state(&current, lambda0 + dlam);
            let (factor, prep, mut dqg) = self.arc_tangent(&mut e, &current, &u, false)?;
            let mut dqr = r.clone();
            prep.solve(&factor, &mut dqr)?;
            prep.solve(&factor, &mut dqg)?;
            // (Δq + δq_r + δλ δq_g)² + w (Δλ + δλ)² = Δl².
            let base: Vec<f64> = dq.iter().zip(&dqr).map(|(a, b)| a + b).collect();
            let a = self.arc_dot(&dqg, &dqg) + weight;
            let b = 2.0 * (self.arc_dot(&dqg, &base) + weight * dlam);
            let c = self.arc_dot(&base, &base) + weight * dlam * dlam - arc * arc;
            let disc = b * b - 4.0 * a * c;
            if !(disc >= 0.0) || !(a > 0.0) {
                return Err(Failure::Cutback("the arc-length constraint has no real root (the arc is too long here)".into()));
            }
            let root = disc.sqrt();
            // Stable roots of a x² + b x + c (no cancellation).
            let qr = -0.5 * (b + b.signum() * root);
            let roots = if qr == 0.0 { [0.0, 0.0] } else { [qr / a, c / qr] };
            let cosine = |dl: f64| self.arc_dot(&dq, &base) + dl * self.arc_dot(&dq, &dqg) + weight * dlam * (dlam + dl);
            let dl = if cosine(roots[0]) >= cosine(roots[1]) { roots[0] } else { roots[1] };
            let step: Vec<f64> = dqr.iter().zip(&dqg).map(|(r, g)| r + dl * g).collect();
            if step.iter().any(|v| !v.is_finite()) {
                return Err(Failure::Cutback("the arc-length correction is not finite".into()));
            }
            dlam += dl;
            current = self.problem.advance_state(&current, &step, 1.0, lambda0 + dlam);
            dq = self.problem.diff_state(state0, &current);
            let (translated, rotated) = norm_inf_split(&dq, &self.rotation_eq);
            correction = self.correction_measure(&step, 1.0, self.motion_references(translated, rotated));
            let energy = dot(&step, &r).abs();
            let first = *first_energy.get_or_insert(energy);
            iterations.push(Iteration {
                force,
                displacement: correction,
                energy: if first > 0.0 { energy / first } else { 0.0 },
                line_search: 1.0,
                negative_pivots: factor.inertia().negative,
                augmentation: 0,
            });
        }
        Err(Failure::Cutback(format!("no convergence in {} iterations", self.settings.max_iterations)))
    }
}

/// Follow a step's equilibrium path by arc length (Riks 1979, Crisfield 1981): the load factor
/// is an unknown, so the path goes through limit points. The first increment's load factor
/// change is the step's initial increment, which sets the arc length; increments grow and
/// shrink as under load control (the arc length in proportion, within the minimum and maximum
/// increments' arcs). The tangent at every converged state is factored for the next predictor
/// (Cholesky, LDLᵀ when indefinite); its negative eigenvalues are recorded per increment, and
/// where their count changes a critical point is reported: a limit point when the load factor
/// turns there, a bifurcation otherwise. The step ends at the maximum load factor, at the
/// displacement limit, or at its increment cap (with a warning).
fn arc_length(
    run: &mut Run,
    arc: &ArcLength,
    step: &Step,
    history: &mut History,
    warnings: &mut Vec<String>,
    recorder: &mut FrameRecorder,
) -> Result<(NonlinearState, f64, Option<Evaluation>)> {
    let settings = run.settings;
    let limit = match &arc.displacement_limit {
        Some(l) => {
            let mesh = run.problem.mesh;
            let slot =
                mesh.node(l.node).ok_or_else(|| Error::Invalid(format!("the displacement limit's node {} has no degrees of freedom", l.node)))?;
            let dofs = translations(mesh, slot)?;
            let dof = dofs
                .get(usize::from(l.direction).saturating_sub(1))
                .copied()
                .ok_or_else(|| Error::Invalid(format!("the displacement limit's node {} has no direction {}", l.node, l.direction)))?;
            Some((dof, l.displacement.abs()))
        }
        None => None,
    };
    let fatal = |f: Failure| match f {
        Failure::Fatal(e) => e,
        Failure::Cutback(m) => Error::NotConverged(format!("step `{}`: {m}", step.name)),
    };
    let mut state = NonlinearState { q: vec![0.0; run.problem.red.neq()], couplings: run.couplings_committed.clone() };
    let mut lambda = 0.0f64;
    let met = |u: &[f64]| limit.is_some_and(|(dof, value)| u.get(dof).is_some_and(|x| x.abs() >= value));
    // A displacement limit the inherited state already meets ends the step where it starts.
    if met(&run.problem.expand_state(&state, lambda)) {
        return Ok((state, lambda, None));
    }
    let mut initial = run.state(&state, lambda, true).map_err(fatal)?;
    let mut start = run.arc_start(&mut initial, &state, lambda, true).map_err(fatal)?;
    // States: load factor and negative eigenvalues, from the undeformed one.
    let mut states: Vec<(usize, f64, usize)> = vec![(0, 0.0, start.factor.inertia().negative)];
    let scale = (run.arc_dot(&start.load_displacement, &start.load_displacement)).sqrt();
    let weight = if arc.constraint == ArcConstraint::Spherical { scale * scale } else { 0.0 };
    let unit = (scale * scale + weight).sqrt();
    let mut size = settings.initial_increment * unit;
    let (smallest, largest) = (settings.min_increment * unit, settings.max_increment * unit);
    let mut previous: Option<(Vec<f64>, f64)> = None;
    let mut fast = 0usize;
    let mut last: Option<Evaluation> = None;
    let max_increments = usize::try_from(settings.max_increments).unwrap_or(usize::MAX);
    loop {
        fieldcraft_model::progress::check()?;
        if history.increments.len() >= max_increments {
            warnings.push(format!(
                "the arc-length step `{}` ended at its cap of {} increments, at load factor {lambda:.6}",
                step.name, settings.max_increments
            ));
            break;
        }
        let number = history.increments.len() + 1;
        let mut iterations = Vec::new();
        match run.arc_increment(&state, lambda, &start, size, weight, previous.as_ref(), &mut iterations) {
            Ok((state1, lambda1, mut evaluation)) => {
                let change = lambda1 - lambda;
                previous = Some((run.problem.diff_state(&state, &state1), change));
                let count = iterations.len();
                (state, lambda) = (state1, lambda1);
                run.commit_increment(&state, lambda, &evaluation);
                let u = run.problem.expand_state(&state, lambda);
                recorder.push(run, history, lambda, &u, &state.couplings, &evaluation, true, warnings)?;
                start = run.arc_start(&mut evaluation, &state, lambda, false).map_err(fatal)?;
                let negative = start.factor.inertia().negative;
                history.increments.push(Increment {
                    number,
                    load_factor: lambda,
                    size: change,
                    iterations,
                    converged: true,
                    cutback: None,
                    negative_pivots: negative,
                    augmentations: 0,
                });
                states.push((number, lambda, negative));
                last = Some(evaluation);
                fast = if count <= FAST_ITERATIONS { fast + 1 } else { 0 };
                if fast >= 2 {
                    size *= GROWTH;
                } else if count > SLOW_ITERATIONS {
                    size *= SHRINK;
                }
                size = size.clamp(smallest, largest);
                if lambda >= arc.max_load_factor || met(&u) {
                    break;
                }
            }
            Err(Failure::Fatal(e)) => return Err(e),
            Err(Failure::Cutback(reason)) => {
                history.increments.push(Increment {
                    number,
                    load_factor: lambda,
                    size: 0.0,
                    iterations,
                    converged: false,
                    cutback: Some(reason.clone()),
                    negative_pivots: 0,
                    augmentations: 0,
                });
                fast = 0;
                size *= CUTBACK;
                if size < smallest * (1.0 - SAME_TIME) {
                    return Err(Error::NotConverged(format!(
                        "arc-length step `{}` stopped at load factor {lambda:.6}: an increment failed ({reason}) and a shorter arc would be below the minimum increment",
                        step.name
                    )));
                }
            }
        }
    }
    history.critical_points = critical_points(&states);
    Ok((state, lambda, last))
}

/// Critical points from the converged states' (increment, load factor, negative eigenvalues):
/// where the count changes, a limit point if the load factor turns within a state of it, a
/// bifurcation otherwise.
fn critical_points(states: &[(usize, f64, usize)]) -> Vec<CriticalPoint> {
    let mut out = Vec::new();
    for k in 1..states.len() {
        let (Some(&(_, l0, n0)), Some(&(increment, _, n1))) = (states.get(k - 1), states.get(k)) else { continue };
        if n0 == n1 {
            continue;
        }
        let around: Vec<f64> = states.get(k.saturating_sub(2)..(k + 2).min(states.len())).unwrap_or_default().iter().map(|s| s.1).collect();
        let turns = around.windows(3).any(|w| (w[1] - w[0]) * (w[2] - w[1]) < 0.0);
        let (kind, load_factor) = if turns {
            // The extreme load factor next to the change.
            let rising = around.windows(2).next().is_some_and(|w| w[1] >= w[0]);
            let extreme =
                if rising { around.iter().copied().fold(f64::NEG_INFINITY, f64::max) } else { around.iter().copied().fold(f64::INFINITY, f64::min) };
            (CriticalKind::Limit, extreme)
        } else {
            (CriticalKind::Bifurcation, l0)
        };
        out.push(CriticalPoint { kind, increment, load_factor, negative_before: n0, negative_after: n1 });
    }
    out
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use super::*;
    use crate::analysis::reduction;
    use fieldcraft_model::{
        Contact, ContactSurfaces, Coupling, CouplingKind, Directional, Distribution, Dofs, Elastic, ElementFace, ElementKind, Formulation, Hardening,
        Material, ReferencePoint, Section, Set, Target, Thermal,
    };

    fn coupled_cantilever_model(max_iterations: u32, force: [f64; 3], moment: [f64; 3]) -> Model {
        let mut model = Model::default();
        for ix in 0..=2u32 {
            for iy in 0..=1u32 {
                for iz in 0..=1u32 {
                    let label = ix * 4 + iy * 2 + iz + 1;
                    model.set_node(label, [f64::from(ix), f64::from(iy), f64::from(iz)]).unwrap();
                }
            }
        }
        for ix in 0..2u32 {
            let b = ix * 4;
            let nodes = vec![b + 1, b + 5, b + 7, b + 3, b + 2, b + 6, b + 8, b + 4];
            model.set_element(ix + 1, ElementKind::Hex8, nodes).unwrap();
        }
        model.add_set("all", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
        model.add_set("root", Set { nodes: (1..=4).collect(), ..Set::default() }).unwrap();
        model.add_set("tip", Set { nodes: (9..=12).collect(), ..Set::default() }).unwrap();
        model.add_material("Elastic", Material { elastic: Some(Elastic::Isotropic { young: 2.0e6, poisson: 0.3 }), ..Material::default() }).unwrap();
        model
            .add_section(
                "Solid",
                Section {
                    set: "all".into(),
                    material: "Elastic".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_reference_point("End", ReferencePoint { xyz: [2.0, 0.5, 0.5], label: 0 }).unwrap();
        model
            .add_coupling(
                "EndCoupling",
                Coupling { reference_point: "End".into(), set: "tip".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() },
            )
            .unwrap();
        model
            .add_boundary_condition("Clamp", BoundaryCondition::Displacement { target: Target::Set("root".into()), values: [Some(0.0); 6] })
            .unwrap();
        model
            .add_load("TipForce", Load::Force { target: Target::ReferencePoint("End".into()), vector: force, distribution: Distribution::Total })
            .unwrap();
        model
            .add_load("TipMoment", Load::Moment { target: Target::ReferencePoint("End".into()), vector: moment, distribution: Distribution::Total })
            .unwrap();
        model
            .add_step(
                Step::new(
                    "Step",
                    Procedure::NonlinearStatic(NonlinearStatic {
                        nonlinear_geometry: true,
                        max_iterations,
                        initial_increment: 0.2,
                        min_increment: 1e-4,
                        max_increment: 0.5,
                        ..NonlinearStatic::default()
                    }),
                ),
                None,
            )
            .unwrap();
        model.set_boundary_condition_active("Step", "Clamp", true).unwrap();
        model.set_load_active("Step", "TipForce", true).unwrap();
        model.set_load_active("Step", "TipMoment", true).unwrap();
        model
    }

    fn with_coupled_run<T>(model: &Model, f: impl FnOnce(&mut Run<'_>) -> T) -> T {
        let limits = Limits::default();
        let resolved = model.resolve().unwrap();
        let step = model.step("Step").unwrap();
        let Procedure::NonlinearStatic(settings) = &step.procedure else { panic!("test step") };
        let mesh = Mesh::new(model, &resolved, limits.max_dofs).unwrap();
        let graph = pattern(&mesh);
        let mut warnings = Vec::new();
        let setup = Setup { model, resolved: &resolved, mesh: &mesh, step, sector: None };
        let red = reduction(&setup, true, &graph, budget(&limits, &mesh, &graph, 1), &mut warnings).unwrap();
        let couplings = FiniteCouplings::new(model, &resolved, &mesh, step, &red, settings.nonlinear_geometry).unwrap();
        let dead = loads(model, &resolved, &mesh, step, &red.active).unwrap();
        let element_kinds: Vec<_> = mesh.elements.iter().map(|e| e.kernel().unwrap().dofs().node).collect();
        let element_dofs: Vec<Vec<usize>> = mesh.elements.iter().zip(&element_kinds).map(|(e, k)| e.dofs(&mesh.layout, *k).unwrap()).collect();
        let materials: Vec<MaterialModel> = mesh.elements.iter().map(|e| MaterialModel::from_elasticity(&e.d, e.hyperelastic.as_ref())).collect();
        let (mesh_tangent, nonlinear_elements) =
            assemble_linear_stiffness(&mesh, settings.nonlinear_geometry, &materials, &element_dofs, &element_kinds, &graph).unwrap();
        let problem = Problem {
            mesh: &mesh,
            red,
            couplings,
            u0: Vec::new(),
            committed0: vec![Vec::new(); mesh.elements.len()],
            contact0: Vec::new(),
            dead_start: vec![0.0; mesh.dofs()],
            dead_end: dead,
            released_free: Vec::new(),
            scheduled: Vec::new(),
            followers: Vec::new(),
            springs: None,
            mesh_tangent,
            nonlinear_elements,
            finite: settings.nonlinear_geometry,
            element_dofs,
            element_kinds,
            materials,
            prev_temps: None,
            field: None,
            graph,
            contacts: Vec::new(),
        };
        let rotation: Vec<bool> =
            (0..mesh.dofs()).map(|d| matches!(mesh.layout.locate(d), Some((_, DofKind::Rx | DofKind::Ry | DofKind::Rz)))).collect();
        let is_rotation = |d: usize| rotation.get(d).copied().unwrap_or(false);
        let prescribed = (problem.red.largest_prescribed_where(|d| !is_rotation(d)), problem.red.largest_prescribed_where(is_rotation));
        let rotation_eq: Vec<bool> = problem.red.eq_dof.iter().map(|d| is_rotation(*d)).collect();
        let committed = vec![Vec::new(); mesh.elements.len()];
        let couplings_committed = CouplingState::identity(problem.couplings.items.len());
        let mut run = Run {
            problem,
            settings,
            limits: &limits,
            force_scale: 0.0,
            force_floor: None,
            moment_scale: 0.0,
            moment_floor: 0.0,
            length: Some(6.0f64.sqrt()),
            prescribed,
            rotation_eq,
            rotation,
            iterations: 0,
            factor_entries: 0,
            committed,
            couplings_committed,
            undeformed: None,
            contact: Vec::new(),
            reference: vec![0.0; mesh.dofs()],
            band: 0.0,
            stop_band: 0.0,
            stop_scale: Vec::new(),
            augmentations: 0,
            augmentation: 0,
            converged_scale: 0.0,
            converged_moment: 0.0,
        };
        f(&mut run)
    }

    #[test]
    fn consistent_tangent_matches_central_finite_difference_at_finite_rotation() {
        // Non-zero 3D tip force + large 3D tip moment ensure large spatial rotation, non-zero
        // coupling geometric stiffness K_G^sym, and non-zero Woodbury skew term +1/2 [m_nodal]x.
        let model = coupled_cantilever_model(25, [4.0e4, -3.0e4, 5.0e4], [3.0e4, 8.0e4, -4.0e4]);
        with_coupled_run(&model, |run| {
            let neq = run.problem.red.neq();
            let s0 = NonlinearState { q: vec![0.0; neq], couplings: run.couplings_committed.clone() };
            let c1 = match run.increment(&s0, None, None, 0.3, 0.3, &mut Vec::new()) {
                Ok(c) => c,
                Err(Failure::Cutback(m)) => panic!("cutback: {m}"),
                Err(Failure::Fatal(e)) => panic!("fatal: {e}"),
            };
            run.commit_increment(&c1.state, 0.3, &c1.evaluation);

            // Perturb away from equilibrium at lambda = 0.65 so the residual and m_nodal skew
            // term are both genuinely large while elements remain well-conditioned.
            let mut perturb = vec![0.0; neq];
            for (i, p) in perturb.iter_mut().enumerate() {
                *p = if run.rotation_eq[i] { 0.08 * ((i % 3) as f64 - 1.0) + 0.05 } else { 0.005 * ((i % 3) as f64 - 1.0) };
            }
            let trial = run.problem.advance_state(&c1.state, &perturb, 1.0, 0.65);
            let mut eval = match run.state(&trial, 0.65, true) {
                Ok(e) => e,
                Err(Failure::Cutback(m)) => panic!("cutback: {m}"),
                Err(Failure::Fatal(e)) => panic!("fatal: {e}"),
            };
            let out_of_balance: Vec<f64> = eval.internal.iter().zip(&eval.external).map(|(a, b)| a - b).collect();
            let (_, skew_blocks) = run.problem.couplings.geometric_stiffness(&trial.couplings, &run.problem.red, &out_of_balance);
            assert!(!skew_blocks.is_empty(), "expected non-zero Free3 skew coupling block at unconverged state");

            let (factor, prep) = match run.assemble_and_factor(&trial, &mut eval, false) {
                Ok(fp) => fp,
                Err(Failure::Cutback(m)) => panic!("cutback: {m}"),
                Err(Failure::Fatal(e)) => panic!("fatal: {e}"),
            };

            let eps = 1e-7;
            let mut worst_rel = 0.0f64;
            let mut residual_scale = 0.0f64;
            for j in 0..neq {
                let mut unit = vec![0.0; neq];
                unit[j] = 1.0;
                let sp = run.problem.advance_state(&trial, &unit, eps, 0.65);
                let sm = run.problem.advance_state(&trial, &unit, -eps, 0.65);
                let ep = match run.state(&sp, 0.65, false) {
                    Ok(e) => e,
                    Err(Failure::Cutback(m)) => panic!("cutback: {m}"),
                    Err(Failure::Fatal(e)) => panic!("fatal: {e}"),
                };
                let rp = free_residual(&run.problem.red, &ep);
                let em = match run.state(&sm, 0.65, false) {
                    Ok(e) => e,
                    Err(Failure::Cutback(m)) => panic!("cutback: {m}"),
                    Err(Failure::Fatal(e)) => panic!("fatal: {e}"),
                };
                let rm = free_residual(&run.problem.red, &em);
                residual_scale = rp.iter().chain(&rm).fold(residual_scale, |m, v| m.max(v.abs()));
                // r = -g_red => K_T e_j = -(r(q + eps e_j) - r(q - eps e_j)) / (2 eps).
                let mut fd_col: Vec<f64> = rp.iter().zip(&rm).map(|(a, b)| -(a - b) / (2.0 * eps)).collect();
                prep.solve(&factor, &mut fd_col).unwrap();
                assert!(fd_col.iter().all(|x| x.is_finite()), "non-finite entry in consistent tangent check col {j}");
                let col_err = fd_col.iter().enumerate().map(|(i, x)| (x - unit[i]).abs()).fold(0.0, f64::max);
                worst_rel = worst_rel.max(col_err);
            }
            // A central difference of residuals errs per entry by at most `ULPS · ε · max|r| / eps`
            // (each residual entry sums at most 8 elements × 8 integration points = 64 terms, each good to
            // ε/2, so `ULPS = 32`; truncation, `eps²·r‴/6`, is far below it at this step). The inverse
            // tangent carries that into the check scaled by `‖K⁻¹‖∞`, the largest absolute row sum of K⁻¹,
            // taken here from its columns (one solve per unit vector).
            const RESIDUAL_ULPS: f64 = 32.0;
            let mut row_sums = vec![0.0f64; neq];
            for j in 0..neq {
                let mut column = vec![0.0; neq];
                column[j] = 1.0;
                prep.solve(&factor, &mut column).unwrap();
                for (sum, v) in row_sums.iter_mut().zip(&column) {
                    *sum += v.abs();
                }
            }
            let inverse_norm = row_sums.iter().fold(0.0f64, |m, v| m.max(*v));
            let bound = RESIDUAL_ULPS * f64::EPSILON * residual_scale / eps * inverse_norm;
            assert!(worst_rel < bound, "consistent tangent inverse * K_FD != I (worst error {worst_rel:.3e}, roundoff bound {bound:.3e})");
        });
    }

    #[test]
    fn cutback_failed_increment_restores_committed_coupling_state() {
        let model = coupled_cantilever_model(4, [0.0, 0.0, 2.0e4], [0.0, 1.2e5, 0.0]);
        with_coupled_run(&model, |run| {
            let neq = run.problem.red.neq();
            let s0 = NonlinearState { q: vec![0.0; neq], couplings: run.couplings_committed.clone() };
            let c1 = match run.increment(&s0, None, None, 0.02, 0.02, &mut Vec::new()) {
                Ok(c) => c,
                Err(Failure::Cutback(m)) => panic!("small step cutback: {m}"),
                Err(Failure::Fatal(e)) => panic!("fatal: {e}"),
            };
            run.commit_increment(&c1.state, 0.02, &c1.evaluation);
            let committed_after_first = run.couplings_committed.clone();
            assert_ne!(committed_after_first, CouplingState::identity(1));

            // Attempt an impossible increment (huge load jump with max_iterations = 4) -> Cutback.
            let failed = run.increment(&c1.state, None, None, 500.0, 499.98, &mut Vec::new());
            assert!(matches!(failed, Err(Failure::Cutback(_))), "expected cutback on huge load jump");
            assert_eq!(run.couplings_committed, committed_after_first, "failed increment must leave committed coupling state intact");

            // Syncing reduction back to committed state and expanding restores exact committed positions.
            run.problem.couplings.sync_reduction(&run.couplings_committed, &mut run.problem.red);
            let u_restored = run.problem.expand_state(&c1.state, 0.02);
            assert_eq!(u_restored, run.reference);
        });
    }

    fn build_hex8_cantilever(
        nx: u32,
        ny: u32,
        nz: u32,
        size: [f64; 3],
        plastic_cols: u32,
        tip_force: [f64; 3],
        with_thermal: bool,
        nonlinear_geometry: bool,
        line_search: bool,
        increment: f64,
    ) -> Model {
        let mut model = Model::default();
        let node_label = |ix: u32, iy: u32, iz: u32| ix * (ny + 1) * (nz + 1) + iy * (nz + 1) + iz + 1;
        let mut root_nodes = Vec::new();
        let mut tip_nodes = Vec::new();
        let mut hot_nodes = Vec::new();
        for ix in 0..=nx {
            for iy in 0..=ny {
                for iz in 0..=nz {
                    let label = node_label(ix, iy, iz);
                    let xyz =
                        [size[0] * f64::from(ix) / f64::from(nx), size[1] * f64::from(iy) / f64::from(ny), size[2] * f64::from(iz) / f64::from(nz)];
                    model.set_node(label, xyz).unwrap();
                    if ix == 0 {
                        root_nodes.push(label);
                    }
                    if ix == nx {
                        tip_nodes.push(label);
                    }
                    if iz == nz {
                        hot_nodes.push(label);
                    }
                }
            }
        }
        let mut plastic_elems = Vec::new();
        let mut elastic_elems = Vec::new();
        for ix in 0..nx {
            for iy in 0..ny {
                for iz in 0..nz {
                    let eid = ix * ny * nz + iy * nz + iz + 1;
                    let nodes = vec![
                        node_label(ix, iy, iz),
                        node_label(ix + 1, iy, iz),
                        node_label(ix + 1, iy + 1, iz),
                        node_label(ix, iy + 1, iz),
                        node_label(ix, iy, iz + 1),
                        node_label(ix + 1, iy, iz + 1),
                        node_label(ix + 1, iy + 1, iz + 1),
                        node_label(ix, iy + 1, iz + 1),
                    ];
                    model.set_element(eid, ElementKind::Hex8, nodes).unwrap();
                    if ix < plastic_cols {
                        plastic_elems.push(eid);
                    } else {
                        elastic_elems.push(eid);
                    }
                }
            }
        }
        model.add_set("root", Set { nodes: root_nodes, ..Set::default() }).unwrap();
        model.add_set("tip", Set { nodes: tip_nodes, ..Set::default() }).unwrap();
        if with_thermal {
            model.add_set("hot", Set { nodes: hot_nodes, ..Set::default() }).unwrap();
        }
        let thermal =
            with_thermal.then(|| Thermal { expansion: Some(Directional::Isotropic(1.2e-5)), reference_temperature: 20.0, ..Thermal::default() });
        if !elastic_elems.is_empty() {
            model.add_set("elastic", Set { elements: elastic_elems, ..Set::default() }).unwrap();
            model
                .add_material(
                    "Elastic",
                    Material { elastic: Some(Elastic::Isotropic { young: 200_000.0, poisson: 0.3 }), thermal, ..Material::default() },
                )
                .unwrap();
            model
                .add_section(
                    "ElasticSolid",
                    Section {
                        set: "elastic".into(),
                        material: "Elastic".into(),
                        kind: SectionKind::Solid {},
                        formulation: Formulation::default(),
                        reference_point: None,
                    },
                )
                .unwrap();
        }
        if !plastic_elems.is_empty() {
            model.add_set("plastic", Set { elements: plastic_elems, ..Set::default() }).unwrap();
            model
                .add_material(
                    "PlasticMat",
                    Material {
                        elastic: Some(Elastic::Isotropic { young: 200_000.0, poisson: 0.3 }),
                        plastic: Some(Plastic::Bilinear { yield_stress: 250.0, hardening_modulus: 20_000.0, hardening: Hardening::Isotropic }),
                        thermal,
                        ..Material::default()
                    },
                )
                .unwrap();
            model
                .add_section(
                    "PlasticSolid",
                    Section {
                        set: "plastic".into(),
                        material: "PlasticMat".into(),
                        kind: SectionKind::Solid {},
                        formulation: Formulation::default(),
                        reference_point: None,
                    },
                )
                .unwrap();
        }
        model
            .add_boundary_condition("Clamp", BoundaryCondition::Displacement { target: Target::Set("root".into()), values: [Some(0.0); 6] })
            .unwrap();
        let has_force = tip_force.iter().any(|v| *v != 0.0);
        if has_force {
            model
                .add_load("TipForce", Load::Force { target: Target::Set("tip".into()), vector: tip_force, distribution: Distribution::Total })
                .unwrap();
        }
        if with_thermal {
            model.add_load("Heat", Load::Temperature { target: Target::Set("hot".into()), value: 220.0 }).unwrap();
        }
        model
            .add_step(
                Step::new(
                    "Step",
                    Procedure::NonlinearStatic(NonlinearStatic {
                        nonlinear_geometry,
                        line_search,
                        initial_increment: increment,
                        min_increment: 1e-4,
                        max_increment: increment,
                        ..NonlinearStatic::default()
                    }),
                ),
                None,
            )
            .unwrap();
        model.set_boundary_condition_active("Step", "Clamp", true).unwrap();
        if has_force {
            model.set_load_active("Step", "TipForce", true).unwrap();
        }
        if with_thermal {
            model.set_load_active("Step", "Heat", true).unwrap();
        }
        model
    }

    fn build_elastic_contact_blocks(nx: u32, ny: u32) -> Model {
        let mut model = Model::default();
        let per_block_nodes = (nx + 1) * (ny + 1) * 2;
        let per_block_elems = nx * ny;
        let node_label = |block: u32, ix: u32, iy: u32, iz: u32| block * per_block_nodes + ix * (ny + 1) * 2 + iy * 2 + iz + 1;
        let mut base_nodes = Vec::new();
        let mut upper_nodes = Vec::new();
        let mut top_nodes = Vec::new();
        for block in 0..2u32 {
            for ix in 0..=nx {
                for iy in 0..=ny {
                    for iz in 0..=1u32 {
                        let label = node_label(block, ix, iy, iz);
                        model.set_node(label, [f64::from(ix), f64::from(iy), f64::from(block + iz)]).unwrap();
                        if block == 0 && iz == 0 {
                            base_nodes.push(label);
                        }
                        if block == 1 {
                            upper_nodes.push(label);
                            if iz == 1 {
                                top_nodes.push(label);
                            }
                        }
                    }
                }
            }
        }
        let mut all_elems = Vec::new();
        let mut main_faces = Vec::new();
        let mut secondary_faces = Vec::new();
        for block in 0..2u32 {
            for ix in 0..nx {
                for iy in 0..ny {
                    let eid = block * per_block_elems + ix * ny + iy + 1;
                    let nodes = vec![
                        node_label(block, ix, iy, 0),
                        node_label(block, ix + 1, iy, 0),
                        node_label(block, ix + 1, iy + 1, 0),
                        node_label(block, ix, iy + 1, 0),
                        node_label(block, ix, iy, 1),
                        node_label(block, ix + 1, iy, 1),
                        node_label(block, ix + 1, iy + 1, 1),
                        node_label(block, ix, iy + 1, 1),
                    ];
                    model.set_element(eid, ElementKind::Hex8, nodes).unwrap();
                    all_elems.push(eid);
                    if block == 0 {
                        main_faces.push(ElementFace { element: eid, face: 2 });
                    } else {
                        secondary_faces.push(ElementFace { element: eid, face: 1 });
                    }
                }
            }
        }
        model.add_set("all", Set { elements: all_elems, ..Set::default() }).unwrap();
        model.add_set("base", Set { nodes: base_nodes, ..Set::default() }).unwrap();
        model.add_set("upper", Set { nodes: upper_nodes, ..Set::default() }).unwrap();
        model.add_set("top", Set { nodes: top_nodes, ..Set::default() }).unwrap();
        model.add_set("main", Set { faces: main_faces, ..Set::default() }).unwrap();
        model.add_set("secondary", Set { faces: secondary_faces, ..Set::default() }).unwrap();
        model
            .add_material("Elastic", Material { elastic: Some(Elastic::Isotropic { young: 1000.0, poisson: 0.25 }), ..Material::default() })
            .unwrap();
        model
            .add_section(
                "Solid",
                Section {
                    set: "all".into(),
                    material: "Elastic".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model
            .add_step(
                Step::new(
                    "Step",
                    Procedure::NonlinearStatic(NonlinearStatic {
                        nonlinear_geometry: false,
                        initial_increment: 0.5,
                        max_increment: 0.5,
                        ..NonlinearStatic::default()
                    }),
                ),
                None,
            )
            .unwrap();
        for (name, values) in [
            ("base", [Some(0.0), Some(0.0), Some(0.0), None, None, None]),
            ("upper", [Some(0.0), Some(0.0), None, None, None, None]),
            ("top", [None, None, Some(-0.02), None, None, None]),
        ] {
            model.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values }).unwrap();
            model.set_boundary_condition_active("Step", name, true).unwrap();
        }
        model.add_contact("Interface", Contact::new(ContactSurfaces::Pair { main: "main".into(), secondary: "secondary".into() })).unwrap();
        model
    }

    fn build_test_problem<'a>(model: &Model, resolved: &fieldcraft_model::Resolved, mesh: &'a Mesh, step_name: &str) -> Problem<'a> {
        let limits = Limits::default();
        let step = model.step(step_name).unwrap();
        let Procedure::NonlinearStatic(settings) = &step.procedure else { panic!("expected nonlinear static step") };
        let graph = pattern(mesh);
        let mut warnings = Vec::new();
        let setup = Setup { model, resolved, mesh, step, sector: None };
        let red = reduction(&setup, true, &graph, budget(&limits, mesh, &graph, 1), &mut warnings).unwrap();
        let couplings = FiniteCouplings::new(model, resolved, mesh, step, &red, settings.nonlinear_geometry).unwrap();
        let mut dead_end = loads(model, resolved, mesh, step, &red.active).unwrap();
        let field = temperature_loads(model, resolved, mesh, step).unwrap();
        let contacts = Interface::all(model, resolved, mesh, settings.nonlinear_geometry, &mut warnings).unwrap();
        let element_kinds: Vec<DofSet> = mesh.elements.iter().map(|e| e.kernel().unwrap().dofs().node).collect();
        let element_dofs: Vec<Vec<usize>> = mesh.elements.iter().zip(&element_kinds).map(|(e, k)| e.dofs(&mesh.layout, *k).unwrap()).collect();
        let materials: Vec<MaterialModel> = mesh
            .elements
            .iter()
            .map(|e| match &e.plastic {
                Some(j2) => MaterialModel::Plastic(j2.clone()),
                None => MaterialModel::from_elasticity(&e.d, e.hyperelastic.as_ref()),
            })
            .collect();
        if let Some(field) = field.as_ref() {
            add_element_thermal_loads(&mut dead_end, mesh, field, &[], |i| {
                materials.get(i).is_some_and(|m| element_kinematics(settings.nonlinear_geometry, m).is_none())
            })
            .unwrap();
        }
        let committed0: Vec<Vec<f64>> =
            mesh.elements.iter().zip(&materials).map(|(e, m)| vec![0.0; e.kernel().unwrap().nonlinear_history_len(m)]).collect();
        let contact0: Vec<contact::Committed> = contacts.iter().map(Interface::committed).collect();
        let (mesh_tangent, nonlinear_elements) =
            assemble_linear_stiffness(mesh, settings.nonlinear_geometry, &materials, &element_dofs, &element_kinds, &graph).unwrap();
        Problem {
            mesh,
            red,
            couplings,
            u0: Vec::new(),
            committed0,
            contact0,
            dead_start: vec![0.0; mesh.dofs()],
            dead_end,
            released_free: Vec::new(),
            scheduled: Vec::new(),
            followers: Vec::new(),
            springs: None,
            mesh_tangent,
            nonlinear_elements,
            finite: settings.nonlinear_geometry,
            element_dofs,
            element_kinds,
            materials,
            prev_temps: None,
            field,
            graph,
            contacts,
        }
    }

    /// Higham's `γ_n = n u / (1 − n u)` with IEEE-754 binary64 unit roundoff `u = ε / 2`
    /// (N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM 2002, §3.1).
    fn higham_gamma(n: usize) -> f64 {
        let nu = (n as f64) * (0.5 * f64::EPSILON);
        nu / (1.0 - nu)
    }

    /// Test-only uncached reference evaluator: evaluates every element individually (using
    /// `kernel.stiffness` for linear elastic elements and `problem.element` for nonlinear ones)
    /// without using `problem.mesh_tangent`.
    fn evaluate_uncached_reference(
        problem: &Problem<'_>,
        u: &[f64],
        lambda: f64,
        tangent: bool,
        committed: &[Vec<f64>],
        contact: &[contact::Committed],
        reference: &[f64],
        band: f64,
    ) -> Evaluation {
        let layout = &problem.mesh.layout;
        let n = u.len();
        let mut internal = vec![0.0; n];
        let mut blocks = contact::Blocks::new();
        let mut states = Vec::with_capacity(problem.contacts.len());
        for (i, c) in problem.contacts.iter().enumerate() {
            let empty = contact::Committed::default();
            states.push(c.evaluate(problem.mesh, u, reference, contact.get(i).unwrap_or(&empty), band, tangent, &mut internal, &mut blocks).unwrap());
        }
        let mut k = tangent.then(|| {
            if blocks.is_empty() {
                problem.graph.zero_matrix(layout)
            } else {
                problem.graph.with_blocks(blocks.iter().map(|(nodes, _)| nodes.as_slice())).zero_matrix(layout)
            }
        });
        if let Some(k) = k.as_mut() {
            let kinds = problem.mesh.translation_kinds();
            for (nodes, data) in &blocks {
                add_block(k, layout, nodes, kinds, &translation_block(data, nodes.len(), kinds)).unwrap();
            }
        }
        let mut history = vec![Vec::new(); problem.mesh.elements.len()];
        for e in 0..problem.mesh.elements.len() {
            let el = &problem.mesh.elements[e];
            let (f, ke, updated) = if problem.kinematics(e).is_none() {
                let ue = problem.element_vector(e, u);
                let ke = el.kernel().unwrap().stiffness(&el.d).unwrap();
                let f = ke.mul_vec(&ue);
                (f, tangent.then_some(ke), committed.get(e).cloned().unwrap_or_default())
            } else {
                problem.element(e, u, lambda, tangent, committed.get(e).map(Vec::as_slice).unwrap_or_default()).unwrap()
            };
            history[e] = updated;
            for (d, v) in problem.element_dofs[e].iter().zip(&f) {
                internal[*d] += *v;
            }
            if let (Some(k), Some(ke)) = (k.as_mut(), ke) {
                match el.reference {
                    Some(_) => add_dofs(k, &problem.element_dofs[e], &ke.data).unwrap(),
                    None => add_block(k, layout, &el.nodes, problem.element_kinds[e], &ke.data).unwrap(),
                }
            }
        }
        let external = problem.evaluate_dead(lambda);
        Evaluation { internal, external, tangent: k, history, contact: states, stop_states: Vec::new(), stop_motions: Vec::new() }
    }

    fn compare_cached_vs_uncached(model: &Model, step_name: &str, end: &EndState, lambda: f64, expect_contact_extension: bool) -> (bool, usize) {
        let resolved = model.resolve().unwrap();
        let mesh = Mesh::new(model, &resolved, Limits::default().max_dofs).unwrap();
        let cached = build_test_problem(model, &resolved, &mesh, step_name);
        let zero_ref = vec![0.0; end.u.len()];
        let n = end.u.len();
        let k_lin = cached.mesh_tangent.linear().expect("expected cached linear stiffness");

        // Componentwise Higham (2002, §3.1) rounding-error bounds comparing cached `(Σ_e K_e)·u`
        // against uncached `Σ_e (K_e u_e)`, and cached vs uncached tangent assembly.
        // Per DOF `i`:
        //   - `lin_valence[i]`: linear elements `v_i` incident on `i`,
        //   - `nl_valence[i]`: nonlinear elements `w_i` incident on `i`,
        //   - `lin_max_dofs[i]`: max element DOF width `m_i` among linear elements incident on `i`,
        //   - `lin_abs_ku[i]`: `S_i = Σ_{e ∈ L} (|K_e| |u_e|)_i` (cancellation-aware condition sum),
        //   - `other_abs_f[i]`: `|f_contact,i| + Σ_{e ∈ N} |f_{e,i}|`.
        let mut lin_valence = vec![0usize; n];
        let mut nl_valence = vec![0usize; n];
        let mut lin_max_dofs = vec![0usize; n];
        let mut lin_abs_ku = vec![0.0f64; n];
        let mut other_abs_f = vec![0.0f64; n];
        let mut contact_f = vec![0.0f64; n];
        let mut contact_blocks = contact::Blocks::new();
        for (i, c) in cached.contacts.iter().enumerate() {
            let empty = contact::Committed::default();
            let _ = c
                .evaluate(cached.mesh, &end.u, &zero_ref, end.contact.get(i).unwrap_or(&empty), 0.0, true, &mut contact_f, &mut contact_blocks)
                .unwrap();
        }
        for i in 0..n {
            other_abs_f[i] = contact_f[i].abs();
        }

        let mut linear_ke: Vec<(usize, Matrix)> = Vec::new();
        let mut nonlinear_ke: Vec<(usize, Matrix)> = Vec::new();
        for e in 0..mesh.elements.len() {
            let dofs = &cached.element_dofs[e];
            if cached.kinematics(e).is_none() {
                let el = &mesh.elements[e];
                let ke = el.kernel().unwrap().stiffness(&el.d).unwrap();
                let m = dofs.len();
                let ue: Vec<f64> = dofs.iter().map(|&d| end.u[d]).collect();
                for (r, &gi) in dofs.iter().enumerate() {
                    lin_valence[gi] += 1;
                    lin_max_dofs[gi] = lin_max_dofs[gi].max(m);
                    let abs_dot: f64 = (0..m).map(|c| ke.data[r * m + c].abs() * ue[c].abs()).sum();
                    lin_abs_ku[gi] += abs_dot;
                }
                linear_ke.push((e, ke));
            } else {
                let (f, ke, _) = cached.element(e, &end.u, lambda, true, end.committed.get(e).map(Vec::as_slice).unwrap_or_default()).unwrap();
                for (&gi, &fv) in dofs.iter().zip(&f) {
                    nl_valence[gi] += 1;
                    other_abs_f[gi] += fv.abs();
                }
                nonlinear_ke.push((e, ke.unwrap()));
            }
        }

        for with_tangent in [true, false] {
            let ec = cached.evaluate(&end.u, lambda, with_tangent, &end.committed, &end.contact, &zero_ref, 0.0, 0.0, &[]).unwrap();
            let eu = evaluate_uncached_reference(&cached, &end.u, lambda, with_tangent, &end.committed, &end.contact, &zero_ref, 0.0);
            for i in 0..n {
                let v = lin_valence[i];
                let w = nl_valence[i];
                let r = k_lin.row(i).0.len();
                let m = lin_max_dofs[i];
                // Cached error ≤ γ_{w+1} · other_abs_f[i] + γ_{r+v} · S_i (assembly γ_{v-1}, SpMV γ_r, final add).
                // Uncached error ≤ γ_{v+w} · other_abs_f[i] + γ_{m+v+w} · S_i (element matvec γ_m, scatter γ_{v+w}).
                let bound =
                    (higham_gamma(w + 1) + higham_gamma(v + w)) * other_abs_f[i] + (higham_gamma(r + v) + higham_gamma(m + v + w)) * lin_abs_ku[i];
                let err = (ec.internal[i] - eu.internal[i]).abs();
                assert!(
                    err <= bound,
                    "internal force mismatch at dof {i} (tangent={with_tangent}): err={err:.3e} > Higham bound={bound:.3e} (v={v}, w={w}, r={r}, m={m})"
                );
            }
            assert_eq!(ec.external, eu.external);
            assert_eq!(ec.history, eu.history);
            if with_tangent {
                let kc = ec.tangent.as_ref().unwrap();
                let ku = eu.tangent.as_ref().unwrap();
                assert_eq!(kc.ptr, ku.ptr);
                assert_eq!(kc.idx, ku.idx);
                if expect_contact_extension {
                    assert!(kc.idx.len() > k_lin.idx.len(), "expected contact blocks to extend tangent CSR pattern");
                }
                // Tangent entry bound: each entry `(i, j)` sums the same contact and element
                // contributions in two different orders, giving
                // `|K_cached[i,j] − K_uncached[i,j]| ≤ 2 γ_{v_i + w_i} Σ |contrib[i,j]|`.
                let mut abs_k = Csr { n: kc.n, ptr: kc.ptr.clone(), idx: kc.idx.clone(), val: vec![0.0; kc.val.len()] };
                let layout = &mesh.layout;
                let contact_kinds = mesh.translation_kinds();
                for (nodes, data) in &contact_blocks {
                    let abs_data: Vec<f64> = translation_block(data, nodes.len(), contact_kinds).into_iter().map(f64::abs).collect();
                    add_block(&mut abs_k, layout, nodes, contact_kinds, &abs_data).unwrap();
                }
                for (e, ke) in linear_ke.iter().chain(&nonlinear_ke) {
                    let el = &mesh.elements[*e];
                    let abs_data: Vec<f64> = ke.data.iter().map(|v| v.abs()).collect();
                    match el.reference {
                        Some(_) => add_dofs(&mut abs_k, &cached.element_dofs[*e], &abs_data).unwrap(),
                        None => add_block(&mut abs_k, layout, &el.nodes, cached.element_kinds[*e], &abs_data).unwrap(),
                    }
                }
                for row in 0..kc.n {
                    let gamma = 2.0 * higham_gamma(lin_valence[row] + nl_valence[row]);
                    let (_, vc) = kc.row(row);
                    let (_, vu) = ku.row(row);
                    let (_, vm) = abs_k.row(row);
                    for (col_pos, ((&a, &b), &mag)) in vc.iter().zip(vu).zip(vm).enumerate() {
                        let err = (a - b).abs();
                        let bound = gamma * mag;
                        assert!(err <= bound, "tangent mismatch at row {row} entry {col_pos}: err={err:.3e} > Higham bound={bound:.3e}");
                    }
                }
                if contact_blocks.is_empty() && cached.nonlinear_elements.is_empty() {
                    assert_eq!(kc.val, ku.val, "pure-elastic no-contact tangent must be bit-identical");
                }
            }
        }
        (cached.mesh_tangent.linear().is_some(), cached.nonlinear_elements.len())
    }

    fn assert_thread_determinism(model: &Model, step_name: &str) -> StaticResult {
        let r1 = parallel::with_threads(1, || solve_nonlinear(model, Some(step_name), &Limits::default())).unwrap();
        let r4 = parallel::with_threads(4, || solve_nonlinear(model, Some(step_name), &Limits::default())).unwrap();
        assert!(
            r1.displacement.iter().flatten().zip(r4.displacement.iter().flatten()).all(|(a, b)| a.to_bits() == b.to_bits()),
            "displacements differ between 1 and 4 threads"
        );
        assert!(
            r1.reaction.iter().flatten().zip(r4.reaction.iter().flatten()).all(|(a, b)| a.to_bits() == b.to_bits()),
            "reactions differ between 1 and 4 threads"
        );
        assert!(
            r1.stress.iter().flatten().zip(r4.stress.iter().flatten()).all(|(a, b)| a.to_bits() == b.to_bits()),
            "stresses differ between 1 and 4 threads"
        );
        let int1 = &r1.nonlinear.as_ref().unwrap().end_state.internal;
        let int4 = &r4.nonlinear.as_ref().unwrap().end_state.internal;
        assert!(int1.iter().zip(int4).all(|(a, b)| a.to_bits() == b.to_bits()), "internal forces differ between 1 and 4 threads");
        r1
    }

    #[test]
    fn linear_stiffness_cache_matches_uncached_within_summation_rounding() {
        // 1. Pure-elastic small-strain contact: all elements cached, active contact extends CSR pattern.
        let contact_model = build_elastic_contact_blocks(2, 2);
        let r_contact = assert_thread_determinism(&contact_model, "Step");
        assert!(r_contact.contacts.iter().any(|c| c.pressure.iter().any(|p| *p > 0.0)), "expected active contact pressure");
        let end_contact = &r_contact.nonlinear.as_ref().unwrap().end_state;
        assert_eq!(compare_cached_vs_uncached(&contact_model, "Step", end_contact, 1.0, true), (true, 0));

        // 2. Mixed elastic + J2 plastic with thermal strain: elastic cached, plastic kept nonlinear.
        let mixed_model = build_hex8_cantilever(6, 2, 2, [6.0, 1.0, 1.0], 3, [0.0, 0.0, 16.0], true, false, false, 0.25);
        let r_mixed = assert_thread_determinism(&mixed_model, "Step");
        assert!(r_mixed.elements.iter().flat_map(|e| &e.plastic_strain).any(|p| *p > 0.0), "expected active plastic yielding");
        let end_mixed = &r_mixed.nonlinear.as_ref().unwrap().end_state;
        assert_eq!(compare_cached_vs_uncached(&mixed_model, "Step", end_mixed, 1.0, false), (true, 12));

        // 3. Pure-elastic small-strain thermal bending: matches linear solve_static within
        // conditioning-scaled Cholesky rounding and matches uncached evaluation within summation
        // rounding.
        let mut thermal_model = build_hex8_cantilever(3, 2, 2, [3.0, 1.0, 1.0], 0, [0.0; 3], true, false, false, 0.5);
        thermal_model.add_step(Step::new("Static", Procedure::Static {}), None).unwrap();
        thermal_model.set_boundary_condition_active("Static", "Clamp", true).unwrap();
        thermal_model.set_load_active("Static", "Heat", true).unwrap();
        let r_nl = assert_thread_determinism(&thermal_model, "Step");
        let r_lin = crate::analysis::solve_static(&thermal_model, Some("Static"), &Limits::default()).unwrap();
        let end_thermal = &r_nl.nonlinear.as_ref().unwrap().end_state;
        assert_eq!(compare_cached_vs_uncached(&thermal_model, "Step", end_thermal, 1.0, false), (true, 0));
        let u_scale = r_lin.displacement.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs())).max(f64::MIN_POSITIVE);
        let u_err = r_nl.displacement.iter().flatten().zip(r_lin.displacement.iter().flatten()).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        // Incremental Newton solve of a small linear-elastic thermal cantilever vs direct
        // `solve_static`: displacements agree within `1e-11` relative.
        const THERMAL_REL_TOL: f64 = 1e-11;
        assert!(
            u_err <= THERMAL_REL_TOL * u_scale,
            "thermal displacement mismatch vs solve_static: rel={:.3e} > {THERMAL_REL_TOL:.3e}",
            u_err / u_scale
        );

        // 4. Finite-strain thermal model: must NOT cache any element stiffness.
        let finite_model = build_hex8_cantilever(2, 1, 1, [2.0, 1.0, 1.0], 0, [0.0, 0.0, 1.0], true, true, false, 0.5);
        let resolved = finite_model.resolve().unwrap();
        let mesh = Mesh::new(&finite_model, &resolved, Limits::default().max_dofs).unwrap();
        let p_finite = build_test_problem(&finite_model, &resolved, &mesh, "Step");
        assert!(p_finite.mesh_tangent.linear().is_none());
        assert_eq!(p_finite.nonlinear_elements.len(), mesh.elements.len());
    }

    #[test]
    fn linear_stiffness_cache_does_not_charge_max_factor_entries() {
        // `max_factor_entries` counts factorization entries only (assembled matrices are not
        // counted), so a small-strain cached model with `max_factor_entries` set to its exact
        // factor size solves just as `nonlinear_geometry = true` does.
        let elastic_model = build_hex8_cantilever(3, 2, 2, [3.0, 1.0, 1.0], 0, [0.0, 0.0, 1.0], false, false, false, 0.5);
        let baseline = solve_nonlinear(&elastic_model, Some("Step"), &Limits::default()).unwrap();
        let factor_entries = baseline.stats.factor_entries;
        assert!(factor_entries > 0);

        let exact_fit = Limits { max_factor_entries: factor_entries, ..Limits::default() };
        let solved = solve_nonlinear(&elastic_model, Some("Step"), &exact_fit).unwrap();
        assert_eq!(solved.stats.factor_entries, factor_entries);

        let one_short = Limits { max_factor_entries: factor_entries - 1, ..Limits::default() };
        let err = solve_nonlinear(&elastic_model, Some("Step"), &one_short).unwrap_err();
        assert!(matches!(err, Error::Limit(_)), "expected Error::Limit, got {err:?}");
    }

    #[test]
    #[ignore = "benchmark: run explicitly with -- --ignored --nocapture"]
    fn bench_nonlinear_linear_stiffness_cache() {
        // 30 x 8 x 8 = 1,920 Hex8 elements (10% J2 plastic root, 90% linear elastic), line search enabled.
        let model = build_hex8_cantilever(30, 8, 8, [30.0, 4.0, 4.0], 3, [0.0, 0.0, 220.0], false, false, true, 0.2);

        let t0 = std::time::Instant::now();
        let result = solve_nonlinear(&model, Some("Step"), &Limits::default()).unwrap();
        let solve_ms = t0.elapsed().as_secs_f64() * 1e3;
        let u_norm = result.displacement.iter().flatten().map(|x| x * x).sum::<f64>().sqrt();
        let nl = result.nonlinear.as_ref().unwrap();
        assert!(result.elements.iter().flat_map(|e| &e.plastic_strain).any(|p| *p > 0.0), "expected plastic yielding in benchmark");

        // Also time repeated Problem::evaluate calls (20 tangent + 20 residual-only line-search evaluations).
        let resolved = model.resolve().unwrap();
        let mesh = Mesh::new(&model, &resolved, Limits::default().max_dofs).unwrap();
        let problem = build_test_problem(&model, &resolved, &mesh, "Step");
        let end = &nl.end_state;
        let zero_ref = vec![0.0; end.u.len()];
        let t1 = std::time::Instant::now();
        let mut f_checksum = 0.0f64;
        for tangent in [true, false].into_iter().cycle().take(40) {
            let ev = problem.evaluate(&end.u, 1.0, tangent, &end.committed, &end.contact, &zero_ref, 0.0, 0.0, &[]).unwrap();
            f_checksum += ev.internal.iter().map(|x| x * x).sum::<f64>().sqrt();
        }
        let eval_ms = t1.elapsed().as_secs_f64() * 1e3;

        println!(
            "bench_nonlinear_linear_stiffness_cache: elements={} (linear={}, nonlinear={}) dofs={} iters={} solve_ms={:.3} eval40_ms={:.3} u_norm={:.12e} f_checksum={:.12e}",
            mesh.elements.len(),
            mesh.elements.len() - problem.nonlinear_elements.len(),
            problem.nonlinear_elements.len(),
            result.stats.dofs,
            nl.iterations,
            solve_ms,
            eval_ms,
            u_norm,
            f_checksum
        );
    }

    #[test]
    fn connector_stop_grazing_band_and_secant_line_search() {
        use fieldcraft_model::{Connector, ConnectorKind, ConnectorStop};

        let mut model = Model::default();
        model.add_reference_point("rp", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
        let (k0, ks, lo, hi, fx) = (100.0, 1.0e6, -0.01, 0.01, 50.0);
        model
            .add_connector(
                "mount",
                Connector {
                    kind: ConnectorKind::Bushing,
                    first: Target::ReferencePoint("rp".into()),
                    second: None,
                    axis: None,
                    axis2: None,
                    stiffness: Some([k0, k0, k0, 10.0, 10.0, 10.0]),
                    stiffness_matrix: None,
                    damping: None,
                    stops: vec![ConnectorStop { component: 1, min: Some(lo), max: Some(hi), stiffness: ks }],
                },
            )
            .unwrap();
        model
            .add_load("f", Load::Force { target: Target::ReferencePoint("rp".into()), vector: [fx, 0.0, 0.0], distribution: Distribution::Total })
            .unwrap();
        let mut step = Step::new("Step", Procedure::NonlinearStatic(NonlinearStatic::default()));
        step.loads.insert("f".into());
        model.add_step(step, None).unwrap();

        let limits = Limits::default();
        let resolved = model.resolve().unwrap();
        let mesh = Mesh::new(&model, &resolved, limits.max_dofs).unwrap();
        let mut problem = build_test_problem(&model, &resolved, &mesh, "Step");
        if mesh.discrete.has_stiffness() {
            let mut s = problem.graph.zero_matrix(&mesh.layout);
            mesh.discrete.add_stiffness(&mut s).unwrap();
            problem.springs = Some(s);
        }

        // Inside [lo, hi] within contact::ENGAGED_BAND * (hi - lo): tangent adds ks while internal force stays exact zero for the stop.
        let ux_dof = mesh.layout.dof(mesh.layout.point_slot(0), DofKind::Ux).unwrap();
        let mut u_near = vec![0.0; mesh.dofs()];
        u_near[ux_dof] = 0.00999;
        let ev_plain = problem.evaluate(&u_near, 1.0, true, &problem.committed0, &problem.contact0, &u_near, 0.0, 0.0, &[]).unwrap();
        assert_eq!(ev_plain.stop_states, vec![0]);
        assert!((ev_plain.internal[ux_dof] - k0 * 0.00999).abs() < 1e-12);
        assert!((ev_plain.tangent.as_ref().unwrap().diagonal()[ux_dof] - k0).abs() < 1e-9);

        let ev_band =
            problem.evaluate(&u_near, 1.0, true, &problem.committed0, &problem.contact0, &u_near, 0.0, contact::ENGAGED_BAND, &[0.00999]).unwrap();
        assert_eq!(ev_band.stop_states, vec![0]);
        assert!((ev_band.internal[ux_dof] - k0 * 0.00999).abs() < 1e-12, "stop band must not alter internal force");
        assert!((ev_band.tangent.as_ref().unwrap().diagonal()[ux_dof] - (k0 + ks)).abs() < 1e-6);

        let mut u_mid = vec![0.0; mesh.dofs()];
        u_mid[ux_dof] = 0.005;
        let ev_mid =
            problem.evaluate(&u_mid, 1.0, true, &problem.committed0, &problem.contact0, &u_mid, 0.0, contact::ENGAGED_BAND, &[0.00999]).unwrap();
        assert!((ev_mid.tangent.as_ref().unwrap().diagonal()[ux_dof] - k0).abs() < 1e-9);

        // Zero-bound / one-sided stop at 0: no hardcoded 1.0 m fallback; band scales strictly
        // with observed motion across 0.1 mm (1e-4 m) and 100 m (1e2 m), and is disabled when
        // both bound and motion are zero.
        for scale in [1.0e-4, 1.0e2] {
            let mut m_zero = Model::default();
            m_zero.add_reference_point("rp", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
            let k0_s = k0 / scale;
            let ks_s = ks / scale;
            m_zero
                .add_connector(
                    "wall",
                    Connector {
                        kind: ConnectorKind::Slider,
                        first: Target::ReferencePoint("rp".into()),
                        second: None,
                        axis: None,
                        axis2: None,
                        stiffness: Some([k0_s, 0.0, 0.0, 0.0, 0.0, 0.0]),
                        stiffness_matrix: None,
                        damping: None,
                        stops: vec![ConnectorStop { component: 1, min: None, max: Some(0.0), stiffness: ks_s }],
                    },
                )
                .unwrap();
            m_zero
                .add_load("f", Load::Force { target: Target::ReferencePoint("rp".into()), vector: [fx, 0.0, 0.0], distribution: Distribution::Total })
                .unwrap();
            let mut step_z = Step::new("Step", Procedure::NonlinearStatic(NonlinearStatic::default()));
            step_z.loads.insert("f".into());
            m_zero.add_step(step_z, None).unwrap();
            let res_z = m_zero.resolve().unwrap();
            let mesh_z = Mesh::new(&m_zero, &res_z, limits.max_dofs).unwrap();
            let mut prob_z = build_test_problem(&m_zero, &res_z, &mesh_z, "Step");
            let mut sp = prob_z.graph.zero_matrix(&mesh_z.layout);
            mesh_z.discrete.add_stiffness(&mut sp).unwrap();
            prob_z.springs = Some(sp);
            let ux_z = mesh_z.layout.dof(mesh_z.layout.point_slot(0), DofKind::Ux).unwrap();
            let u_zero = vec![0.0; mesh_z.dofs()];
            let ev_zero =
                prob_z.evaluate(&u_zero, 1.0, true, &prob_z.committed0, &prob_z.contact0, &u_zero, 0.0, contact::ENGAGED_BAND, &[0.0]).unwrap();
            assert!(
                (ev_zero.tangent.as_ref().unwrap().diagonal()[ux_z] - k0_s).abs() <= 1e-12 * k0_s,
                "zero bound and zero motion must not activate a grazing band"
            );
            let mut u_in = vec![0.0; mesh_z.dofs()];
            u_in[ux_z] = -0.5 * contact::ENGAGED_BAND * scale;
            let ev_in = prob_z.evaluate(&u_in, 1.0, true, &prob_z.committed0, &prob_z.contact0, &u_in, 0.0, contact::ENGAGED_BAND, &[scale]).unwrap();
            assert!((ev_in.tangent.as_ref().unwrap().diagonal()[ux_z] - (k0_s + ks_s)).abs() <= 1e-12 * (k0_s + ks_s));
            assert!((ev_in.internal[ux_z] - k0_s * u_in[ux_z]).abs() <= 1e-12 * (k0_s * scale));
            let mut u_out = vec![0.0; mesh_z.dofs()];
            u_out[ux_z] = -2.0 * contact::ENGAGED_BAND * scale;
            let ev_out =
                prob_z.evaluate(&u_out, 1.0, true, &prob_z.committed0, &prob_z.contact0, &u_out, 0.0, contact::ENGAGED_BAND, &[scale]).unwrap();
            assert!((ev_out.tangent.as_ref().unwrap().diagonal()[ux_z] - k0_s).abs() <= 1e-12 * k0_s);
        }

        // Repeated active set along dq triggers bracketed secant-bisection damping (s < 1.0).
        let Procedure::NonlinearStatic(settings) = &model.step("Step").unwrap().procedure else {
            panic!("expected nonlinear static step");
        };
        let rotation: Vec<bool> =
            (0..mesh.dofs()).map(|d| matches!(mesh.layout.locate(d), Some((_, DofKind::Rx | DofKind::Ry | DofKind::Rz)))).collect();
        let rotation_eq: Vec<bool> = problem.red.eq_dof.iter().map(|d| rotation[*d]).collect();
        let neq = problem.red.neq();
        let ux_eq = problem.red.eq_dof.iter().position(|&d| d == ux_dof).unwrap();
        let stop_count = problem.mesh.discrete.stops.len();
        let mut run = Run {
            problem,
            settings,
            limits: &limits,
            force_scale: 0.0,
            force_floor: None,
            moment_scale: 0.0,
            moment_floor: 0.0,
            length: None,
            prescribed: (0.0, 0.0),
            rotation,
            rotation_eq,
            iterations: 0,
            factor_entries: 0,
            committed: Vec::new(),
            couplings_committed: CouplingState::identity(0),
            undeformed: None,
            contact: Vec::new(),
            reference: vec![0.0; mesh.dofs()],
            band: 0.0,
            stop_band: 0.0,
            stop_scale: vec![0.0; stop_count],
            augmentations: 0,
            augmentation: 0,
            converged_scale: 0.0,
            converged_moment: 0.0,
        };
        let state = NonlinearState { q: vec![0.0; neq], couplings: CouplingState::identity(0) };
        let mut dq = vec![0.0; neq];
        dq[ux_eq] = 0.5;
        let g0 = 25.0;
        let seen = vec![vec![0u8], vec![2u8]];
        let (s, damped_eval) = run.line_search_with_stops(&state, &dq, 1.0, g0, &[0u8], &seen).unwrap();
        assert!(s > 0.0 && s < 0.1, "expected damped step near stop engagement, got s={s}");
        let gs = dot(&dq, &run.problem.free_residual_at(&damped_eval, 1.0));
        assert!(gs.abs() <= 0.1 * g0, "expected |gs| <= 0.1*g0, got {gs}");
    }

    #[test]
    fn connector_stop_overshoot_does_not_inflate_force_scale() {
        use fieldcraft_model::{Connector, ConnectorKind, ConnectorStop};

        let mut model = Model::default();
        model.add_reference_point("rp", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
        let (k0, ks, hi) = (100.0, 1.0e12, 0.005);
        model
            .add_connector(
                "bump",
                Connector {
                    kind: ConnectorKind::Slider,
                    first: Target::ReferencePoint("rp".into()),
                    second: None,
                    axis: None,
                    axis2: None,
                    stiffness: Some([k0, 0.0, 0.0, 0.0, 0.0, 0.0]),
                    stiffness_matrix: None,
                    damping: None,
                    stops: vec![ConnectorStop { component: 1, min: None, max: Some(hi), stiffness: ks }],
                },
            )
            .unwrap();
        let step = Step::new("Step", Procedure::NonlinearStatic(NonlinearStatic::default()));
        model.add_step(step, None).unwrap();

        let limits = Limits::default();
        let resolved = model.resolve().unwrap();
        let mesh = Mesh::new(&model, &resolved, limits.max_dofs).unwrap();
        let mut problem = build_test_problem(&model, &resolved, &mesh, "Step");
        let mut sp = problem.graph.zero_matrix(&mesh.layout);
        mesh.discrete.add_stiffness(&mut sp).unwrap();
        problem.springs = Some(sp);

        let ux_dof = mesh.layout.dof(mesh.layout.point_slot(0), DofKind::Ux).unwrap();
        let rotation: Vec<bool> =
            (0..mesh.dofs()).map(|d| matches!(mesh.layout.locate(d), Some((_, DofKind::Rx | DofKind::Ry | DofKind::Rz)))).collect();
        let rotation_eq: Vec<bool> = problem.red.eq_dof.iter().map(|d| rotation[*d]).collect();
        let stop_count = problem.mesh.discrete.stops.len();
        let Procedure::NonlinearStatic(settings) = &model.step("Step").unwrap().procedure else {
            panic!("expected nonlinear static step");
        };
        let mut run = Run {
            problem,
            settings,
            limits: &limits,
            force_scale: 0.0,
            force_floor: None,
            moment_scale: 0.0,
            moment_floor: 0.0,
            length: None,
            prescribed: (0.0, 0.0),
            rotation,
            rotation_eq,
            iterations: 0,
            factor_entries: 0,
            committed: Vec::new(),
            couplings_committed: CouplingState::identity(0),
            undeformed: None,
            contact: Vec::new(),
            reference: vec![0.0; mesh.dofs()],
            band: 0.0,
            stop_band: 0.0,
            stop_scale: vec![0.0; stop_count],
            augmentations: 0,
            augmentation: 0,
            converged_scale: 0.0,
            converged_moment: 0.0,
        };

        // An accepted overshoot iterate at u = 0.5 produces ~4.95e11 N stop force.
        let mut u_over = vec![0.0; mesh.dofs()];
        u_over[ux_dof] = 0.5;
        let ev_over = run.problem.evaluate(&u_over, 0.0, false, &[], &[], &u_over, 0.0, 0.0, &[]).unwrap();
        let _ = run.residual(&ev_over, 0.0);
        assert!(run.force_scale > 4.0e11, "overshoot force should scale that iterate alone, got {}", run.force_scale);

        // Zero-load unload at u = 0.005 (0.5 N residual): force_scale must fall back to converged_scale.max(0.5),
        // not retain the transient 4.95e11 N overshoot and report premature convergence.
        let mut u_unload = vec![0.0; mesh.dofs()];
        u_unload[ux_dof] = hi;
        let ev_unload = run.problem.evaluate(&u_unload, 0.0, false, &[], &[], &u_unload, 0.0, 0.0, &[]).unwrap();
        let r_unload = run.residual(&ev_unload, 0.0);
        assert!((run.force_scale - 0.5).abs() < 1e-12, "expected force_scale 0.5 N, got {}", run.force_scale);
        assert!((run.force_measure(&r_unload) - 1.0).abs() < 1e-12, "expected relative residual 1.0, got {}", run.force_measure(&r_unload));
        assert!(!run.force_within(&r_unload, settings.tolerances.force), "0.5 N residual at zero load must not converge");
    }
}
