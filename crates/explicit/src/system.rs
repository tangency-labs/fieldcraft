//! From the resolved model to the explicit system: elements (solids, 2D plane stress/strain,
//! axisymmetric, trusses, beams and 3D shells) with their materials and stable lengths, lumped
//! masses and rotary inertias with the point masses, springs and dashpots ([`crate::discrete`]),
//! prescribed velocities, rigid walls, initial velocities and the load vector of an explicit
//! dynamic step.

use fieldcraft_fem::beam::{Beam, BeamSection};
use fieldcraft_fem::constitutive::MaterialModel;
use fieldcraft_fem::dense::inverse3;
use fieldcraft_fem::material::Elasticity;
use fieldcraft_fem::plane::Theory;
use fieldcraft_fem::plasticity::J2;
use fieldcraft_fem::rotation::Mat3;
use fieldcraft_fem::shell::{ExplicitShell, ShellSection};
use fieldcraft_fem::uniform::{Hex8, Quad4, Tet4, Tri3, modulus_bound, modulus_bound_2d};
use fieldcraft_fem::{DofKind, DofLayout, DofSet, face};
use fieldcraft_model::nodal::edge_pressure;
use fieldcraft_model::{
    BeamProfile, BeamTheory, BoundaryCondition, Elastic, ElementKind, ExplicitDynamic, Friction, Hourglass, HourglassKind, Integration, Load, Model,
    Resolved, SectionKind, Step, StressRate, Target,
};

use crate::contact::Interface;
use crate::discrete::{Discrete, Rod};
use crate::elements::{HexScales, add_at, axisym_frequency_bound, frequency_bound, hex_scales, quad_axisym_scales, quad_scales};
use crate::rigid::{MassTransfer, RigidSystem};
use crate::{Error, Limits, Result};

/// Most nodes whose histories a step records.
pub const MAX_HISTORY_NODES: usize = 1000;

/// A material as the elements use it.
#[derive(Debug, Clone)]
pub struct Material {
    pub name: String,
    pub elasticity: Elasticity,
    pub density: f64,
    /// Dilatational wave speed √(M/ρ), with M the largest normal stiffness (λ + 2μ when
    /// isotropic).
    pub wave_speed: f64,
    /// The bound of [`fieldcraft_fem::uniform::modulus_bound`].
    pub modulus: f64,
    /// The largest normal stiffness M (λ + 2μ when isotropic): c = √(M/ρ).
    pub stiffest: f64,
    pub plane_stress_wave_speed: f64,
    pub plane_stress_modulus: f64,
    pub plane_stress_stiffest: f64,
    pub plane_strain_wave_speed: f64,
    pub plane_strain_modulus: f64,
    pub plane_strain_stiffest: f64,
    /// The hypoelastic(–plastic) update of an isotropic material; `None` for orthotropic
    /// elasticity, updated with [`Material::elasticity`].
    pub j2: Option<J2>,
    /// The finite-strain material point of a hyperelastic material (its stress from the
    /// deformation gradient; `None` for the rate-form materials).
    pub hyperelastic: Option<MaterialModel>,
    /// The equivalent plastic strain at which elements erode.
    pub erosion: Option<f64>,
    /// The (isotropic) expansion coefficient and reference temperature, when the material
    /// expands.
    pub expansion: Option<(f64, f64)>,
}

impl Material {
    pub fn plane_wave_speed(&self, theory: Theory) -> f64 {
        match theory {
            Theory::PlaneStress { .. } => self.plane_stress_wave_speed,
            Theory::Axisymmetric => self.wave_speed,
            _ => self.plane_strain_wave_speed,
        }
    }

    pub fn plane_modulus(&self, theory: Theory) -> f64 {
        match theory {
            Theory::PlaneStress { .. } => self.plane_stress_modulus,
            Theory::Axisymmetric => self.modulus,
            _ => self.plane_strain_modulus,
        }
    }

    pub fn plane_stiffest(&self, theory: Theory) -> f64 {
        match theory {
            Theory::PlaneStress { .. } => self.plane_stress_stiffest,
            Theory::Axisymmetric => self.stiffest,
            _ => self.plane_strain_stiffest,
        }
    }
}

/// A one-point hexahedron.
#[derive(Debug, Clone)]
pub struct Hex {
    pub label: u32,
    /// Position in [`System::elements`].
    pub index: usize,
    pub nodes: [usize; 8],
    pub material: usize,
    pub kinematics: Hex8,
    pub gamma: [[f64; 8]; 4],
    /// Row-sum lumped masses of the element's nodes.
    pub mass: [f64; 8],
    /// Size, hourglass coefficient and frequency bound of the undeformed element.
    pub rest: HexScales,
    /// The element's stable length: its critical increment without bulk viscosity is
    /// `length / wave_speed`.
    pub length: f64,
    /// The rate of its thermal strain, α ΔT / end time (every normal direction).
    pub thermal_rate: f64,
    /// Its density's factor from mass scaling (1 without).
    pub mass_factor: f64,
    /// Whether every node belongs to a single rigid body (skipped from internal forces and Δt).
    pub rigid: bool,
}

/// A nodal-pressure tetrahedron.
#[derive(Debug, Clone)]
pub struct Tet {
    pub label: u32,
    pub index: usize,
    pub nodes: [usize; 4],
    pub material: usize,
    pub kinematics: Tet4,
    pub mass: [f64; 4],
    /// The frequency bound ω² of the undeformed element.
    pub omega2: f64,
    pub length: f64,
    /// The rate of its thermal strain, α ΔT / end time (every normal direction).
    pub thermal_rate: f64,
    /// Its density's factor from mass scaling (1 without).
    pub mass_factor: f64,
    /// Whether every node belongs to a single rigid body (skipped from internal forces and Δt).
    pub rigid: bool,
}

/// A one-point 2D quadrilateral (plane stress or plane strain).
#[derive(Debug, Clone)]
pub struct Quad {
    pub label: u32,
    /// Position in [`System::elements`].
    pub index: usize,
    pub nodes: [usize; 4],
    pub material: usize,
    pub theory: Theory,
    pub thickness: f64,
    pub kinematics: Quad4,
    pub gamma: [f64; 4],
    /// Row-sum lumped masses of the element's nodes.
    pub mass: [f64; 4],
    /// Size, hourglass coefficient and frequency bound of the undeformed element.
    pub rest: HexScales,
    /// The element's stable length: its critical increment without bulk viscosity is
    /// `length / wave_speed`.
    pub length: f64,
    /// The rate of its thermal strain, α ΔT / end time (every normal direction).
    pub thermal_rate: f64,
    /// Its density's factor from mass scaling (1 without).
    pub mass_factor: f64,
    /// Whether every node belongs to a single rigid body (skipped from internal forces and Δt).
    pub rigid: bool,
}

/// A constant-strain 2D triangle (plane stress or plane strain).
#[derive(Debug, Clone)]
pub struct Tri {
    pub label: u32,
    /// Position in [`System::elements`].
    pub index: usize,
    pub nodes: [usize; 3],
    pub material: usize,
    pub theory: Theory,
    pub thickness: f64,
    pub kinematics: Tri3,
    pub mass: [f64; 3],
    /// The frequency bound ω² of the undeformed element.
    pub omega2: f64,
    pub length: f64,
    /// The rate of its thermal strain, α ΔT / end time (every normal direction).
    pub thermal_rate: f64,
    /// Its density's factor from mass scaling (1 without).
    pub mass_factor: f64,
    /// Whether every node belongs to a single rigid body (skipped from internal forces and Δt).
    pub rigid: bool,
}

/// A two-node structural beam element (3 translations and 3 rotations per node).
#[derive(Debug, Clone)]
pub struct BeamElement {
    pub label: u32,
    /// Position in [`System::elements`].
    pub index: usize,
    /// Position in [`System::beams`] and [`crate::elements::State::beams`].
    pub beam_index: usize,
    pub nodes: [usize; 2],
    /// Global DOF indices `[u_A(3), θ_A(3), u_B(3), θ_B(3)]`.
    pub dofs: [usize; 12],
    pub material: usize,
    pub beam: Beam,
    /// Lumped translational mass per node (½ ρ A L).
    pub mass: [f64; 2],
    /// Lumped local-axis rotary inertias `[i_x, i_y, i_z]` per node: half polar inertia about the
    /// beam axis `x`, and HRZ bending rotary inertia about the two transverse axes `y` and `z`.
    pub rotary: [[f64; 3]; 2],
    /// Density scale factor from mass scaling (1.0 without).
    pub mass_factor: f64,
    /// Undeformed length.
    pub length: f64,
    /// Undeformed critical circular frequency bound ω² (including rotary inertia & shear).
    pub omega2: f64,
    /// The squared frequency bound of the springs on this beam's two nodes, added to the beam's own
    /// (zero without springs): both act on the same degrees of freedom.
    pub link_omega2: f64,
    /// The damping row sum of the dashpots on this beam's two nodes (zero without dashpots).
    pub link_damping: f64,
    /// Whether both nodes (including rotations) belong to a single rigid body.
    pub rigid: bool,
}

impl BeamElement {
    /// The beam's squared frequency bound at a chord length of `chord`, with the springs on its
    /// nodes. The stiffnesses are those of the reference length, so a stretched beam is bounded at
    /// its reference length and a shortened one at its chord (shorter lever arm of the shear).
    /// `planar` leaves out the modes a 2D model holds.
    pub fn frequency_bound(&self, chord: f64, planar: bool) -> f64 {
        let length = chord.min(self.length);
        let own = if planar {
            self.beam.critical_frequency_bound_planar(self.mass[0], self.rotary[0], length)
        } else {
            self.beam.critical_frequency_bound(self.mass[0], self.rotary[0], length)
        };
        own + self.link_omega2
    }

    /// The beam's stable increment at a chord length of `chord`: its bound with the springs on its
    /// nodes, damped by the dashpots on them.
    pub fn increment(&self, chord: f64, planar: bool) -> f64 {
        crate::discrete::damped_increment(self.frequency_bound(chord, planar), self.link_damping)
    }
}

/// A 3- or 4-node structural shell element (`Tri3` or `Quad4`, 6 DOFs per node).
#[derive(Debug, Clone)]
pub struct ShellElement {
    pub label: u32,
    /// Position in [`System::elements`].
    pub index: usize,
    /// Position in [`System::shells`] and [`crate::elements::State::shells`].
    pub shell_index: usize,
    pub nodes: [usize; 4],
    pub node_count: usize,
    /// Global DOF indices `[u_0(3), θ_0(3), …]` (`0..6 * node_count` active).
    pub dofs: [usize; 24],
    pub material: usize,
    pub shell: ExplicitShell,
    /// Undeformed nodal volumes `t · a_i` (for gravity and body forces).
    pub nodal_volume: [f64; 4],
    /// Lumped translational mass per node (`ρ t a_i`).
    pub mass: [f64; 4],
    /// Lumped isotropic rotary inertia per node.
    pub rotary: [f64; 4],
    /// Density scale factor from mass scaling (1.0 without).
    pub mass_factor: f64,
    /// Undeformed critical circular frequency bound ω².
    pub omega2: f64,
    /// The squared frequency bound of the springs on this shell's nodes, added to the shell's own
    /// (zero without springs): both act on the same degrees of freedom.
    pub link_omega2: f64,
    /// The damping row sum of the dashpots on this shell's nodes (zero without dashpots).
    pub link_damping: f64,
    /// Whether every node (including rotations) belongs to a single rigid body.
    pub rigid: bool,
}

impl ShellElement {
    /// The stable increment `increment` of the shell alone, lowered by the springs on its nodes
    /// (`ω² + ω²_links` with `ω = 2 / increment`) and damped by the dashpots on them
    /// ([`crate::discrete::damped_increment`]). Unchanged without springs and dashpots.
    pub fn with_links(&self, increment: f64) -> f64 {
        if !(self.link_omega2 > 0.0 || self.link_damping > 0.0) {
            return increment;
        }
        let own = if increment.is_finite() && increment > 0.0 { 4.0 / (increment * increment) } else { 0.0 };
        let omega2 = own + self.link_omega2;
        if omega2 > 0.0 { crate::discrete::damped_increment(omega2, self.link_damping) } else { 2.0 / self.link_damping }
    }
}

/// The cross product of two vectors.
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// A fixed rigid plane.
#[derive(Debug, Clone)]
pub struct Wall {
    pub point: [f64; 3],
    /// Unit normal, towards the side the nodes stay on.
    pub normal: [f64; 3],
    pub nodes: Vec<usize>,
    pub friction: Friction,
}

/// One velocity constraint of symmetry planes not normal to an axis at a node: c · v = 0 over
/// three global DOFs (`dofs`: a node's translations, or its rotations for the two in-plane tangent
/// axes), `q` its part on the components no prescribed velocity holds, of unit length and
/// perpendicular to the node's other rows' (Gram–Schmidt over the constraints at the node).
/// [`SymmetryRow::project`] removes q (c · v) from the velocity: with equal lumped mass (or
/// isotropic rotary inertia) on those three components this is the mass-weighted closest velocity
/// that satisfies the constraints and the prescribed values, exactly, in one pass over the rows.
#[derive(Debug, Clone)]
pub struct SymmetryRow {
    pub dofs: [usize; 3],
    pub q: [f64; 3],
    pub c: [f64; 3],
}

impl SymmetryRow {
    pub fn project(&self, v: &mut [f64]) {
        let along: f64 = (0..3).map(|k| self.c[k] * v.get(self.dofs[k]).copied().unwrap_or(0.0)).sum();
        for k in 0..3 {
            if let Some(x) = v.get_mut(self.dofs[k]) {
                *x -= along * self.q[k];
            }
        }
    }
}

/// Rotational symmetry constraints at one node: `c · ω = 0` for each row `c` in `rows`, while
/// components marked `held` stay at their prescribed values. Projected with respect to the node's
/// 3 × 3 spatial inertia tensor so the constraint reaction does no spurious work on free rotations.
#[derive(Debug, Clone)]
pub struct RotSymmetry {
    pub node: usize,
    pub roff: usize,
    pub rows: Vec<[f64; 3]>,
    pub held: [bool; 3],
}

/// Add `b` into `a` element-wise.
fn add_mat3(a: &mut Mat3, b: &Mat3) {
    for r in 0..3 {
        for c in 0..3 {
            a[r][c] += b[r][c];
        }
    }
}

/// A free part below this fraction of its row's size is round-off: the row repeats the node's
/// earlier ones, or the prescribed velocities hold it.
const REPEATED: f64 = 1e-10;

/// Prescribed velocities satisfy a constraint row, and a node lies on a rigid wall's side, within
/// this fraction of the size of the terms compared: coordinates and velocities are exact to a few
/// units in the last place.
const ROUND_OFF: f64 = 1e-9; // unit-factors: relative to the terms compared

/// The discrete system of an explicit dynamic step.
#[derive(Debug, Clone)]
pub struct System {
    /// Node labels with degrees of freedom (those of the elements), sorted.
    pub labels: Vec<u32>,
    pub layout: DofLayout,
    /// Global index of `Ux` (`layout.range(i).start`) for each node `i`.
    pub node_offset: Vec<usize>,
    /// Whether node `i` carries rotational degrees of freedom (`Rx, Ry, Rz` at `node_offset[i] + 3..+6`).
    pub has_rotations: Vec<bool>,
    /// Number of active degrees of freedom (excluding planar dummy components `Uz`, `Rx`, `Ry`).
    pub active_dofs: usize,
    pub xyz: Vec<[f64; 3]>,
    /// Element labels, sorted.
    pub elements: Vec<u32>,
    pub materials: Vec<Material>,
    pub hexes: Vec<Hex>,
    pub tets: Vec<Tet>,
    pub quads: Vec<Quad>,
    pub tris: Vec<Tri>,
    pub rods: Vec<Rod>,
    pub beams: Vec<BeamElement>,
    pub shells: Vec<ShellElement>,
    /// Whether this is a 2D plane or axisymmetric model (Z translation and X/Y rotations held at zero).
    pub planar: bool,
    /// Whether this is an axisymmetric continuum model (revolved 2π about Y, x = r ≥ 0).
    pub axisymmetric: bool,
    /// Row-sum lumped translational mass per node.
    pub mass: Vec<f64>,
    /// Assembled initial global 3 × 3 symmetric rotary inertia tensor per node (empty when no node
    /// carries rotational degrees of freedom).
    pub rotary_inertia: Vec<Mat3>,
    /// Point masses, springs and dashpots.
    pub discrete: Discrete,
    /// Rigid bodies and kinematic couplings ([`crate::rigid`]).
    pub rigid: RigidSystem,
    /// The springs' and dashpots' stable increment on the lumped mass, and a link that sets it,
    /// when there are any.
    pub discrete_increment: Option<(f64, String)>,
    /// What mass scaling added: per node (translational mass, rotational inertia tensor), and per
    /// section (in name order).
    pub added_mass: Vec<f64>,
    pub added_rot_inertia: Vec<Mat3>,
    pub mass_scaling: Option<crate::result::MassScalingSummary>,
    /// Prescribed velocity per degree of freedom (`None` = free).
    pub prescribed: Vec<Option<f64>>,
    pub walls: Vec<Wall>,
    /// The translational symmetry planes not normal to an axis, per node.
    pub planes: Vec<SymmetryRow>,
    /// The rotational symmetry constraints not aligned with a single global axis, per node.
    pub rot_planes: Vec<RotSymmetry>,
    /// The model's contacts ([`crate::contact`]).
    pub contacts: Vec<Interface>,
    /// Velocity per degree of freedom at the start (prescribed velocities included).
    pub initial_velocity: Vec<f64>,
    /// Constant external force per degree of freedom (of the loads that follow no amplitude).
    pub external: Vec<f64>,
    /// The amplitudes the step's loads and prescribed displacements follow, by name (in the
    /// order first met).
    pub amplitudes: Vec<(String, fieldcraft_model::Amplitude)>,
    /// The external force per degree of freedom of the loads following each amplitude (an index
    /// into `amplitudes`): it acts times a(t) ([`System::applied_force`]).
    pub scaled_external: Vec<(usize, Vec<f64>)>,
    /// Prescribed displacements that follow an amplitude: (degree of freedom, amplitude index,
    /// value U). The displacement is U (a(t) − a(0)) from the undeformed start, so the velocity
    /// over an increment [t, t + Δt] is U (a(t + Δt) − a(t)) / Δt ([`System::amplitude_rates`]);
    /// the node starts at rest.
    pub scaled_prescribed: Vec<(usize, usize, f64)>,
    /// Nodes whose histories are recorded.
    pub history_nodes: Vec<usize>,
    pub hourglass: HourglassKind,
    pub hourglass_coefficient: f64,
    /// Large deformation (updated Lagrangian) or the undeformed mesh's gradients.
    pub nonlinear: bool,
    pub stress_rate: StressRate,
    pub warnings: Vec<String>,
}

fn invalid(m: impl Into<String>) -> Error {
    Error::Invalid(m.into())
}

/// A material's constants for the explicit elements.
fn material(model: &Model, name: &str) -> Result<Material> {
    let m = model.material(name).ok_or_else(|| invalid(format!("material `{name}` is missing")))?;
    let elastic = m.elastic.as_ref().ok_or_else(|| invalid(format!("material `{name}` has no elastic constants")))?;
    let density = m
        .density
        .filter(|d| *d > 0.0 && d.is_finite())
        .ok_or_else(|| invalid(format!("material `{name}` has no density, and explicit dynamics needs one")))?;
    let d = fieldcraft_fem::elasticity(elastic).map_err(|e| invalid(format!("material `{name}`: {e}")))?;
    let stiffest = d[0][0].max(d[1][1]).max(d[2][2]);
    let ps2 = Theory::PlaneStress { thickness: 1.0 }.elasticity(&d).map_err(|e| invalid(format!("material `{name}`: {e}")))?;
    let pe2 = Theory::PlaneStrain { thickness: 1.0 }.elasticity(&d).map_err(|e| invalid(format!("material `{name}`: {e}")))?;
    let plane_stress_stiffest = ps2[0][0].max(ps2[1][1]);
    let plane_strain_stiffest = pe2[0][0].max(pe2[1][1]);
    // The model keeps plasticity, damage and erosion to isotropic materials.
    let j2 = match *elastic {
        Elastic::Isotropic { .. } => {
            Some(J2::from_model(elastic, m.plastic.as_ref(), m.damage.as_ref()).map_err(|e| invalid(format!("material `{name}`: {e}")))?)
        }
        Elastic::EngineeringConstants { .. } => None,
    };
    let expansion = match m.thermal.and_then(|t| t.expansion.map(|a| (a.axes(), t.reference_temperature))) {
        None => None,
        Some(([a, b, c], t_ref)) if a == b && b == c => Some((a, t_ref)),
        Some(_) => return Err(Error::NotSupported(format!("orthotropic thermal expansion (material `{name}`) in explicit dynamics"))),
    };
    Ok(Material {
        name: name.to_string(),
        expansion,
        elasticity: d,
        density,
        wave_speed: (stiffest / density).sqrt(),
        modulus: modulus_bound(elastic, &d),
        stiffest,
        plane_stress_wave_speed: (plane_stress_stiffest / density).sqrt(),
        plane_stress_modulus: modulus_bound_2d(elastic, &ps2, true),
        plane_stress_stiffest,
        plane_strain_wave_speed: (plane_strain_stiffest / density).sqrt(),
        plane_strain_modulus: modulus_bound_2d(elastic, &pe2, false),
        plane_strain_stiffest,
        j2,
        erosion: m.erosion.map(|e| e.plastic_strain),
        hyperelastic: m
            .hyperelastic
            .as_ref()
            .map(|h| MaterialModel::from_model(elastic, Some(h)))
            .transpose()
            .map_err(|e| invalid(format!("material `{name}`: {e}")))?,
    })
}

/// The section's elements of a kind the explicit solver has, or why not.
fn check_formulation(kind: ElementKind, section_name: &str, f: &fieldcraft_model::Formulation) -> Result<()> {
    let refuse = |why: &str| Err(Error::NotSupported(format!("section `{section_name}`: {why}")));
    if f.hybrid {
        return refuse("hybrid elements in explicit dynamics");
    }
    match kind {
        ElementKind::Hex8 if f.incompatible_modes || f.integration == Integration::Full => refuse(
            "fully integrated or incompatible-mode hex8 in explicit dynamics (explicit hex8 elements are one-point with hourglass control: set the section's integration to reduced)",
        ),
        ElementKind::Hex8 => Ok(()),
        ElementKind::Tet4 if f.integration == Integration::Reduced => refuse("reduced integration of tet4 elements"),
        ElementKind::Tet4 => Ok(()),
        ElementKind::Quad4 if f.incompatible_modes || f.integration == Integration::Full => refuse(
            "fully integrated or incompatible-mode quad4 in explicit dynamics (explicit quad4 elements are one-point with hourglass control: set the section's integration to reduced)",
        ),
        ElementKind::Quad4 => Ok(()),
        ElementKind::Tri3 if f.integration == Integration::Reduced => refuse("reduced integration of tri3 elements"),
        ElementKind::Tri3 => Ok(()),
        ElementKind::Rod2 | ElementKind::Rod3 => Ok(()),
        ElementKind::Beam2 if f.incompatible_modes || f.integration == Integration::Reduced => refuse(
            "reduced integration or incompatible modes on explicit beam2 elements (explicit beams use exact interdependent section integration)",
        ),
        ElementKind::Beam2 => Ok(()),
        ElementKind::Beam3 => refuse("3-node beam elements (beam3) in explicit dynamics (use 2-node beam2 elements)"),
        other => refuse(&format!(
            "{} elements in explicit dynamics (it has one-point hex8, nodal-pressure tet4, 2D plane stress/strain and axisymmetric quad4 and tri3, 3D tri3 and quad4 shells, trusses, and 2-node beams so far)",
            other.name()
        )),
    }
}

#[derive(Debug, Clone, Copy)]
enum SectionShape<'a> {
    Solid,
    Rod(f64),
    Plane(Theory, f64),
    Beam { profile: &'a BeamProfile, orientation: [f64; 3], theory: BeamTheory },
    Shell { thickness: f64, offset: f64, points: u32 },
}

impl System {
    pub fn new(model: &Model, resolved: &Resolved, step: &Step, settings: &ExplicitDynamic, limits: &Limits) -> Result<System> {
        let max_dofs = limits.max_dofs;
        if let Some(name) = model.ties().keys().next() {
            return Err(Error::NotSupported(format!("ties (tie `{name}`) in explicit dynamics")));
        }
        if let Some(name) = model.connectors().keys().next() {
            return Err(Error::NotSupported(format!("connectors (connector `{name}`) in explicit dynamics")));
        }

        // Elements by label, with their section's material.
        let mut materials: Vec<Material> = Vec::new();
        let mut chosen: Vec<(u32, ElementKind, Vec<u32>, usize, SectionShape<'_>, &str)> = Vec::new();
        let mut rotational_nodes = std::collections::BTreeSet::new();
        let mut has_solid = false;
        let mut has_plane = false;
        let mut has_axisym = false;
        let mut has_rod = false;
        let mut has_beam = false;
        let mut has_shell = false;
        for (name, section) in model.sections() {
            let shape = match &section.kind {
                SectionKind::Solid {} => {
                    has_solid = true;
                    SectionShape::Solid
                }
                SectionKind::Rod { area } => {
                    has_rod = true;
                    SectionShape::Rod(*area)
                }
                SectionKind::Beam { profile, orientation } => {
                    has_beam = true;
                    SectionShape::Beam { profile, orientation: *orientation, theory: section.formulation.beam_theory }
                }
                SectionKind::Shell { thickness, offset, points } => {
                    has_shell = true;
                    SectionShape::Shell { thickness: *thickness, offset: *offset, points: *points }
                }
                SectionKind::PlaneStress { thickness } => {
                    has_plane = true;
                    SectionShape::Plane(Theory::PlaneStress { thickness: *thickness }, *thickness)
                }
                SectionKind::PlaneStrain { thickness } => {
                    has_plane = true;
                    SectionShape::Plane(Theory::PlaneStrain { thickness: *thickness }, *thickness)
                }
                SectionKind::Axisymmetric { twist: true } => {
                    return Err(Error::NotSupported(format!("axisymmetric sections with twist (section `{name}`) in explicit dynamics")));
                }
                SectionKind::Axisymmetric { twist: false } => {
                    has_axisym = true;
                    SectionShape::Plane(Theory::Axisymmetric, 1.0)
                }
                _ => {
                    return Err(Error::NotSupported(format!(
                        "{} sections (section `{name}`); explicit dynamics has solid, plane stress, plane strain, axisymmetric, shell, truss and beam elements so far",
                        section.kind.name()
                    )));
                }
            };
            if has_solid && (has_plane || has_axisym) {
                return Err(invalid("solid and 2D plane or axisymmetric sections cannot be mixed in one model"));
            }
            if has_plane && has_axisym {
                return Err(invalid("axisymmetric and plane (stress or strain) sections cannot be mixed in one model"));
            }
            if (has_plane || has_axisym) && has_shell {
                return Err(invalid("2D plane or axisymmetric and 3D shell sections cannot be mixed in one model"));
            }
            if has_axisym && has_rod {
                return Err(invalid("truss and axisymmetric sections cannot be mixed in one model"));
            }
            if has_axisym && has_beam {
                return Err(invalid("beam and axisymmetric sections cannot be mixed in one model"));
            }
            let mi = match materials.iter().position(|m| m.name == section.material) {
                Some(i) => i,
                None => {
                    materials.push(material(model, &section.material)?);
                    materials.len() - 1
                }
            };
            let set = resolved.sets.get(&section.set).ok_or_else(|| invalid(format!("set `{}` is not resolved", section.set)))?;
            for &label in &set.elements {
                let el = model.element(label).ok_or_else(|| invalid(format!("element {label} is missing")))?;
                let fits = match shape {
                    SectionShape::Solid => el.kind.dimension() == 3,
                    SectionShape::Rod(_) => matches!(el.kind, ElementKind::Rod2 | ElementKind::Rod3),
                    SectionShape::Beam { .. } => matches!(el.kind, ElementKind::Beam2 | ElementKind::Beam3),
                    SectionShape::Plane(_, _) | SectionShape::Shell { .. } => el.kind.dimension() == 2,
                };
                if !fits {
                    return Err(invalid(format!(
                        "section `{name}`: a {} section cannot hold {} element {label}",
                        section.kind.name(),
                        el.kind.name()
                    )));
                }
                check_formulation(el.kind, name, &section.formulation)?;
                if el.kind == ElementKind::Tet4 && materials.get(mi).is_some_and(|m| m.j2.is_none()) {
                    return Err(Error::NotSupported(format!(
                        "nodal-pressure tet4 elements of the orthotropic material `{}` (section `{name}`)",
                        section.material
                    )));
                }
                if matches!(shape, SectionShape::Beam { .. } | SectionShape::Shell { .. }) {
                    rotational_nodes.extend(el.nodes.iter().copied());
                }
                chosen.push((label, el.kind, el.nodes.clone(), mi, shape, name.as_str()));
            }
        }
        let planar = has_plane || has_axisym;
        let axisymmetric = has_axisym;
        if planar {
            for (name, section) in model.sections() {
                if let SectionKind::Beam { orientation, .. } = section.kind
                    && (orientation[0] != 0.0 || orientation[1] != 0.0)
                {
                    return Err(invalid(format!(
                        "section `{name}`: in a 2D model a beam's orientation vector is along Z (the profile's width out of the plane, its height in it)"
                    )));
                }
            }
            if let Some((label, _)) = model.elements().iter().find(|(_, e)| e.beam_orientation.is_some_and(|o| o[0] != 0.0 || o[1] != 0.0)) {
                return Err(invalid(format!(
                    "element {label}: in a 2D model a beam's orientation vector is along Z (the profile's width out of the plane, its height in it)"
                )));
            }
        }
        chosen.sort_by_key(|e| e.0);
        let mut labels: Vec<u32> = chosen.iter().flat_map(|e| e.2.iter().copied()).collect();
        // Mesh nodes only discrete elements or kinematic couplings use (uncoupled reference points are refused).
        labels.extend(resolved.discrete_labels().filter(|l| model.node(*l).is_some()));
        for c in model.couplings().values() {
            if let Some(set) = resolved.sets.get(&c.set) {
                labels.extend(set.nodes.iter().copied().filter(|l| model.node(*l).is_some()));
            }
        }
        labels.sort_unstable();
        labels.dedup();
        let layout = if rotational_nodes.is_empty() {
            DofLayout::uniform(labels.iter().copied(), DofSet::TRANSLATIONS)
        } else {
            let mut b = DofLayout::builder();
            for &l in &labels {
                let kinds = if rotational_nodes.contains(&l) { DofSet::STRUCTURAL } else { DofSet::TRANSLATIONS };
                b.node(l, kinds);
            }
            b.build()
        };
        let node_offset: Vec<usize> = (0..labels.len()).map(|i| layout.range(i).start).collect();
        let has_rotations: Vec<bool> = (0..labels.len()).map(|i| layout.kinds(i).includes(DofSet::ROTATIONS)).collect();
        let rigid = RigidSystem::validate(model, resolved, &labels, &layout, planar, axisymmetric)?;
        let active_dofs = if rigid.is_empty() {
            if planar { has_rotations.iter().map(|&rot| if rot { 3 } else { 2 }).sum() } else { layout.dofs() }
        } else {
            let mesh_free: usize = (0..labels.len())
                .map(|node| {
                    let rot = has_rotations.get(node).copied().unwrap_or(false);
                    match rigid.slave_body(node) {
                        None => match (planar, rot) {
                            (true, true) => 3,
                            (true, false) => 2,
                            (false, true) => 6,
                            (false, false) => 3,
                        },
                        Some((_, false)) if rot => {
                            if planar {
                                1
                            } else {
                                3
                            }
                        }
                        Some(_) => 0,
                    }
                })
                .sum();
            let rigid_dofs = rigid.bodies.len() * if planar { 3 } else { 6 };
            mesh_free + rigid_dofs
        };
        if active_dofs > max_dofs {
            return Err(Error::Limit(format!("the model has {active_dofs} degrees of freedom; the limit is {max_dofs}")));
        }
        if labels.is_empty() {
            return Err(invalid("the model has no elements or point masses to analyse"));
        }
        let xyz: Vec<[f64; 3]> =
            labels.iter().map(|l| model.node(*l).map(|n| n.xyz).ok_or_else(|| invalid(format!("node {l} is missing")))).collect::<Result<_>>()?;
        if planar {
            for (&label, p) in labels.iter().zip(&xyz) {
                if p[2] != 0.0 {
                    return Err(invalid(format!("node {label} has z = {} in a 2D plane model (all nodes must lie in the XY plane z = 0)", p[2])));
                }
                if axisymmetric && p[0] < 0.0 {
                    return Err(invalid(format!(
                        "node {label} has x = {} in an axisymmetric model (x is the radius, so all nodes must lie in x >= 0)",
                        p[0]
                    )));
                }
            }
        }
        let (n, dofs) = (labels.len(), layout.dofs());
        let has_any_rot = !rotational_nodes.is_empty();
        let mut sys = System {
            layout,
            node_offset,
            has_rotations,
            active_dofs,
            elements: chosen.iter().map(|e| e.0).collect(),
            materials,
            hexes: Vec::new(),
            tets: Vec::new(),
            quads: Vec::new(),
            tris: Vec::new(),
            rods: Vec::new(),
            beams: Vec::new(),
            shells: Vec::new(),
            planar,
            axisymmetric,
            mass: vec![0.0; n],
            rotary_inertia: if has_any_rot { vec![[[0.0; 3]; 3]; n] } else { Vec::new() },
            added_mass: Vec::new(),
            added_rot_inertia: Vec::new(),
            mass_scaling: None,
            discrete: Discrete::default(),
            rigid,
            discrete_increment: None,
            prescribed: vec![None; dofs],
            walls: Vec::new(),
            planes: Vec::new(),
            rot_planes: Vec::new(),
            contacts: Vec::new(),
            initial_velocity: vec![0.0; dofs],
            external: vec![0.0; dofs],
            amplitudes: Vec::new(),
            scaled_external: Vec::new(),
            scaled_prescribed: Vec::new(),
            history_nodes: Vec::new(),
            hourglass: settings.hourglass.kind,
            hourglass_coefficient: settings.hourglass.coefficient,
            nonlinear: settings.nonlinear_geometry,
            stress_rate: settings.stress_rate,
            warnings: resolved.warnings.iter().map(ToString::to_string).chain(fieldcraft_model::initial::left_out(model, step)).collect(),
            labels,
            xyz,
        };
        // Refuse contacts touching coupled slave nodes before contact::interfaces can adjust coordinates.
        sys.rigid.check_contacts(model, resolved, &sys.labels)?;
        // Contact first: nodes that start inside a surface are moved before the elements are
        // built on the coordinates.
        sys.contacts = crate::contact::interfaces(model, resolved, &mut sys.xyz, &sys.labels, &sys.elements, limits.max_contact_faces)?;
        for c in &sys.contacts {
            if let Some(deepest) = c.adjusted.iter().max_by(|a, b| a.depth.total_cmp(&b.depth)) {
                sys.warnings.push(format!(
                    "contact `{}`: {} nodes started inside the other surface and were moved onto it (the deepest, node {}, by {:.3e})",
                    c.name,
                    c.adjusted.len(),
                    deepest.node,
                    deepest.depth
                ));
            }
        }
        for (index, (label, kind, nodes, mi, shape, section_name)) in chosen.into_iter().enumerate() {
            let idx: Vec<usize> = nodes.iter().map(|l| sys.node(*l).ok_or_else(|| Error::Internal(format!("node {l}")))).collect::<Result<_>>()?;
            let mat = sys.materials.get(mi).ok_or_else(|| Error::Internal("material index".into()))?;
            let (rho, c) = (mat.density, mat.wave_speed);
            let at = |e| Error::element(label, e);
            match (kind, shape) {
                (ElementKind::Hex8, SectionShape::Solid) => {
                    let nodes: [usize; 8] = idx.try_into().map_err(|_| invalid(format!("element {label} does not have 8 nodes")))?;
                    let x = nodes.map(|i| sys.xyz.get(i).copied().unwrap_or_default());
                    let k = Hex8::hex8(&x).map_err(at)?;
                    let gamma = k.hourglass_vectors(&x);
                    let mass = k.nodal_volume.map(|v| rho * v);
                    let rest = hex_scales(&k, &gamma, &mass, mat, rho, settings.hourglass);
                    sys.lump(&nodes, &mass);
                    let length = 2.0 * c / rest.omega2.sqrt();
                    let rigid = sys.rigid.element_is_rigid(&nodes, false);
                    sys.hexes.push(Hex {
                        label,
                        index,
                        nodes,
                        material: mi,
                        kinematics: k,
                        gamma,
                        mass,
                        rest,
                        length,
                        thermal_rate: 0.0,
                        mass_factor: 1.0,
                        rigid,
                    });
                }
                (ElementKind::Tet4, SectionShape::Solid) => {
                    let nodes: [usize; 4] = idx.try_into().map_err(|_| invalid(format!("element {label} does not have 4 nodes")))?;
                    let x = nodes.map(|i| sys.xyz.get(i).copied().unwrap_or_default());
                    let k = Tet4::tet4(&x).map_err(at)?;
                    let mass = k.nodal_volume.map(|v| rho * v);
                    let omega2 = frequency_bound(&k, k.gradient_norm(), mat.modulus, &mass);
                    sys.lump(&nodes, &mass);
                    let rigid = sys.rigid.element_is_rigid(&nodes, false);
                    sys.tets.push(Tet {
                        label,
                        index,
                        nodes,
                        material: mi,
                        kinematics: k,
                        mass,
                        omega2,
                        length: 2.0 * c / omega2.sqrt(),
                        thermal_rate: 0.0,
                        mass_factor: 1.0,
                        rigid,
                    });
                }
                (ElementKind::Quad4, SectionShape::Plane(theory, thickness)) => {
                    let nodes: [usize; 4] = idx.try_into().map_err(|_| invalid(format!("element {label} does not have 4 nodes")))?;
                    let x = nodes.map(|i| sys.xyz.get(i).copied().unwrap_or_default());
                    let (k, gamma, mass, rest) = if theory == Theory::Axisymmetric {
                        let k = Quad4::quad4_axisym(&x).map_err(at)?;
                        let gamma = k.hourglass_vector(&x);
                        let mass = k.nodal_volume.map(|v| rho * v);
                        let rest = quad_axisym_scales(&k, &gamma, &mass, mat, rho, settings.hourglass);
                        (k, gamma, mass, rest)
                    } else {
                        let k = Quad4::quad4(&x, thickness).map_err(at)?;
                        let gamma = k.hourglass_vector(&x);
                        let mass = k.nodal_volume.map(|v| rho * v);
                        let rest = quad_scales(&k, &gamma, &mass, theory, mat, rho, thickness, settings.hourglass);
                        (k, gamma, mass, rest)
                    };
                    let length = 2.0 * mat.plane_wave_speed(theory) / rest.omega2.sqrt();
                    sys.lump(&nodes, &mass);
                    let rigid = sys.rigid.element_is_rigid(&nodes, false);
                    sys.quads.push(Quad {
                        label,
                        index,
                        nodes,
                        material: mi,
                        theory,
                        thickness,
                        kinematics: k,
                        gamma,
                        mass,
                        rest,
                        length,
                        thermal_rate: 0.0,
                        mass_factor: 1.0,
                        rigid,
                    });
                }
                (ElementKind::Tri3, SectionShape::Plane(theory, thickness)) => {
                    let nodes: [usize; 3] = idx.try_into().map_err(|_| invalid(format!("element {label} does not have 3 nodes")))?;
                    let x = nodes.map(|i| sys.xyz.get(i).copied().unwrap_or_default());
                    let (k, mass, omega2) = if theory == Theory::Axisymmetric {
                        let k = Tri3::tri3_axisym(&x).map_err(at)?;
                        let mass = k.nodal_volume.map(|v| rho * v);
                        let omega2 = axisym_frequency_bound(&k, mat.plane_modulus(theory), &mass);
                        (k, mass, omega2)
                    } else {
                        let k = Tri3::tri3(&x, thickness).map_err(at)?;
                        let mass = k.nodal_volume.map(|v| rho * v);
                        let omega2 = frequency_bound(&k, k.gradient_norm(), mat.plane_modulus(theory), &mass);
                        (k, mass, omega2)
                    };
                    let length = 2.0 * mat.plane_wave_speed(theory) / omega2.sqrt();
                    sys.lump(&nodes, &mass);
                    let rigid = sys.rigid.element_is_rigid(&nodes, false);
                    sys.tris.push(Tri {
                        label,
                        index,
                        nodes,
                        material: mi,
                        theory,
                        thickness,
                        kinematics: k,
                        mass,
                        omega2,
                        length,
                        thermal_rate: 0.0,
                        mass_factor: 1.0,
                        rigid,
                    });
                }
                (ElementKind::Rod2 | ElementKind::Rod3, SectionShape::Rod(area)) => {
                    let source = model.material(&mat.name).ok_or_else(|| Error::Internal("truss material".into()))?;
                    if source.plastic.is_some() || source.damage.is_some() {
                        return Err(Error::NotSupported(format!(
                            "plastic or damaging materials on trusses (material `{}`, element {label}): explicit trusses are elastic so far",
                            mat.name
                        )));
                    }
                    if kind == ElementKind::Rod3 && settings.nonlinear_geometry {
                        return Err(Error::NotSupported(format!(
                            "three-node trusses with nonlinear geometry (element {label}); set the step's nonlinear_geometry to false"
                        )));
                    }
                    let young =
                        fieldcraft_fem::truss::young_modulus(source.elastic.as_ref().ok_or_else(|| Error::Internal("truss material".into()))?)
                            .map_err(|e| invalid(format!("material `{}` of element {label}: {e}", mat.name)))?;
                    let x: Vec<[f64; 3]> = idx.iter().map(|i| sys.xyz.get(*i).copied().unwrap_or_default()).collect();
                    let mut rod = Rod::new(
                        label,
                        index,
                        kind,
                        idx.clone(),
                        &sys.node_offset,
                        &x,
                        mi,
                        crate::discrete::RodSection { young, density: rho, area },
                    )?;
                    rod.rigid = sys.rigid.element_is_rigid(&idx, false);
                    let mass: Vec<f64> = rod.nodal_volume.iter().map(|v| rho * v).collect();
                    sys.lump(&idx, &mass);
                    sys.rods.push(rod);
                }
                (ElementKind::Beam2, SectionShape::Beam { profile, orientation, theory }) => {
                    let source = model.material(&mat.name).ok_or_else(|| Error::Internal("beam material".into()))?;
                    if source.erosion.is_some() {
                        return Err(Error::NotSupported(format!("element erosion on beams (material `{}`, element {label})", mat.name)));
                    }
                    if source.plastic.is_some() || source.damage.is_some() {
                        return Err(Error::NotSupported(format!(
                            "plastic or damaging materials on beams (material `{}`, element {label}): explicit beams are linear-elastic so far",
                            mat.name
                        )));
                    }
                    if source.hyperelastic.is_some() {
                        return Err(Error::NotSupported(format!("hyperelastic materials on beams (material `{}`, element {label})", mat.name)));
                    }
                    let elastic = source.elastic.as_ref().ok_or_else(|| Error::Internal("beam material".into()))?;
                    let section = BeamSection::new(profile, elastic, theory).map_err(|e| match e {
                        fieldcraft_fem::Error::NotSupported(m) => Error::NotSupported(format!("section `{section_name}`: {m}")),
                        other => invalid(format!("section `{section_name}`, material `{}`: {other}", mat.name)),
                    })?;
                    let nodes: [usize; 2] = idx.try_into().map_err(|_| invalid(format!("element {label} does not have 2 nodes")))?;
                    let x = nodes.map(|i| sys.xyz.get(i).copied().unwrap_or_default());
                    let beam = Beam::new(&x, model.beam_orientation(label).unwrap_or(orientation), section).map_err(at)?;
                    let (m_t, m_r) = beam.lumped_mass_components(rho);
                    let j_glob = beam.global_rotary_inertia(m_r);
                    sys.lump(&nodes, &[m_t, m_t]);
                    for &node in &nodes {
                        if let Some(j) = sys.rotary_inertia.get_mut(node) {
                            add_mat3(j, &j_glob);
                        }
                    }
                    let o0 = sys.node_offset.get(nodes[0]).copied().ok_or_else(|| Error::Internal(format!("node offset {}", nodes[0])))?;
                    let o1 = sys.node_offset.get(nodes[1]).copied().ok_or_else(|| Error::Internal(format!("node offset {}", nodes[1])))?;
                    let dofs = [o0, o0 + 1, o0 + 2, o0 + 3, o0 + 4, o0 + 5, o1, o1 + 1, o1 + 2, o1 + 3, o1 + 4, o1 + 5];
                    let length = beam.length();
                    let omega2 = if sys.planar {
                        beam.critical_frequency_bound_planar(m_t, m_r, length)
                    } else {
                        beam.critical_frequency_bound(m_t, m_r, length)
                    };
                    let beam_index = sys.beams.len();
                    let rigid = sys.rigid.element_is_rigid(&nodes, true);
                    sys.beams.push(BeamElement {
                        label,
                        index,
                        beam_index,
                        nodes,
                        dofs,
                        material: mi,
                        beam,
                        mass: [m_t, m_t],
                        rotary: [m_r, m_r],
                        mass_factor: 1.0,
                        length,
                        omega2,
                        link_omega2: 0.0,
                        link_damping: 0.0,
                        rigid,
                    });
                }
                (ElementKind::Tri3 | ElementKind::Quad4, SectionShape::Shell { thickness, offset, points }) => {
                    let source = model.material(&mat.name).ok_or_else(|| Error::Internal("shell material".into()))?;
                    if source.erosion.is_some() {
                        return Err(Error::NotSupported(format!("element erosion on shells (material `{}`, element {label})", mat.name)));
                    }
                    if source.plastic.is_some() || source.damage.is_some() {
                        return Err(Error::NotSupported(format!(
                            "plastic or damaging materials on shells (material `{}`, element {label}): explicit shells are linear-elastic so far",
                            mat.name
                        )));
                    }
                    if source.hyperelastic.is_some() {
                        return Err(Error::NotSupported(format!("hyperelastic materials on shells (material `{}`, element {label})", mat.name)));
                    }
                    let elastic = source.elastic.as_ref().ok_or_else(|| Error::Internal("shell material".into()))?;
                    let section = ShellSection::new(thickness, offset, elastic).map_err(|e| match e {
                        fieldcraft_fem::Error::NotSupported(m) => Error::NotSupported(format!("section `{section_name}`: {m}")),
                        other => invalid(format!("section `{section_name}`, material `{}`: {other}", mat.name)),
                    })?;
                    let node_count = idx.len();
                    let rigid = sys.rigid.element_is_rigid(&idx, true);
                    if rigid && section.eccentricity != 0.0 {
                        return Err(Error::NotSupported(format!(
                            "wholly rigid offset shell element {label} (section `{section_name}`): set shell offset to 0 on rigid shells"
                        )));
                    }
                    let x: Vec<[f64; 3]> = idx.iter().map(|i| sys.xyz.get(*i).copied().unwrap_or_default()).collect();
                    let shell = ExplicitShell::new(kind, &x, section, points).map_err(at)?;
                    let areas = shell.shell().nodal_areas().map_err(at)?;
                    let (mt, mr) = shell.shell().lumped_mass_components(rho).map_err(at)?;
                    sys.lump(&idx, &mt);
                    for (node, &m_r) in idx.iter().zip(&mr) {
                        if let Some(j) = sys.rotary_inertia.get_mut(*node) {
                            add_mat3(j, &[[m_r, 0.0, 0.0], [0.0, m_r, 0.0], [0.0, 0.0, m_r]]);
                        }
                    }
                    let mut nodes_arr = [0usize; 4];
                    let mut nodal_volume = [0.0; 4];
                    let mut mass = [0.0; 4];
                    let mut rotary = [0.0; 4];
                    let mut dofs = [0usize; 24];
                    for i in 0..node_count {
                        nodes_arr[i] = idx[i];
                        nodal_volume[i] = thickness * areas[i];
                        mass[i] = mt[i];
                        rotary[i] = mr[i];
                        let base = sys.trans_offset(idx[i]);
                        for k in 0..6 {
                            dofs[6 * i + k] = base + k;
                        }
                    }
                    let hourglass = Hourglass { kind: settings.hourglass.kind, coefficient: settings.hourglass.coefficient };
                    let omega2 = shell.critical_frequency_bound(&mt, &mr, rho, hourglass).map_err(at)?;
                    let shell_index = sys.shells.len();
                    sys.shells.push(ShellElement {
                        label,
                        index,
                        shell_index,
                        nodes: nodes_arr,
                        node_count,
                        dofs,
                        material: mi,
                        shell,
                        nodal_volume,
                        mass,
                        rotary,
                        mass_factor: 1.0,
                        omega2,
                        link_omega2: 0.0,
                        link_damping: 0.0,
                        rigid,
                    });
                }
                (other, _) => return Err(Error::Internal(format!("{} element kind", other.name()))),
            }
        }
        if let Some(scaling) = &settings.mass_scaling {
            sys.scale_mass(model, resolved, scaling, settings)?;
        }
        sys.discrete = Discrete::new(resolved, &sys.layout, &sys.node_offset, &sys.xyz, &sys.rigid, sys.planar, |l| sys.node(l))?;
        sys.rigid.finalize_mass(MassTransfer {
            node_mass: &sys.mass,
            discrete_mass: &sys.discrete.mass,
            node_offset: &sys.node_offset,
            node_rotary: &sys.rotary_inertia,
            has_rotations: &sys.has_rotations,
            added_mass: &mut sys.added_mass,
            added_rot_inertia: &mut sys.added_rot_inertia,
            rp_masses: &sys.discrete.rp_masses,
            xyz: &sys.xyz,
        })?;
        sys.prescribe(model, resolved, step, settings.end_time)?;
        sys.rigid.finalize_constraints(sys.planar, sys.nonlinear)?;
        let link_mass = sys.link_mass();
        sys.discrete_increment = sys.discrete.critical_increment(&link_mass, &sys.layout, &sys.rigid, sys.nonlinear, sys.planar);
        if !sys.beams.is_empty() || !sys.shells.is_empty() {
            let (stiff, damp) = sys.discrete.link_rows(&link_mass, &sys.layout, &sys.rigid, sys.nonlinear, sys.planar);
            for b in sys.beams.iter_mut().filter(|b| !b.rigid) {
                b.link_omega2 = b.dofs.iter().filter_map(|d| stiff.get(*d)).fold(0.0_f64, |most, w| most.max(*w));
                b.link_damping = b.dofs.iter().filter_map(|d| damp.get(*d)).fold(0.0_f64, |most, w| most.max(*w));
            }
            for s in sys.shells.iter_mut().filter(|s| !s.rigid) {
                s.link_omega2 = s.dofs.iter().take(6 * s.node_count).filter_map(|d| stiff.get(*d)).fold(0.0_f64, |most, w| most.max(*w));
                s.link_damping = s.dofs.iter().take(6 * s.node_count).filter_map(|d| damp.get(*d)).fold(0.0_f64, |most, w| most.max(*w));
            }
        }
        sys.load(model, resolved, step)?;
        sys.temperatures(model, resolved, step, settings.end_time)?;
        sys.conditions(resolved, settings)?;
        sys.check_hyperelastic()?;
        Ok(sys)
    }

    /// Mass scaling to a target increment (see [`fieldcraft_model::MassScaling`]): each continuum
    /// element (of the set) whose stable increment times the step's scale is below the target
    /// gets its density times (target / increment)², its lumped masses and frequency bound with
    /// it; the added mass is kept per node and per section.
    fn scale_mass(&mut self, model: &Model, resolved: &Resolved, scaling: &fieldcraft_model::MassScaling, settings: &ExplicitDynamic) -> Result<()> {
        let chosen: Option<&[u32]> = match &scaling.set {
            Some(s) => Some(resolved.sets.get(s).map(|r| r.elements.as_slice()).ok_or_else(|| invalid(format!("set `{s}` is not resolved")))?),
            None => None,
        };
        let wanted = |label: u32| chosen.is_none_or(|l| l.binary_search(&label).is_ok());
        let factor = |length: f64, c: f64| -> f64 {
            let dt = settings.dt_scale * length / c;
            if dt > 0.0 && dt < scaling.target_increment { (scaling.target_increment / dt).powi(2) } else { 1.0 }
        };
        let hourglass = fieldcraft_model::Hourglass { kind: settings.hourglass.kind, coefficient: settings.hourglass.coefficient };
        let mut added = vec![0.0; self.labels.len()];
        let mut added_rot = if self.rotary_inertia.is_empty() { Vec::new() } else { vec![[[0.0; 3]; 3]; self.labels.len()] };
        let mut by_element: Vec<(u32, f64)> = Vec::new();
        for h in self.hexes.iter_mut().filter(|h| !h.rigid && wanted(h.label)) {
            let c = self.materials.get(h.material).map_or(f64::INFINITY, |m| m.wave_speed);
            let f = factor(h.length, c);
            if f == 1.0 {
                continue;
            }
            let extra = h.mass.map(|m| m * (f - 1.0));
            for (n, x) in h.nodes.iter().zip(extra) {
                if let Some(a) = added.get_mut(*n) {
                    *a += x;
                }
            }
            h.mass = h.mass.map(|m| m * f);
            h.mass_factor = f;
            if let Some(mat) = self.materials.get(h.material) {
                h.rest = hex_scales(&h.kinematics, &h.gamma, &h.mass, mat, mat.density * f, hourglass);
            }
            by_element.push((h.label, extra.iter().sum()));
        }
        for t in self.tets.iter_mut().filter(|t| !t.rigid && wanted(t.label)) {
            let c = self.materials.get(t.material).map_or(f64::INFINITY, |m| m.wave_speed);
            let f = factor(t.length, c);
            if f == 1.0 {
                continue;
            }
            let extra = t.mass.map(|m| m * (f - 1.0));
            for (n, x) in t.nodes.iter().zip(extra) {
                if let Some(a) = added.get_mut(*n) {
                    *a += x;
                }
            }
            t.mass = t.mass.map(|m| m * f);
            t.omega2 /= f;
            t.mass_factor = f;
            by_element.push((t.label, extra.iter().sum()));
        }
        for q in self.quads.iter_mut().filter(|q| !q.rigid && wanted(q.label)) {
            let c = self.materials.get(q.material).map_or(f64::INFINITY, |m| m.plane_wave_speed(q.theory));
            let f = factor(q.length, c);
            if f == 1.0 {
                continue;
            }
            let extra = q.mass.map(|m| m * (f - 1.0));
            for (n, x) in q.nodes.iter().zip(extra) {
                if let Some(a) = added.get_mut(*n) {
                    *a += x;
                }
            }
            q.mass = q.mass.map(|m| m * f);
            q.mass_factor = f;
            if let Some(mat) = self.materials.get(q.material) {
                q.rest = if q.theory == Theory::Axisymmetric {
                    quad_axisym_scales(&q.kinematics, &q.gamma, &q.mass, mat, mat.density * f, hourglass)
                } else {
                    quad_scales(&q.kinematics, &q.gamma, &q.mass, q.theory, mat, mat.density * f, q.thickness, hourglass)
                };
            }
            by_element.push((q.label, extra.iter().sum()));
        }
        for t in self.tris.iter_mut().filter(|t| !t.rigid && wanted(t.label)) {
            let c = self.materials.get(t.material).map_or(f64::INFINITY, |m| m.plane_wave_speed(t.theory));
            let f = factor(t.length, c);
            if f == 1.0 {
                continue;
            }
            let extra = t.mass.map(|m| m * (f - 1.0));
            for (n, x) in t.nodes.iter().zip(extra) {
                if let Some(a) = added.get_mut(*n) {
                    *a += x;
                }
            }
            t.mass = t.mass.map(|m| m * f);
            t.omega2 /= f;
            t.mass_factor = f;
            by_element.push((t.label, extra.iter().sum()));
        }
        for b in self.beams.iter_mut().filter(|b| !b.rigid && wanted(b.label)) {
            let dt = settings.dt_scale * (2.0 / b.omega2.sqrt());
            let f = if dt > 0.0 && dt < scaling.target_increment { (scaling.target_increment / dt).powi(2) } else { 1.0 };
            if f == 1.0 {
                continue;
            }
            let extra_t = b.mass.map(|m| m * (f - 1.0));
            let extra_j = b.beam.global_rotary_inertia(b.rotary[0].map(|m| m * (f - 1.0)));
            for (n, xt) in b.nodes.iter().zip(extra_t) {
                if let Some(a) = added.get_mut(*n) {
                    *a += xt;
                }
                if let Some(a) = added_rot.get_mut(*n) {
                    add_mat3(a, &extra_j);
                }
            }
            b.mass = b.mass.map(|m| m * f);
            b.rotary = b.rotary.map(|r| r.map(|m| m * f));
            b.omega2 /= f;
            b.mass_factor = f;
            by_element.push((b.label, extra_t.iter().sum()));
        }
        for s in self.shells.iter_mut().filter(|s| !s.rigid && wanted(s.label)) {
            let dt = settings.dt_scale * (2.0 / s.omega2.sqrt());
            let f = if dt > 0.0 && dt < scaling.target_increment { (scaling.target_increment / dt).powi(2) } else { 1.0 };
            if f == 1.0 {
                continue;
            }
            let mut sum_extra = 0.0;
            for i in 0..s.node_count {
                let node = s.nodes[i];
                let xt = s.mass[i] * (f - 1.0);
                let xr = s.rotary[i] * (f - 1.0);
                if let Some(a) = added.get_mut(node) {
                    *a += xt;
                }
                if let Some(a) = added_rot.get_mut(node) {
                    add_mat3(a, &[[xr, 0.0, 0.0], [0.0, xr, 0.0], [0.0, 0.0, xr]]);
                }
                s.mass[i] *= f;
                s.rotary[i] *= f;
                sum_extra += xt;
            }
            s.omega2 /= f;
            s.mass_factor = f;
            by_element.push((s.label, sum_extra));
        }
        for (m, a) in self.mass.iter_mut().zip(&added) {
            *m += a;
        }
        for (j, a) in self.rotary_inertia.iter_mut().zip(&added_rot) {
            add_mat3(j, a);
        }
        let total_added: f64 = added.iter().sum();
        let total: f64 = self.mass.iter().sum();
        let mut sections: Vec<(String, f64)> = Vec::new();
        for (name, section) in model.sections() {
            let elements = resolved.sets.get(&section.set).map(|r| r.elements.as_slice()).unwrap_or_default();
            let mass: f64 = by_element.iter().filter(|(l, _)| elements.binary_search(l).is_ok()).map(|(_, m)| m).sum();
            if mass > 0.0 {
                sections.push((name.clone(), mass));
            }
        }
        if total_added > 0.0 {
            self.warnings.push(format!(
                "mass scaling to an increment of {:.3e} added {total_added:.4e} of mass ({:.2}% of the model's) to {} elements",
                scaling.target_increment,
                100.0 * total_added / total.max(f64::MIN_POSITIVE),
                by_element.len()
            ));
        }
        self.mass_scaling = Some(crate::result::MassScalingSummary {
            target_increment: scaling.target_increment,
            elements: by_element.len(),
            added_mass: total_added,
            fraction: total_added / total.max(f64::MIN_POSITIVE),
            sections,
        });
        self.added_mass = added;
        self.added_rot_inertia = added_rot;
        Ok(())
    }

    /// Refuse what hyperelastic elements cannot take yet: small-displacement steps (the
    /// material is a finite-strain law) and thermal strain.
    fn check_hyperelastic(&self) -> Result<()> {
        let continuum = self
            .hexes
            .iter()
            .filter(|h| !h.rigid)
            .map(|h| (h.label, h.material, h.thermal_rate))
            .chain(self.tets.iter().filter(|t| !t.rigid).map(|t| (t.label, t.material, t.thermal_rate)))
            .chain(self.quads.iter().filter(|q| !q.rigid).map(|q| (q.label, q.material, q.thermal_rate)))
            .chain(self.tris.iter().filter(|t| !t.rigid).map(|t| (t.label, t.material, t.thermal_rate)));
        for (label, material, thermal) in continuum {
            let Some(m) = self.materials.get(material).filter(|m| m.hyperelastic.is_some()) else { continue };
            if !self.nonlinear {
                return Err(Error::NotSupported(format!(
                    "hyperelastic material `{}` (element {label}) without nonlinear geometry; hyperelastic laws are finite-strain, set the step's nonlinear_geometry to true",
                    m.name
                )));
            }
            if thermal != 0.0 {
                return Err(Error::NotSupported(format!(
                    "thermal strain in hyperelastic material `{}` (element {label}) in explicit dynamics",
                    m.name
                )));
            }
        }
        Ok(())
    }

    /// Add an element's row-sum lumped masses.
    fn lump(&mut self, nodes: &[usize], mass: &[f64]) {
        for (node, v) in nodes.iter().zip(mass) {
            if let Some(m) = self.mass.get_mut(*node) {
                *m += v;
            }
        }
    }

    pub fn node(&self, label: u32) -> Option<usize> {
        self.labels.binary_search(&label).ok()
    }

    pub fn dofs(&self) -> usize {
        self.layout.dofs()
    }

    /// First global DOF index (`Ux`) of `node`.
    pub fn trans_offset(&self, node: usize) -> usize {
        self.node_offset.get(node).copied().unwrap_or(0)
    }

    /// First rotational DOF index (`Rx`) of `node`, when it carries rotations.
    pub fn rot_offset(&self, node: usize) -> Option<usize> {
        self.has_rotations.get(node).copied().filter(|&r| r).and_then(|_| self.node_offset.get(node).map(|&o| o + 3))
    }

    /// Global DOF index of translation `axis` (0–2) at `node`.
    pub fn trans_dof(&self, node: usize, axis: usize) -> Option<usize> {
        (axis < 3).then(|| self.node_offset.get(node).map(|&o| o + axis)).flatten()
    }

    /// Global DOF index of rotation `axis` (0–2) at `node`, when it carries rotations.
    pub fn rot_dof(&self, node: usize, axis: usize) -> Option<usize> {
        (axis < 3).then(|| self.rot_offset(node).map(|o| o + axis)).flatten()
    }

    /// Initial global 3 × 3 symmetric rotary inertia tensor of `node` (beams + point masses),
    /// when it carries rotational degrees of freedom.
    pub fn node_rotary_inertia(&self, node: usize) -> Option<Mat3> {
        let roff = self.rot_offset(node)?;
        let mut j = self.rotary_inertia.get(node).copied().unwrap_or([[0.0; 3]; 3]);
        for k in 0..3 {
            j[k][k] += self.discrete.mass.get(roff + k).copied().unwrap_or(0.0);
        }
        Some(j)
    }

    /// The lumped mass / conservative rotational inertia per degree of freedom: the elements' and
    /// the point masses'. For rotational DOFs with a 3 × 3 inertia tensor `J`, each axis reports
    /// `1 / (J⁻¹)_{kk}` (exact for diagonal tensors, conservatively bounded for skewed beams).
    pub fn dof_mass(&self) -> Vec<f64> {
        let mut out = vec![0.0; self.dofs()];
        for node in 0..self.labels.len() {
            let off = self.trans_offset(node);
            let mt = self.mass.get(node).copied().unwrap_or(0.0);
            for k in 0..3 {
                if let Some(x) = out.get_mut(off + k) {
                    *x = mt + self.discrete.mass.get(off + k).copied().unwrap_or(0.0);
                }
            }
            if let Some(roff) = self.rot_offset(node)
                && let Some(j0) = self.node_rotary_inertia(node)
            {
                let inv = inverse3(&j0).map(|(m, _)| m);
                for k in 0..3 {
                    let eff = match inv {
                        Some(m) if m[k][k] > 0.0 && m[k][k].is_finite() => 1.0 / m[k][k],
                        _ => j0[k][k],
                    };
                    if let Some(x) = out.get_mut(roff + k) {
                        *x = eff;
                    }
                }
            }
        }
        out
    }

    /// The masses the stable increment of the springs and dashpots is bounded on: [`System::dof_mass`]
    /// except at rotational nodes whose inertia is not diagonal in fixed axes. A node's rotary
    /// inertia turns with its triad under nonlinear geometry, and a skew beam's has products of
    /// inertia: the springs of its three rotations then act on an inertia between the smallest
    /// and the largest eigenvalue of `J`, which no axis-by-axis inverse inertia bounds. Those nodes
    /// take the smallest eigenvalue's lower bound `1 / max row sum |J⁻¹|` on all three axes (which
    /// is `min Jₖₖ` for a diagonal `J`); a node with a diagonal `J` under small displacements, and
    /// every node of a 2D model, keep the scalar `Jₖₖ`.
    pub fn link_mass(&self) -> Vec<f64> {
        let mut out = self.dof_mass();
        if self.planar {
            return out;
        }
        for node in 0..self.labels.len() {
            let (Some(roff), Some(j0)) = (self.rot_offset(node), self.node_rotary_inertia(node)) else { continue };
            let coupled = (0..3).any(|a| (0..3).any(|b| a != b && j0[a][b] != 0.0));
            if !self.nonlinear && !coupled {
                continue;
            }
            let smallest_diagonal = (0..3).map(|k| j0[k][k]).fold(f64::INFINITY, f64::min);
            let floor = inverse3(&j0)
                .map(|(inv, _)| inv.iter().map(|row| row.iter().map(|c| c.abs()).sum::<f64>()).fold(0.0, f64::max))
                .filter(|sum| *sum > 0.0 && sum.is_finite())
                .map_or(smallest_diagonal, |sum| 1.0 / sum);
            for k in 0..3 {
                if let Some(x) = out.get_mut(roff + k) {
                    *x = floor;
                }
            }
        }
        out
    }

    /// Prescribed velocities from the step's boundary conditions: zero for held degrees of
    /// freedom, value / end time for a displacement reached over the step; a displacement that
    /// follows an amplitude is listed in `scaled_prescribed` instead (its slot stays `None`: the
    /// velocity is not a constant, and the symmetry planes below read it as prescribed all the
    /// same).
    fn prescribe(&mut self, model: &Model, resolved: &Resolved, step: &Step, end_time: f64) -> Result<()> {
        let mut normals: std::collections::BTreeMap<usize, Vec<[f64; 3]>> = std::collections::BTreeMap::new();
        let mut rot_planes: std::collections::BTreeMap<usize, Vec<[f64; 3]>> = std::collections::BTreeMap::new();
        let mut scaled_dofs = std::collections::BTreeSet::new();
        for name in &step.boundary_conditions {
            let bc = model.boundary_condition(name).ok_or_else(|| invalid(format!("boundary condition `{name}` is missing")))?;
            let amplitude = self.amplitude_slot(model, model.boundary_condition_amplitude(name));
            if let Target::ReferencePoint(rp) = bc.target() {
                match bc {
                    BoundaryCondition::Temperature { .. } => {
                        return Err(Error::NotSupported(format!("temperature boundary conditions (`{name}`) in explicit dynamics")));
                    }
                    BoundaryCondition::Frictionless { .. } | BoundaryCondition::Cylindrical { .. } => {
                        return Err(Error::NotSupported(format!("support boundary conditions on reference points (`{name}` on `{rp}`)")));
                    }
                    BoundaryCondition::MagneticPotential { .. }
                    | BoundaryCondition::PerfectConductor { .. }
                    | BoundaryCondition::Conductor { .. }
                    | BoundaryCondition::WaveguidePort { .. }
                    | BoundaryCondition::Absorbing { .. }
                    | BoundaryCondition::MatchedLayer { .. } => {
                        return Err(Error::NotSupported(format!(
                            "electromagnetic boundary conditions on reference points (`{name}` on `{rp}`) in explicit dynamics"
                        )));
                    }
                    BoundaryCondition::Fixed { .. } | BoundaryCondition::Displacement { .. } | BoundaryCondition::Symmetry { .. } => {}
                }
                let Some(bi) = self.rigid.body_by_name(rp) else {
                    return Err(Error::NotSupported(format!("boundary conditions on uncoupled reference point `{rp}` (`{name}`)")));
                };
                if let BoundaryCondition::Symmetry { plane, .. } = bc
                    && let Some(normal) = plane.inclined()
                {
                    if self.planar && normal[2] != 0.0 {
                        return Err(invalid(format!(
                            "boundary condition `{name}`: a symmetry plane in a 2D plane model must be perpendicular to the XY plane"
                        )));
                    }
                    let body = self.rigid.bodies.get_mut(bi).ok_or_else(|| Error::Internal(format!("rigid body index {bi}")))?;
                    body.sym_trans.push(normal);
                    if let Some([t1, t2]) = plane.in_plane() {
                        body.sym_rot.push(t1);
                        body.sym_rot.push(t2);
                    }
                    continue;
                }
                if self.planar
                    && let BoundaryCondition::Displacement { values, .. } = bc
                {
                    if values[2].is_some_and(|v| v != 0.0) {
                        return Err(invalid(format!("boundary condition `{name}`: a 2D plane model has no out-of-plane translation Z")));
                    }
                    if values[3].is_some_and(|v| v != 0.0) || values[4].is_some_and(|v| v != 0.0) {
                        return Err(invalid(format!("boundary condition `{name}`: a 2D plane model has no out-of-plane rotations Rx, Ry")));
                    }
                }
                let body = self.rigid.bodies.get_mut(bi).ok_or_else(|| Error::Internal(format!("rigid body index {bi}")))?;
                for dof in 1u8..=6 {
                    let local = (dof - 1) as usize;
                    if self.planar && matches!(local, 2..=4) {
                        continue;
                    }
                    let Some(value) = bc.value(dof) else { continue };
                    let has_scaled = body.scaled_prescribed.iter().any(|&(d, _, _)| d == local);
                    if has_scaled || (amplitude.is_some() && body.prescribed[local].is_some()) {
                        return Err(invalid(format!(
                            "reference point `{rp}` direction {dof} is prescribed by boundary condition `{name}` and another, one of them following an amplitude"
                        )));
                    }
                    if let Some(k) = amplitude {
                        body.scaled_prescribed.push((local, k, value));
                        continue;
                    }
                    let velocity = value / end_time;
                    if !velocity.is_finite() {
                        return Err(invalid(format!("boundary condition `{name}`: the velocity {value} / {end_time} is not finite")));
                    }
                    match body.prescribed[local] {
                        Some(old) if old != velocity => {
                            return Err(invalid(format!(
                                "reference point `{rp}` direction {dof} moves at both {old} and {velocity} (boundary condition `{name}` and another)"
                            )));
                        }
                        _ => body.prescribed[local] = Some(velocity),
                    }
                }
                continue;
            }
            if bc.is_thermal() {
                return Err(Error::NotSupported(format!("temperature boundary conditions (`{name}`) in explicit dynamics")));
            }
            if let BoundaryCondition::Symmetry { plane, .. } = bc
                && let Some(normal) = plane.inclined()
            {
                if self.planar && normal[2] != 0.0 {
                    return Err(invalid(format!(
                        "boundary condition `{name}`: a symmetry plane in a 2D plane model must be perpendicular to the XY plane"
                    )));
                }
                let in_plane = plane.in_plane();
                for node in resolved.target_nodes(bc.target()).iter().filter_map(|l| self.node(*l)) {
                    if let Some((bi, _)) = self.rigid.slave_body(node)
                        && let Some(body) = self.rigid.bodies.get(bi)
                    {
                        let label = self.labels.get(node).copied().unwrap_or(0);
                        return Err(Error::NotSupported(format!(
                            "boundary condition `{name}` acts on node {label}, which is kinematically coupled by `{}`; constrain reference point `{}` instead",
                            body.coupling_name, body.name
                        )));
                    }
                    normals.entry(node).or_default().push(normal);
                    if self.rot_offset(node).is_some()
                        && let Some([t1, t2]) = in_plane
                    {
                        let entry = rot_planes.entry(node).or_default();
                        entry.push(t1);
                        entry.push(t2);
                    }
                }
                continue;
            }
            if self.planar
                && let BoundaryCondition::Displacement { values, .. } = bc
            {
                if values[2].is_some_and(|v| v != 0.0) {
                    return Err(invalid(format!("boundary condition `{name}`: a 2D plane model has no out-of-plane translation Z")));
                }
                if values[3].is_some_and(|v| v != 0.0) || values[4].is_some_and(|v| v != 0.0) {
                    return Err(invalid(format!("boundary condition `{name}`: a 2D plane model has no out-of-plane rotations Rx, Ry")));
                }
            }
            // A frictionless or cylindrical support holds each node along directions of its own,
            // as an inclined symmetry plane holds its normal; only at zero here.
            if bc.holds_directions() {
                let held = bc.held_directions(model, resolved).map_err(|e| invalid(format!("boundary condition `{name}`: {e}")))?;
                if held.held.iter().any(|h| h.value != 0.0) {
                    return Err(Error::NotSupported(format!(
                        "a cylindrical support holding a component at a non-zero value (`{name}`) in explicit dynamics; hold it at zero, or prescribe the motion through a reference point"
                    )));
                }
                if let Some(first) = held.on_axis.first() {
                    self.warnings.push(format!(
                        "boundary condition `{name}`: {} node(s) lie on the cylindrical support's axis (node {first} first), where the radial and tangential directions are undefined; only their axial component is held",
                        held.on_axis.len()
                    ));
                }
                for h in &held.held {
                    if let Some(node) = self.node(h.node) {
                        if let Some((bi, _)) = self.rigid.slave_body(node)
                            && let Some(body) = self.rigid.bodies.get(bi)
                        {
                            return Err(Error::NotSupported(format!(
                                "boundary condition `{name}` acts on node {}, which is kinematically coupled by `{}`; constrain reference point `{}` instead",
                                h.node, body.coupling_name, body.name
                            )));
                        }
                        normals.entry(node).or_default().push(h.direction);
                    }
                }
                continue;
            }
            for &label in resolved.target_nodes(bc.target()) {
                let Some(node) = self.node(label) else { continue };
                let slave_info = self.rigid.slave_body(node);
                for kind in self.layout.kinds(node).iter() {
                    if self.planar && matches!(kind, DofKind::Uz | DofKind::Rx | DofKind::Ry) {
                        continue;
                    }
                    let Some((dof, value)) = kind.number().and_then(|dof| Some((dof, bc.value(dof)?))) else { continue };
                    if let Some((bi, rot_coupled)) = slave_info
                        && (dof <= 3 || rot_coupled)
                        && let Some(body) = self.rigid.bodies.get(bi)
                    {
                        return Err(Error::NotSupported(format!(
                            "boundary condition `{name}` acts on node {label}, which is kinematically coupled by `{}`; constrain reference point `{}` instead",
                            body.coupling_name, body.name
                        )));
                    }
                    let index = self.layout.dof(node, kind).ok_or_else(|| Error::Internal("dof index".into()))?;
                    let slot = self.prescribed.get_mut(index).ok_or_else(|| Error::Internal("dof index".into()))?;
                    // A degree of freedom following an amplitude is prescribed by that condition alone.
                    if scaled_dofs.contains(&index) || (amplitude.is_some() && slot.is_some()) {
                        return Err(invalid(format!(
                            "node {label} direction {dof} is prescribed by boundary condition `{name}` and another, one of them following an amplitude"
                        )));
                    }
                    if let Some(k) = amplitude {
                        scaled_dofs.insert(index);
                        self.scaled_prescribed.push((index, k, value));
                        continue;
                    }
                    let velocity = value / end_time;
                    if !velocity.is_finite() {
                        return Err(invalid(format!("boundary condition `{name}`: the velocity {value} / {end_time} is not finite")));
                    }
                    match *slot {
                        Some(old) if old != velocity => {
                            return Err(invalid(format!(
                                "node {label} direction {dof} moves at both {old} and {velocity} (boundary condition `{name}` and another)"
                            )));
                        }
                        _ => *slot = Some(velocity),
                    }
                }
            }
        }
        if self.planar {
            for node in 0..self.labels.len() {
                if !self.rigid.is_slave_trans(node)
                    && let Some(slot) = self.trans_dof(node, 2).and_then(|d| self.prescribed.get_mut(d))
                {
                    *slot = Some(0.0);
                }
                if !self.rigid.is_slave_rot(node) {
                    for axis in [0, 1] {
                        if let Some(slot) = self.rot_dof(node, axis).and_then(|d| self.prescribed.get_mut(d)) {
                            *slot = Some(0.0);
                        }
                    }
                }
            }
        }
        // Axisymmetric: a node on the symmetry axis r = 0 cannot move radially (u_r = 0).
        if self.axisymmetric {
            for (node, p) in self.xyz.iter().enumerate() {
                if p[0] != 0.0 {
                    continue;
                }
                let label = self.labels.get(node).copied().unwrap_or(0);
                let index = self.trans_offset(node);
                if let Some(Some(v)) = self.prescribed.get(index)
                    && *v != 0.0
                {
                    return Err(invalid(format!("node {label} lies on the symmetry axis r = 0, where the radial displacement is zero")));
                }
                if self.scaled_prescribed.iter().any(|&(d, _, v)| d == index && v != 0.0) {
                    return Err(invalid(format!("node {label} lies on the symmetry axis r = 0, where the radial displacement is zero")));
                }
                self.scaled_prescribed.retain(|&(d, _, _)| d != index);
                if let Some(slot) = self.prescribed.get_mut(index) {
                    *slot = Some(0.0);
                }
            }
        }
        for (k, (name, a)) in self.amplitudes.iter().enumerate() {
            let start = a.value(0.0);
            let used =
                self.scaled_prescribed.iter().any(|p| p.1 == k) || self.rigid.bodies.iter().any(|b| b.scaled_prescribed.iter().any(|p| p.1 == k));
            if start != 0.0 && used {
                self.warnings.push(format!(
                    "amplitude `{name}` is {start} at the start of the step, which starts undeformed: the displacements that follow it move by their value times a(t) − a(0)"
                ));
            }
        }
        // Each node's planes: orthonormal free parts, or rows the prescribed velocities satisfy.
        // A degree of freedom that follows an amplitude is held like a prescribed one, but its
        // velocity is U times that amplitude's rate: a row it fills must be satisfied by each
        // amplitude's share alone (and by the constant velocities), for the rates are free to differ.
        let normal_entries: Vec<_> = normals
            .into_iter()
            .map(|(node, rows)| {
                let off = self.trans_offset(node);
                (node, [off, off + 1, off + 2], rows)
            })
            .collect();
        let rot_entries: Vec<_> =
            rot_planes.into_iter().filter_map(|(node, rows)| self.rot_offset(node).map(|roff| (node, [roff, roff + 1, roff + 2], rows))).collect();
        let mut add_planes = |node: usize, dofs: [usize; 3], rows: Vec<[f64; 3]>, rotational: bool| -> Result<()> {
            let p = dofs.map(|d| self.prescribed.get(d).copied().flatten());
            let scaled = dofs.map(|d| self.scaled_prescribed.iter().find(|s| s.0 == d).map(|s| (s.1, s.2)));
            let held = [0, 1, 2].map(|k| p[k].is_some() || scaled[k].is_some());
            let mut done: Vec<SymmetryRow> = Vec::new();
            for n in rows {
                let mut c = n;
                for r in &done {
                    let f: f64 = (0..3).map(|k| r.q[k] * if held[k] { 0.0 } else { c[k] }).sum();
                    for k in 0..3 {
                        c[k] -= f * r.c[k];
                    }
                }
                let q = [0, 1, 2].map(|k| if held[k] { 0.0 } else { c[k] });
                let length = q.iter().map(|x| x * x).sum::<f64>().sqrt();
                if length > REPEATED {
                    done.push(SymmetryRow { dofs, q: q.map(|x| x / length), c: c.map(|x| x / length) });
                    continue;
                }
                // Nothing free is left: the prescribed velocities must satisfy the row.
                let along: f64 = (0..3).map(|k| c[k] * p[k].unwrap_or(0.0)).sum();
                let size: f64 = (0..3).map(|k| (n[k] * p[k].unwrap_or(0.0)).abs()).sum();
                let label = self.labels.get(node).copied().unwrap_or_default();
                if along.abs() > ROUND_OFF * size {
                    return Err(invalid(format!("node {label} moves off a symmetry plane (normal {n:?}) by its prescribed velocities")));
                }
                // The same for the displacements that follow each amplitude, one amplitude at a time.
                for (a, (name, _)) in self.amplitudes.iter().enumerate() {
                    let share = |k: usize| scaled[k].filter(|s| s.0 == a).map_or(0.0, |s| s.1);
                    let along: f64 = (0..3).map(|k| c[k] * share(k)).sum();
                    let size: f64 = (0..3).map(|k| (n[k] * share(k)).abs()).sum();
                    if along.abs() > ROUND_OFF * size {
                        return Err(invalid(format!(
                            "node {label} moves off a symmetry plane (normal {n:?}) by its displacements that follow amplitude `{name}`"
                        )));
                    }
                }
            }
            if rotational {
                if !done.is_empty() {
                    self.rot_planes.push(RotSymmetry { node, roff: dofs[0], rows: done.into_iter().map(|r| r.c).collect(), held });
                }
            } else {
                self.planes.extend(done);
            }
            Ok(())
        };
        for (node, dofs, rows) in normal_entries {
            add_planes(node, dofs, rows, false)?;
        }
        for (node, dofs, rows) in rot_entries {
            add_planes(node, dofs, rows, true)?;
        }
        Ok(())
    }

    /// The thermal strain rates of the step's temperature loads: each element's mean nodal
    /// temperature change from its material's reference (nodes no load reaches stay at it) is
    /// reached linearly over the step, like a prescribed displacement, so the thermal strain
    /// α ΔT grows at the rate α ΔT / end time (no thermal shock at the start).
    fn temperatures(&mut self, model: &Model, resolved: &Resolved, step: &Step, end_time: f64) -> Result<()> {
        let xyz = |label| self.node(label).and_then(|n| self.xyz.get(n).copied());
        let Some(by_label) = fieldcraft_model::step_temperatures(model, resolved, step, xyz)? else { return Ok(()) };
        let mut field: Vec<Option<f64>> = vec![None; self.labels.len()];
        for (label, value) in by_label {
            if let Some(slot) = self.node(label).and_then(|n| field.get_mut(n)) {
                *slot = Some(value);
            }
        }
        if !self.rods.is_empty() {
            self.warnings
                .push("trusses take no thermal strain in explicit dynamics yet; the temperature loads strain the solid elements only".into());
        }
        if !self.beams.is_empty() {
            self.warnings.push("beams take no thermal strain in explicit dynamics yet; the temperature loads strain the solid elements only".into());
        }
        if !self.shells.is_empty() {
            self.warnings.push("shells take no thermal strain in explicit dynamics yet; the temperature loads strain the solid elements only".into());
        }
        let materials = &self.materials;
        let rate = |nodes: &[usize], material: usize| -> f64 {
            let Some((alpha, reference)) = materials.get(material).and_then(|m| m.expansion) else { return 0.0 };
            let dt: f64 = nodes.iter().map(|n| field.get(*n).copied().flatten().map_or(0.0, |t| t - reference)).sum::<f64>() / nodes.len() as f64;
            alpha * dt / end_time
        };
        let mut rigid_thermal_skipped = false;
        for h in &mut self.hexes {
            let r = rate(&h.nodes, h.material);
            if h.rigid {
                rigid_thermal_skipped |= r != 0.0;
            } else {
                h.thermal_rate = r;
            }
        }
        for t in &mut self.tets {
            let r = rate(&t.nodes, t.material);
            if t.rigid {
                rigid_thermal_skipped |= r != 0.0;
            } else {
                t.thermal_rate = r;
            }
        }
        for q in &mut self.quads {
            let r = rate(&q.nodes, q.material);
            if q.rigid {
                rigid_thermal_skipped |= r != 0.0;
            } else {
                q.thermal_rate = r;
            }
        }
        for t in &mut self.tris {
            let r = rate(&t.nodes, t.material);
            if t.rigid {
                rigid_thermal_skipped |= r != 0.0;
            } else {
                t.thermal_rate = r;
            }
        }
        if rigid_thermal_skipped {
            self.warnings.push("wholly rigid elements take no thermal strain in explicit dynamics".into());
        }
        if self
            .hexes
            .iter()
            .map(|h| h.thermal_rate)
            .chain(self.tets.iter().map(|t| t.thermal_rate))
            .chain(self.quads.iter().map(|q| q.thermal_rate))
            .chain(self.tris.iter().map(|t| t.thermal_rate))
            .any(|r| !r.is_finite())
        {
            return Err(invalid("the thermal strain rate is not finite"));
        }
        Ok(())
    }

    /// The load vectors: forces and tractions as the model distributes them, consistent
    /// pressure loads, gravity and body forces with the lumped (row-sum) weights; constant, or
    /// one per amplitude for the loads that follow one.
    fn load(&mut self, model: &Model, resolved: &Resolved, step: &Step) -> Result<()> {
        let mut constant = std::mem::take(&mut self.external);
        for name in &step.loads {
            let load = model.load(name).ok_or_else(|| invalid(format!("load `{name}` is missing")))?;
            let amplitude = self.amplitude_slot(model, model.load_amplitude(name));
            let mut f = match amplitude {
                Some(_) => vec![0.0; constant.len()],
                None => std::mem::take(&mut constant),
            };
            let off_mesh = |l: u32| invalid(format!("load `{name}`: node {l} belongs to no element"));
            match load {
                Load::Force { target: Target::ReferencePoint(rp), .. } | Load::Moment { target: Target::ReferencePoint(rp), .. } => {
                    let Some(bi) = self.rigid.body_by_name(rp) else {
                        return Err(Error::NotSupported(format!("loads on uncoupled reference point `{rp}` (`{name}`)")));
                    };
                    let rotation = matches!(load, Load::Moment { .. });
                    let mut add6 = [0.0; 6];
                    for (_, v) in resolved.nodal_loads.get(name).map(Vec::as_slice).unwrap_or_default() {
                        if rotation {
                            if self.planar && (v[0] != 0.0 || v[1] != 0.0) {
                                return Err(invalid(format!(
                                    "load `{name}`: reference point `{rp}` of a 2D model takes forces in the XY plane and moments about Z"
                                )));
                            }
                            for k in 0..3 {
                                add6[3 + k] += v[k];
                            }
                        } else {
                            if self.planar && v[2] != 0.0 {
                                return Err(invalid(format!(
                                    "load `{name}`: reference point `{rp}` of a 2D model takes forces in the XY plane and moments about Z"
                                )));
                            }
                            for k in 0..3 {
                                add6[k] += v[k];
                            }
                        }
                    }
                    let body = self.rigid.bodies.get_mut(bi).ok_or_else(|| Error::Internal(format!("rigid body index {bi}")))?;
                    match amplitude {
                        Some(k) => match body.rp_scaled_external.iter_mut().find(|(i, _)| *i == k) {
                            Some((_, g)) => {
                                for j in 0..6 {
                                    g[j] += add6[j];
                                }
                            }
                            None => body.rp_scaled_external.push((k, add6)),
                        },
                        None => {
                            for j in 0..6 {
                                body.rp_external[j] += add6[j];
                            }
                        }
                    }
                }
                Load::SurfaceFlux { .. }
                | Load::Convection { .. }
                | Load::Radiation { .. }
                | Load::HeatSource { .. }
                | Load::CurrentDensity { .. } => {
                    return Err(Error::NotSupported(format!("{} loads (`{name}`) in explicit dynamics", load.kind())));
                }
                Load::PipePressure { .. } => {
                    return Err(Error::NotSupported(format!("pipe pressures (`{name}`) in explicit dynamics")));
                }
                Load::Dipole { .. } | Load::PlaneWave { .. } => {
                    return Err(invalid(format!("load `{name}` is an electromagnetic source; it drives driven steps only")));
                }
                // Thermal strains, set by `temperatures`.
                Load::Temperature { .. } | Load::TemperatureField { .. } => {}
                Load::Force { .. }
                | Load::Moment { .. }
                | Load::Traction { .. }
                | Load::HydrostaticPressure { .. }
                | Load::BearingLoad { .. }
                | Load::RemoteLoad { .. } => {
                    let rotation = matches!(load, Load::Moment { .. });
                    for (label, v) in resolved.nodal_loads.get(name).map(Vec::as_slice).unwrap_or_default() {
                        let node = self.node(*label).ok_or_else(|| off_mesh(*label))?;
                        if rotation {
                            let off = self.rot_offset(node).ok_or_else(|| {
                                Error::NotSupported(format!("moments (`{name}`): node {label} has no rotational degrees of freedom"))
                            })?;
                            if self.planar && (v[0] != 0.0 || v[1] != 0.0) {
                                return Err(invalid(format!(
                                    "load `{name}`: node {label} of a 2D model takes forces in the XY plane and moments about Z"
                                )));
                            }
                            add_at(&mut f, off, v);
                        } else {
                            add_at(&mut f, self.trans_offset(node), v);
                        }
                    }
                }
                Load::Pressure { set, magnitude } if self.planar => {
                    if resolved.sets.get(set).is_some_and(|s| !s.faces.is_empty()) {
                        return Err(invalid(format!(
                            "load `{name}`: a 2D model's pressures act on element edges, and set `{set}` has element faces"
                        )));
                    }
                    for g in resolved.planar_edges(set) {
                        let extent = resolved
                            .planar
                            .get(&g.element)
                            .copied()
                            .ok_or_else(|| Error::Internal(format!("planar extent for element {}", g.element)))?;
                        let labels =
                            model.edge_nodes(g).ok_or_else(|| invalid(format!("load `{name}`: element {} edge {} is missing", g.element, g.edge)))?;
                        let idx: Vec<usize> = labels.iter().map(|l| self.node(*l).ok_or_else(|| off_mesh(*l))).collect::<Result<_>>()?;
                        let xyz: Vec<[f64; 3]> = idx.iter().filter_map(|i| self.xyz.get(*i).copied()).collect();
                        let forces = edge_pressure(&xyz, extent, *magnitude)
                            .map_err(|err| Error::element(g.element, fieldcraft_fem::Error::Invalid(err.to_string())))?;
                        for (i, v) in idx.iter().zip(forces) {
                            add_at(&mut f, self.trans_offset(*i), &v);
                        }
                    }
                }
                Load::Pressure { set, magnitude } => {
                    for fc in resolved.sets.get(set).map(|s| s.faces.as_slice()).unwrap_or_default() {
                        let labels = model
                            .face_nodes(*fc)
                            .ok_or_else(|| invalid(format!("load `{name}`: element {} face {} is missing", fc.element, fc.face)))?;
                        let idx: Vec<usize> = labels.iter().map(|l| self.node(*l).ok_or_else(|| off_mesh(*l))).collect::<Result<_>>()?;
                        let xyz: Vec<[f64; 3]> = idx.iter().filter_map(|i| self.xyz.get(*i).copied()).collect();
                        let forces = face::pressure(&xyz, *magnitude).map_err(|e| Error::element(fc.element, e))?;
                        for (i, v) in idx.iter().zip(forces) {
                            add_at(&mut f, self.trans_offset(*i), &v);
                        }
                    }
                }
                Load::Gravity { acceleration, set } => {
                    let chosen: Option<&[u32]> = set.as_ref().map(|s| resolved.sets.get(s).map(|r| r.elements.as_slice()).unwrap_or_default());
                    self.each_element(chosen, |nodes, weights, rho| {
                        for (node, w) in nodes.iter().zip(weights) {
                            add_at(&mut f, self.trans_offset(*node), &acceleration.map(|a| rho * w * a));
                        }
                    });
                    // The mass of an offset shell lies on its mid-surface, off the nodes: its weight has a moment about them.
                    self.each_offset_shell(chosen, |nodes, weights, rho, arm| {
                        for (node, w) in nodes.iter().zip(weights) {
                            if let Some(off) = self.rot_offset(*node) {
                                add_at(&mut f, off, &cross(arm, acceleration.map(|a| rho * w * a)));
                            }
                        }
                    });
                    // Point masses take gravity on the whole model (translational mass only).
                    if set.is_none() {
                        for node in 0..self.labels.len() {
                            let off = self.trans_offset(node);
                            for (k, a) in acceleration.iter().enumerate() {
                                if let (Some(x), Some(m)) = (f.get_mut(off + k), self.discrete.mass.get(off + k)) {
                                    *x += m * a;
                                }
                            }
                        }
                        for body in &mut self.rigid.bodies {
                            if body.rp_point_mass > 0.0 {
                                let g6 = [
                                    body.rp_point_mass * acceleration[0],
                                    body.rp_point_mass * acceleration[1],
                                    body.rp_point_mass * acceleration[2],
                                    0.0,
                                    0.0,
                                    0.0,
                                ];
                                match amplitude {
                                    Some(k) => match body.rp_scaled_external.iter_mut().find(|(i, _)| *i == k) {
                                        Some((_, slot)) => {
                                            for j in 0..6 {
                                                slot[j] += g6[j];
                                            }
                                        }
                                        None => body.rp_scaled_external.push((k, g6)),
                                    },
                                    None => {
                                        for j in 0..6 {
                                            body.rp_external[j] += g6[j];
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                Load::BodyForce { set, vector } => {
                    let chosen = resolved.sets.get(set).map(|r| r.elements.as_slice()).unwrap_or_default();
                    self.each_element(Some(chosen), |nodes, weights, _| {
                        for (node, w) in nodes.iter().zip(weights) {
                            add_at(&mut f, self.trans_offset(*node), &vector.map(|b| w * b));
                        }
                    });
                    // An offset shell's body force acts on its mid-surface: it has a moment about the nodes.
                    self.each_offset_shell(Some(chosen), |nodes, weights, _, arm| {
                        for (node, w) in nodes.iter().zip(weights) {
                            if let Some(off) = self.rot_offset(*node) {
                                add_at(&mut f, off, &cross(arm, vector.map(|b| w * b)));
                            }
                        }
                    });
                }
                Load::Centrifugal { angular_velocity, point, axis, set } => {
                    let chosen: Option<&[u32]> = set.as_ref().map(|s| resolved.sets.get(s).map(|r| r.elements.as_slice()).unwrap_or_default());
                    let xyz = &self.xyz;
                    self.each_element(chosen, |nodes, weights, rho| {
                        for (node, w) in nodes.iter().zip(weights) {
                            let x = xyz.get(*node).copied().unwrap_or_default();
                            let a = fieldcraft_model::centrifugal_acceleration(*angular_velocity, *point, *axis, x);
                            add_at(&mut f, self.trans_offset(*node), &a.map(|c| rho * w * c));
                        }
                    });
                    // An offset shell's mass is on its mid-surface, `arm` from the nodes: it is accelerated there, and the
                    // difference with the nodal acceleration is a force and a moment about the nodes.
                    self.each_offset_shell(chosen, |nodes, weights, rho, arm| {
                        for (node, w) in nodes.iter().zip(weights) {
                            let x = xyz.get(*node).copied().unwrap_or_default();
                            let at = [x[0] + arm[0], x[1] + arm[1], x[2] + arm[2]];
                            let a0 = fieldcraft_model::centrifugal_acceleration(*angular_velocity, *point, *axis, x);
                            let a1 = fieldcraft_model::centrifugal_acceleration(*angular_velocity, *point, *axis, at);
                            add_at(&mut f, self.trans_offset(*node), &[0, 1, 2].map(|k| rho * w * (a1[k] - a0[k])));
                            if let Some(off) = self.rot_offset(*node) {
                                add_at(&mut f, off, &cross(arm, a1.map(|c| rho * w * c)));
                            }
                        }
                    });
                }
            }
            match amplitude {
                Some(k) => match self.scaled_external.iter_mut().find(|(i, _)| *i == k) {
                    Some((_, g)) => g.iter_mut().zip(&f).for_each(|(g, x)| *g += x),
                    None => self.scaled_external.push((k, f)),
                },
                None => constant = f,
            }
        }
        self.external = constant;
        Ok(())
    }

    /// The index in `amplitudes` of amplitude `name`, added when first met; `None` for no name
    /// (or one the model lacks, which the model check refuses).
    fn amplitude_slot(&mut self, model: &Model, name: Option<&str>) -> Option<usize> {
        let name = name?;
        if let Some(i) = self.amplitudes.iter().position(|(n, _)| n == name) {
            return Some(i);
        }
        let a = model.amplitude(name)?.clone();
        self.amplitudes.push((name.to_string(), a));
        Some(self.amplitudes.len() - 1)
    }

    /// The external force at time `t` into `out` (as long as the degrees of freedom): the
    /// constant loads plus a(t) times the loads following each amplitude, one pass per amplitude.
    pub fn applied_force(&self, t: f64, out: &mut [f64]) {
        for (o, e) in out.iter_mut().zip(&self.external) {
            *o = *e;
        }
        for (k, g) in &self.scaled_external {
            let a = self.amplitudes.get(*k).map_or(0.0, |(_, a)| a.value(t));
            for (o, x) in out.iter_mut().zip(g) {
                *o += a * x;
            }
        }
    }

    /// Each amplitude's mean rate over [t, t + dt], (a(t + dt) − a(t)) / dt, into `rates`; at the
    /// end of the step (dt = 0) over the increment before it, [t − before, t].
    pub fn amplitude_rates(&self, t: f64, dt: f64, before: f64, rates: &mut Vec<f64>) {
        rates.clear();
        // The increment's own length, which the displacement update multiplies back.
        let (t0, t1, length) = if dt > 0.0 { (t, t + dt, dt) } else { (t - before, t, before) };
        for (_, a) in &self.amplitudes {
            rates.push(if length > 0.0 { (a.value(t1) - a.value(t0)) / length } else { 0.0 });
        }
    }

    /// Visit the elements (all, or those listed): their nodes, nodal volumes and density.
    fn each_element(&self, only: Option<&[u32]>, mut visit: impl FnMut(&[usize], &[f64], f64)) {
        let wanted = |label: u32| only.is_none_or(|l| l.binary_search(&label).is_ok());
        let density = |m: usize| self.materials.get(m).map_or(0.0, |m| m.density);
        for h in self.hexes.iter().filter(|h| wanted(h.label)) {
            visit(&h.nodes, &h.kinematics.nodal_volume, density(h.material));
        }
        for t in self.tets.iter().filter(|t| wanted(t.label)) {
            visit(&t.nodes, &t.kinematics.nodal_volume, density(t.material));
        }
        for q in self.quads.iter().filter(|q| wanted(q.label)) {
            visit(&q.nodes, &q.kinematics.nodal_volume, density(q.material));
        }
        for t in self.tris.iter().filter(|t| wanted(t.label)) {
            visit(&t.nodes, &t.kinematics.nodal_volume, density(t.material));
        }
        for r in self.rods.iter().filter(|r| wanted(r.label)) {
            visit(&r.nodes, &r.nodal_volume, density(r.material));
        }
        for b in self.beams.iter().filter(|b| wanted(b.label)) {
            let vol = 0.5 * b.beam.section().properties.area * b.length;
            visit(&b.nodes, &[vol, vol], density(b.material));
        }
        for s in self.shells.iter().filter(|s| wanted(s.label)) {
            visit(&s.nodes[..s.node_count], &s.nodal_volume[..s.node_count], density(s.material));
        }
    }

    /// Visit the shells (all, or those listed) whose section's mid-surface is off their nodes: their nodes, nodal
    /// volumes, density and the arm from each node to the mid-surface (the eccentricity along the element normal).
    fn each_offset_shell(&self, only: Option<&[u32]>, mut visit: impl FnMut(&[usize], &[f64], f64, [f64; 3])) {
        for s in self.shells.iter().filter(|s| only.is_none_or(|l| l.binary_search(&s.label).is_ok())) {
            let eccentricity = s.shell.shell().section().eccentricity;
            if eccentricity == 0.0 {
                continue;
            }
            let [_, _, normal] = s.shell.shell().axes();
            let density = self.materials.get(s.material).map_or(0.0, |m| m.density);
            visit(&s.nodes[..s.node_count], &s.nodal_volume[..s.node_count], density, normal.map(|c| eccentricity * c));
        }
    }

    /// The analysed nodes of a resolved set.
    fn nodes_of(&self, resolved: &Resolved, set: &str) -> Vec<usize> {
        resolved.sets.get(set).map(|s| s.nodes.as_slice()).unwrap_or_default().iter().filter_map(|l| self.node(*l)).collect()
    }

    /// Initial velocities, rigid walls and history nodes of the step.
    fn conditions(&mut self, resolved: &Resolved, settings: &ExplicitDynamic) -> Result<()> {
        let labels = &self.labels;
        let lookup = |l: u32| labels.binary_search(&l).ok();
        self.rigid.check_initial_velocities(resolved, settings, lookup)?;
        self.rigid.check_rigid_walls(resolved, settings, lookup)?;
        for iv in &settings.initial_velocities {
            if self.planar && iv.velocity[2] != 0.0 {
                return Err(invalid(format!("initial velocity on set `{}` has a Z component in a 2D plane model", iv.set)));
            }
            for node in self.nodes_of(resolved, &iv.set) {
                if self.axisymmetric && self.xyz.get(node).is_some_and(|p| p[0] == 0.0) && iv.velocity[0] != 0.0 {
                    let label = self.labels.get(node).copied().unwrap_or(0);
                    return Err(invalid(format!("initial velocity on node {label} has a non-zero radial component on the symmetry axis r = 0")));
                }
                for (k, c) in iv.velocity.iter().enumerate() {
                    if let Some(v) =
                        DofKind::translation(k).and_then(|kind| self.layout.dof(node, kind)).and_then(|d| self.initial_velocity.get_mut(d))
                    {
                        *v = *c;
                    }
                }
            }
        }
        // A prescribed velocity holds from the start, and so do the symmetry planes.
        for (v, p) in self.initial_velocity.iter_mut().zip(&self.prescribed) {
            if let Some(p) = p {
                *v = *p;
            }
        }
        // A displacement that follows an amplitude starts at rest.
        for &(dof, _, _) in &self.scaled_prescribed {
            if let Some(v) = self.initial_velocity.get_mut(dof) {
                *v = 0.0;
            }
        }
        for row in &self.planes {
            row.project(&mut self.initial_velocity);
        }
        // The model's extent (relative, so the test reads the same in any unit of length).
        let size = self.xyz.iter().flatten().fold(0.0f64, |m, c| m.max(c.abs()));
        for w in &settings.rigid_walls {
            if self.planar && w.normal[2] != 0.0 {
                return Err(invalid(format!("rigid wall on set `{}` has a Z normal component in a 2D plane model", w.set)));
            }
            let len = w.normal.iter().map(|c| c * c).sum::<f64>().sqrt();
            let normal = w.normal.map(|c| c / len);
            let nodes = self.nodes_of(resolved, &w.set);
            for &i in &nodes {
                let x = self.xyz.get(i).copied().unwrap_or_default();
                let gap: f64 = (0..3).map(|k| (x[k] - w.point[k]) * normal[k]).sum();
                if gap < -ROUND_OFF * size {
                    let label = self.labels.get(i).copied().unwrap_or(0);
                    return Err(invalid(format!("node {label} of set `{}` starts behind its rigid wall (gap {gap:e})", w.set)));
                }
            }
            self.walls.push(Wall { point: w.point, normal, nodes, friction: w.friction });
        }
        if let Some(set) = &settings.history_nodes {
            let nodes = self.nodes_of(resolved, set);
            if nodes.len() > MAX_HISTORY_NODES {
                return Err(Error::Limit(format!("set `{set}` has {} nodes; histories are recorded for at most {MAX_HISTORY_NODES}", nodes.len())));
            }
            self.history_nodes = nodes;
        }
        Ok(())
    }
}
