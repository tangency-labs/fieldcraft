//! Element internal forces, the material update and critical time increments.
//!
//! **Kinematics.** With nonlinear geometry the elements are updated Lagrangian (T. Belytschko,
//! W. K. Liu, B. Moran, K. Elkhodary, *Nonlinear Finite Elements for Continua and Structures*,
//! 2nd ed., Wiley 2014, ch. 4 and 6): the strain and spin increments of an increment come from
//! the displacement increment Δu and the gradients of the **midpoint** configuration
//! x_{n−½} = X + u_n − ½Δu, ΔG = (1/V) Σ_I Δu_I ⊗ b_I(x_{n−½}), which makes the update
//! incrementally objective (T. J. R. Hughes, J. Winget, IJNME 15(12):1862–1867, 1980); the nodal
//! forces of the Cauchy stress use the gradients of the current configuration,
//! f_iI = σ_ij b_jI(x_n). Without it, both are the gradients of the undeformed mesh and the
//! update is small-strain elasticity (and plasticity).
//!
//! **Stress update** in rate form: the material state (stress, back stress, the accumulated
//! strain and the stiffness-form hourglass forces) is rotated with the increment's rotation —
//! the Cayley transform of the spin increment (Jaumann rate, Hughes & Winget 1980) or the
//! increment of the polar rotation (Green–Naghdi rate, D. P. Flanagan, L. M. Taylor, CMAME
//! 62(3):305–320, 1987), see [`fieldcraft_fem::rotation`] — then the constitutive increment is
//! added: hypoelastic, or J2 radial return with Johnson–Cook damage
//! ([`fieldcraft_fem::plasticity`]). Orthotropic elasticity is updated in the polar frame (its
//! axes turn with the material) whichever rate the step names.
//!
//! **One-point hexahedron** (D. P. Flanagan, T. Belytschko, IJNME 17(5):679–706, 1981): the
//! hourglass modes are resisted through the shape vectors γ_α of the current configuration:
//! with the hourglass rates q̇_iα = Σ_I v_iI γ_αI, the generalized forces are Q_iα = C q̇_iα
//! (viscous) or accumulate as Q_iα += k Σ_I Δu_iI γ_αI (stiffness, rotated with the element),
//! and give the nodal forces f_iI = Σ_α Q_iα γ_αI. Because the γ_α are orthogonal to linear
//! fields, these forces do no work in a constant strain state. The coefficients are scaled from
//! the dimensionless hourglass coefficient κ with the element's current size
//! h = V / √(2 λ_max(Σ b bᵀ)) (the edge, for a cube), density ρ and wave speed c:
//! C = κ ρ c h² / 16 damps a cube's hourglass modes at a fraction κ of critical at the frequency
//! 2c/h, and k = κ ρ c² h / 16 puts their frequency at √κ · 2c/h. (These normalizations are ours;
//! the paper leaves the scale of the coefficient to the user.)
//!
//! **One-point 2D quadrilateral and constant-strain triangle** (`quad4`, `tri3`): `quad4` uses
//! one-point uniform strain with 2D orthogonal hourglass control (D. P. Flanagan, T. Belytschko,
//! *A uniform strain hexahedron and quadrilateral with orthogonal hourglass control*, Int. J.
//! Numer. Meth. Eng. 17(5):679–706, 1981) on its single mode γ = h − (1/V) Σ_J (h_J x_J) b_J, with
//! size h = V / √λ_max(Σ b bᵀ), viscous damping C = κ ρ c t h / 4, and stiffness k = κ ρ c² t / 4
//! (matching the 3D normalisation per unit thickness `t`, or FieldCraft's dimensional extension
//! `t_eff = V / A = 2π r̄` on volume-weighted axisymmetric elements where `V = ∫ 2πr dA`, following
//! T. Belytschko, J. S.-J. Ong, W. K. Liu, J. M. Kennedy, CMAME 43(3):251–276, 1984, and
//! T. Belytschko, W. K. Liu, B. Moran, K. Elkhodary, *Nonlinear Finite Elements for Continua and
//! Structures*, 2nd ed., Wiley, 2014, §8.7). Under plane stress (`σ_zz = 0`), J2/Johnson–Cook flow
//! enforces `σ_zz = 0` via scalar bracketed secant/bisection over the radial return (J. C. Simo,
//! R. L. Taylor, *A return mapping algorithm for plane stress elastoplasticity*, IJNME
//! 22(3):649–670, 1986), nonlinear geometry updates thickness via `t_{n+1} = t_n exp(Δε_zz)`
//! (T. Belytschko et al. 2014, §6.4.3), and hyperelastic plane stress solves `τ_zz(F_2D, λ_z) = 0`
//! by safeguarded Newton with exact spatial derivative `∂τ_zz/∂λ_z = (c_zzzz + 2τ_zz)/λ_z` from
//! `τ_zz = λ_z² S_zz` and `c_zzzz = λ_z⁴ C_zzzz` (J. C. Simo, T. J. R. Hughes, *Computational
//! Inelasticity*, Springer 1998, §10.2; G. A. Holzapfel, *Nonlinear Solid Mechanics*, Wiley 2000,
//! §6.6). Axisymmetric elements (`x = r ≥ 0`, `y = z`, revolved `2π` about Y; O. C. Zienkiewicz,
//! R. L. Taylor, J. Z. Zhu, *The Finite Element Method: Its Basis and Fundamentals*, 7th ed.,
//! Butterworth-Heinemann, 2013, §6.6; T. J. R. Hughes, *The Finite Element Method*, Dover, 2000,
//! §2.7 and §3.5; Belytschko et al. 2014, §8.7) integrate `2πr ∂N_I/∂r`, `2πr ∂N_I/∂z`, and
//! `b_θI = ∫ (N_I/r) 2πr dA = 2π ∫ N_I dA` so no term divides by `r` and nodes on `r = 0` stay
//! regular under the symmetry-axis condition `u_r = 0`.
//!
//! **Average nodal pressure tetrahedron** (J. Bonet, A. J. Burton, Commun. Numer. Methods Eng.
//! 14(5):437–449, 1998), in rate form: the volumetric strain increment of each node is the
//! volume-weighted mean of its tetrahedra's, and each tetrahedron takes the mean of its nodes' as
//! its own, so its pressure increment is K times that mean while the deviator is its own. It does
//! not lock when the material is nearly incompressible or flows plastically.
//!
//! **Bulk viscosity** (J. von Neumann, R. D. Richtmyer, J. Appl. Phys. 21(3):232–237, 1950; M. L.
//! Wilkins, J. Comput. Phys. 36(3):281–303, 1980): in compression (volumetric strain rate
//! ε̇ᵥ < 0) a pressure q = ρ L (C_q L ε̇ᵥ² − C_l c ε̇ᵥ) spreads shocks over a few elements and
//! damps the ringing behind wave fronts. It lowers the stable increment to
//! Δt = L / (Q + √(Q² + c²)), Q = C_l c + C_q L |ε̇ᵥ| (Wilkins 1980).
//!
//! **Critical increment.** Each element's stable length L = 2c/ω_max comes from the bound on its
//! highest frequency in its current shape ([`fieldcraft_fem::uniform`], with the element's lumped
//! masses, plus the hourglass stiffness when it is used), so without bulk viscosity its critical
//! increment is 2/ω_max (Belytschko et al. 2014, §6.3). The elastic moduli bound the tangent
//! moduli of plastic flow, so the bound holds for the inelastic materials too.
//!
//! **Erosion** (G. R. Johnson, R. A. Stryk, Int. J. Impact Eng. 5:411–421, 1987; T. Belytschko,
//! J. I. Lin, ibid. 5:111–127, 1987): an element whose material point fails (damage 1) or
//! reaches its material's erosion plastic strain is removed: it carries no stress from then on,
//! its nodes keep their mass and momentum, and its internal energy at that moment is reported.

use fieldcraft_fem::beam::{BeamForces, CorotationalResponse, SectionForces, SectionStrain};
use fieldcraft_fem::constitutive::MaterialModel;
use fieldcraft_fem::material::stress;
use fieldcraft_fem::plane::Theory;
use fieldcraft_fem::plasticity::{Flow, Increment, PointState};
use fieldcraft_fem::rotation::{self, IDENTITY, Mat3, Polar};
use fieldcraft_fem::shell::{ExplicitShellResponse, SectionHistory, ShellStress, Station, StationLaw};
use fieldcraft_fem::uniform::{Hex8, Quad4, Tet4, Tri3, UniformStrain};
use fieldcraft_model::{BulkViscosity, Hourglass, HourglassKind, StressRate};

use crate::discrete::AxialHistory;
use crate::system::{BeamElement, Material, System};
use crate::{Error, Result};

/// Scratch vectors of one evaluation.
#[derive(Debug, Clone)]
pub struct Workspace {
    /// Internal forces per degree of freedom, by origin.
    pub stress_force: Vec<f64>,
    pub hourglass_force: Vec<f64>,
    pub viscous_force: Vec<f64>,
    /// Contact forces on the model per degree of freedom (empty without contact).
    pub contact_force: Vec<f64>,
    /// Per node: the volume-weighted volumetric strain increments of its tetrahedra, and their
    /// volume.
    theta: Vec<f64>,
    tet_volume: Vec<f64>,
    /// Per node, for hyperelastic tetrahedra: the current and the rest volume of its
    /// tetrahedra, then their ratio.
    tet_ratio: Vec<f64>,
    tet_rest: Vec<f64>,
    /// Per tetrahedron (in [`System::tets`] order): its increment between the two passes.
    tet_increment: Vec<Option<TetIncrement>>,
}

impl Workspace {
    pub fn new(sys: &System) -> Workspace {
        let n = sys.labels.len();
        let dofs = sys.dofs();
        let hyper_tets = sys.tets.iter().any(|t| sys.materials.get(t.material).is_some_and(|m| m.hyperelastic.is_some()));
        Workspace {
            stress_force: vec![0.0; dofs],
            hourglass_force: vec![0.0; dofs],
            viscous_force: vec![0.0; dofs],
            contact_force: if sys.contacts.is_empty() { Vec::new() } else { vec![0.0; dofs] },
            theta: vec![0.0; n],
            tet_volume: vec![0.0; n],
            tet_ratio: if hyper_tets { vec![1.0; n] } else { Vec::new() },
            tet_rest: if hyper_tets { vec![0.0; n] } else { Vec::new() },
            tet_increment: vec![None; sys.tets.len()],
        }
    }
}

/// Why an element was eroded.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Failure {
    /// Its damage reached 1.
    Damage,
    /// Its equivalent plastic strain reached the material's erosion strain.
    PlasticStrain,
}

/// The state of one element (its single material point).
#[derive(Debug, Clone)]
pub struct ElementState {
    pub point: PointState,
    /// The accumulated (rotated) strain increments: engineering shears.
    pub strain: [f64; 6],
    /// The polar rotation and stretch (Green–Naghdi rate and orthotropic materials).
    pub polar: Polar,
    /// Stiffness-form hourglass generalized forces Q_α (one-point hexahedra, and slot 0 for
    /// one-point quadrilaterals).
    pub hourglass: [[f64; 3]; 4],
    /// Current thickness of a 2D plane element (1.0 for 3D solids and trusses).
    pub thickness: f64,
    /// Work of the stress on the element (its internal energy, hourglass apart).
    pub energy: f64,
    /// Plastic work on the element.
    pub plastic_work: f64,
    pub failed: Option<Failure>,
    /// Whether its material follows a temperature (Johnson–Cook): the others have none to
    /// report (their point's temperature is a placeholder the flow law never reads).
    pub has_temperature: bool,
}

/// The history of a shell element whose material flows: one material point per station through
/// the thickness.
#[derive(Debug, Clone)]
pub struct ShellHistory {
    pub section: SectionHistory,
    /// Per station from the −e₃ side, its state (stresses in the element's frame).
    pub points: Vec<PointState>,
    /// Per station, why it stopped carrying stress.
    pub failed: Vec<Option<Failure>>,
    /// Work of the stresses (the transverse shear and drilling with them), and the plastic work, on the element.
    pub energy: f64,
    pub plastic_work: f64,
}

/// The element states and the erosions of a run.
#[derive(Debug, Clone)]
pub struct State {
    /// Per element, in [`System::elements`] order.
    pub elements: Vec<ElementState>,
    /// Elements eroded during the latest evaluation: (index, failure).
    pub eroded: Vec<(usize, Failure)>,
    /// Nodal finite-rotation triads R ∈ SO(3) (when any node carries rotational DOFs).
    pub triads: Vec<Mat3>,
    /// End section forces of each beam element, in [`System::beams`] order.
    pub beams: Vec<BeamForces>,
    /// Section forces and surface stresses of each shell element, in [`System::shells`] order.
    pub shells: Vec<ShellStress>,
    /// The through-thickness history of each shell element, in [`System::shells`] order: `None`
    /// for an elastic one (empty when they all are).
    pub shell_histories: Vec<Option<ShellHistory>>,
    /// The history of each truss, in [`System::rods`] order: `None` for an elastic one.
    pub rod_histories: Vec<Option<AxialHistory>>,
    /// The history of each beam's fibres, in [`System::beams`] order: `None` for an elastic one
    /// (empty when they all are).
    pub beam_histories: Vec<Option<AxialHistory>>,
}

impl State {
    pub fn new(sys: &System) -> State {
        let mut info = vec![(usize::MAX, 1.0f64); sys.elements.len()];
        for (index, m, t) in sys
            .hexes
            .iter()
            .map(|h| (h.index, h.material, 1.0))
            .chain(sys.tets.iter().map(|t| (t.index, t.material, 1.0)))
            .chain(sys.quads.iter().map(|q| (q.index, q.material, q.thickness)))
            .chain(sys.tris.iter().map(|t| (t.index, t.material, t.thickness)))
            .chain(sys.shells.iter().map(|s| (s.index, s.material, s.shell.shell().section().thickness)))
            .chain(sys.rods.iter().map(|r| (r.index, r.material, 1.0)))
            .chain(sys.beams.iter().map(|b| (b.index, b.material, 1.0)))
        {
            if let Some(slot) = info.get_mut(index) {
                *slot = (m, t);
            }
        }
        let elements = info
            .into_iter()
            .map(|(m, thickness)| {
                let j2 = sys.materials.get(m).and_then(|m| m.j2.as_ref());
                let temperature = j2.map_or(0.0, |j| j.initial_temperature());
                ElementState {
                    has_temperature: j2.is_some_and(|j| j.is_temperature_dependent()),
                    point: PointState::new(temperature),
                    strain: [0.0; 6],
                    polar: Polar::default(),
                    hourglass: [[0.0; 3]; 4],
                    thickness,
                    energy: 0.0,
                    plastic_work: 0.0,
                    failed: None,
                }
            })
            .collect();
        let triads = if sys.has_rotations.iter().any(|&r| r) { vec![IDENTITY; sys.labels.len()] } else { Vec::new() };
        let beams = sys.beams.iter().map(|b| BeamForces { axes: [b.beam.axes(); 2], ends: [[0.0; 6]; 2] }).collect();
        let shells = sys
            .shells
            .iter()
            .map(|s| ShellStress {
                axes: s.shell.shell().axes(),
                forces: vec![[0.0; 8]; s.node_count],
                bottom: vec![[0.0; 6]; s.node_count],
                middle: vec![[0.0; 6]; s.node_count],
                top: vec![[0.0; 6]; s.node_count],
            })
            .collect();
        let mut shell_histories: Vec<Option<ShellHistory>> = sys
            .shells
            .iter()
            .map(|s| {
                let j2 = sys.materials.get(s.material).and_then(|m| m.j2.as_ref()).filter(|j| j.flow.is_some())?;
                let count = s.shell.points_count();
                Some(ShellHistory {
                    section: SectionHistory::default(),
                    points: vec![PointState::new(j2.initial_temperature()); count],
                    failed: vec![None; count],
                    energy: 0.0,
                    plastic_work: 0.0,
                })
            })
            .collect();
        if shell_histories.iter().all(Option::is_none) {
            shell_histories = Vec::new();
        }
        let rod_histories = sys.rods.iter().map(|r| r.history(sys.materials.get(r.material)?)).collect();
        let mut beam_histories: Vec<Option<AxialHistory>> =
            sys.beams.iter().map(|b| AxialHistory::of(sys.materials.get(b.material)?, b.fibres.len())).collect();
        if beam_histories.iter().all(Option::is_none) {
            beam_histories = Vec::new();
        }
        State { elements, eroded: Vec::new(), triads, beams, shells, shell_histories, rod_histories, beam_histories }
    }
}

pub(crate) fn gather<const N: usize>(x: &[f64], node_offset: &[usize], nodes: &[usize; N]) -> [[f64; 3]; N] {
    // Loops rather than nested array maps, which were not inlined in the element loops.
    let mut out = [[0.0; 3]; N];
    for (o, n) in out.iter_mut().zip(nodes) {
        let base = node_offset.get(*n).copied().unwrap_or(0);
        for (k, c) in o.iter_mut().enumerate() {
            *c = x.get(base + k).copied().unwrap_or(0.0);
        }
    }
    out
}

/// Add a 3-component nodal vector at DOF `offset` (`offset..offset + 3`) into `f`.
pub(crate) fn add_at(f: &mut [f64], offset: usize, v: &[f64; 3]) {
    for (k, c) in v.iter().enumerate() {
        if let Some(x) = f.get_mut(offset + k) {
            *x += c;
        }
    }
}

fn scatter<const N: usize>(f: &mut [f64], node_offset: &[usize], nodes: &[usize; N], v: &[[f64; 3]; N]) {
    for (n, vi) in nodes.iter().zip(v) {
        let off = node_offset.get(*n).copied().unwrap_or(0);
        add_at(f, off, vi);
    }
}

/// The bulk viscosity pressure (positive in compression) for a volumetric strain rate.
pub fn bulk_pressure(rate: f64, density: f64, length: f64, wave_speed: f64, b: &BulkViscosity) -> f64 {
    if rate < 0.0 { density * length * (b.quadratic * length * rate * rate - b.linear * wave_speed * rate) } else { 0.0 }
}

/// The critical increment of an element of stable length `length` at a volumetric strain rate
/// (Wilkins 1980).
pub fn critical_increment(rate: f64, length: f64, wave_speed: f64, b: &BulkViscosity) -> f64 {
    let q = if rate < 0.0 { b.linear * wave_speed + b.quadratic * length * rate.abs() } else { 0.0 };
    length / (q + (q * q + wave_speed * wave_speed).sqrt())
}

/// The largest absolute row sum of the hourglass vectors' Gram matrix Σ_I γ_αI γ_βI / m_I (an
/// upper bound of its largest eigenvalue, exact for parallelepipeds where the γ_α are
/// orthogonal).
pub fn hourglass_gram_bound(gamma: &[[f64; 8]; 4], mass: &[f64; 8]) -> f64 {
    let mut worst: f64 = 0.0;
    for a in gamma {
        let row: f64 = gamma.iter().map(|b| a.iter().zip(b).zip(mass).map(|((x, y), m)| x * y / m).sum::<f64>().abs()).sum();
        worst = worst.max(row);
    }
    worst
}

/// What one evaluation of the internal forces is given.
pub struct Motion<'a> {
    /// Displacements u^n.
    pub u: &'a [f64],
    /// The displacement increment that led to `u`, Δt^{n−½} v^{n−½}.
    pub du: &'a [f64],
    /// The velocity v^{n−½}.
    pub v: &'a [f64],
    /// The increment's length Δt^{n−½} (0 at the start).
    pub dt: f64,
    pub time: f64,
    pub bulk: &'a BulkViscosity,
}

/// The element's nodal values: rest positions, displacements, displacement increments and
/// velocities, gathered once per evaluation.
struct Nodal<const N: usize> {
    x: [[f64; 3]; N],
    u: [[f64; 3]; N],
    du: [[f64; 3]; N],
    v: [[f64; 3]; N],
}

impl<const N: usize> Nodal<N> {
    fn gather(sys: &System, nodes: &[usize; N], m: &Motion) -> Nodal<N> {
        let mut x = [[0.0; 3]; N];
        for (x, n) in x.iter_mut().zip(nodes) {
            *x = sys.xyz.get(*n).copied().unwrap_or_default();
        }
        Nodal { x, u: gather(m.u, &sys.node_offset, nodes), du: gather(m.du, &sys.node_offset, nodes), v: gather(m.v, &sys.node_offset, nodes) }
    }

    /// The positions X + u − s·Δu.
    fn positions(&self, s: f64) -> [[f64; 3]; N] {
        let mut p = [[0.0; 3]; N];
        for (i, p) in p.iter_mut().enumerate() {
            for (k, c) in p.iter_mut().enumerate() {
                *c = self.x[i][k] + self.u[i][k] - s * self.du[i][k];
            }
        }
        p
    }
}

fn inverted(label: u32, time: f64) -> Error {
    Error::Unstable(format!("element {label} turned inside out at time {time:.6e} (its volume is no longer positive)"))
}

/// The rotation of an increment for an element's state, advancing its polar decomposition when
/// it is tracked.
fn rotation_of(sys: &System, mat: &Material, es: &mut ElementState, g: &Mat3, label: u32, time: f64) -> Result<Mat3> {
    if !sys.nonlinear {
        return Ok(IDENTITY);
    }
    if sys.stress_rate == StressRate::GreenNaghdi || mat.j2.is_none() {
        es.polar.advance(g).ok_or_else(|| inverted(label, time))
    } else {
        let (_, w) = rotation::split(g);
        rotation::cayley(&w).ok_or_else(|| inverted(label, time))
    }
}

fn rotate_state(es: &mut ElementState, q: &Mat3) {
    if *q != IDENTITY {
        // Only the parts of the state that are in use (a back stress with kinematic hardening,
        // hourglass forces with stiffness-form control).
        es.point.stress = rotation::rotate(q, &es.point.stress);
        if es.point.back != [0.0; 6] {
            es.point.back = rotation::rotate(q, &es.point.back);
        }
        es.strain = rotation::rotate_strain(q, &es.strain);
        if es.hourglass != [[0.0; 3]; 4] {
            for h in &mut es.hourglass {
                *h = rotation::apply(q, h);
            }
        }
    }
}

fn check_erosion(mat: &Material, es: &mut ElementState) {
    if es.failed.is_none() {
        es.failed = point_failure(mat, &es.point);
    }
}

/// Whether a material point has failed, and why.
pub(crate) fn point_failure(mat: &Material, point: &PointState) -> Option<Failure> {
    if point.damage >= 1.0 {
        Some(Failure::Damage)
    } else if mat.erosion.is_some_and(|e| point.plastic_strain >= e) {
        Some(Failure::PlasticStrain)
    } else {
        None
    }
}

/// The current density of a material point of reference density `density` under the stress `s` and
/// the thermal strain `thermal`: its volume grows by exp(tr σ / 3K + 3 ε_th), plastic flow keeping it.
pub(crate) fn station_density(density: f64, bulk: f64, s: &[f64; 6], thermal: f64) -> f64 {
    density * libm::exp(-(s[0] + s[1] + s[2]) / (3.0 * bulk) - 3.0 * thermal)
}

/// The increment of one station of a plastic shell: the plane-stress update of its material point
/// under the mechanical strain increment `d` (ε_x, ε_y, γ_xy) at the thermal strain `thermal`, with its work on `volume` added to `energy`
/// and `plastic_work`. A station that fails carries no stress from then on. With nonlinear
/// geometry its heating runs at the current density (the body says how).
#[allow(clippy::too_many_arguments)]
fn shell_station(
    mat: &Material,
    point: &mut PointState,
    failed: &mut Option<Failure>,
    d: [f64; 3],
    dt: f64,
    volume: f64,
    energy: &mut f64,
    plastic_work: &mut f64,
    nonlinear: bool,
    thermal: f64,
    spin: [[f64; 3]; 3],
) -> Result<Station> {
    let gone = Station { stress: [0.0; 3], normal_strain: 0.0, intact: false };
    if failed.is_some() {
        return Ok(gone);
    }
    let Some(j2) = &mat.j2 else { return Err(Error::Internal("plastic shell material".into())) };
    let e = &mat.elasticity;
    // The stored stress and back stress turn with the element's in-plane spin, by the Cayley transform of the spin
    // increment as a solid's state does (rotate_state): the stress is then in the frame of this increment.
    if spin != [[0.0; 3]; 3] {
        let q = rotation::cayley(&spin).ok_or_else(|| Error::Internal("the spin of a shell is not finite".into()))?;
        point.stress = rotation::rotate(&q, &point.stress);
        if point.back != [0.0; 6] {
            point.back = rotation::rotate(&q, &point.back);
        }
    }
    let before = point.stress;
    // Heating runs at the current density, from the stress and the thermal strain before this increment.
    // K = (C11 + 2 C12)/3 for isotropy.
    let density = if nonlinear { station_density(mat.density, (e[0][0] + 2.0 * e[0][1]) / 3.0, &before, thermal) } else { mat.density };
    let elastic = -(e[2][0] * d[0] + e[2][1] * d[1]) / e[2][2];
    let (normal_strain, inc) = j2_plane_stress(j2, point, d[0], d[1], d[2], elastic, e[2][2], dt, density)?;
    let s = point.stress;
    *energy += 0.5 * volume * ((before[0] + s[0]) * d[0] + (before[1] + s[1]) * d[1] + (before[3] + s[3]) * d[2]);
    *plastic_work += volume * inc.plastic_work;
    *failed = point_failure(mat, point);
    if failed.is_some() {
        // The station fails with its solved normal strain: the shell's thickness history takes it once.
        point.stress = [0.0; 6];
        // The increment that breaks it still strains it: the section's thickness and strain take it.
        return Ok(Station { normal_strain, ..gone });
    }
    Ok(Station { stress: [s[0], s[1], s[3]], normal_strain, intact: true })
}

/// Evaluate a plastic shell: `forces` is given its section history and the law of its stations.
/// A plane-stress update that does not converge is reported as itself, not as an element error.
fn with_stations(
    mat: &Material,
    history: &mut ShellHistory,
    label: u32,
    dt: f64,
    nonlinear: bool,
    forces: impl FnOnce(&mut SectionHistory, &mut StationLaw<'_>) -> fieldcraft_fem::Result<ExplicitShellResponse>,
) -> Result<ExplicitShellResponse> {
    let ShellHistory { section, points, failed, energy, plastic_work } = history;
    let mut stopped = None;
    let thermal = section.thermal();
    let mut law = |k: usize, volume: f64, d: [f64; 3], spin: [[f64; 3]; 3]| {
        let (Some(point), Some(gone)) = (points.get_mut(k), failed.get_mut(k)) else {
            return Err(fieldcraft_fem::Error::Invalid(format!("a shell has no station {k}")));
        };
        shell_station(mat, point, gone, d, dt, volume, energy, plastic_work, nonlinear, thermal, spin).map_err(|e| {
            let text = e.to_string();
            stopped = Some(e);
            fieldcraft_fem::Error::Invalid(text)
        })
    };
    let response = forces(section, &mut law);
    match stopped {
        Some(Error::Unstable(why)) => Err(Error::Unstable(format!("element {label}: {why}"))),
        Some(e) => Err(e),
        None => response.inspect(|r| *energy += r.elastic_work).map_err(|e| Error::element(label, e)),
    }
}

/// What an element reports of its material points (a shell's stations, a truss's integration
/// points, a beam's fibres): the largest plastic strain, damage and temperature, the work, and its erosion once
/// every point has failed. Returns that failure (the first point's) in the evaluation it happens.
fn points_state(es: &mut ElementState, points: &[PointState], failed: &[Option<Failure>], energy: f64, plastic_work: f64) -> Option<Failure> {
    es.energy = energy;
    es.plastic_work = plastic_work;
    let most = |f: fn(&PointState) -> f64| points.iter().map(f).fold(f64::NEG_INFINITY, f64::max);
    es.point.plastic_strain = most(|p| p.plastic_strain);
    es.point.damage = most(|p| p.damage);
    es.point.temperature = most(|p| p.temperature);
    if es.failed.is_some() || !failed.iter().all(Option::is_some) {
        return None;
    }
    es.failed = failed.first().copied().flatten();
    es.failed
}

/// The section of a yielding beam under the strain `e`: each fibre brought to its strain over an
/// increment `dt`, and the forces of their stresses.
fn fibre_forces(b: &BeamElement, mat: &Material, history: &mut AxialHistory, dt: f64, e: SectionStrain) -> SectionForces {
    let mut out = SectionForces { axial: 0.0, moments: [0.0; 2], intact: 0.0 };
    let Some(j2) = mat.j2.as_ref() else { return out };
    let mut total = 0.0;
    for (k, f) in b.fibres.iter().enumerate() {
        let volume = f.area * b.length;
        let force = f.area * history.advance(k, mat, j2, e.at(f.y, f.z), dt, None, |_| volume);
        out.axial += force;
        out.moments[0] += force * f.z;
        out.moments[1] -= force * f.y;
        total += f.area;
        if history.failed.get(k).is_some_and(Option::is_none) {
            out.intact += f.area;
        }
    }
    if total > 0.0 {
        out.intact /= total;
    }
    out
}

/// Rotate an element's state with `q`, then add the constitutive increment for the strain
/// increment `d` (engineering shears) with volumetric part `vol` (the tetrahedron's averaged
/// one; the trace of `d` for the hexahedron), track its energy at the midpoint volume `volume`,
/// and check for erosion.
#[allow(clippy::too_many_arguments)]
fn update(mat: &Material, es: &mut ElementState, q: &Mat3, d: &[f64; 6], vol: f64, dt: f64, density: f64, volume: f64) {
    rotate_state(es, q);
    let p = &mut es.point;
    let before = p.stress;
    let inc = match &mat.j2 {
        Some(j2) => j2.update(p, d, vol, dt, density),
        None => {
            // Orthotropic: in the polar frame, σ̂ += D d̂.
            let r = es.polar.rotation;
            if r == IDENTITY {
                for (s, x) in p.stress.iter_mut().zip(stress(&mat.elasticity, d)) {
                    *s += x;
                }
            } else {
                let local = rotation::rotate_strain(&rotation::transpose(&r), d);
                for (s, x) in p.stress.iter_mut().zip(rotation::rotate(&r, &stress(&mat.elasticity, &local))) {
                    *s += x;
                }
            }
            Increment::default()
        }
    };
    // Stress work over the increment, ½(σ_n + σ_{n+1}) : Δε, with the volumetric strain the
    // stress took.
    let shift = (d[0] + d[1] + d[2] - vol) / 3.0;
    let mut work = 0.0;
    for k in 0..6 {
        let dk = if k < 3 { d[k] - shift } else { d[k] };
        work += 0.5 * (before[k] + p.stress[k]) * dk;
        es.strain[k] += dk;
    }
    es.energy += work * volume;
    es.plastic_work += inc.plastic_work * volume;
    check_erosion(mat, es);
}

/// Relative stress residual tolerance for scalar plane-stress root finding (`~1e3 * f64::EPSILON`).
const PLANE_STRESS_STRESS_TOL: f64 = 1e-12; // unit-factors: dimensionless relative stress residual tolerance
/// Strain-bracket collapse tolerance relative to the strain increment, near `f64::EPSILON`.
const PLANE_STRESS_STEP_TOL: f64 = 1e-14;
/// Minimum initial bracket expansion seed (in strain units) when the trial residual is tiny.
const PLANE_STRESS_MIN_SPAN: f64 = 1e-12; // unit-factors: dimensionless strain bracket expansion seed
/// Lower bound on the secant tangent stiffness as a fraction of elastic `D_zz` to avoid huge trial jumps.
const PLANE_STRESS_K_FLOOR: f64 = 0.1;
const PLANE_STRESS_MAX_BRACKET: usize = 32;
const PLANE_STRESS_MAX_ITERS: usize = 48;

/// Positive lower bound on thickness stretch `λ_z` preventing singular `F_zz <= 0`.
const LAMBDA_Z_MIN: f64 = 1e-6; // unit-factors: dimensionless thickness stretch lower bound
const LAMBDA_Z_MAX_ITERS: usize = 32;
/// Whether the yield stress of a shell falls faster than E/4(1 − ν) with plastic strain. In plane stress the tangent
/// D − D a aᵀD/(h + aᵀD a), a the gradient of the equivalent stress and h the slope, is h/(h + aᵀD a) of the elastic D along a
/// (J. C. Simo, T. J. R. Hughes, *Computational Inelasticity*, Springer 1998, §3.4): no more than D in size, which
/// the stable increment covers, while −h ≤ aᵀD a/2. aᵀD a is least in equal biaxial stress, E/2(1 − ν).
pub(crate) fn shell_softens_too_fast(flow: &Flow, young: f64, poisson: f64) -> bool {
    !(flow.steepest_fall() <= 0.25 * young / (1.0 - poisson))
}

/// Relative step convergence tolerance for `λ_z` Newton iteration.
const LAMBDA_Z_STEP_TOL: f64 = 1e-14;

/// Solve the scalar plane-stress condition `σ_zz(Δε_zz) = 0` for a yielding J2 material point
/// using bracketed secant/bisection around the elastic trial `d_zz_elastic`.
#[allow(clippy::too_many_arguments)]
fn j2_plane_stress(
    j2: &fieldcraft_fem::plasticity::J2,
    point: &mut PointState,
    d_xx: f64,
    d_yy: f64,
    g_xy: f64,
    d_zz_elastic: f64,
    d33: f64,
    dt: f64,
    density: f64,
) -> Result<(f64, Increment)> {
    let eval = |x: f64| -> (PointState, Increment) {
        let mut s = *point;
        let inc = j2.update(&mut s, &[d_xx, d_yy, x, g_xy, 0.0, 0.0], d_xx + d_yy + x, dt, density);
        (s, inc)
    };
    let (mut s0, inc0) = eval(d_zz_elastic);
    if inc0.plastic_strain == 0.0 {
        s0.stress[2] = 0.0;
        *point = s0;
        return Ok((d_zz_elastic, inc0));
    }
    let scale = d33 * (PLANE_STRESS_MIN_SPAN + d_xx.abs() + d_yy.abs() + g_xy.abs() + d_zz_elastic.abs());
    // Also relative to the stress the increment starts from: σ_zz is a difference of numbers of
    // that size, so a small increment of a stressed point cannot bring it below their round-off.
    let level = point.stress.iter().fold(0.0f64, |m, s| m.max(s.abs()));
    let tol = PLANE_STRESS_STRESS_TOL * (scale + level);
    let (mut xa, mut sa, mut inca) = (d_zz_elastic, s0, inc0);
    let mut fa = sa.stress[2];
    if fa.abs() <= tol {
        sa.stress[2] = 0.0;
        *point = sa;
        return Ok((xa, inca));
    }
    let step_k = j2.bulk.max(PLANE_STRESS_K_FLOOR * d33);
    let mut xb = xa - fa / step_k;
    let (mut sb, mut incb) = eval(xb);
    let mut fb = sb.stress[2];
    let mut span = (xb - xa).abs().max(PLANE_STRESS_MIN_SPAN);
    for _ in 0..PLANE_STRESS_MAX_BRACKET {
        if fa * fb <= 0.0 {
            break;
        }
        span *= 2.0;
        xb = if fa > 0.0 { xa - span } else { xa + span };
        let res = eval(xb);
        sb = res.0;
        incb = res.1;
        fb = sb.stress[2];
    }
    if !(fa * fb <= 0.0) || !fa.is_finite() || !fb.is_finite() {
        return Err(Error::Unstable(format!("plane-stress J2 out-of-plane strain bracket did not enclose σ_zz = 0 (fa={fa:.3e}, fb={fb:.3e})")));
    }
    if fa > fb {
        std::mem::swap(&mut xa, &mut xb);
        std::mem::swap(&mut fa, &mut fb);
        std::mem::swap(&mut sa, &mut sb);
        std::mem::swap(&mut inca, &mut incb);
    }
    let (mut best_x, mut best_s, mut best_inc) = if fa.abs() < fb.abs() { (xa, sa, inca) } else { (xb, sb, incb) };
    for _ in 0..PLANE_STRESS_MAX_ITERS {
        if best_s.stress[2].abs() <= tol || (xb - xa).abs() <= PLANE_STRESS_STEP_TOL * best_x.abs() {
            break;
        }
        let secant = if (fb - fa).abs() > 0.0 { xa - fa * (xb - xa) / (fb - fa) } else { 0.5 * (xa + xb) };
        let xm = if secant > xa && secant < xb { secant } else { 0.5 * (xa + xb) };
        let (sm, incm) = eval(xm);
        let fm = sm.stress[2];
        if fm.abs() < best_s.stress[2].abs() {
            best_x = xm;
            best_s = sm;
            best_inc = incm;
        }
        if fm <= 0.0 {
            xa = xm;
            fa = fm;
        } else {
            xb = xm;
            fb = fm;
        }
    }
    if !(best_s.stress[2].abs() <= tol && best_s.stress[2].is_finite()) {
        return Err(Error::Unstable(format!("plane-stress J2 iteration did not converge (|σ_zz| = {:.3e} > tol {tol:.3e})", best_s.stress[2].abs())));
    }
    best_s.stress[2] = 0.0;
    *point = best_s;
    Ok((best_x, best_inc))
}

/// Plane-stress rate update (`σ_zz = 0`): rotates state with `q`, computes the out-of-plane
/// mechanical strain increment `d_zz_mech` enforcing `σ_zz = 0`, updates thickness `t` when
/// `nonlinear` is true, tracks energy and erosion, and returns `(t_mid, t_next)`.
#[allow(clippy::too_many_arguments)]
fn plane_stress_update(
    mat: &Material,
    es: &mut ElementState,
    q: &Mat3,
    d: &[f64; 6],
    thermal: f64,
    dt: f64,
    density: f64,
    mid_area: f64,
    t_prev: f64,
    nonlinear: bool,
) -> Result<(f64, f64)> {
    rotate_state(es, q);
    let (d_xx, d_yy, g_xy) = (d[0] - thermal, d[1] - thermal, d[3]);
    let before = es.point.stress;
    let d3d = &mat.elasticity;
    let (d_zz_mech, inc) = match &mat.j2 {
        Some(j2) => {
            let d_zz_el = -(d3d[2][0] * d_xx + d3d[2][1] * d_yy + d3d[2][3] * g_xy) / d3d[2][2];
            if j2.flow.is_none() {
                let inc = j2.update(&mut es.point, &[d_xx, d_yy, d_zz_el, g_xy, 0.0, 0.0], d_xx + d_yy + d_zz_el, dt, density);
                es.point.stress[2] = 0.0;
                (d_zz_el, inc)
            } else {
                j2_plane_stress(j2, &mut es.point, d_xx, d_yy, g_xy, d_zz_el, d3d[2][2], dt, density)?
            }
        }
        None => {
            let r = es.polar.rotation;
            let d_in = [d_xx, d_yy, 0.0, g_xy, 0.0, 0.0];
            let mut local = if r == IDENTITY { d_in } else { rotation::rotate_strain(&rotation::transpose(&r), &d_in) };
            let d_zz = -(d3d[2][0] * local[0] + d3d[2][1] * local[1] + d3d[2][3] * local[3]) / d3d[2][2];
            local[2] = d_zz;
            let ds = if r == IDENTITY { stress(d3d, &local) } else { rotation::rotate(&r, &stress(d3d, &local)) };
            for (s, x) in es.point.stress.iter_mut().zip(ds) {
                *s += x;
            }
            es.point.stress[2] = 0.0;
            (d_zz, Increment::default())
        }
    };
    let d_mech = [d_xx, d_yy, d_zz_mech, g_xy, 0.0, 0.0];
    let mut work = 0.0;
    for k in 0..6 {
        work += 0.5 * (before[k] + es.point.stress[k]) * d_mech[k];
        es.strain[k] += d_mech[k];
    }
    let d_zz_total = d_zz_mech + thermal;
    let t_next = if nonlinear { t_prev * libm::exp(d_zz_total) } else { t_prev };
    let t_mid = 0.5 * (t_prev + t_next);
    let volume = mid_area * t_mid;
    es.energy += work * volume;
    es.plastic_work += inc.plastic_work * volume;
    check_erosion(mat, es);
    Ok((t_mid, t_next))
}

/// Solve `τ_zz(F_2D, λ_z) = 0` for hyperelastic plane stress, updating `f[2][2] = λ_z` and
/// returning `(λ_z, j)`.
fn solve_plane_stress_lambda(model: &MaterialModel, f: &mut Mat3, det2: f64, lambda_init: f64, stiffest: f64) -> Result<(f64, f64)> {
    let unstable = |e: fieldcraft_fem::Error| Error::Unstable(e.to_string());
    let mut lam = lambda_init.max(LAMBDA_Z_MIN);
    let (mut lo, mut hi): (Option<f64>, Option<f64>) = (None, None);
    let tol = PLANE_STRESS_STRESS_TOL * stiffest;
    for _ in 0..LAMBDA_Z_MAX_ITERS {
        f[2][2] = lam;
        let r = model.response(f, None, &[], &mut []).map_err(unstable)?;
        let val = r.stress[2];
        if val.abs() <= tol {
            return Ok((lam, det2 * lam));
        }
        if val < 0.0 {
            lo = Some(lam);
        } else {
            hi = Some(lam);
        }
        let deriv = (r.tangent[2][2] + 2.0 * val) / lam;
        let mut next = if deriv > 0.0 && deriv.is_finite() { lam - val / deriv } else { 0.5 * lam };
        match (lo, hi) {
            (Some(a), Some(b)) if !(next > a && next < b) => next = 0.5 * (a + b),
            _ if next <= 0.0 || !next.is_finite() => next = 0.5 * lam,
            _ => {}
        }
        if (next - lam).abs() <= LAMBDA_Z_STEP_TOL * lam {
            lam = next;
            break;
        }
        lam = next;
    }
    f[2][2] = lam;
    let final_r = model.response(f, None, &[], &mut []).map_err(unstable)?;
    let final_val = final_r.stress[2];
    if !(final_val.abs() <= tol && final_val.is_finite()) {
        return Err(Error::Unstable(format!(
            "hyperelastic plane-stress thickness stretch did not converge (λ_z = {lam:.6e}, |τ_zz| = {:.3e} > tol {tol:.3e})",
            final_val.abs()
        )));
    }
    Ok((lam, det2 * lam))
}

/// The hyperelastic update of an element at deformation gradient `f` (the hexahedron's mean,
/// or the tetrahedron's with its averaged volume ratio): the material point's Kirchhoff stress τ
/// gives the stress of the nodal forces τ/`j` (`j` the element's own volume ratio, so the forces
/// are ∫ τ ∇ₓN dV₀), the logarithmic strain is kept for output, and the stress work over the
/// increment `d` (on the midpoint volume `volume`) is added to the element's energy. Returns the
/// ratio of the tangent's largest normal stiffness (with the stress) to the material's
/// small-strain one, at least 1, which scales the element's frequency bound.
#[allow(clippy::too_many_arguments)]
fn hyperelastic(
    model: &MaterialModel,
    mat: &Material,
    es: &mut ElementState,
    f: &Mat3,
    j: f64,
    pressure: Option<f64>,
    d: &[f64; 6],
    volume: f64,
) -> Result<f64> {
    let unstable = |e: fieldcraft_fem::Error| Error::Unstable(e.to_string());
    if !(j > 0.0 && j.is_finite()) {
        return Err(Error::Unstable(format!("the material is inverted (volume ratio {j:.3e})")));
    }
    let r = model.response(f, None, &[], &mut []).map_err(unstable)?;
    let before = es.point.stress;
    es.point.stress = match pressure {
        // The isochoric part of the element's own F with the averaged pressure.
        Some(p) => {
            let iso = model.isochoric(f, None, &[], &mut []).map_err(unstable)?;
            let mut s = iso.stress.map(|t| t / j);
            for v in s.iter_mut().take(3) {
                *v += p;
            }
            s
        }
        None => r.stress.map(|t| t / j),
    };
    let work: f64 = (0..6).map(|k| 0.5 * (before[k] + es.point.stress[k]) * d[k]).sum();
    es.energy += work * volume;
    if let Some(e) = fieldcraft_fem::constitutive::logarithmic_strain(f) {
        es.strain = e;
    }
    let normal = (0..3).map(|k| r.tangent[k][k]).fold(0.0, f64::max) / j;
    let stress = es.point.stress.iter().fold(0.0f64, |m, s| m.max(s.abs()));
    Ok(((normal + stress) / mat.stiffest).max(1.0))
}

#[allow(clippy::too_many_arguments)]
fn hyperelastic_plane(
    model: &MaterialModel,
    stiffest: f64,
    plane_stress: bool,
    axisym: bool,
    es: &mut ElementState,
    f: &Mat3,
    j: f64,
    d: &[f64; 6],
    volume: f64,
) -> Result<f64> {
    let unstable = |e: fieldcraft_fem::Error| Error::Unstable(e.to_string());
    if !(j > 0.0 && j.is_finite()) {
        return Err(Error::Unstable(format!("the material is inverted (volume ratio {j:.3e})")));
    }
    let r = model.response(f, None, &[], &mut []).map_err(unstable)?;
    let before = es.point.stress;
    es.point.stress = r.stress.map(|t| t / j);
    if plane_stress {
        es.point.stress[2] = 0.0;
    }
    let work: f64 = (0..6).map(|k| 0.5 * (before[k] + es.point.stress[k]) * d[k]).sum();
    es.energy += work * volume;
    if let Some(e) = fieldcraft_fem::constitutive::logarithmic_strain(f) {
        es.strain = e;
    }
    let normal = if axisym { r.tangent[0][0].max(r.tangent[1][1]).max(r.tangent[2][2]) } else { r.tangent[0][0].max(r.tangent[1][1]) } / j;
    let stress = es.point.stress.iter().fold(0.0f64, |m, s| m.max(s.abs()));
    Ok(((normal + stress) / stiffest).max(1.0))
}

/// The mechanical part of a strain increment: less the thermal strain increment `thermal` in
/// every normal direction (isotropic expansion, the same in any frame).
fn mechanical(mut d: [f64; 6], thermal: f64) -> [f64; 6] {
    if thermal != 0.0 {
        for x in d.iter_mut().take(3) {
            *x -= thermal;
        }
    }
    d
}

/// The density and dilatational wave speed of an element of rest volume `rest`, now of volume
/// `volume`, for normal stiffness `stiffest`.
fn current_with(density: f64, stiffest: f64, rest: f64, volume: f64) -> (f64, f64) {
    let rho = density * rest / volume;
    (rho, (stiffest / rho).sqrt())
}

/// The density and dilatational wave speed of an element of rest volume `rest`, now of volume
/// `volume`.
fn current(mat: &Material, rest: f64, volume: f64) -> (f64, f64) {
    current_with(mat.density, mat.stiffest, rest, volume)
}

/// The bound ω² ≤ k λ_max(Σ b bᵀ) / (V m_min) on an element's highest frequency
/// ([`fieldcraft_fem::uniform`]), with the lumped masses of the undeformed element and
/// `gradient_norm` = λ_max(Σ b bᵀ).
pub fn frequency_bound<const N: usize>(k: &UniformStrain<N>, gradient_norm: f64, modulus: f64, mass: &[f64; N]) -> f64 {
    let lightest = mass.iter().copied().fold(f64::INFINITY, f64::min);
    modulus * gradient_norm / (k.volume * lightest)
}

/// A hexahedron's size h, hourglass coefficient (damping or stiffness) and frequency bound ω²
/// (with the hourglass stiffness), at density `density`.
#[derive(Debug, Clone, Copy)]
pub struct HexScales {
    pub size: f64,
    pub coefficient: f64,
    pub omega2: f64,
}

/// The [`HexScales`] of a hexahedron in configuration `k` with shape vectors `gamma`.
pub fn hex_scales(
    k: &Hex8,
    gamma: &[[f64; 8]; 4],
    mass: &[f64; 8],
    mat: &Material,
    density: f64,
    hourglass: fieldcraft_model::Hourglass,
) -> HexScales {
    let norm = k.gradient_norm();
    // h: the edge of the cube with the element's volume and gradient norm.
    let size = k.volume / (2.0 * norm).sqrt();
    let wave2 = mat.stiffest / density;
    let mut omega2 = frequency_bound(k, norm, mat.modulus, mass);
    let kappa = hourglass.coefficient;
    let coefficient = match hourglass.kind {
        HourglassKind::Viscous => kappa * density * wave2.sqrt() * size * size / 16.0,
        HourglassKind::Stiffness => {
            let stiffness = kappa * density * wave2 * size / 16.0;
            omega2 += stiffness * hourglass_gram_bound(gamma, mass);
            stiffness
        }
    };
    HexScales { size, coefficient, omega2 }
}

/// Σ_I γ_I² / m_I for the single hourglass mode of a 2D quadrilateral.
pub fn quad_hourglass_gram(gamma: &[f64; 4], mass: &[f64; 4]) -> f64 {
    gamma.iter().zip(mass).map(|(g, m)| g * g / m).sum()
}

/// The [`HexScales`] of a 2D quadrilateral in configuration `k` with shape vector `gamma` and
/// thickness `thickness`.
#[allow(clippy::too_many_arguments)]
pub fn quad_scales(
    k: &Quad4,
    gamma: &[f64; 4],
    mass: &[f64; 4],
    theory: Theory,
    mat: &Material,
    density: f64,
    thickness: f64,
    hourglass: fieldcraft_model::Hourglass,
) -> HexScales {
    let norm = k.gradient_norm();
    // h: the edge of the square with the element's area and gradient norm.
    let size = k.volume / norm.sqrt();
    let wave2 = mat.plane_stiffest(theory) / density;
    let mut omega2 = frequency_bound(k, norm, mat.plane_modulus(theory), mass);
    let kappa = hourglass.coefficient;
    let coefficient = match hourglass.kind {
        HourglassKind::Viscous => kappa * density * wave2.sqrt() * thickness * size / 4.0,
        HourglassKind::Stiffness => {
            let stiffness = kappa * density * wave2 * thickness / 4.0;
            omega2 += stiffness * quad_hourglass_gram(gamma, mass);
            stiffness
        }
    };
    HexScales { size, coefficient, omega2 }
}

/// Axisymmetric frequency bound ω² ≤ k λ_max(Σ b_I b_Iᵀ / m_I) / V.
pub fn axisym_frequency_bound<const N: usize>(k: &UniformStrain<N>, modulus: f64, mass: &[f64; N]) -> f64 {
    modulus * k.axisym_mass_weighted_norm(mass) / k.volume
}

/// The [`HexScales`] of an axisymmetric 4-node quadrilateral in configuration `k` with shape
/// vector `gamma`. Scales the 2D orthogonal hourglass control (D. P. Flanagan, T. Belytschko,
/// Int. J. Numer. Meth. Eng. 17(5):679–706, 1981; T. Belytschko, J. S.-J. Ong, W. K. Liu,
/// J. M. Kennedy, CMAME 43(3):251–276, 1984; T. Belytschko, W. K. Liu, B. Moran, K. Elkhodary,
/// *Nonlinear Finite Elements for Continua and Structures*, 2nd ed., Wiley, 2014, §8.7) using
/// FieldCraft's dimensional effective circumferential extent `t_eff = V / A = 2π r̄` in place of
/// planar thickness `t`.
pub fn quad_axisym_scales(
    k: &Quad4,
    gamma: &[f64; 4],
    mass: &[f64; 4],
    mat: &Material,
    density: f64,
    hourglass: fieldcraft_model::Hourglass,
) -> HexScales {
    let norm_2d = k.gradient_norm_2d();
    let size = k.volume / norm_2d.sqrt();
    let t_eff = k.axisym_effective_thickness();
    let wave2 = mat.stiffest / density;
    let mut omega2 = axisym_frequency_bound(k, mat.modulus, mass);
    let kappa = hourglass.coefficient;
    let coefficient = match hourglass.kind {
        HourglassKind::Viscous => kappa * density * wave2.sqrt() * t_eff * size / 4.0,
        HourglassKind::Stiffness => {
            let stiffness = kappa * density * wave2 * t_eff / 4.0;
            omega2 += stiffness * quad_hourglass_gram(gamma, mass);
            stiffness
        }
    };
    HexScales { size, coefficient, omega2 }
}

/// Elements per parallel task.
const BLOCK: usize = 128;

/// Tasks whose element forces are computed before they are added (bounds the memory of the
/// element forces held at once).
const ROUND: usize = 256;

/// What one element gives an evaluation.
enum Outcome<const N: usize> {
    /// Eroded earlier: nothing.
    Skipped,
    /// Eroded now.
    Eroded(Failure),
    Forces(Forces<N>),
}

/// An element's nodal forces by origin and its critical increment.
struct Forces<const N: usize> {
    hourglass: Option<[[f64; 3]; N]>,
    stress: [[f64; 3]; N],
    viscous: Option<[[f64; 3]; N]>,
    critical: f64,
}

/// A block of consecutive elements of one kind (positions `items` in their list) with the
/// slice of element states that holds theirs, from state index `base` on.
struct Piece<'s, T> {
    items: std::ops::Range<usize>,
    base: usize,
    states: &'s mut [ElementState],
    out: Vec<Result<T>>,
}

/// Cut the element states into one slice per block of [`BLOCK`] elements of a kind whose state
/// indices (`index(i)` for item i) increase, as [`System`] builds them.
fn pieces<'s, T>(states: &'s mut [ElementState], count: usize, index: &impl Fn(usize) -> usize) -> Result<Vec<Piece<'s, T>>> {
    let ranges: Vec<std::ops::Range<usize>> = (0..count.div_ceil(BLOCK)).map(|k| k * BLOCK..((k + 1) * BLOCK).min(count)).collect();
    let mut out = Vec::with_capacity(ranges.len());
    let mut rest = states;
    let mut at = 0;
    for (k, items) in ranges.iter().enumerate() {
        let base = index(items.start);
        let end = ranges.get(k + 1).map_or(at + rest.len(), |r| index(r.start));
        if base < at || end < base || end - at > rest.len() {
            return Err(Error::Internal("element states out of order".into()));
        }
        let (_, tail) = std::mem::take(&mut rest).split_at_mut(base - at);
        let (mine, tail) = tail.split_at_mut(end - base);
        out.push(Piece { items: items.clone(), base, states: mine, out: Vec::new() });
        rest = tail;
        at = end;
    }
    Ok(out)
}

/// `f(i, state)` for every element i of a kind, in parallel by blocks and a round of blocks at a
/// time; the outcomes go to `apply` in element order, so whatever it sums is summed as a
/// sequential loop would. The first error in element order stops the evaluation.
fn run<T: Send>(
    states: &mut [ElementState],
    count: usize,
    index: impl Fn(usize) -> usize + Sync,
    f: impl Fn(usize, &mut ElementState) -> Result<T> + Sync + Send,
    mut apply: impl FnMut(usize, T) -> Result<()>,
) -> Result<()> {
    let mut all = pieces::<T>(states, count, &index)?;
    for round in all.chunks_mut(ROUND) {
        fieldcraft_parallel::for_each_mut(round, |_, piece| {
            let Piece { items, base, states, out } = piece;
            *out = items
                .clone()
                .map(|i| match states.get_mut(index(i).wrapping_sub(*base)) {
                    Some(es) => f(i, es),
                    None => Err(Error::Internal("element state".into())),
                })
                .collect();
        });
        for piece in round.iter_mut() {
            for (i, outcome) in piece.items.clone().zip(std::mem::take(&mut piece.out)) {
                apply(i, outcome?)?;
            }
        }
    }
    Ok(())
}

/// Add an element's forces into the workspace and return its critical increment.
fn add<const N: usize>(ws: &mut Workspace, node_offset: &[usize], nodes: &[usize; N], f: &Forces<N>) -> f64 {
    add_into([&mut ws.stress_force, &mut ws.hourglass_force, &mut ws.viscous_force], node_offset, nodes, f)
}

/// [`add`] into the stress, hourglass and viscous force vectors given apart from the workspace.
fn add_into<const N: usize>([stress, hourglass, viscous]: [&mut [f64]; 3], node_offset: &[usize], nodes: &[usize; N], f: &Forces<N>) -> f64 {
    if let Some(h) = &f.hourglass {
        scatter(hourglass, node_offset, nodes, h);
    }
    scatter(stress, node_offset, nodes, &f.stress);
    if let Some(q) = &f.viscous {
        scatter(viscous, node_offset, nodes, q);
    }
    f.critical
}

/// One hexahedron's update and forces.
fn hexahedron(sys: &System, h: &crate::system::Hex, m: &Motion, es: &mut ElementState) -> Result<Outcome<8>> {
    let Some(mat) = sys.materials.get(h.material) else { return Ok(Outcome::Skipped) };
    if es.failed.is_some() {
        return Ok(Outcome::Skipped);
    }
    let hourglass = fieldcraft_model::Hourglass { kind: sys.hourglass, coefficient: sys.hourglass_coefficient };
    let e = Nodal::gather(sys, &h.nodes, m);
    let x_now = e.positions(0.0);
    let (mid, now) = if sys.nonlinear {
        let at = |x: &[[f64; 3]; 8]| Hex8::hex8_deformed(x).map_err(|_| inverted(h.label, m.time));
        (at(&e.positions(0.5))?, at(&x_now)?)
    } else {
        (h.kinematics, h.kinematics)
    };
    let g = mid.gradient(&e.du);
    let q = rotation_of(sys, mat, es, &g, h.label, m.time)?;
    let (d, _) = rotation::split(&g);
    let d = mechanical(d, h.thermal_rate * m.dt);
    let (rho, c) = current(mat, h.kinematics.volume, now.volume);
    // Mass scaling raises the density the dynamics see (not the one adiabatic heating uses).
    let (rho_s, c_s) = (rho * h.mass_factor, c / h.mass_factor.sqrt());
    let stiffer = match &mat.hyperelastic {
        Some(model) => {
            let mut f = h.kinematics.gradient(&e.u);
            for k in 0..3 {
                f[k][k] += 1.0;
            }
            let j = fieldcraft_fem::dense::det3(&f);
            hyperelastic(model, mat, es, &f, j, None, &d, mid.volume).map_err(|_| inverted(h.label, m.time))?
        }
        None => {
            update(mat, es, &q, &d, d[0] + d[1] + d[2], m.dt, rho, mid.volume);
            1.0
        }
    };
    if let Some(failure) = es.failed {
        return Ok(Outcome::Eroded(failure));
    }
    // Hourglass forces with the current shape vectors and size (fixed without nonlinear
    // geometry).
    let (gamma, scales) = if sys.nonlinear {
        let gamma = now.hourglass_vectors(&x_now);
        let scales = hex_scales(&now, &gamma, &h.mass, mat, rho_s, hourglass);
        (gamma, scales)
    } else {
        (h.gamma, h.rest)
    };
    let mut f = [[0.0; 3]; 8];
    let modes = if sys.hourglass == HourglassKind::Viscous { &e.v } else { &e.du };
    for (k, g) in gamma.iter().enumerate() {
        // Σ_k x_k γ_k per direction, from −0 as `Iterator::sum` starts.
        let mut rate = [-0.0f64; 3];
        for (x, gk) in modes.iter().zip(g) {
            for i in 0..3 {
                rate[i] += x[i] * gk;
            }
        }
        // Viscous: Q = C q̇; stiffness: Q accumulates k Δq.
        let generalized = match (sys.hourglass, es.hourglass.get_mut(k)) {
            (HourglassKind::Stiffness, Some(qa)) => {
                for i in 0..3 {
                    qa[i] += scales.coefficient * rate[i];
                }
                *qa
            }
            _ => rate.map(|r| scales.coefficient * r),
        };
        for (fk, gk) in f.iter_mut().zip(g) {
            for i in 0..3 {
                fk[i] += generalized[i] * gk;
            }
        }
    }
    let element =
        Element { now: &now, mid: &mid, density: rho_s, wave_speed: c_s, length: 2.0 * c_s / (stiffer * scales.omega2).sqrt(), axisym: false };
    let mut forces = element.finish(&es.point.stress, &e.v, m.bulk);
    forces.hourglass = Some(f);
    Ok(Outcome::Forces(forces))
}

/// A tetrahedron's first pass: its increment (none when it has eroded).
fn tetrahedron_increment(sys: &System, t: &crate::system::Tet, m: &Motion, state: &State) -> Result<Option<TetIncrement>> {
    if state.elements.get(t.index).is_none_or(|e| e.failed.is_some()) {
        return Ok(None);
    }
    let e = Nodal::gather(sys, &t.nodes, m);
    let (mid, now) = if sys.nonlinear {
        let at = |x: &[[f64; 3]; 4]| Tet4::tet4(x).map_err(|_| inverted(t.label, m.time));
        (at(&e.positions(0.5))?, at(&e.positions(0.0))?)
    } else {
        (t.kinematics, t.kinematics)
    };
    let g = mid.gradient(&e.du);
    Ok(Some(TetIncrement { g, mid, now, v: e.v }))
}

/// A tetrahedron's second pass: its update with the mean of its nodes' volumetric increments.
fn tetrahedron(
    sys: &System,
    t: &crate::system::Tet,
    inc: Option<&TetIncrement>,
    theta: &[f64],
    ratio: &[f64],
    m: &Motion,
    es: &mut ElementState,
) -> Result<Outcome<4>> {
    let (Some(mat), Some(inc)) = (sys.materials.get(t.material), inc) else { return Ok(Outcome::Skipped) };
    let averaged = t.nodes.iter().map(|n| theta.get(*n).copied().unwrap_or(0.0)).sum::<f64>() / 4.0;
    let q = rotation_of(sys, mat, es, &inc.g, t.label, m.time)?;
    let (d, _) = rotation::split(&inc.g);
    let thermal = t.thermal_rate * m.dt;
    let d = mechanical(d, thermal);
    let (rho, c) = current(mat, t.kinematics.volume, inc.now.volume);
    let (rho_s, c_s) = (rho * t.mass_factor, c / t.mass_factor.sqrt());
    let stiffer = match &mat.hyperelastic {
        // The average nodal pressure of a decoupled material (Bonet & Burton 1998, at finite
        // strain): each node's pressure U′(J_a) from its tetrahedra's volume ratio, the element's
        // the mean of its nodes', with the isochoric stress of its own F.
        Some(model) => {
            let u = gather(m.u, &sys.node_offset, &t.nodes);
            let mut f = t.kinematics.gradient(&u);
            for k in 0..3 {
                f[k][k] += 1.0;
            }
            let j = fieldcraft_fem::dense::det3(&f);
            let pressure = if model.is_decoupled() {
                let p: Option<f64> = t.nodes.iter().map(|n| model.volumetric(ratio.get(*n).copied().unwrap_or(1.0), false).map(|(p, _)| p)).sum();
                p.map(|p| p / 4.0)
            } else {
                None
            };
            hyperelastic(model, mat, es, &f, j, pressure, &d, inc.mid.volume).map_err(|_| inverted(t.label, m.time))?
        }
        None => {
            update(mat, es, &q, &d, averaged - 3.0 * thermal, m.dt, rho, inc.mid.volume);
            1.0
        }
    };
    if let Some(failure) = es.failed {
        return Ok(Outcome::Eroded(failure));
    }
    let omega2 = stiffer * if sys.nonlinear { frequency_bound(&inc.now, inc.now.gradient_norm(), mat.modulus, &t.mass) } else { t.omega2 };
    let element = Element { now: &inc.now, mid: &inc.mid, density: rho_s, wave_speed: c_s, length: 2.0 * c_s / omega2.sqrt(), axisym: false };
    Ok(Outcome::Forces(element.finish(&es.point.stress, &inc.v, m.bulk)))
}

struct PlaneParams<'a, const N: usize> {
    label: u32,
    material: usize,
    theory: Theory,
    rest_thickness: f64,
    rest: &'a UniformStrain<N>,
    thermal_rate: f64,
    mass_factor: f64,
}

struct PlaneUpdate<const N: usize> {
    e: Nodal<N>,
    mid: UniformStrain<N>,
    now: UniformStrain<N>,
    density: f64,
    wave_speed: f64,
    thickness: f64,
    stiffer: f64,
}

/// Shared kinematic & constitutive step for 2D continuum elements (`Quad4` and `Tri3`, plane or axisymmetric).
fn plane_step<const N: usize>(
    sys: &System,
    p: &PlaneParams<'_, N>,
    nodes: &[usize; N],
    m: &Motion,
    es: &mut ElementState,
    deformed: impl Fn(&[[f64; 3]; N], f64) -> fieldcraft_fem::Result<UniformStrain<N>>,
) -> Result<Option<PlaneUpdate<N>>> {
    let Some(mat) = sys.materials.get(p.material) else { return Ok(None) };
    if es.failed.is_some() {
        return Ok(None);
    }
    let e = Nodal::gather(sys, nodes, m);
    let x_now = e.positions(0.0);
    let x_mid = e.positions(0.5);
    let t_prev = if es.thickness > 0.0 { es.thickness } else { p.rest_thickness };
    let build = |x: &[[f64; 3]; N], t: f64| deformed(x, t).map_err(|_| inverted(p.label, m.time));
    let (mut mid, mut now) = if sys.nonlinear { (build(&x_mid, t_prev)?, build(&x_now, t_prev)?) } else { (*p.rest, *p.rest) };
    let axisym = p.theory == Theory::Axisymmetric;
    let g = if axisym { mid.axisym_gradient(&e.du) } else { mid.gradient(&e.du) };
    let q = rotation_of(sys, mat, es, &g, p.label, m.time)?;
    let (d, _) = rotation::split(&g);
    let thermal = p.thermal_rate * m.dt;
    let stiffest = mat.plane_stiffest(p.theory);
    let plane_stress = matches!(p.theory, Theory::PlaneStress { .. });
    let (rho, _) = current_with(mat.density, stiffest, p.rest.volume, now.volume);
    let (stiffer, t_now) = match &mat.hyperelastic {
        Some(model) => {
            if q != IDENTITY && es.hourglass != [[0.0; 3]; 4] {
                for h in &mut es.hourglass {
                    *h = rotation::apply(&q, h);
                }
            }
            let mut f = if axisym { p.rest.axisym_gradient(&e.u) } else { p.rest.gradient(&e.u) };
            for k in 0..3 {
                f[k][k] += 1.0;
            }
            let det2 = f[0][0] * f[1][1] - f[0][1] * f[1][0];
            if !(det2 > 0.0 && det2.is_finite()) {
                return Err(inverted(p.label, m.time));
            }
            let (lam_now, j) = if plane_stress {
                let lam_init = t_prev / p.rest_thickness;
                solve_plane_stress_lambda(model, &mut f, det2, lam_init, stiffest)
                    .map_err(|e| Error::Unstable(format!("element {} at time {:.6e}: {e}", p.label, m.time)))?
            } else if axisym {
                if !(f[2][2] > 0.0 && f[2][2].is_finite()) {
                    return Err(inverted(p.label, m.time));
                }
                (1.0, det2 * f[2][2])
            } else {
                (1.0, det2)
            };
            let t_now = if sys.nonlinear && plane_stress { p.rest_thickness * lam_now } else { p.rest_thickness };
            let t_mid = if sys.nonlinear && plane_stress { 0.5 * (t_prev + t_now) } else { p.rest_thickness };
            if sys.nonlinear && plane_stress {
                mid = build(&x_mid, t_mid)?;
                now = build(&x_now, t_now)?;
                es.thickness = t_now;
            }
            let d = mechanical(d, thermal);
            let s = hyperelastic_plane(model, stiffest, plane_stress, axisym, es, &f, j, &d, mid.volume)
                .map_err(|e| Error::Unstable(format!("element {} at time {:.6e}: {e}", p.label, m.time)))?;
            (s, t_now)
        }
        None => {
            let t_now = if plane_stress {
                let mid_area = mid.volume / t_prev;
                let (t_mid, t_next) = plane_stress_update(mat, es, &q, &d, thermal, m.dt, rho, mid_area, t_prev, sys.nonlinear)
                    .map_err(|e| Error::Unstable(format!("element {} at time {:.6e}: {e}", p.label, m.time)))?;
                if sys.nonlinear {
                    mid = build(&x_mid, t_mid)?;
                    now = build(&x_now, t_next)?;
                    es.thickness = t_next;
                }
                t_next
            } else {
                let d_mech = mechanical(d, thermal);
                update(mat, es, &q, &d_mech, d_mech[0] + d_mech[1] + d_mech[2], m.dt, rho, mid.volume);
                p.rest_thickness
            };
            (1.0, t_now)
        }
    };
    let (rho, c) = current_with(mat.density, stiffest, p.rest.volume, now.volume);
    // Mass scaling raises the density the dynamics see (not the one adiabatic heating uses).
    let (rho_s, c_s) = (rho * p.mass_factor, c / p.mass_factor.sqrt());
    Ok(Some(PlaneUpdate { e, mid, now, density: rho_s, wave_speed: c_s, thickness: t_now, stiffer }))
}

/// One 2D 4-node quadrilateral's update and forces (1-point reduced integration + hourglass control).
fn quadrilateral(sys: &System, q: &crate::system::Quad, m: &Motion, es: &mut ElementState) -> Result<Outcome<4>> {
    let axisym = q.theory == Theory::Axisymmetric;
    let params = PlaneParams {
        label: q.label,
        material: q.material,
        theory: q.theory,
        rest_thickness: q.thickness,
        rest: &q.kinematics,
        thermal_rate: q.thermal_rate,
        mass_factor: q.mass_factor,
    };
    let deformed = |x: &[[f64; 3]; 4], t: f64| if axisym { Quad4::quad4_axisym_deformed(x) } else { Quad4::quad4_deformed(x, t) };
    let Some(step) = plane_step(sys, &params, &q.nodes, m, es, deformed)? else {
        return Ok(Outcome::Skipped);
    };
    if let Some(failure) = es.failed {
        return Ok(Outcome::Eroded(failure));
    }
    let Some(mat) = sys.materials.get(q.material) else { return Ok(Outcome::Skipped) };
    let hourglass = fieldcraft_model::Hourglass { kind: sys.hourglass, coefficient: sys.hourglass_coefficient };
    let x_now = step.e.positions(0.0);
    let (gamma, scales) = if sys.nonlinear {
        let gamma = step.now.hourglass_vector(&x_now);
        let scales = if axisym {
            quad_axisym_scales(&step.now, &gamma, &q.mass, mat, step.density, hourglass)
        } else {
            quad_scales(&step.now, &gamma, &q.mass, q.theory, mat, step.density, step.thickness, hourglass)
        };
        (gamma, scales)
    } else {
        (q.gamma, q.rest)
    };
    let mut f = [[0.0; 3]; 4];
    let modes = if sys.hourglass == HourglassKind::Viscous { &step.e.v } else { &step.e.du };
    let mut rate = [-0.0f64; 2];
    for (x, gk) in modes.iter().zip(&gamma) {
        rate[0] += x[0] * gk;
        rate[1] += x[1] * gk;
    }
    let generalized = match (sys.hourglass, es.hourglass.first_mut()) {
        (HourglassKind::Stiffness, Some(qa)) => {
            qa[0] += scales.coefficient * rate[0];
            qa[1] += scales.coefficient * rate[1];
            [qa[0], qa[1]]
        }
        _ => [scales.coefficient * rate[0], scales.coefficient * rate[1]],
    };
    for (fk, gk) in f.iter_mut().zip(&gamma) {
        fk[0] += generalized[0] * gk;
        fk[1] += generalized[1] * gk;
    }
    let element = Element {
        now: &step.now,
        mid: &step.mid,
        density: step.density,
        wave_speed: step.wave_speed,
        length: 2.0 * step.wave_speed / (step.stiffer * scales.omega2).sqrt(),
        axisym,
    };
    let mut forces = element.finish(&es.point.stress, &step.e.v, m.bulk);
    forces.hourglass = Some(f);
    Ok(Outcome::Forces(forces))
}

/// One 2D 3-node constant-strain triangle's update and forces.
fn triangle(sys: &System, t: &crate::system::Tri, m: &Motion, es: &mut ElementState) -> Result<Outcome<3>> {
    let axisym = t.theory == Theory::Axisymmetric;
    let params = PlaneParams {
        label: t.label,
        material: t.material,
        theory: t.theory,
        rest_thickness: t.thickness,
        rest: &t.kinematics,
        thermal_rate: t.thermal_rate,
        mass_factor: t.mass_factor,
    };
    let deformed = |x: &[[f64; 3]; 3], thickness: f64| if axisym { Tri3::tri3_axisym(x) } else { Tri3::tri3(x, thickness) };
    let Some(step) = plane_step(sys, &params, &t.nodes, m, es, deformed)? else {
        return Ok(Outcome::Skipped);
    };
    if let Some(failure) = es.failed {
        return Ok(Outcome::Eroded(failure));
    }
    let Some(mat) = sys.materials.get(t.material) else { return Ok(Outcome::Skipped) };
    let omega2 = step.stiffer
        * if sys.nonlinear {
            if axisym {
                axisym_frequency_bound(&step.now, mat.plane_modulus(t.theory), &t.mass)
            } else {
                frequency_bound(&step.now, step.now.gradient_norm(), mat.plane_modulus(t.theory), &t.mass)
            }
        } else {
            t.omega2
        };
    let element = Element {
        now: &step.now,
        mid: &step.mid,
        density: step.density,
        wave_speed: step.wave_speed,
        length: 2.0 * step.wave_speed / omega2.sqrt(),
        axisym,
    };
    Ok(Outcome::Forces(element.finish(&es.point.stress, &step.e.v, m.bulk)))
}

/// Minimum residual norm kept when projecting the second row onto the complement of the first in
/// [`orthonormalize`], relative to the second row's norm.
const ORTHONORMAL_COLLINEAR_TOL: f64 = 1e-12; // unit-factors: relative to the second row's norm

/// Project a 3 × 3 matrix back onto SO(3) via modified Gram–Schmidt on its rows.
/// Returns `None` if either of the first two rows has a zero or non-finite norm.
fn orthonormalize(r: &Mat3) -> Option<Mat3> {
    let norm = |v: [f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let n0 = norm(r[0]);
    if n0 == 0.0 || !n0.is_finite() {
        return None;
    }
    let e0 = r[0].map(|c| c / n0);
    let proj = dot(r[1], e0);
    let r1 = [r[1][0] - proj * e0[0], r[1][1] - proj * e0[1], r[1][2] - proj * e0[2]];
    let n1 = norm(r1);
    let r1_norm = norm(r[1]);
    if n1 == 0.0 || !n1.is_finite() || !r1_norm.is_finite() || n1 <= ORTHONORMAL_COLLINEAR_TOL * r1_norm {
        return None;
    }
    let e1 = r1.map(|c| c / n1);
    let e2 = [e0[1] * e1[2] - e0[2] * e1[1], e0[2] * e1[0] - e0[0] * e1[2], e0[0] * e1[1] - e0[1] * e1[0]];
    Some([e0, e1, e2])
}

/// Advance every rotational node's SO(3) triad once per increment from its incremental spatial
/// rotation vector `Δθ` in `du`, when `sys.nonlinear` is enabled.
///
/// Kept outside [`internal_forces`] so mixed beam/shell models update each rotational node's triad
/// exactly once per time increment before element internal forces are evaluated. Returns
/// [`Error::Unstable`] if any rotational increment is non-finite or a triad degenerates.
pub fn update_rotational_triads(sys: &System, du: &[f64], state: &mut State) -> Result<()> {
    if !sys.nonlinear || state.triads.is_empty() {
        return Ok(());
    }
    for (node, triad) in state.triads.iter_mut().enumerate() {
        if let Some(roff) = sys.rot_offset(node) {
            let dtheta = [0, 1, 2].map(|k| du.get(roff + k).copied().unwrap_or(0.0));
            if !dtheta.iter().all(|c| c.is_finite()) {
                let label = sys.labels.get(node).copied().unwrap_or(0);
                return Err(Error::Unstable(format!("node {label}: non-finite rotational increment")));
            }
            if dtheta != [0.0; 3] {
                let q = rotation::exp_so3(dtheta);
                *triad = orthonormalize(&rotation::mul(&q, triad)).ok_or_else(|| {
                    let label = sys.labels.get(node).copied().unwrap_or(0);
                    Error::Unstable(format!("node {label}: degenerate rotational triad"))
                })?;
            } else if orthonormalize(triad).is_none() {
                let label = sys.labels.get(node).copied().unwrap_or(0);
                return Err(Error::Unstable(format!("node {label}: degenerate rotational triad")));
            }
        }
    }
    Ok(())
}

/// Evaluate the internal forces at the motion `m` into `ws`, updating the element states, and
/// return the smallest critical increment of the elements still in the analysis.
///
/// Call [`update_rotational_triads`] once per increment before calling this function so models
/// mixing rotational elements (shells, beams) share a single triad update per rotational node.
///
/// The elements are updated in parallel (each owns its state); their nodal forces are added in
/// element order (`hexes`, `tets`, `quads`, `tris`, `rods`, `beams`, `shells`, then `discrete`), so every
/// sum is the one of a sequential loop and the result does not depend on the number of threads.
pub fn internal_forces(sys: &System, m: &Motion, state: &mut State, ws: &mut Workspace) -> Result<f64> {
    for f in [&mut ws.stress_force, &mut ws.hourglass_force, &mut ws.viscous_force] {
        f.fill(0.0);
    }
    state.eroded.clear();
    let mut critical = f64::INFINITY;
    let elements = &mut state.elements;
    let eroded = &mut state.eroded;
    let hexes = &sys.hexes;
    run(
        elements,
        hexes.len(),
        |i| hexes.get(i).map_or(usize::MAX, |h| h.index),
        |i, es| match hexes.get(i) {
            Some(h) => hexahedron(sys, h, m, es),
            None => Ok(Outcome::Skipped),
        },
        |i, outcome| {
            let Some(h) = hexes.get(i) else { return Ok(()) };
            match outcome {
                Outcome::Skipped => {}
                Outcome::Eroded(failure) => eroded.push((h.index, failure)),
                Outcome::Forces(f) => critical = critical.min(add(ws, &sys.node_offset, &h.nodes, &f)),
            }
            Ok(())
        },
    )?;
    if !sys.tets.is_empty() {
        let tets = &sys.tets;
        // Pass 1: each tetrahedron's increment, written into its slot by blocks in parallel (a
        // vector of them per step, copied into the slots, cost a fifth of a tetrahedral step),
        // the first error in tetrahedron order returned; then each node's mean volumetric
        // increment.
        {
            let st: &State = state;
            let mut blocks: Vec<(&mut [Option<TetIncrement>], Option<Error>)> = ws.tet_increment.chunks_mut(BLOCK).map(|c| (c, None)).collect();
            fieldcraft_parallel::for_each_mut(&mut blocks, |b, (slots, failed)| {
                for (i, slot) in slots.iter_mut().enumerate() {
                    match tets.get(b * BLOCK + i).map_or(Ok(None), |t| tetrahedron_increment(sys, t, m, st)) {
                        Ok(inc) => *slot = inc,
                        Err(e) => {
                            *failed = Some(e);
                            return;
                        }
                    }
                }
            });
            if let Some(e) = blocks.into_iter().find_map(|(_, failed)| failed) {
                return Err(e);
            }
        }
        ws.theta.fill(0.0);
        ws.tet_volume.fill(0.0);
        for (t, slot) in tets.iter().zip(&ws.tet_increment) {
            let Some(inc) = slot else { continue };
            for node in t.nodes {
                if let (Some(x), Some(w)) = (ws.theta.get_mut(node), ws.tet_volume.get_mut(node)) {
                    *x += inc.mid.volume * (inc.g[0][0] + inc.g[1][1] + inc.g[2][2]);
                    *w += inc.mid.volume;
                }
            }
        }
        for (x, w) in ws.theta.iter_mut().zip(&ws.tet_volume) {
            if *w > 0.0 {
                *x /= w;
            }
        }
        if !ws.tet_ratio.is_empty() {
            ws.tet_ratio.fill(0.0);
            ws.tet_rest.fill(0.0);
            for (t, inc) in tets.iter().zip(&ws.tet_increment) {
                let Some(inc) = inc else { continue };
                for node in t.nodes {
                    if let (Some(x), Some(w)) = (ws.tet_ratio.get_mut(node), ws.tet_rest.get_mut(node)) {
                        *x += inc.now.volume;
                        *w += t.kinematics.volume;
                    }
                }
            }
            for (x, w) in ws.tet_ratio.iter_mut().zip(&ws.tet_rest) {
                *x = if *w > 0.0 { *x / w } else { 1.0 };
            }
        }
        // Pass 2: each tetrahedron's update, its forces added in tetrahedron order as they come
        // (the workspace's fields borrowed apart, so no list of them is kept).
        let elements = &mut state.elements;
        let eroded = &mut state.eroded;
        let Workspace { theta, tet_ratio, tet_increment, stress_force, hourglass_force, viscous_force, .. } = &mut *ws;
        let (theta, ratio, increments) = (&*theta, &*tet_ratio, &*tet_increment);
        run(
            elements,
            tets.len(),
            |k| tets.get(k).map_or(usize::MAX, |t| t.index),
            |k, es| match tets.get(k) {
                Some(t) => tetrahedron(sys, t, increments.get(k).and_then(Option::as_ref), theta, ratio, m, es),
                None => Ok(Outcome::Skipped),
            },
            |k, outcome| {
                match (tets.get(k), outcome) {
                    (Some(t), Outcome::Eroded(failure)) => eroded.push((t.index, failure)),
                    (Some(t), Outcome::Forces(f)) => {
                        critical =
                            critical.min(add_into([&mut *stress_force, &mut *hourglass_force, &mut *viscous_force], &sys.node_offset, &t.nodes, &f));
                    }
                    _ => {}
                }
                Ok(())
            },
        )?;
    }
    if !sys.quads.is_empty() {
        let elements = &mut state.elements;
        let eroded = &mut state.eroded;
        let quads = &sys.quads;
        run(
            elements,
            quads.len(),
            |i| quads.get(i).map_or(usize::MAX, |q| q.index),
            |i, es| match quads.get(i) {
                Some(q) => quadrilateral(sys, q, m, es),
                None => Ok(Outcome::Skipped),
            },
            |i, outcome| {
                let Some(q) = quads.get(i) else { return Ok(()) };
                match outcome {
                    Outcome::Skipped => {}
                    Outcome::Eroded(failure) => eroded.push((q.index, failure)),
                    Outcome::Forces(f) => critical = critical.min(add(ws, &sys.node_offset, &q.nodes, &f)),
                }
                Ok(())
            },
        )?;
    }
    if !sys.tris.is_empty() {
        let elements = &mut state.elements;
        let eroded = &mut state.eroded;
        let tris = &sys.tris;
        run(
            elements,
            tris.len(),
            |i| tris.get(i).map_or(usize::MAX, |t| t.index),
            |i, es| match tris.get(i) {
                Some(t) => triangle(sys, t, m, es),
                None => Ok(Outcome::Skipped),
            },
            |i, outcome| {
                let Some(t) = tris.get(i) else { return Ok(()) };
                match outcome {
                    Outcome::Skipped => {}
                    Outcome::Eroded(failure) => eroded.push((t.index, failure)),
                    Outcome::Forces(f) => critical = critical.min(add(ws, &sys.node_offset, &t.nodes, &f)),
                }
                Ok(())
            },
        )?;
    }
    for (i, r) in sys.rods.iter().enumerate() {
        if let Some(history) = state.rod_histories.get_mut(i).and_then(Option::as_mut) {
            if history.failed.iter().all(Option::is_some) {
                // Eroded: no forces.
                continue;
            }
            let mat = sys.materials.get(r.material).ok_or_else(|| Error::Internal("truss material".into()))?;
            let resp = r.plastic_forces(&sys.xyz, m.u, sys.nonlinear, r.thermal_rate * m.time, m.dt, mat, history, &mut ws.stress_force)?;
            if let Some(es) = state.elements.get_mut(r.index) {
                es.point.stress = resp.stress;
                es.strain = resp.strain;
                if let Some(failure) = points_state(es, &history.points, &history.failed, history.energy, history.plastic_work) {
                    state.eroded.push((r.index, failure));
                    continue;
                }
            }
            critical = critical.min(resp.length / mat.wave_speed);
            continue;
        }
        let (sigma, strain) = r.forces(&sys.xyz, m.u, sys.nonlinear, r.thermal_rate * m.time, &mut ws.stress_force);
        if let Some(es) = state.elements.get_mut(r.index) {
            es.point.stress = sigma;
            es.strain = strain;
        }
        if let Some(mat) = sys.materials.get(r.material) {
            critical = critical.min(r.length / mat.wave_speed);
        }
    }
    if !sys.beams.is_empty() {
        let triads = &state.triads;
        let round_size = ROUND * BLOCK;
        let mut results: Vec<Option<Result<(CorotationalResponse, f64)>>> = Vec::with_capacity(sys.beams.len().min(round_size));
        for round_start in (0..sys.beams.len()).step_by(round_size) {
            let round_end = (round_start + round_size).min(sys.beams.len());
            let round_len = round_end - round_start;
            results.clear();
            results.resize_with(round_len, || None);
            // One history per beam, or none at all when every beam is elastic.
            let mut histories = state.beam_histories.get_mut(round_start..round_end).unwrap_or_default().chunks_mut(BLOCK);
            let mut chunks: Vec<_> = results.chunks_mut(BLOCK).map(|slots| (slots, histories.next().unwrap_or_default())).collect();
            fieldcraft_parallel::for_each_mut(&mut chunks, |c, (slots, histories)| {
                let start = round_start + c * BLOCK;
                for (k, slot) in slots.iter_mut().enumerate() {
                    let Some(b) = sys.beams.get(start + k) else { continue };
                    let Some(mat) = sys.materials.get(b.material) else { continue };
                    let mut history = histories.get_mut(k).and_then(Option::as_mut);
                    if history.as_ref().is_some_and(|h| h.failed.iter().all(Option::is_some)) {
                        // Eroded: no forces.
                        continue;
                    }
                    let thermal = b.thermal_rate * m.time;
                    *slot = Some(if sys.nonlinear {
                        let x = b.nodes.map(|n| {
                            let p = sys.xyz.get(n).copied().unwrap_or_default();
                            let off = sys.trans_offset(n);
                            [0, 1, 2].map(|d| p[d] + m.u.get(off + d).copied().unwrap_or(0.0))
                        });
                        let r = b.nodes.map(|n| triads.get(n).copied().unwrap_or(IDENTITY));
                        let resp = match history.as_deref_mut() {
                            Some(h) => b.beam.corotational_section_forces(x, r, thermal, &mut |e| fibre_forces(b, mat, h, m.dt, e)),
                            None => b.beam.corotational_forces(x, r, thermal),
                        };
                        // The axial slope of N = σ A L/l is at most (E + |σ|) A L/l², against the
                        // E A/min(l, L) of the bound.
                        let most = history.map_or(0.0, |h| h.points.iter().map(|p| p.stress[0].abs()).fold(0.0, f64::max));
                        let stiffening =
                            |l: f64| if b.fibres.is_empty() { 1.0 } else { (1.0 + most / b.beam.section().young) * (b.length / l).max(1.0) };
                        resp.map_err(|e| Error::element(b.label, e)).map(|resp| {
                            let dt = b.increment(resp.current_length, sys.planar);
                            (resp, dt / stiffening(resp.current_length).sqrt())
                        })
                    } else {
                        let u_el = std::array::from_fn(|d| m.u.get(b.dofs[d]).copied().unwrap_or(0.0));
                        let resp = match history {
                            Some(h) => b.beam.small_section_forces(&u_el, thermal, &mut |e| fibre_forces(b, mat, h, m.dt, e)),
                            None => b.beam.small_forces(&u_el, thermal),
                        };
                        Ok((resp, crate::discrete::damped_increment(b.omega2 + b.link_omega2, b.link_damping)))
                    });
                }
            });
            for (b, res) in sys.beams[round_start..round_end].iter().zip(results.drain(..)) {
                let Some(res) = res else {
                    if state.elements.get(b.index).is_some_and(|e| e.failed.is_some()) {
                        continue;
                    }
                    return Err(Error::Internal("beam evaluation".into()));
                };
                let (resp, dt) = res?;
                if let Some(slot) = state.beams.get_mut(b.beam_index) {
                    *slot = resp.forces;
                }
                let mut history = state.beam_histories.get_mut(b.beam_index).and_then(Option::as_mut);
                if let Some(h) = history.as_mut() {
                    h.add_elastic_work(resp.elastic);
                }
                if let Some(es) = state.elements.get_mut(b.index) {
                    es.point.stress = resp.stress;
                    es.strain = resp.strain;
                    if let Some(h) = history
                        && let Some(failure) = points_state(es, &h.points, &h.failed, h.energy, h.plastic_work)
                    {
                        es.point.stress = [0.0; 6];
                        state.eroded.push((b.index, failure));
                        continue;
                    }
                }
                for (d, f) in b.dofs.iter().zip(resp.global_forces) {
                    if let Some(slot) = ws.stress_force.get_mut(*d) {
                        *slot += f;
                    }
                }
                critical = critical.min(dt);
            }
        }
    }
    if !sys.shells.is_empty() {
        let triads = &state.triads;
        let hourglass = Hourglass { kind: sys.hourglass, coefficient: sys.hourglass_coefficient };
        let round_size = ROUND * BLOCK;
        let mut results: Vec<Option<Result<ExplicitShellResponse>>> = Vec::with_capacity(sys.shells.len().min(round_size));
        for round_start in (0..sys.shells.len()).step_by(round_size) {
            let round_end = (round_start + round_size).min(sys.shells.len());
            let round_len = round_end - round_start;
            results.clear();
            results.resize_with(round_len, || None);
            // One history per shell, or none at all when every shell is elastic.
            let mut histories = state.shell_histories.get_mut(round_start..round_end).unwrap_or_default().chunks_mut(BLOCK);
            let mut chunks: Vec<_> = results.chunks_mut(BLOCK).map(|slots| (slots, histories.next().unwrap_or_default())).collect();
            fieldcraft_parallel::for_each_mut(&mut chunks, |c, (slots, histories)| {
                let start = round_start + c * BLOCK;
                for (k, slot) in slots.iter_mut().enumerate() {
                    let Some(s) = sys.shells.get(start + k) else { continue };
                    let nc = s.node_count;
                    let Some(mat) = sys.materials.get(s.material) else { continue };
                    let rho = mat.density * s.mass_factor;
                    let thermal = s.thermal_rate * m.time;
                    let history = histories.get_mut(k).and_then(Option::as_mut);
                    if history.as_ref().is_some_and(|h| h.failed.iter().all(Option::is_some)) {
                        // Eroded: no forces.
                        continue;
                    }
                    *slot = Some(if sys.nonlinear {
                        let mut x = [[0.0; 3]; 4];
                        let mut r = [IDENTITY; 4];
                        let mut vt = [[0.0; 3]; 4];
                        let mut vr = [[0.0; 3]; 4];
                        for i in 0..nc {
                            let n = s.nodes[i];
                            let p = sys.xyz.get(n).copied().unwrap_or_default();
                            let off = sys.trans_offset(n);
                            let roff = sys.rot_offset(n).unwrap_or(off + 3);
                            for d in 0..3 {
                                x[i][d] = p[d] + m.u.get(off + d).copied().unwrap_or(0.0);
                                vt[i][d] = m.v.get(off + d).copied().unwrap_or(0.0);
                                vr[i][d] = m.v.get(roff + d).copied().unwrap_or(0.0);
                            }
                            r[i] = triads.get(n).copied().unwrap_or(IDENTITY);
                        }
                        let (x, r, vt, vr) = (&x[..nc], &r[..nc], &vt[..nc], &vr[..nc]);
                        let (mass, rotary) = (&s.mass[..nc], &s.rotary[..nc]);
                        match history {
                            Some(h) => with_stations(mat, h, s.label, m.dt, sys.nonlinear, |section, law| {
                                s.shell.corotational_rate_forces(x, r, vt, vr, mass, rotary, rho, hourglass, thermal, section, law)
                            }),
                            None => s
                                .shell
                                .corotational_forces(x, r, vt, vr, mass, rotary, rho, hourglass, thermal)
                                .map_err(|e| Error::element(s.label, e)),
                        }
                    } else {
                        let u_el: [f64; 24] = std::array::from_fn(|d| if d < 6 * nc { m.u.get(s.dofs[d]).copied().unwrap_or(0.0) } else { 0.0 });
                        let v_el: [f64; 24] = std::array::from_fn(|d| if d < 6 * nc { m.v.get(s.dofs[d]).copied().unwrap_or(0.0) } else { 0.0 });
                        let (u_el, v_el) = (&u_el[..6 * nc], &v_el[..6 * nc]);
                        let (mass, rotary) = (&s.mass[..nc], &s.rotary[..nc]);
                        match history {
                            Some(h) => with_stations(mat, h, s.label, m.dt, sys.nonlinear, |section, law| {
                                s.shell.small_rate_forces(u_el, v_el, mass, rotary, rho, hourglass, thermal, section, law)
                            }),
                            None => s.shell.small_forces(u_el, v_el, mass, rotary, rho, hourglass, thermal).map_err(|e| Error::element(s.label, e)),
                        }
                    });
                }
            });
            for (s, res) in sys.shells[round_start..round_end].iter().zip(results.drain(..)) {
                let Some(res) = res else {
                    if state.elements.get(s.index).is_some_and(|e| e.failed.is_some()) {
                        continue;
                    }
                    return Err(Error::Internal("shell evaluation".into()));
                };
                let resp = res?;
                let history = state.shell_histories.get(s.shell_index).and_then(Option::as_ref);
                if let (Some(history), Some(es)) = (history, state.elements.get_mut(s.index))
                    && let Some(failure) = points_state(es, &history.points, &history.failed, history.energy, history.plastic_work)
                {
                    // The history has taken this increment: its strain is reported, the forces are not.
                    es.strain = resp.top_strain;
                    es.point.stress = [0.0; 6];
                    if let Some(slot) = state.shells.get_mut(s.shell_index) {
                        *slot = resp.shell_stress;
                    }
                    state.eroded.push((s.index, failure));
                    continue;
                }
                let ndofs = 6 * s.node_count;
                for (d, f) in s.dofs.iter().zip(resp.global_forces).take(ndofs) {
                    if let Some(slot) = ws.stress_force.get_mut(*d) {
                        *slot += f;
                    }
                }
                for (d, f) in s.dofs.iter().zip(resp.hourglass_forces).take(ndofs) {
                    if let Some(slot) = ws.hourglass_force.get_mut(*d) {
                        *slot += f;
                    }
                }
                if let Some(es) = state.elements.get_mut(s.index) {
                    es.point.stress = resp.top_stress;
                    es.strain = resp.top_strain;
                }
                if let Some(slot) = state.shells.get_mut(s.shell_index) {
                    *slot = resp.shell_stress;
                }
                critical = critical.min(s.with_links(resp.critical_increment));
            }
        }
    }
    let spring_u = spring_displacements(sys, state, m.u)?;
    for l in &sys.discrete.links {
        l.forces(&sys.xyz, &spring_u, m.v, sys.nonlinear, &mut ws.stress_force, &mut ws.viscous_force);
    }
    if let Some((dt, _)) = &sys.discrete_increment {
        critical = critical.min(*dt);
    }
    Ok(critical)
}

/// A rotational spring reads a node's orientation up to this angle, 162 degrees (0.9 π).
const MAX_SPRING_ROTATION: f64 = 0.9 * std::f64::consts::PI;

/// The displacements the springs read. With nonlinear geometry in 3D a rotational degree of
/// freedom holds the sum of its node's rotation increments, which is not the orientation:
/// rotations about different axes do not add, so a node turned about X, then Y, then back about X
/// and Z would leave a spring loaded at its reference orientation. A spring reads the rotation
/// vector of the node's triad instead, the same `rotation` the results report. That vector is
/// continuous only below a half turn (past it the principal value jumps from +π to −π and the
/// spring would change sign), so a node with a spring that turns past [`MAX_SPRING_ROTATION`] is an
/// [`Error::Unstable`]. A 2D model turns about Z only, where the sum of the increments is the
/// angle: it is read as it is, as are the displacements without rotational springs or without
/// nonlinear geometry.
fn spring_displacements<'a>(sys: &System, state: &State, u: &'a [f64]) -> Result<std::borrow::Cow<'a, [f64]>> {
    if !sys.nonlinear || sys.planar || sys.discrete.rotational_spring_nodes.is_empty() {
        return Ok(std::borrow::Cow::Borrowed(u));
    }
    let mut out = u.to_vec();
    for &node in &sys.discrete.rotational_spring_nodes {
        let (Some(roff), Some(triad)) = (sys.rot_offset(node), state.triads.get(node)) else { continue };
        let vector = rotation::log_so3(triad);
        let angle = vector.iter().map(|c| c * c).sum::<f64>().sqrt();
        if !(angle <= MAX_SPRING_ROTATION) {
            let label = sys.labels.get(node).copied().unwrap_or(0);
            return Err(Error::Unstable(format!(
                "node {label} has a rotational spring and turned {:.0} degrees from its reference orientation: a spring reads the orientation only below {:.0} degrees",
                angle.to_degrees(),
                MAX_SPRING_ROTATION.to_degrees()
            )));
        }
        for (k, value) in vector.into_iter().enumerate() {
            if let Some(slot) = out.get_mut(roff + k) {
                *slot = value;
            }
        }
    }
    Ok(std::borrow::Cow::Owned(out))
}

/// A tetrahedron's increment between the two passes: the gradient of its displacement increment,
/// its midpoint and current kinematics, and its nodal velocities.
#[derive(Debug, Clone, Copy)]
struct TetIncrement {
    g: Mat3,
    mid: Tet4,
    now: Tet4,
    v: [[f64; 3]; 4],
}

/// What the continuum elements share once their stress is known.
struct Element<'a, const N: usize> {
    now: &'a UniformStrain<N>,
    mid: &'a UniformStrain<N>,
    density: f64,
    wave_speed: f64,
    length: f64,
    axisym: bool,
}

impl<const N: usize> Element<'_, N> {
    /// The stress and bulk viscosity forces and the critical increment.
    fn finish(&self, sigma: &[f64; 6], v: &[[f64; 3]; N], bulk: &BulkViscosity) -> Forces<N> {
        let rate = if self.axisym { self.mid.axisym_divergence(v) } else { self.mid.divergence(v) };
        let q = bulk_pressure(rate, self.density, self.length, self.wave_speed, bulk);
        Forces {
            hourglass: None,
            stress: if self.axisym { self.now.axisym_forces(sigma) } else { self.now.forces(sigma) },
            viscous: (q != 0.0).then(|| if self.axisym { self.now.axisym_pressure_forces(q) } else { self.now.pressure_forces(q) }),
            critical: critical_increment(rate, self.length, self.wave_speed, bulk),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{
        Flow, PointState, State, j2_plane_stress, orthonormalize, shell_softens_too_fast, shell_station, spring_displacements, station_density,
        update_rotational_triads,
    };
    use crate::Error;
    use crate::system::System;
    use fieldcraft_fem::plasticity::J2;
    use fieldcraft_fem::rotation::{self, IDENTITY};
    use fieldcraft_model::{
        BeamProfile, BeamTheory, Elastic, ElementKind, ExplicitDynamic, Hardening, Material, Model, Plastic, Procedure, Section, SectionKind, Set,
        Step,
    };

    /// Down to the steepest table a shell takes, the plane-stress tangent is no larger than the elastic stiffness in
    /// any direction of the stress; past it, it is larger in equal biaxial stress.
    #[test]
    fn the_tangent_of_a_softening_shell_stays_under_the_elastic_one() {
        let young = 1.0e4;
        let table = |h: f64| Flow::Table(vec![(0.0, 1000.0), (0.01, 1000.0 + 0.01 * h)]);
        for poisson in [-0.9, 0.0, 0.3, 0.49] {
            let steepest = 0.25 * young / (1.0 - poisson);
            assert!(!shell_softens_too_fast(&table(500.0), young, poisson));
            assert!(!shell_softens_too_fast(&table(-0.99 * steepest), young, poisson));
            assert!(shell_softens_too_fast(&table(-1.01 * steepest), young, poisson));
            // The tangent over the elastic stiffness along the flow, for principal stresses in the proportion of `turn`.
            let ratio = |h: f64, turn: f64| {
                let (s1, s2) = (libm::cos(turn), libm::sin(turn));
                let equivalent = (s1 * s1 - s1 * s2 + s2 * s2).sqrt();
                let a = [(s1 - 0.5 * s2) / equivalent, (s2 - 0.5 * s1) / equivalent];
                let along = young / (1.0 - poisson * poisson) * (a[0] * a[0] + 2.0 * poisson * a[0] * a[1] + a[1] * a[1]);
                h / (h + along)
            };
            for k in 0..360 {
                let r = ratio(-steepest, f64::from(k).to_radians());
                assert!(r.abs() <= 1.0 + 1e-12, "{poisson}, {k}: {r}");
            }
            assert!(ratio(-1.05 * steepest, std::f64::consts::FRAC_PI_4) < -1.0, "{poisson}");
        }
    }

    #[test]
    fn orthonormalize_returns_none_on_degenerate_or_non_finite_matrix() {
        assert!(orthonormalize(&IDENTITY).is_some());
        assert!(orthonormalize(&[[0.0; 3]; 3]).is_none());
        let collinear = [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        assert!(orthonormalize(&collinear).is_none());
        let collinear_diag = [[1.0, 1.0, 1.0], [2.0, 2.0, 2.0], [0.0, 0.0, 1.0]];
        assert!(orthonormalize(&collinear_diag).is_none());
        let nan_mat = [[f64::NAN, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        assert!(orthonormalize(&nan_mat).is_none());
    }

    /// Mass is kept: density times the volume ratio, elastic and thermal, is the reference density.
    #[test]
    fn a_shell_station_thins_out_with_its_elastic_and_thermal_volume() {
        let (rho, bulk) = (7.8e-9, 1.5e5);
        assert_eq!(station_density(rho, bulk, &[0.0; 6], 0.0), rho);
        for (s, thermal) in [([300.0, 150.0, 0.0, 40.0, 0.0, 0.0], 0.0), ([0.0; 6], 0.02), ([-300.0, 90.0, 0.0, 0.0, 0.0, 0.0], 0.02)] {
            let volume = libm::exp((s[0] + s[1] + s[2]) / (3.0 * bulk)) * libm::exp(thermal).powi(3);
            let mass = station_density(rho, bulk, &s, thermal) * volume;
            assert!((mass - rho).abs() < 1e-12 * rho, "{s:?}, {thermal}: {mass}");
        }
    }

    /// The plastic work of a station heats the mass there is: χ W / (ρ c), at the density its thermal strain leaves under
    /// nonlinear geometry, and at the reference density under linear geometry.
    #[test]
    fn a_warm_shell_station_heats_at_its_thinner_density() {
        let (density, specific_heat, share) = (7.8e-9, 4.5e8, 0.9);
        let mut m = Model::default();
        for (label, xyz) in (1u32..).zip([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]) {
            m.set_node(label, xyz).unwrap();
        }
        m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
        let plastic = Plastic::JohnsonCook {
            a: 250.0,
            b: 500.0,
            n: 0.3,
            c: 0.0,
            m: 1.0,
            reference_strain_rate: 1.0,
            room_temperature: 293.0,
            melt_temperature: 1793.0,
            specific_heat: Some(specific_heat),
            taylor_quinney: share,
        };
        let elastic = Some(Elastic::Isotropic { young: 2.0e5, poisson: 0.3 });
        m.add_material("Steel", Material { elastic, plastic: Some(plastic), density: Some(density), ..Material::default() }).unwrap();
        let kind = SectionKind::Shell { thickness: 0.1, offset: 0.0, points: 3 };
        let formulation = fieldcraft_model::Formulation { integration: fieldcraft_model::Integration::Reduced, ..Default::default() };
        m.add_section("Skin", Section { set: "all".into(), material: "Steel".into(), kind, formulation, reference_point: None }).unwrap();
        let ed = ExplicitDynamic::new(1.0e-4);
        m.add_step(Step::new("Run", Procedure::ExplicitDynamic(ed.clone())), None).unwrap();
        let sys = System::new(&m, &m.resolve().unwrap(), m.step("Run").unwrap(), &ed, &crate::Limits::default()).unwrap();
        let thermal = 0.02;
        for (nonlinear, thinner) in [(true, libm::exp(-3.0 * thermal)), (false, 1.0)] {
            let mut point = PointState::new(293.0);
            let (mut failed, mut energy, mut work) = (None, 0.0, 0.0);
            let d = [0.01, 0.0, 0.0];
            shell_station(&sys.materials[0], &mut point, &mut failed, d, 1e-3, 1.0, &mut energy, &mut work, nonlinear, thermal, [[0.0; 3]; 3])
                .unwrap();
            let want = share * work / (density * thinner * specific_heat);
            assert!(work > 0.0 && ((point.temperature - 293.0) / want - 1.0).abs() < 1e-9, "{point:?} against {want}");
        }
    }

    /// A yielding plane-stress point takes strain increments however small (a slow run on a fine
    /// mesh): the residual it can reach is the round-off of its stress, not of the increment.
    #[test]
    fn plane_stress_yields_under_tiny_increments() {
        let elastic = Elastic::Isotropic { young: 2.0e5, poisson: 0.3 };
        let (lambda_2mu, ratio) = (2.0e5 * 0.7 / (1.3 * 0.4), 0.3 / 0.7);
        for modulus in [0.0, 2000.0] {
            let plastic = Plastic::Bilinear { yield_stress: 200.0, hardening_modulus: modulus, hardening: Hardening::Isotropic };
            let j2 = J2::from_model(&elastic, Some(&plastic), None).unwrap();
            for d in [[1.0, 0.5, 0.3], [0.2, -1.0, 0.1], [1.0, 1.0, 0.0], [-0.4, 0.3, 1.0]] {
                let mut point = PointState::new(0.0);
                let mut go = |size: f64| {
                    let [x, y, g] = d.map(|c| c * size);
                    j2_plane_stress(&j2, &mut point, x, y, g, -ratio * (x + y), lambda_2mu, 1.0, 1.0).unwrap();
                };
                for _ in 0..4 {
                    go(2.0e-3);
                }
                for size in [1.0e-7, 1.0e-8, 1.0e-10, 1.0e-13] {
                    for _ in 0..100 {
                        go(size);
                    }
                }
                let s = point.stress;
                let mises = (s[0] * s[0] - s[0] * s[1] + s[1] * s[1] + 3.0 * s[3] * s[3]).sqrt();
                let flow = 200.0 + modulus * point.plastic_strain;
                assert!((mises - flow).abs() < 1.0e-8 * flow, "{d:?}, H = {modulus}: {mises} against {flow}");
            }
        }
    }

    /// A beam with its own orientation takes it as its local y axis in the explicit system; one
    /// without keeps its section's.
    #[test]
    fn an_explicit_beam_takes_its_own_orientation() {
        let mut m = Model::default();
        for (label, xyz) in [(1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]), (3, [0.0, 1.0, 0.0]), (4, [1.0, 1.0, 0.0])] {
            m.set_node(label, xyz).unwrap();
        }
        m.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
        m.set_element(2, ElementKind::Beam2, vec![3, 4]).unwrap();
        m.set_beam_orientation(2, [0.0, 0.0, 2.0]).unwrap();
        m.add_set("all", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
        m.add_material(
            "Steel",
            Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
        )
        .unwrap();
        m.add_section(
            "Bar",
            Section {
                set: "all".into(),
                material: "Steel".into(),
                kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.02, height: 0.04 }, orientation: [0.0, 1.0, 0.0] },
                formulation: fieldcraft_model::Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        let ed = ExplicitDynamic::new(1.0e-4);
        m.add_step(Step::new("Run", Procedure::ExplicitDynamic(ed.clone())), None).unwrap();
        let resolved = m.resolve().unwrap();
        let sys = System::new(&m, &resolved, m.step("Run").unwrap(), &ed, &crate::Limits::default()).unwrap();
        let local_y = |label: u32| sys.beams.iter().find(|b| b.label == label).map(|b| b.beam.axes()[1]);
        assert_eq!(local_y(1), Some([0.0, 1.0, 0.0]), "the section's");
        assert_eq!(local_y(2), Some([0.0, 0.0, 1.0]), "its own, made unit");
    }

    #[test]
    fn update_rotational_triads_reports_unstable_on_non_finite_increment_or_degenerate_triad() {
        let mut m = Model::default();
        let _ = m.set_node(1, [0.0, 0.0, 0.0]);
        let _ = m.set_node(2, [1.0, 0.0, 0.0]);
        let _ = m.set_element(1, ElementKind::Beam2, vec![1, 2]);
        let _ = m.add_set("all", Set { elements: vec![1], ..Set::default() });
        let _ = m.add_material(
            "Steel",
            Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
        );
        let _ = m.add_section(
            "Bar",
            Section {
                set: "all".into(),
                material: "Steel".into(),
                kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.02, height: 0.04 }, orientation: [0.0, 1.0, 0.0] },
                formulation: fieldcraft_model::Formulation { beam_theory: BeamTheory::Timoshenko, ..Default::default() },
                reference_point: None,
            },
        );
        let mut ed = ExplicitDynamic::new(1.0e-4);
        ed.nonlinear_geometry = true;
        let _ = m.add_step(Step::new("Run", Procedure::ExplicitDynamic(ed.clone())), None);
        let resolved = m.resolve().unwrap();
        let step = m.step("Run").unwrap();
        let sys = System::new(&m, &resolved, step, &ed, &crate::Limits::default()).unwrap();
        let roff = sys.rot_offset(1).unwrap();
        let mut state = State::new(&sys);
        let mut du = vec![0.0; sys.dofs()];
        du[roff] = f64::NAN;
        assert!(matches!(update_rotational_triads(&sys, &du, &mut state), Err(Error::Unstable(_))));

        // A degenerate triad also raises Error::Unstable instead of resetting to IDENTITY,
        // both with a nonzero increment and with a zero increment.
        let mut state = State::new(&sys);
        state.triads[1] = [[0.0; 3]; 3];
        let mut du = vec![0.0; sys.dofs()];
        du[roff] = 0.01;
        assert!(matches!(update_rotational_triads(&sys, &du, &mut state), Err(Error::Unstable(_))));

        let zero_du = vec![0.0; sys.dofs()];
        assert!(matches!(update_rotational_triads(&sys, &zero_du, &mut state), Err(Error::Unstable(_))));
    }

    /// A rotational spring of a node under nonlinear geometry reads the orientation of the node's
    /// triad (the `rotation` result), not the sum of its rotation increments; the translations and a
    /// model without rotational springs are read as they are.
    #[test]
    fn rotational_springs_read_the_triad_not_the_summed_increments() {
        let mut m = Model::default();
        let _ = m.set_node(1, [0.0, 0.0, 0.0]);
        let _ = m.set_node(2, [1.0, 0.0, 0.0]);
        let _ = m.set_element(1, ElementKind::Beam2, vec![1, 2]);
        let _ = m.add_set("all", Set { elements: vec![1], ..Set::default() });
        let _ = m.add_material(
            "Steel",
            Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
        );
        let _ = m.add_section(
            "Bar",
            Section {
                set: "all".into(),
                material: "Steel".into(),
                kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.02, height: 0.04 }, orientation: [0.0, 1.0, 0.0] },
                formulation: fieldcraft_model::Formulation { beam_theory: BeamTheory::Timoshenko, ..Default::default() },
                reference_point: None,
            },
        );
        let mut ed = ExplicitDynamic::new(1.0e-4);
        ed.nonlinear_geometry = true;
        let _ = m.add_step(Step::new("Run", Procedure::ExplicitDynamic(ed.clone())), None);
        let resolved = m.resolve().unwrap();
        let step = m.step("Run").unwrap();
        let mut sys = System::new(&m, &resolved, step, &ed, &crate::Limits::default()).unwrap();
        let roff = sys.rot_offset(1).unwrap();
        let mut state = State::new(&sys);
        let triad = rotation::exp_so3([0.3, -0.2, 0.1]);
        state.triads[1] = triad;
        let mut u = vec![0.0; sys.dofs()];
        u[roff] = 5.0;
        u[roff - 3] = 0.25;
        assert_eq!(spring_displacements(&sys, &state, &u).unwrap()[roff], 5.0, "no rotational spring: read as is");
        sys.discrete.rotational_spring_nodes = vec![1];
        let read = spring_displacements(&sys, &state, &u).unwrap();
        let want = rotation::log_so3(&triad);
        for k in 0..3 {
            assert!((read[roff + k] - want[k]).abs() < 1e-12, "axis {k}: {} vs {}", read[roff + k], want[k]);
        }
        assert_eq!(read[roff - 3], 0.25, "translations are not touched");
        // Past 162 degrees the principal rotation vector would jump from +π to −π: the spring is refused, not flipped.
        state.triads[1] = rotation::exp_so3([0.0, 0.0, 2.7]);
        assert!(spring_displacements(&sys, &state, &u).is_ok());
        state.triads[1] = rotation::exp_so3([0.0, 0.0, 2.9]);
        assert!(matches!(spring_displacements(&sys, &state, &u), Err(Error::Unstable(_))));
        state.triads[1] = rotation::exp_so3([0.0, 0.0, 3.1]);
        assert!(matches!(spring_displacements(&sys, &state, &u), Err(Error::Unstable(_))));
    }
}
