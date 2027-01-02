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
//! **Equation of state** ([`fieldcraft_model::Eos`]): the pressure of a solid, plane strain or
//! axisymmetric element comes from its volume and its internal energy, solved together at each
//! increment, with the deviatoric stress from the hypoelastic(–plastic) law above. The work of
//! the bulk viscosity heats the element, so the state behind a shock is the one of the
//! Rankine–Hugoniot conditions. The wave speed and the critical increment follow the isentropic
//! bulk modulus where it is above the one at the start.
//!
//! **Programmed burn** ([`crate::system::Burn`]): in a step that lights its explosives, the
//! pressure of the detonation products is multiplied by the burnt share of the element, the larger
//! of the part the front has swept (between the times it reaches the element's first and last
//! node) and (1 − V)/(1 − V_CJ) (M. L. Wilkins, *Computer Simulation of Dynamic Phenomena*, Springer
//! 1999, on burning by time and by volume). The second lets the front advance under the pressure
//! behind it: with the first alone the pressure piles up in the cells ahead. It is not kept when
//! the element expands again before the front is there, so noise cannot light an explosive.
//!
//! **Erosion** (G. R. Johnson, R. A. Stryk, Int. J. Impact Eng. 5:411–421, 1987; T. Belytschko,
//! J. I. Lin, ibid. 5:111–127, 1987): an element whose material point fails (damage 1) or
//! reaches its material's erosion plastic strain is removed: it carries no stress from then on,
//! its nodes keep their mass and momentum, and its internal energy at that moment is reported.

use fieldcraft_fem::beam::BeamForces;
use fieldcraft_fem::constitutive::MaterialModel;
use fieldcraft_fem::material::stress;
use fieldcraft_fem::plane::Theory;
use fieldcraft_fem::plasticity::{Increment, PointState};
use fieldcraft_fem::rotation::{self, IDENTITY, Mat3, Polar};
use fieldcraft_fem::shell::{ExplicitShellResponse, ShellStress};
use fieldcraft_fem::uniform::{Hex8, Quad4, Tet4, Tri3, UniformStrain};
use fieldcraft_model::{BulkViscosity, Eos, EosTerms, Hourglass, HourglassKind, StressRate};

use crate::system::{Burn, Material, System};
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
    /// Per node, for tetrahedra of a hyperelastic material or an equation of state: the current
    /// and the rest volume of its tetrahedra, then their ratio.
    tet_ratio: Vec<f64>,
    tet_rest: Vec<f64>,
    /// Per tetrahedron (in [`System::tets`] order): its increment between the two passes.
    tet_increment: Vec<Option<TetIncrement>>,
}

impl Workspace {
    pub fn new(sys: &System) -> Workspace {
        let n = sys.labels.len();
        let dofs = sys.dofs();
        let hyper_tets = sys.tets.iter().any(|t| sys.materials.get(t.material).is_some_and(|m| m.hyperelastic.is_some() || m.eos.is_some()));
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

/// What an equation of state follows in an element.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EosState {
    /// The volume over the rest volume.
    pub volume: f64,
    /// Its latest change.
    change: f64,
    /// Internal energy per rest volume.
    pub energy: f64,
    /// The bulk viscosity pressure of the latest evaluation, whose work heats the material.
    viscous: f64,
    /// Whether its pressure stopped at the tension limit in the latest increment.
    limited: bool,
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
    /// With an equation of state only.
    pub eos: Option<EosState>,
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
        {
            if let Some(slot) = info.get_mut(index) {
                *slot = (m, t);
            }
        }
        let elements = info
            .into_iter()
            .enumerate()
            .map(|(i, (m, thickness))| {
                let material = sys.materials.get(m);
                let j2 = material.and_then(|m| m.j2.as_ref());
                let temperature = j2.map_or(0.0, |j| j.initial_temperature());
                let mut point = PointState::new(temperature);
                // It starts under the pressure of its reference density and starting energy; an
                // explosive still to be lit has none.
                let eos = material.and_then(|m| m.eos.as_ref().map(|e| (e, m.density)));
                let unlit = sys.burns.get(i).is_some_and(Option::is_some);
                if !unlit && let Some((p, _)) = eos.and_then(|(e, density)| e.initial_state(density)) {
                    for s in point.stress.iter_mut().take(3) {
                        *s = -p;
                    }
                }
                ElementState {
                    eos: eos.map(|(e, _)| EosState { volume: 1.0, change: 0.0, energy: e.initial_energy(), viscous: 0.0, limited: false }),
                    has_temperature: j2.is_some_and(|j| j.is_temperature_dependent()),
                    point,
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
        State { elements, eroded: Vec::new(), triads, beams, shells }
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
        if es.point.damage >= 1.0 {
            es.failed = Some(Failure::Damage);
        } else if mat.erosion.is_some_and(|e| es.point.plastic_strain >= e) {
            es.failed = Some(Failure::PlasticStrain);
        }
    }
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
    accumulate(mat, es, &before, d, vol, &inc, volume);
}

/// The stress work over an increment that took the stress from `before` to the point's,
/// ½(σ_n + σ_{n+1}) : Δε, with the volumetric strain `vol` the stress took; the strain and the
/// plastic work; then erosion.
fn accumulate(mat: &Material, es: &mut ElementState, before: &[f64; 6], d: &[f64; 6], vol: f64, inc: &Increment, volume: f64) {
    let shift = (d[0] + d[1] + d[2] - vol) / 3.0;
    let mut work = 0.0;
    for k in 0..6 {
        let dk = if k < 3 { d[k] - shift } else { d[k] };
        work += 0.5 * (before[k] + es.point.stress[k]) * dk;
        es.strain[k] += dk;
    }
    es.energy += work * volume;
    es.plastic_work += inc.plastic_work * volume;
    check_erosion(mat, es);
}

/// An equation of state at one volume, as far as an explosive has burnt.
struct Pushing {
    /// What the whole material would push with, and what it pushes with.
    products: EosTerms,
    terms: EosTerms,
    /// The relative volume at which the explosive has burnt, while its compression burns it.
    pressed: Option<f64>,
}

impl Pushing {
    fn at(eos: &Eos, density: f64, ratio: f64, burn: Option<(&Burn, f64)>) -> Option<Pushing> {
        let products = eos.terms(density, ratio)?;
        let (terms, pressed) = match burn {
            Some((burn, time)) => {
                let (share, pressed) = burn.share(time, ratio);
                (products.scaled(share), pressed.then_some(burn.volume))
            }
            None => (products, None),
        };
        Some(Pushing { products, terms, pressed })
    }

    fn bulk_modulus(&self, ratio: f64, energy: f64, pressure: f64) -> f64 {
        // The burnt share grows with the compression too.
        let burning = self.pressed.map_or(0.0, |volume| ratio * self.products.pressure(energy) / (1.0 - volume));
        self.terms.bulk_modulus(energy, pressure) + burning
    }
}

/// [`update`] for a material whose pressure comes from an equation of state, now at `ratio` times
/// its rest volume. The energy per rest volume takes the work of the deviatoric stress and of the
/// pressure, E₁ = E₀ + w_dev − ½(p₀ + p₁) ΔV, and p = f(V) + g(V) E is linear in it, so both are
/// solved in closed form (M. L. Wilkins, *Computer Simulation of Dynamic Phenomena*, Springer 1999;
/// docs/solvers/literature.md, B6). The bulk viscosity's work follows once it is known
/// ([`viscous_heating`]). The J2 update runs with the volumetric strain that gives p₁, so damage
/// sees the equation's triaxiality. `halfway` is the element's volume halfway through the increment, over its rest
/// volume: the strain increment is measured on it. `own_change` is the element's own volume change over its rest volume,
/// where `ratio` is an average over its neighbours: the forces work on the element's own.
/// `burn` holds how much of an explosive pushes yet.
///
/// Returns how much stiffer the element is than its material at the start: the ratio of the
/// isentropic bulk moduli, at least 1 (it bounds the ratio of the moduli with shear too). `None`
/// where the equation of state has no pressure.
#[allow(clippy::too_many_arguments)]
fn update_with_eos(
    mat: &Material,
    eos: &Eos,
    burn: Option<(&Burn, f64)>,
    es: &mut ElementState,
    q: &Mat3,
    d: &[f64; 6],
    vol: f64,
    ratio: f64,
    own_change: Option<f64>,
    halfway: f64,
    dt: f64,
    density: f64,
    volume: f64,
) -> Option<f64> {
    let j2 = mat.j2.as_ref()?;
    let state = es.eos?;
    let pushing = Pushing::at(eos, mat.density, ratio, burn)?;
    let terms = &pushing.terms;
    rotate_state(es, q);
    let before = es.point.stress;
    let old = -(before[0] + before[1] + before[2]) / 3.0;
    // The work of the deviatoric stress, which the pressure does not change.
    let mut trial = es.point;
    j2.update(&mut trial, d, 0.0, dt, density);
    let mean = (d[0] + d[1] + d[2]) / 3.0;
    let deviator = [d[0] - mean, d[1] - mean, d[2] - mean, d[3], d[4], d[5]];
    let shear_work: f64 = before.iter().zip(&trial.stress).zip(&deviator).map(|((a, b), dk)| 0.5 * (a + b) * dk).sum();
    let change = own_change.unwrap_or(ratio - state.volume);
    let given = state.energy + shear_work * halfway - 0.5 * old * change;
    // The limit holds where the pressure at the energy it leaves would be below it, whether or not the equation without
    // a limit has a solution.
    let divisor = 1.0 + 0.5 * terms.thermal * change;
    let at_limit = eos.tension_limit().filter(|limit| stops_at_limit(terms.pressure(given + 0.5 * limit * change), *limit, divisor));
    let limited = at_limit.is_some();
    let pressure = match at_limit {
        Some(limit) => -limit,
        None => {
            if !(divisor > 0.0 && divisor.is_finite()) {
                return None;
            }
            terms.pressure(given) / divisor
        }
    };
    let energy = given - 0.5 * pressure * change;
    // A capped pressure does not change with the volume: its tangent is zero, and the element keeps its starting stiffness.
    let modulus = if limited { 0.0 } else { pushing.bulk_modulus(ratio, energy, pressure) };
    // A negative modulus is a state the material cannot be in: refused, not stiffened. At zero, where the pressure does
    // not change with the volume or an explosive has expanded before it burns, the element keeps its starting stiffness too.
    if !(pressure.is_finite() && energy.is_finite() && (limited || (modulus.is_finite() && modulus >= 0.0))) {
        return None;
    }
    let inc = j2.update(&mut es.point, d, (old - pressure) / j2.bulk, dt, density);
    accumulate(mat, es, &before, d, vol, &inc, volume);
    es.eos = Some(EosState { volume: ratio, change, energy, viscous: state.viscous, limited });
    Some((modulus / j2.bulk).max(1.0))
}

/// Whether the pressure stops at the tension limit: `candidate` is the one at the energy the limit leaves, and `divisor`
/// that of the equation without a limit, which has no solution unless it is positive. On the limit itself both give the
/// same pressure where there are two.
fn stops_at_limit(candidate: f64, limit: f64, divisor: f64) -> bool {
    candidate < -limit || (candidate == -limit && !(divisor > 0.0))
}

/// The work of the bulk viscosity pressure over the latest increment, which heats a material with
/// an equation of state (the shock heating of the Rankine–Hugoniot conditions). The viscosity's forces work on the
/// element's own volume change: `own`, over its rest volume, where the material's is an average over the neighbours.
fn viscous_heating(es: &mut ElementState, viscous: f64, own: Option<f64>) {
    if let Some(state) = &mut es.eos {
        state.energy -= 0.5 * (state.viscous + viscous) * own.unwrap_or(state.change);
        state.viscous = viscous;
    }
}

/// Refuses a state that the viscosity's heat took out of the equation of state, as [`update_with_eos`] does
/// before it: a run may end on this increment.
fn check_heated(mat: &Material, burn: Option<(&Burn, f64)>, es: &ElementState, label: u32, time: f64) -> Result<()> {
    let (Some(eos), Some(state)) = (&mat.eos, es.eos) else { return Ok(()) };
    let holds = Pushing::at(eos, mat.density, state.volume, burn).is_some_and(|pushing| {
        let pressure = pushing.terms.pressure(state.energy);
        let modulus = pushing.bulk_modulus(state.volume, state.energy, pressure);
        // On the limit itself too where the increment stopped there: the equation without it may have no solution.
        let limited = eos.tension_limit().is_some_and(|limit| pressure < -limit || (state.limited && pressure == -limit));
        pressure.is_finite() && (limited || (modulus.is_finite() && modulus >= 0.0))
    });
    if holds { Ok(()) } else { Err(beyond_eos(label, time, mat, state.volume)) }
}

/// An element of a material with an equation of state that has no pressure at its volume.
fn beyond_eos(label: u32, time: f64, mat: &Material, ratio: f64) -> Error {
    Error::Unstable(format!(
        "element {label} at time {time:.6e}: material `{}` was brought to {ratio:.3} of its volume, beyond its equation of state",
        mat.name
    ))
}

/// Relative stress residual tolerance for scalar plane-stress root finding (`~1e3 * f64::EPSILON`).
const PLANE_STRESS_STRESS_TOL: f64 = 1e-12; // unit-factors: dimensionless relative stress residual tolerance
/// Strain-bracket collapse tolerance near `f64::EPSILON`.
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
    let tol = PLANE_STRESS_STRESS_TOL * scale;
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
        if best_s.stress[2].abs() <= tol || (xb - xa).abs() <= PLANE_STRESS_STEP_TOL * (1.0 + best_x.abs()) {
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
    let (rho_s, mut c_s) = (rho * h.mass_factor, c / h.mass_factor.sqrt());
    let stiffer = match (&mat.hyperelastic, &mat.eos) {
        (Some(model), _) => {
            let mut f = h.kinematics.gradient(&e.u);
            for k in 0..3 {
                f[k][k] += 1.0;
            }
            let j = fieldcraft_fem::dense::det3(&f);
            hyperelastic(model, mat, es, &f, j, None, &d, mid.volume).map_err(|_| inverted(h.label, m.time))?
        }
        (None, Some(eos)) => {
            let (ratio, halfway) = (now.volume / h.kinematics.volume, mid.volume / h.kinematics.volume);
            let stiffer =
                update_with_eos(mat, eos, sys.burn(h.index, m.time), es, &q, &d, d[0] + d[1] + d[2], ratio, None, halfway, m.dt, rho, mid.volume)
                    .ok_or_else(|| beyond_eos(h.label, m.time, mat, ratio))?;
            c_s *= stiffer.sqrt();
            stiffer
        }
        (None, None) => {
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
    let element = Element {
        now: &now,
        mid: &mid,
        density: rho_s,
        wave_speed: c_s,
        length: 2.0 * c_s / (stiffer * scales.omega2).sqrt(),
        axisym: false,
        own_change: None,
    };
    let mut forces = element.finish(es, &e.v, m.bulk);
    check_heated(mat, sys.burn(h.index, m.time), es, h.label, m.time)?;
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
    let (rho_s, mut c_s) = (rho * t.mass_factor, c / t.mass_factor.sqrt());
    // Its own volume change and its volume halfway, over its rest volume: what its forces work on.
    let halfway = inc.mid.volume / t.kinematics.volume;
    let own_change = (inc.g[0][0] + inc.g[1][1] + inc.g[2][2]) * halfway;
    let stiffer = match (&mat.hyperelastic, &mat.eos) {
        // The average nodal pressure of a decoupled material (Bonet & Burton 1998, at finite
        // strain): each node's pressure U′(J_a) from its tetrahedra's volume ratio, the element's
        // the mean of its nodes', with the isochoric stress of its own F.
        (Some(model), _) => {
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
        // The volume ratio is averaged at the nodes as the volumetric strain is.
        (None, Some(eos)) => {
            let ratio = t.nodes.iter().map(|n| ratio.get(*n).copied().unwrap_or(1.0)).sum::<f64>() / 4.0;
            let stiffer = update_with_eos(
                mat,
                eos,
                sys.burn(t.index, m.time),
                es,
                &q,
                &d,
                averaged,
                ratio,
                Some(own_change),
                halfway,
                m.dt,
                rho,
                inc.mid.volume,
            )
            .ok_or_else(|| beyond_eos(t.label, m.time, mat, ratio))?;
            c_s *= stiffer.sqrt();
            stiffer
        }
        (None, None) => {
            update(mat, es, &q, &d, averaged - 3.0 * thermal, m.dt, rho, inc.mid.volume);
            1.0
        }
    };
    if let Some(failure) = es.failed {
        return Ok(Outcome::Eroded(failure));
    }
    let omega2 = stiffer * if sys.nonlinear { frequency_bound(&inc.now, inc.now.gradient_norm(), mat.modulus, &t.mass) } else { t.omega2 };
    let element = Element {
        now: &inc.now,
        mid: &inc.mid,
        density: rho_s,
        wave_speed: c_s,
        length: 2.0 * c_s / omega2.sqrt(),
        axisym: false,
        own_change: Some(own_change),
    };
    let forces = element.finish(es, &inc.v, m.bulk);
    check_heated(mat, sys.burn(t.index, m.time), es, t.label, m.time)?;
    Ok(Outcome::Forces(forces))
}

struct PlaneParams<'a, const N: usize> {
    label: u32,
    index: usize,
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
    let (stiffer, t_now) = match (&mat.hyperelastic, &mat.eos) {
        (Some(model), _) => {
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
        (None, Some(eos)) => {
            let d = mechanical(d, thermal);
            let (ratio, halfway) = (now.volume / p.rest.volume, mid.volume / p.rest.volume);
            let stiffer =
                update_with_eos(mat, eos, sys.burn(p.index, m.time), es, &q, &d, d[0] + d[1] + d[2], ratio, None, halfway, m.dt, rho, mid.volume)
                    .ok_or_else(|| beyond_eos(p.label, m.time, mat, ratio))?;
            (stiffer, p.rest_thickness)
        }
        (None, None) => {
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
    let c = if mat.eos.is_some() { c * stiffer.sqrt() } else { c };
    let (rho_s, c_s) = (rho * p.mass_factor, c / p.mass_factor.sqrt());
    Ok(Some(PlaneUpdate { e, mid, now, density: rho_s, wave_speed: c_s, thickness: t_now, stiffer }))
}

/// One 2D 4-node quadrilateral's update and forces (1-point reduced integration + hourglass control).
fn quadrilateral(sys: &System, q: &crate::system::Quad, m: &Motion, es: &mut ElementState) -> Result<Outcome<4>> {
    let axisym = q.theory == Theory::Axisymmetric;
    let params = PlaneParams {
        label: q.label,
        index: q.index,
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
        own_change: None,
    };
    let mut forces = element.finish(es, &step.e.v, m.bulk);
    check_heated(mat, sys.burn(q.index, m.time), es, q.label, m.time)?;
    forces.hourglass = Some(f);
    Ok(Outcome::Forces(forces))
}

/// One 2D 3-node constant-strain triangle's update and forces.
fn triangle(sys: &System, t: &crate::system::Tri, m: &Motion, es: &mut ElementState) -> Result<Outcome<3>> {
    let axisym = t.theory == Theory::Axisymmetric;
    let params = PlaneParams {
        label: t.label,
        index: t.index,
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
        own_change: None,
    };
    let forces = element.finish(es, &step.e.v, m.bulk);
    check_heated(mat, sys.burn(t.index, m.time), es, t.label, m.time)?;
    Ok(Outcome::Forces(forces))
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
    for r in &sys.rods {
        let (sigma, strain) = r.forces(&sys.xyz, m.u, sys.nonlinear, &mut ws.stress_force);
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
        let mut results: Vec<Option<Result<(fieldcraft_fem::beam::CorotationalResponse, f64)>>> = Vec::with_capacity(sys.beams.len().min(round_size));
        for round_start in (0..sys.beams.len()).step_by(round_size) {
            let round_end = (round_start + round_size).min(sys.beams.len());
            let round_len = round_end - round_start;
            results.clear();
            results.resize_with(round_len, || None);
            let mut chunks: Vec<&mut [Option<Result<(fieldcraft_fem::beam::CorotationalResponse, f64)>>]> = results.chunks_mut(BLOCK).collect();
            fieldcraft_parallel::for_each_mut(&mut chunks, |c, slots| {
                let start = round_start + c * BLOCK;
                for (k, slot) in slots.iter_mut().enumerate() {
                    let Some(b) = sys.beams.get(start + k) else { continue };
                    *slot = Some(if sys.nonlinear {
                        let x = b.nodes.map(|n| {
                            let p = sys.xyz.get(n).copied().unwrap_or_default();
                            let off = sys.trans_offset(n);
                            [0, 1, 2].map(|d| p[d] + m.u.get(off + d).copied().unwrap_or(0.0))
                        });
                        let r = b.nodes.map(|n| triads.get(n).copied().unwrap_or(IDENTITY));
                        b.beam
                            .corotational_forces(x, r)
                            .map_err(|e| Error::element(b.label, e))
                            .map(|resp| (resp, b.increment(resp.current_length, sys.planar)))
                    } else {
                        let u_el = std::array::from_fn(|d| m.u.get(b.dofs[d]).copied().unwrap_or(0.0));
                        let resp = b.beam.small_forces(&u_el);
                        Ok((resp, crate::discrete::damped_increment(b.omega2 + b.link_omega2, b.link_damping)))
                    });
                }
            });
            for (b, res) in sys.beams[round_start..round_end].iter().zip(results.drain(..)) {
                let (resp, dt) = res.ok_or_else(|| Error::Internal("beam evaluation".into()))??;
                for (d, f) in b.dofs.iter().zip(resp.global_forces) {
                    if let Some(slot) = ws.stress_force.get_mut(*d) {
                        *slot += f;
                    }
                }
                if let Some(es) = state.elements.get_mut(b.index) {
                    es.point.stress = resp.stress;
                    es.strain = resp.strain;
                }
                if let Some(slot) = state.beams.get_mut(b.beam_index) {
                    *slot = resp.forces;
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
            let mut chunks: Vec<&mut [Option<Result<ExplicitShellResponse>>]> = results.chunks_mut(BLOCK).collect();
            fieldcraft_parallel::for_each_mut(&mut chunks, |c, slots| {
                let start = round_start + c * BLOCK;
                for (k, slot) in slots.iter_mut().enumerate() {
                    let Some(s) = sys.shells.get(start + k) else { continue };
                    let nc = s.node_count;
                    let rho = sys.materials.get(s.material).map_or(0.0, |mat| mat.density) * s.mass_factor;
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
                        s.shell
                            .corotational_forces(&x[..nc], &r[..nc], &vt[..nc], &vr[..nc], &s.mass[..nc], &s.rotary[..nc], rho, hourglass)
                            .map_err(|e| Error::element(s.label, e))
                    } else {
                        let u_el: [f64; 24] = std::array::from_fn(|d| if d < 6 * nc { m.u.get(s.dofs[d]).copied().unwrap_or(0.0) } else { 0.0 });
                        let v_el: [f64; 24] = std::array::from_fn(|d| if d < 6 * nc { m.v.get(s.dofs[d]).copied().unwrap_or(0.0) } else { 0.0 });
                        s.shell
                            .small_forces(&u_el[..6 * nc], &v_el[..6 * nc], &s.mass[..nc], &s.rotary[..nc], rho, hourglass)
                            .map_err(|e| Error::element(s.label, e))
                    });
                }
            });
            for (s, res) in sys.shells[round_start..round_end].iter().zip(results.drain(..)) {
                let resp = res.ok_or_else(|| Error::Internal("shell evaluation".into()))??;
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
    /// Its own volume change in the increment over its rest volume, where its material follows an averaged one.
    own_change: Option<f64>,
}

impl<const N: usize> Element<'_, N> {
    /// The stress and bulk viscosity forces and the critical increment; the viscosity heats an
    /// equation of state.
    fn finish(&self, es: &mut ElementState, v: &[[f64; 3]; N], bulk: &BulkViscosity) -> Forces<N> {
        let rate = if self.axisym { self.mid.axisym_divergence(v) } else { self.mid.divergence(v) };
        let q = bulk_pressure(rate, self.density, self.length, self.wave_speed, bulk);
        viscous_heating(es, q, self.own_change);
        let sigma = &es.point.stress;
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
        ElementState, EosState, Motion, Pushing, State, check_heated, hexahedron, orthonormalize, spring_displacements, stops_at_limit,
        update_rotational_triads, viscous_heating,
    };
    use crate::Error;
    use crate::system::{Burn, System};
    use fieldcraft_fem::rotation::{self, IDENTITY};
    use fieldcraft_model::{
        BeamProfile, BeamTheory, BulkViscosity, Elastic, ElementKind, Eos, ExplicitDynamic, Material, Model, Procedure, Section, SectionKind, Set,
        Step,
    };

    /// From V = 1 to 2 in one increment the pressure and the energy of this fluid both stay zero, which is its limit, and
    /// the equation without the limit has no solution there (its divisor is −1).
    #[test]
    fn a_state_on_the_tension_limit_needs_no_other_solution() {
        let fluid = Eos::Polynomial { c0: 0.0, c1: 1e6, c2: 4e6, c3: 4e6, c4: -4.0, c5: 0.0, c6: 0.0, initial_energy: 0.0, tension_limit: Some(0.0) };
        let terms = fluid.terms(1.0, 2.0).unwrap();
        let divisor = 1.0 + 0.5 * terms.thermal;
        assert_eq!((terms.pressure(0.0), divisor), (0.0, -1.0));
        assert!(stops_at_limit(terms.pressure(0.0), 0.0, divisor));
        // Where the equation has a solution it gives the same pressure, and its modulus.
        assert!(!stops_at_limit(0.0, 0.0, 1.0) && stops_at_limit(-1.0, 0.0, 1.0) && !stops_at_limit(1.0, 0.0, -1.0));
    }

    /// The step of a unit cube of `eos`, of density 1 and shear modulus `shear`, without viscosity.
    fn cube(eos: Eos, shear: f64) -> System {
        let mut m = Model::default();
        for (label, xyz) in (1u32..).zip([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]) {
            m.set_node(label, xyz.map(f64::from)).unwrap();
        }
        m.set_element(1, ElementKind::Hex8, (1..=8).collect()).unwrap();
        m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
        let elastic = (shear > 0.0).then_some(Elastic::Isotropic { young: 2.0 * shear, poisson: 0.0 });
        m.add_material("Stuff", Material { elastic, eos: Some(eos), density: Some(1.0), ..Material::default() }).unwrap();
        let formulation = fieldcraft_model::Formulation { integration: fieldcraft_model::Integration::Reduced, ..Default::default() };
        let section = Section { set: "all".into(), material: "Stuff".into(), kind: SectionKind::Solid {}, formulation, reference_point: None };
        m.add_section("Solid", section).unwrap();
        let mut ed = ExplicitDynamic::new(1.0);
        ed.nonlinear_geometry = true;
        m.add_step(Step::new("Run", Procedure::ExplicitDynamic(ed.clone())), None).unwrap();
        System::new(&m, &m.resolve().unwrap(), m.step("Run").unwrap(), &ed, &crate::Limits::default()).unwrap()
    }

    /// The cube's state once its edges are `stretch` times as long, after one increment.
    fn stretched(sys: &System, stretch: [f64; 3]) -> crate::Result<ElementState> {
        let mut u = vec![0.0; sys.dofs()];
        for (x, at) in sys.xyz.iter().zip(&sys.node_offset) {
            for k in 0..3 {
                u[at + k] = x[k] * (stretch[k] - 1.0);
            }
        }
        let motion = Motion { u: &u, du: &u, v: &u, dt: 1.0, time: 1.0, bulk: &BulkViscosity { linear: 0.0, quadratic: 0.0 } };
        let mut state = State::new(sys).elements.remove(0);
        hexahedron(sys, &sys.hexes[0], &motion, &mut state).map(|_| state)
    }

    fn fluid(c1: f64, c2: f64, c4: f64, tension_limit: Option<f64>) -> Eos {
        Eos::Polynomial { c0: 0.0, c1, c2, c3: 0.0, c4, c5: 0.0, c6: 0.0, initial_energy: 0.0, tension_limit }
    }

    /// Edges of 2, ½ and 1 leave the volume, which is 1.125 halfway, where the strain increments are ±⅔ and the
    /// stresses end at ±4/3 for a shear modulus of 1: the deviatoric work is 1.125 · 8/9 = 1, and is all the energy.
    #[test]
    fn the_equation_takes_the_shear_work_at_the_volume_halfway() {
        let state = stretched(&cube(fluid(1.0, 0.0, 1.0, None), 1.0), [2.0, 0.5, 1.0]).unwrap();
        let energy = state.eos.unwrap().energy;
        assert!((energy - 1.0).abs() < 1e-12 && (state.energy - 1.0).abs() < 1e-12, "{energy} {}", state.energy);
    }

    /// From V = 1 to 2 in one increment the pressure stays at its limit, 0, where the equation without the limit has no
    /// solution and a negative modulus: the element's check after the viscosity takes the limit too.
    #[test]
    fn an_element_on_the_tension_limit_is_not_refused_after_its_heating() {
        let state = stretched(&cube(fluid(1e6, 1.9e6, -4.0, Some(0.0)), 0.0), [2.0, 1.0, 1.0]).unwrap();
        assert_eq!((state.point.stress[0], state.eos.unwrap().energy), (0.0, 0.0));
    }

    /// The viscosity heats an element by its own volume change, −½ (q₀ + q₁) ΔV: one that is pressed beside a neighbour that
    /// grows gains energy, though the volume their material takes, the average of the two, grows.
    #[test]
    fn the_viscosity_heats_an_element_by_its_own_volume_change() {
        let sys = cube(fluid(1e6, 0.0, 0.0, None), 0.0);
        for (own, energy) in [(Some(-0.2), 0.4), (Some(0.3), -0.6), (None, -0.2)] {
            let mut state = State::new(&sys).elements.remove(0);
            state.eos = Some(EosState { volume: 1.1, change: 0.1, energy: 0.0, viscous: 1.0, limited: false });
            viscous_heating(&mut state, 3.0, own);
            let after = state.eos.unwrap();
            assert!((after.energy - energy).abs() < 1e-15 && after.viscous == 3.0, "{own:?}: {after:?}");
        }
    }

    /// With a C₂ of 2·10⁶ the pressure at twice the volume is the limit itself. An element's volume is that only to
    /// round-off, so the state is given: it holds where the increment stopped at the limit, and not by its modulus, −5·10⁵.
    #[test]
    fn a_state_on_the_tension_limit_itself_holds_where_the_increment_stopped_there() {
        let sys = cube(fluid(1e6, 2e6, -4.0, Some(0.0)), 0.0);
        let mut state = State::new(&sys).elements.remove(0);
        for limited in [true, false] {
            state.eos = Some(EosState { volume: 2.0, change: 1.0, energy: 0.0, viscous: 0.0, limited });
            assert_eq!(check_heated(&sys.materials[0], None, &state, 1, 1.0).is_ok(), limited);
        }
    }

    /// Products of a constant γ of 3 (p = 2E/V, 1/8 at V = 1) that burn as they are pressed to V = 3/4. Ahead of the front
    /// the least compression burns (1 − V)/(1/4) of them, a modulus of 4/8; an expanded explosive has none, and a burnt
    /// one the products' γp alone.
    #[test]
    fn an_explosive_at_rest_has_the_modulus_of_its_first_compression() {
        let eos = Eos::Jwl { a: 0.0, b: 0.0, r1: 1.0, r2: 1.0, omega: 2.0, initial_energy: 0.0625 };
        let burn = Burn { start: 1.0, end: 2.0, volume: 0.75 };
        let modulus = |time: f64, ratio: f64| {
            let pushing = Pushing::at(&eos, 1.0, ratio, Some((&burn, time))).unwrap();
            pushing.bulk_modulus(ratio, 0.0625, pushing.terms.pressure(0.0625))
        };
        assert!((modulus(0.0, 1.0) - 0.5).abs() < 1e-12 && (modulus(0.0, 1.0 - 1e-7) - 0.5).abs() < 1e-5);
        assert_eq!(modulus(0.0, 1.01), 0.0);
        assert!((modulus(3.0, 1.0) - 0.375).abs() < 1e-12 && (modulus(3.0, 0.75) - 0.5).abs() < 1e-12);
    }

    /// The check after the viscosity's heat reads what an explosive pushes with yet: products without energy have no
    /// stable state once burnt, and hold nothing back before the front comes.
    #[test]
    fn an_explosive_the_front_has_not_reached_is_checked_without_its_products() {
        let mut sys = cube(fluid(1.0, 0.0, 0.0, None), 0.0);
        sys.materials[0].eos = Some(Eos::Jwl { a: 0.0, b: 0.0, r1: 1.0, r2: 1.0, omega: 2.0, initial_energy: 0.0625 });
        let burn = Burn { start: 1.0, end: 2.0, volume: 0.75 };
        let mut state = State::new(&sys).elements.remove(0);
        state.eos = Some(EosState { volume: 1.01, change: 0.01, energy: -0.01, viscous: 0.0, limited: false });
        for (time, holds) in [(0.0, true), (3.0, false)] {
            assert_eq!(check_heated(&sys.materials[0], Some((&burn, time)), &state, 1, time).is_ok(), holds, "{time}");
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
