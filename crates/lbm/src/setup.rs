//! From a fluid step of the model to lattice units: the grid, the time step, the relaxation
//! times, and the checks that keep the scheme in its stable and accurate range.
//!
//! # Units (Krüger et al. 2017, ch. 7)
//! Lattice units take the spacing `Δx`, the time step `Δt` and the fluid's density `ρ₀` as 1. A
//! velocity converts by `Δx/Δt`, a kinematic viscosity by `Δx²/Δt`, an acceleration by `Δx/Δt²`,
//! a pressure by `ρ₀ Δx²/Δt²` and a force by `ρ₀ Δx⁴/Δt²`. The lattice viscosity fixes the
//! symmetric relaxation time, `ν = c_s² (τ⁺ − ½)` with `c_s² = 1/3`.
//!
//! # Time step
//! Unless the step gives one, `Δt` is the largest that keeps the characteristic lattice velocity
//! at [`TARGET_LATTICE_VELOCITY`] (Mach 0.087: the weakly compressible error is O(Ma²)) and
//! `τ⁺` at most [`AUTO_TAU_MAX`] (beyond it the scheme only gets less accurate in time). The
//! characteristic velocity is the largest of the inlet and wall velocities, the initial velocity,
//! `√(2 Δp / ρ)` across pressure faces and, for a driving acceleration `a`, the smaller of the
//! viscous plane-channel peak `a H² / (8 ν)` (H the box's smallest extent) and the free-fall speed
//! `√(2 a L)` (L its largest). With a viscosity table both take its thinnest viscosity: the
//! fastest flow, and the smallest τ⁺.
//!
//! # Limits
//! A run is refused, naming the numbers and what to change, when the lattice Mach number of the
//! characteristic velocity exceeds [`MAX_MACH`] (the scheme is weakly compressible and loses
//! stability toward Ma ≈ 0.5), when `τ⁺ < `[`MIN_TAU`] (the grid cannot resolve this viscosity at
//! this velocity; linear stability analysis, Lallemand & Luo 2000, shows the stable velocity range
//! shrinks to nothing as τ → ½), when the multiple-relaxation-time collision's lattice viscosity is below
//! [`crate::mrt::MIN_VISCOSITY`] (linearly unstable at rest), or when the lattice acceleration exceeds
//! [`MAX_LATTICE_ACCELERATION`].
//! While running, a lattice speed above [`MAX_LATTICE_SPEED`] or a non-finite or non-positive
//! density stops the run with [`crate::Error::Unstable`].
//! A two-relaxation-time run whose characteristic lattice velocity is past [`TRT_STREAM_LIMIT`] `(τ⁺ − ½)` is warned about at Λ = 3/16;
//! at any other Λ the setup warns that the stream limit is not established for it.

use fieldcraft_mesh::surface::BoundarySurface;
pub use fieldcraft_model::GHOST_LAYERS;
use fieldcraft_model::fluid_zones::DEFAULT_FAN_RELAXATION;
use fieldcraft_model::units::kelvin_above;
use fieldcraft_model::{
    BoxFace, Collision, Directional, FaceCondition, FluidDomain, HrrSigma, Model, Outflow, Procedure, REFINEMENT_MARGIN, RefinementBox, Resistance,
    SurfaceCondition, TemperatureDependent, ThermalCondition, Turbulence, WallModel, WallTreatment,
};

use crate::rheology::{Rheology, ViscosityTable, shear_rate_at_stress};
use crate::voxel::Grid;
use crate::{Error, Limits, Result};

/// The characteristic lattice velocity the automatic time step aims at.
pub const TARGET_LATTICE_VELOCITY: f64 = 0.05;
/// The largest symmetric relaxation time the automatic time step allows.
pub const AUTO_TAU_MAX: f64 = 1.0;
/// The largest lattice Mach number `u Δt / (Δx c_s)` of the characteristic velocity.
pub const MAX_MACH: f64 = 0.3;
/// The smallest symmetric relaxation time τ⁺.
pub const MIN_TAU: f64 = 0.505;
/// The smallest τ⁺ of the fluid itself with a subgrid model, or the Spalart–Allmaras model with
/// its wall law and the regularised or hybrid collision (not on resolved walls, where its ν_t is
/// 0): the eddy viscosity raises each sheared cell's own relaxation time
/// above it, which is what lets a coarse grid hold a fast
/// flow (a cell Reynolds number of 90 is τ⁺ ≈ 0.503 at lattice speed 0.1).
pub const MIN_TAU_TURBULENT: f64 = 0.5001;
/// The largest lattice acceleration `a Δt² / Δx`.
pub const MAX_LATTICE_ACCELERATION: f64 = 0.01;
/// A lattice speed above this during a run means it went unstable (Mach 0.87).
pub const MAX_LATTICE_SPEED: f64 = 0.5;
/// Below this τ⁺ the regularized collision is warned about: on the flow-past sample's 2.5 mm grid
/// it ran at τ⁺ 0.508 and went unstable at 0.5075, the reflecting inlet and outlet failing
/// (`docs/manual/fluid/collision.md`).
pub const REGULARIZED_TAU_LIMIT: f64 = 0.508;

/// The largest Smagorinsky constant a step takes: well past the 0.1 to 0.2 in use, where the
/// eddy viscosity would swamp the flow.
pub const MAX_SMAGORINSKY: f64 = 0.5;

/// The range of turbulent Prandtl numbers a step takes (0.85 to 0.9 is usual for air and water).
pub const TURBULENT_PRANDTL: std::ops::RangeInclusive<f64> = 0.1..=10.0;
/// The range of Van Driest's damping constant A⁺ a step takes (26 is Van Driest's; 25 to 30 is
/// usual).
pub const VAN_DRIEST: std::ops::RangeInclusive<f64> = 1.0..=100.0;

/// The range of the Spalart–Allmaras inflow ratio ν̃/ν.
pub const SA_INFLOW_RATIO: std::ops::RangeInclusive<f64> = 0.0..=100.0;
/// The default two-relaxation-time parameter Λ: bounce-back walls exactly halfway between cells
/// (Ginzburg, Verhaeghe & d'Humières 2008).
pub const DEFAULT_MAGIC: f64 = 3.0 / 16.0;
/// The smallest growth-free stream speed over τ⁺ − ½ of the two-relaxation-time collision at Λ = 3/16,
/// over the sampled directions, measured on this scheme; unpublished. A uniform stream of lattice speed
/// |u| ≤ TRT_STREAM_LIMIT (τ⁺ − ½) is linearly stable in every sampled direction, a cell Reynolds number
/// |u| Δx/ν of 3 × this (16.8). The limit is found by a von Neumann analysis of the collision (Sterling &
/// Chen 1996; Wissocq, Sagaut & Boussuge 2019, App. B.2). The smallest onset, 5.606, is a long wave beside
/// the staggered mode k = π e_y, for a stream along (1, 0.437, 0.01); it is rounded down. The value rests on
/// a search over the stream's direction, so it is sampled, not a proof. Along (1, 1, 0) the limit is 6.18 and
/// along a lattice axis 24.5 (`docs/manual/fluid/collision.md`, `tests/trt_stability.rs`); the axis-aligned
/// analysis it extends is Wissocq & Sagaut (2022, Sec. 7.8).
pub const TRT_STREAM_LIMIT: f64 = 5.6;
/// The thermal lattice's two-relaxation-time parameter `Λ_T = (τ_T⁺ − ½)(τ_T⁻ − ½)` (#629). With
/// `Λ_T` fixed a steady temperature field, its anti-bounce-back walls included, does not depend
/// on `τ_T`, so neither do the local wall heat fluxes. At 1/12 the heat an anti-bounce-back link
/// takes from a conducting field is fourth-order accurate (a harmonic temperature along a flat
/// held wall: 8.1e-4, 5.0e-5, 3.2e-6 of the flux on 8, 16, 32 cells per wavelength, against
/// second order and 1.3e-2 on 16 cells at 1/6 or 2.5e-2 at 1/4), and the wall-flux study of the
/// de Vahl Davis cavity in `tests/thermal.rs` (`local_wall_heat_flux_with_two_relaxation_times`,
/// `docs/manual/fluid/collision.md`) finds the cavity's local wall fluxes within 0.2 % of the reference
/// on 64 cells at every `τ_T`. Below `τ_T = ½ + √Λ_T` (0.79) the scalar lattice keeps a single
/// relaxation time ([`thermal_magic`]).
pub const THERMAL_MAGIC: f64 = 1.0 / 12.0;
/// Lattice Mach number threshold above which compressibility error becomes visible (`MACH_WARNING`).
pub const MACH_WARNING_THRESHOLD: f64 = 0.1;
/// A lattice Mach number above this (with its round-off) is warned about: the compressibility
/// error, of order Ma², becomes visible.
pub(crate) const MACH_WARNING: f64 = MACH_WARNING_THRESHOLD + 1e-12; // unit-factors: a Mach number, with its round-off
/// Thermal relaxation time `τ_T = 4 α_lat + ½` above which heat diffuses fast over a single
/// step (`α_lat > 3/8`, twice [`AUTO_TAU_MAX`]) and transients are coarse in time; `Setup::new`
/// warns so the user can lower `time_step` if following a transient.
pub(crate) const THERMAL_TAU_WARNING: f64 = 2.0;

pub(crate) fn laminar_or_eddy_min_tau(eddy: bool) -> f64 {
    if eddy { MIN_TAU_TURBULENT } else { MIN_TAU }
}

pub(crate) fn mrt_min_tau() -> f64 {
    3.0 * crate::mrt::MIN_VISCOSITY + 0.5
}

pub(crate) fn mrt_stream_min_tau() -> f64 {
    3.0 * crate::mrt::MIN_VISCOSITY_AT_MACH_0_1 + 0.5
}

pub(crate) fn base_min_tau(collision: Collision, eddy: bool, rheology: bool) -> f64 {
    let floor = if rheology { MIN_TAU } else { laminar_or_eddy_min_tau(eddy) };
    if collision == Collision::Mrt { floor.max(mrt_min_tau()) } else { floor }
}

pub(crate) fn has_velocity_inlet(domain: &FluidDomain) -> bool {
    BoxFace::ALL.iter().any(|f| matches!(domain.faces.get(*f), FaceCondition::Velocity { .. }))
}

pub(crate) fn has_uniform_pressure_outlet(domain: &FluidDomain) -> bool {
    BoxFace::ALL.iter().any(|f| matches!(domain.faces.get(*f), FaceCondition::Pressure { outflow: Outflow::Uniform, .. }))
}

pub(crate) fn mrt_near_stream_limit(collision: Collision, smallest_tau: f64) -> bool {
    collision == Collision::Mrt && smallest_tau < mrt_stream_min_tau()
}

pub(crate) fn regularized_near_limit(collision: Collision, smallest_tau: f64) -> bool {
    smallest_tau < REGULARIZED_TAU_LIMIT && collision.is_regularized()
}

pub(crate) fn trt_inlet_near_half(domain: &FluidDomain, collision: Collision, smallest_tau: f64) -> bool {
    smallest_tau < MIN_TAU && collision == Collision::Trt && domain.free_surface.is_none() && has_velocity_inlet(domain)
}

pub(crate) fn mrt_inlet_outlet_near_half(domain: &FluidDomain, collision: Collision, smallest_tau: f64) -> bool {
    smallest_tau < MIN_TAU
        && collision == Collision::Mrt
        && domain.free_surface.is_none()
        && has_velocity_inlet(domain)
        && has_uniform_pressure_outlet(domain)
}

/// The surface of an obstacle body and the persistent name of each of its faces (by the
/// triangles' face tags); prepared by the caller from the geometry.
#[derive(Debug, Clone)]
pub struct Obstacle {
    pub body: String,
    pub surface: BoundarySurface,
    /// Face names by tag; tags without a name are called `face0`, `face1`, ….
    pub faces: Vec<String>,
    /// The exact surface of each face by tag, when known (an imported surface has none): the
    /// cells near a curved face are decided by it, not by the chords of its triangles
    /// ([`crate::voxel::decide_near_curved`]).
    pub exact: Vec<Option<fieldcraft_mesh::tet::geometry::AnalyticSurface>>,
}

/// An obstacle of the domain as the run sees it.
#[derive(Debug, Clone, PartialEq)]
pub struct ObstacleFaces {
    /// The obstacle's index in the caller's obstacle list.
    pub index: usize,
    /// Every face tag's name.
    pub names: Vec<String>,
    /// Every face tag's wall velocity in lattice units (zero for walls at rest).
    pub velocities: Vec<[f64; 3]>,
    /// Every face tag's thermal condition (fluxes in lattice units); adiabatic without heat.
    pub thermal: Vec<ThermalCondition>,
}

/// Heat in the fluid, in lattice units: a D3Q7 scalar lattice for the temperature
/// (`flow::ThermalState`).
///
/// **The lattice's temperatures are the model's kelvin less [`ThermalSetup::zero`], the fluid
/// domain's `temperature_zero`**: 0 °C, or for a model from before SI storage the zero of the
/// system it was typed in (0 K for m-kg-s-N-Pa, 0 °F for in-lbf-s-psi). The scheme's walls are
/// not invariant under a shift of the temperature scale (a wall's bounce-back carries `T u`),
/// and before SI storage the lattice ran on the numbers as typed: this keeps every model's
/// results as they were, and how a model is shown never changes them. (A change of the scale's
/// step, °F against K, only scales the lattice's temperatures, which the scheme is invariant
/// under to round-off.) Single precision (the frames, the GPU backend) keeps the differences that
/// drive the heat.
#[derive(Debug, Clone, PartialEq)]
pub struct ThermalSetup {
    /// The scalar lattice's antisymmetric relaxation time, which sets its diffusivity
    /// `(τ_T − ½) / 4`.
    pub tau: f64,
    /// Its two-relaxation-time parameter `Λ_T` ([`thermal_magic`]): the symmetric relaxation
    /// time is `½ + Λ_T / (τ_T − ½)`.
    pub magic: f64,
    /// The fluid's thermal diffusivity k / (ρ c), model units.
    pub diffusivity: f64,
    /// The fluid's specific heat, in J/(kg K), when the solve was prepared.
    pub specific_heat: f64,
    pub initial_temperature: f64,
    /// The temperature, in kelvin, the lattice's 0 stands for (see above).
    pub zero: f64,
    /// `−β g` in lattice units: the buoyant acceleration per temperature above the initial one.
    pub buoyancy: [f64; 3],
    /// The box faces' conditions (fluxes in lattice units: temperature per step through a face).
    pub faces: [ThermalCondition; 6],
    /// Power per lattice heat flow (a temperature per step through one cell face): ρ c Δx³ / Δt.
    pub heat_scale: f64,
    /// The fluid's lattice conductivity, its lattice diffusivity `(τ_T − ½) / 4`.
    pub conductivity: f64,
    /// The obstacles that conduct heat.
    pub solids: Vec<SolidSetup>,
    /// The thermal interface layers between them.
    pub contacts: Vec<ContactSetup>,
    /// Melting and freezing of the fluid, when its material has a phase change.
    pub phase: Option<PhaseSetup>,
}

/// The fluid's phase change in the lattice's temperatures (`flow::Phase`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PhaseSetup {
    /// The latent heat over the specific heat, `L / c` (a temperature difference).
    pub latent: f64,
    /// The solidus and the liquidus, in the lattice's temperatures.
    pub solidus: f64,
    pub liquidus: f64,
}

/// A thermal interface layer between two conducting solids, in the fluid's lattice heat units
/// (`crate::conduction`).
#[derive(Debug, Clone, PartialEq)]
pub struct ContactSetup {
    /// The two solids (indices into [`ThermalSetup::solids`]).
    pub solids: [usize; 2],
    /// Its resistance across one cell face, `R (ρ c)_f Δx / Δt` (the inverse of a lattice
    /// conductance: a layer one cell thick of lattice conductivity k has 1 / k).
    pub resistance: f64,
}

impl ThermalSetup {
    /// The symmetric relaxation time `τ_T⁺ = ½ + Λ_T / (τ_T − ½)`.
    pub fn tau_plus(&self) -> f64 {
        0.5 + self.magic / (self.tau - 0.5)
    }
}

/// The thermal lattice's `Λ_T` at relaxation time `tau` (`τ_T⁻`, which sets the diffusivity):
/// [`THERMAL_MAGIC`], or `(τ_T − ½)²`, a single relaxation time, when that is smaller. A fixed
/// `Λ_T` makes the symmetric relaxation time `½ + Λ_T / (τ_T − ½)` grow without bound as `τ_T`
/// approaches ½, and a von Neumann analysis of the D3Q7 lattice with its linear equilibrium
/// finds such a slowly relaxing symmetric part unstable from lattice speeds of 0.02–0.03 at
/// `τ_T` 0.505–0.51, where a single relaxation time holds 0.25. With `τ_T⁺` at most `τ_T` the
/// lattice holds at least 0.25 at every `τ_T` (0.36 from `τ_T` 0.7), well above the characteristic speeds a run
/// is allowed ([`MAX_MACH`]). The single relaxation time's wall error grows with its
/// `Λ_T = (τ_T − ½)²`, so below the switch it is smaller than at [`THERMAL_MAGIC`].
pub fn thermal_magic(tau: f64) -> f64 {
    THERMAL_MAGIC.min((tau - 0.5) * (tau - 0.5))
}

/// An obstacle that conducts heat, in the fluid's lattice heat units (`crate::conduction`).
#[derive(Debug, Clone, PartialEq)]
pub struct SolidSetup {
    pub body: String,
    /// Its index in [`Setup::obstacles`].
    pub obstacle: usize,
    /// `k Δt / ((ρ c)_f Δx²)` along each axis.
    pub conductivity: [f64; 3],
    /// `ρ c / (ρ c)_f`, scaled for a steady state (see `scale`).
    pub capacity: f64,
    /// The factor its heat capacity is scaled by to reach a steady state sooner (1 for a
    /// transient run).
    pub capacity_scale: f64,
    /// Its power per step, `P Δt / ((ρ c)_f Δx³)`.
    pub power: f64,
    /// The highest temperature it may reach (kelvin), from the model.
    pub limit: Option<f64>,
    /// Radiation from its faces that touch the fluid, when it radiates.
    pub radiation: Option<RadiationSetup>,
    /// Its share of one body of the whole model, which its power is for: ½ per symmetry plane
    /// its geometry reaches (it continues across the plane as its mirror image), else 1. Its
    /// power is spread over its cells in the box over this, so the box generates this share.
    pub share: f64,
}

/// A conducting solid's radiation to its surroundings, in the fluid's lattice heat units: each
/// face it shares with the fluid loses `emit ((θ + zero)⁴ − ambient⁴)` per step, θ the cell's
/// lattice temperature and `zero` the kelvin it counts from ([`ThermalSetup::zero`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RadiationSetup {
    /// `ε σ Δt / ((ρ c)_f Δx)`: the heat per step one cell face loses per K⁴.
    pub emit: f64,
    /// The surroundings' temperature (kelvin).
    pub ambient: f64,
}

/// A free surface in the grid's cells (`crate::surface`).
#[derive(Debug, Clone, PartialEq)]
pub struct SurfaceSetup {
    /// The cells that hold liquid at the start: per region `lo..=hi` along each axis.
    pub liquid: Vec<([usize; 3], [usize; 3])>,
}

/// A fluid step in lattice units.
#[derive(Debug, Clone, PartialEq)]
pub struct Setup {
    pub step: String,
    pub domain: FluidDomain,
    pub grid: Grid,
    /// ρ₀ and the kinematic viscosity ν = μ / ρ₀, in model units (of a shear-dependent fluid,
    /// at the flow's characteristic shear rate: what the time step and τ⁺ are chosen for).
    pub density: f64,
    pub viscosity: f64,
    pub time_step: f64,
    pub steps: u64,
    /// The steps over which the velocity faces rise from the initial field (0: no ramp).
    pub inlet_ramp_steps: u64,
    pub frames: u32,
    /// τ⁺ and τ⁻ (Λ = (τ⁺ − ½)(τ⁻ − ½)).
    pub tau_plus: f64,
    pub tau_minus: f64,
    pub magic: f64,
    /// The collision operator.
    pub collision: Collision,
    /// The hybrid collision's σ ([`crate::hrr`]; 0.99 unless the step gives one, unused with
    /// another collision).
    pub sigma: f64,
    /// Whether the hybrid collision's σ is dynamic: set per cell and step from the subgrid
    /// model's eddy viscosity, which then does not enter the relaxation time ([`crate::hrr`]).
    pub dynamic_sigma: bool,
    /// The hybrid collision's trace relaxation ([`crate::Flow::trace_bulk_one`]; only with that collision).
    pub trace_bulk_one: bool,
    /// Smagorinsky's constant C of the subgrid eddy viscosity (C Δx)² |S| (0: none), and the
    /// turbulent Prandtl number Pr_t of its heat diffusivity ν_t / Pr_t.
    pub smagorinsky: f64,
    pub turbulent_prandtl: f64,
    /// Vreman's model constant c = 2.5 C_s² of its eddy viscosity ([`crate::vreman`]; 0: none).
    /// At most one of `smagorinsky` and `vreman` is above 0.
    pub vreman: f64,
    /// The Spalart–Allmaras model, when the step takes it ([`crate::sa`]): its eddy viscosity
    /// then comes from the transported ν̃. Neither `smagorinsky` nor `vreman` is set with it.
    pub spalart_allmaras: Option<SaSetup>,
    /// Van Driest's damping constant A⁺ of the length scale near walls (none: no damping).
    pub van_driest: Option<f64>,
    /// The wall model of the fluid cells next to no-slip walls (none: the bounce-back alone).
    pub wall_model: Option<WallModel>,
    /// How the links into obstacles bounce back: halfway, or where the surface crosses them.
    pub walls: WallTreatment,
    /// The characteristic velocity in model and lattice units, and its lattice Mach number.
    pub velocity: f64,
    pub lattice_velocity: f64,
    pub mach: f64,
    /// The body acceleration and initial velocity in lattice units.
    pub acceleration: [f64; 3],
    pub initial_velocity: [f64; 3],
    /// The domain's obstacles, in its order.
    pub obstacles: Vec<ObstacleFaces>,
    /// Heat in the fluid, when the domain has thermal settings.
    pub thermal: Option<ThermalSetup>,
    /// The stop rule, when the step runs to steady state.
    pub steady: Option<crate::steady::SteadySetup>,
    /// The domain's porous zones, fans and actuator disks, in lattice units.
    pub zones: Vec<ZoneSetup>,
    /// The free surface's liquid regions, when the domain has one.
    pub surface: Option<SurfaceSetup>,
    /// A shear-dependent fluid: each cell's own relaxation time (`crate::rheology`).
    pub rheology: Option<Rheology>,
    /// With one: τ⁺ at the flow's characteristic shear rate, before `tau_plus` holds it within
    /// the cells' range, and that range.
    pub shear_dependent_tau: Option<crate::solve::ShearDependentTau>,
    /// The level's place in a refined run ([`Setup::levels`]); `None` for a run on one grid.
    pub level: Option<LevelSetup>,
    pub warnings: Vec<String>,
    /// The run's work caps, for what is built after the setup (the wall distance's transform).
    pub limits: Limits,
}

/// A level's place in a refined run ([`Setup::levels`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LevelSetup {
    /// 0 for the coarsest level (the domain's own spacing).
    pub index: u32,
    /// The faces of this level's grid that are refinement interfaces, by [`BoxFace::index`]: the level above
    /// continues beyond them, and the [`GHOST_LAYERS`] cell layers inside each are ghost cells. The condition
    /// `domain.faces` holds for such a face is not read.
    pub interface: [bool; 6],
    /// The cells of this grid the next finer level's box covers (without that level's ghost layers), `lo..=hi`
    /// along each axis; `None` on the finest level.
    pub covered: Option<([usize; 3], [usize; 3])>,
}

/// `2^level` as a float: exact for the levels a domain holds (at most [`fieldcraft_model::MAX_REFINEMENT_LEVELS`]).
fn scale_of(level: u32) -> f64 {
    f64::from(1u32 << level)
}

/// The faces of a level's box that touch the domain's own faces: the other faces are interfaces. The box is in its
/// parent level's cells.
fn touching_faces(base: &Setup, b: &RefinementBox) -> [bool; 6] {
    let scale = 1u64 << (b.level - 1);
    let mut touches = [false; 6];
    for face in BoxFace::ALL {
        let a = face.axis();
        let n = (base.grid.cells[a] as u64).saturating_mul(scale);
        touches[face.index()] = if face.is_max() { b.hi[a] == n } else { b.lo[a] == 0 };
    }
    touches
}

/// The features a refined domain does not yet support, refused by name in the order they are checked.
fn refuse_refined_features(base: &Setup) -> Result<()> {
    let refuse = |what: &str| Err(Error::Invalid(format!("not supported yet: {what} on a refined domain (`refinement`)")));
    if base.thermal.is_some() {
        return refuse("heat");
    }
    if base.surface.is_some() {
        return refuse("a free surface");
    }
    if base.domain.has_baffles() {
        return refuse("thin walls");
    }
    if !base.zones.is_empty() {
        return refuse("fans and porous zones");
    }
    if base.rheology.is_some() {
        return refuse("a shear-dependent viscosity");
    }
    if base.collision == Collision::Mrt {
        return refuse("the MRT collision");
    }
    if base.spalart_allmaras.is_some() {
        return refuse("the Spalart–Allmaras model");
    }
    if base.wall_model.is_some() {
        return refuse("a wall model");
    }
    if base.van_driest.is_some() {
        return refuse("Van Driest's damping");
    }
    Ok(())
}

/// The domain's conditions on the faces a box touches: walls and symmetry are kept on every level, open faces stay
/// on the coarsest level, and a periodic face needs its opposite face touched too.
fn check_touching_faces(base: &Setup, touches: &[bool; 6], level: u32) -> Result<()> {
    for face in BoxFace::ALL {
        if !touches[face.index()] {
            continue;
        }
        match base.domain.faces.get(face) {
            FaceCondition::Wall {} | FaceCondition::MovingWall { .. } | FaceCondition::Slip {} | FaceCondition::Symmetry {} => {}
            FaceCondition::Velocity { .. } | FaceCondition::Pressure { .. } => {
                return Err(Error::Invalid(format!(
                    "not supported yet: refinement level {level} on the open face `{}`: inlets and outlets stay on the coarsest level; keep the box at least {REFINEMENT_MARGIN} cells of level {} away from it",
                    face.name(),
                    level - 1
                )));
            }
            FaceCondition::Periodic {} => {
                if !touches[face.opposite().index()] {
                    return Err(Error::Invalid(format!(
                        "not supported yet: refinement level {level} touches the periodic face `{}` without spanning the box along {}",
                        face.name(),
                        ["x", "y", "z"][face.axis()]
                    )));
                }
            }
        }
    }
    Ok(())
}

/// The corners of a level's box in model units, on the parent level's lattice.
fn box_corners(base: &Setup, b: &RefinementBox) -> ([f64; 3], [f64; 3]) {
    let parent = base.grid.spacing / scale_of(b.level.saturating_sub(1));
    let min = std::array::from_fn(|a| base.domain.min[a] + b.lo[a] as f64 * parent);
    let max = std::array::from_fn(|a| base.domain.min[a] + b.hi[a] as f64 * parent);
    (min, max)
}

/// Refuse an obstacle that crosses an interface: its extent must lie inside the finest box it reaches or outside the
/// next box, in both cases at least [`REFINEMENT_MARGIN`] parent cells from that box's interface faces.
fn check_obstacles(base: &Setup, boxes: &[RefinementBox], touches: &[[bool; 6]], obstacles: &[Obstacle]) -> Result<()> {
    let k = boxes.len();
    let h = |l: usize| base.grid.spacing / scale_of(l as u32);
    // Level `l ≥ 1`'s box and the domain faces it touches.
    let level = |l: usize| l.checked_sub(1).and_then(|i| boxes.get(i).zip(touches.get(i)));
    for o in &base.obstacles {
        let Some(obstacle) = obstacles.get(o.index) else {
            return Err(Error::Invalid(format!("obstacle index {} is not in the caller's obstacle list", o.index)));
        };
        let extents: [(f64, f64); 3] = std::array::from_fn(|a| extent(obstacle, a));
        // Level L's box holds the obstacle (level 0 always does) with the margin of parent cells clear.
        let inside = |l: usize| -> bool {
            if l == 0 {
                return true;
            }
            let Some((b, t)) = level(l) else { return false };
            let (bmin, bmax) = box_corners(base, b);
            let clear = REFINEMENT_MARGIN as f64 * h(l - 1);
            (0..3).all(|a| {
                let lower_ok = t[BoxFace::of(a, false).index()] || extents[a].0 >= bmin[a] + clear;
                let upper_ok = t[BoxFace::of(a, true).index()] || extents[a].1 <= bmax[a] - clear;
                lower_ok && upper_ok
            })
        };
        // The parent cells beside the box must be fluid: the obstacle lies outside level `l`'s box by the margin.
        let outside = |l: usize| -> bool {
            let Some((b, t)) = level(l) else { return false };
            let (bmin, bmax) = box_corners(base, b);
            let margin = REFINEMENT_MARGIN as f64 * h(l - 1);
            (0..3).any(|a| {
                (!t[BoxFace::of(a, false).index()] && extents[a].1 <= bmin[a] - margin)
                    || (!t[BoxFace::of(a, true).index()] && extents[a].0 >= bmax[a] + margin)
            })
        };
        let finest_inside = (0..=k).filter(|&l| inside(l)).max().unwrap_or(0);
        if finest_inside < k && !outside(finest_inside + 1) {
            return Err(Error::Invalid(format!(
                "obstacle `{}` crosses the interface of refinement level {}: it must lie inside that box or outside it, at least {} from its faces; grow or move the box",
                obstacle.body,
                finest_inside + 1,
                REFINEMENT_MARGIN as f64 * h(finest_inside)
            )));
        }
    }
    Ok(())
}

/// Level `l`'s setup: level 0 is the base grid; a finer level is its box with ghost layers on the interface faces,
/// at spacing and time step halved per level, the same model-unit viscosity and the Qi et al. τ scaling.
fn level_setup(base: &Setup, boxes: &[RefinementBox], touches: &[[bool; 6]], l: usize) -> Result<Setup> {
    let scale = scale_of(l as u32);
    let h = base.grid.spacing / scale;
    let dt = base.time_step / scale;
    // Level `l ≥ 1`'s box and the domain faces it touches; `None` on level 0.
    let parent = match l.checked_sub(1) {
        None => None,
        Some(i) => Some(boxes.get(i).zip(touches.get(i)).ok_or_else(|| Error::Invalid(format!("refinement level {l} has no box")))?),
    };
    let interface: [bool; 6] = parent.map_or([false; 6], |(_, t)| t.map(|t| !t));
    let ghost = |a: usize, max: bool| if interface[BoxFace::of(a, max).index()] { GHOST_LAYERS as u64 } else { 0 };
    // The grid in this level's cells: the box in the parent's cells doubled, widened by the ghost layers. `offset`
    // is the first cell's index on this level counted from the domain's minimum (0 on level 0).
    let (cells, offset) = match parent {
        None => (base.grid.cells, [0u64; 3]),
        Some((b, _)) => {
            let mut cells = [0usize; 3];
            let mut offset = [0u64; 3];
            for a in 0..3 {
                let (g_lo, g_hi) = (ghost(a, false), ghost(a, true));
                offset[a] = (2 * b.lo[a]).saturating_sub(g_lo);
                cells[a] = cell_count(2 * b.hi[a].saturating_sub(b.lo[a]) + g_lo + g_hi)?;
            }
            (cells, offset)
        }
    };
    let origin: [f64; 3] = std::array::from_fn(|a| base.domain.min[a] + offset[a] as f64 * h);
    let mut s = base.clone();
    s.grid = Grid { origin, spacing: h, cells };
    s.domain.min = origin;
    s.domain.max = std::array::from_fn(|a| origin[a] + cells[a] as f64 * h);
    s.domain.spacing = h;
    s.domain.refinement = Vec::new();
    for face in BoxFace::ALL {
        if interface[face.index()] {
            *s.domain.faces.get_mut(face) = FaceCondition::Wall {};
        }
    }
    s.time_step = dt;
    s.steps = base.steps.checked_mul(1u64 << l).ok_or_else(|| Error::Limit(format!("the {} time steps of level {l} overflow", base.steps)))?;
    // The same expressions as level 0's: the lattice viscosity is 2^l times level 0's (Qi et al. eq. 8), and the
    // model-unit viscosity is the same on every level (Schornbaum & Rüde eq. 2.6).
    let nu = base.viscosity * dt / (h * h);
    s.tau_plus = 3.0 * nu + 0.5;
    s.tau_minus = 0.5 + base.magic / (s.tau_plus - 0.5);
    s.acceleration = base.domain.acceleration.map(|c| c * dt * dt / h);
    s.initial_velocity = base.domain.initial_velocity.map(|c| c * dt / h);
    if l > 0 {
        s.inlet_ramp_steps = 0;
        s.steady = None;
        s.warnings = Vec::new();
    }
    let covered = match boxes.get(l) {
        None => None,
        Some(next) => {
            let mut lo = [0usize; 3];
            let mut hi = [0usize; 3];
            for a in 0..3 {
                let below = |v: u64| v.checked_sub(offset[a]).ok_or_else(|| Error::Invalid("a refinement box lies outside its parent level".into()));
                lo[a] = cell_count(below(next.lo[a])?)?;
                hi[a] = cell_count(below(next.hi[a])?.checked_sub(1).ok_or_else(|| Error::Invalid("a refinement box is empty".into()))?)?;
            }
            Some((lo, hi))
        }
    };
    s.level = Some(LevelSetup { index: l as u32, interface, covered });
    Ok(s)
}

/// A cell index or count as `usize`, refused when it does not fit.
fn cell_count(n: u64) -> Result<usize> {
    usize::try_from(n).map_err(|_| Error::Limit("the grid is too large".into()))
}

/// The caps over every level together: the cells, the cell updates over their steps, and (with raised caps) the
/// flow state's memory.
fn check_level_caps(levels: &[Setup], limits: &Limits) -> Result<()> {
    let count = levels.len().saturating_sub(1);
    let mut total: u64 = 0;
    let mut updates: u64 = 0;
    for s in levels {
        // The u64 product: `Grid::len`'s usize product can wrap on a 32-bit target.
        let cells = s.grid.cells.iter().fold(1u64, |n, &c| n.saturating_mul(c as u64));
        total = total.saturating_add(cells);
        updates = updates.saturating_add(cells.saturating_mul(s.steps));
    }
    if total > limits.max_cells {
        return Err(Error::Limit(format!(
            "the domain and its {count} refinement levels have {total} cells, above the cap of {}: coarsen the spacing or shrink the refinement boxes{}",
            limits.max_cells,
            limits.raise("max_cells", total, limits.max_cells_ceiling())
        )));
    }
    if updates > limits.max_cell_updates {
        return Err(Error::Limit(format!(
            "the domain and its {count} refinement levels take {updates:e} cell updates, above the cap of {:e}: coarsen the spacing or shorten the step{}",
            limits.max_cell_updates as f64,
            limits.raise("max_cell_updates", updates, limits.max_cell_updates_ceiling())
        )));
    }
    if limits.raised() {
        let mut bytes: u64 = 0;
        for s in levels {
            bytes = bytes.saturating_add(crate::memory::Memory::of(s, crate::backend::Choice::Cpu)?.flow_bytes());
        }
        if bytes > limits.max_memory {
            return Err(Error::Limit(format!(
                "the refined run needs {} of flow state over its {} levels, above this machine's bound of {} for runs with raised caps: coarsen the spacing or shrink the refinement boxes",
                crate::memory::megabytes(bytes),
                levels.len(),
                crate::memory::megabytes(limits.max_memory)
            )));
        }
    }
    Ok(())
}

/// The Spalart–Allmaras model's settings ([`crate::sa`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SaSetup {
    /// ν̃/ν at inflows and in the initial field.
    pub inflow_ratio: f64,
}

/// What a zone of the domain does, in lattice units.
#[derive(Debug, Clone, PartialEq)]
pub enum ZoneKind {
    /// Porous resistance: the acceleration `−α u − β |u| u` (α = ν/K, β = C₂/2).
    Porous { alpha: f64, beta: f64 },
    /// A fan pushing along its axis with `sign`; its curve's `[Q, Δp]` points in lattice units
    /// (cell volumes per step, `ρ₀ Δx²/Δt²`) and its relaxation per step.
    Fan { sign: f64, curve: Vec<[f64; 2]>, relaxation: f64 },
    /// A cylindrical actuator disk (Rankine 1865; Froude 1889; Guo, Zheng & Shi 2002) applying
    /// total axial thrust `thrust` (`ρ₀ Δx⁴/Δt²`) along unit vector `direction` and optional
    /// swirl torque `torque` (`ρ₀ Δx⁵/Δt²`) about `direction`, over fluid cells inside the
    /// cylinder centred at `center` (lattice coordinates relative to `grid.origin`) with
    /// `hub_radius <= r <= radius` and `|s| <= thickness / 2`.
    ActuatorDisk { center: [f64; 3], direction: [f64; 3], radius: f64, hub_radius: f64, thickness: f64, thrust: f64, torque: f64 },
}

/// A fan, porous zone or actuator disk: the cells whose centres its box (or cylinder) contains,
/// with `lo..=hi` bounding its cells along each axis.
#[derive(Debug, Clone, PartialEq)]
pub struct ZoneSetup {
    pub name: String,
    pub kind: ZoneKind,
    pub lo: [usize; 3],
    pub hi: [usize; 3],
    /// The axis the flow goes through it along (its thickness and its reported flow).
    pub axis: usize,
    /// Its share of one zone of the whole model: ½ per symmetry plane it reaches (it continues
    /// across the plane as its mirror image), else 1. A fan's curve is read at its flow over this;
    /// an actuator disk's thrust and torque in the half-model are scaled by this.
    pub share: f64,
}

impl ZoneSetup {
    /// The cell layers along its axis.
    pub fn layers(&self) -> usize {
        let a = self.axis.min(2);
        self.hi[a] + 1 - self.lo[a]
    }

    pub fn is_fan(&self) -> bool {
        matches!(self.kind, ZoneKind::Fan { .. })
    }

    pub fn is_actuator_disk(&self) -> bool {
        matches!(self.kind, ZoneKind::ActuatorDisk { .. })
    }
}

/// The cells whose centres lie in `[min, max]`, per axis `lo..=hi`, or `None` when there are none.
fn cell_range(grid: &Grid, min: [f64; 3], max: [f64; 3]) -> Option<([usize; 3], [usize; 3])> {
    const TOL: f64 = 1e-9; // unit-factors: a fraction of a cell
    let (mut lo, mut hi) = ([0usize; 3], [0usize; 3]);
    for a in 0..3 {
        let h = grid.spacing;
        let first = ((min[a] - grid.origin[a]) / h - 0.5 - TOL).ceil().max(0.0);
        let last = ((max[a] - grid.origin[a]) / h - 0.5 + TOL).floor().min(grid.cells[a] as f64 - 1.0);
        if !(first <= last) {
            return None;
        }
        (lo[a], hi[a]) = (first as usize, last as usize);
    }
    Some((lo, hi))
}

/// The symmetry planes a part of the model (a fan, porous zone or solid) is continued across:
/// every plane but those of an axis whose two faces are both planes (an unbounded strip, which
/// has no whole model).
pub(crate) fn mirror_planes(domain: &FluidDomain) -> Vec<BoxFace> {
    domain.symmetry_planes().filter(|p| !domain.faces.get(p.opposite()).is_symmetry()).collect()
}

/// The obstacles a symmetry plane cuts off their middle, one message each: an obstacle that
/// reaches past the plane is solved as its part in the box and that part's mirror image, which
/// is not the obstacle unless its extent across the plane is symmetric about it. (Its bounding
/// box is checked, which an asymmetric shape can pass; one that ends at the plane is the half
/// of a body the half model is meant to solve and is not warned about.)
fn obstacle_symmetry_warnings(domain: &FluidDomain, obstacles: &[Obstacle]) -> Vec<String> {
    const SYMMETRIC: f64 = 1e-6; // unit-factors: relative to the spacing
    let mut out = Vec::new();
    for plane in domain.symmetry_planes() {
        let at = domain.face_at(plane);
        for o in obstacles.iter().filter(|o| domain.obstacles.contains(&o.body)) {
            let (lo, hi) = extent(o, plane.axis());
            if !domain.plane_cuts(plane, lo, hi) {
                continue;
            }
            if ((at - lo) - (hi - at)).abs() > SYMMETRIC * domain.spacing {
                out.push(format!(
                    "symmetry plane {}: it cuts obstacle `{}` off its middle, so the half model solves its part in the box and that part's mirror image, not the obstacle",
                    plane.name(),
                    o.body
                ));
            }
        }
    }
    out
}

/// Obstacle `o`'s extent along `axis`, from its surface's points.
fn extent(o: &Obstacle, axis: usize) -> (f64, f64) {
    let along = o.surface.points().iter().filter_map(|p| p.get(axis).copied());
    along.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| (lo.min(x), hi.max(x)))
}

/// Whether the obstacle's surface staircases: some region of it crosses lattice planes obliquely, which halfway
/// bounce-back turns into a staircase of cell faces. A region is measured along the axis of its normal: the spread
/// of its vertices' coordinate along that axis. It staircases when the spread is at least one lattice cell
/// (`spacing`), since then it crosses a lattice plane obliquely. No tolerance enters: a face parallel to a lattice
/// plane has the same coordinate at all its vertices up to rounding, far below `spacing`, and a sliver's shape does
/// not matter, only its vertices' spread. Each triangle takes the axis of its own largest normal component, and the
/// triangles that share a vertex and an axis form one region. The regions are taken per axis rather than from the
/// summed normal of a region, because a closed body's whole surface sums to no normal at all. A region of a curved
/// body covers about ±45° about its axis, so a sphere of radius R rises 0.29 R along it: the warning fires from
/// R ≥ Δx / (1 − cos 45°) ≈ 3.4 Δx, about 7 cells across; a faceted surface flags slightly earlier, because its
/// regions reach past 45°.
fn has_staircase(o: &Obstacle, spacing: f64) -> bool {
    let points = o.surface.points();
    let triangles = o.surface.triangles();
    // The corners of a triangle, when all its vertex indices are in range.
    let corners = |t: &[u32; 3]| {
        let [i, j, k] = *t;
        let p = |v: u32| points.get(v as usize).copied();
        Some([p(i)?, p(j)?, p(k)?])
    };
    // Each triangle's axis: its largest normal component (None for a degenerate or out-of-range triangle).
    let axis: Vec<Option<usize>> = triangles
        .iter()
        .map(|t| {
            let [a, b, c] = corners(t)?;
            let (u, v) = ([b[0] - a[0], b[1] - a[1], b[2] - a[2]], [c[0] - a[0], c[1] - a[1], c[2] - a[2]]);
            let n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
            if n.iter().map(|x| x * x).sum::<f64>() <= 0.0 {
                return None;
            }
            Some((1..3).fold(0, |best, k| if n[k].abs() > n[best].abs() { k } else { best }))
        })
        .collect();
    // Triangles that share a vertex and an axis are joined into one region.
    let mut parent: Vec<usize> = (0..triangles.len()).collect();
    let mut first: Vec<[Option<usize>; 3]> = vec![[None; 3]; points.len()];
    for (t, tri) in triangles.iter().enumerate() {
        let Some(k) = axis.get(t).copied().flatten() else { continue };
        for v in *tri {
            let Some(seen) = first.get_mut(v as usize) else { continue };
            match seen[k] {
                Some(other) => join_regions(&mut parent, t, other),
                None => seen[k] = Some(t),
            }
        }
    }
    // Each region's spread along its axis; a region's triangles all share that axis.
    let mut lo = vec![f64::INFINITY; triangles.len()];
    let mut hi = vec![f64::NEG_INFINITY; triangles.len()];
    for (t, tri) in triangles.iter().enumerate() {
        let Some(k) = axis.get(t).copied().flatten() else { continue };
        let root = region_root(&mut parent, t);
        for v in *tri {
            let Some(p) = points.get(v as usize) else { continue };
            if let (Some(l), Some(h)) = (lo.get_mut(root), hi.get_mut(root)) {
                *l = (*l).min(p[k]);
                *h = (*h).max(p[k]);
            }
        }
    }
    lo.iter().zip(&hi).any(|(l, h)| h - l >= spacing)
}

/// The root of triangle `i`'s region in the union-find forest `parent`, halving the path as it goes.
fn region_root(parent: &mut [usize], mut i: usize) -> usize {
    loop {
        let Some(&p) = parent.get(i) else { return i };
        if p == i {
            return i;
        }
        let Some(&g) = parent.get(p) else { return p };
        if let Some(slot) = parent.get_mut(i) {
            *slot = g;
        }
        i = g;
    }
}

/// Joins the regions of triangles `a` and `b`, under the smaller root, so the forest does not depend on the order.
fn join_regions(parent: &mut [usize], a: usize, b: usize) {
    let (ra, rb) = (region_root(parent, a), region_root(parent, b));
    if ra != rb
        && let Some(slot) = parent.get_mut(ra.max(rb))
    {
        *slot = ra.min(rb);
    }
}

/// The share of a part of the model in the box whose geometry spans `min..max`: a part that
/// reaches a symmetry plane is half of one part of the whole model, continued across the plane
/// as its mirror image, so ½ per plane it reaches; 1 for one clear of every plane (its mirror
/// image is a second part). Decided from the geometry, as [`FluidDomain::symmetry_warnings`]
/// does, never from the cells it falls in: a part a fraction of a cell short of a plane can
/// still have cells on it.
fn mirror_share(domain: &FluidDomain, min: [f64; 3], max: [f64; 3]) -> f64 {
    let span = |axis: usize| (min.get(axis).copied().unwrap_or(0.0), max.get(axis).copied().unwrap_or(0.0));
    mirror_planes(domain)
        .iter()
        .filter(|p| {
            let (lo, hi) = span(p.axis());
            domain.reaches_plane(**p, lo, hi)
        })
        .fold(1.0, |share, _| share * 0.5)
}

/// The domain's porous zones, fans and actuator disks in lattice units.
fn zones(domain: &FluidDomain, grid: &Grid, viscosity: f64, dt: f64, density: f64) -> Result<Vec<ZoneSetup>> {
    let h = grid.spacing;
    let pressure_scale = density * h * h / (dt * dt);
    let volume_flow_scale = h * h * h / dt;
    let force_scale = density * h.powi(4) / (dt * dt);
    let moment_scale = force_scale * h;
    let place = |kind: &str, name: &str, min, max| {
        cell_range(grid, min, max).ok_or_else(|| {
            Error::Invalid(format!("{kind} `{name}` contains no cell centre: make it at least one spacing ({h}) thick and put it inside the box"))
        })
    };
    let mut out = Vec::with_capacity(domain.porous.len() + domain.fans.len() + domain.actuator_disks.len());
    for z in &domain.porous {
        let (lo, hi) = place("porous zone", &z.name, z.min, z.max)?;
        let axis = z.axis.index();
        let layers = (hi[axis] + 1 - lo[axis]) as f64;
        let (alpha, beta) = match z.resistance {
            Resistance::DarcyForchheimer { permeability, inertial } => (viscosity * dt / permeability, 0.5 * inertial * h),
            Resistance::LossCoefficient { coefficient } => (0.0, 0.5 * coefficient / layers),
        };
        if !(alpha.is_finite() && beta.is_finite()) {
            return Err(Error::Invalid(format!("porous zone `{}`: its resistance is too large for this lattice", z.name)));
        }
        let share = mirror_share(domain, z.min, z.max);
        out.push(ZoneSetup { name: z.name.clone(), kind: ZoneKind::Porous { alpha, beta }, lo, hi, axis, share });
    }
    for f in &domain.fans {
        let (lo, hi) = place("fan", &f.name, f.min, f.max)?;
        let (axis, sign) = f.direction.axis_sign();
        // A fan that reaches a symmetry plane is part of one fan of the whole model, so its flow
        // in the box is its share of the whole fan's: its curve is read at the whole fan's flow.
        let share = mirror_share(domain, f.min, f.max);
        let curve: Vec<[f64; 2]> = f.curve.iter().map(|p| [share * p[0] / volume_flow_scale, p[1] / pressure_scale]).collect();
        if curve.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Invalid(format!("fan `{}`: its curve does not fit this lattice", f.name)));
        }
        let relaxation = f.relaxation.unwrap_or(DEFAULT_FAN_RELAXATION);
        out.push(ZoneSetup { name: f.name.clone(), kind: ZoneKind::Fan { sign, curve, relaxation }, lo, hi, axis, share });
    }
    for ad in &domain.actuator_disks {
        let Some(direction) = ad.unit_axis() else {
            return Err(Error::Invalid(format!("actuator disk `{}`: axis must be finite and non-zero", ad.name)));
        };
        let (min, max) = ad.bounds();
        let (lo, hi) = place("actuator disk", &ad.name, min, max)?;
        let share = mirror_share(domain, min, max);
        let center = [0, 1, 2].map(|a| (ad.center[a] - grid.origin[a]) / h);
        let radius = ad.radius / h;
        let hub_radius = ad.hub_radius / h;
        let thickness = ad.thickness / h;
        let thrust = share * ad.thrust / force_scale;
        let torque = share * ad.torque / moment_scale;
        if !(center.iter().all(|c| c.is_finite())
            && radius.is_finite()
            && hub_radius.is_finite()
            && thickness.is_finite()
            && thrust.is_finite()
            && torque.is_finite())
        {
            return Err(Error::Invalid(format!("actuator disk `{}`: its dimensions or loading do not fit this lattice", ad.name)));
        }
        let axis = (1..3).fold(0, |best, k| if direction[k].abs() > direction[best].abs() { k } else { best });
        out.push(ZoneSetup {
            name: ad.name.clone(),
            kind: ZoneKind::ActuatorDisk { center, direction, radius, hub_radius, thickness, thrust, torque },
            lo,
            hi,
            axis,
            share,
        });
    }
    Ok(out)
}

/// The conductivity, specific heat and density tables of `d` the fluid solver does not follow
/// yet, as the end of a warning: "conductivity, density at their constants (…)".
fn held_tables(d: &TemperatureDependent) -> Option<String> {
    let held: Vec<&str> = d.tables().map(|(what, _)| what).filter(|what| *what != "viscosity").collect();
    let its = if held.len() == 1 { "its" } else { "their" };
    (!held.is_empty())
        .then(|| format!("{} at {its} constant (the values the material keeps), not following {its} temperature table yet", held.join(", ")))
}

/// The domain's conducting obstacles in lattice units (`rho_c` the fluid's `ρ c`), their
/// geometry from `geometry` (the caller's obstacles); a solid whose material has temperature
/// tables is warned of in `warnings` (its constants hold).
fn solids(
    model: &Model,
    domain: &FluidDomain,
    t: &fieldcraft_model::FluidThermal,
    geometry: &[Obstacle],
    rho_c: f64,
    dt: f64,
    h: f64,
    warnings: &mut Vec<String>,
) -> Result<Vec<SolidSetup>> {
    let scale = dt / (h * h);
    let mut out = Vec::with_capacity(t.solids.len());
    for c in &t.solids {
        let obstacle = domain
            .obstacles
            .iter()
            .position(|o| *o == c.body)
            .ok_or_else(|| Error::NotFound(format!("conducting solid `{}` is not an obstacle of the domain", c.body)))?;
        let m = model.material(&c.material);
        if m.is_some_and(|m| m.phase_change.is_some()) {
            return Err(Error::Invalid(format!(
                "conducting solid `{}`: a phase change in a conducting solid is not supported yet (only the fluid melts and freezes)",
                c.body
            )));
        }
        if let Some(held) = m.and_then(|m| m.temperature_dependent.as_ref()).and_then(held_tables) {
            warnings.push(format!("conducting solid `{}`: the fluid solver holds material `{}`'s {held}", c.body, c.material));
        }
        let props = m.and_then(|m| m.thermal.as_ref());
        let (Some(k), Some(cp), Some(density)) = (props.and_then(|p| p.conductivity), props.and_then(|p| p.specific_heat), m.and_then(|m| m.density))
        else {
            return Err(Error::Invalid(format!("material `{}` needs a density, a conductivity and a specific heat to conduct heat", c.material)));
        };
        let conductivity = k.axes().map(|k| k * scale / rho_c);
        let capacity = density * cp / rho_c;
        let power = c.power * dt / (rho_c * h * h * h);
        if !(conductivity.iter().all(|k| *k > 0.0 && k.is_finite()) && capacity > 0.0 && capacity.is_finite() && power.is_finite()) {
            return Err(Error::Invalid(format!("conducting solid `{}`: its material does not fit this lattice", c.body)));
        }
        let radiation = c
            .radiation
            .map(|rad| {
                let emit = rad.emissivity * fieldcraft_model::STEFAN_BOLTZMANN * dt / (rho_c * h);
                if !(emit > 0.0 && emit.is_finite()) {
                    return Err(Error::Invalid(format!("conducting solid `{}`: its radiation does not fit this lattice", c.body)));
                }
                Ok(RadiationSetup { emit, ambient: rad.ambient })
            })
            .transpose()?;
        let share = geometry.iter().find(|o| o.body == c.body).map_or(1.0, |o| {
            let (min, max) = (0..3).fold(([0.0; 3], [0.0; 3]), |(mut min, mut max), axis| {
                (min[axis], max[axis]) = extent(o, axis);
                (min, max)
            });
            mirror_share(domain, min, max)
        });
        out.push(SolidSetup { body: c.body.clone(), obstacle, conductivity, capacity, capacity_scale: 1.0, power, limit: c.limit, radiation, share });
    }
    Ok(out)
}

/// The domain's thermal contacts in lattice units, between `solids` (built from the same
/// settings, in their order).
fn contacts(t: &fieldcraft_model::FluidThermal, rho_c: f64, dt: f64, h: f64) -> Result<Vec<ContactSetup>> {
    let scale = rho_c * h / dt;
    let mut out = Vec::with_capacity(t.contacts.len());
    for c in &t.contacts {
        let [a, b] = &c.bodies;
        let index = |body: &str| {
            t.solids
                .iter()
                .position(|s| s.body == body)
                .ok_or_else(|| Error::NotFound(format!("thermal contact `{a}–{b}`: `{body}` is not a conducting solid of the domain")))
        };
        let solids = [index(a)?, index(b)?];
        let resistance = c.resistance() * scale;
        if !(resistance > 0.0 && resistance.is_finite()) {
            return Err(Error::Invalid(format!("thermal contact `{a}–{b}`: its resistance does not fit this lattice")));
        }
        out.push(ContactSetup { solids, resistance });
    }
    Ok(out)
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// The fluid step named `step` (or the only fluid step when `step` is `None`) and its domain.
pub fn fluid_step<'m>(model: &'m Model, step: Option<&str>) -> Result<(&'m fieldcraft_model::Step, &'m FluidDomain)> {
    let s = model.select_step(step, |p| p.fluid_domain().is_some(), "fluid")?;
    let name = s.procedure.fluid_domain().unwrap_or_default();
    let domain = model.fluid_domain(name).ok_or_else(|| Error::NotFound(format!("fluid domain `{name}`")))?;
    Ok((s, domain))
}

/// A thermal condition in lattice units: a flux (power per area) becomes the temperature it adds
/// to the cell behind the face per step.
fn lattice_thermal(c: &ThermalCondition, flux_scale: f64, zero: f64) -> Result<ThermalCondition> {
    Ok(match *c {
        ThermalCondition::Temperature { value } => ThermalCondition::Temperature { value: kelvin_above(value, zero) },
        ThermalCondition::Flux { value } => {
            let lattice = value * flux_scale;
            if !lattice.is_finite() {
                return Err(Error::Invalid(format!("a heat flux of {value} is too large for this lattice")));
            }
            ThermalCondition::Flux { value: lattice }
        }
        other => other,
    })
}

/// Check a shear-dependent fluid's relaxation time `tau` at the flow's characteristic shear rate
/// against the range `rheology` holds each cell's own in, warning where it leaves it. Refused
/// only when the fluid is floored at every shear rate: its largest viscosity (at the coldest
/// temperature the flow starts with or holds; a flux drawing heat out sets no bound) still gives
/// a τ below τ_min, so no cell would follow the fluid's model.
fn shear_dependent_floor(rheology: &Rheology, domain: &FluidDomain, initial_kelvin: f64, tau: f64, warnings: &mut Vec<String>) -> Result<()> {
    let [min_tau, max_tau] = rheology.tau;
    if tau > max_tau {
        warnings.push(format!(
            "the relaxation time τ = {tau:.3} at the flow's characteristic shear rate is above {max_tau}, the largest a cell of a shear-dependent fluid takes: where the shear is that low the viscosity is capped; a shorter time step lowers every τ"
        ));
    }
    if tau >= min_tau {
        return Ok(());
    }
    // Colder is more viscous; only a temperature-dependent fluid reads it.
    let coldest = domain.thermal.as_ref().filter(|_| rheology.fluid.needs_temperature()).map_or(initial_kelvin, |t| {
        let held = BoxFace::ALL.iter().map(|f| t.faces.get(*f)).chain(t.surfaces.iter().map(|sb| &sb.condition));
        held.fold(t.initial_temperature, |m, c| match *c {
            ThermalCondition::Temperature { value } => m.min(value),
            ThermalCondition::Flux { value } if value < 0.0 => f64::NEG_INFINITY,
            _ => m,
        })
    });
    let largest = rheology.largest_tau(coldest);
    if !(largest >= min_tau) {
        return Err(Error::Invalid(format!(
            "the {} viscosity is below what the grid resolves at this time step at every shear rate (τ = {largest:.5} at its largest viscosity, below {min_tau}), so no cell would follow the fluid's model: refine the spacing or raise the time step",
            rheology.fluid.name()
        )));
    }
    warnings.push(format!(
        "the relaxation time τ = {tau:.5} at the flow's characteristic shear rate is below {min_tau}: cells sheared that fast relax at {min_tau}, their viscosity floored (counted in the run's warnings); a finer spacing or a longer time step resolves them"
    ));
    Ok(())
}

impl Setup {
    /// Convert a fluid step, checking it against the stability limits and `limits`. A refined domain is refused
    /// until the fluid solve runs its levels; [`Setup::levels`] builds them.
    pub fn new(model: &Model, step: Option<&str>, obstacles: &[Obstacle], limits: &Limits) -> Result<Setup> {
        let setup = Setup::build(model, step, obstacles, limits)?;
        if !setup.domain.refinement.is_empty() {
            return Err(Error::Invalid(
                "not supported yet: a refined fluid domain (`refinement`) in the fluid solve; remove its refinement boxes (model.fluid_domain.refine with remove) to solve".into(),
            ));
        }
        Ok(setup)
    }

    /// The setups of a fluid step on each level of its refined domain, level 0 first. A domain without refinement
    /// gives one setup, with no `level`, the same as [`Setup::new`] (which refuses a refined domain).
    pub fn levels(model: &Model, step: Option<&str>, obstacles: &[Obstacle], limits: &Limits) -> Result<Vec<Setup>> {
        let base = Setup::build(model, step, obstacles, limits)?;
        let boxes = base.domain.refinement_boxes()?;
        if boxes.is_empty() {
            return Ok(vec![base]);
        }
        refuse_refined_features(&base)?;
        let touches: Vec<[bool; 6]> = boxes.iter().map(|b| touching_faces(&base, b)).collect();
        for (k, t) in touches.iter().enumerate() {
            check_touching_faces(&base, t, k as u32 + 1)?;
        }
        check_obstacles(&base, &boxes, &touches, obstacles)?;
        let mut levels = Vec::with_capacity(boxes.len() + 1);
        for l in 0..=boxes.len() {
            levels.push(level_setup(&base, &boxes, &touches, l)?);
        }
        check_level_caps(&levels, limits)?;
        Ok(levels)
    }

    fn build(model: &Model, step: Option<&str>, obstacles: &[Obstacle], limits: &Limits) -> Result<Setup> {
        // The model checked the domain and its material when they were defined.
        let (s, domain) = fluid_step(model, step)?;
        let Procedure::Fluid {
            end_time,
            steps,
            time_step,
            frames,
            magic,
            sigma,
            collision,
            turbulence,
            steady,
            walls,
            inlet_ramp,
            trace_bulk_one,
            ..
        } = &s.procedure
        else {
            return Err(Error::Invalid(format!("step `{}` is not a fluid step", s.name)));
        };
        if turbulence.as_ref().is_some_and(|t| t.wall_model() == Some(WallModel::SpaldingBounceHalfway)) {
            return Err(Error::Invalid(
                "wall_model `spalding_bounce_halfway` is disabled because its wall-row checkerboard mode grows; remove `wall_model` for resolved no-slip walls, or explicitly choose and validate another wall treatment. `spalding_bounce` uses a different, on-node wall location".into(),
            ));
        }
        if turbulence
            .as_ref()
            .is_some_and(|t| t.wall_model() == Some(WallModel::SpalartAllmarasBounce) && !matches!(t, Turbulence::SpalartAllmaras { .. }))
        {
            return Err(Error::Invalid(
                "wall_model `spalart_allmaras_bounce` is the Spalart–Allmaras model's own wall law: use it with `spalart_allmaras` turbulence, or `spalding_bounce` with a subgrid model".into(),
            ));
        }
        // Interpolated walls replace the bounce-back of the obstacles' links; the wall models and
        // the free surface rebuild or reflect those populations their own way.
        if walls.is_interpolated() {
            let refuse = |what: String| {
                Err(Error::Invalid(format!("not supported yet: interpolated walls (`walls: \"{}\"`) {what}; use `walls: \"halfway\"`", walls.name())))
            };
            if turbulence.as_ref().and_then(|t| t.wall_model()).is_some() {
                return refuse("with a wall model (`wall_model`)".into());
            }
            if domain.free_surface.is_some() {
                return refuse("with a free surface (`free_surface`)".into());
            }
            if matches!(turbulence, Some(Turbulence::SpalartAllmaras { .. })) {
                return refuse("with the Spalart–Allmaras model (`spalart_allmaras`)".into());
            }
        }
        let walls = *walls;
        let domain = domain.clone();
        if !domain.layers.is_empty() {
            return Err(Error::Invalid("not supported yet: absorbing layers (`layers`) in the fluid solve; remove them (model.fluid_domain.absorbing_layer with remove) to solve".into()));
        }
        let (smagorinsky, vreman, spalart_allmaras, turbulent_prandtl, van_driest, wall_model) = match turbulence {
            None => (0.0, 0.0, None, 0.9, None, None),
            Some(t) => {
                let (prandtl, van_driest) = (t.prandtl(), t.van_driest());
                if !(prandtl.is_finite() && TURBULENT_PRANDTL.contains(&prandtl)) {
                    return Err(Error::Invalid(format!(
                        "the turbulent Prandtl number is {prandtl}: give one from {} to {} (0.85 to 0.9 is usual)",
                        TURBULENT_PRANDTL.start(),
                        TURBULENT_PRANDTL.end()
                    )));
                }
                let subgrid = |smagorinsky: f64, vreman: f64, constant: f64, what: &str, usual: &str| {
                    if !(constant.is_finite() && constant > 0.0 && constant <= MAX_SMAGORINSKY) {
                        return Err(Error::Invalid(format!(
                            "{what} is {constant}: give one above 0 and at most {MAX_SMAGORINSKY} ({usual} is usual)"
                        )));
                    }
                    if let Some(a_plus) = van_driest.filter(|a| !(a.is_finite() && VAN_DRIEST.contains(a))) {
                        return Err(Error::Invalid(format!(
                            "Van Driest's damping constant A⁺ is {a_plus}: give one from {} to {} (26 is usual)",
                            VAN_DRIEST.start(),
                            VAN_DRIEST.end()
                        )));
                    }
                    Ok((smagorinsky, vreman, None, prandtl, van_driest, t.wall_model()))
                };
                match *t {
                    Turbulence::Smagorinsky { constant, .. } => subgrid(constant, 0.0, constant, "the Smagorinsky constant", "0.1 to 0.2")?,
                    Turbulence::Vreman { constant, .. } => subgrid(
                        0.0,
                        crate::vreman::model_constant(constant),
                        constant,
                        "the constant of Vreman's model (the Smagorinsky-equivalent C_s of c = 2.5 C_s²)",
                        "0.17 to 0.18",
                    )?,
                    // No subgrid constant and no Van Driest damping (the variant has no such field).
                    Turbulence::SpalartAllmaras { inflow_ratio, .. } => {
                        if !(inflow_ratio.is_finite() && SA_INFLOW_RATIO.contains(&inflow_ratio)) {
                            return Err(Error::Invalid(format!(
                                "the Spalart–Allmaras inflow ratio ν̃/ν is {inflow_ratio}: give one from {} to {} (3 is usual)",
                                SA_INFLOW_RATIO.start(),
                                SA_INFLOW_RATIO.end()
                            )));
                        }
                        // Another law's stress at the wall would disagree with the ν̃ the model keeps
                        // there; the model's own law (`spalart_allmaras_bounce`) is the one that agrees
                        // with it ([`crate::sa_law`]).
                        let wall_model = t.wall_model();
                        if wall_model.is_some_and(|w| w != WallModel::SpalartAllmarasBounce) {
                            return Err(Error::Invalid(
                                "not supported yet: this wall model (`wall_model`) with the Spalart–Allmaras model (`spalart_allmaras`): use the model's own wall law (`spalart_allmaras_bounce`), or resolve the wall (the first cell at y⁺ 1 or below) and leave `wall_model` out".into(),
                            ));
                        }
                        (0.0, 0.0, Some(SaSetup { inflow_ratio }), prandtl, None, wall_model)
                    }
                }
            }
        };
        let material = model.material(&domain.material);
        if domain.has_baffles() && (turbulence.is_some() || material.is_some_and(|m| m.phase_change.is_some()) || domain.free_surface.is_some()) {
            return Err(Error::Invalid("baffles do not yet support turbulence, phase change or free surfaces".into()));
        }
        let (Some(density), Some(fluid)) = (material.and_then(|m| m.density), material.and_then(|m| m.fluid)) else {
            return Err(Error::Invalid(format!("material `{}` needs a density and fluid behaviour", domain.material)));
        };
        // A Newtonian fluid's kinematic viscosity; a shear-dependent one's is taken at the flow's
        // characteristic shear rate once that is known.
        let newtonian = fluid.newtonian().map(|mu| mu / density);
        if let Some(viscosity) = newtonian
            && !(viscosity > 0.0 && viscosity.is_finite())
        {
            return Err(Error::Invalid(format!("the kinematic viscosity μ/ρ of material `{}` is {viscosity}", domain.material)));
        }
        if newtonian.is_none() {
            let what = format!("material `{}` has a {} viscosity", domain.material, fluid.name());
            if turbulence.is_some() {
                return Err(Error::Invalid(format!(
                    "{what}: a turbulence model with a shear-dependent viscosity is not supported yet; leave out `turbulence`"
                )));
            }
            if let Some(z) = domain.porous.first() {
                return Err(Error::Invalid(format!(
                    "{what}: porous zones (`{}`) with a shear-dependent viscosity are not supported yet (their Darcy resistance needs one viscosity)",
                    z.name
                )));
            }
        }
        // `Flow::characteristic_outlet` keeps one face's state and relaxation rate.
        if let Some((face, _)) = domain.characteristic_outlets().nth(1) {
            return Err(Error::Invalid(format!(
                "not supported yet: a characteristic outflow on more than one box face (a second on `{}`)",
                face.name()
            )));
        }
        // A free surface runs with walls, slip faces, periodic faces and velocity inlets, on a
        // Newtonian isothermal fluid without zones or a turbulence model; everything else is
        // refused by name rather than run unverified.
        if let Some(fs) = &domain.free_surface {
            let refuse = |what: &str| Err(Error::Invalid(format!("not supported yet: {what} with a free surface (`free_surface`)")));
            if let Some(face) = BoxFace::ALL.iter().find(|f| matches!(domain.faces.get(**f), FaceCondition::Pressure { .. })) {
                return refuse(&format!("a pressure face (box face `{}`); use walls, slip faces and velocity inlets", face.name()));
            }
            if domain.thermal.is_some() {
                return refuse("heat in the fluid (`thermal`)");
            }
            if turbulence.is_some() {
                return refuse("a turbulence model (`turbulence`)");
            }
            if let Some(z) = domain.porous.first() {
                return refuse(&format!("porous zones (`{}`)", z.name));
            }
            if let Some(f) = domain.fans.first() {
                return refuse(&format!("fans (`{}`)", f.name));
            }
            if let Some(ad) = domain.actuator_disks.first() {
                return refuse(&format!("actuator disks (`{}`)", ad.name));
            }
            if newtonian.is_none() {
                return refuse(&format!("a {} viscosity", fluid.name()));
            }
            if fs.liquid.is_empty() && !BoxFace::ALL.iter().any(|f| matches!(domain.faces.get(*f), FaceCondition::Velocity { .. })) {
                return Err(Error::Invalid("the free surface has no liquid: give it a `liquid` region or a velocity inlet".into()));
            }
        }
        // The temperature a shear-dependent viscosity is first taken at: the initial one.
        let initial_kelvin = domain.thermal.as_ref().map_or(0.0, |t| t.initial_temperature);

        // The grid.
        let counts = domain.cells()?;
        let mut cells = [0usize; 3];
        let mut total: u64 = 1;
        for a in 0..3 {
            cells[a] = usize::try_from(counts[a]).map_err(|_| Error::Limit("the grid is too large".into()))?;
            total = total.saturating_mul(counts[a]);
        }
        limits.check_cells(counts)?;
        for face in BoxFace::ALL {
            let open = crate::memory::is_open(domain.faces.get(face));
            if open && cells[face.axis()] < 2 {
                return Err(Error::Invalid(format!("box face {} is an inlet or outlet, so the box needs at least 2 cells across it", face.name())));
            }
        }
        let grid = Grid { origin: domain.min, spacing: domain.spacing, cells };
        let h = domain.spacing;

        // A half model whose inputs cross its symmetry plane solves something else than half.
        let mut warnings = domain.symmetry_warnings();
        warnings.extend(obstacle_symmetry_warnings(&domain, obstacles));
        // A Newtonian fluid's viscosity table, followed cell by cell when the fluid carries heat
        // (each cell's temperature) and nothing needs one viscosity (a turbulence model, porous
        // zones); otherwise the constant holds. The fluid's other tables hold their constants.
        let tables = material.and_then(|m| m.temperature_dependent.as_ref());
        let table = match tables.and_then(|d| d.viscosity.as_ref()).filter(|_| newtonian.is_some()) {
            Some(t) if domain.thermal.is_some() && turbulence.is_none() && domain.porous.is_empty() => {
                Some(ViscosityTable::new(t).ok_or_else(|| {
                    Error::Invalid(format!(
                        "material `{}`: the viscosity table must have 2 to {} points, at increasing finite temperatures, each with a finite positive viscosity",
                        domain.material,
                        crate::rheology::MAX_TABLE_POINTS,
                    ))
                })?)
            }
            Some(_) => {
                // A free surface carries no heat yet, so adding heat is no remedy there.
                let remedy = if domain.free_surface.is_some() { "; a free-surface flow carries no heat yet, so it keeps the constant" } else { "" };
                warnings.push(format!(
                    "material `{}`: the viscosity is held at its constant {:e}; the fluid solver follows the viscosity table only with heat in the fluid (`thermal`) and without a turbulence model or porous zones{remedy}",
                    domain.material,
                    fluid.newtonian().unwrap_or_default()
                ));
                None
            }
            None => None,
        };
        if let Some(held) = tables.and_then(held_tables) {
            warnings.push(format!("material `{}`: the fluid solver holds the {held}", domain.material));
        }
        // The thinnest kinematic viscosity a cell takes: a viscosity table's lowest, else the
        // constant (a shear-dependent fluid has none).
        let thinnest = table.as_ref().map(|t| t.range()[0] / density).or(newtonian);

        // The characteristic velocity.
        let mut u_char: f64 = norm(domain.initial_velocity);
        let mut pressures = Vec::new();
        for face in BoxFace::ALL {
            match *domain.faces.get(face) {
                FaceCondition::MovingWall { velocity } | FaceCondition::Velocity { velocity, .. } => u_char = u_char.max(norm(velocity)),
                FaceCondition::Pressure { pressure, .. } => pressures.push(pressure),
                FaceCondition::Wall {} | FaceCondition::Slip {} | FaceCondition::Symmetry {} | FaceCondition::Periodic {} => {}
            }
        }
        for sb in &domain.surfaces {
            if let SurfaceCondition::MovingWall { velocity } = sb.condition {
                u_char = u_char.max(norm(velocity));
            }
        }
        for fan in &domain.fans {
            u_char = u_char.max((2.0 * fan.max_pressure_rise() / density).sqrt());
        }
        for disk in &domain.actuator_disks {
            let area = disk.area();
            if area > 0.0 && area.is_finite() {
                let dp_axial = (disk.thrust / area).abs();
                if dp_axial > 0.0 {
                    u_char = u_char.max((2.0 * dp_axial / density).sqrt());
                }
                if disk.torque != 0.0 && disk.radius > 0.0 {
                    let dp_swirl = (disk.torque / (disk.radius * area)).abs();
                    u_char = u_char.max((2.0 * dp_swirl / density).sqrt());
                }
            }
        }
        let lo = pressures.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = pressures.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if hi > lo {
            u_char = u_char.max((2.0 * (hi - lo) / density).sqrt());
        }
        let a = norm(domain.acceleration);
        let extents: Vec<f64> = (0..3).map(|k| domain.max[k] - domain.min[k]).collect();
        let small = extents.iter().copied().fold(f64::INFINITY, f64::min);
        // A shear-dependent fluid's shear rates scale with the narrowest gap between faces that
        // are not periodic (a periodic axis has no walls across it; one cell thick in a 2D run).
        let gap = (0..3).filter(|&k| !domain.faces.periodic(k)).filter_map(|k| extents.get(k).copied()).fold(f64::INFINITY, f64::min);
        let gap = if gap.is_finite() { gap } else { small };
        if a > 0.0 && domain.free_surface.is_some() {
            // Liquid falls freely through the gas: the speed it gains over the box.
            let large = extents.iter().copied().fold(0.0, f64::max);
            u_char = u_char.max((2.0 * a * large).sqrt());
        } else if a > 0.0 {
            let large = extents.iter().copied().fold(0.0, f64::max);
            // The thinnest viscosity flows fastest, so the Mach check holds in every cell.
            let viscous = match thinnest {
                Some(viscosity) => a * small * small / (8.0 * viscosity),
                // A plane channel's wall stress ρ a H / 2 holds for any fluid; at its wall shear
                // rate γ̇_w the Newtonian peak speed is γ̇_w H / 4.
                None => shear_rate_at_stress(&fluid, density * a * gap / 2.0, initial_kelvin).map_or(f64::INFINITY, |g| g * gap / 4.0),
            };
            u_char = u_char.max(viscous.min((2.0 * a * large).sqrt()));
        }
        if !u_char.is_finite() {
            return Err(Error::Invalid("the flow's velocity scale is not a finite number".into()));
        }
        let viscosity = match newtonian {
            Some(viscosity) => viscosity,
            None => {
                // The wall shear rate of a plane channel's parabola at that speed, 4 u / H.
                let rate = 4.0 * u_char / gap;
                let nu = fluid.viscosity(rate, initial_kelvin) / density;
                if !(nu > 0.0 && nu.is_finite()) {
                    return Err(Error::Invalid(format!(
                        "the {} viscosity of material `{}` at the flow's characteristic shear rate {rate:.3e} is {:e}: give the flow a velocity scale (an inlet, a moving wall, a pressure difference or an acceleration)",
                        fluid.name(),
                        domain.material,
                        nu * density
                    )));
                }
                nu
            }
        };

        // The time step and the number of steps.
        // Sized at the thinnest viscosity, whose τ⁺ is the smallest, so a step the solver chose
        // never puts a cell below the floor.
        // On the finest level the lattice viscosity is 2^K times level 0's (Qi, Klimach & Roller 2019, eq. 8).
        let finest_scale = (0..domain.refinement.len()).fold(1.0, |scale, _| 2.0 * scale);
        let diffusive = (AUTO_TAU_MAX - 0.5) * h * h / (3.0 * thinnest.unwrap_or(viscosity)) / finest_scale;
        let auto = if u_char > 0.0 { (TARGET_LATTICE_VELOCITY * h / u_char).min(diffusive) } else { diffusive };
        let (dt, n) = match (*time_step, *end_time, *steps) {
            (Some(dt), Some(t), _) => {
                let n = (t / dt).round();
                if !(n >= 1.0) {
                    return Err(Error::Invalid(format!("the end time {t} is shorter than the time step {dt}")));
                }
                (dt, n)
            }
            (Some(dt), None, Some(n)) => (dt, n as f64),
            (None, Some(t), _) => {
                let n = (t / auto).ceil().max(1.0);
                (t / n, n)
            }
            (None, None, Some(n)) => (auto, n as f64),
            (_, None, None) => return Err(Error::Invalid(format!("step `{}` needs `end_time` or `steps`", s.name))),
        };
        if !(dt > 0.0 && dt.is_finite()) {
            return Err(Error::Invalid(format!("the time step {dt} is not a positive number")));
        }
        let inlet_ramp_steps = match *inlet_ramp {
            None => 0,
            // The model checked the time is positive and finite (`Procedure::validate`).
            Some(t) => {
                if !BoxFace::ALL.iter().any(|f| matches!(domain.faces.get(*f), FaceCondition::Velocity { .. })) {
                    return Err(Error::Invalid("`inlet_ramp` needs a velocity face: this domain has none".into()));
                }
                if domain.free_surface.is_some() {
                    return Err(Error::Invalid("not supported yet: `inlet_ramp` with a free surface".into()));
                }
                let ramp_steps = (t / dt).ceil();
                if !(ramp_steps <= n) {
                    return Err(Error::Invalid(format!(
                        "the inlet ramp ({t} s, {ramp_steps} steps) is longer than the step ({n} steps): the faces would never reach their velocities"
                    )));
                }
                ramp_steps as u64
            }
        };
        if !(n <= limits.max_steps as f64) {
            return Err(Error::Limit(format!(
                "the step needs {n} time steps of {dt}, above the cap of {}; shorten it or raise `max_steps`",
                limits.max_steps
            )));
        }
        let n = n as u64;
        let updates = (total as f64) * (n as f64);
        if !(updates <= limits.max_cell_updates as f64) {
            return Err(Error::Limit(format!(
                "{total} cells for {n} time steps is {updates:e} cell updates, above the cap of {:e}: coarsen the spacing or shorten the step{}",
                limits.max_cell_updates as f64,
                limits.raise("max_cell_updates", total.saturating_mul(n), limits.max_cell_updates_ceiling())
            )));
        }

        // Lattice parameters and the stability limits.
        let nu = viscosity * dt / (h * h);
        let tau_plus = 3.0 * nu + 0.5;
        let lattice_velocity = u_char * dt / h;
        let mach = lattice_velocity / crate::lattice::CS2.sqrt();
        if mach > MAX_MACH {
            return Err(Error::Invalid(format!(
                "the lattice Mach number is {mach:.3} (velocity {u_char} with time step {dt} and spacing {h}), above {MAX_MACH}: lower the time step"
            )));
        }
        // A shear-dependent fluid in lattice units; its temperatures count from the scalar
        // lattice's zero.
        let viscosity_scale = dt / (density * h * h);
        // A viscosity table's τ range, from its thinnest to its most viscous point: a cell's
        // temperature never takes it outside, so no cell is clamped.
        let table_tau = table.as_ref().map(|t| t.range().map(|mu| 0.5 + 3.0 * mu * viscosity_scale));
        let rheology = (newtonian.is_none() || table.is_some()).then(|| Rheology {
            fluid,
            rate_scale: 1.0 / dt,
            viscosity_scale,
            tau: table_tau.map_or([MIN_TAU, crate::rheology::MAX_TAU], |[_, high]| [MIN_TAU, high.max(crate::rheology::MAX_TAU)]),
            zero: domain.thermal.as_ref().map_or(initial_kelvin, |t| t.temperature_zero),
            table,
        });
        let shear_dependent_tau = rheology.as_ref().map(|r| crate::solve::ShearDependentTau { characteristic: tau_plus, range: r.tau });
        let tau_plus = if let Some([thinnest, _]) = table_tau {
            // A viscosity table: the thinnest viscosity sets the smallest τ⁺ a cell takes, refused
            // below the floor as a constant viscosity is.
            if !(thinnest >= MIN_TAU) {
                return Err(Error::Invalid(format!(
                    "the relaxation time τ = {thinnest:.5} at the thinnest viscosity of material `{}`'s viscosity table is below {MIN_TAU}: the grid cannot resolve it at this time step; refine the spacing or raise the time step",
                    domain.material
                )));
            }
            tau_plus.max(thinnest)
        } else if let Some(r) = &rheology {
            // A shear-dependent fluid: τ⁺ at the characteristic shear rate, while each cell takes
            // its own within [τ_min, τ_max]. A cell sheared past τ_min's viscosity is floored
            // there (counted), so only a fluid floored at every shear rate is refused.
            shear_dependent_floor(r, &domain, initial_kelvin, tau_plus, &mut warnings)?;
            tau_plus.clamp(r.tau[0], r.tau[1])
        } else {
            // The Spalart–Allmaras model on resolved walls keeps the laminar floor: its ν_t goes to 0
            // at a wall (ν̃ = 0 there), so the wall cells, the most sheared, keep the fluid's own τ⁺.
            // With its wall law the wall is the boundary nodes, which do not collide, and the first
            // cells that do carry ν̃ = κ u_τ y, the model's log-layer value, like a subgrid model's:
            // the turbulent floor, with the regularised and hybrid collisions only. The TRT collision
            // keeps the laminar floor (#1063: unstable in an oblique stream near the floor); MRT has
            // its own bound. Revisit when the stream-stability analysis of the regularised and
            // hybrid collisions near τ⁺ ½ (the LES study, #785) lands.
            let regularized = collision.unwrap_or_default().is_regularized();
            let eddy = turbulence.as_ref().is_some_and(|t| match t {
                Turbulence::SpalartAllmaras { wall_model, .. } => wall_model.is_some() && regularized,
                _ => true,
            });
            let min_tau = laminar_or_eddy_min_tau(eddy);
            if !tau_plus.is_finite() {
                return Err(Error::Invalid(format!(
                    "the relaxation time τ = {tau_plus} is not finite for viscosity {viscosity} at this spacing and time step; lower the time step or raise the spacing"
                )));
            }
            if !(tau_plus >= min_tau) {
                let model = if turbulence.is_none() { ", or add a turbulence model (`turbulence`)" } else { "" };
                return Err(Error::Invalid(format!(
                    "the relaxation time τ = {tau_plus:.5} is below {min_tau}: the grid cannot resolve viscosity {viscosity} at this time step (cell Reynolds number {:.1}); refine the spacing or raise the time step{model}",
                    if nu > 0.0 { lattice_velocity / nu } else { f64::INFINITY }
                )));
            }
            tau_plus
        };
        if !tau_plus.is_finite() {
            return Err(Error::Invalid(format!(
                "the relaxation time τ = {tau_plus} is not finite for viscosity {viscosity} at this spacing and time step; lower the time step or raise the spacing"
            )));
        }
        // The smallest τ⁺ a cell takes, for the stability warnings below: a table's thinnest.
        let smallest_tau = table_tau.map_or(tau_plus, |[thinnest, _]| thinnest);
        let magic_given = magic.is_some();
        let magic = magic.unwrap_or(DEFAULT_MAGIC);
        let tau_minus = 0.5 + magic / (tau_plus - 0.5);
        let acceleration = domain.acceleration.map(|c| c * dt * dt / h);
        if norm(acceleration) > MAX_LATTICE_ACCELERATION {
            return Err(Error::Invalid(format!(
                "the lattice acceleration is {:.3e}, above {MAX_LATTICE_ACCELERATION}: lower the time step",
                norm(acceleration)
            )));
        }

        // Heat: the scalar lattice's relaxation time from the diffusivity, the conditions in
        // lattice units (a flux is a temperature per step through a cell face).
        let mut thermal = match &domain.thermal {
            // Melting and freezing live on the temperature lattice: without heat nothing would
            // ever freeze, so a phase change is refused rather than ignored.
            None if material.is_some_and(|m| m.phase_change.is_some()) => {
                return Err(Error::Invalid(format!(
                    "material `{}` has a phase change (melting and freezing), which needs heat in the fluid: give fluid domain `{}` a `thermal` block, or remove the phase change",
                    domain.material,
                    s.procedure.fluid_domain().unwrap_or_default()
                )));
            }
            None => None,
            Some(t) => {
                let props = material.and_then(|m| m.thermal.as_ref());
                let (Some(Directional::Isotropic(k)), Some(c)) = (props.and_then(|p| p.conductivity), props.and_then(|p| p.specific_heat)) else {
                    return Err(Error::Invalid(format!(
                        "material `{}` needs an isotropic conductivity and a specific heat for heat in the fluid",
                        domain.material
                    )));
                };
                let rho_c = density * c;
                let diffusivity = k / rho_c;
                if !(diffusivity > 0.0 && diffusivity.is_finite()) {
                    return Err(Error::Invalid(format!("the thermal diffusivity k / (ρ c) of material `{}` is {diffusivity}", domain.material)));
                }
                let alpha = diffusivity * dt / (h * h);
                let tau = 4.0 * alpha + 0.5;
                if !(tau >= MIN_TAU && tau.is_finite()) {
                    return Err(Error::Invalid(format!(
                        "the thermal relaxation time τ_T = {tau:.5} is below {MIN_TAU} or not finite: the grid cannot resolve diffusivity {diffusivity} at this time step (cell Péclet number {:.1}); refine the spacing or raise the time step",
                        if alpha > 0.0 { lattice_velocity / alpha } else { f64::INFINITY }
                    )));
                }
                if tau > THERMAL_TAU_WARNING {
                    warnings.push(format!("the thermal relaxation time τ_T = {tau:.3} is large: heat diffuses fast on this grid and time step, so the transient is coarse in time (a steady state hardly depends on it); a shorter time step follows a transient more closely"));
                }
                let flux_scale = dt / (rho_c * h);
                // The temperature the lattice counts from (the model's, never how it is shown).
                let zero = t.temperature_zero;
                let mut faces = [ThermalCondition::Adiabatic {}; 6];
                for face in BoxFace::ALL {
                    let c = t.faces.get(face);
                    if matches!(c, ThermalCondition::Flux { .. })
                        && matches!(
                            domain.faces.get(face),
                            FaceCondition::Velocity { .. } | FaceCondition::Pressure { .. } | FaceCondition::Periodic {}
                        )
                    {
                        return Err(Error::Invalid(format!(
                            "box face {}: a heat flux goes on a wall, not on an inlet, outlet or periodic face",
                            face.name()
                        )));
                    }
                    if let Some(slot) = faces.get_mut(face.index()) {
                        *slot = lattice_thermal(c, flux_scale, zero)?;
                    }
                }
                let beta = t.expansion.unwrap_or(0.0);
                let phase = match material.and_then(|m| m.phase_change) {
                    None => None,
                    Some(p) => {
                        let latent = p.latent_heat / c;
                        if !(latent > 0.0 && latent.is_finite()) {
                            return Err(Error::Invalid(format!("the latent heat of material `{}` does not fit this lattice", domain.material)));
                        }
                        Some(PhaseSetup { latent, solidus: kelvin_above(p.solidus, zero), liquidus: kelvin_above(p.liquidus, zero) })
                    }
                };
                Some(ThermalSetup {
                    specific_heat: c,
                    tau,
                    magic: thermal_magic(tau),
                    diffusivity,
                    initial_temperature: kelvin_above(t.initial_temperature, zero),
                    zero,
                    buoyancy: t.gravity.map(|g| -beta * g * dt * dt / h),
                    faces,
                    heat_scale: rho_c * h * h * h / dt,
                    conductivity: alpha,
                    solids: solids(model, &domain, t, obstacles, rho_c, dt, h, &mut warnings)?,
                    contacts: contacts(t, rho_c, dt, h)?,
                    phase,
                })
            }
        };

        // Validate scaled thermal baffle conductance here so `estimate` refuses the exact same
        // overflowing conductances that `Baffle::prepare` refuses when allocating the flow.
        if let Some(t) = &thermal {
            for b in &domain.baffles {
                let g = b.conductance * h * h / t.heat_scale;
                if !g.is_finite() || (b.conductance > 0.0 && g <= 0.0) {
                    return Err(Error::Invalid(format!("baffle `{}` conductance does not fit this lattice", b.name)));
                }
            }
        }

        // Obstacles, their face names and their faces' wall velocities.
        let mut domain_obstacles = Vec::with_capacity(domain.obstacles.len());
        for body in &domain.obstacles {
            let (index, o) = obstacles
                .iter()
                .enumerate()
                .find(|(_, o)| &o.body == body)
                .ok_or_else(|| Error::NotFound(format!("obstacle body `{body}` has no surface (open the design or import its surface)")))?;
            let tags = o.surface.tri_face().iter().copied().max().map_or(1, |m| m as usize + 1).max(o.faces.len());
            let names: Vec<String> = (0..tags).map(|t| o.faces.get(t).cloned().unwrap_or_else(|| format!("face{t}"))).collect();
            let mut velocities = vec![[0.0; 3]; tags];
            let mut thermal_faces = vec![ThermalCondition::Adiabatic {}; tags];
            if let (Some(t), Some(ts)) = (&domain.thermal, &thermal) {
                // power per area → temperature per step through a cell face, as for the box faces
                let flux_scale = h * h / ts.heat_scale;
                for sb in t.surfaces.iter().filter(|sb| &sb.face.body == body) {
                    let mut hit = false;
                    for (tag, name) in names.iter().enumerate() {
                        if sb.face.selects(&fieldcraft_model::GeometryRef::face(body.as_str(), name.as_str())?) {
                            hit = true;
                            if let Some(slot) = thermal_faces.get_mut(tag) {
                                *slot = lattice_thermal(&sb.condition, flux_scale, ts.zero)?;
                            }
                        }
                    }
                    if !hit {
                        return Err(Error::NotFound(format!("the {} is not a face of the obstacle's surface", sb.face)));
                    }
                }
            }
            for sb in domain.surfaces.iter().filter(|sb| &sb.face.body == body) {
                let mut hit = false;
                for (tag, name) in names.iter().enumerate() {
                    if sb.face.selects(&fieldcraft_model::GeometryRef::face(body.as_str(), name.as_str())?) {
                        hit = true;
                        if let (Some(slot), SurfaceCondition::MovingWall { velocity }) = (velocities.get_mut(tag), sb.condition) {
                            *slot = velocity.map(|c| c * dt / h);
                        }
                    }
                }
                if !hit {
                    return Err(Error::NotFound(format!("the {} is not a face of the obstacle's surface", sb.face)));
                }
            }
            domain_obstacles.push(ObstacleFaces { index, names, velocities, thermal: thermal_faces });
        }
        // A run to steady state: the solids' heat capacity as small as the lattice allows.
        if steady.is_some()
            && let Some(ts) = &mut thermal
        {
            for s in &mut ts.solids {
                let floor = crate::conduction::smallest_capacity(s.conductivity);
                if floor < s.capacity {
                    s.capacity_scale = floor / s.capacity;
                    s.capacity = floor;
                    warnings.push(format!(
                        "conducting solid `{}`: its heat capacity is scaled by {:.3e} to reach the steady state sooner; the temperatures before it are not a physical transient",
                        s.body, s.capacity_scale
                    ));
                }
            }
        }
        let zones = zones(&domain, &grid, viscosity, dt, density)?;
        let surface = match &domain.free_surface {
            None => None,
            Some(fs) => {
                let mut liquid = Vec::with_capacity(fs.liquid.len());
                for (i, r) in fs.liquid.iter().enumerate() {
                    let range = cell_range(&grid, r.min, r.max).ok_or_else(|| {
                        Error::Invalid(format!(
                            "liquid region {i} contains no cell centre: make it at least one spacing ({}) across and put it inside the box",
                            grid.spacing
                        ))
                    })?;
                    liquid.push(range);
                }
                Some(SurfaceSetup { liquid })
            }
        };
        if mach > MACH_WARNING {
            warnings.push(format!(
                "lattice Mach number {mach:.3}: the compressibility error, of order Ma² ≈ {:.1}%, may be visible",
                100.0 * mach * mach
            ));
        }
        let collision = collision.unwrap_or_default();
        // The multiple-relaxation-time collision is linearly unstable at rest below
        // `mrt::MIN_VISCOSITY`, and a subgrid model does not lift it (tests/mrt_stability.rs).
        if collision == Collision::Mrt && !(smallest_tau >= mrt_min_tau()) {
            return Err(Error::Invalid(format!(
                "the relaxation time τ = {smallest_tau:.5}, a lattice viscosity ν Δt/Δx² of {:e}, is below {:.5}, the stability bound of the MRT collision (`collision: \"mrt\"`): under a lattice viscosity of {:e} it is linearly unstable in fluid at rest, with or without a turbulence model, and fills the flow with grid-scale noise (von Neumann analysis of its rates; d'Humières et al. 2002, appendix A, state ν > 2.54e-3 for theirs); use `collision: \"regularized\"` or `\"hrr\"`, or refine the spacing or raise the time step",
                (smallest_tau - 0.5) / 3.0,
                mrt_min_tau(),
                crate::mrt::MIN_VISCOSITY
            )));
        }
        if mrt_near_stream_limit(collision, smallest_tau) {
            warnings.push(format!(
                "τ = {smallest_tau:.5}: the MRT collision is stable at rest here, but its bound rises with the flow's speed to τ = {:.5} at lattice Mach 0.1; where the flow is faster than its bound allows it gains grid-scale noise; `collision: \"regularized\"` or `\"hrr\"`, a finer spacing or a longer time step avoids it",
                mrt_stream_min_tau()
            ));
        }
        // The model checked σ's range; a dynamic σ comes from a subgrid model's eddy viscosity.
        let dynamic_sigma = collision == Collision::Hrr && *sigma == Some(HrrSigma::Dynamic);
        if dynamic_sigma && turbulence.is_none() {
            return Err(Error::Invalid(
                "dynamic σ needs a subgrid model's eddy viscosity: add `turbulence` (Vreman's or Smagorinsky's model)".into(),
            ));
        }
        if dynamic_sigma && spalart_allmaras.is_some() {
            return Err(Error::Invalid(
                "not supported yet: dynamic σ with the Spalart–Allmaras model, whose Reynolds-averaged eddy viscosity is not a subgrid one; give a fixed `sigma`".into(),
            ));
        }
        let hybrid_sigma = HrrSigma::fixed(*sigma);
        if *trace_bulk_one && collision != Collision::Hrr {
            return Err(Error::Invalid(format!(
                "`trace_bulk_one` is the hybrid collision's trace relaxation: it needs `collision: \"hrr\"`, not {}",
                collision.name()
            )));
        }
        if collision != Collision::Hrr && sigma.is_some() {
            warnings.push(format!("the hybrid collision's σ (`sigma`) has no effect with the {} collision", collision.name()));
        }
        // The stream limit is measured at Λ = 3/16 only (tests/trt_stability.rs). Past TRT_STREAM_LIMIT
        // (τ⁺ − ½) a stream oblique to the lattice is linearly unstable under two relaxation times; at any
        // other Λ it is not established, and the setup says so once. The cell Reynolds number does not
        // depend on the time step, so only the spacing or the collision changes it.
        if collision == Collision::Trt && magic == DEFAULT_MAGIC {
            if lattice_velocity > TRT_STREAM_LIMIT * (smallest_tau - 0.5) {
                warnings.push(format!(
                    "the lattice velocity {lattice_velocity:.4} is above {:.4} = {TRT_STREAM_LIMIT} (τ − ½) at τ = {smallest_tau:.4} with Λ = 3/16 (cell Reynolds number {:.1}, above {:.1}): there the two-relaxation-time collision is linearly unstable where the flow is oblique to the grid, and grid-scale waves grow; a finer spacing or the regularized collision (`collision: \"regularized\"`) avoids it, the time step does not change it",
                    TRT_STREAM_LIMIT * (smallest_tau - 0.5),
                    3.0 * lattice_velocity / (smallest_tau - 0.5),
                    3.0 * TRT_STREAM_LIMIT
                ));
            }
        } else if collision == Collision::Trt {
            warnings.push(format!(
                "the stream-stability limit of the two-relaxation-time collision has not been established for Λ = {magic} (`magic`): it is measured only at Λ = 3/16, where it is {TRT_STREAM_LIMIT} (τ − ½) in the smallest sampled direction; for example 3.7 (τ − ½) at Λ = ½ and 4.5 at Λ = 1/24, in four sampled directions; use Λ = 3/16 or `collision: \"regularized\"`"
            ));
        }
        // Below MIN_TAU (reachable only with a turbulence model) the TRT velocity inlet did not
        // hold a 1e-6 disturbance at #820's Mach number 0.087 (16³ box: departures of 2e-3–1e-2
        // at τ = 0.5005, 5e-3 and more at 0.5025–0.503), and with Λ = 3/16 the uniform stream
        // along x is itself linearly unstable for τ ≤ 0.502 at that speed (tests/trt_stability.rs); a
        // uniform inflow has no eddy viscosity to lift the inlet cell's τ.
        if trt_inlet_near_half(&domain, collision, smallest_tau) {
            warnings.push(format!(
                "τ = {smallest_tau:.4} is below {MIN_TAU}, where the two-relaxation-time velocity inlet is not stable: a uniform inflow has no eddy viscosity to raise it; a finer spacing or a longer time step is safer"
            ));
        }
        // Under MRT a velocity inlet below MIN_TAU with a uniform pressure outlet can carry a bounded
        // plane stress wave (#1005): the deviatoric normal stress crosses the box and reflects off the
        // outlet, and MRT relaxes it at about ω = 2, so it damps only with the bulk. Measured on
        // 4-cell and 16-cell boxes, its growth vanishes at τ⁺ 0.5048; MRT is refused below
        // `mrt::MIN_VISCOSITY` (τ⁺ 0.50354), so this applies to the band above that bound only.
        // The convective outlet does not carry it.
        if mrt_inlet_outlet_near_half(&domain, collision, smallest_tau) {
            warnings.push(format!(
                "τ = {smallest_tau:.4} is below {MIN_TAU}: with a velocity inlet and a uniform pressure outlet, a bounded plane stress wave can appear and persist under the MRT collision; the convective outflow (`outflow: \"convective\"`) on the pressure face avoids it, or a finer spacing or a longer time step"
            ));
        }
        if regularized_near_limit(collision, smallest_tau) {
            warnings.push(format!(
                "τ = {smallest_tau:.4} is below {REGULARIZED_TAU_LIMIT}, where even the regularized collision went unstable on a coarse bluff-body grid: the inlet and outlet still reflect pressure waves there; a finer spacing is safer"
            ));
        }
        if collision != Collision::Trt && magic_given {
            warnings.push(format!("the two-relaxation-time parameter Λ (`magic`) has no effect with the {} collision", collision.name()));
        }
        // A subgrid model on halfway walls: an oblique face of an obstacle is a staircase of cell faces, which the
        // interpolated walls avoid (their refusals with a wall model or a free surface leave nothing to suggest).
        let subgrid = turbulence.as_ref().is_some_and(|t| matches!(t, Turbulence::Smagorinsky { .. } | Turbulence::Vreman { .. }));
        if subgrid && walls.is_halfway() && turbulence.as_ref().and_then(|t| t.wall_model()).is_none() && domain.free_surface.is_none() {
            let staircase = domain.obstacles.iter().find(|body| obstacles.iter().any(|o| &o.body == *body && has_staircase(o, domain.spacing)));
            if let Some(body) = staircase {
                warnings.push(format!(
                    "a subgrid model with halfway obstacle walls: obstacle `{body}` has faces that are not parallel to the grid, which halfway bounce-back turns into a staircase (measured: 13 % more drag on a circular cylinder at Re 3900 on 16 cells per diameter); `walls: \"interpolated\"` places the wall where the surface is"
                ));
            }
        }

        Ok(Setup {
            step: s.name.clone(),
            grid,
            density,
            viscosity,
            time_step: dt,
            steps: n,
            inlet_ramp_steps,
            frames: *frames,
            tau_plus,
            tau_minus,
            magic,
            collision,
            sigma: hybrid_sigma,
            dynamic_sigma,
            trace_bulk_one: *trace_bulk_one,
            smagorinsky,
            vreman,
            spalart_allmaras,
            van_driest,
            wall_model,
            walls,
            turbulent_prandtl,
            velocity: u_char,
            lattice_velocity,
            mach,
            acceleration,
            initial_velocity: domain.initial_velocity.map(|c| c * dt / h),
            obstacles: domain_obstacles,
            thermal,
            steady: steady.as_ref().map(|r| crate::steady::SteadySetup::new(r, n, dt)).transpose()?,
            zones,
            surface,
            rheology,
            shear_dependent_tau,
            warnings,
            domain,
            limits: *limits,
            level: None,
        })
    }

    /// Model units per lattice unit of volume flow (cell volumes per step).
    pub fn volume_flow_scale(&self) -> f64 {
        self.grid.spacing.powi(3) / self.time_step
    }

    /// Whether a turbulence model (Smagorinsky's, Vreman's or Spalart–Allmaras) gives the cells
    /// an eddy viscosity.
    pub fn turbulent(&self) -> bool {
        self.smagorinsky > 0.0 || self.vreman > 0.0 || self.spalart_allmaras.is_some()
    }

    /// Model units per lattice unit of velocity, pressure and force.
    pub fn velocity_scale(&self) -> f64 {
        self.grid.spacing / self.time_step
    }

    pub fn pressure_scale(&self) -> f64 {
        self.density * self.grid.spacing * self.grid.spacing / (self.time_step * self.time_step)
    }

    pub fn force_scale(&self) -> f64 {
        self.pressure_scale() * self.grid.spacing * self.grid.spacing
    }

    /// A velocity in lattice units.
    pub fn to_lattice(&self, v: [f64; 3]) -> [f64; 3] {
        let k = 1.0 / self.velocity_scale();
        v.map(|c| c * k)
    }

    /// The lattice density of a gauge pressure: `1 + p / (c_s² ρ₀ Δx²/Δt²)`.
    pub fn lattice_density(&self, pressure: f64) -> f64 {
        1.0 + pressure / (crate::lattice::CS2 * self.pressure_scale())
    }

    /// The gauge pressure of a lattice density (the inverse of [`Setup::lattice_density`]).
    pub fn gauge_pressure(&self, rho: f64) -> f64 {
        (rho - 1.0) * crate::lattice::CS2 * self.pressure_scale()
    }

    /// Re-verify this setup's cell, step and cell-update counts against `limits` so direct
    /// library callers passing stricter limits to `solve_fluid_setup*` cannot bypass the caps.
    pub(crate) fn check_limits(&self, limits: &Limits) -> Result<()> {
        let counts = [self.grid.cells[0] as u64, self.grid.cells[1] as u64, self.grid.cells[2] as u64];
        limits.check_cells(counts)?;
        if self.steps > limits.max_steps {
            return Err(Error::Limit(format!("the run needs {} steps; the cap is {}", self.steps, limits.max_steps)));
        }
        let total = counts[0].saturating_mul(counts[1]).saturating_mul(counts[2]);
        let updates = total.saturating_mul(self.steps);
        if updates > limits.max_cell_updates {
            return Err(Error::Limit(format!(
                "the run needs {:.2e} cell updates; the cap is {:.2e}{}",
                updates as f64,
                limits.max_cell_updates as f64,
                limits.raise("max_cell_updates", updates, limits.max_cell_updates_ceiling())
            )));
        }
        Ok(())
    }

    /// The smallest symmetric relaxation time `τ⁺` any cell can take (`tau_plus`, the thinnest
    /// entry of a viscosity table, or the attainable clamped minimum of a shear-dependent fluid).
    pub fn smallest_tau(&self) -> f64 {
        let kelvin = self.thermal.as_ref().map_or_else(|| self.rheology.as_ref().map_or(0.0, |r| r.zero), |t| t.initial_temperature + t.zero);
        self.rheology.as_ref().map_or(self.tau_plus, |r| r.smallest_tau(kelvin))
    }

    /// The thinnest kinematic viscosity (model units) any cell can take (`viscosity`, the thinnest
    /// entry of a viscosity table over `density`, or the clamped minimum of a shear-dependent fluid).
    pub fn thinnest_viscosity(&self) -> f64 {
        if let Some(r) = &self.rheology {
            if let Some(t) = &r.table {
                return t.range()[0] / self.density;
            }
            let tau_min = self.smallest_tau();
            if r.viscosity_scale > 0.0 && self.density > 0.0 {
                return (tau_min - 0.5) / (3.0 * r.viscosity_scale * self.density);
            }
        }
        self.viscosity
    }

    /// The active lower bound on `τ⁺` enforced by [`Setup::new`] for this step's collision,
    /// turbulence model, and rheology.
    pub fn active_min_tau(&self) -> f64 {
        let eddy = self.smagorinsky > 0.0
            || self.vreman > 0.0
            || (self.spalart_allmaras.is_some() && self.wall_model.is_some() && self.collision.is_regularized());
        base_min_tau(self.collision, eddy, self.rheology.is_some())
    }

    /// Whether [`Setup::new`] already emitted a collision-specific `τ⁺` limit warning
    /// (MRT stream bound, TRT inlet below `MIN_TAU`, MRT inlet/outlet below `MIN_TAU`, or
    /// regularised/HRR below `REGULARIZED_TAU_LIMIT`).
    pub(crate) fn has_tau_limit_warning(&self) -> bool {
        let tau = self.smallest_tau();
        mrt_near_stream_limit(self.collision, tau)
            || trt_inlet_near_half(&self.domain, self.collision, tau)
            || mrt_inlet_outlet_near_half(&self.domain, self.collision, tau)
            || regularized_near_limit(self.collision, tau)
    }

    /// Flow regime summary and pre-run stability / wall-resolution notices for this setup.
    pub fn regime(&self) -> crate::Regime {
        crate::Regime::of(self)
    }
}
