//! The time step: a second-order fractional step, with a second pass for the convective term, for
//! the isothermal weakly compressible Navier–Stokes equations with p = c_s²(ρ − ρ_ref).
//!
//! One step from tⁿ to tⁿ⁺¹ (J. Kim, P. Moin, J. Comput. Phys. 59:308–323, 1985; the incremental
//! pressure of J. van Kan, SIAM J. Sci. Stat. Comput. 7:870–891, 1986):
//! 1. **Predictor** by Adams–Bashforth 2 (Euler on the first step): (ρu)* = (ρu)ⁿ + Δt (R_AB/V − ∇pⁿ),
//!    ∇pⁿ the Green–Gauss gradient of the face pressures ([`flux::face_pressure`]), which conserves
//!    momentum. The step is then repeated with the convective term ½(Cⁿ + C*), C* the convection of
//!    the predicted state (trapezoidal: AB2 convection grows a sound mode by a factor 1 + 4M sin⁴(φ/2)
//!    per step at any Δt, the trapezoidal weight does not); the viscous and body forces stay AB2.
//! 2. **Face fluxes** F* = T(m̂) − Δt D(p̂)_f, with m̂ = (ρu)ⁿ + Δt R_AB/V − Δt ∇p̂ (Green–Gauss,
//!    p̂ = pⁿ + ½δp̃), T(m̂) the transpose of the Green–Gauss integral of the face pressures ([`flux::transposed_mass_flux_into`],
//!    whose divergence is −(V∇)ᵀ: the discrete integration by parts of Morinishi et al. 1998, doi 10.1006/jcph.1998.5962),
//!    with the face pressure taking half of each linear extrapolation (θ = ½, [`flux::EXTRAPOLATION_SHARE`]: derived in
//!    `tests/acoustics.rs` as the share whose first-order term vanishes on the explicit pressure operator),
//!    and D = a(I − P)² of the face pressure differences, P the per-cell fit of those differences
//!    weighted by the two-point coefficients a. a(I − P) is symmetric positive semi-definite on any mesh, so D is
//!    a density diffusion and no skewed cell has an anti-diffusing direction. The filter is this solver's own
//!    construction, from a stability analysis of this scheme: Rhie & Chow 1983's difference of the two-point
//!    and the interpolated cell gradients anti-diffuses the density on skewed cells.
//!    Rebuilt every step (Choi 1999: carried, the gap would grow with time).
//! 3. **Helmholtz equation** of the increment e = δp − δp̃, from the Crank–Nicolson mass balance
//!    V(ρⁿ⁺¹ − ρⁿ)/Δt + ½Σ(Fⁿ⁺¹ + Fⁿ) = 0 with Fⁿ⁺¹ = F* − (Δt/2) a_f (e_N − e_P):
//!    (4V/(c_s²Δt²)) e_P + Σ a_f (e_P − e_N) = −(2/Δt) Σ (F* + Fⁿ) − 4Vδp̃_P/(c_s²Δt²). Symmetric positive definite
//!    and constant on a fixed mesh at a fixed Δt: solved by Chebyshev iteration with the line preconditioner, its
//!    count fixed at set-up from the line bound to reach f64 rounding ([`crate::pressure`]).
//! 4. **Two passes.** Pass 2 repeats the projection from tⁿ with δp̃ = pass 1's δp, with the same solve. The
//!    correction is ρⁿ⁺¹ = ρⁿ + δp/c_s², (ρu)ⁿ⁺¹ = (ρu)ahead − Δt ∇(pⁿ + ½δp), so the pressure acts at the
//!    midpoint in cells and faces alike.
//!
//! The viscous term is explicit: Δt is refused above [`Solver::viscous_time_step`].
//!
//! Receiver cells (the two layers of a port, [`receivers`]) are not computed: their (ρ, u) at
//! tⁿ⁺¹ come from the caller; their known δp enters the passes' midpoint pressure, and the
//! increment solved for is zero there. A face between
//! a computed cell and a receiver takes the receiver's acceleration from its imposed momentum and
//! its extrapolated pressure gradient.
//!
//! Every array of a step lives in [`Work`], sized once in [`Solver::new`]; a step writes each element it reads
//! and swaps buffers at its end, so it allocates nothing.

use std::collections::BTreeMap;
use std::collections::btree_map::Entry;

use crate::boundary::{Boundaries, Condition, receivers};
use crate::flux::{self, FilterScratch, TransposeScratch};
use crate::force::{WallForce, wall_force_by};
use crate::geometry::{CELLS_PER_TASK, FACES_PER_TASK, NO_CELL, fill, map_in_place};
use crate::gradient::{DifferenceFit, LeastSquares, normal_part};
use crate::mesh::{Mesh, Side};
use crate::pressure::{LineSolve, SolveWork, for_zone};
use crate::vec3::{V3, add, dot, scale, sub};
use crate::{Error, Limits, Result};

/// The fluid: the lattice's equation of state and Newtonian viscosities.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fluid {
    /// Reference density ρ_ref (kg/m³).
    pub density: f64,
    /// Speed of sound c_s (m/s).
    pub sound_speed: f64,
    /// Kinematic shear viscosity ν (m²/s); the dynamic viscosity is μ = ρ_ref ν.
    pub viscosity: f64,
    /// Kinematic bulk viscosity ν_b (m²/s); μ_b = ρ_ref ν_b.
    pub bulk_viscosity: f64,
    /// Body force per unit mass (m/s²).
    pub body_force: [f64; 3],
}

impl Fluid {
    /// The gauge pressure of a density: p = c_s²(ρ − ρ_ref).
    pub fn pressure(&self, density: f64) -> f64 {
        self.sound_speed * self.sound_speed * (density - self.density)
    }

    /// The density of a gauge pressure.
    pub fn density_of(&self, pressure: f64) -> f64 {
        self.density + pressure / (self.sound_speed * self.sound_speed)
    }
}

/// The largest viscous number Δt·max_c λ_c the step accepts, as a fraction of Adams–Bashforth 2's limit: the two
/// passes on the scalar model y' = (iΩ + ia − d)y/Δt (Crank–Nicolson acoustics, Adams–Bashforth 2 predictor,
/// trapezoidal convective corrector) keep every root inside the unit circle for d up to 3/4 and convective numbers
/// a up to 1/2 at every acoustic phase Ω, and not at d = 0.9 (`tests/stability.rs`,
/// `the_viscous_number_limit_is_inside_the_pair_region`).
pub const VISCOUS_NUMBER_LIMIT: f64 = 0.75;

/// Passes of the face-difference filter: two give the density diffusion κ² sin⁴(θ/2) on a uniform grid.
const FILTER_ORDER: usize = 2;

/// The solution at one time.
#[derive(Debug, Clone, PartialEq)]
pub struct State {
    pub time: f64,
    pub density: Vec<f64>,
    /// ρu per cell.
    pub momentum: Vec<[f64; 3]>,
    /// Mass flux through each face (kg/s), positive out of its owner.
    pub flux: Vec<f64>,
}

impl State {
    pub fn velocity(&self, cell: usize) -> [f64; 3] {
        let (r, m) = (self.density.get(cell).copied().unwrap_or(f64::NAN), self.momentum.get(cell).copied().unwrap_or([f64::NAN; 3]));
        scale(m, 1.0 / r)
    }
}

/// What a step remembers of the previous one.
#[derive(Debug, Clone)]
struct History {
    /// The convective term C at tⁿ⁻¹ per cell, not negated.
    convection: Vec<V3>,
    /// The viscous and body forces at tⁿ⁻¹ per cell.
    rest: Vec<V3>,
    /// Green–Gauss pressure gradient at tⁿ⁻¹ per cell.
    pressure_gradient: Vec<V3>,
    /// ρ at tⁿ⁻¹ per cell.
    density: Vec<f64>,
}

/// What the two passes of a step share, all from tⁿ and the receivers' imposed state.
struct StepContext {
    /// The same, Adams–Bashforth 2 (a receiver's pressure acceleration).
    gg_half: Vec<V3>,
    /// Gauge pressure at tⁿ per cell.
    p: Vec<f64>,
    /// ρ at tⁿ⁺¹ at the receivers, ρ at tⁿ elsewhere.
    rho1: Vec<f64>,
    /// ρu at tⁿ⁺¹ at the receivers.
    m_imposed: Vec<V3>,
    /// The flux of the imposed momentum per face.
    imposed_flux: Vec<f64>,
    /// The flux of a prescribed face, 0 elsewhere.
    prescribed_flux: Vec<f64>,
}

/// One projection of a pass: the new state and the pressure increment it solved for.
struct Projection {
    rho: Vec<f64>,
    momentum: Vec<V3>,
    flux: Vec<f64>,
    /// δp per cell (receivers: their known increment).
    dp: Vec<f64>,
    /// Green–Gauss gradient of pⁿ + ½δp per cell.
    grad: Vec<V3>,
}

impl Projection {
    fn new(cells: usize, faces: usize) -> Projection {
        Projection {
            rho: vec![0.0; cells],
            momentum: vec![[0.0; 3]; cells],
            flux: vec![0.0; faces],
            dp: vec![0.0; cells],
            grad: vec![[0.0; 3]; cells],
        }
    }
}

/// The δp̃ and its midpoint gradient a projection starts from.
struct Guess<'a> {
    dp: &'a [f64],
    grad: &'a [V3],
}

/// How a face's mass flux is found.
#[derive(Debug, Clone, Copy, PartialEq)]
enum FaceRole {
    /// Predicted and projected: a face of a computed cell between cells or on an outflow.
    Projected,
    /// From the velocity a wall or an inflow imposes.
    Prescribed,
    /// From the imposed momentum: between two receivers, or on a port.
    Imposed,
}

/// The split of the mesh into computed and receiver cells, and the line solve of the Helmholtz equation of the
/// computed ones, its iteration count fixed at set-up.
struct Zone {
    receiver: Vec<bool>,
    face_role: Vec<FaceRole>,
    solve: LineSolve,
}

/// The pressure solve's tolerance: f64's unit round-off, so the algebraic error stays below rounding for every
/// resolved mode (Crank–Nicolson's own error vanishes as ωΔt → 0, so no flow-dependent tolerance exists).
const PRESSURE_TOLERANCE: f64 = f64::EPSILON / 2.0;

/// What turns a state into its face pressures, viscous stresses and wall forces: the mesh, its conditions, the fluid
/// and the least-squares operators, built once. Holds no state, so it evaluates any `State` of its mesh.
pub struct Evaluator<'a> {
    mesh: &'a Mesh,
    boundaries: &'a Boundaries,
    fluid: Fluid,
    density_lsq: LeastSquares,
    velocity_lsq: LeastSquares,
    /// Per patch: whether it is a slip wall.
    slips: Vec<bool>,
}

/// The immutable parts of a solver: the evaluator, the time step, the zone and the operators built once.
struct Model<'a> {
    eval: Evaluator<'a>,
    dt: f64,
    zone: Zone,
    difference_fit: DifferenceFit,
}

/// A fractional-step solver on one mesh at a fixed time step.
pub struct Solver<'a> {
    model: Model<'a>,
    state: State,
    history: Option<History>,
    work: Work,
    steps: usize,
    max_steps: usize,
}

/// Every array a step reads or writes, sized once from the mesh.
struct Work {
    fields: Fields,
    scratch: Scratch,
    ctx: StepContext,
    /// Green–Gauss gradient of pⁿ per cell.
    gg: Vec<V3>,
    /// The convective term C at tⁿ per cell, and the viscous forces (overwritten each step).
    convected: Vec<V3>,
    viscous: Vec<V3>,
    /// The viscous and body forces at tⁿ per cell, and their Adams–Bashforth 2 extrapolation.
    rest: Vec<V3>,
    rest_ab: Vec<V3>,
    /// The convective term extrapolated, and the pass 1 force (AB2 of all forces) per cell.
    convection_ab: Vec<V3>,
    force_ab: Vec<V3>,
    /// The convection of the predicted state, u* per cell, and the pass 2 force per cell.
    convected_p: Vec<V3>,
    u_p: Vec<V3>,
    force_c: Vec<V3>,
    /// δp of the receivers' known increment, and its midpoint gradient when the mesh has receivers.
    dp_receivers: Vec<f64>,
    grad_receivers: Vec<V3>,
    pass1: Projection,
    pass2: Projection,
}

impl Work {
    fn new(mesh: &Mesh, solve: &LineSolve) -> Work {
        let (n, nf) = (mesh.cells(), mesh.faces().len());
        Work {
            fields: Fields::new(n, nf),
            scratch: Scratch::new(mesh, solve),
            ctx: StepContext {
                gg_half: vec![[0.0; 3]; n],
                p: vec![0.0; n],
                rho1: vec![0.0; n],
                m_imposed: vec![[0.0; 3]; n],
                imposed_flux: vec![0.0; nf],
                prescribed_flux: vec![0.0; nf],
            },
            gg: vec![[0.0; 3]; n],
            convected: vec![[0.0; 3]; n],
            viscous: vec![[0.0; 3]; n],
            rest: vec![[0.0; 3]; n],
            rest_ab: vec![[0.0; 3]; n],
            convection_ab: vec![[0.0; 3]; n],
            force_ab: vec![[0.0; 3]; n],
            convected_p: vec![[0.0; 3]; n],
            u_p: vec![[0.0; 3]; n],
            force_c: vec![[0.0; 3]; n],
            dp_receivers: vec![0.0; n],
            grad_receivers: vec![[0.0; 3]; n],
            pass1: Projection::new(n, nf),
            pass2: Projection::new(n, nf),
        }
    }
}

/// The per-step buffers of a projection and of the pressure gradients.
struct Scratch {
    pressure: PressureScratch,
    /// The face pressures of a gradient of p + ½δp.
    pressure_face: Vec<f64>,
    /// p + ½δp̃ per cell.
    p_half: Vec<f64>,
    /// (ρu)ⁿ + Δt × the non-pressure acceleration, per computed cell.
    ahead: Vec<V3>,
    /// The predicted momentum with ∇p̂ removed, per cell.
    m_hat: Vec<V3>,
    /// The face mass flux of m̂ (the transpose of the face pressure integral) and the filter's difference flux, per face.
    m_hat_flux: Vec<f64>,
    transpose: TransposeScratch,
    filter: Vec<f64>,
    filter_scratch: FilterScratch,
    /// The face fluxes F* + Fⁿ per face, and the net outflow of that sum per cell.
    sum: Vec<f64>,
    net: Vec<f64>,
    /// The Helmholtz right side per cell and its solution e per cell (receivers stay 0: the line solve writes
    /// only the computed cells), and the solve's iterates.
    shifted: Vec<f64>,
    e: Vec<f64>,
    solve_work: SolveWork,
}

impl Scratch {
    fn new(mesh: &Mesh, solve: &LineSolve) -> Scratch {
        let (n, nf) = (mesh.cells(), mesh.faces().len());
        Scratch {
            pressure: PressureScratch::new(n),
            pressure_face: vec![0.0; nf],
            p_half: vec![0.0; n],
            ahead: vec![[0.0; 3]; n],
            m_hat: vec![[0.0; 3]; n],
            m_hat_flux: vec![0.0; nf],
            transpose: TransposeScratch::new(mesh),
            filter: vec![0.0; nf],
            filter_scratch: FilterScratch::new(mesh),
            sum: vec![0.0; nf],
            net: vec![0.0; n],
            shifted: vec![0.0; n],
            e: vec![0.0; n],
            solve_work: SolveWork::new(solve),
        }
    }
}

/// The work arrays of a pressure gradient: the cell values, their least-squares gradients and the Green–Gauss input.
struct PressureScratch {
    cells: Vec<[f64; 1]>,
    lsq: Vec<[V3; 1]>,
    grad: Vec<V3>,
}

impl PressureScratch {
    fn new(cells: usize) -> PressureScratch {
        PressureScratch { cells: vec![[0.0]; cells], lsq: vec![[[0.0; 3]; 1]; cells], grad: vec![[0.0; 3]; cells] }
    }
}

/// `values[owner of face f]`: the value a boundary face takes from its cell.
fn owner_value<T: Copy>(mesh: &Mesh, values: &[T], f: usize, missing: T) -> T {
    mesh.faces().get(f).and_then(|x| values.get(x.owner as usize)).copied().unwrap_or(missing)
}

/// A cell's value q_P carried to its boundary face f by its gradient: q_P + ∇q_P·d.
fn carry(mesh: &Mesh, f: usize, q: f64, g: V3) -> f64 {
    q + dot(g, mesh.faces().get(f).map_or([f64::NAN; 3], |x| x.delta))
}

/// What the state at one time gives on cells and faces.
struct Fields {
    u: Vec<V3>,
    /// Gauge pressure per cell.
    p: Vec<f64>,
    /// Gauge pressure per face.
    face_p: Vec<f64>,
    /// Velocity gradient per cell.
    grad_u: Vec<[V3; 3]>,
    /// Viscous stress per face.
    stresses: Vec<[V3; 3]>,
}

impl Fields {
    fn new(cells: usize, faces: usize) -> Fields {
        Fields {
            u: vec![[0.0; 3]; cells],
            p: vec![0.0; cells],
            face_p: vec![0.0; faces],
            grad_u: vec![[[0.0; 3]; 3]; cells],
            stresses: vec![[[0.0; 3]; 3]; faces],
        }
    }
}

/// Adams–Bashforth 2 into `out`: 3/2 now − 1/2 before; `now` on the first step.
fn ab2_into(now: &[V3], before: Option<&[V3]>, out: &mut [V3]) {
    fill(out, CELLS_PER_TASK, |c| match before {
        Some(b) => sub(scale(now[c], 1.5), scale(b[c], 0.5)),
        None => now[c],
    });
}

/// p + ½δp per cell into `out`: the pressure at the midpoint of a pass.
fn half_pressure_into(p: &[f64], dp: &[f64], out: &mut [f64]) {
    fill(out, CELLS_PER_TASK, |c| p[c] + 0.5 * dp[c]);
}

/// The checks a solver's inputs must pass: positive finite density, speed of sound and time step, finite viscosities
/// not negative, a finite body force, the mesh within `limits.max_cells`, and a time step inside the viscous stability
/// limit.
pub fn check_inputs(mesh: &Mesh, boundaries: &Boundaries, fluid: &Fluid, dt: f64, limits: &Limits) -> Result<()> {
    let positive = |v: f64| v.is_finite() && v > 0.0;
    if !(positive(fluid.density) && positive(fluid.sound_speed) && positive(dt)) {
        return Err(Error::Invalid("the density, the speed of sound and the time step must be positive and finite".into()));
    }
    if !(fluid.viscosity.is_finite() && fluid.viscosity >= 0.0 && fluid.bulk_viscosity.is_finite() && fluid.bulk_viscosity >= 0.0) {
        return Err(Error::Invalid("the viscosities must be finite and not negative".into()));
    }
    if fluid.body_force.iter().any(|g| !g.is_finite()) {
        return Err(Error::Invalid("the body force must be finite".into()));
    }
    if mesh.cells() > limits.max_cells {
        return Err(Error::Limit(format!("the mesh has {} cells, more than the limit of {}", mesh.cells(), limits.max_cells)));
    }
    let dt_limit = Solver::viscous_time_step(mesh, boundaries, fluid)?;
    if dt > dt_limit {
        return Err(Error::Invalid(format!("the time step {dt} is past the viscous stability limit {dt_limit} (explicit viscous term)")));
    }
    Ok(())
}

/// The state at t = 0 from `initial(x) = (ρ, u)` at the cell centres; the face fluxes are the interpolated momentum
/// (ρ_owner times the imposed velocity on a wall or an inflow). Refuses a density that is not positive or a velocity
/// that is not finite.
pub fn initial_state(mesh: &Mesh, boundaries: &Boundaries, initial: &dyn Fn([f64; 3]) -> (f64, [f64; 3])) -> Result<State> {
    let positive = |v: f64| v.is_finite() && v > 0.0;
    let mut density = Vec::with_capacity(mesh.cells());
    let mut momentum = Vec::with_capacity(mesh.cells());
    for x in mesh.centres() {
        let (r, u) = initial(*x);
        if !(positive(r) && u.iter().all(|v| v.is_finite())) {
            return Err(Error::Invalid(format!("the initial field at {x:?} has a density that is not positive or a velocity that is not finite")));
        }
        density.push(r);
        momentum.push(scale(u, r));
    }
    let flux = flux::face_normal(mesh, &momentum, &|f| {
        let r = owner_value(mesh, &density, f, f64::NAN);
        match (boundaries.at_face(mesh, f), mesh.faces().get(f)) {
            (Some(c), Some(face)) if c.prescribes_flux() => c.flux_velocity(face.centre, 0.0).map_or([f64::NAN; 3], |u| scale(u, r)),
            _ => owner_value(mesh, &momentum, f, [f64::NAN; 3]),
        }
    })?;
    Ok(State { time: 0.0, density, momentum, flux })
}

impl<'a> Evaluator<'a> {
    /// The evaluator of `mesh` with its conditions and fluid; builds the least-squares operators once.
    pub fn new(mesh: &'a Mesh, boundaries: &'a Boundaries, fluid: Fluid) -> Result<Evaluator<'a>> {
        // The pressure is even about a slip wall: it has the cell's own value at the foot of the perpendicular.
        let slips = boundaries.slips();
        let density: Vec<bool> = boundaries.density_given().iter().zip(&slips).map(|(given, slip)| *given || *slip).collect();
        let density_lsq = LeastSquares::mirrored(mesh, &density, &slips)?;
        let velocity_lsq = LeastSquares::mirrored(mesh, &boundaries.velocity_given(), &slips)?;
        Ok(Evaluator { mesh, boundaries, fluid, density_lsq, velocity_lsq, slips })
    }

    pub fn mesh(&self) -> &Mesh {
        self.mesh
    }

    /// The prescribed outflow pressure of boundary face f, if it has one.
    fn outflow(&self, f: usize) -> Option<f64> {
        self.boundaries.at_face(self.mesh, f).and_then(Condition::pressure)
    }

    /// The velocity boundary face f prescribes at time t, if any.
    fn given_velocity(&self, f: usize, t: f64) -> Option<V3> {
        let centre = self.mesh.faces().get(f).map_or([f64::NAN; 3], |x| x.centre);
        self.boundaries.at_face(self.mesh, f).and_then(|c| c.velocity(centre, t))
    }

    /// The pressure gradient's boundary value at face f: the outflow pressure, else the owner's.
    fn pressure_boundary(&self, cells: &[[f64; 1]], f: usize) -> [f64; 1] {
        [self.outflow(f).unwrap_or_else(|| owner_value(self.mesh, cells, f, [f64::NAN])[0])]
    }

    /// The velocity gradient's boundary value at face f at time t: the prescribed velocity, else the owner's (on a slip
    /// wall without its part normal to the face).
    fn velocity_boundary(&self, u: &[V3], t: f64, f: usize) -> V3 {
        self.given_velocity(f, t).unwrap_or_else(|| {
            let owner = owner_value(self.mesh, u, f, [f64::NAN; 3]);
            match self.mesh.faces().get(f) {
                Some(face) if self.is_slip(f) => sub(owner, normal_part(owner, face.area)),
                _ => owner,
            }
        })
    }

    /// The pressure of boundary face f: its outflow pressure, else its cell's, q with the gradient g, carried to it
    /// with the face's share of the extrapolation ([`Evaluator::carried_share`]).
    fn face_pressure(&self, f: usize, q: f64, g: V3) -> f64 {
        self.outflow(f).unwrap_or_else(|| carry(self.mesh, f, q, scale(g, self.carried_share(f))))
    }

    /// The share of its cell's linear extrapolation that boundary face f's pressure takes: all of it, but on a slip wall
    /// the θ of a face between cells. That is the face between the cell and its mirror image, whose extrapolation is the same.
    fn carried_share(&self, f: usize) -> f64 {
        if self.is_slip(f) { flux::EXTRAPOLATION_SHARE } else { 1.0 }
    }

    /// Whether face f is on a slip wall.
    fn is_slip(&self, f: usize) -> bool {
        match self.mesh.faces().get(f).map(|x| x.side) {
            Some(Side::Patch(p)) => self.slips.get(usize::from(p)).copied().unwrap_or(false),
            _ => false,
        }
    }

    pub fn fluid(&self) -> Fluid {
        self.fluid
    }

    /// The gauge pressure at every face: a boundary face's is its outflow pressure or its cell's extrapolated to it.
    /// Errors with `Error::Invalid` when the state does not fit the mesh.
    pub fn face_pressures(&self, state: &State) -> Result<Vec<f64>> {
        Ok(self.fields(state)?.face_p)
    }

    /// The force and moment about `about` of the fluid on the walls of `patches`, from the pressures and viscous
    /// stresses the scheme takes through their faces. Errors with `Error::Invalid` when the state does not fit the mesh.
    pub fn wall_force(&self, state: &State, patches: &[u16], about: [f64; 3]) -> Result<WallForce> {
        self.wall_faces(state, patches, about, |_, _, _| {})
    }

    /// The pressure force and the friction force on every face of `patches`, by face index: the terms
    /// [`Evaluator::wall_force`] sums. The face's flux is not read, so a kept frame's fields serve.
    pub fn wall_face_forces(&self, state: &State, patches: &[u16]) -> Result<Vec<(usize, V3, V3)>> {
        let mut out = Vec::new();
        self.wall_faces(state, patches, [0.0; 3], |f, pressure, tau| {
            let s = self.mesh.faces().get(f).map_or([f64::NAN; 3], |x| x.area);
            out.push((f, scale(s, pressure), [0, 1, 2].map(|i| -dot(tau[i], s))));
        })?;
        Ok(out)
    }

    /// [`Evaluator::wall_force`], showing `visit` each face with its pressure and viscous stress.
    fn wall_faces(&self, state: &State, patches: &[u16], about: [f64; 3], mut visit: impl FnMut(usize, f64, &[V3; 3])) -> Result<WallForce> {
        self.check_state(state)?;
        let (mesh, fluid, t) = (self.mesh, self.fluid, state.time);
        let u: Vec<V3> = (0..mesh.cells()).map(|c| state.velocity(c)).collect();
        let p: Vec<[f64; 1]> = state.density.iter().map(|r| [fluid.pressure(*r)]).collect();
        let (mu, mu_bulk) = (fluid.density * fluid.viscosity, fluid.density * fluid.bulk_viscosity);
        let owners = mesh.geometry();
        // Only the owners of the wall faces are differentiated, each once; the cell fields are `fields_into`'s.
        let mut grad_p: BTreeMap<usize, V3> = BTreeMap::new();
        let mut grad_u: BTreeMap<usize, [V3; 3]> = BTreeMap::new();
        wall_force_by(mesh, patches, about, |f| {
            let o = owners.owner.get(f).map_or(usize::MAX, |&o| o as usize);
            let gp = match grad_p.entry(o) {
                Entry::Occupied(e) => *e.get(),
                Entry::Vacant(e) => *e.insert(self.density_lsq.gradient_at(mesh, &p, &|g| self.pressure_boundary(&p, g), o)?[0]),
            };
            let pressure = self.face_pressure(f, p.get(o).map_or(f64::NAN, |v| v[0]), gp);
            let (given, slip) = (self.given_velocity(f, t), self.is_slip(f));
            let tau = if given.is_some() || slip {
                let gu = match grad_u.entry(o) {
                    Entry::Occupied(e) => *e.get(),
                    Entry::Vacant(e) => *e.insert(self.velocity_lsq.gradient_at(mesh, &u, &|g| self.velocity_boundary(&u, t, g), o)?),
                };
                match given {
                    Some(ub) => flux::boundary_face_stress(mesh, mu, mu_bulk, f, u[o], &gu, ub),
                    None => flux::slip_face_stress(mesh, mu, mu_bulk, f, u[o], &gu),
                }
            } else {
                [[0.0; 3]; 3]
            };
            visit(f, pressure, &tau);
            Ok((pressure, tau))
        })
    }

    /// Refuses a state whose arrays do not match the mesh's cells and faces.
    fn check_state(&self, state: &State) -> Result<()> {
        let (cells, faces) = (self.mesh.cells(), self.mesh.faces().len());
        if state.density.len() != cells || state.momentum.len() != cells || state.flux.len() != faces {
            return Err(Error::Invalid(format!(
                "the state has {} densities, {} momenta and {} fluxes; the mesh has {cells} cells and {faces} faces",
                state.density.len(),
                state.momentum.len(),
                state.flux.len()
            )));
        }
        Ok(())
    }

    /// The velocity gradient of every cell, from the least-squares gradient of the velocity. Errors with
    /// `Error::Invalid` when the state does not fit the mesh.
    pub fn velocity_gradients(&self, state: &State) -> Result<Vec<[V3; 3]>> {
        Ok(self.fields(state)?.grad_u)
    }

    /// The fields of `state` in new buffers. Refuses a state whose arrays do not match the mesh's cells and faces.
    fn fields(&self, state: &State) -> Result<Fields> {
        self.check_state(state)?;
        let (cells, faces) = (self.mesh.cells(), self.mesh.faces().len());
        let mut fields = Fields::new(cells, faces);
        fields_into(self, state, &mut fields, &mut PressureScratch::new(cells))?;
        Ok(fields)
    }
}

impl<'a> Solver<'a> {
    /// The largest time step the solver accepts for the explicit viscous term on `mesh`:
    /// [`VISCOUS_NUMBER_LIMIT`]/max_c λ_c with λ_c = 2 (4ν/3 + ν_b) Σ_f a_f / V_c over the cell's
    /// stress-carrying faces (not self-periodic, and between cells, on a wall or on an inflow); infinite
    /// without viscosity. λ_c bounds the viscous operator's largest eigenvalue (κ² ≤ Σ_j 4/h_j² =
    /// 2 Σ_f a_f / V on a uniform grid).
    pub fn viscous_time_step(mesh: &Mesh, boundaries: &Boundaries, fluid: &Fluid) -> Result<f64> {
        let stress = 2.0 * (4.0 * fluid.viscosity / 3.0 + fluid.bulk_viscosity);
        let volumes = mesh.volumes();
        let mut largest = 0.0_f64;
        for cell in 0..mesh.cells() {
            let volume = volumes.get(cell).copied().unwrap_or(f64::NAN);
            if !(volume.is_finite() && volume > 0.0) {
                return Err(Error::Internal(format!("cell {cell} has the volume {volume}, not a positive finite number")));
            }
            let mut sum = 0.0;
            for &f in mesh.faces_of(cell) {
                let face = mesh.faces().get(f as usize).ok_or_else(|| Error::Internal(format!("face {f} is out of range")))?;
                if face.is_self_periodic() {
                    continue;
                }
                let carries_stress = face.neighbour().is_some() || boundaries.at_face(mesh, f as usize).is_some_and(Condition::carries_stress);
                if carries_stress {
                    sum += face.coeff;
                }
            }
            largest = largest.max(stress * sum / volume);
        }
        Ok(if largest > 0.0 { VISCOUS_NUMBER_LIMIT / largest } else { f64::INFINITY })
    }

    /// A solver from the initial field `initial(x) = (ρ, u)` at the cell centres; the face fluxes
    /// start as the interpolated momentum.
    pub fn new(
        mesh: &'a Mesh,
        boundaries: &'a Boundaries,
        fluid: Fluid,
        dt: f64,
        initial: &dyn Fn([f64; 3]) -> (f64, [f64; 3]),
        limits: &Limits,
    ) -> Result<Solver<'a>> {
        check_inputs(mesh, boundaries, &fluid, dt, limits)?;
        let zone = Zone::new(mesh, boundaries, fluid.sound_speed, dt, limits)?;
        let eval = Evaluator::new(mesh, boundaries, fluid)?;
        let difference_fit = DifferenceFit::mirrored(mesh, &boundaries.pressure_given(), &boundaries.walls(), &boundaries.slips())?;

        let state = initial_state(mesh, boundaries, initial)?;
        let work = Work::new(mesh, &zone.solve);
        Ok(Solver { model: Model { eval, dt, zone, difference_fit }, state, history: None, work, steps: 0, max_steps: limits.max_steps })
    }

    pub fn state(&self) -> &State {
        &self.state
    }

    /// Whether `cell` is a receiver (imposed, not computed).
    pub fn is_receiver(&self, cell: usize) -> bool {
        self.model.zone.receiver.get(cell).copied().unwrap_or(false)
    }

    /// Steps taken so far.
    pub fn steps(&self) -> usize {
        self.steps
    }

    /// The line bound ρ of the pressure solve and its fixed Chebyshev iteration count per solve.
    pub fn pressure_solve(&self) -> (f64, usize) {
        (self.model.zone.solve.rho(), self.model.zone.solve.iterations())
    }

    /// Total mass Σ ρV (kg).
    pub fn mass(&self) -> f64 {
        self.state.density.iter().zip(self.model.eval.mesh.volumes()).map(|(r, v)| r * v).sum()
    }

    /// Kinetic energy Σ ½ ρ|u|² V (J).
    pub fn kinetic_energy(&self) -> f64 {
        let st = &self.state;
        st.momentum.iter().zip(&st.density).zip(self.model.eval.mesh.volumes()).map(|((m, r), v)| 0.5 * dot(*m, *m) / r * v).sum()
    }

    /// The evaluator of this solver's mesh and conditions.
    pub fn evaluator(&self) -> &Evaluator<'a> {
        &self.model.eval
    }

    /// The gauge pressure at every face of the current state (see [`Evaluator::face_pressures`]).
    pub fn face_pressures(&self) -> Result<Vec<f64>> {
        self.model.eval.face_pressures(&self.state)
    }

    /// The force and moment about `about` of the current state's fluid on the walls of `patches`
    /// (see [`Evaluator::wall_force`]).
    pub fn wall_force(&self, patches: &[u16], about: [f64; 3]) -> Result<WallForce> {
        self.model.eval.wall_force(&self.state, patches, about)
    }

    /// Advance one step of a mesh with no receiver port.
    pub fn step(&mut self) -> Result<()> {
        if self.model.zone.receiver.iter().any(|r| *r) {
            return Err(Error::Invalid("the mesh has a receiver port: step it with the imposed receiver states (step_with)".into()));
        }
        self.step_with(&|_| (f64::NAN, [f64::NAN; 3]))
    }

    /// Advance one step; `imposed(cell)` gives a receiver cell's (ρ, u) at the new time.
    pub fn step_with(&mut self, imposed: &dyn Fn(usize) -> (f64, [f64; 3])) -> Result<()> {
        if self.steps >= self.max_steps {
            return Err(Error::Limit(format!("the run reached its limit of {} steps", self.max_steps)));
        }
        let model = &self.model;
        let (mesh, bounds, fluid, zone, dt) = (model.eval.mesh, model.eval.boundaries, model.eval.fluid, &model.zone, model.dt);
        let n = mesh.cells();
        let c2 = fluid.sound_speed * fluid.sound_speed;
        let state = &self.state;
        let history = self.history.as_ref();
        let work = &mut self.work;
        let (t, t1) = (state.time, state.time + dt);
        let (rho, m, flux_n) = (&state.density, &state.momentum, &state.flux);
        let condition = |f: usize| bounds.at_face(mesh, f);
        let centre = |f: usize| mesh.faces().get(f).map_or([f64::NAN; 3], |x| x.centre);
        let given_velocity = |f: usize, at: f64| condition(f).and_then(|c| c.velocity(centre(f), at));
        let flux_velocity = |f: usize, at: f64| condition(f).and_then(|c| c.flux_velocity(centre(f), at));

        // The receivers' imposed state at tⁿ⁺¹; the other cells keep their tⁿ state.
        fill(&mut work.ctx.rho1, CELLS_PER_TASK, |c| rho[c]);
        fill(&mut work.ctx.m_imposed, CELLS_PER_TASK, |c| m[c]);
        for c in (0..n).filter(|c| zone.receiver[*c]) {
            let (r, u) = imposed(c);
            if !(r.is_finite() && r > 0.0 && u.iter().all(|v| v.is_finite())) {
                return Err(Error::Invalid(format!(
                    "the receiver cell {c} was given a density that is not positive or a velocity that is not finite"
                )));
            }
            work.ctx.rho1[c] = r;
            work.ctx.m_imposed[c] = scale(u, r);
        }

        // Fields and gradients at tⁿ.
        fields_into(&model.eval, state, &mut work.fields, &mut work.scratch.pressure)?;
        std::mem::swap(&mut work.ctx.p, &mut work.fields.p);
        let fields = &work.fields;
        let u = &fields.u;
        let u_value = |f: usize| given_velocity(f, t).unwrap_or_else(|| owner_value(mesh, u, f, [f64::NAN; 3]));
        green_gauss_into(mesh, &fields.face_p, &mut work.gg)?;

        // Forces at tⁿ: the convective term C, and the rest (viscous and body force).
        flux::convection_into(mesh, flux_n, u, &u_value, &mut work.convected)?;
        flux::viscous_into(mesh, &fields.stresses, &mut work.viscous)?;
        let body = fluid.body_force;
        fill(&mut work.rest, CELLS_PER_TASK, |c| add(work.viscous[c], scale(body, rho[c] * mesh.volumes()[c])));
        ab2_into(&work.rest, history.map(|h| h.rest.as_slice()), &mut work.rest_ab);
        ab2_into(&work.convected, history.map(|h| h.convection.as_slice()), &mut work.convection_ab);
        fill(&mut work.force_ab, CELLS_PER_TASK, |c| sub(work.rest_ab[c], work.convection_ab[c]));
        ab2_into(&work.gg, history.map(|h| h.pressure_gradient.as_slice()), &mut work.ctx.gg_half);

        // What both passes share: the fluxes that do not depend on the predicted momentum.
        let m_imposed = &work.ctx.m_imposed;
        flux::face_normal_into(mesh, m_imposed, &|f| owner_value(mesh, m_imposed, f, [f64::NAN; 3]), &mut work.ctx.imposed_flux)?;
        let rho_ahead = |c: usize| history.map_or(rho[c], |h| 2.0 * rho[c] - h.density[c]);
        let faces = mesh.faces();
        fill(&mut work.ctx.prescribed_flux, FACES_PER_TASK, |f| match zone.face_role[f] {
            FaceRole::Prescribed => rho_ahead(faces[f].owner as usize) * dot(flux_velocity(f, t1).unwrap_or([f64::NAN; 3]), faces[f].area),
            _ => 0.0,
        });

        // Pass 1 from the receivers' known increment; its δp and midpoint gradient seed pass 2.
        fill(&mut work.dp_receivers, CELLS_PER_TASK, |c| if zone.receiver[c] { c2 * (work.ctx.rho1[c] - rho[c]) } else { 0.0 });
        let has_receivers = zone.receiver.iter().any(|r| *r);
        if has_receivers {
            half_pressure_into(&work.ctx.p, &work.dp_receivers, &mut work.scratch.p_half);
            pressure_gradient(model, &work.scratch.p_half, &mut work.scratch.pressure, &mut work.scratch.pressure_face, &mut work.grad_receivers)?;
        }
        let grad_half: &[V3] = if has_receivers { &work.grad_receivers } else { &work.gg };
        project(model, state, &work.ctx, &work.force_ab, Guess { dp: &work.dp_receivers, grad: grad_half }, &mut work.scratch, &mut work.pass1)?;
        check_finite(&work.pass1.rho, &work.pass1.momentum, t1)?;
        fill(&mut work.u_p, CELLS_PER_TASK, |c| scale(work.pass1.momentum[c], 1.0 / work.pass1.rho[c]));
        let u_p = &work.u_p;
        let u_predicted = |f: usize| given_velocity(f, t1).unwrap_or_else(|| owner_value(mesh, u_p, f, [f64::NAN; 3]));
        flux::convection_into(mesh, &work.pass1.flux, u_p, &u_predicted, &mut work.convected_p)?;

        // Pass 2: the same state at tⁿ with the trapezoidal convection ½(Cⁿ + C*).
        fill(&mut work.force_c, CELLS_PER_TASK, |c| sub(work.rest_ab[c], scale(add(work.convected[c], work.convected_p[c]), 0.5)));
        project(model, state, &work.ctx, &work.force_c, Guess { dp: &work.pass1.dp, grad: &work.pass1.grad }, &mut work.scratch, &mut work.pass2)?;
        check_finite(&work.pass2.rho, &work.pass2.momentum, t1)?;

        // Commit: the buffers of tⁿ become tⁿ⁻¹'s, and the pass 2 buffers become the state.
        match self.history.as_mut() {
            Some(h) => {
                std::mem::swap(&mut h.convection, &mut work.convected);
                std::mem::swap(&mut h.rest, &mut work.rest);
                std::mem::swap(&mut h.pressure_gradient, &mut work.gg);
                std::mem::swap(&mut h.density, &mut self.state.density);
            }
            None => {
                self.history = Some(History {
                    convection: work.convected.clone(),
                    rest: work.rest.clone(),
                    pressure_gradient: work.gg.clone(),
                    density: self.state.density.clone(),
                });
            }
        }
        std::mem::swap(&mut self.state.density, &mut work.pass2.rho);
        std::mem::swap(&mut self.state.momentum, &mut work.pass2.momentum);
        std::mem::swap(&mut self.state.flux, &mut work.pass2.flux);
        self.state.time = t1;
        self.steps += 1;
        Ok(())
    }
}

/// The fields of the state at its time into `fields`: velocity, pressure, face pressure, velocity gradient, stresses.
fn fields_into(model: &Evaluator, state: &State, fields: &mut Fields, pressure: &mut PressureScratch) -> Result<()> {
    let (mesh, fluid, t) = (model.mesh, model.fluid, state.time);
    let Fields { u, p, face_p, grad_u, stresses } = fields;
    fill(u, CELLS_PER_TASK, |c| state.velocity(c));
    fill(p, CELLS_PER_TASK, |c| fluid.pressure(state.density[c]));
    pressure_faces_into(model, p, pressure, face_p)?;
    let u: &[V3] = u;
    model.velocity_lsq.gradient_into(mesh, u, &|f| model.velocity_boundary(u, t, f), grad_u)?;
    let (mu, mu_bulk) = (fluid.density * fluid.viscosity, fluid.density * fluid.bulk_viscosity);
    flux::face_stresses_into(mesh, mu, mu_bulk, u, grad_u, &|f| model.given_velocity(f, t), stresses)?;
    if model.slips.contains(&true) {
        let owner = mesh.geometry().owner();
        let grad_u: &[[V3; 3]] = grad_u;
        map_in_place(stresses, FACES_PER_TASK, |f, tau| {
            if !model.is_slip(f) {
                return tau;
            }
            let o = owner[f] as usize;
            flux::slip_face_stress(mesh, mu, mu_bulk, f, u[o], &grad_u[o])
        });
    }
    Ok(())
}

/// The face pressures of a cell pressure p into `out`, from its least-squares cell gradient (outflow pressures on outflow faces).
fn pressure_faces_into(model: &Evaluator, p: &[f64], s: &mut PressureScratch, out: &mut [f64]) -> Result<()> {
    let mesh = model.mesh;
    let PressureScratch { cells, lsq, grad } = s;
    fill(cells, CELLS_PER_TASK, |c| [p[c]]);
    model.density_lsq.gradient_into(mesh, cells, &|f| model.pressure_boundary(cells, f), lsq)?;
    fill(grad, CELLS_PER_TASK, |c| lsq[c][0]);
    flux::face_pressure_into(
        mesh,
        p,
        grad,
        &|f| model.face_pressure(f, owner_value(mesh, p, f, f64::NAN), owner_value(mesh, grad, f, [f64::NAN; 3])),
        out,
    )
}

/// The Green–Gauss gradient per cell of a cell pressure p: the face pressures' integral, divided by the cell volume.
fn pressure_gradient(model: &Model, p: &[f64], s: &mut PressureScratch, face: &mut [f64], out: &mut [V3]) -> Result<()> {
    pressure_faces_into(&model.eval, p, s, face)?;
    green_gauss_into(model.eval.mesh, face, out)
}

/// The Green–Gauss gradient per cell into `out`: the face pressures' integral over the cell, divided by its volume.
fn green_gauss_into(mesh: &Mesh, face_p: &[f64], out: &mut [V3]) -> Result<()> {
    flux::pressure_integral_into(mesh, face_p, out)?;
    let volumes = mesh.volumes();
    map_in_place(out, CELLS_PER_TASK, |c, s| scale(s, 1.0 / volumes[c]));
    Ok(())
}

/// One projection of a pass. `guess` is δp̃ (the receivers' known increment in pass 1, pass 1's δp in
/// pass 2) and its midpoint gradient. Solves for the increment e on δp̃ and writes the pass into `out`.
fn project(model: &Model, state: &State, ctx: &StepContext, force: &[V3], guess: Guess, scratch: &mut Scratch, out: &mut Projection) -> Result<()> {
    let (mesh, fluid, zone, dt) = (model.eval.mesh, model.eval.fluid, &model.zone, model.dt);
    let c2 = fluid.sound_speed * fluid.sound_speed;
    let (rho, m, flux_n) = (&state.density, &state.momentum, &state.flux);
    let volumes = mesh.volumes();
    let Scratch { pressure, pressure_face, p_half, ahead, m_hat, m_hat_flux, transpose, filter, filter_scratch, sum, net, shifted, e, solve_work } =
        scratch;

    // Each computed cell's momentum one step on before the pressure: (ρu)ⁿ + Δt × the non-pressure
    // acceleration (a receiver's from its imposed state), and the predicted momentum with ∇p̂ removed.
    fill(ahead, CELLS_PER_TASK, |c| {
        let accel =
            if zone.receiver[c] { add(scale(sub(ctx.m_imposed[c], m[c]), 1.0 / dt), ctx.gg_half[c]) } else { scale(force[c], 1.0 / volumes[c]) };
        add(m[c], scale(accel, dt))
    });
    fill(m_hat, CELLS_PER_TASK, |c| if zone.receiver[c] { ctx.m_imposed[c] } else { sub(ahead[c], scale(guess.grad[c], dt)) });

    // Face fluxes F* = T(m̂) − Δt D(p̂) on the projected faces, written into the pass's flux.
    half_pressure_into(&ctx.p, guess.dp, p_half);
    let outflow = |f: usize| model.eval.outflow(f).unwrap_or(f64::NAN);
    flux::filtered_difference_flux_into(mesh, &model.difference_fit, p_half, &outflow, FILTER_ORDER, filter_scratch, filter)?;
    // T(m̂) is the transpose of the pressure integral (module doc, item 2), including the vertex points of walled corner
    // cells, whose weight rides the faces of their path (`LeastSquares::transpose_into`).
    let excess = |f: usize| match zone.face_role.get(f) {
        Some(FaceRole::Prescribed) => mesh.faces().get(f).map_or(f64::NAN, |face| {
            let excess = dot(face.area, owner_value(mesh, m_hat, f, [f64::NAN; 3])) - ctx.prescribed_flux.get(f).copied().unwrap_or(f64::NAN);
            model.eval.carried_share(f) * excess
        }),
        _ => 0.0,
    };
    flux::transposed_mass_flux_into(mesh, &model.eval.density_lsq, m_hat, &excess, transpose, m_hat_flux)?;
    fill(&mut out.flux, FACES_PER_TASK, |f| match zone.face_role[f] {
        FaceRole::Projected => m_hat_flux[f] - dt * filter[f],
        FaceRole::Prescribed => ctx.prescribed_flux[f],
        FaceRole::Imposed => ctx.imposed_flux[f],
    });

    // Helmholtz solve for the increment e at the computed cells: the mass term of δp̃ moves to the right side.
    fill(sum, FACES_PER_TASK, |f| out.flux[f] + flux_n[f]);
    flux::net_outflow_into(mesh, sum, net)?;
    fill(shifted, CELLS_PER_TASK, |c| -2.0 / dt * (net[c] + 2.0 * volumes[c] * guess.dp[c] / (c2 * dt)));
    zone.solve.solve(shifted, e, solve_work)?;

    // Corrections: Fⁿ⁺¹ = F* − (Δt/2) a (e_N − e_P) on the projected faces; δp = δp̃ + e.
    let g = mesh.geometry();
    map_in_place(&mut out.flux, FACES_PER_TASK, |f, x| {
        if zone.face_role[f] == FaceRole::Projected {
            let other = match g.neighbour[f] {
                NO_CELL => 0.0,
                n => e[n as usize],
            };
            x - 0.5 * dt * g.coeff[f] * (other - e[g.owner[f] as usize])
        } else {
            x
        }
    });
    fill(&mut out.dp, CELLS_PER_TASK, |c| guess.dp[c] + e[c]);
    half_pressure_into(&ctx.p, &out.dp, p_half);
    pressure_gradient(model, p_half, pressure, pressure_face, &mut out.grad)?;
    fill(&mut out.rho, CELLS_PER_TASK, |c| if zone.receiver[c] { ctx.rho1[c] } else { rho[c] + out.dp[c] / c2 });
    fill(&mut out.momentum, CELLS_PER_TASK, |c| if zone.receiver[c] { ctx.m_imposed[c] } else { sub(ahead[c], scale(out.grad[c], dt)) });
    Ok(())
}

/// Refuses a solution whose density is not positive or whose momentum is not finite at `t`.
fn check_finite(rho: &[f64], m: &[V3], t: f64) -> Result<()> {
    if rho.iter().any(|r| !(r.is_finite() && *r > 0.0)) || m.iter().flatten().any(|v| !v.is_finite()) {
        return Err(Error::Invalid(format!(
            "the solution stopped being finite with a positive density at t = {t} (the time step is past the stability limit of the viscous or convective terms)"
        )));
    }
    Ok(())
}

impl Zone {
    fn new(mesh: &Mesh, boundaries: &Boundaries, sound_speed: f64, dt: f64, limits: &Limits) -> Result<Zone> {
        let receiver = receivers(mesh, &boundaries.ports())?;
        let computed = |c: usize| !receiver.get(c).copied().unwrap_or(true);
        let face_role = mesh
            .faces()
            .iter()
            .enumerate()
            .map(|(f, face)| match (face.neighbour(), boundaries.at_face(mesh, f)) {
                (Some(nb), _) if computed(face.owner as usize) || computed(nb) => FaceRole::Projected,
                (None, Some(c)) if c.prescribes_flux() => FaceRole::Prescribed,
                (None, Some(c)) if c.pressure().is_some() && computed(face.owner as usize) => FaceRole::Projected,
                _ => FaceRole::Imposed,
            })
            .collect();

        let (_, solve) = for_zone(mesh, boundaries, sound_speed, dt, PRESSURE_TOLERANCE, limits)?;
        Ok(Zone { receiver, face_role, solve })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::force::wall_force;
    use crate::testing::box_mesh;
    use fieldcraft_model::ElementKind;

    /// The solver's state at t = 0 is the initial state of its field, with one moving wall.
    #[test]
    fn initial_state_is_the_solvers() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [3, 3, 3], &[]);
        let conditions = (0..6u16).map(|p| (p, Condition::wall(if p == 5 { [0.5, 0.0, 0.0] } else { [0.0; 3] }))).collect();
        let boundaries = Boundaries::new(&mesh, conditions).expect("boundaries");
        let initial = |x: [f64; 3]| (1.0 + 0.1 * x[0], [x[1], 0.0, 0.0]);
        let fluid = Fluid { density: 1.0, sound_speed: 1.0, viscosity: 0.01, bulk_viscosity: 0.0, body_force: [0.0; 3] };
        let dt = 0.5 * Solver::viscous_time_step(&mesh, &boundaries, &fluid).expect("viscous step");
        let solver = Solver::new(&mesh, &boundaries, fluid, dt, &initial, &Limits::default()).expect("solver");
        assert_eq!(solver.state(), &initial_state(&mesh, &boundaries, &initial).expect("initial state"));
        assert_eq!(solver.state().time, 0.0);
    }

    /// The wall force from the owners of the wall faces equals the sum over a full field evaluation, bit for bit.
    #[test]
    fn wall_force_from_the_wall_cells_is_the_full_field_sum() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [4, 4, 4], &[]);
        let conditions = (0..6u16).map(|p| (p, Condition::wall(if p == 5 { [0.5, 0.1, 0.0] } else { [0.0; 3] }))).collect();
        let boundaries = Boundaries::new(&mesh, conditions).expect("boundaries");
        let fluid = Fluid { density: 1.2, sound_speed: 10.0, viscosity: 0.01, bulk_viscosity: 0.0, body_force: [0.0; 3] };
        let dt = 0.5 * Solver::viscous_time_step(&mesh, &boundaries, &fluid).expect("viscous step").min(0.05);
        let mut solver = Solver::new(&mesh, &boundaries, fluid, dt, &|x| (1.2 + 0.1 * x[0], [0.0, x[2], 0.0]), &Limits::default()).expect("solver");
        for _ in 0..8 {
            solver.step().expect("step");
        }
        let evaluator = Evaluator::new(&mesh, &boundaries, fluid).expect("evaluator");
        let fields = evaluator.fields(solver.state()).expect("fields");
        let about = [0.2, 0.3, 0.4];
        for patches in [vec![5u16], vec![0, 2], (0..6).collect()] {
            let full = wall_force(&mesh, &patches, &fields.face_p, &fields.stresses, about).expect("full");
            let local = evaluator.wall_force(solver.state(), &patches, about).expect("local");
            assert_eq!(full, local, "patches {patches:?}");
        }
    }

    /// A state that does not fit the mesh is refused by every evaluation, without recursing.
    #[test]
    fn a_state_that_does_not_fit_the_mesh_is_refused() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [2, 2, 2], &[]);
        let conditions = (0..6u16).map(|p| (p, Condition::wall([0.0; 3]))).collect();
        let boundaries = Boundaries::new(&mesh, conditions).expect("boundaries");
        let fluid = Fluid { density: 1.0, sound_speed: 1.0, viscosity: 0.01, bulk_viscosity: 0.0, body_force: [0.0; 3] };
        let evaluator = Evaluator::new(&mesh, &boundaries, fluid).expect("evaluator");
        let mut state = initial_state(&mesh, &boundaries, &|_| (1.0, [0.0; 3])).expect("state");
        state.density.pop();
        assert!(matches!(evaluator.wall_force(&state, &[0], [0.0; 3]), Err(Error::Invalid(_))));
        assert!(matches!(evaluator.velocity_gradients(&state), Err(Error::Invalid(_))));
        assert!(matches!(evaluator.fields(&state), Err(Error::Invalid(_))));
    }
}
