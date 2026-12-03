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
//! 2. **Face fluxes** F* = interp(m̂)·S − Δt D(p̂)_f, with m̂ = (ρu)ⁿ + Δt R_AB/V − Δt ∇p̂ (Green–Gauss,
//!    p̂ = pⁿ + ½δp̃) and D = a(I − P)² of the face pressure differences, P the per-cell fit of those differences
//!    weighted by the two-point coefficients a. a(I − P) is symmetric positive semi-definite on any mesh, so D is
//!    a density diffusion and no skewed cell has an anti-diffusing direction. The filter is this solver's own
//!    construction, from a stability analysis of this scheme: Rhie & Chow 1983's difference of the two-point
//!    and the interpolated cell gradients anti-diffuses the density on skewed cells.
//!    Rebuilt every step (Choi 1999: carried, the gap would grow with time).
//! 3. **Helmholtz equation** of the increment e = δp − δp̃, from the Crank–Nicolson mass balance
//!    V(ρⁿ⁺¹ − ρⁿ)/Δt + ½Σ(Fⁿ⁺¹ + Fⁿ) = 0 with Fⁿ⁺¹ = F* − (Δt/2) a_f (e_N − e_P):
//!    (4V/(c_s²Δt²)) e_P + Σ a_f (e_P − e_N) = −(2/Δt) Σ (F* + Fⁿ) − 4Vδp̃_P/(c_s²Δt²). Symmetric positive definite
//!    and constant on a fixed mesh at a fixed Δt: factored once ([`fieldcraft_solver::cholesky`]).
//! 4. **Two passes.** Pass 2 repeats the projection from tⁿ with δp̃ = pass 1's δp, on the same factor. The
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

use std::collections::BTreeMap;

use fieldcraft_solver::cholesky::{Factor, FactorError, UpperColumns};
use fieldcraft_solver::ordering::fill_reducing_order;
use fieldcraft_solver::sparse::Csr;

use crate::boundary::{Boundaries, Condition, receivers};
use crate::flux;
use crate::force::{WallForce, wall_force};
use crate::gradient::{DifferenceFit, LeastSquares};
use crate::mesh::Mesh;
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

/// The split of the mesh into computed and receiver cells, and the Helmholtz matrix of the
/// computed ones, factored once in a fill-reducing order.
struct Zone {
    receiver: Vec<bool>,
    face_role: Vec<FaceRole>,
    /// `column[k]`: the computed cell that is column k of the factor.
    column: Vec<usize>,
    factor: Factor,
}

/// A fractional-step solver on one mesh at a fixed time step.
pub struct Solver<'a> {
    mesh: &'a Mesh,
    boundaries: &'a Boundaries,
    fluid: Fluid,
    dt: f64,
    zone: Zone,
    density_lsq: LeastSquares,
    velocity_lsq: LeastSquares,
    difference_fit: DifferenceFit,
    state: State,
    history: Option<History>,
    steps: usize,
    max_steps: usize,
}

fn internal(what: &str) -> Error {
    Error::Internal(format!("an index out of range in the step ({what})"))
}

/// `values[owner of face f]`: the value a boundary face takes from its cell.
fn owner_value<T: Copy>(mesh: &Mesh, values: &[T], f: usize, missing: T) -> T {
    mesh.faces().get(f).and_then(|x| values.get(x.owner as usize)).copied().unwrap_or(missing)
}

/// The owner's value carried to boundary face f by its gradient: q_P + ∇q_P·d.
fn extrapolate(mesh: &Mesh, q: &[f64], g: &[V3], f: usize) -> f64 {
    let d = mesh.faces().get(f).map_or([f64::NAN; 3], |x| x.delta);
    owner_value(mesh, q, f, f64::NAN) + dot(owner_value(mesh, g, f, [f64::NAN; 3]), d)
}

/// What the state at one time gives on cells and faces.
struct Fields {
    u: Vec<V3>,
    /// Gauge pressure per cell.
    p: Vec<f64>,
    /// Gauge pressure per face.
    face_p: Vec<f64>,
    /// Viscous stress per face.
    stresses: Vec<[V3; 3]>,
}

/// Adams–Bashforth 2: 3/2 now − 1/2 before; `now` on the first step.
fn ab2(now: &[V3], before: Option<&[V3]>) -> Vec<V3> {
    match before {
        Some(b) => now.iter().zip(b).map(|(a, b)| sub(scale(*a, 1.5), scale(*b, 0.5))).collect(),
        None => now.to_vec(),
    }
}

fn factor_error(e: FactorError) -> Error {
    match e {
        FactorError::TooLarge { entries, limit } => Error::Limit(format!(
            "the pressure equation's factor needs {entries} entries, more than the limit of {limit} (a coarser mesh, or raise max_factor_entries)"
        )),
        FactorError::OutOfMemory { entries } => Error::Limit(format!("not enough memory for the pressure equation's factor ({entries} entries)")),
        FactorError::NotPositiveDefinite { .. } | FactorError::Singular { .. } => {
            Error::Internal("the pressure equation is not positive definite (its diagonal dominates by construction)".into())
        }
        FactorError::Internal(what) => Error::Internal(what),
        FactorError::Cancelled => Error::Internal("the factorization was cancelled".into()),
    }
}

impl<'a> Solver<'a> {
    /// The largest time step the solver accepts for the explicit viscous term on `mesh`:
    /// [`VISCOUS_NUMBER_LIMIT`]/max_c λ_c with λ_c = 2 (4ν/3 + ν_b) Σ_f a_f / V_c over the cell's
    /// stress-carrying faces (not self-periodic, and between cells or carrying a velocity); infinite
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
                let carries_stress =
                    face.neighbour().is_some() || boundaries.at_face(mesh, f as usize).and_then(|k| k.velocity(face.centre, 0.0)).is_some();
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
        let dt_limit = Solver::viscous_time_step(mesh, boundaries, &fluid)?;
        if dt > dt_limit {
            return Err(Error::Invalid(format!("the time step {dt} is past the viscous stability limit {dt_limit} (explicit viscous term)")));
        }
        let zone = Zone::new(mesh, boundaries, fluid.sound_speed, dt, limits)?;
        let density_lsq = LeastSquares::new(mesh, &boundaries.density_given())?;
        let velocity_lsq = LeastSquares::new(mesh, &boundaries.velocity_given())?;
        let difference_fit = DifferenceFit::new(mesh, &boundaries.pressure_given())?;

        let mut density = Vec::with_capacity(mesh.cells());
        let mut momentum = Vec::with_capacity(mesh.cells());
        for x in mesh.centres() {
            let (r, u) = initial(*x);
            if !(positive(r) && u.iter().all(|v| v.is_finite())) {
                return Err(Error::Invalid(format!(
                    "the initial field at {x:?} has a density that is not positive or a velocity that is not finite"
                )));
            }
            density.push(r);
            momentum.push(scale(u, r));
        }
        let flux = flux::face_normal(mesh, &momentum, &|f| {
            let r = owner_value(mesh, &density, f, f64::NAN);
            match (boundaries.at_face(mesh, f), mesh.faces().get(f)) {
                (Some(c), Some(face)) if c.prescribes_flux() => c.velocity(face.centre, 0.0).map_or([f64::NAN; 3], |u| scale(u, r)),
                _ => owner_value(mesh, &momentum, f, [f64::NAN; 3]),
            }
        })?;
        Ok(Solver {
            mesh,
            boundaries,
            fluid,
            dt,
            zone,
            density_lsq,
            velocity_lsq,
            difference_fit,
            state: State { time: 0.0, density, momentum, flux },
            history: None,
            steps: 0,
            max_steps: limits.max_steps,
        })
    }

    pub fn state(&self) -> &State {
        &self.state
    }

    /// Whether `cell` is a receiver (imposed, not computed).
    pub fn is_receiver(&self, cell: usize) -> bool {
        self.zone.receiver.get(cell).copied().unwrap_or(false)
    }

    /// Entries of the pressure equation's Cholesky factor.
    pub fn factor_entries(&self) -> usize {
        self.zone.factor.entries()
    }

    /// Total mass Σ ρV (kg).
    pub fn mass(&self) -> f64 {
        self.state.density.iter().zip(self.mesh.volumes()).map(|(r, v)| r * v).sum()
    }

    /// Kinetic energy Σ ½ ρ|u|² V (J).
    pub fn kinetic_energy(&self) -> f64 {
        let st = &self.state;
        st.momentum.iter().zip(&st.density).zip(self.mesh.volumes()).map(|((m, r), v)| 0.5 * dot(*m, *m) / r * v).sum()
    }

    /// The gauge pressure at every face: a boundary face's is its outflow pressure or its cell's
    /// extrapolated to it.
    pub fn face_pressures(&self) -> Result<Vec<f64>> {
        Ok(self.fields()?.face_p)
    }

    /// The force and moment about `about` of the fluid on the walls of `patches`, from the
    /// pressures and viscous stresses the scheme takes through their faces.
    pub fn wall_force(&self, patches: &[u16], about: [f64; 3]) -> Result<WallForce> {
        let fields = self.fields()?;
        wall_force(self.mesh, patches, &fields.face_p, &fields.stresses, about)
    }

    fn fields(&self) -> Result<Fields> {
        let (mesh, bounds, fluid, t) = (self.mesh, self.boundaries, self.fluid, self.state.time);
        let condition = |f: usize| bounds.at_face(mesh, f);
        let given_velocity = |f: usize| condition(f).and_then(|c| c.velocity(mesh.faces().get(f).map_or([f64::NAN; 3], |x| x.centre), t));
        let u: Vec<V3> = (0..mesh.cells()).map(|c| self.state.velocity(c)).collect();
        let p: Vec<f64> = self.state.density.iter().map(|r| fluid.pressure(*r)).collect();
        let face_p = self.pressure_faces(&p)?;
        let grad_u = self.velocity_lsq.gradient(mesh, &u, &|f| given_velocity(f).unwrap_or_else(|| owner_value(mesh, &u, f, [f64::NAN; 3])))?;
        let (mu, mu_bulk) = (fluid.density * fluid.viscosity, fluid.density * fluid.bulk_viscosity);
        let stresses = flux::face_stresses(mesh, mu, mu_bulk, &u, &grad_u, &given_velocity)?;
        Ok(Fields { u, p, face_p, stresses })
    }

    /// The face pressures of a cell pressure p, from its least-squares cell gradient (outflow pressures on outflow faces).
    fn pressure_faces(&self, p: &[f64]) -> Result<Vec<f64>> {
        let (mesh, bounds) = (self.mesh, self.boundaries);
        let outflow = |f: usize| bounds.at_face(mesh, f).and_then(Condition::pressure);
        let cells: Vec<[f64; 1]> = p.iter().map(|v| [*v]).collect();
        let grad_p: Vec<V3> = self
            .density_lsq
            .gradient(mesh, &cells, &|f| [outflow(f).unwrap_or_else(|| owner_value(mesh, &cells, f, [f64::NAN])[0])])?
            .into_iter()
            .map(|g| g[0])
            .collect();
        flux::face_pressure(mesh, p, &grad_p, &|f| outflow(f).unwrap_or_else(|| extrapolate(mesh, p, &grad_p, f)))
    }

    /// The Green–Gauss gradient per cell of a cell pressure p.
    fn pressure_gradient(&self, p: &[f64]) -> Result<Vec<V3>> {
        green_gauss(self.mesh, &self.pressure_faces(p)?)
    }

    /// Advance one step of a mesh with no receiver port.
    pub fn step(&mut self) -> Result<()> {
        if self.zone.receiver.iter().any(|r| *r) {
            return Err(Error::Invalid("the mesh has a receiver port: step it with the imposed receiver states (step_with)".into()));
        }
        self.step_with(&|_| (f64::NAN, [f64::NAN; 3]))
    }

    /// Advance one step; `imposed(cell)` gives a receiver cell's (ρ, u) at the new time.
    pub fn step_with(&mut self, imposed: &dyn Fn(usize) -> (f64, [f64; 3])) -> Result<()> {
        if self.steps >= self.max_steps {
            return Err(Error::Limit(format!("the run reached its limit of {} steps", self.max_steps)));
        }
        let (mesh, bounds, fluid, zone) = (self.mesh, self.boundaries, self.fluid, &self.zone);
        let n = mesh.cells();
        let dt = self.dt;
        let c2 = fluid.sound_speed * fluid.sound_speed;
        let (t, t1) = (self.state.time, self.state.time + dt);
        let (rho, m, flux_n) = (&self.state.density, &self.state.momentum, &self.state.flux);
        let condition = |f: usize| bounds.at_face(mesh, f);
        let centre = |f: usize| mesh.faces().get(f).map_or([f64::NAN; 3], |x| x.centre);
        let given_velocity = |f: usize, at: f64| condition(f).and_then(|c| c.velocity(centre(f), at));

        // The receivers' imposed state at tⁿ⁺¹.
        let mut rho1 = rho.clone();
        let mut m_imposed = m.clone();
        for c in (0..n).filter(|c| zone.receiver[*c]) {
            let (r, u) = imposed(c);
            if !(r.is_finite() && r > 0.0 && u.iter().all(|v| v.is_finite())) {
                return Err(Error::Invalid(format!(
                    "the receiver cell {c} was given a density that is not positive or a velocity that is not finite"
                )));
            }
            rho1[c] = r;
            m_imposed[c] = scale(u, r);
        }

        // Fields and gradients at tⁿ.
        let Fields { u, p, face_p, stresses } = self.fields()?;
        let u_value = |f: usize| given_velocity(f, t).unwrap_or_else(|| owner_value(mesh, &u, f, [f64::NAN; 3]));
        let gg = green_gauss(mesh, &face_p)?;

        // Forces at tⁿ: the convective term C, and the rest (viscous and body force).
        let convected = flux::convection(mesh, flux_n, &u, &u_value)?;
        let viscous = flux::viscous(mesh, &stresses)?;
        let rest: Vec<V3> = (0..n).map(|c| add(viscous[c], scale(fluid.body_force, rho[c] * mesh.volumes()[c]))).collect();
        let history = self.history.as_ref();
        let rest_ab = ab2(&rest, history.map(|h| h.rest.as_slice()));
        let convection_ab = ab2(&convected, history.map(|h| h.convection.as_slice()));
        let force_ab: Vec<V3> = rest_ab.iter().zip(&convection_ab).map(|(r, c)| sub(*r, *c)).collect();
        let gg_half = ab2(&gg, history.map(|h| h.pressure_gradient.as_slice()));

        // What both passes share: the fluxes that do not depend on the predicted momentum.
        let imposed_flux = flux::face_normal(mesh, &m_imposed, &|f| owner_value(mesh, &m_imposed, f, [f64::NAN; 3]))?;
        let rho_ahead = |c: usize| history.map_or(rho[c], |h| 2.0 * rho[c] - h.density[c]);
        let prescribed_flux: Vec<f64> = mesh
            .faces()
            .iter()
            .enumerate()
            .map(|(f, face)| match zone.face_role[f] {
                FaceRole::Prescribed => rho_ahead(face.owner as usize) * dot(given_velocity(f, t1).unwrap_or([f64::NAN; 3]), face.area),
                _ => 0.0,
            })
            .collect();
        let ctx = StepContext { gg_half, p, rho1, m_imposed, imposed_flux, prescribed_flux };

        // Pass 1 from the receivers' known increment; its δp and midpoint gradient seed pass 2.
        let dp_receivers: Vec<f64> = (0..n).map(|c| if zone.receiver[c] { c2 * (ctx.rho1[c] - rho[c]) } else { 0.0 }).collect();
        let grad_receivers =
            if zone.receiver.iter().any(|r| *r) { self.pressure_gradient(&half_pressure(&ctx.p, &dp_receivers))? } else { gg.clone() };
        let pass1 = self.project(&force_ab, &ctx, &dp_receivers, &grad_receivers)?;
        check_finite(&pass1.rho, &pass1.momentum, t1)?;
        let u_p: Vec<V3> = (0..n).map(|c| scale(pass1.momentum[c], 1.0 / pass1.rho[c])).collect();
        let u_predicted = |f: usize| given_velocity(f, t1).unwrap_or_else(|| owner_value(mesh, &u_p, f, [f64::NAN; 3]));
        let convected_p = flux::convection(mesh, &pass1.flux, &u_p, &u_predicted)?;

        // Pass 2: the same state at tⁿ with the trapezoidal convection ½(Cⁿ + C*).
        let force_c: Vec<V3> = (0..n).map(|c| sub(rest_ab[c], scale(add(convected[c], convected_p[c]), 0.5))).collect();
        let pass2 = self.project(&force_c, &ctx, &pass1.dp, &pass1.grad)?;
        check_finite(&pass2.rho, &pass2.momentum, t1)?;

        let old_density = std::mem::replace(&mut self.state.density, pass2.rho);
        self.history = Some(History { convection: convected, rest, pressure_gradient: gg, density: old_density });
        self.state.time = t1;
        self.state.momentum = pass2.momentum;
        self.state.flux = pass2.flux;
        self.steps += 1;
        Ok(())
    }

    /// One projection of a pass. `dp_guess` is δp̃ (the receivers' known increment in pass 1, pass 1's δp in
    /// pass 2) and `grad_half` the Green–Gauss gradient of pⁿ + ½δp̃. Solves for the increment e on δp̃.
    fn project(&self, force: &[V3], ctx: &StepContext, dp_guess: &[f64], grad_half: &[V3]) -> Result<Projection> {
        let (mesh, fluid, zone, dt) = (self.mesh, self.fluid, &self.zone, self.dt);
        let n = mesh.cells();
        let c2 = fluid.sound_speed * fluid.sound_speed;
        let (rho, m, flux_n) = (&self.state.density, &self.state.momentum, &self.state.flux);

        // Each computed cell's momentum one step on before the pressure: (ρu)ⁿ + Δt × the non-pressure
        // acceleration (a receiver's from its imposed state), and the predicted momentum with ∇p̂ removed.
        let ahead: Vec<V3> = (0..n)
            .map(|c| {
                let accel = if zone.receiver[c] {
                    add(scale(sub(ctx.m_imposed[c], m[c]), 1.0 / dt), ctx.gg_half[c])
                } else {
                    scale(force[c], 1.0 / mesh.volumes()[c])
                };
                add(m[c], scale(accel, dt))
            })
            .collect();
        let m_hat: Vec<V3> = (0..n).map(|c| if zone.receiver[c] { ctx.m_imposed[c] } else { sub(ahead[c], scale(grad_half[c], dt)) }).collect();

        // Face fluxes F* = interp(m̂)·S − Δt D(p̂) on the projected faces.
        let p_half = half_pressure(&ctx.p, dp_guess);
        let outflow = |f: usize| self.boundaries.at_face(mesh, f).and_then(Condition::pressure).unwrap_or(f64::NAN);
        let filter = flux::filtered_difference_flux(mesh, &self.difference_fit, &p_half, &outflow, FILTER_ORDER)?;
        let m_hat_flux = flux::face_normal(mesh, &m_hat, &|f| owner_value(mesh, &m_hat, f, [f64::NAN; 3]))?;
        let flux_star: Vec<f64> = zone
            .face_role
            .iter()
            .enumerate()
            .map(|(f, role)| match role {
                FaceRole::Projected => m_hat_flux[f] - dt * filter[f],
                FaceRole::Prescribed => ctx.prescribed_flux[f],
                FaceRole::Imposed => ctx.imposed_flux[f],
            })
            .collect();

        // Helmholtz solve for the increment e at the computed cells: the mass term of δp̃ moves to the right side.
        let sum: Vec<f64> = flux_star.iter().zip(flux_n).map(|(a, b)| a + b).collect();
        let net = flux::net_outflow(mesh, &sum)?;
        let shifted: Vec<f64> = (0..n).map(|c| net[c] + 2.0 * mesh.volumes()[c] * dp_guess[c] / (c2 * dt)).collect();
        let mut e = vec![0.0; n];
        zone.solve(&shifted, dt, &mut e)?;

        // Corrections: Fⁿ⁺¹ = F* − (Δt/2) a (e_N − e_P) on the projected faces; δp = δp̃ + e.
        let mut flux1 = flux_star;
        for (f, face) in mesh.faces().iter().enumerate() {
            if zone.face_role[f] == FaceRole::Projected {
                let other = face.neighbour().map_or(0.0, |c| e[c]);
                flux1[f] -= 0.5 * dt * face.coeff * (other - e[face.owner as usize]);
            }
        }
        let dp: Vec<f64> = dp_guess.iter().zip(&e).map(|(a, b)| a + b).collect();
        let grad = self.pressure_gradient(&half_pressure(&ctx.p, &dp))?;
        let mut rho1 = ctx.rho1.clone();
        let mut m1 = vec![[0.0; 3]; n];
        for c in 0..n {
            if zone.receiver[c] {
                m1[c] = ctx.m_imposed[c];
            } else {
                rho1[c] = rho[c] + dp[c] / c2;
                m1[c] = sub(ahead[c], scale(grad[c], dt));
            }
        }
        Ok(Projection { rho: rho1, momentum: m1, flux: flux1, dp, grad })
    }
}

/// The Green–Gauss gradient per cell: the face pressures' integral over the cell, divided by its volume.
fn green_gauss(mesh: &Mesh, face_p: &[f64]) -> Result<Vec<V3>> {
    Ok(flux::pressure_integral(mesh, face_p)?.into_iter().zip(mesh.volumes()).map(|(s, v)| scale(s, 1.0 / v)).collect())
}

/// p + ½δp per cell: the pressure at the midpoint of a pass.
fn half_pressure(p: &[f64], dp: &[f64]) -> Vec<f64> {
    p.iter().zip(dp).map(|(p, d)| p + 0.5 * d).collect()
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

        // Rows of the computed cells, in cell order.
        let cells: Vec<usize> = (0..mesh.cells()).filter(|c| computed(*c)).collect();
        let mut row = vec![None; mesh.cells()];
        for (r, c) in cells.iter().enumerate() {
            row[*c] = Some(r);
        }
        let mass = 4.0 / (sound_speed * sound_speed * dt * dt);
        let mut entries: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); cells.len()];
        for (r, &c) in cells.iter().enumerate() {
            let mut diagonal = mass * mesh.volumes().get(c).copied().ok_or_else(|| internal("volume"))?;
            for &f in mesh.faces_of(c) {
                let face = mesh.faces().get(f as usize).ok_or_else(|| internal("face"))?;
                match face.other(c) {
                    Some(o) if o == c => {}
                    Some(o) => {
                        diagonal += face.coeff;
                        // A receiver neighbour holds the increment at zero: it adds to the diagonal only.
                        if let Some(ro) = row.get(o).copied().ok_or_else(|| internal("neighbour"))? {
                            *entries[r].entry(ro).or_insert(0.0) -= face.coeff;
                        }
                    }
                    // δp = 0 on a pressure outflow's faces.
                    None if boundaries.at_face(mesh, f as usize).and_then(Condition::pressure).is_some() => diagonal += face.coeff,
                    None => {}
                }
            }
            *entries[r].entry(r).or_insert(0.0) += diagonal;
        }

        let points: Vec<V3> = cells.iter().map(|c| mesh.centres()[*c]).collect();
        let adjacency: Vec<Vec<usize>> = entries.iter().map(|e| e.keys().copied().collect()).collect();
        let order = fill_reducing_order(&points, &adjacency);
        let mut position = vec![0usize; cells.len()];
        for (k, r) in order.iter().enumerate() {
            position[*r] = k;
        }
        let (mut ptr, mut idx, mut val) = (vec![0usize], Vec::new(), Vec::new());
        for r in &order {
            let mut cols: Vec<(usize, f64)> = entries[*r].iter().map(|(c, v)| (position[*c], *v)).collect();
            cols.sort_by_key(|e| e.0);
            idx.extend(cols.iter().map(|e| e.0));
            val.extend(cols.iter().map(|e| e.1));
            ptr.push(idx.len());
        }
        let a = Csr { n: cells.len(), ptr, idx, val };
        let factor = Factor::new(&UpperColumns::from_symmetric(&a), limits.max_factor_entries).map_err(factor_error)?;
        let column = order.iter().map(|r| cells[*r]).collect();
        Ok(Zone { receiver, face_role, column, factor })
    }

    /// Solves the Helmholtz equation of the increment with right-hand side −(2/Δt) net per computed
    /// cell (receivers hold a zero increment), writing it into the computed cells of `dp`.
    fn solve(&self, net: &[f64], dt: f64, dp: &mut [f64]) -> Result<()> {
        let mut x: Vec<f64> = self.column.iter().map(|c| -2.0 / dt * net[*c]).collect();
        self.factor.solve(&mut x)?;
        for (c, v) in self.column.iter().zip(x) {
            dp[*c] = v;
        }
        Ok(())
    }
}
