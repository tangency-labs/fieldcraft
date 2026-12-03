//! The time step: a single-stage, second-order fractional step for the isothermal weakly
//! compressible Navier–Stokes equations with p = c_s²(ρ − ρ_ref).
//!
//! One step from tⁿ to tⁿ⁺¹ (J. Kim, P. Moin, J. Comput. Phys. 59:308–323, 1985; the incremental
//! pressure of J. van Kan, SIAM J. Sci. Stat. Comput. 7:870–891, 1986):
//! 1. **Predictor.** (ρu)* = (ρu)ⁿ + Δt (R_AB/V − ∇pⁿ): R the convective, viscous and body forces
//!    by Adams–Bashforth 2 (Euler on the first step); ∇pⁿ the Green–Gauss gradient of the face
//!    pressures ([`flux::face_pressure`]), which conserves momentum.
//! 2. **Face fluxes** from the predicted momentum with its pressure gradient replaced by the compact
//!    face gradient, F* = interp((ρu)ⁿ + Δt R_AB/V)·S − Δt (∇pⁿ)_f·S: no checkerboard (Rhie & Chow
//!    1983; Zang, Street & Koseff 1994; Mahesh, Constantinescu & Moin 2004). Rebuilt every step, they
//!    stay within Δt·O(h²) of the interpolated cell momentum (Δt·O(h⁴) on uniform grids), so the
//!    kinetic-energy error is first order in Δt (Felten & Lund 2006) and a steady state moves by that
//!    much with the step; carried from step to step (Choi 1999) the gap would grow with time.
//! 3. **Helmholtz equation** of the pressure increment δp, from the Crank–Nicolson mass balance
//!    V(ρⁿ⁺¹ − ρⁿ)/Δt + ½Σ(Fⁿ⁺¹ + Fⁿ) = 0 and Fⁿ⁺¹ = F* − (Δt/2) a_f (δp_N − δp_P):
//!    (4V/(c_s²Δt²)) δp_P + Σ a_f (δp_P − δp_N) = −(2/Δt) Σ (F* + Fⁿ). Symmetric positive definite
//!    and constant on a fixed mesh at a fixed Δt: factored once ([`fieldcraft_solver::cholesky`]).
//! 4. **Correction.** ρⁿ⁺¹ = ρⁿ + δp/c_s², (ρu)ⁿ⁺¹ = (ρu)* − (Δt/2) ∇δp, Fⁿ⁺¹ as above, so the
//!    pressure acts at ½(pⁿ + pⁿ⁺¹) in cells and faces alike. The face correction takes δp's compact
//!    part only, the part the Helmholtz matrix holds; its non-orthogonal remainder enters the next
//!    step's pressure flux, which is rebuilt from the full pⁿ⁺¹.
//!
//! The viscous term is explicit: Δt is refused above [`Solver::viscous_time_step`] (Adams–Bashforth
//! 2 on the negative real axis, against the operator's largest eigenvalue).
//!
//! Receiver cells (the two layers of a port, [`receivers`]) are not computed: their (ρ, u) at
//! tⁿ⁺¹ come from the caller, and their δp enters the Helmholtz equation as known. A face between
//! a computed cell and a receiver takes the receiver's acceleration from its imposed momentum and
//! its extrapolated pressure gradient.

use std::collections::BTreeMap;

use fieldcraft_solver::cholesky::{Factor, FactorError, UpperColumns};
use fieldcraft_solver::ordering::fill_reducing_order;
use fieldcraft_solver::sparse::Csr;

use crate::boundary::{Boundaries, Condition, receivers};
use crate::flux;
use crate::force::{WallForce, wall_force};
use crate::gradient::LeastSquares;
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
    /// R at tⁿ⁻¹ per cell.
    force: Vec<V3>,
    /// Green–Gauss pressure gradient at tⁿ⁻¹ per cell.
    pressure_gradient: Vec<V3>,
    /// ρ at tⁿ⁻¹ per cell.
    density: Vec<f64>,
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
    /// (column, coefficient, receiver): a computed cell's coupling to a receiver neighbour.
    couplings: Vec<(usize, f64, usize)>,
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
    grad_p: Vec<V3>,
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
    /// The largest time step the explicit viscous term allows on `mesh`: 1/max_c λ_c with
    /// λ_c = 2 (4ν/3 + ν_b) Σ_f a_f / V_c, summed over the cell's stress-carrying faces (not
    /// self-periodic, and either between cells or carrying a velocity); infinite without viscosity.
    /// The symbol of the viscous operator on a uniform grid has its largest eigenvalue at most λ_c
    /// (κ² ≤ Σ_j 4/h_j² = 2 Σ_f a_f / V), and Adams–Bashforth 2 is stable on the negative real axis
    /// for Δt λ ≤ 1.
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
        Ok(if largest > 0.0 { 1.0 / largest } else { f64::INFINITY })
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
        let dt_max = Solver::viscous_time_step(mesh, boundaries, &fluid)?;
        if dt > dt_max {
            return Err(Error::Invalid(format!("the time step {dt} is past the viscous stability limit {dt_max} (explicit viscous term)")));
        }
        let zone = Zone::new(mesh, boundaries, fluid.sound_speed, dt, limits)?;
        let density_lsq = LeastSquares::new(mesh, &boundaries.density_given())?;
        let velocity_lsq = LeastSquares::new(mesh, &boundaries.velocity_given())?;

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
        let outflow = |f: usize| condition(f).and_then(Condition::pressure);
        let given_velocity = |f: usize| condition(f).and_then(|c| c.velocity(mesh.faces().get(f).map_or([f64::NAN; 3], |x| x.centre), t));
        let u: Vec<V3> = (0..mesh.cells()).map(|c| self.state.velocity(c)).collect();
        let p: Vec<[f64; 1]> = self.state.density.iter().map(|r| [fluid.pressure(*r)]).collect();
        let grad_p: Vec<V3> = self
            .density_lsq
            .gradient(mesh, &p, &|f| [outflow(f).unwrap_or_else(|| owner_value(mesh, &p, f, [f64::NAN])[0])])?
            .into_iter()
            .map(|g| g[0])
            .collect();
        let p: Vec<f64> = p.into_iter().map(|v| v[0]).collect();
        let grad_u = self.velocity_lsq.gradient(mesh, &u, &|f| given_velocity(f).unwrap_or_else(|| owner_value(mesh, &u, f, [f64::NAN; 3])))?;
        let face_p = flux::face_pressure(mesh, &p, &grad_p, &|f| outflow(f).unwrap_or_else(|| extrapolate(mesh, &p, &grad_p, f)))?;
        let (mu, mu_bulk) = (fluid.density * fluid.viscosity, fluid.density * fluid.bulk_viscosity);
        let stresses = flux::face_stresses(mesh, mu, mu_bulk, &u, &grad_u, &given_velocity)?;
        Ok(Fields { u, p, grad_p, face_p, stresses })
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
        let outflow = |f: usize| condition(f).and_then(Condition::pressure);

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
        let Fields { u, p, grad_p, face_p, stresses } = self.fields()?;
        let u_value = |f: usize| given_velocity(f, t).unwrap_or_else(|| owner_value(mesh, &u, f, [f64::NAN; 3]));
        let gg: Vec<V3> = flux::pressure_integral(mesh, &face_p)?.into_iter().zip(mesh.volumes()).map(|(s, v)| scale(s, 1.0 / v)).collect();

        // Forces R at tⁿ: −convection + viscous + body force.
        let convected = flux::convection(mesh, flux_n, &u, &u_value)?;
        let viscous = flux::viscous(mesh, &stresses)?;
        let force: Vec<V3> = (0..n).map(|c| add(sub(viscous[c], convected[c]), scale(fluid.body_force, rho[c] * mesh.volumes()[c]))).collect();
        let force_ab = ab2(&force, self.history.as_ref().map(|h| h.force.as_slice()));
        let gg_half = ab2(&gg, self.history.as_ref().map(|h| h.pressure_gradient.as_slice()));

        // Predictor, and each cell's momentum one step on before the pressure: (ρu)ⁿ + Δt × the
        // non-pressure acceleration (a receiver's from its imposed state).
        let mut m_star = m.clone();
        let mut ahead = vec![[0.0; 3]; n];
        for c in 0..n {
            let accel = if zone.receiver[c] {
                add(scale(sub(m_imposed[c], m[c]), 1.0 / dt), gg_half[c])
            } else {
                scale(force_ab[c], 1.0 / mesh.volumes()[c])
            };
            ahead[c] = add(m[c], scale(accel, dt));
            if !zone.receiver[c] {
                m_star[c] = sub(ahead[c], scale(gg[c], dt));
            }
        }

        // Face fluxes F*.
        let compact = flux::compact_gradient_flux(mesh, &p, &grad_p, &outflow)?;
        let ahead_flux = flux::face_normal(mesh, &ahead, &|f| owner_value(mesh, &ahead, f, [f64::NAN; 3]))?;
        let imposed_flux = flux::face_normal(mesh, &m_imposed, &|f| owner_value(mesh, &m_imposed, f, [f64::NAN; 3]))?;
        let rho_ahead = |c: usize| self.history.as_ref().map_or(rho[c], |h| 2.0 * rho[c] - h.density[c]);
        let mut flux_star = vec![0.0; mesh.faces().len()];
        for (f, face) in mesh.faces().iter().enumerate() {
            flux_star[f] = match zone.face_role[f] {
                FaceRole::Projected => ahead_flux[f] - dt * compact[f],
                FaceRole::Prescribed => rho_ahead(face.owner as usize) * dot(given_velocity(f, t1).unwrap_or([f64::NAN; 3]), face.area),
                FaceRole::Imposed => imposed_flux[f],
            };
        }

        // Helmholtz solve for δp at the computed cells; the receivers' δp is known.
        let mut dp: Vec<f64> = (0..n).map(|c| if zone.receiver[c] { c2 * (rho1[c] - rho[c]) } else { 0.0 }).collect();
        let sum: Vec<f64> = flux_star.iter().zip(flux_n).map(|(a, b)| a + b).collect();
        let net = flux::net_outflow(mesh, &sum)?;
        zone.solve(&net, dt, &mut dp)?;

        // Corrections.
        let mut flux1 = flux_star;
        for (f, face) in mesh.faces().iter().enumerate() {
            if zone.face_role[f] == FaceRole::Projected {
                let other = face.neighbour().map_or(0.0, |c| dp[c]);
                flux1[f] -= 0.5 * dt * face.coeff * (other - dp[face.owner as usize]);
            }
        }
        let extrapolated = |q: &[f64], g: &[V3], f: usize| extrapolate(mesh, q, g, f);
        let dp_cells: Vec<[f64; 1]> = dp.iter().map(|v| [*v]).collect();
        let dp_given = |f: usize| if outflow(f).is_some() { 0.0 } else { owner_value(mesh, &dp, f, f64::NAN) };
        let grad_dp: Vec<V3> = self.density_lsq.gradient(mesh, &dp_cells, &|f| [dp_given(f)])?.into_iter().map(|g| g[0]).collect();
        let face_dp = flux::face_pressure(mesh, &dp, &grad_dp, &|f| if outflow(f).is_some() { 0.0 } else { extrapolated(&dp, &grad_dp, f) })?;
        let gg_dp = flux::pressure_integral(mesh, &face_dp)?;
        let mut m1 = m_star;
        for c in 0..n {
            if zone.receiver[c] {
                m1[c] = m_imposed[c];
            } else {
                rho1[c] = rho[c] + dp[c] / c2;
                m1[c] = sub(m1[c], scale(gg_dp[c], 0.5 * dt / mesh.volumes()[c]));
            }
        }
        if rho1.iter().any(|r| !(r.is_finite() && *r > 0.0)) || m1.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Invalid(format!(
                "the solution stopped being finite with a positive density at t = {t1} (the time step is past the stability limit of the viscous or convective terms)"
            )));
        }

        let old_density = std::mem::replace(&mut self.state.density, rho1);
        self.history = Some(History { force, pressure_gradient: gg, density: old_density });
        self.state.time = t1;
        self.state.momentum = m1;
        self.state.flux = flux1;
        self.steps += 1;
        Ok(())
    }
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
        let mut receiver_terms = Vec::new();
        for (r, &c) in cells.iter().enumerate() {
            let mut diagonal = mass * mesh.volumes().get(c).copied().ok_or_else(|| internal("volume"))?;
            for &f in mesh.faces_of(c) {
                let face = mesh.faces().get(f as usize).ok_or_else(|| internal("face"))?;
                match face.other(c) {
                    Some(o) if o == c => {}
                    Some(o) => {
                        diagonal += face.coeff;
                        match row.get(o).copied().ok_or_else(|| internal("neighbour"))? {
                            Some(ro) => *entries[r].entry(ro).or_insert(0.0) -= face.coeff,
                            None => receiver_terms.push((r, face.coeff, o)),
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
        let couplings = receiver_terms.into_iter().map(|(r, coeff, o)| (position[r], coeff, o)).collect();
        Ok(Zone { receiver, face_role, column, couplings, factor })
    }

    /// Solves the Helmholtz equation with right-hand side −(2/Δt) net per computed cell plus the
    /// known receiver increments, writing δp into the computed cells of `dp`.
    fn solve(&self, net: &[f64], dt: f64, dp: &mut [f64]) -> Result<()> {
        let mut x: Vec<f64> = self.column.iter().map(|c| -2.0 / dt * net[*c]).collect();
        for &(k, coeff, o) in &self.couplings {
            x[k] += coeff * dp[o];
        }
        self.factor.solve(&mut x)?;
        for (c, v) in self.column.iter().zip(x) {
            dp[*c] = v;
        }
        Ok(())
    }
}
