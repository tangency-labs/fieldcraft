//! Linear transient dynamics of an implicit dynamic step: Newmark's average acceleration method,
//! the HHT-α method and the generalised-α method.
//!
//! The equations of motion of the discretised structure, M ü + C u̇ + K u = F, with K the
//! stiffness, M the mass (consistent or lumped) and C = αM + βK + C_d (the step's Rayleigh damping
//! and the model's dashpots), are integrated from the undeformed model (u₀ = 0, v₀ the step's
//! initial velocities) in n constant increments h by the HHT-α method (H. M. Hilber,
//! T. J. R. Hughes, R. L. Taylor, *Improved numerical dissipation for time integration algorithms
//! in structural dynamics*, Earthquake Eng. Struct. Dyn. 5:283–292, 1977; T. J. R. Hughes, *The
//! Finite Element Method*, Dover 2000, §9.3):
//!
//! ```text
//! M aₙ₊₁ + (1 + α)(C vₙ₊₁ + K uₙ₊₁) − α (C vₙ + K uₙ) = F
//! uₙ₊₁ = ũ + β h² aₙ₊₁,   ũ = uₙ + h vₙ + (½ − β) h² aₙ
//! vₙ₊₁ = ṽ + γ h aₙ₊₁,    ṽ = vₙ + (1 − γ) h aₙ
//! ```
//!
//! with α ∈ [−1/3, 0], β = (1 − α)²/4 and γ = ½ − α: unconditionally stable and second-order
//! accurate; the modes the increment resolves are barely damped and those it does not (ωh ≫ 1)
//! are damped, down to the spectral radius (1 + α)/(1 − α) at ωh → ∞. α = 0 is Newmark's average
//! acceleration method (N. M. Newmark, *A method of computation for structural dynamics*, J. Eng.
//! Mech. Div. ASCE 85(EM3):67–94, 1959; β = ¼, γ = ½), which conserves the energy of an undamped
//! system exactly and lengthens a mode's period by T̄/T = (ωh/2)/atan(ωh/2) ≈ 1 + (ωh)²/12
//! (Hughes 2000, §9.3.2).
//!
//! A step with `rho_infinity` ρ∞ is integrated by the generalised-α method instead (J. Chung,
//! G. M. Hulbert, *A time integration algorithm for structural dynamics with improved numerical
//! dissipation: the generalized-α method*, J. Appl. Mech. 60:371–375, 1993), which weights the
//! inertia too. In Chung & Hulbert's notation, of which HHT-α is α_m = 0, α_f = −α:
//!
//! ```text
//! M aₙ₊₁₋α_m + C vₙ₊₁₋α_f + K uₙ₊₁₋α_f = F,   xₙ₊₁₋α = (1 − α) xₙ₊₁ + α xₙ
//! α_m = (2ρ∞ − 1)/(ρ∞ + 1),   α_f = ρ∞/(ρ∞ + 1),   γ = ½ − α_m + α_f,   β = ¼ (1 − α_m + α_f)²
//! ```
//!
//! with the same Newmark correctors: second-order accurate (γ = ½ − α_m + α_f), unconditionally
//! stable (α_m ≤ α_f ≤ ½, β ≥ ¼ + ½(α_f − α_m)), all three roots of the amplification matrix
//! equal to −ρ∞ at ωh → ∞, and, for that high-frequency dissipation, the least dissipation of the
//! modes the increment resolves (Chung & Hulbert 1993). ρ∞ = 1 (α_m = α_f = ½, β = ¼, γ = ½)
//! gives the average acceleration method's response (under loads that follow an amplitude, while
//! each amplitude is linear over every increment: see the energy account); ρ∞ = 0 damps the
//! unresolved modes the most, their spectral radius tending to 0 as ωh → ∞ (an asymptotic limit:
//! the motion of such a mode is not gone after one increment) ([`ImplicitDynamic::integrator`]).
//!
//! Each increment solves for the acceleration:
//!
//! ```text
//! A aₙ₊₁ = F − α_m M aₙ − K((1 − α_f) ũ + α_f uₙ) − C((1 − α_f) ṽ + α_f vₙ)
//! A = (1 − α_m) M + (1 − α_f) γ h C + (1 − α_f) β h² K
//! ```
//!
//! (under HHT-α, A = M + (1 + α) γ h C + (1 + α) β h² K). A is β h² times the effective stiffness
//! of the displacement form, symmetric and positive definite when M is (1 − α_m ≥ ½,
//! 1 − α_f ≥ ½). It is factored once, by the
//! sparse Cholesky factorization ([`crate::cholesky`]), so each increment is a forward and back
//! substitution and a product with K and with C.
//!
//! The loads are the step's: F(t) = F_c + Σₖ aₖ(t) Fₖ, with F_c the loads that follow no
//! amplitude, constant from t = 0⁺ (a step load), and Fₖ those that follow amplitude aₖ
//! ([`fieldcraft_model::amplitudes`]), each assembled once and scaled at every increment. The
//! increment's equation takes the load at the time it balances the elastic and damping forces,
//! F(tₙ₊₁ − α_f h): F(tₙ₊₁ + α h) under HHT-α (Hilber, Hughes & Taylor 1977) and
//! F(tₙ₊₁₋α_f) under generalised-α (Chung & Hulbert 1993), F(tₙ₊₁) under Newmark's
//! method; a step's response to a ramp, a pulse or a harmonic force thereby keeps the scheme's
//! second order (A. K. Chopra, *Dynamics of Structures*, 5th ed., Pearson 2017, §5.4 and ch. 3–4
//! for the closed forms the tests compare to). The motion starts from the acceleration of
//! M a₀ = F(0) − C v₀ − K u₀ (one more factorization, of M, always: it refuses a free equation
//! without mass even when the right-hand side is zero, and only the substitution is skipped then),
//! so a load's jump at t = 0 is taken exactly and the scheme keeps its second order.
//!
//! The boundary conditions hold their degrees of freedom at zero and are eliminated with the
//! couplings and ties as in the static and frequency solves ([`crate::constraints`]); a
//! prescribed motion (one that follows an amplitude is refused by the model check), contact,
//! temperature loads and plastic, damaged or hyperelastic materials are refused.
//!
//! The energy account of each history sample: kinetic ½ vᵀMv, internal ½ uᵀKu, the work of the
//! loads, the damping's dissipation Σ h v̄ᵀC v̄ (v̄ the mean velocity of each increment), and
//! the balance kinetic + internal + damping − external − the initial kinetic energy. The work of
//! the constant loads is F_cᵀu; that of the loads following an amplitude is summed over the
//! increments by the trapezoidal rule, Σ ½(aₖ(tₙ) + aₖ(tₙ₊₁)) Fₖᵀ(uₙ₊₁ − uₙ), the work the
//! average acceleration method's equations at tₙ and tₙ₊₁ balance. With α = 0 the scheme
//! satisfies this account exactly (the trapezoidal rule's energy identity), so the balance is
//! round-off; with α < 0, or generalised-α with ρ∞ < 1, it is the error of the discrete
//! physical-energy account, which takes in the method's own dissipation but has no guaranteed
//! sign (a loaded oscillator's first increment at ρ∞ = 0 can gain energy in it). The equation of
//! motion takes an amplitude at tₙ₊₁ − α_f h, where the scheme balances it, and the account at the
//! increment's ends: where an amplitude is not linear over an increment the two differ, so with
//! α_f ≠ 0 (HHT-α below 0, generalised-α) the balance also takes in that quadrature difference,
//! and generalised-α at ρ∞ = 1 gives the average acceleration method's response (and a round-off
//! balance) only while every amplitude is linear over each increment.
//!
//! The constraint force of a history sample is the sum of the reactions the scheme's own
//! equilibrium carries, over every degree of freedom of the layout (the mesh nodes and the
//! reference points, whose rows the matrices may not have): at tₙ₊₁ the out-of-balance forces
//!
//! ```text
//! g = M aₙ₊₁ + (1 + α)(C vₙ₊₁ + K uₙ₊₁) − α (C vₙ + K uₙ) − F
//! ```
//!
//! (the equation of motion above, F the step load at tₙ₊₁ − α_f h; under generalised-α
//! g = M aₙ₊₁₋α_m + C vₙ₊₁₋α_f + K uₙ₊₁₋α_f − F, the inertia weighted too) are carried to the held
//! degrees of freedom ([`Reduction::reactions_of`]); they vanish on the free equations, so an
//! inclined symmetry plane takes only a force along its normal, its row's multiplier seen through
//! the couplings and ties (the force a coupling carries to a reference point that nothing holds is
//! not the plane's). The sample is reported at tₙ₊₁:
//! the inertia is that of tₙ₊₁, the load and the elastic and damping forces their α-weighted
//! mean over the increment, i.e. at tₙ₊₁ + α h, where HHT-α balances them (generalised-α weights
//! the inertia to tₙ₊₁ − α_m h, and the others to tₙ₊₁ − α_f h). With α = 0 every term
//! is at tₙ₊₁ and g = M a + C v + K u − F. The first sample (t = 0) is the starting equilibrium
//! M a₀ + C v₀ + K u₀ = F.
//!
//! The frames keep the mean stress and strain of the solid, 2D and truss elements; shells and
//! beams (whose stresses are surface stresses and section forces, not one tensor per element)
//! keep none, with a warning when the step's output asks for stress or strain.
//!
//! Every matrix product sums each row in a fixed order, the factor's operations run in a fixed
//! order and the element stresses are one element per task, so the result is the same bit for bit
//! on any number of threads.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::{DofKind, PointStress};
use fieldcraft_model::steps::{Damping, ImplicitDynamic, Integrator};
use fieldcraft_model::{Amplitude, Load, Model, OutputVariable, Procedure, Resolved, Step};
use fieldcraft_parallel as parallel;

use crate::analysis::{Assembled, GRAIN, MassKind, Setup, Stats, assemble, budget, factor_error, factor_raw, pattern, reduction, split};
use crate::cholesky::FactorError;
use crate::constraints::Reduction;
use crate::sparse::Csr;
use crate::system::{Mesh, loads, refuse_contact};
use crate::{Error, Limits, Result};

/// The most values an implicit dynamic step keeps over its frames and history samples (8 bytes
/// each) unless the caller lowers it.
pub const MAX_OUTPUT_VALUES: usize = 50_000_000;

/// The numbers a history sample keeps besides its nodes': the time, five energies, the momentum
/// and the constraint force.
const SAMPLE_VALUES: usize = 12;

/// Options of an implicit dynamic analysis.
#[derive(Debug, Clone, Copy)]
pub struct ImplicitDynamicOptions {
    /// The mass matrix, consistent (the default) or lumped.
    pub mass: MassKind,
    /// The most values the frames and history samples keep together.
    pub max_output_values: usize,
}

impl Default for ImplicitDynamicOptions {
    fn default() -> ImplicitDynamicOptions {
        ImplicitDynamicOptions { mass: MassKind::Consistent, max_output_values: MAX_OUTPUT_VALUES }
    }
}

/// The energy account at one time (see the module documentation).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct DynamicEnergy {
    /// ½ vᵀ M v.
    pub kinetic: f64,
    /// ½ uᵀ K u: the strain energy, and that of the springs.
    pub internal: f64,
    /// The energy the damping (Rayleigh and dashpots) has dissipated.
    pub damping: f64,
    /// The work of the loads, Fᵀ u.
    pub external: f64,
    /// kinetic + internal + damping − external − the initial kinetic energy.
    pub balance: f64,
}

/// The fields at one time, per node in [`DynamicResult::nodes`] order and per element in
/// [`DynamicResult::elements`] order. Stress and strain are empty unless the step's output asks
/// for them.
#[derive(Debug, Clone, PartialEq)]
pub struct DynamicFrame {
    pub time: f64,
    pub displacement: Vec<[f64; 3]>,
    pub velocity: Vec<[f64; 3]>,
    /// Per element, the mean of its integration points' stress (xx, yy, zz, xy, xz, yz).
    pub stress: Vec<[f64; 6]>,
    /// Per element, the mean of its integration points' strain (engineering shear strains).
    pub strain: Vec<[f64; 6]>,
}

/// Quantities sampled through the run.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DynamicHistory {
    pub time: Vec<f64>,
    pub energies: Vec<DynamicEnergy>,
    /// Total momentum M v along X, Y, Z.
    pub momentum: Vec<[f64; 3]>,
    /// Sum of the forces the boundary conditions exert on the model (inertia, damping and
    /// elastic forces at the held degrees of freedom less their loads, reference points
    /// included), from the scheme's equilibrium: at the sample's time, the elastic and damping
    /// forces (and, under generalised-α, the inertia) weighted as the scheme balances them (see
    /// the module documentation).
    pub constraint_force: Vec<[f64; 3]>,
    /// The step's history nodes, and per sample their displacement and velocity.
    pub nodes: Vec<u32>,
    pub displacement: Vec<Vec<[f64; 3]>>,
    pub velocity: Vec<Vec<[f64; 3]>>,
}

/// The result of an implicit dynamic step.
#[derive(Debug, Clone, PartialEq)]
pub struct DynamicResult {
    pub step: String,
    /// Node labels with degrees of freedom, sorted.
    pub nodes: Vec<u32>,
    /// The labels of the solid, 2D and truss elements whose stresses the frames keep, sorted
    /// (empty when the step's output asks for neither stress nor strain). Shells and beams are
    /// never among them: the solve warns that their stresses are not kept.
    pub elements: Vec<u32>,
    pub frames: Vec<DynamicFrame>,
    pub history: DynamicHistory,
    /// The increment taken.
    pub increment: f64,
    pub increments: u64,
    /// The time reached: the step's end time.
    pub time: f64,
    pub hht_alpha: f64,
    /// The generalised-α spectral radius at ωh → ∞, when the step was integrated by that method.
    pub rho_infinity: Option<f64>,
    /// Mass of the model (translations).
    pub total_mass: f64,
    /// The energy account at the end.
    pub energy: DynamicEnergy,
    pub initial_kinetic: f64,
    pub stats: Stats,
    pub warnings: Vec<String>,
}

/// An element whose stress a frame keeps: a solid or 2D element, or a truss (index into the
/// mesh's lists).
#[derive(Debug, Clone, Copy)]
enum Stressed {
    Solid(usize),
    Truss(usize),
}

/// Solve an implicit dynamic step (the step named `step`, or the model's only one).
pub fn solve_implicit_dynamic(model: &Model, step: Option<&str>, options: &ImplicitDynamicOptions, limits: &Limits) -> Result<DynamicResult> {
    // A job cancelled before it starts stops here, before any setup work.
    fieldcraft_model::progress::check()?;
    let resolved: Resolved = model.resolve()?;
    let step = model.select_step(step, |p| matches!(p, Procedure::ImplicitDynamic(_)), "implicit dynamic")?;
    let Procedure::ImplicitDynamic(settings) = &step.procedure else {
        return Err(Error::Internal("implicit dynamic step".into()));
    };
    settings.damping.validate_viscous()?;
    refuse_contact(model, "implicit dynamic")?;
    if let Some(name) = step.loads.iter().find(|n| model.load(n).is_some_and(Load::is_temperature)) {
        return Err(Error::NotSupported(format!(
            "temperature load `{name}` in an implicit dynamic step: thermal strain in transient dynamics is not supported yet"
        )));
    }
    refuse_inelastic(model)?;
    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    let mut warnings: Vec<String> = resolved.warnings.iter().map(ToString::to_string).chain(mesh.warnings.iter().cloned()).collect();
    warnings.extend(fieldcraft_model::initial::left_out(model, step));

    let n = settings.increments();
    let h = settings.time_increment();
    let (out_every, history_every) = (settings.output_stride(), settings.history_stride());
    let history_slots: Vec<usize> = match &settings.history_nodes {
        Some(set) => resolved
            .sets
            .get(set)
            .ok_or_else(|| Error::Invalid(format!("set `{set}` does not exist")))?
            .nodes
            .iter()
            .filter_map(|l| mesh.node(*l))
            .collect(),
        None => Vec::new(),
    };
    let (want_stress, want_strain) = (step.output.contains(&OutputVariable::Stress), step.output.contains(&OutputVariable::Strain));
    let stressed = if want_stress || want_strain { stressed_elements(&mesh) } else { Vec::new() };
    if (want_stress || want_strain) && !mesh.structural.is_empty() {
        warnings.push(format!(
            "the frames keep no stress or strain for the {} shell and beam elements: an implicit dynamic step recovers them for solid, 2D and truss elements only (a static step reports the shells' stresses and the beams' section forces)",
            mesh.structural.len()
        ));
    }

    // The result's size, refused before anything is solved.
    let samples = |every: u64| u128::from(n / every) + 1 + u128::from(n % every != 0);
    let per_frame = mesh.labels.len() * 6 + stressed.len() * 6 * (usize::from(want_stress) + usize::from(want_strain));
    let per_sample = SAMPLE_VALUES + history_slots.len() * 6;
    let values = samples(out_every) * per_frame as u128 + samples(history_every) * per_sample as u128;
    if values > options.max_output_values as u128 {
        return Err(Error::Limit(format!(
            "the step's frames and history samples keep {values} values; the limit is {} (lengthen output_interval or history_interval, request less output, or raise max_output_values)",
            options.max_output_values
        )));
    }

    let graph = pattern(&mesh);
    let setup = Setup { model, resolved: &resolved, mesh: &mesh, step, sector: None };
    let red = reduction(&setup, true, &graph, budget(limits, &mesh, &graph, 3), &mut warnings)?;
    let prescribed = red.largest_prescribed();
    if prescribed != 0.0 {
        return Err(Error::NotSupported(format!(
            "a prescribed motion (up to {prescribed:e}) in an implicit dynamic step: base excitation is not supported yet; the boundary conditions of an implicit dynamic step hold at zero"
        )));
    }
    let neq = red.neq();
    if neq == 0 {
        return Err(Error::Invalid("every degree of freedom is held; nothing moves".into()));
    }
    // The loads that follow an amplitude, by amplitude name (a fixed order); `f` is the others.
    let mut followed: BTreeMap<&str, BTreeSet<String>> = BTreeMap::new();
    for name in &step.loads {
        if let Some(amplitude) = model.load_amplitude(name) {
            followed.entry(amplitude).or_default().insert(name.clone());
        }
    }
    // Each amplitude keeps its loads over every degree of freedom and on the free equations for
    // the whole solve: counted against `max_factor_entries`, the values (8 bytes each) the solve
    // may hold, as the Lanczos basis is.
    let kept = (followed.len() as u128).saturating_mul((mesh.dofs() as u128).saturating_add(neq as u128));
    if kept > limits.max_factor_entries as u128 {
        return Err(Error::Limit(format!(
            "the step's loads follow {} amplitudes, whose load vectors keep {kept} values; the limit is {} (max_factor_entries): let fewer amplitudes drive the loads",
            followed.len(),
            limits.max_factor_entries
        )));
    }
    let f = if followed.is_empty() {
        loads(model, &resolved, &mesh, step, &red.active)?
    } else {
        let constant = Step { loads: step.loads.iter().filter(|l| model.load_amplitude(l).is_none()).cloned().collect(), ..step.clone() };
        loads(model, &resolved, &mesh, &constant, &red.active)?
    };
    let Assembled { k, m } = assemble(&mesh, &graph, Some(options.mass))?;
    let m = m.ok_or_else(|| Error::Internal("mass matrix".into()))?;
    let mut cd = graph.zero_matrix(&mesh.layout);
    mesh.discrete.add_damping(&mut cd)?;
    fieldcraft_model::progress::check()?;
    let fq = red.rhs(&f, &k);
    let mut scaled = Vec::with_capacity(followed.len());
    // One step to assemble each amplitude's loads with, cloned once.
    let mut group = Step { loads: BTreeSet::new(), ..step.clone() };
    for (name, names) in followed {
        let amplitude = model.amplitude(name).ok_or_else(|| Error::Invalid(format!("amplitude `{name}` does not exist")))?;
        group.loads = names;
        let full = loads(model, &resolved, &mesh, &group, &red.active)?;
        let reduced = red.rhs(&full, &k);
        scaled.push(Scaled { amplitude, full, reduced });
    }
    let [kq, mq, cdq] = red.reduce([&k, &m, &cd])?;
    let rayleigh = settings.damping;
    let cq = cdq.add_scaled(rayleigh.alpha, &mq)?.add_scaled(rayleigh.beta, &kq)?;
    drop(cdq);
    let damped = cq.val.iter().any(|v| *v != 0.0);
    let cd = cd.val.iter().any(|v| *v != 0.0).then_some(cd);
    let total_mass = translational_mass(&m, &mesh);

    // The initial state: undeformed, with the step's initial velocities.
    let mut u = vec![0.0; neq];
    let mut v = initial_velocities(settings, &resolved, &mesh, &red, &mut warnings)?;
    let mut a = fq.clone();
    if !scaled.is_empty() {
        load_at(&fq, &scaled, false, 0.0, &mut a);
    }
    if damped {
        let cv = product(&cq, &v);
        for (x, y) in a.iter_mut().zip(&cv) {
            *x -= y;
        }
    }
    // M is factored whatever the right-hand side, so a free equation without mass is refused even
    // when F − C v₀ = 0 (a start from rest, or from a velocity alone), where A, positive definite
    // through K, would hide it; only the substitution is skipped then (a₀ = 0).
    let mass = factor_raw(&mq, limits).map_err(|e| match e {
        FactorError::NotPositiveDefinite { column } => Error::Singular(format!(
            "the mass is singular at {}: the initial acceleration M a₀ = F − C v₀ needs mass at every free degree of freedom (give it a density, a point mass or rotary inertia)",
            describe(column, &mesh, &red)
        )),
        e => factor_error(e, &mesh, &red),
    })?;
    if a.iter().any(|x| *x != 0.0) {
        mass.solve(&mut a)?;
    }
    drop(mass);

    // A = (1 − α_m) M + (1 − α_f) γ h C + (1 − α_f) β h² K, factored once (HHT-α: α_m = 0,
    // α_f = −α).
    let scheme = settings.integrator();
    let Integrator { alpha_m, alpha_f, beta, gamma } = scheme;
    let c1 = 1.0 - alpha_f;
    let damped_mass =
        if alpha_m == 0.0 { mq.add_scaled(c1 * gamma * h, &cq)? } else { mq.map_values(|x| (1.0 - alpha_m) * x).add_scaled(c1 * gamma * h, &cq)? };
    let effective = damped_mass.add_scaled(c1 * beta * h * h, &kq)?;
    drop(damped_mass);
    let factor = factor_raw(&effective, limits).map_err(|e| match e {
        FactorError::NotPositiveDefinite { column } => Error::Singular(format!(
            "the matrix (1 − α_m) M + (1 − α_f) γ h C + (1 − α_f) β h² K is not positive definite at {}: that degree of freedom has neither mass nor stiffness",
            describe(column, &mesh, &red)
        )),
        e => factor_error(e, &mesh, &red),
    })?;
    drop(effective);
    if a.iter().chain(&v).any(|x| !x.is_finite()) {
        return Err(Error::Singular("the initial acceleration is not finite; the mass is ill-conditioned".into()));
    }

    let kinetic0 = 0.5 * dot(&v, &product(&mq, &v));
    let mut rec = Recorder {
        mesh: &mesh,
        red: &red,
        full: Full { k: &k, m: &m, cd: cd.as_ref(), f: &f, rayleigh },
        reduced: Reduced { k: &kq, m: &mq, f: &fq },
        scaled: &scaled,
        u_last: if scaled.is_empty() { Vec::new() } else { vec![0.0; neq] },
        scaled_work: 0.0,
        scheme,
        increment: h,
        history_slots: &history_slots,
        stressed: &stressed,
        want_stress,
        want_strain,
        kinetic0,
        frames: Vec::new(),
        history: DynamicHistory { nodes: history_slots.iter().filter_map(|s| mesh.labels.get(*s)).copied().collect(), ..DynamicHistory::default() },
    };
    rec.frame(0.0, &u, &v)?;
    rec.sample(0.0, &u, &v, &a, 0.0, None)?;

    // Each increment: the predictors, A aₙ₊₁ = F − α_m M aₙ − K w − C z, the correctors.
    let (mut ut, mut vt, mut w, mut rhs, mut z, mut cz, mut mean) =
        (vec![0.0; neq], vec![0.0; neq], vec![0.0; neq], vec![0.0; neq], vec![0.0; neq], vec![0.0; neq], vec![0.0; neq]);
    let mut ma = if alpha_m != 0.0 { vec![0.0; neq] } else { Vec::new() };
    // uₙ, vₙ, aₙ of an increment that ends on a history sample, for its weighted reactions (HHT-α
    // with α < 0, or generalised-α).
    let weighted = alpha_m != 0.0 || alpha_f != 0.0;
    let (mut u_before, mut v_before, mut a_before) =
        if weighted { (vec![0.0; neq], vec![0.0; neq], vec![0.0; neq]) } else { (Vec::new(), Vec::new(), Vec::new()) };
    let mut dissipated = 0.0;
    // The reduced load at the increment's load time, when some loads follow an amplitude.
    let mut f_t = Vec::new();
    let mut t_before = 0.0;
    fieldcraft_model::progress::stage("Time increment", Some(n as f64), "");
    for i in 1..=n {
        fieldcraft_model::progress::check()?;
        fieldcraft_model::progress::count((i - 1) as f64);
        let time = if i == n { settings.end_time } else { i as f64 * h };
        let f_now: &[f64] = if scaled.is_empty() {
            &fq
        } else {
            load_at(&fq, &scaled, false, time - alpha_f * h, &mut f_t);
            &f_t
        };
        for ((((t, s), x), y), b) in ut.iter_mut().zip(vt.iter_mut()).zip(&u).zip(&v).zip(&a) {
            *t = x + h * y + (0.5 - beta) * h * h * b;
            *s = y + (1.0 - gamma) * h * b;
        }
        for (((wi, t), x), (zi, (s, y))) in w.iter_mut().zip(&ut).zip(&u).zip(z.iter_mut().zip(vt.iter().zip(&v))) {
            *wi = c1 * t + alpha_f * x;
            *zi = c1 * s + alpha_f * y;
        }
        kq.mul(&w, &mut rhs);
        for (r, fv) in rhs.iter_mut().zip(f_now) {
            *r = fv - *r;
        }
        if alpha_m != 0.0 {
            mq.mul(&a, &mut ma);
            for (r, x) in rhs.iter_mut().zip(&ma) {
                *r -= alpha_m * x;
            }
        }
        if damped {
            cq.mul(&z, &mut cz);
            for (r, c) in rhs.iter_mut().zip(&cz) {
                *r -= c;
            }
        }
        factor.solve(&mut rhs)?;
        // rhs is aₙ₊₁ now.
        if damped {
            // v̄ = (vₙ + vₙ₊₁)/2 = vₙ + ½ h ((1 − γ) aₙ + γ aₙ₊₁), from the corrector.
            for (((m, y), b0), b1) in mean.iter_mut().zip(&v).zip(&a).zip(&rhs) {
                *m = y + 0.5 * h * ((1.0 - gamma) * b0 + gamma * b1);
            }
            cq.mul(&mean, &mut cz);
            dissipated += h * dot(&mean, &cz);
        }
        let sampled = i % history_every == 0 || i == n;
        if weighted && sampled {
            u_before.copy_from_slice(&u);
            v_before.copy_from_slice(&v);
            a_before.copy_from_slice(&a);
        }
        for (((x, y), b), (t, s)) in u.iter_mut().zip(v.iter_mut()).zip(&rhs).zip(ut.iter().zip(&vt)) {
            *x = t + beta * h * h * b;
            *y = s + gamma * h * b;
        }
        std::mem::swap(&mut a, &mut rhs);
        if u.iter().chain(&v).chain(&a).any(|x| !x.is_finite()) {
            return Err(Error::Singular(format!("the response is not finite at t = {}: the model is ill-conditioned", i as f64 * h)));
        }
        rec.add_scaled_work(t_before, time, &u)?;
        t_before = time;
        if i % out_every == 0 || i == n {
            rec.frame(time, &u, &v)?;
        }
        if sampled {
            rec.sample(time, &u, &v, &a, dissipated, weighted.then_some((u_before.as_slice(), v_before.as_slice(), a_before.as_slice())))?;
        }
    }
    fieldcraft_model::progress::count(n as f64);
    let energy = rec.history.energies.last().copied().unwrap_or_default();
    let Recorder { frames, history, .. } = rec;
    Ok(DynamicResult {
        step: step.name.clone(),
        nodes: mesh.labels.clone(),
        elements: stressed.iter().map(|(label, _)| *label).collect(),
        frames,
        history,
        increment: h,
        increments: n,
        time: settings.end_time,
        hht_alpha: settings.hht_alpha,
        rho_infinity: settings.rho_infinity,
        total_mass,
        energy,
        initial_kinetic: kinetic0,
        stats: Stats { dofs: mesh.dofs(), equations: neq, factor_entries: factor.entries(), lanczos_vectors: 0 },
        warnings,
    })
}

/// Refuse what a linear step cannot represent: a material in use with plasticity, damage,
/// erosion or a hyperelastic law.
fn refuse_inelastic(model: &Model) -> Result<()> {
    let used: BTreeSet<&str> = model.sections().values().map(|s| s.material.as_str()).collect();
    for name in used {
        if let Some(m) = model.material(name)
            && (m.plastic.is_some() || m.damage.is_some() || m.erosion.is_some() || m.hyperelastic.is_some())
        {
            return Err(Error::NotSupported(format!(
                "material `{name}` is plastic, damaged or hyperelastic: an implicit dynamic step is linear (elastic constants, small displacements); its nonlinear behaviour acts in nonlinear static steps and explicit dynamics"
            )));
        }
    }
    Ok(())
}

/// The step's initial velocities on the free equations: each set's nodes take its velocity (the
/// last set listed wins); a held or constrained degree of freedom keeps what holds it, with a
/// warning.
fn initial_velocities(settings: &ImplicitDynamic, resolved: &Resolved, mesh: &Mesh, red: &Reduction, warnings: &mut Vec<String>) -> Result<Vec<f64>> {
    let mut full = vec![0.0; mesh.dofs()];
    for iv in &settings.initial_velocities {
        let set = resolved.sets.get(&iv.set).ok_or_else(|| Error::Invalid(format!("set `{}` does not exist", iv.set)))?;
        for slot in set.nodes.iter().filter_map(|l| mesh.node(*l)) {
            for (kind, value) in [DofKind::Ux, DofKind::Uy, DofKind::Uz].into_iter().zip(iv.velocity) {
                if let Some(x) = mesh.layout.dof(slot, kind).and_then(|d| full.get_mut(d)) {
                    *x = value;
                }
            }
        }
    }
    let mut free = vec![false; full.len()];
    for d in &red.eq_dof {
        if let Some(x) = free.get_mut(*d) {
            *x = true;
        }
    }
    let left_out = full.iter().zip(&free).filter(|(v, f)| **v != 0.0 && !**f).count();
    if left_out > 0 {
        warnings.push(format!(
            "the initial velocities of {left_out} held or constrained degrees of freedom are left out: they start as what holds or constrains them"
        ));
    }
    Ok(red.eq_dof.iter().map(|d| full.get(*d).copied().unwrap_or(0.0)).collect())
}

/// What a free equation is, in the user's terms.
fn describe(column: usize, mesh: &Mesh, red: &Reduction) -> String {
    red.eq_dof.get(column).map_or_else(|| "an unknown degree of freedom".to_string(), |d| mesh.describe_dof(*d))
}

/// The model's mass from the mass matrix: every entry between translations of the same
/// direction summed, the mean over the directions (as a frequency step reports it).
fn translational_mass(m: &Csr, mesh: &Mesh) -> f64 {
    let translation: Vec<bool> = (0..m.n).map(|d| mesh.kind(d).and_then(DofKind::direction).is_some_and(|c| c < 3)).collect();
    let mut total = 0.0;
    for d in (0..m.n).filter(|d| translation.get(*d).copied().unwrap_or(false)) {
        let (cols, vals) = m.row(d);
        for (c, v) in cols.iter().zip(vals) {
            if translation.get(*c).copied().unwrap_or(false) {
                total += v;
            }
        }
    }
    total / mesh.translation_kinds().len() as f64
}

/// The solid, 2D and truss elements by label.
fn stressed_elements(mesh: &Mesh) -> Vec<(u32, Stressed)> {
    let mut all: Vec<(u32, Stressed)> = mesh
        .elements
        .iter()
        .enumerate()
        .map(|(i, e)| (e.label, Stressed::Solid(i)))
        .chain(mesh.trusses.iter().enumerate().map(|(i, t)| (t.label, Stressed::Truss(i))))
        .collect();
    all.sort_by_key(|e| e.0);
    all
}

/// The mean stress and strain of each element's integration points under the nodal
/// displacements `displacement` (with `u_full` supplying generalized plane strain reference motion).
fn element_fields(mesh: &Mesh, stressed: &[(u32, Stressed)], u_full: &[f64], displacement: &[[f64; 3]]) -> Result<Vec<([f64; 6], [f64; 6])>> {
    let at = |nodes: &[usize]| -> Vec<[f64; 3]> { nodes.iter().map(|n| displacement.get(*n).copied().unwrap_or_default()).collect() };
    parallel::map_grained(stressed.len(), GRAIN, |i| -> Result<([f64; 6], [f64; 6])> {
        let Some((_, which)) = stressed.get(i) else { return Err(Error::Internal("element index".into())) };
        let points = match *which {
            Stressed::Solid(k) => {
                let e = mesh.elements.get(k).ok_or_else(|| Error::Internal("element index".into()))?;
                let reference = e.reference_motion(&mesh.layout, u_full)?;
                e.kernel()?.stresses_from(&e.d, &at(&e.nodes), &reference, None, None).map_err(|err| Error::element(e.label, err))?
            }
            Stressed::Truss(k) => {
                let t = mesh.trusses.get(k).ok_or_else(|| Error::Internal("truss index".into()))?;
                t.truss()?.stresses_with(t.young, &at(&t.nodes), None).map_err(|err| Error::element(t.label, err))?
            }
        };
        Ok(mean_point(&points))
    })
    .into_iter()
    .collect()
}

/// The mean stress and strain of integration points (zero without any).
fn mean_point(points: &[PointStress]) -> ([f64; 6], [f64; 6]) {
    let (mut stress, mut strain) = ([0.0; 6], [0.0; 6]);
    for p in points {
        for (sum, x) in stress.iter_mut().zip(&p.stress).chain(strain.iter_mut().zip(&p.strain)) {
            *sum += *x;
        }
    }
    if !points.is_empty() {
        let count = points.len() as f64;
        for sum in stress.iter_mut().chain(strain.iter_mut()) {
            *sum /= count;
        }
    }
    (stress, strain)
}

/// y = A x.
fn product(a: &Csr, x: &[f64]) -> Vec<f64> {
    let mut y = vec![0.0; a.n];
    a.mul(x, &mut y);
    y
}

/// xᵀy, summed in index order.
fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

/// The translations of layout slot `slot` in a full vector (zero where it has none).
fn translation(full: &[f64], mesh: &Mesh, slot: usize) -> [f64; 3] {
    [DofKind::Ux, DofKind::Uy, DofKind::Uz].map(|k| mesh.layout.dof(slot, k).and_then(|d| full.get(d)).copied().unwrap_or(0.0))
}

/// The assembled matrices over every degree of freedom, for the reactions and the momentum.
struct Full<'a> {
    k: &'a Csr,
    m: &'a Csr,
    /// The dashpots' damping, when the model has dashpots.
    cd: Option<&'a Csr>,
    f: &'a [f64],
    rayleigh: Damping,
}

/// The matrices and loads on the free equations, for the energies (`f`: the loads that follow
/// no amplitude).
struct Reduced<'a> {
    k: &'a Csr,
    m: &'a Csr,
    f: &'a [f64],
}

/// The loads that follow one amplitude: over every degree of freedom (for the reactions) and on
/// the free equations.
struct Scaled<'a> {
    amplitude: &'a Amplitude,
    full: Vec<f64>,
    reduced: Vec<f64>,
}

/// The step's load at time `t` into `out`: `constant` (the loads that follow no amplitude) plus
/// a(t) times the loads that follow each amplitude, over every degree of freedom (`full`) or on
/// the free equations, one amplitude after the other.
fn load_at(constant: &[f64], scaled: &[Scaled<'_>], full: bool, t: f64, out: &mut Vec<f64>) {
    out.clear();
    out.extend_from_slice(constant);
    for s in scaled {
        let factor = s.amplitude.value(t);
        let part = if full { &s.full } else { &s.reduced };
        for (o, x) in out.iter_mut().zip(part) {
            *o += factor * x;
        }
    }
}

/// The frames and history samples as the run makes them.
struct Recorder<'a> {
    mesh: &'a Mesh,
    red: &'a Reduction,
    full: Full<'a>,
    reduced: Reduced<'a>,
    /// The loads that follow an amplitude.
    scaled: &'a [Scaled<'a>],
    /// uₙ, the free displacements at the last increment, when some loads follow an amplitude.
    u_last: Vec<f64>,
    /// The work of the loads that follow an amplitude so far (see the module documentation).
    scaled_work: f64,
    /// The method's parameters: α_f weights the reactions' elastic and damping forces, α_m their
    /// inertia.
    scheme: Integrator,
    /// The time increment h.
    increment: f64,
    history_slots: &'a [usize],
    stressed: &'a [(u32, Stressed)],
    want_stress: bool,
    want_strain: bool,
    kinetic0: f64,
    frames: Vec<DynamicFrame>,
    history: DynamicHistory,
}

impl Recorder<'_> {
    /// Add the work of the loads that follow an amplitude over the increment from `t0` to `t1`
    /// that ends at the displacements `u`: ½(a(t0) + a(t1)) Fₖᵀ(u − uₙ) for each amplitude.
    /// Refuses a work that is no longer finite, so no result carries an infinite
    /// energy account.
    fn add_scaled_work(&mut self, t0: f64, t1: f64, u: &[f64]) -> Result<()> {
        if self.scaled.is_empty() {
            return Ok(());
        }
        for s in self.scaled {
            let mean = 0.5 * (s.amplitude.value(t0) + s.amplitude.value(t1));
            let work: f64 = s.reduced.iter().zip(u.iter().zip(&self.u_last)).map(|(f, (x, y))| mean * f * (x - y)).sum();
            self.scaled_work += work;
        }
        self.u_last.copy_from_slice(u);
        if !self.scaled_work.is_finite() {
            return Err(Error::Invalid(format!(
                "the work of the loads that follow an amplitude is not finite at t = {t1}: the amplitudes' factors and the loads are too large to account for"
            )));
        }
        Ok(())
    }

    /// A field frame at `time` of the free equations' displacements `u` and velocities `v`.
    fn frame(&mut self, time: f64, u: &[f64], v: &[f64]) -> Result<()> {
        let u_full = self.red.expand(u, false);
        let (displacement, _, _) = split(&u_full, self.mesh);
        let (velocity, _, _) = split(&self.red.expand(v, false), self.mesh);
        let (stress, strain): (Vec<[f64; 6]>, Vec<[f64; 6]>) = if self.stressed.is_empty() {
            (Vec::new(), Vec::new())
        } else {
            element_fields(self.mesh, self.stressed, &u_full, &displacement)?.into_iter().unzip()
        };
        self.frames.push(DynamicFrame {
            time,
            displacement,
            velocity,
            stress: if self.want_stress { stress } else { Vec::new() },
            strain: if self.want_strain { strain } else { Vec::new() },
        });
        Ok(())
    }

    /// A history sample at `time`: the energies, the momentum, the constraint force and the
    /// history nodes' motion, with `dissipated` the damping's energy so far. `before` is
    /// (uₙ, vₙ, aₙ), the state at the start of the increment that ends here, when α_m or α_f is
    /// not 0: the reactions then come from the scheme's weighted equilibrium (see the module
    /// documentation); without it (Newmark, or the first sample) from M a + C v + K u = F.
    fn sample(&mut self, time: f64, u: &[f64], v: &[f64], a: &[f64], dissipated: f64, before: Option<(&[f64], &[f64], &[f64])>) -> Result<()> {
        let r = &self.reduced;
        let kinetic = 0.5 * dot(v, &product(r.m, v));
        let internal = 0.5 * dot(u, &product(r.k, u));
        let external = dot(r.f, u) + self.scaled_work;
        let balance = kinetic + internal + dissipated - external - self.kinetic0;
        let (uf, vf, af) = (self.red.expand(u, false), self.red.expand(v, false), self.red.expand(a, false));
        // The displacement and velocity the elastic and damping forces are taken at, and the
        // acceleration of the inertia: those of tₙ₊₁, or (1 − α_f)(·)ₙ₊₁ + α_f (·)ₙ and
        // (1 − α_m) aₙ₊₁ + α_m aₙ under HHT-α (α_f = −α, α_m = 0) and generalised-α.
        let Integrator { alpha_m, alpha_f, .. } = self.scheme;
        let mixed = before.filter(|_| alpha_m != 0.0 || alpha_f != 0.0).map(|(un, vn, an)| {
            let mix = |w: f64, now: &[f64], then: Vec<f64>| -> Vec<f64> { now.iter().zip(&then).map(|(x, y)| (1.0 - w) * x + w * y).collect() };
            (
                mix(alpha_f, &uf, self.red.expand(un, false)),
                mix(alpha_f, &vf, self.red.expand(vn, false)),
                mix(alpha_m, &af, self.red.expand(an, false)),
            )
        });
        let (ue, ve, ae) =
            mixed.as_ref().map_or((uf.as_slice(), vf.as_slice(), af.as_slice()), |(x, y, z)| (x.as_slice(), y.as_slice(), z.as_slice()));
        // The held degrees of freedom's share of K u + C v + M a − F, C v = β K v + α M v + C_d v,
        // over every degree of freedom of the layout, as the static reactions are: the matrices'
        // rows stop at the mesh nodes when only couplings tie the reference points, whose
        // residual is then − F.
        let full = &self.full;
        // The load where the scheme balances it: at tₙ₊₁ − α_f h (tₙ₊₁ for the first sample).
        let mut scaled_load = Vec::new();
        let load: &[f64] = if self.scaled.is_empty() {
            full.f
        } else {
            let at = if before.is_some() { time - alpha_f * self.increment } else { time };
            load_at(full.f, self.scaled, true, at, &mut scaled_load);
            &scaled_load
        };
        let (b, al) = (full.rayleigh.beta, full.rayleigh.alpha);
        let elastic = product(full.k, &ue.iter().zip(ve).map(|(x, y)| x + b * y).collect::<Vec<_>>());
        let inertia = product(full.m, &ae.iter().zip(ve).map(|(x, y)| x + al * y).collect::<Vec<_>>());
        let dashpots = full.cd.map(|c| product(c, ve));
        let dofs = self.mesh.dofs().max(load.len()).max(elastic.len());
        let g: Vec<f64> = (0..dofs)
            .map(|dof| {
                elastic.get(dof).copied().unwrap_or(0.0)
                    + (inertia.get(dof).copied().unwrap_or(0.0) + dashpots.as_ref().and_then(|d| d.get(dof)).copied().unwrap_or(0.0)
                        - load.get(dof).copied().unwrap_or(0.0))
            })
            .collect();
        let reactions = self.red.reactions_of(&g);
        let momentum_terms = product(full.m, &vf);
        let (mut constraint_force, mut momentum) = ([0.0; 3], [0.0; 3]);
        for (dof, rv) in reactions.iter().enumerate() {
            let Some(c) = self.mesh.kind(dof).and_then(DofKind::direction).filter(|c| *c < 3) else { continue };
            if let (Some(x), Some(p)) = (constraint_force.get_mut(c), momentum.get_mut(c)) {
                *x += rv;
                if let Some(pv) = momentum_terms.get(dof) {
                    *p += pv;
                }
            }
        }
        // The motion is checked at every increment; its squares and the loads on held degrees of
        // freedom, which move nothing, can still overflow here.
        if [kinetic, internal, dissipated, external, balance].iter().any(|x| !x.is_finite()) {
            return Err(Error::Invalid(format!("the energies are not finite at t = {time}: the motion or the loads are too large to account for")));
        }
        if constraint_force.iter().chain(&momentum).any(|x| !x.is_finite()) {
            return Err(Error::Invalid(format!(
                "the constraint force or the momentum is not finite at t = {time}: a load with its amplitude's factor, or the motion, is too large"
            )));
        }
        let h = &mut self.history;
        h.time.push(time);
        h.energies.push(DynamicEnergy { kinetic, internal, damping: dissipated, external, balance });
        h.momentum.push(momentum);
        h.constraint_force.push(constraint_force);
        h.displacement.push(self.history_slots.iter().map(|s| translation(&uf, self.mesh, *s)).collect());
        h.velocity.push(self.history_slots.iter().map(|s| translation(&vf, self.mesh, *s)).collect());
        Ok(())
    }
}
