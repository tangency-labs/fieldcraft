//! Steady-state harmonic response of a harmonic step (direct complex-symmetric LDLᵀ or modal
//! superposition with uniform/per-mode critical damping and uniform rigid-base excitation).
//!
//! Every load of the step acts as F cos(ωt + φ), φ the load's phase, at each frequency of the
//! step's sweep. The steady state u(t) = Re(U e^{iωt}) of the damped structure
//! M ü + C u̇ + K u = F e^{iωt} has the complex amplitude U of
//!
//! ```text
//! (K (1 + iη) + iω (αM + βK + C) − ω² M) U = Σ_loads F e^{iφ}
//! ```
//!
//! with K, M and C real and symmetric: C the dashpots ([`crate::discrete`]), αM + βK Rayleigh
//! damping and η the structural (hysteretic) loss factor of the step's damping (Craig & Kurdila,
//! *Fundamentals of Structural Dynamics*, 2nd ed., Wiley 2006, §3.4 for the single degree of
//! freedom, modal superposition, §11.2 for Rayleigh damping; Bathe, *Finite Element
//! Procedures*, 2nd ed., 2014, §9.3.3 for the direct solution of the frequency response; Chopra,
//! *Dynamics of Structures*, 5th ed., Pearson 2017 for uniform base excitation and
//! effective modal mass). U = X + iY: X is the response at phase 0 (in step with cos ωt), Y the
//! one in step with −sin ωt; the amplitude of component j is |U_j| and its phase atan2(Y_j, X_j),
//! so u_j(t) = |U_j| cos(ωt + atan2(Y_j, X_j)).
//!
//! In the **direct** path, the matrix is complex symmetric (A = Aᵀ, never Hermitian) and
//! indefinite above the first natural frequency, so each frequency is factored by the
//! complex-symmetric LDLᵀ ([`crate::ldlt`]) on one symbolic factorization for the whole sweep: K,
//! M and C are reduced on one pattern ([`crate::constraints::Reduction::reduce`] keeps its
//! structural zeros), so every frequency's matrix has the same structure. An undamped model's
//! response is unbounded near each natural frequency, which the result warns of ([`UNDAMPED`]);
//! only a frequency within round-off of one makes the matrix singular, and the error then names
//! the frequency. Each direct solution is refined against the assembled matrix
//! ([`crate::ldlt::LdltFactor::solve_refined`], at most [`REFINEMENT_STEPS`] steps) and its
//! normwise relative backward error checked: above [`MAX_BACKWARD_ERROR`] the frequency is
//! refused as not converged, naming the error, and above [`REPORTED_BACKWARD_ERROR`] (far above
//! round-off) the result warns of the worst one of the sweep.
//!
//! In the **modal** path, the lowest mass-normalized modes (`φ_rᵀ M φ_r = 1`) are extracted once
//! (`extract_modal_basis`) and superposed with optional uniform or per-mode critical damping
//! `ζ_r` and optional uniform rigid-base excitation (`base_excitation`), reporting either
//! relative motion or total motion (`u_total = u_rel + u_base`). Rigid-body modes from a shifted
//! (`σ < 0`) solve are separated by `rigid_eigenvalue_floor`, undamped modal resonance is
//! detected via [`MODAL_RESONANCE_TOLERANCE`], and a truncated or windowed base-excitation basis
//! whose captured effective mass falls below [`EFFECTIVE_MASS_WARNING_THRESHOLD`] along an
//! excited direction emits a warning.
//!
//! Boundary conditions hold their degrees of freedom at zero; nonzero prescribed displacement
//! boundary conditions are refused (pointing to `base_excitation` with `method: "modal"` for
//! uniform base shaking). Every number is computed in an order fixed by the model (assembly in
//! label order, the factor's fixed operation order), so the result is the same bit for bit on
//! any number of threads.

use std::collections::BTreeSet;

use fieldcraft_fem::DofKind;
use fieldcraft_model::{BaseExcitationKind, BaseOutput, Harmonic, HarmonicMethod, Load, ModalHarmonic, Model, Procedure, Resolved, Step};
use fieldcraft_parallel as parallel;
use num_complex::Complex64;
use serde::{Deserialize, Serialize};

use crate::analysis::{
    Assembled, MassKind, ModalBasis, Setup, Stats, assemble, budget, extract_modal_basis, factor_error, pattern, reduction, split,
};
use crate::cholesky::{FactorError, Symbolic, UpperColumns};
use crate::constraints::Reduction;
use crate::ldlt::LdltFactor;
use crate::scalar::Scalar;
use crate::sparse::Csr;
use crate::system::{Mesh, inelastic_warnings, loads};
use crate::{Error, Limits, Result};

/// Steps of iterative refinement after each frequency's solve.
pub const REFINEMENT_STEPS: usize = 3;

/// Largest accepted normwise relative backward error `‖b − A x‖∞ / (‖A‖∞ ‖x‖∞ + ‖b‖∞)`
/// of a frequency's solution (Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed.,
/// SIAM 2002, §7.1 & §12.1). A sound complex LDLᵀ solve with [`REFINEMENT_STEPS`] steps of
/// iterative refinement stays within a small multiple of unit round-off (~1e-16); 1e-8 corresponds
/// to roughly eight lost decimal digits and stops only a failed factorization (lost pivot or
/// overflow).
pub const MAX_BACKWARD_ERROR: f64 = 1e-8;

/// Backward error above which the result warns of the sweep's worst solve (Higham 2002, §12.1):
/// about four orders of magnitude above machine round-off, indicating severe ill-conditioning
/// while still accepting the solution.
pub const REPORTED_BACKWARD_ERROR: f64 = 1e-12; // unit-factors: a relative backward error, not a conversion

/// Relative floor on the modal denominator
/// `|ω_r² − ω² + i(η ω_r² + ω(2ζ_r ω_r + α + β ω_r²))|` below which an excitation frequency is
/// indistinguishable from an undamped natural frequency within the floating-point rounding of
/// `ω_r² − ω²` (Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM 2002,
/// §3.1).
///
/// Round-tripping a natural frequency `f_r = √(λ_r) / (2π)` back through `ω = 2π f_r`,
/// `ω² = ω · ω` and subtracting `λ_r − ω²` incurs up to 7 IEEE-754 roundings (`≤ 14 u`, where
/// `u = f64::EPSILON / 2`), plus `2 u` from `λ_r = σ + 1/θ` and `f64::EPSILON` sub-diagonal
/// deflation in [`crate::eigen::symmetric_eigen`]. At `32 · f64::EPSILON` (`64 u ≈ 7.11e-15`),
/// any undamped solve evaluated at `f = f_r` in `f64` is refused as singular (the modal
/// counterpart to [`crate::cholesky::PIVOT_TOLERANCE`] in the direct LDLᵀ path), while any
/// damped resonance or off-resonant undamped frequency remains finite.
pub const MODAL_RESONANCE_TOLERANCE: f64 = 32.0 * f64::EPSILON;

/// Multiplier on `(c + 1) · f64::EPSILON · λ_diag` for the floating-point backward error of a
/// zero eigenvalue in a shifted (`σ < 0`) Cholesky + Lanczos solve (Higham, *Accuracy and
/// Stability of Numerical Algorithms*, 2nd ed., SIAM 2002): sparse Cholesky
/// factorization `L Lᵀ = (K − σ M) + ΔA` adds `γ_{c+1} ≈ (c + 1) u`, the two triangular solves
/// `L y = M x` and `Lᵀ w = y` add `2 γ_c ≈ 2 c u`, and `M x` adds `γ_c ≈ c u` (`u = f64::EPSILON
/// / 2`), giving `≈ 4 (c + 1) u = 2 (c + 1) · f64::EPSILON`, where `c = factor_entries / neq` is
/// the mean column count of `L`.
pub const RIGID_MODE_ROUNDING_FACTOR: f64 = 2.0;

/// Minimum share of total translational mass (`Σ Γ_r,d² / M_d`) captured by a truncated or
/// windowed modal base-excitation basis before emitting a warning (Chopra, *Dynamics of
/// Structures*, 5th ed., Pearson 2017; ASCE 7; EN 1998-1).
pub const EFFECTIVE_MASS_WARNING_THRESHOLD: f64 = 0.90;

/// Options of a harmonic analysis.
#[derive(Debug, Clone, Copy, Default)]
pub struct HarmonicOptions {
    /// The mass matrix, consistent (the default) or lumped.
    pub mass: MassKind,
}

/// The response at one frequency: the real part X (in step with the loads at phase 0) and the
/// imaginary part Y of the complex amplitude U = X + iY, per node in [`HarmonicResult::nodes`]
/// order and per reference point in [`HarmonicResult::reference_points`] order.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HarmonicFrame {
    /// Cycles per time unit.
    pub frequency: f64,
    pub displacement: Vec<[f64; 3]>,
    pub displacement_imag: Vec<[f64; 3]>,
    /// Rotations about X, Y, Z; empty when no node has rotations (solids and trusses only).
    pub rotation: Vec<[f64; 3]>,
    pub rotation_imag: Vec<[f64; 3]>,
    /// The coupled reference points' translations, then rotations.
    pub point_motion: Vec<[f64; 6]>,
    pub point_motion_imag: Vec<[f64; 6]>,
}

/// The result of a harmonic step: one frame per frequency of its sweep, in sweep order.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HarmonicResult {
    pub step: String,
    /// Node labels with degrees of freedom, sorted.
    pub nodes: Vec<u32>,
    /// The coupled reference points' names and labels.
    pub reference_points: Vec<(String, u32)>,
    pub frames: Vec<HarmonicFrame>,
    pub stats: Stats,
    pub warnings: Vec<String>,
}

impl HarmonicResult {
    /// The sweep's frequencies, one per frame.
    pub fn frequencies(&self) -> Vec<f64> {
        self.frames.iter().map(|f| f.frequency).collect()
    }
}

/// The amplitude |U| and phase atan2(Y, X) (radians, in (−π, π]) of one complex component.
pub fn amplitude_and_phase(re: f64, im: f64) -> (f64, f64) {
    ((re * re + im * im).sqrt(), libm::atan2(im, re))
}

/// The step's load vector as the real and imaginary parts of Σ F e^{iφ}: each load's own vector
/// (as a static step distributes it) turned by its phase, the loads in name order.
fn phased_loads(model: &Model, resolved: &Resolved, mesh: &Mesh, step: &Step, harmonic: &Harmonic, active: &[bool]) -> Result<(Vec<f64>, Vec<f64>)> {
    let n = mesh.dofs();
    let (mut re, mut im) = (vec![0.0; n], vec![0.0; n]);
    for name in &step.loads {
        let one = Step { loads: BTreeSet::from([name.clone()]), ..step.clone() };
        let f = loads(model, resolved, mesh, &one, active)?;
        let phase = harmonic.phase(name);
        let (s, c) = (libm::sin(phase), libm::cos(phase));
        for ((r, i), v) in re.iter_mut().zip(im.iter_mut()).zip(&f) {
            *r += c * v;
            *i += s * v;
        }
    }
    Ok((re, im))
}

/// The warning of a model with no damping at all.
pub const UNDAMPED: &str = "undamped: the step has no alpha, beta or structural damping and the model no dashpots, so the response near a natural frequency is unbounded (only a frequency within round-off of one is refused); add damping for a finite peak";

/// A singular factor at frequency `f`: the degree of freedom it stopped at and what to do.
fn resonance(f: f64, column: usize, mesh: &Mesh, red: &Reduction) -> Error {
    let at = red.eq_dof.get(column).map_or_else(|| "an unknown degree of freedom".to_string(), |d| mesh.describe_dof(*d));
    Error::Singular(format!(
        "the harmonic response is unbounded at {f} Hz: the matrix K(1 + iη) + iω(αM + βK + C) − ω²M is singular at {at} (the frequency is a natural frequency of the undamped model, or the model can move there without straining or inertia); add damping (the step's alpha, beta or structural, or dashpots) or move the sweep off that frequency"
    ))
}

/// Accept the refined solution at frequency `f` whose backward error is `error`, or refuse it as
/// not converged (an error that is NaN is refused as well).
fn check_refined(f: f64, error: f64) -> Result<()> {
    if error <= MAX_BACKWARD_ERROR {
        return Ok(());
    }
    Err(Error::NotConverged(format!(
        "the harmonic response at {f} Hz does not solve the system: after iterative refinement its relative backward error is {error:e}, above the {MAX_BACKWARD_ERROR:e} accepted (the matrix is too close to singular for the factor; add damping or move the sweep off the natural frequency)"
    )))
}

/// The warning for the worst backward error of a sweep, when it is above [`REPORTED_BACKWARD_ERROR`].
fn refined_warning(worst: f64) -> Option<String> {
    (worst > REPORTED_BACKWARD_ERROR).then(|| {
        format!("the largest relative backward error of the harmonic solves is {worst:e} after iterative refinement (round-off is about 1e-16): the response is less accurate than usual near a natural frequency")
    })
}

/// Eigenvalue floor below which a mode extracted by [`extract_modal_basis`] is classified as a
/// rigid-body mode, derived from the Lanczos residual bound and the floating-point rounding of
/// the shifted eigenproblem.
///
/// - When `shift >= 0.0`, `K_ff` was factored without a shift by Cholesky with
///   [`crate::cholesky::PIVOT_TOLERANCE`], certifying it positive definite; no rigid-body mode
///   exists (`floor = 0.0`).
/// - When `shift < 0.0`, `K_ff` was singular and [`extract_modal_basis`] shifted to
///   `σ = −RIGID_SHIFT · λ_diag < 0` (`λ_diag = tr(K_ff) / tr(M_ff)`). For a true zero
///   eigenvalue (`λ = 0`, `θ₀ = −1/σ = 1/|σ|`), the Krylov–Bogoliubov / Weinstein bound
///   (Parlett, *The Symmetric Eigenvalue Problem*, SIAM 1998) maps
///   Lanczos's relative residual `‖r‖_M ≤ TOLERANCE · θ` to
///   `|λ| = |1/θ − 1/θ₀| = |θ₀ − θ| / (θ θ₀) ≤ TOLERANCE · |σ|`. Adding shift-back cancellation
///   `f64::EPSILON · |σ|` (`2 u |σ|`) and the sparse Cholesky/solve rounding bound
///   [`RIGID_MODE_ROUNDING_FACTOR`] `· (c + 1) · f64::EPSILON · λ_diag` bounds every numerical
///   zero eigenvalue without relying on any elastic mode being present in the extracted range.
pub(crate) fn rigid_eigenvalue_floor(shift: f64, diagonal_scale: f64, equations: usize, factor_entries: usize) -> f64 {
    if !(shift < 0.0) {
        return 0.0;
    }
    let abs_shift = -shift;
    let avg_col = (factor_entries / equations.max(1)).max(1) as f64;
    let lanczos_bound = crate::analysis::TOLERANCE * abs_shift;
    let rounding_bound = f64::EPSILON * abs_shift + RIGID_MODE_ROUNDING_FACTOR * (avg_col + 1.0) * f64::EPSILON * diagonal_scale;
    lanczos_bound + rounding_bound
}

/// Modal denominator norm floor below which `(ω_r² − ω²) + i(…)` is zero to floating-point
/// rounding: [`MODAL_RESONANCE_TOLERANCE`] times `max(ω_r², ω²)`, plus `f64::EPSILON · |σ|`
/// (`2 u |σ|`) shift-back cancellation for elastic modes from a shifted (`σ < 0`) solve.
fn modal_resonance_floor(wr2: f64, w2: f64, shift: f64, rigid: bool) -> f64 {
    let shift_rounding = if rigid { 0.0 } else { f64::EPSILON * shift.abs() };
    MODAL_RESONANCE_TOLERANCE * wr2.max(w2) + shift_rounding
}

/// Warning reporting the captured effective modal mass share per excited translational direction
/// when a truncated or windowed base-excitation basis captures less than
/// [`EFFECTIVE_MASS_WARNING_THRESHOLD`] along any excited axis.
fn effective_mass_warning(base_vector: [f64; 3], captured_mass: [f64; 3], total_mass_axis: [f64; 3]) -> Option<String> {
    const AXES: [&str; 3] = ["X", "Y", "Z"];
    let mut shares = Vec::new();
    let mut low_axes = Vec::new();
    for (((&axis, &v), &cap), &total) in AXES.iter().zip(&base_vector).zip(&captured_mass).zip(&total_mass_axis) {
        if v != 0.0 && total > 0.0 && total.is_finite() {
            let share = (cap / total).clamp(0.0, 1.0);
            shares.push(format!("{axis}: {:.1}%", 100.0 * share));
            if share < EFFECTIVE_MASS_WARNING_THRESHOLD {
                low_axes.push(axis);
            }
        }
    }
    (!low_axes.is_empty()).then(|| {
        let threshold_pct = 100.0 * EFFECTIVE_MASS_WARNING_THRESHOLD;
        format!(
            "modal base excitation captures {} of total translational mass (below {threshold_pct:.0}% along {}; raise `modes` or widen `min_hz`/`max_hz` to reduce modal truncation)",
            shares.join(", "),
            low_axes.join(", ")
        )
    })
}

/// Solve a harmonic step (the step named `step`, or the model's only harmonic step): the
/// steady-state response at each frequency of its sweep.
pub fn solve_harmonic(model: &Model, step: Option<&str>, options: &HarmonicOptions, limits: &Limits) -> Result<HarmonicResult> {
    // A job cancelled before it starts stops here, before any setup work.
    fieldcraft_model::progress::check()?;
    let resolved: Resolved = model.resolve()?;
    let step = model.select_step(step, |p| matches!(p, Procedure::Harmonic(_)), "harmonic")?;
    let Procedure::Harmonic(harmonic) = &step.procedure else {
        return Err(Error::Internal("harmonic step".into()));
    };
    harmonic.validate()?;
    crate::system::refuse_contact(model, "harmonic")?;
    if let Some(name) = step.loads.iter().find(|n| model.load(n).is_some_and(Load::is_temperature)) {
        return Err(Error::NotSupported(format!(
            "temperature load `{name}` in a harmonic step: a temperature that varies harmonically is not supported yet"
        )));
    }
    if harmonic.base_excitation.is_some() && harmonic.method.is_direct() {
        return Err(Error::NotSupported(
            "base excitation in a harmonic step requires modal superposition (`method: {\"type\": \"modal\", ...}`)".into(),
        ));
    }
    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    let mut warnings: Vec<String> = resolved.warnings.iter().map(ToString::to_string).chain(mesh.warnings.iter().cloned()).collect();
    warnings.extend(inelastic_warnings(model));
    warnings.extend(fieldcraft_model::initial::left_out(model, step));
    let frequencies = harmonic.frequencies();

    // The result's size, refused before anything is solved: per frame, real and imaginary
    // translations (and rotations, when nodes have them) per node, six of each per point.
    let rotations = (0..mesh.mesh_dofs()).any(|d| mesh.kind(d).and_then(DofKind::direction).is_some_and(|c| c >= 3));
    let per_node = if rotations { 12 } else { 6 };
    let per_frame = mesh.labels.len().saturating_mul(per_node).saturating_add(mesh.points.len().saturating_mul(12));
    let values = per_frame.saturating_mul(frequencies.len());
    if values > limits.max_result_values {
        return Err(Error::Limit(format!(
            "the harmonic response at {} frequencies keeps {values} values ({per_frame} per frequency); the limit is {} (sweep fewer frequencies or raise max_result_values)",
            frequencies.len(),
            limits.max_result_values
        )));
    }

    let graph = pattern(&mesh);
    let setup = Setup { model, resolved: &resolved, mesh: &mesh, step, sector: None };
    let red = reduction(&setup, true, &graph, budget(limits, &mesh, &graph, 3), &mut warnings)?;
    let prescribed = red.largest_prescribed();
    if prescribed != 0.0 {
        return Err(Error::NotSupported(format!(
            "a prescribed motion (up to {prescribed:e}) in a harmonic step: nonzero displacement boundary conditions are not supported yet (use `base_excitation` with `method: \"modal\"` for uniform base shaking); the boundary conditions of a harmonic step hold at zero"
        )));
    }
    if red.neq() == 0 {
        return Err(Error::Invalid("every degree of freedom is held; nothing responds".into()));
    }
    let (f_re, f_im) = phased_loads(model, &resolved, &mesh, step, harmonic, &red.active)?;
    let Assembled { k, m } = assemble(&mesh, &graph, Some(options.mass))?;
    let m = m.ok_or_else(|| Error::Internal("mass matrix".into()))?;

    match &harmonic.method {
        HarmonicMethod::Direct {} => solve_direct(&mesh, &red, k, m, &f_re, &f_im, &frequencies, harmonic, rotations, limits, step, warnings),
        HarmonicMethod::Modal(modal) => {
            solve_modal(&mesh, &red, k, m, &f_re, &f_im, &frequencies, harmonic, modal, rotations, limits, step, warnings)
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn solve_direct(
    mesh: &Mesh,
    red: &Reduction,
    k: Csr,
    m: Csr,
    f_re: &[f64],
    f_im: &[f64],
    frequencies: &[f64],
    harmonic: &Harmonic,
    rotations: bool,
    limits: &Limits,
    step: &Step,
    mut warnings: Vec<String>,
) -> Result<HarmonicResult> {
    let mut c = pattern(mesh).zero_matrix(&mesh.layout);
    mesh.discrete.add_damping(&mut c)?;
    fieldcraft_model::progress::check()?;
    let (q_re, q_im) = (red.rhs(f_re, &k), red.rhs(f_im, &k));
    let [kff, mff, cff] = red.reduce([&k, &m, &c])?;
    drop((k, m, c));
    if [&mff, &cff].iter().any(|x| x.ptr != kff.ptr || x.idx != kff.idx) {
        return Err(Error::Internal("the stiffness, mass and damping patterns differ".into()));
    }
    let (ku, mu, cu) = (UpperColumns::from_symmetric(&kff), UpperColumns::from_symmetric(&mff), UpperColumns::from_symmetric(&cff));
    // Without damping the response grows without bound towards each natural frequency; only a
    // frequency within round-off of one makes the matrix singular and is refused.
    if harmonic.damping.is_undamped() && cu.val.iter().all(|v| *v == 0.0) {
        warnings.push(UNDAMPED.to_string());
    }
    // One symbolic factorization for the sweep; a complex entry is two values, so it counts
    // twice against the factor's entry limit.
    let symbolic = Symbolic::new(&ku, limits.max_factor_entries / 2).map_err(|e| match e {
        FactorError::TooLarge { entries, .. } => Error::factor_limit(entries.saturating_mul(2), limits.max_factor_entries),
        e => factor_error(e, mesh, red),
    })?;
    let rhs: Vec<Complex64> = q_re.iter().zip(&q_im).map(|(r, i)| Complex64::new(*r, *i)).collect();
    let mut a = UpperColumns { n: ku.n, ptr: ku.ptr.clone(), idx: ku.idx.clone(), val: vec![Complex64::ZERO; ku.val.len()] };
    // The whole matrix of each frequency (both triangles, on the pattern of K), which the
    // refinement multiplies; the factor reads the upper triangle `a` alone.
    let mut full = Csr::<Complex64> { n: kff.n, ptr: kff.ptr.clone(), idx: kff.idx.clone(), val: vec![Complex64::ZERO; kff.val.len()] };
    let mut worst = 0.0f64;
    let d = harmonic.damping;
    fieldcraft_model::progress::stage("Frequency", Some(frequencies.len() as f64), "");
    let mut frames = Vec::with_capacity(frequencies.len());
    for (i, &f) in frequencies.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        let omega = 2.0 * std::f64::consts::PI * f;
        let w2 = omega * omega;
        // K(1 + iη) + iω(αM + βK + C) − ω²M, entry by entry.
        let entry = |kv: &f64, mv: &f64, cv: &f64| Complex64::new(kv - w2 * mv, d.structural * kv + omega * (d.alpha * mv + d.beta * kv + cv));
        for (((x, kv), mv), cv) in a.val.iter_mut().zip(&ku.val).zip(&mu.val).zip(&cu.val) {
            *x = entry(kv, mv, cv);
        }
        for (((x, kv), mv), cv) in full.val.iter_mut().zip(&kff.val).zip(&mff.val).zip(&cff.val) {
            *x = entry(kv, mv, cv);
        }
        let factor = LdltFactor::<Complex64>::from_symbolic(&symbolic, &a).map_err(|e| match e {
            FactorError::Singular { column } => resonance(f, column, mesh, red),
            e => factor_error(e, mesh, red),
        })?;
        let mut u = rhs.clone();
        let refined = factor.solve_refined(&full, &mut u, REFINEMENT_STEPS)?;
        drop(factor);
        if u.iter().any(|x| !Scalar::is_finite(*x)) {
            return Err(Error::Singular(format!(
                "the harmonic response at {f} Hz is not finite: the frequency is at (or within round-off of) a natural frequency of the undamped model; add damping or move the sweep off it"
            )));
        }
        check_refined(f, refined.backward_error)?;
        worst = worst.max(refined.backward_error);
        let re: Vec<f64> = u.iter().map(|x| x.re).collect();
        let im: Vec<f64> = u.iter().map(|x| x.im).collect();
        let (displacement, rotation, point_motion) = split(&red.expand(&re, false), mesh);
        let (displacement_imag, rotation_imag, point_motion_imag) = split(&red.expand(&im, false), mesh);
        let (rotation, rotation_imag) = if rotations { (rotation, rotation_imag) } else { (Vec::new(), Vec::new()) };
        frames.push(HarmonicFrame { frequency: f, displacement, displacement_imag, rotation, rotation_imag, point_motion, point_motion_imag });
        fieldcraft_model::progress::count((i + 1) as f64);
    }
    fieldcraft_model::progress::check()?;
    warnings.extend(refined_warning(worst));
    Ok(HarmonicResult {
        step: step.name.clone(),
        nodes: mesh.labels.clone(),
        reference_points: mesh.points.iter().map(|p| (p.name.clone(), p.label)).collect(),
        frames,
        stats: Stats { dofs: mesh.dofs(), equations: red.neq(), factor_entries: symbolic.entries, lanczos_vectors: 0 },
        warnings,
    })
}

struct ActiveModalMode {
    mode_number: usize,
    frequency: f64,
    eigenvalue: f64,
    rigid: bool,
    zeta: f64,
    load_gen: Complex64,
    gamma_dot_v: Complex64,
    full: Vec<f64>,
}

#[allow(clippy::too_many_arguments)]
fn solve_modal(
    mesh: &Mesh,
    red: &Reduction,
    k: Csr,
    m: Csr,
    f_re: &[f64],
    f_im: &[f64],
    frequencies: &[f64],
    harmonic: &Harmonic,
    modal: &ModalHarmonic,
    rotations: bool,
    limits: &Limits,
    step: &Step,
    mut warnings: Vec<String>,
) -> Result<HarmonicResult> {
    if !mesh.discrete.dashpots().is_empty() || !mesh.discrete.damped_connectors().is_empty() {
        return Err(Error::NotSupported(
            "dashpots and connector damping in a modal harmonic step are not supported yet (use Rayleigh, structural or modal damping, or the direct harmonic method)".into(),
        ));
    }
    let has_loads = !step.loads.is_empty();
    let (q_re, q_im) = if has_loads { (red.rhs(f_re, &k), red.rhs(f_im, &k)) } else { (Vec::new(), Vec::new()) };
    let ModalBasis { modes, total_mass_axis, rigid_translation, shift: basis_shift, diagonal_scale, factor_entries, lanczos_vectors, .. } =
        extract_modal_basis(mesh, red, k, m, modal.modes, modal.min_hz, modal.max_hz, None, limits, &mut warnings)?;

    if modes.is_empty() {
        return Err(Error::Invalid("no natural modes found in the requested frequency range".into()));
    }

    let base_complex = if let Some(base) = &harmonic.base_excitation {
        for d in 0..3 {
            if base.vector[d] != 0.0 && !rigid_translation[d] {
                return Err(Error::NotSupported(format!(
                    "base excitation along {} is not supported in this model's 2D/axisymmetric theory",
                    ["X", "Y", "Z"][d]
                )));
            }
        }
        let (s, c) = (libm::sin(base.phase), libm::cos(base.phase));
        let factor = Complex64::new(c, s);
        Some((base.kind, base.output, base.vector.map(|v| Complex64::new(v, 0.0) * factor)))
    } else {
        None
    };

    let rigid_floor = rigid_eigenvalue_floor(basis_shift, diagonal_scale, red.neq(), factor_entries);
    let mut active = Vec::with_capacity(modes.len());
    let mut rigid_skipped = 0usize;
    let mut captured_mass = [0.0; 3];
    for (idx, mode) in modes.into_iter().enumerate() {
        let rigid = !(mode.eigenvalue.is_finite() && mode.eigenvalue > rigid_floor);
        if rigid && base_complex.is_some() {
            warnings.push(format!("mode {} ({:.3e} Hz) skipped as a rigid-body mode", idx + 1, mode.frequency));
            rigid_skipped += 1;
            continue;
        }
        let zeta = if let Some(z) = modal.damping_ratio {
            z
        } else if !modal.modal_damping.is_empty() {
            modal.modal_damping.get(idx).copied().ok_or_else(|| {
                Error::Invalid(format!("modal_damping has {} entries, need at least {} for the extracted modes", modal.modal_damping.len(), idx + 1))
            })?
        } else {
            0.0
        };
        let load_gen = if has_loads {
            let re: f64 = mode.reduced.iter().zip(&q_re).map(|(a, b)| a * b).sum();
            let im: f64 = mode.reduced.iter().zip(&q_im).map(|(a, b)| a * b).sum();
            Complex64::new(re, im)
        } else {
            Complex64::ZERO
        };
        let gamma_dot_v = if let Some((_, _, bv)) = base_complex {
            bv[0] * mode.participation[0] + bv[1] * mode.participation[1] + bv[2] * mode.participation[2]
        } else {
            Complex64::ZERO
        };
        for (acc, g) in captured_mass.iter_mut().zip(mode.participation) {
            *acc += g * g;
        }
        active.push(ActiveModalMode {
            mode_number: idx + 1,
            frequency: mode.frequency,
            eigenvalue: mode.eigenvalue,
            rigid,
            zeta,
            load_gen,
            gamma_dot_v,
            full: mode.full,
        });
    }

    if active.is_empty() {
        return Err(Error::Invalid("no elastic modes with positive natural frequency are available for modal harmonic base excitation".into()));
    }
    if let Some(base) = &harmonic.base_excitation {
        let truncated = active.len() < red.neq() || modal.min_hz.is_some() || modal.max_hz.is_some() || rigid_skipped > 0;
        if truncated {
            warnings.extend(effective_mass_warning(base.vector, captured_mass, total_mass_axis));
        }
    }
    if harmonic.damping.is_undamped() && active.iter().all(|m| m.zeta == 0.0) {
        warnings.push(UNDAMPED.to_string());
    }

    // Precompute translational DOF mapping when Total base displacement output is requested.
    let total_base_dofs: Vec<(usize, usize)> = if base_complex.is_some_and(|(_, out, _)| out == BaseOutput::Total) {
        (0..mesh.dofs())
            .filter_map(|dof| {
                let (_, kind) = mesh.layout.locate(dof)?;
                let axis = match kind {
                    DofKind::Ux => 0,
                    DofKind::Uy => 1,
                    DofKind::Uz => 2,
                    _ => return None,
                };
                rigid_translation[axis].then_some((dof, axis))
            })
            .collect()
    } else {
        Vec::new()
    };

    let d = harmonic.damping;
    let n_dofs = mesh.dofs();
    fieldcraft_model::progress::stage("Frequency", Some(frequencies.len() as f64), "");
    let progress = fieldcraft_model::progress::current();

    let computed = parallel::map_grained(frequencies.len(), 1, |i| -> Result<HarmonicFrame> {
        if let Some(p) = &progress {
            p.check()?;
        }
        let f = *frequencies.get(i).ok_or_else(|| Error::Internal("frequency index".into()))?;
        let omega = 2.0 * std::f64::consts::PI * f;
        let w2 = omega * omega;
        let mut u_re = vec![0.0; n_dofs];
        let mut u_im = vec![0.0; n_dofs];

        for mode in &active {
            let p_base = match base_complex {
                None => Complex64::ZERO,
                Some((BaseExcitationKind::Acceleration, _, _)) => -mode.gamma_dot_v,
                Some((BaseExcitationKind::Displacement, _, _)) => mode.gamma_dot_v * w2,
                Some((BaseExcitationKind::Velocity, _, _)) => mode.gamma_dot_v * Complex64::new(0.0, -omega),
            };
            let p_r = mode.load_gen + p_base;
            let wr2 = if mode.rigid { 0.0 } else { mode.eigenvalue.max(0.0) };
            let wr = wr2.sqrt();
            let denom = Complex64::new(wr2 - w2, d.structural * wr2 + omega * (2.0 * mode.zeta * wr + d.alpha + d.beta * wr2));
            if denom.norm() <= modal_resonance_floor(wr2, w2, basis_shift, mode.rigid) {
                return Err(Error::Singular(format!(
                    "the harmonic response is unbounded at {f} Hz: mode {} ({:.4} Hz) is undamped at resonance; add damping or move the sweep off that frequency",
                    mode.mode_number, mode.frequency
                )));
            }
            let q_r = p_r / denom;
            if !Scalar::is_finite(q_r) {
                return Err(Error::Singular(format!(
                    "the harmonic response at {f} Hz is not finite at mode {} ({:.4} Hz); add damping or move the sweep off it",
                    mode.mode_number, mode.frequency
                )));
            }
            for ((re, im), &phi) in u_re.iter_mut().zip(&mut u_im).zip(&mode.full) {
                *re += q_r.re * phi;
                *im += q_r.im * phi;
            }
        }

        if let Some((kind, BaseOutput::Total, bv)) = base_complex {
            let u_base = match kind {
                BaseExcitationKind::Displacement => bv,
                BaseExcitationKind::Velocity => bv.map(|v| v / Complex64::new(0.0, omega)),
                BaseExcitationKind::Acceleration => bv.map(|v| -v / w2),
            };
            if u_base.iter().any(|u| !Scalar::is_finite(*u)) {
                return Err(Error::Singular(format!(
                    "the total harmonic base motion at {f} Hz is not finite (ω ≈ 0): use relative output or raise the frequency"
                )));
            }
            for &(dof, axis) in &total_base_dofs {
                let Some(ub) = u_base.get(axis) else { continue };
                if let Some(re) = u_re.get_mut(dof) {
                    *re += ub.re;
                }
                if let Some(im) = u_im.get_mut(dof) {
                    *im += ub.im;
                }
            }
        }

        let (displacement, rotation, point_motion) = split(&u_re, mesh);
        let (displacement_imag, rotation_imag, point_motion_imag) = split(&u_im, mesh);
        let (rotation, rotation_imag) = if rotations { (rotation, rotation_imag) } else { (Vec::new(), Vec::new()) };
        Ok(HarmonicFrame { frequency: f, displacement, displacement_imag, rotation, rotation_imag, point_motion, point_motion_imag })
    });

    let mut frames = Vec::with_capacity(frequencies.len());
    for (i, frame) in computed.into_iter().enumerate() {
        frames.push(frame?);
        fieldcraft_model::progress::count((i + 1) as f64);
    }
    fieldcraft_model::progress::check()?;

    Ok(HarmonicResult {
        step: step.name.clone(),
        nodes: mesh.labels.clone(),
        reference_points: mesh.points.iter().map(|p| (p.name.clone(), p.label)).collect(),
        frames,
        stats: Stats { dofs: mesh.dofs(), equations: red.neq(), factor_entries, lanczos_vectors },
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Amplitude and phase of a complex component: |3 + 4i| = 5 at atan(4/3) = 0.9272952180016122
    /// rad, and a value lagging by a quarter turn (−2i) is 2 at −π/2.
    #[test]
    fn amplitude_and_phase_of_a_component() {
        let (a, p) = amplitude_and_phase(3.0, 4.0);
        assert_eq!(a, 5.0);
        assert!((p - 0.927_295_218_001_612_2).abs() < 1e-15, "{p}");
        let (a, p) = amplitude_and_phase(0.0, -2.0);
        assert_eq!(a, 2.0);
        assert!((p + std::f64::consts::FRAC_PI_2).abs() < 1e-15, "{p}");
        assert_eq!(amplitude_and_phase(0.0, 0.0), (0.0, 0.0));
    }

    /// A solution is accepted up to the backward error [`MAX_BACKWARD_ERROR`]; above it, or NaN,
    /// the frequency is refused as not converged, naming the frequency and the error. The warning
    /// of the sweep's worst error comes only above [`REPORTED_BACKWARD_ERROR`].
    #[test]
    fn a_solution_that_is_not_refined_enough_is_refused() {
        for ok in [0.0, 1e-16, REPORTED_BACKWARD_ERROR, MAX_BACKWARD_ERROR] {
            assert!(check_refined(2.5, ok).is_ok(), "{ok}");
        }
        for bad in [2.0 * MAX_BACKWARD_ERROR, 1e-3, 1.0, f64::INFINITY, f64::NAN] {
            match check_refined(2.5, bad) {
                Err(Error::NotConverged(m)) => assert!(m.contains("2.5 Hz") && m.contains("backward error"), "{m}"),
                other => panic!("{bad}: {other:?}"),
            }
        }
        assert_eq!(refined_warning(0.0), None);
        assert_eq!(refined_warning(1e-16), None);
        assert_eq!(refined_warning(REPORTED_BACKWARD_ERROR), None);
        let w = refined_warning(1e-10).unwrap_or_default();
        assert!(w.contains("1e-10") && w.contains("backward error"), "{w}");
    }

    /// Derived modal resonance and rigid-mode floors: supported solves (`shift == 0`) have zero
    /// rigid-mode floor, shifted solves bound both the Lanczos Ritz error `TOLERANCE · |σ|` and
    /// sparse Cholesky/solve rounding, and the resonance floor scales with `f64::EPSILON`.
    #[test]
    fn modal_resonance_and_rigid_floors_follow_derived_bounds() {
        // Supported structure (shift = 0): no rigid-body floor, even for tiny soft-mount modes.
        assert_eq!(rigid_eigenvalue_floor(0.0, 1e12, 100, 1000), 0.0);
        // Shifted free structure: combines TOLERANCE·|σ| + ε·|σ| + 2·(c+1)·ε·λ_diag.
        let scale = 5e4;
        let shift = -1e-6 * scale;
        let floor = rigid_eigenvalue_floor(shift, scale, 500, 15_000);
        let expected = crate::analysis::TOLERANCE * (-shift) + f64::EPSILON * (-shift) + RIGID_MODE_ROUNDING_FACTOR * 31.0 * f64::EPSILON * scale;
        assert!((floor - expected).abs() <= 1e-15 * expected, "{floor} vs {expected}");
        assert!(floor > 1e-12 && floor < 1e-6, "free-beam rigid floor {floor:e}");

        // Modal resonance floor covers round-trip `f_r = √λ/(2π) → (2π f_r)²` rounding, while
        // keeping lightly damped modes finite.
        let wr2 = 160.0_f64;
        let f_r = wr2.sqrt() / (2.0 * std::f64::consts::PI);
        let w = 2.0 * std::f64::consts::PI * f_r;
        let w2 = w * w;
        let floor_res = modal_resonance_floor(wr2, w2, 0.0, false);
        assert!((wr2 - w2).abs() <= floor_res, "round-trip diff {:e} > {floor_res:e}", (wr2 - w2).abs());
        assert!(2.0 * 1e-8 * wr2 > floor_res, "light damping must stay above resonance floor");
        // Rigid mode (`wr2 = 0`) ignores shift-back cancellation so low frequencies never trip.
        assert_eq!(modal_resonance_floor(0.0, 1e-6, -1e4, true), MODAL_RESONANCE_TOLERANCE * 1e-6);
    }

    /// Effective mass truncation warning reports every excited direction when any excited
    /// direction captures less than [`EFFECTIVE_MASS_WARNING_THRESHOLD`], and stays silent
    /// when all excited directions meet the threshold.
    #[test]
    fn effective_mass_warning_reports_excited_directions_below_threshold() {
        assert_eq!(effective_mass_warning([0.0, 0.0, 1.0], [0.0, 0.0, 9.5], [10.0, 10.0, 10.0]), None);
        assert_eq!(effective_mass_warning([1.0, 0.0, 0.0], [9.0, 0.0, 0.0], [10.0, 10.0, 10.0]), None);
        let w = effective_mass_warning([0.0, 0.0, 1.0], [0.0, 0.0, 6.13], [10.0, 10.0, 10.0]).unwrap_or_default();
        assert!(w.contains("Z: 61.3%") && w.contains("below 90% along Z"), "{w}");
        let w2 = effective_mass_warning([1.0, 0.0, 1.0], [9.5, 0.0, 6.13], [10.0, 10.0, 10.0]).unwrap_or_default();
        assert!(w2.contains("X: 95.0%") && w2.contains("Z: 61.3%") && w2.contains("below 90% along Z"), "{w2}");
    }

    #[test]
    fn subnormal_frequency_total_base_acceleration_refuses_non_finite_instead_of_inf_or_nan() {
        let mut m = Model::default();
        m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        m.set_node(2, [1.0, 0.0, 0.0]).unwrap();
        m.add_set("base", fieldcraft_model::Set { nodes: vec![1], ..Default::default() }).unwrap();
        m.add_set("mass", fieldcraft_model::Set { nodes: vec![2], ..Default::default() }).unwrap();
        m.add_spring(
            "kx",
            fieldcraft_model::Spring::Spring {
                first: fieldcraft_model::Target::Set("base".into()),
                second: Some(fieldcraft_model::Target::Set("mass".into())),
                direction: fieldcraft_model::Direction::Dof(1),
                stiffness: 100.0,
            },
        )
        .unwrap();
        m.add_mass(
            "m",
            fieldcraft_model::PointMass {
                target: fieldcraft_model::Target::Set("mass".into()),
                mass: Some(fieldcraft_model::Mass::Isotropic(1.0)),
                inertia: None,
            },
        )
        .unwrap();
        m.add_boundary_condition("hold", fieldcraft_model::BoundaryCondition::Fixed { target: fieldcraft_model::Target::Set("base".into()) })
            .unwrap();
        m.add_boundary_condition(
            "tip_yz",
            fieldcraft_model::BoundaryCondition::Displacement {
                target: fieldcraft_model::Target::Set("mass".into()),
                values: [None, Some(0.0), Some(0.0), None, None, None],
            },
        )
        .unwrap();
        let mut step = Step::new(
            "H",
            Procedure::Harmonic(Harmonic {
                start_hz: 1e-200,
                stop_hz: 1e-200,
                points: 1,
                spacing: fieldcraft_model::Spacing::Linear,
                damping: fieldcraft_model::Damping { structural: 0.02, ..Default::default() },
                phases: Vec::new(),
                method: HarmonicMethod::Modal(ModalHarmonic { modes: 1, min_hz: None, max_hz: None, damping_ratio: None, modal_damping: Vec::new() }),
                base_excitation: Some(fieldcraft_model::BaseExcitation {
                    kind: BaseExcitationKind::Acceleration,
                    vector: [1.0, 0.0, 0.0],
                    phase: 0.0,
                    output: BaseOutput::Total,
                }),
            }),
        );
        step.boundary_conditions.extend(["hold".into(), "tip_yz".into()]);
        m.add_step(step, None).unwrap();
        let err = solve_harmonic(&m, None, &HarmonicOptions::default(), &Limits::default()).unwrap_err().to_string();
        assert!(err.contains("not finite") && err.contains("ω ≈ 0"), "{err}");
    }
}
