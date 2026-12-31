//! Direct steady-state harmonic response of a harmonic step.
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
//! freedom, §11.2 for Rayleigh damping; Bathe, *Finite Element Procedures*, 2nd ed., 2014, §9.3.3
//! for the direct solution of the frequency response). U = X + iY: X is the response at phase 0
//! (in step with cos ωt), Y the one in step with −sin ωt; the amplitude of component j is
//! |U_j| and its phase atan2(Y_j, X_j), so u_j(t) = |U_j| cos(ωt + atan2(Y_j, X_j)).
//!
//! The matrix is complex symmetric (A = Aᵀ, never Hermitian) and indefinite above the first
//! natural frequency, so each frequency is factored by the complex-symmetric LDLᵀ
//! ([`crate::ldlt`]) on one symbolic factorization for the whole sweep: K, M and C are reduced on
//! one pattern ([`crate::constraints::Reduction::reduce`] keeps its structural zeros), so every
//! frequency's matrix has the same structure. An undamped model's response is unbounded near
//! each natural frequency, which the result warns of ([`UNDAMPED`]); only a frequency within
//! round-off of one makes the matrix singular, and the error then names the frequency.
//!
//! Each solution is refined against the assembled matrix ([`crate::ldlt::LdltFactor::solve_refined`],
//! at most [`REFINEMENT_STEPS`] steps) and its normwise relative backward error checked: above
//! [`MAX_BACKWARD_ERROR`] the frequency is refused as not converged, naming the error, and above
//! [`REPORTED_BACKWARD_ERROR`] (far above round-off) the result warns of the worst one of the
//! sweep. A sound solve is at round-off (about 1e-16) and warns of nothing.
//!
//! A sweep whose points lie on both sides of a resonance can step over its peak. The result
//! warns of it, from the driving response c = Fᴴ U of the points on both sides. Near one mode, of
//! natural frequency ω_r and damping ratios ζ (viscous) and η (structural),
//!
//! ```text
//! c = A / (ω_r² − ω² + i (η ω_r² + 2 ζ ω_r ω))
//! ```
//!
//! with a real A > 0, the square of the mode's share of the load (Craig & Kurdila, §11.2; D. J.
//! Ewins, *Modal Testing: Theory, Practice and Application*, 2nd ed., 2000, §2.7). So Re 1/c is
//! linear in ω² and Im 1/c in ω, and two points give all of it: A = (ω₂² − ω₁²) / Re(1/c₁ − 1/c₂),
//! ω_r² = ω₁² + A Re 1/c₁, and the damping term between the points. |c| of that mode between the
//! points is then known. An antiresonance has A < 0, and a damping too heavy for a peak has none.
//! What the other modes add to c spoils the fit. It shows when the damping term is negative at
//! ω = 0 or falls with ω, which no η or ζ gives; without damping nothing shows it. The warning then
//! names the interval only. A mode whose own response at rest is smaller than what the others add
//! can go unnoticed.
//!
//! The boundary conditions hold their degrees of freedom at zero; a nonzero prescribed motion
//! (base excitation) is refused as not supported yet. Every number is computed in an order fixed
//! by the model (assembly in label order, the factor's fixed operation order), so the result is
//! the same bit for bit on any number of threads.

use std::collections::BTreeSet;

use fieldcraft_fem::DofKind;
use fieldcraft_model::{Harmonic, Load, Model, Procedure, Resolved, Step};
use num_complex::Complex64;
use serde::{Deserialize, Serialize};

use crate::analysis::{Assembled, MassKind, Setup, Stats, assemble, budget, factor_error, pattern, reduction, split};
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

/// How much higher than both points beside it a resonance between them must be to be worth a
/// warning. A choice: a peak lower than that is within what a sweep of ordinary spacing rounds off.
const MISSED: f64 = 1.05;

/// The resonances a warning lists.
const LISTED: usize = 5;

/// Newton steps to the peak of one mode's response, from its natural frequency.
const PEAK_STEPS: usize = 20;

/// A resonance between two neighbouring points of a sweep.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Missed {
    /// The frequencies of the two points, the lower first.
    between: [f64; 2],
    /// Its frequency and how many times the larger response beside it. `None` when the two points do
    /// not fit one mode, or have no damping to tell.
    peak: Option<(f64, f64)>,
}

/// The resonances between neighbouring points of a sweep, from its angular frequencies and driving
/// responses Fᴴ U (see the module documentation).
fn missed_resonances(points: &[(f64, Complex64)]) -> Vec<Missed> {
    points
        .windows(2)
        .filter_map(|pair| {
            let [mut p, mut q] = *pair else { return None };
            if p.0 > q.0 {
                std::mem::swap(&mut p, &mut q);
            }
            let ((w1, c1), (w2, c2)) = (p, q);
            // Scaled first, so that no size of the load over- or underflows.
            let scale = c1.l1_norm().max(c2.l1_norm());
            let (y1, y2) = ((c1 / scale).inv(), (c2 / scale).inv());
            let share = (w2 * w2 - w1 * w1) / (y1.re - y2.re);
            let natural = w1 * w1 + share * y1.re;
            if !(share > 0.0 && natural > 0.0) {
                return None;
            }
            // The damping term a + b ω, and |A / c|² = (ω_r² − ω²)² + (a + b ω)², least at the peak.
            let b = share * (y2.im - y1.im) / (w2 - w1);
            let a = share * y1.im - b * w1;
            let size = |w: f64| (natural - w * w).powi(2) + (a + b * w).powi(2);
            // Damping moves the peak below the natural frequency, which may lie past the points.
            let mut peak = natural.sqrt().clamp(w1, w2);
            for _ in 0..PEAK_STEPS {
                let slope = -4.0 * peak * (natural - peak * peak) + 2.0 * b * (a + b * peak);
                let bend = 12.0 * peak * peak - 4.0 * natural + 2.0 * b * b;
                let next = (peak - slope / bend).clamp(w1, w2);
                if !(size(next) < size(peak)) {
                    break;
                }
                peak = next;
            }
            let factor = (size(w1).min(size(w2)) / size(peak)).sqrt();
            let two_pi = 2.0 * std::f64::consts::PI;
            // Damping that is negative at rest or falls with ω, beyond the accuracy asked for, is
            // not one mode's.
            let least = -(MISSED - 1.0) * (a + b * w1).abs().max((a + b * w2).abs());
            let one_mode = least < 0.0 && a >= least && b * w2 >= least;
            (peak > w1 && peak < w2 && factor > MISSED)
                .then(|| Missed { between: [w1 / two_pi, w2 / two_pi], peak: one_mode.then_some((peak / two_pi, factor)) })
        })
        .collect()
}

/// The warning about the resonances a sweep steps over.
fn missed_warning(missed: &[Missed]) -> Option<String> {
    let (first, rest) = missed.split_first()?;
    // Four digits: the frequency is an estimate.
    let hz = |f: f64| {
        let digits = (3.0 - libm::log10(f.max(f64::MIN_POSITIVE)).floor()).clamp(0.0, 12.0) as usize;
        if (1e-3..1e9).contains(&f) { format!("{f:.digits$} Hz") } else { format!("{f:.3e} Hz") } // unit-factors: where digits read better than a power of ten
    };
    let one = |m: &Missed| match m.peak {
        Some((f, factor)) => format!("near {} (about {factor:.1} times the response at the points beside it)", hz(f)),
        None => format!("between {} and {}", hz(m.between[0]), hz(m.between[1])),
    };
    let mut near = one(first);
    for m in rest.iter().take(LISTED - 1) {
        near.push_str(", ");
        near.push_str(&one(m));
    }
    if missed.len() > LISTED {
        near.push_str(&format!(" and {} more", missed.len() - LISTED));
    }
    Some(format!(
        "the sweep steps over a resonance {near}: the response there is higher than at the points on both sides, so that peak is not in the results, and the largest response reported may be too low. Use more points, or a second step over a narrow range around it"
    ))
}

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
    crate::system::refuse_contact(model, "harmonic")?;
    if let Some(name) = step.loads.iter().find(|n| model.load(n).is_some_and(Load::is_temperature)) {
        return Err(Error::NotSupported(format!(
            "temperature load `{name}` in a harmonic step: a temperature that varies harmonically is not supported yet"
        )));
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
            "a prescribed motion (up to {prescribed:e}) in a harmonic step: base excitation is not supported yet; the boundary conditions of a harmonic step hold at zero"
        )));
    }
    if red.neq() == 0 {
        return Err(Error::Invalid("every degree of freedom is held; nothing responds".into()));
    }
    let (f_re, f_im) = phased_loads(model, &resolved, &mesh, step, harmonic, &red.active)?;
    let Assembled { k, m } = assemble(&mesh, &graph, Some(options.mass))?;
    let m = m.ok_or_else(|| Error::Internal("mass matrix".into()))?;
    let mut c = graph.zero_matrix(&mesh.layout);
    mesh.discrete.add_damping(&mut c)?;
    fieldcraft_model::progress::check()?;
    let (q_re, q_im) = (red.rhs(&f_re, &k), red.rhs(&f_im, &k));
    let [kff, mff, cff] = red.reduce([&k, &m, &c])?;
    drop((k, m, c));
    if [&mff, &cff].iter().any(|x| x.ptr != kff.ptr || x.idx != kff.idx) {
        return Err(Error::Internal("the stiffness, mass and damping patterns differ".into()));
    }
    let (ku, mu, cu) = (UpperColumns::from_symmetric(&kff), UpperColumns::from_symmetric(&mff), UpperColumns::from_symmetric(&cff));
    // Without damping the response grows without bound towards each natural frequency; only a
    // frequency within round-off of one makes the matrix singular and is refused.
    let undamped = harmonic.damping.is_undamped() && cu.val.iter().all(|v| *v == 0.0);
    if undamped {
        warnings.push(UNDAMPED.to_string());
    }
    // One symbolic factorization for the sweep; a complex entry is two values, so it counts
    // twice against the factor's entry limit.
    let symbolic = Symbolic::new(&ku, limits.max_factor_entries / 2).map_err(|e| match e {
        FactorError::TooLarge { entries, .. } => Error::factor_limit(entries.saturating_mul(2), limits.max_factor_entries),
        e => factor_error(e, &mesh, &red),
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
    let mut driving = Vec::with_capacity(frequencies.len());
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
            FactorError::Singular { column } => resonance(f, column, &mesh, &red),
            e => factor_error(e, &mesh, &red),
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
        driving.push((omega, rhs.iter().zip(&u).map(|(f, u)| f.conj() * u).sum::<Complex64>()));
        let re: Vec<f64> = u.iter().map(|x| x.re).collect();
        let im: Vec<f64> = u.iter().map(|x| x.im).collect();
        let (displacement, rotation, point_motion) = split(&red.expand(&re, false), &mesh);
        let (displacement_imag, rotation_imag, point_motion_imag) = split(&red.expand(&im, false), &mesh);
        let (rotation, rotation_imag) = if rotations { (rotation, rotation_imag) } else { (Vec::new(), Vec::new()) };
        frames.push(HarmonicFrame { frequency: f, displacement, displacement_imag, rotation, rotation_imag, point_motion, point_motion_imag });
        fieldcraft_model::progress::count((i + 1) as f64);
    }
    warnings.extend(refined_warning(worst));
    warnings.extend(missed_warning(&missed_resonances(&driving)));
    Ok(HarmonicResult {
        step: step.name.clone(),
        nodes: mesh.labels.clone(),
        reference_points: mesh.points.iter().map(|p| (p.name.clone(), p.label)).collect(),
        frames,
        stats: Stats { dofs: mesh.dofs(), equations: red.neq(), factor_entries: symbolic.entries, lanczos_vectors: 0 },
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

    /// One mode at 10 rad/s with a constant beside it, what modes far above or (negative) far below add.
    /// Wherever the two points lie, a warning comes only where the response between them is higher
    /// than at both. With up to three quarters of the mode's own at rest it is never lost where that is twice as high; beside
    /// one several times as large it can be, as the module documentation says.
    #[test]
    fn the_rest_of_the_modes_make_no_resonance_of_their_own() {
        let c = |w: f64, rest: f64| Complex64::new(100.0 - w * w, 0.4 * w).inv() + rest;
        let (mut quiet, mut peaks) = (0, 0);
        for step in -40..=40 {
            let rest = 0.0025 * f64::from(step);
            for from in 1..30 {
                for width in 1..12 {
                    let (w1, w2) = (0.7 * f64::from(from), 0.7 * f64::from(from) + 0.45 * f64::from(width));
                    let ends = c(w1, rest).norm().max(c(w2, rest).norm());
                    let inside = (1..400).map(|k| c(w1 + (w2 - w1) * f64::from(k) / 400.0, rest).norm()).fold(0.0, f64::max);
                    let said = !missed_resonances(&[(w1, c(w1, rest)), (w2, c(w2, rest))]).is_empty();
                    if inside <= ends {
                        quiet += 1;
                        assert!(!said, "{w1} to {w2} with {rest}: no peak between them");
                    } else if inside > 2.0 * ends && rest.abs() < 0.0076 {
                        peaks += 1;
                        assert!(said, "{w1} to {w2} with {rest}: {} times higher between them", inside / ends);
                    }
                }
            }
        }
        assert!(quiet > 10_000 && peaks > 200, "{quiet} {peaks}");
    }

    /// One mode with a stiff spring of its own beside it, c = 1/(100 − ω² + 0.1 i ω) + 0.003: the
    /// resonance is at 10 rad/s, but the two points do not fit one mode, so no frequency is named.
    /// Without the spring they do: 1/c has the peak at √(100 − 0.1²/2) rad/s.
    #[test]
    fn a_resonance_that_other_modes_blur_is_named_by_its_interval() {
        let two_pi = 2.0 * std::f64::consts::PI;
        let points = |rest: f64| [2.0, 20.0].map(|w: f64| (w, Complex64::new(100.0 - w * w, 0.1 * w).inv() + rest));
        let found = missed_resonances(&points(0.003));
        assert_eq!(found, [Missed { between: [2.0 / two_pi, 20.0 / two_pi], peak: None }]);
        let w = missed_warning(&found).unwrap_or_default();
        assert!(w.contains("a resonance between 0.3183 Hz and 3.183 Hz:") && !w.contains("times"), "{w}");
        let undamped = [2.0, 20.0].map(|w: f64| (w, Complex64::new(100.0 - w * w, 0.0).inv() + 0.003));
        assert_eq!(missed_resonances(&undamped), found);
        let alone = missed_resonances(&points(0.0));
        let (f, _) = alone[0].peak.unwrap();
        assert!((f * two_pi - 99.995_f64.sqrt()).abs() < 1e-9, "{f}");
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
}
