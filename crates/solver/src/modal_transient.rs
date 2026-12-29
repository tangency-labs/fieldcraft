//! Transient response by modal superposition: the time history of a linear structure under loads
//! and base acceleration, from the modes of a solved frequency step.
//!
//! # Theory and references
//! - A. K. Chopra, *Dynamics of Structures*, 5th ed., Pearson, 2017: modal superposition of the
//!   response to loads and to ground motion, and time stepping by interpolation of the excitation.
//! - N. C. Nigam, P. C. Jennings, "Calculation of response spectra from strong-motion earthquake
//!   records", *Bull. Seismol. Soc. Am.* 59(2):909–922, 1969 (the exact step of an oscillator
//!   under an excitation that is linear over the step).
//! - C. Moler, C. Van Loan, "Nineteen dubious ways to compute the exponential of a matrix,
//!   twenty-five years later", *SIAM Rev.* 45(1):3–49, 2003 (scaling and squaring).
//!
//! With mass-normalized modes `φ_i` of angular frequency `ω_i` the displacement relative to the
//! base is `u(t) = Σ φ_i q_i(t)`, and each modal coordinate is an oscillator of its own:
//!
//! ```text
//! q̈_i + 2 ζ_i ω_i q̇_i + ω_i² q_i = Σ_l (φ_iᵀ F_l) a_l(t) − (Γ_i · ā) g(t)
//! ```
//!
//! with the loads `F_l` and their amplitudes `a_l`, the base acceleration `ā g(t)` and the
//! participation factors `Γ_i`. The structure starts at rest. Over an increment the right side is
//! taken as linear, and the oscillator's step is then exact for any increment, frequency and
//! damping, a rigid-body mode (`ω = 0`) included: it is the exponential of the 4 × 4 matrix of
//! `(q, q̇, p, Δp)`. The closed form of Nigam & Jennings is the same step, but its coefficients
//! cancel as `ω h → 0`.

use std::collections::BTreeSet;

use fieldcraft_fem::DofKind;
use fieldcraft_model::{Model, Step};
use fieldcraft_parallel as parallel;

use crate::analysis::{FrequencyResult, Mode};
use crate::psd::PsdDamping;
use crate::system::{Mesh, loads};
use crate::{Error, Limits, Result};

/// Most increments of one response.
pub const MAX_INCREMENTS: usize = 100_000;
/// Most nodes whose histories are kept.
pub const MAX_HISTORY_NODES: usize = 100;
/// Most numbers kept in the nodes' histories (ten per node and time).
const MAX_HISTORY_VALUES: usize = 2_000_000;
/// Most multiply-adds of the search for each node's largest displacement (three per node, mode and
/// time): minutes of work.
const MAX_PEAK_WORK: u64 = 2_000_000_000_000;
/// Largest phase `ω h` of one increment, over ten thousand periods: beyond it the
/// exponential's squarings have no accuracy left to give.
const MAX_PHASE: f64 = 65_536.0;
/// Terms of the exponential's Taylor series: at a norm of ½ the first one left out is
/// `0.5¹⁷ / 17! ≈ 2e-20`.
const TAYLOR_TERMS: u32 = 16;
/// Nodes per parallel block.
const NODE_TILE: usize = 64;

/// The base's acceleration: `acceleration`, times the model amplitude `amplitude` when there is
/// one (else constant from t = 0).
#[derive(Debug, Clone, PartialEq)]
pub struct BaseMotion {
    pub acceleration: [f64; 3],
    pub amplitude: Option<String>,
}

/// Inputs of a modal transient response (SI).
#[derive(Debug, Clone, PartialEq)]
pub struct ModalTransientInput {
    /// The model's loads that act, each by the amplitude it follows (else constant from t = 0).
    pub loads: BTreeSet<String>,
    pub base: Option<BaseMotion>,
    /// Critical damping ratios, each in [0, 1).
    pub damping: PsdDamping,
    pub duration: f64,
    /// The longest increment; it is shortened so that whole increments fill the duration.
    pub increment: f64,
    /// Superpose the first modes only.
    pub max_modes: Option<usize>,
    /// The nodes whose histories to keep.
    pub nodes: Vec<u32>,
}

/// A node's motion at each time of [`ModalTransientResult::times`].
#[derive(Debug, Clone, PartialEq)]
pub struct NodeHistory {
    pub node: u32,
    /// Relative to the base.
    pub displacement: Vec<[f64; 3]>,
    /// Relative to the base.
    pub velocity: Vec<[f64; 3]>,
    /// Absolute: the base's acceleration included.
    pub acceleration: Vec<[f64; 3]>,
}

/// The response of [`solve_modal_transient`].
#[derive(Debug, Clone, PartialEq)]
pub struct ModalTransientResult {
    pub step: String,
    pub modes_used: usize,
    /// The increment taken.
    pub increment: f64,
    /// Increments + 1 times, from 0 to the duration.
    pub times: Vec<f64>,
    pub nodes: Vec<u32>,
    /// Largest displacement magnitude of each node over the times, relative to the base.
    pub peak_displacement: Vec<f64>,
    /// The first time of each node's largest displacement.
    pub peak_time: Vec<f64>,
    /// The part of the structure's mass that the modes used carry along the base's acceleration.
    pub effective_mass_fraction: Option<f64>,
    pub histories: Vec<NodeHistory>,
    pub warnings: Vec<String>,
}

type Matrix4 = [[f64; 4]; 4];

fn product(a: &Matrix4, b: &Matrix4) -> Matrix4 {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..4).map(|k| a[i][k] * b[k][j]).sum()))
}

/// One increment `h` of `q̈ + 2ζω q̇ + ω² q = p(t)`, p linear over it.
struct Transition {
    /// The rows of `q` and `y` over the state `(q, y, p h², Δp h²)`, `y = q̇ h / scale`.
    rows: [[f64; 4]; 2],
    /// Keeps the matrix's norm of the order of `ω h`, not of its square.
    scale: f64,
}

impl Transition {
    fn new(omega: f64, zeta: f64, h: f64) -> Result<Transition> {
        let w = omega * h;
        if !(w.is_finite() && w <= MAX_PHASE) {
            return Err(Error::Invalid(format!(
                "the increment {h:e} s is far longer than the period of a mode at {:e} Hz; shorten it or use fewer modes",
                omega / (2.0 * std::f64::consts::PI)
            )));
        }
        let scale = w.max(1.0);
        let damping = 2.0 * zeta * w;
        let a: Matrix4 = [[0.0, scale, 0.0, 0.0], [-w * w / scale, -damping, 1.0 / scale, 0.0], [0.0, 0.0, 0.0, 1.0], [0.0; 4]];
        let mut norm = scale.max(w * w / scale + damping + 1.0 / scale);
        let mut squarings = 0i32;
        while norm > 0.5 {
            norm *= 0.5;
            squarings += 1;
        }
        let part = 0.5f64.powi(squarings);
        let a = a.map(|row| row.map(|v| v * part));
        let mut term: Matrix4 = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 }));
        let mut e = term;
        for k in 1..=TAYLOR_TERMS {
            term = product(&term, &a).map(|row| row.map(|v| v / f64::from(k)));
            for (row, added) in e.iter_mut().zip(&term) {
                for (x, v) in row.iter_mut().zip(added) {
                    *x += v;
                }
            }
        }
        for _ in 0..squarings {
            e = product(&e, &e);
        }
        Ok(Transition { rows: [e[0], e[1]], scale })
    }
}

/// The motion `[q, q̇, q̈]` of an oscillator from rest at each time of the sampled `force`.
fn oscillator(omega: f64, zeta: f64, h: f64, force: &[f64]) -> Result<Vec<[f64; 3]>> {
    let step = Transition::new(omega, zeta, h)?;
    let (h2, per_time) = (h * h, step.scale / h);
    let mut state = [0.0f64; 2];
    let mut out = Vec::with_capacity(force.len());
    let motion = |s: [f64; 2], p: f64| {
        let v = s[1] * per_time;
        [s[0], v, p - 2.0 * zeta * omega * v - omega * omega * s[0]]
    };
    out.extend(force.first().map(|p| motion(state, *p)));
    for w in force.windows(2) {
        let (p0, p1) = (w[0], w[1]);
        let full = [state[0], state[1], p0 * h2, (p1 - p0) * h2];
        state = step.rows.map(|row| row.iter().zip(&full).map(|(a, b)| a * b).sum());
        out.push(motion(state, p1));
    }
    if out.iter().flatten().any(|v| !v.is_finite()) {
        return Err(Error::Invalid("the modal response is not finite: check the size of the loads and of the base acceleration".into()));
    }
    Ok(out)
}

/// A mode's whole vector on the mesh's degrees of freedom: the inverse of the split into nodes'
/// translations, nodes' rotations and reference points.
fn full_shape(mode: &Mode, mesh: &Mesh) -> Vec<f64> {
    let mut full = vec![0.0; mesh.dofs()];
    let mut put = |slot: usize, c: usize, v: f64| {
        if let Some(x) = DofKind::from_direction(c).and_then(|k| mesh.layout.dof(slot, k)).and_then(|d| full.get_mut(d)) {
            *x = v;
        }
    };
    for (n, (u, r)) in mode.shape.iter().zip(&mode.rotation).enumerate() {
        for (c, v) in u.iter().chain(r).enumerate() {
            put(n, c, *v);
        }
    }
    for (k, six) in mode.point_shape.iter().enumerate() {
        for (c, v) in six.iter().enumerate() {
            put(mesh.layout.point_slot(k), c, *v);
        }
    }
    full
}

/// Whole increments that fill the duration, at most `increment` long.
fn increments(duration: f64, increment: f64) -> Result<usize> {
    for (name, v) in [("duration", duration), ("increment", increment)] {
        if !(v.is_finite() && v > 0.0) {
            return Err(Error::Invalid(format!("the {name} must be positive, got {v}")));
        }
    }
    let ratio = duration / increment;
    if !(ratio <= MAX_INCREMENTS as f64) {
        return Err(Error::Limit(format!("{duration} s in increments of {increment} s takes more than {MAX_INCREMENTS} increments")));
    }
    // A duration that is a whole number of increments up to round-off takes that many.
    let whole = ratio.round();
    let n = if (ratio - whole).abs() < 1e-5 { whole } else { ratio.ceil() };
    Ok((n as usize).max(1))
}

/// What excites the modes: per source, its strength on each mode and its time function sampled at
/// the times.
struct Source {
    name: String,
    strength: Vec<f64>,
    factors: Vec<f64>,
}

/// The transient response of `freq`'s modes to `input`, from rest.
pub fn solve_modal_transient(model: &Model, freq: &FrequencyResult, input: &ModalTransientInput, limits: &Limits) -> Result<ModalTransientResult> {
    fieldcraft_model::progress::check()?;
    let count = input.max_modes.unwrap_or(freq.modes.len()).min(freq.modes.len());
    let modes = freq.modes.get(..count).unwrap_or_default();
    if modes.is_empty() {
        return Err(Error::Invalid("there are no modes to superpose".into()));
    }
    if input.loads.is_empty() && input.base.is_none() {
        return Err(Error::Invalid("nothing excites the structure: give loads, a base acceleration or both".into()));
    }
    let n = increments(input.duration, input.increment)?;
    let h = input.duration / n as f64;
    let samples = n + 1;
    if input.nodes.len() > MAX_HISTORY_NODES {
        return Err(Error::Limit(format!("{} nodes' histories; at most {MAX_HISTORY_NODES} are kept", input.nodes.len())));
    }
    if input.nodes.len().saturating_mul(samples).saturating_mul(10) > MAX_HISTORY_VALUES {
        return Err(Error::Limit(format!(
            "the histories of {} nodes at {samples} times keep more than {MAX_HISTORY_VALUES} values; ask for fewer nodes or a longer increment",
            input.nodes.len()
        )));
    }
    let modal_values = count.saturating_mul(samples).saturating_mul(3);
    if modal_values > limits.max_result_values {
        return Err(Error::Limit(format!(
            "{count} modes at {samples} times keep {modal_values} values; the limit is {} (use fewer modes via max_modes, a longer increment, or raise max_result_values)",
            limits.max_result_values
        )));
    }
    let work = (modal_values as u64).saturating_mul(freq.nodes.len() as u64);
    if work > MAX_PEAK_WORK {
        return Err(Error::Limit(format!(
            "{count} modes at {samples} times and {} nodes take {work} multiplications; the limit is {MAX_PEAK_WORK} (use fewer modes via max_modes or a longer increment)",
            freq.nodes.len()
        )));
    }
    let times: Vec<f64> = (0..samples).map(|i| i as f64 * h).collect();
    let mut warnings = Vec::new();

    let mut sources = Vec::new();
    if !input.loads.is_empty() {
        let resolved = model.resolve()?;
        let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
        if mesh.labels != freq.nodes || modes.iter().any(|m| m.point_shape.len() != mesh.points.len()) {
            return Err(Error::Invalid("the model's nodes differ from the frequency result's: solve the frequency step again".into()));
        }
        let step = model.step(&freq.step).ok_or_else(|| Error::Invalid(format!("step `{}` does not exist", freq.step)))?;
        let shapes: Vec<Vec<f64>> = modes.iter().map(|m| full_shape(m, &mesh)).collect();
        // Every degree of freedom takes a force: one that no mode moves does no work.
        let active = vec![true; mesh.dofs()];
        // Each load keeps one factor per sample, so the loads count against the store too.
        let factors = input.loads.len().saturating_mul(samples);
        if factors > limits.max_result_values {
            return Err(Error::Limit(format!(
                "{} loads at {samples} times keep {factors} factors; the limit is {} (use fewer loads, a longer increment, or raise max_result_values)",
                input.loads.len(),
                limits.max_result_values
            )));
        }
        for name in &input.loads {
            fieldcraft_model::progress::check()?;
            let load = model.load(name).ok_or_else(|| Error::Invalid(format!("load `{name}` does not exist")))?;
            if load.is_temperature() {
                return Err(Error::NotSupported(format!("temperature load `{name}` in a modal transient response")));
            }
            let one = Step { loads: BTreeSet::from([name.clone()]), ..step.clone() };
            let f = loads(model, &resolved, &mesh, &one, &active)?;
            let strength = shapes.iter().map(|s| s.iter().zip(&f).map(|(a, b)| a * b).sum()).collect();
            let amplitude = model.amplitude_of_load(name);
            let factors = times.iter().map(|t| amplitude.map_or(1.0, |a| a.value(*t))).collect();
            sources.push(Source { name: format!("load `{name}`"), strength, factors });
        }
    }
    let mut base_acceleration = Vec::new();
    let mut effective_mass_fraction = None;
    if let Some(base) = &input.base {
        let a = base.acceleration;
        let square: f64 = a.iter().map(|v| v * v).sum();
        if !(square.is_finite() && square > 0.0) {
            return Err(Error::Invalid("the base acceleration must be finite and not zero".into()));
        }
        let amplitude = match &base.amplitude {
            Some(name) => Some(model.amplitudes().get(name).ok_or_else(|| Error::Invalid(format!("amplitude `{name}` does not exist")))?),
            None => None,
        };
        let factors: Vec<f64> = times.iter().map(|t| amplitude.map_or(1.0, |g| g.value(*t))).collect();
        let along = |m: &Mode| -> f64 { m.participation.iter().zip(&a).map(|(g, x)| g * x).sum() };
        let total: f64 = freq.total_mass_axis.iter().zip(&a).map(|(m, x)| m * x * x).sum();
        if total > 0.0 {
            effective_mass_fraction = Some(modes.iter().map(|m| along(m).powi(2)).sum::<f64>() / total);
        }
        base_acceleration = factors.iter().map(|g| a.map(|x| x * g)).collect();
        sources.push(Source { name: "the base acceleration".into(), strength: modes.iter().map(|m| -along(m)).collect(), factors });
    }
    for s in &sources {
        if s.strength.iter().all(|v| *v == 0.0) {
            warnings.push(format!("{} excites none of the modes", s.name));
        }
    }

    let two_pi = 2.0 * std::f64::consts::PI;
    let mut highest = 0.0f64;
    let mut motions = Vec::with_capacity(count);
    for (i, mode) in modes.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        let zeta = match &input.damping {
            PsdDamping::Uniform(z) => *z,
            PsdDamping::PerMode(zs) => {
                zs.get(i).copied().ok_or_else(|| Error::Invalid(format!("modal_damping has {} entries, need at least {count}", zs.len())))?
            }
        };
        if !(0.0..1.0).contains(&zeta) {
            return Err(Error::Invalid(format!("a modal damping ratio is at least 0 and below 1, got {zeta}")));
        }
        highest = highest.max(mode.frequency);
        let force: Vec<f64> = (0..samples)
            .map(|t| sources.iter().map(|s| s.strength.get(i).copied().unwrap_or(0.0) * s.factors.get(t).copied().unwrap_or(0.0)).sum())
            .collect();
        motions.push(oscillator(two_pi * mode.frequency, zeta, h, &force)?);
    }
    if highest * h > 0.1 {
        warnings.push(format!(
            "the increment {h:.3e} s is longer than a tenth of the shortest period used, {:.3e} s: the step is exact for a load that is linear over it, but peaks between the times are missed",
            1.0 / highest
        ));
    }

    // The largest displacement of each node. The modal coordinates lie time by time, so that a
    // time's sum over the modes reads them in order.
    let coordinates: Vec<f64> = (0..samples).flat_map(|t| motions.iter().map(move |m| m.get(t).map_or(0.0, |x| x[0]))).collect();
    let progress = fieldcraft_model::progress::current();
    let node_count = freq.nodes.len();
    let peaks = parallel::map_grained(node_count, NODE_TILE, |node| -> Result<(f64, f64)> {
        if let Some(p) = &progress {
            p.check()?;
        }
        let shape: Vec<[f64; 3]> = modes.iter().map(|m| m.shape.get(node).copied().unwrap_or_default()).collect();
        let (mut largest, mut when) = (0.0f64, 0.0f64);
        for (q, t) in coordinates.chunks_exact(count).zip(&times) {
            let mut u = [0.0f64; 3];
            for (s, x) in shape.iter().zip(q) {
                u[0] += s[0] * x;
                u[1] += s[1] * x;
                u[2] += s[2] * x;
            }
            let square = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
            if square > largest {
                (largest, when) = (square, *t);
            }
        }
        Ok((largest.sqrt(), when))
    });
    let (mut peak_displacement, mut peak_time) = (Vec::with_capacity(node_count), Vec::with_capacity(node_count));
    for p in peaks {
        let (u, t) = p?;
        peak_displacement.push(u);
        peak_time.push(t);
    }

    let mut histories = Vec::with_capacity(input.nodes.len());
    for &label in &input.nodes {
        fieldcraft_model::progress::check()?;
        let node = freq.nodes.binary_search(&label).map_err(|_| Error::Invalid(format!("node {label} is not in step `{}`", freq.step)))?;
        let mut parts: [Vec<[f64; 3]>; 3] = std::array::from_fn(|_| vec![[0.0; 3]; samples]);
        for (mode, motion) in modes.iter().zip(&motions) {
            let shape = mode.shape.get(node).copied().unwrap_or_default();
            for (which, part) in parts.iter_mut().enumerate() {
                for (sum, m) in part.iter_mut().zip(motion) {
                    for (x, s) in sum.iter_mut().zip(shape) {
                        *x += s * m[which];
                    }
                }
            }
        }
        let [displacement, velocity, mut acceleration] = parts;
        for (sum, base) in acceleration.iter_mut().zip(&base_acceleration) {
            for (x, b) in sum.iter_mut().zip(base) {
                *x += b;
            }
        }
        histories.push(NodeHistory { node: label, displacement, velocity, acceleration });
    }

    Ok(ModalTransientResult {
        step: freq.step.clone(),
        modes_used: count,
        increment: h,
        times,
        nodes: freq.nodes.clone(),
        peak_displacement,
        peak_time,
        effective_mass_fraction,
        histories,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An oscillator from rest under a ramp `p = r t` has, with `ω_d = ω √(1 − ζ²)`,
    /// `q = (r/ω²) [t − 2ζ/ω + e^{−ζωt} (2ζ/ω cos ω_d t + (2ζ² − 1)/ω_d sin ω_d t)]`: exact at every
    /// time whatever the increment, from a small part of a period to several periods.
    #[test]
    fn a_ramp_is_exact_at_any_increment() {
        let (omega, rate) = (7.0f64, 3.0);
        for zeta in [0.0f64, 0.05, 0.9] {
            for h in [1e-4, 0.03, 0.4, 2.5] {
                let force: Vec<f64> = (0..=40).map(|i| rate * h * f64::from(i)).collect();
                let got = oscillator(omega, zeta, h, &force).unwrap();
                let wd = omega * (1.0 - zeta * zeta).sqrt();
                let last = 40.0 * h;
                for (i, m) in got.iter().enumerate() {
                    let t = h * i as f64;
                    let decay = (-zeta * omega * t).exp();
                    let bracket =
                        t - 2.0 * zeta / omega + decay * (2.0 * zeta / omega * (wd * t).cos() + (2.0 * zeta * zeta - 1.0) / wd * (wd * t).sin());
                    let want = rate / (omega * omega) * bracket;
                    let size = rate * last / (omega * omega);
                    assert!((m[0] - want).abs() < 1e-11 * size, "ζ {zeta}, h {h}, t {t}: {} against {want}", m[0]);
                    assert!((m[2] + 2.0 * zeta * omega * m[1] + omega * omega * m[0] - rate * t).abs() < 1e-9 * rate * last.max(1.0));
                }
            }
        }
    }

    /// A rigid-body mode under a constant force moves by `p t² / 2`, and a mode so slow that the
    /// closed-form coefficients would cancel follows it as closely as its frequency lets it.
    #[test]
    fn rigid_and_nearly_rigid_modes_accelerate_uniformly() {
        let (h, p) = (0.01, 2.0);
        for omega in [0.0, 1e-5] {
            let got = oscillator(omega, 0.02, h, &[p; 101]).unwrap();
            for (i, m) in got.iter().enumerate() {
                let t = h * i as f64;
                assert!((m[0] - 0.5 * p * t * t).abs() < 1e-6, "ω {omega}, t {t}: {}", m[0]);
                assert!((m[1] - p * t).abs() < 1e-6, "ω {omega}, t {t}: {}", m[1]);
            }
        }
    }

    #[test]
    fn increments_fill_the_duration_and_are_capped() {
        assert_eq!(increments(1.0, 0.1).unwrap(), 10);
        assert_eq!(increments(1.0, 0.3).unwrap(), 4);
        assert_eq!(increments(0.1, 5.0).unwrap(), 1);
        for (duration, increment) in [(0.0, 0.1), (1.0, 0.0), (f64::NAN, 1.0), (1.0, f64::INFINITY), (1.0, 1e-30), (-1.0, 0.1)] {
            assert!(increments(duration, increment).is_err(), "{duration} {increment}");
        }
        assert!(oscillator(1e300, 0.1, 1.0, &[0.0, 1.0]).is_err());
        assert!(oscillator(f64::NAN, 0.1, 1.0, &[0.0, 1.0]).is_err());
    }
}
