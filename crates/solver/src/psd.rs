//! Base-excited random vibration (power spectral density, PSD) response by modal superposition.
//!
//! Computes 1σ and 3σ root-mean-square (RMS) relative displacements and nodal stresses
//! (components and von Mises) for a structure subjected to stationary Gaussian base acceleration
//! described by a one-sided power spectral density `S_a(f)`.
//!
//! # Theory and references
//! - S. H. Crandall, W. D. Mark, *Random Vibration in Mechanical Systems*, Academic Press, 1963.
//! - J. W. Miles, "On structural fatigue under random loading", *J. Aeronaut. Sci.*
//!   21(11):753–762, 1954 (closed-form SDOF white-noise response
//!   `x_rms = sqrt(π f_n S_0 / (4 ζ (2π f_n)⁴))`).
//! - A. K. Chopra, *Dynamics of Structures*, 5th ed., Pearson, 2017, §13.2 (modal participation).
//! - D. J. Segalman, C. W. Fulcher, G. M. Reese, R. V. Field, "An efficient method for
//!   calculating RMS von Mises stress in a random vibration environment", *J. Sound Vib.*
//!   230(2):393–410, 2000 (`E[σ_vM²] = tr(A C_σ)` with full cross-modal correlation `C_q,ij`).
//!
//! For unit base-excitation direction `e`, each elastic mode `i` with angular frequency
//! `ω_i = 2π f_i`, critical damping ratio `ζ_i`, and directional participation factor
//! `Γ_i = e · [Γ_x, Γ_y, Γ_z]` has relative-displacement frequency response
//! `H_i(ω) = 1 / (ω_i² − ω² + 2 i ζ_i ω_i ω)`. The modal response covariance matrix is
//!
//! ```text
//! C_q,ij = Γ_i Γ_j ∫ Re[H_i(f) H_j*(f)] S_a(f) df
//! ```
//!
//! integrated with 8-point Gauss–Legendre quadrature over a resonant-clustered frequency grid
//! refined around every modal frequency `f_i` at multiples of the half-power bandwidth `ζ_i f_i`.

use fieldcraft_fem::DofSet;
use fieldcraft_fem::element::{ElementType, Extrapolation, extrapolation};
use fieldcraft_fem::quadrature::Rule;
use fieldcraft_model::Model;
use fieldcraft_parallel as parallel;

use crate::analysis::{FrequencyResult, GRAIN};
use crate::system::{Mesh, Section, StructuralKernel, kind_spread};
use crate::{Error, Limits, Result};

/// Maximum number of frequency–PSD pairs accepted in one input spectrum.
pub const MAX_PSD_POINTS: usize = 10_000;

/// Maximum number of quadrature sub-intervals (guards against hostile resonance counts).
const MAX_SUBINTERVALS: usize = 16_384;

/// A mode is a rigid-body mode when its eigenvalue `λ ≤ TOLERANCE · λ_max` of the modes found:
/// the eigensolver accepts a Ritz pair at a relative residual of `TOLERANCE`, so a zero
/// eigenvalue is only resolved to that fraction of the largest one.
fn is_rigid_mode(frequency: f64, highest: f64) -> bool {
    !(frequency.is_finite() && frequency > 0.0 && frequency * frequency > crate::analysis::TOLERANCE * highest * highest)
}

/// Relative tolerance for deduplicating frequency grid breakpoints.
const FREQ_DEDUP_TOL: f64 = 1e-12; // unit-factors: relative frequency deduplication tolerance

/// The part of the mass along the direction the modes are to move, below which what they leave out
/// is looked at: the rule for modal analysis under earthquakes, EN 1998-1:2004 (Eurocode 8),
/// §4.3.3.3.1, taken over for a random base motion, which excites the modes the same way.
const ENOUGH_MASS: f64 = 0.9;

/// The weakest vibration half of all people can just feel, a peak of 0.015 m/s² (ISO 2631-1:1997,
/// Annex C.3), as the RMS of a sine.
const PERCEPTIBLE: f64 = 0.015 / std::f64::consts::SQRT_2;

/// One-third-octave frequency ratio `2^(1/3)` (IEC 61260 / ANSI S1.11): wide off-resonant gaps
/// are subdivided geometrically so no sub-interval spans more than one-third of an octave, keeping
/// 8-point Gauss–Legendre quadrature error well below `1e-10` on power-law PSDs and smooth tails.
const ONE_THIRD_OCTAVE: f64 = 1.259_921_049_894_873_2;

/// Cap on one-third-octave subdivisions inserted in a single gap (`64 / 3 ≈ 21.3` octaves, or
/// ~6.4 frequency decades, covering any physical structural spectrum while preventing runaway
/// allocations on hostile multi-hundred-decade gaps).
const MAX_SUBDIVISIONS_PER_GAP: usize = 64;

/// Fixed node tile size for parallel modal superposition (chosen so work partitioning does not
/// depend on thread count and cancellation is checked once per tile).
const NODE_TILE: usize = 256;

/// Sub-tile size inside each parallel tile so the four `t_i` stress accumulators
/// (`4 * 64 * 6 * 8 = 12 KiB`) plus the active source mode slice (`3 KiB`, `15 KiB` total;
/// half as much for 3-component displacements) stay L1d-resident.
const SUB_TILE: usize = 64;

/// Interpolation law between adjacent tabulated PSD breakpoints.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PsdInterpolation {
    /// Power-law (`log-log`) interpolation between positive breakpoints, falling back to linear
    /// on segments touching zero.
    #[default]
    LogLog,
    /// Piecewise linear interpolation in `(f, S_a)`.
    Linear,
}

/// Modal critical damping ratio specification (`0 < ζ < 1`).
#[derive(Debug, Clone, PartialEq)]
pub enum PsdDamping {
    /// One constant damping ratio applied to every elastic mode.
    Uniform(f64),
    /// Per-mode damping ratios (one per mode in the frequency result, or per included mode).
    PerMode(Vec<f64>),
}

/// Inputs to a base-excited random vibration (PSD) analysis (all values in SI).
#[derive(Debug, Clone, PartialEq)]
pub struct PsdInput {
    /// Base-excitation direction vector (normalized internally; must be finite and non-zero).
    pub direction: [f64; 3],
    /// Critical modal damping ratio(s) `ζ ∈ (0, 1)`.
    pub damping: PsdDamping,
    /// One-sided base-acceleration PSD table `[frequency_hz, psd_si]` in `[Hz, (m/s²)²/Hz]`,
    /// strictly ascending in frequency.
    pub table: Vec<[f64; 2]>,
    /// Interpolation between breakpoints.
    pub interpolation: PsdInterpolation,
    /// Optional cap on the number of modes from the frequency result to superpose.
    pub max_modes: Option<usize>,
}

/// Result of a base-excited random vibration (PSD) analysis.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct PsdResult {
    pub step: String,
    pub nodes: Vec<u32>,
    /// Normalized base-excitation direction `[ex, ey, ez]`.
    pub direction: [f64; 3],
    /// Number of elastic modes included in the superposition.
    pub modes_used: usize,
    /// Input base RMS acceleration `√(∫ S_a(f) df)` in SI (`m/s²`).
    pub input_rms_acceleration: f64,
    /// 1σ nodal RMS relative displacement `[ux, uy, uz]` in SI (`m`).
    pub displacement_1sigma: Vec<[f64; 3]>,
    /// 3σ nodal RMS relative displacement `[ux, uy, uz]` in SI (`m`).
    pub displacement_3sigma: Vec<[f64; 3]>,
    /// 1σ nodal RMS resultant displacement magnitude `√(u_x² + u_y² + u_z²)` in SI (`m`).
    pub displacement_mag_1sigma: Vec<f64>,
    /// 3σ nodal RMS resultant displacement magnitude in SI (`m`).
    pub displacement_mag_3sigma: Vec<f64>,
    /// 1σ nodal RMS stress components `[σ_xx, σ_yy, σ_zz, τ_xy, τ_yz, τ_xz]` in SI (`Pa`), on the
    /// surface (a shell's top or bottom) where the RMS von Mises stress is larger. The four stress
    /// lists are empty for a model with beam elements (a warning says so).
    pub stress_1sigma: Vec<[f64; 6]>,
    /// 3σ nodal RMS stress components in SI (`Pa`).
    pub stress_3sigma: Vec<[f64; 6]>,
    /// 1σ nodal RMS von Mises stress (Segalman–Preumont exact quadratic form) in SI (`Pa`).
    pub von_mises_1sigma: Vec<f64>,
    /// 3σ nodal RMS von Mises stress in SI (`Pa`).
    pub von_mises_3sigma: Vec<f64>,
    /// Modal generalized coordinate 1σ RMS amplitudes `√C_q,ii` for each included mode.
    pub modal_rms: Vec<f64>,
    pub warnings: Vec<String>,
}

/// 8-point Gauss–Legendre nodes and weights on `[-1, 1]` (exact through degree 15).
const GL8_X: [f64; 8] = [
    -0.960_289_856_497_536_3,
    -0.796_666_477_413_626_7,
    -0.525_532_409_916_329,
    -0.183_434_642_495_649_8,
    0.183_434_642_495_649_8,
    0.525_532_409_916_329,
    0.796_666_477_413_626_7,
    0.960_289_856_497_536_3,
];

const GL8_W: [f64; 8] = [
    0.101_228_536_290_376_26,
    0.222_381_034_453_374_48,
    0.313_706_645_877_887_3,
    0.362_683_783_378_362,
    0.362_683_783_378_362,
    0.313_706_645_877_887_3,
    0.222_381_034_453_374_48,
    0.101_228_536_290_376_26,
];

/// Validate and normalize the base-excitation direction.
fn normalize_direction(d: [f64; 3]) -> Result<[f64; 3]> {
    if !d.iter().all(|v| v.is_finite()) {
        return Err(Error::Invalid("base excitation direction must contain finite numbers".into()));
    }
    let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    if !(len > 0.0 && len.is_finite()) {
        return Err(Error::Invalid("base excitation direction must be non-zero".into()));
    }
    Ok([d[0] / len, d[1] / len, d[2] / len])
}

/// Validate the SI PSD table `[frequency_hz, psd_si]`.
fn validate_table(table: &[[f64; 2]]) -> Result<Vec<[f64; 2]>> {
    if table.len() < 2 {
        return Err(Error::Invalid("PSD table must contain at least 2 frequency points".into()));
    }
    if table.len() > MAX_PSD_POINTS {
        return Err(Error::Invalid(format!("PSD table has {} points (at most {MAX_PSD_POINTS})", table.len())));
    }
    let mut out = Vec::with_capacity(table.len());
    let mut prev_f: Option<f64> = None;
    for (idx, &[f, s]) in table.iter().enumerate() {
        if !f.is_finite() || f < 0.0 {
            return Err(Error::Invalid(format!("PSD point {idx} has invalid frequency {f}")));
        }
        if !s.is_finite() || s < 0.0 {
            return Err(Error::Invalid(format!("PSD point {idx} has invalid spectral density {s}")));
        }
        if let Some(pf) = prev_f
            && !(f > pf)
        {
            return Err(Error::Invalid(format!("PSD frequencies must strictly increase (point {idx}: {f} <= {pf})")));
        }
        prev_f = Some(f);
        out.push([f, s]);
    }
    Ok(out)
}

/// Evaluate the validated SI PSD table at `f` using `interp`.
fn eval_psd(table: &[[f64; 2]], f: f64, interp: PsdInterpolation) -> f64 {
    let (Some(first), Some(last)) = (table.first(), table.last()) else { return 0.0 };
    if f <= first[0] {
        return first[1];
    }
    if f >= last[0] {
        return last[1];
    }
    let pos = table.partition_point(|p| p[0] <= f);
    let i = pos.saturating_sub(1);
    let (Some(&[f0, s0]), Some(&[f1, s1])) = (table.get(i), table.get(i + 1)) else { return 0.0 };
    if !(f1 > f0) {
        return s0;
    }
    match interp {
        PsdInterpolation::LogLog if f0 > 0.0 && s0 > 0.0 && s1 > 0.0 => {
            let t = libm::log(f / f0) / libm::log(f1 / f0);
            s0 * libm::pow(s1 / s0, t)
        }
        _ => {
            let t = (f - f0) / (f1 - f0);
            s0 + t * (s1 - s0)
        }
    }
}

/// Build a sorted, deduplicated frequency grid refined around every modal resonance.
///
/// Returns `(grid, truncated)` where `truncated` is `true` if [`MAX_SUBINTERVALS`] capped the
/// refinement before reaching `f_max`.
fn build_frequency_grid(table: &[[f64; 2]], freqs: &[f64], dampings: &[f64]) -> (Vec<f64>, bool) {
    let (Some(first), Some(last)) = (table.first(), table.last()) else { return (Vec::new(), false) };
    let (f_min, f_max) = (first[0], last[0]);
    let mut pts: Vec<f64> = table.iter().map(|p| p[0]).collect();

    // Cluster points symmetrically around every resonance at dyadic multiples `2^k` (k = −3..=7)
    // of the half-power half-bandwidth `δ_n = ζ_n f_n` (Crandall & Mark 1963, ch. 2; Bendat &
    // Piersol, *Random Data*, 4th ed., 2010, §2.4): the inner `±δ_n` band carries ~50% of the
    // Miles integral and is split into 8 sub-intervals, while extending to `±128 δ_n` reaches
    // `|H|²/|H(f_n)|² ≤ 1/(2·128)² ≈ 1.5e-5` (> 99.7% of the resonant tail).
    const OFFSETS: [f64; 11] = [0.125, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0];
    for (&fn_hz, &zeta) in freqs.iter().zip(dampings) {
        if fn_hz > f_min && fn_hz < f_max {
            pts.push(fn_hz);
        }
        let bw = zeta * fn_hz;
        if bw > 0.0 {
            for &c in &OFFSETS {
                let lo = fn_hz - c * bw;
                let hi = fn_hz + c * bw;
                if lo > f_min && lo < f_max {
                    pts.push(lo);
                }
                if hi > f_min && hi < f_max {
                    pts.push(hi);
                }
            }
        }
    }
    pts.sort_by(f64::total_cmp);
    // Deduplicate nearly coincident points.
    let mut grid: Vec<f64> = Vec::with_capacity(pts.len());
    for f in pts {
        let keep = match grid.last() {
            None => true,
            Some(&prev) => f - prev > FREQ_DEDUP_TOL * prev.abs().max(1.0),
        };
        if keep {
            grid.push(f);
        }
    }
    // Subdivide wide off-resonant intervals to at most one-third octave (`2^(1/3)`, IEC 61260).
    let log_step = libm::log(ONE_THIRD_OCTAVE);
    let mut refined: Vec<f64> = Vec::with_capacity(grid.len() * 2);
    let mut truncated = false;
    if let Some(&first_f) = grid.first() {
        refined.push(first_f);
    }
    for (idx, w) in grid.windows(2).enumerate() {
        let (a, b) = (w[0], w[1]);
        let remaining = MAX_SUBINTERVALS.saturating_sub(refined.len());
        let subs = if remaining <= 1 {
            1usize
        } else if a > 0.0 && b / a > ONE_THIRD_OCTAVE {
            (libm::log(b / a) / log_step).ceil().clamp(1.0, MAX_SUBDIVISIONS_PER_GAP as f64) as usize
        } else {
            1usize
        }
        .min(remaining.max(1));
        if subs > 1 && a > 0.0 {
            let ratio = libm::pow(b / a, 1.0 / subs as f64);
            let mut cur = a;
            for _ in 1..subs {
                cur *= ratio;
                if cur < b {
                    refined.push(cur);
                }
            }
        }
        refined.push(b);
        if refined.len() >= MAX_SUBINTERVALS {
            if idx + 1 < grid.len().saturating_sub(1) {
                truncated = true;
            }
            break;
        }
    }
    if refined.last().copied() != Some(f_max) {
        refined.push(f_max);
    }
    (refined, truncated)
}

/// Von Mises inner product `σ_iᵀ A σ_j` for two 6-component stress tensors
/// `[σ_xx, σ_yy, σ_zz, τ_xy, τ_yz, τ_xz]` (Segalman et al. 2000).
fn von_mises_bilinear(a: &[f64; 6], b: &[f64; 6]) -> f64 {
    let normal = 0.5 * ((a[0] - a[1]) * (b[0] - b[1]) + (a[1] - a[2]) * (b[1] - b[2]) + (a[2] - a[0]) * (b[2] - b[0]));
    let shear = 3.0 * (a[3] * b[3] + a[4] * b[4] + a[5] * b[5]);
    normal + shear
}

/// The label of the model's first beam element. A beam's stress depends on the point of its
/// section, so it has no nodal stress to average with its neighbours'.
fn first_beam(mesh: &Mesh) -> Option<u32> {
    mesh.structural.iter().find_map(|s| match s.section {
        Section::Beam { .. } => Some(s.label),
        Section::Shell(_) | Section::AxiShell(_) => None,
    })
}

/// The stress surfaces of a model's nodes: a shell's top and bottom, and the one stress of every
/// other element on both. Refuses a model with beams ([`first_beam`]).
fn stress_layers(mesh: &Mesh) -> Result<usize> {
    let mut layers = 1;
    for s in &mesh.structural {
        match s.section {
            Section::Shell(_) | Section::AxiShell(_) => layers = 2,
            Section::Beam { .. } => return Err(Error::Internal("beam in a stress pass".into())),
        }
    }
    Ok(layers)
}

/// Compute nodal stress tensors `[σ_xx, σ_yy, σ_zz, τ_xy, τ_yz, τ_xz]` per stress surface
/// (`layers` of [`stress_layers`]: top, then bottom) for one mode shape
/// `(shape, rotation, point_shape)` on `mesh`, matching `solve_static`'s extrapolation and
/// averaging.
fn mode_nodal_stresses(
    mesh: &Mesh,
    shape: &[[f64; 3]],
    rotation: &[[f64; 3]],
    point_shape: &[[f64; 6]],
    layers: usize,
) -> Result<Vec<Vec<[f64; 6]>>> {
    let n_nodes = mesh.labels.len();
    let mut extrapolations: Vec<(&'static ElementType, Rule, Extrapolation)> = Vec::new();
    let mut sum = vec![vec![[0.0; 6]; n_nodes]; layers];
    let mut count = vec![vec![0u32; n_nodes]; layers];
    // Adds `v` at `node` on surface `layer`.
    let add = |sum: &mut Vec<Vec<[f64; 6]>>, count: &mut Vec<Vec<u32>>, layer: usize, node: usize, v: &[f64; 6]| {
        if let (Some(acc), Some(c)) = (sum.get_mut(layer).and_then(|l| l.get_mut(node)), count.get_mut(layer).and_then(|l| l.get_mut(node))) {
            for k in 0..6 {
                acc[k] += v[k];
            }
            *c += 1;
        }
    };

    let all_points = parallel::map_grained(mesh.elements.len(), GRAIN, |i| -> Result<_> {
        let Some(e) = mesh.elements.get(i) else { return Err(Error::Internal("element index".into())) };
        let kernel = e.kernel()?;
        let ue: Vec<[f64; 3]> = e.nodes.iter().map(|n| shape.get(*n).copied().unwrap_or_default()).collect();
        let ref_motion: [f64; 3];
        let reference: &[f64] = match e.reference.and_then(|slot| slot.checked_sub(mesh.layout.nodes())).and_then(|k| point_shape.get(k)) {
            Some(ps) => {
                ref_motion = [ps[2], ps[3], ps[4]];
                &ref_motion
            }
            None => &[],
        };
        let points = kernel.stresses_from(&e.d, &ue, reference, None, None).map_err(|err| Error::element(e.label, err))?;
        Ok((points, kernel.ty(), kernel.rule()))
    });
    for (e, computed) in mesh.elements.iter().zip(all_points) {
        fieldcraft_model::progress::check()?;
        let (points, ty, rule) = computed?;
        let at = |err| Error::element(e.label, err);
        let values: Vec<[f64; 6]> = points.iter().map(|p| p.stress).collect();
        let cached = extrapolations.iter().position(|(t, r, _)| std::ptr::eq(*t, ty) && *r == rule);
        let index = match cached {
            Some(i) => i,
            None => {
                extrapolations.push((ty, rule, extrapolation(ty, rule).map_err(at)?));
                extrapolations.len() - 1
            }
        };
        let nodal = extrapolations.get(index).map(|(_, _, x)| x.apply(&values)).unwrap_or_default();
        for (n, v) in e.nodes.iter().zip(&nodal) {
            for layer in 0..layers {
                add(&mut sum, &mut count, layer, *n, v);
            }
        }
    }
    for t in &mesh.trusses {
        fieldcraft_model::progress::check()?;
        let truss = t.truss()?;
        let at = |err| Error::element(t.label, err);
        let ue: Vec<[f64; 3]> = t.nodes.iter().map(|n| shape.get(*n).copied().unwrap_or_default()).collect();
        let points = truss.stresses_with(t.young, &ue, None).map_err(at)?;
        let nodal = truss.extrapolate(&points.iter().map(|p| p.stress).collect::<Vec<_>>()).map_err(at)?;
        for (n, v) in t.nodes.iter().zip(&nodal) {
            for layer in 0..layers {
                add(&mut sum, &mut count, layer, *n, v);
            }
        }
    }
    let structural = mesh.structural_kinds();
    let progress = fieldcraft_model::progress::current();
    let all_shells = parallel::map_grained(mesh.structural.len(), GRAIN, |i| -> Result<_> {
        if let Some(p) = &progress {
            p.check()?;
        }
        let Some(s) = mesh.structural.get(i) else { return Err(Error::Internal("structural element index".into())) };
        let at = |err| Error::element(s.label, err);
        let mut own = Vec::with_capacity(s.nodes.len() * structural.len());
        for &node in &s.nodes {
            let u = shape.get(node).copied().unwrap_or_default();
            let r = rotation.get(node).copied().unwrap_or_default();
            let six = [u[0], u[1], u[2], r[0], r[1], r[2]];
            for kind in structural.iter() {
                let v = match kind {
                    fieldcraft_fem::DofKind::Ux => six[0],
                    fieldcraft_fem::DofKind::Uy => six[1],
                    fieldcraft_fem::DofKind::Uz => six[2],
                    fieldcraft_fem::DofKind::Rx => six[3],
                    fieldcraft_fem::DofKind::Ry => six[4],
                    fieldcraft_fem::DofKind::Rz => six[5],
                    _ => 0.0,
                };
                own.push(v);
            }
        }
        let ue = kind_spread(&own, s.nodes.len(), DofSet::STRUCTURAL, structural);
        let stress = match s.kernel()? {
            StructuralKernel::Shell(shell) => shell.stresses(&ue).map_err(at)?,
            StructuralKernel::AxiShell(shell) => shell.stresses(&ue).map_err(at)?,
            StructuralKernel::Beam(_) | StructuralKernel::Beam3(_) => return Err(Error::Internal("beam in a stress pass".into())),
        };
        Ok((stress.top, stress.bottom))
    });
    for (s, computed) in mesh.structural.iter().zip(all_shells) {
        fieldcraft_model::progress::check()?;
        let (top, bottom) = computed?;
        for (layer, surface) in [&top, &bottom].into_iter().enumerate() {
            for (n, v) in s.nodes.iter().zip(surface) {
                add(&mut sum, &mut count, layer, *n, v);
            }
        }
    }
    Ok(sum
        .iter()
        .zip(&count)
        .map(|(l, cl)| l.iter().zip(cl).map(|(s, c)| s.map(|v| if *c > 0 { v / f64::from(*c) } else { 0.0 })).collect())
        .collect())
}

/// The modal response covariance `C_q,ij = Γ_i Γ_j ∫ Re[H_i(f) H_j*(f)] S_a(f) df` (row-major,
/// `m × m`) and the input mean square `∫ S_a df`, integrated over `grid` by 8-point
/// Gauss–Legendre; `omegas` are the modes' angular frequencies.
fn modal_covariance(
    table: &[[f64; 2]],
    interpolation: PsdInterpolation,
    grid: &[f64],
    omegas: &[f64],
    dampings: &[f64],
    gammas: &[f64],
) -> Result<(Vec<f64>, f64)> {
    let m = omegas.len();
    let two_pi = 2.0 * std::f64::consts::PI;
    let mut cq = vec![0.0; m * m];
    let mut input_ms = 0.0;
    let mut re = vec![0.0; m];
    let mut im = vec![0.0; m];
    for seg in grid.windows(2) {
        fieldcraft_model::progress::check()?;
        let (a, b) = (seg[0], seg[1]);
        let half = 0.5 * (b - a);
        let mid = 0.5 * (a + b);
        for (&gx, &gw) in GL8_X.iter().zip(&GL8_W) {
            let f = mid + half * gx;
            let w = half * gw;
            let sa = eval_psd(table, f, interpolation);
            if !(sa > 0.0) {
                continue;
            }
            input_ms += w * sa;
            let omega = two_pi * f;
            let omega2 = omega * omega;
            for i in 0..m {
                let wi = omegas[i];
                let d_re = wi * wi - omega2;
                let d_im = 2.0 * dampings[i] * wi * omega;
                let denom = d_re * d_re + d_im * d_im;
                if denom > 0.0 {
                    re[i] = d_re / denom;
                    im[i] = -d_im / denom;
                } else {
                    re[i] = 0.0;
                    im[i] = 0.0;
                }
            }
            let ws = w * sa;
            for i in 0..m {
                let gi = gammas[i];
                if gi == 0.0 {
                    continue;
                }
                for j in i..m {
                    let gj = gammas[j];
                    if gj == 0.0 {
                        continue;
                    }
                    // Re(H_i H_j*) = re_i * re_j + im_i * im_j
                    let val = ws * gi * gj * (re[i] * re[j] + im[i] * im[j]);
                    cq[i * m + j] += val;
                    if j != i {
                        cq[j * m + i] += val;
                    }
                }
            }
        }
    }
    Ok((cq, input_ms))
}

/// Whether the row-major `m × m` matrix `cq` is symmetric (`C_ij == C_ji` for all `i, j`).
fn is_symmetric(cq: &[f64], m: usize) -> bool {
    if m.checked_mul(m) != Some(cq.len()) {
        return false;
    }
    for i in 0..m {
        for j in (i + 1)..m {
            if cq.get(i * m + j) != cq.get(j * m + i) {
                return false;
            }
        }
    }
    true
}

/// Gather `len` consecutive nodes starting at `start` from each mode into a contiguous
/// mode-major scratch buffer `dst` (`m * len` entries), zero-filling any out-of-range tail.
fn gather_sub_tile<const K: usize>(modes: &[&[[f64; K]]], start: usize, len: usize, dst: &mut [[f64; K]]) {
    for (i, &mode) in modes.iter().enumerate() {
        let Some(out) = i.checked_mul(len).and_then(|lo| lo.checked_add(len).and_then(|hi| dst.get_mut(lo..hi))) else {
            continue;
        };
        if let Some(src) = start.checked_add(len).and_then(|end| mode.get(start..end)) {
            out.copy_from_slice(src);
        } else {
            let avail = mode.len().saturating_sub(start).min(len);
            if let (Some(dst_head), Some(src_head)) = (out.get_mut(..avail), start.checked_add(avail).and_then(|end| mode.get(start..end))) {
                dst_head.copy_from_slice(src_head);
            }
            if let Some(dst_tail) = out.get_mut(avail..) {
                dst_tail.fill([0.0; K]);
            }
        }
    }
}

#[inline]
fn scale_copy(dst: &mut [f64], src: &[f64], scale: f64) {
    if scale == 0.0 {
        dst.fill(0.0);
    } else {
        for (d, &s) in dst.iter_mut().zip(src) {
            *d = scale * s;
        }
    }
}

#[inline]
fn axpy(dst: &mut [f64], src: &[f64], scale: f64) {
    for (d, &s) in dst.iter_mut().zip(src) {
        *d += scale * s;
    }
}

#[inline]
fn axpy4(d0: &mut [f64], d1: &mut [f64], d2: &mut [f64], d3: &mut [f64], src: &[f64], w: [f64; 4]) {
    let [w0, w1, w2, w3] = w;
    for ((((y0, y1), y2), y3), &x) in d0.iter_mut().zip(d1).zip(d2).zip(d3).zip(src) {
        *y0 += w0 * x;
        *y1 += w1 * x;
        *y2 += w2 * x;
        *y3 += w3 * x;
    }
}

#[inline]
fn axpy4_sparse(d0: &mut [f64], d1: &mut [f64], d2: &mut [f64], d3: &mut [f64], src: &[f64], w: [f64; 4]) {
    let [w0, w1, w2, w3] = w;
    if w0 != 0.0 && w1 != 0.0 && w2 != 0.0 && w3 != 0.0 {
        axpy4(d0, d1, d2, d3, src, w);
    } else {
        if w0 != 0.0 {
            axpy(d0, src, w0);
        }
        if w1 != 0.0 {
            axpy(d1, src, w1);
        }
        if w2 != 0.0 {
            axpy(d2, src, w2);
        }
        if w3 != 0.0 {
            axpy(d3, src, w3);
        }
    }
}

/// For a gathered sub-tile `s_sub` (`m * sub_len` contiguous `[f64; K]` blocks), form the
/// modal covariance contraction `t_i = Σ_j C_ij s_j` and pass `(s_i, t_i)` to `accumulate` in
/// ascending mode order `0..m`.
///
/// When `C` is symmetric (`C_ij == C_ji`), any symmetric bilinear form `B(s_i, s_j)` satisfies
/// `Σ_{i,j} C_ij B(s_i, s_j) = Σ_i B(s_i, C_ii s_i + 2 Σ_{j > i} C_ij s_j)`, halving both
/// floating-point work and memory traffic while blocking 4 modes at a time in L1d cache. For a
/// general (possibly asymmetric) `C`, `t_i = Σ_j C_ij s_j` is formed directly and remains exact
/// for every bilinear form `B`.
fn tile_modal_contraction<const K: usize>(
    s_sub: &[[f64; K]],
    sub_len: usize,
    m: usize,
    cq: &[f64],
    symmetric: bool,
    t0: &mut [[f64; K]; SUB_TILE],
    t1: &mut [[f64; K]; SUB_TILE],
    t2: &mut [[f64; K]; SUB_TILE],
    t3: &mut [[f64; K]; SUB_TILE],
    mut accumulate: impl FnMut(&[[f64; K]], &[[f64; K]]),
) {
    let (Some(t0_nodes), Some(t1_nodes), Some(t2_nodes), Some(t3_nodes)) =
        (t0.get_mut(..sub_len), t1.get_mut(..sub_len), t2.get_mut(..sub_len), t3.get_mut(..sub_len))
    else {
        return;
    };
    let mode_slice = |mode: usize| -> Option<&[[f64; K]]> {
        let lo = mode.checked_mul(sub_len)?;
        let hi = lo.checked_add(sub_len)?;
        s_sub.get(lo..hi)
    };
    let cov_row = |mode: usize| -> Option<&[f64]> {
        let lo = mode.checked_mul(m)?;
        let hi = lo.checked_add(m)?;
        cq.get(lo..hi)
    };

    if symmetric {
        let mut i = 0;
        while i + 4 <= m {
            let (Some(s0_nodes), Some(s1_nodes), Some(s2_nodes), Some(s3_nodes)) =
                (mode_slice(i), mode_slice(i + 1), mode_slice(i + 2), mode_slice(i + 3))
            else {
                break;
            };
            let (Some(r0), Some(r1), Some(r2), Some(r3)) = (cov_row(i), cov_row(i + 1), cov_row(i + 2), cov_row(i + 3)) else {
                break;
            };
            let s0 = s0_nodes.as_flattened();
            let s1 = s1_nodes.as_flattened();
            let s2 = s2_nodes.as_flattened();
            let s3 = s3_nodes.as_flattened();
            {
                let d0 = t0_nodes.as_flattened_mut();
                let d1 = t1_nodes.as_flattened_mut();
                let d2 = t2_nodes.as_flattened_mut();
                let d3 = t3_nodes.as_flattened_mut();
                scale_copy(d0, s0, r0.get(i).copied().unwrap_or(0.0));
                scale_copy(d1, s1, r1.get(i + 1).copied().unwrap_or(0.0));
                scale_copy(d2, s2, r2.get(i + 2).copied().unwrap_or(0.0));
                scale_copy(d3, s3, r3.get(i + 3).copied().unwrap_or(0.0));

                let c01 = 2.0 * r0.get(i + 1).copied().unwrap_or(0.0);
                if c01 != 0.0 {
                    axpy(d0, s1, c01);
                }
                let c02 = 2.0 * r0.get(i + 2).copied().unwrap_or(0.0);
                let c12 = 2.0 * r1.get(i + 2).copied().unwrap_or(0.0);
                if c02 != 0.0 {
                    axpy(d0, s2, c02);
                }
                if c12 != 0.0 {
                    axpy(d1, s2, c12);
                }
                let c03 = 2.0 * r0.get(i + 3).copied().unwrap_or(0.0);
                let c13 = 2.0 * r1.get(i + 3).copied().unwrap_or(0.0);
                let c23 = 2.0 * r2.get(i + 3).copied().unwrap_or(0.0);
                if c03 != 0.0 {
                    axpy(d0, s3, c03);
                }
                if c13 != 0.0 {
                    axpy(d1, s3, c13);
                }
                if c23 != 0.0 {
                    axpy(d2, s3, c23);
                }

                for j in (i + 4)..m {
                    let w = [
                        2.0 * r0.get(j).copied().unwrap_or(0.0),
                        2.0 * r1.get(j).copied().unwrap_or(0.0),
                        2.0 * r2.get(j).copied().unwrap_or(0.0),
                        2.0 * r3.get(j).copied().unwrap_or(0.0),
                    ];
                    if w == [0.0; 4] {
                        continue;
                    }
                    let Some(sj_nodes) = mode_slice(j) else { continue };
                    axpy4_sparse(d0, d1, d2, d3, sj_nodes.as_flattened(), w);
                }
            }
            accumulate(s0_nodes, t0_nodes);
            accumulate(s1_nodes, t1_nodes);
            accumulate(s2_nodes, t2_nodes);
            accumulate(s3_nodes, t3_nodes);
            i += 4;
        }
        while i < m {
            let (Some(si_nodes), Some(row)) = (mode_slice(i), cov_row(i)) else { break };
            {
                let d0 = t0_nodes.as_flattened_mut();
                scale_copy(d0, si_nodes.as_flattened(), row.get(i).copied().unwrap_or(0.0));
                for j in (i + 1)..m {
                    let w = 2.0 * row.get(j).copied().unwrap_or(0.0);
                    if w != 0.0
                        && let Some(sj_nodes) = mode_slice(j)
                    {
                        axpy(d0, sj_nodes.as_flattened(), w);
                    }
                }
            }
            accumulate(si_nodes, t0_nodes);
            i += 1;
        }
    } else {
        for i in 0..m {
            let (Some(si_nodes), Some(row)) = (mode_slice(i), cov_row(i)) else { break };
            {
                let d0 = t0_nodes.as_flattened_mut();
                d0.fill(0.0);
                for j in 0..m {
                    let w = row.get(j).copied().unwrap_or(0.0);
                    if w != 0.0
                        && let Some(sj_nodes) = mode_slice(j)
                    {
                        axpy(d0, sj_nodes.as_flattened(), w);
                    }
                }
            }
            accumulate(si_nodes, t0_nodes);
        }
    }
}

/// Parallel, cache-tiled modal superposition for 1σ/3σ nodal displacement components and
/// resultant magnitudes across fixed `NODE_TILE` node tiles.
fn superpose_displacements(shapes: &[&[[f64; 3]]], cq: &[f64], n_nodes: usize) -> Result<(Vec<[f64; 3]>, Vec<[f64; 3]>, Vec<f64>, Vec<f64>)> {
    fieldcraft_model::progress::check()?;
    let m = shapes.len();
    if m.checked_mul(m) != Some(cq.len()) {
        return Err(Error::Internal(format!("modal covariance has {} entries, expected {}", cq.len(), m.saturating_mul(m))));
    }
    let mut disp_1sigma = vec![[0.0; 3]; n_nodes];
    let mut disp_3sigma = vec![[0.0; 3]; n_nodes];
    let mut disp_mag_1sigma = vec![0.0; n_nodes];
    let mut disp_mag_3sigma = vec![0.0; n_nodes];
    if n_nodes == 0 || m == 0 {
        return Ok((disp_1sigma, disp_3sigma, disp_mag_1sigma, disp_mag_3sigma));
    }
    let symmetric = is_symmetric(cq, m);
    let progress = fieldcraft_model::progress::current();
    let cancelled = || progress.as_ref().is_some_and(|p| p.is_cancelled());
    let mut tiles: Vec<(&mut [[f64; 3]], &mut [[f64; 3]], &mut [f64], &mut [f64])> = disp_1sigma
        .chunks_mut(NODE_TILE)
        .zip(disp_3sigma.chunks_mut(NODE_TILE))
        .zip(disp_mag_1sigma.chunks_mut(NODE_TILE))
        .zip(disp_mag_3sigma.chunks_mut(NODE_TILE))
        .map(|(((d1, d3), m1), m3)| (d1, d3, m1, m3))
        .collect();
    parallel::for_each_mut(&mut tiles, |tile_idx, (d1_tile, d3_tile, m1_tile, m3_tile)| {
        if cancelled() {
            return;
        }
        let tile_start = tile_idx * NODE_TILE;
        let tile_len = d1_tile.len();
        let sub_cap = tile_len.min(SUB_TILE);
        let mut u_sub = vec![[0.0; 3]; m * sub_cap];
        let mut t0 = [[0.0; 3]; SUB_TILE];
        let mut t1 = [[0.0; 3]; SUB_TILE];
        let mut t2 = [[0.0; 3]; SUB_TILE];
        let mut t3 = [[0.0; 3]; SUB_TILE];
        let mut var = [[0.0; 3]; SUB_TILE];
        for sub_off in (0..tile_len).step_by(SUB_TILE) {
            let sub_len = (tile_len - sub_off).min(SUB_TILE);
            let sub_start = tile_start + sub_off;
            gather_sub_tile(shapes, sub_start, sub_len, &mut u_sub);
            let Some(var_sub) = var.get_mut(..sub_len) else { continue };
            var_sub.fill([0.0; 3]);
            tile_modal_contraction(&u_sub, sub_len, m, cq, symmetric, &mut t0, &mut t1, &mut t2, &mut t3, |si_nodes, ti_nodes| {
                for ((dst, si), ti) in var_sub.iter_mut().zip(si_nodes).zip(ti_nodes) {
                    dst[0] += si[0] * ti[0];
                    dst[1] += si[1] * ti[1];
                    dst[2] += si[2] * ti[2];
                }
            });
            if let (Some(d1_sub), Some(d3_sub), Some(m1_sub), Some(m3_sub)) = (
                d1_tile.get_mut(sub_off..sub_off + sub_len),
                d3_tile.get_mut(sub_off..sub_off + sub_len),
                m1_tile.get_mut(sub_off..sub_off + sub_len),
                m3_tile.get_mut(sub_off..sub_off + sub_len),
            ) {
                for ((((d1, d3), m1), m3), &v) in d1_sub.iter_mut().zip(d3_sub).zip(m1_sub).zip(m3_sub).zip(var_sub.iter()) {
                    let s1 = v.map(|x| x.max(0.0).sqrt());
                    let mag1 = (v[0].max(0.0) + v[1].max(0.0) + v[2].max(0.0)).sqrt();
                    *d1 = s1;
                    *d3 = s1.map(|x| 3.0 * x);
                    *m1 = mag1;
                    *m3 = 3.0 * mag1;
                }
            }
        }
    });
    fieldcraft_model::progress::check()?;
    Ok((disp_1sigma, disp_3sigma, disp_mag_1sigma, disp_mag_3sigma))
}

/// Parallel, cache-tiled modal superposition for 1σ/3σ nodal stress components and exact
/// Segalman–Preumont RMS von Mises stress across fixed `NODE_TILE` node tiles.
fn superpose_stresses(
    modal_stresses: &[Vec<Vec<[f64; 6]>>],
    cq: &[f64],
    layers: usize,
    n_nodes: usize,
) -> Result<(Vec<[f64; 6]>, Vec<[f64; 6]>, Vec<f64>, Vec<f64>)> {
    fieldcraft_model::progress::check()?;
    let m = modal_stresses.len();
    if m.checked_mul(m) != Some(cq.len()) {
        return Err(Error::Internal(format!("modal covariance has {} entries, expected {}", cq.len(), m.saturating_mul(m))));
    }
    let mut stress_1sigma = vec![[0.0; 6]; n_nodes];
    let mut stress_3sigma = vec![[0.0; 6]; n_nodes];
    let mut vm_1sigma = vec![0.0; n_nodes];
    let mut vm_3sigma = vec![0.0; n_nodes];
    if n_nodes == 0 || m == 0 || layers == 0 {
        return Ok((stress_1sigma, stress_3sigma, vm_1sigma, vm_3sigma));
    }
    let mut layer_modes: Vec<&[[f64; 6]]> = Vec::with_capacity(layers * m);
    for layer in 0..layers {
        for mode in modal_stresses {
            layer_modes.push(mode.get(layer).map_or(&[][..], Vec::as_slice));
        }
    }
    let symmetric = is_symmetric(cq, m);
    let progress = fieldcraft_model::progress::current();
    let cancelled = || progress.as_ref().is_some_and(|p| p.is_cancelled());
    let mut tiles: Vec<(&mut [[f64; 6]], &mut [[f64; 6]], &mut [f64], &mut [f64])> = stress_1sigma
        .chunks_mut(NODE_TILE)
        .zip(stress_3sigma.chunks_mut(NODE_TILE))
        .zip(vm_1sigma.chunks_mut(NODE_TILE))
        .zip(vm_3sigma.chunks_mut(NODE_TILE))
        .map(|(((s1, s3), v1), v3)| (s1, s3, v1, v3))
        .collect();
    parallel::for_each_mut(&mut tiles, |tile_idx, (s1_tile, s3_tile, vm1_tile, vm3_tile)| {
        if cancelled() {
            return;
        }
        let tile_start = tile_idx * NODE_TILE;
        let tile_len = s1_tile.len();
        let sub_cap = tile_len.min(SUB_TILE);
        let mut s_sub = vec![[0.0; 6]; m * sub_cap];
        let mut t0 = [[0.0; 6]; SUB_TILE];
        let mut t1 = [[0.0; 6]; SUB_TILE];
        let mut t2 = [[0.0; 6]; SUB_TILE];
        let mut t3 = [[0.0; 6]; SUB_TILE];
        let mut svar = [[0.0; 6]; SUB_TILE];
        let mut vm_var = [0.0; SUB_TILE];
        let mut worst: [Option<(f64, [f64; 6])>; SUB_TILE] = [None; SUB_TILE];
        for sub_off in (0..tile_len).step_by(SUB_TILE) {
            let sub_len = (tile_len - sub_off).min(SUB_TILE);
            let sub_start = tile_start + sub_off;
            let (Some(worst_sub), Some(svar_sub), Some(vm_var_sub)) = (worst.get_mut(..sub_len), svar.get_mut(..sub_len), vm_var.get_mut(..sub_len))
            else {
                continue;
            };
            worst_sub.fill(None);
            for layer in 0..layers {
                let Some(modes) = layer.checked_mul(m).and_then(|lo| lo.checked_add(m).and_then(|hi| layer_modes.get(lo..hi))) else {
                    continue;
                };
                gather_sub_tile(modes, sub_start, sub_len, &mut s_sub);
                svar_sub.fill([0.0; 6]);
                vm_var_sub.fill(0.0);
                tile_modal_contraction(&s_sub, sub_len, m, cq, symmetric, &mut t0, &mut t1, &mut t2, &mut t3, |si_nodes, ti_nodes| {
                    for (((dst, vm_dst), si), ti) in svar_sub.iter_mut().zip(vm_var_sub.iter_mut()).zip(si_nodes).zip(ti_nodes) {
                        for ((d, &s), &t) in dst.iter_mut().zip(si).zip(ti) {
                            *d += s * t;
                        }
                        *vm_dst += von_mises_bilinear(si, ti);
                    }
                });
                for ((w_slot, &vm_v), sv) in worst_sub.iter_mut().zip(vm_var_sub.iter()).zip(svar_sub.iter()) {
                    let v1 = vm_v.max(0.0).sqrt();
                    if w_slot.is_none_or(|(w, _)| v1 > w) {
                        *w_slot = Some((v1, sv.map(|v| v.max(0.0).sqrt())));
                    }
                }
            }
            if let (Some(s1_sub), Some(s3_sub), Some(vm1_sub), Some(vm3_sub)) = (
                s1_tile.get_mut(sub_off..sub_off + sub_len),
                s3_tile.get_mut(sub_off..sub_off + sub_len),
                vm1_tile.get_mut(sub_off..sub_off + sub_len),
                vm3_tile.get_mut(sub_off..sub_off + sub_len),
            ) {
                for ((((s1_out, s3_out), vm1_out), vm3_out), &w) in s1_sub.iter_mut().zip(s3_sub).zip(vm1_sub).zip(vm3_sub).zip(worst_sub.iter()) {
                    if let Some((v1, s1)) = w {
                        *s1_out = s1;
                        *s3_out = s1.map(|v| 3.0 * v);
                        *vm1_out = v1;
                        *vm3_out = 3.0 * v1;
                    }
                }
            }
        }
    });
    fieldcraft_model::progress::check()?;
    Ok((stress_1sigma, stress_3sigma, vm_1sigma, vm_3sigma))
}

/// A warning when the modes used leave out a part of the response that counts. Along a direction
/// they hardly move in, the response is near zero without a word otherwise. `gammas` and `omegas`
/// are the modes' participations along the direction and angular frequencies, `cq` the covariance
/// of their coordinates, `total` the mass free to move along the direction, `acceleration` the
/// input's RMS and `band` the highest frequencies of the modes and of the input (Hz).
///
/// Modes that move [`ENOUGH_MASS`] pass. Fewer count when the input goes on above the highest of
/// them, where the rest may resonate, or when the modes' own RMS inertia force Σ Γᵢ ωᵢ² qᵢ is less
/// than [`ENOUGH_MASS`] of the force with the rest of the mass following the base (added as squares:
/// a resonance and the base's motion are hardly correlated). A few low modes of a slender part move
/// less mass and still give its response.
fn missing_modes(gammas: &[f64], omegas: &[f64], cq: &[f64], total: f64, acceleration: f64, [used, end]: [f64; 2]) -> Option<String> {
    let moved: f64 = gammas.iter().map(|g| g * g).sum();
    if moved >= ENOUGH_MASS * total {
        return None;
    }
    let force: Vec<f64> = gammas.iter().zip(omegas).map(|(g, w)| g * w * w).collect();
    let mut carried = 0.0;
    for (row, a) in cq.chunks(force.len().max(1)).zip(&force) {
        carried += a * row.iter().zip(&force).map(|(c, b)| c * b).sum::<f64>();
    }
    let share = 100.0 * moved / total;
    let what = if end > used {
        format!("and reach {used:.4e} Hz, while the PSD goes on to {end:.4e} Hz, so resonances may be missing")
    } else if carried.max(0.0).sqrt() < ENOUGH_MASS * (carried.max(0.0) + ((total - moved) * acceleration).powi(2)).sqrt() {
        "and what the rest adds is left out".into()
    } else {
        return None;
    };
    Some(format!(
        "the {} mode(s) used move {share:.1} % of the free mass along the direction {what}: the response may be far too small; take more of the modes found (max_modes) or find more in the frequency step (at least 90 % of the mass)",
        gammas.len()
    ))
}

/// A warning when a table weaker than anyone can feel may have lost its unit: in millimetres a bare
/// 0.04 meant in G²/Hz is read a hundred million times smaller. A quiet floor under an optical bench
/// is as weak on purpose, so it only asks.
fn faint_input(acceleration: f64) -> Option<String> {
    let g = fieldcraft_model::units::STANDARD_GRAVITY;
    (acceleration < PERCEPTIBLE).then(|| {
        format!(
            "the whole PSD table is {:.3e} g RMS, less than a person can feel (about {:.0e} g): if its values are in G²/Hz, give them that unit, as in \"0.04 G²/Hz\"; if it is meant to be this weak, all is well",
            acceleration / g,
            PERCEPTIBLE / g
        )
    })
}

/// A warning when the table starts above modes that move more than the tenth of the mass which
/// [`ENOUGH_MASS`] lets go: outside the table the input is zero, so it leaves out their resonance.
/// Modes above its end only follow the base and lose nothing.
fn modes_below_table(gammas: &[f64], freqs: &[f64], start: f64) -> Option<String> {
    let moved: f64 = gammas.iter().map(|g| g * g).sum();
    let below: Vec<(f64, f64)> = gammas.iter().zip(freqs).filter(|(_, f)| **f < start).map(|(g, f)| (g * g, *f)).collect();
    let mass: f64 = below.iter().map(|(m, _)| m).sum();
    if !(mass > (1.0 - ENOUGH_MASS) * moved) {
        return None;
    }
    let (_, frequency) = below.iter().copied().max_by(|a, b| a.0.total_cmp(&b.0))?;
    Some(format!(
        "the PSD table starts at {start:.3} Hz, above {} mode(s) with {:.1} % of the mass the modes used move along the direction (the largest at {frequency:.3} Hz): the input counts as zero there, so their resonance is left out. If the base moves below {start:.3} Hz in reality, the response is far too small: start the table lower",
        below.len(),
        100.0 * mass / moved
    ))
}

/// Solve a base-excited random vibration (PSD) analysis from a solved [`FrequencyResult`].
pub fn solve_psd(model: &Model, freq: &FrequencyResult, input: &PsdInput, limits: &Limits) -> Result<PsdResult> {
    fieldcraft_model::progress::check()?;
    if freq.modes.is_empty() {
        return Err(Error::Invalid("frequency result contains no modes to superpose".into()));
    }
    let direction = normalize_direction(input.direction)?;
    let table = validate_table(&input.table)?;

    if freq.modes.len() > limits.max_lanczos_vectors {
        return Err(Error::Limit(format!(
            "the frequency result holds {} modes; at most {} (max_lanczos_vectors) are superposed",
            freq.modes.len(),
            limits.max_lanczos_vectors
        )));
    }
    let mode_cap = input.max_modes.unwrap_or(freq.modes.len()).min(freq.modes.len());
    if mode_cap == 0 {
        return Err(Error::Invalid("at least one mode must be included in PSD superposition".into()));
    }
    let highest = freq.modes.iter().map(|m| m.frequency).filter(|f| f.is_finite()).fold(0.0, f64::max);
    let mut warnings = Vec::new();
    let mut active_indices = Vec::new();
    let mut active_freqs = Vec::new();
    let mut active_dampings = Vec::new();
    let mut active_gammas = Vec::new();

    for (idx, mode) in freq.modes.iter().take(mode_cap).enumerate() {
        if is_rigid_mode(mode.frequency, highest) {
            warnings.push(format!("mode {} ({:.3e} Hz) skipped as a rigid-body mode", idx + 1, mode.frequency));
            continue;
        }
        let zeta = match &input.damping {
            PsdDamping::Uniform(z) => *z,
            PsdDamping::PerMode(zs) => {
                zs.get(idx).copied().ok_or_else(|| Error::Invalid(format!("modal_damping has {} entries, need at least {}", zs.len(), idx + 1)))?
            }
        };
        if !(zeta.is_finite() && zeta > 0.0 && zeta < 1.0) {
            return Err(Error::Invalid(format!("modal damping ratio must be finite and in (0, 1), got {zeta}")));
        }
        let gamma = direction[0] * mode.participation[0] + direction[1] * mode.participation[1] + direction[2] * mode.participation[2];
        active_indices.push(idx);
        active_freqs.push(mode.frequency);
        active_dampings.push(zeta);
        active_gammas.push(gamma);
    }

    if active_indices.is_empty() {
        return Err(Error::Invalid("no elastic modes with positive natural frequency are available for PSD analysis".into()));
    }

    let m = active_indices.len();
    let resolved = model.resolve()?;
    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    if mesh.labels != freq.nodes {
        return Err(Error::Invalid("the model's nodes differ from the frequency result's: solve the frequency step again".into()));
    }
    let layers = match first_beam(&mesh) {
        None => Some(stress_layers(&mesh)?),
        Some(beam) => {
            warnings.push(format!(
                "no stresses, at any node: the model has beam elements (element {beam} is the first), whose random-vibration stress is not computed; the displacements include them"
            ));
            None
        }
    };
    let n_nodes = freq.nodes.len();
    // The modal stresses (m modes × surfaces × nodes × 6 numbers) are held at once.
    let stress_values = m.saturating_mul(layers.unwrap_or(0)).saturating_mul(n_nodes).saturating_mul(6);
    if stress_values > limits.max_result_values {
        return Err(Error::Limit(format!(
            "the modal stresses of {m} modes at {n_nodes} nodes keep {stress_values} values; the limit is {} (use fewer modes via max_modes, or raise max_result_values)",
            limits.max_result_values
        )));
    }
    let two_pi = 2.0 * std::f64::consts::PI;
    let omegas: Vec<f64> = active_freqs.iter().map(|f| two_pi * f).collect();
    let (grid, grid_truncated) = build_frequency_grid(&table, &active_freqs, &active_dampings);
    if grid_truncated {
        warnings.push(format!(
            "PSD frequency grid reached the {MAX_SUBINTERVALS}-interval limit; high-frequency off-resonant regions were integrated on a coarser grid"
        ));
    }

    let (cq, input_ms) = modal_covariance(&table, input.interpolation, &grid, &omegas, &active_dampings, &active_gammas)?;
    warnings.extend(faint_input(input_ms.max(0.0).sqrt()));
    warnings.extend(modes_below_table(&active_gammas, &active_freqs, table.first().map_or(0.0, |p| p[0])));
    // The whole mass first: what the supports hold is only worth finding when that is not reached.
    let moved: f64 = active_gammas.iter().map(|g| g * g).sum();
    if moved < ENOUGH_MASS * direction.iter().zip(freq.total_mass_axis).map(|(e, m)| e * e * m).sum::<f64>() {
        // An axis with no mass of its own is no rigid motion of the model (a radius).
        let along: [f64; 3] = std::array::from_fn(|d| if freq.total_mass_axis[d] > 0.0 { direction[d] } else { 0.0 });
        let free = crate::analysis::free_mass(model, &resolved, &mesh, freq, along, limits)?;
        let band = [active_freqs.iter().copied().fold(0.0, f64::max), table.last().map_or(0.0, |p| p[0])];
        warnings.extend(missing_modes(&active_gammas, &omegas, &cq, free, input_ms.max(0.0).sqrt(), band));
    }

    let shapes: Vec<&[[f64; 3]]> = active_indices.iter().map(|&idx| freq.modes.get(idx).map_or(&[][..], |mode| mode.shape.as_slice())).collect();
    let (disp_1sigma, disp_3sigma, disp_mag_1sigma, disp_mag_3sigma) = superpose_displacements(&shapes, &cq, n_nodes)?;

    // Modal nodal stresses for RMS stress components and exact Segalman–Preumont RMS von Mises,
    // per stress surface; a node reports the surface with the larger RMS von Mises stress.
    let (stress_1sigma, stress_3sigma, vm_1sigma, vm_3sigma) = match layers {
        Some(layers) => {
            let mut modal_stresses: Vec<Vec<Vec<[f64; 6]>>> = Vec::with_capacity(m);
            for &idx in &active_indices {
                fieldcraft_model::progress::check()?;
                let mode = freq.modes.get(idx).ok_or_else(|| Error::Internal(format!("mode index {idx} out of range")))?;
                modal_stresses.push(mode_nodal_stresses(&mesh, &mode.shape, &mode.rotation, &mode.point_shape, layers)?);
            }
            superpose_stresses(&modal_stresses, &cq, layers, n_nodes)?
        }
        None => Default::default(),
    };

    let modal_rms = (0..m).map(|i| cq.get(i * m + i).copied().unwrap_or(0.0).max(0.0).sqrt()).collect();

    Ok(PsdResult {
        step: freq.step.clone(),
        nodes: freq.nodes.clone(),
        direction,
        modes_used: m,
        input_rms_acceleration: input_ms.max(0.0).sqrt(),
        displacement_1sigma: disp_1sigma,
        displacement_3sigma: disp_3sigma,
        displacement_mag_1sigma: disp_mag_1sigma,
        displacement_mag_3sigma: disp_mag_3sigma,
        stress_1sigma,
        stress_3sigma,
        von_mises_1sigma: vm_1sigma,
        von_mises_3sigma: vm_3sigma,
        modal_rms,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The mass the modes can move is what all of them together move, with either mass matrix and
    /// under supports along no axis: held nodes' share and coupled motions left out as in the modes.
    #[test]
    fn the_free_mass_is_that_of_all_modes() {
        use fieldcraft_model::{BoundaryCondition, Procedure, Set, Step, Symmetry, Target};
        let mut m = build_solid_cantilever_model();
        let tip: Vec<u32> = m.nodes().iter().filter(|(_, x)| (x.xyz[0] - 1.0).abs() < 1e-9).map(|(n, _)| *n).collect();
        m.add_set("tip", Set { nodes: tip, ..Set::default() }).unwrap();
        let slide = BoundaryCondition::Symmetry { target: Target::Set("tip".into()), plane: Symmetry::from_normal([1.0, 1.0, 0.0]).unwrap() };
        m.add_boundary_condition("slide", slide).unwrap();
        let clamp = m.steps().iter().flat_map(|s| s.boundary_conditions.clone()).next().unwrap();
        for (name, conditions) in [("Clamped", vec![clamp.clone()]), ("Sliding", vec![clamp, "slide".into()])] {
            let mut step = Step::new(name, Procedure::Frequency { modes: 200, min_hz: None, max_hz: None });
            step.boundary_conditions = conditions.into_iter().collect();
            m.add_step(step, None).unwrap();
            for mass in [crate::MassKind::Consistent, crate::MassKind::Lumped] {
                let limits = Limits::default();
                let f = crate::solve_frequency(&m, Some(name), &crate::FrequencyOptions { mass, shift: None }, &limits).unwrap();
                assert_eq!(f.modes.len(), if name == "Clamped" { 108 } else { 99 });
                let resolved = m.resolve().unwrap();
                let mesh = Mesh::new(&m, &resolved, limits.max_dofs).unwrap();
                for direction in [[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.6, 0.8, 0.0]] {
                    let all: f64 = f.modes.iter().map(|q| q.participation.iter().zip(direction).map(|(g, e)| g * e).sum::<f64>().powi(2)).sum();
                    let free = crate::analysis::free_mass(&m, &resolved, &mesh, &f, direction, &limits).unwrap();
                    assert!((free / all - 1.0).abs() < 1e-8, "{name} {mass:?} {direction:?}: {free} against {all}");
                    assert!(free < f.total_mass);
                }
            }
        }
    }

    #[test]
    fn hostile_psd_inputs_are_refused() {
        let model = Model::default();
        let empty = FrequencyResult {
            step: "Modes".into(),
            nodes: vec![1],
            reference_points: Vec::new(),
            modes: Vec::new(),
            total_mass: 1.0,
            stats: crate::Stats { dofs: 3, equations: 3, factor_entries: 3, lanczos_vectors: 1 },
            warnings: Vec::new(),
            total_mass_axis: [1.0; 3],
            center_of_mass: [0.0; 3],
            total_inertia: [0.0; 3],
        };
        let valid_input = PsdInput {
            direction: [1.0, 0.0, 0.0],
            damping: PsdDamping::Uniform(0.02),
            table: vec![[1.0, 1.0], [100.0, 1.0]],
            interpolation: PsdInterpolation::LogLog,
            max_modes: None,
        };
        assert!(solve_psd(&model, &empty, &valid_input, &Limits::default()).is_err());

        assert!(normalize_direction([0.0, 0.0, 0.0]).is_err());
        assert!(normalize_direction([f64::NAN, 1.0, 0.0]).is_err());
        assert!(validate_table(&[[10.0, 1.0]]).is_err());
        assert!(validate_table(&[[10.0, 1.0], [5.0, 1.0]]).is_err());
        assert!(validate_table(&[[10.0, -1.0], [20.0, 1.0]]).is_err());
        assert!(validate_table(&[[-1.0, 1.0], [20.0, 1.0]]).is_err());
        assert!(validate_table(&[[1.0, f64::INFINITY], [20.0, 1.0]]).is_err());

        // Dense spectrum exceeding MAX_SUBINTERVALS flags truncation instead of dropping silently.
        let dense_freqs: Vec<f64> = (1..=1_500).map(|i| i as f64).collect();
        let dense_dampings = vec![0.01; dense_freqs.len()];
        let (grid, truncated) = build_frequency_grid(&[[0.5, 1.0], [2_000.0, 1.0]], &dense_freqs, &dense_dampings);
        assert!(truncated, "expected MAX_SUBINTERVALS truncation flag");
        assert_eq!(grid.last().copied(), Some(2_000.0));
    }

    /// Two close modes under white noise: every entry of `C_q`, the cross-modal term included,
    /// is the closed form `Γ_i Γ_j S₀ (ζ_iω_i + ζ_jω_j) / D` with
    /// `D = (ω_i² − ω_j²)² + 4 (ζ_iω_i + ζ_jω_j)(ζ_iω_i ω_j² + ζ_jω_j ω_i²)` (the residues of
    /// `∫₀^∞ Re[H_i H_j*] df`; Crandall & Mark 1963, §5), and for `i = j` it is Miles' `S₀/(8 ζ ω³)`.
    #[test]
    fn two_mode_covariance_is_the_closed_form_with_its_cross_term() {
        let two_pi = 2.0 * std::f64::consts::PI;
        let (freqs, zetas, gammas, s0) = ([10.0, 13.0], [0.05, 0.08], [1.5, -0.7], 2.0);
        // A band reaching 10³ times the highest mode leaves a tail of order ζ (ω/ω_max)³ ≈ 1e-10.
        let table = [[0.0, s0], [1.0e3 * freqs[1], s0]];
        let (grid, truncated) = build_frequency_grid(&table, &freqs, &zetas);
        assert!(!truncated);
        let omegas = freqs.map(|f| two_pi * f);
        let (cq, input_ms) = modal_covariance(&table, PsdInterpolation::Linear, &grid, &omegas, &zetas, &gammas).unwrap();
        assert!((input_ms / (s0 * table[1][0]) - 1.0).abs() < 1e-12, "{input_ms}");
        for (i, j) in [(0, 0), (1, 1), (0, 1), (1, 0)] {
            let a = zetas[i] * omegas[i] + zetas[j] * omegas[j];
            let d = (omegas[i].powi(2) - omegas[j].powi(2)).powi(2)
                + 4.0 * a * (zetas[i] * omegas[i] * omegas[j].powi(2) + zetas[j] * omegas[j] * omegas[i].powi(2));
            let want = gammas[i] * gammas[j] * s0 * a / d;
            assert!((cq[i * 2 + j] / want - 1.0).abs() < 1e-8, "C[{i}][{j}] = {} against {want}", cq[i * 2 + j]);
        }
        let miles = gammas[0] * gammas[0] * s0 / (8.0 * zetas[0] * omegas[0].powi(3));
        assert!((cq[0] / miles - 1.0).abs() < 1e-8, "{} against Miles {miles}", cq[0]);
        assert!(cq[1] < 0.0, "modes with opposite participation anti-correlate");
    }

    /// The steel strip of #2097, 100 × 60 × 3 mm, a mass on its free edge, shaken from 20 to 2000 Hz.
    /// Three modes give its bending and nothing of its motion in its own plane, which has its
    /// first resonance higher in the band; along its length no mode found moves at all.
    #[test]
    fn modes_that_leave_out_the_response_are_said() {
        let mut m = Model::default();
        let label = |i: u32, j: u32| 1 + i + 11 * j;
        for j in 0..=6 {
            for i in 0..=10 {
                m.set_node(label(i, j), [0.01 * f64::from(i), 0.01 * f64::from(j), 0.0]).unwrap();
            }
        }
        for j in 0..6 {
            for i in 0..10 {
                let corners = vec![label(i, j), label(i + 1, j), label(i + 1, j + 1), label(i, j + 1)];
                m.set_element(1 + i + 10 * j, fieldcraft_model::ElementKind::Quad4, corners).unwrap();
            }
        }
        use fieldcraft_model::{BoundaryCondition, Elastic, Formulation, Material, Procedure, Set, Step, Target};
        m.add_set("all", Set { elements: (1..=60).collect(), ..Set::default() }).unwrap();
        m.add_set("root", Set { nodes: (0..=6).map(|j| label(0, j)).collect(), ..Set::default() }).unwrap();
        let elastic = Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 });
        m.add_material("steel", Material { elastic, density: Some(7850.0), ..Material::default() }).unwrap();
        let kind = fieldcraft_model::SectionKind::Shell { thickness: 0.003, offset: 0.0, points: 5 };
        let formulation = Formulation::default();
        m.add_section("s", fieldcraft_model::Section { set: "all".into(), material: "steel".into(), kind, formulation, reference_point: None })
            .unwrap();
        m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        let limits = Limits::default();
        let warned = |modes: u32, direction: [f64; 3], end: f64| {
            let mut m = m.clone();
            let mut step = Step::new("Modes", Procedure::Frequency { modes, min_hz: None, max_hz: None });
            step.boundary_conditions = std::iter::once("fix".to_string()).collect();
            m.add_step(step, None).unwrap();
            let f = crate::solve_frequency(&m, None, &crate::FrequencyOptions::default(), &limits).unwrap();
            let input = PsdInput {
                direction,
                damping: PsdDamping::Uniform(0.02),
                table: vec![[20.0, 4.0], [end, 4.0]],
                interpolation: PsdInterpolation::LogLog,
                max_modes: None,
            };
            let r = solve_psd(&m, &f, &input, &limits).unwrap();
            let largest = r.von_mises_1sigma.iter().copied().fold(0.0, f64::max);
            (largest, r.warnings.iter().find(|w| w.contains("of the free mass along the direction")).cloned())
        };
        for direction in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]] {
            let (few, said) = warned(3, direction, 8000.0);
            assert!(said.as_ref().is_some_and(|w| w.contains("resonances may be missing")), "{said:?}");
            let (many, _) = warned(30, direction, 8000.0);
            assert!(few < 1e-3 * many, "{few} {many}");
        }
        // Bending, all its modes in the band found: they move less than 90 % of the mass, and more
        // of them change nothing.
        let (few, said) = warned(2, [0.0, 0.0, 1.0], 300.0);
        let (many, none) = warned(30, [0.0, 0.0, 1.0], 300.0);
        assert!((few / many - 1.0).abs() < 0.01 && said.is_none() && none.is_none(), "{few} {many} {said:?} {none:?}");
        // In its plane, below every mode that moves there: no resonance is missed, the response is.
        let (_, said) = warned(3, [0.0, 1.0, 0.0], 100.0);
        assert!(said.as_ref().is_some_and(|w| w.contains("what the rest adds")), "{said:?}");
    }

    /// What counts of the mass: 85 % moved and an input that ends exactly at the only mode is no
    /// missing resonance, one above it is; 90 % is enough.
    #[test]
    fn the_input_s_end_decides_whether_a_resonance_is_missing() {
        let (f, w) = (100.0, 2.0 * std::f64::consts::PI * 100.0);
        // The mode's RMS acceleration is 5 times the input's.
        let cq = [(5.0 / (w * w)) * (5.0 / (w * w))];
        let said = |mass: f64, end: f64| missing_modes(&[0.85f64.sqrt()], &[w], &cq, mass, 1.0, [f, end]);
        assert!(said(1.0, f).is_none() && said(0.9, 1e6).is_none());
        assert!(said(1.0, f * (1.0 + 1e-12)).is_some_and(|t| t.contains("resonances may be missing")));
    }

    /// A table 0.04 typed for G²/Hz and read in (mm/s²)²/Hz is far weaker than anyone can feel; the
    /// weakest usual one, read right, is not.
    #[test]
    fn a_table_without_its_unit_is_said() {
        let rms = |s: f64| (s * 1980.0).sqrt();
        let said = faint_input(rms(0.04 * 1e-6)).unwrap();
        assert!(said.contains("9.075e-4 g RMS") && said.contains("G²/Hz"), "{said}");
        assert!(faint_input(rms(0.04 * fieldcraft_model::units::STANDARD_GRAVITY.powi(2))).is_none());
        assert!(faint_input(PERCEPTIBLE).is_none() && faint_input(0.0).is_some());
    }

    /// The bracket of a truck: 27 Hz moves 38 % of the mass, 150 Hz 49 %, a third mode 6 %.
    #[test]
    fn modes_below_the_table_are_said() {
        let (gammas, freqs) = ([0.38f64, 0.49, 0.06].map(f64::sqrt), [27.0, 150.0, 480.0]);
        let said = |start: f64| modes_below_table(&gammas, &freqs, start);
        assert!(said(5.0).is_none() && said(27.0).is_none());
        assert!(said(40.0).is_some_and(|t| t.contains("above 1 mode(s) with 40.9 %") && t.contains("27.000 Hz")));
        assert!(said(200.0).is_some_and(|t| t.contains("above 2 mode(s)") && t.contains("150.000 Hz")));
        assert!(modes_below_table(&[0.1, 1.0], &[27.0, 150.0], 40.0).is_none());
        assert!(modes_below_table(&[0.0], &[27.0], 40.0).is_none());
    }

    /// A mass on a spring, as much mass on its held base: its one mode is all there is, although it
    /// moves half of the model's mass, so an input that goes on above it misses nothing.
    #[test]
    fn mass_on_a_held_node_is_not_missing() {
        use fieldcraft_model::{BoundaryCondition, Direction, Mass, PointMass, Procedure, Set, Spring, Step, Target};
        let mut m = Model::default();
        let set = |name: &str| Target::Set(name.into());
        for (l, name) in [(1, "base"), (2, "mass")] {
            m.set_node(l, [f64::from(l), 0.0, 0.0]).unwrap();
            m.add_set(name, Set { nodes: vec![l], ..Set::default() }).unwrap();
            m.add_mass(name, PointMass { target: set(name), mass: Some(Mass::Isotropic(2.5)), inertia: None }).unwrap();
        }
        let spring = Spring::Spring { first: set("base"), second: Some(set("mass")), direction: Direction::Dof(1), stiffness: 1e4 };
        m.add_spring("k", spring).unwrap();
        m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: set("base") }).unwrap();
        m.add_boundary_condition(
            "guide",
            BoundaryCondition::Displacement { target: set("mass"), values: [None, Some(0.0), Some(0.0), None, None, None] },
        )
        .unwrap();
        let mut step = Step::new("Modes", Procedure::Frequency { modes: 1, min_hz: None, max_hz: None });
        step.boundary_conditions = ["fix", "guide"].map(String::from).into_iter().collect();
        m.add_step(step, None).unwrap();
        let f = crate::solve_frequency(&m, None, &crate::FrequencyOptions::default(), &Limits::default()).unwrap();
        assert!((f.modes[0].participation[0].powi(2) / f.total_mass_axis[0] - 0.5).abs() < 1e-12);
        let input = PsdInput {
            direction: [1.0, 0.0, 0.0],
            damping: PsdDamping::Uniform(0.02),
            table: vec![[1.0, 4.0], [1e4, 4.0]],
            interpolation: PsdInterpolation::LogLog,
            max_modes: None,
        };
        let r = solve_psd(&m, &f, &input, &Limits::default()).unwrap();
        assert!(r.warnings.is_empty(), "{:?}", r.warnings);
    }

    /// A sprung point mass beside a block: its mode has the same norm with either mass matrix. With a mode of
    /// the block too the matrix is known; with that one alone the smaller mass counts.
    #[test]
    fn a_point_masss_mode_does_not_choose_the_mass_matrix() {
        use fieldcraft_model::{BoundaryCondition, Direction, Mass, PointMass, Procedure, Set, Spring, Step, Target};
        let mut m = build_solid_cantilever_model();
        m.set_node(9000, [5.0, 0.0, 0.0]).unwrap();
        m.add_set("lone", Set { nodes: vec![9000], ..Set::default() }).unwrap();
        let lone = Target::Set("lone".into());
        m.add_mass("lone", PointMass { target: lone.clone(), mass: Some(Mass::Isotropic(3.0)), inertia: None }).unwrap();
        m.add_spring("lone", Spring::Spring { first: lone.clone(), second: None, direction: Direction::Dof(1), stiffness: 1e5 }).unwrap();
        m.add_boundary_condition("lone", BoundaryCondition::Displacement { target: lone, values: [None, Some(0.0), Some(0.0), None, None, None] })
            .unwrap();
        let clamp = m.steps().iter().flat_map(|s| s.boundary_conditions.clone()).next().unwrap();
        let limits = Limits::default();
        let resolved = m.resolve().unwrap();
        let mesh = Mesh::new(&m, &resolved, limits.max_dofs).unwrap();
        for (name, modes) in [("One", 1), ("Two", 2), ("All", 200)] {
            let mut step = Step::new(name, Procedure::Frequency { modes, min_hz: None, max_hz: None });
            step.boundary_conditions = [clamp.clone(), "lone".into()].into_iter().collect();
            m.add_step(step, None).unwrap();
        }
        let solve = |name: &str, mass| crate::solve_frequency(&m, Some(name), &crate::FrequencyOptions { mass, shift: None }, &limits).unwrap();
        let along = [1.0, 0.0, 0.0];
        let kinds = [crate::MassKind::Consistent, crate::MassKind::Lumped];
        let all = kinds.map(|mass| solve("All", mass).modes.iter().map(|q| q.participation[0].powi(2)).sum::<f64>());
        assert!((all[0] / all[1] - 1.0).abs() > 1e-3, "{all:?}");
        for (mass, want) in kinds.into_iter().zip(all) {
            for (name, want) in [("Two", want), ("One", all[0].min(all[1]))] {
                let free = crate::analysis::free_mass(&m, &resolved, &mesh, &solve(name, mass), along, &limits).unwrap();
                assert!((free / want - 1.0).abs() < 1e-8, "{name} {mass:?}: {free} against {want}");
            }
        }
    }

    /// Seven springs from a held base, each to a node of its own, the last one without mass, and a very
    /// heavy node that moves across: the frequency step solves it, and so does the PSD, which counts the
    /// six masses along X.
    #[test]
    fn a_node_without_mass_stops_nothing() {
        use fieldcraft_model::{BoundaryCondition, Direction, Mass, PointMass, Procedure, Set, Spring, Step, Target};
        let mut m = Model::default();
        let set = |n: u32| Target::Set(format!("n{n}"));
        let mut step = Step::new("Modes", Procedure::Frequency { modes: 4, min_hz: None, max_hz: None });
        for n in 0..=8u32 {
            m.set_node(n + 1, [f64::from(n), 0.0, 0.0]).unwrap();
            m.add_set(&format!("n{n}"), Set { nodes: vec![n + 1], ..Set::default() }).unwrap();
            let along = if n == 0 || n == 8 { Some(0.0) } else { None };
            let across = if n == 8 { None } else { Some(0.0) };
            let values = [along, across, Some(0.0), None, None, None];
            m.add_boundary_condition(&format!("b{n}"), BoundaryCondition::Displacement { target: set(n), values }).unwrap();
            step.boundary_conditions.insert(format!("b{n}"));
            if n > 0 {
                let spring = Spring::Spring {
                    first: set(0),
                    second: Some(set(n)),
                    direction: Direction::Dof(if n == 8 { 2 } else { 1 }),
                    stiffness: 1e4 * f64::from(n),
                };
                m.add_spring(&format!("k{n}"), spring).unwrap();
            }
            if n > 0 && n != 7 {
                let mass = if n == 8 { 1e10 } else { 2.5 };
                m.add_mass(&format!("m{n}"), PointMass { target: set(n), mass: Some(Mass::Isotropic(mass)), inertia: None }).unwrap();
            }
        }
        // A mass of (1, 1, 10¹⁰) on a slope of normal n = (1, 1, −2): along X it has
        // 1 − (n·r)²/(nᵀ M⁻¹ n) = 1/2 free.
        m.set_node(10, [9.0, 0.0, 0.0]).unwrap();
        m.add_set("n9", Set { nodes: vec![10], ..Set::default() }).unwrap();
        m.add_mass("m9", PointMass { target: set(9), mass: Some(Mass::Directional([1.0, 1.0, 1e10])), inertia: None }).unwrap();
        for d in 1..=3 {
            let ground = Spring::Spring { first: set(9), second: None, direction: Direction::Dof(d), stiffness: 1e5 };
            m.add_spring(&format!("g{d}"), ground).unwrap();
        }
        let plane = fieldcraft_model::Symmetry::from_normal([1.0, 1.0, -2.0]).unwrap();
        m.add_boundary_condition("slope", BoundaryCondition::Symmetry { target: set(9), plane }).unwrap();
        step.boundary_conditions.insert("slope".into());
        m.add_step(step, None).unwrap();
        let limits = Limits::default();
        let f = crate::solve_frequency(&m, None, &crate::FrequencyOptions::default(), &limits).unwrap();
        let resolved = m.resolve().unwrap();
        let mesh = Mesh::new(&m, &resolved, limits.max_dofs).unwrap();
        let free = crate::analysis::free_mass(&m, &resolved, &mesh, &f, [1.0, 0.0, 0.0], &limits).unwrap();
        assert!((free / 15.5 - 1.0).abs() < 1e-6, "{free}");
        let input = PsdInput {
            direction: [1.0, 0.0, 0.0],
            damping: PsdDamping::Uniform(0.02),
            table: vec![[1.0, 4.0], [1e4, 4.0]],
            interpolation: PsdInterpolation::LogLog,
            max_modes: None,
        };
        let r = solve_psd(&m, &f, &input, &limits).unwrap();
        assert!(r.displacement_1sigma.iter().any(|u| u[0] > 0.0));
    }

    fn next_unit(state: &mut u64) -> f64 {
        let mut x = *state;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        *state = x;
        ((x >> 11) as f64) * (1.0 / ((1u64 << 53) as f64)) * 2.0 - 1.0
    }

    /// Higham's `γ_n = n u / (1 - n u)` for IEEE 754 binary64 unit roundoff `u = ε / 2`
    /// (N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM, 2002, §3.1).
    fn higham_gamma(n: usize) -> f64 {
        let nu = (n as f64) * (0.5 * f64::EPSILON);
        assert!(nu < 1.0, "Higham gamma requires n*u < 1, got {nu}");
        nu / (1.0 - nu)
    }

    /// Strict upper bound on `|fl(sqrt(max(v_got, 0))) - fl(sqrt(max(v_ref, 0)))|` given
    /// `|v_got - v_ref| <= dv`, including `0.5 ulp <= u` rounding on each IEEE 754 `sqrt`.
    fn sqrt_error_bound(v_ref: f64, dv: f64, got_rms: f64, want_rms: f64) -> f64 {
        let u = 0.5 * f64::EPSILON;
        let v = v_ref.max(0.0);
        let s = v.sqrt();
        let delta = if dv == 0.0 {
            0.0
        } else if v == 0.0 {
            dv.sqrt()
        } else if dv < v {
            // Cancellation-free max of `sqrt(v + dv) - sqrt(v)` and `sqrt(v) - sqrt(v - dv)`.
            dv / (s + (v - dv).sqrt())
        } else {
            (dv / ((v + dv).sqrt() + s)).max(s)
        };
        delta * (1.0 + 2.0 * u) + u * (got_rms.abs() + want_rms.abs())
    }

    /// Upper bound on `|fl(3 * got_1sigma) - fl(3 * want_1sigma)|` given `bound_1sigma`.
    fn three_sigma_error_bound(bound_1sigma: f64, got_3sigma: f64, want_3sigma: f64) -> f64 {
        let u = 0.5 * f64::EPSILON;
        3.0 * bound_1sigma + u * (got_3sigma.abs() + want_3sigma.abs())
    }

    /// Absolute-value majorant `B_abs(a, b) >= |von_mises_bilinear(a, b)|` for Higham rounding
    /// bounds on `σ_iᵀ A σ_j`.
    fn von_mises_bilinear_abs(a: &[f64; 6], b: &[f64; 6]) -> f64 {
        let a = a.map(f64::abs);
        let b = b.map(f64::abs);
        let normal = 0.5 * ((a[0] + a[1]) * (b[0] + b[1]) + (a[1] + a[2]) * (b[1] + b[2]) + (a[2] + a[0]) * (b[2] + b[0]));
        let shear = 3.0 * (a[3] * b[3] + a[4] * b[4] + a[5] * b[5]);
        normal + shear
    }

    struct SuperposedField<'a, const K: usize> {
        comp_1sigma: &'a [[f64; K]],
        comp_3sigma: &'a [[f64; K]],
        scalar_1sigma: &'a [f64],
        scalar_3sigma: &'a [f64],
    }

    /// Verify displacement superposition against the original scalar double-loop within the exact
    /// Higham floating-point summation bound `|v_got - v_ref| <= (γ_{2m} + γ_{m²+1}) Σ |C_ij||u_i||u_j|`
    /// propagated through `sqrt(max(v, 0))` and the `3σ` scaling.
    fn assert_displacements_within_higham_bound(got: SuperposedField<'_, 3>, shapes: &[&[[f64; 3]]], cq: &[f64], n_nodes: usize, label: &str) {
        assert_eq!(got.comp_1sigma.len(), n_nodes, "{label}: disp_1sigma length");
        assert_eq!(got.comp_3sigma.len(), n_nodes, "{label}: disp_3sigma length");
        assert_eq!(got.scalar_1sigma.len(), n_nodes, "{label}: disp_mag_1sigma length");
        assert_eq!(got.scalar_3sigma.len(), n_nodes, "{label}: disp_mag_3sigma length");
        let m = shapes.len();
        let g_ref = higham_gamma(m * m + 1);
        let g_tiled = higham_gamma(2 * m);
        // Divide by `1 - g_ref` so rounding in accumulating `abs_sum` itself cannot understate the bound.
        let var_factor = (g_ref + g_tiled) / (1.0 - g_ref);
        let g_mag_add = higham_gamma(2);
        for node in 0..n_nodes {
            let mut var = [0.0; 3];
            let mut abs_sum = [0.0; 3];
            for i in 0..m {
                let Some(ui) = shapes[i].get(node) else { continue };
                for j in 0..m {
                    let c = cq[i * m + j];
                    if c == 0.0 {
                        continue;
                    }
                    let Some(uj) = shapes[j].get(node) else { continue };
                    let c_abs = c.abs();
                    for k in 0..3 {
                        var[k] += ui[k] * uj[k] * c;
                        abs_sum[k] += ui[k].abs() * uj[k].abs() * c_abs;
                    }
                }
            }
            let want_d1 = var.map(|v| v.max(0.0).sqrt());
            let want_d3 = want_d1.map(|v| 3.0 * v);
            let mut dv = [0.0; 3];
            for k in 0..3 {
                dv[k] = var_factor * abs_sum[k];
                let b1 = sqrt_error_bound(var[k], dv[k], got.comp_1sigma[node][k], want_d1[k]);
                let err1 = (got.comp_1sigma[node][k] - want_d1[k]).abs();
                assert!(
                    err1 <= b1,
                    "{label} disp_1sigma[{node}][{k}]: got {:.15e}, want {:.15e}, err {err1:.3e} > Higham bound {b1:.3e} (dv={:.3e}, abs_sum={:.3e})",
                    got.comp_1sigma[node][k],
                    want_d1[k],
                    dv[k],
                    abs_sum[k]
                );
                let b3 = three_sigma_error_bound(b1, got.comp_3sigma[node][k], want_d3[k]);
                let err3 = (got.comp_3sigma[node][k] - want_d3[k]).abs();
                assert!(
                    err3 <= b3,
                    "{label} disp_3sigma[{node}][{k}]: got {:.15e}, want {:.15e}, err {err3:.3e} > Higham bound {b3:.3e}",
                    got.comp_3sigma[node][k],
                    want_d3[k]
                );
            }
            let v_mag = var[0].max(0.0) + var[1].max(0.0) + var[2].max(0.0);
            let want_m1 = v_mag.sqrt();
            let want_m3 = 3.0 * want_m1;
            let dv_mag = (dv[0] + dv[1] + dv[2]) * (1.0 + g_mag_add) + 2.0 * g_mag_add * v_mag / (1.0 - g_mag_add);
            let bm1 = sqrt_error_bound(v_mag, dv_mag, got.scalar_1sigma[node], want_m1);
            let em1 = (got.scalar_1sigma[node] - want_m1).abs();
            assert!(
                em1 <= bm1,
                "{label} disp_mag_1sigma[{node}]: got {:.15e}, want {want_m1:.15e}, err {em1:.3e} > Higham bound {bm1:.3e}",
                got.scalar_1sigma[node]
            );
            let bm3 = three_sigma_error_bound(bm1, got.scalar_3sigma[node], want_m3);
            let em3 = (got.scalar_3sigma[node] - want_m3).abs();
            assert!(
                em3 <= bm3,
                "{label} disp_mag_3sigma[{node}]: got {:.15e}, want {want_m3:.15e}, err {em3:.3e} > Higham bound {bm3:.3e}",
                got.scalar_3sigma[node]
            );
        }
    }

    /// Verify stress and Segalman–Preumont von Mises superposition against the original scalar
    /// double-loop within exact Higham floating-point summation bounds.
    fn assert_stresses_within_higham_bound(
        got: SuperposedField<'_, 6>,
        modal_stresses: &[Vec<Vec<[f64; 6]>>],
        cq: &[f64],
        layers: usize,
        n_nodes: usize,
        label: &str,
    ) {
        assert_eq!(got.comp_1sigma.len(), n_nodes, "{label}: stress_1sigma length");
        assert_eq!(got.comp_3sigma.len(), n_nodes, "{label}: stress_3sigma length");
        assert_eq!(got.scalar_1sigma.len(), n_nodes, "{label}: vm_1sigma length");
        assert_eq!(got.scalar_3sigma.len(), n_nodes, "{label}: vm_3sigma length");
        let m = modal_stresses.len();
        let g_ref = higham_gamma(m * m + 1);
        let g_tiled = higham_gamma(2 * m);
        let svar_factor = (g_ref + g_tiled) / (1.0 - g_ref);
        let g_vm_ref = higham_gamma(m * m + 6);
        let g_vm_tiled = higham_gamma(2 * m + 6);
        let vm_factor = (g_vm_ref + g_vm_tiled) / (1.0 - g_vm_ref);

        for node in 0..n_nodes {
            let mut layer_svar = Vec::with_capacity(layers);
            let mut layer_s_abs = Vec::with_capacity(layers);
            let mut layer_vm_var = Vec::with_capacity(layers);
            let mut layer_vm_abs = Vec::with_capacity(layers);
            let mut layer_v1 = Vec::with_capacity(layers);
            let mut layer_s1 = Vec::with_capacity(layers);
            let mut best_layer: Option<usize> = None;

            for layer in 0..layers {
                let mut svar = [0.0; 6];
                let mut s_abs = [0.0; 6];
                let mut vm_var = 0.0;
                let mut vm_abs = 0.0;
                for i in 0..m {
                    let Some(si) = modal_stresses.get(i).and_then(|v| v.get(layer)).and_then(|v| v.get(node)) else { continue };
                    for j in 0..m {
                        let c = cq[i * m + j];
                        if c == 0.0 {
                            continue;
                        }
                        let Some(sj) = modal_stresses.get(j).and_then(|v| v.get(layer)).and_then(|v| v.get(node)) else { continue };
                        let c_abs = c.abs();
                        for k in 0..6 {
                            svar[k] += si[k] * sj[k] * c;
                            s_abs[k] += si[k].abs() * sj[k].abs() * c_abs;
                        }
                        vm_var += c * von_mises_bilinear(si, sj);
                        vm_abs += c_abs * von_mises_bilinear_abs(si, sj);
                    }
                }
                let v1 = vm_var.max(0.0).sqrt();
                let s1 = svar.map(|v| v.max(0.0).sqrt());
                if best_layer.is_none_or(|b| v1 > layer_v1[b]) {
                    best_layer = Some(layer);
                }
                layer_svar.push(svar);
                layer_s_abs.push(s_abs);
                layer_vm_var.push(vm_var);
                layer_vm_abs.push(vm_abs);
                layer_v1.push(v1);
                layer_s1.push(s1);
            }

            let Some(best) = best_layer else { continue };
            let want_v1 = layer_v1[best];
            let want_v3 = 3.0 * want_v1;
            // `max` over layers is 1-Lipschitz, so the max-layer von Mises error is bounded by
            // the largest single-layer Higham von Mises bound.
            let b_v1 = (0..layers)
                .map(|l| sqrt_error_bound(layer_vm_var[l], vm_factor * layer_vm_abs[l], got.scalar_1sigma[node], layer_v1[l]))
                .fold(0.0, f64::max);
            let err_v1 = (got.scalar_1sigma[node] - want_v1).abs();
            assert!(
                err_v1 <= b_v1,
                "{label} vm_1sigma[{node}]: got {:.15e}, want {want_v1:.15e}, err {err_v1:.3e} > Higham bound {b_v1:.3e}",
                got.scalar_1sigma[node]
            );
            let b_v3 = three_sigma_error_bound(b_v1, got.scalar_3sigma[node], want_v3);
            let err_v3 = (got.scalar_3sigma[node] - want_v3).abs();
            assert!(
                err_v3 <= b_v3,
                "{label} vm_3sigma[{node}]: got {:.15e}, want {want_v3:.15e}, err {err_v3:.3e} > Higham bound {b_v3:.3e}",
                got.scalar_3sigma[node]
            );

            // Any layer whose von Mises interval overlaps the winning layer's interval could win
            // the `v1 > w` comparison under floating-point reassociation; `got` must match at
            // least one plausible winning layer within that layer's Higham component bounds.
            let best_vm_err = sqrt_error_bound(layer_vm_var[best], vm_factor * layer_vm_abs[best], want_v1, want_v1);
            let matches_layer = |l: usize| -> bool {
                (0..6).all(|k| {
                    let dv = svar_factor * layer_s_abs[l][k];
                    let b1 = sqrt_error_bound(layer_svar[l][k], dv, got.comp_1sigma[node][k], layer_s1[l][k]);
                    let b3 = three_sigma_error_bound(b1, got.comp_3sigma[node][k], 3.0 * layer_s1[l][k]);
                    (got.comp_1sigma[node][k] - layer_s1[l][k]).abs() <= b1 && (got.comp_3sigma[node][k] - 3.0 * layer_s1[l][k]).abs() <= b3
                })
            };
            let plausible_match = (0..layers).any(|l| {
                let err_l = sqrt_error_bound(layer_vm_var[l], vm_factor * layer_vm_abs[l], layer_v1[l], layer_v1[l]);
                layer_v1[l] + err_l >= want_v1 - best_vm_err && matches_layer(l)
            });
            assert!(
                plausible_match,
                "{label} stress[{node}]: got 1sigma={:?} 3sigma={:?} outside Higham bound for winning layer {best} (want 1sigma={:?})",
                got.comp_1sigma[node], got.comp_3sigma[node], layer_s1[best]
            );
        }
    }

    fn assert_psd_bit_identical(a: &PsdResult, b: &PsdResult, label: &str) {
        assert_eq!(a.nodes, b.nodes, "{label}: nodes");
        assert_eq!(a.modes_used, b.modes_used, "{label}: modes_used");
        assert_eq!(a.input_rms_acceleration.to_bits(), b.input_rms_acceleration.to_bits(), "{label}: input_rms");
        assert_eq!(a.modal_rms.len(), b.modal_rms.len(), "{label}: modal_rms len");
        for (i, (x, y)) in a.modal_rms.iter().zip(&b.modal_rms).enumerate() {
            assert_eq!(x.to_bits(), y.to_bits(), "{label}: modal_rms[{i}]");
        }
        for (i, (x, y)) in a.displacement_1sigma.iter().flatten().zip(b.displacement_1sigma.iter().flatten()).enumerate() {
            assert_eq!(x.to_bits(), y.to_bits(), "{label}: disp_1sigma[{i}]");
        }
        for (i, (x, y)) in a.displacement_3sigma.iter().flatten().zip(b.displacement_3sigma.iter().flatten()).enumerate() {
            assert_eq!(x.to_bits(), y.to_bits(), "{label}: disp_3sigma[{i}]");
        }
        for (i, (x, y)) in a.displacement_mag_1sigma.iter().zip(&b.displacement_mag_1sigma).enumerate() {
            assert_eq!(x.to_bits(), y.to_bits(), "{label}: disp_mag_1sigma[{i}]");
        }
        for (i, (x, y)) in a.displacement_mag_3sigma.iter().zip(&b.displacement_mag_3sigma).enumerate() {
            assert_eq!(x.to_bits(), y.to_bits(), "{label}: disp_mag_3sigma[{i}]");
        }
        for (i, (x, y)) in a.stress_1sigma.iter().flatten().zip(b.stress_1sigma.iter().flatten()).enumerate() {
            assert_eq!(x.to_bits(), y.to_bits(), "{label}: stress_1sigma[{i}]");
        }
        for (i, (x, y)) in a.stress_3sigma.iter().flatten().zip(b.stress_3sigma.iter().flatten()).enumerate() {
            assert_eq!(x.to_bits(), y.to_bits(), "{label}: stress_3sigma[{i}]");
        }
        for (i, (x, y)) in a.von_mises_1sigma.iter().zip(&b.von_mises_1sigma).enumerate() {
            assert_eq!(x.to_bits(), y.to_bits(), "{label}: vm_1sigma[{i}]");
        }
        for (i, (x, y)) in a.von_mises_3sigma.iter().zip(&b.von_mises_3sigma).enumerate() {
            assert_eq!(x.to_bits(), y.to_bits(), "{label}: vm_3sigma[{i}]");
        }
    }

    fn build_solid_cantilever_model() -> Model {
        use fieldcraft_model::{BoundaryCondition, Elastic, ElementKind, Formulation, Material, Procedure, Section, SectionKind, Set, Step, Target};
        let (nx, ny, nz) = (4u32, 2u32, 2u32);
        let (lx, ly, lz) = (1.0, 0.2, 0.21);
        let mut model = Model::default();
        let node_id = |i: u32, j: u32, k: u32| 1 + i + (nx + 1) * (j + (ny + 1) * k);
        let mut root_nodes = Vec::new();
        for k in 0..=nz {
            for j in 0..=ny {
                for i in 0..=nx {
                    let id = node_id(i, j, k);
                    model
                        .set_node(id, [lx * f64::from(i) / f64::from(nx), ly * f64::from(j) / f64::from(ny), lz * f64::from(k) / f64::from(nz)])
                        .unwrap();
                    if i == 0 {
                        root_nodes.push(id);
                    }
                }
            }
        }
        let mut elems = Vec::new();
        let mut el = 1u32;
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    model
                        .set_element(
                            el,
                            ElementKind::Hex8,
                            vec![
                                node_id(i, j, k),
                                node_id(i + 1, j, k),
                                node_id(i + 1, j + 1, k),
                                node_id(i, j + 1, k),
                                node_id(i, j, k + 1),
                                node_id(i + 1, j, k + 1),
                                node_id(i + 1, j + 1, k + 1),
                                node_id(i, j + 1, k + 1),
                            ],
                        )
                        .unwrap();
                    elems.push(el);
                    el += 1;
                }
            }
        }
        model.add_set("all", Set { elements: elems, ..Set::default() }).unwrap();
        model.add_set("root", Set { nodes: root_nodes, ..Set::default() }).unwrap();
        model
            .add_material(
                "Steel",
                Material { elastic: Some(Elastic::Isotropic { young: 200.0e9, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
            )
            .unwrap();
        model
            .add_section(
                "solid",
                Section {
                    set: "all".into(),
                    material: "Steel".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_step(Step::new("Modes", Procedure::Frequency { modes: 6, min_hz: None, max_hz: None }), None).unwrap();
        model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        model.set_boundary_condition_active("Modes", "clamp", true).unwrap();
        model
    }

    fn build_shell_plate_model() -> Model {
        use fieldcraft_model::{BoundaryCondition, Elastic, ElementKind, Formulation, Material, Procedure, Section, SectionKind, Set, Step, Target};
        let (nx, ny) = (8u32, 8u32);
        let (lx, ly) = (1.0, 1.05);
        let mut model = Model::default();
        let node_id = |i: u32, j: u32| 1 + i + (nx + 1) * j;
        let mut root_nodes = Vec::new();
        for j in 0..=ny {
            for i in 0..=nx {
                let id = node_id(i, j);
                model.set_node(id, [lx * f64::from(i) / f64::from(nx), ly * f64::from(j) / f64::from(ny), 0.0]).unwrap();
                if i == 0 {
                    root_nodes.push(id);
                }
            }
        }
        let mut elems = Vec::new();
        let mut el = 1u32;
        for j in 0..ny {
            for i in 0..nx {
                model.set_element(el, ElementKind::Quad4, vec![node_id(i, j), node_id(i + 1, j), node_id(i + 1, j + 1), node_id(i, j + 1)]).unwrap();
                elems.push(el);
                el += 1;
            }
        }
        model.add_set("all", Set { elements: elems, ..Set::default() }).unwrap();
        model.add_set("root", Set { nodes: root_nodes, ..Set::default() }).unwrap();
        model
            .add_material(
                "Al",
                Material { elastic: Some(Elastic::Isotropic { young: 70.0e9, poisson: 0.33 }), density: Some(2700.0), ..Material::default() },
            )
            .unwrap();
        model
            .add_section(
                "shell",
                Section {
                    set: "all".into(),
                    material: "Al".into(),
                    kind: SectionKind::Shell { thickness: 0.02, offset: 0.0, points: 5 },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_step(Step::new("Modes", Procedure::Frequency { modes: 6, min_hz: None, max_hz: None }), None).unwrap();
        model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        model.set_boundary_condition_active("Modes", "clamp", true).unwrap();
        model
    }

    fn verify_model_psd_parity_and_determinism(model: &Model, direction: [f64; 3], label: &str) {
        let freq = crate::solve_frequency(model, Some("Modes"), &crate::FrequencyOptions::default(), &Limits::default()).unwrap();
        let input = PsdInput {
            direction,
            damping: PsdDamping::Uniform(0.05),
            table: vec![[1.0, 2.0], [5000.0, 2.0]],
            interpolation: PsdInterpolation::LogLog,
            max_modes: None,
        };
        let psd_1 = parallel::with_threads(1, || solve_psd(model, &freq, &input, &Limits::default())).unwrap();
        let psd_4 = parallel::with_threads(4, || solve_psd(model, &freq, &input, &Limits::default())).unwrap();
        assert_psd_bit_identical(&psd_1, &psd_4, label);

        // Compute the exact original double-loop reference from the model's modal covariance and
        // modal stresses, and verify non-diagonal cross-mode covariance is genuinely non-zero.
        let dir = normalize_direction(input.direction).unwrap();
        let resolved = model.resolve().unwrap();
        let mesh = Mesh::new(model, &resolved, Limits::default().max_dofs).unwrap();
        let layers = stress_layers(&mesh).unwrap();
        let highest = freq.modes.iter().map(|m| m.frequency).filter(|f| f.is_finite()).fold(0.0, f64::max);
        let mut active_indices = Vec::new();
        let mut active_freqs = Vec::new();
        let mut active_gammas = Vec::new();
        for (idx, mode) in freq.modes.iter().enumerate() {
            if is_rigid_mode(mode.frequency, highest) {
                continue;
            }
            active_indices.push(idx);
            active_freqs.push(mode.frequency);
            active_gammas.push(dir[0] * mode.participation[0] + dir[1] * mode.participation[1] + dir[2] * mode.participation[2]);
        }
        let m = active_indices.len();
        let dampings = vec![0.05; m];
        let omegas: Vec<f64> = active_freqs.iter().map(|f| 2.0 * std::f64::consts::PI * f).collect();
        let (grid, _) = build_frequency_grid(&input.table, &active_freqs, &dampings);
        let (cq, _) = modal_covariance(&input.table, input.interpolation, &grid, &omegas, &dampings, &active_gammas).unwrap();
        let mut max_offdiag = 0.0_f64;
        for i in 0..m {
            for j in (i + 1)..m {
                max_offdiag = max_offdiag.max(cq[i * m + j].abs());
            }
        }
        assert!(max_offdiag > 0.0, "{label}: expected non-zero off-diagonal covariance C_ij");

        let shapes: Vec<&[[f64; 3]]> = active_indices.iter().map(|&idx| freq.modes[idx].shape.as_slice()).collect();
        assert_displacements_within_higham_bound(
            SuperposedField {
                comp_1sigma: &psd_1.displacement_1sigma,
                comp_3sigma: &psd_1.displacement_3sigma,
                scalar_1sigma: &psd_1.displacement_mag_1sigma,
                scalar_3sigma: &psd_1.displacement_mag_3sigma,
            },
            &shapes,
            &cq,
            freq.nodes.len(),
            label,
        );

        let mut modal_stresses = Vec::with_capacity(m);
        for &idx in &active_indices {
            let mode = &freq.modes[idx];
            let s1 = parallel::with_threads(1, || mode_nodal_stresses(&mesh, &mode.shape, &mode.rotation, &mode.point_shape, layers)).unwrap();
            let s4 = parallel::with_threads(4, || mode_nodal_stresses(&mesh, &mode.shape, &mode.rotation, &mode.point_shape, layers)).unwrap();
            assert_eq!(s1.len(), s4.len());
            for (l1, l4) in s1.iter().zip(&s4) {
                for (a, b) in l1.as_flattened().iter().zip(l4.as_flattened()) {
                    assert_eq!(a.to_bits(), b.to_bits(), "{label}: mode_nodal_stresses 1 vs 4 threads");
                }
            }
            modal_stresses.push(s1);
        }
        assert_stresses_within_higham_bound(
            SuperposedField {
                comp_1sigma: &psd_1.stress_1sigma,
                comp_3sigma: &psd_1.stress_3sigma,
                scalar_1sigma: &psd_1.von_mises_1sigma,
                scalar_3sigma: &psd_1.von_mises_3sigma,
            },
            &modal_stresses,
            &cq,
            layers,
            freq.nodes.len(),
            label,
        );

        // Verify cancellation propagates through mode_nodal_stresses (including the parallel shell loop).
        let progress = fieldcraft_model::progress::Progress::new();
        progress.cancel();
        let mode0 = &freq.modes[active_indices[0]];
        fieldcraft_model::progress::scoped(Some(progress), || {
            assert_eq!(
                mode_nodal_stresses(&mesh, &mode0.shape, &mode0.rotation, &mode0.point_shape, layers),
                Err(Error::Model(fieldcraft_model::Error::Cancelled))
            );
        });
    }

    #[test]
    fn psd_modal_superposition_matches_reference_and_is_thread_deterministic() {
        // 1. Direct kernel verification spanning > NODE_TILE nodes, non-multiple of SUB_TILE,
        //    non-multiple of 4 modes (m = 11), 2 stress layers, non-diagonal cross-mode covariance
        //    C_ij != 0, and a zero-participation mode exercising the sparse skip path.
        let n_nodes = NODE_TILE + SUB_TILE - 10; // 310 nodes
        let m = 11;
        let layers = 2;
        let mut rng = 0x9e37_79b9_7f4a_7c15_u64;
        let shapes_owned: Vec<Vec<[f64; 3]>> =
            (0..m).map(|_| (0..n_nodes).map(|_| [next_unit(&mut rng), next_unit(&mut rng), next_unit(&mut rng)]).collect()).collect();
        let shapes: Vec<&[[f64; 3]]> = shapes_owned.iter().map(Vec::as_slice).collect();
        let modal_stresses: Vec<Vec<Vec<[f64; 6]>>> = (0..m)
            .map(|_| {
                (0..layers)
                    .map(|_| {
                        (0..n_nodes)
                            .map(|_| {
                                [
                                    next_unit(&mut rng),
                                    next_unit(&mut rng),
                                    next_unit(&mut rng),
                                    next_unit(&mut rng),
                                    next_unit(&mut rng),
                                    next_unit(&mut rng),
                                ]
                            })
                            .collect()
                    })
                    .collect()
            })
            .collect();

        // Build a symmetric PSD covariance matrix from close modes (with mode 5 having gamma = 0).
        let freqs: Vec<f64> = (0..m).map(|i| 40.0 + 3.5 * i as f64).collect();
        let dampings = vec![0.04; m];
        let gammas: Vec<f64> = (0..m)
            .map(|i| {
                if i == 5 {
                    0.0
                } else if i.is_multiple_of(2) {
                    1.3
                } else {
                    -0.9
                }
            })
            .collect();
        let table = [[1.0, 1.5], [1000.0, 1.5]];
        let (grid, _) = build_frequency_grid(&table, &freqs, &dampings);
        let omegas: Vec<f64> = freqs.iter().map(|f| 2.0 * std::f64::consts::PI * f).collect();
        let (cq, _) = modal_covariance(&table, PsdInterpolation::LogLog, &grid, &omegas, &dampings, &gammas).unwrap();
        assert!(is_symmetric(&cq, m));
        assert!(cq[1].abs() > 0.0, "expected non-zero cross-mode covariance");

        let (d1_1t, d3_1t, m1_1t, m3_1t) = parallel::with_threads(1, || superpose_displacements(&shapes, &cq, n_nodes)).unwrap();
        let (d1_4t, d3_4t, m1_4t, m3_4t) = parallel::with_threads(4, || superpose_displacements(&shapes, &cq, n_nodes)).unwrap();
        assert_displacements_within_higham_bound(
            SuperposedField { comp_1sigma: &d1_1t, comp_3sigma: &d3_1t, scalar_1sigma: &m1_1t, scalar_3sigma: &m3_1t },
            &shapes,
            &cq,
            n_nodes,
            "sym",
        );
        for (a, b) in d1_1t.as_flattened().iter().zip(d1_4t.as_flattened()) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
        for (a, b) in d3_1t.as_flattened().iter().zip(d3_4t.as_flattened()) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
        for (a, b) in m1_1t.iter().zip(&m1_4t) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
        for (a, b) in m3_1t.iter().zip(&m3_4t) {
            assert_eq!(a.to_bits(), b.to_bits());
        }

        let (s1_1t, s3_1t, v1_1t, v3_1t) = parallel::with_threads(1, || superpose_stresses(&modal_stresses, &cq, layers, n_nodes)).unwrap();
        let (s1_4t, s3_4t, v1_4t, v3_4t) = parallel::with_threads(4, || superpose_stresses(&modal_stresses, &cq, layers, n_nodes)).unwrap();
        assert_stresses_within_higham_bound(
            SuperposedField { comp_1sigma: &s1_1t, comp_3sigma: &s3_1t, scalar_1sigma: &v1_1t, scalar_3sigma: &v3_1t },
            &modal_stresses,
            &cq,
            layers,
            n_nodes,
            "sym",
        );
        for (a, b) in s1_1t.as_flattened().iter().zip(s1_4t.as_flattened()) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
        for (a, b) in s3_1t.as_flattened().iter().zip(s3_4t.as_flattened()) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
        for (a, b) in v1_1t.iter().zip(&v1_4t) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
        for (a, b) in v3_1t.iter().zip(&v3_4t) {
            assert_eq!(a.to_bits(), b.to_bits());
        }

        // 2. Non-symmetric covariance fallback path must also match the reference double-loop.
        let mut cq_asym = cq.clone();
        cq_asym[1] *= 1.37;
        assert!(!is_symmetric(&cq_asym, m));
        let (ad1, ad3, am1, am3) = superpose_displacements(&shapes, &cq_asym, n_nodes).unwrap();
        assert_displacements_within_higham_bound(
            SuperposedField { comp_1sigma: &ad1, comp_3sigma: &ad3, scalar_1sigma: &am1, scalar_3sigma: &am3 },
            &shapes,
            &cq_asym,
            n_nodes,
            "asym",
        );
        let (as1, as3, av1, av3) = superpose_stresses(&modal_stresses, &cq_asym, layers, n_nodes).unwrap();
        assert_stresses_within_higham_bound(
            SuperposedField { comp_1sigma: &as1, comp_3sigma: &as3, scalar_1sigma: &av1, scalar_3sigma: &av3 },
            &modal_stresses,
            &cq_asym,
            layers,
            n_nodes,
            "asym",
        );

        // 3. Cancellation must propagate identically through parallel tiled superposition.
        let progress = fieldcraft_model::progress::Progress::new();
        progress.cancel();
        fieldcraft_model::progress::scoped(Some(progress), || {
            assert_eq!(superpose_displacements(&shapes, &cq, n_nodes), Err(Error::Model(fieldcraft_model::Error::Cancelled)));
            assert_eq!(superpose_stresses(&modal_stresses, &cq, layers, n_nodes), Err(Error::Model(fieldcraft_model::Error::Cancelled)));
        });

        // 4. End-to-end solid and shell PSD solves (1 vs 4 threads + Higham summation bound parity).
        let solid = build_solid_cantilever_model();
        verify_model_psd_parity_and_determinism(&solid, [0.2, 1.0, 1.0], "solid_cantilever");

        let shell = build_shell_plate_model();
        verify_model_psd_parity_and_determinism(&shell, [0.3, 0.4, 1.0], "shell_plate");
    }

    #[test]
    fn beam_and_mixed_models_report_displacements_without_stresses() {
        use fieldcraft_model::{
            BeamProfile, BoundaryCondition, Elastic, ElementKind, Formulation, Material, Procedure, Section as ModelSection, SectionKind, Set, Step,
            Target,
        };

        // 1. Mixed shell plate + beam2 stiffener: displacements at every node (including the
        //    shell-only node 3), deterministic across threads, zero stress output everywhere,
        //    warning naming the first beam element (2, not shell element 1).
        let mut mixed = Model::default();
        for (label, xyz) in [(1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]), (3, [1.0, 1.0, 0.0]), (4, [0.0, 1.0, 0.0])] {
            mixed.set_node(label, xyz).unwrap();
        }
        mixed.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        mixed.set_element(2, ElementKind::Beam2, vec![1, 2]).unwrap();
        mixed.add_set("plate", Set { elements: vec![1], ..Set::default() }).unwrap();
        mixed.add_set("stiffener", Set { elements: vec![2], ..Set::default() }).unwrap();
        mixed.add_set("root", Set { nodes: vec![1, 4], ..Set::default() }).unwrap();
        mixed
            .add_material(
                "Al",
                Material { elastic: Some(Elastic::Isotropic { young: 70.0e9, poisson: 0.33 }), density: Some(2700.0), ..Material::default() },
            )
            .unwrap();
        mixed
            .add_section(
                "plate",
                ModelSection {
                    set: "plate".into(),
                    material: "Al".into(),
                    kind: SectionKind::Shell { thickness: 0.02, offset: 0.0, points: 5 },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        mixed
            .add_section(
                "stiffener",
                ModelSection {
                    set: "stiffener".into(),
                    material: "Al".into(),
                    kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.02, height: 0.04 }, orientation: [0.0, 1.0, 0.0] },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        mixed.add_step(Step::new("Modes", Procedure::Frequency { modes: 4, min_hz: None, max_hz: None }), None).unwrap();
        mixed.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        mixed.set_boundary_condition_active("Modes", "clamp", true).unwrap();

        let freq = crate::solve_frequency(&mixed, Some("Modes"), &crate::FrequencyOptions::default(), &Limits::default()).unwrap();
        let input = PsdInput {
            direction: [0.0, 0.0, 1.0],
            damping: PsdDamping::Uniform(0.02),
            table: vec![[1.0, 2.0], [5000.0, 2.0]],
            interpolation: PsdInterpolation::LogLog,
            max_modes: None,
        };
        let psd_1 = parallel::with_threads(1, || solve_psd(&mixed, &freq, &input, &Limits::default())).unwrap();
        let psd_4 = parallel::with_threads(4, || solve_psd(&mixed, &freq, &input, &Limits::default())).unwrap();
        assert_psd_bit_identical(&psd_1, &psd_4, "shell_with_beam_stiffener");
        assert_eq!(psd_1.displacement_1sigma.len(), freq.nodes.len());
        for label in [2u32, 3] {
            let idx = psd_1.nodes.binary_search(&label).unwrap();
            let u1 = psd_1.displacement_1sigma[idx][2];
            let u3 = psd_1.displacement_3sigma[idx][2];
            assert!(u1 > 0.0 && u1.is_finite(), "node {label}: u1={u1}");
            assert!((u3 - 3.0 * u1).abs() <= 1e-12 * u3, "node {label}: u3={u3} vs 3*u1={}", 3.0 * u1);
        }
        assert!(psd_1.stress_1sigma.is_empty());
        assert!(psd_1.stress_3sigma.is_empty());
        assert!(psd_1.von_mises_1sigma.is_empty());
        assert!(psd_1.von_mises_3sigma.is_empty());
        assert!(
            psd_1.warnings.iter().any(|w| w.contains("no stresses, at any node") && w.contains("element 2")),
            "unexpected warnings: {:?}",
            psd_1.warnings
        );

        // 2. Three-node Timoshenko beam (beam3): also takes the beam path cleanly.
        let mut beam3 = Model::default();
        beam3.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        beam3.set_node(2, [0.5, 0.0, 0.0]).unwrap();
        beam3.set_node(3, [1.0, 0.0, 0.0]).unwrap();
        beam3.set_element(10, ElementKind::Beam3, vec![1, 3, 2]).unwrap();
        beam3.add_set("all", Set { elements: vec![10], ..Set::default() }).unwrap();
        beam3.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
        beam3
            .add_material(
                "Steel",
                Material { elastic: Some(Elastic::Isotropic { young: 200.0e9, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
            )
            .unwrap();
        beam3
            .add_section(
                "rod",
                ModelSection {
                    set: "all".into(),
                    material: "Steel".into(),
                    kind: SectionKind::Beam { profile: BeamProfile::Circle { radius: 0.02 }, orientation: [0.0, 0.0, 1.0] },
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        beam3.add_step(Step::new("Modes", Procedure::Frequency { modes: 2, min_hz: None, max_hz: None }), None).unwrap();
        beam3.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        beam3.set_boundary_condition_active("Modes", "clamp", true).unwrap();

        let freq3 = crate::solve_frequency(&beam3, Some("Modes"), &crate::FrequencyOptions::default(), &Limits::default()).unwrap();
        let input3 = PsdInput { direction: [0.0, 1.0, 0.0], ..input };
        let psd3 = solve_psd(&beam3, &freq3, &input3, &Limits::default()).unwrap();
        let tip = psd3.nodes.binary_search(&3).unwrap();
        assert!(psd3.displacement_1sigma[tip][1] > 0.0 && psd3.displacement_1sigma[tip][1].is_finite());
        assert!(psd3.stress_1sigma.is_empty() && psd3.stress_3sigma.is_empty());
        assert!(psd3.von_mises_1sigma.is_empty() && psd3.von_mises_3sigma.is_empty());
        assert!(
            psd3.warnings.iter().any(|w| w.contains("no stresses, at any node") && w.contains("element 10")),
            "unexpected warnings: {:?}",
            psd3.warnings
        );
    }

    #[test]
    #[ignore = "benchmark: run explicitly with -- --ignored --nocapture"]
    fn bench_psd_modal_superposition_scaling() {
        let n_nodes = 50_000;
        let m = 80;
        let layers = 1;
        let mut rng = 0x517c_c1b7_2722_0a95_u64;
        let shapes_owned: Vec<Vec<[f64; 3]>> =
            (0..m).map(|_| (0..n_nodes).map(|_| [next_unit(&mut rng), next_unit(&mut rng), next_unit(&mut rng)]).collect()).collect();
        let shapes: Vec<&[[f64; 3]]> = shapes_owned.iter().map(Vec::as_slice).collect();
        let modal_stresses: Vec<Vec<Vec<[f64; 6]>>> = (0..m)
            .map(|_| {
                vec![
                    (0..n_nodes)
                        .map(|_| {
                            [
                                next_unit(&mut rng),
                                next_unit(&mut rng),
                                next_unit(&mut rng),
                                next_unit(&mut rng),
                                next_unit(&mut rng),
                                next_unit(&mut rng),
                            ]
                        })
                        .collect(),
                ]
            })
            .collect();

        let freqs: Vec<f64> = (0..m).map(|i| 20.0 + 10.0 * i as f64).collect();
        let dampings = vec![0.02; m];
        let gammas: Vec<f64> = (0..m).map(|i| if i.is_multiple_of(2) { 1.0 } else { -0.8 }).collect();
        let table = [[1.0, 1.0], [2000.0, 1.0]];
        let (grid, _) = build_frequency_grid(&table, &freqs, &dampings);
        let omegas: Vec<f64> = freqs.iter().map(|f| 2.0 * std::f64::consts::PI * f).collect();
        let (cq, _) = modal_covariance(&table, PsdInterpolation::LogLog, &grid, &omegas, &dampings, &gammas).unwrap();

        let run_once = |threads: usize| {
            parallel::with_threads(threads, || {
                let t0 = std::time::Instant::now();
                let (d1, _, m1, _) = superpose_displacements(&shapes, &cq, n_nodes).unwrap();
                let disp_ms = t0.elapsed().as_secs_f64() * 1000.0;
                let t1 = std::time::Instant::now();
                let (s1, _, v1, _) = superpose_stresses(&modal_stresses, &cq, layers, n_nodes).unwrap();
                let stress_ms = t1.elapsed().as_secs_f64() * 1000.0;
                let checksum: f64 = m1.iter().copied().sum::<f64>() + v1.iter().copied().sum::<f64>();
                let mut bits = 0u64;
                for &x in d1.as_flattened().iter().chain(&m1).chain(s1.as_flattened()).chain(&v1) {
                    bits = bits.rotate_left(7) ^ x.to_bits();
                }
                (disp_ms, stress_ms, checksum, bits)
            })
        };

        let (d1_ms, s1_ms, sum_1, bits_1) = run_once(1);
        let total_1 = d1_ms + s1_ms;
        println!(
            "bench_psd_modal_superposition_scaling: nodes={n_nodes} modes={m} threads=1 disp_ms={d1_ms:.3} stress_ms={s1_ms:.3} total_ms={total_1:.3} checksum={sum_1:.12e} bits={bits_1:#018x}"
        );

        let default_threads = parallel::default_threads();
        let (dn_ms, sn_ms, sum_n, bits_n) = run_once(default_threads);
        let total_n = dn_ms + sn_ms;
        let speedup = total_1 / total_n.max(1e-9);
        println!(
            "bench_psd_modal_superposition_scaling: nodes={n_nodes} modes={m} threads={default_threads} disp_ms={dn_ms:.3} stress_ms={sn_ms:.3} total_ms={total_n:.3} speedup={speedup:.2}x checksum={sum_n:.12e} bits={bits_n:#018x}"
        );
        assert_eq!(bits_1, bits_n, "1-thread vs {default_threads}-thread output must be bit-identical");
    }
}
