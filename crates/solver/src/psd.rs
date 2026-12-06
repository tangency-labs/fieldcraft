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
use crate::system::{Mesh, StructuralKernel, kind_spread};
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

/// Sub-tile size inside each parallel tile so four `t_i` accumulators and one source mode slice
/// stay L1d-resident (`4 * 64 * 6 * 8 = 12 KiB`).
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
    /// surface (a shell's top or bottom) where the RMS von Mises stress is larger.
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

/// The stress surfaces of a model's nodes: a shell's top and bottom, and the one stress of every
/// other element on both.
fn stress_layers(mesh: &Mesh) -> Result<usize> {
    let mut layers = 1;
    for s in &mesh.structural {
        match s.kernel()? {
            StructuralKernel::Shell(_) | StructuralKernel::AxiShell(_) => layers = 2,
            StructuralKernel::Beam(_) | StructuralKernel::Beam3(_) => {
                return Err(Error::NotSupported(format!(
                    "random-vibration stress of the beam element {} (a model with beams has displacements only)",
                    s.label
                )));
            }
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
    let all_shells = parallel::map_grained(mesh.structural.len(), GRAIN, |i| -> Result<_> {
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
    if cq.len() != m * m {
        return false;
    }
    for i in 0..m {
        for j in (i + 1)..m {
            if cq[i * m + j] != cq[j * m + i] {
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
        let out = &mut dst[i * len..(i + 1) * len];
        if let Some(src) = mode.get(start..start + len) {
            out.copy_from_slice(src);
        } else {
            let avail = mode.len().saturating_sub(start).min(len);
            if avail > 0 {
                out[..avail].copy_from_slice(&mode[start..start + avail]);
            }
            out[avail..].fill([0.0; K]);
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
    let n = src.len().min(d0.len()).min(d1.len()).min(d2.len()).min(d3.len());
    let src = &src[..n];
    let d0 = &mut d0[..n];
    let d1 = &mut d1[..n];
    let d2 = &mut d2[..n];
    let d3 = &mut d3[..n];
    for f in 0..n {
        let x = src[f];
        d0[f] += w[0] * x;
        d1[f] += w[1] * x;
        d2[f] += w[2] * x;
        d3[f] += w[3] * x;
    }
}

#[inline]
fn axpy4_sparse(d0: &mut [f64], d1: &mut [f64], d2: &mut [f64], d3: &mut [f64], src: &[f64], w: [f64; 4]) {
    if w[0] != 0.0 && w[1] != 0.0 && w[2] != 0.0 && w[3] != 0.0 {
        axpy4(d0, d1, d2, d3, src, w);
    } else {
        if w[0] != 0.0 {
            axpy(d0, src, w[0]);
        }
        if w[1] != 0.0 {
            axpy(d1, src, w[1]);
        }
        if w[2] != 0.0 {
            axpy(d2, src, w[2]);
        }
        if w[3] != 0.0 {
            axpy(d3, src, w[3]);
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
    if symmetric {
        let mut i = 0;
        while i + 4 <= m {
            let row0 = i * m;
            let row1 = (i + 1) * m;
            let row2 = (i + 2) * m;
            let row3 = (i + 3) * m;
            let s0 = s_sub[i * sub_len..(i + 1) * sub_len].as_flattened();
            let s1 = s_sub[(i + 1) * sub_len..(i + 2) * sub_len].as_flattened();
            let s2 = s_sub[(i + 2) * sub_len..(i + 3) * sub_len].as_flattened();
            let s3 = s_sub[(i + 3) * sub_len..(i + 4) * sub_len].as_flattened();
            {
                let d0 = t0[..sub_len].as_flattened_mut();
                let d1 = t1[..sub_len].as_flattened_mut();
                let d2 = t2[..sub_len].as_flattened_mut();
                let d3 = t3[..sub_len].as_flattened_mut();
                scale_copy(d0, s0, cq[row0 + i]);
                scale_copy(d1, s1, cq[row1 + i + 1]);
                scale_copy(d2, s2, cq[row2 + i + 2]);
                scale_copy(d3, s3, cq[row3 + i + 3]);

                let c01 = 2.0 * cq[row0 + i + 1];
                if c01 != 0.0 {
                    axpy(d0, s1, c01);
                }
                let c02 = 2.0 * cq[row0 + i + 2];
                let c12 = 2.0 * cq[row1 + i + 2];
                if c02 != 0.0 {
                    axpy(d0, s2, c02);
                }
                if c12 != 0.0 {
                    axpy(d1, s2, c12);
                }
                let c03 = 2.0 * cq[row0 + i + 3];
                let c13 = 2.0 * cq[row1 + i + 3];
                let c23 = 2.0 * cq[row2 + i + 3];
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
                    let w = [2.0 * cq[row0 + j], 2.0 * cq[row1 + j], 2.0 * cq[row2 + j], 2.0 * cq[row3 + j]];
                    if w[0] == 0.0 && w[1] == 0.0 && w[2] == 0.0 && w[3] == 0.0 {
                        continue;
                    }
                    let sj = s_sub[j * sub_len..(j + 1) * sub_len].as_flattened();
                    axpy4_sparse(d0, d1, d2, d3, sj, w);
                }
            }
            accumulate(&s_sub[i * sub_len..(i + 1) * sub_len], &t0[..sub_len]);
            accumulate(&s_sub[(i + 1) * sub_len..(i + 2) * sub_len], &t1[..sub_len]);
            accumulate(&s_sub[(i + 2) * sub_len..(i + 3) * sub_len], &t2[..sub_len]);
            accumulate(&s_sub[(i + 3) * sub_len..(i + 4) * sub_len], &t3[..sub_len]);
            i += 4;
        }
        while i < m {
            let row = i * m;
            let si_nodes = &s_sub[i * sub_len..(i + 1) * sub_len];
            {
                let d0 = t0[..sub_len].as_flattened_mut();
                scale_copy(d0, si_nodes.as_flattened(), cq[row + i]);
                for j in (i + 1)..m {
                    let w = 2.0 * cq[row + j];
                    if w != 0.0 {
                        let sj = s_sub[j * sub_len..(j + 1) * sub_len].as_flattened();
                        axpy(d0, sj, w);
                    }
                }
            }
            accumulate(si_nodes, &t0[..sub_len]);
            i += 1;
        }
    } else {
        for i in 0..m {
            let row = i * m;
            let si_nodes = &s_sub[i * sub_len..(i + 1) * sub_len];
            {
                let d0 = t0[..sub_len].as_flattened_mut();
                d0.fill(0.0);
                for j in 0..m {
                    let w = cq[row + j];
                    if w != 0.0 {
                        let sj = s_sub[j * sub_len..(j + 1) * sub_len].as_flattened();
                        axpy(d0, sj, w);
                    }
                }
            }
            accumulate(si_nodes, &t0[..sub_len]);
        }
    }
}

/// Parallel, cache-tiled modal superposition for 1σ/3σ nodal displacement components and
/// resultant magnitudes across fixed `NODE_TILE` node tiles.
fn superpose_displacements(shapes: &[&[[f64; 3]]], cq: &[f64], n_nodes: usize) -> Result<(Vec<[f64; 3]>, Vec<[f64; 3]>, Vec<f64>, Vec<f64>)> {
    fieldcraft_model::progress::check()?;
    let m = shapes.len();
    if cq.len() != m * m {
        return Err(Error::Internal(format!("modal covariance has {} entries, expected {}", cq.len(), m * m)));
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
            var[..sub_len].fill([0.0; 3]);
            tile_modal_contraction(&u_sub, sub_len, m, cq, symmetric, &mut t0, &mut t1, &mut t2, &mut t3, |si_nodes, ti_nodes| {
                for p in 0..sub_len {
                    let si = si_nodes[p];
                    let ti = ti_nodes[p];
                    var[p][0] += si[0] * ti[0];
                    var[p][1] += si[1] * ti[1];
                    var[p][2] += si[2] * ti[2];
                }
            });
            for p in 0..sub_len {
                let v = var[p];
                let s1 = [libm::sqrt(v[0].max(0.0)), libm::sqrt(v[1].max(0.0)), libm::sqrt(v[2].max(0.0))];
                let mag1 = libm::sqrt(v[0].max(0.0) + v[1].max(0.0) + v[2].max(0.0));
                let out = sub_off + p;
                d1_tile[out] = s1;
                d3_tile[out] = s1.map(|x| 3.0 * x);
                m1_tile[out] = mag1;
                m3_tile[out] = 3.0 * mag1;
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
    if cq.len() != m * m {
        return Err(Error::Internal(format!("modal covariance has {} entries, expected {}", cq.len(), m * m)));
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
            worst[..sub_len].fill(None);
            for layer in 0..layers {
                let modes = &layer_modes[layer * m..(layer + 1) * m];
                gather_sub_tile(modes, sub_start, sub_len, &mut s_sub);
                svar[..sub_len].fill([0.0; 6]);
                vm_var[..sub_len].fill(0.0);
                tile_modal_contraction(&s_sub, sub_len, m, cq, symmetric, &mut t0, &mut t1, &mut t2, &mut t3, |si_nodes, ti_nodes| {
                    for p in 0..sub_len {
                        let si = &si_nodes[p];
                        let ti = &ti_nodes[p];
                        let dst = &mut svar[p];
                        for k in 0..6 {
                            dst[k] += si[k] * ti[k];
                        }
                        vm_var[p] += von_mises_bilinear(si, ti);
                    }
                });
                for p in 0..sub_len {
                    let v1 = libm::sqrt(vm_var[p].max(0.0));
                    if worst[p].is_none_or(|(w, _)| v1 > w) {
                        worst[p] = Some((v1, svar[p].map(|v| libm::sqrt(v.max(0.0)))));
                    }
                }
            }
            for p in 0..sub_len {
                if let Some((v1, s1)) = worst[p] {
                    let out = sub_off + p;
                    s1_tile[out] = s1;
                    s3_tile[out] = s1.map(|v| 3.0 * v);
                    vm1_tile[out] = v1;
                    vm3_tile[out] = 3.0 * v1;
                }
            }
        }
    });
    fieldcraft_model::progress::check()?;
    Ok((stress_1sigma, stress_3sigma, vm_1sigma, vm_3sigma))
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
    let layers = stress_layers(&mesh)?;
    let n_nodes = freq.nodes.len();
    // The modal stresses (m modes × surfaces × nodes × 6 numbers) are held at once.
    let stress_values = m.saturating_mul(layers).saturating_mul(n_nodes).saturating_mul(6);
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

    let shapes: Vec<&[[f64; 3]]> = active_indices.iter().map(|&idx| freq.modes.get(idx).map_or(&[][..], |mode| mode.shape.as_slice())).collect();
    let (disp_1sigma, disp_3sigma, disp_mag_1sigma, disp_mag_3sigma) = superpose_displacements(&shapes, &cq, n_nodes)?;

    // Modal nodal stresses for RMS stress components and exact Segalman–Preumont RMS von Mises,
    // per stress surface; a node reports the surface with the larger RMS von Mises stress.
    let mut modal_stresses: Vec<Vec<Vec<[f64; 6]>>> = Vec::with_capacity(m);
    for &idx in &active_indices {
        fieldcraft_model::progress::check()?;
        let Some(mode) = freq.modes.get(idx) else { continue };
        modal_stresses.push(mode_nodal_stresses(&mesh, &mode.shape, &mode.rotation, &mode.point_shape, layers)?);
    }

    let (stress_1sigma, stress_3sigma, vm_1sigma, vm_3sigma) = superpose_stresses(&modal_stresses, &cq, layers, n_nodes)?;

    let modal_rms = (0..m).map(|i| libm::sqrt(cq[i * m + i].max(0.0))).collect();

    Ok(PsdResult {
        step: freq.step.clone(),
        nodes: freq.nodes.clone(),
        direction,
        modes_used: m,
        input_rms_acceleration: libm::sqrt(input_ms.max(0.0)),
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

    fn next_unit(state: &mut u64) -> f64 {
        let mut x = *state;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        *state = x;
        ((x >> 11) as f64) * (1.0 / ((1u64 << 53) as f64)) * 2.0 - 1.0
    }

    /// Reference double-loop displacement superposition matching the original scalar implementation.
    fn ref_superpose_displacements(shapes: &[&[[f64; 3]]], cq: &[f64], n_nodes: usize) -> (Vec<[f64; 3]>, Vec<[f64; 3]>, Vec<f64>, Vec<f64>) {
        let m = shapes.len();
        let mut disp_1sigma = vec![[0.0; 3]; n_nodes];
        let mut disp_3sigma = vec![[0.0; 3]; n_nodes];
        let mut disp_mag_1sigma = vec![0.0; n_nodes];
        let mut disp_mag_3sigma = vec![0.0; n_nodes];
        for node in 0..n_nodes {
            let mut var = [0.0; 3];
            for i in 0..m {
                let Some(ui) = shapes[i].get(node) else { continue };
                for j in 0..m {
                    let c = cq[i * m + j];
                    if c == 0.0 {
                        continue;
                    }
                    let Some(uj) = shapes[j].get(node) else { continue };
                    for k in 0..3 {
                        var[k] += ui[k] * uj[k] * c;
                    }
                }
            }
            let s1 = var.map(|v| libm::sqrt(v.max(0.0)));
            let mag1 = libm::sqrt(var[0].max(0.0) + var[1].max(0.0) + var[2].max(0.0));
            disp_1sigma[node] = s1;
            disp_3sigma[node] = s1.map(|v| 3.0 * v);
            disp_mag_1sigma[node] = mag1;
            disp_mag_3sigma[node] = 3.0 * mag1;
        }
        (disp_1sigma, disp_3sigma, disp_mag_1sigma, disp_mag_3sigma)
    }

    /// Reference double-loop stress and Segalman–Preumont RMS von Mises superposition matching
    /// the original scalar implementation.
    fn ref_superpose_stresses(
        modal_stresses: &[Vec<Vec<[f64; 6]>>],
        cq: &[f64],
        layers: usize,
        n_nodes: usize,
    ) -> (Vec<[f64; 6]>, Vec<[f64; 6]>, Vec<f64>, Vec<f64>) {
        let m = modal_stresses.len();
        let mut stress_1sigma = vec![[0.0; 6]; n_nodes];
        let mut stress_3sigma = vec![[0.0; 6]; n_nodes];
        let mut vm_1sigma = vec![0.0; n_nodes];
        let mut vm_3sigma = vec![0.0; n_nodes];
        for node in 0..n_nodes {
            let mut worst: Option<(f64, [f64; 6])> = None;
            for layer in 0..layers {
                let mut svar = [0.0; 6];
                let mut vm_var = 0.0;
                for i in 0..m {
                    let Some(si) = modal_stresses.get(i).and_then(|v| v.get(layer)).and_then(|v| v.get(node)) else { continue };
                    for j in 0..m {
                        let c = cq[i * m + j];
                        if c == 0.0 {
                            continue;
                        }
                        let Some(sj) = modal_stresses.get(j).and_then(|v| v.get(layer)).and_then(|v| v.get(node)) else { continue };
                        for k in 0..6 {
                            svar[k] += si[k] * sj[k] * c;
                        }
                        vm_var += c * von_mises_bilinear(si, sj);
                    }
                }
                let v1 = libm::sqrt(vm_var.max(0.0));
                if worst.is_none_or(|(w, _)| v1 > w) {
                    worst = Some((v1, svar.map(|v| libm::sqrt(v.max(0.0)))));
                }
            }
            if let Some((v1, s1)) = worst {
                stress_1sigma[node] = s1;
                stress_3sigma[node] = s1.map(|v| 3.0 * v);
                vm_1sigma[node] = v1;
                vm_3sigma[node] = 3.0 * v1;
            }
        }
        (stress_1sigma, stress_3sigma, vm_1sigma, vm_3sigma)
    }

    fn assert_slice_rel_close(got: &[f64], want: &[f64], tol: f64, label: &str) {
        assert_eq!(got.len(), want.len(), "{label}: length mismatch");
        let max_val = want.iter().copied().map(f64::abs).fold(0.0, f64::max);
        let floor = max_val * 1e-3;
        for (idx, (&g, &w)) in got.iter().zip(want).enumerate() {
            let scale = w.abs().max(floor);
            if scale == 0.0 {
                assert_eq!(g, 0.0, "{label}[{idx}]: expected 0.0, got {g:.15e}");
            } else {
                let rel = (g - w).abs() / scale;
                assert!(rel < tol, "{label}[{idx}]: got {g:.15e}, want {w:.15e}, rel {rel:.3e} >= {tol:.3e}");
            }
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
        let (ref_d1, ref_d3, ref_m1, ref_m3) = ref_superpose_displacements(&shapes, &cq, freq.nodes.len());
        assert_slice_rel_close(psd_1.displacement_1sigma.as_flattened(), ref_d1.as_flattened(), 1e-12, &format!("{label} disp_1sigma"));
        assert_slice_rel_close(psd_1.displacement_3sigma.as_flattened(), ref_d3.as_flattened(), 1e-12, &format!("{label} disp_3sigma"));
        assert_slice_rel_close(&psd_1.displacement_mag_1sigma, &ref_m1, 1e-12, &format!("{label} disp_mag_1sigma"));
        assert_slice_rel_close(&psd_1.displacement_mag_3sigma, &ref_m3, 1e-12, &format!("{label} disp_mag_3sigma"));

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
        let (ref_s1, ref_s3, ref_v1, ref_v3) = ref_superpose_stresses(&modal_stresses, &cq, layers, freq.nodes.len());
        assert_slice_rel_close(psd_1.stress_1sigma.as_flattened(), ref_s1.as_flattened(), 1e-12, &format!("{label} stress_1sigma"));
        assert_slice_rel_close(psd_1.stress_3sigma.as_flattened(), ref_s3.as_flattened(), 1e-12, &format!("{label} stress_3sigma"));
        assert_slice_rel_close(&psd_1.von_mises_1sigma, &ref_v1, 1e-12, &format!("{label} vm_1sigma"));
        assert_slice_rel_close(&psd_1.von_mises_3sigma, &ref_v3, 1e-12, &format!("{label} vm_3sigma"));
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

        let (ref_d1, ref_d3, ref_m1, ref_m3) = ref_superpose_displacements(&shapes, &cq, n_nodes);
        let (d1_1t, d3_1t, m1_1t, m3_1t) = parallel::with_threads(1, || superpose_displacements(&shapes, &cq, n_nodes)).unwrap();
        let (d1_4t, d3_4t, m1_4t, m3_4t) = parallel::with_threads(4, || superpose_displacements(&shapes, &cq, n_nodes)).unwrap();
        assert_slice_rel_close(d1_1t.as_flattened(), ref_d1.as_flattened(), 1e-12, "sym disp_1sigma");
        assert_slice_rel_close(d3_1t.as_flattened(), ref_d3.as_flattened(), 1e-12, "sym disp_3sigma");
        assert_slice_rel_close(&m1_1t, &ref_m1, 1e-12, "sym disp_mag_1sigma");
        assert_slice_rel_close(&m3_1t, &ref_m3, 1e-12, "sym disp_mag_3sigma");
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

        let (ref_s1, ref_s3, ref_v1, ref_v3) = ref_superpose_stresses(&modal_stresses, &cq, layers, n_nodes);
        let (s1_1t, s3_1t, v1_1t, v3_1t) = parallel::with_threads(1, || superpose_stresses(&modal_stresses, &cq, layers, n_nodes)).unwrap();
        let (s1_4t, s3_4t, v1_4t, v3_4t) = parallel::with_threads(4, || superpose_stresses(&modal_stresses, &cq, layers, n_nodes)).unwrap();
        assert_slice_rel_close(s1_1t.as_flattened(), ref_s1.as_flattened(), 1e-12, "sym stress_1sigma");
        assert_slice_rel_close(s3_1t.as_flattened(), ref_s3.as_flattened(), 1e-12, "sym stress_3sigma");
        assert_slice_rel_close(&v1_1t, &ref_v1, 1e-12, "sym vm_1sigma");
        assert_slice_rel_close(&v3_1t, &ref_v3, 1e-12, "sym vm_3sigma");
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
        let (ref_ad1, _, ref_am1, _) = ref_superpose_displacements(&shapes, &cq_asym, n_nodes);
        let (ad1, _, am1, _) = superpose_displacements(&shapes, &cq_asym, n_nodes).unwrap();
        assert_slice_rel_close(ad1.as_flattened(), ref_ad1.as_flattened(), 1e-12, "asym disp_1sigma");
        assert_slice_rel_close(&am1, &ref_am1, 1e-12, "asym disp_mag_1sigma");
        let (ref_as1, _, ref_av1, _) = ref_superpose_stresses(&modal_stresses, &cq_asym, layers, n_nodes);
        let (as1, _, av1, _) = superpose_stresses(&modal_stresses, &cq_asym, layers, n_nodes).unwrap();
        assert_slice_rel_close(as1.as_flattened(), ref_as1.as_flattened(), 1e-12, "asym stress_1sigma");
        assert_slice_rel_close(&av1, &ref_av1, 1e-12, "asym vm_1sigma");

        // 3. Cancellation must propagate identically through parallel tiled superposition.
        let progress = fieldcraft_model::progress::Progress::new();
        progress.cancel();
        fieldcraft_model::progress::scoped(Some(progress), || {
            assert_eq!(superpose_displacements(&shapes, &cq, n_nodes), Err(Error::Model(fieldcraft_model::Error::Cancelled)));
            assert_eq!(superpose_stresses(&modal_stresses, &cq, layers, n_nodes), Err(Error::Model(fieldcraft_model::Error::Cancelled)));
        });

        // 4. End-to-end solid and shell PSD solves (1 vs 4 threads + <1e-12 parity).
        let solid = build_solid_cantilever_model();
        verify_model_psd_parity_and_determinism(&solid, [0.2, 1.0, 1.0], "solid_cantilever");

        let shell = build_shell_plate_model();
        verify_model_psd_parity_and_determinism(&shell, [0.3, 0.4, 1.0], "shell_plate");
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
