//! Stress–life (S–N) fatigue post-processing: Basquin and tabulated S–N curves, mean-stress
//! corrections, Palmgren–Miner linear cumulative damage, and ASTM E1049-85 rainflow cycle
//! counting.
//!
//! # Theory and references
//! - O. H. Basquin, "The exponential law of endurance tests", *Proc. ASTM* 10:625–630, 1910
//!   (`σ_a = σ_f' (2 N)^b`).
//! - N. E. Dowling, *Mechanical Behavior of Materials*, 4th ed., Pearson, 2013, Ch. 9.
//! - R. G. Budynas, J. K. Nisbett, *Shigley's Mechanical Engineering Design*, 11th ed.,
//!   McGraw-Hill, 2020, Ch. 6 (Modified Goodman, Gerber, Soderberg equivalent alternating stress
//!   and safety factors).
//! - K. N. Smith, P. Watson, T. H. Topper, "A stress–strain function for the fatigue of metals",
//!   *J. Mater.* 5(4):767–778, 1970 (Smith–Watson–Topper equivalent amplitude
//!   `σ_ar = √(σ_max σ_a)` for tensile peak stress).
//! - A. Palmgren (1924) and M. A. Miner, "Cumulative damage in fatigue", *J. Appl. Mech.*
//!   12(3):A159–A164, 1945 (`D = Σ n_i / N_i`).
//! - ASTM E1049-85 (Reapproved 2017), *Standard Practices for Cycle Counting in Fatigue Analysis*,
//!   §5.4.4 (three-point rainflow counting) and S. D. Downing, D. F. Socie, "Simple rainflow
//!   counting algorithms", *Int. J. Fatigue* 4(1):31–40, 1982 (repeating-block rearrangement).

use fieldcraft_model::{Fatigue, SnCurve};

use crate::material::{principal, von_mises};

/// Maximum number of history load-factor samples accepted by rainflow counting.
pub const MAX_HISTORY_POINTS: usize = 100_000;

/// Maximum number of explicit load blocks accepted in a block spectrum.
pub const MAX_BLOCKS: usize = 10_000;

/// Relative band around pure shear (`|σ_1 + σ_3| / max(|σ_1|, |σ_3|)`) treated as tensile so
/// floating-point round-off cannot flip the sign of signed stress measures.
const SIGN_TIE_BAND: f64 = 1e-3; // unit-factors: dimensionless ratio of principal stresses

/// Relative tolerance for combining matched half-cycles at the seam of a repeating block.
const CYCLE_MERGE_TOL: f64 = 1e-12; // unit-factors: relative tolerance on dimensionless load factors

/// Stress–life evaluation error.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum FatigueError {
    #[error("{0}")]
    Invalid(String),
}

pub type Result<T> = std::result::Result<T, FatigueError>;

/// Scalar stress measure extracted from a 6-component Cauchy stress tensor
/// `[σ_xx, σ_yy, σ_zz, τ_xy, τ_xz, τ_yz]` under proportional loading.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum StressMeasure {
    /// Von Mises equivalent stress carrying the sign of the largest-magnitude principal stress.
    #[default]
    SignedVonMises,
    /// Largest-magnitude principal stress (with its sign).
    MaxPrincipal,
}

/// Mean-stress correction model. No credit is taken for compressive mean stress (`σ_m ≤ 0`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MeanStress {
    /// Uncorrected alternating stress (`σ_ar = σ_a`).
    None,
    /// Modified Goodman: `σ_ar = σ_a / (1 − σ_m / S_ut)` (Shigley Ch. 6).
    #[default]
    Goodman,
    /// Gerber parabola: `σ_ar = σ_a / (1 − (σ_m / S_ut)²)` (Shigley Ch. 6).
    Gerber,
    /// Soderberg line: `σ_ar = σ_a / (1 − σ_m / S_y)` (Shigley Ch. 6).
    Soderberg,
    /// Smith–Watson–Topper: `σ_ar = √(σ_max σ_a)` for `σ_m > 0` (Smith, Watson & Topper 1970).
    Swt,
}

/// One counted fatigue cycle (in load-factor space, before multiplying by a node's reference
/// stress).
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Cycle {
    /// Cycle count (`0.5` for a half cycle, `1.0` for a full cycle, or `n_i` for a block).
    pub count: f64,
    /// Load-factor amplitude `(f_max − f_min) / 2 ≥ 0`.
    pub amplitude: f64,
    /// Load-factor mean `(f_max + f_min) / 2`.
    pub mean: f64,
}

impl Cycle {
    /// Load-factor range `2 * amplitude`.
    pub fn range(self) -> f64 {
        2.0 * self.amplitude
    }
}

/// One constant-amplitude block in a multi-block load spectrum.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct LoadBlock {
    pub cycles: f64,
    pub max_factor: f64,
    pub min_factor: f64,
}

/// How the reference static step's load repeats.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum Loading {
    /// Single constant-amplitude cycle defined by stress ratio `R = f_min / f_max < 1` and
    /// peak factor `scale` (default `1.0`).
    StressRatio {
        ratio: f64,
        #[serde(default = "default_one")]
        scale: f64,
    },
    /// Single constant-amplitude cycle between `min_factor` and `max_factor`.
    ConstantAmplitude { max_factor: f64, min_factor: f64 },
    /// Multi-block spectrum for Palmgren–Miner cumulative damage `D = Σ n_i / N_i`.
    Blocks { blocks: Vec<LoadBlock> },
    /// Load-factor time history counted by ASTM E1049-85 §5.4.4 three-point rainflow.
    History {
        factors: Vec<f64>,
        #[serde(default = "default_true")]
        repeated: bool,
    },
}

fn default_one() -> f64 {
    1.0
}

fn default_true() -> bool {
    true
}

/// Extract the signed scalar stress measure from a 6-component stress tensor.
pub fn measure_stress(stress: &[f64; 6], measure: StressMeasure) -> f64 {
    let [s1, _, s3] = principal(stress);
    let dominant = if s1.abs() >= s3.abs() * (1.0 - SIGN_TIE_BAND) { s1 } else { s3 };
    let sign = if dominant < 0.0 { -1.0 } else { 1.0 };
    match measure {
        StressMeasure::SignedVonMises => sign * von_mises(stress),
        StressMeasure::MaxPrincipal => {
            if s1.abs() >= s3.abs() {
                s1
            } else {
                s3
            }
        }
    }
}

/// Evaluate fatigue life `N` (cycles) at fully reversed equivalent stress amplitude `sigma_ar > 0`
/// on `curve`, returning `(cycles, out_of_table)`.
pub fn life_for_stress(curve: &SnCurve, sigma_ar: f64) -> Result<(f64, bool)> {
    if !(sigma_ar.is_finite() && sigma_ar > 0.0) {
        return Err(FatigueError::Invalid(format!("equivalent stress amplitude must be finite and positive, got {sigma_ar}")));
    }
    match curve {
        SnCurve::Basquin { coefficient, exponent } => {
            // σ_a = σ_f' (2 N)^b => N = 0.5 * (σ_a / σ_f')^(1/b)
            let n = 0.5 * (sigma_ar / *coefficient).powf(1.0 / *exponent);
            if !n.is_finite() {
                return Ok((f64::INFINITY, false));
            }
            Ok((n, false))
        }
        SnCurve::Table { points } => {
            let (Some(&[_, s_first]), Some(&[_, s_last])) = (points.first(), points.last()) else {
                return Err(FatigueError::Invalid("S-N table needs at least 2 points".into()));
            };
            let out_of_table = sigma_ar > s_first || sigma_ar < s_last;
            // Find bracketing segment (stresses strictly descend with ascending cycles).
            let seg = if sigma_ar >= s_first {
                0
            } else if sigma_ar <= s_last {
                points.len().saturating_sub(2)
            } else {
                let mut idx = 0;
                for i in 0..points.len().saturating_sub(1) {
                    if let (Some(&[_, s0]), Some(&[_, s1])) = (points.get(i), points.get(i + 1))
                        && sigma_ar <= s0
                        && sigma_ar >= s1
                    {
                        idx = i;
                        break;
                    }
                }
                idx
            };
            let (Some(&[n0, s0]), Some(&[n1, s1])) = (points.get(seg), points.get(seg + 1)) else {
                return Err(FatigueError::Invalid("S-N table segment out of bounds".into()));
            };
            let t = (sigma_ar.ln() - s0.ln()) / (s1.ln() - s0.ln());
            let ln_n = n0.ln() + t * (n1.ln() - n0.ln());
            let n = ln_n.exp();
            if !n.is_finite() {
                return Ok((f64::INFINITY, out_of_table));
            }
            Ok((n, out_of_table))
        }
    }
}

/// Evaluate fully reversed fatigue strength `S_N` (Pa) at cycle count `cycles > 0`.
pub fn stress_for_life(curve: &SnCurve, cycles: f64) -> Result<f64> {
    if !(cycles.is_finite() && cycles > 0.0) {
        return Err(FatigueError::Invalid(format!("target life must be finite and positive, got {cycles}")));
    }
    match curve {
        SnCurve::Basquin { coefficient, exponent } => Ok(*coefficient * (2.0 * cycles).powf(*exponent)),
        SnCurve::Table { points } => {
            let (Some(&[n_first, _]), Some(&[n_last, _])) = (points.first(), points.last()) else {
                return Err(FatigueError::Invalid("S-N table needs at least 2 points".into()));
            };
            let seg = if cycles <= n_first {
                0
            } else if cycles >= n_last {
                points.len().saturating_sub(2)
            } else {
                points.partition_point(|p| p[0] <= cycles).saturating_sub(1).min(points.len().saturating_sub(2))
            };
            let (Some(&[n0, s0]), Some(&[n1, s1])) = (points.get(seg), points.get(seg + 1)) else {
                return Err(FatigueError::Invalid("S-N table segment out of bounds".into()));
            };
            let t = (cycles.ln() - n0.ln()) / (n1.ln() - n0.ln());
            Ok((s0.ln() + t * (s1.ln() - s0.ln())).exp())
        }
    }
}

/// Validate that `fatigue` provides the strengths needed for `mean_stress`.
pub fn check_material(fatigue: &Fatigue, mean_stress: MeanStress) -> Result<()> {
    fatigue.validate().map_err(|e| FatigueError::Invalid(e.to_string()))?;
    match mean_stress {
        MeanStress::Goodman | MeanStress::Gerber if fatigue.ultimate_strength.is_none() => {
            Err(FatigueError::Invalid(format!("{mean_stress:?} mean-stress correction requires `ultimate_strength` on the material")))
        }
        MeanStress::Soderberg if fatigue.yield_strength.is_none() => {
            Err(FatigueError::Invalid("Soderberg mean-stress correction requires `yield_strength` on the material".into()))
        }
        _ => Ok(()),
    }
}

/// Equivalent fully reversed stress amplitude `σ_ar` for alternating stress `sigma_a ≥ 0` and
/// mean stress `sigma_m`, returning `None` if the state exceeds static failure (`σ_m ≥ S_ut`,
/// `σ_max ≥ S_ut`, or `σ_m ≥ S_y` for Soderberg). No credit is taken for compressive mean stress.
pub fn equivalent_amplitude(sigma_a: f64, sigma_m: f64, mean_stress: MeanStress, fatigue: &Fatigue) -> Result<Option<f64>> {
    if !(sigma_a.is_finite() && sigma_a >= 0.0 && sigma_m.is_finite()) {
        return Err(FatigueError::Invalid("stress amplitude and mean must be finite with amplitude >= 0".into()));
    }
    let sigma_peak = sigma_m.abs() + sigma_a;
    if let Some(sut) = fatigue.ultimate_strength
        && sigma_peak >= sut
    {
        return Ok(None);
    }
    if sigma_a == 0.0 {
        return Ok(Some(0.0));
    }
    let sm = sigma_m.max(0.0);
    if sm == 0.0 {
        return Ok(Some(sigma_a));
    }
    match mean_stress {
        MeanStress::None => Ok(Some(sigma_a)),
        MeanStress::Goodman => {
            let sut = fatigue.ultimate_strength.ok_or_else(|| FatigueError::Invalid("Goodman requires ultimate_strength".into()))?;
            let denom = 1.0 - sm / sut;
            if denom <= 0.0 { Ok(None) } else { Ok(Some(sigma_a / denom)) }
        }
        MeanStress::Gerber => {
            let sut = fatigue.ultimate_strength.ok_or_else(|| FatigueError::Invalid("Gerber requires ultimate_strength".into()))?;
            let ratio = sm / sut;
            let denom = 1.0 - ratio * ratio;
            if denom <= 0.0 { Ok(None) } else { Ok(Some(sigma_a / denom)) }
        }
        MeanStress::Soderberg => {
            let sy = fatigue.yield_strength.ok_or_else(|| FatigueError::Invalid("Soderberg requires yield_strength".into()))?;
            let denom = 1.0 - sm / sy;
            if denom <= 0.0 { Ok(None) } else { Ok(Some(sigma_a / denom)) }
        }
        MeanStress::Swt => {
            let sigma_max = sm + sigma_a;
            if sigma_max <= 0.0 { Ok(Some(0.0)) } else { Ok(Some((sigma_max * sigma_a).sqrt())) }
        }
    }
}

/// Proportional fatigue safety factor `n_f` against reference fully reversed strength `s_ref > 0`
/// (typically `endurance_limit` if set, otherwise `stress_for_life(curve, target_life)`), capped
/// by static strength `S_ut / σ_peak` when `ultimate_strength` is declared.
pub fn safety_factor(sigma_a: f64, sigma_m: f64, s_ref: f64, mean_stress: MeanStress, fatigue: &Fatigue) -> Result<f64> {
    if !(sigma_a.is_finite() && sigma_a >= 0.0 && sigma_m.is_finite() && s_ref.is_finite() && s_ref > 0.0) {
        return Err(FatigueError::Invalid("safety factor inputs must be finite and positive".into()));
    }
    let sigma_peak = sigma_m.abs() + sigma_a;
    let static_sf = match fatigue.ultimate_strength {
        Some(sut) if sigma_peak > 0.0 => sut / sigma_peak,
        _ => f64::INFINITY,
    };
    if sigma_a == 0.0 {
        return Ok(static_sf);
    }
    let sm = sigma_m.max(0.0);
    let fatigue_sf = if sm == 0.0 {
        s_ref / sigma_a
    } else {
        match mean_stress {
            MeanStress::None => s_ref / sigma_a,
            MeanStress::Goodman => {
                let sut = fatigue.ultimate_strength.ok_or_else(|| FatigueError::Invalid("Goodman requires ultimate_strength".into()))?;
                1.0 / (sigma_a / s_ref + sm / sut)
            }
            MeanStress::Soderberg => {
                let sy = fatigue.yield_strength.ok_or_else(|| FatigueError::Invalid("Soderberg requires yield_strength".into()))?;
                1.0 / (sigma_a / s_ref + sm / sy)
            }
            MeanStress::Gerber => {
                // Shigley eq. 6-47: (n σ_a / S_e) + (n σ_m / S_ut)² = 1
                let sut = fatigue.ultimate_strength.ok_or_else(|| FatigueError::Invalid("Gerber requires ultimate_strength".into()))?;
                let a = (sm / sut).powi(2);
                let b = sigma_a / s_ref;
                (-b + (b * b + 4.0 * a).sqrt()) / (2.0 * a)
            }
            MeanStress::Swt => {
                let sigma_ar = ((sm + sigma_a) * sigma_a).sqrt();
                s_ref / sigma_ar
            }
        }
    };
    Ok(fatigue_sf.min(static_sf))
}

/// Extract turning points (local extrema) from a sequence of load factors, keeping endpoints.
fn turning_points(factors: &[f64]) -> Vec<f64> {
    let mut dedup: Vec<f64> = Vec::with_capacity(factors.len());
    for &v in factors {
        if dedup.last().copied() != Some(v) {
            dedup.push(v);
        }
    }
    if dedup.len() <= 2 {
        return dedup;
    }
    let mut out = Vec::with_capacity(dedup.len());
    if let Some(&first) = dedup.first() {
        out.push(first);
    }
    for w in dedup.windows(3) {
        let d1 = w[1] - w[0];
        let d2 = w[2] - w[1];
        // Keep interior point only if direction reverses (strict local peak or valley).
        if (d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0) {
            out.push(w[1]);
        }
    }
    if let Some(&last) = dedup.last() {
        out.push(last);
    }
    out
}

/// Three-point rainflow counting following ASTM E1049-85 §5.4.4 (for `repeated = false`) and
/// Downing & Socie 1982 Algorithm I (for `repeated = true`, rearranging the block to start and
/// end at the absolute extremum so every cycle closes as a full cycle).
pub fn rainflow(factors: &[f64], repeated: bool) -> Result<Vec<Cycle>> {
    if factors.len() < 2 {
        return Err(FatigueError::Invalid("load history needs at least 2 points".into()));
    }
    if factors.len() > MAX_HISTORY_POINTS {
        return Err(FatigueError::Invalid(format!("load history has {} points (at most {MAX_HISTORY_POINTS})", factors.len())));
    }
    if factors.iter().any(|v| !v.is_finite()) {
        return Err(FatigueError::Invalid("load history contains non-finite values".into()));
    }
    let mut pts = turning_points(factors);
    if pts.len() < 2 {
        return Ok(Vec::new());
    }
    if repeated {
        // If first == last, drop the duplicate closing point before rotating.
        if pts.len() >= 3 && pts.first() == pts.last() {
            pts.pop();
        }
        // Drop any wrap-around non-turning point at the seam.
        while pts.len() >= 3 {
            let n = pts.len();
            let (prev, cur, next) = (pts[n - 1], pts[0], pts[1]);
            if (cur - prev) * (next - cur) >= 0.0 {
                pts.remove(0);
            } else {
                break;
            }
        }
        if pts.len() < 2 {
            return Ok(Vec::new());
        }
        // Rotate so the sequence starts at the global peak/valley of largest magnitude, and
        // append that point at the end so all cycles close as full cycles.
        let peak_idx = pts.iter().enumerate().max_by(|(_, a), (_, b)| a.abs().total_cmp(&b.abs())).map_or(0, |(i, _)| i);
        pts.rotate_left(peak_idx);
        if let Some(&first) = pts.first() {
            pts.push(first);
        }
    }

    let mut stack: Vec<f64> = Vec::with_capacity(pts.len());
    let mut cycles: Vec<Cycle> = Vec::new();
    for p in pts {
        stack.push(p);
        while stack.len() >= 3 {
            let len = stack.len();
            let (a, b, c) = (stack[len - 3], stack[len - 2], stack[len - 1]);
            let x = (c - b).abs();
            let y = (b - a).abs();
            if x < y {
                break;
            }
            if len == 3 {
                // Range Y contains the starting point S[0]: count 0.5 cycle and drop S[0].
                cycles.push(Cycle { count: 0.5, amplitude: 0.5 * y, mean: 0.5 * (a + b) });
                stack.remove(0);
            } else {
                // Interior closed loop: count 1.0 full cycle and discard the two inner turning points.
                cycles.push(Cycle { count: 1.0, amplitude: 0.5 * y, mean: 0.5 * (a + b) });
                stack.remove(len - 2);
                stack.remove(len - 3);
            }
        }
    }
    // Count remaining half-cycles in the residual stack.
    for w in stack.windows(2) {
        let range = (w[1] - w[0]).abs();
        if range > 0.0 {
            cycles.push(Cycle { count: 0.5, amplitude: 0.5 * range, mean: 0.5 * (w[0] + w[1]) });
        }
    }

    if repeated {
        // Combine matched half-cycles with identical (amplitude, mean) produced at the global
        // extremum seam into full cycles.
        let mut merged: Vec<Cycle> = Vec::with_capacity(cycles.len());
        for c in cycles {
            let tol = CYCLE_MERGE_TOL * c.amplitude.abs().max(c.mean.abs()).max(1.0);
            if let Some(existing) = merged.iter_mut().find(|m| (m.amplitude - c.amplitude).abs() <= tol && (m.mean - c.mean).abs() <= tol) {
                existing.count += c.count;
            } else {
                merged.push(c);
            }
        }
        return Ok(merged);
    }
    Ok(cycles)
}

/// Convert a [`Loading`] specification into its counted load-factor cycles and peak load-factor
/// magnitude (for static overload and peak-yield checks).
pub fn loading_cycles(loading: &Loading) -> Result<(Vec<Cycle>, f64, bool)> {
    match loading {
        Loading::StressRatio { ratio, scale } => {
            if !ratio.is_finite() || *ratio >= 1.0 || *ratio < -100.0 {
                return Err(FatigueError::Invalid(format!("stress ratio R must be finite and in [-100, 1), got {ratio}")));
            }
            if !scale.is_finite() || *scale <= 0.0 {
                return Err(FatigueError::Invalid(format!("stress ratio scale must be finite and positive, got {scale}")));
            }
            let f_max = *scale;
            let f_min = *ratio * *scale;
            let amp = 0.5 * (f_max - f_min).abs();
            let mean = 0.5 * (f_max + f_min);
            Ok((vec![Cycle { count: 1.0, amplitude: amp, mean }], f_max.abs().max(f_min.abs()), true))
        }
        Loading::ConstantAmplitude { max_factor, min_factor } => {
            if !(max_factor.is_finite() && min_factor.is_finite()) {
                return Err(FatigueError::Invalid("constant amplitude factors must be finite".into()));
            }
            if max_factor < min_factor {
                return Err(FatigueError::Invalid(format!("max_factor ({max_factor}) must be >= min_factor ({min_factor})")));
            }
            let amp = 0.5 * (max_factor - min_factor);
            let mean = 0.5 * (max_factor + min_factor);
            let peak = max_factor.abs().max(min_factor.abs());
            let cycles = if amp > 0.0 { vec![Cycle { count: 1.0, amplitude: amp, mean }] } else { Vec::new() };
            Ok((cycles, peak, true))
        }
        Loading::Blocks { blocks } => {
            if blocks.is_empty() {
                return Err(FatigueError::Invalid("block loading needs at least one block".into()));
            }
            if blocks.len() > MAX_BLOCKS {
                return Err(FatigueError::Invalid(format!("block loading has {} blocks (at most {MAX_BLOCKS})", blocks.len())));
            }
            let mut cycles = Vec::with_capacity(blocks.len());
            let mut peak = 0.0_f64;
            for (i, b) in blocks.iter().enumerate() {
                if !(b.cycles.is_finite() && b.cycles > 0.0) {
                    return Err(FatigueError::Invalid(format!("block {i} cycles must be finite and positive, got {}", b.cycles)));
                }
                if !(b.max_factor.is_finite() && b.min_factor.is_finite()) {
                    return Err(FatigueError::Invalid(format!("block {i} factors must be finite")));
                }
                if b.max_factor < b.min_factor {
                    return Err(FatigueError::Invalid(format!("block {i} max_factor ({}) < min_factor ({})", b.max_factor, b.min_factor)));
                }
                peak = peak.max(b.max_factor.abs()).max(b.min_factor.abs());
                let amp = 0.5 * (b.max_factor - b.min_factor);
                let mean = 0.5 * (b.max_factor + b.min_factor);
                if amp > 0.0 {
                    cycles.push(Cycle { count: b.cycles, amplitude: amp, mean });
                }
            }
            Ok((cycles, peak, true))
        }
        Loading::History { factors, repeated } => {
            let cycles = rainflow(factors, *repeated)?;
            let peak = factors.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
            Ok((cycles, peak, *repeated))
        }
    }
}

/// Evaluation outcome at one node.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NodeFatigue {
    /// Reference signed scalar stress at the node (after `stress_factor`, Pa).
    pub reference_stress: f64,
    /// Palmgren–Miner cumulative damage `D = Σ n_i / N_i` for one block/pass of the loading.
    pub damage: f64,
    /// Cycles (or repeated blocks) to failure `1 / D`; `None` for infinite life or non-repeating
    /// once-through histories, `Some(0.0)` for static failure.
    pub life: Option<f64>,
    /// `log10(life)` when finite positive life exists.
    pub log10_life: Option<f64>,
    /// Governing fatigue safety factor across the counted cycles (bounded by static safety factor).
    pub safety_factor: f64,
    pub infinite_life: bool,
    pub static_failure: bool,
    pub yield_exceeded: bool,
    pub out_of_table: bool,
}

/// Evaluate stress–life fatigue at one node from its reference stress tensor `stress`, counted
/// load-factor `cycles`, `peak_factor`, `life_defined` (false for a non-repeating history),
/// `stress_factor > 0`, `target_life` (used for safety factor when `endurance_limit` is absent),
/// `measure`, `mean_stress`, and material `fatigue` data.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_node(
    stress: &[f64; 6],
    cycles: &[Cycle],
    peak_factor: f64,
    life_defined: bool,
    stress_factor: f64,
    target_life: f64,
    measure: StressMeasure,
    mean_stress: MeanStress,
    fatigue: &Fatigue,
) -> Result<NodeFatigue> {
    if !(stress_factor.is_finite() && stress_factor > 0.0) {
        return Err(FatigueError::Invalid(format!("stress_factor must be finite and positive, got {stress_factor}")));
    }
    let sigma_ref = stress_factor * measure_stress(stress, measure);
    let peak_stress = (sigma_ref * peak_factor).abs();

    let yield_exceeded = fatigue.yield_strength.is_some_and(|sy| peak_stress >= sy);
    let s_ref = match fatigue.endurance_limit {
        Some(se) => se,
        None => stress_for_life(&fatigue.curve, target_life)?,
    };

    // Static overload check regardless of whether cycles exist.
    if let Some(sut) = fatigue.ultimate_strength
        && peak_stress >= sut
    {
        return Ok(NodeFatigue {
            reference_stress: sigma_ref,
            damage: f64::INFINITY,
            life: Some(0.0),
            log10_life: None,
            safety_factor: sut / peak_stress,
            infinite_life: false,
            static_failure: true,
            yield_exceeded,
            out_of_table: false,
        });
    }

    let mut damage = 0.0;
    let mut min_sf = match fatigue.ultimate_strength {
        Some(sut) if peak_stress > 0.0 => sut / peak_stress,
        _ => f64::INFINITY,
    };
    let mut static_failure = false;
    let mut out_of_table = false;

    for c in cycles {
        let sigma_a = (sigma_ref * c.amplitude).abs();
        let sigma_m = sigma_ref * c.mean;
        let sf = safety_factor(sigma_a, sigma_m, s_ref, mean_stress, fatigue)?;
        if sf < min_sf {
            min_sf = sf;
        }
        match equivalent_amplitude(sigma_a, sigma_m, mean_stress, fatigue)? {
            None => {
                static_failure = true;
                damage = f64::INFINITY;
            }
            Some(sigma_ar) => {
                if sigma_ar == 0.0 || fatigue.endurance_limit.is_some_and(|se| sigma_ar <= se) {
                    continue;
                }
                let (n_i, outside) = life_for_stress(&fatigue.curve, sigma_ar)?;
                out_of_table |= outside;
                if n_i.is_finite() && n_i > 0.0 {
                    damage += c.count / n_i;
                }
            }
        }
    }

    if static_failure {
        return Ok(NodeFatigue {
            reference_stress: sigma_ref,
            damage: f64::INFINITY,
            life: Some(0.0),
            log10_life: None,
            safety_factor: min_sf.min(1.0),
            infinite_life: false,
            static_failure: true,
            yield_exceeded,
            out_of_table,
        });
    }

    if damage == 0.0 {
        return Ok(NodeFatigue {
            reference_stress: sigma_ref,
            damage: 0.0,
            life: None,
            log10_life: None,
            safety_factor: min_sf,
            infinite_life: true,
            static_failure: false,
            yield_exceeded,
            out_of_table,
        });
    }

    let life = if life_defined { Some(1.0 / damage) } else { None };
    let log10_life = life.filter(|&l| l > 0.0 && l.is_finite()).map(f64::log10);

    Ok(NodeFatigue {
        reference_stress: sigma_ref,
        damage,
        life,
        log10_life,
        safety_factor: min_sf,
        infinite_life: false,
        static_failure: false,
        yield_exceeded,
        out_of_table,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn steel_fatigue() -> Fatigue {
        Fatigue {
            curve: SnCurve::Basquin { coefficient: 1000.0e6, exponent: -0.1 },
            endurance_limit: Some(150.0e6),
            ultimate_strength: Some(800.0e6),
            yield_strength: Some(600.0e6),
        }
    }

    #[test]
    fn basquin_and_table_round_trip_to_machine_precision() {
        let basquin = SnCurve::Basquin { coefficient: 1000.0e6, exponent: -0.1 };
        for exp in 0..=9 {
            let n = 10_f64.powi(exp);
            let s = stress_for_life(&basquin, n).unwrap();
            let (n_back, outside) = life_for_stress(&basquin, s).unwrap();
            assert!(!outside);
            assert!((n_back - n).abs() / n < 1e-12, "N={n}: got {n_back}");
        }
        let table = SnCurve::Table { points: vec![[1e3, 600.0e6], [1e5, 300.0e6], [1e6, 200.0e6]] };
        // Geometric mean point between (1e3, 600) and (1e5, 300) is N = 1e4, S = sqrt(600*300).
        let s_geo = (600.0e6_f64 * 300.0e6_f64).sqrt();
        let (n_geo, outside) = life_for_stress(&table, s_geo).unwrap();
        assert!(!outside);
        assert!((n_geo - 1e4).abs() / 1e4 < 1e-12);
    }

    #[test]
    fn mean_stress_corrections_and_safety_factors_match_closed_form() {
        let f = steel_fatigue();
        // σ_a = 150 MPa, σ_m = 200 MPa, S_ut = 800 MPa, S_y = 600 MPa, S_e = 150 MPa:
        let sa = 150.0e6;
        let sm = 200.0e6;
        // Goodman: 150 / (1 - 200/800) = 200 MPa; n_f = 1 / (150/150 + 200/800) = 1 / 1.25 = 0.8
        let ar_g = equivalent_amplitude(sa, sm, MeanStress::Goodman, &f).unwrap().unwrap();
        let sf_g = safety_factor(sa, sm, 150.0e6, MeanStress::Goodman, &f).unwrap();
        assert!((ar_g - 200.0e6).abs() < 1e-6);
        assert!((sf_g - 0.8).abs() < 1e-13);

        // Gerber: 150 / (1 - (200/800)²) = 150 / (15/16) = 160 MPa
        let ar_gb = equivalent_amplitude(sa, sm, MeanStress::Gerber, &f).unwrap().unwrap();
        let sf_gb = safety_factor(sa, sm, 150.0e6, MeanStress::Gerber, &f).unwrap();
        assert!((ar_gb - 160.0e6).abs() < 1e-6);
        // Verify Gerber parabola identity: (n σ_a / S_e) + (n σ_m / S_ut)² = 1
        let gerber_lhs = (sf_gb * sa / 150.0e6) + (sf_gb * sm / 800.0e6).powi(2);
        assert!((gerber_lhs - 1.0).abs() < 1e-13);

        // Soderberg: 150 / (1 - 200/600) = 225 MPa; n_f = 1 / (150/150 + 200/600) = 0.75
        let ar_s = equivalent_amplitude(sa, sm, MeanStress::Soderberg, &f).unwrap().unwrap();
        let sf_s = safety_factor(sa, sm, 150.0e6, MeanStress::Soderberg, &f).unwrap();
        assert!((ar_s - 225.0e6).abs() < 1e-6);
        assert!((sf_s - 0.75).abs() < 1e-13);

        // SWT: sqrt((200 + 150) * 150) = sqrt(52500) MPa
        let ar_swt = equivalent_amplitude(sa, sm, MeanStress::Swt, &f).unwrap().unwrap();
        let expected_swt = (350.0e6_f64 * 150.0e6_f64).sqrt();
        assert!((ar_swt - expected_swt).abs() < 1e-6);

        // Compressive mean stress gets zero credit.
        for corr in [MeanStress::None, MeanStress::Goodman, MeanStress::Gerber, MeanStress::Soderberg, MeanStress::Swt] {
            let ar_comp = equivalent_amplitude(sa, -200.0e6, corr, &f).unwrap().unwrap();
            assert!((ar_comp - sa).abs() < 1e-9);
        }
    }

    #[test]
    fn astm_e1049_worked_example_rainflow_counts_exactly() {
        // ASTM E1049-85 §5.4.4 worked example history: [-2, 1, -3, 5, -1, 3, -4, 4, -2]
        let hist = [-2.0, 1.0, -3.0, 5.0, -1.0, 3.0, -4.0, 4.0, -2.0];
        let once = rainflow(&hist, false).unwrap();
        let count_range = |r: f64| -> f64 { once.iter().filter(|c| (c.range() - r).abs() < 1e-12).map(|c| c.count).sum() };
        assert!((count_range(3.0) - 0.5).abs() < 1e-12);
        assert!((count_range(4.0) - 1.5).abs() < 1e-12);
        assert!((count_range(6.0) - 0.5).abs() < 1e-12);
        assert!((count_range(8.0) - 1.0).abs() < 1e-12);
        assert!((count_range(9.0) - 0.5).abs() < 1e-12);
        // Total counted cycles = 4.0 (8 half-cycles from 8 segments).
        let total: f64 = once.iter().map(|c| c.count).sum();
        assert!((total - 4.0).abs() < 1e-12);

        // Repeating block: full cycles of ranges 3, 4, 7, 9 (each count = 1.0).
        let rep = rainflow(&hist, true).unwrap();
        let mut ranges: Vec<(i64, f64)> = rep.iter().map(|c| (c.range().round() as i64, c.count)).collect();
        ranges.sort_by_key(|(r, _)| *r);
        assert_eq!(ranges, vec![(3, 1.0), (4, 1.0), (7, 1.0), (9, 1.0)]);
    }

    #[test]
    fn miner_two_block_damage_sums_to_unity() {
        let f = steel_fatigue();
        let stress = [200.0e6, 0.0, 0.0, 0.0, 0.0, 0.0];
        // Block 1: ±1.0 -> σ_a = 200 MPa -> N_1; apply 0.4 * N_1 cycles.
        // Block 2: ±1.5 -> σ_a = 300 MPa -> N_2; apply 0.6 * N_2 cycles.
        // Miner sum D = 0.4 + 0.6 = 1.0 exactly.
        let (n1, _) = life_for_stress(&f.curve, 200.0e6).unwrap();
        let (n2, _) = life_for_stress(&f.curve, 300.0e6).unwrap();
        let loading = Loading::Blocks {
            blocks: vec![
                LoadBlock { cycles: 0.4 * n1, max_factor: 1.0, min_factor: -1.0 },
                LoadBlock { cycles: 0.6 * n2, max_factor: 1.5, min_factor: -1.5 },
            ],
        };
        let (cycles, peak, life_defined) = loading_cycles(&loading).unwrap();
        let res = evaluate_node(&stress, &cycles, peak, life_defined, 1.0, 1e6, StressMeasure::SignedVonMises, MeanStress::Goodman, &f).unwrap();
        assert!((res.damage - 1.0).abs() < 1e-12, "Miner D = {}", res.damage);
        assert!((res.life.unwrap() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn hostile_fatigue_inputs_are_refused() {
        assert!(rainflow(&[1.0], false).is_err());
        assert!(rainflow(&[0.0, f64::NAN], false).is_err());
        assert!(loading_cycles(&Loading::StressRatio { ratio: 1.0, scale: 1.0 }).is_err());
        assert!(loading_cycles(&Loading::StressRatio { ratio: -1.0, scale: 0.0 }).is_err());
        assert!(loading_cycles(&Loading::ConstantAmplitude { max_factor: -1.0, min_factor: 1.0 }).is_err());
        assert!(loading_cycles(&Loading::Blocks { blocks: vec![] }).is_err());
    }
}
