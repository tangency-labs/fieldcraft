//! Mesh convergence study: Richardson extrapolation, Grid Convergence Index (GCI)
//! and stress-singularity classification for sequences of linear static solutions.
//!
//! Theory and references:
//! - P. J. Roache, *Perspective: A Method for Uniform Reporting of Grid Refinement
//!   Studies*, ASME J. Fluids Eng. 116(3):405–413, 1994; and *Verification and
//!   Validation in Computational Science and Engineering*, Hermosa Publishers, 1998
//!   (Richardson extrapolation and the Grid Convergence Index with safety factor
//!   `F_s = 1.25` for three or more grids).
//! - I. B. Celik, U. Ghia, P. J. Roache, C. J. Freitas, H. Coleman, P. E. Raad,
//!   *Procedure for Estimation and Reporting of Uncertainty Due to Discretization in
//!   CFD Applications*, ASME J. Fluids Eng. 130(7):078001, 2008 / ASME V&V 20-2009
//!   (representative grid size `h = (V/N)^(1/3)` in 3D and `(A/N)^(1/2)` in 2D,
//!   recommended refinement ratio `r > 1.3`, and apparent order of convergence for
//!   general, possibly non-uniform refinement ratios).
//! - F. Stern, R. V. Wilson, H. W. Coleman, E. G. Paterson, *Comprehensive Approach
//!   to Verification and Validation of CFD Simulations—Part 1: Methodology and
//!   Procedures*, ASME J. Fluids Eng. 123(4):793–802, 2001 (oscillatory
//!   convergence uncertainty `U_G = 0.5 * (S_U - S_L)`).
//! - W. L. Oberkampf and C. J. Roy, *Verification and Validation in Scientific
//!   Computing*, Cambridge University Press, 2010, ch. 8; and L. Eça and M. Hoekstra,
//!   *A procedure for the estimation of the numerical uncertainty of CFD calculations
//!   based on grid refinement studies*, J. Comput. Phys. 262:104–130, 2014 (bounding
//!   the observed order `p` between `0.5` and the formal order ceiling when computing
//!   Richardson extrapolation and GCI).
//! - G. Strang and G. J. Fix, *An Analysis of the Finite Element Method*, Prentice-Hall,
//!   1973; and O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu, *The Finite Element Method:
//!   Its Basis and Fundamentals*, 7th ed., Butterworth-Heinemann, 2013 (formal
//!   asymptotic convergence rates `O(h^(k+1))` in `L^2` and `O(h^k)` in `H^1` for
//!   elements of complete polynomial degree `k`).
//! - M. L. Williams, *Stress Singularities Resulting From Various Boundary Conditions
//!   in Angular Corners of Plates in Extension*, J. Appl. Mech. 19(4):526–528, 1952
//!   (power-law stress divergence `σ(r) ~ r^(λ - 1)` with `λ < 1` at sharp corners).
//! - B. Szabó and I. Babuška, *Finite Element Analysis*, Wiley, 1991 (bounded
//!   displacement / strain-energy convergence versus unbounded pointwise peak stress at
//!   re-entrant corners and point singularities).

/// Safety factor for Roache's Grid Convergence Index (GCI) on three or more grids
/// (Roache 1994, 1998; Celik et al. 2008, Step 5).
pub const GCI_SAFETY_FACTOR: f64 = 1.25;

/// Minimum recommended grid refinement ratio `r = h_coarse / h_fine` (Celik et al.,
/// ASME J. Fluids Eng. 130(7):078001, 2008, Step 2; ASME V&V 20-2009).
pub const MIN_REFINEMENT_RATIO: f64 = 1.3;

/// Minimum number of mesh sizes required to solve for the three unknowns `(phi_0, C, p)`
/// in `phi(h) = phi_0 + C h^p` (Roache 1994; Celik et al. 2008, Step 2).
pub const MIN_SIZES: usize = 3;

/// Maximum number of mesh sizes accepted in one study (hostile-input work cap).
pub const MAX_SIZES: usize = 16;

/// Relative difference below which consecutive runs are treated as an exact (mesh-independent)
/// field, matching the linear static solver's zero-force threshold (`1e-9`) and Ritz residual
/// (`fieldcraft_solver::analysis::TOLERANCE`).
const FLAT_TOL: f64 = 1e-9; // unit-factors: relative numerical convergence floor

/// Near-zero denominator guard (`>> f64::MIN_POSITIVE`, below any physical SI stress or
/// displacement) preventing division by zero in relative errors when `v1 == 0`.
const VALUE_FLOOR: f64 = 1e-30;

/// Lower bound on the observed order `p` for reliable Richardson extrapolation and GCI
/// (Oberkampf & Roy 2010, ch. 8; Eça & Hoekstra, J. Comput. Phys. 262:104–130, 2014).
/// Also matches the minimum linear-elastic corner energy-norm rate `λ = 0.5` at a crack/slit
/// (Williams 1952; Szabó & Babuška 1991, ch. 4).
const MIN_CONVERGENT_ORDER: f64 = 0.5;

/// Upper cap on the apparent order `p` used in Richardson extrapolation and GCI: the highest
/// formal asymptotic order `k + 1 = 4` of any element in FieldCraft's library (linear `k = 1`,
/// quadratic `k = 2`, cubic Hermite Euler–Bernoulli beam `k = 3`; Strang & Fix 1973;
/// Zienkiewicz, Taylor & Zhu 2013). Capping at the formal ceiling prevents pre-asymptotic
/// cancellation from underestimating GCI (Oberkampf & Roy 2010, ch. 8; Roache 1998).
const MAX_EXTRAPOLATION_ORDER: f64 = 4.0;

/// Half-range factor in the oscillatory-convergence uncertainty estimate
/// `U_G = 0.5 * (S_U - S_L)` (Stern, Wilson, Coleman & Paterson, ASME J. Fluids Eng.
/// 123(4):793–802, 2001).
const OSCILLATION_HALF_RANGE: f64 = 0.5;

/// Bisection iterations for solving the general refinement-ratio order equation: 80 halvings
/// reduce a bracket of width `2^20` to `2^-60 < f64::EPSILON`, reaching IEEE-754 double
/// precision in bounded iterations.
const ORDER_BISECTION_ITERS: usize = 80;

/// Threshold below which `g(p)` uses its first-order Taylor expansion near `p = 0`: its
/// `O(p^2)` remainder is at most `1e-18 < f64::EPSILON`, avoiding `0/0` cancellation in
/// `(r32^p - 1) / (r21^p - 1)`.
const SMALL_ORDER_EPS: f64 = 1e-9; // unit-factors: series expansion threshold near p = 0

/// Search bound on the apparent order `p` during bracket doubling (for any `r > 1`, `r^p`
/// overflows `f64` long before `1e6`, bounding the search).
const ORDER_SEARCH_BOUND: f64 = 1e6; // unit-factors: upper bound on apparent order search

/// One mesh level's measured output, ordered coarsest to finest.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sample {
    /// Representative grid size `h` measured from the solved mesh (Celik et al. 2008, Step 1).
    pub size: f64,
    pub value: f64,
    pub displacement: f64,
}

/// Convergence trend of a three-grid tail.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Trend {
    Flat,
    Monotonic,
    Oscillatory,
}

/// Study classification for the primary quantity.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Status {
    Converged,
    Converging,
    Singular,
    Oscillatory,
    NotConverged,
}

impl Status {
    pub fn as_str(self) -> &'static str {
        match self {
            Status::Converged => "converged",
            Status::Converging => "converging",
            Status::Singular => "singular",
            Status::Oscillatory => "oscillatory",
            Status::NotConverged => "not_converged",
        }
    }
}

/// Richardson / GCI analysis of one scalar series `(h, phi)` over its three finest points.
#[derive(Debug, Clone, PartialEq)]
pub struct SeriesAnalysis {
    pub trend: Trend,
    pub apparent_order: Option<f64>,
    pub extrapolated: Option<f64>,
    pub relative_change: f64,
    pub estimated_error: Option<f64>,
    pub gci: Option<f64>,
}

/// Full outcome of a mesh convergence study.
#[derive(Debug, Clone, PartialEq)]
pub struct StudyAnalysis {
    pub status: Status,
    pub converged: bool,
    pub singular: bool,
    pub primary: SeriesAnalysis,
    pub displacement: SeriesAnalysis,
    pub displacement_status: Status,
    pub reference_error: Option<f64>,
    pub extrapolated_reference_error: Option<f64>,
    pub warnings: Vec<String>,
}

/// Compute `r^p - 1` safely, handling `p` near zero cleanly via `expm1`.
fn pow_minus_one(r: f64, p: f64) -> f64 {
    libm::expm1(p * libm::log(r))
}

/// Solve `g(p) = r21^p * (r32^p - 1) / (r21^p - 1) = target` for `p` where `r21 > 1`, `r32 > 1`
/// and `target > 0`.
///
/// `g` is strictly increasing on `(-inf, +inf)`, approaching `0` as `p -> -inf`,
/// `ln(r32)/ln(r21)` at `p = 0`, and `+inf` as `p -> +inf`.
pub fn solve_apparent_order(r21: f64, r32: f64, target: f64) -> Option<f64> {
    if !(r21 > 1.0 && r32 > 1.0 && target > 0.0 && target.is_finite()) {
        return None;
    }
    // Equal refinement ratios reduce directly to p = ln(target) / ln(r).
    if (r21 - r32).abs() <= FLAT_TOL * r21 {
        let p = libm::log(target) / libm::log(r21);
        return p.is_finite().then_some(p);
    }
    let ln21 = libm::log(r21);
    let ln32 = libm::log(r32);
    let g0 = ln32 / ln21;
    if (target - g0).abs() <= FLAT_TOL * g0 {
        return Some(0.0);
    }
    let g = |p: f64| -> f64 {
        if p.abs() < SMALL_ORDER_EPS {
            g0 * (1.0 + 0.5 * p * (ln21 + ln32))
        } else {
            libm::pow(r21, p) * pow_minus_one(r32, p) / pow_minus_one(r21, p)
        }
    };
    let (mut lo, mut hi) = if target > g0 {
        let mut h = 1.0;
        for _ in 0..ORDER_BISECTION_ITERS {
            if g(h) >= target {
                break;
            }
            h *= 2.0;
            if h > ORDER_SEARCH_BOUND {
                return None;
            }
        }
        (0.0, h)
    } else {
        let mut l = -1.0;
        for _ in 0..ORDER_BISECTION_ITERS {
            if g(l) <= target {
                break;
            }
            l *= 2.0;
            if l < -ORDER_SEARCH_BOUND {
                return None;
            }
        }
        (l, 0.0)
    };
    for _ in 0..ORDER_BISECTION_ITERS {
        let mid = 0.5 * (lo + hi);
        if g(mid) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let p = 0.5 * (lo + hi);
    p.is_finite().then_some(p)
}

/// Analyze the last three samples `(h3 > h2 > h1)` of a scalar series.
pub fn analyze_series(sizes: &[f64], values: &[f64]) -> Option<SeriesAnalysis> {
    if sizes.len() < MIN_SIZES || sizes.len() != values.len() {
        return None;
    }
    let n = sizes.len();
    let (h3, h2, h1) = (sizes[n - 3], sizes[n - 2], sizes[n - 1]);
    let (v3, v2, v1) = (values[n - 3], values[n - 2], values[n - 1]);
    if !([h3, h2, h1, v3, v2, v1].iter().all(|x| x.is_finite())) || h1 <= 0.0 || h2 <= h1 || h3 <= h2 {
        return None;
    }
    let r21 = h2 / h1;
    let r32 = h3 / h2;
    let e21 = v2 - v1;
    let e32 = v3 - v2;
    let scale1 = v1.abs().max(v2.abs());
    let scale2 = v2.abs().max(v3.abs());
    let rel_change = if v1.abs() <= VALUE_FLOOR && v2.abs() <= VALUE_FLOOR { 0.0 } else { e21.abs() / v1.abs().max(VALUE_FLOOR) };

    if e21.abs() <= FLAT_TOL * scale1 && e32.abs() <= FLAT_TOL * scale2 {
        return Some(SeriesAnalysis {
            trend: Trend::Flat,
            apparent_order: None,
            extrapolated: Some(v1),
            relative_change: rel_change,
            estimated_error: Some(0.0),
            gci: Some(0.0),
        });
    }

    if e21.abs() <= FLAT_TOL * scale1 {
        return Some(SeriesAnalysis {
            trend: Trend::Monotonic,
            apparent_order: None,
            extrapolated: Some(v1),
            relative_change: rel_change,
            estimated_error: Some(0.0),
            gci: Some(0.0),
        });
    }

    if e32.abs() <= FLAT_TOL * scale2 {
        return Some(SeriesAnalysis {
            trend: Trend::Oscillatory,
            apparent_order: None,
            extrapolated: None,
            relative_change: rel_change,
            estimated_error: None,
            gci: None,
        });
    }

    let ratio = e32 / e21;
    if ratio < 0.0 {
        return Some(SeriesAnalysis {
            trend: Trend::Oscillatory,
            apparent_order: None,
            extrapolated: None,
            relative_change: rel_change,
            estimated_error: None,
            gci: None,
        });
    }

    let p = solve_apparent_order(r21, r32, ratio);
    let (extrapolated, estimated_error, gci) = match p {
        Some(p_val) if p_val >= MIN_CONVERGENT_ORDER => {
            let p_eff = p_val.min(MAX_EXTRAPOLATION_ORDER);
            let denom = pow_minus_one(r21, p_eff);
            if denom > VALUE_FLOOR {
                let ext = v1 + (v1 - v2) / denom;
                let err = if ext.abs() <= VALUE_FLOOR && v1.abs() <= VALUE_FLOOR { 0.0 } else { (ext - v1).abs() / ext.abs().max(VALUE_FLOOR) };
                let gci = GCI_SAFETY_FACTOR * rel_change / denom;
                (Some(ext), Some(err), Some(gci))
            } else {
                (None, None, None)
            }
        }
        _ => (None, None, None),
    };

    Some(SeriesAnalysis { trend: Trend::Monotonic, apparent_order: p, extrapolated, relative_change: rel_change, estimated_error, gci })
}

/// Classify one scalar series on its own.
fn classify_displacement(disp: &SeriesAnalysis, values: &[f64], tolerance: f64) -> Status {
    match disp.trend {
        Trend::Flat => Status::Converged,
        Trend::Monotonic => match disp.apparent_order {
            Some(p) if p >= MIN_CONVERGENT_ORDER => {
                let err = disp.gci.unwrap_or(disp.relative_change);
                if err <= tolerance || disp.relative_change <= FLAT_TOL { Status::Converged } else { Status::Converging }
            }
            None if disp.relative_change <= FLAT_TOL => Status::Converged,
            _ => Status::NotConverged,
        },
        Trend::Oscillatory => {
            if is_small_oscillation(values, tolerance) {
                Status::Converged
            } else {
                Status::Oscillatory
            }
        }
    }
}

/// Check whether an oscillatory three-grid tail satisfies the half-range uncertainty bound
/// `U_G = 0.5 * (S_U - S_L) <= tolerance * |v1|` (Stern et al. 2001).
fn is_small_oscillation(values: &[f64], tolerance: f64) -> bool {
    let n = values.len();
    if n < MIN_SIZES {
        return false;
    }
    let upper = values[n - 3].max(values[n - 2]).max(values[n - 1]);
    let lower = values[n - 3].min(values[n - 2]).min(values[n - 1]);
    let half_range = OSCILLATION_HALF_RANGE * (upper - lower);
    half_range <= tolerance * values[n - 1].abs().max(VALUE_FLOOR)
}

/// Perform a full convergence and singularity classification over `samples` (coarsest to finest).
pub fn analyze(samples: &[Sample], is_stress: bool, tolerance: f64, reference: Option<f64>) -> Option<StudyAnalysis> {
    if samples.len() < MIN_SIZES || !(tolerance > 0.0 && tolerance.is_finite()) {
        return None;
    }
    let sizes: Vec<f64> = samples.iter().map(|s| s.size).collect();
    let values: Vec<f64> = samples.iter().map(|s| s.value).collect();
    let disps: Vec<f64> = samples.iter().map(|s| s.displacement).collect();

    let primary = analyze_series(&sizes, &values)?;
    let displacement = analyze_series(&sizes, &disps)?;
    let displacement_status = classify_displacement(&displacement, &disps, tolerance);
    let disp_stabilizing = matches!(displacement_status, Status::Converged | Status::Converging);

    let n = values.len();
    let r32 = sizes[n - 3] / sizes[n - 2];
    let r21 = sizes[n - 2] / sizes[n - 1];
    let growing_magnitude = values[n - 1].abs() > values[n - 2].abs() && values[n - 2].abs() > values[n - 3].abs();
    let mut warnings = Vec::new();

    if r21 < MIN_REFINEMENT_RATIO || r32 < MIN_REFINEMENT_RATIO {
        warnings.push(format!(
            "measured grid refinement ratio (r32 = {r32:.2}, r21 = {r21:.2}) is below the {MIN_REFINEMENT_RATIO:.1} minimum recommended by Celik et al. (2008); use a larger refinement ratio or wider sizes"
        ));
    }
    if let Some(p) = primary.apparent_order
        && p > MAX_EXTRAPOLATION_ORDER
    {
        warnings.push(format!(
            "apparent order p = {p:.2} exceeds the maximum formal element order ({MAX_EXTRAPOLATION_ORDER:.0}); extrapolation and GCI are capped at {MAX_EXTRAPOLATION_ORDER:.0}"
        ));
    }

    let status = match primary.trend {
        Trend::Flat => Status::Converged,
        Trend::Monotonic => match primary.apparent_order {
            None if primary.relative_change <= FLAT_TOL => Status::Converged,
            Some(p) if p <= 0.0 => {
                if is_stress && growing_magnitude && primary.relative_change >= tolerance && disp_stabilizing {
                    warnings.push(format!(
                        "peak stress grows without bound upon refinement (apparent order p = {p:.2}) while displacement {}; this indicates a stress singularity (such as a sharp corner or point constraint)",
                        displacement_status.as_str()
                    ));
                    Status::Singular
                } else {
                    warnings.push(format!(
                        "successive mesh increments did not decay (apparent order p = {p:.2}); refine further or check for a local stress concentration or singularity"
                    ));
                    Status::NotConverged
                }
            }
            Some(p) if p < MIN_CONVERGENT_ORDER => {
                if is_stress && growing_magnitude && primary.relative_change > tolerance && disp_stabilizing {
                    warnings.push(format!(
                        "peak stress grows slowly toward stabilization (apparent order p = {p:.2} < {MIN_CONVERGENT_ORDER:.1}, last change {:.1}%); this may be a weak singularity or pre-asymptotic mesh",
                        100.0 * primary.relative_change
                    ));
                } else {
                    warnings.push(format!(
                        "apparent order p = {p:.2} is below the minimum reliable order ({MIN_CONVERGENT_ORDER:.1}) for Richardson extrapolation; refine further"
                    ));
                }
                Status::NotConverged
            }
            Some(_) => {
                let err = primary.gci.unwrap_or(primary.relative_change);
                if err <= tolerance {
                    Status::Converged
                } else {
                    warnings.push(format!(
                        "GCI error estimate ({:.2}%) exceeds tolerance ({:.2}%); run a finer mesh to confirm convergence",
                        100.0 * err,
                        100.0 * tolerance
                    ));
                    Status::Converging
                }
            }
            None => Status::NotConverged,
        },
        Trend::Oscillatory => {
            if is_small_oscillation(&values, tolerance) {
                warnings.push("last three meshes show oscillation within half-range tolerance; Richardson extrapolation omitted".into());
                Status::Converged
            } else {
                warnings.push("successive increments changed sign (oscillatory convergence); refine further or check mesh grading".into());
                Status::Oscillatory
            }
        }
    };

    let converged = status == Status::Converged;
    let singular = status == Status::Singular;

    let (reference_error, extrapolated_reference_error) = match reference {
        Some(ref_val) if ref_val.is_finite() => {
            let denom = ref_val.abs().max(VALUE_FLOOR);
            let ref_err = (values[n - 1] - ref_val).abs() / denom;
            let ext_err = primary.extrapolated.map(|ext| (ext - ref_val).abs() / denom);
            (Some(ref_err), ext_err)
        }
        _ => (None, None),
    };

    Some(StudyAnalysis {
        status,
        converged,
        singular,
        primary,
        displacement,
        displacement_status,
        reference_error,
        extrapolated_reference_error,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Displacements are metres: a series of nanometres is judged like one of millimetres.
    #[test]
    fn a_tiny_series_is_analyzed_like_a_large_one() {
        let sizes = [0.004, 0.002, 0.001];
        let series = |scale: f64| sizes.map(|h: f64| scale * (1.0 - 1000.0 * h * h));
        let (large, tiny) = (analyze_series(&sizes, &series(1.0)).unwrap(), analyze_series(&sizes, &series(1e-10)).unwrap());
        assert_eq!((large.trend, tiny.trend), (Trend::Monotonic, Trend::Monotonic));
        assert!((tiny.apparent_order.unwrap() - 2.0).abs() < 1e-6, "{tiny:?}");
        assert!((tiny.gci.unwrap() - large.gci.unwrap()).abs() < 1e-9, "{tiny:?} {large:?}");
    }

    #[test]
    fn exact_second_order_richardson_recovers_limit_and_order() {
        // phi(h) = 300.0 - 12.0 * h^2 at h = 2, 1, 0.5 (GCI ~ 1.3% < 5%)
        let samples = [
            Sample { size: 2.0, value: 300.0 - 12.0 * 4.0, displacement: 1.0 - 0.01 },
            Sample { size: 1.0, value: 300.0 - 12.0 * 1.0, displacement: 1.0 - 0.0025 },
            Sample { size: 0.5, value: 300.0 - 12.0 * 0.25, displacement: 1.0 - 0.000625 },
        ];
        let a = analyze(&samples, true, 0.05, Some(300.0)).unwrap();
        assert_eq!(a.status, Status::Converged);
        assert!(a.converged && !a.singular);
        let p = a.primary.apparent_order.unwrap();
        assert!((p - 2.0).abs() < 1e-10, "p = {p}");
        let ext = a.primary.extrapolated.unwrap();
        assert!((ext - 300.0).abs() < 1e-10, "ext = {ext}");
        assert!(a.extrapolated_reference_error.unwrap() < 1e-12);
    }

    /// Rounded block divisions `3 -> round(4.5) = 5 -> round(6.75) = 7` yield actual
    /// grid sizes `h = 1/3, 1/5, 1/7` (`r32 = 5/3`, `r21 = 7/5`). Using the nominal ratio
    /// `1.5` would misreport `p = ln(3.63)/ln(1.5) ≈ 3.18`; using measured `h = (A/N)^(1/2)`
    /// recovers the exact second-order rate `p = 2.0` and extrapolated limit.
    #[test]
    fn rounded_block_divisions_recover_exact_order_from_measured_h() {
        let phi0 = 100.0;
        let c = 18.0;
        let divs = [3.0_f64, 5.0, 7.0];
        let hs = divs.map(|d| 1.0 / d);
        let vals = hs.map(|h| phi0 + c * h * h);

        // Verify the nominal-ratio distortion (ratio = 1.5 gives p ≈ 3.18).
        let e32 = vals[0] - vals[1];
        let e21 = vals[1] - vals[2];
        let nominal_p = solve_apparent_order(1.5, 1.5, e32 / e21).unwrap();
        assert!((nominal_p - 3.18).abs() < 0.01, "nominal_p = {nominal_p}");

        // With measured h = 1/3, 1/5, 1/7, the true order p = 2.0 and limit phi0 are exact.
        let samples = [0, 1, 2].map(|i| Sample { size: hs[i], value: vals[i], displacement: 1.0 - 0.1 * hs[i] * hs[i] });
        let a = analyze(&samples, true, 0.05, Some(phi0)).unwrap();
        assert_eq!(a.status, Status::Converged);
        let p = a.primary.apparent_order.unwrap();
        assert!((p - 2.0).abs() < 1e-10, "p = {p}");
        let ext = a.primary.extrapolated.unwrap();
        assert!((ext - phi0).abs() < 1e-10, "ext = {ext}");
        let expected_gci = GCI_SAFETY_FACTOR * ((vals[1] - vals[2]).abs() / vals[2]) / ((7.0_f64 / 5.0).powi(2) - 1.0);
        assert!((a.primary.gci.unwrap() - expected_gci).abs() < 1e-12);
    }

    #[test]
    fn non_uniform_refinement_ratios_recover_order() {
        // phi(h) = 100.0 + 5.0 * h^1.5 at h = 3.0, 2.0, 1.0 (r32 = 1.5, r21 = 2.0)
        let p_true = 1.5;
        let samples = [3.0_f64, 2.0, 1.0].map(|h| Sample { size: h, value: 100.0 + 5.0 * h.powf(p_true), displacement: 1.0 + 0.01 * h * h });
        let a = analyze(&samples, true, 0.10, Some(100.0)).unwrap();
        let p = a.primary.apparent_order.unwrap();
        assert!((p - p_true).abs() < 1e-8, "p = {p}");
        assert!((a.primary.extrapolated.unwrap() - 100.0).abs() < 1e-8);
    }

    #[test]
    fn singular_power_law_stress_with_converging_displacement_is_flagged_singular() {
        // Williams 90-degree corner: sigma ~ h^(-0.455), displacement converges at p = 1.09
        let samples = [4.0_f64, 2.0, 1.0].map(|h| Sample { size: h, value: 50.0 * h.powf(-0.455), displacement: 0.5 - 0.005 * h.powf(1.09) });
        let a = analyze(&samples, true, 0.05, None).unwrap();
        assert_eq!(a.status, Status::Singular);
        assert!(a.singular && !a.converged);
        let p = a.primary.apparent_order.unwrap();
        assert!((p + 0.455).abs() < 1e-8, "p = {p}");
        assert!(a.primary.extrapolated.is_none());
        assert_eq!(a.displacement_status, Status::Converged);
        assert!(!a.warnings.is_empty());
    }

    #[test]
    fn sub_tolerance_non_decaying_stress_jitter_is_not_flagged_singular() {
        // 0.03% jitter below 5% tolerance is not flagged singular, while still refusing convergence.
        let samples = [
            Sample { size: 4.0, value: 100.00, displacement: 1.0 - 0.004 },
            Sample { size: 2.0, value: 100.02, displacement: 1.0 - 0.001 },
            Sample { size: 1.0, value: 100.05, displacement: 1.0 - 0.00025 },
        ];
        let a = analyze(&samples, true, 0.05, None).unwrap();
        assert_eq!(a.status, Status::NotConverged);
        assert!(!a.singular && !a.converged);
    }

    #[test]
    fn low_apparent_order_below_half_is_not_converged() {
        // p = 0.35 < MIN_CONVERGENT_ORDER (0.5): outside the reliable asymptotic range.
        let samples = [4.0_f64, 2.0, 1.0].map(|h| Sample { size: h, value: 100.0 - 5.0 * h.powf(0.35), displacement: 1.0 - 0.01 * h * h });
        let a = analyze(&samples, true, 0.05, None).unwrap();
        assert_eq!(a.status, Status::NotConverged);
        assert!(a.primary.extrapolated.is_none());
        assert!(a.primary.gci.is_none());
    }

    #[test]
    fn superconvergent_order_is_capped_at_formal_ceiling() {
        // phi(h) = 100.0 - h^6 has apparent order 6, but GCI/extrapolation cap p at 4.
        let samples = [2.0_f64, 1.0, 0.5].map(|h| Sample { size: h, value: 100.0 - h.powi(6), displacement: 1.0 - 0.001 * h * h });
        let a = analyze(&samples, true, 0.05, None).unwrap();
        assert!((a.primary.apparent_order.unwrap() - 6.0).abs() < 1e-8);
        let rel = (samples[1].value - samples[2].value).abs() / samples[2].value;
        let expected_gci = GCI_SAFETY_FACTOR * rel / (2.0_f64.powi(4) - 1.0);
        assert!((a.primary.gci.unwrap() - expected_gci).abs() < 1e-12);
        assert!(a.warnings.iter().any(|w| w.contains("capped at 4")));
    }

    #[test]
    fn flat_exact_solution_is_converged_with_zero_error() {
        let samples = [4.0, 2.0, 1.0].map(|h| Sample { size: h, value: 125.0, displacement: 0.25 });
        let a = analyze(&samples, true, 0.05, Some(125.0)).unwrap();
        assert_eq!(a.status, Status::Converged);
        assert!(a.converged && !a.singular);
        assert_eq!(a.primary.estimated_error, Some(0.0));
        assert_eq!(a.primary.gci, Some(0.0));
    }

    #[test]
    fn oscillation_uses_stern_half_range_uncertainty() {
        // S_U = 101, S_L = 99 -> U_G = 0.5 * (101 - 99) = 1.0 -> 1.0 / 99.5 ≈ 1.005% <= 2%
        let tight = [
            Sample { size: 4.0, value: 99.0, displacement: 1.0 },
            Sample { size: 2.0, value: 101.0, displacement: 1.0 },
            Sample { size: 1.0, value: 99.5, displacement: 1.0 },
        ];
        let a = analyze(&tight, true, 0.02, None).unwrap();
        assert_eq!(a.status, Status::Converged);
        assert!(a.converged && !a.singular);

        // Same series at tolerance 0.5% -> 1.005% > 0.5% -> Oscillatory
        let b = analyze(&tight, true, 0.005, None).unwrap();
        assert_eq!(b.status, Status::Oscillatory);
        assert!(!b.converged && !b.singular);
    }

    #[test]
    fn large_oscillation_is_flagged_oscillatory() {
        let samples = [
            Sample { size: 4.0, value: 80.0, displacement: 0.9 },
            Sample { size: 2.0, value: 120.0, displacement: 0.98 },
            Sample { size: 1.0, value: 95.0, displacement: 1.0 },
        ];
        let a = analyze(&samples, true, 0.05, None).unwrap();
        assert_eq!(a.status, Status::Oscillatory);
        assert!(!a.converged && !a.singular);
    }
}
