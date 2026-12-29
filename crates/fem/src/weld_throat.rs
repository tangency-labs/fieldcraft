//! Traction on the rectangular throat of a straight fillet weld.
//!
//! - R. G. Budynas and J. K. Nisbett, *Shigley's Mechanical Engineering Design*, 11th ed.,
//!   McGraw-Hill Education, 2020, Ch. 9, Sec. 9-2, Eq. (9-3). For equal legs h the cut
//!   h/(cos θ + sin θ) is shortest at 45°, giving a = h/√2. Treating the entire transmitted
//!   force as shear gives F/(a L), the magnitude of the mean traction.
//! - R. G. Budynas and A. M. Sadegh, *Roark's Formulas for Stress and Strain*, 9th ed.,
//!   McGraw-Hill Education, 2020, Sec. 19.2, pp. 725–726, Eq. (19.2-2). We retain the
//!   exact altitude in place of the rounded 0.707 times the leg in the nominal shear formula.
//! - EN 1993-1-8:2005, *Eurocode 3 — Design of steel structures — Part 1-8: Design of
//!   joints*, §4.5.3.2. Resolve the traction into normal, transverse and longitudinal
//!   components. The directional equivalent is √(σ⊥² + 3(τ⊥² + τ∥²)).
//!
//! Integrate signed components across the throat and then along the root by composite
//! Simpson quadrature (Burden & Faires, *Numerical Analysis*, 9th ed., §4.4). Taking
//! magnitudes afterwards preserves equilibrium even when traction reverses. For each
//! caller-supplied allowable, the governing station along the root is where the
//! corresponding measure of the through-throat mean is greatest. This checks the
//! shear demand per unit length along the weld (EN 1993-1-8:2005 §4.5.3.3) and
//! likewise takes independent peaks for the directional equivalent and |σ⊥|.

use crate::frame::{Vec3, cross, dot, norm, scale, sub, unit};
use crate::rotation::{Mat3, rotate};
use crate::{Error, Result};

/// One Simpson panel needs three points. The sampling defaults use five panels along
/// the root and three across the throat, with work capped at 100 × 50 panels.
pub const MIN_POINTS_ALONG: usize = 3;
pub const MAX_POINTS_ALONG: usize = 201;
pub const DEFAULT_POINTS_ALONG: usize = 11;
pub const MIN_POINTS_THROAT: usize = 3;
pub const MAX_POINTS_THROAT: usize = 101;
pub const DEFAULT_POINTS_THROAT: usize = 7;

/// Permit an axial projection of at most one part in a thousand of the throat.
pub const MAX_ORTHOGONALITY_COS: f64 = 1e-3; // unit-factors: dimensionless angular tolerance

#[derive(Debug, Clone, Copy)]
pub struct ThroatFrame {
    /// Rows are the throat normal, the direction across the throat and the root direction.
    pub axes: Mat3,
    pub length: f64,
    pub throat: f64,
    pub area: f64,
}

#[derive(Debug, Default, Clone, Copy)]
pub struct ThroatAllowables {
    pub shear: Option<f64>,
    pub equivalent: Option<f64>,
    pub normal: Option<f64>,
}

#[derive(Debug, Clone, Copy, serde::Serialize)]
pub struct Check {
    pub allowable: f64,
    pub utilisation: f64,
    /// No finite factor at zero stress.
    pub safety_factor: Option<f64>,
}

#[derive(Debug, Clone, Copy, serde::Serialize)]
pub struct ThroatChecks {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub shear: Option<Check>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub equivalent: Option<Check>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub normal: Option<Check>,
}

#[derive(Debug, Clone, Copy)]
pub struct Station {
    /// Distance along the root from its start.
    pub s: f64,
    /// Signed mean through the throat in frame order.
    pub mean: Vec3,
    pub resultant_shear: f64,
    pub directional_equivalent: f64,
}

/// Independent maxima of the through-throat means' measures and their distances
/// from the root start. The first station wins a tie.
#[derive(Debug, Default, Clone, Copy)]
pub struct ThroatPeak {
    pub resultant_shear: f64,
    pub resultant_shear_s: f64,
    pub directional_equivalent: f64,
    pub directional_equivalent_s: f64,
    pub normal_abs: f64,
    pub normal_abs_s: f64,
}

#[derive(Debug)]
pub struct ThroatAssessment {
    pub stations: Vec<Station>,
    /// Signed area mean and integrated force in frame order (normal, transverse, parallel).
    pub mean: Vec3,
    pub forces: Vec3,
    pub resultant_force: f64,
    pub resultant_shear: f64,
    pub directional_equivalent: f64,
    pub peak: ThroatPeak,
    /// Each allowable is checked against its own governing station in `peak`.
    pub checks: ThroatChecks,
}

fn positive(x: f64) -> bool {
    x.is_finite() && x > 0.0
}

// Scale first so the squared length cannot overflow or underflow.
fn direction(v: Vec3, end: &str) -> Result<(Vec3, f64)> {
    let largest = v.into_iter().map(f64::abs).fold(0.0, f64::max);
    let scaled = v.map(|x| x / largest);
    let n = norm(scaled);
    let length = largest * n;
    if !positive(length) {
        return Err(Error::Invalid(format!("root_start and {end} coincide or give a non-finite length")));
    }
    Ok((scaled.map(|x| x / n), length))
}

/// Construct the right-handed frame at the root start. Project the throat endpoint
/// onto the plane perpendicular to the root so the sampled cut ends on the weld face.
pub fn throat_frame(root_start: Vec3, root_end: Vec3, throat_end: Vec3) -> Result<ThroatFrame> {
    let (l, length) = direction(sub(root_end, root_start), "root_end")?;
    let t_raw = sub(throat_end, root_start);
    let (t, _) = direction(t_raw, "throat_end")?;
    let axial = dot(l, t);
    if axial.abs() > MAX_ORTHOGONALITY_COS {
        return Err(Error::Invalid("root_start to throat_end must be perpendicular to the weld root".into()));
    }
    let t_perp = unit(sub(t, scale(l, axial))).ok_or_else(|| Error::Invalid("degenerate throat direction".into()))?;
    let throat = dot(t_raw, t_perp);
    let area = length * throat;
    if !positive(area) {
        return Err(Error::Invalid("throat area must be finite and positive".into()));
    }
    Ok(ThroatFrame { axes: [cross(t_perp, l), t_perp, l], length, throat, area })
}

/// Components [σ⊥, τ⊥, τ∥] of σ n in the throat frame.
pub fn throat_tractions(axes: &Mat3, stress: &[f64; 6]) -> Vec3 {
    let local = rotate(axes, stress);
    [local[0], local[3], local[4]]
}

/// The interval length cancels in the mean. Callers supply odd counts of at least three.
fn simpson_mean(values: impl ExactSizeIterator<Item = Vec3>) -> Vec3 {
    let intervals = values.len() - 1;
    let mut mean = [0.0; 3];
    for (i, value) in values.enumerate() {
        let weight = if i == 0 || i == intervals {
            1.0
        } else if i.is_multiple_of(2) {
            2.0
        } else {
            4.0
        };
        let fraction = weight / (3 * intervals) as f64;
        for (sum, v) in mean.iter_mut().zip(value) {
            *sum += fraction * v;
        }
    }
    mean
}

fn measures([normal, transverse, parallel]: Vec3) -> Result<(f64, f64)> {
    let shear = libm::hypot(transverse, parallel);
    let resultant = libm::hypot(normal, shear);
    let equivalent = libm::hypot(normal, 3.0_f64.sqrt() * shear);
    if !resultant.is_finite() || !equivalent.is_finite() {
        return Err(Error::Invalid("non-finite integrated throat stress".into()));
    }
    Ok((resultant, equivalent))
}

fn check(name: &str, stress: f64, limit: Option<f64>) -> Result<Option<Check>> {
    let Some(allowable) = limit else { return Ok(None) };
    if !positive(allowable) {
        return Err(Error::Invalid(format!("allowable_{name} must be finite and positive")));
    }
    let utilisation = stress / allowable;
    let safety_factor = (stress > 0.0).then(|| allowable / stress);
    if !utilisation.is_finite() || safety_factor.is_some_and(|x| !x.is_finite()) {
        return Err(Error::Invalid(format!("allowable_{name} gives a non-finite ratio")));
    }
    Ok(Some(Check { allowable, utilisation, safety_factor }))
}

/// Assess a uniform grid including both endpoints in each direction. Supply global
/// stresses in rows along the root, with the throat coordinate varying fastest.
/// Allowables use the peak of each measure after averaging across the throat at
/// each longitudinal station. Only the overall stresses and forces average along the root.
pub fn evaluate_throat(
    frame: &ThroatFrame,
    n_along: usize,
    n_throat: usize,
    samples: &[[f64; 6]],
    allowables: ThroatAllowables,
) -> Result<ThroatAssessment> {
    for (name, n, min, max) in
        [("points_along", n_along, MIN_POINTS_ALONG, MAX_POINTS_ALONG), ("points_throat", n_throat, MIN_POINTS_THROAT, MAX_POINTS_THROAT)]
    {
        if !(min..=max).contains(&n) || n.is_multiple_of(2) {
            return Err(Error::Invalid(format!("{name} must be odd and in {min}..={max}")));
        }
    }
    if samples.len() != n_along * n_throat || !samples.iter().flatten().all(|x| x.is_finite()) {
        return Err(Error::Invalid(format!("expected {n_along} × {n_throat} finite stress tensors")));
    }
    if !positive(frame.length) || !positive(frame.throat) || !positive(frame.area) || frame.area != frame.length * frame.throat {
        return Err(Error::Invalid("invalid throat dimensions".into()));
    }
    let mut stations = Vec::with_capacity(n_along);
    let mut peak = ThroatPeak::default();
    for (i, row) in samples.chunks_exact(n_throat).enumerate() {
        let s = frame.length * (i as f64 / (n_along - 1) as f64);
        let mean = simpson_mean(row.iter().map(|stress| throat_tractions(&frame.axes, stress)));
        let (resultant_shear, directional_equivalent) = measures(mean)?;
        if resultant_shear > peak.resultant_shear {
            peak.resultant_shear = resultant_shear;
            peak.resultant_shear_s = s;
        }
        if directional_equivalent > peak.directional_equivalent {
            peak.directional_equivalent = directional_equivalent;
            peak.directional_equivalent_s = s;
        }
        if mean[0].abs() > peak.normal_abs {
            peak.normal_abs = mean[0].abs();
            peak.normal_abs_s = s;
        }
        stations.push(Station { s, mean, resultant_shear, directional_equivalent });
    }
    let mean = simpson_mean(stations.iter().map(|station| station.mean));
    let (resultant_shear, directional_equivalent) = measures(mean)?;
    let forces = scale(mean, frame.area);
    let resultant_force = libm::hypot(forces[0], libm::hypot(forces[1], forces[2]));
    if !resultant_force.is_finite() {
        return Err(Error::Invalid("non-finite integrated throat force".into()));
    }
    let checks = ThroatChecks {
        shear: check("shear", peak.resultant_shear, allowables.shear)?,
        equivalent: check("equivalent", peak.directional_equivalent, allowables.equivalent)?,
        normal: check("normal", peak.normal_abs, allowables.normal)?,
    };
    Ok(ThroatAssessment { stations, mean, forces, resultant_force, resultant_shear, directional_equivalent, peak, checks })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rotation::{IDENTITY, apply, exp_so3};
    use std::f64::consts::SQRT_2;

    fn close(got: f64, want: f64) {
        assert!((got - want).abs() <= 1e-13 * want.abs().max(1.0), "{got} vs {want}");
    }

    fn uniform(frame: &ThroatFrame, stress: [f64; 6]) -> ThroatAssessment {
        evaluate_throat(frame, 3, 3, &[stress; 9], ThroatAllowables::default()).unwrap()
    }

    #[test]
    fn oblique_endpoint_projects_onto_the_plane_normal_to_the_root() {
        let frame = throat_frame([0.0; 3], [0.0, 0.0, 2.0], [3.0, 4.0, 0.004]).unwrap();
        close(frame.throat, 5.0);
        close(frame.area, 10.0);
        let [n, t, l] = frame.axes;
        close(dot(t, l), 0.0);
        close(dot(n, cross(t, l)), 1.0);
        close(n[0], 0.8);
        close(n[1], -0.6);
    }

    #[test]
    fn equal_leg_transverse_and_parallel_loads() {
        let (z, length, force) = (8.0, 16.0, 6400.0);
        let frame = throat_frame([0.0; 3], [0.0, 0.0, length], [z / 2.0, z / 2.0, 0.0]).unwrap();
        let q = force / (z * length);
        // The x face has half a leg of width. Its pull resolves equally on n and t.
        let pull = uniform(&frame, [2.0 * q, 0.0, 0.0, 0.0, 0.0, 0.0]);
        close(pull.mean[0], q);
        close(pull.mean[1], q);
        close(pull.mean[2], 0.0);
        close(pull.resultant_shear, SQRT_2 * q);
        close(pull.directional_equivalent, 2.0 * q);
        close(pull.resultant_force, force);
        // Opposite z shears on the +x and +y faces add on n.
        let parallel = uniform(&frame, [0.0, 0.0, 0.0, 0.0, q, -q]);
        close(parallel.mean[0], 0.0);
        close(parallel.mean[1], 0.0);
        close(parallel.mean[2], SQRT_2 * q);
        close(parallel.resultant_shear, SQRT_2 * q);
        close(parallel.directional_equivalent, 6.0_f64.sqrt() * q);
        close(parallel.forces[2], force);
    }

    #[test]
    fn rigid_rotation_preserves_signed_components_and_measures() {
        let stress = [2.0, 3.0, 4.0, -5.0, 6.0, -7.0];
        let assess = |q: Mat3| {
            let frame = throat_frame([0.0; 3], apply(&q, &[0.0, 0.0, 8.0]), apply(&q, &[1.0, 2.0, 0.0])).unwrap();
            uniform(&frame, rotate(&q, &stress))
        };
        let base = assess(IDENTITY);
        let turned = assess(exp_so3([0.6, -0.5, 0.8]));
        for (got, want) in turned.mean.into_iter().zip(base.mean) {
            close(got, want);
        }
        close(turned.resultant_shear, base.resultant_shear);
        close(turned.directional_equivalent, base.directional_equivalent);
    }

    #[test]
    fn simpson_integrates_biquadratics_before_taking_norms_and_tracks_independent_peaks() {
        let frame = throat_frame([0.0; 3], [0.0, 0.0, 4.0], [0.0, 6.0, 0.0]).unwrap();
        let mut samples = Vec::new();
        // At unit spacing, u²/12 has mean one. Along the root s²/16 has mean 1/3.
        for s in 0..=4 {
            let x = f64::from(s * s) / 16.0;
            for u in 0..=6 {
                let y = f64::from(u * u) / 12.0;
                samples.push([4.0 * x * y, 0.0, 0.0, 3.0 * (1.0 - x) * y, (s as f64 - 2.0) * y, 0.0]);
            }
        }
        let out = evaluate_throat(&frame, 5, 7, &samples, ThroatAllowables::default()).unwrap();
        close(out.stations[2].mean[0], 1.0);
        close(out.forces[0], 32.0);
        close(out.forces[1], 48.0);
        close(out.forces[2], 0.0);
        close(out.resultant_force, 32.0_f64.hypot(48.0));
        close(out.peak.resultant_shear, 20.0_f64.sqrt());
        close(out.peak.resultant_shear_s, 4.0);
        close(out.peak.directional_equivalent, 39.0_f64.sqrt());
        close(out.peak.directional_equivalent_s, 0.0);
        close(out.peak.normal_abs, 4.0);
        close(out.peak.normal_abs_s, 4.0);
    }

    #[test]
    fn reversing_traction_checks_the_peak_station_even_when_the_signed_mean_vanishes() {
        let frame = throat_frame([0.0; 3], IDENTITY[2], IDENTITY[1]).unwrap();
        // The through-throat mean ramps from (−3, −4, 0) to (3, 4, 0).
        // The face traction is twice the station mean and both ends tie.
        let mut samples = Vec::new();
        for s in [-1.0, 0.0, 1.0] {
            for u in [0.0, 1.0, 2.0] {
                samples.push([3.0 * s * u, 0.0, 0.0, 4.0 * s * u, 0.0, 0.0]);
            }
        }
        let limits = ThroatAllowables { shear: Some(10.0), equivalent: Some(6.0), normal: Some(4.0) };
        let out = evaluate_throat(&frame, 3, 3, &samples, limits).unwrap();
        close(out.resultant_force, 0.0);
        close(out.resultant_shear, 0.0);
        close(out.directional_equivalent, 0.0);
        close(out.peak.normal_abs_s, 0.0);
        for (check, utilisation) in [(out.checks.shear, 5.0 / 10.0), (out.checks.equivalent, 57.0_f64.sqrt() / 6.0), (out.checks.normal, 3.0 / 4.0)] {
            let check = check.unwrap();
            close(check.utilisation, utilisation);
            close(check.safety_factor.unwrap(), 1.0 / utilisation);
        }
    }

    #[test]
    fn comparisons_use_magnitudes_and_zero_stress_has_no_finite_safety_factor() {
        let frame = throat_frame([0.0; 3], IDENTITY[2], IDENTITY[1]).unwrap();
        let limits = ThroatAllowables { shear: Some(10.0), equivalent: None, normal: Some(6.0) };
        let out = evaluate_throat(&frame, 3, 3, &[[-3.0, 0.0, 0.0, 4.0, 0.0, 0.0]; 9], limits).unwrap();
        close(out.checks.shear.unwrap().utilisation, 0.5);
        close(out.checks.normal.unwrap().safety_factor.unwrap(), 2.0);
        assert!(out.checks.equivalent.is_none());
        let zero = evaluate_throat(&frame, 3, 3, &[[0.0; 6]; 9], limits).unwrap();
        assert_eq!(zero.checks.shear.unwrap().utilisation, 0.0);
        assert_eq!(zero.checks.shear.unwrap().safety_factor, None);
    }

    #[test]
    fn invalid_geometry_grids_stresses_and_ratios_are_refused() {
        let [x, y, z] = IDENTITY;
        assert!(throat_frame(x, x, y).is_err());
        assert!(throat_frame(x, z, x).is_err());
        assert!(throat_frame([0.0; 3], z, [0.0, 1.0, 0.002]).is_err());
        assert!(throat_frame([0.0; 3], scale(z, f64::MAX), scale(y, 2.0)).is_err());
        let frame = throat_frame([0.0; 3], z, y).unwrap();
        let ok = ThroatAllowables::default();
        let mut samples = [[1.0; 6]; 9];
        for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(evaluate_throat(&frame, 3, 3, &samples, ThroatAllowables { equivalent: Some(bad), ..ok }).is_err());
        }
        assert!(evaluate_throat(&frame, 3, 3, &samples, ThroatAllowables { shear: Some(f64::from_bits(1)), ..ok }).is_err());
        assert!(evaluate_throat(&frame, usize::MAX, usize::MAX, &samples, ok).is_err());
        assert!(evaluate_throat(&frame, 2, 3, &samples, ok).is_err());
        assert!(evaluate_throat(&frame, 3, 4, &[[0.0; 6]; 12], ok).is_err());
        assert!(evaluate_throat(&frame, 3, 3, &samples[..8], ok).is_err());
        samples[4][5] = f64::NAN;
        assert!(evaluate_throat(&frame, 3, 3, &samples, ok).is_err());
        assert!(throat_frame([f64::INFINITY; 3], z, y).is_err());
        assert!(evaluate_throat(&frame, 3, 3, &[[f64::MAX; 6]; 9], ok).is_err());
    }
}
