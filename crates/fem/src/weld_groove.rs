//! Tractions on the rectangular fused section of a butt weld. The depth E spans
//! the full plate for complete joint penetration (CJP), or only the fused ligament
//! for partial penetration (PJP). Distance u runs from the fused root to the face.
//!
//! - R. G. Budynas and J. K. Nisbett, *Shigley's Mechanical Engineering Design*,
//!   11th ed., McGraw-Hill Education, 2020, Ch. 9, §9-2, Eqs. (9-1), (9-2)
//!   give the nominal normal and shear stresses F/(EL). Table 9-4 distinguishes
//!   tension, compression, bending and shear. The caller supplies the applicable limits.
//! - R. G. Budynas and A. M. Sadegh, *Roark's Formulas for Stress and Strain*,
//!   9th ed., McGraw-Hill Education, 2020, §19.2, p. 726, Eq. (19.2-1) gives
//!   the same direct stress on the effective section.
//! - ASME Boiler and Pressure Vessel Code, Section VIII, Division 2, Part 5,
//!   Annex 5-A, ¶5-A.4. The through-depth mean preserves force. The normal
//!   first moment times 6/E² preserves bending, positive in tension at the root.
//!   The residual at either surface is its nonlinear peak.
//! - A. Hobbacher, *Fatigue Design of Welded Joints and Components: Recommendations
//!   of IIW Joint Working Group XIII-XV*, Abington Publishing, 1996, §3.8.2 and
//!   Table {3.8}-2. Structural magnification is 1 + |σb|/|σm|. For general transverse
//!   butt welds, divide by the included 1.30 and apply a floor of one. IIW-1823-07
//!   (Dec. 2008), Table {3.8}-2, gives a lower nominal stress allowance for
//!   flat-position shop welds.

use crate::frame::{Axes, Vec3, cross, dot, scale, sub};
use crate::rotation::rotate;
use crate::{Error, Result};
use serde::Serialize;

pub const MIN_POINTS_ALONG: usize = 3;
pub const MAX_POINTS_ALONG: usize = 201;
pub const DEFAULT_POINTS_ALONG: usize = 11;
pub const MIN_POINTS_DEPTH: usize = 5;
pub const MAX_POINTS_DEPTH: usize = 101;
pub const DEFAULT_POINTS_DEPTH: usize = 11;
/// Allow one part in a thousand along the root when picking the face.
pub const MAX_ORTHOGONALITY_COS: f64 = 1e-3; // unit-factors: angular tolerance
/// Report only km < 100. At or below 1% of the linearised surface stress,
/// numerical membrane stress in pure bending can dominate the ratio.
const MIN_MEMBRANE_SHARE: f64 = 1e-2;

#[derive(Clone, Copy, Debug)]
pub struct GrooveFrame {
    /// Across the joint, through the fused depth, along the root.
    pub axes: Axes,
    pub length: f64,
    pub depth: f64,
    pub area: f64,
}

fn magnitude([x, y, z]: Vec3) -> f64 {
    libm::hypot(libm::hypot(x, y), z)
}

/// Construct a right-handed frame. Project out the small longitudinal picking
/// error so the sampling rectangle ends exactly on the face.
pub fn groove_frame(root_start: Vec3, root_end: Vec3, face_end: Vec3) -> Result<GrooveFrame> {
    let root = sub(root_end, root_start);
    let length = magnitude(root);
    if !length.is_finite() || length <= 0.0 {
        return Err(Error::Invalid("root_start and root_end must define a finite, positive weld length".into()));
    }
    let l = root.map(|v| v / length);
    let raw = sub(face_end, root_start);
    let slant = magnitude(raw);
    if !slant.is_finite() || slant <= 0.0 || dot(raw.map(|v| v / slant), l).abs() > MAX_ORTHOGONALITY_COS {
        return Err(Error::Invalid("face_end must define a finite, nonzero depth perpendicular to the root from root_start".into()));
    }
    let perp = sub(raw, scale(l, dot(raw, l)));
    let norm = magnitude(perp);
    let t = perp.map(|v| v / norm);
    let depth = dot(raw, t);
    let frame = GrooveFrame { axes: [cross(t, l), t, l], length, depth, area: length * depth };
    frame.validate()?;
    Ok(frame)
}

impl GrooveFrame {
    fn validate(self) -> Result<()> {
        let [n, t, l] = self.axes;
        let tol = 32.0 * f64::EPSILON;
        if ![self.length, self.depth, self.area].iter().all(|&v| v.is_finite() && v > 0.0)
            || self.area != self.length * self.depth
            || !self.axes.iter().all(|&axis| (dot(axis, axis) - 1.0).abs() <= tol)
            || dot(t, l).abs() > tol
            || magnitude(sub(n, cross(t, l))) > tol
        {
            return Err(Error::Invalid("invalid groove dimensions or axes".into()));
        }
        Ok(())
    }
}

#[derive(Debug, Serialize)]
pub struct GrooveStation {
    pub s: f64,
    pub membrane: Vec3,
    pub bending_normal: f64,
    pub root_normal: f64,
    pub face_normal: f64,
    pub root_peak: f64,
    pub face_peak: f64,
    pub surface_normal_abs: f64,
    pub shear: f64,
    pub km: Option<f64>,
    pub km_eff: Option<f64>,
}

/// Maxima are independent. Ties retain the first station along the root.
#[derive(Debug, Default, Serialize)]
pub struct GroovePeak {
    pub membrane_normal_abs: f64,
    pub membrane_normal_abs_s: f64,
    pub bending_normal_abs: f64,
    pub bending_normal_abs_s: f64,
    pub surface_normal_abs: f64,
    pub surface_normal_abs_s: f64,
    pub shear: f64,
    pub shear_s: f64,
    pub magnification_km: Option<f64>,
    pub magnification_km_s: Option<f64>,
    pub magnification_km_eff: Option<f64>,
}

impl GroovePeak {
    fn include(&mut self, row: &GrooveStation) {
        let update = |peak: &mut f64, s: &mut f64, value: f64| {
            if value > *peak {
                *peak = value;
                *s = row.s;
            }
        };
        update(&mut self.membrane_normal_abs, &mut self.membrane_normal_abs_s, row.membrane[0].abs());
        update(&mut self.bending_normal_abs, &mut self.bending_normal_abs_s, row.bending_normal.abs());
        update(&mut self.surface_normal_abs, &mut self.surface_normal_abs_s, row.surface_normal_abs);
        update(&mut self.shear, &mut self.shear_s, row.shear);
        if row.km > self.magnification_km {
            self.magnification_km = row.km;
            self.magnification_km_s = Some(row.s);
            self.magnification_km_eff = row.km_eff;
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct GrooveAllowables {
    pub membrane: Option<f64>,
    /// Limit on the extreme linearised surface stress, including membrane.
    pub bending: Option<f64>,
    pub shear: Option<f64>,
}

#[derive(Debug, Serialize)]
pub struct GrooveCheck {
    pub stress: f64,
    pub allowable: f64,
    pub utilisation: f64,
    pub safety_factor: Option<f64>,
}

#[derive(Debug, Serialize)]
pub struct GrooveChecks {
    pub membrane: Option<GrooveCheck>,
    pub bending: Option<GrooveCheck>,
    pub shear: Option<GrooveCheck>,
}

fn check(stress: f64, limit: Option<f64>) -> Result<Option<GrooveCheck>> {
    let Some(allowable) = limit else { return Ok(None) };
    if !allowable.is_finite() || allowable <= 0.0 {
        return Err(Error::Invalid("groove allowables must be finite and positive".into()));
    }
    let utilisation = stress / allowable;
    let safety_factor = (stress > 0.0).then(|| allowable / stress);
    if !utilisation.is_finite() || safety_factor.is_some_and(|v| !v.is_finite()) {
        return Err(Error::Invalid("groove allowable ratio overflowed".into()));
    }
    Ok(Some(GrooveCheck { stress, allowable, utilisation, safety_factor }))
}

#[derive(Debug, Serialize)]
pub struct GrooveAssessment {
    pub stations: Vec<GrooveStation>,
    pub mean_membrane: Vec3,
    pub mean_bending_normal: f64,
    pub forces: Vec3,
    pub resultant_force: f64,
    pub bending_moment: f64,
    pub peak: GroovePeak,
    pub checks: GrooveChecks,
}

/// Composite Simpson rule on the unit interval. Both integrations use mean
/// values, so the physical dimensions enter only in the section resultants.
fn weight(i: usize, count: usize) -> f64 {
    let coefficient = if i == 0 || i + 1 == count {
        1.0
    } else if i.is_multiple_of(2) {
        2.0
    } else {
        4.0
    };
    coefficient / (3.0 * (count - 1) as f64)
}

fn station(axes: &Axes, s: f64, samples: &[[f64; 6]]) -> Result<GrooveStation> {
    let mut membrane = [0.0; 3];
    let mut bending_normal = 0.0;
    let mut root = 0.0;
    let mut face = 0.0;
    for (j, stress) in samples.iter().enumerate() {
        if !stress.iter().all(|v| v.is_finite()) {
            return Err(Error::Invalid("groove stress samples must be finite".into()));
        }
        let [normal, _, _, transverse, parallel, _] = rotate(axes, stress);
        if j == 0 {
            root = normal;
        }
        face = normal;
        let w = weight(j, samples.len());
        for (mean, traction) in membrane.iter_mut().zip([normal, transverse, parallel]) {
            *mean += w * traction;
        }
        // Normalised lever 6(E/2 − u)/E. Quadratic stresses give a cubic integrand.
        let last = (samples.len() - 1) as f64;
        bending_normal += w * normal * (3.0 * (last - 2.0 * j as f64) / last);
    }
    let [normal, transverse, parallel] = membrane;
    let root_normal = normal + bending_normal;
    let face_normal = normal - bending_normal;
    let root_peak = root - root_normal;
    let face_peak = face - face_normal;
    let surface_normal_abs = normal.abs() + bending_normal.abs();
    let shear = libm::hypot(transverse, parallel);
    if ![surface_normal_abs, root_peak, face_peak, shear].iter().all(|v| v.is_finite()) {
        return Err(Error::Invalid("groove station stresses overflowed".into()));
    }
    let km = (normal.abs() > MIN_MEMBRANE_SHARE * surface_normal_abs).then(|| surface_normal_abs / normal.abs());
    let km_eff = km.map(|k| (k / 1.30).max(1.0));
    Ok(GrooveStation { s, membrane, bending_normal, root_normal, face_normal, root_peak, face_peak, surface_normal_abs, shear, km, km_eff })
}

/// Integrate equally spaced global stresses (xx, yy, zz, xy, xz, yz) in rows
/// along the weld, each running root to face. Check limits before cancellation
/// between stations can conceal a local overload.
pub fn evaluate_groove(
    frame: GrooveFrame,
    n_along: usize,
    n_depth: usize,
    samples: &[[f64; 6]],
    allowables: GrooveAllowables,
) -> Result<GrooveAssessment> {
    frame.validate()?;
    if !(MIN_POINTS_ALONG..=MAX_POINTS_ALONG).contains(&n_along)
        || !(MIN_POINTS_DEPTH..=MAX_POINTS_DEPTH).contains(&n_depth)
        || n_along.is_multiple_of(2)
        || n_depth.is_multiple_of(2)
        || samples.len() != n_along * n_depth
    {
        return Err(Error::Invalid("groove samples must match the bounded odd station and depth counts".into()));
    }
    let mut stations = Vec::with_capacity(n_along);
    let mut peak = GroovePeak::default();
    let mut mean_membrane = [0.0; 3];
    let mut mean_bending_normal = 0.0;
    for (i, samples) in samples.chunks_exact(n_depth).enumerate() {
        let row = station(&frame.axes, frame.length * (i as f64 / (n_along - 1) as f64), samples)?;
        let w = weight(i, n_along);
        for (mean, value) in mean_membrane.iter_mut().zip(row.membrane) {
            *mean += w * value;
        }
        mean_bending_normal += w * row.bending_normal;
        peak.include(&row);
        stations.push(row);
    }
    let forces = mean_membrane.map(|v| v * frame.area);
    let resultant_force = magnitude(forces);
    let bending_moment = mean_bending_normal * (frame.area * frame.depth / 6.0);
    if !resultant_force.is_finite() || !bending_moment.is_finite() {
        return Err(Error::Invalid("groove section resultants overflowed".into()));
    }
    let checks = GrooveChecks {
        membrane: check(peak.membrane_normal_abs, allowables.membrane)?,
        bending: check(peak.surface_normal_abs, allowables.bending)?,
        shear: check(peak.shear, allowables.shear)?,
    };
    Ok(GrooveAssessment { stations, mean_membrane, mean_bending_normal, forces, resultant_force, bending_moment, peak, checks })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rotation::{apply, transpose};

    const ROOT: Vec3 = [0.0, 0.0, 4.0];
    const FACE: Vec3 = [0.0, 2.0, 0.0];

    fn frame() -> GrooveFrame {
        groove_frame([0.0; 3], ROOT, FACE).unwrap()
    }

    fn close(actual: f64, expected: f64) {
        assert!((actual - expected).abs() < 1e-12 * expected.abs().max(1.0), "{actual} vs {expected}");
    }

    fn profile(f: impl Fn(f64) -> f64) -> GrooveAssessment {
        let row = (0..5).map(|j| [f(j as f64 / 4.0), 0.0, 0.0, 0.0, 0.0, 0.0]).collect::<Vec<_>>();
        evaluate_groove(frame(), 3, 5, &row.repeat(3), GrooveAllowables::default()).unwrap()
    }

    #[test]
    fn cjp_direct_loads_and_pure_bending() {
        let g = frame();
        let axial = profile(|_| 80.0 / g.area);
        close(axial.mean_membrane[0], 10.0);
        close(axial.forces[0], 80.0);
        close(axial.bending_moment, 0.0);
        close(axial.peak.magnification_km_eff.unwrap(), 1.0);

        let shear = evaluate_groove(g, 3, 5, &[[0.0, 0.0, 0.0, -3.0, 4.0, 0.0]; 15], GrooveAllowables::default()).unwrap();
        close(shear.peak.shear, 5.0);
        close(shear.forces[1], -24.0);
        close(shear.forces[2], 32.0);
        close(shear.resultant_force, 40.0);
        assert_eq!(shear.peak.magnification_km, None);

        let moment = 12.0;
        let b = 6.0 * moment / (g.depth * g.depth * g.length);
        let pure = profile(|u| b * (1.0 - 2.0 * u));
        close(pure.mean_membrane[0], 0.0);
        close(pure.mean_bending_normal, b);
        close(pure.bending_moment, moment);
        close(pure.stations[0].root_normal, b);
        close(pure.stations[0].face_normal, -b);
        assert!(pure.stations.iter().all(|row| row.km.is_none() && row.km_eff.is_none()));
        assert_eq!(pure.peak.magnification_km_s, None);
    }

    #[test]
    fn magnification_requires_more_than_one_percent_membrane() {
        let linear = |m: f64, b: f64| profile(|u| m + b * (1.0 - 2.0 * u));
        // Multiples of three keep the Simpson sums exact at the 3/300 boundary.
        for out in [linear(0.0, 0.0), linear(5e-4, 6.0), linear(3.0, 297.0)] {
            assert!(out.stations.iter().all(|row| row.km.is_none() && row.km_eff.is_none()));
            assert_eq!(out.peak.magnification_km, None);
            assert_eq!(out.peak.magnification_km_eff, None);
        }
        let compression = linear(-3.0, 294.0);
        close(compression.peak.magnification_km.unwrap(), 99.0);
        close(compression.peak.magnification_km_eff.unwrap(), 99.0 / 1.30);
    }

    #[test]
    fn eccentric_force_magnifies_the_root() {
        let g = frame();
        for e in [0.05, 0.5] {
            let ratio = 6.0 * e / g.depth;
            let out = profile(|u| 10.0 * (1.0 + ratio * (1.0 - 2.0 * u)));
            close(out.bending_moment, 80.0 * e);
            close(out.mean_bending_normal / out.mean_membrane[0], ratio);
            close(out.peak.magnification_km.unwrap(), 1.0 + ratio);
            close(out.peak.magnification_km_eff.unwrap(), ((1.0 + ratio) / 1.30).max(1.0));
        }
    }

    #[test]
    fn quadratic_profile_preserves_the_first_moment_and_both_residuals() {
        let out = profile(|u| 12.0 * u * u);
        close(out.mean_membrane[0], 4.0);
        close(out.mean_bending_normal, -6.0);
        close(out.stations[0].root_peak, 2.0);
        close(out.stations[0].face_peak, 2.0);
        close(out.peak.surface_normal_abs, 10.0);
    }

    #[test]
    fn reversing_loads_check_each_limit_at_its_own_peak() {
        // Simpson means vanish for both [4, 1, -8] and [-6, 1, 2].
        let mut samples = Vec::new();
        for (m, b, shear) in [(4.0, -6.0, 4.0), (1.0, 1.0, -2.0), (-8.0, 2.0, 4.0)] {
            for j in 0..5 {
                samples.push([m + b * (1.0 - j as f64 / 2.0), 0.0, 0.0, shear, 0.0, 0.0]);
            }
        }
        let limits = GrooveAllowables { membrane: Some(4.0), bending: Some(20.0), shear: Some(8.0) };
        let out = evaluate_groove(frame(), 3, 5, &samples, limits).unwrap();
        close(out.resultant_force, 0.0);
        close(out.bending_moment, 0.0);
        close(out.peak.membrane_normal_abs_s, 4.0);
        close(out.peak.bending_normal_abs_s, 0.0);
        close(out.peak.shear_s, 0.0);
        close(out.peak.magnification_km_s.unwrap(), 0.0);
        close(out.checks.membrane.unwrap().utilisation, 2.0);
        close(out.checks.bending.unwrap().safety_factor.unwrap(), 2.0);
        close(out.checks.shear.unwrap().utilisation, 0.5);
        let zero = evaluate_groove(frame(), 3, 5, &[[0.0; 6]; 15], limits).unwrap();
        assert_eq!(zero.checks.bending.unwrap().safety_factor, None);
    }

    #[test]
    fn projected_depth_and_traction_are_invariant_under_rigid_rotation() {
        let oblique = [0.0, 2.0, 0.0018];
        let g = groove_frame([0.0; 3], ROOT, oblique).unwrap();
        assert_eq!(g.depth, 2.0);
        assert_eq!(g.area, 8.0);
        let q = [[1.0, 2.0, 2.0], [2.0, 1.0, -2.0], [-2.0, 2.0, -1.0]].map(|axis| axis.map(|v| v / 3.0));
        let rotated = groove_frame([0.0; 3], apply(&q, &ROOT), apply(&q, &oblique)).unwrap();
        close(rotated.depth, g.depth);
        for (a, b) in rotated.axes.iter().flatten().zip(transpose(&q).iter().flatten()) {
            close(*a, *b);
        }
        let samples: Vec<_> = (0..15).map(|j| [j as f64, 12.0, -3.0, 4.0, -5.0, 7.0]).collect();
        let turned = samples.iter().map(|s| rotate(&q, s)).collect::<Vec<_>>();
        let a = evaluate_groove(g, 3, 5, &samples, GrooveAllowables::default()).unwrap();
        let b = evaluate_groove(rotated, 3, 5, &turned, GrooveAllowables::default()).unwrap();
        for (x, y) in a.forces.into_iter().zip(b.forces) {
            close(x, y);
        }
        close(a.bending_moment, b.bending_moment);
        close(a.peak.surface_normal_abs, b.peak.surface_normal_abs);
    }

    #[test]
    fn rejects_degenerate_frames_invalid_grids_and_nonfinite_arithmetic() {
        let zero = [0.0; 3];
        for face in [zero, ROOT, [0.0, 2.0, 0.003], [f64::NAN; 3], [f64::INFINITY; 3]] {
            assert!(groove_frame(zero, ROOT, face).is_err());
        }
        assert!(groove_frame(zero, zero, FACE).is_err());
        assert!(groove_frame(zero, [0.0, 0.0, f64::MAX], FACE).is_err());
        let mut samples = [[0.0; 6]; 15];
        for (n, m) in [(0, 5), (3, 3), (4, 5), (3, 6), (3, 7), (usize::MAX, usize::MAX)] {
            assert!(evaluate_groove(frame(), n, m, &samples, GrooveAllowables::default()).is_err());
        }
        for value in [0.0, -1.0, f64::INFINITY, f64::NAN] {
            let limits = GrooveAllowables { shear: Some(value), ..Default::default() };
            assert!(evaluate_groove(frame(), 3, 5, &samples, limits).is_err());
        }
        samples[14][5] = f64::NAN;
        assert!(evaluate_groove(frame(), 3, 5, &samples, GrooveAllowables::default()).is_err());
        assert!(evaluate_groove(frame(), 3, 5, &[[f64::MAX; 6]; 15], GrooveAllowables::default()).is_err());
        assert!(check(f64::MIN_POSITIVE, Some(f64::MAX)).is_err());
    }
}
