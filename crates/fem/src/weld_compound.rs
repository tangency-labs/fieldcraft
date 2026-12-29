//! Force transfer across a fused groove ligament and reinforcing fillet throats.
//! Orient the normals out of the same free body. Reversing a normal reverses
//! the traction σ n. Project each signed force onto the joint resultant only
//! after summing in global axes. A resisting share can be negative.
//!
//! - R. G. Budynas and J. K. Nisbett, *Shigley's Mechanical Engineering Design*,
//!   11th ed., McGraw-Hill Education, 2020, Sec. 9-2, Eqs. (9-1)–(9-3) give
//!   the butt and fillet weld stress equations. Table 9-6(a) illustrates
//!   the groove geometry of a thick-plate T-joint.
//! - R. G. Budynas and A. M. Sadegh, *Roark's Formulas for Stress and Strain*,
//!   9th ed., McGraw-Hill Education, 2020, Sec. 19.2, pp. 725–726, Eqs. (19.2-1)
//!   and (19.2-2). Effective area is length times depth or throat thickness.
//! - EN 1993-1-8:2005, *Eurocode 3: Design of steel structures — Part 1-8: Design
//!   of joints*, §§4.5.3.2–4.5.3.3. Combine through-throat means as
//!   √(σ⊥² + 3(τ⊥² + τ∥²)) and check demand along the weld. Every allowable
//!   here uses its own worst longitudinal station, even for reversing loads.
//! - ASME BPVC Section VIII, Division 2, Part 5, Annex 5-A, ¶5-A.4. Preserve
//!   the mean and first moment through the groove. Positive bending raises the
//!   root stress. The residual at either end is the nonlinear peak there.
//! - A. Hobbacher, *Fatigue Design of Welded Joints and Components: Recommendations
//!   of IIW Joint Working Group XIII-XV*, Abington Publishing, 1996, Sec. 3.8.2
//!   and Table {3.8}-2. For general transverse butt welds discount the included
//!   magnification of 1.30, with a floor of one on the effective factor.
//!
//! Composite Simpson integration follows Burden & Faires, *Numerical Analysis*,
//! 9th ed., §4.4. Odd grid sizes cover complete pairs of intervals. The sampling
//! limits bound work independently of the mesh.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::frame::{Axes, Vec3, add, cross, dot, scale, sub, to_global, to_local, unit};
use crate::rotation::{apply, tensor};
use crate::{Error, Result};

pub const MIN_POINTS_ALONG: usize = 3;
pub const MAX_POINTS_ALONG: usize = 201;
pub const DEFAULT_POINTS_ALONG: usize = 11;
pub const MIN_POINTS_DEPTH: usize = 5;
pub const MAX_POINTS_DEPTH: usize = 101;
pub const DEFAULT_POINTS_DEPTH: usize = 11;
pub const MIN_POINTS_THROAT: usize = 3;
pub const MAX_POINTS_THROAT: usize = 101;
pub const DEFAULT_POINTS_THROAT: usize = 7;
pub const MAX_FILLETS: usize = 4;
/// Permit up to one part in a thousand of longitudinal picking error.
pub const MAX_ORTHOGONALITY_COS: f64 = 1e-3; // unit-factors: angular tolerance
/// Limit km to below 100 so membrane noise in near-pure bending cannot set the peak.
pub const MIN_MEMBRANE_SHARE: f64 = 1e-2;
/// As for km, limit amplification of residuals to below 100 when projecting forces.
pub const MIN_FORCE_SHARE: f64 = 1e-2;

fn magnitude([x, y, z]: Vec3) -> f64 {
    libm::hypot(libm::hypot(x, y), z)
}

fn finite(x: f64) -> Result<f64> {
    if x.is_finite() { Ok(x) } else { Err(Error::Invalid("non-finite compound weld stress, force or ratio".into())) }
}

fn direction(v: Vec3) -> Result<(Vec3, f64)> {
    let length = magnitude(v);
    // Scale first so even subnormal lengths cannot distort the axes.
    let largest = v.into_iter().map(f64::abs).fold(0.0, f64::max);
    unit(v.map(|x| x / largest))
        .filter(|_| length.is_finite() && length > 0.0)
        .map(|axis| (axis, length))
        .ok_or_else(|| Error::Invalid("section edges must be finite and nonzero".into()))
}

/// A projected rectangular grid. The rows of the axes are the outward normal,
/// the direction across the cut and the root tangent.
#[derive(Clone, Copy, Debug)]
pub struct Section {
    origin: Vec3,
    axes: Axes,
    length: f64,
    width: f64,
    area: f64,
    along: usize,
    across: usize,
}

impl Section {
    pub fn new(root_start: Vec3, root_end: Vec3, far_end: Vec3, along: usize, across: usize) -> Result<Self> {
        if !(MIN_POINTS_ALONG..=MAX_POINTS_ALONG).contains(&along)
            || along.is_multiple_of(2)
            || !(MIN_POINTS_THROAT..=MAX_POINTS_THROAT).contains(&across)
            || across.is_multiple_of(2)
        {
            return Err(Error::Invalid("expected odd sample counts within the section limits".into()));
        }
        let (l, length) = direction(sub(root_end, root_start))?;
        let raw = sub(far_end, root_start);
        let (t, _) = direction(raw)?;
        let axial = dot(t, l);
        if axial.abs() > MAX_ORTHOGONALITY_COS {
            return Err(Error::Invalid("the span from root_start must be perpendicular to the root".into()));
        }
        let t = unit(sub(t, scale(l, axial))).ok_or_else(|| Error::Invalid("degenerate section".into()))?;
        let width = dot(raw, t);
        let area = length * width;
        if !area.is_finite() || area <= 0.0 {
            return Err(Error::Invalid("section area must be finite and positive".into()));
        }
        Ok(Self { origin: root_start, axes: [cross(t, l), t, l], length, width, area, along, across })
    }

    pub fn dimensions(&self) -> (f64, f64) {
        (self.length, self.width)
    }

    /// Station-major order, from root to face at each station.
    pub fn points(&self) -> impl Iterator<Item = Vec3> + '_ {
        let [_, t, l] = self.axes;
        (0..self.along).flat_map(move |i| {
            let start = add(self.origin, scale(l, self.length * fraction(i, self.along)));
            (0..self.across).map(move |j| add(start, scale(t, self.width * fraction(j, self.across))))
        })
    }
}

#[derive(Clone, Debug)]
pub struct Fillet {
    pub name: String,
    pub section: Section,
}

#[derive(Clone, Copy, Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CompoundAllowables {
    pub groove_membrane: Option<f64>,
    /// Limit on extreme linearised surface normal, including membrane.
    pub groove_bending: Option<f64>,
    pub groove_shear: Option<f64>,
    pub fillet_shear: Option<f64>,
    pub fillet_equivalent: Option<f64>,
    pub fillet_normal: Option<f64>,
}

#[derive(Debug, Serialize)]
pub struct Check {
    pub stress: f64,
    pub allowable: f64,
    pub utilisation: f64,
    pub safety_factor: Option<f64>,
}

#[derive(Debug, Serialize)]
pub struct GoverningCheck {
    pub part: String,
    pub check: &'static str,
    pub utilisation: f64,
    pub safety_factor: Option<f64>,
}

type Checks = BTreeMap<&'static str, Check>;

// Resolve ties in input order, independently of how checks are displayed.
fn checks(part: &str, demands: [(&'static str, f64, Option<f64>); 3], governing: &mut Option<GoverningCheck>) -> Result<Checks> {
    let mut out = Checks::new();
    for (check, stress, limit) in demands {
        let Some(allowable) = limit else { continue };
        if !allowable.is_finite() || allowable <= 0.0 {
            return Err(Error::Invalid(format!("{part} {check} allowable must be finite and positive")));
        }
        let utilisation = finite(stress / allowable)?;
        let safety_factor = (stress > 0.0).then(|| finite(allowable / stress)).transpose()?;
        if governing.as_ref().is_none_or(|g| utilisation > g.utilisation) {
            *governing = Some(GoverningCheck { part: part.into(), check, utilisation, safety_factor });
        }
        out.insert(check, Check { stress, allowable, utilisation, safety_factor });
    }
    Ok(out)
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
    pub magnification_km_eff_s: Option<f64>,
}

#[derive(Debug, Serialize)]
pub struct FilletStation {
    pub s: f64,
    pub mean: Vec3,
    pub resultant_shear: f64,
    pub directional_equivalent: f64,
}

#[derive(Debug, Default, Serialize)]
pub struct FilletPeak {
    pub resultant_shear: f64,
    pub resultant_shear_s: f64,
    pub directional_equivalent: f64,
    pub directional_equivalent_s: f64,
    pub normal_abs: f64,
    pub normal_abs_s: f64,
}

#[derive(Debug, Serialize)]
pub struct GrooveAssessment {
    pub length: f64,
    pub depth: f64,
    pub area: f64,
    pub axes: Axes,
    pub stations: Vec<GrooveStation>,
    pub mean_membrane: Vec3,
    pub mean_bending_normal: f64,
    pub forces: Vec3,
    pub global_force: Vec3,
    pub resultant_force: f64,
    pub bending_moment: f64,
    pub peak: GroovePeak,
    pub checks: Checks,
}

#[derive(Debug, Serialize)]
pub struct FilletAssessment {
    pub name: String,
    pub length: f64,
    pub throat: f64,
    pub area: f64,
    pub axes: Axes,
    pub stations: Vec<FilletStation>,
    pub mean: Vec3,
    pub resultant_shear: f64,
    pub directional_equivalent: f64,
    pub forces: Vec3,
    pub global_force: Vec3,
    pub resultant_force: f64,
    pub peak: FilletPeak,
    pub checks: Checks,
}

#[derive(Debug, Serialize)]
pub struct CompoundAssessment {
    pub groove: GrooveAssessment,
    pub fillets: Vec<FilletAssessment>,
    pub total_area: f64,
    pub groove_area_share: f64,
    pub fillet_area_shares: Vec<f64>,
    pub total_force: Vec3,
    pub resultant_force: f64,
    pub groove_force_share: Option<f64>,
    pub fillet_force_shares: Vec<Option<f64>>,
    pub fillets_total_force_share: Option<f64>,
    pub governing: Option<GoverningCheck>,
}

fn fraction(i: usize, n: usize) -> f64 {
    i as f64 / (n - 1) as f64
}

fn weight(i: usize, n: usize) -> f64 {
    if i == 0 || i + 1 == n {
        1.0
    } else if i.is_multiple_of(2) {
        2.0
    } else {
        4.0
    }
}

struct Row {
    s: f64,
    mean: Vec3,
    bending: f64,
    root: f64,
    face: f64,
}

struct Integral {
    mean: Vec3,
    bending: f64,
    forces: Vec3,
    global_force: Vec3,
    resultant_force: f64,
}

impl Section {
    // Both passes integrate on [0,1]. With v = u/E the bending integral
    // 6/E² ∫ σn (E/2 − u) du becomes 6 ∫ σn (1/2 − v) dv.
    fn integrate(&self, samples: &mut &[[f64; 6]], mut station: impl FnMut(Row) -> Result<()>) -> Result<Integral> {
        let (grid, rest) = samples.split_at_checked(self.along * self.across).ok_or_else(|| Error::Invalid("missing section samples".into()))?;
        *samples = rest;
        let mut mean = [0.0; 3];
        let mut bending = 0.0;
        let span = 3.0 * (self.across - 1) as f64;
        for (i, row) in grid.chunks_exact(self.across).enumerate() {
            let mut sum = [0.0; 3];
            let (mut root, mut face, mut moment) = (0.0, 0.0, 0.0);
            for (j, stress) in row.iter().enumerate() {
                let traction = to_local(&self.axes, apply(&tensor(stress), &self.axes[0]));
                let w = weight(j, self.across);
                sum = add(sum, scale(traction, w));
                moment += w * traction[0] * (0.5 - fraction(j, self.across));
                if j == 0 {
                    root = traction[0];
                }
                face = traction[0];
            }
            let m = sum.map(|v| v / span);
            let b = moment * (6.0 / span);
            let w = weight(i, self.along);
            mean = add(mean, scale(m, w));
            bending += w * b;
            station(Row { s: self.length * fraction(i, self.along), mean: m, bending: b, root, face })?;
        }
        let divisor = 3.0 * (self.along - 1) as f64;
        let mean = mean.map(|v| v / divisor);
        let forces = scale(mean, self.area);
        let global_force = to_global(&self.axes, forces);
        let resultant_force = finite(magnitude(global_force))?;
        Ok(Integral { mean, bending: bending / divisor, forces, global_force, resultant_force })
    }
}

fn update(maximum: &mut f64, position: &mut f64, value: f64, s: f64) {
    if value > *maximum {
        *maximum = value;
        *position = s;
    }
}

fn groove(g: &Section, samples: &mut &[[f64; 6]], limits: CompoundAllowables, governing: &mut Option<GoverningCheck>) -> Result<GrooveAssessment> {
    let mut stations = Vec::with_capacity(g.along);
    let mut peak = GroovePeak::default();
    let integral = g.integrate(samples, |row| {
        let [n, t, l] = row.mean;
        let b = row.bending;
        let s = row.s;
        let surface_normal_abs = finite(n.abs() + b.abs())?;
        let shear = finite(libm::hypot(t, l))?;
        let km = (n.abs() > MIN_MEMBRANE_SHARE * surface_normal_abs).then(|| surface_normal_abs / n.abs());
        let km_eff = km.map(|k| (k / 1.30).max(1.0));
        update(&mut peak.membrane_normal_abs, &mut peak.membrane_normal_abs_s, n.abs(), s);
        update(&mut peak.bending_normal_abs, &mut peak.bending_normal_abs_s, b.abs(), s);
        update(&mut peak.surface_normal_abs, &mut peak.surface_normal_abs_s, surface_normal_abs, s);
        update(&mut peak.shear, &mut peak.shear_s, shear, s);
        if km > peak.magnification_km {
            peak.magnification_km = km;
            peak.magnification_km_s = Some(s);
        }
        if km_eff > peak.magnification_km_eff {
            peak.magnification_km_eff = km_eff;
            peak.magnification_km_eff_s = Some(s);
        }
        stations.push(GrooveStation {
            s,
            membrane: row.mean,
            bending_normal: b,
            root_normal: n + b,
            face_normal: n - b,
            root_peak: finite(row.root - (n + b))?,
            face_peak: finite(row.face - (n - b))?,
            surface_normal_abs,
            shear,
            km,
            km_eff,
        });
        Ok(())
    })?;
    let checks = checks(
        "groove",
        [
            ("membrane", peak.membrane_normal_abs, limits.groove_membrane),
            ("bending", peak.surface_normal_abs, limits.groove_bending),
            ("shear", peak.shear, limits.groove_shear),
        ],
        governing,
    )?;
    Ok(GrooveAssessment {
        length: g.length,
        depth: g.width,
        area: g.area,
        axes: g.axes,
        stations,
        mean_membrane: integral.mean,
        mean_bending_normal: integral.bending,
        forces: integral.forces,
        global_force: integral.global_force,
        resultant_force: integral.resultant_force,
        bending_moment: finite(integral.bending * g.width * g.area / 6.0)?,
        peak,
        checks,
    })
}

fn equivalent([n, t, l]: Vec3) -> Result<f64> {
    finite(libm::hypot(n, 3.0_f64.sqrt() * libm::hypot(t, l)))
}

fn fillet(f: &Fillet, samples: &mut &[[f64; 6]], limits: CompoundAllowables, governing: &mut Option<GoverningCheck>) -> Result<FilletAssessment> {
    let mut stations = Vec::with_capacity(f.section.along);
    let mut peak = FilletPeak::default();
    let integral = f.section.integrate(samples, |row| {
        let s = row.s;
        let resultant_shear = finite(magnitude(row.mean))?;
        let directional_equivalent = equivalent(row.mean)?;
        update(&mut peak.resultant_shear, &mut peak.resultant_shear_s, resultant_shear, s);
        update(&mut peak.directional_equivalent, &mut peak.directional_equivalent_s, directional_equivalent, s);
        update(&mut peak.normal_abs, &mut peak.normal_abs_s, row.mean[0].abs(), s);
        stations.push(FilletStation { s, mean: row.mean, resultant_shear, directional_equivalent });
        Ok(())
    })?;
    let checks = checks(
        &f.name,
        [
            ("shear", peak.resultant_shear, limits.fillet_shear),
            ("equivalent", peak.directional_equivalent, limits.fillet_equivalent),
            ("normal", peak.normal_abs, limits.fillet_normal),
        ],
        governing,
    )?;
    Ok(FilletAssessment {
        name: f.name.clone(),
        length: f.section.length,
        throat: f.section.width,
        area: f.section.area,
        axes: f.section.axes,
        stations,
        mean: integral.mean,
        resultant_shear: finite(magnitude(integral.mean))?,
        directional_equivalent: equivalent(integral.mean)?,
        forces: integral.forces,
        global_force: integral.global_force,
        resultant_force: integral.resultant_force,
        peak,
        checks,
    })
}

/// Validate the parts before allocating the sampling grid. Reserve the name
/// "groove" so every governing check identifies exactly one part.
pub fn validate_parts(groove: &Section, fillets: &[Fillet]) -> Result<()> {
    if !(MIN_POINTS_DEPTH..=MAX_POINTS_DEPTH).contains(&groove.across) {
        return Err(Error::Invalid("groove depth needs at least five sample points".into()));
    }
    if !(1..=MAX_FILLETS).contains(&fillets.len()) {
        return Err(Error::Invalid(format!("supply one to {MAX_FILLETS} fillets")));
    }
    let mut names = Vec::with_capacity(fillets.len());
    for fillet in fillets {
        let name = fillet.name.trim();
        if name.is_empty() || name.eq_ignore_ascii_case("groove") || names.contains(&name) {
            return Err(Error::Invalid("fillet names must be nonempty, unique and distinct from groove".into()));
        }
        names.push(name);
    }
    Ok(())
}

/// Supply global stress tensors in FieldCraft order (xx, yy, zz, xy, xz, yz)
/// at [Section::points] for the groove, then each fillet in input order.
pub fn evaluate_compound(g: &Section, fillets: &[Fillet], mut samples: &[[f64; 6]], limits: CompoundAllowables) -> Result<CompoundAssessment> {
    validate_parts(g, fillets)?;
    let mut governing = None;
    let groove = groove(g, &mut samples, limits, &mut governing)?;
    let fillets = fillets.iter().map(|f| fillet(f, &mut samples, limits, &mut governing)).collect::<Result<Vec<_>>>()?;
    if !samples.is_empty() {
        return Err(Error::Invalid("extra section samples".into()));
    }
    let total_area = finite(fillets.iter().fold(groove.area, |area, f| area + f.area))?;
    let total_force = fillets.iter().fold(groove.global_force, |sum, f| add(sum, f.global_force));
    let resultant_force = finite(magnitude(total_force))?;
    // In pure bending even the individual section forces can vanish. Scale
    // the cutoff by peak station tractions before cancellation across a cut.
    let groove_traction = groove.stations.iter().map(|s| libm::hypot(s.surface_normal_abs, s.shear)).fold(0.0_f64, f64::max);
    let force_scale = groove.area * groove_traction + fillets.iter().map(|f| f.area * f.peak.resultant_shear).sum::<f64>();
    let direction = (resultant_force > MIN_FORCE_SHARE * force_scale).then(|| total_force.map(|v| v / resultant_force));
    let share = |force| direction.map(|u| finite(dot(force, u) / resultant_force)).transpose();
    let fillet_force_shares = fillets.iter().map(|f| share(f.global_force)).collect::<Result<Vec<_>>>()?;
    Ok(CompoundAssessment {
        total_area,
        groove_area_share: groove.area / total_area,
        fillet_area_shares: fillets.iter().map(|f| f.area / total_area).collect(),
        total_force,
        resultant_force,
        groove_force_share: share(groove.global_force)?,
        fillets_total_force_share: fillet_force_shares.iter().copied().sum(),
        fillet_force_shares,
        groove,
        fillets,
        governing,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rotation::{exp_so3, rotate};

    fn near(a: f64, b: f64) {
        assert!((a - b).abs() < 1e-12 * b.abs().max(1.0), "{a} vs {b}");
    }

    fn joint(dx: f64) -> (Section, Fillet) {
        let groove = Section::new([0., 2., 0.], [0.; 3], [0., 2., 2.], 3, 5).unwrap();
        let section = Section::new([0.; 3], [0., 2., 0.], [dx, 0., -1.], 3, 3).unwrap();
        (groove, Fillet { name: "back".into(), section })
    }

    fn tension(x: f64) -> [f64; 6] {
        [x, 0., 0., 0., 0., 0.]
    }

    #[test]
    fn coplanar_uniform_tension_and_signed_shares() {
        let (g, f) = joint(0.);
        let mut samples = [tension(12.); 24];
        let solve = |stress: &[[f64; 6]]| evaluate_compound(&g, std::slice::from_ref(&f), stress, CompoundAllowables::default()).unwrap();
        let out = solve(&samples);
        assert_eq!(out.total_area, 6.);
        assert_eq!(out.total_force, [72., 0., 0.]);
        assert_eq!(out.groove_force_share, Some(out.groove_area_share));
        assert_eq!(out.fillet_force_shares, [Some(out.fillet_area_shares[0])]);
        assert_eq!(out.groove_force_share.unwrap() + out.fillet_force_shares[0].unwrap(), 1.);
        assert!(out.governing.is_none());
        samples[15..].fill(tension(-12.));
        let out = solve(&samples);
        assert_eq!(out.groove_force_share, Some(2.));
        assert_eq!(out.fillet_force_shares, [Some(-1.)]);
        assert_eq!(out.fillets_total_force_share, Some(-1.));
        samples[15..].fill(tension(-24.));
        let cancelled = solve(&samples);
        assert_eq!(cancelled.groove_force_share, None);
        assert_eq!(cancelled.fillet_force_shares, [None]);
    }

    #[test]
    fn opposing_couple_with_roundoff_has_no_force_shares() {
        let (g, f) = joint(0.);
        let mut samples = [tension(2540. / g.area); 24];
        samples[15..].fill(tension((-2540.0_f64).next_up() / f.section.area));
        let out = evaluate_compound(&g, &[f], &samples, CompoundAllowables::default()).unwrap();
        near(out.groove.global_force[0], 2540.);
        near(out.fillets[0].global_force[0], -2540.);
        assert!(out.resultant_force > 0. && out.resultant_force < 2540. * f64::EPSILON);
        assert_eq!(out.groove_force_share, None);
        assert_eq!(out.fillet_force_shares, [None]);
        assert_eq!(out.fillets_total_force_share, None);
    }

    #[test]
    fn cutoff_and_signed_total_include_both_fillets() {
        let (g, back) = joint(0.);
        let front = Section::new([0., 2., 2.], [0., 0., 2.], [0., 2., 3.], 3, 3).unwrap();
        let fillets = [back, Fillet { name: "front".into(), section: front }];
        // Forces of +101, -40 and -59 N leave exactly 1% of the 200 N scale.
        let mut samples = [tension(101. / g.area); 33];
        samples[15..24].fill(tension(-40. / fillets[0].section.area));
        samples[24..].fill(tension(-59. / front.area));
        let out = evaluate_compound(&g, &fillets, &samples, CompoundAllowables::default()).unwrap();
        assert_eq!(out.resultant_force, 2.);
        assert_eq!(out.groove_force_share, None);
        assert_eq!(out.fillet_force_shares, [None, None]);
        assert_eq!(out.fillets_total_force_share, None);

        samples[24..].fill(tension(-57. / front.area));
        let out = evaluate_compound(&g, &fillets, &samples, CompoundAllowables::default()).unwrap();
        assert_eq!(out.groove_force_share, Some(101. / 4.));
        assert_eq!(out.fillet_force_shares, [Some(-40. / 4.), Some(-57. / 4.)]);
        assert_eq!(out.fillets_total_force_share, Some(-97. / 4.));
    }

    #[test]
    fn inclined_throat_projects_back_to_axial_tension() {
        let (g, f) = joint(1.);
        let out = evaluate_compound(&g, &[f], &[tension(12.); 24], CompoundAllowables::default()).unwrap();
        let throat = &out.fillets[0];
        near(throat.mean[0], 6.);
        near(throat.mean[1], 6.);
        near(throat.directional_equivalent, 12.);
        near(throat.resultant_shear, 6. * std::f64::consts::SQRT_2);
        near(throat.global_force[0], 24.);
        near(out.total_force[0], 72.);
        near(out.total_force[1], 0.);
        near(out.total_force[2], 0.);
        near(out.groove_force_share.unwrap(), 2. / 3.);
        near(out.groove_force_share.unwrap() + out.fillet_force_shares[0].unwrap(), 1.);
    }

    #[test]
    fn oblique_pick_and_rigid_rotation_of_a_multiaxial_field() {
        let (g, f) = joint(1.);
        let q = exp_so3([0.4, 0.8, -0.3]);
        let rotated = |section: Section| {
            let start = section.origin;
            let end = add(start, scale(section.axes[2], section.length));
            let far = add(start, add(scale(section.axes[1], section.width), scale(section.axes[2], 0.0005)));
            Section::new(apply(&q, &start), apply(&q, &end), apply(&q, &far), section.along, section.across).unwrap()
        };
        let stress = [12., 3., 4., -2., 5., 1.];
        let limits = CompoundAllowables::default();
        let turned = Fillet { name: f.name.clone(), section: rotated(f.section) };
        let a = evaluate_compound(&g, &[f], &[stress; 24], limits).unwrap();
        let b = evaluate_compound(&rotated(g), &[turned], &[rotate(&q, &stress); 24], limits).unwrap();
        near(a.total_area, b.total_area);
        near(b.groove.depth, 2.);
        near(b.fillets[0].throat, std::f64::consts::SQRT_2);
        near(b.groove.peak.shear, 29.0_f64.sqrt());
        for (actual, expected) in b.total_force.into_iter().zip(apply(&q, &a.total_force)) {
            near(actual, expected);
        }
        near(a.fillets[0].directional_equivalent, b.fillets[0].directional_equivalent);
        near(a.groove_force_share.unwrap(), b.groove_force_share.unwrap());
        near(a.groove_force_share.unwrap(), dot(a.groove.global_force, a.total_force) / dot(a.total_force, a.total_force));
    }

    #[test]
    fn governing_peaks_survive_reversal_and_ties_follow_input_order() {
        let (g, f) = joint(0.);
        let fillets = [f.clone(), Fillet { name: "another".into(), section: f.section }];
        let mut samples = Vec::new();
        for section in [&g, &f.section, &f.section] {
            samples.extend(section.points().map(|[_, y, _]| tension(12. * (y - 1.))));
        }
        let mut limits = CompoundAllowables { groove_membrane: Some(12.), groove_bending: Some(12.), fillet_normal: Some(12.), ..Default::default() };
        let out = evaluate_compound(&g, &fillets, &samples, limits).unwrap();
        let worst = out.governing.unwrap();
        assert_eq!((worst.part.as_str(), worst.check, worst.utilisation), ("groove", "membrane", 1.));
        assert_eq!(out.groove.mean_membrane, [0.; 3]);
        assert_eq!(out.fillets[0].mean, [0.; 3]);
        assert_eq!(out.groove_force_share, None);
        assert_eq!(out.fillet_force_shares, [None, None]);
        assert_eq!(out.fillets_total_force_share, None);
        limits.fillet_equivalent = Some(6.);
        let worst = evaluate_compound(&g, &fillets, &samples, limits).unwrap().governing.unwrap();
        assert_eq!((worst.part.as_str(), worst.check, worst.utilisation, worst.safety_factor), ("back", "equivalent", 2., Some(0.5)));
        let zero = evaluate_compound(&g, &fillets, &[[0.; 6]; 33], limits).unwrap();
        assert_eq!(zero.governing.unwrap().safety_factor, None);
        assert_eq!(zero.groove.peak.magnification_km, None);
    }

    #[test]
    fn first_moment_peaks_and_vanishing_membrane_boundary() {
        let (g, f) = joint(0.);
        for (membrane, bending, km) in [(0., 300., None), (3., 297., None), (-3., 294., Some(99.))] {
            let mut samples: Vec<_> = g.points().map(|[_, _, z]| tension(membrane + bending * (1. - z))).collect();
            samples.extend([tension(0.); 9]);
            let out = evaluate_compound(&g, std::slice::from_ref(&f), &samples, CompoundAllowables::default()).unwrap();
            assert_eq!(out.groove.peak.magnification_km, km);
            assert_eq!(out.groove.peak.magnification_km_eff, km.map(|k| k / 1.30));
            // Only the groove is loaded, so both cutoffs coincide at 1%.
            assert_eq!(out.groove_force_share, km.map(|_| 1.));
            assert_eq!(out.fillet_force_shares, [km.map(|_| 0.)]);
            assert_eq!(out.fillets_total_force_share, km.map(|_| 0.));
            near(out.groove.bending_moment, bending * 8. / 6.);
            for row in out.groove.stations {
                assert_eq!(row.km, km);
                near(row.root_normal, membrane + bending);
                near(row.face_normal, membrane - bending);
                near(row.root_peak, 0.);
                near(row.face_peak, 0.);
            }
        }
        let mut samples: Vec<_> = g.points().map(|[_, y, z]| tension((2. - y) * z * z)).collect();
        samples.extend([tension(0.); 9]);
        let limits = CompoundAllowables { groove_bending: Some(10.), ..Default::default() };
        let out = evaluate_compound(&g, &[f], &samples, limits).unwrap();
        near(out.groove.mean_bending_normal, -2.);
        near(out.groove.stations[2].face_peak, 4. / 3.);
        near(out.groove.peak.surface_normal_abs_s, 2.);
        near(out.governing.unwrap().utilisation, 2. / 3.);
    }

    #[test]
    fn rejects_invalid_geometry_counts_parts_stresses_and_limits() {
        let (g, f) = joint(0.);
        let grid = |far, a, b| Section::new([0.; 3], [0., 1., 0.], far, a, b);
        for far in [[0.; 3], [0., 0.1, 1.], [f64::NAN, 0., 0.], [0., 0., f64::INFINITY]] {
            assert!(grid(far, 3, 5).is_err());
        }
        for (a, b) in [(0, 5), (4, 5), (3, 6), (203, 5), (3, usize::MAX)] {
            assert!(grid([0., 0., 1.], a, b).is_err());
        }
        assert!(validate_parts(&g, &[]).is_err());
        assert!(validate_parts(&g, &vec![f.clone(); MAX_FILLETS + 1]).is_err());
        assert!(validate_parts(&g, &[f.clone(), f.clone()]).is_err());
        assert!(validate_parts(&g, &[Fillet { name: " ".into(), section: f.section }]).is_err());
        assert!(validate_parts(&g, &[Fillet { name: " Groove ".into(), section: f.section }]).is_err());
        assert!(validate_parts(&f.section, std::slice::from_ref(&f)).is_err());
        let fillets = [f];
        for bad in [-1., 0., f64::NAN, f64::INFINITY] {
            let limits = CompoundAllowables { fillet_shear: Some(bad), ..Default::default() };
            assert!(evaluate_compound(&g, &fillets, &[tension(1.); 24], limits).is_err());
        }
        for samples in [vec![tension(1.); 23], vec![tension(1.); 25], vec![tension(f64::MAX); 24], vec![tension(f64::NAN); 24]] {
            assert!(evaluate_compound(&g, &fillets, &samples, CompoundAllowables::default()).is_err());
        }
    }
}
