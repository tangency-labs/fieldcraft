//! Planar weld groups under eccentric loading. Each root line carries its projected
//! effective throat as a line density. The *actual* rectangular throats supply the forces
//! and moments, including the moment of varying stress through the throat. Redistributing
//! those loads elastically over the root lines gives a second, independent stress estimate.
//!
//! - R. G. Budynas and J. K. Nisbett, *Shigley's Mechanical Engineering Design*, 11th ed.,
//!   McGraw-Hill Education, 2020, ch. 9 §§9-4 and 9-5, Eqs. (9-4)–(9-6), Table 9-1 (p. 494)
//!   and Table 9-2 (pp. 498–499). Their fillet factor 0.707 h in J = 0.707 h J_u and
//!   I = 0.707 h I_u becomes the measured throat of each segment here.
//! - R. G. Budynas and A. M. Sadegh, *Roark's Formulas for Stress and Strain*, 9th ed.,
//!   McGraw-Hill Education, 2020, §19.2, pp. 726–727, Eqs. (19.2-3)–(19.2-5) and
//!   (19.2-6)–(19.2-8). Add direct F/A, tangential Tr/J and normal Mc/I as vectors.
//! - EN 1993-1-8:2005, *Eurocode 3: Design of steel structures — Part 1-8: Design of
//!   joints*, §§4.5.3.2–4.5.3.3. Check the directional equivalent stress, absolute normal
//!   stress and resultant force per throat area at the worst sampled stations. Strengths
//!   are supplied by the caller. No material factors or resistance tables are assumed.
//! - [NIST DLMF §3.5(ii)](https://dlmf.nist.gov/3.5.ii), composite Simpson quadrature,
//!   applied successively along the root and across its throat.

use crate::frame::{Vec3, add, cross, dot, norm, scale, sub, to_local, unit};
use crate::rotation::{apply, tensor};
use crate::{Error, Result};
use serde::{Deserialize, Serialize};

// Odd grids include both ends and the centre. The work limit is 32 × 201 × 101 samples.
pub const MIN_POINTS_ALONG: usize = 3;
pub const MAX_POINTS_ALONG: usize = 201;
pub const DEFAULT_POINTS_ALONG: usize = 11;
pub const MIN_POINTS_THROAT: usize = 3;
pub const MAX_POINTS_THROAT: usize = 101;
pub const DEFAULT_POINTS_THROAT: usize = 7;
pub const MAX_SEGMENTS: usize = 32;
/// Input geometry contract: at most one part in a thousand along the root or out of plane.
pub const MAX_ORTHOGONALITY_COS: f64 = 1e-3; // unit-factors: cosine tolerance
pub const MAX_COPLANAR_REL: f64 = 1e-3; // unit-factors: fraction of root span
const NORMAL_SIGN_TOL: f64 = 1e-12; // unit-factors: direction cosine tolerance for the normal sign
// Just above floating-point and linear-solver roundoff (~1e-12), so physical
// throat-offset bending is not silently dropped on slender collinear welds.
const UNSUPPORTED_MOMENT_REL: f64 = 1e-6; // unit-factors: dimensionless moment-scale tolerance

#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Segment {
    pub name: String,
    pub root_start: Vec3,
    pub root_end: Vec3,
    /// A point across the throat from root_start. The longitudinal offset is projected out.
    pub throat_end: Vec3,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Allowables {
    pub shear: Option<f64>,
    pub equivalent: Option<f64>,
    pub normal: Option<f64>,
}

#[derive(Clone, Debug, Serialize)]
pub struct Throat {
    pub name: String,
    pub root_start: Vec3,
    pub root_end: Vec3,
    /// Actual corner after projection onto the plane perpendicular to the root.
    pub throat_end: Vec3,
    pub l_axis: Vec3,
    pub t_perp: Vec3,
    pub n_perp: Vec3,
    pub length: f64,
    pub throat: f64,
    pub area: f64,
}

fn finite(values: &[f64]) -> Result<()> {
    if values.iter().all(|x| x.is_finite()) { Ok(()) } else { Err(Error::Invalid("non-finite weld group geometry, stress or resultant".into())) }
}

impl Throat {
    fn new(s: &Segment) -> Result<Self> {
        let invalid = |why: &str| Error::Invalid(format!("weld segment `{}`: {why}", s.name));
        let l = sub(s.root_end, s.root_start);
        let t = sub(s.throat_end, s.root_start);
        let l_axis = unit(l).ok_or_else(|| invalid("root points must be finite and distinct"))?;
        let raw = unit(t).ok_or_else(|| invalid("throat_end must be finite and distinct from root_start"))?;
        if dot(l_axis, raw).abs() > MAX_ORTHOGONALITY_COS {
            return Err(invalid("throat_end must be perpendicular to the root line (absolute cosine at most 0.001)"));
        }
        let n_perp = unit(cross(l_axis, raw)).ok_or_else(|| invalid("degenerate throat plane"))?;
        let t_perp = cross(n_perp, l_axis);
        let length = norm(l);
        let throat = dot(t, t_perp);
        let area = length * throat;
        if !(area > 0.0 && area.is_finite()) {
            return Err(invalid("throat area must be finite and positive"));
        }
        let throat_end = add(s.root_start, scale(t_perp, throat));
        finite(&throat_end)?;
        Ok(Self { name: s.name.clone(), root_start: s.root_start, root_end: s.root_end, throat_end, l_axis, t_perp, n_perp, length, throat, area })
    }

    fn root(&self, i: usize, count: usize) -> Vec3 {
        if i + 1 == count { self.root_end } else { add(self.root_start, scale(sub(self.root_end, self.root_start), i as f64 / (count - 1) as f64)) }
    }
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct Section {
    pub u_axis: Vec3,
    pub v_axis: Vec3,
    pub plane_normal: Vec3,
    pub total_area: f64,
    pub centroid: Vec3,
    pub i_uu: f64,
    pub i_vv: f64,
    pub i_uv: f64,
    pub j_polar: f64,
    pub i_max: f64,
    pub i_min: f64,
    pub span: f64,
}

impl Section {
    fn new(lines: &[Throat], normal: Option<Vec3>) -> Result<Self> {
        let first = lines.first().ok_or_else(|| Error::Invalid("a weld group needs at least one segment".into()))?;
        let origin = first.root_start;
        let ends = || lines.iter().flat_map(|s| [s.root_start, s.root_end]);
        let mut span = first.length;
        let mut farthest = [0.0; 3];
        for p in ends() {
            for q in ends() {
                span = span.max(norm(sub(p, q)));
            }
            let candidate = cross(first.l_axis, sub(p, origin));
            if norm(candidate) > norm(farthest) {
                farthest = candidate;
            }
        }
        finite(&[span])?;
        let tolerance = MAX_COPLANAR_REL * span;
        let plane_normal = if let Some(n) = normal {
            unit(n).ok_or_else(|| Error::Invalid("plane_normal must be finite and nonzero".into()))?
        } else if norm(farthest) <= tolerance {
            first.n_perp
        } else {
            let n = unit(farthest).ok_or_else(|| Error::Invalid("cannot determine the weld plane".into()))?;
            // Prefer the first throat normal. For a perpendicular throat, point towards
            // its end, breaking any remaining tie by positive global z, then y, then x.
            let [x, y, z] = n;
            let orientation = [dot(n, first.n_perp), dot(n, first.t_perp), z, y, x].into_iter().find(|v| v.abs() > NORMAL_SIGN_TOL);
            if orientation.is_some_and(|v| v < 0.0) { scale(n, -1.0) } else { n }
        };
        if ends().any(|p| dot(plane_normal, sub(p, origin)).abs() > tolerance) {
            return Err(Error::Invalid("weld roots must be coplanar within 0.001 of the group span".into()));
        }
        let v_axis = unit(cross(plane_normal, first.l_axis)).ok_or_else(|| Error::Invalid("first root is normal to the weld plane".into()))?;
        let u_axis = cross(v_axis, plane_normal);
        let uv = |p| (dot(u_axis, p), dot(v_axis, p));
        let midpoint = |s: &Throat| add(sub(s.root_start, origin), scale(sub(s.root_end, s.root_start), 0.5));
        let total_area: f64 = lines.iter().map(|s| s.area).sum();
        let (gu, gv) = uv(lines.iter().fold([0.0; 3], |sum, s| add(sum, scale(midpoint(s), s.area / total_area))));
        let centroid = add(origin, add(scale(u_axis, gu), scale(v_axis, gv)));
        finite(&centroid)?;

        // Along a straight root the mean squared distance from its midpoint is L²/12.
        let (mut i_uu, mut i_vv, mut i_uv) = (0.0, 0.0, 0.0);
        for s in lines {
            let (du, dv) = uv(sub(s.root_end, s.root_start));
            let (uc, vc) = uv(midpoint(s));
            let (u, v) = (uc - gu, vc - gv);
            i_uu += s.area * (dv * dv / 12.0 + v * v);
            i_vv += s.area * (du * du / 12.0 + u * u);
            i_uv += s.area * (du * dv / 12.0 + u * v);
        }
        let j_polar = i_uu + i_vv;
        finite(&[total_area, i_uv, j_polar])?;
        let i_max = 0.5 * j_polar + libm::hypot(0.5 * (i_uu - i_vv), i_uv);
        // det / i_max avoids subtracting almost equal numbers for a slender group.
        let i_min = if i_max > 0.0 { ((i_uu / i_max) * i_vv - (i_uv / i_max) * i_uv).max(0.0) } else { 0.0 };
        finite(&[i_max, i_min])?;
        Ok(Self { u_axis, v_axis, plane_normal, total_area, centroid, i_uu, i_vv, i_uv, j_polar, i_max, i_min, span })
    }
}

/// Validated geometry and integration settings, independent of any particular stress field.
pub struct Group {
    lines: Vec<Throat>,
    section: Section,
    points_along: usize,
    points_throat: usize,
    allowables: Allowables,
}

impl Group {
    pub fn new(segments: &[Segment], normal: Option<Vec3>, points_along: usize, points_throat: usize, allowables: Allowables) -> Result<Self> {
        if !(1..=MAX_SEGMENTS).contains(&segments.len()) {
            return Err(Error::Invalid(format!("use 1 to {MAX_SEGMENTS} weld segments")));
        }
        for (key, count, min, max) in [
            ("points_along", points_along, MIN_POINTS_ALONG, MAX_POINTS_ALONG),
            ("points_throat", points_throat, MIN_POINTS_THROAT, MAX_POINTS_THROAT),
        ] {
            if !(min..=max).contains(&count) || count.is_multiple_of(2) {
                return Err(Error::Invalid(format!("{key} must be odd and in {min}..={max}")));
            }
        }
        for (key, limit) in [("shear", allowables.shear), ("equivalent", allowables.equivalent), ("normal", allowables.normal)] {
            if limit.is_some_and(|x| !x.is_finite() || x <= 0.0) {
                return Err(Error::Invalid(format!("allowable_{key} must be finite and positive")));
            }
        }
        let mut names = std::collections::BTreeSet::new();
        let mut lines = Vec::with_capacity(segments.len());
        for s in segments {
            if s.name.len() > fieldcraft_model::MAX_NAME_LEN || s.name.trim().is_empty() || !names.insert(s.name.trim().to_lowercase()) {
                return Err(Error::Invalid(format!(
                    "use distinct, nonempty segment names up to {} bytes (case insensitive)",
                    fieldcraft_model::MAX_NAME_LEN
                )));
            }
            lines.push(Throat::new(s)?);
        }
        let section = Section::new(&lines, normal)?;
        Ok(Self { lines, section, points_along, points_throat, allowables })
    }

    pub fn section(&self) -> Section {
        self.section
    }
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct Stress {
    pub sigma_perp: f64,
    pub tau_perp: f64,
    pub tau_parallel: f64,
    pub resultant_shear: f64,
    pub directional_equivalent: f64,
}

impl Stress {
    fn new([sigma_perp, tau_perp, tau_parallel]: Vec3) -> Result<Self> {
        let shear = libm::hypot(tau_perp, tau_parallel);
        let resultant_shear = libm::hypot(sigma_perp, shear);
        let directional_equivalent = libm::hypot(sigma_perp, 3.0_f64.sqrt() * shear);
        finite(&[resultant_shear, directional_equivalent])?;
        Ok(Self { sigma_perp, tau_perp, tau_parallel, resultant_shear, directional_equivalent })
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct Peak {
    pub segment: String,
    pub position: Vec3,
    pub value: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct Peaks {
    pub resultant_shear: Peak,
    pub directional_equivalent: Peak,
    pub normal_abs: Peak,
}

impl Peaks {
    fn new(name: &str, position: Vec3) -> Self {
        let peak = Peak { segment: name.into(), position, value: 0.0 };
        Self { resultant_shear: peak.clone(), directional_equivalent: peak.clone(), normal_abs: peak }
    }

    fn observe(&mut self, name: &str, position: Vec3, stress: Stress) {
        for (peak, value) in [
            (&mut self.resultant_shear, stress.resultant_shear),
            (&mut self.directional_equivalent, stress.directional_equivalent),
            (&mut self.normal_abs, stress.sigma_perp.abs()),
        ] {
            if value > peak.value {
                name.clone_into(&mut peak.segment);
                peak.position = position;
                peak.value = value;
            }
        }
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct SegmentResult {
    #[serde(flatten)]
    pub geometry: Throat,
    /// Components in the order n_perp, t_perp, l_axis.
    pub local_force: Vec3,
    pub global_force: Vec3,
    pub moment_centroid_global: Vec3,
    /// Stress measures of the signed mean traction, distinct from the station peaks.
    pub mean: Stress,
    pub peak: Peaks,
    pub elastic: Vec<ElasticStress>,
}

#[derive(Clone, Debug, Serialize)]
pub struct ElasticStress {
    pub segment: String,
    pub end: &'static str,
    pub position: Vec3,
    /// Direct stress in u, v, n order.
    pub primary_shear: Vec3,
    /// Secondary shear in u, v order.
    pub torsional_shear: [f64; 2],
    pub bending_stress: f64,
    pub resultant_shear: f64,
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct Check {
    pub allowable: f64,
    pub utilisation: f64,
    /// None for zero demand.
    pub safety_factor: Option<f64>,
}

#[derive(Debug, Serialize)]
pub struct Assessment {
    #[serde(flatten)]
    pub section: Section,
    pub points_along: usize,
    pub points_throat: usize,
    pub segments: Vec<SegmentResult>,
    pub total_force_global: Vec3,
    pub total_moment_centroid_global: Vec3,
    pub direct_shear_u: f64,
    pub direct_shear_v: f64,
    pub normal_force: f64,
    pub bending_moment_u: f64,
    pub bending_moment_v: f64,
    pub torque: f64,
    pub peak: Peaks,
    /// False if the line idealisation cannot carry a component of bending.
    pub elastic_bending_defined: bool,
    pub elastic_peak: ElasticStress,
    pub checks: std::collections::BTreeMap<&'static str, Check>,
    /// The FE check with the largest utilisation. Elastic shear is a separate comparison.
    pub governing: Option<&'static str>,
}

// Composite Simpson rule on [0,1]. Its tensor product is exact through degree three
// in each variable, including moments of linearly varying tractions.
fn weight(i: usize, count: usize) -> f64 {
    let w = if i == 0 || i + 1 == count {
        1.0
    } else if i.is_multiple_of(2) {
        2.0
    } else {
        4.0
    };
    w / (3.0 * (count - 1) as f64)
}

impl Group {
    /// Interpolate one segment at a time, in order along the root then across the throat.
    /// The sampler returns global stresses (xx, yy, zz, xy, xz, yz) at the given positions.
    pub fn assess<E: From<Error>>(
        &self,
        mut sample: impl FnMut(&str, &[Vec3]) -> std::result::Result<Vec<[f64; 6]>, E>,
    ) -> std::result::Result<Assessment, E> {
        let first = self.lines.first().ok_or_else(|| Error::Invalid("empty weld group".into()))?;
        let mut peak = Peaks::new(&first.name, first.root_start);
        let mut segments = Vec::with_capacity(self.lines.len());
        for s in &self.lines {
            let mut points = Vec::with_capacity(self.points_along * self.points_throat);
            for i in 0..self.points_along {
                let root = s.root(i, self.points_along);
                for j in 0..self.points_throat {
                    let p = add(root, scale(s.t_perp, s.throat * (j as f64 / (self.points_throat - 1) as f64)));
                    finite(&p)?;
                    points.push(p);
                }
            }
            let stresses = sample(&s.name, &points)?;
            if points.len() != stresses.len() {
                return Err(Error::Invalid(format!("weld segment `{}` requires one stress tensor per station", s.name)).into());
            }
            segments.push(self.integrate(s, &points, &stresses, &mut peak)?);
        }
        Ok(self.combine(segments, peak)?)
    }

    fn integrate(&self, s: &Throat, points: &[Vec3], stresses: &[[f64; 6]], group_peak: &mut Peaks) -> Result<SegmentResult> {
        let axes = [s.n_perp, s.t_perp, s.l_axis];
        let mut global_force = [0.0; 3];
        let mut moment_centroid_global = [0.0; 3];
        let mut peak = Peaks::new(&s.name, s.root_start);
        for (k, (&p, sigma)) in points.iter().zip(stresses).enumerate() {
            finite(sigma)?;
            let traction = apply(&tensor(sigma), &s.n_perp);
            let stress = Stress::new(to_local(&axes, traction))?;
            peak.observe(&s.name, p, stress);
            group_peak.observe(&s.name, p, stress);
            let da = s.area * weight(k / self.points_throat, self.points_along) * weight(k % self.points_throat, self.points_throat);
            let df = scale(traction, da);
            global_force = add(global_force, df);
            moment_centroid_global = add(moment_centroid_global, cross(sub(p, self.section.centroid), df));
        }
        let local_force = to_local(&axes, global_force);
        finite(&global_force)?;
        finite(&moment_centroid_global)?;
        let mean = Stress::new(local_force.map(|f| f / s.area))?;
        Ok(SegmentResult { geometry: s.clone(), local_force, global_force, moment_centroid_global, mean, peak, elastic: Vec::new() })
    }

    fn combine(&self, mut segments: Vec<SegmentResult>, peak: Peaks) -> Result<Assessment> {
        let section = self.section;
        let axes = [section.u_axis, section.v_axis, section.plane_normal];
        let total_force_global = segments.iter().fold([0.0; 3], |f, s| add(f, s.global_force));
        let total_moment_centroid_global = segments.iter().fold([0.0; 3], |m, s| add(m, s.moment_centroid_global));
        let force = to_local(&axes, total_force_global);
        let moment = to_local(&axes, total_moment_centroid_global);
        finite(&force)?;
        finite(&moment)?;
        let [direct_shear_u, direct_shear_v, normal_force] = force;
        let [bending_moment_u, bending_moment_v, torque] = moment;
        let (elastic_peak, elastic_bending_defined) = self.elastic(&mut segments, force, moment)?;
        let (checks, governing) = self.allowables.check(&peak, elastic_peak.resultant_shear, elastic_bending_defined)?;
        Ok(Assessment {
            section,
            points_along: self.points_along,
            points_throat: self.points_throat,
            segments,
            total_force_global,
            total_moment_centroid_global,
            direct_shear_u,
            direct_shear_v,
            normal_force,
            bending_moment_u,
            bending_moment_v,
            torque,
            peak,
            elastic_bending_defined,
            elastic_peak,
            checks,
            governing,
        })
    }

    fn elastic(&self, segments: &mut [SegmentResult], force: Vec3, moment: Vec3) -> Result<(ElasticStress, bool)> {
        let section = self.section;
        let [_, _, torque] = moment;
        let primary_shear = force.map(|f| f / section.total_area);
        let (alpha, beta, elastic_bending_defined) = section.bending(force, moment)?;
        let twist = if section.j_polar > section.inertia_tolerance() {
            torque / section.j_polar
        } else if torque == 0.0 {
            0.0
        } else {
            return Err(Error::Singular("a weld group with zero polar moment cannot carry torque".into()));
        };
        let mut worst: Option<ElasticStress> = None;
        for s in segments {
            s.elastic.reserve(self.points_along);
            for i in 0..self.points_along {
                let position = s.geometry.root(i, self.points_along);
                let arm = sub(position, section.centroid);
                let (u, v) = (dot(arm, section.u_axis), dot(arm, section.v_axis));
                let torsional_shear = [-twist * v, twist * u];
                let bending_stress = alpha * v + beta * u;
                let resultant_shear = norm(add(primary_shear, [torsional_shear[0], torsional_shear[1], bending_stress]));
                finite(&[resultant_shear])?;
                let end = if i == 0 {
                    "start"
                } else if i + 1 == self.points_along {
                    "end"
                } else {
                    "interior"
                };
                let station = ElasticStress {
                    segment: s.geometry.name.clone(),
                    end,
                    position,
                    primary_shear,
                    torsional_shear,
                    bending_stress,
                    resultant_shear,
                };
                // The norm of an affine vector is convex along a straight root. Restrict
                // the maximum to the ends even if rounding perturbs a constant field.
                if (i == 0 || i + 1 == self.points_along) && worst.as_ref().is_none_or(|p| resultant_shear > p.resultant_shear) {
                    worst = Some(station.clone());
                }
                s.elastic.push(station);
            }
        }
        let elastic_peak = worst.ok_or_else(|| Error::Invalid("no weld endpoints".into()))?;
        Ok((elastic_peak, elastic_bending_defined))
    }
}

impl Allowables {
    fn check(
        self,
        peak: &Peaks,
        elastic: f64,
        elastic_bending_defined: bool,
    ) -> Result<(std::collections::BTreeMap<&'static str, Check>, Option<&'static str>)> {
        let mut checks = std::collections::BTreeMap::new();
        let mut governing = None;
        let mut highest = 0.0;
        for (key, limit, demand) in [
            ("shear", self.shear, peak.resultant_shear.value),
            ("equivalent", self.equivalent, peak.directional_equivalent.value),
            ("normal", self.normal, peak.normal_abs.value),
            ("elastic_shear", self.shear.filter(|_| elastic_bending_defined), elastic),
        ] {
            let Some(allowable) = limit else { continue };
            let utilisation = demand / allowable;
            let safety_factor = (demand > 0.0).then(|| allowable / demand);
            finite(&[utilisation, safety_factor.unwrap_or_default()])?;
            if key != "elastic_shear" && (governing.is_none() || utilisation > highest) {
                governing = Some(key);
                highest = utilisation;
            }
            checks.insert(key, Check { allowable, utilisation, safety_factor });
        }
        Ok((checks, governing))
    }
}

impl Section {
    // A principal moment divided by area is the mean squared distance from that axis.
    fn inertia_tolerance(&self) -> f64 {
        self.total_area * (MAX_COPLANAR_REL * self.span).powi(2)
    }

    fn bending(&self, force: Vec3, moment: Vec3) -> Result<(f64, f64, bool)> {
        // r × σn = (vσ, -uσ, 0). For σ = αv + βu the RHS is (Mu, -Mv)
        // and both off-diagonal entries are +Iuv. Scale by the trace before inversion.
        let [mu, mv, _] = moment;
        let tolerance = self.inertia_tolerance();
        if self.i_min > tolerance {
            let j = self.j_polar;
            let (a, b, c) = (self.i_uu / j, self.i_uv / j, self.i_vv / j);
            let det = a * c - b * b;
            if det <= 0.0 {
                return Err(Error::Singular("weld group bending matrix is singular".into()));
            }
            return Ok(((c * mu + b * mv) / j / det, (-b * mu - a * mv) / j / det, true));
        }

        let load_scale = norm(moment) + norm(force) * self.span;
        finite(&[load_scale])?;
        let negligible = |m: f64| load_scale == 0.0 || m.abs() <= UNSUPPORTED_MOMENT_REL * load_scale;
        if self.i_max <= tolerance {
            return Ok((0.0, 0.0, negligible(libm::hypot(mu, mv))));
        }

        // Project onto the strong principal direction even if the runs are slightly
        // offset. Use the longer eigenvector formula to avoid cancellation.
        let (x, y) = if self.i_vv >= self.i_uu { (self.i_uv, self.i_max - self.i_uu) } else { (self.i_max - self.i_vv, self.i_uv) };
        let length = libm::hypot(x, y);
        let (x, y) = (x / length, y / length);
        let slope = (x * mu - y * mv) / self.i_max;
        let unsupported = y * mu + x * mv;
        Ok((x * slope, y * slope, negligible(unsupported)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rotation::{exp_so3, rotate};
    use fieldcraft_model::units::{Quantity, geometry_frame, geometry_point};

    const A: f64 = 0.25;
    const B: f64 = 6.0;
    const D: f64 = 4.0;

    fn horizontal(name: &str, y: f64) -> Segment {
        Segment { name: name.into(), root_start: [0.0, y, 0.0], root_end: [B, y, 0.0], throat_end: [0.0, y + A, 0.0] }
    }

    fn vertical(name: &str, x: f64) -> Segment {
        Segment { name: name.into(), root_start: [x, 0.0, 0.0], root_end: [x, D, 0.0], throat_end: [x - A, 0.0, 0.0] }
    }

    fn run_mm(name: &str, start: Vec3, end: Vec3, across: Vec3) -> Segment {
        Segment {
            name: name.into(),
            root_start: geometry_point(start),
            root_end: geometry_point(end),
            throat_end: geometry_point(add(start, across)),
        }
    }

    fn group(lines: &[Segment]) -> Group {
        Group::new(lines, None, DEFAULT_POINTS_ALONG, DEFAULT_POINTS_THROAT, Allowables::default()).unwrap()
    }

    fn close(value: f64, reference: f64) {
        assert!((value - reference).abs() < 1e-12 * reference.abs().max(1.0), "{value} != {reference}");
    }

    fn vector(a: Vec3, b: Vec3) {
        for (x, y) in a.into_iter().zip(b) {
            close(x, y);
        }
    }

    #[test]
    fn shigley_table_9_1_unit_polar_moments() {
        let (l, r, h, t) = (vertical("left", 0.0), vertical("right", B), horizontal("base", 0.0), horizontal("top", D));
        let j = |lines: &[Segment]| group(lines).section().j_polar / A;
        close(j(std::slice::from_ref(&l)), D.powi(3) / 12.0);
        close(j(&[l.clone(), r.clone()]), D * (3.0 * B * B + D * D) / 6.0);
        close(j(&[h.clone(), l.clone()]), (B.powi(3) + D.powi(3)) / 3.0 - (B.powi(4) + D.powi(4)) / (4.0 * (B + D)));
        close(j(&[h.clone(), l.clone(), t.clone()]), 2.0 * B.powi(3) / 3.0 + B * D * D / 2.0 + D.powi(3) / 12.0 - B.powi(4) / (2.0 * B + D));
        close(j(&[h, l, t, r]), (B + D).powi(3) / 6.0);
    }

    #[test]
    fn shigley_table_9_2_unit_bending_moments_about_horizontal_centroidal_axis() {
        let (l, r, h, t) = (vertical("left", 0.0), vertical("right", B), horizontal("base", 0.0), horizontal("top", D));
        // The first root defines u, so in rows 1 and 2 the horizontal axis is v.
        close(group(std::slice::from_ref(&l)).section().i_vv / A, D.powi(3) / 12.0);
        close(group(&[l.clone(), r.clone()]).section().i_vv / A, D.powi(3) / 6.0);
        let i = |lines: &[Segment]| group(lines).section().i_uu / A;
        close(i(&[h.clone(), t.clone()]), B * D * D / 2.0);
        close(i(&[h.clone(), t.clone(), l.clone()]), D * D * (6.0 * B + D) / 12.0);
        let y = D * D / (B + 2.0 * D);
        close(i(&[h.clone(), l.clone(), r.clone()]), 2.0 * D.powi(3) / 3.0 - 2.0 * D * D * y + (B + 2.0 * D) * y * y);
        close(i(&[h, l, t, r]), D * D * (3.0 * B + D) / 6.0);
    }

    #[test]
    fn staggered_runs_leave_the_gaps_out() {
        let mut lower = horizontal("lower", 0.0);
        lower.root_end[0] = 2.0;
        let mut upper = horizontal("upper", D);
        upper.root_start[0] = 3.0;
        upper.throat_end[0] = 3.0;
        upper.root_end[0] = 5.0;
        let s = group(&[lower, upper]).section();
        vector(s.centroid, [2.5, 2.0, 0.0]);
        close(s.total_area, 4.0 * A);
        close(s.i_uu, 16.0 * A);
        close(s.i_vv, 4.0 * A * (1.0 / 3.0 + 2.25));
        close(s.i_uv, 12.0 * A);
        close(s.j_polar, 4.0 * A * (1.0 / 3.0 + 6.25));
        close(s.i_min * s.i_max, s.i_uu * s.i_vv - s.i_uv.powi(2));
        close(s.i_min + s.i_max, s.j_polar);
    }

    #[test]
    fn different_throats_weight_the_centroid_and_an_explicit_normal_sets_the_sign() {
        let mut upper = horizontal("upper", D);
        upper.throat_end[1] += A;
        let lines = [horizontal("lower", 0.0), upper];
        let g = Group::new(&lines, Some([0.0, 0.0, -3.0]), 3, 3, Allowables::default()).unwrap();
        let s = g.section();
        vector(s.centroid, [B / 2.0, 2.0 * D / 3.0, 0.0]);
        vector(s.v_axis, [0.0, -1.0, 0.0]);
        close(s.total_area, 3.0 * A * B);
        close(s.i_uu, 2.0 * A * B * D * D / 3.0);
        let out = g.assess::<Error>(|_, points| Ok(vec![[0.0, 0.0, 1.0, 0.0, 0.0, 0.0]; points.len()])).unwrap();
        close(out.normal_force, -s.total_area);
        close(out.bending_moment_u, A * B * (A / 2.0) + 2.0 * A * B * A);
    }

    #[test]
    fn tilted_throats_resolve_local_tractions_independently_of_the_joint_plane() {
        let mut lines = [horizontal("base", 0.0), horizontal("top", D)];
        for s in &mut lines {
            s.throat_end = add(s.root_start, [0.0, 3.0, 4.0]);
        }
        let g = group(&lines);
        let out = g.assess::<Error>(|_, points| Ok(vec![[0.0, 0.0, 5.0, 0.0, 0.0, 0.0]; points.len()])).unwrap();
        vector(out.section.plane_normal, [0.0, 0.0, 1.0]);
        for s in out.segments {
            vector(s.geometry.n_perp, [0.0, -0.8, 0.6]);
            vector(s.local_force, scale([1.8, 2.4, 0.0], 5.0 * B));
            close(s.mean.sigma_perp, 1.8);
            close(s.mean.tau_perp, 2.4);
        }
        close(out.normal_force, 2.0 * 5.0 * B * 3.0);
        close(out.bending_moment_u, 1.5 * out.normal_force);
    }

    #[test]
    fn unsymmetric_bending_and_twist_recover_the_imposed_affine_field() {
        let g = group(&[horizontal("base", 0.0), vertical("leg", 0.0)]);
        let s = g.section();
        assert!(s.i_uv < 0.0);
        // 4 - 6t on the unit throat has mean one and zero first moment. Thus the
        // full surface integral applies the following tractions exactly on the roots.
        let out = g
            .assess::<Error>(|name, points| {
                Ok(points
                    .iter()
                    .map(|&[x, y, _]| {
                        let (u, v, t) = if name == "base" { (x, 0.0, y / A) } else { (0.0, y, -x / A) };
                        let (u, v) = (u - s.centroid[0], v - s.centroid[1]);
                        [0.0, 0.0, 5.0 + 7.0 * v - 6.0 * u, 0.0, 3.0 - 2.0 * v, 4.0 + 2.0 * u].map(|x| x * (4.0 - 6.0 * t))
                    })
                    .collect())
            })
            .unwrap();
        vector(out.total_force_global, scale([3.0, 4.0, 5.0], s.total_area));
        vector(out.total_moment_centroid_global, [7.0 * s.i_uu - 6.0 * s.i_uv, 6.0 * s.i_vv - 7.0 * s.i_uv, 2.0 * s.j_polar]);
        assert!(out.elastic_bending_defined);
        let mut max = 0.0_f64;
        for station in out.segments.iter().flat_map(|s| &s.elastic) {
            let [u, v, _] = sub(station.position, s.centroid);
            let expected = norm([3.0 - 2.0 * v, 4.0 + 2.0 * u, 5.0 + 7.0 * v - 6.0 * u]);
            close(station.bending_stress, 7.0 * v - 6.0 * u);
            close(station.resultant_shear, expected);
            max = max.max(expected);
        }
        close(out.elastic_peak.resultant_shear, max);
        assert_ne!(out.elastic_peak.end, "interior");
    }

    #[test]
    fn reversing_stress_governs_at_a_station_and_has_a_through_throat_moment() {
        let limits = Allowables { shear: Some(10.0), equivalent: Some(4.0), normal: Some(3.0) };
        let g = Group::new(&[horizontal("one", 0.0)], None, 3, 3, limits).unwrap();
        let out = g
            .assess::<Error>(|_, points| {
                Ok(points
                    .iter()
                    .map(|p| {
                        let factor = 2.0 * p[1] / A - 1.0;
                        [0.0, 0.0, 3.0 * factor, 0.0, 4.0 * factor, 0.0]
                    })
                    .collect())
            })
            .unwrap();
        close(out.segments[0].mean.resultant_shear, 0.0);
        vector(out.total_moment_centroid_global, scale([3.0, 0.0, -4.0], B * A * A / 6.0));
        assert!(!out.elastic_bending_defined);
        close(out.peak.normal_abs.value, 3.0);
        close(out.peak.directional_equivalent.value, 57.0_f64.sqrt());
        close(out.checks["shear"].utilisation, 0.5);
        close(out.checks["normal"].safety_factor.unwrap(), 1.0);
        assert!(!out.checks.contains_key("elastic_shear"));
        assert_eq!(out.governing, Some("equivalent"));
    }

    #[test]
    fn collinear_mm_runs_keep_the_first_throat_normal_after_conversion() {
        let across = [2.0, -2.0, 0.0];
        let g = group(&[
            run_mm("first", [110.0, 70.0, 30.0], [130.0, 90.0, 40.0], across),
            run_mm("second", [150.0, 110.0, 50.0], [170.0, 130.0, 60.0], across),
        ]);
        vector(g.section().plane_normal, g.lines[0].n_perp);
    }

    #[test]
    fn collinear_mm_runs_crossing_x_zero_are_accepted_as_coplanar() {
        let across = cross([-50.0, -21.0, 13.0], [0.0, 0.0, 1.0]);
        let g = group(&[
            run_mm("first", [1.0, 89.0, -76.0], [-49.0, 68.0, -63.0], across),
            run_mm("second", [-99.0, 47.0, -50.0], [-149.0, 26.0, -37.0], across),
        ]);
        vector(g.section().plane_normal, g.lines[0].n_perp);
    }

    #[test]
    fn perpendicular_throat_orients_the_plane_towards_the_throat_end() {
        let mut first = horizontal("first", 0.0);
        first.throat_end = [0.0, 0.0, A];
        // The second root lies at negative y, so the raw cross product points down.
        let g = group(&[first, horizontal("second", -D)]);
        vector(g.section().plane_normal, [0.0, 0.0, 1.0]);
    }

    #[test]
    fn small_root_offset_does_not_amplify_normal_stress() {
        let across = [0.0, 4.0, 0.0];
        let g = group(&[run_mm("first", [0.0; 3], [40.0, 0.0, 0.0], across), run_mm("second", [60.0, 0.01, 0.0], [100.0, 0.01, 0.0], across)]);
        let tension = geometry_frame().to_si(Quantity::Pressure, 10.0).unwrap();
        let out = g.assess::<Error>(|_, p| Ok(vec![[0.0, 0.0, tension, 0.0, 0.0, 0.0]; p.len()])).unwrap();
        assert!(!out.elastic_bending_defined);
        assert!((out.elastic_peak.resultant_shear / tension - 1.0).abs() < MAX_COPLANAR_REL);
    }

    #[test]
    fn in_plane_shear_keeps_the_elastic_check_despite_roundoff_moments() {
        let q = exp_so3([0.5, 1.0, -0.75]);
        let mut line = horizontal("one", 0.0);
        line.root_end = apply(&q, &line.root_end);
        line.throat_end = apply(&q, &line.throat_end);
        let limits = Allowables { shear: Some(10.0), ..Default::default() };
        let g = Group::new(&[line], None, 3, 3, limits).unwrap();
        let shear = rotate(&q, &[0.0, 0.0, 0.0, 0.0, 0.0, 4.0]);
        let out = g.assess::<Error>(|_, p| Ok(vec![shear; p.len()])).unwrap();
        close(out.bending_moment_u, 0.0);
        close(out.bending_moment_v, 0.0);
        assert!(out.elastic_bending_defined);
        close(out.checks["elastic_shear"].utilisation, 0.4);
    }

    #[test]
    fn unsupported_bending_from_uniform_tension_omits_the_elastic_check() {
        let limits = Allowables { shear: Some(10.0), ..Default::default() };
        let g = Group::new(&[horizontal("one", 0.0)], None, 3, 3, limits).unwrap();
        let out = g.assess::<Error>(|_, p| Ok(vec![[0.0, 0.0, 4.0, 0.0, 0.0, 0.0]; p.len()])).unwrap();
        close(out.bending_moment_u, out.normal_force * A / 2.0);
        assert!(!out.elastic_bending_defined);
        assert!(!out.checks.contains_key("elastic_shear"));
        close(out.checks["shear"].utilisation, 0.4);
    }

    #[test]
    fn collinear_runs_use_the_first_normal_and_resist_bending_about_v() {
        let first = horizontal("first", 0.0);
        let mut second = horizontal("second", 0.0);
        second.root_start[0] += 2.0 * B;
        second.root_end[0] += 2.0 * B;
        second.throat_end[0] += 2.0 * B;
        let g = group(&[first, second]);
        let out = g.assess::<Error>(|_, p| Ok(p.iter().map(|x| [0.0, 0.0, x[0] - 1.5 * B, 0.0, 0.0, 0.0]).collect())).unwrap();
        assert!(out.elastic_bending_defined);
        vector(out.section.plane_normal, [0.0, 0.0, 1.0]);
        close(out.bending_moment_v, -out.section.i_vv);
        close(out.elastic_peak.resultant_shear, 1.5 * B);
    }

    #[test]
    fn rotating_geometry_and_stress_rotates_the_resultants() {
        let mut lines = [horizontal("base", 0.0), vertical("leg", 0.0)];
        let assess = |g: Group, sigma| g.assess::<Error>(|_, p| Ok(vec![sigma; p.len()])).unwrap();
        let stress = [1.0, -3.0, 5.0, 2.0, 4.0, -6.0];
        let a = assess(group(&lines), stress);
        let q = exp_so3([0.5, 1.0, -0.75]);
        for s in &mut lines {
            for p in [&mut s.root_start, &mut s.root_end, &mut s.throat_end] {
                *p = apply(&q, p);
            }
        }
        let b = assess(group(&lines), rotate(&q, &stress));
        vector(b.section.centroid, apply(&q, &a.section.centroid));
        vector(b.total_force_global, apply(&q, &a.total_force_global));
        vector(b.total_moment_centroid_global, apply(&q, &a.total_moment_centroid_global));
        close(b.elastic_peak.resultant_shear, a.elastic_peak.resultant_shear);
        close(b.peak.directional_equivalent.value, a.peak.directional_equivalent.value);
    }

    #[test]
    fn invalid_geometry_grids_strengths_and_samples_are_refused() {
        let h = horizontal("a", 0.0);
        let bad = |lines: &[Segment]| Group::new(lines, None, 3, 3, Allowables::default()).is_err();
        assert!(bad(&[]));
        assert!(bad(&vec![h.clone(); MAX_SEGMENTS + 1]));
        assert!(bad(&[horizontal(" ", 0.0)]));
        assert!(bad(&[h.clone(), horizontal("A", D)]));
        let mut t = horizontal("top", D);
        t.root_end[2] = 1.0;
        assert!(bad(&[h.clone(), t]));
        for x in [0.1, f64::NAN, f64::INFINITY] {
            let mut s = h.clone();
            s.throat_end[0] = x;
            assert!(bad(&[s]));
        }
        let lines = &[h];
        for n in [[0.0; 3], [1.0, 0.0, 0.0], [f64::NAN; 3]] {
            assert!(Group::new(lines, Some(n), 3, 3, Allowables::default()).is_err());
        }
        for (i, j) in [(1, 3), (4, 3), (3, 4), (usize::MAX, 3), (3, 103)] {
            assert!(Group::new(lines, None, i, j, Allowables::default()).is_err());
        }
        for limit in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(Group::new(lines, None, 3, 3, Allowables { shear: Some(limit), ..Default::default() }).is_err());
        }
        let g = group(lines);
        assert!(g.assess::<Error>(|_, _| Ok(vec![])).is_err());
        assert!(g.assess::<Error>(|_, p| Ok(vec![[f64::NAN; 6]; p.len()])).is_err());
    }
}
