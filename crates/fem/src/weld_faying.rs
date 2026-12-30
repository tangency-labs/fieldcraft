//! Tractions on a disk or stadium in the faying plane of a solid. The weld kind describes
//! the interface. Its dimensions alone set the section. Positive normal stress pulls the
//! sheets apart, so compression contributes to the equivalent stress but never to peel.
//!
//! - R. G. Budynas and J. K. Nisbett, *Shigley's Mechanical Engineering Design*, 11th ed.,
//!   McGraw-Hill Education, 2020, §9-8, p. 508. Resistance spot and seam welds carry shear.
//!   Tension can tear the surrounding sheet, hence the separate peel diagnostic.
//! - A. D. Althouse, C. H. Turnquist, W. A. Bowditch, K. E. Bowditch and M. A. Bowditch,
//!   *Modern Welding*, 12th ed., Goodheart-Willcox, 2020, Ch. 3 pp. 49, 58–59 (plug and
//!   slot), Ch. 19 p. 519 (spot nugget diameter and tension-shear), Ch. 20 p. 543 (arc stud).
//! - Industrial Fasteners Institute, *Fastener Standards*, 5th ed., 1970 (1980 printing),
//!   Sec. C, pp. C-10–C-12 (projection weld stud geometry).
//! - R. G. Budynas and A. M. Sadegh, *Roark's Formulas for Stress and Strain*, 9th ed.,
//!   McGraw-Hill Education, 2020, §19.2, pp. 725–727 (elastic superposition of direct and
//!   torsional shear with normal bending stress).
//! - EN 1993-1-8:2005, *Eurocode 3: Design of steel structures — Part 1-8: Design of
//!   joints*, §§4.5.3.2–4.5.3.3. Use the directional equivalent stress as a traction
//!   measure. The caller supplies all limits. The unit ellipse in normalised tension
//!   and shear is a separate interaction diagnostic, not a code resistance calculation.
//! - NIST DLMF [§3.5(i)](https://dlmf.nist.gov/3.5.i),
//!   [§3.5(ii)](https://dlmf.nist.gov/3.5.ii) and
//!   [§3.5(v)](https://dlmf.nist.gov/3.5.v) (periodic trapezoidal, composite Simpson
//!   and Gauss–Legendre quadrature).

use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use libm::hypot;
use serde::{Deserialize, Serialize};

use crate::frame::{Vec3, add, cross, dot, scale, to_local, unit};
use crate::rotation::{apply, tensor};
use crate::{Error, Result, quadrature};

pub const MIN_POINTS_RADIAL: usize = 3;
pub const MAX_POINTS_RADIAL: usize = 51;
pub const DEFAULT_POINTS_RADIAL: usize = 7;
pub const MIN_POINTS_ANGULAR: usize = 16;
pub const MAX_POINTS_ANGULAR: usize = 128;
pub const DEFAULT_POINTS_ANGULAR: usize = 24;
pub const MIN_POINTS_LENGTH: usize = 3;
pub const MAX_POINTS_LENGTH: usize = 101;
pub const DEFAULT_POINTS_LENGTH: usize = 11;
pub const MAX_ORTHOGONALITY_COS: f64 = 1e-3; // unit-factors: cosine tolerance
const PEEL_DETECT_REL: f64 = 1e-6; // unit-factors: relative roundoff guard for tensile peel
const RATIO_MIN_REL: f64 = 0.01; // Guard against vanishing shear relative to equivalent stress

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum WeldKind {
    Plug,
    Slot,
    Spot,
    Stud,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Allowables {
    pub shear: Option<f64>,
    pub tension: Option<f64>,
    pub equivalent: Option<f64>,
}

#[derive(Clone, Copy, Debug)]
pub struct Spec {
    pub center: Vec3,
    pub normal: Vec3,
    pub diameter: f64,
    pub slot_length: Option<f64>,
    pub length_axis: Option<Vec3>,
    pub weld_kind: Option<WeldKind>,
    pub points_radial: usize,
    pub points_angular: usize,
    pub points_length: usize,
    pub allowables: Allowables,
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct Section {
    pub shape: &'static str,
    pub weld_kind: WeldKind,
    pub center: Vec3,
    pub u_axis: Vec3,
    pub v_axis: Vec3,
    pub normal: Vec3,
    pub diameter: f64,
    pub slot_length: f64,
    pub area: f64,
    pub i_uu: f64,
    pub i_vv: f64,
    pub j_polar: f64,
    pub z_u: f64,
    pub z_v: f64,
}

fn finite(values: &[f64]) -> Result<()> {
    if values.iter().all(|x| x.is_finite()) { Ok(()) } else { Err(Error::Invalid("non-finite faying weld geometry, stress or resultant".into())) }
}

fn direction(x: Vec3, name: &str) -> Result<Vec3> {
    // Scale before taking the norm so very long or short directions work equally well.
    let largest = x.into_iter().map(f64::abs).fold(0.0, f64::max);
    unit(x.map(|v| v / largest)).ok_or_else(|| Error::Invalid(format!("{name} must be finite and nonzero")))
}

impl Section {
    fn new(spec: &Spec) -> Result<Self> {
        let Spec { center, diameter, .. } = *spec;
        finite(&center)?;
        if !(diameter.is_finite() && diameter > 0.0) {
            return Err(Error::Invalid("diameter must be finite and positive".into()));
        }
        let slot_length = spec.slot_length.unwrap_or(diameter);
        if !slot_length.is_finite() || slot_length < diameter {
            return Err(Error::Invalid("slot_length must be at least diameter".into()));
        }
        let c = slot_length - diameter;
        let slot = c > 0.0;
        let weld_kind = spec.weld_kind.unwrap_or(if slot { WeldKind::Slot } else { WeldKind::Plug });
        if slot && weld_kind != WeldKind::Slot {
            return Err(Error::Invalid("plug, spot and stud welds are circular; omit slot_length or use weld_kind \"slot\"".into()));
        }
        let normal = direction(spec.normal, "normal")?;
        let axis = if let Some(axis) = spec.length_axis {
            let axis = direction(axis, "length_axis")?;
            if dot(axis, normal).abs() > MAX_ORTHOGONALITY_COS {
                return Err(Error::Invalid("length_axis must be perpendicular to normal (absolute cosine at most 0.001)".into()));
            }
            axis
        } else if slot {
            return Err(Error::Invalid("length_axis is required when slot_length exceeds diameter".into()));
        } else {
            let [x, y, z] = normal.map(f64::abs);
            if x <= y.min(z) {
                [1.0, 0.0, 0.0]
            } else if y <= z {
                [0.0, 1.0, 0.0]
            } else {
                [0.0, 0.0, 1.0]
            }
        };
        // Double cross projects the input direction onto the plane.
        let v_axis = direction(cross(normal, axis), "transverse axis")?;
        let u_axis = cross(v_axis, normal);
        let r = diameter / 2.0;
        let disk = PI * r * r;
        let area = c * diameter + disk;
        // Integrate v² and u² on the rectangle and the two half disks. Shifting
        // the halves by ±c/2 contributes both the first and second powers of c.
        let i_uu = 2.0 / 3.0 * c * r.powi(3) + disk * r * r / 4.0;
        let i_vv = r * c.powi(3) / 6.0 + disk * c * c / 4.0 + 4.0 / 3.0 * c * r.powi(3) + disk * r * r / 4.0;
        let j_polar = i_uu + i_vv;
        let z_u = i_uu / r;
        let z_v = i_vv / (slot_length / 2.0);
        if ![area, i_uu, i_vv, j_polar, z_u, z_v].into_iter().all(|x| x.is_finite() && x > 0.0) {
            return Err(Error::Invalid("faying section properties must be finite and positive".into()));
        }
        Ok(Self {
            shape: if slot { "slot" } else { "circle" },
            weld_kind,
            center,
            u_axis,
            v_axis,
            normal,
            diameter,
            slot_length,
            area,
            i_uu,
            i_vv,
            j_polar,
            z_u,
            z_v,
        })
    }

    fn offset(&self, u: f64, v: f64) -> Vec3 {
        add(scale(self.u_axis, u), scale(self.v_axis, v))
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Station {
    pub position: Vec3,
    pub u: f64,
    pub v: f64,
    pub weight: f64,
}

#[derive(Debug)]
pub struct FayingWeld {
    section: Section,
    stations: Vec<Station>,
    allowables: Allowables,
}

fn simpson(span: f64, n: usize) -> impl Iterator<Item = (f64, f64)> {
    let h = span / (n - 1) as f64;
    (0..n).map(move |i| {
        let factor = if i == 0 || i == n - 1 {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        (span * (i as f64 / (n - 1) as f64), h * factor / 3.0)
    })
}

impl FayingWeld {
    pub fn new(spec: Spec) -> Result<Self> {
        let section = Section::new(&spec)?;
        let Spec { points_radial: nr, points_angular: nt, points_length: nl, allowables, .. } = spec;
        for (name, n, min, max, even) in [
            ("points_radial", nr, MIN_POINTS_RADIAL, MAX_POINTS_RADIAL, false),
            ("points_angular", nt, MIN_POINTS_ANGULAR, MAX_POINTS_ANGULAR, true),
            ("points_length", nl, MIN_POINTS_LENGTH, MAX_POINTS_LENGTH, false),
        ] {
            if !(min..=max).contains(&n) || n.is_multiple_of(2) != even {
                let parity = if even { "even" } else { "odd" };
                return Err(Error::Invalid(format!("{name} must be {parity} in {min}..={max}")));
            }
        }
        for (name, limit) in [("shear", allowables.shear), ("tension", allowables.tension), ("equivalent", allowables.equivalent)] {
            if limit.is_some_and(|x| !x.is_finite() || x <= 0.0) {
                return Err(Error::Invalid(format!("allowable_{name} must be finite and positive")));
            }
        }

        // At most 101 × 101 rectangle stations, 50 × 128 arc stations and two tips.
        let mut stations = Vec::new();
        let mut push = |u, v, weight| -> Result<()> {
            let position = add(section.center, section.offset(u, v));
            finite(&position)?;
            finite(&[weight])?;
            stations.push(Station { position, u, v, weight });
            Ok(())
        };
        let r = section.diameter / 2.0;
        let c = section.slot_length - section.diameter;
        // The polar Jacobian vanishes at each centre. Sample it once there (in the
        // rectangle for a slot), and integrate the outer rings including the rim.
        let rings = || simpson(r, nr).skip(1);
        if c == 0.0 {
            push(0.0, 0.0, 0.0)?;
            let dt = TAU / nt as f64;
            for (rho, w) in rings() {
                for k in 0..nt {
                    let (sin, cos) = libm::sincos(k as f64 * dt);
                    push(rho * cos, rho * sin, rho * w * dt)?;
                }
            }
        } else {
            for (x, wx) in simpson(c, nl) {
                for (y, wy) in simpson(section.diameter, 2 * nr - 1) {
                    push(x - c / 2.0, y - r, wx * wy)?;
                }
            }
            let arc = quadrature::legendre(nt / 2)?;
            for side in [1.0, -1.0] {
                for (rho, w) in rings() {
                    for &(x, wx) in &arc {
                        let (sin, cos) = libm::sincos(FRAC_PI_2 * x);
                        push(side * (c / 2.0 + rho * cos), side * rho * sin, rho * w * FRAC_PI_2 * wx)?;
                    }
                }
            }
            // The angular Gauss rule need not hit the tips. Include both for FE peaks.
            push(section.slot_length / 2.0, 0.0, 0.0)?;
            push(-section.slot_length / 2.0, 0.0, 0.0)?;
        }
        Ok(Self { section, stations, allowables })
    }

    pub fn section(&self) -> &Section {
        &self.section
    }

    pub fn stations(&self) -> &[Station] {
        &self.stations
    }
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct MeanStress {
    pub shear_u: f64,
    pub shear_v: f64,
    pub shear: f64,
    pub normal: f64,
    pub resultant: f64,
    pub equivalent: f64,
}

fn equivalent(normal: f64, shear: f64) -> f64 {
    hypot(normal, 3.0_f64.sqrt() * shear)
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct Peak {
    pub position: Vec3,
    pub value: f64,
}

impl Peak {
    fn observe(&mut self, position: Vec3, value: f64) {
        if value > self.value {
            *self = Self { position, value };
        }
    }
}

#[derive(Debug, Serialize)]
pub struct Peaks {
    pub shear: Peak,
    pub peel_tension: Peak,
    pub normal_abs: Peak,
    pub resultant: Peak,
    pub equivalent: Peak,
}

#[derive(Debug, Serialize)]
pub struct ElasticPeaks {
    pub peak_peel_tension: f64,
    pub peak_normal_abs: f64,
    pub peak_shear: f64,
    pub peak_equivalent: f64,
}

#[derive(Debug, Serialize)]
pub struct Check {
    pub allowable: f64,
    pub utilisation: f64,
    pub safety_factor: Option<f64>,
}

#[derive(Debug, Serialize)]
pub struct InteractionCheck {
    pub utilisation: f64,
    pub safety_factor: Option<f64>,
    pub position: Vec3,
}

#[derive(Debug, Serialize)]
pub struct Assessment {
    #[serde(flatten)]
    pub section: Section,
    pub station_count: usize,
    pub global_force: Vec3,
    pub global_moment_center: Vec3,
    pub shear_force_u: f64,
    pub shear_force_v: f64,
    pub shear_force: f64,
    pub normal_force: f64,
    pub bending_moment_u: f64,
    pub bending_moment_v: f64,
    pub bending_moment: f64,
    pub torque: f64,
    pub mean: MeanStress,
    pub peak: Peaks,
    pub elastic: ElasticPeaks,
    pub peel_present: bool,
    pub peel_to_shear_ratio: Option<f64>,
    pub checks: BTreeMap<&'static str, Check>,
    pub interaction: Option<InteractionCheck>,
    pub governing: Option<&'static str>,
}

fn safety_factor(utilisation: f64) -> Result<Option<f64>> {
    let factor = (utilisation > 0.0).then(|| utilisation.recip());
    finite(&[utilisation, factor.unwrap_or_default()])?;
    Ok(factor)
}

impl FayingWeld {
    /// Sample the whole interface in one call so all stations share one search budget.
    /// Each tensor is in global xx, yy, zz, xy, xz, yz order.
    pub fn assess<E: From<Error>>(
        &self,
        sample: impl FnOnce(&[Vec3]) -> std::result::Result<Vec<[f64; 6]>, E>,
    ) -> std::result::Result<Assessment, E> {
        let positions: Vec<_> = self.stations.iter().map(|s| s.position).collect();
        let stresses = sample(&positions)?;
        self.integrate(&stresses).map_err(E::from)
    }

    fn integrate(&self, stresses: &[[f64; 6]]) -> Result<Assessment> {
        if stresses.len() != self.stations.len() {
            return Err(Error::Invalid("expected one stress tensor per faying weld station".into()));
        }
        let section = self.section;
        let axes = [section.u_axis, section.v_axis, section.normal];
        let mut global_force = [0.0; 3];
        let mut global_moment_center = [0.0; 3];
        let zero = Peak { position: section.center, value: 0.0 };
        let mut peak = Peaks { shear: zero, peel_tension: zero, normal_abs: zero, resultant: zero, equivalent: zero };
        let limits = self.allowables;
        let pair = limits.shear.zip(limits.tension);
        let mut joint = zero;
        for (s, stress) in self.stations.iter().zip(stresses) {
            finite(stress)?;
            let traction = apply(&tensor(stress), &section.normal);
            let [tu, tv, normal] = to_local(&axes, traction);
            let shear = hypot(tu, tv);
            let peel = normal.max(0.0);
            let eq = equivalent(normal, shear);
            finite(&[tu, tv, normal, eq])?;
            peak.shear.observe(s.position, shear);
            peak.peel_tension.observe(s.position, peel);
            peak.normal_abs.observe(s.position, normal.abs());
            peak.resultant.observe(s.position, hypot(normal, shear));
            peak.equivalent.observe(s.position, eq);
            if let Some((a_s, a_t)) = pair {
                joint.observe(s.position, hypot(shear / a_s, peel / a_t));
            }
            let df = scale(traction, s.weight);
            global_force = add(global_force, df);
            // Compute p − center directly in the frame to avoid losing small arms to translation.
            global_moment_center = add(global_moment_center, cross(section.offset(s.u, s.v), df));
        }
        finite(&global_force)?;
        finite(&global_moment_center)?;
        let [shear_force_u, shear_force_v, normal_force] = to_local(&axes, global_force);
        let [bending_moment_u, bending_moment_v, torque] = to_local(&axes, global_moment_center);
        let shear_force = hypot(shear_force_u, shear_force_v);
        let bending_moment = hypot(bending_moment_u, bending_moment_v);
        finite(&[shear_force, normal_force, bending_moment, torque])?;
        let normal = normal_force / section.area;
        let shear = shear_force / section.area;
        let mean = MeanStress {
            shear_u: shear_force_u / section.area,
            shear_v: shear_force_v / section.area,
            shear,
            normal,
            resultant: hypot(normal, shear),
            equivalent: equivalent(normal, shear),
        };
        finite(&[mean.equivalent])?;
        let elastic = self.elastic(mean, bending_moment_u, bending_moment_v, torque)?;
        let peel_present = peak.peel_tension.value > PEEL_DETECT_REL * peak.equivalent.value;
        let peel_to_shear_ratio = (peak.shear.value > RATIO_MIN_REL * peak.equivalent.value).then(|| peak.peel_tension.value / peak.shear.value);

        let mut checks = BTreeMap::new();
        let mut governing = None;
        let mut highest = 0.0;
        for (key, limit, demand) in [
            ("shear", limits.shear, peak.shear.value),
            ("tension", limits.tension, peak.peel_tension.value),
            ("equivalent", limits.equivalent, peak.equivalent.value),
        ] {
            if let Some(allowable) = limit {
                let utilisation = demand / allowable;
                checks.insert(key, Check { allowable, utilisation, safety_factor: safety_factor(utilisation)? });
                if governing.is_none() || utilisation > highest {
                    governing = Some(key);
                    highest = utilisation;
                }
            }
        }
        let interaction = if pair.is_some() {
            if joint.value > highest {
                governing = Some("interaction");
            }
            Some(InteractionCheck { utilisation: joint.value, safety_factor: safety_factor(joint.value)?, position: joint.position })
        } else {
            None
        };
        Ok(Assessment {
            section,
            station_count: self.stations.len(),
            global_force,
            global_moment_center,
            shear_force_u,
            shear_force_v,
            shear_force,
            normal_force,
            bending_moment_u,
            bending_moment_v,
            bending_moment,
            torque,
            mean,
            peak,
            elastic,
            peel_present,
            peel_to_shear_ratio,
            checks,
            interaction,
            governing,
        })
    }

    fn elastic(&self, mean: MeanStress, mu: f64, mv: f64, torque: f64) -> Result<ElasticPeaks> {
        let s = self.section;
        let r = s.diameter / 2.0;
        let half = (s.slot_length - s.diameter) / 2.0;
        // (u,v,0) × (0,0,σ) = (vσ,−uσ,0).
        let (alpha, beta, omega) = (mu / s.i_uu, -mv / s.i_vv, torque / s.j_polar);
        let gradient = hypot(alpha, beta);
        let bend = beta.abs() * half + r * gradient;
        let peak_peel_tension = (mean.normal + bend).max(0.0);
        let peak_normal_abs = mean.normal.abs() + bend;
        // The stadium is the convex hull of its end disks. The shear maps these
        // to disks of radius |ω|R centred at (τu, τv ± ωc/2). The farthest point
        // on the farther disk lies on its outward semicircle, including for c=0.
        let peak_shear = hypot(mean.shear_u, mean.shear_v.abs() + omega.abs() * half) + omega.abs() * r;
        finite(&[peak_normal_abs, peak_shear, gradient, omega])?;

        let mut peak_equivalent: f64 = 0.0;
        let mut observe = |u: f64, v: f64| {
            let normal = mean.normal + alpha * v + beta * u;
            let shear = hypot(mean.shear_u - omega * v, mean.shear_v + omega * u);
            peak_equivalent = peak_equivalent.max(equivalent(normal, shear));
        };
        for station in &self.stations {
            observe(station.u, station.v);
        }
        // The norm of an affine field is convex, so straight edges need only
        // their ends. On each arc include the exact normal and shear extrema.
        for side in [1.0, -1.0] {
            let x = side * half;
            observe(x, -r);
            observe(x, r);
            if gradient > 0.0 {
                let sign = side * beta.signum();
                observe(x + sign * r * (beta / gradient), sign * r * (alpha / gradient));
            }
            let pv = mean.shear_v + omega * x;
            let p = hypot(mean.shear_u, pv);
            let sign = omega.signum();
            if p > 0.0 && side * sign * pv >= 0.0 {
                observe(x + sign * r * (pv / p), -sign * r * (mean.shear_u / p));
            }
            // 64 equal arc intervals plus their midpoints. The inscribed polygon
            // contains a concentric stadium scaled by cos(π/256), so the relative
            // loss in the peak norm is at most 1 − cos(π/256) < 0.0001.
            const INTERVALS: usize = 64;
            for i in 1..2 * INTERVALS {
                let (sin, cos) = libm::sincos(FRAC_PI_2 * (i as f64 / INTERVALS as f64 - 1.0));
                observe(x + side * r * cos, side * r * sin);
            }
        }
        finite(&[peak_equivalent])?;
        Ok(ElasticPeaks { peak_peel_tension, peak_normal_abs, peak_shear, peak_equivalent })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rotation::{exp_so3, rotate, transpose};

    const X: Vec3 = [1.0, 0.0, 0.0];
    const Z: Vec3 = [0.0, 0.0, 1.0];

    fn circle() -> Spec {
        Spec {
            center: [0.0; 3],
            normal: Z,
            diameter: 4.0,
            slot_length: None,
            length_axis: None,
            weld_kind: None,
            points_radial: DEFAULT_POINTS_RADIAL,
            points_angular: DEFAULT_POINTS_ANGULAR,
            points_length: DEFAULT_POINTS_LENGTH,
            allowables: Allowables::default(),
        }
    }

    fn slot() -> Spec {
        Spec { diameter: 6.0, slot_length: Some(16.0), length_axis: Some(X), ..circle() }
    }

    fn close(a: f64, b: f64) {
        const TOL: f64 = 4096.0 * f64::EPSILON; // Less than one part in a trillion.
        assert!((a - b).abs() <= TOL * b.abs().max(1.0), "{a} vs {b}");
    }

    fn assess(spec: Spec, field: impl Fn(f64, f64) -> Vec3) -> Assessment {
        FayingWeld::new(spec)
            .unwrap()
            .assess::<Error>(|positions| {
                Ok(positions
                    .iter()
                    .map(|&[x, y, _]| {
                        let [u, v, n] = field(x, y);
                        [0.0, 0.0, n, 0.0, u, v]
                    })
                    .collect())
            })
            .unwrap()
    }

    #[test]
    fn circle_section_properties_and_quadrature_match_closed_forms() {
        let spec = circle();
        let d = spec.diameter;
        let weld = FayingWeld::new(Spec { slot_length: Some(d), ..spec }).unwrap();
        let s = weld.section();
        assert_eq!((s.shape, s.weld_kind), ("circle", WeldKind::Plug));
        assert_eq!(weld.stations().len(), 145);
        close(s.area, PI * d.powi(2) / 4.0);
        close(weld.stations().iter().map(|p| p.weight).sum(), s.area);
        close(s.i_uu, PI * d.powi(4) / 64.0);
        close(s.i_vv, s.i_uu);
        close(s.j_polar, PI * d.powi(4) / 32.0);
        close(s.z_u, PI * d.powi(3) / 32.0);
        close(s.z_v, s.z_u);
        let shear = assess(spec, |_, _| [3.0, 4.0, 0.0]);
        close(shear.shear_force, 5.0 * s.area);
        close(shear.mean.shear, 5.0);
        close(assess(spec, |_, _| [0.0, 0.0, 7.0]).normal_force, 7.0 * s.area);
        let torsion = assess(spec, |u, v| [-9.0 * v / s.j_polar, 9.0 * u / s.j_polar, 0.0]);
        close(torsion.torque, 9.0);
        close(torsion.shear_force, 0.0);
        close(torsion.peak.shear.value, 9.0 * d / (2.0 * s.j_polar));
        let bending = assess(spec, |u, v| [0.0, 0.0, 2.0 * v / s.i_uu - 3.0 * u / s.i_vv]);
        close(bending.bending_moment_u, 2.0);
        close(bending.bending_moment_v, 3.0);
        close(bending.normal_force, 0.0);
    }

    #[test]
    fn slot_stadium_section_properties_and_quadrature_match_closed_forms() {
        let a = assess(slot(), |u, v| [3.0 - 2.0 * v, 4.0 + 2.0 * u, 7.0 + 3.0 * v - 5.0 * u]);
        let s = a.section;
        assert_eq!((s.shape, s.weld_kind), ("slot", WeldKind::Slot));
        assert_eq!(a.station_count, 11 * 13 + 6 * 24 + 2);
        close(s.area, 60.0 + 9.0 * PI);
        close(s.i_uu, 180.0 + 81.0 * PI / 4.0);
        close(s.i_vv, 860.0 + 981.0 * PI / 4.0);
        close(s.j_polar, s.i_uu + s.i_vv);
        close(s.z_u, s.i_uu / 3.0);
        close(s.z_v, s.i_vv / 8.0);
        close(a.shear_force_u, 3.0 * s.area);
        close(a.shear_force_v, 4.0 * s.area);
        close(a.normal_force, 7.0 * s.area);
        close(a.bending_moment_u, 3.0 * s.i_uu);
        close(a.bending_moment_v, 5.0 * s.i_vv);
        close(a.torque, 2.0 * s.j_polar);
        let tip = assess(slot(), |u, _| [0.0, 0.0, -u]);
        assert_eq!(tip.peak.peel_tension.position, [-8.0, 0.0, 0.0]);
        close(tip.peak.peel_tension.value, 8.0);
    }

    #[test]
    fn exact_elastic_peaks_match_closed_forms_for_circle_and_slot() {
        let disk = assess(circle(), |u, v| [3.0 + 2.0 * v, 4.0 - 2.0 * u, 0.0]);
        close(disk.elastic.peak_shear, 5.0 + 2.0 * 2.0);
        close(disk.elastic.peak_equivalent, 9.0 * 3.0_f64.sqrt());
        let a = assess(slot(), |u, v| [3.0 + 2.0 * v, 4.0 - 2.0 * u, -7.0 + 3.0 * v - 4.0 * u]);
        close(a.elastic.peak_normal_abs, 7.0 + 4.0 * 5.0 + 3.0 * 5.0);
        close(a.elastic.peak_peel_tension, -7.0 + 4.0 * 5.0 + 3.0 * 5.0);
        // Left end disk. The twist aligns with the direct shear at (−5,0) plus
        // three times the unit direction (−14,3).
        close(a.elastic.peak_shear, hypot(3.0, 14.0) + 6.0);
        assert!(a.elastic.peak_equivalent >= a.peak.equivalent.value - 1024.0 * f64::EPSILON);
    }

    #[test]
    fn peel_diagnostics_and_interaction_check_handle_pure_shear_compression_and_combined_stud() {
        let spec = Spec {
            weld_kind: Some(WeldKind::Stud),
            allowables: Allowables { shear: Some(5.0), tension: Some(10.0), equivalent: Some(20.0) },
            ..circle()
        };
        let shear = assess(spec, |_, _| [3.0, 0.0, 0.0]);
        assert!(!shear.peel_present);
        assert_eq!(shear.peel_to_shear_ratio, Some(0.0));
        assert_eq!(shear.governing, Some("shear"));
        let compression = assess(spec, |_, _| [0.0, 0.0, -8.0]);
        assert!(!compression.peel_present);
        assert_eq!(compression.peak.peel_tension.value, 0.0);
        assert_eq!(compression.checks["tension"].safety_factor, None);
        assert_eq!(compression.interaction.unwrap().safety_factor, None);
        assert_eq!(compression.governing, Some("equivalent"));
        let bending = assess(spec, |u, _| [0.0, 0.0, u]);
        close(bending.normal_force, 0.0);
        assert!(bending.peel_present);
        assert_eq!(bending.peel_to_shear_ratio, None);
        let stud = assess(spec, |_, _| [3.0, 0.0, 8.0]);
        close(stud.peel_to_shear_ratio.unwrap(), 8.0 / 3.0);
        close(stud.interaction.unwrap().utilisation, hypot(0.6, 0.8));
        assert_eq!(stud.governing, Some("interaction"));
        // The two individual peaks occur at opposite ends. Combining them
        // would incorrectly give √2 instead of the worst station's 1.
        let separated = assess(spec, |u, _| [1.25 * (2.0 - u), 0.0, 2.5 * (2.0 + u)]);
        close(separated.interaction.unwrap().utilisation, 1.0);
        close(separated.checks["tension"].utilisation, 1.0);
    }

    #[test]
    fn results_are_invariant_under_arbitrary_3d_rotation_and_translation() {
        let q = exp_so3([0.3, -0.8, 1.2]);
        let center = [14.0, 1.0, -5.0];
        let field = |u: f64, v: f64| [4.0 - v, 2.0 + u, 5.0 + 2.0 * u - v];
        for spec in [circle(), slot()] {
            let a = assess(spec, field);
            let moved = FayingWeld::new(Spec { normal: apply(&q, &Z), length_axis: Some(apply(&q, &X)), center, ..spec }).unwrap();
            let b = moved
                .assess::<Error>(|positions| {
                    Ok(positions
                        .iter()
                        .map(|&p| {
                            let [u, v, _] = apply(&transpose(&q), &crate::frame::sub(p, center));
                            let [x, y, n] = field(u, v);
                            rotate(&q, &[0.0, 0.0, n, 0.0, x, y])
                        })
                        .collect())
                })
                .unwrap();
            let values = |a: &Assessment| {
                [
                    a.shear_force_u,
                    a.shear_force_v,
                    a.normal_force,
                    a.bending_moment_u,
                    a.bending_moment_v,
                    a.torque,
                    a.peak.equivalent.value,
                    a.peak.peel_tension.value,
                    a.mean.shear,
                    a.elastic.peak_shear,
                    a.elastic.peak_peel_tension,
                    a.elastic.peak_equivalent,
                ]
            };
            for (x, y) in values(&a).into_iter().zip(values(&b)) {
                close(x, y);
            }
        }
    }

    #[test]
    fn invalid_inputs_are_refused_without_panicking() {
        let s = circle();
        for bad in [
            Spec { diameter: 0.0, ..s },
            Spec { diameter: -1.0, ..s },
            Spec { diameter: f64::NAN, ..s },
            Spec { diameter: f64::MAX, ..s },
            Spec { normal: [0.0; 3], ..s },
            Spec { center: [f64::INFINITY; 3], ..s },
            Spec { length_axis: Some(Z), ..s },
            Spec { length_axis: Some([0.0; 3]), ..s },
            Spec { slot_length: Some(3.0), ..s },
            Spec { slot_length: Some(s.diameter.next_up()), ..s },
            Spec { weld_kind: Some(WeldKind::Spot), ..slot() },
            Spec { weld_kind: Some(WeldKind::Stud), ..slot() },
            Spec { weld_kind: Some(WeldKind::Plug), ..slot() },
            Spec { points_radial: 4, ..s },
            Spec { points_angular: 17, ..s },
            Spec { points_angular: 14, ..s },
            Spec { points_length: usize::MAX, ..s },
            Spec { allowables: Allowables { shear: Some(0.0), ..s.allowables }, ..s },
            Spec { allowables: Allowables { tension: Some(-1.0), ..s.allowables }, ..s },
            Spec { allowables: Allowables { equivalent: Some(f64::NAN), ..s.allowables }, ..s },
        ] {
            assert!(FayingWeld::new(bad).is_err(), "{bad:?}");
        }
        let weld = FayingWeld::new(s).unwrap();
        assert!(weld.assess::<Error>(|_| Ok(Vec::new())).is_err());
        assert!(weld.assess::<Error>(|p| Ok(vec![[f64::NAN; 6]; p.len()])).is_err());
    }
}
