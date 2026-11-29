//! Far fields of open problems: what the fields on a closed surface round everything that
//! radiates send to infinity (docs/rfc/0001-electromagnetics.md, phase 4).
//!
//! **Equivalence.** Outside a closed surface S the field of the sources inside it is the field
//! of the equivalent currents J = n̂ × H and M = −n̂ × E on S (n̂ outward), radiating in free
//! space. Far away, with N = ∮ J e^{jk r̂·r'} dS' and L = ∮ M e^{jk r̂·r'} dS' (r' from a
//! reference point, the phase centre),
//! r e^{jkr} E_θ = −jk/(4π) (L_φ + η₀ N_θ) and r e^{jkr} E_φ = jk/(4π) (L_θ − η₀ N_φ)
//! (C. A. Balanis, *Advanced Engineering Electromagnetics*, 2nd ed., Wiley 2012, §6.8, eqs.
//! 6-122 and 6-125; time dependence e^{jωt}). The power out through S is
//! ½ Re ∮ (E × H*) · n̂ dS, and the directivity 4πU/P with the radiation intensity
//! U = |r E|²/(2η₀) (C. A. Balanis, *Antenna Theory*, 4th ed., Wiley 2016, §2.6).
//!
//! The surface is given as samples (a point, the area it stands for, its normal and the E and H
//! phasors there), so whatever fills it (a finite element solution on a box between the bodies
//! and a perfectly matched layer, or a closed form) chooses its own quadrature. The sums run over
//! the samples in their order, so the same samples give the same numbers bit for bit.
//!
//! Adapted from EMCraft's `radiation` modules (MIT OR Apache-2.0, by this module's author;
//! ATTRIBUTION.md).

use std::f64::consts::PI;

use fieldcraft_fem::frame::{Vec3, dot, sub, unit};
use num_complex::Complex64;

use crate::cavity::{SPEED_OF_LIGHT, VACUUM_PERMEABILITY};
use crate::{Error, Result};

/// A complex vector: the phasor of a field at a point.
pub type Phasor = [Complex64; 3];

/// The impedance of free space η₀ = μ₀c, Ω.
pub const FREE_SPACE_IMPEDANCE: f64 = VACUUM_PERMEABILITY * SPEED_OF_LIGHT;

/// The unit vectors r̂, θ̂, φ̂ of direction (θ, φ): θ from +z, φ from +x toward +y.
pub fn spherical_axes(theta: f64, phi: f64) -> [Vec3; 3] {
    let (st, ct) = libm::sincos(theta);
    let (sp, cp) = libm::sincos(phi);
    [[st * cp, st * sp, ct], [ct * cp, ct * sp, -st], [-sp, cp, 0.0]]
}

/// One sample of the fields on a Huygens surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sample {
    /// Where, m.
    pub point: Vec3,
    /// The area it stands for, m².
    pub weight: f64,
    /// The outward normal, of any length whose square f64 holds (neither zero nor beyond
    /// about 1e154); it is made a unit vector.
    pub normal: Vec3,
    /// The electric field, V/m.
    pub e: Phasor,
    /// The magnetic field, A/m.
    pub h: Phasor,
}

/// The fields on a closed surface round everything that radiates, at one frequency, held as
/// what the far field needs from each sample: its offset r' from the phase centre, its area
/// and n̂ × H, n̂ × E (the currents J and −M per unit area).
#[derive(Debug, Clone, PartialEq)]
pub struct Huygens {
    wavenumber: f64,
    currents: Vec<Current>,
    power: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct Current {
    offset: Vec3,
    weight: f64,
    j: Phasor,
    m: Phasor,
}

/// The far field in one direction: r e^{jkr} E_θ and r e^{jkr} E_φ, V.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FarField {
    pub theta: f64,
    pub phi: f64,
    pub e_theta: Complex64,
    pub e_phi: Complex64,
}

impl Huygens {
    /// The surface's samples at `frequency` (Hz), the far field's phase referred to `centre`.
    /// Refuses a frequency that is not positive and finite, a sample with a number that is not
    /// finite, a negative weight or a normal with no direction.
    pub fn new(frequency: f64, centre: Vec3, samples: &[Sample]) -> Result<Huygens> {
        let wavenumber = 2.0 * PI * frequency / SPEED_OF_LIGHT;
        if !(frequency > 0.0 && wavenumber.is_finite()) {
            return Err(Error::Invalid(format!("a Huygens surface needs a positive, finite frequency (got {frequency} Hz)")));
        }
        if !centre.iter().all(|c| c.is_finite()) {
            return Err(Error::Invalid(format!("the far field's phase centre {centre:?} is not finite")));
        }
        let currents = samples
            .iter()
            .enumerate()
            .map(|(i, s)| {
                let fields = s.e.iter().chain(&s.h).all(|c| c.is_finite());
                if !(fields && s.point.iter().all(|c| c.is_finite()) && s.weight.is_finite() && s.weight >= 0.0) {
                    return Err(Error::Invalid(format!("Huygens sample {i} has a number that is not finite or a negative area")));
                }
                let normal = unit(s.normal).ok_or_else(|| Error::Invalid(format!("Huygens sample {i} has no normal direction ({:?})", s.normal)))?;
                Ok(Current { offset: sub(s.point, centre), weight: s.weight, j: cross(normal, s.h), m: cross(normal, s.e) })
            })
            .collect::<Result<Vec<_>>>()?;
        // ½ (E × H*) · n̂ = ½ (n̂ × E) · H*, each factor scaled by √(w/2) first so that neither a
        // small area nor the half keeps a power from the fields' bare product, which overflows.
        let power = currents
            .iter()
            .zip(samples)
            .map(|(c, s)| {
                // √w/√2, not √(w/2): halving a subnormal weight first could round it to zero.
                let w = c.weight.sqrt() * std::f64::consts::FRAC_1_SQRT_2;
                c.m.iter().zip(&s.h).map(|(m, h)| (m * w * (h * w).conj()).re).sum::<f64>()
            })
            .sum();
        Ok(Huygens { wavenumber, currents, power })
    }

    /// The far field in direction (θ, φ), radians. Refuses angles that are not finite, and
    /// fields so large that the sums overflow.
    pub fn far_field(&self, theta: f64, phi: f64) -> Result<FarField> {
        if !(theta.is_finite() && phi.is_finite()) {
            return Err(Error::Invalid(format!("the far field's direction ({theta}, {phi}) is not finite")));
        }
        let [r, th, ph] = spherical_axes(theta, phi);
        let k = self.wavenumber;
        let zero = Complex64::new(0.0, 0.0);
        let (mut n, mut l) = ([zero; 3], [zero; 3]);
        for s in &self.currents {
            let phase = polar(s.weight, k * dot(r, s.offset));
            for (((n, l), j), m) in n.iter_mut().zip(&mut l).zip(&s.j).zip(&s.m) {
                *n += j * phase;
                *l -= m * phase;
            }
        }
        let c = Complex64::new(0.0, k / (4.0 * PI));
        let e_theta = -c * (along(ph, &l) + FREE_SPACE_IMPEDANCE * along(th, &n));
        let e_phi = c * (along(th, &l) - FREE_SPACE_IMPEDANCE * along(ph, &n));
        if !(e_theta.is_finite() && e_phi.is_finite()) {
            return Err(Error::Invalid("the far field overflows: the surface's fields are too large".into()));
        }
        Ok(FarField { theta, phi, e_theta, e_phi })
    }

    /// The power out through the surface, W (not finite when the fields' products overflow).
    pub fn power(&self) -> f64 {
        self.power
    }

    /// The directivity in direction (θ, φ). Refuses a surface through which no power, or a
    /// power that is not finite, flows out.
    pub fn directivity(&self, theta: f64, phi: f64) -> Result<f64> {
        let power = self.power;
        if !(power > 0.0 && power.is_finite()) {
            return Err(Error::Invalid(format!("no directivity: the power out through the Huygens surface is {power} W")));
        }
        let f = self.far_field(theta, phi)?;
        Ok(4.0 * PI * f.magnitude_squared() / (2.0 * FREE_SPACE_IMPEDANCE * power))
    }
}

/// ρ e^{jα}, its sine and cosine from libm (the same bits on every platform; AGENTS.md
/// "Determinism").
fn polar(rho: f64, alpha: f64) -> Complex64 {
    let (s, c) = libm::sincos(alpha);
    Complex64::new(rho * c, rho * s)
}

/// a · v for a real a and a phasor v.
pub(crate) fn along(a: Vec3, v: &Phasor) -> Complex64 {
    v.iter().zip(a).map(|(v, a)| v * a).sum()
}

/// diag(d) v, component by component.
pub(crate) fn diagonal(d: [Complex64; 3], v: Phasor) -> Phasor {
    let ([d0, d1, d2], [v0, v1, v2]) = (d, v);
    [d0 * v0, d1 * v1, d2 * v2]
}

/// n̂ × v for a real n̂ and a phasor v.
pub(crate) fn cross(n: Vec3, v: Phasor) -> Phasor {
    [v[2] * n[1] - v[1] * n[2], v[0] * n[2] - v[2] * n[0], v[1] * n[0] - v[0] * n[1]]
}

impl FarField {
    /// |r E|², V².
    pub fn magnitude_squared(&self) -> f64 {
        self.e_theta.norm_sqr() + self.e_phi.norm_sqr()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn c(re: f64, im: f64) -> Complex64 {
        Complex64::new(re, im)
    }

    /// Gauss–Legendre points and weights on [−1, 1], by Newton's method on the three-term
    /// recurrence of Pₙ (G. H. Golub, J. H. Welsch, "Calculation of Gauss quadrature rules",
    /// Math. Comp. 23:221–230, 1969, give the same nodes as eigenvalues).
    fn gauss(n: usize) -> Vec<(f64, f64)> {
        let legendre = |t: f64| {
            let (mut p0, mut p1) = (1.0, t);
            for k in 2..=n {
                let p2 = ((2 * k - 1) as f64 * t * p1 - (k - 1) as f64 * p0) / k as f64;
                (p0, p1) = (p1, p2);
            }
            (p1, n as f64 * (t * p1 - p0) / (t * t - 1.0))
        };
        (0..n)
            .map(|i| {
                let mut t = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
                for _ in 0..50 {
                    let (p, dp) = legendre(t);
                    t -= p / dp;
                }
                let (_, dp) = legendre(t);
                (t, 2.0 / ((1.0 - t * t) * dp * dp))
            })
            .collect()
    }

    /// The exact field of a Hertzian dipole of moment `il` (A·m) along ẑ at `at` (C. A.
    /// Balanis, *Antenna Theory*, 4th ed., eqs. 4-8a to 4-10c) sampled on a sphere of `radius`
    /// round it: Gauss–Legendre in cos θ, equal steps in φ.
    fn dipole_on_a_sphere(il: f64, hz: f64, at: Vec3, radius: f64, centre: Vec3) -> Huygens {
        let k = 2.0 * PI * hz / SPEED_OF_LIGHT;
        let eta = FREE_SPACE_IMPEDANCE;
        let kr = c(0.0, k * radius);
        let wave = Complex64::from_polar(1.0, -k * radius);
        let turns = 48;
        let samples = gauss(24)
            .into_iter()
            .flat_map(|(mu, w)| (0..turns).map(move |i| (mu, w, 2.0 * PI * i as f64 / turns as f64)))
            .map(|(mu, w, phi)| {
                let theta = mu.acos();
                let [r, th, ph] = spherical_axes(theta, phi);
                let (st, ct) = theta.sin_cos();
                let er = eta * il * ct / (2.0 * PI * radius * radius) * (1.0 + 1.0 / kr) * wave;
                let et = c(0.0, eta * k * il * st / (4.0 * PI * radius)) * (1.0 + 1.0 / kr - 1.0 / (k * radius).powi(2)) * wave;
                let hp = c(0.0, k * il * st / (4.0 * PI * radius)) * (1.0 + 1.0 / kr) * wave;
                Sample {
                    point: [at[0] + radius * r[0], at[1] + radius * r[1], at[2] + radius * r[2]],
                    weight: w * 2.0 * PI / turns as f64 * radius * radius,
                    normal: r,
                    e: [0, 1, 2].map(|i| er * r[i] + et * th[i]),
                    h: ph.map(|x| hp * x),
                }
            })
            .collect::<Vec<_>>();
        Huygens::new(hz, centre, &samples).unwrap()
    }

    /// The relative bound of these sums: N terms summed err by at most about N·ε times the
    /// terms' absolute sum (N. J. Higham, *Accuracy and Stability of Numerical Algorithms*,
    /// 2nd ed., SIAM 2002, §4.2), each term carries a few roundings of its own, and a sphere a
    /// sixth of a wavelength in radius (kr = π/3) makes the terms exceed the result by at most
    /// 1 + 1/kr + 1/(kr)² < 3; 32 N ε covers both. The quadrature itself errs far less: the
    /// integrands are polynomials of degree 2 in cos θ (the power) or entire with kr ≈ 1 (the
    /// far field), on 24 Gauss points and 48 steps of φ.
    fn bound(h: &Huygens) -> f64 {
        32.0 * h.currents.len() as f64 * f64::EPSILON
    }

    #[test]
    fn a_surface_round_a_dipole_radiates_the_dipoles_field() {
        // Its far field jη₀k Il sin θ/(4π) along θ̂ and none along φ̂, its power
        // η₀(k Il)²/(12π) and its directivity 3/2 sin²θ (Balanis, Antenna Theory, §4.2).
        let (il, hz) = (2e-3, 3e9);
        let k = 2.0 * PI * hz / SPEED_OF_LIGHT;
        let at = [0.01, -0.02, 0.03];
        let s = dipole_on_a_sphere(il, hz, at, SPEED_OF_LIGHT / hz / 6.0, at);
        let tol = bound(&s);
        let power = FREE_SPACE_IMPEDANCE * (k * il).powi(2) / (12.0 * PI);
        assert!((s.power() / power - 1.0).abs() < tol, "{} {power}", s.power());
        let peak = FREE_SPACE_IMPEDANCE * k * il / (4.0 * PI);
        for (theta, phi) in [(PI / 2.0, 0.0), (1.0, 2.0), (2.5, -1.0), (0.0, 0.3)] {
            let f = s.far_field(theta, phi).unwrap();
            let want = c(0.0, peak * theta.sin());
            assert!((f.e_theta - want).norm() < tol * peak && f.e_phi.norm() < tol * peak, "{f:?} {want}");
            assert!((s.directivity(theta, phi).unwrap() - 1.5 * theta.sin().powi(2)).abs() < 4.0 * tol);
        }
        // Referred to another point the far field turns by e^{jk r̂·(at − centre)}; the power
        // does not change.
        let moved = dipole_on_a_sphere(il, hz, at, SPEED_OF_LIGHT / hz / 6.0, [0.0; 3]);
        let [r, _, _] = spherical_axes(1.0, 2.0);
        let turn = Complex64::from_polar(1.0, k * dot(r, at));
        let (a, b) = (moved.far_field(1.0, 2.0).unwrap(), s.far_field(1.0, 2.0).unwrap());
        assert!((a.e_theta - b.e_theta * turn).norm() < 2.0 * tol * peak);
        assert!((moved.power() / power - 1.0).abs() < tol);
    }

    #[test]
    fn hostile_surfaces_are_refused() {
        let good = Sample { point: [0.0; 3], weight: 1.0, normal: [0.0, 0.0, 2.0], e: [c(1.0, 0.0); 3], h: [c(0.0, 1.0); 3] };
        // The normal is made a unit vector.
        let h = Huygens::new(1e9, [0.0; 3], &[good]).unwrap();
        let unit = Huygens::new(1e9, [0.0; 3], &[Sample { normal: [0.0, 0.0, 1.0], ..good }]).unwrap();
        assert_eq!(h, unit);
        for hz in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::MAX] {
            assert!(Huygens::new(hz, [0.0; 3], &[good]).is_err(), "{hz}");
        }
        assert!(Huygens::new(1e9, [f64::NAN, 0.0, 0.0], &[good]).is_err());
        let bad = [
            Sample { normal: [0.0; 3], ..good },
            Sample { normal: [f64::MIN_POSITIVE * 1e-10, 0.0, 0.0], ..good },
            Sample { weight: -1.0, ..good },
            Sample { weight: f64::NAN, ..good },
            Sample { point: [f64::INFINITY, 0.0, 0.0], ..good },
            Sample { e: [c(f64::NAN, 0.0); 3], ..good },
            Sample { h: [c(0.0, f64::INFINITY); 3], ..good },
        ];
        for s in bad {
            assert!(Huygens::new(1e9, [0.0; 3], &[good, s]).is_err(), "{s:?}");
        }
        assert!(h.far_field(f64::NAN, 0.0).is_err() && h.far_field(0.0, f64::INFINITY).is_err());
        // Fields whose sums overflow, and a surface with no power out.
        let huge = Sample { e: [c(f64::MAX, 0.0); 3], h: [c(f64::MAX, 0.0); 3], ..good };
        let h = Huygens::new(1e9, [0.0; 3], &[huge, huge]).unwrap();
        assert!(h.far_field(0.3, 0.2).is_err() && h.directivity(0.3, 0.2).is_err());
        // A small area under fields whose bare product overflows: the power of its flux.
        let small = Sample {
            weight: 1e-20,
            normal: [0.0, 0.0, 1.0],
            e: [c(1e160, 0.0), c(0.0, 0.0), c(0.0, 0.0)],
            h: [c(0.0, 0.0), c(1e160, 0.0), c(0.0, 0.0)],
            ..good
        };
        let p = Huygens::new(1e9, [0.0; 3], &[small]).unwrap().power();
        assert!((p / 5e299 - 1.0).abs() < 1e-14, "{p}");
        // A unit area whose fields' product overflows before its half: about 1e308 W.
        let unit = Sample { weight: 1.0, e: [c(1e154, 0.0), c(0.0, 0.0), c(0.0, 0.0)], h: [c(0.0, 0.0), c(2e154, 0.0), c(0.0, 0.0)], ..small };
        let p = Huygens::new(1e9, [0.0; 3], &[unit]).unwrap().power();
        assert!((p / 1e308 - 1.0).abs() < 1e-14, "{p}");
        // The smallest weight there is, under fields of 1e160: about 2.47e-4 W, not none.
        let least = Sample { weight: f64::from_bits(1), ..small };
        let p = Huygens::new(1e9, [0.0; 3], &[least]).unwrap().power();
        assert!((p / (f64::from_bits(1) * 1e160 * 1e160 * 0.5) - 1.0).abs() < 1e-12, "{p}");
        let empty = Huygens::new(1e9, [0.0; 3], &[]).unwrap();
        assert_eq!(empty.power(), 0.0);
        assert!(empty.directivity(0.3, 0.2).is_err());
    }
}
