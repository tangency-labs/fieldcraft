//! The magnetic field of thin circular coils in vacuum, in closed form.
//!
//! A loop of radius a with the current I, at the distance ρ from its axis and z from its plane, has
//! (J. D. Jackson, *Classical Electrodynamics*, 3rd ed., Wiley 1999, §5.5; the components as J. Simpson,
//! J. Lane, C. Immer, R. Youngquist, *Simple Analytic Expressions for the Magnetic Field of a Circular
//! Current Loop*, NASA/TM-2013-217919, 2001)
//!
//! B_ρ = μ₀I z/(2π α²β ρ) [(a² + ρ² + z²) E − α² K],   B_z = μ₀I/(2π α²β) [(a² − ρ² − z²) E + α² K],
//!
//! with α² = (a − ρ)² + z², β² = (a + ρ)² + z² and the complete elliptic integrals K and E of the
//! parameter 1 − α²/β², by the arithmetic–geometric mean (M. Abramowitz, I. A. Stegun, *Handbook of
//! Mathematical Functions*, 1964, §17.6).

use fieldcraft_model::VACUUM_PERMEABILITY;

use crate::{Error, Result};

/// Near the axis, as a share of the radius, where B_ρ's two terms cancel and its series is as good:
/// both are off by about 1e-8 here.
const NEAR_AXIS: f64 = 1e-4;

/// Within this share of the radius of the wire the field, infinite on a thin one, is taken as 0.
const ON_WIRE: f64 = 1e-6; // unit-factors: a share of the radius, not a conversion

/// A thin circular coil.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Coil {
    pub center: [f64; 3],
    /// A unit vector; the current turns about it by the right-hand rule.
    axis: [f64; 3],
    radius: f64,
    /// The current times the turns, A.
    current: f64,
}

impl Coil {
    pub fn new(center: [f64; 3], axis: [f64; 3], radius: f64, current: f64) -> Result<Coil> {
        let size = axis.iter().map(|a| a * a).sum::<f64>().sqrt();
        if !(size.is_finite() && size > 0.0) {
            return Err(Error::Invalid("a coil's axis must have a direction".into()));
        }
        if !(radius.is_finite() && radius > 0.0) {
            return Err(Error::Invalid(format!("a coil's radius must be positive, got {radius} m")));
        }
        if !(current.is_finite() && center.iter().all(|c| c.is_finite())) {
            return Err(Error::Invalid("a coil's centre and current must be finite".into()));
        }
        Ok(Coil { center, axis: axis.map(|a| a / size), radius, current })
    }

    /// B at a point, T.
    pub fn field(&self, at: [f64; 3]) -> [f64; 3] {
        let away = [0, 1, 2].map(|c| at[c] - self.center[c]);
        let z: f64 = away.iter().zip(self.axis).map(|(d, n)| d * n).sum();
        let out = [0, 1, 2].map(|c| away[c] - z * self.axis[c]);
        let rho = out.iter().map(|x| x * x).sum::<f64>().sqrt();
        let a = self.radius;
        let near = (a - rho) * (a - rho) + z * z;
        if near < (ON_WIRE * a) * (ON_WIRE * a) {
            return [0.0; 3];
        }
        let far = (a + rho) * (a + rho) + z * z;
        let beta = far.sqrt();
        let (k, e) = elliptic(near / far);
        let scale = VACUUM_PERMEABILITY * self.current / (2.0 * std::f64::consts::PI * near * beta);
        let along = scale * ((a * a - rho * rho - z * z) * e + near * k);
        // B_ρ/ρ, finite on the axis: −½ dB_z/dz there.
        let outwards = if rho < NEAR_AXIS * a {
            let s = a * a + z * z;
            0.75 * VACUUM_PERMEABILITY * self.current * a * a * z / (s * s * s.sqrt())
        } else {
            scale * z / (rho * rho) * ((a * a + rho * rho + z * z) * e - near * k)
        };
        [0, 1, 2].map(|c| along * self.axis[c] + outwards * out[c])
    }
}

/// K and E of the parameter 1 − `complement`, `complement` above 0 and at most 1.
fn elliptic(complement: f64) -> (f64, f64) {
    let (mut a, mut b) = (1.0, complement.sqrt());
    let (mut sum, mut weight) = (0.5 * (1.0 - complement), 0.5);
    // The difference squares itself at each turn; 40 are far more than any needs.
    for _ in 0..40 {
        let c = 0.5 * (a - b);
        if c.abs() <= f64::EPSILON * a {
            break;
        }
        (a, b) = (0.5 * (a + b), (a * b).sqrt());
        weight *= 2.0;
        sum += weight * c * c;
    }
    let k = std::f64::consts::PI / (a + b);
    (k, k * (1.0 - sum))
}

#[cfg(test)]
mod tests {
    use std::f64::consts::FRAC_PI_2;

    use super::*;

    #[test]
    fn the_elliptic_integrals_have_their_tabled_values() {
        // Abramowitz and Stegun, table 17.1, at m = 0, 0.5 and 0.99.
        for (m, k, e) in [(0.0, FRAC_PI_2, FRAC_PI_2), (0.5, 1.854_074_677_3, 1.350_643_881_0), (0.99, 3.695_637_363_0, 1.015_993_545_0)] {
            let (got_k, got_e) = elliptic(1.0 - m);
            assert!((got_k - k).abs() < 1e-9 && (got_e - e).abs() < 1e-9, "{m}: {got_k} {got_e}");
        }
    }

    /// Against the Biot–Savart sum over the loop, turned and moved; and on the axis in closed form.
    #[test]
    fn a_loop_has_biot_and_savarts_field() {
        let (center, radius, current) = ([0.1, -0.2, 0.3], 0.05, 7.0);
        let axis = [2.0 / 3.0, -1.0 / 3.0, 2.0 / 3.0];
        let coil = Coil::new(center, [2.0, -1.0, 2.0], radius, current).unwrap();
        // Two directions across the axis: u × v = axis.
        let u = [1.0 / 3.0, -2.0 / 3.0, -2.0 / 3.0];
        let cross = |a: [f64; 3], b: [f64; 3]| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
        let v = cross(axis, u);
        let sum = |at: [f64; 3]| {
            let n = 4000;
            let mut b = [0.0; 3];
            for i in 0..n {
                let (s, c) = (2.0 * std::f64::consts::PI * i as f64 / n as f64).sin_cos();
                let wire = [0, 1, 2].map(|k| center[k] + radius * (c * u[k] + s * v[k]));
                let along = [0, 1, 2].map(|k| 2.0 * std::f64::consts::PI * radius / n as f64 * (c * v[k] - s * u[k]));
                let d = [0, 1, 2].map(|k| at[k] - wire[k]);
                let size = d.iter().map(|x| x * x).sum::<f64>().sqrt();
                let own = cross(along, d);
                b = [0, 1, 2].map(|k| b[k] + VACUUM_PERMEABILITY / (4.0 * std::f64::consts::PI) * current * own[k] / size.powi(3));
            }
            b
        };
        for [x, y, z] in
            [[0.0, 0.0, 0.02], [1e-6, 0.0, 0.02], [4.9e-6, 0.0, 0.01], [5.1e-6, 0.0, 0.01], [0.02, 0.01, -0.01], [0.04, 0.0, 0.0], [0.09, 0.03, 0.05]]
        {
            let at = [0, 1, 2].map(|k| center[k] + x * u[k] + y * v[k] + z * axis[k]);
            let (got, want) = (coil.field(at), sum(at));
            let size = want.iter().map(|b| b * b).sum::<f64>().sqrt();
            assert!(got.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-7 * size), "{x} {y} {z}: {got:?} vs {want:?}");
        }
        assert_eq!(coil.field([0, 1, 2].map(|k| center[k] + radius * u[k])), [0.0; 3]);
    }

    #[test]
    fn a_coil_is_checked() {
        for (axis, radius, current) in
            [([0.0; 3], 1.0, 1.0), ([f64::NAN, 0.0, 0.0], 1.0, 1.0), ([1.0, 0.0, 0.0], 0.0, 1.0), ([1.0, 0.0, 0.0], 1.0, f64::INFINITY)]
        {
            assert!(Coil::new([0.0; 3], axis, radius, current).is_err());
        }
    }
}
