//! The traction of a bonded interface against its opening (mode I): the cohesive zone model.
//!
//! **The law** is the bilinear one (P. P. Camanho, C. G. Dávila, *Mixed-Mode Decohesion Finite
//! Elements for the Simulation of Delamination in Composite Materials*, NASA/TM-2002-211737).
//! The traction rises with the stiffness K to the strength σ_c at the opening δ₀ = σ_c/K, then falls
//! linearly to zero at δ_f = 2 G/σ_c, where the interface has failed and G, the area under the
//! curve, has been spent per area.
//!
//! **Damage does not heal.** The one history variable is the largest opening so far, κ. Up to it
//! the interface unloads and reloads along the secant to the origin, t = (1 − d) K δ, with the
//! damage 1 − d = t(κ)/(K κ), which never decreases because κ does not. The energy dissipated is
//! the area under the curve up to κ less the triangle an unloading gives back,
//! G (κ − δ₀)/(δ_f − δ₀) between δ₀ and δ_f. A closed interface (δ ≤ 0) carries no cohesive
//! traction: contact takes the compression, whatever the damage.

use fieldcraft_model::Cohesive as Law;

use crate::{Error, Result};

/// A bilinear cohesive law in terms of the opening.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cohesive {
    stiffness: f64,
    strength: f64,
    energy: f64,
    /// δ₀, where damage starts.
    pub onset: f64,
    /// δ_f, where the interface has failed.
    pub failure: f64,
}

/// The interface's answer to an opening.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Traction {
    /// The traction that pulls the surfaces together.
    pub value: f64,
    /// Its derivative by the opening (negative while the interface softens).
    pub slope: f64,
    /// The largest opening so far, this one included.
    pub largest: f64,
}

impl Cohesive {
    pub fn from_model(law: &Law) -> Result<Cohesive> {
        law.validate().map_err(|e| Error::Invalid(e.to_string()))?;
        let Law::Bilinear { stiffness, strength, fracture_energy } = *law;
        Ok(Cohesive { stiffness, strength, energy: fracture_energy, onset: strength / stiffness, failure: 2.0 * fracture_energy / strength })
    }

    /// The traction on the curve itself, at an opening never exceeded before.
    fn envelope(&self, opening: f64) -> f64 {
        if opening <= self.onset {
            self.stiffness * opening
        } else if opening < self.failure {
            self.strength * (self.failure - opening) / (self.failure - self.onset)
        } else {
            0.0
        }
    }

    /// The traction at `opening` of an interface whose largest opening was `largest`.
    pub fn traction(&self, opening: f64, largest: f64) -> Traction {
        let reached = largest.max(opening);
        // Along the secant below the largest opening, and on the curve's elastic branch.
        let secant = if reached <= self.onset { self.stiffness } else { self.envelope(reached) / reached };
        if opening < 0.0 {
            return Traction { value: 0.0, slope: 0.0, largest: reached };
        }
        let softening = opening > largest && opening > self.onset;
        let slope = match (softening, opening < self.failure) {
            (false, _) => secant,
            (true, true) => -self.strength / (self.failure - self.onset),
            (true, false) => 0.0,
        };
        Traction { value: secant * opening, slope, largest: reached }
    }

    /// The damage d after a largest opening: 0 intact, 1 failed.
    pub fn damage(&self, largest: f64) -> f64 {
        if largest <= self.onset { 0.0 } else { 1.0 - (self.envelope(largest) / largest) / self.stiffness }
    }

    /// The energy per area dissipated after a largest opening.
    pub fn dissipated(&self, largest: f64) -> f64 {
        self.energy * ((largest - self.onset) / (self.failure - self.onset)).clamp(0.0, 1.0)
    }

    /// Whether the interface has failed after a largest opening.
    pub fn failed(&self, largest: f64) -> bool {
        largest >= self.failure
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 1000 N/mm³, 10 MPa at 0.01 mm, zero at 0.10 mm: 0.5 N/mm.
    fn law() -> Cohesive {
        Cohesive::from_model(&Law::Bilinear { stiffness: 1000.0, strength: 10.0, fracture_energy: 0.5 }).unwrap()
    }

    #[test]
    fn the_curve_peaks_at_the_strength_and_encloses_the_energy() {
        let c = law();
        assert!((c.onset - 0.01).abs() < 1e-15 && (c.failure - 0.1).abs() < 1e-15);
        assert!((c.traction(0.01, 0.0).value - 10.0).abs() < 1e-12);
        assert!((c.traction(0.055, 0.0).value - 5.0).abs() < 1e-12);
        assert_eq!((c.traction(0.1, 0.0).value, c.traction(3.0, 0.0).value), (0.0, 0.0));
        // The trapezoidal rule with points at the corners is exact.
        let n = 100;
        let at = |i: i32| 0.1 * f64::from(i) / f64::from(n);
        let work: f64 = (0..n).map(|i| 0.5 * (c.traction(at(i), 0.0).value + c.traction(at(i + 1), 0.0).value) * (at(i + 1) - at(i))).sum();
        assert!((work - 0.5).abs() < 1e-12, "{work}");
        assert_eq!((c.dissipated(0.01), c.dissipated(0.1), c.damage(0.01), c.damage(0.1)), (0.0, 0.5, 0.0, 1.0));
    }

    #[test]
    fn unloading_follows_the_secant_and_damage_stays() {
        let c = law();
        let peak = c.traction(0.055, 0.0);
        assert_eq!(peak.largest, 0.055);
        let half = c.traction(0.0275, peak.largest);
        assert!((half.value - 2.5).abs() < 1e-12 && half.largest == 0.055, "{half:?}");
        assert!((half.slope - 5.0 / 0.055).abs() < 1e-9);
        // Closed, it carries no cohesive traction and keeps its damage.
        assert_eq!(c.traction(-1.0, 0.055), Traction { value: 0.0, slope: 0.0, largest: 0.055 });
        // Reloaded to the largest opening, it is back on the curve and softens past it.
        assert!((c.traction(0.055, 0.055).value - 5.0).abs() < 1e-12);
        assert!(c.traction(0.06, 0.055).slope < 0.0);
        // The work of an excursion to 0.055 less what unloading gives back.
        let spent = 0.5 * 10.0 * 0.01 + 0.5 * (10.0 + 5.0) * 0.045 - 0.5 * 5.0 * 0.055;
        assert!((c.dissipated(0.055) - spent).abs() < 1e-12);
        let mut last = 0.0;
        for i in 0..=200 {
            let d = c.damage(0.001 * f64::from(i));
            assert!(d >= last && d <= 1.0, "{i}: {d} after {last}");
            last = d;
        }
    }

    #[test]
    fn the_slope_is_the_derivative() {
        let c = law();
        for (opening, largest) in [(0.005, 0.0), (0.03, 0.0), (0.02, 0.05), (0.07, 0.05), (0.2, 0.05), (0.05, 0.2)] {
            let h = 1e-7;
            let numeric = (c.traction(opening + h, largest).value - c.traction(opening - h, largest).value) / (2.0 * h);
            assert!((c.traction(opening, largest).slope - numeric).abs() < 1e-4 * 1000.0, "{opening} after {largest}");
        }
    }
}
