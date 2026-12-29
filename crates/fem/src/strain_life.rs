//! Strain-life (ε-N) fatigue at a material point: the cycles to crack initiation of a fully
//! reversed, uniaxial total strain, by the Coffin–Manson–Basquin relation
//! ε_a = (σ_f′/E) (2N_f)^b + ε_f′ (2N_f)^c ([`fieldcraft_model::StrainLife`] cites its sources).
//!
//! The strain is the local total strain, elastic plus plastic, as measured or as computed by an
//! elastic-plastic analysis. It is never made from an elastic stress as σ/E: where a notch yields
//! that misses the plastic part. A mean strain or stress is outside the relation.
//!
//! The relation has no closed-form inverse. In x = ln 2N_f both parts are falling exponentials, so
//! their sum falls strictly and one x answers each strain: bisection finds it to the last bit.

use fieldcraft_model::{Fatigue, StrainLife};

use crate::{Error, Result};

/// Relative slack for evaluation roundoff at the curve's ends: `exp` and `powf` are good to about 1e-15 and the
/// exponents times ln 2N_f stay under about 40, so the sum is exact to a few 1e-14 relative.
const ROUNDOFF: f64 = 1e-12; // unit-factors: relative round-off

/// Relative slack for the calibration interval's ends: the bisection resolves the life to about 1e-14 relative.
const CALIBRATION_ROUNDOFF: f64 = 1e-9; // unit-factors: relative round-off

/// Halvings of the bisection: the bracket of about 70 in ln 2N_f is down to adjacent numbers
/// well before.
const MAX_HALVINGS: usize = 128;

/// The life at a strain amplitude.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Initiation {
    /// Cycles to crack initiation N_f.
    pub cycles: f64,
    /// The elastic part of the strain amplitude, (σ_f′/E) (2N_f)^b.
    pub elastic: f64,
    /// The plastic part of the strain amplitude, ε_f′ (2N_f)^c.
    pub plastic: f64,
    /// Whether the life is outside the curve's calibrated interval; `None` when the curve states
    /// none.
    pub extrapolated: Option<bool>,
}

/// The elastic and plastic strain amplitudes at x = ln 2N_f.
fn parts(curve: &StrainLife, x: f64) -> (f64, f64) {
    (curve.elastic_coefficient() * libm::exp(curve.strength_exponent * x), curve.ductility_coefficient * libm::exp(curve.ductility_exponent * x))
}

/// The cycles to initiation at a fully reversed total strain `amplitude` (half the range).
///
/// Refused for an amplitude the curve does not reach between one reversal and
/// [`Fatigue::MAX_CYCLES`]: the life is never clamped to an end.
pub fn initiation(curve: &StrainLife, amplitude: f64) -> Result<Initiation> {
    curve.validate().map_err(|e| Error::Invalid(e.to_string()))?;
    if !(amplitude > 0.0 && amplitude.is_finite()) {
        return Err(Error::Invalid(format!("the strain amplitude must be a positive number, got {amplitude}")));
    }
    let total = |x: f64| {
        let (elastic, plastic) = parts(curve, x);
        elastic + plastic
    };
    let (mut low, mut high) = (0.0, libm::log(2.0 * Fatigue::MAX_CYCLES));
    // The bisection needs the strain to fall with life across the interval. With exponents too small to tell lives apart
    // the sum is flat (to roundoff) and the search would return an end of the interval as a resolved life.
    if !(total(low) > total(high) * (1.0 + ROUNDOFF)) {
        return Err(Error::Invalid(
            "the strain-life curve does not fall with life between 1 and 1e30 reversals: its exponents are too small to tell lives apart".into(),
        ));
    }
    if amplitude > total(low) {
        return Err(Error::Invalid(format!(
            "the strain amplitude {amplitude:e} is above the curve's at one reversal, {:e}: the strain-life relation gives no life there",
            total(low)
        )));
    }
    if amplitude < total(high) * (1.0 - ROUNDOFF) {
        return Err(Error::Invalid(format!(
            "the strain amplitude {amplitude:e} gives a life beyond {:e} cycles, where the strain-life relation means nothing",
            Fatigue::MAX_CYCLES
        )));
    }
    for _ in 0..MAX_HALVINGS {
        let middle = 0.5 * (low + high);
        if middle <= low || middle >= high {
            break;
        }
        if total(middle) >= amplitude {
            low = middle;
        } else {
            high = middle;
        }
    }
    let cycles = 0.5 * libm::exp(low);
    let (elastic, plastic) = parts(curve, low);
    let extrapolated = curve
        .calibrated_cycles
        .map(|[shortest, longest]| cycles < shortest * (1.0 - CALIBRATION_ROUNDOFF) || cycles > longest * (1.0 + CALIBRATION_ROUNDOFF));
    Ok(Initiation { cycles, elastic, plastic, extrapolated })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Synthetic constants in round numbers (not a real material's).
    fn curve() -> StrainLife {
        StrainLife {
            young: 2.0e11,
            strength_coefficient: 1.0e9,
            strength_exponent: -0.1,
            ductility_coefficient: 0.4,
            ductility_exponent: -0.5,
            calibrated_cycles: None,
            source: None,
        }
    }

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol * b.abs()
    }

    /// The curve's own amplitude at the longest life is accepted: the elastic part (0.005) and the
    /// plastic part (0.4) both fall as (2N)^−½, so the total at 1e30 cycles is 0.405 · (2·1e30)^−½,
    /// with about 1e-14 of roundoff, well inside the boundary's slack.
    #[test]
    fn the_longest_life_is_accepted_at_its_own_amplitude() {
        let c = StrainLife {
            young: 2.0e11,
            strength_coefficient: 1.0e9,
            strength_exponent: -0.5,
            ductility_coefficient: 0.4,
            ductility_exponent: -0.5,
            calibrated_cycles: None,
            source: None,
        };
        let r = initiation(&c, 0.405 * libm::pow(2.0e30, -0.5)).unwrap();
        assert!(r.cycles > 0.99 * Fatigue::MAX_CYCLES, "{r:?}");
    }

    /// At 10 000 reversals the parts are 0.005 · 10^(−0.4) and 0.4 / 100.
    #[test]
    fn ten_thousand_reversals_are_five_thousand_cycles() {
        let r = initiation(&curve(), 0.005 * 10f64.powf(-0.4) + 0.004).unwrap();
        assert!(close(r.cycles, 5000.0, 1e-11), "{r:?}");
        assert!(close(r.elastic, 0.001990535853, 1e-9) && close(r.plastic, 0.004, 1e-11), "{r:?}");
        assert_eq!(r.extrapolated, None);
    }

    /// The inverse undoes the relation from half a cycle to very long lives, for strain that is
    /// mostly plastic and mostly elastic alike.
    #[test]
    fn the_inverse_undoes_the_relation_at_every_life() {
        let c = curve();
        for n in [0.5, 1.0, 37.0, 1e3, 2.5e5, 1e9, 1e20, 1e29] {
            let x = 2.0 * n;
            let r = initiation(&c, 0.005 * f64::powf(x, -0.1) + 0.4 * f64::powf(x, -0.5)).unwrap();
            assert!(close(r.cycles, n, 1e-11), "{n}: {r:?}");
        }
    }

    /// Where one part vanishes the inverse is the other's closed form.
    #[test]
    fn each_part_alone_has_its_closed_form() {
        let elastic = StrainLife { ductility_coefficient: 1e-30, ..curve() };
        assert!(close(initiation(&elastic, 0.001).unwrap().cycles, 0.5 * 5f64.powi(10), 1e-11));
        let plastic = StrainLife { strength_coefficient: 1e-15, ..curve() };
        assert!(close(initiation(&plastic, 0.004).unwrap().cycles, 5000.0, 1e-11));
    }

    #[test]
    fn a_life_outside_the_calibration_is_flagged_and_not_clamped() {
        let amplitude = 0.00599053585;
        for (interval, outside) in [([6e3, 2e4], true), ([1e2, 4e3], true), ([1e3, 1e4], false)] {
            let r = initiation(&StrainLife { calibrated_cycles: Some(interval), ..curve() }, amplitude).unwrap();
            assert_eq!(r.extrapolated, Some(outside), "{interval:?}");
            assert!(close(r.cycles, 5000.0, 1e-8), "{r:?}");
        }
    }

    /// The curve's own value at a calibration end is inside it, though the inverse rounds past it.
    #[test]
    fn a_calibration_end_is_not_an_extrapolation() {
        let a = 0.005 * 200f64.powf(-0.1) + 0.4 * 200f64.powf(-0.5);
        let r = initiation(&StrainLife { calibrated_cycles: Some([100.0, 1e6]), ..curve() }, a).unwrap();
        assert_eq!(r.extrapolated, Some(false), "{r:?}");
    }

    #[test]
    fn hostile_strains_and_curves_are_refused() {
        for bad in [0.0, -0.001, f64::NAN, f64::INFINITY, 0.5, 1e-9, 1e300, 5e-324] {
            assert!(initiation(&curve(), bad).is_err(), "{bad}");
        }
        assert!(initiation(&StrainLife { young: 0.0, ..curve() }, 0.005).is_err());
        assert!(initiation(&StrainLife { strength_exponent: 0.0, ductility_exponent: 0.0, ..curve() }, 0.005).is_err());
    }
}
