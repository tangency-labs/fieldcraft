//! The illustrative cycle of a plot: how a linear static result, a mode or a harmonic response
//! moves when it plays. The app's Animate and `results.export.animation` draw the same cycle.
//!
//! A point of the cycle is an angle θ (radians, one cycle is 2π):
//! - a linear static step's load factor goes 0 → 1 → 0 as ½ (1 − cos θ): the solution is
//!   proportional to the load, so every factor is a solution of its own;
//! - a mode's amplitude swings through ±1 as sin θ (its size is arbitrary);
//! - a harmonic step moves as X cos θ − Y sin θ, θ = ωt.
//!
//! None of them is a time. A step with recorded frames (nonlinear, explicit, flow) has no cycle:
//! its states between two frames are not known.

use super::{Field, Kind, Pick, harmonic};
use crate::StepResult;

/// What the points of a step's cycle are.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Cycle {
    /// The load factor of a linear static step.
    Load,
    /// The amplitude of a mode shape.
    Mode,
    /// The phase of a harmonic response.
    Phase,
}

/// The cycle `result` plays, if it has one.
pub fn cycle(result: &StepResult) -> Option<Cycle> {
    match result.kind() {
        Kind::Static(r) if r.nonlinear.is_none() => Some(Cycle::Load),
        Kind::Frequency(_) | Kind::Buckling(_) => Some(Cycle::Mode),
        Kind::Harmonic(_) => Some(Cycle::Phase),
        Kind::Static(_)
        | Kind::Explicit(_)
        | Kind::Fluid(_)
        | Kind::FluidFv(_)
        | Kind::Heat(_)
        | Kind::Cavity(_)
        | Kind::Magnetostatic(_)
        | Kind::Driven(_) => None,
    }
}

impl Cycle {
    /// The multiplier of the shape at `angle` (of a harmonic step's real part X).
    pub fn factor(self, angle: f64) -> f64 {
        match self {
            Cycle::Load => 0.5 * (1.0 - libm::cos(angle)),
            Cycle::Mode => libm::sin(angle),
            Cycle::Phase => libm::cos(angle),
        }
    }

    /// The angles where the shape is furthest from the undeformed one, each way: together they
    /// bound what a camera has to hold.
    pub fn extremes(self) -> &'static [f64] {
        use std::f64::consts::{FRAC_PI_2, PI};
        match self {
            // The undeformed shape (0) is part of the swing too: a compressed bar's zero-load tip can lie outside the loaded one.
            Cycle::Load => &[0.0, PI],
            Cycle::Mode => &[FRAC_PI_2, 3.0 * FRAC_PI_2],
            Cycle::Phase => &[0.0, FRAC_PI_2, PI, 3.0 * FRAC_PI_2],
        }
    }
}

/// The multiplier of the deformed shape at `angle` of the cycle; 1 at rest and for a step without
/// a cycle, whose frames are drawn as they are.
pub fn swing(result: &StepResult, angle: Option<f64>) -> f64 {
    angle.and_then(|a| cycle(result).map(|c| c.factor(a))).unwrap_or(1.0)
}

/// The load or mode amplitude at `angle`: only linear static and modal plots interpolate a solved
/// field. A harmonic step's contours (its amplitudes, phases and parts) stay as solved while its
/// shape goes round the cycle.
pub fn amplitude(result: &StepResult, angle: Option<f64>) -> Option<f64> {
    let c = cycle(result).filter(|c| *c != Cycle::Phase)?;
    angle.map(|a| c.factor(a))
}

/// The part of a harmonic response a quarter cycle behind, Y, and its multiplier −sin θ; empty
/// for every other step and at rest.
pub fn lagging(result: &StepResult, pick: Pick, angle: Option<f64>) -> (&[[f64; 3]], f64) {
    match (result.kind(), angle) {
        (Kind::Harmonic(h), Some(a)) => (harmonic::frame(h, pick).map(|f| f.displacement_imag.as_slice()).unwrap_or(&[]), -libm::sin(a)),
        _ => (&[], 0.0),
    }
}

/// Whether the cycle multiplies `field`'s values, as it does the load: not a temperature, and not
/// a safety factor or a fatigue field, which assess the solved load (and its assessed history),
/// not the illustrative swing (a safety factor of 1.5 would read 0.75 halfway).
fn proportional(field: Field) -> bool {
    !field.is_thermal() && field != Field::SafetyFactor && !field.is_fatigue()
}

/// A magnitude stays nonnegative when a mode swings through its negative shape.
fn magnitude(field: Field) -> bool {
    matches!(field, Field::Displacement | Field::VonMises)
}

/// The multiplier of `field`'s values at `angle`; `None` where the cycle leaves them as solved.
pub fn multiplier(result: &StepResult, field: Field, angle: Option<f64>) -> Option<f64> {
    let factor = amplitude(result, angle).filter(|_| proportional(field))?;
    Some(if magnitude(field) { factor.abs() } else { factor })
}

/// One colour scale for the whole cycle of a field whose solved values run from `min` to `max`:
/// rescaling each picture to its own extremes would make a growing stress look constant. `None`
/// where the cycle leaves the field as solved.
pub fn legend(result: &StepResult, field: Field, min: f64, max: f64) -> Option<(f64, f64)> {
    let c = cycle(result).filter(|c| *c != Cycle::Phase && proportional(field))?;
    Some(if c == Cycle::Mode && !magnitude(field) {
        let peak = min.abs().max(max.abs());
        (-peak, peak)
    } else {
        (min.min(0.0), max.max(0.0))
    })
}

#[cfg(test)]
mod tests {
    use std::f64::consts::{FRAC_PI_2, PI};

    use serde_json::json;

    use super::*;
    use crate::Session;

    fn solved() -> Session {
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.execute(
            "model.step.create",
            &json!({"name": "Shake", "procedure": {"type": "harmonic", "start_hz": 0.01, "stop_hz": 0.01, "points": 1,
                "damping": {"structural": 0.02}}, "boundary_conditions": ["clamp"], "loads": ["push"]}),
        )
        .unwrap();
        s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        s.execute("solve.harmonic", &json!({"step": "Shake"})).unwrap();
        s
    }

    #[test]
    fn a_harmonic_step_goes_round_its_phase_and_keeps_its_contours() {
        let s = solved();
        let result = s.latest_result("Shake").unwrap().0;
        assert_eq!(cycle(result), Some(Cycle::Phase));
        assert_eq!((swing(result, Some(0.0)), swing(result, Some(PI)), swing(result, None)), (1.0, -1.0, 1.0));
        let (imag, sine) = lagging(result, Pick::default(), Some(FRAC_PI_2));
        assert_eq!(sine, -1.0);
        assert!(imag.iter().flatten().any(|y| *y != 0.0), "the damped response lags");
        assert!(lagging(result, Pick::default(), None).0.is_empty());
        assert_eq!(multiplier(result, Field::Displacement, Some(PI)), None);
        assert_eq!(legend(result, Field::Displacement, 1.0, 2.0), None);
    }

    /// Magnitudes stay positive, components reverse, and a temperature or an assessment is no
    /// multiple of the load.
    #[test]
    fn proportional_fields_follow_the_cycle_and_the_others_do_not() {
        let s = solved();
        let (bend, modes) = (s.latest_result("Bend").unwrap().0, s.latest_result("Modes").unwrap().0);
        let down = Some(3.0 * FRAC_PI_2);
        assert_eq!(multiplier(modes, Field::Displacement, down), Some(1.0));
        assert_eq!(multiplier(modes, Field::DisplacementZ, down), Some(-1.0));
        assert_eq!(legend(modes, Field::DisplacementZ, -1.0, 3.0), Some((-3.0, 3.0)));
        assert_eq!(legend(modes, Field::Displacement, 1.0, 3.0), Some((0.0, 3.0)));
        assert_eq!(legend(bend, Field::StressXx, 1.0, 3.0), Some((0.0, 3.0)));
        for field in [Field::Temperature, Field::SafetyFactor, Field::FatigueLogLife] {
            assert_eq!((multiplier(bend, field, Some(0.0)), legend(bend, field, 1.0, 3.0)), (None, None), "{field:?}");
        }
        assert_eq!(multiplier(bend, Field::VonMises, None), None, "at rest a field is as solved");
    }
}
