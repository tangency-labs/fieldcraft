//! The harmonic results a step draws: at one frequency of a harmonic step
//! ([`fieldcraft_solver::HarmonicResult`]), the amplitude, phase and imaginary part of the complex
//! displacement U = X + iY at the nodes. The real part X, the response at phase 0, is what the
//! displacement fields (and the deformed shape) show.
//!
//! A component's amplitude is |U_j| = √(X_j² + Y_j²) and its phase atan2(Y_j, X_j) (radians), so
//! u_j(t) = |U_j| cos(ωt + phase); the amplitude of the whole displacement is √(Σ_j |U_j|²). A
//! component that is zero has no phase: its contour value is 0, and a plot leaves it out.

use fieldcraft_solver::{HarmonicFrame, HarmonicResult};

use super::{Pick, Quantity};
use crate::{EngineError, Result};

/// A harmonic response quantity at the nodes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum HarmonicField {
    /// √(Σ_j |U_j|²), the component amplitudes together: at least the largest displacement
    /// over a cycle, and equal to it when the components move in phase.
    Amplitude,
    AmplitudeX,
    AmplitudeY,
    AmplitudeZ,
    PhaseX,
    PhaseY,
    PhaseZ,
    ImaginaryX,
    ImaginaryY,
    ImaginaryZ,
}

impl HarmonicField {
    pub const ALL: [HarmonicField; 10] = [
        HarmonicField::Amplitude,
        HarmonicField::AmplitudeX,
        HarmonicField::AmplitudeY,
        HarmonicField::AmplitudeZ,
        HarmonicField::PhaseX,
        HarmonicField::PhaseY,
        HarmonicField::PhaseZ,
        HarmonicField::ImaginaryX,
        HarmonicField::ImaginaryY,
        HarmonicField::ImaginaryZ,
    ];

    /// The id commands take.
    pub fn id(self) -> &'static str {
        match self {
            HarmonicField::Amplitude => "amplitude",
            HarmonicField::AmplitudeX => "amplitude_x",
            HarmonicField::AmplitudeY => "amplitude_y",
            HarmonicField::AmplitudeZ => "amplitude_z",
            HarmonicField::PhaseX => "phase_x",
            HarmonicField::PhaseY => "phase_y",
            HarmonicField::PhaseZ => "phase_z",
            HarmonicField::ImaginaryX => "displacement_imag_x",
            HarmonicField::ImaginaryY => "displacement_imag_y",
            HarmonicField::ImaginaryZ => "displacement_imag_z",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            HarmonicField::Amplitude => "Displacement amplitude",
            HarmonicField::AmplitudeX => "Displacement amplitude X",
            HarmonicField::AmplitudeY => "Displacement amplitude Y",
            HarmonicField::AmplitudeZ => "Displacement amplitude Z",
            HarmonicField::PhaseX => "Displacement phase X",
            HarmonicField::PhaseY => "Displacement phase Y",
            HarmonicField::PhaseZ => "Displacement phase Z",
            HarmonicField::ImaginaryX => "Displacement imaginary X",
            HarmonicField::ImaginaryY => "Displacement imaginary Y",
            HarmonicField::ImaginaryZ => "Displacement imaginary Z",
        }
    }

    /// What it measures: a length, or for a phase an angle.
    pub fn quantity(self) -> Quantity {
        match self {
            HarmonicField::PhaseX | HarmonicField::PhaseY | HarmonicField::PhaseZ => Quantity::Angle,
            _ => Quantity::Length,
        }
    }

    /// Whether it is a phase that node `i` of the harmonic result does not have at the frame
    /// `pick` shows: the component is zero there.
    pub fn undefined_at(self, h: &HarmonicResult, pick: Pick, i: usize) -> Result<bool> {
        let c = match self {
            HarmonicField::PhaseX => 0,
            HarmonicField::PhaseY => 1,
            HarmonicField::PhaseZ => 2,
            _ => return Ok(false),
        };
        let f = frame(h, pick)?;
        let part = |v: &[[f64; 3]]| v.get(i).and_then(|v| v.get(c)).copied();
        Ok(part(&f.displacement).zip(part(&f.displacement_imag)).is_some_and(|(re, im)| !fieldcraft_solver::harmonic::phase_defined(re, im)))
    }

    /// Its value at every node of the harmonic result, in the result's node order, at the frame
    /// (frequency) `pick` shows.
    pub fn values(self, h: &HarmonicResult, pick: Pick) -> Result<Vec<f64>> {
        let f = frame(h, pick)?;
        let of = |re: &[f64; 3], im: &[f64; 3]| {
            let component = |c: usize| fieldcraft_solver::harmonic::amplitude_and_phase(re[c], im[c]);
            match self {
                HarmonicField::Amplitude => (0..3).map(|c| re[c] * re[c] + im[c] * im[c]).sum::<f64>().sqrt(),
                HarmonicField::AmplitudeX => component(0).0,
                HarmonicField::AmplitudeY => component(1).0,
                HarmonicField::AmplitudeZ => component(2).0,
                HarmonicField::PhaseX => component(0).1,
                HarmonicField::PhaseY => component(1).1,
                HarmonicField::PhaseZ => component(2).1,
                HarmonicField::ImaginaryX => im[0],
                HarmonicField::ImaginaryY => im[1],
                HarmonicField::ImaginaryZ => im[2],
            }
        };
        Ok(f.displacement.iter().zip(&f.displacement_imag).map(|(re, im)| of(re, im)).collect())
    }
}

/// The frame of a harmonic result `pick` asks for: its frequency, by index from 0 (`None`: the
/// last).
pub fn frame(h: &HarmonicResult, pick: Pick) -> Result<&HarmonicFrame> {
    let last = h.frames.len().checked_sub(1).ok_or_else(|| EngineError::Params(format!("step `{}` has no frequencies", h.step)))?;
    let k = pick.frame.unwrap_or(last);
    h.frames.get(k).ok_or_else(|| EngineError::Params(format!("step `{}` has frequencies 0 to {last}; there is no frame {k}", h.step)))
}
