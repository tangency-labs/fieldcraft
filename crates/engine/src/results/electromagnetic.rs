//! The electromagnetic results a step draws: a cavity mode's electric field
//! ([`fieldcraft_solver::CavityResult`]), its magnitude or one component, at the nodes.
//!
//! The field of a mode has no scale of its own (any multiple of it is the same mode): the solver
//! gives it with its largest |E| equal to 1, so these values have no unit.

use fieldcraft_solver::{CavityResult, MagnetostaticResult};

use super::{Pick, magnitude};
use crate::{EngineError, Result};

/// An electric field quantity at the nodes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ElectricField {
    Magnitude,
    X,
    Y,
    Z,
}

impl ElectricField {
    pub const ALL: [ElectricField; 4] = [ElectricField::Magnitude, ElectricField::X, ElectricField::Y, ElectricField::Z];

    /// The id commands take.
    pub fn id(self) -> &'static str {
        match self {
            ElectricField::Magnitude => "electric_field",
            ElectricField::X => "electric_field_x",
            ElectricField::Y => "electric_field_y",
            ElectricField::Z => "electric_field_z",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            ElectricField::Magnitude => "Electric field magnitude",
            ElectricField::X => "Electric field X",
            ElectricField::Y => "Electric field Y",
            ElectricField::Z => "Electric field Z",
        }
    }

    /// Its value at every node of the cavity result, in the result's node order, for the mode
    /// `pick` shows.
    pub fn values(self, c: &CavityResult, pick: Pick) -> Result<Vec<f64>> {
        let m = pick
            .mode
            .checked_sub(1)
            .and_then(|k| c.modes.get(k))
            .ok_or_else(|| EngineError::Params(format!("step `{}` has modes 1 to {}; there is no mode {}", c.step, c.modes.len(), pick.mode)))?;
        let of = |e: &[f64; 3]| match self {
            ElectricField::Magnitude => magnitude(*e),
            ElectricField::X => e[0],
            ElectricField::Y => e[1],
            ElectricField::Z => e[2],
        };
        Ok(m.field.iter().map(of).collect())
    }
}

/// A magnetostatic quantity at the nodes: \(A_z\) or \(\mathbf{B}\) (docs/rfc/0004-magnetostatics.md).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum MagneticField {
    Potential,
    R,
    Magnitude,
    X,
    Y,
    Z,
}

impl MagneticField {
    pub const ALL: [MagneticField; 6] =
        [MagneticField::Potential, MagneticField::R, MagneticField::Magnitude, MagneticField::X, MagneticField::Y, MagneticField::Z];

    pub fn id(self) -> &'static str {
        match self {
            MagneticField::Potential => "magnetic_potential",
            MagneticField::Magnitude => "magnetic_field",
            MagneticField::R => "magnetic_field_r",
            MagneticField::X => "magnetic_field_x",
            MagneticField::Y => "magnetic_field_y",
            MagneticField::Z => "magnetic_field_z",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            MagneticField::Potential => "Magnetic potential Az",
            MagneticField::Magnitude => "Magnetic field magnitude",
            MagneticField::R => "Radial magnetic field Br",
            MagneticField::X => "Magnetic field X",
            MagneticField::Y => "Magnetic field Y",
            MagneticField::Z => "Magnetic field Z",
        }
    }

    /// Its value at every node of the magnetostatic result, in the result's node order.
    pub fn values(self, r: &MagnetostaticResult) -> Vec<f64> {
        match self {
            MagneticField::Potential => r.potential.clone(),
            MagneticField::Magnitude => r.b.iter().map(|b| magnitude(*b)).collect(),
            MagneticField::R | MagneticField::X => r.b.iter().map(|b| b[0]).collect(),
            MagneticField::Z if r.formulation == fieldcraft_model::MagnetostaticFormulation::AxisymmetricAphi => r.b.iter().map(|b| b[1]).collect(),
            MagneticField::Y => r.b.iter().map(|b| b[1]).collect(),
            MagneticField::Z => r.b.iter().map(|b| b[2]).collect(),
        }
    }
}
