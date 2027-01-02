//! The stress a polymer adds to the fluid it is in: a melt's or a solution's elasticity, as modes that
//! each remember the deformation for a relaxation time λ.
//!
//! A mode has a conformation tensor c, the identity at rest, carried and stretched with the fluid,
//!
//! λ(∂c/∂t + u·∇c − (∇u)ᵀ·c − c·∇u) = −Y(c)(c − I) − α(c − I)²,   Y = 1 + ε tr(c − I) or e^{ε tr(c − I)},
//!
//! ((∇u)_ij = ∂u_j/∂x_i) and the stress τ = (η/λ)(c − I):
//!
//! - α = ε = 0: the upper-convected Maxwell mode, with a Newtonian solvent the Oldroyd-B fluid
//!   (J. G. Oldroyd, *On the formulation of rheological equations of state*, Proc. R. Soc. Lond. A
//!   200:523–541, 1950). Its viscosity does not fall with the shear rate, and it has no bound in a
//!   steady stretching flow at λ ε̇ = ½ and above.
//! - The mobility α, 0 to 1 (½ and below for a stress that rises with the rate): H. Giesekus, *A simple
//!   constitutive equation for polymer fluids based on the concept of deformation-dependent tensorial
//!   mobility*, J. Non-Newtonian Fluid Mech. 11:69–109, 1982.
//! - The extensibility ε, linear (N. Phan-Thien, R. I. Tanner, *A new constitutive equation derived from
//!   network theory*, J. Non-Newtonian Fluid Mech. 2:353–365, 1977) or exponential (N. Phan-Thien, *A
//!   nonlinear network viscoelastic model*, J. Rheol. 22:259–283, 1978), without the slip of their
//!   general form.

use serde::{Deserialize, Serialize};

use crate::{Error, Result, positive};

/// Most modes of a polymer.
pub const MAX_POLYMER_MODES: usize = 8;

/// The largest extensibility parameter ε of a Phan-Thien–Tanner mode.
pub const MAX_ELONGATION: f64 = 10.0;

/// One relaxation mode (the module docs).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PolymerMode {
    /// What the mode adds to the viscosity at rest, η (Pa·s).
    pub viscosity: f64,
    /// λ (s).
    pub relaxation_time: f64,
    /// Giesekus's α.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub mobility: f64,
    /// Phan-Thien and Tanner's ε.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub elongation: f64,
    /// Whether ε acts by its exponential.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub exponential: bool,
}

fn is_zero(v: &f64) -> bool {
    *v == 0.0
}

impl PolymerMode {
    /// The name of its model, for messages.
    pub fn name(&self) -> &'static str {
        if self.mobility > 0.0 {
            "Giesekus"
        } else if self.elongation > 0.0 {
            "Phan-Thien–Tanner"
        } else {
            "Oldroyd-B"
        }
    }

    pub(crate) fn validate(&self) -> Result<()> {
        positive("viscosity of a polymer mode", self.viscosity)?;
        positive("relaxation time of a polymer mode", self.relaxation_time)?;
        if !(0.0..=1.0).contains(&self.mobility) {
            return Err(Error::Invalid(format!("a polymer mode's mobility is from 0 to 1, got {}", self.mobility)));
        }
        if !(0.0..=MAX_ELONGATION).contains(&self.elongation) {
            return Err(Error::Invalid(format!("a polymer mode's elongation is from 0 to {MAX_ELONGATION}, got {}", self.elongation)));
        }
        if self.mobility > 0.0 && self.elongation > 0.0 {
            return Err(Error::Invalid("a polymer mode has a mobility (Giesekus) or an elongation (Phan-Thien–Tanner), not both".into()));
        }
        if self.exponential && self.elongation == 0.0 {
            return Err(Error::Invalid("an exponential polymer mode needs its elongation".into()));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn modes_are_checked_and_named() {
        let maxwell = PolymerMode { viscosity: 1e3, relaxation_time: 0.1, mobility: 0.0, elongation: 0.0, exponential: false };
        let giesekus = PolymerMode { mobility: 0.2, ..maxwell };
        let ptt = PolymerMode { elongation: 0.25, exponential: true, ..maxwell };
        for (m, name) in [(maxwell, "Oldroyd-B"), (giesekus, "Giesekus"), (ptt, "Phan-Thien–Tanner")] {
            m.validate().unwrap();
            assert_eq!(m.name(), name);
        }
        for (bad, says) in [
            (PolymerMode { viscosity: 0.0, ..maxwell }, "viscosity"),
            (PolymerMode { relaxation_time: f64::NAN, ..maxwell }, "relaxation time"),
            (PolymerMode { mobility: 1.1, ..maxwell }, "mobility"),
            (PolymerMode { mobility: f64::NAN, ..maxwell }, "mobility"),
            (PolymerMode { elongation: -0.1, ..maxwell }, "elongation"),
            (PolymerMode { elongation: 0.1, ..giesekus }, "not both"),
            (PolymerMode { exponential: true, ..maxwell }, "exponential"),
        ] {
            let e = bad.validate().unwrap_err().to_string();
            assert!(e.contains(says), "{e}");
        }
        let json = serde_json::to_string(&maxwell).unwrap();
        assert_eq!(json, r#"{"viscosity":1000.0,"relaxation_time":0.1}"#);
        assert_eq!(serde_json::from_str::<PolymerMode>(&json).unwrap(), maxwell);
    }
}
