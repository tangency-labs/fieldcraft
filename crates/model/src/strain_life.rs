//! Strain-life (ε-N) fatigue data of a material: the Coffin–Manson–Basquin curve of fully reversed,
//! uniaxial, strain-controlled tests. Evaluated by `fieldcraft_fem::strain_life`.
//!
//! ε_a = (σ_f′/E) (2N_f)^b + ε_f′ (2N_f)^c, the total strain *amplitude* (half the range) against
//! *reversals* 2N_f (two in a cycle): the elastic part is O. H. Basquin, *The exponential law of
//! endurance tests*, Proc. ASTM 10 (1910) 625–630; the plastic part L. F. Coffin, *A study of the
//! effects of cyclic thermal stresses on a ductile metal*, Trans. ASME 76 (1954) 931–950, and
//! S. S. Manson, *Behavior of materials under conditions of thermal stress*, NACA TN 2933 (1953);
//! their sum as in N. E. Dowling, *Mechanical Behavior of Materials*, 4th ed., Pearson, 2013,
//! chapter 14.

use serde::{Deserialize, Serialize};

use crate::{Error, Fatigue, Result, positive};

/// The Coffin–Manson–Basquin curve of a material, with the modulus it was fitted with, where it
/// comes from and the lives it was fitted over. The data is the user's: FieldCraft ships none.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StrainLife {
    /// Young's modulus E of the elastic part: the curve's own, not taken from the material's
    /// elastic constants, so that changing those never moves a fitted curve.
    pub young: f64,
    /// Fatigue strength coefficient σ_f′ (a true stress amplitude, at one reversal).
    pub strength_coefficient: f64,
    /// Fatigue strength exponent b.
    pub strength_exponent: f64,
    /// Fatigue ductility coefficient ε_f′ (a true plastic strain amplitude, at one reversal).
    pub ductility_coefficient: f64,
    /// Fatigue ductility exponent c.
    pub ductility_exponent: f64,
    /// The shortest and longest life of the tests behind the curve, in cycles. A life outside it
    /// is an extrapolation.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub calibrated_cycles: Option<[f64; 2]>,
    /// Where the data comes from.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
}

impl StrainLife {
    /// The longest `source`, in characters.
    pub const MAX_SOURCE: usize = 1000;

    /// The elastic part's coefficient σ_f′/E: its strain amplitude at one reversal.
    pub fn elastic_coefficient(&self) -> f64 {
        self.strength_coefficient / self.young
    }

    pub fn validate(&self) -> Result<()> {
        positive("the modulus E of the strain-life curve", self.young)?;
        positive("the fatigue strength coefficient σ_f′", self.strength_coefficient)?;
        positive("the fatigue ductility coefficient ε_f′", self.ductility_coefficient)?;
        // Both parts must fall with life: a constant part leaves no life to find below it.
        for (what, v) in [("fatigue strength exponent b", self.strength_exponent), ("fatigue ductility exponent c", self.ductility_exponent)] {
            if !(v > -1.0 && v < 0.0) {
                return Err(Error::Invalid(format!("the {what} must be between -1 and 0 (the strain falls as the life grows), got {v}")));
            }
        }
        positive("the strain amplitude at one reversal, σ_f′/E + ε_f′,", self.elastic_coefficient() + self.ductility_coefficient)?;
        positive("the elastic strain amplitude at one reversal, σ_f′/E,", self.elastic_coefficient())?;
        if let Some([shortest, longest]) = self.calibrated_cycles {
            let lives = 0.5..=Fatigue::MAX_CYCLES;
            if !(lives.contains(&shortest) && lives.contains(&longest) && shortest < longest) {
                return Err(Error::Invalid(format!(
                    "the calibrated interval must be two rising lives from 0.5 cycles (one reversal) to {:e}, got {shortest} to {longest}",
                    Fatigue::MAX_CYCLES
                )));
            }
        }
        if let Some(source) = &self.source
            && source.chars().count() > Self::MAX_SOURCE
        {
            return Err(Error::Invalid(format!("the source is longer than {} characters", Self::MAX_SOURCE)));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Elastic, Material, Model};

    fn curve() -> StrainLife {
        StrainLife {
            young: 2.0e11,
            strength_coefficient: 1.0e9,
            strength_exponent: -0.1,
            ductility_coefficient: 0.4,
            ductility_exponent: -0.5,
            calibrated_cycles: Some([1e2, 1e6]),
            source: Some("synthetic".into()),
        }
    }

    fn steel(strain_life: Option<StrainLife>) -> Material {
        Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), strain_life, ..Material::default() }
    }

    #[test]
    fn strain_life_data_round_trips_and_a_material_without_it_reads_as_before() {
        let m = steel(Some(curve()));
        m.validate().unwrap();
        let json = serde_json::to_value(&m).unwrap();
        assert_eq!(serde_json::from_value::<Material>(json).unwrap(), m);
        assert!(serde_json::to_value(steel(None)).unwrap().get("strain_life").is_none());
    }

    #[test]
    fn hostile_strain_life_data_is_refused() {
        let good = curve();
        let mut model = Model::default();
        for bad in [
            StrainLife { young: 0.0, ..good.clone() },
            StrainLife { young: -2e11, ..good.clone() },
            StrainLife { young: f64::NAN, ..good.clone() },
            // σ_f′/E overflows, or vanishes.
            StrainLife { young: 1e-300, strength_coefficient: 1e300, ..good.clone() },
            StrainLife { young: 1e300, strength_coefficient: 1e-300, ..good.clone() },
            StrainLife { strength_coefficient: 0.0, ..good.clone() },
            StrainLife { strength_coefficient: f64::INFINITY, ..good.clone() },
            StrainLife { ductility_coefficient: -0.4, ..good.clone() },
            StrainLife { strength_exponent: 0.0, ..good.clone() },
            StrainLife { strength_exponent: 0.1, ..good.clone() },
            StrainLife { ductility_exponent: -1.0, ..good.clone() },
            StrainLife { ductility_exponent: f64::NAN, ..good.clone() },
            // Both zero: the strain says nothing about the life.
            StrainLife { strength_exponent: 0.0, ductility_exponent: 0.0, ..good.clone() },
            StrainLife { calibrated_cycles: Some([1e6, 1e2]), ..good.clone() },
            StrainLife { calibrated_cycles: Some([1e2, 1e2]), ..good.clone() },
            StrainLife { calibrated_cycles: Some([0.0, 1e2]), ..good.clone() },
            StrainLife { calibrated_cycles: Some([1e2, f64::INFINITY]), ..good.clone() },
            StrainLife { source: Some("x".repeat(StrainLife::MAX_SOURCE + 1)), ..good.clone() },
        ] {
            let e = model.add_material("Bad", steel(Some(bad.clone()))).unwrap_err().to_string();
            assert!(e.contains("strain_life"), "{bad:?}: {e}");
        }
        assert!(model.materials().is_empty());
    }

    /// No solver reads the curve: a step's inputs, and so whether its result is current, do not
    /// change with it.
    #[test]
    fn strain_life_data_is_not_a_step_input() {
        let mut m = Model::default();
        m.add_material("Steel", steel(None)).unwrap();
        m.add_step(crate::Step::new("Load", crate::Procedure::Static {}), None).unwrap();
        let before = serde_json::to_string(&m.step_inputs("Load").unwrap()).unwrap();
        m.replace_material("Steel", steel(Some(curve()))).unwrap();
        assert_eq!(serde_json::to_string(&m.step_inputs("Load").unwrap()).unwrap(), before);
    }
}
