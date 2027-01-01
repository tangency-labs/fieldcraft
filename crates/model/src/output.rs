//! The output protocol shared by the model, commands, solvers and forms.
//! A declaration belongs to an analysis. Its identifiers are wire names, so
//! introducing a quantity needs no new variant in the command or file format.

use std::borrow::Cow;
use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};

use crate::{Error, Procedure, Result};

/// A stable output ID. Built-in constants also serve existing deck writers.
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(transparent)]
pub struct OutputVariable(Cow<'static, str>);

#[allow(non_upper_case_globals)]
impl OutputVariable {
    pub const Displacement: Self = Self::new("displacement");
    pub const ReactionForce: Self = Self::new("reaction_force");
    pub const Stress: Self = Self::new("stress");
    pub const Strain: Self = Self::new("strain");
    pub const PlasticStrain: Self = Self::new("plastic_strain");
    pub const Temperature: Self = Self::new("temperature");
    pub const HeatFlux: Self = Self::new("heat_flux");
    pub const ElectricField: Self = Self::new("electric_field");
    pub const MagneticPotential: Self = Self::new("magnetic_potential");
    pub const MagneticField: Self = Self::new("magnetic_field");

    pub const ALL: [Self; 4] = [Self::Displacement, Self::ReactionForce, Self::Stress, Self::Strain];

    pub const fn new(id: &'static str) -> Self {
        Self(Cow::Borrowed(id))
    }

    pub fn name(&self) -> &str {
        &self.0
    }

    pub fn computed_by(&self, procedure: &Procedure) -> bool {
        procedure.output_spec().supports(self.name())
    }

    pub fn is_thermal(&self) -> bool {
        self == &Self::Temperature || self == &Self::HeatFlux
    }

    // Preserve the original enum order in the serialized step inputs. Changing
    // it would invalidate the definition hashes of existing saved results.
    fn legacy_order(&self) -> usize {
        const ORDER: &[OutputVariable] = &[
            OutputVariable::Displacement,
            OutputVariable::ReactionForce,
            OutputVariable::Stress,
            OutputVariable::Strain,
            OutputVariable::PlasticStrain,
            OutputVariable::Temperature,
            OutputVariable::HeatFlux,
            OutputVariable::ElectricField,
            OutputVariable::MagneticPotential,
            OutputVariable::MagneticField,
        ];
        ORDER.iter().position(|v| v == self).unwrap_or(ORDER.len())
    }
}

impl Ord for OutputVariable {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.legacy_order().cmp(&other.legacy_order()).then_with(|| self.0.cmp(&other.0))
    }
}

impl PartialOrd for OutputVariable {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

/// A selectable physical quantity, independent of its representations.
#[derive(Debug, Clone, Copy, Serialize)]
pub struct OutputOption {
    pub id: &'static str,
    pub label: &'static str,
    pub default: bool,
}

impl OutputOption {
    pub const fn new(id: &'static str, label: &'static str, default: bool) -> Self {
        Self { id, label, default }
    }

    pub const fn variable(self) -> OutputVariable {
        OutputVariable::new(self.id)
    }

    pub const fn choice(self) -> (&'static str, &'static str) {
        (self.id, self.label)
    }
}

/// The solver's declaration. The form and command schema transport the same
/// labels, defaults and fixed-output description as the step constructor.
#[derive(Debug, Clone, Copy, Default, Serialize)]
pub struct OutputSpec {
    pub options: &'static [OutputOption],
    pub fixed: Option<&'static str>,
}

impl OutputSpec {
    pub const fn new(options: &'static [OutputOption], fixed: Option<&'static str>) -> Self {
        Self { options, fixed }
    }

    pub fn defaults(self) -> BTreeSet<OutputVariable> {
        self.options.iter().filter(|o| o.default).map(|o| o.variable()).collect()
    }

    pub fn supports(self, id: &str) -> bool {
        self.options.iter().any(|o| o.id == id)
    }

    pub fn validate(self, procedure: &str, request: &BTreeSet<OutputVariable>) -> Result<()> {
        if let Some(v) = request.iter().find(|v| !self.supports(v.name())) {
            let choices = self.options.iter().map(|o| o.id).collect::<Vec<_>>().join(", ");
            let choices = if choices.is_empty() { "none" } else { &choices };
            return Err(Error::Invalid(format!("{procedure} does not support output `{}`. Selectable outputs are {choices}", v.name())));
        }
        Ok(())
    }

    /// The one dispatch point for built-in procedures. A new quantity belongs
    /// in the procedure's declaration, with its reader in the solver.
    pub fn for_tag(tag: &str) -> Option<Self> {
        Some(match tag {
            "static" => structural::STATIC,
            "nonlinear_static" => structural::NONLINEAR,
            "frequency" | "buckle" => structural::MODAL,
            "harmonic" => structural::HARMONIC,
            "explicit_dynamic" => structural::EXPLICIT,
            "implicit_dynamic" => structural::IMPLICIT,
            "coupled_temperature_displacement" => structural::COUPLED,
            "fluid" | "fluid_fv" => Self::default(),
            "cavity" | "driven" => ELECTRIC,
            "heat_transfer" => heat::OUTPUT,
            "magnetostatic" => magnetostatic::OUTPUT,
            _ => return None,
        })
    }
}

const ELECTRIC: OutputSpec = OutputSpec::new(&[OutputOption::new("electric_field", "Electric field", true)], None);

pub mod heat {
    use super::{OutputOption, OutputSpec};

    pub const TEMPERATURE: OutputOption = OutputOption::new("temperature", "Temperature", true);
    pub const FLUX: OutputOption = OutputOption::new("heat_flux", "Heat flux", true);
    pub const OUTPUT: OutputSpec = OutputSpec::new(&[TEMPERATURE, FLUX], Some("Final heat reactions and load flows are always kept."));
}

pub mod magnetostatic {
    use super::{OutputOption, OutputSpec};

    pub const POTENTIAL: OutputOption = OutputOption::new("magnetic_potential", "Magnetic potential", true);
    pub const FIELD: OutputOption = OutputOption::new("magnetic_field", "Magnetic field", true);
    pub const OUTPUT: OutputSpec = OutputSpec::new(&[POTENTIAL, FIELD], Some("Body forces and torques are always kept."));
}

mod structural {
    use super::{OutputOption, OutputSpec, heat};

    const MOTION: OutputOption = OutputOption::new("displacement", "Displacement", true);
    const REACTION: OutputOption = OutputOption::new("reaction_force", "Reaction force", true);
    const STRESS: OutputOption = OutputOption::new("stress", "Stress", true);
    const STRAIN: OutputOption = OutputOption::new("strain", "Strain", true);
    const PLASTIC: OutputOption = OutputOption::new("plastic_strain", "Plastic strain", false);
    const OPTIONAL_REACTION: OutputOption = OutputOption { default: false, ..REACTION };
    const OPTIONAL_STRESS: OutputOption = OutputOption { default: false, ..STRESS };
    const OPTIONAL_STRAIN: OutputOption = OutputOption { default: false, ..STRAIN };

    pub const STATIC: OutputSpec = OutputSpec::new(&[MOTION, REACTION, STRESS, STRAIN], None);
    pub const NONLINEAR: OutputSpec = OutputSpec::new(&[MOTION, REACTION, STRESS, STRAIN, PLASTIC], None);
    pub const MODAL: OutputSpec = OutputSpec::new(&[MOTION, OPTIONAL_REACTION, OPTIONAL_STRESS, OPTIONAL_STRAIN], None);
    pub const HARMONIC: OutputSpec = OutputSpec::new(&[MOTION], None);
    pub const EXPLICIT: OutputSpec = OutputSpec::new(&[MOTION, OPTIONAL_REACTION, STRESS, OPTIONAL_STRAIN, PLASTIC], None);
    pub const IMPLICIT: OutputSpec = OutputSpec::new(&[MOTION, OPTIONAL_REACTION, STRESS, OPTIONAL_STRAIN], None);
    pub const COUPLED: OutputSpec = OutputSpec::new(&[MOTION, REACTION, STRESS, STRAIN, heat::TEMPERATURE, heat::FLUX], None);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_new_quantity_needs_only_a_declaration() {
        const SPEC: OutputSpec = OutputSpec::new(&[OutputOption::new("test.energy", "Energy", true)], None);
        let request = SPEC.defaults();
        assert_eq!(serde_json::to_value(&request).unwrap(), serde_json::json!(["test.energy"]));
        let read = serde_json::from_value(serde_json::json!(["test.energy"])).unwrap();
        assert_eq!(request, read);
        assert!(SPEC.validate("test", &read).is_ok());
        assert!(heat::OUTPUT.validate("heat_transfer", &read).is_err());
    }
}
