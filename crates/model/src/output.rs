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
    /// Other physical outputs governed by this choice.
    #[serde(skip_serializing_if = "slice_empty")]
    pub includes: &'static [&'static str],
    /// Solve reply keys that require this quantity.
    #[serde(skip_serializing_if = "slice_empty")]
    pub summaries: &'static [&'static str],
    /// A supported output can still be absent for a particular model or state.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub restriction: Option<&'static str>,
}

fn slice_empty(items: &[&str]) -> bool {
    items.is_empty()
}

impl OutputOption {
    pub const fn new(id: &'static str, label: &'static str, default: bool) -> Self {
        Self { id, label, default, includes: &[], summaries: &[], restriction: None }
    }

    pub const fn restricted_to(self, restriction: &'static str) -> Self {
        Self { restriction: Some(restriction), ..self }
    }

    pub const fn with_members(self, includes: &'static [&'static str]) -> Self {
        Self { includes, ..self }
    }

    pub const fn with_summaries(self, summaries: &'static [&'static str]) -> Self {
        Self { summaries, ..self }
    }

    pub const fn variable(self) -> OutputVariable {
        OutputVariable::new(self.id)
    }

    pub const fn choice(self) -> (&'static str, &'static str) {
        (self.id, self.label)
    }
}

/// A physical output governed by the procedure and its settings.
#[derive(Debug, Clone, Copy, Serialize)]
pub struct FixedOutput {
    pub id: &'static str,
    pub label: &'static str,
}

impl FixedOutput {
    pub const fn new(id: &'static str, label: &'static str) -> Self {
        Self { id, label }
    }
}

/// The solver's declaration. The form and command schema transport the same
/// labels, defaults and fixed outputs as the step constructor.
#[derive(Debug, Clone, Copy, Default, Serialize)]
pub struct OutputSpec {
    pub options: &'static [OutputOption],
    pub fixed: &'static [FixedOutput],
}

impl OutputSpec {
    pub const fn new(options: &'static [OutputOption], fixed: &'static [FixedOutput]) -> Self {
        Self { options, fixed }
    }

    /// The selection controlling a physical output, including a member of a bundle.
    pub fn option(self, id: &str) -> Option<OutputOption> {
        self.options.iter().copied().find(|o| o.id == id || o.includes.contains(&id))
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
            "frequency" => structural::FREQUENCY,
            "buckle" => structural::BUCKLE,
            "harmonic" => structural::HARMONIC,
            "explicit_dynamic" => structural::EXPLICIT,
            "implicit_dynamic" => structural::IMPLICIT,
            "coupled_temperature_displacement" => structural::COUPLED,
            "fluid" => LATTICE,
            "fluid_fv" => FINITE_VOLUME,
            "cavity" => CAVITY,
            "driven" => DRIVEN,
            "heat_transfer" => heat::OUTPUT,
            "magnetostatic" => magnetostatic::OUTPUT,
            _ => return None,
        })
    }
}

const LATTICE: OutputSpec = OutputSpec::new(
    &[],
    &[
        FixedOutput::new("velocity", "Lattice velocity"),
        FixedOutput::new("pressure", "Pressure"),
        FixedOutput::new("wall_forces", "Wall forces"),
        FixedOutput::new("history", "Flow histories"),
    ],
);
const FINITE_VOLUME: OutputSpec = OutputSpec::new(
    &[],
    &[
        FixedOutput::new("velocity", "Cell velocity"),
        FixedOutput::new("pressure", "Pressure"),
        FixedOutput::new("vorticity", "Vorticity"),
        FixedOutput::new("history", "Force and probe histories"),
    ],
);
const CAVITY: OutputSpec =
    OutputSpec::new(&[OutputOption::new("electric_field", "Electric field", true)], &[FixedOutput::new("frequency", "Eigenfrequencies")]);
const DRIVEN: OutputSpec = OutputSpec::new(&[], &[FixedOutput::new("sparameters", "S-parameters"), FixedOutput::new("port_modes", "Port modes")]);

pub mod heat {
    use super::{FixedOutput, OutputOption, OutputSpec};

    pub const TEMPERATURE: OutputOption = OutputOption::new("temperature", "Temperature", true).with_summaries(&[
        "min_temperature",
        "max_temperature",
        "lowest_temperature",
        "highest_temperature",
    ]);
    pub const ELEMENT_FLUX: &str = "element_heat_flux";
    pub const FLUX: OutputOption = OutputOption::new("heat_flux", "Heat flux", true).with_members(&[ELEMENT_FLUX]);
    pub const REACTION: FixedOutput = FixedOutput::new("reaction", "Final heat reactions");
    pub const FLOWS: FixedOutput = FixedOutput::new("heat_flows", "Load flows");
    pub const SUPPLIED: FixedOutput = FixedOutput::new("heat_supplied", "Applied heat");
    pub const REMOVED: FixedOutput = FixedOutput::new("heat_removed", "Reaction heat");
    pub const OUTPUT: OutputSpec = OutputSpec::new(&[TEMPERATURE, FLUX], &[REACTION, FLOWS, SUPPLIED, REMOVED]);
}

pub mod magnetostatic {
    use super::{FixedOutput, OutputOption, OutputSpec};

    pub const POTENTIAL: OutputOption = OutputOption::new("magnetic_potential", "Magnetic potential", true);
    pub const ELEMENT_FIELD: &str = "element_magnetic_field";
    pub const FIELD: OutputOption =
        OutputOption::new("magnetic_field", "Magnetic field", true).with_members(&[ELEMENT_FIELD]).with_summaries(&["max_b"]);
    pub const FORCE: FixedOutput = FixedOutput::new("body_force", "Body forces");
    pub const TORQUE: FixedOutput = FixedOutput::new("body_torque", "Body torques");
    pub const OUTPUT: OutputSpec = OutputSpec::new(&[POTENTIAL, FIELD], &[FORCE, TORQUE]);
}

mod structural {
    use super::{FixedOutput, OutputOption, OutputSpec, heat};

    const MOTION: OutputOption =
        OutputOption::new("displacement", "Displacement", true).with_members(&["rotation"]).with_summaries(&["max_displacement"]);
    const REACTION: OutputOption = OutputOption::new("reaction_force", "Reaction force", true).with_members(&["reaction_moment"]);
    const STRESS: OutputOption = OutputOption::new("stress", "Stress", true).with_summaries(&["max_von_mises"]);
    const STRAIN: OutputOption = OutputOption::new("strain", "Strain", true);
    const PLASTIC: OutputOption = OutputOption::new("plastic_strain", "Plastic strain", false).restricted_to("Plastic materials only");
    const OPTIONAL_STRAIN: OutputOption = OutputOption { default: false, ..STRAIN };
    const DYNAMIC_MOTION: OutputOption = MOTION.with_members(&["rotation", "velocity", "angular_velocity"]).with_summaries(&[]);
    const MODAL_MOTION: OutputOption = MOTION.with_summaries(&[]);
    const SOLIDS: &str = "Solid, 2D and truss elements only";
    const HISTORY: FixedOutput = FixedOutput::new("history", "Energy, momentum and constraint histories");
    const TOTALS: FixedOutput = FixedOutput::new("balance", "Applied and reaction totals");

    pub const STATIC: OutputSpec = OutputSpec::new(&[MOTION, REACTION, STRESS, STRAIN], &[TOTALS]);
    pub const NONLINEAR: OutputSpec = OutputSpec::new(
        &[MOTION, REACTION, STRESS, STRAIN, PLASTIC.with_summaries(&["max_plastic_strain"])],
        &[TOTALS, FixedOutput::new("increments", "Increment history")],
    );
    pub const FREQUENCY: OutputSpec = OutputSpec::new(
        &[MODAL_MOTION],
        &[FixedOutput::new("frequency", "Eigenfrequencies"), FixedOutput::new("participation", "Participation and effective mass")],
    );
    pub const BUCKLE: OutputSpec = OutputSpec::new(&[MODAL_MOTION], &[FixedOutput::new("load_factor", "Buckling load factors")]);
    pub const HARMONIC: OutputSpec = OutputSpec::new(&[MODAL_MOTION], &[]);
    pub const EXPLICIT: OutputSpec = OutputSpec::new(&[DYNAMIC_MOTION, STRESS.with_summaries(&[]), OPTIONAL_STRAIN, PLASTIC], &[HISTORY]);
    pub const IMPLICIT: OutputSpec = OutputSpec::new(
        &[MOTION.with_members(&["velocity"]), STRESS.with_summaries(&[]).restricted_to(SOLIDS), OPTIONAL_STRAIN.restricted_to(SOLIDS)],
        &[HISTORY],
    );
    pub const COUPLED: OutputSpec =
        OutputSpec::new(&[MOTION, REACTION, STRESS, STRAIN, OutputOption::new(heat::TEMPERATURE.id, heat::TEMPERATURE.label, true)], &[TOTALS]);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_produced_quantities_are_selectable() {
        for (tag, id) in [
            ("driven", "electric_field"),
            ("coupled_temperature_displacement", "heat_flux"),
            ("explicit_dynamic", "reaction_force"),
            ("implicit_dynamic", "reaction_force"),
            ("frequency", "stress"),
            ("buckle", "strain"),
        ] {
            let spec = OutputSpec::for_tag(tag).unwrap();
            assert!(!spec.supports(id), "{tag} advertises {id}");
            assert!(spec.validate(tag, &[OutputVariable::new(id)].into_iter().collect()).is_err());
        }
        assert!(OutputSpec::for_tag("cavity").unwrap().supports("electric_field"));
        assert!(OutputSpec::for_tag("driven").unwrap().defaults().is_empty());
        assert_eq!(heat::OUTPUT.option("element_heat_flux").unwrap().id, heat::FLUX.id);
        assert!(!heat::OUTPUT.supports("element_heat_flux"));
        assert!(!heat::OUTPUT.supports(heat::REACTION.id));
    }

    #[test]
    fn a_new_quantity_needs_only_a_declaration() {
        const SPEC: OutputSpec = OutputSpec::new(&[OutputOption::new("test.energy", "Energy", true)], &[]);
        let request = SPEC.defaults();
        assert_eq!(serde_json::to_value(&request).unwrap(), serde_json::json!(["test.energy"]));
        let read = serde_json::from_value(serde_json::json!(["test.energy"])).unwrap();
        assert_eq!(request, read);
        assert!(SPEC.validate("test", &read).is_ok());
        assert!(heat::OUTPUT.validate("heat_transfer", &read).is_err());
    }
}
