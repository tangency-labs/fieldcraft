//! Display systems: which unit each quantity is shown and typed in. Choosing one never changes a
//! stored value.

use serde::{Deserialize, Serialize};

use super::{Quantity, Unit, UnitError};

/// A consistent unit system to show and type values in: every unit in it is a product of its
/// base units (length, mass, time, temperature step), so force = mass × acceleration and
/// stress = force / area hold with no factor, and a deck written in it needs no conversion
/// constants. These are the systems FieldCraft models carried as a label before storage moved
/// to SI (a model of format 2 or older is shown in the system it declared). Angles are in
/// radians in every one, as rotations were before.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum Preset {
    /// Metre, kilogram, second, newton, pascal, kelvin: strict SI.
    #[serde(rename = "m-kg-s-N-Pa")]
    MKgS,
    /// Millimetre, tonne, second, newton, megapascal, °C: what most structural CAE users expect,
    /// and the default.
    #[default]
    #[serde(rename = "mm-t-s-N-MPa")]
    MmTonneS,
    /// Millimetre, kilogram, millisecond, kilonewton, gigapascal, °C.
    #[serde(rename = "mm-kg-ms-kN-GPa")]
    MmKgMs,
    /// Millimetre, gram, millisecond, newton, megapascal, °C.
    #[serde(rename = "mm-g-ms-N-MPa")]
    MmGMs,
    /// Inch, lbf·s²/in, second, pound-force, psi, °F.
    #[serde(rename = "in-lbf-s-psi")]
    InLbfS,
}

/// One quantity's unit in each preset, in [`Preset::ALL`] order.
type Row = (Quantity, [&'static str; 5]);

/// The presets' units. `presets_are_consistent` checks every entry against the preset's base
/// units (an electrical one, which no preset has a base unit for, against its SI unit), so a
/// typo here fails the tests rather than a deck.
const TABLE: &[Row] = {
    use Quantity as Q;
    &[
        (Q::Dimensionless, ["1", "1", "1", "1", "1"]),
        (Q::Angle, ["rad", "rad", "rad", "rad", "rad"]),
        (Q::Length, ["m", "mm", "mm", "mm", "in"]),
        (Q::Area, ["m²", "mm²", "mm²", "mm²", "in²"]),
        (Q::Volume, ["m³", "mm³", "mm³", "mm³", "in³"]),
        (Q::SectionModulus, ["m³", "mm³", "mm³", "mm³", "in³"]),
        (Q::SecondMomentOfArea, ["m⁴", "mm⁴", "mm⁴", "mm⁴", "in⁴"]),
        (Q::WarpingConstant, ["m⁶", "mm⁶", "mm⁶", "mm⁶", "in⁶"]),
        (Q::InverseLength, ["1/m", "1/mm", "1/mm", "1/mm", "1/in"]),
        (Q::NumberDensity, ["1/m³", "1/mm³", "1/mm³", "1/mm³", "1/in³"]),
        (Q::Mass, ["kg", "t", "kg", "g", "lbf·s²/in"]),
        (Q::RotaryInertia, ["kg·m²", "t·mm²", "kg·mm²", "g·mm²", "lbf·s²·in"]),
        (Q::Density, ["kg/m³", "t/mm³", "kg/mm³", "g/mm³", "lbf·s²/in⁴"]),
        (Q::SpecificVolume, ["m³/kg", "mm³/t", "mm³/kg", "mm³/g", "in⁴/(lbf·s²)"]),
        (Q::SpecificVolumePerTemperature, ["m³/(kg·K)", "mm³/(t·K)", "mm³/(kg·K)", "mm³/(g·K)", "in⁴/(lbf·s²·°F)"]),
        (Q::Time, ["s", "s", "ms", "ms", "s"]),
        (Q::Frequency, ["Hz", "Hz", "kHz", "kHz", "Hz"]),
        (Q::AngularVelocity, ["rad/s", "rad/s", "rad/ms", "rad/ms", "rad/s"]),
        (Q::StrainRate, ["1/s", "1/s", "1/ms", "1/ms", "1/s"]),
        (Q::Eigenvalue, ["1/s²", "1/s²", "1/ms²", "1/ms²", "1/s²"]),
        (Q::Velocity, ["m/s", "mm/s", "mm/ms", "mm/ms", "in/s"]),
        (Q::InverseVelocity, ["s/m", "s/mm", "ms/mm", "ms/mm", "s/in"]),
        (Q::Acceleration, ["m/s²", "mm/s²", "mm/ms²", "mm/ms²", "in/s²"]),
        (Q::AccelerationPsd, ["(m/s²)²/Hz", "(mm/s²)²/Hz", "(mm/ms²)²/kHz", "(mm/ms²)²/kHz", "(in/s²)²/Hz"]),
        (Q::VolumeFlow, ["m³/s", "mm³/s", "mm³/ms", "mm³/ms", "in³/s"]),
        (Q::MassFlow, ["kg/s", "t/s", "kg/ms", "g/ms", "lbf·s/in"]),
        (Q::Momentum, ["N·s", "N·s", "kN·ms", "N·ms", "lbf·s"]),
        (Q::Force, ["N", "N", "kN", "N", "lbf"]),
        (Q::Moment, ["N·m", "N·mm", "kN·mm", "N·mm", "lbf·in"]),
        (Q::Pressure, ["Pa", "MPa", "GPa", "MPa", "psi"]),
        (Q::InversePressure, ["1/Pa", "1/MPa", "1/GPa", "1/MPa", "1/psi"]),
        (Q::ForcePerVolume, ["N/m³", "N/mm³", "kN/mm³", "N/mm³", "lbf/in³"]),
        (Q::Stiffness, ["N/m", "N/mm", "kN/mm", "N/mm", "lbf/in"]),
        (Q::ForcePerLength, ["N/m", "N/mm", "kN/mm", "N/mm", "lbf/in"]),
        (Q::RotationalStiffness, ["N·m/rad", "N·mm/rad", "kN·mm/rad", "N·mm/rad", "lbf·in/rad"]),
        (Q::Damping, ["N·s/m", "N·s/mm", "kN·ms/mm", "N·ms/mm", "lbf·s/in"]),
        (Q::RotationalDamping, ["N·m·s/rad", "N·mm·s/rad", "kN·mm·ms/rad", "N·mm·ms/rad", "lbf·in·s/rad"]),
        (Q::Energy, ["J", "mJ", "J", "mJ", "in·lbf"]),
        (Q::Power, ["W", "mW", "kW", "W", "in·lbf/s"]),
        (Q::DynamicViscosity, ["Pa·s", "MPa·s", "GPa·ms", "MPa·ms", "psi·s"]),
        (Q::KinematicViscosity, ["m²/s", "mm²/s", "mm²/ms", "mm²/ms", "in²/s"]),
        (Q::Temperature, ["K", "°C", "°C", "°C", "°F"]),
        (Q::TemperatureDifference, ["K", "K", "K", "K", "°F"]),
        (Q::ThermalExpansion, ["K⁻¹", "K⁻¹", "K⁻¹", "K⁻¹", "°F⁻¹"]),
        (Q::TemperaturePerPressure, ["K/Pa", "K/MPa", "K/GPa", "K/MPa", "°F/psi"]),
        (Q::ThermalConductivity, ["W/(m·K)", "mW/(mm·K)", "kW/(mm·K)", "W/(mm·K)", "lbf/(s·°F)"]),
        (Q::SpecificHeat, ["J/(kg·K)", "mJ/(t·K)", "J/(kg·K)", "mJ/(g·K)", "in²/(s²·°F)"]),
        (Q::SpecificEnergy, ["J/kg", "mJ/t", "J/kg", "mJ/g", "in²/s²"]),
        (Q::HeatTransferCoefficient, ["W/(m²·K)", "mW/(mm²·K)", "kW/(mm²·K)", "W/(mm²·K)", "lbf/(in·s·°F)"]),
        (Q::ThermalContactResistance, ["m²·K/W", "mm²·K/mW", "mm²·K/kW", "mm²·K/W", "in·s·°F/lbf"]),
        (Q::HeatFlux, ["W/m²", "mW/mm²", "kW/mm²", "W/mm²", "lbf/(in·s)"]),
        (Q::HeatGeneration, ["W/m³", "mW/mm³", "kW/mm³", "W/mm³", "lbf/(in²·s)"]),
        // No preset has a current base unit (nothing electrical enters a deck), so electrical units
        // stay SI in every one: a bare conductivity is S/m whatever the system, as it always was.
        (Q::ElectricalConductivity, ["S/m", "S/m", "S/m", "S/m", "S/m"]),
        (Q::ElectricalResistance, ["Ω", "Ω", "Ω", "Ω", "Ω"]),
        (Q::ElectricCurrent, ["A", "A", "A", "A", "A"]),
        (Q::ElectricCurrentDensity, ["A/m²", "A/m²", "A/m²", "A/m²", "A/m²"]),
        (Q::Magnetization, ["A/m", "A/m", "A/m", "A/m", "A/m"]),
        (Q::MagneticFluxDensity, ["T", "T", "T", "T", "T"]),
        (Q::MagneticVectorPotential, ["T·m", "T·m", "T·m", "T·m", "T·m"]),
        (Q::ElectricPotential, ["V", "V", "V", "V", "V"]),
        (Q::ElectricField, ["V/m", "V/m", "V/m", "V/m", "V/m"]),
        (Q::ElectricCharge, ["C", "C", "C", "C", "C"]),
        (Q::Capacitance, ["F", "F", "F", "F", "F"]),
    ]
};

impl Preset {
    pub const ALL: [Preset; 5] = [Preset::MKgS, Preset::MmTonneS, Preset::MmKgMs, Preset::MmGMs, Preset::InLbfS];

    /// The label used in commands and files.
    pub fn label(self) -> &'static str {
        match self {
            Preset::MKgS => "m-kg-s-N-Pa",
            Preset::MmTonneS => "mm-t-s-N-MPa",
            Preset::MmKgMs => "mm-kg-ms-kN-GPa",
            Preset::MmGMs => "mm-g-ms-N-MPa",
            Preset::InLbfS => "in-lbf-s-psi",
        }
    }

    /// The preset of a label. `SI` is the metre–kilogram–second one; `unspecified`, the label of
    /// models that never chose a system, reads as millimetre–tonne–second (their geometry is in
    /// millimetres).
    pub fn from_label(label: &str) -> Option<Preset> {
        match label {
            "SI" => Some(Preset::MKgS),
            "unspecified" => Some(Preset::MmTonneS),
            _ => Preset::ALL.into_iter().find(|p| p.label() == label),
        }
    }

    fn column(self) -> usize {
        Preset::ALL.iter().position(|p| *p == self).unwrap_or(0)
    }

    /// The unit this preset shows `q` in.
    pub fn symbol(self, q: Quantity) -> &'static str {
        TABLE.iter().find(|(r, _)| *r == q).and_then(|(_, units)| units.get(self.column()).copied()).unwrap_or_else(|| q.si_symbol())
    }
}

/// Units offered for a quantity besides the presets' own ([`choices`]): those datasheets,
/// handbooks and drawings give values in. Each parses to its quantity's dimension
/// (`every_choice_is_an_override`).
const EXTRA: &[(Quantity, &[&str])] = {
    use Quantity as Q;
    &[
        (Q::Angle, &["deg"]),
        (Q::Length, &["cm", "µm", "ft"]),
        (Q::Mass, &["g", "lb"]),
        (Q::Density, &["g/cm³"]),
        (Q::Time, &["min", "h"]),
        (Q::Frequency, &["MHz", "GHz", AUTO]),
        (Q::AngularVelocity, &["rpm", "deg/s"]),
        (Q::Acceleration, &["G"]),
        (Q::Force, &["mN", "MN"]),
        (Q::Moment, &["kN·m"]),
        (Q::Pressure, &["kPa", "bar", "ksi"]),
        (Q::Energy, &["kJ"]),
        (Q::Power, &["kW"]),
        (Q::Temperature, &["°F"]),
        (Q::SpecificHeat, &["kJ/(kg·K)"]),
        (Q::ElectricalConductivity, &["MS/m"]),
        (Q::ElectricalResistance, &["mΩ", "kΩ"]),
    ]
};

/// The units `q` can be shown and typed in from a picker: its unit in each preset (SI first),
/// then the [`EXTRA`] ones, each once. Any other unit of its dimension is still accepted as an
/// override typed by hand.
pub fn choices(q: Quantity) -> Vec<&'static str> {
    let extra = EXTRA.iter().filter(|(o, _)| *o == q).flat_map(|(_, units)| units.iter().copied());
    let mut out: Vec<&'static str> = Vec::new();
    for unit in Preset::ALL.iter().map(|p| p.symbol(q)).chain(extra) {
        if !out.contains(&unit) {
            out.push(unit);
        }
    }
    out
}

/// Most per-quantity overrides a display system holds (one per quantity).
const MAX_OVERRIDES: usize = 64;

/// The override that shows a quantity with a prefix chosen per value.
pub const AUTO: &str = "auto";

/// The units an `auto` quantity is shown in, smallest first: a value takes the largest one that
/// keeps it at one or more, and is typed in the first. Only frequency has a ladder: its prefixes
/// span the range from structural modes (Hz) to waveguides (GHz) and beyond.
const LADDERS: &[(Quantity, &[&str])] = &[(Quantity::Frequency, &["Hz", "kHz", "MHz", "GHz", "THz"])];

/// The units values are shown and typed in: a preset with optional per-quantity overrides (say
/// mm-t-s-N-MPa with energies in J and angles in degrees).
#[derive(Debug, Clone, PartialEq)]
pub struct DisplaySystem {
    preset: Preset,
    /// Sorted by quantity, one per quantity.
    overrides: Vec<(Quantity, Unit)>,
    /// The quantities shown with a prefix per value ([`AUTO`]), sorted, each with its ladder
    /// (see [`LADDERS`]); none of them is in `overrides`.
    auto: Vec<(Quantity, Vec<Unit>)>,
    /// Every quantity's unit, in [`Quantity::ALL`] order, parsed once.
    units: Vec<Unit>,
}

impl Default for DisplaySystem {
    fn default() -> Self {
        DisplaySystem::new(Preset::default())
    }
}

/// The quantities whose unit holds the temperature's step: they follow a temperature override.
const PER_DEGREE: [Quantity; 8] = [
    Quantity::TemperatureDifference,
    Quantity::ThermalExpansion,
    Quantity::TemperaturePerPressure,
    Quantity::SpecificVolumePerTemperature,
    Quantity::ThermalConductivity,
    Quantity::SpecificHeat,
    Quantity::HeatTransferCoefficient,
    Quantity::ThermalContactResistance,
];

/// The degree of a temperature unit as the per-degree units write it: `K`, `°C` or `°F`
/// (`None` for another scale).
fn degree_symbol(u: &Unit) -> Option<&'static str> {
    let t = Quantity::Temperature;
    let (zero, step) = (t.to_si(0.0, u).ok()?, t.to_si(1.0, u).ok()? - t.to_si(0.0, u).ok()?);
    [("K", 0.0, 1.0), ("°C", 273.15, 1.0), ("°F", 255.3722222222222, 5.0 / 9.0)]
        .into_iter()
        .find(|(_, z, s)| (zero - z).abs() < 1e-9 && (step - s).abs() < 1e-12)
        .map(|(d, ..)| d)
}

impl DisplaySystem {
    pub fn new(preset: Preset) -> DisplaySystem {
        let mut d = DisplaySystem { preset, overrides: Vec::new(), auto: Vec::new(), units: Vec::new() };
        d.build();
        d
    }

    /// The display system of a preset label (see [`Preset::from_label`]).
    pub fn from_label(label: &str) -> Option<DisplaySystem> {
        Preset::from_label(label).map(DisplaySystem::new)
    }

    fn build(&mut self) {
        // A temperature shown in another scale carries to the temperature difference and the
        // per-degree quantities, unless they have overrides of their own: with mm-t-s and °F,
        // ΔT is in °F and an expansion coefficient per °F.
        let degree = self.overrides.iter().find(|(o, _)| *o == Quantity::Temperature).and_then(|(_, u)| degree_symbol(u));
        let step = self.preset.symbol(Quantity::TemperatureDifference);
        self.units = Quantity::ALL
            .iter()
            .map(|&q| match self.overrides.iter().find(|(o, _)| *o == q).map(|(_, u)| u).or_else(|| self.auto_first(q)) {
                Some(u) => u.clone(),
                None => {
                    let symbol = match degree {
                        Some(d) if PER_DEGREE.contains(&q) && d != step => self.preset.symbol(q).replace(step, d),
                        _ => self.preset.symbol(q).to_string(),
                    };
                    // Every table entry parses (`every_preset_unit_has_its_quantitys_dimension`).
                    Unit::parse(&symbol)
                        .or_else(|_| Unit::parse(self.preset.symbol(q)))
                        .or_else(|_| Unit::parse(q.si_symbol()))
                        .unwrap_or_else(|_| Unit::one())
                }
            })
            .collect();
    }

    /// The unit an [`AUTO`] quantity is typed in: the first of its ladder.
    fn auto_first(&self, q: Quantity) -> Option<&Unit> {
        self.auto.iter().find(|(o, _)| *o == q).and_then(|(_, l)| l.first())
    }

    pub fn preset(&self) -> Preset {
        self.preset
    }

    /// The overrides, by quantity: a unit's symbol, or [`AUTO`].
    pub fn overrides(&self) -> impl Iterator<Item = (Quantity, &str)> {
        let mut all: Vec<(Quantity, &str)> =
            self.overrides.iter().map(|(q, u)| (*q, u.symbol())).chain(self.auto.iter().map(|(q, _)| (*q, AUTO))).collect();
        all.sort_by_key(|(q, _)| *q);
        all.into_iter()
    }

    /// Shows `q` in `unit` instead of the preset's unit; refused when the dimension differs.
    /// [`AUTO`] shows each value of `q` with the prefix that suits it (frequency only). A unit
    /// that is the preset's own is no override, except for a per-degree quantity: that one is
    /// kept, so it stays put under a temperature override, whichever is set first (ΔT in K
    /// while temperatures show in °F). [`Self::without_override`] lets it follow again.
    pub fn with_override(mut self, q: Quantity, unit: &str) -> Result<DisplaySystem, UnitError> {
        if unit == AUTO {
            let ladder = LADDERS.iter().find(|(o, _)| *o == q).ok_or(UnitError::NoAuto(q.name()))?.1;
            let ladder = ladder.iter().map(|u| Unit::parse(u)).collect::<Result<Vec<_>, _>>()?;
            self.overrides.retain(|(o, _)| *o != q);
            self.auto.retain(|(o, _)| *o != q);
            self.auto.push((q, ladder));
            self.auto.sort_by_key(|(o, _)| *o);
            self.build();
            return Ok(self);
        }
        let unit = Unit::parse(unit)?;
        q.express(0.0, &unit)?;
        self.overrides.retain(|(o, _)| *o != q);
        self.auto.retain(|(o, _)| *o != q);
        if unit.symbol() != self.preset.symbol(q) || PER_DEGREE.contains(&q) {
            self.overrides.push((q, unit));
            self.overrides.sort_by_key(|(o, _)| *o);
        }
        self.build();
        Ok(self)
    }

    /// `q` back in the unit the system gives it: the preset's, or the temperature's step for a
    /// per-degree quantity under a temperature override.
    pub fn without_override(mut self, q: Quantity) -> DisplaySystem {
        self.overrides.retain(|(o, _)| *o != q);
        self.auto.retain(|(o, _)| *o != q);
        self.build();
        self
    }

    /// Whether `q` has an override of its own (a unit or [`AUTO`]).
    pub fn is_overridden(&self, q: Quantity) -> bool {
        self.overrides.iter().any(|(o, _)| *o == q) || self.is_auto(q)
    }

    /// The unit `q` is shown and typed in.
    pub fn unit(&self, q: Quantity) -> Result<Unit, UnitError> {
        Ok(self.unit_ref(q).clone())
    }

    /// The unit `q` is shown and typed in, borrowed.
    pub fn unit_ref(&self, q: Quantity) -> &Unit {
        static ONE: std::sync::OnceLock<Unit> = std::sync::OnceLock::new();
        Quantity::ALL.iter().position(|o| *o == q).and_then(|i| self.units.get(i)).unwrap_or_else(|| ONE.get_or_init(Unit::one))
    }

    /// The symbol of the unit `q` is shown in (`MPa`).
    pub fn symbol(&self, q: Quantity) -> &str {
        self.unit_ref(q).symbol()
    }

    /// Whether `q` is shown with a prefix per value ([`AUTO`]).
    pub fn is_auto(&self, q: Quantity) -> bool {
        self.auto.iter().any(|(o, _)| *o == q)
    }

    /// The unit an SI value `si` of `q` is shown in: the system's unit, or for an [`AUTO`]
    /// quantity the largest unit of its ladder that keeps the value at one or more (the first
    /// below that, and for zero or a value that is not finite). Values shown together (an axis,
    /// a column) pass their largest magnitude, so they share one unit.
    pub fn unit_for(&self, q: Quantity, si: f64) -> &Unit {
        let Some((_, ladder)) = self.auto.iter().find(|(o, _)| *o == q) else {
            return self.unit_ref(q);
        };
        let fits = |u: &&Unit| si.is_finite() && q.express(si, u).is_ok_and(|v| v.abs() >= 1.0);
        ladder.iter().rev().find(fits).or_else(|| ladder.first()).unwrap_or_else(|| self.unit_ref(q))
    }

    /// An SI value of `q` as it is shown, with the unit it is shown in ([`Self::unit_for`]).
    pub fn shown(&self, q: Quantity, si: f64) -> Result<(f64, &Unit), UnitError> {
        let unit = self.unit_for(q, si);
        Ok((q.express(si, unit)?, unit))
    }

    /// This system with `q`, if [`AUTO`], fixed at the unit an SI magnitude `largest` takes: for
    /// outputs whose values share one unit, such as a plot's axis.
    pub fn settled(&self, q: Quantity, largest: f64) -> DisplaySystem {
        if !self.is_auto(q) {
            return self.clone();
        }
        let symbol = self.unit_for(q, largest).symbol().to_string();
        self.clone().with_override(q, &symbol).unwrap_or_else(|_| self.clone())
    }

    /// The SI value of `value` given in this system's unit for `q`.
    pub fn to_si(&self, q: Quantity, value: f64) -> Result<f64, UnitError> {
        q.to_si(value, self.unit_ref(q))
    }

    /// An SI value of `q` in this system's unit.
    pub fn express(&self, q: Quantity, si: f64) -> Result<f64, UnitError> {
        q.express(si, self.unit_ref(q))
    }

    /// The preset's label, with the overrides: `mm-t-s-N-MPa (energy: J)`.
    pub fn label(&self) -> String {
        if self.overrides.is_empty() && self.auto.is_empty() {
            return self.preset.label().to_string();
        }
        let list: Vec<String> = self.overrides().map(|(q, u)| format!("{}: {u}", q.name())).collect();
        format!("{} ({})", self.preset.label(), list.join(", "))
    }
}

/// A display system as stored: `"mm-t-s-N-MPa"`, or `{"preset": …, "overrides": {"energy": "J"}}`.
#[derive(Serialize, Deserialize)]
#[serde(untagged)]
enum Repr {
    Preset(Preset),
    Full(Full),
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Full {
    preset: Preset,
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    overrides: std::collections::BTreeMap<String, String>,
}

impl Serialize for DisplaySystem {
    fn serialize<S: serde::Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        if self.overrides.is_empty() && self.auto.is_empty() {
            return Repr::Preset(self.preset).serialize(s);
        }
        let overrides = self.overrides().map(|(q, u)| (q.name().to_string(), u.to_string())).collect();
        Repr::Full(Full { preset: self.preset, overrides }).serialize(s)
    }
}

impl<'de> Deserialize<'de> for DisplaySystem {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        use serde::de::Error;
        match Repr::deserialize(d)? {
            Repr::Preset(p) => Ok(DisplaySystem::new(p)),
            Repr::Full(Full { preset, overrides }) => {
                if overrides.len() > MAX_OVERRIDES {
                    return Err(D::Error::custom(format!("a display system overrides at most {MAX_OVERRIDES} quantities")));
                }
                let mut out = DisplaySystem::new(preset);
                for (name, unit) in overrides {
                    let q = Quantity::from_name(&name)
                        .ok_or_else(|| D::Error::custom(format!("unknown quantity `{}`", name.chars().take(64).collect::<String>())))?;
                    out = out.with_override(q, &unit).map_err(|e| D::Error::custom(format!("{name}: {e}")))?;
                }
                Ok(out)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_quantity_is_in_the_table_once() {
        for &q in Quantity::ALL {
            assert_eq!(TABLE.iter().filter(|(r, _)| *r == q).count(), 1, "{q:?}");
        }
    }

    /// Every preset unit is the product of the preset's base units raised to the quantity's
    /// dimension: the system is consistent. The presets have no current base: an electrical
    /// quantity is in its SI unit in each.
    #[test]
    fn presets_are_consistent() {
        for preset in Preset::ALL {
            let base = |q: Quantity| Unit::parse(preset.symbol(q)).unwrap().factor();
            let (l, m, t, th) = (base(Quantity::Length), base(Quantity::Mass), base(Quantity::Time), base(Quantity::TemperatureDifference));
            for &q in Quantity::ALL {
                let d = q.dimension();
                if d.current != 0 {
                    assert_eq!(preset.symbol(q), q.si_symbol(), "{preset:?} {q:?}");
                    continue;
                }
                let want = l.powi(d.length.into()) * m.powi(d.mass.into()) * t.powi(d.time.into()) * th.powi(d.temperature.into());
                let got = Unit::parse(preset.symbol(q)).unwrap().factor();
                assert!((got - want).abs() <= 1e-12 * want, "{preset:?} {q:?}: {} is {got}, the base units give {want}", preset.symbol(q));
            }
        }
    }

    #[test]
    fn stored_forms() {
        let d = DisplaySystem::new(Preset::MmTonneS);
        assert_eq!(serde_json::to_value(&d).unwrap(), serde_json::json!("mm-t-s-N-MPa"));
        let o = d.clone().with_override(Quantity::Energy, "J").unwrap();
        let v = serde_json::to_value(&o).unwrap();
        assert_eq!(v, serde_json::json!({"preset": "mm-t-s-N-MPa", "overrides": {"energy": "J"}}));
        assert_eq!(serde_json::from_value::<DisplaySystem>(v).unwrap(), o);
        // An override back to the preset's own unit is no override.
        assert_eq!(o.with_override(Quantity::Energy, "mJ").unwrap(), d);
        for bad in [
            serde_json::json!("mm-t-s"),
            serde_json::json!({"preset": "SI"}),
            serde_json::json!({"preset": "mm-t-s-N-MPa", "overrides": {"energy": "MPa"}}),
            serde_json::json!({"preset": "mm-t-s-N-MPa", "overrides": {"warp": "m"}}),
            serde_json::json!({"preset": "mm-t-s-N-MPa", "extra": 1}),
        ] {
            assert!(serde_json::from_value::<DisplaySystem>(bad.clone()).is_err(), "{bad}");
        }
        assert_eq!(DisplaySystem::from_label("unspecified"), Some(DisplaySystem::new(Preset::MmTonneS)));
        assert_eq!(DisplaySystem::from_label("SI"), Some(DisplaySystem::new(Preset::MKgS)));
    }

    #[test]
    fn an_auto_frequency_takes_the_prefix_each_value_reaches_one_in() {
        let d = DisplaySystem::new(Preset::MmKgMs).with_override(Quantity::Frequency, AUTO).unwrap();
        assert!(d.is_auto(Quantity::Frequency));
        // Typed (and given to scripts) in hertz, the ladder's first unit.
        assert_eq!(d.symbol(Quantity::Frequency), "Hz");
        let shown = |si: f64| d.shown(Quantity::Frequency, si).map(|(v, u)| (v, u.symbol().to_string())).unwrap();
        for (si, value, unit) in [
            (0.5, 0.5, "Hz"),
            (1637.0, 1.637, "kHz"),
            (2.9e8, 290.0, "MHz"),
            (1.6e9, 1.6, "GHz"),
            (2.5e12, 2.5, "THz"),
            (4.0e15, 4000.0, "THz"),
            (0.0, 0.0, "Hz"),
        ] {
            let (v, u) = shown(si);
            assert_eq!(u, unit, "{si}");
            assert!((v - value).abs() <= 1e-9 * value.abs().max(1.0), "{si}: {v}");
        }
        assert_eq!(d.unit_for(Quantity::Frequency, f64::NAN).symbol(), "Hz");
        // Shown together, values share the unit of the largest.
        let axis = d.settled(Quantity::Frequency, 2.0e9);
        assert!(!axis.is_auto(Quantity::Frequency));
        assert_eq!(axis.symbol(Quantity::Frequency), "GHz");
        // Other quantities keep their units.
        assert_eq!(d.symbol(Quantity::Time), "ms");
        assert_eq!(d.unit_for(Quantity::Time, 5.0).symbol(), "ms");
    }

    /// Every unit a picker offers is one the quantity takes as an override (#1592), and kg/m³ is
    /// offered for density.
    #[test]
    fn every_choice_is_an_override() {
        for &q in Quantity::ALL {
            let offered = choices(q);
            assert_eq!(offered.first().copied(), Some(Preset::MKgS.symbol(q)), "{q:?}: SI first");
            for unit in &offered {
                let d = DisplaySystem::default().with_override(q, unit).unwrap_or_else(|e| panic!("{q:?} {unit}: {e}"));
                assert!(d.is_auto(q) || d.symbol(q) == *unit, "{q:?} {unit}");
            }
        }
        let density = choices(Quantity::Density);
        assert!(["kg/m³", "t/mm³", "g/cm³"].iter().all(|u| density.contains(u)), "{density:?}");
        assert_eq!(density.iter().filter(|u| **u == "kg/m³").count(), 1);
    }

    /// A per-degree quantity set to the preset's own unit keeps it under a temperature override,
    /// set before or after, and through a stored round trip; clearing it follows the temperature
    /// again. Other quantities still drop an override to the preset's own unit.
    #[test]
    fn a_per_degree_override_to_the_preset_unit_stays_under_a_temperature_override() {
        use Quantity as Q;
        let mm = DisplaySystem::new(Preset::MmTonneS);
        let after = mm.clone().with_override(Q::Temperature, "°F").unwrap().with_override(Q::TemperatureDifference, "K").unwrap();
        let before = mm.clone().with_override(Q::TemperatureDifference, "K").unwrap().with_override(Q::Temperature, "°F").unwrap();
        for d in [&after, &before] {
            assert_eq!((d.symbol(Q::TemperatureDifference), d.symbol(Q::ThermalExpansion)), ("K", "°F⁻¹"));
            assert!(d.is_overridden(Q::TemperatureDifference));
        }
        assert_eq!(after, before);
        let stored: DisplaySystem = serde_json::from_value(serde_json::to_value(&after).unwrap()).unwrap();
        assert_eq!(stored, after);
        let follows = after.without_override(Q::TemperatureDifference);
        assert_eq!(follows.symbol(Q::TemperatureDifference), "°F");
        assert!(!follows.is_overridden(Q::TemperatureDifference));
        assert!(!mm.clone().with_override(Q::Energy, "mJ").unwrap().is_overridden(Q::Energy));
    }

    #[test]
    fn auto_is_stored_named_and_replaced_like_any_override() {
        let d = DisplaySystem::default().with_override(Quantity::Frequency, AUTO).unwrap();
        let v = serde_json::to_value(&d).unwrap();
        assert_eq!(v, serde_json::json!({"preset": "mm-t-s-N-MPa", "overrides": {"frequency": "auto"}}));
        assert_eq!(serde_json::from_value::<DisplaySystem>(v).unwrap(), d);
        assert_eq!(d.label(), "mm-t-s-N-MPa (frequency: auto)");
        // A unit of its own ends `auto`; back to the preset's unit is no override at all.
        let khz = d.clone().with_override(Quantity::Frequency, "kHz").unwrap();
        assert!(!khz.is_auto(Quantity::Frequency));
        assert_eq!(khz.symbol(Quantity::Frequency), "kHz");
        assert_eq!(d.with_override(Quantity::Frequency, "Hz").unwrap(), DisplaySystem::default());
        assert!(matches!(DisplaySystem::default().with_override(Quantity::Pressure, AUTO), Err(UnitError::NoAuto(_))));
    }
}
