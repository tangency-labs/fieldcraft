//! Loads. Which steps a load is active in is listed explicitly by each step ([`crate::steps`]).
//!
//! In a 2D model (plane stress, plane strain, axisymmetric sections) loads lie in the XY plane:
//! surface loads act on the element edges of the set, forces are totals over the thickness (or
//! over the full circumference for axisymmetric models), and a vector with a Z component is an
//! error. In an axisymmetric model with twist a force or traction may have a Z (hoop) component,
//! and a moment on a set is a torque about the Y axis, spread over element edges by the weights
//! of a shear that grows with the radius (about r² ds per edge).
//! An axisymmetric shell element takes a pressure or traction on its edge (the element itself); a
//! positive pressure pushes against the element's normal (the direction from its first node to
//! its second turned 90° clockwise), as on a 2D element's edge, and a moment at its nodes is about
//! Z, a total over the circumference.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::bcs::Target;
use crate::check::Resolved;
use crate::expression::Expression;
use crate::steps::Step;
use crate::units::{Quantity, Unit};
use crate::{Error, Model, Result, context, finite, insert_new, nonnegative, not_in_use, positive, remove_existing, replace_existing, require};

/// The Stefan–Boltzmann constant σ in W/(m²·K⁴) (CODATA 2018, exact since the SI redefinition
/// of 2019): the model is stored in SI, so it applies as it is.
pub const STEFAN_BOLTZMANN: f64 = 5.670_374_419e-8;

/// How far a plane wave's direction k̂ and field Ê that are exactly transverse can lean once
/// rounded, relative to Σ |k̂ₐ| |Êₐ|: the model and the solver refuse |k̂ · Ê| beyond it. With the
/// unit roundoff u = ε/2 and γₙ = nu/(1 − nu) (N. J. Higham, *Accuracy and Stability of
/// Numerical Algorithms*, 2nd ed., SIAM 2002, §3.1 and eq. 3.5):
/// - making a vector a unit vector rounds each component by at most γ₅ relative (the sum of
///   three squares γ₃, halved by the square root, which adds u, and the division or a
///   reciprocal and a product, 2u), and scaling the products k̂ₐ Êₐ by their largest part by u;
/// - the dot product of three terms is within γ₃ Σ |xₐ| |yₐ| of its rounded factors' (eq. 3.5);
/// - a complex field takes that for its real and its imaginary part, so its modulus within √2.
///
/// So a transverse pair leans at most √2 (2γ₅ + γ₃) Σ |k̂ₐ| |Êₐ| ≈ 18.4u ≈ 9.2ε, to first order
/// in u, and 16ε leaves the bound's second-order terms and the rounding of the comparison's
/// own sum room while refusing any field that leans further than rounding explains.
pub const TRANSVERSE_ROUNDING: f64 = 16.0 * f64::EPSILON;

/// The vacuum permeability μ₀ in N/A²: the conventional value \(4\pi\times10^{-7}\) the closed-form
/// magnetostatic solutions use (D. J. Griffiths, *Introduction to Electrodynamics*, 4th ed.,
/// Pearson 2013, §5.3; J. D. Jackson, *Classical Electrodynamics*, 3rd ed., Wiley 1999, §5.4).
/// CODATA 2018 differs at the tenth significant digit, far below the oracle tolerances
/// (docs/rfc/0004-magnetostatics.md).
pub const VACUUM_PERMEABILITY: f64 = 4.0 * std::f64::consts::PI * 1e-7;

/// Radiation from a surface to its surroundings: a heat flux ε σ (T⁴ − T_amb⁴) out of it
/// ([`STEFAN_BOLTZMANN`]). The surface sees only the surroundings: radiation between
/// surfaces (view factors) is not modelled.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SurfaceRadiation {
    /// The surface's emissivity, above 0 and at most 1.
    pub emissivity: f64,
    /// The surroundings' temperature (kelvin, absolute).
    pub ambient: f64,
}

impl SurfaceRadiation {
    pub fn validate(&self) -> Result<()> {
        if !(self.emissivity > 0.0 && self.emissivity <= 1.0) {
            return Err(Error::Invalid(format!("an emissivity must be a number above 0 and at most 1, got {}", self.emissivity)));
        }
        nonnegative("ambient temperature (absolute)", self.ambient).map(|_| ())
    }
}

/// How a force or moment on a set is shared among the set's nodes.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Distribution {
    /// The vector is the total. On a set with element faces it is split by the faces' consistent
    /// nodal weights (area-weighted, [`Model::surface_weights`]); on a set of nodes only, equally.
    /// The total is the same on every mesh of the set. A torque in an axisymmetric model with twist
    /// is spread over element edges by the weights of a shear growing with the radius (Saint-Venant's distribution, F_i = T q_i / J with q_i = ∫ N_i r 2πr ds).
    #[default]
    Total,
    /// The vector is applied at every node of the set, so the total grows with the number of
    /// nodes: it depends on the mesh.
    PerNode,
}

/// What length a line load's force per length counts.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LineMeasure {
    /// The member's own length: what it carries along itself, such as cladding or a cable.
    #[default]
    Length,
    /// The member's length seen along the load, projected onto the plane normal to it: what falls
    /// on it from outside, such as snow given per metre of plan. A member along the load gets none.
    Projected,
}

/// A load.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum Load {
    /// A force on the target's nodes, shared as `distribution` says (a reference point takes it
    /// whole).
    Force {
        target: Target,
        vector: [f64; 3],
        #[serde(default)]
        distribution: Distribution,
    },
    /// A moment on the target's nodes, shared as `distribution` says. Solid elements have no
    /// rotations, so a moment on a solid goes through a coupled reference point.
    Moment {
        target: Target,
        vector: [f64; 3],
        #[serde(default)]
        distribution: Distribution,
    },
    /// A force per area on the set's element faces, as consistent nodal forces.
    Traction { set: String, vector: [f64; 3] },
    /// Uniform pressure on the set's element faces, positive pushing into the elements (against
    /// the outward normal).
    Pressure { set: String, magnitude: f64 },
    /// Gravity: an acceleration of the mass of the set's elements, or of the whole model when no
    /// set is given.
    Gravity {
        acceleration: [f64; 3],
        #[serde(default, skip_serializing_if = "Option::is_none")]
        set: Option<String>,
    },
    /// A force per volume on the set's elements.
    BodyForce { set: String, vector: [f64; 3] },
    /// A force per length on the set's beams and trusses, in the global axes, uniform along each
    /// ([`Model::line_force`]).
    LineLoad {
        set: String,
        vector: [f64; 3],
        #[serde(default)]
        per: LineMeasure,
    },
    /// The centrifugal load of a steady rotation at `angular_velocity` (radians per time unit)
    /// about the axis through `point` along `axis`: a force per volume ρ ω² r on the mass of the
    /// set's elements (or the whole model), r the distance from the axis, pointing away from it.
    Centrifugal {
        angular_velocity: f64,
        point: [f64; 3],
        axis: [f64; 3],
        #[serde(default, skip_serializing_if = "Option::is_none")]
        set: Option<String>,
    },
    /// Heat flux per area into the set's element faces (positive heats the body).
    SurfaceFlux { set: String, flux: f64 },
    /// Convection from the set's element faces to a surrounding medium at `sink` temperature:
    /// heat flux h (T_sink − T) into the body, with film coefficient `film` (h).
    Convection { set: String, film: f64, sink: f64 },
    /// Radiation from the set's element faces to surroundings at `ambient` (an absolute
    /// temperature): heat flux ε σ (T⁴ − T_amb⁴) out of the body, with surface emissivity
    /// `emissivity` (0 < ε ≤ 1) and σ [`STEFAN_BOLTZMANN`]. The faces see only the ambient:
    /// radiation between surfaces (view factors) is not modelled.
    Radiation { set: String, emissivity: f64, ambient: f64 },
    /// Heat generated per volume in the set's elements.
    HeatSource { set: String, power: f64 },
    /// Uniform current density \(J_z\) (A/m²) in the set's elements, in a magnetostatic step
    /// (docs/rfc/0004-magnetostatics.md). The current the set carries is \(I=\int J_z\,dA\).
    CurrentDensity { set: String, density: f64 },
    /// A temperature field at the target's nodes in a stress step: it strains the material
    /// thermally (ε = α (T − T_ref)); nodes it does not reach stay at their material's reference
    /// temperature.
    Temperature { target: Target, value: f64 },
    /// A temperature field that varies over the model, given as an expression of the node's
    /// coordinates x, y, z ([`crate::expression`]), for example `sqrt(x^2 + y^2) + z`. Like
    /// `temperature`, it strains the material in stress steps. The expression is written in the
    /// units it names: x, y, z in `length_unit` and the value in `temperature_unit` (the display
    /// units it was typed in), and every evaluation converts through [`crate::units`]
    /// ([`TemperatureExpression`]).
    TemperatureField { target: Target, expression: String, length_unit: String, temperature_unit: String },
    /// Uniform pressure inside (`internal`) and around (`external`) the pipes of the set: beam
    /// elements whose profile is a pipe with a bore ([`crate::BeamProfile::bore`]). The pressures
    /// stress the wall (Lamé) and act on the pipe's closed ends: every element carries the end
    /// force p_i A_i − p_o A_o of its bore and outer areas, which cancels between elements in
    /// line and remains at a closed end and at a bend.
    PipePressure {
        set: String,
        #[serde(default)]
        internal: f64,
        #[serde(default)]
        external: f64,
    },
    /// The pressure of a liquid at rest on the set's element faces: p(x) = ρ g max(0, h₀ − x·n̂),
    /// with n̂ the unit up direction (opposite to gravity), positive pushing into the elements
    /// below the free surface and zero above it (module `assembly_loads`).
    HydrostaticPressure {
        set: String,
        /// The liquid's density ρ.
        density: f64,
        /// The free surface's height h₀ along the up direction (the plane x·n̂ = h₀).
        level: f64,
        /// The magnitude of gravity g; left out, that of the model's gravity load.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        gravity: Option<f64>,
        /// The up direction (any length); left out, opposite to the model's gravity load.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        up: Option<[f64; 3]>,
    },
    /// A bearing load on the set's cylindrical element faces about the axis through `origin`
    /// along `axis`: a radial pressure p₀ cos φ on the half facing the force (φ from its
    /// direction), zero on the other half; on an arc cut asymmetrically about the force, cos φ
    /// (a + b sin φ), refused when that is negative somewhere. The faces carry `force` exactly
    /// (module `assembly_loads`). The force is normal to the axis.
    BearingLoad { set: String, origin: [f64; 3], axis: [f64; 3], force: [f64; 3] },
    /// A force and a moment at the remote point `point`, carried to the set's faces or nodes by
    /// nodal forces whose total force and total moment about the point are the given ones
    /// (a distributing coupling's spread; module `assembly_loads`).
    RemoteLoad {
        set: String,
        point: [f64; 3],
        #[serde(default)]
        force: [f64; 3],
        #[serde(default)]
        moment: [f64; 3],
    },
    /// The force at each node of the set's faces, carried there from another analysis (a fluid's
    /// pressure and shear on its walls, `model.load.from_fluid`). It is tied to the nodes as they lay
    /// then: a remeshed or moved part needs it carried over again, and the model check says so.
    NodalForces {
        set: String,
        #[serde(with = "crate::initial::by_node")]
        values: BTreeMap<u32, [f64; 3]>,
        /// Where each of those nodes was when the forces were carried.
        #[serde(with = "crate::initial::by_node")]
        places: BTreeMap<u32, [f64; 3]>,
        /// Where the forces came from (a file and step), for the person reading the model.
        #[serde(default, skip_serializing_if = "String::is_empty")]
        source: String,
    },
    /// A Hertzian dipole at `point`, in driven electromagnetic steps: a short current element of
    /// moment I·l = `moment` (A·m, the peak of a phasor in phase at every frequency), radiating
    /// the field of C. A. Balanis, *Antenna Theory*, 4th ed., Wiley 2016, §4.2. The moment is given
    /// and stored in A·m, like a conductor's conductivity: the units carry no electric current.
    Dipole { point: [f64; 3], moment: [f64; 3] },
    /// A plane wave falling on the model, in driven electromagnetic steps: E = E₀ e^{−j k k̂·r}
    /// travelling along `direction` (any length, not zero) with the field `field` = E₀ (V/m, peak,
    /// at the origin, normal to the direction). The step solves for the field the model
    /// scatters, the total field less the incident one (J.-M. Jin, *The Finite Element Method in
    /// Electromagnetics*, 3rd ed., Wiley 2014, ch. 9). V/m is given and stored as it is.
    PlaneWave { direction: [f64; 3], field: [f64; 3] },
}

/// A `temperature_field` load ready to evaluate: its expression parsed and its units read, once.
#[derive(Debug, Clone, PartialEq)]
pub struct TemperatureExpression {
    expression: Expression,
    /// Metres per unit of x, y and z.
    metres: f64,
    /// The unit of the expression's value. Each value converts through
    /// [`Quantity::Temperature`], as a typed temperature does, so a field and a `temperature`
    /// load that give a node the same temperature in different units agree exactly.
    temperature: Unit,
}

impl TemperatureExpression {
    /// Parses `expression` and reads `length_unit` (a unit of length, such as `mm`) and
    /// `temperature_unit` (of temperature, such as `°C`), refusing any that cannot be read.
    pub fn new(expression: &str, length_unit: &str, temperature_unit: &str) -> Result<TemperatureExpression> {
        let expression = Expression::parse(expression)?;
        let unit = |text: &str, q: Quantity| {
            let unit = Unit::parse(text).map_err(|e| Error::Invalid(format!("temperature field: the {} unit `{text}`: {e}", q.name())))?;
            // A unit of another quantity is refused here, not at the first node.
            let one = q.to_si(1.0, &unit).map_err(|e| Error::Invalid(format!("temperature field: the {} unit `{text}`: {e}", q.name())))?;
            Ok((unit, one))
        };
        let (_, metres) = unit(length_unit, Quantity::Length)?;
        let (temperature, _) = unit(temperature_unit, Quantity::Temperature)?;
        Ok(TemperatureExpression { expression, metres, temperature })
    }

    /// The temperature (kelvin) at the point `at` (metres), refused below absolute zero.
    pub fn at(&self, at: [f64; 3]) -> Result<f64> {
        let xyz = at.map(|si| si / self.metres);
        let value = self.expression.evaluate(xyz)?;
        Quantity::Temperature
            .to_si(value, &self.temperature)
            .map_err(|e| Error::Invalid(format!("temperature field at ({}, {}, {}): {e}", xyz[0], xyz[1], xyz[2])))
    }
}

/// The temperature a `temperature` or `temperature_field` load gives a node.
#[derive(Debug, Clone, PartialEq)]
pub enum NodalTemperature {
    /// The same temperature (kelvin) at every node.
    Uniform(f64),
    /// A temperature that varies with the node's position.
    Field(TemperatureExpression),
}

impl NodalTemperature {
    /// The target and the temperature of a temperature load; `None` for any other load, an
    /// error for a field that cannot be read.
    pub fn of(load: &Load) -> Option<Result<(&Target, NodalTemperature)>> {
        match load {
            Load::Temperature { target, value } => Some(Ok((target, NodalTemperature::Uniform(*value)))),
            Load::TemperatureField { target, expression, length_unit, temperature_unit } => {
                Some(TemperatureExpression::new(expression, length_unit, temperature_unit).map(|f| (target, NodalTemperature::Field(f))))
            }
            _ => None,
        }
    }

    /// The temperature (kelvin) at a node at `xyz` (metres).
    pub fn at(&self, xyz: [f64; 3]) -> Result<f64> {
        match self {
            NodalTemperature::Uniform(t) => Ok(*t),
            NodalTemperature::Field(f) => f.at(xyz),
        }
    }
}

/// The temperatures a step's temperature loads give their nodes, by node label (`xyz` gives a
/// node's position in metres; nodes it does not know are skipped); `None` when the step has no
/// temperature load. Two loads that give one node different temperatures are refused.
pub fn step_temperatures(
    model: &Model,
    resolved: &Resolved,
    step: &Step,
    xyz: impl Fn(u32) -> Option<[f64; 3]>,
) -> Result<Option<BTreeMap<u32, f64>>> {
    let mut field: Option<BTreeMap<u32, f64>> = None;
    for name in &step.loads {
        let Some(load) = model.load(name).and_then(NodalTemperature::of) else { continue };
        let (target, temperature) = load.map_err(|e| Error::Invalid(format!("temperature load `{name}`: {e}")))?;
        let field = field.get_or_insert_with(BTreeMap::new);
        for &label in resolved.target_nodes(target) {
            let Some(at) = xyz(label) else { continue };
            let value = temperature.at(at).map_err(|e| Error::Invalid(format!("temperature load `{name}` at node {label}: {e}")))?;
            match field.insert(label, value) {
                Some(old) if old != value => {
                    return Err(Error::Invalid(format!("node {label} is given both {old} and {value} (temperature load `{name}` and another)")));
                }
                _ => {}
            }
        }
    }
    Ok(field)
}

/// The centrifugal acceleration ω² r at `x` of a rotation at `angular_velocity` about the axis
/// through `point` along `axis` (any length, not zero): r is the part of `x − point` normal to
/// the axis, so the acceleration points away from the axis.
pub fn centrifugal_acceleration(angular_velocity: f64, point: [f64; 3], axis: [f64; 3], x: [f64; 3]) -> [f64; 3] {
    let len2 = axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2];
    let d = [x[0] - point[0], x[1] - point[1], x[2] - point[2]];
    let along = if len2 > 0.0 { (d[0] * axis[0] + d[1] * axis[1] + d[2] * axis[2]) / len2 } else { 0.0 };
    let w2 = angular_velocity * angular_velocity;
    [0, 1, 2].map(|k| w2 * (d[k] - along * axis[k]))
}

impl Load {
    /// The `type` it is written with: `force`, `moment`, `traction`, `pressure`, `gravity`,
    /// `body_force`, `line_load`, `centrifugal`, the heat loads, `temperature`, `pipe_pressure`,
    /// `hydrostatic_pressure`, `bearing_load`, `remote_load` or `nodal_forces`.
    pub fn kind(&self) -> &'static str {
        match self {
            Load::Force { .. } => "force",
            Load::Moment { .. } => "moment",
            Load::Traction { .. } => "traction",
            Load::Pressure { .. } => "pressure",
            Load::Gravity { .. } => "gravity",
            Load::BodyForce { .. } => "body_force",
            Load::LineLoad { .. } => "line_load",
            Load::Centrifugal { .. } => "centrifugal",
            Load::SurfaceFlux { .. } => "surface_flux",
            Load::Convection { .. } => "convection",
            Load::Radiation { .. } => "radiation",
            Load::HeatSource { .. } => "heat_source",
            Load::CurrentDensity { .. } => "current_density",
            Load::Temperature { .. } => "temperature",
            Load::TemperatureField { .. } => "temperature_field",
            Load::PipePressure { .. } => "pipe_pressure",
            Load::HydrostaticPressure { .. } => "hydrostatic_pressure",
            Load::BearingLoad { .. } => "bearing_load",
            Load::RemoteLoad { .. } => "remote_load",
            Load::NodalForces { .. } => "nodal_forces",
            Load::Dipole { .. } => "dipole",
            Load::PlaneWave { .. } => "plane_wave",
        }
    }

    /// Whether it is a heat transfer load (flux, convection, radiation, heat source), active in
    /// heat transfer and coupled temperature–displacement steps.
    pub fn is_thermal(&self) -> bool {
        matches!(self, Load::SurfaceFlux { .. } | Load::Convection { .. } | Load::Radiation { .. } | Load::HeatSource { .. })
    }

    /// Whether it is a temperature that strains the material in stress steps: `temperature` or
    /// `temperature_field`.
    pub fn is_temperature(&self) -> bool {
        matches!(self, Load::Temperature { .. } | Load::TemperatureField { .. })
    }

    /// Whether it is an electromagnetic source, active in driven electromagnetic steps only.
    pub fn is_electromagnetic(&self) -> bool {
        matches!(self, Load::Dipole { .. } | Load::PlaneWave { .. })
    }

    /// Whether it is a magnetostatic load (current density), active in magnetostatic steps.
    pub fn is_magnetostatic(&self) -> bool {
        matches!(self, Load::CurrentDensity { .. })
    }

    /// The set the load acts on, if any.
    pub fn set(&self) -> Option<&str> {
        match self {
            Load::Force { target, .. } | Load::Moment { target, .. } | Load::Temperature { target, .. } | Load::TemperatureField { target, .. } => {
                target.set()
            }
            Load::Pressure { set, .. }
            | Load::BodyForce { set, .. }
            | Load::LineLoad { set, .. }
            | Load::Traction { set, .. }
            | Load::SurfaceFlux { set, .. }
            | Load::Convection { set, .. }
            | Load::Radiation { set, .. }
            | Load::HeatSource { set, .. }
            | Load::CurrentDensity { set, .. }
            | Load::PipePressure { set, .. }
            | Load::HydrostaticPressure { set, .. }
            | Load::BearingLoad { set, .. }
            | Load::RemoteLoad { set, .. }
            | Load::NodalForces { set, .. } => Some(set),
            Load::Gravity { set, .. } | Load::Centrifugal { set, .. } => set.as_deref(),
            Load::Dipole { .. } | Load::PlaneWave { .. } => None,
        }
    }

    /// The reference point the load acts on, if any.
    pub fn reference_point(&self) -> Option<&str> {
        match self {
            Load::Force { target, .. } | Load::Moment { target, .. } | Load::Temperature { target, .. } | Load::TemperatureField { target, .. } => {
                target.reference_point()
            }
            _ => None,
        }
    }

    pub fn validate(&self) -> Result<()> {
        let vector = match self {
            Load::Force { vector, .. }
            | Load::Moment { vector, .. }
            | Load::BodyForce { vector, .. }
            | Load::LineLoad { vector, .. }
            | Load::Traction { vector, .. } => vector,
            Load::Gravity { acceleration, .. } => acceleration,
            Load::Pressure { magnitude, .. } => {
                finite("pressure", *magnitude)?;
                return Ok(());
            }
            Load::Centrifugal { angular_velocity, point, axis, .. } => {
                let w = finite("angular velocity", *angular_velocity)?;
                if w == 0.0 || !(w * w).is_finite() {
                    return Err(Error::Invalid(format!(
                        "a centrifugal load's angular velocity must be a non-zero number whose square is finite, got {w}"
                    )));
                }
                for c in point.iter().chain(axis) {
                    finite("centrifugal axis", *c)?;
                }
                if axis.iter().all(|c| *c == 0.0) {
                    return Err(Error::Invalid("a centrifugal load's axis direction must not be zero".into()));
                }
                return Ok(());
            }
            Load::SurfaceFlux { flux: v, .. } | Load::HeatSource { power: v, .. } | Load::CurrentDensity { density: v, .. } => {
                if finite(self.kind(), *v)? == 0.0 {
                    return Err(Error::Invalid(format!("a {} must not be zero", self.kind())));
                }
                return Ok(());
            }
            Load::Convection { film, sink, .. } => {
                positive("film coefficient", *film)?;
                finite("sink temperature", *sink)?;
                return Ok(());
            }
            Load::Radiation { emissivity, ambient, .. } => return SurfaceRadiation { emissivity: *emissivity, ambient: *ambient }.validate(),
            Load::Temperature { target, .. } | Load::TemperatureField { target, .. } => {
                if let Target::ReferencePoint(r) = target {
                    return Err(Error::Invalid(format!("reference points have no temperature (`{r}`); apply it to a set")));
                }
                if let Some(Err(e)) = NodalTemperature::of(self) {
                    return Err(e);
                }
                if let Load::Temperature { value, .. } = self {
                    finite("temperature", *value)?;
                }
                return Ok(());
            }
            Load::PipePressure { internal, external, .. } => {
                finite("internal pressure", *internal)?;
                finite("external pressure", *external)?;
                if *internal == 0.0 && *external == 0.0 {
                    return Err(Error::Invalid("a pipe pressure needs an internal or an external pressure that is not zero".into()));
                }
                return Ok(());
            }
            Load::HydrostaticPressure { density, level, gravity, up, .. } => {
                positive("liquid density", *density)?;
                finite("free-surface level", *level)?;
                if let Some(g) = gravity {
                    positive("gravity", *g)?;
                }
                if let Some(up) = up {
                    for c in up {
                        finite("up direction", *c)?;
                    }
                    if up.iter().all(|c| *c == 0.0) {
                        return Err(Error::Invalid("a hydrostatic pressure's up direction must not be zero".into()));
                    }
                }
                return Ok(());
            }
            Load::BearingLoad { origin, axis, force, .. } => {
                for c in origin.iter().chain(axis).chain(force) {
                    finite("bearing load", *c)?;
                }
                let (Some(a), Some(f)) = (crate::assembly_loads::unit(*axis), crate::assembly_loads::unit(*force)) else {
                    return Err(Error::Invalid("a bearing load's axis and force must not be zero".into()));
                };
                if (a[0] * f[0] + a[1] * f[1] + a[2] * f[2]).abs() > crate::assembly_loads::BEARING_AXIAL_TOLERANCE {
                    return Err(Error::Invalid(
                        "a bearing load's force must be perpendicular to its axis (an axial force is a force or traction on the faces)".into(),
                    ));
                }
                return Ok(());
            }
            Load::RemoteLoad { point, force, moment, .. } => {
                for c in point.iter().chain(force).chain(moment) {
                    finite("remote load", *c)?;
                }
                if force.iter().chain(moment).all(|c| *c == 0.0) {
                    return Err(Error::Invalid("a remote load needs a force or a moment that is not zero".into()));
                }
                return Ok(());
            }
            Load::NodalForces { values, places, source, .. } => {
                if values.len() > crate::MAX_NODES || source.len() > crate::initial::MAX_SOURCE_LEN {
                    return Err(Error::Limit(format!(
                        "nodal forces act on at most {} nodes, and their source is described in at most {} bytes",
                        crate::MAX_NODES,
                        crate::initial::MAX_SOURCE_LEN
                    )));
                }
                for c in values.values().flatten() {
                    finite("nodal force", *c)?;
                }
                for c in places.values().flatten() {
                    finite("node position", *c)?;
                }
                if !values.keys().eq(places.keys()) {
                    return Err(Error::Invalid("nodal forces need the position of every node they act on, and of no other".into()));
                }
                // All zero is a flow at rest.
                if values.is_empty() {
                    return Err(Error::Invalid("nodal forces need at least one node".into()));
                }
                return Ok(());
            }
            Load::Dipole { point, moment } => {
                for c in point {
                    finite("dipole position", *c)?;
                }
                moment
            }
            Load::PlaneWave { direction, field } => {
                for c in direction.iter().chain(field) {
                    finite("plane wave", *c)?;
                }
                let (Some(d), true) = (crate::bcs::unit(*direction), field.iter().any(|x| *x != 0.0)) else {
                    return Err(Error::Invalid("a plane wave needs a direction and a field that are not zero".into()));
                };
                // The field of a plane wave is transverse: |k̂ · E| within the rounding of its
                // products, [`TRANSVERSE_ROUNDING`] Σ |k̂ₐ| |Eₐ|, as the solver checks it: on the
                // products scaled by their largest, so that a large part across the direction
                // cannot round a small one along it away.
                let products: [f64; 3] = std::array::from_fn(|a| d[a] * field[a]);
                let largest = products.iter().fold(0.0f64, |m, p| m.max(p.abs()));
                let scaled = if largest > 0.0 { products.map(|p| p / largest) } else { products };
                let along: f64 = scaled.iter().sum();
                let scale: f64 = scaled.iter().map(|p| p.abs()).sum();
                if along.abs() > TRANSVERSE_ROUNDING * scale {
                    return Err(Error::Invalid("a plane wave's field is normal to its direction; this one leans along it".into()));
                }
                return Ok(());
            }
        };
        for c in vector {
            finite(self.kind(), *c)?;
        }
        if vector.iter().all(|c| *c == 0.0) {
            return Err(Error::Invalid(format!("a {} vector must not be zero", self.kind())));
        }
        Ok(())
    }
}

impl Model {
    pub fn loads(&self) -> &BTreeMap<String, Load> {
        &self.loads
    }

    pub fn load(&self, name: &str) -> Option<&Load> {
        self.loads.get(name)
    }

    fn check_load(&self, name: &str, load: &Load) -> Result<()> {
        load.validate().map_err(|e| context("load", name, e))?;
        if let Some(s) = load.set() {
            require(&self.sets, "set", s).map_err(|e| context("load", name, e))?;
        }
        if let Some(r) = load.reference_point() {
            require(&self.reference_points, "reference point", r).map_err(|e| context("load", name, e))?;
        }
        Ok(())
    }

    pub fn add_load(&mut self, name: &str, load: Load) -> Result<()> {
        self.check_load(name, &load)?;
        insert_new(&mut self.loads, "load", name, load)
    }

    pub fn replace_load(&mut self, name: &str, load: Load) -> Result<()> {
        self.check_load(name, &load)?;
        if let Some(a) = self.load_amplitudes.get(name)
            && !load.takes_amplitude()
        {
            return Err(Error::Invalid(format!(
                "load `{name}` follows amplitude `{a}`, which a {} load does not take: remove the amplitude first",
                load.kind()
            )));
        }
        replace_existing(&mut self.loads, "load", name, load)
    }

    /// The steps that list a load, as `step \`name\`` strings.
    pub fn load_users(&self, name: &str) -> Vec<String> {
        self.steps.iter().filter(|s| s.loads.contains(name)).map(|s| format!("step `{}`", s.name)).collect()
    }

    /// Remove a load that no step lists (and the amplitude it follows, if any, lets go of it).
    pub fn remove_load(&mut self, name: &str) -> Result<()> {
        not_in_use("load", name, self.load_users(name))?;
        remove_existing(&mut self.loads, "load", name)?;
        self.load_amplitudes.remove(name);
        Ok(())
    }
}

impl Model {
    /// The force per length of element `label`'s own axis that a line load `vector` puts on it: the
    /// vector itself, or with [`LineMeasure::Projected`] the vector times sin θ, θ the angle between
    /// the member and the load. A curved member has no one angle, so it takes no projected load.
    pub fn line_force(&self, label: u32, vector: [f64; 3], per: LineMeasure) -> Result<[f64; 3]> {
        /// Half of f64's digits (√ε): a middle node this far off the straight line, over the length,
        /// is round-off of its coordinates and not a curve.
        const STRAIGHT: f64 = 1.490_116_119_384_765_6e-8;
        if per == LineMeasure::Length {
            return Ok(vector);
        }
        let xyz: Vec<[f64; 3]> = self
            .element(label)
            .map(|e| e.nodes.iter().filter_map(|n| self.node(*n).map(|n| n.xyz)).collect())
            .ok_or_else(|| Error::NotFound(format!("element {label}")))?;
        let (Some(a), Some(b)) = (xyz.first(), xyz.get(1)) else { return Err(Error::Invalid(format!("element {label} has no two ends"))) };
        let minus = |p: &[f64; 3], q: &[f64; 3]| [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
        let cross = |u: [f64; 3], v: [f64; 3]| [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
        let norm = |v: [f64; 3]| v.iter().fold(0.0f64, |m, c| libm::hypot(m, *c));
        let axis = minus(b, a);
        let length = norm(axis);
        let force = norm(vector);
        if !(length > 0.0 && length.is_finite()) {
            return Err(Error::Invalid(format!("element {label} has no length")));
        }
        if force == 0.0 {
            return Ok(vector);
        }
        if !force.is_finite() {
            return Err(Error::Invalid("a line load's magnitude must be finite".into()));
        }
        let along = axis.map(|c| c / length);
        if xyz.iter().skip(2).any(|m| norm(cross(minus(m, a), along)) > STRAIGHT * length) {
            return Err(Error::Invalid(format!(
                "not supported yet: a line load per projected length on a curved member (element {label}); give it per length of the member"
            )));
        }
        let seen = norm(cross(along, vector.map(|c| c / force)));
        Ok(vector.map(|c| seen * c))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn heat_loads_validate() {
        let set = || "s".to_string();
        assert!(Load::SurfaceFlux { set: set(), flux: 2.0 }.validate().is_ok());
        assert!(Load::SurfaceFlux { set: set(), flux: 0.0 }.validate().is_err());
        assert!(Load::HeatSource { set: set(), power: f64::NAN }.validate().is_err());
        assert!(Load::Convection { set: set(), film: 0.0, sink: 1.0 }.validate().is_err());
        assert!(Load::Convection { set: set(), film: 1.0, sink: f64::INFINITY }.validate().is_err());
        assert!(Load::Temperature { target: Target::ReferencePoint("RP".into()), value: 1.0 }.validate().is_err());
        assert!(Load::Temperature { target: Target::Set(set()), value: -40.0 }.validate().is_ok());
        let l = Load::Convection { set: set(), film: 10.0, sink: 20.0 };
        assert!(l.is_thermal() && l.set() == Some("s") && l.kind() == "convection");
        assert!(!Load::Temperature { target: Target::Set(set()), value: 1.0 }.is_thermal());
        let rad = |emissivity, ambient| Load::Radiation { set: set(), emissivity, ambient }.validate();
        assert!(rad(0.8, 293.15).is_ok() && rad(1.0, 0.0).is_ok());
        for (e, t) in [(0.0, 300.0), (1.5, 300.0), (f64::NAN, 300.0), (0.5, -1.0), (0.5, f64::INFINITY)] {
            assert!(rad(e, t).is_err(), "{e} {t}");
        }
        let l = Load::Radiation { set: set(), emissivity: 0.9, ambient: 300.0 };
        assert!(l.is_thermal() && l.set() == Some("s") && l.kind() == "radiation");
    }

    #[test]
    fn temperature_fields_read_their_units() {
        let field = |e: &str, l: &str, t: &str| Load::TemperatureField {
            target: Target::Set("s".into()),
            expression: e.into(),
            length_unit: l.into(),
            temperature_unit: t.into(),
        };
        let l = field("sqrt(x^2 + y^2) + z", "mm", "°C");
        assert!(l.validate().is_ok() && l.is_temperature() && !l.is_thermal() && l.kind() == "temperature_field" && l.set() == Some("s"));
        let Some(Ok((_, f))) = NodalTemperature::of(&l) else { panic!("a field") };
        // (3, 4, 2) mm: 7 °C.
        assert!((f.at([0.003, 0.004, 0.002]).unwrap() - 280.15).abs() < 1e-9);
        // In metres and kelvin the expression reads the stored numbers as they are.
        let si = TemperatureExpression::new("100 + 10 * x", "m", "K").unwrap();
        assert_eq!(si.at([2.0, 0.0, 0.0]).unwrap(), 120.0);
        // Inches and °F: 1 in, 32 + 9 °F is 5 °C.
        let us = TemperatureExpression::new("32 + 9 * x", "in", "°F").unwrap();
        assert!((us.at([0.0254, 0.0, 0.0]).unwrap() - 278.15).abs() < 1e-9);
        // 32 °F from a field is exactly the 273.15 K a typed temperature stores, so the two do
        // not conflict at a node.
        assert_eq!(TemperatureExpression::new("32", "mm", "°F").unwrap().at([0.0; 3]).unwrap(), 273.15);
        assert_eq!(TemperatureExpression::new("x", "m", "°C").unwrap().at([20.0, 0.0, 0.0]).unwrap(), 293.15);
        let uniform = Load::Temperature { target: Target::Set("s".into()), value: 1.0 };
        assert!(matches!(NodalTemperature::of(&uniform), Some(Ok((_, NodalTemperature::Uniform(1.0))))));
        assert!(NodalTemperature::of(&Load::Pressure { set: "s".into(), magnitude: 1.0 }).is_none());
        // Below absolute zero, not finite: refused where evaluated.
        assert!(si.at([-20.0, 0.0, 0.0]).is_err());
        assert!(TemperatureExpression::new("1 / x", "m", "K").unwrap().at([0.0; 3]).is_err());
        for bad in [
            field("x +", "mm", "°C"),
            field("x", "furlong", "°C"),
            field("x", "s", "°C"),
            field("x", "mm", "MPa"),
            field("x", "mm", ""),
            Load::TemperatureField {
                target: Target::ReferencePoint("RP".into()),
                expression: "x".into(),
                length_unit: "mm".into(),
                temperature_unit: "°C".into(),
            },
        ] {
            assert!(bad.validate().is_err(), "{bad:?}");
        }
        let json = serde_json::to_value(&l).unwrap();
        assert_eq!(json["type"], "temperature_field");
        assert_eq!(serde_json::from_value::<Load>(json).unwrap(), l);
    }

    #[test]
    fn pipe_pressures_validate() {
        let load: Load = serde_json::from_value(serde_json::json!({"type": "pipe_pressure", "set": "run", "internal": 2.5})).unwrap();
        assert_eq!(load, Load::PipePressure { set: "run".into(), internal: 2.5, external: 0.0 });
        assert!(load.validate().is_ok() && !load.is_thermal() && load.set() == Some("run") && load.kind() == "pipe_pressure");
        assert!(Load::PipePressure { set: "run".into(), internal: 0.0, external: -1.0 }.validate().is_ok(), "suction outside");
        for (internal, external) in [(0.0, 0.0), (f64::NAN, 1.0), (1.0, f64::INFINITY)] {
            assert!(Load::PipePressure { set: "run".into(), internal, external }.validate().is_err(), "{internal} {external}");
        }
        let typo = serde_json::json!({"type": "pipe_pressure", "set": "run", "inside": 1});
        assert!(serde_json::from_value::<Load>(typo).is_err(), "typos are errors");
    }

    /// Hydrostatic, bearing and remote loads: serde with their defaults, and what they refuse.
    #[test]
    fn assembly_loads_read_and_validate() {
        use serde_json::json;
        let read = |v: serde_json::Value| serde_json::from_value::<Load>(v);
        let water = read(json!({"type": "hydrostatic_pressure", "set": "wall", "density": 1000, "level": 3})).unwrap();
        assert_eq!(water, Load::HydrostaticPressure { set: "wall".into(), density: 1000.0, level: 3.0, gravity: None, up: None });
        assert_eq!(serde_json::to_value(&water).unwrap(), json!({"type": "hydrostatic_pressure", "set": "wall", "density": 1000.0, "level": 3.0}));
        assert!(water.validate().is_ok() && water.set() == Some("wall") && water.kind() == "hydrostatic_pressure" && !water.is_thermal());
        let remote = read(json!({"type": "remote_load", "set": "end", "point": [1, 0, 0], "moment": [0, 0, 5]})).unwrap();
        assert_eq!(remote, Load::RemoteLoad { set: "end".into(), point: [1.0, 0.0, 0.0], force: [0.0; 3], moment: [0.0, 0.0, 5.0] });
        assert!(remote.validate().is_ok() && remote.kind() == "remote_load");
        let bearing = read(json!({"type": "bearing_load", "set": "bore", "origin": [0, 0, 0], "axis": [0, 0, 1], "force": [0, 10, 0]})).unwrap();
        assert!(bearing.validate().is_ok() && bearing.kind() == "bearing_load" && bearing.set() == Some("bore"));
        for bad in [
            json!({"type": "hydrostatic_pressure", "set": "wall", "density": 1000, "level": 3, "depth": 1}),
            json!({"type": "bearing_load", "set": "bore", "origin": [0, 0, 0], "axis": [0, 0, 1]}),
            json!({"type": "remote_load", "set": "end"}),
        ] {
            assert!(read(bad.clone()).is_err(), "{bad}");
        }
        let hydrostatic = |density: f64, level: f64, gravity: Option<f64>, up: Option<[f64; 3]>| {
            Load::HydrostaticPressure { set: "wall".into(), density, level, gravity, up }.validate()
        };
        assert!(hydrostatic(1000.0, -2.0, Some(9.81), Some([0.0, 0.0, 1.0])).is_ok(), "a surface below the origin");
        for (d, l, g, u) in [
            (0.0, 1.0, None, None),
            (f64::NAN, 1.0, None, None),
            (1.0, f64::INFINITY, None, None),
            (1.0, 1.0, Some(0.0), None),
            (1.0, 1.0, Some(-9.81), None),
            (1.0, 1.0, None, Some([0.0; 3])),
            (1.0, 1.0, None, Some([f64::NAN, 0.0, 1.0])),
        ] {
            assert!(hydrostatic(d, l, g, u).is_err(), "{d} {l} {g:?} {u:?}");
        }
        let bearing = |axis: [f64; 3], force: [f64; 3]| Load::BearingLoad { set: "bore".into(), origin: [0.0; 3], axis, force }.validate();
        assert!(bearing([0.0, 0.0, 1e-300], [1e300, 0.0, 0.0]).is_ok(), "extreme but perpendicular");
        for (axis, force) in
            [([0.0; 3], [1.0, 0.0, 0.0]), ([0.0, 0.0, 1.0], [0.0; 3]), ([0.0, 0.0, 1.0], [0.0, 1.0, 1.0]), ([0.0, 0.0, 1.0], [f64::NAN, 1.0, 0.0])]
        {
            assert!(bearing(axis, force).is_err(), "{axis:?} {force:?}");
        }
        let remote = |force: [f64; 3], moment: [f64; 3]| Load::RemoteLoad { set: "end".into(), point: [0.0; 3], force, moment }.validate();
        assert!(remote([0.0; 3], [0.0; 3]).is_err() && remote([f64::INFINITY, 0.0, 0.0], [0.0; 3]).is_err());
        // An old file's loads read as before.
        let old = read(json!({"type": "pressure", "set": "s", "magnitude": 2})).unwrap();
        assert_eq!(old, Load::Pressure { set: "s".into(), magnitude: 2.0 });
    }

    /// Nodal forces are written as pairs of node and force, convert as forces, and refuse a node
    /// listed twice, a force that is not finite and none at all.
    #[test]
    fn nodal_forces_keep_their_nodes() {
        let load = |values: &[(u32, [f64; 3])]| Load::NodalForces {
            set: "wet".into(),
            values: values.iter().copied().collect(),
            places: values.iter().map(|(n, _)| (*n, [f64::from(*n), 0.0, 0.0])).collect(),
            source: "Flow".into(),
        };
        let wind = load(&[(7, [1.0, 0.0, 0.0]), (12, [0.0, -2.0, 0.0])]);
        let text = serde_json::to_value(&wind).unwrap();
        assert_eq!(text["values"], serde_json::json!([[7, [1.0, 0.0, 0.0]], [12, [0.0, -2.0, 0.0]]]));
        assert_eq!(serde_json::from_value::<Load>(text.clone()).unwrap(), wind);
        let mut unplaced = text.clone();
        unplaced["places"][1][0] = 8.into();
        assert!(serde_json::from_value::<Load>(unplaced).unwrap().validate().is_err());
        let mut twice = text;
        twice["values"][1][0] = 7.into();
        assert!(serde_json::from_value::<Load>(twice).is_err());
        assert!(wind.validate().is_ok() && load(&[]).validate().is_err());
        assert!(load(&[(1, [0.0; 3])]).validate().is_ok() && load(&[(1, [f64::NAN, 0.0, 0.0])]).validate().is_err());
    }

    /// A force per projected length on a member at 30° to the horizontal: cos 30° of it per length
    /// of the member for a vertical load, nothing along the load, all of it across. A curved member
    /// is refused, a straight one with a middle node is not.
    #[test]
    fn a_projected_line_load_counts_the_length_seen() {
        use crate::ElementKind;
        let mut m = Model::default();
        let (c, s) = (0.75f64.sqrt(), 0.5);
        for (l, xyz) in [(1, [0.0; 3]), (2, [2.0 * c, 0.0, 2.0 * s]), (3, [c, 0.0, s]), (4, [c, 0.1, s])] {
            m.set_node(l, xyz).unwrap();
        }
        m.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
        m.set_element(2, ElementKind::Beam3, vec![1, 2, 3]).unwrap();
        m.set_element(3, ElementKind::Beam3, vec![1, 2, 4]).unwrap();
        let near = |a: [f64; 3], b: [f64; 3]| a.iter().zip(b).all(|(a, b)| (a - b).abs() < 1e-12);
        for e in [1, 2] {
            let on = |v| m.line_force(e, v, LineMeasure::Projected).unwrap();
            assert!(near(on([0.0, 0.0, -4.0]), [0.0, 0.0, -4.0 * c]));
            assert!(near(on([0.0, 3.0, 0.0]), [0.0, 3.0, 0.0]));
            assert!(near(on([c, 0.0, s]), [0.0; 3]));
            assert_eq!(on([0.0; 3]), [0.0; 3]);
            assert_eq!(m.line_force(e, [1.0, 2.0, 3.0], LineMeasure::Length).unwrap(), [1.0, 2.0, 3.0]);
        }
        assert!(m.line_force(3, [0.0, 0.0, -4.0], LineMeasure::Projected).unwrap_err().to_string().contains("curved"));
        assert!(m.line_force(3, [0.0, 0.0, -4.0], LineMeasure::Length).is_ok());
        assert!(m.line_force(9, [0.0, 0.0, -4.0], LineMeasure::Projected).is_err());
        assert!(m.line_force(1, [f64::MAX, f64::MAX, 0.0], LineMeasure::Projected).is_err());
    }
}
