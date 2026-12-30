//! Materials: linear elasticity, mass density, fluid behaviour, thermal properties (conductivity,
//! specific heat, expansion), pressure–volume–temperature behaviour ([`crate::pvt`]), and the inelastic behaviours: von Mises (J2) plasticity with a
//! bilinear, tabulated or Johnson–Cook flow stress (explicit dynamics and nonlinear static
//! steps), Johnson–Cook damage and element erosion criteria (explicit dynamics).
//!
//! The records are solver-neutral and named for what they describe, never after a product's
//! keyword or material number; the deck writers map them to each format.
//!
//! - Johnson–Cook flow stress: G. R. Johnson, W. H. Cook, *A constitutive model and data for
//!   metals subjected to large strains, high strain rates and high temperatures*, Proc. 7th Int.
//!   Symp. on Ballistics, The Hague, 541–547, 1983:
//!   σ_y = (A + B ε_pⁿ)(1 + C ln ε̇*)(1 − T*ᵐ), ε̇* = ε̇_p / ε̇₀, T* = (T − T_room)/(T_melt − T_room).
//! - Johnson–Cook fracture: G. R. Johnson, W. H. Cook, *Fracture characteristics of three metals
//!   subjected to various strains, strain rates, temperatures and pressures*, Eng. Fract. Mech.
//!   21(1):31–48, 1985: ε_f = (D1 + D2 e^{D3 σ*})(1 + D4 ln ε̇*)(1 + D5 T*), D = Σ Δε_p / ε_f.

use serde::{Deserialize, Serialize};

use crate::curves::TemperatureDependent;
use crate::pvt::Pvt;
use crate::{Error, Model, Result, context, finite, insert_new, nonnegative, not_in_use, positive, remove_existing, replace_existing};

/// Names of the engineering constants' shear moduli, in order.
pub(crate) const SHEAR_MODULI: [&str; 3] = ["G12", "G13", "G23"];

/// Linear elastic behaviour.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum Elastic {
    /// Young's modulus and Poisson's ratio.
    Isotropic { young: f64, poisson: f64 },
    /// Orthotropic, by engineering constants in the material axes 1, 2, 3 (the global X, Y, Z
    /// until material orientations land): Young's moduli `[E1, E2, E3]`, Poisson's ratios
    /// `[ν12, ν13, ν23]` (ν_ij is the contraction in j under stress in i) and shear moduli
    /// `[G12, G13, G23]`.
    EngineeringConstants { young: [f64; 3], poisson: [f64; 3], shear: [f64; 3] },
}

impl Elastic {
    /// Check the constants describe a stable material (positive-definite stiffness).
    pub fn validate(&self) -> Result<()> {
        match *self {
            Elastic::Isotropic { young, poisson } => {
                positive("Young's modulus", young)?;
                if !(poisson > -1.0 && poisson < 0.5) {
                    return Err(Error::Invalid(format!("Poisson's ratio must be above -1 and below 0.5, got {poisson}")));
                }
            }
            Elastic::EngineeringConstants { young, poisson, shear } => {
                for (i, e) in young.iter().enumerate() {
                    positive(&format!("E{}", i + 1), *e)?;
                }
                for (what, g) in SHEAR_MODULI.iter().zip(shear) {
                    positive(what, g)?;
                }
                let [e1, e2, e3] = young;
                let [n12, n13, n23] = poisson;
                if poisson.iter().any(|n| !n.is_finite()) {
                    return Err(Error::Invalid("Poisson's ratios must be finite numbers".into()));
                }
                // Reciprocal ratios ν_ji = ν_ij E_j / E_i; stability needs |ν_ij| < sqrt(E_i/E_j)
                // and a positive determinant of the compliance's normal block.
                let (n21, n31, n32) = (n12 * e2 / e1, n13 * e3 / e1, n23 * e3 / e2);
                for (name, nij, ei, ej) in [("ν12", n12, e1, e2), ("ν13", n13, e1, e3), ("ν23", n23, e2, e3)] {
                    if !(nij.abs() < (ei / ej).sqrt()) {
                        return Err(Error::Invalid(format!("{name} = {nij} is too large for the moduli (must be below {})", (ei / ej).sqrt())));
                    }
                }
                let det = 1.0 - n12 * n21 - n23 * n32 - n31 * n13 - 2.0 * n21 * n32 * n13;
                if !(det > 0.0) {
                    return Err(Error::Invalid("the Poisson's ratios make the material unstable (stiffness not positive definite)".into()));
                }
            }
        }
        Ok(())
    }
}

/// Hyperelastic behaviour of an isotropic material at large strain, in nonlinear steps.
///
/// The constants are the material's isotropic elastic ones: the shear modulus μ = E / (2(1 + ν))
/// and the bulk modulus κ = E / (3(1 − 2ν)), so at small strain the material is that linear
/// elastic one (linear steps use it so). Without this option an elastic material in a nonlinear
/// step is St Venant–Kirchhoff (the second Piola–Kirchhoff stress linear in the Green–Lagrange
/// strain), which is right for large rotations with small strains.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum Hyperelastic {
    /// Compressible neo-Hookean with the isochoric–volumetric split: the strain energy per
    /// reference volume W = μ/2 (Ī₁ − 3) + κ/2 (J − 1)², with Ī₁ = J^(−2/3) tr C (C₁₀ = μ/2,
    /// D₁ = 2/κ in the usual polynomial notation).
    NeoHookean {},
    /// Mooney–Rivlin (M. Mooney, J. Appl. Phys. 11:582–592, 1940; R. S. Rivlin, Phil. Trans. R.
    /// Soc. A 241:379–397, 1948), decoupled: W = C₁₀ (Ī₁ − 3) + C₀₁ (Ī₂ − 3) + κ/2 (J − 1)². The
    /// small-strain shear modulus 2 (C₁₀ + C₀₁) is the elastic μ, so `c01` sets the second
    /// invariant's share and C₁₀ = μ/2 − C₀₁ (0 ≤ C₀₁ ≤ μ/2, both constants non-negative).
    MooneyRivlin { c01: f64 },
    /// Yeoh (O. H. Yeoh, Rubber Chem. Technol. 66(5):754–771, 1993), decoupled:
    /// W = C₁₀ (Ī₁ − 3) + C₂₀ (Ī₁ − 3)² + C₃₀ (Ī₁ − 3)³ + κ/2 (J − 1)², with C₁₀ = μ/2 from the
    /// elastic constants (the small-strain shear modulus); `c20` (often negative) and `c30`
    /// shape the large-strain response.
    Yeoh { c20: f64, c30: f64 },
}

impl Hyperelastic {
    /// The shear and bulk moduli μ = E / (2(1 + ν)) and κ = E / (3(1 − 2ν)) the model takes from
    /// the isotropic constants.
    pub fn moduli(young: f64, poisson: f64) -> (f64, f64) {
        (young / (2.0 * (1.0 + poisson)), young / (3.0 * (1.0 - 2.0 * poisson)))
    }

    /// The name of the model, for messages.
    pub fn name(&self) -> &'static str {
        match self {
            Hyperelastic::NeoHookean {} => "neo-Hookean",
            Hyperelastic::MooneyRivlin { .. } => "Mooney–Rivlin",
            Hyperelastic::Yeoh { .. } => "Yeoh",
        }
    }

    /// The polynomial constants (C₁₀, C₀₁, C₂₀, C₃₀) for the shear modulus μ.
    pub fn constants(&self, shear: f64) -> [f64; 4] {
        match *self {
            Hyperelastic::NeoHookean {} => [shear / 2.0, 0.0, 0.0, 0.0],
            Hyperelastic::MooneyRivlin { c01 } => [shear / 2.0 - c01, c01, 0.0, 0.0],
            Hyperelastic::Yeoh { c20, c30 } => [shear / 2.0, 0.0, c20, c30],
        }
    }

    /// Check the option's constants against the elastic shear modulus μ.
    pub fn validate(&self, shear: f64) -> Result<()> {
        match *self {
            Hyperelastic::NeoHookean {} => {}
            Hyperelastic::MooneyRivlin { c01 } => {
                if !(c01 >= 0.0 && c01 <= shear / 2.0) {
                    return Err(Error::Invalid(format!(
                        "the Mooney–Rivlin C01 = {c01} must be within [0, μ/2 = {}] (C10 = μ/2 − C01 and C01 both non-negative)",
                        shear / 2.0
                    )));
                }
            }
            Hyperelastic::Yeoh { c20, c30 } => {
                finite("Yeoh C20", c20)?;
                finite("Yeoh C30", c30)?;
            }
        }
        Ok(())
    }
}

/// The largest flow behaviour index n a shear-dependent fluid takes (beyond any fluid in use; a
/// bound keeps the powers of the shear rate finite).
pub const MAX_FLOW_INDEX: f64 = 5.0;

/// The largest Yasuda exponent a of the Carreau–Yasuda model (2 is Carreau's).
pub const MAX_YASUDA: f64 = 10.0;

/// The shear rate at which a power-law fluid's `consistency` is its viscosity when
/// `reference_shear_rate` is left out: 1/s, so the consistency K in Pa·sⁿ is the same number in
/// Pa·s.
const POWER_LAW_REFERENCE_RATE: f64 = 1.0;

/// Fluid behaviour: the dynamic viscosity η, constant (Newtonian) or a function of the local
/// shear rate γ̇ = √(2 S:S) (generalised Newtonian), and for Cross-WLF of the temperature.
///
/// - Power law (W. Ostwald 1925; A. de Waele 1923): η = K (γ̇/γ̇_ref)^(n−1).
/// - Carreau–Yasuda (P. J. Carreau, Trans. Soc. Rheol. 16(1):99–127, 1972; K. Yasuda, R. C.
///   Armstrong, R. E. Cohen, Rheol. Acta 20:163–178, 1981):
///   η = η∞ + (η₀ − η∞) [1 + (λγ̇)ᵃ]^((n−1)/a).
/// - Cross (M. M. Cross, J. Colloid Sci. 20(5):417–437, 1965): η = η₀ / (1 + (λγ̇)^(1−n)).
/// - Cross-WLF (C. A. Hieber, S. F. Shen, J. Non-Newtonian Fluid Mech. 7:1–32, 1980, with the
///   shift of M. L. Williams, R. F. Landel, J. D. Ferry, J. Am. Chem. Soc. 77:3701–3707, 1955):
///   η = η₀(T) / (1 + (η₀(T) γ̇ / τ*)^(1−n)), η₀(T) = D₁ exp(−A₁ (T − D₂) / (A₂ + T − D₂)), and
///   η₀ unbounded (the melt frozen) at and below T = D₂ − A₂.
///
/// Bird, Armstrong and Hassager, *Dynamics of Polymeric Liquids* vol. 1 (2nd ed., Wiley 1987),
/// ch. 4, collect these models.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum Fluid {
    /// A Newtonian fluid of this dynamic viscosity μ (shear stress per shear rate; for example
    /// 1.0e-9 MPa·s for water in mm, t, s). Its kinematic viscosity is μ over the density.
    Newtonian { viscosity: f64 },
    /// Power law: `consistency` K is the viscosity at `reference_shear_rate` (1/s when left
    /// out, so K in Pa·sⁿ), `index` n the flow behaviour index (below 1 shear-thinning, above 1
    /// shear-thickening, 1 Newtonian).
    PowerLaw {
        consistency: f64,
        index: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        reference_shear_rate: Option<f64>,
    },
    /// Carreau–Yasuda: the plateaus `zero_shear_viscosity` η₀ and `infinite_shear_viscosity` η∞
    /// (0 when left out; at most η₀), the `time_constant` λ, the Yasuda exponent `a` (2 when left
    /// out: Carreau) and the power-law index n.
    CarreauYasuda {
        zero_shear_viscosity: f64,
        #[serde(default)]
        infinite_shear_viscosity: f64,
        time_constant: f64,
        #[serde(default = "two")]
        a: f64,
        index: f64,
    },
    /// Cross: the plateau `zero_shear_viscosity` η₀, the `time_constant` λ and the index n
    /// (0 < n < 1).
    Cross { zero_shear_viscosity: f64, time_constant: f64, index: f64 },
    /// Cross-WLF, for polymer melts: `d1` the zero-shear viscosity at `d2` (the WLF reference
    /// temperature, usually the glass transition), `a1` and `a2` the WLF constants (`a2` a
    /// temperature difference), `critical_stress` τ* where shear-thinning sets in, and the index
    /// n (0 < n < 1). It needs the fluid's temperature: a fluid domain with heat.
    CrossWlf { d1: f64, d2: f64, a1: f64, a2: f64, critical_stress: f64, index: f64 },
}

fn two() -> f64 {
    2.0
}

impl Fluid {
    /// The name of the model, for messages.
    pub fn name(&self) -> &'static str {
        match self {
            Fluid::Newtonian { .. } => "Newtonian",
            Fluid::PowerLaw { .. } => "power-law",
            Fluid::CarreauYasuda { .. } => "Carreau–Yasuda",
            Fluid::Cross { .. } => "Cross",
            Fluid::CrossWlf { .. } => "Cross-WLF",
        }
    }

    /// The dynamic viscosity μ of a Newtonian fluid; `None` for a shear-dependent one.
    pub fn newtonian(&self) -> Option<f64> {
        match *self {
            Fluid::Newtonian { viscosity } => Some(viscosity),
            _ => None,
        }
    }

    /// Whether the viscosity depends on the temperature (the solve needs the fluid's heat).
    pub fn needs_temperature(&self) -> bool {
        matches!(self, Fluid::CrossWlf { .. })
    }

    /// The dynamic viscosity at shear rate `shear_rate` (≥ 0) and absolute temperature
    /// `temperature` (kelvin; only Cross-WLF reads it). It may be infinite (a shear-thinning
    /// power law at rest, a frozen Cross-WLF melt) or zero (a shear-thickening power law at
    /// rest); a solver bounds it.
    pub fn viscosity(&self, shear_rate: f64, temperature: f64) -> f64 {
        let rate = shear_rate.max(0.0);
        match *self {
            Fluid::Newtonian { viscosity } => viscosity,
            Fluid::PowerLaw { consistency, index, reference_shear_rate } => {
                consistency * libm::pow(rate / reference_shear_rate.unwrap_or(POWER_LAW_REFERENCE_RATE), index - 1.0)
            }
            Fluid::CarreauYasuda { zero_shear_viscosity, infinite_shear_viscosity, time_constant, a, index } => {
                let shape = libm::pow(1.0 + libm::pow(time_constant * rate, a), (index - 1.0) / a);
                infinite_shear_viscosity + (zero_shear_viscosity - infinite_shear_viscosity) * shape
            }
            Fluid::Cross { zero_shear_viscosity, time_constant, index } => cross(zero_shear_viscosity, time_constant * rate, index),
            Fluid::CrossWlf { d1, d2, a1, a2, critical_stress, index } => {
                let above = temperature - d2;
                let eta0 = if a2 + above > 0.0 { d1 * libm::exp(-a1 * above / (a2 + above)) } else { f64::INFINITY };
                if eta0.is_finite() { cross(eta0, eta0 * rate / critical_stress, index) } else { f64::INFINITY }
            }
        }
    }

    /// Check the constants: every viscosity, time and stress positive (η∞ may be 0), the indices
    /// in their ranges.
    pub fn validate(&self) -> Result<()> {
        // The index n is above 0 and at most `max` (below it when not `inclusive`).
        let index = |n: f64, max: f64, inclusive: bool| {
            if n > 0.0 && (n < max || (inclusive && n == max)) {
                Ok(())
            } else {
                let bound = if inclusive { "at most" } else { "below" };
                Err(Error::Invalid(format!("the {} index n must be above 0 and {bound} {max}, got {n}", self.name())))
            }
        };
        match *self {
            Fluid::Newtonian { viscosity } => {
                positive("viscosity", viscosity)?;
            }
            Fluid::PowerLaw { consistency, index: n, reference_shear_rate } => {
                positive("consistency", consistency)?;
                index(n, MAX_FLOW_INDEX, true)?;
                if let Some(r) = reference_shear_rate {
                    positive("reference shear rate", r)?;
                }
            }
            Fluid::CarreauYasuda { zero_shear_viscosity, infinite_shear_viscosity, time_constant, a, index: n } => {
                positive("zero-shear viscosity", zero_shear_viscosity)?;
                if !(infinite_shear_viscosity >= 0.0 && infinite_shear_viscosity <= zero_shear_viscosity) {
                    return Err(Error::Invalid(format!(
                        "the infinite-shear viscosity must be from 0 to the zero-shear viscosity {zero_shear_viscosity}, got {infinite_shear_viscosity}"
                    )));
                }
                positive("time constant", time_constant)?;
                if !(a > 0.0 && a <= MAX_YASUDA) {
                    return Err(Error::Invalid(format!("the Yasuda exponent a must be above 0 and at most {MAX_YASUDA}, got {a}")));
                }
                index(n, MAX_FLOW_INDEX, true)?;
            }
            Fluid::Cross { zero_shear_viscosity, time_constant, index: n } => {
                positive("zero-shear viscosity", zero_shear_viscosity)?;
                positive("time constant", time_constant)?;
                index(n, 1.0, false)?;
            }
            Fluid::CrossWlf { d1, d2, a1, a2, critical_stress, index: n } => {
                positive("D1", d1)?;
                positive("D2", d2)?;
                nonnegative("A1", a1)?;
                positive("A2", a2)?;
                positive("critical stress τ*", critical_stress)?;
                index(n, 1.0, false)?;
            }
        }
        Ok(())
    }
}

/// Cross's `η₀ / (1 + x^(1−n))` at `x` = λγ̇.
fn cross(eta0: f64, x: f64, n: f64) -> f64 {
    eta0 / (1.0 + libm::pow(x, 1.0 - n))
}

/// Most points of a plastic hardening table.
pub const MAX_TABLE_POINTS: usize = 1000;

/// How the yield surface moves with plastic flow.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Hardening {
    /// The yield surface grows (the yield stress rises with the equivalent plastic strain).
    #[default]
    Isotropic,
    /// The yield surface translates (linear kinematic hardening of the back stress, Prager), so
    /// reversed loading yields early (Bauschinger effect).
    Kinematic,
}

/// Most back stresses of a Chaboche material.
pub const MAX_BACK_STRESSES: usize = 3;

/// One back stress of a Chaboche material: it rises with the plastic strain from the slope `modulus` towards
/// `modulus`/`recovery`, both as uniaxial stresses.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BackStress {
    /// C, the slope of the stress against the plastic strain at first.
    pub modulus: f64,
    /// γ, how fast it forgets: 0 is linear (Prager), never full.
    #[serde(default)]
    pub recovery: f64,
}

/// One point of a hardening table: the yield stress at an equivalent plastic strain.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HardeningPoint {
    /// Equivalent plastic strain.
    pub strain: f64,
    /// Yield stress (von Mises equivalent).
    pub stress: f64,
}

/// Which edge of the Mohr–Coulomb pyramid a Drucker–Prager cone is laid through: the test the
/// cohesion and the friction angle stand for (E. A. de Souza Neto, D. Perić, D. R. J. Owen,
/// *Computational Methods for Plasticity*, Wiley 2008, §6.4.4).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Cone {
    /// The outer edges: the strength in triaxial (and uniaxial) compression.
    #[default]
    Compression,
    /// The inner edges: the strength in triaxial extension.
    Extension,
    /// The collapse load in plane strain, with associated flow.
    PlaneStrain,
}

impl Cone {
    /// `(a, b)` of the cone q + a p ≤ b c at an angle in degrees, q the von Mises stress, p the
    /// mean stress (tension positive) and c the cohesion.
    pub fn constants(self, degrees: f64) -> (f64, f64) {
        let angle = degrees.to_radians();
        let (sin, cos) = (libm::sin(angle), libm::cos(angle));
        match self {
            Cone::Compression => (6.0 * sin / (3.0 - sin), 6.0 * cos / (3.0 - sin)),
            Cone::Extension => (6.0 * sin / (3.0 + sin), 6.0 * cos / (3.0 + sin)),
            // 3√3 tan φ/√(9 + 12 tan² φ), without the tangent.
            Cone::PlaneStrain => {
                let root = (3.0 * cos * cos + 4.0 * sin * sin).sqrt();
                (3.0 * sin / root, 3.0 * cos / root)
            }
        }
    }
}

/// Rate-independent or Johnson–Cook von Mises plasticity, Drucker–Prager or Hill (needs isotropic
/// elasticity).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum Plastic {
    /// Linear hardening: the yield stress `yield_stress + hardening_modulus · ε_p` (isotropic), or
    /// a yield surface of radius `yield_stress` whose centre moves with modulus
    /// `hardening_modulus` (kinematic). The hardening modulus is the slope of the uniaxial stress
    /// against the plastic strain (0: perfectly plastic).
    Bilinear {
        yield_stress: f64,
        #[serde(default)]
        hardening_modulus: f64,
        #[serde(default)]
        hardening: Hardening,
    },
    /// Isotropic hardening by a table of yield stress against equivalent plastic strain, linear
    /// between the points and constant after the last. The first point is at plastic strain 0;
    /// the strains increase.
    Table { points: Vec<HardeningPoint> },
    /// Johnson–Cook flow stress (isotropic hardening): `a`, `b`, `n` the strain hardening, `c`
    /// the strain-rate sensitivity relative to `reference_strain_rate` (rates below it count as
    /// it), `m` the thermal softening between `room_temperature` and `melt_temperature`. With a
    /// `specific_heat`, plastic work heats the material adiabatically (the fraction
    /// `taylor_quinney` of it); without one the temperature stays at room temperature.
    JohnsonCook {
        a: f64,
        b: f64,
        n: f64,
        #[serde(default)]
        c: f64,
        #[serde(default = "one")]
        m: f64,
        #[serde(default = "one")]
        reference_strain_rate: f64,
        room_temperature: f64,
        melt_temperature: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        specific_heat: Option<f64>,
        #[serde(default = "default_taylor_quinney")]
        taylor_quinney: f64,
    },
    /// Drucker–Prager: a yield stress that rises with the pressure, for soil, rock, concrete and
    /// powders (D. C. Drucker, W. Prager, *Soil mechanics and plastic analysis or limit design*,
    /// Quart. Appl. Math. 10(2):157–165, 1952): q + a p ≤ b (c + H ε_p), q the von Mises stress, p
    /// the mean stress (tension positive), ε_p the equivalent plastic shear strain, a and b from
    /// the friction angle by `cone` ([`Cone::constants`]). Angles are in degrees.
    DruckerPrager {
        /// c, the shear strength at no pressure.
        cohesion: f64,
        /// φ, 0 to below 90.
        friction_angle: f64,
        /// ψ, 0 (it shears without a change of volume) to φ; φ (associated flow) when left out.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        dilation_angle: Option<f64>,
        /// H, the rise of the cohesion with the equivalent plastic strain.
        #[serde(default)]
        hardening_modulus: f64,
        #[serde(default)]
        cone: Cone,
    },
    /// Mohr–Coulomb: soil and rock, whose shear strength on a plane is c − σₙ tan φ (tension positive), without
    /// hardening; with no friction, Tresca's metal or undrained clay, of the shear strength c. Angles are in
    /// degrees.
    MohrCoulomb {
        /// c, the shear strength at no pressure.
        cohesion: f64,
        /// φ, 0 to below 90.
        friction_angle: f64,
        /// ψ, 0 (it shears without a change of volume) to φ; φ (associated flow) when left out.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        dilation_angle: Option<f64>,
    },
    /// A crushable foam (V. S. Deshpande, N. A. Fleck, J. Mech. Phys. Solids 48:1253–1283, 2000, the self-similar
    /// model): it yields under pressure as well as in shear, and loses volume as it is crushed.
    CrushableFoam {
        /// The stress of a pressed bar, its force over its current area, against its logarithmic plastic strain; never
        /// falling.
        points: Vec<HardeningPoint>,
        /// νₚ, the sideways plastic strain of a pressed bar over its axial one: 0 (most foams keep their width)
        /// to below 0.5 (no loss of volume, von Mises).
        #[serde(default)]
        plastic_poisson: f64,
    },
    /// Combined hardening for cyclic loading (J.-L. Chaboche, Int. J. Plasticity 5:247–302, 1989): the surface moves
    /// with the sum of its back stresses and its size goes from σ₀ to σ₀ + Q as σ₀ + Q (1 − e^(−b ε̄)).
    Chaboche {
        /// σ₀, half the elastic range at first.
        yield_stress: f64,
        /// Q, how much the size changes in the end: above 0 hardens under cycles, below 0 softens.
        #[serde(default)]
        saturation: f64,
        /// b, how fast it does.
        #[serde(default)]
        rate: f64,
        /// 1 to [`MAX_BACK_STRESSES`].
        back_stresses: Vec<BackStress>,
    },
    /// A porous metal (A. L. Gurson, J. Eng. Mater. Technol. 99:2–15, 1977; V. Tvergaard, Int. J. Fract. 17:389–407,
    /// 1981): its pores grow with the plastic volume strain and take its strength.
    Gurson {
        /// The yield stress of the metal between the pores against its plastic strain, never falling.
        points: Vec<HardeningPoint>,
        /// f₀, the share of the volume that is pores before any strain.
        initial_porosity: f64,
        /// Tvergaard's factor of the porosity; 1 is Gurson's own surface.
        #[serde(default = "tvergaard")]
        q1: f64,
        /// His factor of the mean stress.
        #[serde(default = "one")]
        q2: f64,
        /// His factor of the porosity's square: q₁² when left out.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        q3: Option<f64>,
    },
    /// Modified Cam-clay: soft clay and silt (K. H. Roscoe, J. B. Burland, in *Engineering Plasticity*, Cambridge 1968,
    /// 535–609), which packs and hardens under pressure and shears at one volume in the end.
    CamClay {
        /// M, the shear stress q over p + p_t (the mean pressure shifted by the tensile strength) at the critical state: 6 sin φ/(3 − sin φ).
        critical_slope: f64,
        /// p_c0, the largest mean pressure the soil has borne.
        preconsolidation: f64,
        /// p_t, the mean tension it bears.
        tensile_strength: f64,
        /// λ, the fall of the void ratio with ln p of soil pressed for the first time.
        compression_index: f64,
        /// κ, the same of soil unloaded and pressed again.
        swelling_index: f64,
        /// e₀, the volume of the pores over that of the grains before any strain.
        void_ratio: f64,
    },
    /// Hill 1948: a rolled or extruded metal whose strength and flow differ by direction, with isotropic
    /// hardening. The anisotropy is given by one of `lankford` and `yield_ratios`.
    Hill {
        /// The yield stress along the rolling direction (with `yield_ratios`, the reference one) against the
        /// equivalent plastic strain, never falling.
        points: Vec<HardeningPoint>,
        /// r₀, r₄₅ and r₉₀ ([`lankford_ratios`]).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        lankford: Option<[f64; 3]>,
        /// The yield stresses along 11, 22, 33, 12, 13 and 23 as shares of the reference one, the shear ones
        /// of it over √3; 1 is the direction along `rolling`, 3 along `normal`.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        yield_ratios: Option<[f64; 6]>,
        /// In the global axes.
        #[serde(default = "axis_x")]
        rolling: [f64; 3],
        /// In the global axes, square to `rolling`.
        #[serde(default = "axis_z")]
        normal: [f64; 3],
    },
}

/// The angles of friction and dilation, in degrees.
fn check_angles(friction: f64, dilation: Option<f64>) -> Result<()> {
    if !(0.0..90.0).contains(&friction) {
        return Err(Error::Invalid(format!("the friction angle is from 0 to below 90 degrees, got {friction}")));
    }
    match dilation {
        Some(psi) if !(0.0..=friction).contains(&psi) => {
            Err(Error::Invalid(format!("the dilation angle is from 0 to the friction angle, {friction} degrees, got {psi} (more would make energy)")))
        }
        _ => Ok(()),
    }
}

/// Hardening points: from plastic strain 0, the strains rising, the stresses positive.
fn check_points(points: &[HardeningPoint]) -> Result<()> {
    if points.is_empty() || points.len() > MAX_TABLE_POINTS {
        return Err(Error::Invalid(format!("a hardening table has 1 to {MAX_TABLE_POINTS} points, got {}", points.len())));
    }
    if points.first().is_some_and(|p| p.strain != 0.0) {
        return Err(Error::Invalid("a hardening table starts at plastic strain 0".into()));
    }
    for p in points {
        nonnegative("plastic strain", p.strain)?;
        positive("yield stress", p.stress)?;
    }
    if points.windows(2).any(|w| w.get(1).map(|b| b.strain) <= w.first().map(|a| a.strain)) {
        return Err(Error::Invalid("the plastic strains of a hardening table must increase".into()));
    }
    Ok(())
}

/// [`check_points`], of a curve that must not fall.
fn check_rising(points: &[HardeningPoint], what: &str) -> Result<()> {
    check_points(points)?;
    if points.windows(2).any(|w| w.get(1).map(|b| b.stress) < w.first().map(|a| a.stress)) {
        return Err(Error::Invalid(format!("the yield stress of {what} must not fall")));
    }
    Ok(())
}

/// Whether a foam of these elastic constants is stiff enough for its strength: with k = 1 − 2νₚ the logarithmic volume that a
/// pressed bar loses with its plastic strain, k times the stress is below 3G/C and Kα²/C (α² = 9(½ − νₚ)/(1 + νₚ),
/// C = 1 + α²/9), so that the return to the yield surface has one solution.
fn check_foam(young: f64, poisson: f64, points: &[HardeningPoint], plastic_poisson: f64) -> Result<()> {
    let shape = 9.0 * (0.5 - plastic_poisson) / (1.0 + plastic_poisson);
    let loss = 1.0 - 2.0 * plastic_poisson;
    let (shear, bulk) = (young / (2.0 * (1.0 + poisson)), young / (3.0 * (1.0 - 2.0 * poisson)));
    let most = (3.0 * shear).min(bulk * shape) / (loss * (1.0 + shape / 9.0));
    match points.last() {
        Some(p) if !(p.stress < most) => Err(Error::Invalid(format!(
            "the foam's stress of {:e} Pa is too large beside its Young's modulus of {young:e} Pa: at most {most:e} Pa; end the curve earlier or give the modulus of the solid it packs to",
            p.stress
        ))),
        _ => Ok(()),
    }
}

/// Hill's yield stresses along 11, 22, 33, 12, 13 and 23, as shares of the rolling direction's (the shear
/// ones of it over √3), of a sheet whose width strain over its thickness strain is r₀, r₄₅ and r₉₀ when it
/// is pulled at 0°, 45° and 90° to the rolling direction (R. Hill, 1948). Shear through the thickness is as
/// in an isotropic sheet: the three do not say.
pub fn lankford_ratios(r: &[f64; 3]) -> [f64; 6] {
    let [r0, r45, r90] = *r;
    let across = r90 * (1.0 + r0);
    [1.0, (across / (r0 * (1.0 + r90))).sqrt(), (across / (r0 + r90)).sqrt(), (3.0 * across / ((r0 + r90) * (1.0 + 2.0 * r45))).sqrt(), 1.0, 1.0]
}

fn axis_x() -> [f64; 3] {
    [1.0, 0.0, 0.0]
}

fn axis_z() -> [f64; 3] {
    [0.0, 0.0, 1.0]
}

/// The largest and, inverted, the smallest r-value or yield ratio of a Hill material.
const MAX_ANISOTROPY: f64 = 100.0;
/// How far from square, as a cosine, the rolling direction and the normal may be.
const SQUARE: f64 = 1e-3; // unit-factors: a cosine, not a conversion

/// The rolling, transverse and normal directions, of length 1, as rows; none when the two given are not
/// square to each other.
fn sheet_axes(rolling: &[f64; 3], normal: &[f64; 3]) -> Option<[[f64; 3]; 3]> {
    let dot = |a: &[f64; 3], b: &[f64; 3]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let unit = |v: &[f64; 3]| {
        // By the largest first, so that no square is out of range.
        let most = v.iter().fold(0.0f64, |m, x| m.max(x.abs()));
        let v = v.map(|x| x / most);
        let size = dot(&v, &v).sqrt();
        (most > 0.0 && size.is_finite()).then(|| v.map(|x| x / size))
    };
    let (one, three) = (unit(rolling)?, unit(normal)?);
    let off = dot(&one, &three);
    if !(off.abs() <= SQUARE) {
        return None;
    }
    let three = unit(&std::array::from_fn(|k| three[k] - off * one[k]))?;
    let two = [three[1] * one[2] - three[2] * one[1], three[2] * one[0] - three[0] * one[2], three[0] * one[1] - three[1] * one[0]];
    Some([one, two, three])
}

fn one() -> f64 {
    1.0
}

/// Tvergaard's q₁, fitted to the plane strain bifurcation of a metal with rows of pores (Int. J. Fract. 17:389–407, 1981).
fn tvergaard() -> f64 {
    1.5
}

/// The largest hardening (1 + e₀)/(λ − κ) of a Cam-clay soil; a stiff clay's is about 100.
const MAX_CLAY_HARDENING: f64 = 1e4;

/// The largest factor of a porous metal's surface.
const MAX_POROUS_FACTOR: f64 = 10.0;

fn default_taylor_quinney() -> f64 {
    0.9
}

impl Plastic {
    /// The name of the kind, for messages.
    pub fn name(&self) -> &'static str {
        match self {
            Plastic::Bilinear { .. } => "bilinear plasticity",
            Plastic::Table { .. } => "tabulated plasticity",
            Plastic::JohnsonCook { .. } => "Johnson–Cook plasticity",
            Plastic::DruckerPrager { .. } => "Drucker–Prager plasticity",
            Plastic::MohrCoulomb { .. } => "Mohr–Coulomb plasticity",
            Plastic::CrushableFoam { .. } => "crushable foam plasticity",
            Plastic::Chaboche { .. } => "Chaboche plasticity",
            Plastic::Gurson { .. } => "Gurson plasticity",
            Plastic::CamClay { .. } => "Cam-clay plasticity",
            Plastic::Hill { .. } => "Hill plasticity",
        }
    }

    /// The initial yield stress (at zero plastic strain, the reference rate and room
    /// temperature); the uniaxial compressive one of a Drucker–Prager, Mohr–Coulomb or Cam-clay material; a porous metal's
    /// between its pores.
    pub fn initial_yield(&self) -> f64 {
        match self {
            Plastic::Bilinear { yield_stress, .. } | Plastic::Chaboche { yield_stress, .. } => *yield_stress,
            Plastic::Table { points } | Plastic::Hill { points, .. } | Plastic::CrushableFoam { points, .. } | Plastic::Gurson { points, .. } => {
                points.first().map_or(0.0, |p| p.stress)
            }
            Plastic::JohnsonCook { a, .. } => *a,
            // q = σ and a mean pressure of σ/3 on the ellipse: (1/M² + 1/9) σ² − (p_c − p_t) σ/3 − p_c p_t = 0.
            Plastic::CamClay { critical_slope, preconsolidation, tensile_strength, .. } => {
                let a = 1.0 / (critical_slope * critical_slope) + 1.0 / 9.0;
                let half = (preconsolidation - tensile_strength) / 6.0;
                (half + (half * half + a * preconsolidation * tensile_strength).sqrt()) / a
            }
            // q = σ and p = −σ/3.
            Plastic::DruckerPrager { cohesion, friction_angle, cone, .. } => {
                let (a, b) = cone.constants(*friction_angle);
                b * cohesion / (1.0 - a / 3.0)
            }
            Plastic::MohrCoulomb { cohesion, friction_angle, .. } => {
                let phi = friction_angle.to_radians();
                2.0 * cohesion * libm::cos(phi) / (1.0 - libm::sin(phi))
            }
        }
    }

    /// Of a Hill material: its yield ratios and its axes 1, 2 and 3 as rows.
    pub fn anisotropy(&self) -> Option<([f64; 6], [[f64; 3]; 3])> {
        let Plastic::Hill { lankford, yield_ratios, rolling, normal, .. } = self else { return None };
        Some((lankford.as_ref().map(lankford_ratios).or(*yield_ratios)?, sheet_axes(rolling, normal)?))
    }

    pub fn validate(&self) -> Result<()> {
        match self {
            Plastic::Bilinear { yield_stress, hardening_modulus, .. } => {
                positive("yield stress", *yield_stress)?;
                nonnegative("hardening modulus", *hardening_modulus)?;
            }
            Plastic::Table { points } => {
                check_points(points)?;
            }
            Plastic::JohnsonCook { a, b, n, c, m, reference_strain_rate, room_temperature, melt_temperature, specific_heat, taylor_quinney } => {
                positive("A", *a)?;
                nonnegative("B", *b)?;
                nonnegative("n", *n)?;
                nonnegative("C", *c)?;
                positive("m", *m)?;
                positive("reference strain rate", *reference_strain_rate)?;
                finite("room temperature", *room_temperature)?;
                finite("melt temperature", *melt_temperature)?;
                if !(melt_temperature > room_temperature) {
                    return Err(Error::Invalid(format!(
                        "the melt temperature {melt_temperature} must be above the room temperature {room_temperature}"
                    )));
                }
                if let Some(cp) = specific_heat {
                    positive("specific heat", *cp)?;
                }
                if !(0.0..=1.0).contains(taylor_quinney) {
                    return Err(Error::Invalid(format!("the Taylor–Quinney fraction is in [0, 1], got {taylor_quinney}")));
                }
            }
            Plastic::DruckerPrager { cohesion, friction_angle, dilation_angle, hardening_modulus, cone: _ } => {
                positive("cohesion", *cohesion)?;
                nonnegative("hardening modulus", *hardening_modulus)?;
                check_angles(*friction_angle, *dilation_angle)?;
            }
            Plastic::MohrCoulomb { cohesion, friction_angle, dilation_angle } => {
                positive("cohesion", *cohesion)?;
                check_angles(*friction_angle, *dilation_angle)?;
            }
            Plastic::CrushableFoam { points, plastic_poisson } => {
                check_rising(points, "a crushable foam")?;
                if !(0.0..0.5).contains(plastic_poisson) {
                    return Err(Error::Invalid(format!("the plastic Poisson's ratio is from 0 to below 0.5, got {plastic_poisson}")));
                }
            }
            Plastic::CamClay { critical_slope, preconsolidation, tensile_strength, compression_index, swelling_index, void_ratio } => {
                // 3 is a friction angle of 90 degrees.
                if !(*critical_slope > 0.0 && *critical_slope < 3.0) {
                    return Err(Error::Invalid(format!("the critical state slope is above 0 and below 3, got {critical_slope}")));
                }
                positive("preconsolidation pressure", *preconsolidation)?;
                positive("tensile strength", *tensile_strength)?;
                nonnegative("swelling index", *swelling_index)?;
                positive("compression index", *compression_index)?;
                positive("void ratio", *void_ratio)?;
                if tensile_strength >= preconsolidation {
                    return Err(Error::Invalid("the tensile strength of a Cam-clay soil is below its preconsolidation pressure".into()));
                }
                // The yield surface squares the slope, the pressures and their sum: each must stay finite,
                // and the slope's square must not vanish or overflow when inverted.
                let slope_sq = critical_slope * critical_slope;
                let scale = critical_slope * (preconsolidation + tensile_strength);
                if !(slope_sq >= f64::MIN_POSITIVE
                    && (1.0 / slope_sq).is_finite()
                    && (scale * scale).is_finite()
                    && (preconsolidation * preconsolidation).is_finite())
                {
                    return Err(Error::Invalid(
                        "the critical state slope and pressures of this Cam-clay soil are outside the representable range".into(),
                    ));
                }
                if !(compression_index > swelling_index && (1.0 + void_ratio) / (compression_index - swelling_index) <= MAX_CLAY_HARDENING) {
                    return Err(Error::Invalid(format!(
                        "the compression index {compression_index} must be above the swelling index {swelling_index}, by at least (1 + void ratio)/{MAX_CLAY_HARDENING}"
                    )));
                }
            }
            Plastic::Gurson { points, initial_porosity, q1, q2, q3 } => {
                check_rising(points, "a porous metal")?;
                positive("initial porosity", *initial_porosity)?;
                let q3 = q3.unwrap_or(q1 * q1);
                for (what, q) in [("q1", *q1), ("q2", *q2)] {
                    if !(q > 0.0 && q <= MAX_POROUS_FACTOR) {
                        return Err(Error::Invalid(format!("{what} is above 0 and at most {MAX_POROUS_FACTOR}, got {q}")));
                    }
                }
                if !(0.0..=q1 * q1).contains(&q3) {
                    return Err(Error::Invalid(format!("q3 is from 0 to q1 squared, {}, got {q3}", q1 * q1)));
                }
                // The surface without stress, 2q₁f − 1 − q₃f², reaches 0 here.
                let limit = 1.0 / (q1 + (q1 * q1 - q3).sqrt());
                // A porosity of one is all pores: the solid share vanishes, and the surface's ratio is 0/0 at the start.
                if *initial_porosity >= 1.0 || initial_porosity >= &limit {
                    return Err(Error::Invalid(format!(
                        "an initial porosity of {initial_porosity} leaves no strength: with these factors it is below {limit}"
                    )));
                }
            }
            Plastic::Chaboche { yield_stress, saturation, rate, back_stresses } => {
                positive("yield stress", *yield_stress)?;
                finite("saturation", *saturation)?;
                positive("yield stress and saturation together", yield_stress + saturation)?;
                nonnegative("rate", *rate)?;
                if !(1..=MAX_BACK_STRESSES).contains(&back_stresses.len()) {
                    return Err(Error::Invalid(format!(
                        "a Chaboche material has 1 to {MAX_BACK_STRESSES} back stresses, got {}",
                        back_stresses.len()
                    )));
                }
                for b in back_stresses {
                    positive("back stress modulus", b.modulus)?;
                    nonnegative("back stress recovery", b.recovery)?;
                }
            }
            Plastic::Hill { points, lankford, yield_ratios, rolling, normal } => {
                check_rising(points, "a Hill material")?;
                if lankford.is_some() == yield_ratios.is_some() {
                    return Err(Error::Invalid("a Hill material needs its r-values (`lankford`) or its `yield_ratios`, and not both".into()));
                }
                let within = |v: &f64| (1.0 / MAX_ANISOTROPY..=MAX_ANISOTROPY).contains(v);
                if !lankford.iter().flatten().chain(yield_ratios.iter().flatten()).all(within) {
                    return Err(Error::Invalid(format!("r-values and yield ratios are from {} to {MAX_ANISOTROPY}", 1.0 / MAX_ANISOTROPY)));
                }
                if let Some([a, b, c, ..]) = yield_ratios.map(|r| r.map(|r| 1.0 / (r * r))) {
                    // F G + G H + H F of Hill's constants, times 4: above 0 where the surface is closed.
                    if 2.0 * (a * b + b * c + c * a) - a * a - b * b - c * c <= 0.0 {
                        return Err(Error::Invalid("the yield ratios 11, 22 and 33 are too far apart for a closed yield surface".into()));
                    }
                }
                if sheet_axes(rolling, normal).is_none() {
                    return Err(Error::Invalid("the rolling direction and the normal must be directions at right angles to each other".into()));
                }
            }
        }
        Ok(())
    }
}

/// A property given per material axis: one value for every direction, or three along the
/// material axes 1, 2, 3 (the global X, Y, Z until material orientations land).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Directional {
    Isotropic(f64),
    Orthotropic([f64; 3]),
}

impl Directional {
    /// The values along the three axes.
    pub fn axes(self) -> [f64; 3] {
        match self {
            Directional::Isotropic(v) => [v; 3],
            Directional::Orthotropic(v) => v,
        }
    }
}

/// Heat conduction and thermal expansion.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Thermal {
    /// Conductivity k (power per length per temperature): q = −k ∇T.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub conductivity: Option<Directional>,
    /// Specific heat c (energy per mass per temperature); with the density, the heat capacity
    /// of transient heat transfer.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub specific_heat: Option<f64>,
    /// Linear expansion coefficient α (strain per temperature): ε_th = α (T − T_ref).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub expansion: Option<Directional>,
    /// The temperature at which thermal strain is zero (kelvin; 0 °C when left out).
    #[serde(default = "celsius_zero")]
    pub reference_temperature: f64,
}

fn celsius_zero() -> f64 {
    crate::units::CELSIUS_ZERO
}

impl Default for Thermal {
    fn default() -> Self {
        Thermal { conductivity: None, specific_heat: None, expansion: None, reference_temperature: celsius_zero() }
    }
}

impl Thermal {
    pub fn validate(&self) -> Result<()> {
        if let Some(k) = self.conductivity {
            for v in k.axes() {
                positive("conductivity", v)?;
            }
        }
        if let Some(c) = self.specific_heat {
            positive("specific heat", c)?;
        }
        if let Some(a) = self.expansion {
            for v in a.axes() {
                finite("expansion coefficient", v)?;
            }
        }
        finite("reference temperature", self.reference_temperature)?;
        if self.conductivity.is_none() && self.specific_heat.is_none() && self.expansion.is_none() {
            return Err(Error::Invalid("thermal properties need a conductivity, a specific heat or an expansion coefficient".into()));
        }
        Ok(())
    }
}

/// Damage that accumulates with plastic strain; a material point fails when it reaches 1.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum Damage {
    /// Johnson–Cook fracture strain ε_f = (d1 + d2 e^{d3 σ*})(1 + d4 ln ε̇*)(1 + d5 T*), with σ*
    /// the mean stress over the von Mises stress; ε̇* and T* as in Johnson–Cook plasticity (`d4`
    /// and `d5` need it).
    JohnsonCook {
        d1: f64,
        d2: f64,
        d3: f64,
        #[serde(default)]
        d4: f64,
        #[serde(default)]
        d5: f64,
    },
}

/// When elements of the material are removed from the analysis (eroded), besides failing by
/// [`Damage`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Erosion {
    /// The equivalent plastic strain at which an element erodes.
    pub plastic_strain: f64,
}

/// Melting and freezing: the latent heat released between the liquidus and the solidus, over
/// which the liquid fraction falls from 1 to 0 (linearly in temperature; an equal solidus and
/// liquidus is a pure substance's isothermal front). A fluid domain of the material stops
/// flowing where it has frozen (lattice Boltzmann, `fieldcraft_lbm::flow`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PhaseChange {
    /// Latent heat L (energy per mass) of melting.
    pub latent_heat: f64,
    /// Below it the material is solid (kelvin).
    pub solidus: f64,
    /// Above it the material is liquid (kelvin); at least the solidus.
    pub liquidus: f64,
}

impl PhaseChange {
    pub fn validate(&self) -> Result<()> {
        positive("latent heat", self.latent_heat)?;
        finite("solidus", self.solidus)?;
        finite("liquidus", self.liquidus)?;
        if !(self.liquidus >= self.solidus) {
            return Err(Error::Invalid(format!("the liquidus {} is below the solidus {}", self.liquidus, self.solidus)));
        }
        Ok(())
    }
}

fn magnetization_is_zero(m: &[f64; 2]) -> bool {
    m[0] == 0.0 && m[1] == 0.0
}

/// What a material does to electric and magnetic fields: its relative permittivity εᵣ and
/// permeability μᵣ (dimensionless, both 1 in vacuum and nearly so in air), real and constant: a
/// lossless, linear, isotropic medium (docs/rfc/0001-electromagnetics.md §1). Magnetostatic steps
/// also take an optional in-plane remnant magnetization \(\mathbf{M}\) (docs/rfc/0004-magnetostatics.md).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Electromagnetic {
    #[serde(default = "one")]
    pub permittivity: f64,
    #[serde(default = "one")]
    pub permeability: f64,
    /// Remnant magnetization in the XY plane (A/m). Magnetostatic steps use it as a piecewise-constant
    /// \(\mathbf{M}\) per material; high-frequency steps ignore it.
    #[serde(default, skip_serializing_if = "magnetization_is_zero")]
    pub magnetization: [f64; 2],
}

impl Default for Electromagnetic {
    fn default() -> Electromagnetic {
        Electromagnetic { permittivity: 1.0, permeability: 1.0, magnetization: [0.0, 0.0] }
    }
}

/// The largest relative permittivity or permeability, and the reciprocal of the smallest. It is
/// more than a hundredfold above every material known (μᵣ of about 1e6 for supermalloy,
/// R. M. Bozorth, *Ferromagnetism*, Van Nostrand 1951; εᵣ of about 1e5 for CaCu₃Ti₄O₁₂,
/// M. A. Subramanian et al., J. Solid State Chem. 151:323–325, 2000), and it keeps 1/μᵣ, εᵣμᵣ
/// and their quotients (within 1e±16) far from overflow and underflow.
pub const MAX_RELATIVE: f64 = 1e8;

impl Electromagnetic {
    pub fn validate(&self) -> Result<()> {
        for (what, v) in [("relative permittivity", self.permittivity), ("relative permeability", self.permeability)] {
            if !(1.0 / MAX_RELATIVE..=MAX_RELATIVE).contains(&crate::positive(what, v)?) {
                return Err(Error::Invalid(format!("{what} must be between {:e} and {MAX_RELATIVE:e}, got {v}", 1.0 / MAX_RELATIVE)));
            }
        }
        for (axis, v) in [("x", self.magnetization[0]), ("y", self.magnetization[1])] {
            crate::finite(&format!("magnetization {axis}"), v)?;
            if v.abs() > MAX_RELATIVE {
                return Err(Error::Invalid(format!("magnetization {axis} is at most {MAX_RELATIVE:e} A/m, got {v}")));
            }
        }
        Ok(())
    }
}

/// Explicit material strengths for post-processing, in the model's stress units.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Strength {
    #[serde(rename = "yield")]
    pub yield_strength: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ultimate: Option<f64>,
}

impl Strength {
    pub fn validate(&self) -> Result<()> {
        positive("yield strength", self.yield_strength)?;
        if !(self.yield_strength * self.yield_strength).is_finite() {
            return Err(Error::Invalid("yield strength is too large to square in stress calculations".into()));
        }
        if let Some(ultimate) = self.ultimate {
            positive("ultimate strength", ultimate)?;
            if !(ultimate * ultimate).is_finite() {
                return Err(Error::Invalid("ultimate strength is too large to square in stress calculations".into()));
            }
        }
        Ok(())
    }
}

/// One point of a tabulated S-N curve: the stress amplitude of a fully reversed cycle (stress
/// ratio R = −1) and the cycles to failure at it.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SnPoint {
    /// Cycles to failure N (at least half a cycle: one reversal).
    pub cycles: f64,
    /// Stress amplitude S_a at that life.
    pub amplitude: f64,
}

/// The stress-life curve of fully reversed cycles: the stress amplitude a smooth specimen of the
/// material survives for N cycles. Evaluated by `fieldcraft_fem::fatigue`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum SnCurve {
    /// Basquin's relation in reversals, σ_a = σ_f′ (2N)^b (O. H. Basquin, *The exponential law
    /// of endurance tests*, Proc. ASTM 10 (1910) 625–630, in the form of N. E. Dowling,
    /// *Mechanical Behavior of Materials*, 4th ed., 2013, chapter 9): `coefficient` σ_f′ and
    /// `exponent` b. The cycle form S = A N^b of the same curve has A = σ_f′ 2^b.
    Basquin { coefficient: f64, exponent: f64 },
    /// Points of amplitude against cycles, cycles rising and amplitudes falling, joined by
    /// straight lines on log-log axes.
    Table { points: Vec<SnPoint> },
}

/// Stress-life (S-N) fatigue data of a material, for the fatigue post-processing of linear static
/// results (`model.fatigue.set`): the curve and its endurance limit only. The strengths the
/// assessment reads (the ultimate strength of the Goodman and Gerber corrections and of the
/// static check, the yield strength of Soderberg's and of the yield check) are the material's
/// own [`Strength`], so a material has one yield strength. The data is the user's: FieldCraft
/// ships none.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Fatigue {
    /// The fully reversed S-N curve.
    pub curve: SnCurve,
    /// The stress amplitude (fully reversed) below which the life is infinite: the curve is cut
    /// there (its knee). Without it the curve goes on falling at every life.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub endurance_limit: Option<f64>,
}

impl Fatigue {
    /// The most points a tabulated curve holds.
    pub const MAX_POINTS: usize = 64;
    /// The longest life a table point may give, in cycles.
    pub const MAX_CYCLES: f64 = 1e30;

    /// The curve's amplitude at its short-life end: σ_f′ for Basquin (the amplitude at one
    /// reversal, half a cycle), the first point's amplitude for a table (at that point's own
    /// cycles).
    pub fn top(&self) -> f64 {
        match &self.curve {
            SnCurve::Basquin { coefficient, .. } => *coefficient,
            SnCurve::Table { points } => points.first().map_or(f64::NAN, |p| p.amplitude),
        }
    }

    pub fn validate(&self) -> Result<()> {
        match &self.curve {
            SnCurve::Basquin { coefficient, exponent } => {
                positive("the fatigue strength coefficient σ_f′", *coefficient)?;
                if !(*exponent > -1.0 && *exponent < 0.0) {
                    return Err(Error::Invalid(format!(
                        "the fatigue strength exponent b must be between -1 and 0 (metals are about -0.05 to -0.15), got {exponent}"
                    )));
                }
            }
            SnCurve::Table { points } => {
                if points.len() < 2 {
                    return Err(Error::Invalid("a tabulated S-N curve needs at least two points".into()));
                }
                if points.len() > Self::MAX_POINTS {
                    return Err(Error::Invalid(format!("{} S-N points; at most {} are supported", points.len(), Self::MAX_POINTS)));
                }
                for (i, p) in points.iter().enumerate() {
                    if !(0.5..=Self::MAX_CYCLES).contains(&p.cycles) {
                        return Err(Error::Invalid(format!(
                            "S-N point {}: the cycles must be from 0.5 (one reversal) to {:e}, got {}",
                            i + 1,
                            Self::MAX_CYCLES,
                            p.cycles
                        )));
                    }
                    positive(&format!("the amplitude of S-N point {}", i + 1), p.amplitude)?;
                }
                for (i, w) in points.windows(2).enumerate() {
                    if let [a, b] = w
                        && !(b.cycles > a.cycles && b.amplitude < a.amplitude)
                    {
                        return Err(Error::Invalid(format!(
                            "S-N points {} and {}: the cycles must rise and the amplitudes fall from one point to the next",
                            i + 1,
                            i + 2
                        )));
                    }
                }
            }
        }
        if let Some(e) = self.endurance_limit {
            positive("the endurance limit", e)?;
            if !(e < self.top()) {
                return Err(Error::Invalid(format!(
                    "the endurance limit {e} must be below the curve's amplitude at its short-life end, {}",
                    self.top()
                )));
            }
            if let SnCurve::Table { points } = &self.curve
                && let Some(last) = points.last()
                && e > last.amplitude
            {
                return Err(Error::Invalid(format!(
                    "the endurance limit {e} is above the table's last point ({}): it would cut off part of the curve you gave; end the table at the knee or lower the limit",
                    last.amplitude
                )));
            }
        }
        Ok(())
    }
}

/// A material.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Material {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub elastic: Option<Elastic>,
    /// Explicit strengths; not inferred from elasticity, plasticity or a library entry.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub strength: Option<Strength>,
    /// Relative permittivity and permeability, for electromagnetic steps.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub electromagnetic: Option<Electromagnetic>,
    /// Large-strain behaviour in nonlinear steps, built on the isotropic elastic constants.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hyperelastic: Option<Hyperelastic>,
    /// Mass per volume, needed by frequency steps, gravity and transient heat transfer.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub density: Option<f64>,
    /// How it flows, for fluid domains (needs a density).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fluid: Option<Fluid>,
    /// Von Mises plasticity (explicit dynamics and nonlinear static steps; the linear solvers use
    /// the elastic constants alone).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plastic: Option<Plastic>,
    /// Damage to failure (explicit dynamics: a failed element erodes).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub damage: Option<Damage>,
    /// Erosion criteria (explicit dynamics).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub erosion: Option<Erosion>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thermal: Option<Thermal>,
    /// Specific volume (and so density) as a function of temperature and pressure: the
    /// two-domain Tait equation of a polymer ([`Pvt::evaluate`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pvt: Option<Pvt>,
    /// Latent heat of melting and freezing (needs a specific heat).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub phase_change: Option<PhaseChange>,
    /// Properties that follow the temperature ([`crate::curves`]); each table needs its constant.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature_dependent: Option<TemperatureDependent>,
    /// Stress-life fatigue data, read only by the fatigue post-processing (no solver reads it,
    /// so it is left out of what a step's result depends on: [`Model::step_inputs`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fatigue: Option<Fatigue>,
}

impl Material {
    pub fn validate(&self) -> Result<()> {
        if self.elastic.is_none()
            && self.density.is_none()
            && self.fluid.is_none()
            && self.thermal.is_none()
            && self.pvt.is_none()
            && self.electromagnetic.is_none()
        {
            return Err(Error::Invalid(
                "a material needs elastic constants, a density, fluid behaviour, thermal properties, PVT behaviour or electromagnetic properties"
                    .into(),
            ));
        }
        if let Some(strength) = &self.strength {
            strength.validate()?;
        }
        if let Some(em) = &self.electromagnetic {
            em.validate()?;
        }
        if let Some(f) = &self.fluid {
            f.validate()?;
            if self.density.is_none() {
                return Err(Error::Invalid("a fluid needs a density".into()));
            }
        }
        if let Some(e) = &self.elastic {
            e.validate()?;
        }
        if let Some(h) = &self.hyperelastic {
            if !matches!(self.elastic, Some(Elastic::Isotropic { .. })) {
                return Err(Error::Invalid(format!("{} hyperelasticity needs isotropic elastic constants", h.name())));
            }
            if self.plastic.is_some() {
                return Err(Error::Invalid(format!("plasticity of a {} hyperelastic material is not supported yet", h.name())));
            }
            if let Some(Elastic::Isotropic { young, poisson }) = self.elastic {
                h.validate(Hyperelastic::moduli(young, poisson).0)?;
            }
        }
        if let Some(d) = self.density {
            positive("density", d)?;
        }
        if let Some(p) = &self.plastic {
            if !matches!(self.elastic, Some(Elastic::Isotropic { .. })) {
                return Err(Error::Invalid(format!("{} needs isotropic elastic constants", p.name())));
            }
            p.validate()?;
            if let (Plastic::CrushableFoam { points, plastic_poisson }, Some(Elastic::Isotropic { young, poisson })) = (p, self.elastic) {
                check_foam(young, poisson, points, *plastic_poisson)?;
            }
        }
        if let Some(Damage::JohnsonCook { d1, d2, d3, d4, d5 }) = self.damage {
            for (what, v) in [("D1", d1), ("D2", d2), ("D3", d3), ("D4", d4), ("D5", d5)] {
                finite(what, v)?;
            }
            match &self.plastic {
                None => return Err(Error::Invalid("damage needs plasticity (it accumulates with the plastic strain)".into())),
                Some(Plastic::JohnsonCook { .. }) => {}
                Some(p @ (Plastic::DruckerPrager { .. } | Plastic::MohrCoulomb { .. } | Plastic::CrushableFoam { .. } | Plastic::Hill { .. })) => {
                    return Err(Error::Invalid(format!("Johnson–Cook damage is for von Mises plasticity, not {}", p.name())));
                }
                Some(p @ (Plastic::Chaboche { .. } | Plastic::Gurson { .. } | Plastic::CamClay { .. })) => {
                    return Err(Error::Invalid(format!("Johnson–Cook damage acts in explicit dynamics, which does not take {}", p.name())));
                }
                Some(_) if d4 != 0.0 || d5 != 0.0 => {
                    return Err(Error::Invalid(
                        "the damage terms D4 and D5 need Johnson–Cook plasticity (its reference strain rate and temperatures)".into(),
                    ));
                }
                Some(_) => {}
            }
        }
        if let Some(e) = self.erosion {
            positive("erosion plastic strain", e.plastic_strain)?;
            if self.plastic.is_none() {
                return Err(Error::Invalid("a plastic-strain erosion criterion needs plasticity".into()));
            }
        }
        if let Some(t) = &self.thermal {
            t.validate()?;
        }
        if let Some(p) = &self.pvt {
            p.validate()?;
        }
        if let Some(p) = &self.phase_change {
            p.validate()?;
            if self.thermal.and_then(|t| t.specific_heat).is_none() {
                return Err(Error::Invalid("a phase change needs the material's specific heat".into()));
            }
        }
        if let Some(d) = &self.temperature_dependent {
            self.validate_tables(d)?;
        }
        if let Some(f) = &self.fatigue {
            f.validate().map_err(|e| match e {
                Error::Invalid(m) => Error::Invalid(format!("fatigue: {m}")),
                e => e,
            })?;
        }
        Ok(())
    }

    /// Each temperature table is well formed and has its constant: an isotropic conductivity, a
    /// specific heat, a density, a Newtonian viscosity.
    fn validate_tables(&self, d: &TemperatureDependent) -> Result<()> {
        if d.is_empty() {
            return Err(Error::Invalid("temperature-dependent properties need at least one table".into()));
        }
        for (what, t) in d.tables() {
            t.validate(what)?;
        }
        let thermal = self.thermal.as_ref();
        let missing = [
            (
                d.conductivity.is_some() && !matches!(thermal.and_then(|t| t.conductivity), Some(Directional::Isotropic(_))),
                "a conductivity table needs an isotropic conductivity",
            ),
            (d.specific_heat.is_some() && thermal.and_then(|t| t.specific_heat).is_none(), "a specific heat table needs a specific heat"),
            (d.density.is_some() && self.density.is_none(), "a density table needs a density"),
            (d.viscosity.is_some() && self.fluid.and_then(|f| f.newtonian()).is_none(), "a viscosity table needs a Newtonian fluid"),
        ];
        match missing.iter().find(|(m, _)| *m) {
            Some((_, why)) => Err(Error::Invalid(format!("{why} (the constant solvers use where they do not follow the table)"))),
            None => Ok(()),
        }
    }
}

impl Model {
    pub fn materials(&self) -> &std::collections::BTreeMap<String, Material> {
        &self.materials
    }

    pub fn material(&self, name: &str) -> Option<&Material> {
        self.materials.get(name)
    }

    /// The hyperelastic materials some section uses, by name.
    pub fn hyperelastic_in_use(&self) -> std::collections::BTreeSet<&str> {
        self.sections.values().map(|s| s.material.as_str()).filter(|m| self.material(m).is_some_and(|m| m.hyperelastic.is_some())).collect()
    }

    pub fn add_material(&mut self, name: &str, material: Material) -> Result<()> {
        material.validate().map_err(|e| context("material", name, e))?;
        insert_new(&mut self.materials, "material", name, material)
    }

    pub fn replace_material(&mut self, name: &str, material: Material) -> Result<()> {
        material.validate().map_err(|e| context("material", name, e))?;
        self.check_material_fits_fluid_domains(name, &material)?;
        self.check_material_fits_fluid_regions(name, &material)?;
        replace_existing(&mut self.materials, "material", name, material)
    }

    /// The definitions that refer to a material, as `kind \`name\`` strings.
    pub fn material_users(&self, name: &str) -> Vec<String> {
        let mut users: Vec<String> = self.sections.iter().filter(|(_, s)| s.material == name).map(|(n, _)| format!("section `{n}`")).collect();
        users.extend(self.fluid_domains_of_material(name).map(|n| format!("fluid domain `{n}`")));
        users.extend(self.fluid_regions_of_material(name).map(|n| format!("fluid region `{n}`")));
        users
    }

    pub fn remove_material(&mut self, name: &str) -> Result<()> {
        not_in_use("material", name, self.material_users(name))?;
        remove_existing(&mut self.materials, "material", name).map(|_| ())
    }
}

#[cfg(test)]
mod fatigue_tests {
    use super::*;
    use serde_json::json;

    fn steel(fatigue: serde_json::Value) -> serde_json::Result<Material> {
        serde_json::from_value(json!({"elastic": {"type": "isotropic", "young": 2.0e11, "poisson": 0.3}, "fatigue": fatigue}))
    }

    #[test]
    fn fatigue_data_round_trips_and_a_material_without_it_reads_as_before() {
        let m = steel(json!({"curve": {"type": "basquin", "coefficient": 1.0e9, "exponent": -0.1}, "endurance_limit": 3.0e8})).unwrap();
        m.validate().unwrap();
        let json = serde_json::to_value(&m).unwrap();
        assert_eq!(serde_json::from_value::<Material>(json.clone()).unwrap(), m);
        assert_eq!(json["fatigue"]["curve"], json!({"type": "basquin", "coefficient": 1.0e9, "exponent": -0.1}));
        let plain = Material { fatigue: None, ..m };
        assert!(serde_json::to_value(&plain).unwrap().get("fatigue").is_none());
        let table =
            steel(json!({"curve": {"type": "table", "points": [{"cycles": 1e3, "amplitude": 5e8}, {"cycles": 1e6, "amplitude": 2.5e8}]}})).unwrap();
        table.validate().unwrap();
        assert_eq!(table.fatigue.as_ref().map(Fatigue::top), Some(5e8));
    }

    #[test]
    fn hostile_fatigue_data_is_refused() {
        let basquin = |c: serde_json::Value, b: serde_json::Value| json!({"curve": {"type": "basquin", "coefficient": c, "exponent": b}});
        let point = |n: f64, s: f64| json!({"cycles": n, "amplitude": s});
        let table = |points: Vec<serde_json::Value>| json!({"curve": {"type": "table", "points": points}});
        for bad in [
            basquin(json!(0), json!(-0.1)),
            basquin(json!(-1e9), json!(-0.1)),
            basquin(json!(1e9), json!(0.1)),
            basquin(json!(1e9), json!(0)),
            basquin(json!(1e9), json!(-1)),
            basquin(json!(1e9), json!(-2)),
            table(vec![point(1e3, 5e8)]),
            table(vec![point(1e3, 5e8), point(1e2, 2e8)]),
            table(vec![point(1e3, 5e8), point(1e6, 6e8)]),
            table(vec![point(1e3, 5e8), point(1e6, 5e8)]),
            table(vec![point(0.1, 5e8), point(1e6, 2e8)]),
            table(vec![point(1e3, -5e8), point(1e6, -6e8)]),
            table(vec![point(1e3, 5e8), point(1e40, 2e8)]),
            table((0..=Fatigue::MAX_POINTS).map(|i| point(10f64.powi(i as i32 % 30 + 1), 1e9 / (i as f64 + 1.0))).collect()),
            json!({"curve": {"type": "basquin", "coefficient": 1e9, "exponent": -0.1}, "endurance_limit": 2e9}),
            // An endurance limit above the table's last point cuts part of the curve off.
            json!({"curve": {"type": "table", "points": [{"cycles": 1e3, "amplitude": 5e8}, {"cycles": 1e7, "amplitude": 2e8}]}, "endurance_limit": 3e8}),
            json!({"curve": {"type": "basquin", "coefficient": 1e9, "exponent": -0.1}, "endurance_limit": -1}),
        ] {
            let m = steel(bad.clone()).unwrap();
            let e = m.validate().unwrap_err().to_string();
            assert!(e.contains("fatigue"), "{bad}: {e}");
        }
        for bad in [
            json!({"curve": {"type": "basquin", "coefficient": "high", "exponent": -0.1}}),
            json!({"curve": {"type": "basquin", "coefficient": 1e9}}),
            json!({"curve": {"type": "wohler"}}),
            json!({"curve": {"type": "basquin", "coefficient": 1e9, "exponent": -0.1}, "endurance": 3e8}),
            // The strengths are the material's own (`strength`), not the fatigue data's.
            json!({"curve": {"type": "basquin", "coefficient": 1e9, "exponent": -0.1}, "ultimate_strength": 8e8}),
            json!({"curve": {"type": "basquin", "coefficient": 1e9, "exponent": -0.1}, "yield_strength": 6e8}),
            json!({}),
        ] {
            assert!(steel(bad.clone()).is_err(), "{bad}");
        }
        let mut m = Model::default();
        for (c, b) in [(1e9, f64::NAN), (f64::INFINITY, -0.1), (f64::NAN, -0.1), (1e9, f64::NEG_INFINITY)] {
            let fatigue = Fatigue { curve: SnCurve::Basquin { coefficient: c, exponent: b }, endurance_limit: None };
            let bad = Material { fatigue: Some(fatigue), ..steel(serde_json::Value::Null).unwrap() };
            assert!(m.add_material("Bad", bad).is_err(), "{c} {b}");
        }
        assert!(m.materials().is_empty());
    }

    /// Fatigue data is read by no solver: a step's inputs, and so whether its result is current,
    /// do not change with it.
    #[test]
    fn fatigue_data_is_not_a_step_input() {
        let mut m = Model::default();
        m.add_material("Steel", steel(serde_json::Value::Null).unwrap()).unwrap();
        m.add_step(crate::Step::new("Load", crate::Procedure::Static {}), None).unwrap();
        let before = serde_json::to_string(&m.step_inputs("Load").unwrap()).unwrap();
        let with = steel(json!({"curve": {"type": "basquin", "coefficient": 1.0e9, "exponent": -0.1}})).unwrap();
        m.replace_material("Steel", with).unwrap();
        assert_eq!(serde_json::to_string(&m.step_inputs("Load").unwrap()).unwrap(), before);
        let stiffer = Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..m.material("Steel").unwrap().clone() };
        m.replace_material("Steel", stiffer).unwrap();
        assert_ne!(serde_json::to_string(&m.step_inputs("Load").unwrap()).unwrap(), before);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn iso(young: f64, poisson: f64) -> Material {
        Material { elastic: Some(Elastic::Isotropic { young, poisson }), ..Material::default() }
    }

    #[test]
    fn electromagnetic_properties_are_within_the_range_of_materials() {
        let em = |permittivity, permeability| Electromagnetic { permittivity, permeability, magnetization: [0.0, 0.0] }.validate();
        assert!(em(1.0, 1.0).is_ok() && em(1e5, 1e6).is_ok() && em(1e-8, 1e8).is_ok());
        // 1/μᵣ of 5e-324 is infinite; 1e300 is no material.
        for (e, m) in [(1.0, 5e-324), (1e300, 1.0), (1.0, 0.0), (f64::NAN, 1.0), (1.0, 1e9), (1e-9, 1.0)] {
            assert!(matches!(em(e, m), Err(Error::Invalid(_))), "{e} {m}");
        }
    }

    #[test]
    fn explicit_strength_is_optional_and_validated() {
        let mut material = iso(2.1e11, 0.3);
        assert!(material.strength.is_none());
        assert!(material.validate().is_ok());
        for yield_strength in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::MAX] {
            material.strength = Some(Strength { yield_strength, ultimate: None });
            assert!(material.validate().is_err());
        }
        material.strength = Some(Strength { yield_strength: 235e6, ultimate: Some(360e6) });
        assert!(material.validate().is_ok());
        let json = serde_json::to_value(&material).unwrap();
        assert_eq!(json["strength"]["yield"], 235e6);
        assert_eq!(serde_json::from_value::<Material>(json).unwrap(), material);
    }

    #[test]
    fn materials_validate_and_name_the_bad_constant() {
        let mut m = Model::default();
        m.add_material("Steel", Material { density: Some(7.85e-9), ..iso(2.1e5, 0.3) }).unwrap();
        assert!(m.add_material("Steel", iso(1.0, 0.3)).is_err(), "duplicate");
        for bad in [iso(0.0, 0.3), iso(-1.0, 0.3), iso(f64::NAN, 0.3), iso(1.0, 0.5), iso(1.0, -1.0), iso(1.0, f64::INFINITY), Material::default()] {
            let e = m.add_material("Bad", bad).unwrap_err();
            assert!(e.to_string().contains("material `Bad`"), "{e}");
        }
        assert!(m.add_material("Light", Material { density: Some(-1.0), ..Material::default() }).is_err());
        let fluid = |viscosity, density| Material { density, fluid: Some(Fluid::Newtonian { viscosity }), ..Material::default() };
        m.add_material("Water", fluid(1.0e-9, Some(1.0e-9))).unwrap();
        for bad in [fluid(0.0, Some(1.0)), fluid(-1.0, Some(1.0)), fluid(f64::NAN, Some(1.0)), fluid(1.0, None)] {
            assert!(m.add_material("Bad", bad).is_err());
        }
        assert!(m.add_material("1st", iso(1.0, 0.3)).is_err(), "names start with a letter");
        assert!(m.add_material("has space", iso(1.0, 0.3)).is_err());
        m.replace_material("Steel", iso(2.0e5, 0.29)).unwrap();
        assert!(m.replace_material("Nope", iso(2.0e5, 0.29)).is_err());
        assert_eq!(m.materials().len(), 2);
    }

    fn power_law(consistency: f64, index: f64) -> Fluid {
        Fluid::PowerLaw { consistency, index, reference_shear_rate: None }
    }

    fn carreau(a: f64, index: f64) -> Fluid {
        Fluid::CarreauYasuda { zero_shear_viscosity: 10.0, infinite_shear_viscosity: 0.1, time_constant: 2.0, a, index }
    }

    fn cross_wlf() -> Fluid {
        // A polymer melt's constants, in SI (Pa·s, K, K, Pa).
        Fluid::CrossWlf { d1: 1.0e12, d2: 373.0, a1: 28.0, a2: 51.6, critical_stress: 3.0e4, index: 0.3 }
    }

    #[test]
    fn shear_dependent_viscosities_follow_their_models() {
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs();
        // Power law: K (γ̇/γ̇_ref)^(n−1); K is the viscosity at the reference rate.
        assert!(close(power_law(2.0, 0.5).viscosity(4.0, 0.0), 1.0));
        assert!(close(power_law(2.0, 1.5).viscosity(4.0, 0.0), 4.0));
        assert!(close(power_law(2.0, 1.0).viscosity(123.0, 0.0), 2.0), "n = 1 is Newtonian");
        let shifted = Fluid::PowerLaw { consistency: 2.0, index: 0.5, reference_shear_rate: Some(4.0) };
        assert!(close(shifted.viscosity(4.0, 0.0), 2.0) && close(shifted.viscosity(16.0, 0.0), 1.0));
        assert_eq!(power_law(2.0, 0.5).viscosity(0.0, 0.0), f64::INFINITY, "shear-thinning at rest");
        assert_eq!(power_law(2.0, 1.5).viscosity(0.0, 0.0), 0.0, "shear-thickening at rest");
        // Carreau–Yasuda: the plateaus at both ends, the power law between.
        for a in [0.5, 2.0, 5.0] {
            let f = carreau(a, 0.4);
            assert!(close(f.viscosity(0.0, 0.0), 10.0), "η₀");
            assert!((f.viscosity(1e-20, 0.0) - 10.0).abs() < 1e-6);
            assert!((f.viscosity(1e15, 0.0) - 0.1).abs() < 1e-3, "η∞");
            // Far above 1/λ: η − η∞ → (η₀ − η∞) (λγ̇)^(n−1).
            let g = 1e6;
            assert!(((f.viscosity(g, 0.0) - 0.1) / (9.9 * (2.0 * g).powf(-0.6)) - 1.0).abs() < 1e-3, "a = {a}");
        }
        let flat = Fluid::CarreauYasuda { zero_shear_viscosity: 3.0, infinite_shear_viscosity: 3.0, time_constant: 1.0, a: 2.0, index: 0.3 };
        assert!(close(flat.viscosity(7.0, 0.0), 3.0), "η₀ = η∞ is Newtonian");
        assert!(close(carreau(2.0, 1.0).viscosity(7.0, 0.0), 10.0), "n = 1 is Newtonian at η₀");
        // Cross: half the plateau at λγ̇ = 1.
        let cross = Fluid::Cross { zero_shear_viscosity: 8.0, time_constant: 0.5, index: 0.3 };
        assert!(close(cross.viscosity(0.0, 0.0), 8.0) && close(cross.viscosity(2.0, 0.0), 4.0));
        // Cross-WLF: η₀ = D1 at T = D2, falling with the temperature; frozen at T ≤ D2 − A2.
        let melt = cross_wlf();
        assert!(close(melt.viscosity(0.0, 373.0), 1.0e12));
        let eta0 = 1.0e12 * (-28.0 * 150.0 / (51.6 + 150.0_f64)).exp();
        assert!(close(melt.viscosity(0.0, 523.0), eta0));
        let rate = 3.0e4 / eta0;
        assert!(close(melt.viscosity(rate, 523.0), eta0 / 2.0), "half η₀ at η₀ γ̇ = τ*");
        assert!(melt.viscosity(1.0, 523.0) < melt.viscosity(1.0, 493.0), "hotter flows more easily");
        assert_eq!(melt.viscosity(1.0, 373.0 - 51.6), f64::INFINITY);
        assert_eq!(melt.viscosity(1.0, 300.0), f64::INFINITY);
        assert!(melt.needs_temperature() && !power_law(1.0, 0.5).needs_temperature());
        assert_eq!(Fluid::Newtonian { viscosity: 2.0 }.newtonian(), Some(2.0));
        assert_eq!(power_law(1.0, 1.0).newtonian(), None);
    }

    #[test]
    fn shear_dependent_fluids_validate_and_name_the_bad_constant() {
        let ok = |f: Fluid| Material { density: Some(1.0), fluid: Some(f), ..Material::default() }.validate();
        for good in [power_law(1.0, 0.3), power_law(1.0, MAX_FLOW_INDEX), carreau(2.0, 0.3), carreau(2.0, 1.4), cross_wlf()] {
            ok(good).unwrap();
        }
        ok(Fluid::Cross { zero_shear_viscosity: 1.0, time_constant: 1.0, index: 0.5 }).unwrap();
        for (bad, says) in [
            (power_law(0.0, 0.5), "consistency"),
            (power_law(1.0, 0.0), "index"),
            (power_law(1.0, MAX_FLOW_INDEX * 1.01), "index"),
            (power_law(1.0, f64::NAN), "index"),
            (Fluid::PowerLaw { consistency: 1.0, index: 0.5, reference_shear_rate: Some(-1.0) }, "reference shear rate"),
            (carreau(0.0, 0.5), "Yasuda"),
            (carreau(f64::INFINITY, 0.5), "Yasuda"),
            (
                Fluid::CarreauYasuda { zero_shear_viscosity: 1.0, infinite_shear_viscosity: 2.0, time_constant: 1.0, a: 2.0, index: 0.5 },
                "infinite-shear",
            ),
            (
                Fluid::CarreauYasuda { zero_shear_viscosity: 1.0, infinite_shear_viscosity: -1.0, time_constant: 1.0, a: 2.0, index: 0.5 },
                "infinite-shear",
            ),
            (
                Fluid::CarreauYasuda { zero_shear_viscosity: 1.0, infinite_shear_viscosity: 0.0, time_constant: 0.0, a: 2.0, index: 0.5 },
                "time constant",
            ),
            (Fluid::Cross { zero_shear_viscosity: 1.0, time_constant: 1.0, index: 1.0 }, "index"),
            (Fluid::Cross { zero_shear_viscosity: f64::NAN, time_constant: 1.0, index: 0.5 }, "zero-shear"),
            (wlf(|c| c[2] = -1.0), "A1"),
            (wlf(|c| c[3] = 0.0), "A2"),
            (wlf(|c| c[4] = f64::INFINITY), "τ*"),
            (wlf(|c| c[1] = f64::NAN), "D2"),
        ] {
            let e = ok(bad).unwrap_err().to_string();
            assert!(e.contains(says), "{bad:?}: {e}");
        }
    }

    /// [`cross_wlf`] with its constants `[d1, d2, a1, a2, τ*, n]` changed.
    fn wlf(change: impl Fn(&mut [f64; 6])) -> Fluid {
        let Fluid::CrossWlf { d1, d2, a1, a2, critical_stress, index } = cross_wlf() else { return cross_wlf() };
        let mut c = [d1, d2, a1, a2, critical_stress, index];
        change(&mut c);
        let [d1, d2, a1, a2, critical_stress, index] = c;
        Fluid::CrossWlf { d1, d2, a1, a2, critical_stress, index }
    }

    #[test]
    fn orthotropic_stability() {
        let ortho = |poisson| Elastic::EngineeringConstants { young: [140e3, 10e3, 10e3], poisson, shear: [5e3, 5e3, 3.8e3] };
        ortho([0.3, 0.3, 0.4]).validate().unwrap();
        // ν21 = ν12 E2/E1 is small; ν12 itself may exceed 0.5 in a stiff direction.
        ortho([0.9, 0.3, 0.4]).validate().unwrap();
        assert!(ortho([4.0, 0.3, 0.4]).validate().is_err(), "|ν12| < sqrt(E1/E2) = 3.74");
        assert!(ortho([0.3, 0.3, 1.0]).validate().is_err());
        assert!(ortho([3.5, 3.5, 0.9]).validate().is_err(), "determinant");
        assert!(ortho([0.3, f64::NAN, 0.4]).validate().is_err());
        let zero_shear = Elastic::EngineeringConstants { young: [1.0; 3], poisson: [0.0; 3], shear: [1.0, 0.0, 1.0] };
        assert!(zero_shear.validate().unwrap_err().to_string().contains("G13"));
    }

    fn steel() -> Material {
        Material { density: Some(7.85e-9), ..iso(2.1e5, 0.3) }
    }

    fn jc() -> Plastic {
        Plastic::JohnsonCook {
            a: 792.0,
            b: 510.0,
            n: 0.26,
            c: 0.014,
            m: 1.03,
            reference_strain_rate: 1.0,
            room_temperature: 294.0,
            melt_temperature: 1793.0,
            specific_heat: Some(4.77e8),
            taylor_quinney: 0.9,
        }
    }

    #[test]
    fn a_porous_metal_reads_and_has_limits() {
        let read: Plastic = serde_json::from_str(r#"{"type":"gurson","points":[{"strain":0,"stress":250}],"initial_porosity":0.05}"#).unwrap();
        read.validate().unwrap();
        assert!(matches!(read, Plastic::Gurson { q1: 1.5, q2: 1.0, q3: None, .. }) && read.initial_yield() == 250.0, "{read:?}");
        let points = vec![HardeningPoint { strain: 0.0, stress: 250.0 }, HardeningPoint { strain: 0.5, stress: 600.0 }];
        let metal = |initial_porosity, q1, q2, q3| Plastic::Gurson { points: points.clone(), initial_porosity, q1, q2, q3 };
        metal(0.6, 1.0, 1.0, Some(1.0)).validate().unwrap();
        // Without the square the strength is gone at 1/(2q₁).
        metal(0.3, 1.5, 1.0, Some(0.0)).validate().unwrap();
        for (f, q1, q2, q3) in [
            (0.0, 1.5, 1.0, None),
            (0.7, 1.5, 1.0, None),
            (0.34, 1.5, 1.0, Some(0.0)),
            (f64::NAN, 1.5, 1.0, None),
            (0.05, 0.0, 1.0, None),
            (0.05, f64::NAN, 1.0, None),
            (0.05, 1.5, 11.0, None),
            (0.05, 1.5, 1.0, Some(3.0)),
            (0.05, 1.5, 1.0, Some(-1.0)),
        ] {
            assert!(metal(f, q1, q2, q3).validate().is_err(), "{f} {q1} {q2} {q3:?}");
        }
        let falling = vec![HardeningPoint { strain: 0.0, stress: 250.0 }, HardeningPoint { strain: 0.5, stress: 200.0 }];
        assert!(Plastic::Gurson { points: falling, initial_porosity: 0.05, q1: 1.5, q2: 1.0, q3: None }.validate().is_err());
    }

    #[test]
    fn a_cam_clay_reads_and_has_limits() {
        let read: Plastic = serde_json::from_str(
            r#"{"type":"cam_clay","critical_slope":1.2,"preconsolidation":1e5,"tensile_strength":1e3,"compression_index":0.2,"swelling_index":0.05,"void_ratio":1.0}"#,
        )
        .unwrap();
        read.validate().unwrap();
        // Pressed one way it yields on the ellipse.
        let s = read.initial_yield();
        let (q, p) = (s, s / 3.0);
        assert!((q * q / 1.44 + (p + 1e3) * (p - 1e5)).abs() < 1e-3 && s > 0.0, "{s}");
        let soil = |critical_slope, preconsolidation, tensile_strength, compression_index, swelling_index, void_ratio| Plastic::CamClay {
            critical_slope,
            preconsolidation,
            tensile_strength,
            compression_index,
            swelling_index,
            void_ratio,
        };
        for bad in [
            soil(0.0, 1e5, 1e3, 0.2, 0.05, 1.0),
            soil(3.0, 1e5, 1e3, 0.2, 0.05, 1.0),
            soil(f64::NAN, 1e5, 1e3, 0.2, 0.05, 1.0),
            soil(1.2, 0.0, 1e3, 0.2, 0.05, 1.0),
            soil(1.2, 1e5, 0.0, 0.2, 0.05, 1.0),
            soil(1.2, 1e5, 2e5, 0.2, 0.05, 1.0),
            soil(1.2, 1e5, 1e3, 0.05, 0.05, 1.0),
            soil(1.2, 1e5, 1e3, 0.2, -0.1, 1.0),
            soil(1.2, 1e5, 1e3, 0.2, 0.05, 0.0),
            soil(1.2, 1e5, 1e3, 0.2, 0.05, f64::INFINITY),
            soil(1e-200, 1e5, 1e3, 0.2, 0.05, 1.0),
            soil(1.2, 1e200, 1e198, 0.2, 0.05, 1.0),
        ] {
            assert!(bad.validate().is_err(), "{bad:?}");
        }
    }

    /// The cones' closed forms at 30°, where sin φ = ½: each passes through the Mohr–Coulomb
    /// strength it is named for.
    #[test]
    fn mohr_coulomb_reads_and_has_limits() {
        let read: Plastic = serde_json::from_str(r#"{"type":"mohr_coulomb","cohesion":10,"friction_angle":30}"#).unwrap();
        read.validate().unwrap();
        assert!((read.initial_yield() / (20.0 * 3f64.sqrt()) - 1.0).abs() < 1e-14, "2c cos φ/(1 − sin φ)");
        for (cohesion, friction_angle, dilation_angle) in
            [(0.0, 30.0, None), (10.0, 90.0, None), (10.0, -1.0, None), (10.0, f64::NAN, None), (10.0, 30.0, Some(31.0)), (10.0, 30.0, Some(-1.0))]
        {
            assert!(Plastic::MohrCoulomb { cohesion, friction_angle, dilation_angle }.validate().is_err());
        }
        assert!(serde_json::from_str::<Plastic>(r#"{"type":"mohr_coulomb","cohesion":10}"#).is_err());
    }

    #[test]
    fn drucker_prager_cones_and_limits() {
        let (c, phi) = (10.0, 30.0_f64);
        let near = |a: f64, b: f64| assert!((a / b - 1.0).abs() < 1e-12, "{a} vs {b}");
        let (sin, cos) = (0.5, 0.75_f64.sqrt());
        let p = |cone, dilation_angle| Plastic::DruckerPrager { cohesion: c, friction_angle: phi, dilation_angle, hardening_modulus: 0.0, cone };
        // Uniaxial compression: 2c cos φ/(1 − sin φ).
        near(p(Cone::Compression, None).initial_yield(), 2.0 * c * cos / (1.0 - sin));
        // Uniaxial tension, on the extension edges: 2c cos φ/(1 + sin φ).
        let (a, b) = Cone::Extension.constants(phi);
        near(b * c / (1.0 + a / 3.0), 2.0 * c * cos / (1.0 + sin));
        // The published form of the plane strain constants.
        let (a, b) = Cone::PlaneStrain.constants(phi);
        let tan = phi.to_radians().tan();
        near(a, 27.0_f64.sqrt() * tan / (9.0 + 12.0 * tan * tan).sqrt());
        near(b, 27.0_f64.sqrt() / (9.0 + 12.0 * tan * tan).sqrt());

        let ok = |p: Plastic| Material { plastic: Some(p), ..steel() }.validate();
        for psi in [None, Some(0.0), Some(phi)] {
            ok(p(Cone::PlaneStrain, psi)).unwrap();
        }
        assert!(ok(p(Cone::Compression, Some(30.1))).is_err() && ok(p(Cone::Compression, Some(-1.0))).is_err());
        for (cohesion, friction_angle, hardening_modulus) in
            [(0.0, 30.0, 0.0), (1.0, 90.0, 0.0), (1.0, -1.0, 0.0), (1.0, f64::NAN, 0.0), (1.0, 30.0, -1.0)]
        {
            let bad = Plastic::DruckerPrager { cohesion, friction_angle, dilation_angle: None, hardening_modulus, cone: Cone::default() };
            assert!(ok(bad.clone()).is_err(), "{bad:?}");
        }
        let damage = Damage::JohnsonCook { d1: 0.1, d2: 0.0, d3: 0.0, d4: 0.0, d5: 0.0 };
        assert!(Material { plastic: Some(p(Cone::Compression, None)), damage: Some(damage), ..steel() }.validate().is_err());
        let read: Plastic = serde_json::from_str(r#"{"type":"drucker_prager","cohesion":10,"friction_angle":30}"#).unwrap();
        assert_eq!(read, p(Cone::Compression, None));
    }

    #[test]
    fn a_crushable_foam_reads_and_has_limits() {
        let read: Plastic =
            serde_json::from_str(r#"{"type":"crushable_foam","points":[{"strain":0,"stress":5},{"strain":0.5,"stress":9}]}"#).unwrap();
        let Plastic::CrushableFoam { points, plastic_poisson } = &read else { panic!("{read:?}") };
        assert!(*plastic_poisson == 0.0 && read.initial_yield() == 5.0);
        let foam = |stresses: [f64; 2], plastic_poisson| Material {
            plastic: Some(Plastic::CrushableFoam {
                points: points.iter().zip(stresses).map(|(p, stress)| HardeningPoint { stress, ..*p }).collect(),
                plastic_poisson,
            }),
            ..steel()
        };
        for good in [foam([5.0, 9.0], 0.0), foam([5.0, 5.0], 0.3), foam([5.0, 9.0], 0.4999)] {
            good.validate().unwrap();
        }
        // A stress that falls, ratios out of range, and a strength near the modulus.
        for bad in [foam([5.0, 4.0], 0.0), foam([5.0, 9.0], 0.5), foam([5.0, 9.0], -0.1), foam([5.0, 9.0], f64::NAN), foam([5.0, 1e30], 0.0)] {
            assert!(bad.validate().is_err(), "{bad:?}");
        }
    }

    #[test]
    fn chaboche_reads_and_has_limits() {
        let read: Plastic =
            serde_json::from_str(r#"{"type":"chaboche","yield_stress":200,"back_stresses":[{"modulus":6e4,"recovery":600}]}"#).unwrap();
        let of = |yield_stress, saturation, rate, back_stresses: &[[f64; 2]]| Plastic::Chaboche {
            yield_stress,
            saturation,
            rate,
            back_stresses: back_stresses.iter().map(|&[modulus, recovery]| BackStress { modulus, recovery }).collect(),
        };
        assert_eq!(read, of(200.0, 0.0, 0.0, &[[6e4, 600.0]]));
        assert_eq!(serde_json::from_str::<Plastic>(&serde_json::to_string(&read).unwrap()).unwrap(), read);
        assert_eq!(read.initial_yield(), 200.0);
        let ok = |p: Plastic| Material { plastic: Some(p), ..steel() }.validate();
        ok(read.clone()).unwrap();
        ok(of(200.0, -50.0, 8.0, &[[6e4, 600.0], [8e3, 50.0], [1e3, 0.0]])).unwrap();
        for bad in [
            of(0.0, 0.0, 0.0, &[[6e4, 600.0]]),
            of(200.0, -200.0, 8.0, &[[6e4, 600.0]]),
            of(200.0, f64::NAN, 8.0, &[[6e4, 600.0]]),
            of(200.0, 10.0, -1.0, &[[6e4, 600.0]]),
            of(200.0, 0.0, 0.0, &[]),
            of(200.0, 0.0, 0.0, &[[6e4, 600.0]; MAX_BACK_STRESSES + 1]),
            of(200.0, 0.0, 0.0, &[[0.0, 600.0]]),
            of(200.0, 0.0, 0.0, &[[6e4, f64::INFINITY]]),
        ] {
            assert!(ok(bad.clone()).is_err(), "{bad:?}");
        }
        let damaged = Material { plastic: Some(read), damage: Some(Damage::JohnsonCook { d1: 0.3, d2: 0.0, d3: 0.0, d4: 0.0, d5: 0.0 }), ..steel() };
        assert!(damaged.validate().is_err());
    }

    #[test]
    fn hill_takes_one_anisotropy_and_two_square_directions() {
        let good = r#"{"type":"hill","points":[{"strain":0,"stress":200},{"strain":0.2,"stress":300}],"lankford":[1.8,1.4,2.3]}"#;
        let read: Plastic = serde_json::from_str(good).unwrap();
        let ok = |p: Plastic| Material { plastic: Some(p), ..steel() }.validate();
        ok(read.clone()).unwrap();
        assert_eq!(serde_json::from_str::<Plastic>(&serde_json::to_string(&read).unwrap()).unwrap(), read);
        let (ratios, axes) = read.anisotropy().unwrap();
        assert!(ratios[0] == 1.0 && axes == [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        assert_eq!(read.initial_yield(), 200.0);
        let Plastic::Hill { points, lankford, .. } = read else { panic!() };
        let hill = |lankford, yield_ratios, rolling, normal| Plastic::Hill { points: points.clone(), lankford, yield_ratios, rolling, normal };
        let (x, z) = (axis_x(), axis_z());
        let turned = hill(None, Some([1.0, 0.9, 1.1, 1.0, 1.0, 0.8]), [0.0, -3.0, 3.0], [1e200, 0.0, 0.0]);
        ok(turned.clone()).unwrap();
        let (_, axes) = turned.anisotropy().unwrap();
        let half = 0.5f64.sqrt();
        for (row, want) in axes.iter().zip([[0.0, -half, half], [0.0, half, half], [1.0, 0.0, 0.0]]) {
            for (a, b) in row.iter().zip(want) {
                assert!((a.abs() - b.abs()).abs() < 1e-12, "{axes:?}");
            }
        }
        for bad in [
            hill(None, None, x, z),
            hill(lankford, Some([1.0; 6]), x, z),
            hill(Some([0.0, 1.0, 1.0]), None, x, z),
            hill(Some([1.0, f64::NAN, 1.0]), None, x, z),
            hill(None, Some([1.0, 3.0, 3.0, 1.0, 1.0, 1.0]), x, z),
            hill(None, Some([1.0, 1.0, 0.4, 1.0, 1.0, 1.0]), x, z),
            hill(lankford, None, [0.0; 3], z),
            hill(lankford, None, [f64::NAN; 3], z),
            hill(lankford, None, [1.0, 0.0, 0.1], z),
            Plastic::Hill {
                points: vec![HardeningPoint { strain: 0.0, stress: 300.0 }, HardeningPoint { strain: 0.1, stress: 200.0 }],
                lankford,
                yield_ratios: None,
                rolling: x,
                normal: z,
            },
        ] {
            assert!(ok(bad.clone()).is_err(), "{bad:?}");
        }
    }

    #[test]
    fn plasticity_damage_and_erosion_validate() {
        let ok = |p: Plastic| Material { plastic: Some(p), ..steel() }.validate();
        ok(Plastic::Bilinear { yield_stress: 250.0, hardening_modulus: 1000.0, hardening: Hardening::Kinematic }).unwrap();
        ok(Plastic::Table { points: vec![HardeningPoint { strain: 0.0, stress: 250.0 }, HardeningPoint { strain: 0.1, stress: 300.0 }] }).unwrap();
        ok(jc()).unwrap();
        for bad in [
            Plastic::Bilinear { yield_stress: 0.0, hardening_modulus: 0.0, hardening: Hardening::Isotropic },
            Plastic::Bilinear { yield_stress: 1.0, hardening_modulus: -1.0, hardening: Hardening::Isotropic },
            Plastic::Table { points: vec![] },
            Plastic::Table { points: vec![HardeningPoint { strain: 0.1, stress: 250.0 }] },
            Plastic::Table { points: vec![HardeningPoint { strain: 0.0, stress: 250.0 }, HardeningPoint { strain: 0.0, stress: 300.0 }] },
            Plastic::Table { points: vec![HardeningPoint { strain: 0.0, stress: f64::NAN }] },
            Plastic::Table { points: vec![HardeningPoint { strain: 0.0, stress: 1.0 }; MAX_TABLE_POINTS + 1] },
        ] {
            assert!(ok(bad.clone()).is_err(), "{bad:?}");
        }
        let mut cold = jc();
        if let Plastic::JohnsonCook { melt_temperature, room_temperature, .. } = &mut cold {
            *melt_temperature = *room_temperature;
        }
        assert!(ok(cold).is_err(), "melt above room");
        // Plasticity needs isotropic elasticity; damage and erosion need plasticity.
        let ortho = Elastic::EngineeringConstants { young: [1.0; 3], poisson: [0.0; 3], shear: [1.0; 3] };
        assert!(Material { elastic: Some(ortho), plastic: Some(jc()), ..steel() }.validate().is_err());
        let damage = Damage::JohnsonCook { d1: 0.05, d2: 3.44, d3: -2.12, d4: 0.002, d5: 0.61 };
        Material { plastic: Some(jc()), damage: Some(damage), erosion: Some(Erosion { plastic_strain: 2.0 }), ..steel() }.validate().unwrap();
        assert!(Material { damage: Some(damage), ..steel() }.validate().is_err());
        let bilinear = Plastic::Bilinear { yield_stress: 250.0, hardening_modulus: 0.0, hardening: Hardening::Isotropic };
        assert!(Material { plastic: Some(bilinear.clone()), damage: Some(damage), ..steel() }.validate().is_err(), "D4, D5 need Johnson–Cook");
        let plain = Damage::JohnsonCook { d1: 0.5, d2: 0.0, d3: 0.0, d4: 0.0, d5: 0.0 };
        Material { plastic: Some(bilinear), damage: Some(plain), ..steel() }.validate().unwrap();
        assert!(Material { erosion: Some(Erosion { plastic_strain: 1.0 }), ..steel() }.validate().is_err());
        // JSON: defaults fill in, unknown fields are refused.
        let m: Material = serde_json::from_str(
            r#"{"elastic":{"type":"isotropic","young":1,"poisson":0.3},"plastic":{"type":"johnson_cook","a":1,"b":2,"n":0.5,"room_temperature":0,"melt_temperature":100}}"#,
        )
        .unwrap();
        assert!(
            matches!(m.plastic, Some(Plastic::JohnsonCook { m, reference_strain_rate, taylor_quinney, .. }) if m == 1.0 && reference_strain_rate == 1.0 && taylor_quinney == 0.9)
        );
        assert!(serde_json::from_str::<Material>(r#"{"density":1,"plastic":{"type":"bilinear","yield_stress":1,"oops":2}}"#).is_err());
        let text = serde_json::to_string(&Material { plastic: Some(jc()), damage: Some(damage), ..steel() }).unwrap();
        assert_eq!(serde_json::from_str::<Material>(&text).unwrap(), Material { plastic: Some(jc()), damage: Some(damage), ..steel() });
    }

    #[test]
    fn a_phase_change_needs_a_specific_heat_and_ordered_temperatures() {
        let m: Material = serde_json::from_value(serde_json::json!({
            "density": 2700, "thermal": {"conductivity": 200, "specific_heat": 900},
            "phase_change": {"latent_heat": 3.9e5, "solidus": 900, "liquidus": 933}
        }))
        .unwrap();
        m.validate().unwrap();
        let back: Material = serde_json::from_value(serde_json::to_value(&m).unwrap()).unwrap();
        assert_eq!(back, m);
        let p = m.phase_change.unwrap();
        let pure = PhaseChange { liquidus: p.solidus, ..p };
        assert!(Material { phase_change: Some(pure), ..m.clone() }.validate().is_ok(), "an isothermal front");
        for bad in [
            PhaseChange { liquidus: 800.0, ..p },
            PhaseChange { latent_heat: 0.0, ..p },
            PhaseChange { latent_heat: f64::NAN, ..p },
            PhaseChange { solidus: f64::INFINITY, ..p },
        ] {
            assert!(Material { phase_change: Some(bad), ..m.clone() }.validate().is_err(), "{bad:?}");
        }
        let no_heat = Material { thermal: Some(Thermal { specific_heat: None, ..m.thermal.unwrap() }), ..m.clone() };
        assert!(no_heat.validate().is_err(), "needs a specific heat");
        assert!(serde_json::from_value::<Material>(serde_json::json!({"density": 1, "phase_change": {"latent_heat": 1}})).is_err());
    }

    #[test]
    fn hyperelasticity_builds_on_isotropic_constants() {
        let m: Material = serde_json::from_value(serde_json::json!({
            "elastic": {"type": "isotropic", "young": 3.0, "poisson": 0.49}, "hyperelastic": {"type": "neo_hookean"}
        }))
        .unwrap();
        m.validate().unwrap();
        assert_eq!(m.hyperelastic, Some(Hyperelastic::NeoHookean {}));
        let back: Material = serde_json::from_value(serde_json::to_value(&m).unwrap()).unwrap();
        assert_eq!(back, m);
        assert!(serde_json::from_value::<Material>(serde_json::json!({"hyperelastic": {"type": "neo_hookean", "c10": 1}})).is_err());
        let alone = Material { hyperelastic: Some(Hyperelastic::NeoHookean {}), density: Some(1.0), ..Material::default() };
        assert!(alone.validate().is_err(), "needs isotropic constants");
        let ortho = Elastic::EngineeringConstants { young: [1.0; 3], poisson: [0.0; 3], shear: [1.0; 3] };
        assert!(Material { elastic: Some(ortho), ..alone }.validate().is_err());
        let plastic = Plastic::Bilinear { yield_stress: 1.0, hardening_modulus: 0.0, hardening: Hardening::Isotropic };
        assert!(Material { plastic: Some(plastic), ..m.clone() }.validate().is_err());
        // Mooney–Rivlin and Yeoh: μ = E/(2(1 + ν)) = 1.00671 here, so C01 is within [0, μ/2].
        let mr: Material = serde_json::from_value(serde_json::json!({
            "elastic": {"type": "isotropic", "young": 3.0, "poisson": 0.49}, "hyperelastic": {"type": "mooney_rivlin", "c01": 0.1}
        }))
        .unwrap();
        mr.validate().unwrap();
        let mu = Hyperelastic::moduli(3.0, 0.49).0;
        let c = Hyperelastic::MooneyRivlin { c01: 0.1 }.constants(mu);
        assert!((2.0 * (c[0] + c[1]) - mu).abs() < 1e-15 && c[1] == 0.1);
        let yeoh = Hyperelastic::Yeoh { c20: -0.01, c30: 0.001 };
        assert_eq!(yeoh.constants(mu), [mu / 2.0, 0.0, -0.01, 0.001]);
        assert!(Material { hyperelastic: Some(yeoh), ..m.clone() }.validate().is_ok());
        for bad in [
            Hyperelastic::MooneyRivlin { c01: -0.1 },
            Hyperelastic::MooneyRivlin { c01: 0.6 },
            Hyperelastic::MooneyRivlin { c01: f64::NAN },
            Hyperelastic::Yeoh { c20: f64::INFINITY, c30: 0.0 },
            Hyperelastic::Yeoh { c20: 0.0, c30: f64::NAN },
        ] {
            assert!(Material { hyperelastic: Some(bad), ..m.clone() }.validate().is_err(), "{bad:?}");
        }
    }

    #[test]
    fn thermal_properties() {
        let m: Material = serde_json::from_value(serde_json::json!({
            "thermal": {"conductivity": [1, 2, 3], "specific_heat": 460, "expansion": 1.2e-5, "reference_temperature": 20}
        }))
        .unwrap();
        let t = m.thermal.unwrap();
        assert_eq!(t.conductivity.unwrap().axes(), [1.0, 2.0, 3.0]);
        assert_eq!(t.expansion.unwrap().axes(), [1.2e-5; 3]);
        assert!(m.validate().is_ok(), "a heat-only material needs no elasticity");
        let back: Material = serde_json::from_value(serde_json::to_value(&m).unwrap()).unwrap();
        assert_eq!(back, m);
        for bad in [
            Thermal::default(),
            Thermal { conductivity: Some(Directional::Isotropic(0.0)), ..Thermal::default() },
            Thermal { conductivity: Some(Directional::Orthotropic([1.0, -1.0, 1.0])), ..Thermal::default() },
            Thermal { specific_heat: Some(f64::NAN), ..Thermal::default() },
            Thermal { expansion: Some(Directional::Isotropic(f64::INFINITY)), ..Thermal::default() },
            Thermal { expansion: Some(Directional::Isotropic(1e-5)), reference_temperature: f64::NAN, ..Thermal::default() },
        ] {
            assert!(bad.validate().is_err(), "{bad:?}");
        }
        assert!(serde_json::from_value::<Material>(serde_json::json!({"thermal": {"conductivity": [1, 2]}})).is_err());
        assert!(serde_json::from_value::<Material>(serde_json::json!({"thermal": {"heat": 1}})).is_err());
        // Negative expansion (invar-like behaviour of some composites) is allowed.
        assert!(Thermal { expansion: Some(Directional::Isotropic(-1e-6)), ..Thermal::default() }.validate().is_ok());
    }

    #[test]
    fn temperature_tables_need_their_constants_and_convert_with_the_model() {
        let water = serde_json::json!({
            "density": 998.0, "fluid": {"type": "newtonian", "viscosity": 1e-3},
            "thermal": {"conductivity": 0.6, "specific_heat": 4180},
            "temperature_dependent": {"viscosity": [[280, 1.4e-3], [300, 0.85e-3]], "density": [[280, 999.9], [300, 996.6]],
                "conductivity": [[280, 0.572], [300, 0.61]], "specific_heat": [[280, 4201], [300, 4181]]}
        });
        let m: Material = serde_json::from_value(water.clone()).unwrap();
        m.validate().unwrap();
        // Written and read back, the material is unchanged, its tables included.
        assert_eq!(serde_json::from_value::<Material>(serde_json::to_value(&m).unwrap()).unwrap(), m);
        // Each table without its constant.
        let mut no_rho = m.clone();
        no_rho.temperature_dependent = Some(TemperatureDependent {
            density: m.temperature_dependent.as_ref().and_then(|d| d.density.clone()),
            ..TemperatureDependent::default()
        });
        no_rho.density = None;
        no_rho.fluid = None;
        let mut no_k = m.clone();
        no_k.thermal = Some(Thermal { conductivity: Some(Directional::Orthotropic([1.0, 1.0, 2.0])), ..m.thermal.unwrap() });
        let mut no_mu = m.clone();
        no_mu.fluid = Some(Fluid::Cross { zero_shear_viscosity: 1.0, time_constant: 1.0, index: 0.5 });
        let mut empty = m.clone();
        empty.temperature_dependent = Some(TemperatureDependent::default());
        let mut bad_table = m.clone();
        if let Some(d) = bad_table.temperature_dependent.as_mut() {
            d.density = Some(crate::TemperatureTable(vec![[300.0, 1.0], [280.0, 1.0]]));
        }
        for bad in [no_rho, no_k, no_mu, empty, bad_table] {
            assert!(bad.validate().is_err(), "{bad:?}");
        }
        // Into millimetres, tonnes and seconds and back: every table value goes through its quantity.
        let mut model = Model::default();
        model.add_material("Water", m.clone()).unwrap();
        let mm = crate::units::DisplaySystem::new(crate::units::Preset::MmTonneS);
        let out = model.converted(&|q, v| mm.express(q, v).ok()).unwrap();
        let table = out.material("Water").unwrap().temperature_dependent.as_ref().unwrap();
        let first = table.density.as_ref().unwrap().0[0];
        // Temperatures in degrees Celsius there, the tables' as well.
        assert!((first[1] - 999.9e-12).abs() < 1e-20 && (first[0] - (280.0 - crate::units::CELSIUS_ZERO)).abs() < 1e-12, "{first:?}");
        let back = out.converted(&|q, v| mm.to_si(q, v).ok()).unwrap();
        let again = back.material("Water").unwrap().temperature_dependent.as_ref().unwrap();
        assert!((again.viscosity.as_ref().unwrap().0[1][1] - 0.85e-3).abs() < 1e-15);
    }

    #[test]
    fn pvt_behaviour_gives_the_density() {
        let m: Material = serde_json::from_value(serde_json::json!({
            "pvt": {"type": "tait", "b5": 400.0, "b6": 2.5e-7, "b7": 5e-5, "b8": 0.1, "b9": 4e-8,
                    "melt": {"b1": 1.23e-3, "b2": 9e-7, "b3": 8e7, "b4": 4.5e-3},
                    "solid": {"b1": 1.14e-3, "b2": 4e-7, "b3": 1.5e8, "b4": 3.5e-3}}
        }))
        .unwrap();
        m.validate().unwrap();
        let back: Material = serde_json::from_value(serde_json::to_value(&m).unwrap()).unwrap();
        assert_eq!(back, m);
        // 450 K, no pressure: the melt's b1 + b2 (T − b5), about 784 kg/m³.
        let pvt = m.pvt.unwrap();
        let rho = pvt.evaluate(450.0, 0.0).unwrap().density;
        assert!((rho - 1.0 / (1.23e-3 + 9e-7 * 50.0)).abs() < 1e-9, "{rho}");
        assert!(pvt.evaluate(f64::NAN, 0.0).is_err());
        let mut bad = m.clone();
        if let Some(crate::Pvt::Tait { b5, .. }) = &mut bad.pvt {
            *b5 = -1.0;
        }
        assert!(bad.validate().is_err());
    }
}
