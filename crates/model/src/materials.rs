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

use crate::bcs::cross as vector_product;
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

/// The largest chain limit (Gent's J_m, Arruda and Boyce's λ_m): beyond it both models are the
/// neo-Hookean one to the last digit, and a bound keeps their powers finite.
pub const MAX_CHAIN_LIMIT: f64 = 1e20;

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
    /// Gent (A. N. Gent, *A new constitutive relation for rubber*, Rubber Chem. Technol.
    /// 69(1):59–61, 1996), decoupled: W = −(μ J_m/2) ln(1 − (Ī₁ − 3)/J_m) + κ/2 (J − 1)². `limit` is
    /// J_m > 0, the value of Ī₁ − 3 at which the molecular chains are fully stretched: the stress
    /// grows without bound as it is approached, and nothing lies beyond.
    Gent { limit: f64 },
    /// Arruda–Boyce, the eight-chain model (E. M. Arruda, M. C. Boyce, *A three-dimensional
    /// constitutive model for the large stretch behavior of rubber elastic materials*, J. Mech.
    /// Phys. Solids 41(2):389–412, 1993), decoupled, as the first five terms of its series:
    /// W = μ₀ Σ aᵢ λ_m^(2−2i) (Ī₁ⁱ − 3ⁱ) + κ/2 (J − 1)² ([`Self::arruda_boyce`]). `locking_stretch` is
    /// λ_m > 1, the stretch at which a chain is fully extended (√N of N rigid links).
    ArrudaBoyce { locking_stretch: f64 },
    /// Holzapfel–Gasser–Ogden, soft tissue with one or two families of collagen fibres (G. A.
    /// Holzapfel, T. C. Gasser, R. W. Ogden, *A new constitutive framework for arterial wall
    /// mechanics and a comparative study of material models*, J. Elasticity 61:1–48, 2000), with
    /// the dispersion of T. C. Gasser, R. W. Ogden, G. A. Holzapfel, *Hyperelastic modelling of
    /// arterial layers with distributed collagen fibre orientations*, J. R. Soc. Interface
    /// 3(6):15–35, 2006, decoupled:
    /// W = μ/2 (Ī₁ − 3) + Σ k₁/(2k₂) (exp(k₂ ⟨Eᵢ⟩²) − 1) + κ/2 (J − 1)² with the fibre strain
    /// Eᵢ = κ_d (Ī₁ − 3) + (1 − 3κ_d)(Ī₄ᵢ − 1), Ī₄ᵢ = J^(−2/3) |F aᵢ|². Fibres carry tension only
    /// (⟨E⟩ = max(E, 0)). `k1` > 0 is a stress, `k2` ≥ 0 a number, `dispersion` κ_d from 0 (all
    /// fibres along a) to 1/3 (no preferred direction).
    Holzapfel {
        k1: f64,
        k2: f64,
        #[serde(default)]
        dispersion: f64,
        /// The direction of the fibres before loading, in the global axes, of any length.
        fibre: [f64; 3],
        /// The second family's.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        second_fibre: Option<[f64; 3]>,
        /// The largest stress muscle fibres along these directions pull with; 0 for a tissue that is not
        /// muscle. It comes on with a nonlinear step's load factor and stays on in the steps that
        /// continue from it. S. S. Blemker, P. M. Pinsky, S. L. Delp, *A 3D model of muscle reveals the
        /// causes of nonuniform strains in the biceps brachii*, J. Biomech. 38:657–665, 2005, eqs. 5–7:
        /// λ̄ ∂W/∂λ̄ = σ f(λ̄/λ₀) λ̄/λ₀ with λ̄ = √Ī₄ and the force–length curve f of
        /// [`muscle_force`].
        #[serde(default, skip_serializing_if = "is_zero")]
        active_stress: f64,
        /// λ₀, the stretch at which the muscle pulls hardest.
        #[serde(default = "one", skip_serializing_if = "is_one")]
        optimal_stretch: f64,
    },
    /// Fung's exponential law of an orthotropic soft tissue (C. J. Chuong, Y. C. Fung,
    /// *Three-dimensional stress distribution in arteries*, J. Biomech. Eng. 105:268–274, 1983; with
    /// shear and other axes, J. M. Guccione, A. D. McCulloch, L. K. Waldman, *Passive material
    /// properties of intact ventricular myocardium determined from a cylindrical model*, J. Biomech.
    /// Eng. 113:42–55, 1991), in a neo-Hookean matrix and decoupled:
    /// W = μ/2 (Ī₁ − 3) + c/2 (exp Q − 1) + κ/2 (J − 1)², where Ē = ½ (J^(−2/3) FᵀF − I) in the
    /// tissue's axes 1, 2, 3 and
    /// Q = b₁₁ Ē₁₁² + b₂₂ Ē₂₂² + b₃₃ Ē₃₃² + 2 b₁₂ Ē₁₁ Ē₂₂ + 2 b₁₃ Ē₁₁ Ē₃₃ + 2 b₂₃ Ē₂₂ Ē₃₃ +
    /// s₁₂ (Ē₁₂² + Ē₂₁²) + s₁₃ (Ē₁₃² + Ē₃₁²) + s₂₃ (Ē₂₃² + Ē₃₂²).
    /// Q is never negative ([`Self::validate`]), so the tissue is stable at rest.
    Fung {
        /// A stress, above 0.
        c: f64,
        /// b₁₁, b₂₂, b₃₃.
        normal: [f64; 3],
        /// b₁₂, b₁₃, b₂₃.
        #[serde(default)]
        coupling: [f64; 3],
        /// s₁₂, s₁₃, s₂₃.
        shear: [f64; 3],
        /// The direction of axis 1 before loading, in the global axes, of any length.
        axis_1: [f64; 3],
        /// Of axis 2, of which the part along axis 1 is left out; axis 3 is normal to both.
        axis_2: [f64; 3],
    },
    /// A polymer gel in equilibrium with a solvent it can take up and give off (W. Hong, Z. Liu, Z. Suo,
    /// *Inhomogeneous swelling of a gel in equilibrium with a solvent and mechanical load*, Int. J. Solids
    /// Struct. 46:3282–3289, 2009, eqs. 17–19): the network's elasticity and the solvent's mixing of
    /// Flory and Rehner, with the solvent's content given by the change of volume. Per volume of the dry
    /// network, with J and Ī₁ = tr FᵀF from the dry state,
    /// W = NkT/2 (I₁ − 3 − 2 ln J) + s [(J − 1) ln(1 − 1/J) − χ/J] − s m (J − 1).
    ///
    /// The shape as drawn is a gel that has swollen freely to J₀ times its dry volume and is without
    /// stress. Its shear modulus is the elastic μ, so NkT = μ J₀^(1/3). A nonlinear step takes the
    /// solvent's potential from the one of that state ([`Self::gel_start`]) to `potential` with its load
    /// factor, and it stays there in the steps that continue from it.
    Gel {
        /// J₀ > 1.
        swelling: f64,
        /// χ, how little the polymer and the solvent like to mix.
        chi: f64,
        /// s = kT/v of a solvent molecule's volume v, or RT over the molar volume.
        mixing_stress: f64,
        /// m = μ/kT, the solvent's chemical potential at the end of the step: 0 in the liquid itself, the
        /// logarithm of the relative humidity in its vapour.
        #[serde(default)]
        potential: f64,
    },
    /// Compressible elastomeric foam (R. Hill, *Aspects of invariance in solid mechanics*, Adv. Appl. Mech.
    /// 18:1–75, 1978; B. Storåkers, *On material representation and constitutive branching in finite
    /// compressible elasticity*, J. Mech. Phys. Solids 34(2):125–145, 1986), in the principal stretches:
    /// W = Σ 2μᵢ/αᵢ² [λ₁^αᵢ + λ₂^αᵢ + λ₃^αᵢ − 3 + (J^(−αᵢβ) − 1)/β], β = ν/(1 − 2ν).
    /// The shear moduli μᵢ add up to the elastic μ, the first term taking what the others leave, so at small
    /// strain it is the elastic material. In uniaxial stress the lateral stretch is λ^(−ν). With every
    /// μᵢ > 0 it is stable at every strain (Storåkers 1986).
    Foam {
        /// α₁, not 0. A large positive one stiffens in tension, a negative one in compression.
        exponent: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        second: Option<FoamTerm>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        third: Option<FoamTerm>,
    },
}

/// A term of a foam's energy ([`Hyperelastic::Foam`]).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FoamTerm {
    /// μᵢ, a stress above 0.
    pub shear: f64,
    /// αᵢ, not 0.
    pub exponent: f64,
}

fn is_zero(v: &f64) -> bool {
    *v == 0.0
}

fn is_one(v: &f64) -> bool {
    *v == 1.0
}

/// The largest optimal stretch λ₀ of a muscle: beyond any tissue, and a bound keeps its powers finite.
const MAX_OPTIMAL_STRETCH: f64 = 10.0;

/// The share of its largest force that an active muscle fibre has at the stretch `x` over its optimal
/// one, and the slope: 1 at x = 1, and 0 below 0.4 and above 1.6 (Blemker et al. 2005, table 1).
pub fn muscle_force(x: f64) -> [f64; 2] {
    if x > 0.6 && x < 1.4 {
        [1.0 - 4.0 * (1.0 - x) * (1.0 - x), 8.0 * (1.0 - x)]
    } else if x > 0.4 && x < 1.6 {
        let end = if x < 1.0 { 0.4 } else { 1.6 };
        [9.0 * (x - end) * (x - end), 18.0 * (x - end)]
    } else {
        [0.0, 0.0]
    }
}

/// The largest swelling J₀ of a gel as drawn: beyond any gel, and its equilibrium keeps its digits.
const MAX_SWELLING: f64 = 1e4;

/// The solvent's potential that mixing alone gives a gel of `swelling` J > 1,
/// ln(1 − 1/J) + 1/J + χ/J², and its slope (Flory and Huggins; Hong et al. 2009, eq. 18).
pub fn mixing_potential(swelling: f64, chi: f64) -> [f64; 2] {
    let share = 1.0 / swelling;
    [libm::log1p(-share) + share + chi * share * share, share * share * (1.0 / (swelling - 1.0) - 2.0 * chi * share)]
}

/// The largest size of a foam's exponent: beyond any foam's, and a bound keeps its powers finite.
const MAX_FOAM_EXPONENT: f64 = 100.0;

/// `v` over its length; `None` when it is zero or not finite.
fn unit(v: [f64; 3]) -> Option<[f64; 3]> {
    let largest = v.iter().fold(0.0f64, |m, c| m.max(c.abs()));
    if !(largest > 0.0 && v.iter().all(|c| c.is_finite())) {
        return None;
    }
    let s = v.map(|c| c / largest);
    let length = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
    Some(s.map(|c| c / length))
}

/// The least sine of the angle between the two directions that a tissue's axes are given by: closer
/// ones do not say where the second is.
const MIN_AXES_SINE: f64 = 1e-3; // unit-factors: a sine, not a conversion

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
            Hyperelastic::Gent { .. } => "Gent",
            Hyperelastic::ArrudaBoyce { .. } => "Arruda–Boyce",
            Hyperelastic::Holzapfel { .. } => "Holzapfel–Gasser–Ogden",
            Hyperelastic::Fung { .. } => "Fung",
            Hyperelastic::Gel { .. } => "swelling gel",
            Hyperelastic::Foam { .. } => "elastomeric foam",
        }
    }

    /// The unit axes 1, 2 and 3 of a Fung tissue; `None` for another model, or when the directions
    /// given do not make axes.
    pub fn axes(&self) -> Option<[[f64; 3]; 3]> {
        let Hyperelastic::Fung { axis_1, axis_2, .. } = *self else { return None };
        let first = unit(axis_1)?;
        let normal = vector_product(first, unit(axis_2)?);
        if !(normal.iter().map(|c| c * c).sum::<f64>() >= MIN_AXES_SINE * MIN_AXES_SINE) {
            return None;
        }
        let third = unit(normal)?;
        Some([first, unit(vector_product(third, first))?, third])
    }

    /// The terms of a foam with the elastic shear modulus μ, the first with what the others leave of it; none for
    /// another model.
    pub fn foam_terms(&self, shear: f64) -> Vec<FoamTerm> {
        let Hyperelastic::Foam { exponent, second, third } = *self else { return Vec::new() };
        let others = [second, third];
        let left = others.iter().flatten().fold(shear, |left, t| left - t.shear);
        std::iter::once(FoamTerm { shear: left, exponent }).chain(others.into_iter().flatten()).collect()
    }

    /// Of a gel with the shear modulus μ as drawn, the solvent's potential m₀ in that state and the
    /// gel's Poisson's ratio when loads are slow enough for the solvent to move; `None` for another model.
    ///
    /// The Kirchhoff stress τ = μ b − μ J₀^(−2/3) I + J s (g(J₀J) − m) I ([`mixing_potential`] g) vanishes at
    /// b = I for m₀, and its slope with J there is Lamé's λ = s J₀ g′(J₀) − μ (1 − J₀^(−2/3)).
    pub fn gel_start(&self, shear: f64) -> Option<[f64; 2]> {
        let Hyperelastic::Gel { swelling, chi, mixing_stress, .. } = *self else { return None };
        let [g, slope] = mixing_potential(swelling, chi);
        let held = shear * (1.0 - libm::pow(swelling, -2.0 / 3.0));
        let lame = mixing_stress * swelling * slope - held;
        Some([g + held / mixing_stress, lame / (2.0 * (lame + shear))])
    }

    /// Whether the material has directions of its own.
    pub fn is_anisotropic(&self) -> bool {
        matches!(self, Hyperelastic::Holzapfel { .. } | Hyperelastic::Fung { .. })
    }

    /// The unit directions of the fibre families, none for an isotropic model.
    pub fn fibres(&self) -> [Option<[f64; 3]>; 2] {
        match *self {
            Hyperelastic::Holzapfel { fibre, second_fibre, .. } => [unit(fibre), second_fibre.and_then(unit)],
            _ => [None, None],
        }
    }

    /// Whether the material mirrors about the XY plane, as a 2D element's motion does: each fibre
    /// lies in the plane or along Z, or the two families are each other's mirror images; of a Fung
    /// tissue's axes, one is along Z.
    pub fn mirrors_about_xy(&self) -> bool {
        /// Components of unit vectors closer than this are equal.
        const SAME: f64 = 1e-9; // unit-factors: a tolerance on direction cosines
        // In the plane (no Z component), or along Z (no X or Y component, a unit vector).
        let alone = |a: [f64; 3]| a[2].abs() <= SAME || libm::hypot(a[0], a[1]) <= SAME;
        if matches!(self, Hyperelastic::Fung { .. }) {
            return self.axes().is_some_and(|axes| axes.iter().any(|a| libm::hypot(a[0], a[1]) <= SAME));
        }
        match self.fibres() {
            [Some(a), Some(b)] if !(alone(a) && alone(b)) => {
                [1.0_f64, -1.0].iter().any(|s| (a[0] - s * b[0]).abs() <= SAME && (a[1] - s * b[1]).abs() <= SAME && (a[2] + s * b[2]).abs() <= SAME)
            }
            [a, b] => a.is_none_or(alone) && b.is_none_or(alone),
        }
    }

    /// The constants Cᵢ of the Arruda–Boyce series W̄ = Σ Cᵢ (Ī₁ⁱ − 3ⁱ), i = 1 to 5, for the
    /// small-strain shear modulus μ: Cᵢ = μ₀ aᵢ λ_m^(2−2i) with the coefficients aᵢ = 1/2, 1/20,
    /// 11/1050, 19/7000, 519/673750 of the inverse Langevin function's expansion, and μ₀ the rubbery
    /// modulus whose series has the slope μ/2 at Ī₁ = 3 (Arruda & Boyce 1993).
    pub fn arruda_boyce(shear: f64, locking_stretch: f64) -> [f64; 5] {
        let square = 1.0 / (locking_stretch * locking_stretch);
        let mut c = [1.0 / 2.0, 1.0 / 20.0, 11.0 / 1050.0, 19.0 / 7000.0, 519.0 / 673_750.0];
        // Terms aᵢ λ_m^(2−2i), and the sum of i 3^(i−1) of each: half the ratio μ/μ₀.
        let (mut power, mut three, mut slope) = (1.0, 1.0, 0.0);
        for (i, a) in (1u32..).zip(&mut c) {
            *a *= power;
            slope += f64::from(i) * three * *a;
            power *= square;
            three *= 3.0;
        }
        c.map(|a| a * shear / (2.0 * slope))
    }

    /// The polynomial constants (C₁₀, C₀₁, C₂₀, C₃₀) for the shear modulus μ: the whole energy of the
    /// neo-Hookean, Mooney–Rivlin and Yeoh models, and the expansion to third order in Ī₁ − 3 of the
    /// Gent and Arruda–Boyce ones; the matrix's alone for the Holzapfel–Gasser–Ogden and Fung ones; the shear modulus alone for a gel and a foam.
    pub fn constants(&self, shear: f64) -> [f64; 4] {
        match *self {
            Hyperelastic::NeoHookean {}
            | Hyperelastic::Holzapfel { .. }
            | Hyperelastic::Fung { .. }
            | Hyperelastic::Gel { .. }
            | Hyperelastic::Foam { .. } => [shear / 2.0, 0.0, 0.0, 0.0],
            Hyperelastic::MooneyRivlin { c01 } => [shear / 2.0 - c01, c01, 0.0, 0.0],
            Hyperelastic::Yeoh { c20, c30 } => [shear / 2.0, 0.0, c20, c30],
            Hyperelastic::Gent { limit } => [shear / 2.0, 0.0, shear / (4.0 * limit), shear / (6.0 * limit * limit)],
            Hyperelastic::ArrudaBoyce { locking_stretch } => {
                // The binomial expansion of Σ Cᵢ (3 + x)ⁱ.
                let [_, c2, c3, c4, c5] = Self::arruda_boyce(shear, locking_stretch);
                [shear / 2.0, 0.0, c2 + 9.0 * c3 + 54.0 * c4 + 270.0 * c5, c3 + 12.0 * c4 + 90.0 * c5]
            }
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
            Hyperelastic::Gent { limit } => {
                if !(limit > 0.0 && limit <= MAX_CHAIN_LIMIT) {
                    return Err(Error::Invalid(format!(
                        "the Gent limit J_m = {limit} must be above 0 and at most {MAX_CHAIN_LIMIT:e} (the largest Ī₁ − 3)"
                    )));
                }
                if !self.constants(shear).iter().all(|c| c.is_finite()) {
                    return Err(Error::Invalid(format!(
                        "the Gent limit J_m = {limit} is too small for the shear modulus μ = {shear}: its constants overflow"
                    )));
                }
            }
            Hyperelastic::Holzapfel { k1, k2, dispersion, fibre, second_fibre, active_stress, optimal_stretch } => {
                if !(k1 > 0.0 && k1.is_finite()) {
                    return Err(Error::Invalid(format!("the fibre stiffness k1 = {k1} must be a positive stress")));
                }
                if !(k2 >= 0.0 && k2.is_finite()) {
                    return Err(Error::Invalid(format!("the fibre exponent k2 = {k2} must be zero or more")));
                }
                if !(0.0..=1.0 / 3.0).contains(&dispersion) {
                    return Err(Error::Invalid(format!(
                        "the fibre dispersion {dispersion} must be from 0 (all along the fibre direction) to 1/3 (no preferred direction)"
                    )));
                }
                if unit(fibre).is_none() || second_fibre.is_some_and(|b| unit(b).is_none()) {
                    return Err(Error::Invalid("a fibre direction must be a finite vector other than zero".into()));
                }
                if !(active_stress >= 0.0 && active_stress.is_finite()) {
                    return Err(Error::Invalid(format!("the active stress {active_stress} of the muscle must be zero or more")));
                }
                if !(optimal_stretch > 0.0 && optimal_stretch <= MAX_OPTIMAL_STRETCH) {
                    return Err(Error::Invalid(format!(
                        "the optimal stretch {optimal_stretch} of the muscle must be above 0 and at most {MAX_OPTIMAL_STRETCH}"
                    )));
                }
            }
            Hyperelastic::Fung { c, normal, coupling, shear: shears, .. } => {
                if !(c > 0.0 && c.is_finite()) {
                    return Err(Error::Invalid(format!("the Fung constant c = {c} must be a positive stress")));
                }
                if let Some(s) = shears.iter().find(|s| !(**s >= 0.0 && s.is_finite())) {
                    return Err(Error::Invalid(format!("the Fung shear exponent {s} must be zero or more")));
                }
                // Q ≥ 0 at every strain: no principal minor of the normal strains' matrix is negative.
                // A minor may fall below zero by round-off of the size of its own terms, so each is checked against
                // those, not the largest entry: a boundary case such as a rank-one matrix passes, and a small block
                // beside a large exponent does not hide a negative minor.
                let ([b11, b22, b33], [b12, b13, b23]) = (normal, coupling);
                let roundoff = 1e-12; // unit-factors: relative round-off
                let minors = [
                    (b11, b11.abs()),
                    (b22, b22.abs()),
                    (b33, b33.abs()),
                    (b11 * b22 - b12 * b12, (b11 * b22).abs() + b12 * b12),
                    (b11 * b33 - b13 * b13, (b11 * b33).abs() + b13 * b13),
                    (b22 * b33 - b23 * b23, (b22 * b33).abs() + b23 * b23),
                    (
                        b11 * (b22 * b33 - b23 * b23) - b12 * (b12 * b33 - b13 * b23) + b13 * (b12 * b23 - b13 * b22),
                        b11.abs() * ((b22 * b33).abs() + b23 * b23)
                            + b12.abs() * ((b12 * b33).abs() + (b13 * b23).abs())
                            + b13.abs() * ((b12 * b23).abs() + (b13 * b22).abs()),
                    ),
                ];
                if !minors.iter().all(|(m, terms)| m.is_finite() && *m >= -roundoff * terms) {
                    return Err(Error::Invalid(format!(
                        "the Fung exponents normal {normal:?} and coupling {coupling:?} must give Q ≥ 0 at every strain: none of `normal` below 0, and `coupling` small enough beside them (b12² at most b11 b22, and so on)"
                    )));
                }
                if self.axes().is_none() {
                    return Err(Error::Invalid(
                        "the Fung tissue's axis_1 and axis_2 must be finite vectors other than zero, not along one line".into(),
                    ));
                }
            }
            Hyperelastic::Gel { swelling, chi, mixing_stress, potential } => {
                if !(swelling > 1.0 && swelling <= MAX_SWELLING) {
                    return Err(Error::Invalid(format!(
                        "the gel's swelling {swelling}, its volume as drawn over its dry volume, must be above 1 and at most {MAX_SWELLING}"
                    )));
                }
                finite("gel's chi", chi)?;
                if !(mixing_stress > 0.0 && mixing_stress.is_finite()) {
                    return Err(Error::Invalid(format!("the gel's mixing stress kT/v = {mixing_stress} must be a positive stress")));
                }
                if !(potential <= 0.0 && potential.is_finite()) {
                    return Err(Error::Invalid(format!("the solvent's potential {potential} must be 0 (the liquid solvent) or below (its vapour)")));
                }
                // Stable is 3λ + 2μ > 0, a Poisson's ratio from −1 to ½; below λ + μ = 0 it comes out above ½.
                let stable = self.gel_start(shear).is_some_and(|[start, poisson]| start.is_finite() && poisson > -1.0 && poisson < 0.5);
                if !stable {
                    return Err(Error::Invalid(format!(
                        "a gel of swelling {swelling} with chi {chi} is not stable as drawn: it would give off its solvent and collapse; use a smaller chi or swelling, or a stiffer gel"
                    )));
                }
            }
            Hyperelastic::Foam { .. } => {
                for t in self.foam_terms(shear) {
                    if !(t.shear > 0.0 && t.shear.is_finite()) {
                        return Err(Error::Invalid(format!(
                            "the shear moduli of the foam's terms must be above 0 and add up to less than the elastic μ = {shear}, whose rest is the first term's (one is {})",
                            t.shear
                        )));
                    }
                    if !(t.exponent != 0.0 && t.exponent.abs() <= MAX_FOAM_EXPONENT) {
                        return Err(Error::Invalid(format!(
                            "the foam's exponent {} must be from −{MAX_FOAM_EXPONENT} to {MAX_FOAM_EXPONENT} and not 0",
                            t.exponent
                        )));
                    }
                }
            }
            Hyperelastic::ArrudaBoyce { locking_stretch } => {
                if !(locking_stretch > 1.0 && locking_stretch <= MAX_CHAIN_LIMIT) {
                    return Err(Error::Invalid(format!(
                        "the Arruda–Boyce locking stretch λ_m = {locking_stretch} must be above 1 and at most {MAX_CHAIN_LIMIT:e}"
                    )));
                }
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

/// One point of a hardening table: the yield stress at an equivalent plastic strain.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HardeningPoint {
    /// Equivalent plastic strain.
    pub strain: f64,
    /// Yield stress (von Mises equivalent).
    pub stress: f64,
}

/// Rate-independent or Johnson–Cook von Mises plasticity (needs isotropic elasticity).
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
}

fn one() -> f64 {
    1.0
}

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
        }
    }

    /// The initial yield stress (at zero plastic strain, the reference rate and room
    /// temperature).
    pub fn initial_yield(&self) -> f64 {
        match self {
            Plastic::Bilinear { yield_stress, .. } => *yield_stress,
            Plastic::Table { points } => points.first().map_or(0.0, |p| p.stress),
            Plastic::JohnsonCook { a, .. } => *a,
        }
    }

    pub fn validate(&self) -> Result<()> {
        match self {
            Plastic::Bilinear { yield_stress, hardening_modulus, .. } => {
                positive("yield stress", *yield_stress)?;
                nonnegative("hardening modulus", *hardening_modulus)?;
            }
            Plastic::Table { points } => {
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
        }
        if let Some(Damage::JohnsonCook { d1, d2, d3, d4, d5 }) = self.damage {
            for (what, v) in [("D1", d1), ("D2", d2), ("D3", d3), ("D4", d4), ("D5", d5)] {
                finite(what, v)?;
            }
            match &self.plastic {
                None => return Err(Error::Invalid("damage needs plasticity (it accumulates with the plastic strain)".into())),
                Some(Plastic::JohnsonCook { .. }) => {}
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

    /// The force–length curve is smooth where its pieces meet, and a file without a muscle says nothing of it.
    #[test]
    fn muscle_pulls_hardest_at_its_optimal_stretch() {
        assert_eq!(muscle_force(1.0), [1.0, 0.0]);
        assert_eq!([muscle_force(0.3), muscle_force(1.7), muscle_force(f64::NAN)], [[0.0; 2]; 3]);
        for x in [0.4, 0.6, 1.4, 1.6] {
            let (a, b) = (muscle_force(x - 1e-9), muscle_force(x + 1e-9));
            assert!((a[0] - b[0]).abs() < 1e-7, "{x}: {a:?} {b:?}");
        }
        for x in [0.5, 0.8, 1.2, 1.5] {
            let slope = (muscle_force(x + 1e-6)[0] - muscle_force(x - 1e-6)[0]) / 2e-6;
            assert!((slope - muscle_force(x)[1]).abs() < 1e-6, "{x}");
        }
        let of = |v: serde_json::Value| serde_json::from_value::<Hyperelastic>(v).unwrap();
        let tissue = of(serde_json::json!({"type": "holzapfel", "k1": 2.0, "k2": 0.8, "fibre": [1, 0, 0]}));
        assert_eq!(serde_json::to_value(tissue).unwrap().as_object().unwrap().len(), 5, "{tissue:?}");
        let muscle = |stress: f64, stretch: f64| {
            of(
                serde_json::json!({"type": "holzapfel", "k1": 2.0, "k2": 0.8, "fibre": [1, 0, 0], "active_stress": stress, "optimal_stretch": stretch}),
            )
        };
        assert!(muscle(300.0, 1.4).validate(1.0).is_ok());
        assert!(muscle(-1.0, 1.0).validate(1.0).is_err() && muscle(1.0, 0.0).validate(1.0).is_err() && muscle(1.0, 1e9).validate(1.0).is_err());
    }

    /// A Fung tissue has right-handed unit axes, an exponent that is never negative, and in 2D an axis
    /// along the normal.
    #[test]
    fn a_fung_tissue_has_axes_and_a_stable_exponent() {
        let of = |axis_1: [f64; 3], axis_2: [f64; 3]| Hyperelastic::Fung {
            c: 26.95,
            normal: [0.9925, 0.4180, 0.0089],
            coupling: [0.0749, 0.0193, 0.0295],
            shear: [5.0, 0.0, 0.0],
            axis_1,
            axis_2,
        };
        let artery = of([0.0, 0.0, 2.0], [0.0, 3.0, 1.0]);
        artery.validate(1.0).unwrap();
        assert_eq!(artery.axes(), Some([[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]]));
        assert!(artery.mirrors_about_xy() && of([3.0, 4.0, 0.0], [1.0, 0.0, 0.0]).mirrors_about_xy());
        assert!(!of([0.0, 1.0, 1.0], [1.0, 0.0, 0.0]).mirrors_about_xy());
        for (a, b) in [([0.0; 3], [1.0, 0.0, 0.0]), ([1.0, 0.0, 0.0], [-2.0, 0.0, 0.0]), ([1.0, 0.0, 0.0], [f64::NAN, 1.0, 0.0])] {
            assert!(of(a, b).validate(1.0).is_err(), "{a:?} {b:?}");
        }
        for (c, normal, coupling, shear) in [
            (0.0, [1.0; 3], [0.0; 3], [0.0; 3]),
            (1.0, [1.0, -0.1, 1.0], [0.0; 3], [0.0; 3]),
            (1.0, [1.0; 3], [1.1, 0.0, 0.0], [0.0; 3]),
            // Each pair is stable, all three together are not.
            (1.0, [1.0; 3], [0.9, 0.9, -0.9], [0.0; 3]),
            (1.0, [1.0; 3], [0.0; 3], [0.0, -1.0, 0.0]),
            (1.0, [f64::INFINITY, 1.0, 1.0], [0.0; 3], [0.0; 3]),
        ] {
            let bad = Hyperelastic::Fung { c, normal, coupling, shear, axis_1: [1.0, 0.0, 0.0], axis_2: [0.0, 1.0, 0.0] };
            assert!(bad.validate(1.0).is_err(), "{bad:?}");
        }
        let text = r#"{"type": "fung", "c": 1, "normal": [1, 0, 0], "shear": [0, 0, 0], "axis_1": [1, 0, 0], "axis_2": [0, 1, 0]}"#;
        serde_json::from_str::<Hyperelastic>(text).unwrap().validate(1.0).unwrap();
    }

    /// A gel starts in equilibrium at its swelling (Hong et al. 2009, eq. 19), and one that would collapse
    /// is refused.
    #[test]
    fn a_gel_starts_in_equilibrium() {
        let gel = |swelling: f64, chi: f64, mixing_stress: f64, potential: f64| Hyperelastic::Gel { swelling, chi, mixing_stress, potential };
        let (nv, stretch, chi, s) = (1e-2_f64, 1.5_f64, 0.1, 4e7);
        let j = stretch.powi(3);
        let shear = nv * s / stretch;
        let [start, poisson] = gel(j, chi, s, 0.0).gel_start(shear).unwrap();
        let want = nv * (1.0 / stretch - 1.0 / j) + (1.0 - 1.0 / j).ln() + 1.0 / j + chi / (j * j);
        assert!((start / want - 1.0).abs() < 1e-12, "{start}, not {want}");
        assert!((0.0..0.5).contains(&poisson), "{poisson}");
        assert_eq!(Hyperelastic::NeoHookean {}.gel_start(shear), None);
        for swelling in [1.01, 3.0, 1e4] {
            let h = 1e-5 * (swelling - 1.0);
            let slope = (mixing_potential(swelling + h, chi)[0] - mixing_potential(swelling - h, chi)[0]) / (2.0 * h);
            assert!((slope / mixing_potential(swelling, chi)[1] - 1.0).abs() < 1e-4, "{swelling}");
        }
        gel(j, chi, s, -0.01).validate(shear).unwrap();
        for bad in [
            gel(1.0, chi, s, 0.0),
            gel(f64::NAN, chi, s, 0.0),
            gel(j, f64::INFINITY, s, 0.0),
            gel(j, chi, 0.0, 0.0),
            gel(j, chi, s, 0.1),
            // A poor solvent parts from so swollen a network.
            gel(50.0, 2.0, s, 0.0),
        ] {
            assert!(bad.validate(shear).is_err(), "{bad:?}");
        }
        let text = r#"{"type": "gel", "swelling": 2, "chi": 0.1, "mixing_stress": 1000}"#;
        assert_eq!(serde_json::from_str::<Hyperelastic>(text).unwrap(), gel(2.0, 0.1, 1000.0, 0.0));
    }

    /// A foam's first term has what the others leave of the elastic shear modulus.
    #[test]
    fn a_foams_terms_add_up_to_the_shear_modulus() {
        let of = |v: serde_json::Value| serde_json::from_value::<Hyperelastic>(v).unwrap();
        let two = of(serde_json::json!({"type": "foam", "exponent": 8, "second": {"shear": 0.25, "exponent": -2}}));
        two.validate(1.0).unwrap();
        assert_eq!(two.foam_terms(1.0), [FoamTerm { shear: 0.75, exponent: 8.0 }, FoamTerm { shear: 0.25, exponent: -2.0 }]);
        assert!(serde_json::to_value(two).unwrap().get("third").is_none());
        assert!(two.validate(0.25).is_err(), "nothing is left for the first term");
        for bad in [
            serde_json::json!({"type": "foam", "exponent": 0}),
            serde_json::json!({"type": "foam", "exponent": 1000}),
            serde_json::json!({"type": "foam", "exponent": 8, "third": {"shear": -0.1, "exponent": 2}}),
        ] {
            assert!(of(bad.clone()).validate(1.0).is_err(), "{bad}");
        }
        assert!(Hyperelastic::NeoHookean {}.foam_terms(1.0).is_empty());
    }

    /// Fibres need a stiffness and a direction, and a 2D model their mirror images.
    #[test]
    fn fibres_have_a_direction_and_mirror_in_2d() {
        let of = |v: serde_json::Value| serde_json::from_value::<Hyperelastic>(v).unwrap();
        let one = of(serde_json::json!({"type": "holzapfel", "k1": 2.0, "k2": 0.8, "fibre": [3, 4, 0]}));
        assert!(one.validate(1.0).is_ok() && one.mirrors_about_xy());
        assert_eq!(one.fibres(), [Some([0.6, 0.8, 0.0]), None]);
        assert_eq!(serde_json::to_value(one).unwrap().get("second_fibre"), None);
        let pair = |a: [f64; 3], b: [f64; 3]| Hyperelastic::Holzapfel {
            k1: 2.0,
            k2: 0.8,
            dispersion: 0.1,
            fibre: a,
            second_fibre: Some(b),
            active_stress: 0.0,
            optimal_stretch: 1.0,
        };
        assert!(pair([0.0, 1.0, 2.0], [0.0, -2.0, 4.0]).mirrors_about_xy());
        assert!(pair([1.0, 0.0, 0.0], [0.0, 0.0, -5.0]).mirrors_about_xy());
        assert!(!pair([0.0, 1.0, 2.0], [0.0, 1.0, 3.0]).mirrors_about_xy());
        assert!(!pair([0.0, 1.0, 2.0], [1.0, 0.0, 0.0]).mirrors_about_xy());
        for (k1, k2, dispersion, fibre) in [
            (0.0, 1.0, 0.0, [1.0, 0.0, 0.0]),
            (f64::NAN, 1.0, 0.0, [1.0, 0.0, 0.0]),
            (1.0, -1.0, 0.0, [1.0, 0.0, 0.0]),
            (1.0, 1.0, 0.4, [1.0, 0.0, 0.0]),
            (1.0, 1.0, -0.1, [1.0, 0.0, 0.0]),
            (1.0, 1.0, 0.0, [0.0; 3]),
            (1.0, 1.0, 0.0, [f64::INFINITY, 0.0, 0.0]),
        ] {
            let bad = Hyperelastic::Holzapfel { k1, k2, dispersion, fibre, second_fibre: None, active_stress: 0.0, optimal_stretch: 1.0 };
            assert!(bad.validate(1.0).is_err(), "{bad:?}");
        }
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
            Hyperelastic::Gent { limit: 0.0 },
            Hyperelastic::Gent { limit: 1e-200 },
            Hyperelastic::Gent { limit: -5.0 },
            Hyperelastic::Gent { limit: f64::INFINITY },
            Hyperelastic::ArrudaBoyce { locking_stretch: 1.0 },
            Hyperelastic::ArrudaBoyce { locking_stretch: f64::NAN },
        ] {
            assert!(Material { hyperelastic: Some(bad), ..m.clone() }.validate().is_err(), "{bad:?}");
        }
    }

    /// The Arruda–Boyce constants keep the elastic μ: μ/μ₀ = 1 + 3/(5λ_m²) + 99/(175λ_m⁴) +
    /// 513/(875λ_m⁶) + 42039/(67375λ_m⁸), the series' own; and both chain models tend to the
    /// neo-Hookean one as their limit goes to infinity.
    #[test]
    fn chain_models_keep_the_elastic_shear_modulus() {
        let (mu, stretch) = (1.7, 2.5_f64);
        let c = Hyperelastic::arruda_boyce(mu, stretch);
        let s = stretch.powi(-2);
        let ratio = 1.0 + 3.0 / 5.0 * s + 99.0 / 175.0 * s * s + 513.0 / 875.0 * s.powi(3) + 42039.0 / 67375.0 * s.powi(4);
        assert!((c[0] * 2.0 * ratio / mu - 1.0).abs() < 1e-14, "{c:?}");
        let slope: f64 = (0..5).map(|i| (i + 1) as f64 * 3f64.powi(i) * c[i as usize]).sum();
        assert!((2.0 * slope / mu - 1.0).abs() < 1e-14);
        // The expansion about Ī₁ = 3 against the energies themselves.
        let x = 1e-2_f64;
        let series: f64 = (0..5).map(|i| c[i as usize] * ((3.0 + x).powi(i + 1) - 3f64.powi(i + 1))).sum();
        let gent = -0.5 * mu * 30.0 * (-x / 30.0_f64).ln_1p();
        for (model, energy) in [(Hyperelastic::ArrudaBoyce { locking_stretch: stretch }, series), (Hyperelastic::Gent { limit: 30.0 }, gent)] {
            let [c10, _, c20, c30] = model.constants(mu);
            assert!((c10 * x + c20 * x * x + c30 * x * x * x - energy).abs() < 1e-9 * mu, "{}", model.name());
        }
        for model in [Hyperelastic::ArrudaBoyce { locking_stretch: MAX_CHAIN_LIMIT }, Hyperelastic::Gent { limit: MAX_CHAIN_LIMIT }] {
            model.validate(mu).unwrap();
            let far = model.constants(mu);
            assert!(far[0] == mu / 2.0 && far[2] < 1e-19 && far[3] < 1e-19, "{far:?}");
        }
        for text in [r#"{"type": "gent", "limit": 50}"#, r#"{"type": "arruda_boyce", "locking_stretch": 4}"#] {
            serde_json::from_str::<Hyperelastic>(text).unwrap().validate(mu).unwrap();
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
