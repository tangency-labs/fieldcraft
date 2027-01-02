//! The material point of finite-strain analysis: from the deformation gradient F (and the
//! material's history) to the stress and its consistent tangent.
//!
//! **Stress measure.** A material returns the **Kirchhoff stress** τ = J σ (J = det F, σ the
//! Cauchy stress) and the **spatial tangent** c of the Lie derivative of τ, L_v τ = c : d, with
//! d the rate of deformation. Both are 6-vectors and 6 × 6 matrices in the order xx, yy, zz,
//! xy, xz, yz, c taking engineering shears like the small-strain elasticity matrices (so the
//! linear elasticity D is c at F = I). This is the total Lagrangian formulation written with
//! spatial quantities: τ = F S Fᵀ and c_ijkl = F_iI F_jJ F_kK F_lL C_IJKL push the second
//! Piola–Kirchhoff stress S and its material tangent C = ∂S/∂E forward, so the internal forces
//! ∫ Bₓᵀ τ dV₀ and the stiffness ∫ (Bₓᵀ c Bₓ + ∇ₓN·τ∇ₓN) dV₀, with the shape function gradients
//! of the current configuration and integrals over the reference volume, are exactly the total
//! Lagrangian ∫ B₀ᵀ S dV₀ and its linearization (J. Bonet, R. D. Wood, *Nonlinear Continuum
//! Mechanics for Finite Element Analysis*, 2nd ed., Cambridge 2008, §7.4 and §9.2; G. A.
//! Holzapfel, *Nonlinear Solid Mechanics*, Wiley 2000, §6.6). Finite-strain plasticity (the
//! exponential return map of J. C. Simo, CMAME 99:61–112, 1992) gives τ and c directly, which is
//! why the interface is spatial.
//!
//! **History.** A material keeps [`MaterialModel::history_len`] numbers per integration point.
//! An evaluation reads the history committed at the end of the last converged increment and
//! writes the updated one to a separate slice; the solver commits it when the increment
//! converges, so a rejected iteration or a cut-back increment leaves no trace. The elastic
//! materials here keep none.
//!
//! **Materials:**
//! - **St Venant–Kirchhoff**: S = D E with E = ½(FᵀF − I) the Green–Lagrange strain and D the
//!   small-strain elasticity (isotropic or orthotropic in the global axes): an elastic material
//!   in a nonlinear step. Exact for large rotations with small strains; it softens without bound
//!   in large compression, so large strains want a hyperelastic model.
//! - **Neo-Hookean** (compressible, with the isochoric–volumetric split of P. J. Flory,
//!   *Thermodynamic relations for high elastic materials*, Trans. Faraday Soc. 57:829–838, 1961):
//!   W = μ/2 (Ī₁ − 3) + U(J), Ī₁ = J^(−2/3) tr b, U = κ/2 (J − 1)². Then
//!   τ = μ dev b̄ + J U′ I with b̄ = J^(−2/3) b, and
//!   c = ⅔ μ tr b̄ ℙ − ⅔ (τ_iso ⊗ I + I ⊗ τ_iso) + J (p̃ I ⊗ I − 2p 𝕀), with p = U′(J),
//!   p̃ = p + J U″(J), 𝕀 the symmetric fourth-order identity and ℙ = 𝕀 − ⅓ I ⊗ I (Holzapfel 2000,
//!   §6.6, eqs. 6.165–6.169 and 6.193, in Kirchhoff form). The split is what the mixed (hybrid)
//!   elements need: they take the isochoric part from [`MaterialModel::isochoric`] and the
//!   volumetric one from [`MaterialModel::volumetric`] with the element's own dilatation.
//! - **Mooney–Rivlin and Yeoh**: decoupled polynomials
//!   W̄ = C₁₀ (Ī₁ − 3) + C₀₁ (Ī₂ − 3) + C₂₀ (Ī₁ − 3)² + C₃₀ (Ī₁ − 3)³ with the neo-Hookean volume; their fictitious stress and
//!   elasticity from Holzapfel 2000, eqs. 6.193 and 6.168 ([`MaterialModel::Polynomial`]).
//! - **Gent and Arruda–Boyce**: rubber whose molecular chains have a limited extension, functions of
//!   Ī₁ alone. Gent: W̄ = −(μ J_m/2) ln(1 − (Ī₁ − 3)/J_m) (A. N. Gent, Rubber Chem. Technol.
//!   69(1):59–61, 1996); an Ī₁ − 3 at or past J_m has no energy and is an error, which a nonlinear
//!   step answers with a smaller increment. Arruda–Boyce: W̄ = Σ Cᵢ (Ī₁ⁱ − 3ⁱ), five terms (E. M.
//!   Arruda, M. C. Boyce, J. Mech. Phys. Solids 41(2):389–412, 1993). Stress and elasticity from
//!   Ψ₁ = ∂W̄/∂Ī₁ and Ψ₁₁ as for the polynomials.
//! - **Holzapfel–Gasser–Ogden**: soft tissue, a neo-Hookean matrix with one or two families of
//!   fibres that carry tension only ([`Fibres`]; G. A. Holzapfel, T. C. Gasser, R. W. Ogden,
//!   J. Elasticity 61:1–48, 2000; T. C. Gasser, R. W. Ogden, G. A. Holzapfel, J. R. Soc. Interface
//!   3(6):15–35, 2006). With m̄ = J^(−2/3) F a ⊗ F a of a family's direction a and
//!   n̄ = κ_d b̄ + (1 − 3κ_d) m̄, its fibre strain is E = tr n̄ − 1 and, for g(E) = k₁/(2k₂)
//!   (exp(k₂E²) − 1), it adds 2 g′ n̄ to the fictitious stress and 4 g″ n̄ ⊗ n̄ to the fictitious
//!   elasticity while E > 0. (The 2006 paper leaves a family out when Ī₄ ≤ 1, which is E ≤ 0
//!   without dispersion; with it, E ≤ 0 is the condition that keeps the stress continuous.)
//!   Muscle along a direction adds T = λ̄ ∂W/∂λ̄ = σ f(λ̄/λ₀) λ̄/λ₀ with λ̄² = tr m̄ (S. S. Blemker, P. M.
//!   Pinsky, S. L. Delp, J. Biomech. 38:657–665, 2005): T/λ̄² m̄ to the fictitious stress and, for
//!   T as a function of λ̄, (T′/λ̄³ − 2T/λ̄⁴) m̄ ⊗ m̄ to the fictitious elasticity.
//! - **Fung**: an orthotropic soft tissue in a neo-Hookean matrix, W̄ = μ/2 (Ī₁ − 3) + c/2 (exp Q − 1)
//!   with Q = Ē : B : Ē of the isochoric Green–Lagrange strain Ē in the tissue's axes ([`Fung`]; C. J.
//!   Chuong, Y. C. Fung, J. Biomech. Eng. 105:268–274, 1983). With A = B : Ē the exponential's second
//!   Piola–Kirchhoff stress is c exp(Q) A and its material elasticity c exp(Q) (B + 2 A ⊗ A); F̄ = J^(−1/3) F
//!   pushes both forward to the fictitious stress and elasticity.
//! - **Gel**: a polymer network in equilibrium with its solvent (W. Hong, Z. Liu, Z. Suo, Int. J. Solids
//!   Struct. 46:3282–3289, 2009), from the freely swollen shape as drawn, whose swelling is J₀:
//!   τ = μ b + h(J) I with h = J s (g(J₀J) − m) − μ J₀^(−2/3), g the potential of mixing
//!   ([`fieldcraft_model::mixing_potential`]) and m the solvent's. The Lie derivative of b is zero, so
//!   c = J h′ I ⊗ I − 2h 𝕀. It has no isochoric–volumetric split.
//! - **Foam**: Hill's and Storåkers's compressible energy in the principal stretches (R. Hill, Adv. Appl.
//!   Mech. 18:1–75, 1978; B. Storåkers, J. Mech. Phys. Solids 34(2):125–145, 1986). With λ_A² and n_A the
//!   eigenvalues and directions of b, τ = Σ_A φ(λ_A²) n_A ⊗ n_A + h(J) I with φ(x) = Σ (2μᵢ/αᵢ) x^(αᵢ/2) and
//!   h = −Σ (2μᵢ/αᵢ) J^(−αᵢβ). In the principal frame the tangent of the first part has 2x φ′(x) − 2φ(x) for each
//!   direction and (y φ(x) − x φ(y))/(x − y) for the shear of two with x = λ_A², y = λ_B² (Holzapfel 2000, §6.6), found
//!   as (y/(x − y)) (φ(x) − φ(y)) − φ(y) from a divided difference that holds at x = y; that of the second is
//!   J h′ I ⊗ I − 2h 𝕀. It has no isochoric–volumetric split.
//! - **J2 plasticity** ([`crate::elastoplastic`]): Simo's multiplicative plasticity with the
//!   exponential return map in the principal logarithmic strains (isotropic hardening),
//!   Lagrangian logarithmic-strain return (finite kinematic hardening), or the
//!   additive radial return (small strain, [`MaterialModel::small_strain`]); decoupled too, the
//!   return deviatoric and the Hencky volume K/2 (ln J)².

use std::sync::Arc;

use fieldcraft_model::{Elastic, FoamTerm, Hyperelastic, mixing_potential, muscle_force};

use crate::dense::det3;
use crate::elastoplastic;
use crate::material::{Elasticity, elasticity, stress};
use crate::plasticity::J2;
use crate::rotation::{IDENTITY, Mat3, mul, transpose, voigt};
use crate::{Error, Result};

/// A 6 × 6 tangent in Voigt order, engineering-shear columns.
pub type Tangent = [[f64; 6]; 6];

/// The (row, column) of each Voigt component.
pub const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

/// The Kirchhoff stress and the spatial tangent of a material point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Response {
    pub stress: [f64; 6],
    pub tangent: Tangent,
}

/// The constitutive model of a solid in a nonlinear step.
#[derive(Debug, Clone, PartialEq)]
pub enum MaterialModel {
    StVenantKirchhoff(Box<Elasticity>),
    NeoHookean {
        shear: f64,
        bulk: f64,
    },
    /// A decoupled polynomial in the isochoric invariants,
    /// W̄ = C₁₀ (Ī₁ − 3) + C₀₁ (Ī₂ − 3) + C₂₀ (Ī₁ − 3)² + C₃₀ (Ī₁ − 3)³ with `c` = (C₁₀, C₀₁, C₂₀, C₃₀), and U = κ/2 (J − 1)²:
    /// Mooney–Rivlin and Yeoh.
    Polynomial {
        name: &'static str,
        c: [f64; 4],
        bulk: f64,
    },
    /// Gent's limited chain extension: `limit` is J_m, the largest Ī₁ − 3.
    Gent {
        shear: f64,
        limit: f64,
        bulk: f64,
    },
    /// The five-term Arruda–Boyce series, `c` = (C₁, …, C₅) of W̄ = Σ Cᵢ (Ī₁ⁱ − 3ⁱ).
    ArrudaBoyce {
        c: [f64; 5],
        bulk: f64,
    },
    /// Holzapfel–Gasser–Ogden tissue: a neo-Hookean matrix and its fibres.
    Holzapfel {
        shear: f64,
        fibres: Fibres,
        bulk: f64,
    },
    /// Fung's exponential law in a neo-Hookean matrix.
    Fung {
        shear: f64,
        tissue: Fung,
        bulk: f64,
    },
    /// A swelling gel in a solvent.
    Gel {
        shear: f64,
        gel: Gel,
    },
    /// Compressible foam: its terms and β = ν/(1 − 2ν).
    Foam {
        terms: Vec<FoamTerm>,
        beta: f64,
    },
    /// Von Mises plasticity (shared: one per material, whatever the element count).
    Plastic(Arc<J2>),
}

/// The fibre families of a Holzapfel–Gasser–Ogden material.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fibres {
    pub k1: f64,
    pub k2: f64,
    /// κ_d, from 0 to 1/3.
    pub dispersion: f64,
    /// Unit directions before loading.
    pub directions: [Option<[f64; 3]>; 2],
    /// The stress that muscle along the directions pulls with at its optimal stretch, as far as it is
    /// activated, and that stretch.
    pub active: f64,
    pub optimal: f64,
}

/// The exponential part of a Fung material, c/2 (exp Q − 1) (the terms of Q are in
/// [`Hyperelastic::Fung`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fung {
    pub c: f64,
    /// b₁₁, b₂₂, b₃₃.
    pub normal: [f64; 3],
    /// b₁₂, b₁₃, b₂₃.
    pub coupling: [f64; 3],
    /// s₁₂, s₁₃, s₂₃.
    pub shears: [f64; 3],
    /// The unit axes 1, 2, 3 before loading, a row each.
    pub axes: Mat3,
}

/// The solvent's part of a gel (the module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Gel {
    /// J₀.
    pub swelling: f64,
    pub chi: f64,
    /// kT/v.
    pub mixing_stress: f64,
    /// The solvent's potential over kT that leaves the gel as drawn, and by how much the present one is above it.
    pub start: f64,
    pub change: f64,
}

/// The 6 × 6 matrix of the symmetric fourth-order identity 𝕀 (engineering-shear columns).
pub(crate) fn identity4() -> Tangent {
    let mut i4 = [[0.0; 6]; 6];
    for k in 0..6 {
        i4[k][k] = if k < 3 { 1.0 } else { 0.5 };
    }
    i4
}

/// The matrix T with (F A Fᵀ) = T a for a symmetric A of Voigt vector a (tensor components):
/// T[(ij)][(IJ)] = F_iI F_jJ + F_iJ F_jI for I ≠ J and F_iI F_jI for I = J. A tangent pushes
/// forward as T C Tᵀ.
pub fn push_forward(f: &Mat3) -> Tangent {
    let mut t = [[0.0; 6]; 6];
    for (a, &(i, j)) in PAIRS.iter().enumerate() {
        for (b, &(ii, jj)) in PAIRS.iter().enumerate() {
            t[a][b] = if ii == jj { f[i][ii] * f[j][ii] } else { f[i][ii] * f[j][jj] + f[i][jj] * f[j][ii] };
        }
    }
    t
}

/// T C Tᵀ.
pub fn sandwich(t: &Tangent, c: &Tangent) -> Tangent {
    let mut tc = [[0.0; 6]; 6];
    for a in 0..6 {
        for b in 0..6 {
            tc[a][b] = (0..6).map(|k| t[a][k] * c[k][b]).sum();
        }
    }
    let mut out = [[0.0; 6]; 6];
    for a in 0..6 {
        for b in 0..6 {
            out[a][b] = (0..6).map(|k| tc[a][k] * t[b][k]).sum();
        }
    }
    out
}

/// det F, refusing an inverted or collapsed point.
fn jacobian(f: &Mat3) -> Result<f64> {
    let j = det3(f);
    if j > 0.0 && j.is_finite() { Ok(j) } else { Err(Error::Degenerate(format!("the material is inverted (J = det F = {j:.3e} is not positive)"))) }
}

impl MaterialModel {
    /// The model of a material's elastic behaviour in a nonlinear step: the hyperelastic option
    /// when the material has one (its isotropic constants give μ and κ), St Venant–Kirchhoff
    /// otherwise.
    pub fn from_model(elastic: &Elastic, hyperelastic: Option<&Hyperelastic>) -> Result<MaterialModel> {
        match hyperelastic {
            None => Ok(MaterialModel::StVenantKirchhoff(Box::new(elasticity(elastic)?))),
            Some(h) => {
                let (young, poisson) = crate::material::isotropic_constants(elastic, h.name())?;
                let (shear, bulk) = Hyperelastic::moduli(young, poisson);
                Ok(Self::hyperelastic(h, shear, bulk))
            }
        }
    }

    /// The hyperelastic model of an option with small-strain moduli μ and κ.
    fn hyperelastic(h: &Hyperelastic, shear: f64, bulk: f64) -> MaterialModel {
        match h {
            Hyperelastic::NeoHookean {} => MaterialModel::NeoHookean { shear, bulk },
            Hyperelastic::Gent { limit } => MaterialModel::Gent { shear, limit: *limit, bulk },
            Hyperelastic::ArrudaBoyce { locking_stretch } => {
                MaterialModel::ArrudaBoyce { c: Hyperelastic::arruda_boyce(shear, *locking_stretch), bulk }
            }
            Hyperelastic::Holzapfel { k1, k2, dispersion, active_stress, optimal_stretch, .. } => {
                let fibres =
                    Fibres { k1: *k1, k2: *k2, dispersion: *dispersion, directions: h.fibres(), active: *active_stress, optimal: *optimal_stretch };
                MaterialModel::Holzapfel { shear, fibres, bulk }
            }
            Hyperelastic::Fung { c, normal, coupling, shear: shears, .. } => {
                // A valid material has its axes.
                let tissue = Fung { c: *c, normal: *normal, coupling: *coupling, shears: *shears, axes: h.axes().unwrap_or(IDENTITY) };
                MaterialModel::Fung { shear, tissue, bulk }
            }
            Hyperelastic::Gel { swelling, chi, mixing_stress, potential } => {
                let start = h.gel_start(shear).map_or(0.0, |[start, _]| start);
                let gel = Gel { swelling: *swelling, chi: *chi, mixing_stress: *mixing_stress, start, change: potential - start };
                MaterialModel::Gel { shear, gel }
            }
            // ν/(1 − 2ν) = λ/(2μ).
            Hyperelastic::Foam { .. } => MaterialModel::Foam { terms: h.foam_terms(shear), beta: bulk / (2.0 * shear) - 1.0 / 3.0 },
            Hyperelastic::MooneyRivlin { .. } | Hyperelastic::Yeoh { .. } => {
                MaterialModel::Polynomial { name: h.name(), c: h.constants(shear), bulk }
            }
        }
    }

    /// The model of an element whose elasticity is `d` (the small-strain one) and whose material
    /// has the large-strain option `hyperelastic`: the hyperelastic models take μ = D₄₄ and
    /// κ = D₁₂ + ⅔ μ of an isotropic `d`, St Venant–Kirchhoff `d` itself.
    pub fn from_elasticity(d: &Elasticity, hyperelastic: Option<&Hyperelastic>) -> MaterialModel {
        match hyperelastic {
            None => MaterialModel::StVenantKirchhoff(Box::new(*d)),
            Some(h) => Self::hyperelastic(h, d[3][3], d[0][1] + 2.0 / 3.0 * d[3][3]),
        }
    }

    pub fn name(&self) -> &'static str {
        match self {
            MaterialModel::StVenantKirchhoff(_) => "St Venant–Kirchhoff",
            MaterialModel::NeoHookean { .. } => "neo-Hookean",
            MaterialModel::Polynomial { name, .. } => name,
            MaterialModel::Gent { .. } => "Gent",
            MaterialModel::ArrudaBoyce { .. } => "Arruda–Boyce",
            MaterialModel::Holzapfel { .. } => "Holzapfel–Gasser–Ogden",
            MaterialModel::Fung { .. } => "Fung",
            MaterialModel::Gel { .. } => "swelling gel",
            MaterialModel::Foam { .. } => "elastomeric foam",
            MaterialModel::Plastic(_) => "J2 plastic",
        }
    }

    /// History variables per integration point.
    pub fn history_len(&self) -> usize {
        match self {
            MaterialModel::Plastic(_) => elastoplastic::HISTORY,
            _ => 0,
        }
    }

    /// Whether the response depends on the path (the material keeps history), so the solver
    /// treats it with the inelastic kinematics and predictors.
    pub fn is_path_dependent(&self) -> bool {
        self.history_len() > 0
    }

    /// The equivalent plastic strain in one point's history; `None` for an elastic material.
    pub fn plastic_strain(&self, history: &[f64]) -> Option<f64> {
        match self {
            MaterialModel::Plastic(_) => Some(elastoplastic::value(history, elastoplastic::PLASTIC_STRAIN)),
            _ => None,
        }
    }

    /// The material with its muscle activated to `share` of its stress, or its solvent's potential that share of
    /// the way from the gel's as drawn; `None` for another material.
    pub fn activated(&self, share: f64) -> Option<MaterialModel> {
        match self {
            MaterialModel::Holzapfel { shear, fibres, bulk } if fibres.active != 0.0 => {
                Some(MaterialModel::Holzapfel { shear: *shear, fibres: Fibres { active: share * fibres.active, ..*fibres }, bulk: *bulk })
            }
            MaterialModel::Gel { shear, gel } => Some(MaterialModel::Gel { shear: *shear, gel: Gel { change: share * gel.change, ..*gel } }),
            _ => None,
        }
    }

    /// Whether the strain energy splits into isochoric and volumetric parts (what mixed
    /// elements need).
    pub fn is_decoupled(&self) -> bool {
        !matches!(self, MaterialModel::StVenantKirchhoff(_) | MaterialModel::Gel { .. } | MaterialModel::Foam { .. })
    }

    /// The Kirchhoff stress and spatial tangent at deformation gradient `f` and (for
    /// temperature-dependent plasticity) temperature `temperature`, from the history
    /// `committed` (written, updated, to `updated`).
    pub fn response(&self, f: &Mat3, temperature: Option<f64>, committed: &[f64], updated: &mut [f64]) -> Result<Response> {
        let r = self.response_unchecked(f, temperature, committed, updated)?;
        // The push-forward and the projections multiply after the inputs were checked: an overflow there is an error, not a NaN.
        if r.stress.iter().chain(r.tangent.iter().flatten()).all(|x| x.is_finite()) {
            Ok(r)
        } else {
            Err(Error::Degenerate("the material's stress or tangent leaves the range of numbers at this deformation: the strain is too large".into()))
        }
    }

    fn response_unchecked(&self, f: &Mat3, temperature: Option<f64>, committed: &[f64], updated: &mut [f64]) -> Result<Response> {
        updated.iter_mut().zip(committed).for_each(|(u, c)| *u = *c);
        let j = jacobian(f)?;
        match self {
            MaterialModel::StVenantKirchhoff(d) => {
                let c = mul(&transpose(f), f);
                let e = [0.5 * (c[0][0] - 1.0), 0.5 * (c[1][1] - 1.0), 0.5 * (c[2][2] - 1.0), c[0][1], c[0][2], c[1][2]];
                let s = stress(d, &e);
                let t = push_forward(f);
                Ok(Response { stress: std::array::from_fn(|a| (0..6).map(|b| t[a][b] * s[b]).sum()), tangent: sandwich(&t, d) })
            }
            MaterialModel::Gel { shear, gel } => gel_response(f, j, *shear, gel),
            MaterialModel::Foam { terms, beta } => foam_response(f, j, terms, *beta),
            MaterialModel::NeoHookean { .. }
            | MaterialModel::Polynomial { .. }
            | MaterialModel::Gent { .. }
            | MaterialModel::ArrudaBoyce { .. }
            | MaterialModel::Holzapfel { .. }
            | MaterialModel::Fung { .. }
            | MaterialModel::Plastic(_) => {
                let iso = self.isochoric(f, temperature, committed, updated)?;
                let (p, dp) = self.volumetric(j, false).ok_or_else(|| Error::Invalid("volumetric response".into()))?;
                Ok(add_pressure(&iso, j, p, j * dp))
            }
        }
    }

    /// The isochoric part of a decoupled material (τ_iso = dev τ̄ and its tangent), from the
    /// history `committed`; the history that changes is written to `updated`, which the caller
    /// starts as a copy of `committed`.
    pub fn isochoric(&self, f: &Mat3, temperature: Option<f64>, committed: &[f64], updated: &mut [f64]) -> Result<Response> {
        let mu = match self {
            MaterialModel::NeoHookean { shear, .. } => *shear,
            MaterialModel::Plastic(j2) => return elastoplastic::finite_isochoric(j2, f, temperature, committed, updated),
            MaterialModel::Polynomial { c: [c10, c01, c20, c30], .. } => {
                return invariant_isochoric(f, |i1, _| {
                    let x = i1 - 3.0;
                    Ok([c10 + 2.0 * c20 * x + 3.0 * c30 * x * x, *c01, 2.0 * c20 + 6.0 * c30 * x])
                });
            }
            MaterialModel::Gent { shear, limit, .. } => {
                return invariant_isochoric(f, |_, past| {
                    let left = 1.0 - past / limit;
                    if !(left > 0.0) {
                        return Err(Error::Degenerate(format!(
                            "the Gent material is stretched past the limit of its chains (Ī₁ − 3 = {past:.4e}, the limit is {limit:.4e})"
                        )));
                    }
                    let psi1 = 0.5 * shear / left;
                    let psi11 = psi1 / (left * limit);
                    if !psi11.is_finite() {
                        return Err(Error::Degenerate(format!(
                            "the Gent limit {limit:.4e} is too small to follow: the stiffness is beyond the range of a number"
                        )));
                    }
                    Ok([psi1, 0.0, psi11])
                });
            }
            MaterialModel::ArrudaBoyce { c, .. } => {
                return invariant_isochoric(f, |i1, _| {
                    // Horner's rule on Σ i Cᵢ Ī₁^(i−1) and its derivative.
                    let (mut psi1, mut psi11) = (0.0, 0.0);
                    for (i, ci) in c.iter().enumerate().rev() {
                        psi11 = psi11 * i1 + psi1;
                        psi1 = psi1 * i1 + (i + 1) as f64 * ci;
                    }
                    Ok([psi1, 0.0, psi11])
                });
            }
            MaterialModel::Holzapfel { shear, fibres, .. } => return fibre_isochoric(f, *shear, fibres),
            MaterialModel::Fung { shear, tissue, .. } => return fung_isochoric(f, *shear, tissue),
            MaterialModel::StVenantKirchhoff(_) | MaterialModel::Gel { .. } | MaterialModel::Foam { .. } => {
                return Err(Error::NotSupported(format!("the isochoric–volumetric split of a {} material", self.name())));
            }
        };
        let j = jacobian(f)?;
        let scale = libm::pow(j, -2.0 / 3.0);
        let b = mul(f, &transpose(f));
        let bbar = voigt(&b).map(|v| scale * v);
        let tr = bbar[0] + bbar[1] + bbar[2];
        let mut tau = bbar.map(|v| mu * v);
        for v in tau.iter_mut().take(3) {
            *v -= mu * tr / 3.0;
        }
        let i4 = identity4();
        let mut c = [[0.0; 6]; 6];
        for a in 0..6 {
            for b in 0..6 {
                let (ia, ib) = (if a < 3 { 1.0 } else { 0.0 }, if b < 3 { 1.0 } else { 0.0 });
                let projector = i4[a][b] - ia * ib / 3.0;
                c[a][b] = 2.0 / 3.0 * mu * tr * projector - 2.0 / 3.0 * (tau[a] * ib + ia * tau[b]);
            }
        }
        Ok(Response { stress: tau, tangent: c })
    }

    /// U′(J) and U″(J) of a decoupled material's volumetric energy at dilatation J (with
    /// `small`, J = 1 + tr ε of small strain, where every material's is K/2 (J − 1)²).
    pub fn volumetric(&self, j: f64, small: bool) -> Option<(f64, f64)> {
        match self {
            MaterialModel::NeoHookean { bulk, .. }
            | MaterialModel::Polynomial { bulk, .. }
            | MaterialModel::Gent { bulk, .. }
            | MaterialModel::ArrudaBoyce { bulk, .. }
            | MaterialModel::Holzapfel { bulk, .. }
            | MaterialModel::Fung { bulk, .. } => Some((bulk * (j - 1.0), *bulk)),
            MaterialModel::Plastic(j2) => elastoplastic::volumetric(j2, j, small),
            MaterialModel::StVenantKirchhoff(_) | MaterialModel::Gel { .. } | MaterialModel::Foam { .. } => None,
        }
    }

    /// Small strain: the stress and its tangent at the (mechanical) strain `strain`
    /// (engineering shears), from the history `committed` (written, updated, to `updated`);
    /// `bulk` false keeps the deviatoric part only (what a mixed element takes). St
    /// Venant–Kirchhoff is linear elasticity here; hyperelastic materials have no small-strain
    /// form.
    pub fn small_strain(&self, strain: &[f64; 6], temperature: Option<f64>, committed: &[f64], updated: &mut [f64], bulk: bool) -> Result<Response> {
        updated.iter_mut().zip(committed).for_each(|(u, c)| *u = *c);
        match self {
            MaterialModel::Plastic(j2) => elastoplastic::small(j2, strain, temperature, committed, updated, bulk),
            MaterialModel::StVenantKirchhoff(d) if bulk => Ok(Response { stress: stress(d, strain), tangent: **d }),
            _ => Err(Error::NotSupported(format!("the {} material at small strain{}", self.name(), if bulk { "" } else { " in mixed elements" }))),
        }
    }
}

/// The isochoric response of an energy W̄(Ī₁) + C₀₁ (Ī₂ − 3), whose derivatives
/// (Ψ₁, Ψ₂, Ψ₁₁) = (∂W̄/∂Ī₁, C₀₁, ∂²W̄/∂Ī₁²) at Ī₁ `psi` gives
/// (Holzapfel 2000, §6.5–6.6, in Kirchhoff form): the fictitious stress
/// τ̄ = 2 (Ψ₁ + Ī₁ Ψ₂) b̄ − 2 Ψ₂ b̄², τ_iso = dev τ̄, and with the fictitious elasticity
/// c̄ = 4 (Ψ₁₁ + Ψ₂) b̄ ⊗ b̄ − 4 Ψ₂ b̄ ⊙ b̄ (eq. 6.193 pushed forward, Ψ₁₂ = Ψ₂₂ = 0 here),
/// c_iso = ℙ : c̄ : ℙ + ⅔ tr τ̄ ℙ − ⅔ (τ_iso ⊗ I + I ⊗ τ_iso) (eq. 6.168). With Ψ₁ = μ/2 alone it
/// is the neo-Hookean response. The part of Ψ₁₁ is projected by hand, ℙ : b̄ = dev b̄: it is large
/// near the limit of a chain, and would leave its rounding where dev b̄ is nought. `psi` also takes
/// Ī₁ − 3 ([`past_three`]).
fn invariant_isochoric(f: &Mat3, psi: impl Fn(f64, f64) -> Result<[f64; 3]>) -> Result<Response> {
    let j = jacobian(f)?;
    let scale = libm::pow(j, -2.0 / 3.0);
    let b = mul(f, &transpose(f)).map(|row| row.map(|v| scale * v));
    let b2 = mul(&b, &b);
    let i1 = b[0][0] + b[1][1] + b[2][2];
    let [psi1, psi2, psi11] = psi(i1, past_three(f, i1))?;
    let (bv, b2v) = (voigt(&b), voigt(&b2));
    let fict: [f64; 6] = std::array::from_fn(|a| 2.0 * (psi1 + i1 * psi2) * bv[a] - 2.0 * psi2 * b2v[a]);
    let mut cbar = [[0.0; 6]; 6];
    for (a, &(i, jj)) in PAIRS.iter().enumerate() {
        for (bb, &(k, l)) in PAIRS.iter().enumerate() {
            cbar[a][bb] = 4.0 * psi2 * bv[a] * bv[bb] - 2.0 * psi2 * (b[i][k] * b[jj][l] + b[i][l] * b[jj][k]);
        }
    }
    let mut out = decoupled(&fict, &cbar);
    let [x, y, z] = past_mean([bv[0], bv[1], bv[2]]);
    let dev = [x, y, z, bv[3], bv[4], bv[5]];
    for (row, da) in out.tangent.iter_mut().zip(dev) {
        for (v, db) in row.iter_mut().zip(dev) {
            // The strain first: it is nought where Ψ₁₁ alone may be near the largest number.
            *v += psi11 * (da * db) * 4.0;
        }
    }
    finite(out, "the material")
}

/// The isochoric response of the Holzapfel–Gasser–Ogden energy (the module docs): the matrix's
/// τ̄ = μ b̄ and, per stretched fibre family, 2 g′ n̄ with the elasticity 4 g″ n̄ ⊗ n̄, where
/// g′ = k₁ E exp(k₂E²) and g″ = k₁ (1 + 2k₂E²) exp(k₂E²).
fn fibre_isochoric(f: &Mat3, shear: f64, fibres: &Fibres) -> Result<Response> {
    let j = jacobian(f)?;
    let scale = libm::pow(j, -2.0 / 3.0);
    let b = voigt(&mul(f, &transpose(f))).map(|v| scale * v);
    let mut fict = b.map(|v| shear * v);
    let mut cbar = [[0.0; 6]; 6];
    let along = 1.0 - 3.0 * fibres.dispersion;
    for a in fibres.directions.iter().flatten() {
        let v: [f64; 3] = std::array::from_fn(|i| f[i][0] * a[0] + f[i][1] * a[1] + f[i][2] * a[2]);
        if fibres.active != 0.0 {
            let m: [f64; 6] = std::array::from_fn(|k| {
                let (r, c) = PAIRS[k];
                scale * v[r] * v[c]
            });
            let square = m[0] + m[1] + m[2];
            let stretch = square.sqrt();
            let x = stretch / fibres.optimal;
            let [force, slope] = muscle_force(x);
            // Out of its reach a muscle does not pull, however far out (x may be infinite).
            if force != 0.0 || slope != 0.0 {
                let pull = fibres.active * force * x;
                let rise = fibres.active * (slope * x + force) / fibres.optimal;
                let (first, second) = (pull / square, (rise * stretch - 2.0 * pull) / (square * square));
                for k in 0..6 {
                    fict[k] += first * m[k];
                    for l in 0..6 {
                        cbar[k][l] += second * m[k] * m[l];
                    }
                }
            }
        }
        let n: [f64; 6] = std::array::from_fn(|k| {
            let (r, c) = PAIRS[k];
            fibres.dispersion * b[k] + along * scale * v[r] * v[c]
        });
        let e = n[0] + n[1] + n[2] - 1.0;
        if !(e > 0.0) {
            continue;
        }
        let q = fibres.k2 * e * e;
        let stiffness = fibres.k1 * libm::exp(q);
        let (first, second) = (stiffness * e, stiffness * (1.0 + 2.0 * q));
        if !second.is_finite() {
            return Err(Error::Degenerate(format!("the fibres are stretched past any stress a number holds (fibre strain {e:.4e})")));
        }
        for k in 0..6 {
            fict[k] += 2.0 * first * n[k];
            for l in 0..6 {
                cbar[k][l] += 4.0 * second * n[k] * n[l];
            }
        }
    }
    finite(decoupled(&fict, &cbar), "the fibres")
}

/// The isochoric response of a Fung material (the module docs): the matrix's τ̄ = μ b̄ and the
/// exponential's stress and elasticity, found in the tissue's axes.
fn fung_isochoric(f: &Mat3, shear: f64, tissue: &Fung) -> Result<Response> {
    let scale = libm::pow(jacobian(f)?, -1.0 / 3.0);
    // F̄ from the tissue's axes to the global ones.
    let g: Mat3 = std::array::from_fn(|i| {
        std::array::from_fn(|k| scale * (f[i][0] * tissue.axes[k][0] + f[i][1] * tissue.axes[k][1] + f[i][2] * tissue.axes[k][2]))
    });
    let right = mul(&transpose(&g), &g);
    let strain = [0.5 * (right[0][0] - 1.0), 0.5 * (right[1][1] - 1.0), 0.5 * (right[2][2] - 1.0), right[0][1], right[0][2], right[1][2]];
    // B on engineering shears: s (E₁₂² + E₂₁²) = s γ₁₂²/2.
    let ([b11, b22, b33], [b12, b13, b23], [s12, s13, s23]) = (tissue.normal, tissue.coupling, tissue.shears);
    let exponents: Tangent = [
        [b11, b12, b13, 0.0, 0.0, 0.0],
        [b12, b22, b23, 0.0, 0.0, 0.0],
        [b13, b23, b33, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.5 * s12, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.5 * s13, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 0.5 * s23],
    ];
    let a = stress(&exponents, &strain);
    let q: f64 = a.iter().zip(&strain).map(|(a, e)| a * e).sum();
    let growth = tissue.c * libm::exp(q);
    let elasticity: Tangent = std::array::from_fn(|i| std::array::from_fn(|k| growth * (exponents[i][k] + 2.0 * a[i] * a[k])));
    if !elasticity.iter().flatten().all(|v| v.is_finite()) {
        return Err(Error::Degenerate(format!("the Fung tissue is strained past any stress a number holds (Q = {q:.4e})")));
    }
    let push = push_forward(&g);
    let matrix = voigt(&mul(&g, &transpose(&g)));
    let fict: [f64; 6] = std::array::from_fn(|i| shear * matrix[i] + growth * (0..6).map(|k| push[i][k] * a[k]).sum::<f64>());
    finite(decoupled(&fict, &sandwich(&push, &elasticity)), "the Fung tissue")
}

/// The response of a gel (the module docs) at dilatation `j` from the shape as drawn.
fn gel_response(f: &Mat3, j: f64, shear: f64, gel: &Gel) -> Result<Response> {
    let swelling = gel.swelling * j;
    if !(swelling > 1.0) {
        return Err(Error::Degenerate(format!("the gel is squeezed below its dry volume ({swelling:.4e} of it)")));
    }
    let [g, slope] = mixing_potential(swelling, gel.chi);
    let osmotic = gel.mixing_stress * (g - gel.start - gel.change);
    let h = j * osmotic - shear * libm::pow(gel.swelling, -2.0 / 3.0);
    let network = Response { stress: voigt(&mul(f, &transpose(f))).map(|v| shear * v), tangent: [[0.0; 6]; 6] };
    Ok(add_volumetric(&network, j, h, j * (osmotic + j * gel.mixing_stress * gel.swelling * slope)))
}

/// `r` with the stress h(J) I and its tangent J h′ I ⊗ I − 2h 𝕀, `j_dh` being J h′.
fn add_volumetric(r: &Response, j: f64, h: f64, j_dh: f64) -> Response {
    // A pressure h/J, with J dp/dJ = h′ − h/J.
    add_pressure(r, j, h / j, (j_dh - h) / j)
}

/// (x^p − y^p)/(x − y) for x, y > 0, to rounding also where they are close.
fn power_divided_difference(x: f64, y: f64, p: f64) -> f64 {
    let d = (x - y) / y;
    let slope = if d == 0.0 { p } else { libm::expm1(p * libm::log1p(d)) / d };
    libm::pow(y, p - 1.0) * slope
}

/// The response of a foam (the module docs) at dilatation `j`.
fn foam_response(f: &Mat3, j: f64, terms: &[FoamTerm], beta: f64) -> Result<Response> {
    let (squares, axes) = fieldcraft_model::linalg::symmetric_eigen(&mul(f, &transpose(f)))
        .filter(|(l, _)| l.iter().all(|x| *x > 0.0))
        .ok_or_else(|| Error::Degenerate("the principal stretches of the foam cannot be found".into()))?;
    let mut stress = [0.0; 6];
    let mut tangent = [[0.0; 6]; 6];
    let (mut h, mut j_dh) = (0.0, 0.0);
    for t in terms {
        let (scale, p) = (2.0 * t.shear / t.exponent, 0.5 * t.exponent);
        let phi = squares.map(|x| scale * libm::pow(x, p));
        for a in 0..3 {
            stress[a] += phi[a];
            tangent[a][a] += (t.exponent - 2.0) * phi[a];
        }
        for (k, &(a, b)) in PAIRS.iter().enumerate().skip(3) {
            let (x, y) = (squares[a], squares[b]);
            tangent[k][k] += scale * y * power_divided_difference(x, y, p) - phi[b];
        }
        let volume = scale * libm::pow(j, -t.exponent * beta);
        h -= volume;
        j_dh += t.exponent * beta * volume;
    }
    if !(tangent.iter().flatten().chain(&stress).all(|v| v.is_finite()) && h.is_finite() && j_dh.is_finite()) {
        return Err(Error::Degenerate(format!("the foam is strained past any stress a number holds (J = {j:.4e})")));
    }
    // From the principal frame to the global one.
    let turn = push_forward(&axes);
    let part = Response { stress: std::array::from_fn(|i| (0..6).map(|k| turn[i][k] * stress[k]).sum()), tangent: sandwich(&turn, &tangent) };
    Ok(add_volumetric(&part, j, h, j_dh))
}

/// The isochoric stress and tangent of the fictitious stress τ̄ and elasticity c̄:
/// τ_iso = dev τ̄ and c_iso = ℙ : c̄ : ℙ + ⅔ tr τ̄ ℙ − ⅔ (τ_iso ⊗ I + I ⊗ τ_iso) (Holzapfel 2000, eq.
/// 6.168, in Kirchhoff form).
fn decoupled(fict: &[f64; 6], cbar: &Tangent) -> Response {
    let tr = fict[0] + fict[1] + fict[2];
    let mut tau = *fict;
    for v in tau.iter_mut().take(3) {
        *v -= tr / 3.0;
    }
    // ℙ : c̄ : ℙ = c̄ − ⅓ I ⊗ (I : c̄) − ⅓ (c̄ : I) ⊗ I + ⅑ (I : c̄ : I) I ⊗ I.
    let row: [f64; 6] = std::array::from_fn(|a| (0..3).map(|bb| cbar[a][bb]).sum());
    let col: [f64; 6] = std::array::from_fn(|bb| (0..3).map(|a| cbar[a][bb]).sum());
    let all: f64 = (0..3).map(|a| row[a]).sum();
    let i4 = identity4();
    let mut out = [[0.0; 6]; 6];
    for a in 0..6 {
        for bb in 0..6 {
            let (ia, ib) = (if a < 3 { 1.0 } else { 0.0 }, if bb < 3 { 1.0 } else { 0.0 });
            let projected = cbar[a][bb] - ia * col[bb] / 3.0 - row[a] * ib / 3.0 + ia * ib * all / 9.0;
            let projector = i4[a][bb] - ia * ib / 3.0;
            out[a][bb] = projected + 2.0 / 3.0 * tr * projector - 2.0 / 3.0 * (tau[a] * ib + ia * tau[bb]);
        }
    }
    Response { stress: tau, tangent: out }
}

/// Ī₁ − 3, where `i1` = Ī₁ = J^(−2/3) tr(F Fᵀ). Near the undeformed shape the difference would be lost in the 3: with
/// H = F − I it is 3 (J^(−2/3) − 1) + J^(−2/3) (2 tr H + H : H), J − 1 being the sum of H's principal minors. A change of
/// volume alone does not change it, so H is taken without one: F = (1 + tr H/3) (I + D) with a D of no trace. A turned
/// shape far from I takes it from F Fᵀ ([`past_three_turned`]).
fn past_three(f: &Mat3, i1: f64) -> f64 {
    let h: Mat3 = std::array::from_fn(|i| std::array::from_fn(|k| f[i][k] - IDENTITY[i][k]));
    if h.iter().flatten().any(|v| v.abs() > 0.1) {
        return past_three_turned(f, i1);
    }
    let grown = 1.0 + (h[0][0] + h[1][1] + h[2][2]) / 3.0;
    let diagonal = past_mean([h[0][0], h[1][1], h[2][2]]);
    let d: Mat3 = std::array::from_fn(|i| std::array::from_fn(|k| if i == k { diagonal[i] } else { h[i][k] } / grown));
    let pairs = [(0, 1), (1, 2), (0, 2)].map(|(i, k)| d[i][i] * d[k][k] - d[i][k] * d[k][i]);
    let less = libm::expm1(-2.0 / 3.0 * libm::log1p(pairs.iter().sum::<f64>() + det3(&d)));
    let square: f64 = d.iter().flatten().map(|v| v * v).sum();
    3.0 * less + (1.0 + less) * square
}

/// Each of three numbers less their mean, by differences: exactly 0 where they are equal, as for a change of volume
/// alone.
fn past_mean(v: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| ((v[i] - v[(i + 1) % 3]) + (v[i] - v[(i + 2) % 3])) / 3.0)
}

/// [`past_three`] whatever F turns: F Fᵀ = g (I + D) with a D of no trace has Ī₁ = 3 det(I + D)^(−1/3), and the
/// determinant is 1 less D : D/2 and det D more. D is small where the shape has hardly changed, and its rounding
/// counts by its square.
fn past_three_turned(f: &Mat3, i1: f64) -> f64 {
    let b = mul(f, &transpose(f));
    let g = (b[0][0] + b[1][1] + b[2][2]) / 3.0;
    let diagonal = past_mean([b[0][0], b[1][1], b[2][2]]);
    let d: Mat3 = std::array::from_fn(|i| std::array::from_fn(|k| if i == k { diagonal[i] } else { b[i][k] } / g));
    if !d.iter().flatten().all(|v| v.abs() <= 0.1) {
        return i1 - 3.0;
    }
    let square: f64 = d.iter().flatten().map(|v| v * v).sum();
    3.0 * libm::expm1(-libm::log1p(det3(&d) - 0.5 * square) / 3.0)
}

/// `r`, if its stress and tangent are finite: what they are made of can overflow in the projection.
fn finite(r: Response, what: &str) -> Result<Response> {
    if r.stress.iter().chain(r.tangent.iter().flatten()).all(|v| v.is_finite()) {
        Ok(r)
    } else {
        Err(Error::Degenerate(format!("{what} is strained past any stress a number holds")))
    }
}

/// An isochoric response with a pressure p acting on dilatation J: τ + J p I, and the tangent
/// c + J (p̃ I ⊗ I − 2p 𝕀) with p̃ = p + `j_dp` (J dp/dJ, zero when p is held).
pub fn add_pressure(iso: &Response, j: f64, p: f64, j_dp: f64) -> Response {
    let mut out = *iso;
    let i4 = identity4();
    for a in 0..3 {
        out.stress[a] += j * p;
    }
    for a in 0..6 {
        for b in 0..6 {
            let ii = if a < 3 && b < 3 { 1.0 } else { 0.0 };
            out.tangent[a][b] += j * ((p + j_dp) * ii - 2.0 * p * i4[a][b]);
        }
    }
    out
}

/// The logarithmic (Hencky) strain ln V = ½ ln b of a deformation gradient, as a strain 6-vector
/// with engineering shears; `None` when F is not finite or inverted, or when the eigenproblem of
/// b = F Fᵀ does not converge ([`fieldcraft_model::linalg::symmetric_eigen`]).
pub fn logarithmic_strain(f: &Mat3) -> Option<[f64; 6]> {
    let (l, v) = fieldcraft_model::linalg::symmetric_eigen(&mul(f, &transpose(f)))?;
    if !l.iter().all(|x| *x > 0.0) {
        return None;
    }
    let ln = l.map(|x| 0.5 * libm::log(x));
    let e = |i: usize, j: usize| (0..3).map(|k| ln[k] * v[i][k] * v[j][k]).sum::<f64>();
    Some([e(0, 0), e(1, 1), e(2, 2), 2.0 * e(0, 1), 2.0 * e(0, 2), 2.0 * e(1, 2)])
}

/// The deformation gradient F = I + Σ u_a ⊗ ∇₀N_a of nodal displacements and reference
/// gradients.
pub fn deformation_gradient(u: &[[f64; 3]], gradients: &[[f64; 3]]) -> Mat3 {
    let mut f = IDENTITY;
    for (ua, g) in u.iter().zip(gradients) {
        for i in 0..3 {
            for jj in 0..3 {
                f[i][jj] += ua[i] * g[jj];
            }
        }
    }
    f
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dense::inverse3;
    use crate::material::isotropic;

    fn deformation() -> Mat3 {
        [[1.2, 0.15, -0.05], [-0.1, 0.9, 0.2], [0.07, -0.12, 1.05]]
    }

    /// S = F⁻¹ τ F⁻ᵀ.
    fn pull_back_stress(f: &Mat3, tau: &[f64; 6]) -> [f64; 6] {
        crate::rotation::rotate(&inverse3(f).unwrap().0, tau)
    }

    /// The tangent's consistency: dS = C : dE with C the pull-back of c, checked by central
    /// differences of S along several directions dF (dE = sym(Fᵀ dF), engineering shears).
    fn check_tangent(m: &MaterialModel, f: &Mat3) {
        let r = m.response(f, None, &[], &mut []).unwrap();
        let (inv, _) = inverse3(f).unwrap();
        let back = sandwich(&push_forward(&inv), &r.tangent);
        let scale = back.iter().flatten().fold(0.0f64, |a, v| a.max(v.abs()));
        let h = 1e-6;
        for k in 0..9 {
            let mut df = [[0.0; 3]; 3];
            df[k / 3][k % 3] = 1.0;
            df[(k + 1) % 3][(k + 2) % 3] += 0.3;
            let at = |s: f64| {
                let fp: Mat3 = std::array::from_fn(|i| std::array::from_fn(|j| f[i][j] + s * df[i][j]));
                pull_back_stress(&fp, &m.response(&fp, None, &[], &mut []).unwrap().stress)
            };
            let (sp, sm) = (at(h), at(-h));
            let ftdf = mul(&transpose(f), &df);
            let de = [ftdf[0][0], ftdf[1][1], ftdf[2][2], ftdf[0][1] + ftdf[1][0], ftdf[0][2] + ftdf[2][0], ftdf[1][2] + ftdf[2][1]];
            for a in 0..6 {
                let numeric = (sp[a] - sm[a]) / (2.0 * h);
                let analytic: f64 = (0..6).map(|b| back[a][b] * de[b]).sum();
                assert!((numeric - analytic).abs() < 1e-6 * scale, "{} {k} {a}: {numeric} vs {analytic}", m.name());
            }
        }
    }

    /// Unstretched, a chain's limit does not matter however small it is; one whose stiffness is beyond a
    /// number is refused.
    #[test]
    fn a_tiny_gent_limit_leaves_the_unstretched_tangent() {
        let at_rest = |m: MaterialModel| m.isochoric(&IDENTITY, None, &[], &mut []);
        let plain = at_rest(MaterialModel::NeoHookean { shear: 300.0, bulk: 5000.0 }).unwrap();
        let gent = at_rest(MaterialModel::Gent { shear: 300.0, limit: 1e-200, bulk: 5000.0 }).unwrap();
        for (a, b) in gent.tangent.as_flattened().iter().zip(plain.tangent.as_flattened()) {
            assert!((a - b).abs() < 1e-9, "{a} against {b}");
        }
        assert!(matches!(at_rest(MaterialModel::Gent { shear: 300.0, limit: 1e-320, bulk: 5000.0 }), Err(Error::Degenerate(_))));
    }

    /// Simple shear γ has Ī₁ − 3 = γ², however small; a little stretch agrees with the plain difference.
    #[test]
    fn a_shear_past_a_tiny_gent_limit_is_refused() {
        let sheared = |gamma: f64| [[1.0, gamma, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let gent = MaterialModel::Gent { shear: 300.0, limit: 1e-20, bulk: 5000.0 };
        assert!(matches!(gent.isochoric(&sheared(1e-9), None, &[], &mut []), Err(Error::Degenerate(_))));
        assert!(gent.isochoric(&sheared(0.0), None, &[], &mut []).is_ok());
        assert!(gent.isochoric(&sheared(1e-11), None, &[], &mut []).is_ok());
        let grown = [[1.0001, 0.0, 0.0], [0.0, 1.0001, 0.0], [0.0, 0.0, 1.0001]];
        assert!(gent.isochoric(&grown, None, &[], &mut []).is_ok(), "a change of volume alone");
        for f in [[[1.05, 0.02, 0.0], [-0.01, 0.97, 0.03], [0.04, 0.0, 1.01]], [[0.95, 0.0, 0.0], [0.0, 0.95, 0.0], [0.0, 0.0, 0.95]]] {
            let b = mul(&f, &transpose(&f));
            let i1 = libm::pow(det3(&f), -2.0 / 3.0) * (b[0][0] + b[1][1] + b[2][2]);
            assert!((past_three(&f, i1) - (i1 - 3.0)).abs() < 1e-14, "{f:?}");
            assert!((past_three_turned(&f, i1) - (i1 - 3.0)).abs() < 1e-14, "{f:?}");
        }
        let (grown, tiny) = ([[1.2, 0.0, 0.0], [0.0, 1.2, 0.0], [0.0, 0.0, 1.2]], MaterialModel::Gent { shear: 300.0, limit: 1e-40, bulk: 5000.0 });
        assert_eq!(past_three(&grown, 3.0), 0.0);
        let (r, shear) = (tiny.isochoric(&grown, None, &[], &mut []).unwrap(), 300.0);
        assert!((r.tangent[3][3] / shear - 1.0).abs() < 1e-12, "{r:?}");
        // Turned by a right angle the shear is the same one.
        let turned = |gamma: f64| [[0.0, -1.0, 0.0], [1.0, gamma, 0.0], [0.0, 0.0, 1.0]];
        assert!(matches!(gent.isochoric(&turned(1e-9), None, &[], &mut []), Err(Error::Degenerate(_))));
        assert!((past_three(&turned(1e-9), 3.0) / 1e-18 - 1.0).abs() < 1e-6);
        assert!(gent.isochoric(&turned(0.0), None, &[], &mut []).is_ok() && gent.isochoric(&turned(1e-11), None, &[], &mut []).is_ok());
    }

    /// Four times its second derivative overflows, but the strain it multiplies is nought.
    #[test]
    fn a_stiff_gent_chain_has_its_unstretched_tangent() {
        let stiff = MaterialModel::Gent { shear: 5e307, limit: 0.5, bulk: 5000.0 };
        let r = stiff.isochoric(&IDENTITY, None, &[], &mut []).unwrap();
        assert!(r.stress.iter().all(|s| s.abs() < 1e290) && (r.tangent[3][3] / 5e307 - 1.0).abs() < 1e-12, "{r:?}");
    }

    /// Ī₁ = 10⁸⁰ overflows Arruda–Boyce's fifth power of it: an error, not a stress that is no number.
    #[test]
    fn a_chain_past_any_number_is_an_error() {
        let chains = MaterialModel::ArrudaBoyce { c: [150.0, 7.5, 0.6, 0.06, 0.006], bulk: 5000.0 };
        let stretched = |x: f64, y: f64| [[x, 0.0, 0.0], [0.0, y, 0.0], [0.0, 0.0, y]];
        assert!(matches!(chains.isochoric(&stretched(1e40, 1e-20), None, &[], &mut []), Err(Error::Degenerate(_))));
        assert!(chains.isochoric(&stretched(1.21, 1.0 / 1.1), None, &[], &mut []).is_ok());
    }

    #[test]
    fn tangents_are_consistent_with_the_stress() {
        let d = isotropic(1000.0, 0.3).unwrap();
        for m in [MaterialModel::StVenantKirchhoff(Box::new(d)), MaterialModel::NeoHookean { shear: 300.0, bulk: 5000.0 }] {
            check_tangent(&m, &deformation());
            check_tangent(&m, &IDENTITY);
            // Symmetric (hyperelastic): major symmetry of c.
            let c = m.response(&deformation(), None, &[], &mut []).unwrap().tangent;
            for a in 0..6 {
                for b in 0..6 {
                    assert!((c[a][b] - c[b][a]).abs() < 1e-9 * 5000.0, "{a} {b}");
                }
            }
        }
        // Mooney–Rivlin and Yeoh: consistent and symmetric; with C₁₀ alone the neo-Hookean model.
        for m in [
            MaterialModel::Polynomial { name: "Mooney–Rivlin", c: [120.0, 30.0, 0.0, 0.0], bulk: 5000.0 },
            MaterialModel::Polynomial { name: "Yeoh", c: [150.0, 0.0, -12.0, 1.5], bulk: 5000.0 },
            // Ī₁ − 3 is 0.08 here: near the Gent limit, where the tangent grows fastest.
            MaterialModel::Gent { shear: 300.0, limit: 0.2, bulk: 5000.0 },
            MaterialModel::Gent { shear: 300.0, limit: 40.0, bulk: 5000.0 },
            MaterialModel::ArrudaBoyce { c: Hyperelastic::arruda_boyce(300.0, 1.2), bulk: 5000.0 },
        ] {
            check_tangent(&m, &deformation());
            check_tangent(&m, &IDENTITY);
            let c = m.response(&deformation(), None, &[], &mut []).unwrap().tangent;
            assert!((0..36).all(|k| (c[k / 6][k % 6] - c[k % 6][k / 6]).abs() < 1e-9 * 5000.0), "{} symmetric", m.name());
        }
        let neo = MaterialModel::NeoHookean { shear: 300.0, bulk: 5000.0 };
        let poly = MaterialModel::Polynomial { name: "neo", c: [150.0, 0.0, 0.0, 0.0], bulk: 5000.0 };
        let (a, b) = (neo.response(&deformation(), None, &[], &mut []).unwrap(), poly.response(&deformation(), None, &[], &mut []).unwrap());
        assert!(a.stress.iter().zip(&b.stress).all(|(x, y)| (x - y).abs() < 1e-11 * 300.0));
        assert!(a.tangent.iter().flatten().zip(b.tangent.iter().flatten()).all(|(x, y)| (x - y).abs() < 1e-10 * 5000.0));
        let ortho = crate::material::orthotropic([1000.0, 300.0, 500.0], [0.3, 0.2, 0.25], [100.0, 120.0, 90.0]).unwrap();
        check_tangent(&MaterialModel::StVenantKirchhoff(Box::new(ortho)), &deformation());
    }

    fn tissue(k2: f64, dispersion: f64, directions: [Option<[f64; 3]>; 2]) -> MaterialModel {
        MaterialModel::Holzapfel { shear: 300.0, fibres: Fibres { k1: 800.0, k2, dispersion, directions, active: 0.0, optimal: 1.0 }, bulk: 5000.0 }
    }

    /// Two families whose stiffnesses are numbers and their sum in the projection is not: an error, not a tangent that is no number.
    #[test]
    fn fibres_past_any_number_are_an_error() {
        let stretched = [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 0.25]];
        let sheet = |k1: f64| {
            let fibres =
                Fibres { k1, k2: 0.0, dispersion: 0.0, directions: [Some([1.0, 0.0, 0.0]), Some([0.0, 1.0, 0.0])], active: 0.0, optimal: 1.0 };
            MaterialModel::Holzapfel { shear: 1.0, fibres, bulk: 1.0 }.isochoric(&stretched, None, &[], &mut [])
        };
        assert!(sheet(1e300).is_ok());
        assert!(matches!(sheet(2e306), Err(Error::Degenerate(_))));
    }

    /// Fibres in tension: the tangent is consistent and symmetric, for one family and two, with
    /// and without dispersion. Shortened fibres leave the neo-Hookean matrix.
    #[test]
    fn fibres_stiffen_in_tension_only() {
        let oblique = [0.5f64.sqrt(), 0.5f64.sqrt(), 0.0];
        for (k2, dispersion, second) in [(0.8, 0.0, None), (0.0, 0.0, Some(oblique)), (3.0, 0.2, Some(oblique)), (2.0, 1.0 / 3.0, None)] {
            let m = tissue(k2, dispersion, [Some([1.0, 0.0, 0.0]), second]);
            check_tangent(&m, &deformation());
            let c = m.response(&deformation(), None, &[], &mut []).unwrap().tangent;
            assert!((0..36).all(|k| (c[k / 6][k % 6] - c[k % 6][k / 6]).abs() < 1e-9 * 5000.0), "symmetric");
        }
        let neo = MaterialModel::NeoHookean { shear: 300.0, bulk: 5000.0 }.response(&deformation(), None, &[], &mut []).unwrap();
        let short = tissue(0.8, 0.0, [Some([0.0, 1.0, 0.0]), None]).response(&deformation(), None, &[], &mut []).unwrap();
        assert!(neo.stress.iter().zip(&short.stress).all(|(a, b)| (a - b).abs() < 1e-10 * 300.0), "{neo:?} {short:?}");
    }

    /// Muscle pulls along its fibres by the force–length curve, at a constant volume by all of T = σ f x between the
    /// axial and the lateral stress, and its tangent is consistent on every piece of the curve.
    #[test]
    fn muscle_pulls_along_its_fibres() {
        let l = 1.2f64;
        let f = [[l, 0.0, 0.0], [0.0, 1.0 / l.sqrt(), 0.0], [0.0, 0.0, 1.0 / l.sqrt()]];
        let of = |optimal: f64| {
            let MaterialModel::Holzapfel { shear, fibres, bulk } = tissue(0.8, 0.1, [Some([1.0, 0.0, 0.0]), None]) else { panic!("tissue") };
            MaterialModel::Holzapfel { shear, fibres: Fibres { active: 900.0, optimal, ..fibres }, bulk }
        };
        let apart = |m: &MaterialModel| {
            let s = m.response(&f, None, &[], &mut []).unwrap().stress;
            s[0] - s[1]
        };
        let rest = apart(&of(1.0).activated(0.0).unwrap());
        assert!(tissue(0.8, 0.1, [Some([1.0, 0.0, 0.0]), None]).activated(1.0).is_none());
        for (optimal, force) in [(1.0, 1.0 - 4.0 * 0.04), (1.2 / 0.5, 9.0 * 0.01), (1.2 / 1.5, 9.0 * 0.01), (4.0, 0.0)] {
            let x = l / optimal;
            for share in [1.0, 0.3] {
                let got = apart(&of(optimal).activated(share).unwrap()) - rest;
                assert!((got - share * 900.0 * force * x).abs() < 1e-9 * 900.0, "{optimal} {share}: {got}");
            }
            check_tangent(&of(optimal), &f);
            check_tangent(&of(optimal), &deformation());
        }
        // So far out of reach that the stretch over the optimal one is infinite.
        assert!((apart(&of(1e-309)) - rest).abs() < 1e-9 * 900.0);
    }

    /// A stretch λ along the fibres at constant volume: σ_axial − σ_lateral =
    /// μ (λ² − 1/λ) + 2 g′(E) (κ_d (λ² − 1/λ) + (1 − 3κ_d) λ²), from W(λ) by hand.
    #[test]
    fn a_stretch_along_the_fibres_has_its_stress() {
        let l = 1.3f64;
        let f = [[l, 0.0, 0.0], [0.0, 1.0 / l.sqrt(), 0.0], [0.0, 0.0, 1.0 / l.sqrt()]];
        for (k2, kd) in [(0.8, 0.0), (5.0, 0.1), (0.0, 0.2)] {
            let r = tissue(k2, kd, [Some([1.0, 0.0, 0.0]), None]).response(&f, None, &[], &mut []).unwrap();
            let e = kd * (l * l + 2.0 / l - 3.0) + (1.0 - 3.0 * kd) * (l * l - 1.0);
            let g = 800.0 * e * (k2 * e * e).exp();
            let want = 300.0 * (l * l - 1.0 / l) + 2.0 * g * (kd * (l * l - 1.0 / l) + (1.0 - 3.0 * kd) * l * l);
            assert!(((r.stress[0] - r.stress[1]) / want - 1.0).abs() < 1e-12, "{k2} {kd}: {:?}", r.stress);
        }
        let e = tissue(1e6, 0.0, [Some([1.0, 0.0, 0.0]), None]).response(&f, None, &[], &mut []).unwrap_err();
        assert!(matches!(&e, Error::Degenerate(m) if m.contains("fibres")), "{e}");
    }

    /// A Fung tissue's stress is its energy's slope, τ : (dF F⁻¹) = dW, along every dF, with axes that are not
    /// the global ones; its tangent is consistent and symmetric.
    #[test]
    fn a_fung_tissue_has_the_stress_of_its_energy() {
        let option = Hyperelastic::Fung {
            c: 260.0,
            normal: [4.0, 2.0, 1.0],
            coupling: [0.8, 0.3, -0.4],
            shear: [3.0, 1.5, 2.2],
            axis_1: [1.0, 2.0, -0.5],
            axis_2: [0.0, 1.0, 1.0],
        };
        option.validate(300.0).unwrap();
        let axes = option.axes().unwrap();
        let m = MaterialModel::hyperelastic(&option, 300.0, 5000.0);
        let energy = |f: &Mat3| {
            let j = det3(f);
            let c = mul(&transpose(f), f).map(|row| row.map(|v| j.powf(-2.0 / 3.0) * v));
            let e = |a: usize, b: usize| {
                let along: f64 = (0..3).map(|i| (0..3).map(|k| axes[a][i] * c[i][k] * axes[b][k]).sum::<f64>()).sum();
                0.5 * (along - if a == b { 1.0 } else { 0.0 })
            };
            let q = 4.0 * e(0, 0).powi(2)
                + 2.0 * e(1, 1).powi(2)
                + e(2, 2).powi(2)
                + 2.0 * (0.8 * e(0, 0) * e(1, 1) + 0.3 * e(0, 0) * e(2, 2) - 0.4 * e(1, 1) * e(2, 2))
                + 2.0 * (3.0 * e(0, 1).powi(2) + 1.5 * e(0, 2).powi(2) + 2.2 * e(1, 2).powi(2));
            150.0 * (c[0][0] + c[1][1] + c[2][2] - 3.0) + 130.0 * (q.exp() - 1.0) + 2500.0 * (j - 1.0) * (j - 1.0)
        };
        let f = deformation();
        let r = m.response(&f, None, &[], &mut []).unwrap();
        let (inverse, _) = inverse3(&f).unwrap();
        for k in 0..9 {
            let h = 1e-5;
            let at = |s: f64| {
                let mut moved = f;
                moved[k / 3][k % 3] += s;
                energy(&moved)
            };
            let slope = (at(h) - at(-h)) / (2.0 * h);
            // (dF F⁻¹)_ij = δ_ia F⁻¹_bj for a unit change of F_ab.
            let work: f64 =
                (0..3).map(|j| r.stress[PAIRS.iter().position(|p| *p == ((k / 3).min(j), (k / 3).max(j))).unwrap()] * inverse[k % 3][j]).sum();
            assert!((slope - work).abs() < 1e-6 * 300.0, "{k}: {slope} vs {work}");
        }
        for f in [deformation(), IDENTITY] {
            check_tangent(&m, &f);
            let c = m.response(&f, None, &[], &mut []).unwrap().tangent;
            assert!((0..36).all(|k| (c[k / 6][k % 6] - c[k % 6][k / 6]).abs() < 1e-9 * 5000.0), "symmetric");
        }
        let MaterialModel::Fung { tissue, .. } = m else { panic!("Fung") };
        let stiff = MaterialModel::Fung { shear: 300.0, tissue: Fung { normal: [1e6; 3], coupling: [0.0; 3], ..tissue }, bulk: 5000.0 };
        let e = stiff.response(&f, None, &[], &mut []).unwrap_err();
        assert!(matches!(&e, Error::Degenerate(m) if m.contains("Fung")), "{e}");
    }

    /// A gel as drawn has no stress, and its small-strain moduli are μ and the Poisson's ratio of
    /// [`Hyperelastic::gel_start`]; its tangent is consistent as its solvent's potential changes, and no solvent is
    /// left to squeeze out of a dry one.
    #[test]
    fn a_gel_starts_without_stress_and_swells() {
        let option = Hyperelastic::Gel { swelling: 2.0, chi: 0.1, mixing_stress: 1000.0, potential: -0.005 };
        let shear = 8.0;
        option.validate(shear).unwrap();
        let [_, poisson] = option.gel_start(shear).unwrap();
        let m = MaterialModel::hyperelastic(&option, shear, 1.0);
        let r = m.activated(0.0).unwrap().response(&IDENTITY, None, &[], &mut []).unwrap();
        assert!(r.stress.iter().all(|s| s.abs() < 1e-10), "{:?}", r.stress);
        let d = isotropic(2.0 * shear * (1.0 + poisson), poisson).unwrap();
        assert!(r.tangent.iter().flatten().zip(d.iter().flatten()).all(|(a, b)| (a - b).abs() < 1e-9 * 1000.0), "{:?}", r.tangent);
        for share in [0.0, 0.4, 1.0] {
            let m = m.activated(share).unwrap();
            check_tangent(&m, &deformation());
            check_tangent(&m, &[[1.4, 0.1, 0.0], [0.0, 1.3, 0.2], [-0.1, 0.0, 1.5]]);
        }
        // More solvent pushes out: a pressure of kT/v times the change of its potential.
        let pushed = m.response(&IDENTITY, None, &[], &mut []).unwrap();
        let MaterialModel::Gel { gel, .. } = &m else { panic!("gel") };
        assert!(gel.change > 0.0 && (0..3).all(|k| (pushed.stress[k] + 1000.0 * gel.change).abs() < 1e-9), "{pushed:?}");
        assert!(!m.is_decoupled() && m.isochoric(&IDENTITY, None, &[], &mut []).is_err());
        let half = [[0.5, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let e = m.response(&half, None, &[], &mut []).unwrap_err();
        assert!(matches!(&e, Error::Degenerate(m) if m.contains("dry")), "{e}");
    }

    /// A foam's stress is its energy's slope, τ : (dF F⁻¹) = dW, along every dF; its tangent is consistent and
    /// symmetric, also where stretches are equal or nearly so.
    #[test]
    fn a_foam_has_the_stress_of_its_energy() {
        let terms = [FoamTerm { shear: 180.0, exponent: 8.0 }, FoamTerm { shear: 120.0, exponent: -3.0 }];
        let beta = 0.4;
        let m = MaterialModel::Foam { terms: terms.to_vec(), beta };
        let energy = |f: &Mat3| {
            let (l, _) = fieldcraft_model::linalg::symmetric_eigen(&mul(&transpose(f), f)).unwrap();
            terms
                .iter()
                .map(|t| {
                    let sum: f64 = l.iter().map(|x| x.powf(0.5 * t.exponent)).sum();
                    2.0 * t.shear / t.exponent.powi(2) * (sum - 3.0 + (det3(f).powf(-t.exponent * beta) - 1.0) / beta)
                })
                .sum::<f64>()
        };
        let f = deformation();
        let r = m.response(&f, None, &[], &mut []).unwrap();
        let (inverse, _) = inverse3(&f).unwrap();
        for k in 0..9 {
            let h = 1e-5;
            let at = |s: f64| {
                let mut moved = f;
                moved[k / 3][k % 3] += s;
                energy(&moved)
            };
            let slope = (at(h) - at(-h)) / (2.0 * h);
            let work: f64 =
                (0..3).map(|j| r.stress[PAIRS.iter().position(|p| *p == ((k / 3).min(j), (k / 3).max(j))).unwrap()] * inverse[k % 3][j]).sum();
            assert!((slope - work).abs() < 1e-5 * 300.0, "{k}: {slope} vs {work}");
        }
        let nearly = [[1.3, 1e-9, 0.0], [0.0, 1.3, 0.0], [0.0, 0.0, 0.6]];
        for f in [deformation(), IDENTITY, [[1.3, 0.0, 0.0], [0.0, 1.3, 0.0], [0.0, 0.0, 0.6]], nearly] {
            check_tangent(&m, &f);
            let c = m.response(&f, None, &[], &mut []).unwrap().tangent;
            assert!((0..36).all(|k| (c[k / 6][k % 6] - c[k % 6][k / 6]).abs() < 1e-9 * 5000.0), "symmetric");
        }
        assert!((power_divided_difference(4.0, 1.0, 0.5) - 1.0 / 3.0).abs() < 1e-15);
        assert!(!m.is_decoupled());
        let flat = [[1e-60, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let hard = MaterialModel::Foam { terms: vec![FoamTerm { shear: 1.0, exponent: -100.0 }], beta };
        assert!(matches!(hard.response(&flat, None, &[], &mut []), Err(Error::Degenerate(_))));
    }

    /// Gent's stress in uniaxial stretch grows as 1/(1 − (Ī₁ − 3)/J_m), and past the limit there is
    /// none: an error a nonlinear step cuts its increment for. Far from the limit both chain models
    /// are the neo-Hookean one.
    #[test]
    fn chains_lock_at_their_limit() {
        let (mu, bulk) = (300.0, 5000.0);
        // At constant volume Ī₁ = λ² + 2/λ: Ī₁ − 3 = 2 at λ = 2.
        let f = |l: f64| [[l, 0.0, 0.0], [0.0, 1.0 / l.sqrt(), 0.0], [0.0, 0.0, 1.0 / l.sqrt()]];
        let axial = |m: &MaterialModel, l: f64| m.response(&f(l), None, &[], &mut []).map(|r| r.stress[0] - r.stress[1]);
        for limit in [2.5, 10.0] {
            let want = mu * (4.0 - 0.5) / (1.0 - 2.0 / limit);
            assert!((axial(&MaterialModel::Gent { shear: mu, limit, bulk }, 2.0).unwrap() / want - 1.0).abs() < 1e-12);
        }
        for limit in [1.9, 1e-9] {
            let e = axial(&MaterialModel::Gent { shear: mu, limit, bulk }, 2.0).unwrap_err();
            assert!(matches!(&e, Error::Degenerate(m) if m.contains("chains")), "{e}");
        }
        let c = Hyperelastic::arruda_boyce(mu, 2.0);
        let slope: f64 = (0..5).map(|i| f64::from(i + 1) * c[i as usize] * 5f64.powi(i)).sum();
        assert!((axial(&MaterialModel::ArrudaBoyce { c, bulk }, 2.0).unwrap() / (2.0 * slope * 3.5) - 1.0).abs() < 1e-12);
        let neo = axial(&MaterialModel::NeoHookean { shear: mu, bulk }, 2.0).unwrap();
        for m in [MaterialModel::Gent { shear: mu, limit: 1e12, bulk }, MaterialModel::ArrudaBoyce { c: Hyperelastic::arruda_boyce(mu, 1e8), bulk }] {
            assert!((axial(&m, 2.0).unwrap() / neo - 1.0).abs() < 1e-10, "{}", m.name());
        }
    }

    #[test]
    fn small_strain_limit_is_linear_elasticity_and_rotations_do_not_stress() {
        let (e, nu) = (1000.0, 0.3);
        let d = isotropic(e, nu).unwrap();
        let rubber = |h: Hyperelastic| MaterialModel::from_model(&Elastic::Isotropic { young: e, poisson: nu }, Some(&h)).unwrap();
        for m in [
            MaterialModel::StVenantKirchhoff(Box::new(d)),
            rubber(Hyperelastic::NeoHookean {}),
            rubber(Hyperelastic::Gent { limit: 5.0 }),
            rubber(Hyperelastic::ArrudaBoyce { locking_stretch: 1.5 }),
            rubber(Hyperelastic::Foam { exponent: 8.0, second: Some(FoamTerm { shear: 100.0, exponent: -3.0 }), third: None }),
        ] {
            let c = m.response(&IDENTITY, None, &[], &mut []).unwrap().tangent;
            for a in 0..6 {
                for b in 0..6 {
                    assert!((c[a][b] - d[a][b]).abs() < 1e-9 * e, "{}: {a} {b}", m.name());
                }
            }
            // A rigid rotation (90° about an inclined axis) leaves the stress at zero.
            let (s, cth) = (1.0f64, 0.0f64);
            let axis = [1.0 / 3f64.sqrt(); 3];
            let k = crate::rotation::skew(&axis);
            let k2 = mul(&k, &k);
            let rot: Mat3 = std::array::from_fn(|i| std::array::from_fn(|j| IDENTITY[i][j] + s * k[i][j] + (1.0 - cth) * k2[i][j]));
            let tau = m.response(&rot, None, &[], &mut []).unwrap().stress;
            assert!(tau.iter().all(|v| v.abs() < 1e-12 * e), "{}: {tau:?}", m.name());
        }
    }

    #[test]
    fn uniaxial_stretch_of_neo_hookean_and_log_strain() {
        // Stretch λ along x with the lateral stretch μ chosen so that σ_yy = 0: check σ_xx
        // against W directly, σ = (μ/J^(5/3)) (λ² − (λ² + 2 l²)/3) + κ (J − 1).
        let (mu, kappa) = (300.0, 5000.0);
        let m = MaterialModel::NeoHookean { shear: mu, bulk: kappa };
        let (lam, l) = (1.5f64, 0.85f64);
        let f = [[lam, 0.0, 0.0], [0.0, l, 0.0], [0.0, 0.0, l]];
        let j = lam * l * l;
        let tau = m.response(&f, None, &[], &mut []).unwrap().stress;
        let i1 = lam * lam + 2.0 * l * l;
        let sxx = mu / j.powf(5.0 / 3.0) * (lam * lam - i1 / 3.0) + kappa * (j - 1.0);
        let syy = mu / j.powf(5.0 / 3.0) * (l * l - i1 / 3.0) + kappa * (j - 1.0);
        assert!((tau[0] / j - sxx).abs() < 1e-10 * mu && (tau[1] / j - syy).abs() < 1e-10 * mu, "{tau:?}");
        let e = logarithmic_strain(&f).unwrap();
        assert!((e[0] - lam.ln()).abs() < 1e-14 && (e[1] - l.ln()).abs() < 1e-14 && e[3].abs() < 1e-14, "{e:?}");
        assert!(m.response(&[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]], None, &[], &mut []).is_err(), "inverted");
        assert!(MaterialModel::StVenantKirchhoff(Box::new(isotropic(1.0, 0.3).unwrap())).isochoric(&IDENTITY, None, &[], &mut []).is_err());
    }
}
