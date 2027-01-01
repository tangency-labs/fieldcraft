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
//! - **Stress softening** (the Mullins effect) of any of these rubbers: R. W. Ogden, D. G. Roxburgh, *A
//!   pseudo-elastic model for the Mullins effect in filled rubber*, Proc. R. Soc. Lond. A 455:2861–2877,
//!   1999. The history is W_m, the largest isochoric energy so far; below it τ_iso = η τ₀ with τ₀ the rubber's own
//!   and η = 1 − erf((W_m − W̄)/m)/r. As L_v W̄ = τ₀ : d, the tangent is η c₀ + (dη/dW̄) τ₀ ⊗ τ₀ with
//!   dη/dW̄ = 2 exp(−((W_m − W̄)/m)²)/(√π r m). The volumetric part does not soften.
//! - **J2 plasticity** ([`crate::elastoplastic`]): Simo's multiplicative plasticity with the
//!   exponential return map in the principal logarithmic strains (isotropic hardening),
//!   Lagrangian logarithmic-strain return (finite kinematic hardening), or the
//!   additive radial return (small strain, [`MaterialModel::small_strain`]); decoupled too, the
//!   return deviatoric and the Hencky volume K/2 (ln J)².

use std::sync::Arc;

use fieldcraft_model::{Elastic, Hyperelastic, StressSoftening};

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
    /// A rubber (`base`, one of the four above) that softens once stretched: `ratio` is r, `energy` m.
    Softening {
        base: Box<MaterialModel>,
        ratio: f64,
        energy: f64,
    },
    /// Von Mises plasticity (shared: one per material, whatever the element count).
    Plastic(Arc<J2>),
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
pub(crate) fn sandwich(t: &Tangent, c: &Tangent) -> Tangent {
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

    /// The rubber with stress softening, when the material has it.
    pub fn softening(self, softening: Option<&StressSoftening>) -> MaterialModel {
        match softening {
            None => self,
            Some(s) => MaterialModel::Softening { base: Box::new(self), ratio: s.ratio, energy: s.energy },
        }
    }

    pub fn name(&self) -> &'static str {
        match self {
            MaterialModel::StVenantKirchhoff(_) => "St Venant–Kirchhoff",
            MaterialModel::NeoHookean { .. } => "neo-Hookean",
            MaterialModel::Polynomial { name, .. } => name,
            MaterialModel::Gent { .. } => "Gent",
            MaterialModel::ArrudaBoyce { .. } => "Arruda–Boyce",
            MaterialModel::Softening { .. } => "stress-softening",
            MaterialModel::Plastic(_) => "J2 plastic",
        }
    }

    /// History variables per integration point.
    pub fn history_len(&self) -> usize {
        match self {
            MaterialModel::Plastic(_) => elastoplastic::HISTORY,
            MaterialModel::Softening { .. } => 1,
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

    /// Whether the strain energy splits into isochoric and volumetric parts (what mixed
    /// elements need).
    pub fn is_decoupled(&self) -> bool {
        !matches!(self, MaterialModel::StVenantKirchhoff(_))
    }

    /// The Kirchhoff stress and spatial tangent at deformation gradient `f` and (for
    /// temperature-dependent plasticity) temperature `temperature`, from the history
    /// `committed` (written, updated, to `updated`).
    pub fn response(&self, f: &Mat3, temperature: Option<f64>, committed: &[f64], updated: &mut [f64]) -> Result<Response> {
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
            MaterialModel::NeoHookean { .. }
            | MaterialModel::Polynomial { .. }
            | MaterialModel::Gent { .. }
            | MaterialModel::ArrudaBoyce { .. }
            | MaterialModel::Softening { .. }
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
            MaterialModel::Softening { base, ratio, energy } => {
                let mut out = base.isochoric(f, temperature, &[], &mut [])?;
                let now = base.isochoric_energy(f)?;
                let most = committed.first().copied().unwrap_or(0.0);
                if let Some(u) = updated.first_mut() {
                    *u = most.max(now);
                }
                if now < most {
                    let below = (most - now) / energy;
                    let eta = 1.0 - libm::erf(below) / ratio;
                    let slope = std::f64::consts::FRAC_2_SQRT_PI * libm::exp(-below * below) / (ratio * energy);
                    let tau = out.stress;
                    for (row, a) in out.tangent.iter_mut().zip(tau) {
                        for (c, b) in row.iter_mut().zip(tau) {
                            *c = eta * *c + slope * a * b;
                        }
                    }
                    out.stress = tau.map(|t| eta * t);
                }
                return Ok(out);
            }
            MaterialModel::StVenantKirchhoff(_) => {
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

    /// The isochoric energy W̄ per reference volume of a rubber, without its softening.
    fn isochoric_energy(&self, f: &Mat3) -> Result<f64> {
        let scale = libm::pow(jacobian(f)?, -2.0 / 3.0);
        let b = mul(f, &transpose(f)).map(|row| row.map(|v| scale * v));
        let i1 = b[0][0] + b[1][1] + b[2][2];
        let x = past_three(f, i1);
        match self {
            MaterialModel::NeoHookean { shear, .. } => Ok(0.5 * shear * x),
            MaterialModel::Polynomial { c: [c10, c01, c20, c30], .. } => {
                let i2 = 0.5 * (i1 * i1 - b.iter().flatten().map(|v| v * v).sum::<f64>());
                Ok(x * (c10 + x * (c20 + x * c30)) + c01 * (i2 - 3.0))
            }
            MaterialModel::Gent { shear, limit, .. } => Ok(-0.5 * shear * limit * libm::log1p(-x / limit)),
            MaterialModel::ArrudaBoyce { c, .. } => {
                let series = |i: f64| c.iter().rev().fold(0.0, |sum, ci| (sum + ci) * i);
                Ok(series(i1) - series(3.0))
            }
            MaterialModel::Softening { base, .. } => base.isochoric_energy(f),
            MaterialModel::StVenantKirchhoff(_) | MaterialModel::Plastic(_) => {
                Err(Error::NotSupported(format!("the isochoric energy of a {} material", self.name())))
            }
        }
    }

    /// U′(J) and U″(J) of a decoupled material's volumetric energy at dilatation J (with
    /// `small`, J = 1 + tr ε of small strain, where every material's is K/2 (J − 1)²).
    pub fn volumetric(&self, j: f64, small: bool) -> Option<(f64, f64)> {
        match self {
            MaterialModel::NeoHookean { bulk, .. }
            | MaterialModel::Polynomial { bulk, .. }
            | MaterialModel::Gent { bulk, .. }
            | MaterialModel::ArrudaBoyce { bulk, .. } => Some((bulk * (j - 1.0), *bulk)),
            MaterialModel::Softening { base, .. } => base.volumetric(j, small),
            MaterialModel::Plastic(j2) => elastoplastic::volumetric(j2, j, small),
            MaterialModel::StVenantKirchhoff(_) => None,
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
    let tr = fict[0] + fict[1] + fict[2];
    let mut tau = fict;
    for v in tau.iter_mut().take(3) {
        *v -= tr / 3.0;
    }
    let mut cbar = [[0.0; 6]; 6];
    for (a, &(i, jj)) in PAIRS.iter().enumerate() {
        for (bb, &(k, l)) in PAIRS.iter().enumerate() {
            cbar[a][bb] = 4.0 * psi2 * bv[a] * bv[bb] - 2.0 * psi2 * (b[i][k] * b[jj][l] + b[i][l] * b[jj][k]);
        }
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
    let [x, y, z] = past_mean([bv[0], bv[1], bv[2]]);
    let dev = [x, y, z, bv[3], bv[4], bv[5]];
    for (row, da) in out.iter_mut().zip(dev) {
        for (v, db) in row.iter_mut().zip(dev) {
            // The strain first: it is nought where Ψ₁₁ alone may be near the largest number.
            *v += psi11 * (da * db) * 4.0;
        }
    }
    finite(Response { stress: tau, tangent: out }, "the material")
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
        check_tangent_from(m, f, &[]);
    }

    /// [`check_tangent`] from a history.
    fn check_tangent_from(m: &MaterialModel, f: &Mat3, history: &[f64]) {
        let respond = |f: &Mat3| m.response(f, None, history, &mut history.to_vec()).unwrap();
        let r = respond(f);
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
                pull_back_stress(&fp, &respond(&fp).stress)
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

    /// A chain softens too whose shears 5e-11 and 2e-11 leave an Ī₁ of 3: both energies are kept, and the larger is far enough
    /// above for the whole softening, 1 − 1/1.6.
    #[test]
    fn a_tiny_gent_chain_softens_too() {
        let gent = MaterialModel::Gent { shear: 300.0, limit: 1e-20, bulk: 5000.0 };
        let soft = gent.clone().softening(Some(&StressSoftening { ratio: 1.6, energy: 1e-19 }));
        let sheared = |gamma: f64| [[1.0, gamma, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let mut most = [0.0];
        soft.isochoric(&sheared(5e-11), None, &[0.0], &mut most).unwrap();
        assert!((most[0] / (-150.0 * 1e-20 * libm::log1p(-0.25)) - 1.0).abs() < 1e-6, "{most:?}");
        let (softened, whole) = (
            soft.isochoric(&sheared(2e-11), None, &most, &mut [0.0]).unwrap().stress[3],
            gent.isochoric(&sheared(2e-11), None, &[], &mut []).unwrap().stress[3],
        );
        assert!((softened / whole - 0.375).abs() < 1e-5, "{softened} of {whole}");
    }

    /// Uniaxial stretch to λ = 2, back to 1.4 and on to 2.3: the first loading is the rubber's own, the way back
    /// is η = 1 − erf((W_m − W̄)/m)/r of it, the way out again retraces it, and past 2 the rubber is as it was.
    /// The tangent is consistent on the way back, and every rubber's energy is the one its stress comes from.
    #[test]
    fn rubber_softens_below_its_largest_energy() {
        let (mu, bulk) = (300.0, 5000.0);
        let f = |l: f64| [[l, 0.0, 0.0], [0.0, 1.0 / l.sqrt(), 0.0], [0.0, 0.0, 1.0 / l.sqrt()]];
        let energy_at = |l: f64| 0.5 * mu * (l * l + 2.0 / l - 3.0);
        let base = MaterialModel::NeoHookean { shear: mu, bulk };
        let (ratio, energy) = (1.6, 150.0);
        let soft = base.clone().softening(Some(&StressSoftening { ratio, energy }));
        let mut history = [0.0];
        for (l, most) in [(1.3, 0.0), (2.0, 0.0), (1.4, 2.0), (1.0, 2.0), (1.4, 2.0), (2.3, 2.0), (2.0, 2.3)] {
            let mut updated = [f64::NAN];
            let tau = soft.response(&f(l), None, &history, &mut updated).unwrap().stress;
            let eta = if l < most { 1.0 - libm::erf((energy_at(most) - energy_at(l)) / energy) / ratio } else { 1.0 };
            let want = eta * mu * (l * l - 1.0 / l);
            assert!((tau[0] - tau[1] - want).abs() < 1e-10 * mu, "λ = {l}: {tau:?} vs {want}");
            history = updated;
            assert!((history[0] - energy_at(l.max(most))).abs() < 1e-10 * mu, "{history:?}");
        }
        for base in [
            base,
            MaterialModel::Polynomial { name: "Mooney–Rivlin", c: [120.0, 30.0, 0.0, 0.0], bulk },
            MaterialModel::Polynomial { name: "Yeoh", c: [150.0, 0.0, -12.0, 1.5], bulk },
            MaterialModel::Gent { shear: mu, limit: 0.5, bulk },
            MaterialModel::ArrudaBoyce { c: Hyperelastic::arruda_boyce(mu, 1.2), bulk },
        ] {
            let now = base.isochoric_energy(&deformation()).unwrap();
            assert!(now > 0.0 && base.isochoric_energy(&IDENTITY).unwrap().abs() < 1e-12 * mu, "{}", base.name());
            // dW̄ = τ_iso : d, along a stretch of the first axis.
            let along = |h: f64| {
                let mut g = deformation();
                for v in &mut g[0] {
                    *v *= 1.0 + h;
                }
                base.isochoric_energy(&g).unwrap()
            };
            let slope = (along(1e-6) - along(-1e-6)) / 2e-6;
            let tau = base.isochoric(&deformation(), None, &[], &mut []).unwrap().stress;
            assert!((slope - tau[0]).abs() < 1e-6 * mu, "{}: {slope} vs {}", base.name(), tau[0]);
            let soft = base.softening(Some(&StressSoftening { ratio: 1.2, energy: now }));
            for most in [0.0, 1.5 * now, 3.0 * now] {
                check_tangent_from(&soft, &deformation(), &[most]);
            }
        }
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
