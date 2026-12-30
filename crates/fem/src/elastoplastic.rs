//! Von Mises (J2) elastoplasticity at a material point of implicit (Newton) analysis: the
//! stress after an increment and its consistent tangent, at finite strain and at small strain.
//! Both kinematics call the radial return of [`crate::plasticity`], the update explicit
//! dynamics uses, so the yield surface, the hardening (bilinear isotropic or linear kinematic,
//! tabulated, Johnson–Cook) and the plastic strain increment of a trial state are one
//! implementation for both solvers.
//!
//! **Finite strain** (J. C. Simo, *Algorithms for static and dynamic multiplicative plasticity
//! that preserve the classical return mapping schemes of the infinitesimal theory*, CMAME
//! 99:61–112, 1992; Simo & Hughes 1998, ch. 9): the multiplicative split F = Fₑ Fₚ with the
//! elastic left Cauchy–Green tensor bₑ = F Cₚ⁻¹ Fᵀ and a Hencky (quadratic in the logarithmic
//! strain) elastic energy, so the Kirchhoff stress is τ = K ln J I + 2G dev εₑ with
//! εₑ = ½ ln bₑ. The history is Cₚ⁻¹ (stored as Cₚ⁻¹ − I, so the virgin state is zeros) and the
//! equivalent plastic strain. An increment freezes Cₚ⁻¹ at its committed value: the trial
//! bₑᵗʳ = F Cₚ⁻¹ Fᵀ, its principal stretches and directions, the trial logarithmic strains
//! ε_A = ½ ln λ_A², and then the **return map of the infinitesimal theory on the principal
//! values** (the exponential map integrates the flow rule exactly in the principal frame, which
//! the isotropy of the model keeps fixed during the return). The update writes back
//! bₑ = Σ exp(2 εₑ,A) n_A ⊗ n_A and Cₚ⁻¹ = F⁻¹ bₑ F⁻ᵀ, which keeps det Cₚ = 1 (plastic flow
//! is isochoric).
//!
//! **Its tangent.** With Cₚ⁻¹ frozen, the Lie derivative of bₑᵗʳ vanishes, so for a rate of
//! deformation d the trial strain changes by dεᵗʳ = ½ (∂ ln b/∂b) : (d b + b d), and
//! L_v τ = 𝔻ᵉᵖ : dεᵗʳ − (d τ + τ d), with 𝔻ᵉᵖ the algorithmic tangent of the return map
//! ([`crate::plasticity::J2::tangent`]). In the principal frame of b the derivative of the
//! logarithm is the Daleckii–Krein divided difference, so dεᵗʳ_AB = θ_AB d_AB with θ_AA = 1 and
//! θ_AB = ½ (λ²_A + λ²_B) ln(λ²_A/λ²_B)/(λ²_A − λ²_B) = artanh(r)/r, r = (λ²_A − λ²_B)/(λ²_A + λ²_B),
//! smooth through equal stretches (its series 1 + r²/3 + r⁴/5 + … near r = 0), so uniaxial and
//! undeformed states need no special case (Simo 1992, §3.3, gives the same tangent in spectral
//! form; R. Bhatia, *Matrix Analysis*, Springer 1997, §V.3, for the divided differences). The
//! tangent is symmetric for isotropic hardening: 𝔻ᵉᵖ and the θ scaling share the principal
//! frame.
//!
//! **Kinematic hardening at finite strain** uses the Lagrangian logarithmic strain
//! E = ½ ln(FᵀF), with additive plastic strain and back stress in the reference frame
//! (C. Miehe, N. Apel, M. Lambrecht, CMAME 191:5383–5425, 2002). The full tensor return
//! is shared with small strain. First and second derivatives of the logarithm map its
//! conjugate stress and consistent tangent to the spatial interface.
//!
//! **Small strain** (Simo & Hughes 1998, §3.3): ε = εₑ + εₚ additively, the history the plastic
//! strain εₚ, the back stress α and the equivalent plastic strain; the trial εₑ = ε − εₚ,ₙ goes
//! through the same return, and εₚ advances by √(3/2) Δε̄ₚ n.
//!
//! **Mixed (hybrid) elements** take the isochoric part (the deviatoric return, without K) and the
//! volumetric energy U(J) = K/2 (ln J)², U′ = K ln J / J (finite strain), or U = K/2 (J − 1)² with
//! J the 1 + tr ε of small strain: J2 plasticity is pressure insensitive and isochoric, so the
//! split is exact.
//!
//! **Drucker–Prager** (a yield stress that rises with the pressure) flows in volume too, so its
//! return takes the whole logarithmic (or small) strain, not the deviator: [`finite_cone`] and
//! [`small`] through [`J2::cone_return`], with the same principal frame, history and tangent map;
//! det Cₚ then grows with the dilation. Its response does not split, so mixed elements refuse it.
//!
//! **Crushable foam** ([`crate::foam`]) takes the cone's way with a return of its own.
//!
//! **Gurson's porous metal** ([`crate::porous`]) too: the porosity follows from the volume of the plastic flow, which Cₚ or εₚ
//! holds, and the equivalent plastic strain is that of the metal between the pores.
//!
//! **Modified Cam-clay** ([`crate::clay`]) as well: its preconsolidation pressure follows from the same volume. The
//! equivalent plastic strain is that of the shear.
//!
//! **Mohr–Coulomb** ([`crate::mohr`]) is the same with its own return in the principal values.
//!
//! **Hill** ([`crate::hill`]) returns in the material's axes. They stay with the undeformed body, so at
//! finite strain it is the additive return in the Lagrangian logarithmic strain, as for kinematic hardening
//! (Miehe, Apel & Lambrecht 2002). It keeps the volume, so mixed elements take it.
//!
//! **Chaboche** ([`crate::chaboche`]) hardens by several back stresses, so at finite strain it takes the way of
//! kinematic hardening too.
//!
//! **History layout** per integration point ([`HISTORY`] values): 0–5 Cₚ⁻¹ − I (finite strain,
//! isotropic hardening, tensor components) or Eₚ (finite kinematic hardening) / εₚ (small strain),
//! with engineering shears in both additive cases; 6–11 the back stress α, 12 the equivalent
//! plastic strain. A Chaboche material keeps its first back stress in 6–11 and the others after the plastic strain,
//! six values each ([`history_len`]).

use fieldcraft_model::linalg::symmetric_eigen;
use fieldcraft_model::materials::MAX_BACK_STRESSES;

use crate::chaboche::{Backs, Chaboche};
use crate::constitutive::{Response, Tangent};
use crate::dense::{det3, inverse3};
use crate::foam::Measure;
use crate::mohr::MohrCoulomb;
use crate::plasticity::{ConeReturn, J2, PointState, Return};
use crate::rotation::{IDENTITY, Mat3, mul, tensor, transpose, voigt};
use crate::{Error, Result};

mod logarithmic;

/// History values per integration point.
pub const HISTORY: usize = 13;

/// The most history values per integration point: a Chaboche material's with all its back stresses.
const MAX_HISTORY: usize = HISTORY + 6 * (MAX_BACK_STRESSES - 1);

/// The history values per integration point of this material.
pub fn history_len(j2: &J2) -> usize {
    HISTORY + 6 * j2.chaboche().map_or(0, |c| c.count().saturating_sub(1))
}

/// Where the equivalent plastic strain is in a point's history.
pub const PLASTIC_STRAIN: usize = 12;

/// History value `i` (0 when the slice is short).
pub(crate) fn value(h: &[f64], i: usize) -> f64 {
    h.get(i).copied().unwrap_or(0.0)
}

/// Cₚ⁻¹ of a finite-strain history (stored as Cₚ⁻¹ − I).
fn plastic_stretch(h: &[f64]) -> Mat3 {
    let stored = tensor(&std::array::from_fn(|k| value(h, k)));
    std::array::from_fn(|i| std::array::from_fn(|j| IDENTITY[i][j] + stored[i][j]))
}

/// Store Cₚ⁻¹ as Cₚ⁻¹ − I in the first six history values.
fn store_plastic_stretch(cp: &Mat3, h: &mut [f64]) {
    let v = voigt(cp);
    for (k, slot) in h.iter_mut().take(6).enumerate() {
        *slot = v[k] - if k < 3 { 1.0 } else { 0.0 };
    }
}

/// artanh(r)/r, smooth through r = 0.
fn log_divided_difference(r: f64) -> f64 {
    if r.abs() < 1e-4 {
        let r2 = r * r;
        1.0 + r2 * (1.0 / 3.0 + r2 * (1.0 / 5.0 + r2 / 7.0))
    } else {
        libm::atanh(r) / r
    }
}

/// The divided difference (ln a − ln b)/(a − b) of the logarithm, scaled by (a + b)/2 so that it is 1 at
/// a = b. Written with the logarithms rather than atanh of (a − b)/(a + b), which is infinite where a and b
/// differ by their whole sum (a stretch that is nearly zero).
fn log_ratio_theta(a: f64, b: f64) -> f64 {
    let x = (a - b) / (a + b);
    if x.abs() < 1e-4 { log_divided_difference(x) } else { 0.5 * (a + b) * (libm::log(a) - libm::log(b)) / (a - b) }
}

/// The state a return starts from: the committed back stress and plastic strain, at the point's
/// temperature (Johnson–Cook softening; room temperature without one).
fn start(j2: &J2, committed: &[f64], temperature: Option<f64>) -> PointState {
    let mut s = PointState::new(temperature.unwrap_or_else(|| j2.initial_temperature()));
    s.back = std::array::from_fn(|k| value(committed, 6 + k));
    s.plastic_strain = value(committed, PLASTIC_STRAIN);
    s
}

fn singular() -> Error {
    Error::Degenerate("the plastic material point has no tangent: its hardening falls faster than −3G (a softening material localises)".into())
}

/// The deviatoric trial stress 2G dev ε of a strain 6-vector (engineering shears), as tensor
/// components.
fn trial_deviator(j2: &J2, e: &[f64; 6]) -> [f64; 6] {
    let mean = (e[0] + e[1] + e[2]) / 3.0;
    let g2 = 2.0 * j2.shear;
    [g2 * (e[0] - mean), g2 * (e[1] - mean), g2 * (e[2] - mean), j2.shear * e[3], j2.shear * e[4], j2.shear * e[5]]
}

/// Finite strain: the isochoric (deviatoric) Kirchhoff stress and its spatial tangent at
/// deformation gradient `f`, from the history `committed` (written, updated, to `updated`). Add
/// the volumetric part with [`volumetric`] (or the mixed element's pressure) for the whole
/// response.
pub fn finite_isochoric(j2: &J2, f: &Mat3, temperature: Option<f64>, committed: &[f64], updated: &mut [f64]) -> Result<Response> {
    if j2.hill().is_some() || j2.chaboche().is_some() || matches!(j2.flow, Some(crate::plasticity::Flow::Linear { kinematic: true, .. })) {
        return logarithmic::isochoric(j2, f, temperature, committed, updated);
    }
    if j2.is_pressure_dependent() {
        return Err(Error::NotSupported("the isochoric–volumetric split of a pressure-dependent plastic material (hybrid elements)".into()));
    }
    let (l, q) = elastic_stretch(f, committed)?;
    let eps = l.map(|x| 0.5 * libm::log(x));
    let mut state = start(j2, committed, temperature);
    let mut trial = trial_deviator(j2, &[eps[0], eps[1], eps[2], 0.0, 0.0, 0.0]);
    let ret: Option<Return> = j2.radial_return(&mut state, &mut trial, 0.0);
    // Back to the global frame: τ = Σ τ_A q_A ⊗ q_A, n likewise.
    let spectral = |v: [f64; 3]| spectral(&q, v);
    let tau = voigt(&spectral([trial[0], trial[1], trial[2]]));
    let global = ret.map(|r| Return { normal: voigt(&spectral([r.normal[0], r.normal[1], r.normal[2]])), ..r });
    let d = j2.tangent(global.as_ref(), false).ok_or_else(singular)?;
    let c = spatial(&d, &l, &q, &tau);
    if let Some(r) = ret {
        // bₑ = Σ exp(2 εₑ,A) q_A ⊗ q_A with εₑ = ε − √(3/2) Δε̄ₚ n, and Cₚ⁻¹ = F⁻¹ bₑ F⁻ᵀ.
        let dg = (1.5f64).sqrt() * r.plastic_strain;
        let be = spectral(std::array::from_fn(|a| libm::exp(2.0 * (eps[a] - dg * r.normal[a]))));
        store_elastic_stretch(f, &be, state.plastic_strain, updated)?;
    }
    Ok(Response { stress: tau, tangent: c })
}

/// The squared principal elastic stretches λ_A² of the trial bₑ = F Cₚ⁻¹ Fᵀ and their directions
/// (columns).
fn elastic_stretch(f: &Mat3, committed: &[f64]) -> Result<([f64; 3], Mat3)> {
    let b = mul(&mul(f, &plastic_stretch(committed)), &transpose(f));
    symmetric_eigen(&b).filter(|(l, _)| l.iter().all(|x| *x > 0.0)).ok_or_else(|| {
        Error::Degenerate(
            "the elastic stretch of a plastic material point is not positive (the material is inverted) or its eigenproblem did not converge".into(),
        )
    })
}

/// Σ v_A q_A ⊗ q_A.
fn spectral(q: &Mat3, v: [f64; 3]) -> Mat3 {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|a| v[a] * q[i][a] * q[j][a]).sum()))
}

/// Write Cₚ⁻¹ = F⁻¹ bₑ F⁻ᵀ and the equivalent plastic strain to the history.
fn store_elastic_stretch(f: &Mat3, be: &Mat3, plastic_strain: f64, updated: &mut [f64]) -> Result<()> {
    let (inv, _) = inverse3(f).ok_or_else(|| Error::Degenerate("the deformation gradient is singular".into()))?;
    store_plastic_stretch(&mul(&mul(&inv, be), &transpose(&inv)), updated);
    if let Some(slot) = updated.get_mut(PLASTIC_STRAIN) {
        *slot = plastic_strain;
    }
    Ok(())
}

/// The equivalent plastic strain of an increment with these principal values: √(2/3) of its deviator's norm.
fn equivalent(flow: &[f64; 3]) -> f64 {
    let mean = (flow[0] + flow[1] + flow[2]) / 3.0;
    (2.0 / 3.0 * flow.iter().map(|f| (f - mean) * (f - mean)).sum::<f64>()).sqrt()
}

/// [`finite_cone`] of a Mohr–Coulomb material.
fn finite_pyramid(j2: &J2, m: &MohrCoulomb, f: &Mat3, committed: &[f64], updated: &mut [f64]) -> Result<Response> {
    let (l, q) = elastic_stretch(f, committed)?;
    let eps = l.map(|x| 0.5 * libm::log(x));
    let (stress, d, flow) = m.respond(j2.shear, j2.bulk, &eps, &q)?;
    if let Some(flow) = flow {
        let be = spectral(&q, std::array::from_fn(|a| libm::exp(2.0 * (eps[a] - flow[a]))));
        store_elastic_stretch(f, &be, value(committed, PLASTIC_STRAIN) + equivalent(&flow), updated)?;
    }
    Ok(Response { stress, tangent: spatial(&d, &l, &q, &stress) })
}

/// The return of a material whose flow changes the volume, from the trial deviator and mean stress; `volume` gives the
/// plastic volume strain so far, which a porous metal's porosity and a clay's size follow from.
fn volume_return(
    j2: &J2,
    state: &mut PointState,
    measure: Measure,
    volume: impl FnOnce() -> f64,
    trial: &mut [f64; 6],
    pressure: &mut f64,
) -> Result<Option<ConeReturn>> {
    if let Some(clay) = j2.clay() {
        let r = clay.flow([j2.shear, j2.bulk], volume(), trial, pressure)?;
        state.plastic_strain += r.as_ref().map_or(0.0, |r| r.plastic_strain);
        return Ok(r);
    }
    let Some(metal) = j2.porous() else { return Ok(j2.cone_return(state, measure, trial, pressure)) };
    let small = matches!(measure, Measure::Small);
    let flow = metal.flow([j2.shear, j2.bulk], small, state.plastic_strain, volume(), trial, pressure)?;
    Ok(flow.map(|(step, r)| {
        state.plastic_strain += step;
        r
    }))
}

/// Finite strain of a pressure-dependent material (Drucker–Prager, Mohr–Coulomb, a porous metal, a clay): the whole Kirchhoff stress and
/// its spatial tangent, as [`finite_isochoric`] with the volume in the return.
pub fn finite_cone(j2: &J2, f: &Mat3, committed: &[f64], updated: &mut [f64]) -> Result<Response> {
    if let Some(m) = j2.mohr() {
        return finite_pyramid(j2, m, f, committed, updated);
    }
    let (l, q) = elastic_stretch(f, committed)?;
    let eps = l.map(|x| 0.5 * libm::log(x));
    let mut state = start(j2, committed, None);
    let mut trial = trial_deviator(j2, &[eps[0], eps[1], eps[2], 0.0, 0.0, 0.0]);
    let mut pressure = j2.bulk * (eps[0] + eps[1] + eps[2]);
    // det Cₚ⁻¹ is the square of the plastic volume ratio's inverse.
    let volume = || -0.5 * libm::log(det3(&plastic_stretch(committed)));
    let ret = volume_return(j2, &mut state, Measure::Original, volume, &mut trial, &mut pressure)?;
    let global = ret.map(|r| ConeReturn { normal: voigt(&spectral(&q, [r.normal[0], r.normal[1], r.normal[2]])), ..r });
    let tau = voigt(&spectral(&q, [trial[0] + pressure, trial[1] + pressure, trial[2] + pressure]));
    let tangent = spatial(&j2.cone_tangent(global.as_ref()), &l, &q, &tau);
    if ret.is_some() {
        // The elastic strain the returned stress leaves: s/2G + p/3K.
        let mean = pressure / (3.0 * j2.bulk);
        let be = spectral(&q, std::array::from_fn(|a| libm::exp(2.0 * (trial[a] / (2.0 * j2.shear) + mean))));
        store_elastic_stretch(f, &be, state.plastic_strain, updated)?;
    }
    Ok(Response { stress: tau, tangent })
}

/// The spatial tangent of L_v τ from the return's `d` in the logarithmic strain (the module docs),
/// the principal frame `l`, `q` and the stress `tau`.
fn spatial(d: &Tangent, l: &[f64; 3], q: &Mat3, tau: &[f64; 6]) -> Tangent {
    // θ_AB of the logarithm's derivative.
    let theta: Mat3 = std::array::from_fn(|a| std::array::from_fn(|bb| if a == bb { 1.0 } else { log_ratio_theta(l[a], l[bb]) }));
    let tau_m = tensor(tau);
    let qt = transpose(q);
    let mut c: Tangent = [[0.0; 6]; 6];
    for (col, &(i, j)) in crate::constitutive::PAIRS.iter().enumerate() {
        // The unit rate of deformation of this column (engineering shear 1: d_ij = d_ji = ½).
        let mut dm = [[0.0; 3]; 3];
        let half = if i == j { 1.0 } else { 0.5 };
        dm[i][j] = half;
        dm[j][i] = half;
        let mut dp = mul(&mul(&qt, &dm), q);
        for a in 0..3 {
            for bb in 0..3 {
                dp[a][bb] *= theta[a][bb];
            }
        }
        let de = voigt(&mul(&mul(q, &dp), &qt));
        let de = [de[0], de[1], de[2], 2.0 * de[3], 2.0 * de[4], 2.0 * de[5]];
        let spin = voigt(&{
            let (x, y) = (mul(&dm, &tau_m), mul(&tau_m, &dm));
            std::array::from_fn(|r| std::array::from_fn(|s| x[r][s] + y[r][s]))
        });
        for row in 0..6 {
            c[row][col] = (0..6).map(|k| d[row][k] * de[k]).sum::<f64>() - spin[row];
        }
    }
    c
}

/// U′(J) and U″(J) of the Hencky volumetric energy K/2 (ln J)² (finite strain), or of
/// K/2 (J − 1)² for the dilatation J = 1 + tr ε of small strain.
pub fn volumetric(j2: &J2, j: f64, small: bool) -> Option<(f64, f64)> {
    if !(j > 0.0 && j.is_finite()) {
        return None;
    }
    let k = j2.bulk;
    Some(if small { (k * (j - 1.0), k) } else { (k * libm::log(j) / j, k * (1.0 - libm::log(j)) / (j * j)) })
}

/// Where back stress `k` starts in the history.
fn back_stress(k: usize) -> usize {
    if k == 0 { 6 } else { HISTORY + 6 * (k - 1) }
}

/// [`small`] of a Chaboche material, from its elastic trial strain.
fn small_combined(j2: &J2, c: &Chaboche, elastic: &[f64; 6], committed: &[f64], updated: &mut [f64], bulk: bool) -> Result<Response> {
    let backs: Backs = std::array::from_fn(|k| std::array::from_fn(|i| if k < c.count() { value(committed, back_stress(k) + i) } else { 0.0 }));
    let before = value(committed, PLASTIC_STRAIN);
    let r = c.update(j2.shear, &trial_deviator(j2, elastic), &backs, before)?;
    let (mut stress, mut tangent) = (r.stress, r.tangent);
    if bulk {
        let p = j2.bulk * (elastic[0] + elastic[1] + elastic[2]);
        for (s, row) in stress.iter_mut().zip(tangent.iter_mut()).take(3) {
            *s += p;
            for t in row.iter_mut().take(3) {
                *t += j2.bulk;
            }
        }
    }
    if let Some((step, normal, moved)) = r.flow {
        let dg = (1.5f64).sqrt() * step;
        for (k, slot) in updated.iter_mut().take(6).enumerate() {
            *slot = value(committed, k) + dg * normal[k] * if k < 3 { 1.0 } else { 2.0 };
        }
        for (k, back) in moved.iter().enumerate().take(c.count()) {
            for (slot, b) in updated.iter_mut().skip(back_stress(k)).zip(back) {
                *slot = *b;
            }
        }
        if let Some(slot) = updated.get_mut(PLASTIC_STRAIN) {
            *slot = before + step;
        }
    }
    Ok(Response { stress, tangent })
}

/// Small strain: the stress and the consistent tangent at total (mechanical) strain `strain`
/// (engineering shears), from the history `committed` (written, updated, to `updated`); with
/// `bulk` false only the deviatoric part (what a mixed element takes).
pub fn small(j2: &J2, strain: &[f64; 6], temperature: Option<f64>, committed: &[f64], updated: &mut [f64], bulk: bool) -> Result<Response> {
    let elastic: [f64; 6] = std::array::from_fn(|k| strain[k] - value(committed, k));
    if let Some(hill) = j2.hill() {
        let r = hill.update(j2.shear, j2.bulk, &elastic, value(committed, PLASTIC_STRAIN))?;
        let (mut stress, mut tangent) = (r.stress, r.tangent);
        if !bulk {
            // The flow keeps the volume, so the pressure is elastic.
            let p = j2.bulk * (elastic[0] + elastic[1] + elastic[2]);
            for k in 0..3 {
                stress[k] -= p;
                for c in tangent[k].iter_mut().take(3) {
                    *c -= j2.bulk;
                }
            }
        }
        if let Some((strain, equivalent)) = r.flow {
            for (k, slot) in updated.iter_mut().take(6).enumerate() {
                *slot = value(committed, k) + strain[k];
            }
            if let Some(slot) = updated.get_mut(PLASTIC_STRAIN) {
                *slot = value(committed, PLASTIC_STRAIN) + equivalent;
            }
        }
        return Ok(Response { stress, tangent });
    }
    if let Some(c) = j2.chaboche() {
        return small_combined(j2, c, &elastic, committed, updated, bulk);
    }
    let mut state = start(j2, committed, temperature);
    let mut stress = trial_deviator(j2, &elastic);
    if j2.is_pressure_dependent() {
        if !bulk {
            return Err(Error::NotSupported("the deviatoric part alone of a pressure-dependent plastic material (hybrid elements)".into()));
        }
        if let Some(m) = j2.mohr() {
            let e = elastic;
            let principal = symmetric_eigen(&tensor(&[e[0], e[1], e[2], 0.5 * e[3], 0.5 * e[4], 0.5 * e[5]]));
            let (l, q) = principal.ok_or_else(|| Error::Degenerate("the principal strains of a plastic material point did not converge".into()))?;
            let (stress, tangent, flow) = m.respond(j2.shear, j2.bulk, &l, &q)?;
            if let Some(flow) = flow {
                let global = voigt(&spectral(&q, flow));
                for (k, slot) in updated.iter_mut().take(6).enumerate() {
                    *slot = value(committed, k) + global[k] * if k < 3 { 1.0 } else { 2.0 };
                }
                if let Some(slot) = updated.get_mut(PLASTIC_STRAIN) {
                    *slot = state.plastic_strain + equivalent(&flow);
                }
            }
            return Ok(Response { stress, tangent });
        }
        let mut pressure = j2.bulk * (elastic[0] + elastic[1] + elastic[2]);
        let volume = || value(committed, 0) + value(committed, 1) + value(committed, 2);
        let ret = volume_return(j2, &mut state, Measure::Small, volume, &mut stress, &mut pressure)?;
        if let Some(r) = &ret {
            let dg = (1.5f64).sqrt() * r.plastic_strain;
            for (k, slot) in updated.iter_mut().take(6).enumerate() {
                *slot = value(committed, k) + if k < 3 { dg * r.normal[k] + r.volume / 3.0 } else { 2.0 * dg * r.normal[k] };
            }
            if let Some(slot) = updated.get_mut(PLASTIC_STRAIN) {
                *slot = state.plastic_strain;
            }
        }
        for s in stress.iter_mut().take(3) {
            *s += pressure;
        }
        return Ok(Response { stress, tangent: j2.cone_tangent(ret.as_ref()) });
    }
    let ret = j2.radial_return(&mut state, &mut stress, 0.0);
    if bulk {
        let p = j2.bulk * (elastic[0] + elastic[1] + elastic[2]);
        for s in stress.iter_mut().take(3) {
            *s += p;
        }
    }
    let tangent = j2.tangent(ret.as_ref(), bulk).ok_or_else(singular)?;
    if let Some(r) = ret {
        let dg = (1.5f64).sqrt() * r.plastic_strain;
        for (k, slot) in updated.iter_mut().take(6).enumerate() {
            *slot = value(committed, k) + dg * r.normal[k] * if k < 3 { 1.0 } else { 2.0 };
        }
        for (k, slot) in updated.iter_mut().skip(6).take(6).enumerate() {
            *slot = state.back[k];
        }
        if let Some(slot) = updated.get_mut(PLASTIC_STRAIN) {
            *slot = state.plastic_strain;
        }
    }
    Ok(Response { stress, tangent })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::constitutive::{add_pressure, push_forward};
    use fieldcraft_model::{Elastic, Hardening, HardeningPoint, Plastic};

    const E: f64 = 200_000.0;
    const NU: f64 = 0.3;

    fn j2(plastic: Plastic) -> J2 {
        J2::from_model(&Elastic::Isotropic { young: E, poisson: NU }, Some(&plastic), None).unwrap()
    }

    fn bilinear(h: f64, hardening: Hardening) -> J2 {
        j2(Plastic::Bilinear { yield_stress: 250.0, hardening_modulus: h, hardening })
    }

    /// The whole finite-strain response, isochoric plus the Hencky volume.
    fn finite(m: &J2, f: &Mat3, committed: &[f64], updated: &mut [f64]) -> Response {
        let iso = finite_isochoric(m, f, None, committed, updated).unwrap();
        let j = crate::dense::det3(f);
        let (p, dp) = volumetric(m, j, false).unwrap();
        add_pressure(&iso, j, p, j * dp)
    }

    /// The pulled-back tangent C (dS = C : dE) against central differences of S along several
    /// directions of F, as `constitutive::tests::check_tangent` does, from fixed history.
    fn check_finite_tangent(m: &J2, f: &Mat3, committed: &[f64]) -> f64 {
        tangent_error(&|f, c, u| finite(m, f, c, u), f, committed)
    }

    /// [`check_finite_tangent`] of any response.
    fn tangent_error(response: &dyn Fn(&Mat3, &[f64], &mut [f64]) -> Response, f: &Mat3, committed: &[f64]) -> f64 {
        let mut scratch = vec![0.0; HISTORY];
        let r = response(f, committed, &mut scratch);
        // A non-finite stress or tangent agrees with nothing.
        if !r.stress.iter().chain(r.tangent.iter().flatten()).all(|v| v.is_finite()) {
            return f64::INFINITY;
        }
        let (inv, _) = inverse3(f).unwrap();
        let t = push_forward(&inv);
        let back: Tangent =
            std::array::from_fn(|a| std::array::from_fn(|b| (0..6).map(|k| (0..6).map(|l| t[a][k] * r.tangent[k][l] * t[b][l]).sum::<f64>()).sum()));
        let scale = back.iter().flatten().fold(0.0f64, |a, v| a.max(v.abs()));
        let h = 1e-7;
        let mut worst: f64 = 0.0;
        for k in 0..9 {
            let mut df = [[0.0; 3]; 3];
            df[k / 3][k % 3] = 1.0;
            df[(k + 1) % 3][(k + 2) % 3] += 0.3;
            let at = |s: f64| {
                let fp: Mat3 = std::array::from_fn(|i| std::array::from_fn(|j| f[i][j] + s * df[i][j]));
                let mut scratch = vec![0.0; HISTORY];
                let tau = response(&fp, committed, &mut scratch).stress;
                crate::rotation::rotate(&inverse3(&fp).unwrap().0, &tau)
            };
            let (sp, sm) = (at(h), at(-h));
            let ftdf = mul(&transpose(f), &df);
            let de = [ftdf[0][0], ftdf[1][1], ftdf[2][2], ftdf[0][1] + ftdf[1][0], ftdf[0][2] + ftdf[2][0], ftdf[1][2] + ftdf[2][1]];
            for a in 0..6 {
                let numeric = (sp[a] - sm[a]) / (2.0 * h);
                let analytic: f64 = (0..6).map(|b| back[a][b] * de[b]).sum();
                let error = (numeric - analytic).abs() / scale;
                // A NaN is not an error of zero: it is no agreement at all.
                if !error.is_finite() {
                    return f64::INFINITY;
                }
                worst = worst.max(error);
            }
        }
        worst
    }

    #[test]
    fn finite_strain_tangent_is_consistent_elastic_and_plastic() {
        let deformations: [Mat3; 3] = [
            [[1.02, 0.015, -0.005], [-0.01, 0.99, 0.02], [0.007, -0.012, 1.005]],
            // Large: well into plasticity.
            [[1.3, 0.15, -0.05], [-0.1, 0.85, 0.2], [0.07, -0.12, 1.05]],
            // Uniaxial (two equal principal stretches).
            [[1.2, 0.0, 0.0], [0.0, 0.92, 0.0], [0.0, 0.0, 0.92]],
        ];
        let tables = Plastic::Table { points: vec![HardeningPoint { strain: 0.0, stress: 250.0 }, HardeningPoint { strain: 0.5, stress: 600.0 }] };
        let jc = Plastic::JohnsonCook {
            a: 350.0,
            b: 275.0,
            n: 0.36,
            c: 0.0,
            m: 1.0,
            reference_strain_rate: 1.0,
            room_temperature: 293.0,
            melt_temperature: 1356.0,
            specific_heat: None,
            taylor_quinney: 0.9,
        };
        // A plastic history to start from: a prior stretch committed.
        let mut prior = vec![0.0; HISTORY];
        finite(&bilinear(2000.0, Hardening::Isotropic), &[[1.1, 0.02, 0.0], [0.0, 0.95, 0.03], [0.0, 0.0, 0.96]], &[0.0; HISTORY], &mut prior);
        assert!(prior[PLASTIC_STRAIN] > 0.0);
        for m in [bilinear(2000.0, Hardening::Isotropic), bilinear(0.0, Hardening::Isotropic), j2(tables), j2(jc)] {
            for f in &deformations {
                for committed in [&[0.0; HISTORY][..], &prior[..]] {
                    let worst = check_finite_tangent(&m, f, committed);
                    assert!(worst < 1e-7, "{:?} at {f:?}: {worst}", m.flow);
                }
            }
        }
    }

    fn cone(dilation_angle: Option<f64>, hardening_modulus: f64) -> J2 {
        j2(Plastic::DruckerPrager {
            cohesion: 200.0,
            friction_angle: 30.0,
            dilation_angle,
            hardening_modulus,
            cone: fieldcraft_model::Cone::Compression,
        })
    }

    /// Mohr–Coulomb's tangent against differences of the stress, at finite and at small strain, through every part
    /// of the pyramid: with associated flow it is consistent, but for the share of the elastic stiffness it keeps.
    #[test]
    fn mohr_coulomb_tangents_are_consistent() {
        let pyramid = |friction_angle, dilation_angle| j2(Plastic::MohrCoulomb { cohesion: 250.0, friction_angle, dilation_angle });
        for m in [pyramid(30.0, None), pyramid(0.0, None)] {
            let whole = |f: &Mat3, c: &[f64], u: &mut [f64]| finite_cone(&m, f, c, u).unwrap();
            let mut prior = vec![0.0; HISTORY];
            whole(&[[1.02, 0.02, 0.0], [0.0, 0.95, 0.01], [0.0, 0.0, 1.0]], &[0.0; HISTORY], &mut prior);
            assert!(prior[PLASTIC_STRAIN] > 0.0);
            for f in [
                [[1.0001, 0.0002, 0.0], [0.0, 0.9999, 0.0], [0.0, 0.0, 1.0]],
                [[1.02, 0.01, 0.0], [0.0, 1.0, 0.005], [0.0, 0.0, 0.975]],
                [[0.7, 0.15, -0.05], [-0.1, 1.05, 0.2], [0.07, -0.12, 1.1]],
                [[1.1, 0.02, 0.0], [0.01, 0.97, 0.005], [0.0, 0.0, 0.968]],
                [[1.05, 0.02, 0.0], [0.01, 1.045, 0.005], [0.0, 0.0, 0.8]],
            ] {
                for committed in [&[0.0; HISTORY][..], &prior[..]] {
                    let worst = tangent_error(&whole, &f, committed);
                    assert!(worst < 0.01, "{f:?}: {worst}");
                }
            }
            // The history keeps what the stress leaves: the same strain again changes nothing.
            let f = [[0.7, 0.15, -0.05], [-0.1, 1.05, 0.2], [0.07, -0.12, 1.1]];
            let (mut first, mut second) = (vec![0.0; HISTORY], vec![0.0; HISTORY]);
            let a = whole(&f, &[0.0; HISTORY], &mut first);
            let b = whole(&f, &first, &mut second);
            let e = [0.02, -0.031, 0.004, 0.03, -0.01, 0.006];
            // An elastic point leaves its history as it was handed.
            let mut third = [0.0; HISTORY];
            let c = small(&m, &e, None, &[0.0; HISTORY], &mut third, true).unwrap();
            let mut fourth = third;
            let d = small(&m, &e, None, &third, &mut fourth, true).unwrap();
            for k in 0..6 {
                assert!((a.stress[k] - b.stress[k]).abs() < 1e-9 * E && (c.stress[k] - d.stress[k]).abs() < 1e-9 * E, "{k}");
                let h = 1e-8;
                let at = |h: f64| {
                    let mut e = e;
                    e[k] += h;
                    small(&m, &e, None, &[0.0; HISTORY], &mut [0.0; HISTORY], true).unwrap().stress
                };
                let (up, down) = (at(h), at(-h));
                for i in 0..6 {
                    let slope = (up[i] - down[i]) / (2.0 * h);
                    assert!((slope - c.tangent[i][k]).abs() < 3e-3 * E, "{i} {k}: {slope} vs {}", c.tangent[i][k]);
                }
            }
            assert!((fourth[PLASTIC_STRAIN] - third[PLASTIC_STRAIN]).abs() < 1e-9 && third[PLASTIC_STRAIN] > 0.01);
            assert!(small(&m, &e, None, &[0.0; HISTORY], &mut third, false).is_err(), "it has no deviatoric part alone");
        }
    }

    /// A foam's tangent against differences of the stress, at finite and at small strain, from no history and from a
    /// plastic one: associated flow, so it is consistent.
    #[test]
    fn foam_tangents_are_consistent() {
        for plastic_poisson in [0.0, 0.3] {
            let points = [(0.0, 250.0), (0.1, 300.0), (0.3, 900.0), (0.6, 9000.0)].map(|(strain, stress)| HardeningPoint { strain, stress });
            let m = j2(Plastic::CrushableFoam { points: points.to_vec(), plastic_poisson });
            let whole = |f: &Mat3, c: &[f64], u: &mut [f64]| finite_cone(&m, f, c, u).unwrap();
            let mut prior = vec![0.0; HISTORY];
            whole(&[[0.95, 0.02, 0.0], [0.0, 0.97, 0.01], [0.0, 0.0, 0.9]], &[0.0; HISTORY], &mut prior);
            assert!(prior[PLASTIC_STRAIN] > 0.05);
            for f in [
                [[1.0001, 0.0002, 0.0], [0.0, 0.9999, 0.0], [0.0, 0.0, 1.0]],
                [[0.7, 0.15, -0.05], [-0.1, 1.05, 0.2], [0.07, -0.12, 0.9]],
                [[0.82, 0.0, 0.0], [0.0, 0.82, 0.0], [0.0, 0.0, 0.82]],
                [[1.1, 0.02, 0.0], [0.01, 1.07, 0.005], [0.0, 0.0, 1.05]],
            ] {
                for committed in [&[0.0; HISTORY][..], &prior[..]] {
                    let worst = tangent_error(&whole, &f, committed);
                    assert!(worst < 1e-5, "{f:?}: {worst}");
                }
            }
            let (e, mut third) = ([-0.12, -0.031, 0.004, 0.03, -0.01, 0.006], [0.0; HISTORY]);
            let c = small(&m, &e, None, &[0.0; HISTORY], &mut third, true).unwrap();
            let again = small(&m, &e, None, &third, &mut [0.0; HISTORY], true).unwrap();
            for k in 0..6 {
                assert!((c.stress[k] - again.stress[k]).abs() < 1e-9 * E, "{k}");
                let at = |h: f64| {
                    let mut e = e;
                    e[k] += h;
                    small(&m, &e, None, &[0.0; HISTORY], &mut [0.0; HISTORY], true).unwrap().stress
                };
                let (up, down) = (at(1e-7), at(-1e-7));
                for i in 0..6 {
                    let slope = (up[i] - down[i]) / 2e-7;
                    assert!((slope - c.tangent[i][k]).abs() < 1e-5 * E, "{i} {k}: {slope} vs {}", c.tangent[i][k]);
                }
            }
            assert!(small(&m, &e, None, &[0.0; HISTORY], &mut third, false).is_err(), "it has no deviatoric part alone");
        }
    }

    /// A porous metal's tangent against differences of the stress, at finite and at small strain, as its pores grow, close and
    /// neither: the symmetric part of one that is nearly so.
    #[test]
    fn porous_tangents_are_consistent() {
        let points = [(0.0, 250.0), (0.5, 600.0)].map(|(strain, stress)| HardeningPoint { strain, stress });
        for initial_porosity in [0.01, 0.05] {
            let m = j2(Plastic::Gurson { points: points.to_vec(), initial_porosity, q1: 1.5, q2: 1.0, q3: None });
            let whole = |f: &Mat3, c: &[f64], u: &mut [f64]| finite_cone(&m, f, c, u).unwrap();
            let mut prior = vec![0.0; HISTORY];
            whole(&[[1.03, 0.02, 0.0], [0.0, 0.99, 0.01], [0.0, 0.0, 0.99]], &[0.0; HISTORY], &mut prior);
            assert!(prior[PLASTIC_STRAIN] > 0.01);
            for f in [
                [[1.0001, 0.0002, 0.0], [0.0, 0.9999, 0.0], [0.0, 0.0, 1.0]],
                [[1.04, 0.015, -0.005], [-0.01, 0.985, 0.02], [0.007, -0.012, 0.99]],
                [[1.004, 0.001, 0.0], [0.0, 1.003, 0.002], [0.0, 0.0, 1.005]],
                [[0.998, 0.004, 0.0], [0.0, 0.997, 0.002], [0.0, 0.0, 0.999]],
            ] {
                for committed in [&[0.0; HISTORY][..], &prior[..]] {
                    let worst = tangent_error(&whole, &f, committed);
                    assert!(worst < 0.03, "{f:?}: {worst}");
                }
            }
            // The history keeps what the stress leaves: the same strain again changes nothing.
            let f = [[1.04, 0.015, -0.005], [-0.01, 0.985, 0.02], [0.007, -0.012, 0.99]];
            let (mut first, mut second) = (vec![0.0; HISTORY], vec![0.0; HISTORY]);
            let a = whole(&f, &[0.0; HISTORY], &mut first);
            let b = whole(&f, &first, &mut second);
            let (e, mut third) = ([0.02, -0.008, -0.007, 0.01, -0.01, 0.006], [0.0; HISTORY]);
            let c = small(&m, &e, None, &[0.0; HISTORY], &mut third, true).unwrap();
            let d = small(&m, &e, None, &third, &mut [0.0; HISTORY], true).unwrap();
            for k in 0..6 {
                assert!((a.stress[k] - b.stress[k]).abs() < 1e-9 * E && (c.stress[k] - d.stress[k]).abs() < 1e-9 * E, "{k}");
                let at = |h: f64| {
                    let mut e = e;
                    e[k] += h;
                    small(&m, &e, None, &[0.0; HISTORY], &mut [0.0; HISTORY], true).unwrap().stress
                };
                let (up, down) = (at(1e-7), at(-1e-7));
                for i in 0..6 {
                    let slope = (up[i] - down[i]) / 2e-7;
                    assert!((slope - c.tangent[i][k]).abs() < 0.03 * E, "{i} {k}: {slope} vs {}", c.tangent[i][k]);
                }
            }
            assert!(small(&m, &e, None, &[0.0; HISTORY], &mut third, false).is_err(), "it has no deviatoric part alone");
        }
    }

    /// A clay's tangent against differences of the stress, at finite strain, from no history and from a packed one, as it packs
    /// and shears: the symmetric part of one that is nearly so (the part left out is up to 6.5 % here). The same strain again changes nothing.
    #[test]
    fn clay_tangents_are_consistent() {
        let (critical_slope, preconsolidation) = (1.2, E / 200.0);
        let m = j2(Plastic::CamClay {
            critical_slope,
            preconsolidation,
            tensile_strength: 0.05 * preconsolidation,
            compression_index: 0.2,
            swelling_index: 0.05,
            void_ratio: 1.0,
        });
        let whole = |f: &Mat3, c: &[f64], u: &mut [f64]| finite_cone(&m, f, c, u).unwrap();
        let mut prior = vec![0.0; HISTORY];
        whole(&[[0.97, 0.01, 0.0], [0.0, 0.99, 0.0], [0.0, 0.0, 0.99]], &[0.0; HISTORY], &mut prior);
        assert!(prior[PLASTIC_STRAIN] > 0.0);
        for f in [
            [[0.96, 0.012, 0.0], [0.0, 0.985, 0.002], [0.0, 0.0, 0.985]],
            [[0.965, 0.02, 0.001], [0.0, 0.985, 0.0], [0.002, 0.0, 0.99]],
            [[0.98, 0.0, 0.0], [0.0, 0.98, 0.0], [0.0, 0.0, 0.98]],
        ] {
            for committed in [&[0.0; HISTORY][..], &prior[..]] {
                let worst = tangent_error(&whole, &f, committed);
                assert!(worst < 0.07, "{f:?}: {worst}");
            }
            let (mut first, mut second) = (vec![0.0; HISTORY], vec![0.0; HISTORY]);
            let a = whole(&f, &[0.0; HISTORY], &mut first);
            let b = whole(&f, &first, &mut second);
            assert!((0..6).all(|k| (a.stress[k] - b.stress[k]).abs() < 1e-9 * E), "{:?} vs {:?}", a.stress, b.stress);
        }
    }

    /// Hill's tangent against differences of the stress, from no history and from a plastic one.
    #[test]
    fn hill_tangents_are_consistent() {
        let points = vec![HardeningPoint { strain: 0.0, stress: 250.0 }, HardeningPoint { strain: 0.5, stress: 600.0 }];
        let hill = |ratios: [f64; 6]| {
            j2(Plastic::Hill {
                points: points.clone(),
                lankford: None,
                yield_ratios: Some(ratios),
                rolling: [1.0, 2.0, 0.5],
                normal: [2.0, -1.0, 0.0],
            })
        };
        let ratios = fieldcraft_model::lankford_ratios(&[1.8, 1.4, 2.3]);
        for m in [hill(ratios), hill([1.0, 0.8, 1.2, 0.9, 1.1, 0.7])] {
            let mut prior = vec![0.0; HISTORY];
            finite(&m, &[[1.1, 0.12, 0.0], [0.0, 0.95, 0.03], [0.0, 0.0, 0.96]], &[0.0; HISTORY], &mut prior);
            assert!(prior[PLASTIC_STRAIN] > 0.0 && (prior[0] + prior[1] + prior[2]).abs() < 1e-12, "{prior:?}");
            for f in [
                [[1.0001, 0.0002, 0.0], [0.0, 0.9999, 0.0], [0.0, 0.0, 1.0]],
                [[1.3, 0.15, -0.05], [-0.1, 0.85, 0.2], [0.07, -0.12, 1.05]],
                [[1.2, 0.0, 0.0], [0.0, 0.92, 0.0], [0.0, 0.0, 0.92]],
            ] {
                for committed in [&[0.0; HISTORY][..], &prior[..]] {
                    let worst = check_finite_tangent(&m, &f, committed);
                    assert!(worst < 1e-6, "{f:?}: {worst}");
                }
            }
            // The same strain again changes nothing, and the pressure is elastic.
            let e = [0.02, -0.011, 0.004, 0.03, -0.01, 0.006];
            let (mut first, mut second) = ([0.0; HISTORY], [0.0; HISTORY]);
            let a = small(&m, &e, None, &[0.0; HISTORY], &mut first, true).unwrap();
            let b = small(&m, &e, None, &first, &mut second, true).unwrap();
            assert!((a.stress[0] + a.stress[1] + a.stress[2] - 3.0 * m.bulk * 0.013).abs() < 1e-9 * E);
            for k in 0..6 {
                assert!((a.stress[k] - b.stress[k]).abs() < 1e-9 * E, "{:?} vs {:?}", a.stress, b.stress);
            }
        }
        // With equal strengths it is von Mises.
        let (mises, equal) = (j2(Plastic::Table { points: points.clone() }), hill([1.0; 6]));
        for committed in [[0.0; HISTORY], std::array::from_fn(|k| if k == PLASTIC_STRAIN { 0.01 } else { 0.0 })] {
            let e = [0.02, -0.011, 0.004, 0.03, -0.01, 0.006];
            let (mut u, mut v) = (committed, committed);
            let a = small(&mises, &e, None, &committed, &mut u, true).unwrap();
            let b = small(&equal, &e, None, &committed, &mut v, true).unwrap();
            for k in 0..6 {
                assert!((a.stress[k] - b.stress[k]).abs() < 1e-9 * E, "{:?} vs {:?}", a.stress, b.stress);
                for l in 0..6 {
                    assert!((a.tangent[k][l] - b.tangent[k][l]).abs() < 1e-7 * E, "{k} {l}");
                }
            }
            for k in 0..HISTORY {
                assert!((u[k] - v[k]).abs() < 1e-12, "{u:?} vs {v:?}");
            }
        }
    }

    /// A Chaboche material of one linear back stress is bilinear kinematic hardening, its history longer by its
    /// other back stresses, and its tangent is consistent at finite strain where the back stresses do not recover.
    #[test]
    fn chaboche_without_recovery_is_kinematic_hardening() {
        let back = |modulus| fieldcraft_model::BackStress { modulus, recovery: 0.0 };
        let of = |back_stresses| j2(Plastic::Chaboche { yield_stress: 250.0, saturation: 0.0, rate: 0.0, back_stresses });
        let linear = bilinear(10_000.0, Hardening::Kinematic);
        for (m, len) in [(of(vec![back(10_000.0)]), 13), (of(vec![back(7000.0), back(2000.0), back(1000.0)]), 25)] {
            assert_eq!(history_len(&m), len);
            let f = [[1.1, 0.12, 0.0], [0.0, 0.95, 0.03], [0.0, 0.0, 0.96]];
            let g = [[1.02, -0.1, 0.05], [0.0, 1.01, 0.0], [0.0, 0.04, 0.99]];
            let (mut u, mut v) = (vec![0.0; HISTORY], vec![0.0; len]);
            finite(&linear, &f, &[0.0; HISTORY], &mut u);
            finite(&m, &f, &vec![0.0; len], &mut v);
            let (mut u2, mut v2) = (u.clone(), v.clone());
            let (a, b) = (finite(&linear, &g, &u, &mut u2), finite(&m, &g, &v, &mut v2));
            for k in 0..6 {
                assert!((a.stress[k] - b.stress[k]).abs() < 1e-8 * E, "{:?} vs {:?}", a.stress, b.stress);
                for l in 0..6 {
                    assert!((a.tangent[k][l] - b.tangent[k][l]).abs() < 1e-7 * E, "{k} {l}");
                }
                let sum: f64 = v2[6 + k] + v2.iter().skip(HISTORY + k).step_by(6).sum::<f64>();
                assert!((u2[k] - v2[k]).abs() < 1e-10 && (u2[6 + k] - sum).abs() < 1e-8 * E, "{u2:?} vs {v2:?}");
            }
            assert!(u2[PLASTIC_STRAIN] > u[PLASTIC_STRAIN] && (u2[PLASTIC_STRAIN] - v2[PLASTIC_STRAIN]).abs() < 1e-10);
            let worst = check_finite_tangent(&m, &g, &v);
            assert!(worst < 1e-6, "{worst}");
        }
    }

    /// The cone's response is whole, not split: its tangent against differences of the stress. With
    /// associated flow it is consistent; without, it is the symmetric part of the consistent one.
    #[test]
    fn cone_tangents_are_consistent_in_small_strain() {
        let strains = [
            [-0.01, 0.002, -0.001, 0.004, -0.003, 0.006],
            [0.004, -0.001, -0.002, 0.001, 0.0, 0.002],
            // To the apex.
            [0.01, 0.012, 0.009, 0.002, 0.0, 0.001],
        ];
        let mut apexes = 0;
        for (dilation, h) in [(None, 2000.0), (None, 0.0), (Some(5.0), 1000.0)] {
            let m = cone(dilation, h);
            let mut prior = [0.0; HISTORY];
            small(&m, &[-0.008, 0.003, 0.001, 0.002, 0.0, 0.0], None, &[0.0; HISTORY], &mut prior, true).unwrap();
            assert!(prior[PLASTIC_STRAIN] > 0.0 && prior[0] + prior[1] + prior[2] > 0.0, "it swells: {prior:?}");
            for e in &strains {
                for committed in [&[0.0; HISTORY], &prior] {
                    let at = |k: usize, by: f64| {
                        let mut e = *e;
                        e[k] += by;
                        small(&m, &e, None, committed, &mut [0.0; HISTORY], true).unwrap().stress
                    };
                    let d = small(&m, e, None, committed, &mut [0.0; HISTORY], true).unwrap();
                    apexes += usize::from(d.stress[3] == 0.0);
                    let step = 1e-7;
                    let columns: [[f64; 6]; 6] = std::array::from_fn(|k| {
                        let (up, down) = (at(k, step), at(k, -step));
                        std::array::from_fn(|r| (up[r] - down[r]) / (2.0 * step))
                    });
                    for a in 0..6 {
                        for b in 0..6 {
                            // Only the cone's flow is associated: the apex moves with the shear alone.
                            let numeric = 0.5 * (columns[b][a] + columns[a][b]);
                            assert!((d.tangent[a][b] - numeric).abs() < 1e-6 * E, "{e:?} [{a}][{b}]: {} vs {numeric}", d.tangent[a][b]);
                            if dilation.is_none() && d.stress[3] != 0.0 {
                                assert!((columns[b][a] - columns[a][b]).abs() < 1e-6 * E, "symmetric");
                            }
                        }
                    }
                }
            }
        }
        assert!(apexes >= 6, "{apexes}");
        // Mixed elements ask for the deviator alone.
        assert!(small(&cone(None, 0.0), &strains[0], None, &[0.0; HISTORY], &mut [0.0; HISTORY], false).is_err());
        assert!(finite_isochoric(&cone(None, 0.0), &IDENTITY, None, &[0.0; HISTORY], &mut [0.0; HISTORY]).is_err());
    }

    #[test]
    fn cone_tangent_is_consistent_at_finite_strain() {
        let m = cone(None, 2000.0);
        let whole = |f: &Mat3, committed: &[f64], updated: &mut [f64]| finite_cone(&m, f, committed, updated).unwrap();
        let mut prior = vec![0.0; HISTORY];
        whole(&[[0.9, 0.02, 0.0], [0.0, 1.03, 0.03], [0.0, 0.0, 1.02]], &[0.0; HISTORY], &mut prior);
        assert!(prior[PLASTIC_STRAIN] > 0.0);
        for f in [
            [[1.02, 0.015, -0.005], [-0.01, 0.99, 0.02], [0.007, -0.012, 1.005]],
            [[0.7, 0.15, -0.05], [-0.1, 1.05, 0.2], [0.07, -0.12, 1.1]],
            [[0.8, 0.0, 0.0], [0.0, 1.04, 0.0], [0.0, 0.0, 1.04]],
        ] {
            for committed in [&[0.0; HISTORY][..], &prior[..]] {
                let worst = tangent_error(&whole, &f, committed);
                assert!(worst < 1e-7, "{f:?}: {worst}");
            }
        }
        // The history keeps what the stress leaves: the same F again changes nothing.
        let f = [[0.7, 0.15, -0.05], [-0.1, 1.05, 0.2], [0.07, -0.12, 1.1]];
        let (mut first, mut second) = (vec![0.0; HISTORY], vec![0.0; HISTORY]);
        let a = whole(&f, &[0.0; HISTORY], &mut first);
        let b = whole(&f, &first, &mut second);
        for k in 0..6 {
            assert!((a.stress[k] - b.stress[k]).abs() < 1e-9 * E, "{:?} vs {:?}", a.stress, b.stress);
        }
        assert!((second[PLASTIC_STRAIN] - first[PLASTIC_STRAIN]).abs() < 1e-9);
    }

    #[test]
    fn finite_strain_tangent_is_symmetric_and_elastic_at_rest() {
        let m = bilinear(2000.0, Hardening::Isotropic);
        let mut scratch = vec![0.0; HISTORY];
        let r = finite(&m, &[[1.3, 0.15, -0.05], [-0.1, 0.85, 0.2], [0.07, -0.12, 1.05]], &[0.0; HISTORY], &mut scratch);
        for a in 0..6 {
            for b in 0..6 {
                assert!((r.tangent[a][b] - r.tangent[b][a]).abs() < 1e-9 * E, "{a} {b}");
            }
        }
        let rest = finite(&m, &IDENTITY, &[0.0; HISTORY], &mut scratch);
        let d = crate::material::isotropic(E, NU).unwrap();
        for a in 0..6 {
            for b in 0..6 {
                assert!((rest.tangent[a][b] - d[a][b]).abs() < 1e-9 * E);
            }
        }
        assert!(rest.stress.iter().all(|v| *v == 0.0));
    }

    #[test]
    fn finite_kinematic_tangent_with_noncoaxial_history_and_repeated_stretches() {
        let m = bilinear(2000.0, Hardening::Kinematic);
        let mut prior = [0.0; HISTORY];
        finite(&m, &[[1.1, 0.12, 0.0], [0.0, 0.95, 0.03], [0.0, 0.0, 0.96]], &[0.0; HISTORY], &mut prior);
        assert!(prior[PLASTIC_STRAIN] > 0.0 && prior[9].abs() > 1.0);
        for f in [
            IDENTITY,
            [[1.0001, 0.0002, 0.0], [0.0, 0.9999, 0.0], [0.0, 0.0, 1.0]],
            [[1.3, 0.15, -0.05], [-0.1, 0.85, 0.2], [0.07, -0.12, 1.05]],
            [[1.2, 0.0, 0.0], [0.0, 0.92, 0.0], [0.0, 0.0, 0.92]],
            [[1.0, 5.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        ] {
            for committed in [&[0.0; HISTORY][..], &prior[..]] {
                let worst = check_finite_tangent(&m, &f, committed);
                assert!(worst < 1e-7, "{f:?}, {committed:?}: {worst}");
                let r = finite(&m, &f, committed, &mut [0.0; HISTORY]);
                for a in 0..6 {
                    for b in 0..6 {
                        assert!((r.tangent[a][b] - r.tangent[b][a]).abs() < 1e-9 * E);
                    }
                }
            }
        }
    }

    #[test]
    fn finite_kinematic_is_objective_and_rejects_invalid_input_atomically() {
        let m = bilinear(2000.0, Hardening::Kinematic);
        let f = [[1.3, 0.15, -0.05], [-0.1, 0.85, 0.2], [0.07, -0.12, 1.05]];
        let mut history = [0.0; HISTORY];
        finite(&m, &f, &[0.0; HISTORY], &mut history);
        let rotation = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        let mut u = history;
        let mut v = history;
        let a = finite(&m, &f, &history, &mut u);
        let b = finite(&m, &mul(&rotation, &f), &history, &mut v);
        let expected = crate::rotation::rotate(&rotation, &a.stress);
        let tangent = crate::constitutive::sandwich(&push_forward(&rotation), &a.tangent);
        for k in 0..6 {
            assert!((b.stress[k] - expected[k]).abs() < 1e-10 * E);
            for l in 0..6 {
                assert!((b.tangent[k][l] - tangent[k][l]).abs() < 1e-10 * E);
            }
        }
        for k in 0..HISTORY {
            assert!((u[k] - v[k]).abs() < 1e-12);
        }
        for bad in [
            [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            [[0.0; 3]; 3],
            [[f64::NAN; 3]; 3],
            [[1e200; 3]; 3],
            // Positive determinant, but the logarithm's derivatives overflow after the return.
            [[1e-150, 0.0, 0.0], [0.0, 1e75, 0.0], [0.0, 0.0, 1e75]],
        ] {
            let mut updated = history;
            assert!(finite_isochoric(&m, &bad, None, &history, &mut updated).is_err());
            assert_eq!(updated, history);
        }
    }

    #[test]
    fn logarithmic_elastic_limit_and_simple_shear_match_closed_forms() {
        let m = j2(Plastic::Bilinear { yield_stress: 1e12, hardening_modulus: 2000.0, hardening: Hardening::Kinematic });
        let rest = finite(&m, &IDENTITY, &[0.0; HISTORY], &mut [0.0; HISTORY]);
        assert_eq!(rest.stress, [0.0; 6]);
        let linear = crate::material::isotropic(E, NU).unwrap();
        for a in 0..6 {
            for b in 0..6 {
                assert!((rest.tangent[a][b] - linear[a][b]).abs() < 1e-12 * E);
            }
        }
        // Hencky elasticity: E = ½ log(FᵀF), τ = 2G log(V), J = 1.
        for gamma in [1e-8, 0.1, 1.0, 3.0, 5.0] {
            let f = [[1.0, gamma, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
            let mut history = [0.0; HISTORY];
            let r = finite(&m, &f, &[0.0; HISTORY], &mut history);
            let exact = 4.0 * m.shear * (gamma / 2.0).asinh() / (gamma * gamma + 4.0).sqrt();
            assert!((r.stress[3] - exact).abs() < 1e-12 * E);
            assert_eq!(history, [0.0; HISTORY]);
        }
    }

    /// Itskov (2005), Trends and Applications of Mathematics to Mechanics, pp. 101–113,
    /// doi:10.1007/88-470-0354-7_10, eq. (60), Fig. 1, r = 0: the rigid-perfect-plastic
    /// simple-shear curve of additive logarithmic plasticity. H = 0 recovers that published
    /// curve; for Prager hardening, α = (2/3) H E_p adds the Hencky term as E_p → E.
    #[test]
    fn noncoaxial_shear_converges_to_itskovs_published_curve() {
        let yield_stress = 250.0;
        for hardening_modulus in [0.0, 2000.0] {
            let mut errors = Vec::new();
            for steps in [2000, 4000] {
                // Refine both limits: finite elasticity leaves an O((Y + H)/E) offset
                // from the published rigid-plastic curve, even at vanishing step size.
                let young = 2e8 * (steps as f64 / 2000.0).powi(2);
                let m = J2::from_model(
                    &fieldcraft_model::Elastic::Isotropic { young, poisson: NU },
                    Some(&Plastic::Bilinear { yield_stress, hardening_modulus, hardening: Hardening::Kinematic }),
                    None,
                )
                .unwrap();
                let mut committed = [0.0; HISTORY];
                let mut error: f64 = 0.0;
                for step in 1..=steps {
                    let gamma = 10.0 * step as f64 / steps as f64;
                    let f = [[1.0, gamma, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
                    let mut updated = committed;
                    let r = finite(&m, &f, &committed, &mut updated);
                    if step % (steps / 40) == 0 {
                        let s = gamma * gamma + 4.0;
                        let e = (gamma / 2.0).asinh();
                        let perfect = yield_stress / 3.0f64.sqrt() * 2.0 * (s + 4.0 * e * e).sqrt() / s;
                        let prager = 4.0 * hardening_modulus * e / (3.0 * s.sqrt());
                        let reference = perfect + prager;
                        error = error.max((r.stress[3] - reference).abs() / reference);
                    }
                    committed = updated;
                }
                eprintln!("Itskov shear H={hardening_modulus}, {steps} steps: max relative error {error}");
                let band = (10.0 / steps as f64).powi(2) + 2.0 * (yield_stress + hardening_modulus) / young;
                assert!(error < band, "H={hardening_modulus}, {steps} steps: {error} vs {band}");
                errors.push(error);
            }
            assert!(errors[1] < 0.6 * errors[0], "step and rigidity refinement: {errors:?}");
        }
    }

    /// Uniaxial stress along x at finite strain, from a virgin point to a logarithmic strain ε
    /// in one increment (the lateral stretch found so σ_yy = 0): the Kirchhoff stress is the
    /// small-strain curve in the logarithmic strain, τ = σ_y + E_t (ε − σ_y/E), because the
    /// exponential map integrates a proportional path exactly.
    #[test]
    fn finite_uniaxial_matches_the_logarithmic_closed_form() {
        let (y0, h) = (250.0, 2000.0);
        let m = bilinear(h, Hardening::Isotropic);
        let strain: f64 = 0.2;
        let lam = libm::exp(strain);
        let sigma = |l: f64| {
            let f = [[lam, 0.0, 0.0], [0.0, l, 0.0], [0.0, 0.0, l]];
            let mut u = vec![0.0; HISTORY];
            let r = finite(&m, &f, &[0.0; HISTORY], &mut u);
            let j = lam * l * l;
            (r.stress[0] / j, r.stress[1] / j, u)
        };
        // Secant on the lateral stretch.
        let (mut a, mut b) = (1.0, 0.9);
        for _ in 0..60 {
            let (fa, fb) = (sigma(a).1, sigma(b).1);
            if fb.abs() < 1e-11 || fb == fa {
                break;
            }
            (a, b) = (b, b - fb * (b - a) / (fb - fa));
        }
        let (sxx, _, u) = sigma(b);
        let j = lam * b * b;
        // In Kirchhoff stress τ = J σ: τ = y0 + E_t (ε − y0/E) along the log strain path.
        let et = E * h / (E + h);
        let exact = y0 + et * (strain - y0 / E);
        assert!((sxx * j - exact).abs() < 1e-8 * exact, "{} vs {exact}", sxx * j);
        assert!((u[PLASTIC_STRAIN] - (exact - y0) / h).abs() < 1e-10);
        // The plastic deformation is isochoric: det Cₚ⁻¹ = 1.
        let cp = plastic_stretch(&u);
        assert!((crate::dense::det3(&cp) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn small_strain_tangent_is_consistent_and_cyclic_kinematic_shows_bauschinger() {
        let m = bilinear(10_000.0, Hardening::Kinematic);
        let strain = [3e-3, -1e-3, 5e-4, 2e-3, -1e-3, 7e-4];
        let mut prior = vec![0.0; HISTORY];
        small(&m, &[2e-3, -1e-3, -1e-3, 0.0, 0.0, 0.0], None, &[0.0; HISTORY], &mut prior, true).unwrap();
        for committed in [&[0.0; HISTORY][..], &prior[..]] {
            let mut scratch = vec![0.0; HISTORY];
            let r = small(&m, &strain, None, committed, &mut scratch, true).unwrap();
            let h = 1e-9;
            for b in 0..6 {
                let at = |s: f64| {
                    let mut e = strain;
                    e[b] += s;
                    small(&m, &e, None, committed, &mut [0.0; HISTORY], true).unwrap().stress
                };
                let (p, q) = (at(h), at(-h));
                for a in 0..6 {
                    let numeric = (p[a] - q[a]) / (2.0 * h);
                    assert!((numeric - r.tangent[a][b]).abs() < 1e-5 * E, "{a} {b}: {numeric} vs {}", r.tangent[a][b]);
                }
            }
        }
        assert!(finite_isochoric(&m, &IDENTITY, None, &[0.0; HISTORY], &mut [0.0; HISTORY]).is_ok());
    }

    #[test]
    fn softening_steeper_than_3g_has_no_tangent() {
        let g = E / (2.0 * (1.0 + NU));
        let points = vec![HardeningPoint { strain: 0.0, stress: 250.0 }, HardeningPoint { strain: 1e-4, stress: 250.0 - 4.0 * g * 1e-4 }];
        let m = j2(Plastic::Table { points });
        let r = small(&m, &[5e-3, -2.5e-3, -2.5e-3, 0.0, 0.0, 0.0], None, &[0.0; HISTORY], &mut [0.0; HISTORY], true);
        assert!(matches!(r, Err(Error::Degenerate(_))), "{r:?}");
    }
}
