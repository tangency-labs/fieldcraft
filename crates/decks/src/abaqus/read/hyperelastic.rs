//! Compressible `*HYPERELASTIC` data, the forms the Abaqus writer emits.
//!
//! Syntax and formulation: Dassault Systemes, *Abaqus Keywords Reference Guide*, the
//! `*HYPERELASTIC` entry (`NEO HOOKE`, `MOONEY-RIVLIN` and `YEOH` parameter flags and their
//! first data line, followed by optional temperature and field-variable columns), and the
//! *Abaqus Theory Guide*, "Hyperelastic behavior" (the decoupled polynomial strain energy with
//! initial shear modulus μ = 2(C₁₀ + C₀₁) and initial bulk modulus κ = 2/D₁).
//!
//! What is read, and why it maps as it does:
//!
//! - `NEO HOOKE`: `C10, D1` maps to `Hyperelastic::NeoHookean {}` with μ = 2 C₁₀ and κ = 2/D₁.
//! - `MOONEY-RIVLIN`: `C10, C01, D1` maps to `Hyperelastic::MooneyRivlin { c01 }` with
//!   μ = 2(C₁₀ + C₀₁) and κ = 2/D₁ (`C10 ≥ 0`, `C01 ≥ 0`, `C10 + C01 > 0`).
//! - `YEOH`: `C10, C20, C30, D1` (optional `D2` and `D3`, which must be zero) maps to
//!   `Hyperelastic::Yeoh { c20, c30 }` with μ = 2 C₁₀ and κ = 2/D₁.
//!
//! The initial shear and bulk moduli invert to the model's isotropic elastic constants:
//! E = 9 κ μ / (3 κ + μ) and ν = (3 κ − 2 μ) / (2(3 κ + μ)), evaluated through the dimensionless
//! ratio μ/κ (or κ/μ when μ > κ) and as an offset from 0.5 or −1 so extreme finite moduli do not
//! overflow intermediate products or lose precision near the Poisson's ratio limits.
//!
//! Everything else stays unread with its reason, never guessed and never a failed read: other
//! hyperelastic models (`POLYNOMIAL`, `OGDEN`, `ARRUDA-BOYCE`, `MARLOW`, `REDUCED POLYNOMIAL`,
//! `VAN DER WAALS`, …), extra or valued parameters (`TEST DATA INPUT`, `MODULI`, `N`, `POISSON`,
//! `DEPENDENCIES`, …), missing or multiple data lines, temperature or field-variable columns,
//! nonzero Yeoh `D2` or `D3`, non-positive or non-finite `D1` (incompressible), invalid constants,
//! extreme modulus ratios whose `(E, ν)` encoding loses more than half of binary64 precision,
//! and any result that fails [`Elastic`], [`Hyperelastic`] or [`Material`] validation.

use super::lex::Block;
use super::{number, quantity, row_fields};
use crate::{Error, Result};
use fieldcraft_model::units::Quantity;
use fieldcraft_model::{DisplaySystem, Elastic, Hyperelastic, Material};

/// Factor k in `(C01 - μ_back/2)/C01 ≤ k·ε/(1+ν)` (u = ε/2): branch A ≤ (48+7r)/(4(3+r))ε ≤ 4ε (r→0); branch B ≤ max(3.5·1.125, 1.75)ε = 3.9375ε.
const MOONEY_RIVLIN_C01_ROUNDING_EPS: f64 = 4.0;

/// Half of binary64's 53-bit significand (`√ε = 2⁻²⁶`, exact in binary64): leave a block unread
/// when `(μ, κ) -> (E, ν) -> (μ, κ)` loses more than half of binary64 precision near `ν = 0.5`
/// or `−1`.
const RECOVERED_MODULUS_REL_TOL: f64 = 1.0 / ((1u32 << 26) as f64);

#[derive(Clone, Copy)]
enum Kind {
    NeoHooke,
    MooneyRivlin,
    Yeoh,
}

/// The isotropic elasticity and hyperelastic law of one `*HYPERELASTIC` block in SI, or the
/// reason it stays unread. The outer error is only the host's cancellation: a block that does not
/// map is never a failed read.
pub(super) fn read(block: &Block<'_>, units: &DisplaySystem) -> Result<std::result::Result<(Elastic, Hyperelastic), String>> {
    let kind = match model_kind(block) {
        Ok(kind) => kind,
        Err(reason) => return Ok(Err(reason)),
    };
    let [row] = block.rows.as_slice() else {
        let reason = if block.rows.is_empty() {
            "*HYPERELASTIC has no data lines"
        } else {
            "*HYPERELASTIC with multiple data lines (temperature- or field-dependent data) is not read yet"
        };
        return Ok(Err(reason.into()));
    };
    Ok(parse_row(kind, row.text, row.line, units))
}

fn model_kind(block: &Block<'_>) -> std::result::Result<Kind, String> {
    let supported = |k: &str| matches!(k, "NEOHOOKE" | "MOONEY-RIVLIN" | "YEOH");
    // Report an unsupported model flag (such as POLYNOMIAL or OGDEN) before parameters such as N.
    if let Some((key, _)) =
        block.params.iter().find(|(k, v)| v.is_none() && !supported(k)).or_else(|| block.params.iter().find(|(k, _)| !supported(k)))
    {
        return Err(format!("*HYPERELASTIC parameter {key} is not read yet"));
    }
    if block.params.len() != 1 {
        return Err("*HYPERELASTIC needs one of NEO HOOKE, MOONEY-RIVLIN or YEOH".into());
    }
    let Some((key, value)) = block.params.iter().next() else {
        return Err("*HYPERELASTIC needs one of NEO HOOKE, MOONEY-RIVLIN or YEOH".into());
    };
    if value.is_some() {
        return Err(format!("*HYPERELASTIC {key} is a flag and does not take a value"));
    }
    match key.as_str() {
        "NEOHOOKE" => Ok(Kind::NeoHooke),
        "MOONEY-RIVLIN" => Ok(Kind::MooneyRivlin),
        "YEOH" => Ok(Kind::Yeoh),
        _ => Err(format!("*HYPERELASTIC parameter {key} is not read yet")),
    }
}

fn parse_row(kind: Kind, text: &str, line: usize, units: &DisplaySystem) -> std::result::Result<(Elastic, Hyperelastic), String> {
    let at_line = |e: Error| match e {
        Error::Parse { message, .. } => format!("data line {line}: {message}"),
        other => format!("data line {line}: {other}"),
    };
    let f = row_fields(text, line).map_err(at_line)?;
    let max_fields = match kind {
        Kind::NeoHooke => 2,
        Kind::MooneyRivlin => 3,
        Kind::Yeoh => 6,
    };
    if f.len() > max_fields {
        return Err(format!("data line {line}: *HYPERELASTIC temperature and field-variable columns are not read yet"));
    }
    let value = |at: usize| match f.get(at).map(String::as_str) {
        None | Some("") if at > 0 => Ok(0.0),
        other => number(other.unwrap_or_default(), line).map_err(at_line),
    };
    let pressure = |raw: f64| quantity(units, Quantity::Pressure, raw, line).map_err(at_line);

    let c10_raw = value(0)?;
    let (mut hyper, shear, d1_raw) = match kind {
        Kind::NeoHooke => {
            let d1_raw = value(1)?;
            if !(c10_raw > 0.0) {
                return Err("*HYPERELASTIC C10 must be positive and finite".into());
            }
            let c10 = pressure(c10_raw)?;
            (Hyperelastic::NeoHookean {}, 2.0 * c10, d1_raw)
        }
        Kind::MooneyRivlin => {
            let c01_raw = value(1)?;
            let d1_raw = value(2)?;
            if !(c10_raw >= 0.0 && c01_raw >= 0.0 && c10_raw + c01_raw > 0.0) {
                return Err("*HYPERELASTIC Mooney-Rivlin requires C10 >= 0, C01 >= 0 and C10 + C01 > 0".into());
            }
            let c10 = pressure(c10_raw)?;
            let c01 = pressure(c01_raw)?;
            (Hyperelastic::MooneyRivlin { c01 }, 2.0 * (c10 + c01), d1_raw)
        }
        Kind::Yeoh => {
            let c20_raw = value(1)?;
            let c30_raw = value(2)?;
            let d1_raw = value(3)?;
            let d2_raw = value(4)?;
            let d3_raw = value(5)?;
            if !(c10_raw > 0.0) {
                return Err("*HYPERELASTIC C10 must be positive and finite".into());
            }
            if d2_raw != 0.0 || d3_raw != 0.0 {
                return Err("*HYPERELASTIC nonzero Yeoh D2 and D3 volumetric terms are not read yet".into());
            }
            let c10 = pressure(c10_raw)?;
            let c20 = pressure(c20_raw)?;
            let c30 = pressure(c30_raw)?;
            (Hyperelastic::Yeoh { c20, c30 }, 2.0 * c10, d1_raw)
        }
    };
    if !(d1_raw > 0.0) {
        return Err("*HYPERELASTIC D1 must be positive and finite (incompressible materials are not supported yet)".into());
    }
    let bulk_raw = 2.0 / d1_raw;
    if !bulk_raw.is_finite() {
        return Err("*HYPERELASTIC D1 gives a non-finite bulk modulus".into());
    }
    let bulk = pressure(bulk_raw)?;
    if !(shear > 0.0 && shear.is_finite() && bulk > 0.0 && bulk.is_finite()) {
        return Err("*HYPERELASTIC moduli must be positive and finite".into());
    }
    let (young, poisson) = if shear <= bulk {
        let r = shear / bulk;
        // Divide before multiplying so valid finite moduli near f64::MAX do not overflow 9 * shear,
        // and evaluate ν as an offset from 0.5 to avoid cancellation as r -> 0.
        (shear * (9.0 / (3.0 + r)), 0.5 - (1.5 * r) / (3.0 + r))
    } else {
        let s = bulk / shear;
        // Evaluate ν as an offset from -1 to avoid cancellation as s -> 0.
        (bulk * (9.0 / (3.0 * s + 1.0)), -1.0 + (4.5 * s) / (3.0 * s + 1.0))
    };
    let elastic = Elastic::Isotropic { young, poisson };
    elastic.validate().map_err(|e| format!("*HYPERELASTIC data: {e}"))?;
    let (mu_back, bulk_back) = Hyperelastic::moduli(young, poisson);
    let d1_back = 2.0 / bulk_back;
    if !(mu_back > 0.0 && mu_back.is_finite() && bulk_back > 0.0 && bulk_back.is_finite() && d1_back > 0.0 && d1_back.is_finite()) {
        return Err("*HYPERELASTIC recovered moduli are not representable as positive finite values".into());
    }
    if !((mu_back - shear).abs() / shear <= RECOVERED_MODULUS_REL_TOL && (bulk_back - bulk).abs() / bulk <= RECOVERED_MODULUS_REL_TOL) {
        return Err("*HYPERELASTIC moduli lose precision when represented as isotropic (E, ν)".into());
    }
    // Inverting (μ, κ) -> (E, ν) -> μ rounds μ by O(ε / (1 + ν)) because of cancellation in 1 + ν
    // for auxetic materials (ν near -1); clamp a Mooney-Rivlin C01 that rounds slightly above μ/2
    // (including when a tiny positive C10 rounds away in C10 + C01) within
    // MOONEY_RIVLIN_C01_ROUNDING_EPS * ε / (1 + ν) so valid inputs pass strict validation while
    // negative C10 stays rejected above.
    if let Hyperelastic::MooneyRivlin { ref mut c01 } = hyper
        && *c01 > mu_back / 2.0
        && *c01 - mu_back / 2.0 <= MOONEY_RIVLIN_C01_ROUNDING_EPS * f64::EPSILON * *c01 / (1.0 + poisson)
    {
        *c01 = mu_back / 2.0;
    }
    hyper.validate(mu_back).map_err(|e| format!("*HYPERELASTIC data: {e}"))?;
    Material { elastic: Some(elastic), hyperelastic: Some(hyper), ..Material::default() }
        .validate()
        .map_err(|e| format!("*HYPERELASTIC data: {e}"))?;
    Ok((elastic, hyper))
}
