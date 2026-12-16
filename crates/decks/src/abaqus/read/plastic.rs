//! Rate-independent `*PLASTIC` data, the forms the Abaqus writer emits.
//!
//! Syntax: Dassault Systemes, *Abaqus Keywords Reference Guide*, the `*PLASTIC` entry (each data
//! line is a yield stress, then the equivalent plastic strain it applies at, then optional
//! temperature and field-variable columns; `HARDENING=ISOTROPIC` is the default), and the
//! *Abaqus Analysis User's Guide*, "Classical metal plasticity" (isotropic hardening interpolates
//! the table linearly and holds the last yield stress beyond its end; linear kinematic hardening
//! takes the yield stress at zero plastic strain and at one later plastic strain).
//!
//! What is read, and why it maps as it does:
//!
//! - Isotropic hardening (no `HARDENING`, or `HARDENING=ISOTROPIC`): the lines are the model's
//!   hardening table, which follows the same law (linear between points, constant after the
//!   last), so the table passes through. One line at plastic strain 0 is perfect plasticity, the
//!   model's bilinear law with no hardening. A bilinear law the writer wrote as two lines comes
//!   back as that two-point table: the deck holds a table and nothing tells it apart.
//! - `HARDENING=KINEMATIC` with one or two lines, the first at plastic strain 0: linear
//!   kinematic hardening of modulus (σ₂ − σ₁)/ε₂ (zero for one line).
//!
//! Everything else stays unread with its reason, never guessed and never a failed read: other
//! hardening rules (`COMBINED`, `JOHNSON COOK`, `USER`, …), other parameters (`RATE`,
//! `DEPENDENCIES`, …), temperature or field-variable columns, a kinematic table of more than two
//! lines, more than [`MAX_TABLE_POINTS`] lines, and data the model refuses (a first point off
//! plastic strain 0, strains that do not increase, a yield stress that is not positive, a number
//! that does not read or is not finite).

use super::lex::{Block, canonical};
use super::{check_work, number, quantity, row_fields};
use crate::{Error, Result};
use fieldcraft_model::materials::MAX_TABLE_POINTS;
use fieldcraft_model::units::Quantity;
use fieldcraft_model::{DisplaySystem, Hardening, HardeningPoint, Plastic};

/// The plasticity of one `*PLASTIC` block in SI, or the reason it stays unread. The outer error
/// is only the host's cancellation: a block that does not map is never a failed read.
pub(super) fn read(block: &Block<'_>, units: &DisplaySystem) -> Result<std::result::Result<Plastic, String>> {
    if let Some(key) = block.params.keys().find(|k| k.as_str() != "HARDENING") {
        return Ok(Err(format!("*PLASTIC parameter {key} is not read yet")));
    }
    let hardening = match block.params.get("HARDENING") {
        None => Hardening::Isotropic,
        Some(value) => match value.as_deref().map(|v| (v, canonical(v))) {
            Some((_, rule)) if rule == "ISOTROPIC" => Hardening::Isotropic,
            Some((_, rule)) if rule == "KINEMATIC" => Hardening::Kinematic,
            Some((raw, rule)) if !rule.is_empty() => return Ok(Err(format!("*PLASTIC HARDENING={raw} is not read yet"))),
            _ => return Ok(Err("*PLASTIC HARDENING needs a value".into())),
        },
    };
    if block.rows.is_empty() {
        return Ok(Err("*PLASTIC has no data lines".into()));
    }
    let most = if hardening == Hardening::Kinematic { 2 } else { MAX_TABLE_POINTS };
    if block.rows.len() > most {
        return Ok(Err(format!("*PLASTIC with {} data lines is not read (at most {most} for this hardening)", block.rows.len())));
    }
    let mut points = Vec::with_capacity(block.rows.len());
    for (index, row) in block.rows.iter().enumerate() {
        check_work(index)?;
        match point(row.text, row.line, units) {
            Ok(p) => points.push(p),
            Err(reason) => return Ok(Err(reason)),
        }
    }
    let plastic = match (hardening, points.as_slice()) {
        (_, [only]) if only.strain == 0.0 => Plastic::Bilinear { yield_stress: only.stress, hardening_modulus: 0.0, hardening },
        (Hardening::Kinematic, [first, second]) if first.strain == 0.0 && second.strain > 0.0 => {
            Plastic::Bilinear { yield_stress: first.stress, hardening_modulus: (second.stress - first.stress) / second.strain, hardening }
        }
        (Hardening::Kinematic, _) => {
            return Ok(Err("*PLASTIC, HARDENING=KINEMATIC needs its first line at plastic strain 0 and its second after it".into()));
        }
        (Hardening::Isotropic, _) => Plastic::Table { points },
    };
    Ok(plastic.validate().map(|()| plastic).map_err(|e| format!("*PLASTIC data: {e}")))
}

/// One data line: a yield stress (converted to SI) and its plastic strain, which is 0 when
/// omitted (an omitted data item is zero, "Input syntax rules"). A third column (temperature) or
/// more is not read.
fn point(text: &str, line: usize, units: &DisplaySystem) -> std::result::Result<HardeningPoint, String> {
    let at_line = |e: Error| match e {
        Error::Parse { message, .. } => format!("data line {line}: {message}"),
        other => format!("data line {line}: {other}"),
    };
    let f = row_fields(text, line).map_err(at_line)?;
    if f.len() > 2 {
        return Err(format!("data line {line}: *PLASTIC temperature and field-variable columns are not read yet"));
    }
    let value = |at: usize| match f.get(at).map(String::as_str) {
        None | Some("") if at > 0 => Ok(0.0),
        other => number(other.unwrap_or_default(), line).map_err(at_line),
    };
    let stress = quantity(units, Quantity::Pressure, value(0)?, line).map_err(at_line)?;
    Ok(HardeningPoint { strain: value(1)?, stress })
}
