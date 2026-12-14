//! The `results.bin` encoding as the library wrote it before format 7: a test-only writer, so the legacy reader is
//! tested against bytes it did not write. Its layout is the one [`fieldcraft_io::results::legacy`] documents.

use fieldcraft_io::codec::{self, CodecError};
use fieldcraft_io::results::legacy::MAGIC;
use fieldcraft_io::results::{MAX_STEPS, PART, SolvedRef, StoredRef};
use fieldcraft_io::{Error, Result};
use fieldcraft_solver::{Buckling, BucklingResult, FrequencyResult, Mode, Stats, StepResult};

/// The kind code of a result.
fn kind(solved: SolvedRef<'_>) -> u8 {
    match solved {
        SolvedRef::Implicit(StepResult::Static(_)) => 0,
        SolvedRef::Implicit(StepResult::Frequency(_) | StepResult::Buckling(_)) => 1,
        SolvedRef::Implicit(StepResult::Heat(_)) => 2,
        SolvedRef::Explicit(_) => 3,
        SolvedRef::Fluid(_) => 4,
        SolvedRef::Implicit(StepResult::Cavity(_)) => 5,
        SolvedRef::Implicit(StepResult::Harmonic(_)) => 6,
        SolvedRef::Implicit(StepResult::Magnetostatic(_)) => 7,
        SolvedRef::FluidFv(_) => 8,
        SolvedRef::Implicit(StepResult::Driven(_)) => 9,
    }
}

/// The payload of a result: the codec encoding of the solver's type, or of [`ModalRef`] for kind 1.
fn payload(solved: SolvedRef<'_>, out: &mut Vec<u8>) -> std::result::Result<(), CodecError> {
    match solved {
        SolvedRef::Implicit(StepResult::Static(r)) => codec::encode_into(r, out),
        SolvedRef::Implicit(StepResult::Frequency(r)) => codec::encode_into(&ModalRef::frequency(r), out),
        SolvedRef::Implicit(StepResult::Buckling(r)) => codec::encode_into(&ModalRef::buckling(r), out),
        SolvedRef::Implicit(StepResult::Heat(r)) => codec::encode_into(r, out),
        SolvedRef::Explicit(r) => codec::encode_into(r, out),
        SolvedRef::Fluid(r) => codec::encode_into(r, out),
        SolvedRef::Implicit(StepResult::Cavity(r)) => codec::encode_into(r, out),
        SolvedRef::Implicit(StepResult::Harmonic(r)) => codec::encode_into(r, out),
        SolvedRef::Implicit(StepResult::Magnetostatic(r)) => codec::encode_into(r, out),
        SolvedRef::FluidFv(r) => codec::encode_into(r, out),
        SolvedRef::Implicit(StepResult::Driven(r)) => codec::encode_into(r, out),
    }
}

/// Kind 1 as the encoding holds it: a frequency result's fields with an optional buckling field.
#[derive(serde::Serialize)]
struct ModalRef<'a> {
    step: &'a str,
    nodes: &'a [u32],
    reference_points: &'a [(String, u32)],
    modes: &'a [Mode],
    total_mass: f64,
    stats: &'a Stats,
    warnings: &'a [String],
    total_mass_axis: [f64; 3],
    center_of_mass: [f64; 3],
    total_inertia: [f64; 3],
    buckling: Option<&'a Buckling>,
}

impl<'a> ModalRef<'a> {
    fn frequency(r: &'a FrequencyResult) -> Self {
        Self {
            step: &r.step,
            nodes: &r.nodes,
            reference_points: &r.reference_points,
            modes: &r.modes,
            total_mass: r.total_mass,
            stats: &r.stats,
            warnings: &r.warnings,
            total_mass_axis: r.total_mass_axis,
            center_of_mass: r.center_of_mass,
            total_inertia: r.total_inertia,
            buckling: None,
        }
    }

    fn buckling(r: &'a BucklingResult) -> Self {
        Self {
            step: &r.step,
            nodes: &r.nodes,
            reference_points: &r.reference_points,
            modes: &r.modes,
            total_mass: 0.0,
            stats: &r.stats,
            warnings: &r.warnings,
            total_mass_axis: [0.0; 3],
            center_of_mass: [0.0; 3],
            total_inertia: [0.0; 3],
            buckling: Some(&r.found),
        }
    }
}

/// The encoding of `results` (step name and result, names unique), each result checked before it is written.
pub fn encode(results: &[(&str, StoredRef<'_>)]) -> Result<Vec<u8>> {
    if results.len() > MAX_STEPS {
        return Err(Error::Limit(format!("{PART}: at most {MAX_STEPS} steps' results")));
    }
    let mut sorted: Vec<&(&str, StoredRef<'_>)> = results.iter().collect();
    sorted.sort_by(|a, b| a.0.cmp(b.0));
    if sorted.windows(2).any(|w| w.first().map(|a| a.0) == w.get(1).map(|b| b.0)) {
        return Err(Error::Invalid(format!("{PART}: a step's result is listed twice")));
    }
    let mut out = MAGIC.to_vec();
    out.extend_from_slice(&u32::try_from(sorted.len()).unwrap_or(u32::MAX).to_le_bytes());
    for (name, stored) in sorted {
        if stored.result.step() != *name {
            return Err(Error::Invalid(format!("{PART}: the result of step `{name}` is step `{}`'s", stored.result.step())));
        }
        out.extend_from_slice(&(name.len() as u64).to_le_bytes());
        out.extend_from_slice(name.as_bytes());
        out.extend_from_slice(&stored.definition);
        out.push(kind(stored.result));
        let at = out.len();
        out.extend_from_slice(&[0; 8]);
        payload(stored.result, &mut out).map_err(|e| Error::Invalid(format!("{PART}: step `{name}`: {e}")))?;
        let len = (out.len() - at - 8) as u64;
        if let Some(slot) = out.get_mut(at..at + 8) {
            slot.copy_from_slice(&len.to_le_bytes());
        }
    }
    Ok(out)
}

/// A results part of one step whose result of `kind` is `payload` (the bytes as they are), with the current magic.
pub fn part(name: &str, kind: u8, payload: &[u8]) -> Vec<u8> {
    let mut out = MAGIC.to_vec();
    out.extend_from_slice(&1u32.to_le_bytes());
    out.extend_from_slice(&(name.len() as u64).to_le_bytes());
    out.extend_from_slice(name.as_bytes());
    out.extend_from_slice(&[0; 32]);
    out.push(kind);
    out.extend_from_slice(&(payload.len() as u64).to_le_bytes());
    out.extend_from_slice(payload);
    out
}
