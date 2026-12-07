//! The `cavity` kind: an acoustic cavity's modes over the step's nodes, each with its frequency and its field.
//!
//! The fields are the frame set `modes` (shared with the modal kinds, one frame per mode); the frequencies and the
//! qualities (with a presence flag each) are the columns of a table `modes` with one row per mode.

use fieldcraft_solver::analysis::Stats;
use fieldcraft_solver::cavity::{CavityMode, CavityResult};
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::common::{ascending, check_count, flat, frame_count, frame_of, head_value, read_head, records};
use super::modal::{MODE_AXIS, MODES};
use crate::rstore::{Encoding, FrameData, FrameSetWriter, StepReader, StepWriter};
use crate::store::{ReadStore, WriteStore};
use crate::zarr::codec::DataType;
use crate::{Error, Result};

pub const KIND: &str = "cavity";
pub const SCHEMA: u32 = 1;

/// The head: the step's name, the order and null space of the eigen solve, and the stats.
#[derive(Serialize, Deserialize, Default)]
#[serde(default)]
struct Head {
    step: String,
    order: u8,
    null_space: usize,
    stats: Stats,
}

/// Checks the result, then writes it.
pub fn write<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, r: &CavityResult, enc: Encoding) -> Result<(Value, Vec<(String, u64)>)> {
    check(r)?;
    write_unchecked(store, w, r, enc)
}

/// Writes a result that `check` has passed (the caller checks it once).
pub(super) fn write_unchecked<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    r: &CavityResult,
    enc: Encoding,
) -> Result<(Value, Vec<(String, u64)>)> {
    w.labels(store, "nodes", &r.nodes)?;
    let frames = if r.modes.is_empty() { Vec::new() } else { vec![(MODES.to_string(), write_modes(store, w, &r.modes, enc)?)] };
    w.strings(store, "warnings", &r.warnings)?;
    let head = Head { step: r.step.clone(), order: r.order, null_space: r.null_space, stats: r.stats.clone() };
    Ok((head_value(&head, "the cavity head")?, frames))
}

pub fn read<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<CavityResult> {
    let head: Head = read_head(r, "the cavity head")?;
    let nodes = r.labels("nodes")?;
    let frequencies = r.column_f64("modes", "frequency", 1)?;
    let m = frequencies.len();
    let frames = frame_count(r, MODES)?;
    check_count("the mode frames", frames, m, false)?;
    let axis = r.axis(MODES)?;
    check_count("the mode axis", axis.len(), m, false)?;
    let qualities = r.column_f64("modes", "quality", 1)?;
    check_count("the mode qualities", qualities.len(), m, false)?;
    let quality_present = r.column_bool("modes", "quality_present")?;
    check_count("the mode quality flags", quality_present.len(), m, false)?;
    let all = if m == 0 { Vec::new() } else { r.frames_f64(MODES, "field")? };
    let fields = (0..m).map(|k| records::<3>(frame_of(&all, k, nodes.len() * 3)?)).collect::<Result<Vec<_>>>()?;
    let modes = frequencies
        .into_iter()
        .zip(fields)
        .zip(qualities.into_iter().zip(quality_present))
        .map(|((frequency, field), (quality, present))| CavityMode { frequency, field, quality: present.then_some(quality) })
        .collect();
    Ok(CavityResult {
        step: head.step,
        nodes,
        modes,
        order: head.order,
        null_space: head.null_space,
        stats: head.stats,
        warnings: r.strings("warnings")?,
    })
}

/// Writes the mode fields (one frame per mode) and the frequency and quality columns; returns the frame count.
fn write_modes<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, modes: &[CavityMode], enc: Encoding) -> Result<u64> {
    let mut frames: FrameSetWriter = w.frames(store, MODES, MODE_AXIS, modes.len() as u64)?;
    frames.declare(store, "field", DataType::F64, "nodes", 3, None, enc)?;
    for (k, mode) in modes.iter().enumerate() {
        let field = flat(&mode.field);
        frames.push(store, k as f64, &[FrameData::F64(&field)])?;
    }
    let durable = frames.finish(store)?;
    let frequencies: Vec<f64> = modes.iter().map(|m| m.frequency).collect();
    w.column_f64(store, "modes", "frequency", 1, &frequencies)?;
    let quality: Vec<f64> = modes.iter().map(|m| m.quality.unwrap_or(f64::NAN)).collect();
    w.column_f64(store, "modes", "quality", 1, &quality)?;
    let quality_present: Vec<bool> = modes.iter().map(|m| m.quality.is_some()).collect();
    w.column_bool(store, "modes", "quality_present", &quality_present)?;
    Ok(durable)
}

/// A cavity result is checked for what reading it relies on: ascending nodes and a field per node in every mode.
pub fn check(c: &CavityResult) -> Result<()> {
    if !ascending(&c.nodes) {
        return Err(Error::Invalid("its nodes do not ascend".into()));
    }
    for m in &c.modes {
        check_count("a mode's field", m.field.len(), c.nodes.len(), false)?;
    }
    Ok(())
}
