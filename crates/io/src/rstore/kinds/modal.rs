//! The `frequency` and `buckling` kinds: a modal result over the step's nodes, its modes, and its head.
//!
//! Both kinds share one layout. A frame set `modes` holds each mode's shape, and its rotation when a mode has one;
//! a table `modes` holds one row per mode with its scalars, its rotation flag and its point shapes. A mode with no
//! rotation holds NaN rows in the rotation frames, and its `rotation_present` flag tells the two apart.

use fieldcraft_solver::analysis::{FrequencyResult, Mode, Stats};
use fieldcraft_solver::buckle::{Buckling, BucklingResult};
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::common::{
    ascending, check_count, flat, frame_of, head_value, ragged, ragged_offsets, read_head, records, summary, summary_optional, write_summary,
    write_summary_optional,
};
use crate::rstore::{Encoding, FrameData, StepReader, StepWriter};
use crate::store::{ReadStore, WriteStore};
use crate::zarr::codec::DataType;
use crate::{Error, Result};

pub const FREQUENCY: &str = "frequency";
pub const BUCKLING: &str = "buckling";
pub const SCHEMA: u32 = 1;

/// The frame set of the modes, and its axis (the mode's index).
pub(super) const MODES: &str = "modes";
pub(super) const MODE_AXIS: &str = "mode";

/// The head of a frequency result; the model's totals are in the summary.
#[derive(Serialize, Deserialize, Default)]
#[serde(default)]
struct FrequencyHead {
    step: String,
    stats: Stats,
}

/// The head of a buckling result: the count of load factors below the shift; the factors and the shift are in the
/// table `negative_factors` and the summary.
#[derive(Serialize, Deserialize, Default)]
#[serde(default)]
struct BucklingHead {
    step: String,
    below_shift: Option<usize>,
    stats: Stats,
}

/// The table of a buckling result's converged negative load factors.
const NEGATIVE_FACTORS: &str = "negative_factors";

/// Checks the result, then writes it.
pub fn write_frequency<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    r: &FrequencyResult,
    enc: Encoding,
) -> Result<(Value, Vec<(String, u64)>)> {
    check_frequency(r)?;
    write_frequency_unchecked(store, w, r, enc)
}

/// A frequency result is checked for its modes.
pub fn check_frequency(r: &FrequencyResult) -> Result<()> {
    check_modes(&r.nodes, &r.modes)
}

/// Writes a frequency result that `check_frequency` has passed (the caller checks it once).
pub(super) fn write_frequency_unchecked<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    r: &FrequencyResult,
    enc: Encoding,
) -> Result<(Value, Vec<(String, u64)>)> {
    let frames = write_modes(store, w, &r.nodes, &r.reference_points, &r.modes, enc)?;
    w.strings(store, "warnings", &r.warnings)?;
    write_summary(store, w, "total_mass", &[r.total_mass])?;
    write_summary(store, w, "total_mass_axis", &r.total_mass_axis)?;
    write_summary(store, w, "center_of_mass", &r.center_of_mass)?;
    write_summary(store, w, "total_inertia", &r.total_inertia)?;
    let head = FrequencyHead { step: r.step.clone(), stats: r.stats.clone() };
    Ok((head_value(&head, "the frequency head")?, frames))
}

pub fn read_frequency<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<FrequencyResult> {
    let head: FrequencyHead = read_head(r, "the frequency head")?;
    let (nodes, reference_points, modes) = read_modes(r)?;
    Ok(FrequencyResult {
        step: head.step,
        nodes,
        reference_points,
        modes,
        total_mass: summary::<_, 1>(r, "total_mass")?[0],
        stats: head.stats,
        warnings: r.strings("warnings")?,
        total_mass_axis: summary(r, "total_mass_axis")?,
        center_of_mass: summary(r, "center_of_mass")?,
        total_inertia: summary(r, "total_inertia")?,
    })
}

/// Checks the result, then writes it.
pub fn write_buckling<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    r: &BucklingResult,
    enc: Encoding,
) -> Result<(Value, Vec<(String, u64)>)> {
    check_buckling(r)?;
    write_buckling_unchecked(store, w, r, enc)
}

/// A buckling result is checked for its modes.
pub fn check_buckling(r: &BucklingResult) -> Result<()> {
    check_modes(&r.nodes, &r.modes)
}

/// Writes a buckling result that `check_buckling` has passed (the caller checks it once).
pub(super) fn write_buckling_unchecked<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    r: &BucklingResult,
    enc: Encoding,
) -> Result<(Value, Vec<(String, u64)>)> {
    let frames = write_modes(store, w, &r.nodes, &r.reference_points, &r.modes, enc)?;
    w.strings(store, "warnings", &r.warnings)?;
    if !r.found.negative.is_empty() {
        w.column_f64(store, NEGATIVE_FACTORS, "factor", 1, &r.found.negative)?;
    }
    write_summary_optional(store, w, "shift", r.found.shift.map(|v| [v]))?;
    let head = BucklingHead { step: r.step.clone(), below_shift: r.found.below_shift, stats: r.stats.clone() };
    Ok((head_value(&head, "the buckling head")?, frames))
}

pub fn read_buckling<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<BucklingResult> {
    let head: BucklingHead = read_head(r, "the buckling head")?;
    let (nodes, reference_points, modes) = read_modes(r)?;
    let found = Buckling {
        negative: r.column_f64(NEGATIVE_FACTORS, "factor", 1)?,
        shift: summary_optional::<_, 1>(r, "shift")?.map(|[v]| v),
        below_shift: head.below_shift,
    };
    Ok(BucklingResult { step: head.step, nodes, reference_points, modes, stats: head.stats, warnings: r.strings("warnings")?, found })
}

/// Writes the nodes, the reference points and the modes; returns the frame counts the caller commits.
fn write_modes<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    nodes: &[u32],
    points: &[(String, u32)],
    modes: &[Mode],
    enc: Encoding,
) -> Result<Vec<(String, u64)>> {
    w.labels(store, "nodes", nodes)?;
    if !points.is_empty() {
        let names: Vec<String> = points.iter().map(|(name, _)| name.clone()).collect();
        let labels: Vec<u32> = points.iter().map(|(_, label)| *label).collect();
        w.column_u32(store, "reference_points", "label", &labels)?;
        w.strings(store, "tables/reference_points/name", &names)?;
    }
    if modes.is_empty() {
        return Ok(Vec::new());
    }
    let n = nodes.len();
    let rotation_present: Vec<bool> = modes.iter().map(|m| !m.rotation.is_empty()).collect();
    let any_rotation = rotation_present.iter().any(|present| *present);
    let mut frames = w.frames(store, MODES, MODE_AXIS, modes.len() as u64)?;
    frames.declare(store, "shape", DataType::F64, "nodes", 3, Some("length"), enc)?;
    if any_rotation {
        frames.declare(store, "rotation", DataType::F64, "nodes", 3, Some("angle"), enc)?;
    }
    for (k, mode) in modes.iter().enumerate() {
        let shape = flat(&mode.shape);
        let axis = k as f64;
        if any_rotation {
            let rotation = if mode.rotation.is_empty() { vec![f64::NAN; 3 * n] } else { flat(&mode.rotation) };
            frames.push(store, axis, &[FrameData::F64(&shape), FrameData::F64(&rotation)])?;
        } else {
            frames.push(store, axis, &[FrameData::F64(&shape)])?;
        }
    }
    let durable = frames.finish(store)?;

    let eigenvalues: Vec<f64> = modes.iter().map(|m| m.eigenvalue).collect();
    w.column_f64(store, "modes", "eigenvalue", 1, &eigenvalues)?;
    let frequencies: Vec<f64> = modes.iter().map(|m| m.frequency).collect();
    w.column_f64(store, "modes", "frequency", 1, &frequencies)?;
    let participation: Vec<[f64; 3]> = modes.iter().map(|m| m.participation).collect();
    w.column_f64(store, "modes", "participation", 3, &flat(&participation))?;
    let effective: Vec<[f64; 3]> = modes.iter().map(|m| m.effective_mass).collect();
    w.column_f64(store, "modes", "effective_mass", 3, &flat(&effective))?;
    let rotation_participation: Vec<[f64; 3]> = modes.iter().map(|m| m.rotation_participation).collect();
    w.column_f64(store, "modes", "rotation_participation", 3, &flat(&rotation_participation))?;
    let rotation_effective: Vec<[f64; 3]> = modes.iter().map(|m| m.rotation_effective_mass).collect();
    w.column_f64(store, "modes", "rotation_effective_mass", 3, &flat(&rotation_effective))?;
    w.column_bool(store, "modes", "rotation_present", &rotation_present)?;
    let at = ragged_offsets(modes.iter().map(|m| m.point_shape.len()))?;
    let points: Vec<[f64; 6]> = modes.iter().flat_map(|m| m.point_shape.iter().copied()).collect();
    w.ragged_f64(store, "tables/modes/point_shape", 6, &at, &flat(&points))?;
    Ok(vec![(MODES.to_string(), durable)])
}

/// Reads the nodes, the reference points and the modes written by `write_modes`.
fn read_modes<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<(Vec<u32>, Vec<(String, u32)>, Vec<Mode>)> {
    let nodes = r.labels("nodes")?;
    let n = nodes.len();
    let labels = r.column_u32("reference_points", "label")?;
    let names = r.strings("tables/reference_points/name")?;
    check_count("the reference point names", names.len(), labels.len(), false)?;
    let reference_points = names.into_iter().zip(labels).collect();

    let eigenvalues = r.column_f64("modes", "eigenvalue", 1)?;
    let m = eigenvalues.len();
    let frequencies = r.column_f64("modes", "frequency", 1)?;
    check_count("the mode frequencies", frequencies.len(), m, false)?;
    let participation = table_records::<_, 3>(r, "participation", m)?;
    let effective = table_records::<_, 3>(r, "effective_mass", m)?;
    let rotation_participation = table_records::<_, 3>(r, "rotation_participation", m)?;
    let rotation_effective = table_records::<_, 3>(r, "rotation_effective_mass", m)?;
    let rotation_present = r.column_bool("modes", "rotation_present")?;
    check_count("the rotation flags", rotation_present.len(), m, false)?;
    let point_shapes = ragged::<_, 6>(r, "tables/modes/point_shape", m)?;

    let frames = usize::try_from(r.frames(MODES)).map_err(|_| Error::Limit("the mode frames overflow".into()))?;
    check_count("the mode frames", frames, m, false)?;
    let axis = r.axis(MODES)?;
    check_count("the mode axis", axis.len(), m, false)?;

    // Each framed field is read once for the whole set, then split by mode; the rotation set is declared only when a
    // mode has a rotation.
    let shape_all = if m == 0 { Vec::new() } else { r.frames_f64(MODES, "shape")? };
    let shapes = (0..m).map(|k| records::<3>(frame_of(&shape_all, k, 3 * n)?)).collect::<Result<Vec<_>>>()?;
    let rotation_all = if rotation_present.contains(&true) { r.frames_f64(MODES, "rotation")? } else { Vec::new() };
    let rotations = rotation_present
        .iter()
        .enumerate()
        .map(|(k, present)| if *present { records::<3>(frame_of(&rotation_all, k, 3 * n)?) } else { Ok(Vec::new()) })
        .collect::<Result<Vec<_>>>()?;

    let modes = eigenvalues
        .into_iter()
        .zip(frequencies)
        .zip(shapes)
        .zip(rotations)
        .zip(participation)
        .zip(effective)
        .zip(point_shapes)
        .zip(rotation_participation)
        .zip(rotation_effective)
        .map(
            |(
                (((((((eigenvalue, frequency), shape), rotation), participation), effective_mass), point_shape), rotation_participation),
                rotation_effective_mass,
            )| {
                Mode {
                    eigenvalue,
                    frequency,
                    shape,
                    rotation,
                    participation,
                    effective_mass,
                    point_shape,
                    rotation_participation,
                    rotation_effective_mass,
                }
            },
        )
        .collect();
    Ok((nodes, reference_points, modes))
}

/// A table column of `K` components, one record per mode (`m` rows).
fn table_records<S: ReadStore + ?Sized, const K: usize>(r: &StepReader<'_, S>, column: &str, m: usize) -> Result<Vec<[f64; K]>> {
    let records = records::<K>(&r.column_f64("modes", column, K)?)?;
    check_count(&format!("the mode {column}"), records.len(), m, false)?;
    Ok(records)
}

/// The nodes of a frequency or buckling result ascend and every mode has a shape per node.
pub fn check_modes(nodes: &[u32], modes: &[Mode]) -> Result<()> {
    if !ascending(nodes) {
        return Err(Error::Invalid("its nodes do not ascend".into()));
    }
    for m in modes {
        check_count("a mode's shape", m.shape.len(), nodes.len(), false)?;
        check_count("a mode's rotation", m.rotation.len(), nodes.len(), true)?;
    }
    Ok(())
}
