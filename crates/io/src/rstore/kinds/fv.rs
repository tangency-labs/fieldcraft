//! The `fluid.fv` kind: a finite-volume flow result on the model's cells. The per-cell fields are frames over the
//! entity list `cells` (velocity, gauge pressure and vorticity, float32); the probes, force groups and monitors are
//! tables; the wall cells are a support of `cells`. The frame set is written by `declare_frames` and `push_frames`,
//! so a solve can stream its frames through the same layout.

use fieldcraft_fv::result::{ForceGroup, FvFrame, FvHistory, FvResult, FvStats, MonitorSeries, ProbeHistory, Reference, StopReason};
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::common::{
    check_count, flat, frame_of, next_of, ragged, ragged_offsets, records, scalars, summary, summary_optional, write_summary, write_summary_optional,
};
use crate::rstore::frames::FrameData;
use crate::rstore::{Encoding, FrameSetWriter, StepReader, StepWriter};
use crate::store::{ReadStore, WriteStore};
use crate::zarr::codec::DataType;
use crate::{Error, Result};

pub const KIND: &str = "fluid.fv";
pub const SCHEMA: u32 = 1;

/// The head: the step's name, the stats' counts and backend, and the stop. The stats' floats, the reference of the
/// coefficients and the slab normal are in the summary.
#[derive(Serialize, Deserialize)]
struct Head {
    step: String,
    stats: StatsHead,
    stop: StopReason,
}

/// The members of [`FvStats`] that are not floats.
#[derive(Serialize, Deserialize)]
struct StatsHead {
    cells: u64,
    steps: u64,
    sweeps: u64,
    backend: String,
}

/// Checks the result, then writes it.
pub fn write<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, r: &FvResult, enc: Encoding) -> Result<(Value, Vec<(String, u64)>)> {
    check(r)?;
    write_unchecked(store, w, r, enc)
}

/// Writes the head, the entity lists, the frames, the histories, the monitors and the wall cells; returns the head and
/// the committed frame count of each frame set for the caller's commit. Writes a result that `check` has passed (the
/// caller checks it once).
pub(super) fn write_unchecked<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    r: &FvResult,
    enc: Encoding,
) -> Result<(Value, Vec<(String, u64)>)> {
    w.labels(store, "cells", &r.cells)?;
    w.labels(store, "nodes", &r.nodes)?;
    let frames = write_frames(store, w, &r.frames, enc)?;
    write_wall(store, w, &r.cells, &r.wall_cells)?;
    if !r.history.times.is_empty() {
        w.column_f64(store, "history", "time", 1, &r.history.times)?;
    }
    write_groups(store, w, &r.history.groups)?;
    write_probes(store, w, &r.history.probes)?;
    write_monitors(store, w, &r.monitors)?;
    w.strings(store, "warnings", &r.warnings)?;
    let s = &r.stats;
    write_summary(store, w, "stats", &[s.dt, s.sound_speed, s.mach, s.line_bound])?;
    write_summary_optional(store, w, "reference", r.reference.map(|f| reference_values(&f)))?;
    write_summary_optional(store, w, "normal", r.normal)?;
    let stats = StatsHead { cells: s.cells, steps: s.steps, sweeps: s.sweeps, backend: s.backend.clone() };
    let head = Head { step: r.step.clone(), stats, stop: r.stop.clone() };
    let head = serde_json::to_value(head).map_err(|e| Error::Invalid(format!("the fv head: {e}")))?;
    Ok((head, frames))
}

/// Reads the result back; the result is checked against its own arrays before it is returned.
pub fn read<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<FvResult> {
    let head: Head = serde_json::from_value(r.head().clone()).map_err(|e| Error::Invalid(format!("the fv head: {e}")))?;
    let cells = r.labels("cells")?;
    let result = FvResult {
        step: head.step,
        nodes: r.labels("nodes")?,
        frames: read_frames(r, cells.len())?,
        history: FvHistory { times: r.column_f64("history", "time", 1)?, groups: read_groups(r)?, probes: read_probes(r)? },
        reference: summary_optional(r, "reference")?.map(reference_of),
        stats: read_stats(r, head.stats)?,
        monitors: read_monitors(r)?,
        warnings: r.strings("warnings")?,
        stop: head.stop,
        normal: summary_optional(r, "normal")?,
        wall_cells: read_wall(r, &cells)?,
        cells,
    };
    check(&result)?;
    Ok(result)
}

/// Declares the frame set's fields over the cells: velocity (3), gauge pressure in Pa and vorticity, float32.
/// `enc.single` does not apply to float32 values.
pub fn declare_frames<S: WriteStore + ?Sized>(store: &mut S, set: &mut FrameSetWriter, enc: Encoding) -> Result<()> {
    let enc = Encoding { single: false, ..enc };
    set.declare(store, "velocity", DataType::F32, "cells", 3, Some("velocity"), enc)?;
    set.declare(store, "pressure", DataType::F32, "cells", 1, Some("pressure"), enc)?;
    set.declare(store, "vorticity", DataType::F32, "cells", 1, Some("angular_velocity"), enc)
}

/// Pushes the frames' values in the declaration order of `declare_frames`.
pub fn push_frames<S: WriteStore + ?Sized>(store: &mut S, set: &mut FrameSetWriter, frames: &[FvFrame]) -> Result<()> {
    let mut velocity: Vec<f32> = Vec::new();
    for frame in frames {
        velocity.clear();
        velocity.extend(frame.velocity.iter().flatten().copied());
        let fields = [FrameData::F32(&velocity), FrameData::F32(&frame.pressure), FrameData::F32(&frame.vorticity)];
        set.push(store, frame.time, &fields)?;
    }
    Ok(())
}

fn write_frames<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, frames: &[FvFrame], enc: Encoding) -> Result<Vec<(String, u64)>> {
    if frames.is_empty() {
        return Ok(Vec::new());
    }
    let planned = u64::try_from(frames.len()).map_err(|_| Error::Limit("the frames".into()))?;
    let mut set = w.frames(store, "frames", "time", planned)?;
    declare_frames(store, &mut set, enc)?;
    push_frames(store, &mut set, frames)?;
    let count = set.finish(store)?;
    Ok(vec![("frames".to_string(), count)])
}

/// Reads the frames of `cells` cells: each field is read once for the whole set (the float32 values widened exactly),
/// then split by frame and narrowed back.
fn read_frames<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, cells: usize) -> Result<Vec<FvFrame>> {
    let committed = r.frames("frames");
    if committed == 0 {
        return Ok(Vec::new());
    }
    let count = usize::try_from(committed).map_err(|_| Error::Limit("the frames".into()))?;
    let axis = r.axis("frames")?;
    check_count("the frame axis", axis.len(), count, false)?;
    let velocity_all = r.frames_f64("frames", "velocity")?;
    let pressure_all = r.frames_f64("frames", "pressure")?;
    let vorticity_all = r.frames_f64("frames", "vorticity")?;
    let mut out = Vec::with_capacity(count);
    for (i, time) in axis.into_iter().enumerate() {
        let velocity = narrow(frame_of(&velocity_all, i, 3 * cells)?);
        let pressure = narrow(frame_of(&pressure_all, i, cells)?);
        let vorticity = narrow(frame_of(&vorticity_all, i, cells)?);
        out.push(FvFrame { time, velocity: vectors(&velocity)?, pressure, vorticity });
    }
    Ok(out)
}

/// The float64 values of a float32 field, narrowed back: exact, since they were widened from float32.
fn narrow(values: &[f64]) -> Vec<f32> {
    values.iter().map(|&v| v as f32).collect()
}

/// The float32 values as vectors of three components.
fn vectors(values: &[f32]) -> Result<Vec<[f32; 3]>> {
    let (chunks, rest) = values.as_chunks::<3>();
    if !rest.is_empty() {
        return Err(Error::Invalid(format!("{} velocity values are not whole vectors", values.len())));
    }
    Ok(chunks.to_vec())
}

/// The wall cells as rows of `cells`: each label's row. A label that is not a cell is `Invalid`.
fn wall_rows(cells: &[u32], wall: &[u32]) -> Result<Vec<u32>> {
    wall.iter()
        .map(|label| {
            cells
                .binary_search(label)
                .map(|row| row as u32)
                .map_err(|_| Error::Invalid(format!("wall cell {label} is not one of the result's cells")))
        })
        .collect()
}

fn write_wall<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, cells: &[u32], wall: &[u32]) -> Result<()> {
    if wall.is_empty() {
        return Ok(());
    }
    w.support(store, "wall", "cells", &wall_rows(cells, wall)?)
}

fn read_wall<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, cells: &[u32]) -> Result<Vec<u32>> {
    r.support("wall")?
        .into_iter()
        .map(|row| cells.get(row as usize).copied().ok_or_else(|| Error::Invalid(format!("wall row {row} is past the {} cells", cells.len()))))
        .collect()
}

fn write_groups<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, groups: &[ForceGroup]) -> Result<()> {
    if groups.is_empty() {
        return Ok(());
    }
    let names: Vec<String> = groups.iter().map(|g| g.name.clone()).collect();
    w.strings(store, "tables/force_groups/name", &names)?;
    let about: Vec<f64> = groups.iter().flat_map(|g| g.about).collect();
    w.column_f64(store, "force_groups", "about", 3, &about)?;
    let at = ragged_offsets(groups.iter().map(|g| g.forces.len()))?;
    let forces: Vec<f64> = groups.iter().flat_map(|g| flat(&g.forces)).collect();
    w.ragged_f64(store, "tables/force_groups/forces", 3, &at, &forces)?;
    let at = ragged_offsets(groups.iter().map(|g| g.moments.len()))?;
    let moments: Vec<f64> = groups.iter().flat_map(|g| flat(&g.moments)).collect();
    w.ragged_f64(store, "tables/force_groups/moments", 3, &at, &moments)
}

fn read_groups<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<ForceGroup>> {
    let names = r.strings("tables/force_groups/name")?;
    let count = names.len();
    let about = r.column_f64("force_groups", "about", 3)?;
    check_count("the force group centres", about.len() / 3, count, false)?;
    let mut about = records::<3>(&about)?.into_iter();
    let mut forces = ragged::<_, 3>(r, "tables/force_groups/forces", count)?.into_iter();
    let mut moments = ragged::<_, 3>(r, "tables/force_groups/moments", count)?.into_iter();
    names
        .into_iter()
        .map(|name| {
            Ok(ForceGroup {
                name,
                about: next_of(&mut about, "a force group centre")?,
                forces: next_of(&mut forces, "a force group's forces")?,
                moments: next_of(&mut moments, "a force group's moments")?,
            })
        })
        .collect()
}

/// The probes as a table: the point, the cell label and whether a cell holds it; the series ragged per probe. The
/// f32 series are stored widened to float64 and narrowed back on read, which is exact.
fn write_probes<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, probes: &[ProbeHistory]) -> Result<()> {
    if probes.is_empty() {
        return Ok(());
    }
    let at: Vec<f64> = probes.iter().flat_map(|p| p.at).collect();
    w.column_f64(store, "probes", "at", 3, &at)?;
    let cell: Vec<u32> = probes.iter().map(|p| p.cell.unwrap_or(0)).collect();
    w.column_u32(store, "probes", "cell", &cell)?;
    let present: Vec<bool> = probes.iter().map(|p| p.cell.is_some()).collect();
    w.column_bool(store, "probes", "cell_present", &present)?;
    let offsets = ragged_offsets(probes.iter().map(|p| p.velocity.len()))?;
    let velocity: Vec<f64> = probes.iter().flat_map(|p| p.velocity.iter().flatten().map(|&v| f64::from(v))).collect();
    w.ragged_f64(store, "tables/probes/velocity", 3, &offsets, &velocity)?;
    let offsets = ragged_offsets(probes.iter().map(|p| p.pressure.len()))?;
    let pressure: Vec<f64> = probes.iter().flat_map(|p| p.pressure.iter().map(|&v| f64::from(v))).collect();
    w.ragged_f64(store, "tables/probes/pressure", 1, &offsets, &pressure)
}

fn read_probes<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<ProbeHistory>> {
    let at = r.column_f64("probes", "at", 3)?;
    let count = at.len() / 3;
    let at = records::<3>(&at)?;
    let cell = r.column_u32("probes", "cell")?;
    check_count("the probe cells", cell.len(), count, false)?;
    let present = r.column_bool("probes", "cell_present")?;
    check_count("the probe cell flags", present.len(), count, false)?;
    let mut velocity = ragged::<_, 3>(r, "tables/probes/velocity", count)?.into_iter();
    let mut pressure = ragged::<_, 1>(r, "tables/probes/pressure", count)?.into_iter();
    at.into_iter()
        .zip(cell.into_iter().zip(present))
        .map(|(at, (cell, present))| {
            let velocity = next_of(&mut velocity, "a probe's velocity")?;
            Ok(ProbeHistory {
                at,
                cell: present.then_some(cell),
                velocity: velocity.into_iter().map(|[x, y, z]| [x as f32, y as f32, z as f32]).collect(),
                pressure: next_of(&mut pressure, "a probe's pressure")?.into_iter().map(|[p]| p as f32).collect(),
            })
        })
        .collect()
}

fn write_monitors<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, monitors: &[MonitorSeries]) -> Result<()> {
    if monitors.is_empty() {
        return Ok(());
    }
    let ids: Vec<String> = monitors.iter().map(|m| m.id.clone()).collect();
    w.strings(store, "tables/monitors/id", &ids)?;
    let at = ragged_offsets(monitors.iter().map(|m| m.times.len()))?;
    let times: Vec<f64> = monitors.iter().flat_map(|m| m.times.iter().copied()).collect();
    w.ragged_f64(store, "tables/monitors/times", 1, &at, &times)?;
    let at = ragged_offsets(monitors.iter().map(|m| m.values.len()))?;
    let values: Vec<f64> = monitors.iter().flat_map(|m| m.values.iter().copied()).collect();
    w.ragged_f64(store, "tables/monitors/values", 1, &at, &values)
}

fn read_monitors<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<MonitorSeries>> {
    let ids = r.strings("tables/monitors/id")?;
    let count = ids.len();
    let mut times = scalars(ragged::<_, 1>(r, "tables/monitors/times", count)?).into_iter();
    let mut values = scalars(ragged::<_, 1>(r, "tables/monitors/values", count)?).into_iter();
    ids.into_iter()
        .map(|id| Ok(MonitorSeries { id, times: next_of(&mut times, "a monitor's times")?, values: next_of(&mut values, "a monitor's values")? }))
        .collect()
}

/// A finite-volume result is checked for what reading it relies on: its own checks and wall cells that are cells.
pub fn check(r: &FvResult) -> Result<()> {
    r.check().map_err(|e| Error::Invalid(e.to_string()))?;
    wall_rows(&r.cells, &r.wall_cells).map(drop)
}

fn read_stats<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, head: StatsHead) -> Result<FvStats> {
    let [dt, sound_speed, mach, line_bound] = summary(r, "stats")?;
    Ok(FvStats { cells: head.cells, steps: head.steps, dt, sound_speed, mach, line_bound, sweeps: head.sweeps, backend: head.backend })
}

/// A reference's floats in summary order: density, speed, length, depth, drag and lift.
fn reference_values(f: &Reference) -> [f64; 10] {
    let ([dx, dy, dz], [lx, ly, lz]) = (f.drag, f.lift);
    [f.density, f.speed, f.length, f.depth, dx, dy, dz, lx, ly, lz]
}

fn reference_of([density, speed, length, depth, dx, dy, dz, lx, ly, lz]: [f64; 10]) -> Reference {
    Reference { density, speed, length, depth, drag: [dx, dy, dz], lift: [lx, ly, lz] }
}
