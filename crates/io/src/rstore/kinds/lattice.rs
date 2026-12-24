//! The `fluid.lattice` kind: a finite-volume-free lattice-Boltzmann result on a uniform grid. The fields are lattices
//! `[frame, nz, ny, nx(, comps)]` in `Grid::index` order; the solid cells are a sparse table; the monitors, zones,
//! surface, conducting solids and steady report are tables. The frame set is written by `declare_frames`,
//! `push_frames` and `write_frame_table`, so a solve can stream its frames through the same layout.

use fieldcraft_lbm::baffle::BaffleResult;
use fieldcraft_lbm::steady::{Average, MonitorSample, SteadyReport, StopReason};
use fieldcraft_lbm::voxel::Grid;
use fieldcraft_lbm::{
    FluidResult, FluidStats, ForceHistory, Frame, HeatHistory, PortProperties, Precision, SolidResult, SurfaceHistory, ZoneHistory,
};
use fieldcraft_model::Collision;
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::common::{
    check_count, flat, frame_of, next_of, ragged, ragged_offsets, ragged_u32, records, scalars, summary, summary_optional, write_summary,
    write_summary_optional,
};
use crate::results::MAX_CELLS;
use crate::rstore::frames::FrameData;
use crate::rstore::{Encoding, FrameSetWriter, StepReader, StepWriter};
use crate::store::{ReadStore, WriteStore};
use crate::zarr::codec::DataType;
use crate::{Error, Result};

pub const KIND: &str = "fluid.lattice";
pub const SCHEMA: u32 = 1;

/// The largest frame step a float64 column holds exactly.
const EXACT_STEP_LIMIT: u64 = 1 << 53;
/// The tables of a steady report's samples and averages.
const SAMPLES: &str = "steady_samples";
const AVERAGES: &str = "steady_averages";
/// The ragged members of a steady average, in the order `read_steady` takes them.
const AVERAGE_STATS: [(&str, fn(&Average) -> &Vec<f64>); 4] = [("mean", |a| &a.mean), ("rms", |a| &a.rms), ("min", |a| &a.min), ("max", |a| &a.max)];

/// The ragged members of its precision, in the order `read_steady` takes them (absent in older files).
const PRECISION_STATS: [(&str, fn(&Precision) -> &Vec<f64>); 4] =
    [("standard_error", |p| &p.standard_error), ("half_width", |p| &p.half_width), ("correlation", |p| &p.correlation), ("drift", |p| &p.drift)];

/// The head: the step's name, the grid, the boundary faces, the port properties (finite, checked), the stats' counts
/// and names, and the steady report's names. The floats that may not be finite are in the summary.
#[derive(Serialize, Deserialize)]
struct Head {
    step: String,
    grid: Grid,
    open_faces: [bool; 6],
    port_properties: Option<PortProperties>,
    stats: StatsHead,
    #[serde(default)]
    surface: bool,
    #[serde(default)]
    steady: Option<SteadyHead>,
}

/// The members of [`FluidStats`] that are not floats.
#[derive(Serialize, Deserialize)]
struct StatsHead {
    cells: usize,
    fluid_cells: usize,
    steps: u64,
    collision: Collision,
    cell_updates: u64,
    backend: String,
}

/// The members of a [`SteadyReport`] that are not floats; its samples and averages are tables.
#[derive(Serialize, Deserialize)]
struct SteadyHead {
    reason: StopReason,
    quantities: Vec<String>,
    message: Option<String>,
}

/// The summary column of the [`FluidStats`] floats, in this order.
const STATS: &str = "stats";

/// The optional lattice fields a run's frames hold. A streamed run fixes them when the frame set is declared, from
/// the run's settings (a thermal run has temperature, a free-surface run fill and density), not from a frame.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Optional {
    pub temperature: bool,
    pub fill: bool,
    pub density: bool,
}

impl Optional {
    fn of(frame: &Frame) -> Optional {
        Optional { temperature: !frame.temperature.is_empty(), fill: !frame.fill.is_empty(), density: !frame.density.is_empty() }
    }

    /// The fields any of `frames` holds: what a whole result written at once declares.
    fn any(frames: &[Frame]) -> Optional {
        frames.iter().map(Optional::of).fold(Optional::default(), |a, b| Optional {
            temperature: a.temperature || b.temperature,
            fill: a.fill || b.fill,
            density: a.density || b.density,
        })
    }
}

/// What `declare_frames` declared: the cell count and the optional fields. `push_frames` takes it back.
#[derive(Debug, Clone, Copy)]
pub struct FrameLayout {
    cells: usize,
    optional: Optional,
}

/// Checks the result, then writes it.
pub fn write<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, r: &FluidResult, enc: Encoding) -> Result<(Value, Vec<(String, u64)>)> {
    check(r)?;
    write_unchecked(store, w, r, enc)
}

/// Writes the head and the tables, and the frame set through its own writer; returns the head and the committed frame
/// count of each frame set for the caller's commit. Writes a result that `check` has passed (the caller checks it once).
pub(super) fn write_unchecked<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    r: &FluidResult,
    enc: Encoding,
) -> Result<(Value, Vec<(String, u64)>)> {
    write_solid(store, w, &r.solid)?;
    let frames = write_frames(store, w, r, enc)?;
    if !r.history_times.is_empty() {
        w.column_f64(store, "history", "time", 1, &r.history_times)?;
    }
    write_forces(store, w, &r.forces)?;
    write_heat(store, w, &r.heat)?;
    write_zones(store, w, &r.zones)?;
    if let Some(s) = &r.surface {
        write_surface(store, w, s)?;
    }
    write_solids(store, w, &r.solids)?;
    write_baffles(store, w, &r.baffles)?;
    let steady = match &r.steady {
        Some(report) => Some(write_steady(store, w, report)?),
        None => None,
    };
    w.strings(store, "warnings", &r.warnings)?;
    write_summary(store, w, "temperature_reference", &[r.temperature_reference])?;
    let stats = write_stats(store, w, &r.stats)?;
    let head = Head {
        step: r.step.clone(),
        grid: r.grid,
        open_faces: r.open_faces,
        port_properties: r.port_properties,
        stats,
        surface: r.surface.is_some(),
        steady,
    };
    let head = serde_json::to_value(head).map_err(|e| Error::Invalid(format!("the lattice head: {e}")))?;
    Ok((head, frames))
}

/// Reads the result back; every member is checked against the others and the grid before it is returned.
pub fn read<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<FluidResult> {
    let head: Head = serde_json::from_value(r.head().clone()).map_err(|e| Error::Invalid(format!("the lattice head: {e}")))?;
    let n = cell_count(&head.grid)?;
    let result = FluidResult {
        port_properties: head.port_properties,
        step: head.step,
        grid: head.grid,
        solid: read_solid(r, n)?,
        open_faces: head.open_faces,
        frames: read_frames(r, n)?,
        history_times: r.column_f64("history", "time", 1)?,
        forces: read_forces(r)?,
        heat: read_heat(r)?,
        baffles: Box::new(read_baffles(r)?),
        zones: read_zones(r)?,
        stats: read_stats(r, head.stats)?,
        warnings: r.strings("warnings")?,
        steady: match head.steady {
            Some(names) => Some(read_steady(r, names)?),
            None => None,
        },
        temperature_reference: summary::<_, 1>(r, "temperature_reference")?[0],
        solids: read_solids(r)?,
        surface: if head.surface { Some(read_surface(r)?) } else { None },
    };
    check(&result)?;
    Ok(result)
}

/// Declares the frame set's lattice fields: velocity, pressure and the `optional` ones (a frame without a declared
/// one is pushed as NaN; one holding an undeclared field is refused). `enc.single` does not apply to float32 values.
pub fn declare_frames<S: WriteStore + ?Sized>(
    store: &mut S,
    set: &mut FrameSetWriter,
    grid: &Grid,
    optional: Optional,
    enc: Encoding,
) -> Result<FrameLayout> {
    let cells = cell_count(grid)?;
    let [nx, ny, nz] = grid.cells;
    let dims = [nz as u64, ny as u64, nx as u64];
    let enc = Encoding { single: false, ..enc };
    set.declare_grid(store, "velocity", DataType::F32, dims, 3, Some("velocity"), enc)?;
    set.declare_grid(store, "pressure", DataType::F32, dims, 1, Some("pressure"), enc)?;
    if optional.temperature {
        set.declare_grid(store, "temperature", DataType::F32, dims, 1, Some("temperature"), enc)?;
    }
    if optional.fill {
        set.declare_grid(store, "fill", DataType::F32, dims, 1, Some("dimensionless"), enc)?;
    }
    if optional.density {
        set.declare_grid(store, "density", DataType::F32, dims, 1, Some("density"), enc)?;
    }
    Ok(FrameLayout { cells, optional })
}

/// Pushes the frames' values in the layout's declaration order. A frame without a declared optional field pushes NaN;
/// a frame with one the layout does not declare is `Invalid`.
pub fn push_frames<S: WriteStore + ?Sized>(store: &mut S, set: &mut FrameSetWriter, layout: &FrameLayout, frames: &[Frame]) -> Result<()> {
    let blank = vec![f32::NAN; layout.cells];
    let mut velocity: Vec<f32> = Vec::with_capacity(layout.cells.saturating_mul(3));
    for frame in frames {
        velocity.clear();
        velocity.extend(frame.velocity.iter().flatten().copied());
        let mut fields = vec![FrameData::F32(&velocity), FrameData::F32(frame.pressure.as_slice())];
        optional_field(&mut fields, "temperature", layout.optional.temperature, &frame.temperature, &blank)?;
        optional_field(&mut fields, "fill", layout.optional.fill, &frame.fill, &blank)?;
        optional_field(&mut fields, "density", layout.optional.density, &frame.density, &blank)?;
        set.push(store, frame.time, &fields)?;
    }
    Ok(())
}

/// Writes the frames' table: the step, the mass and whether each optional field is present in the frame.
pub fn write_frame_table<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, frames: &[Frame]) -> Result<()> {
    // Exact: `check` refuses a step above `EXACT_STEP_LIMIT`.
    let steps: Vec<f64> = frames.iter().map(|f| f.step as f64).collect();
    w.column_f64(store, "frames", "step", 1, &steps)?;
    let mass: Vec<f64> = frames.iter().map(|f| f.mass).collect();
    w.column_f64(store, "frames", "mass", 1, &mass)?;
    let temperature: Vec<bool> = frames.iter().map(|f| !f.temperature.is_empty()).collect();
    w.column_bool(store, "frames", "temperature_present", &temperature)?;
    let fill: Vec<bool> = frames.iter().map(|f| !f.fill.is_empty()).collect();
    w.column_bool(store, "frames", "fill_present", &fill)?;
    let density: Vec<bool> = frames.iter().map(|f| !f.density.is_empty()).collect();
    w.column_bool(store, "frames", "density_present", &density)?;
    Ok(())
}

fn optional_field<'a>(fields: &mut Vec<FrameData<'a>>, what: &str, declared: bool, values: &'a [f32], blank: &'a [f32]) -> Result<()> {
    match (declared, values.is_empty()) {
        (true, true) => fields.push(FrameData::F32(blank)),
        (true, false) => fields.push(FrameData::F32(values)),
        (false, true) => {}
        (false, false) => return Err(Error::Invalid(format!("a frame holds {what}, which its frame set does not declare"))),
    }
    Ok(())
}

fn write_frames<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, r: &FluidResult, enc: Encoding) -> Result<Vec<(String, u64)>> {
    if r.frames.is_empty() {
        return Ok(Vec::new());
    }
    let planned = u64::try_from(r.frames.len()).map_err(|_| Error::Limit("the frames".into()))?;
    let optional = Optional::any(&r.frames);
    let mut set = w.frames(store, "frames", "time", planned)?;
    let layout = declare_frames(store, &mut set, &r.grid, optional, enc)?;
    push_frames(store, &mut set, &layout, &r.frames)?;
    write_frame_table(store, w, &r.frames)?;
    let count = set.finish(store)?;
    Ok(vec![("frames".to_string(), count)])
}

fn read_frames<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, cells: usize) -> Result<Vec<Frame>> {
    let committed = r.frames("frames");
    if committed == 0 {
        return Ok(Vec::new());
    }
    let count = usize::try_from(committed).map_err(|_| Error::Limit("the frames".into()))?;
    let axis = r.axis("frames")?;
    check_count("the frame axis", axis.len(), count, false)?;
    let steps = r.column_f64("frames", "step", 1)?;
    check_count("the frame steps", steps.len(), count, false)?;
    let mass = r.column_f64("frames", "mass", 1)?;
    check_count("the frame masses", mass.len(), count, false)?;
    let temperature = present(r, "temperature_present", count)?;
    let fill = present(r, "fill_present", count)?;
    let density = present(r, "density_present", count)?;
    // A streamed run declares an optional field from its settings, so the field is read when the set has it or a
    // frame carries it (a carried field that is missing is then `Invalid`).
    let declared = |field: &str, flags: &[bool]| r.has(&format!("frames/{field}")) || flags.contains(&true);
    let declared =
        Optional { temperature: declared("temperature", &temperature), fill: declared("fill", &fill), density: declared("density", &density) };

    let velocity = r.frames_f32("frames", "velocity")?;
    let pressure = r.frames_f32("frames", "pressure")?;
    let temperature_all = if declared.temperature { r.frames_f32("frames", "temperature")? } else { Vec::new() };
    let fill_all = if declared.fill { r.frames_f32("frames", "fill")? } else { Vec::new() };
    let density_all = if declared.density { r.frames_f32("frames", "density")? } else { Vec::new() };
    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        out.push(Frame {
            time: at(&axis, i)?,
            step: exact_step_value(at(&steps, i)?)?,
            velocity: triples(frame_of(&velocity, i, 3 * cells)?)?,
            pressure: frame_of(&pressure, i, cells)?.to_vec(),
            temperature: carried(&temperature_all, i, cells, declared.temperature && at(&temperature, i)?)?,
            fill: carried(&fill_all, i, cells, declared.fill && at(&fill, i)?)?,
            density: carried(&density_all, i, cells, declared.density && at(&density, i)?)?,
            mass: at(&mass, i)?,
        });
    }
    Ok(out)
}

/// Frame `frame` of an optional field read whole; empty when the frame does not carry it.
fn carried(all: &[f32], frame: usize, cells: usize, carried: bool) -> Result<Vec<f32>> {
    if carried { Ok(frame_of(all, frame, cells)?.to_vec()) } else { Ok(Vec::new()) }
}

fn present<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, column: &str, count: usize) -> Result<Vec<bool>> {
    let flags = r.column_bool("frames", column)?;
    check_count(&format!("the frame flags `{column}`"), flags.len(), count, false)?;
    Ok(flags)
}

fn triples(values: &[f32]) -> Result<Vec<[f32; 3]>> {
    let (chunks, rest) = values.as_chunks::<3>();
    if !rest.is_empty() {
        return Err(Error::Invalid(format!("{} velocity values are not whole vectors", values.len())));
    }
    Ok(chunks.to_vec())
}

/// The cell count of a grid: finite origin, positive spacing, 1 to `MAX_CELLS` cells.
fn cell_count(grid: &Grid) -> Result<usize> {
    if !(grid.spacing.is_finite() && grid.spacing > 0.0) || grid.origin.iter().any(|x| !x.is_finite()) {
        return Err(Error::Invalid("the grid has no finite origin and positive spacing".into()));
    }
    grid.cells
        .iter()
        .try_fold(1usize, |n, &c| n.checked_mul(c).filter(|_| c > 0))
        .filter(|n| *n <= MAX_CELLS)
        .ok_or_else(|| Error::Invalid(format!("the grid of {:?} cells is not 1 to {MAX_CELLS} cells", grid.cells)))
}

/// A fluid result is checked for what reading it relies on: its port, grid and stats, and arrays of the lengths of
/// the cells, frames, histories and zones they follow.
pub fn check(f: &FluidResult) -> Result<()> {
    if f.port_properties
        .is_some_and(|p| !(p.density > 0.0 && p.density.is_finite()) || p.specific_heat.is_some_and(|cp| !(cp > 0.0 && cp.is_finite())))
    {
        return Err(Error::Invalid("the port properties need a finite positive density and specific heat".into()));
    }
    let n = cell_count(&f.grid)?;
    check_count("the solid cells", f.solid.len(), n, false)?;
    for frame in &f.frames {
        if frame.step > EXACT_STEP_LIMIT {
            return Err(Error::Invalid(format!("frame step {} is above {EXACT_STEP_LIMIT}, not exact in a float64 column", frame.step)));
        }
        check_count("a frame's velocity", frame.velocity.len(), n, false)?;
        check_count("a frame's pressure", frame.pressure.len(), n, false)?;
        check_count("a frame's temperature", frame.temperature.len(), n, true)?;
        check_count("a frame's fill level", frame.fill.len(), n, true)?;
        check_count("a frame's density", frame.density.len(), n, true)?;
        if frame.density.iter().zip(&f.solid).any(|(rho, solid)| !solid && !(rho.is_finite() && *rho > 0.0)) {
            return Err(Error::Invalid("a frame's density is not positive in a fluid cell".into()));
        }
    }
    let samples = f.history_times.len();
    for h in &f.forces {
        check_count("a force history", h.force.len(), samples, false)?;
    }
    for h in &f.heat {
        check_count("a heat history", h.power.len(), samples, false)?;
    }
    for s in &f.solids {
        check_count("a solid's radiation history", s.radiated.len(), samples, true)?;
    }
    for z in &f.zones {
        check_count("a zone's flow", z.flow.len(), samples, false)?;
        check_count("a zone's pressure", z.pressure.len(), samples, false)?;
        check_count("a fan's rise", z.fan_rise.len(), samples, true)?;
    }
    if let Some(s) = &f.surface {
        check_count("the liquid's lower extent", s.min.len(), samples, false)?;
        check_count("the liquid's upper extent", s.max.len(), samples, false)?;
        check_count("the liquid's volume", s.volume.len(), samples, false)?;
    }
    if f.solids.iter().any(|s| s.cells.iter().any(|&c| usize::try_from(c).map_or(true, |c| c >= n))) {
        return Err(Error::Invalid("a conducting solid has a cell outside the grid".into()));
    }
    if let Some(report) = &f.steady {
        for sample in &report.samples {
            exact_step(sample.step)?;
            check_count("a steady sample's values", sample.values.len(), report.quantities.len(), false)?;
            check_count("a steady sample's changes", sample.changes.len(), report.quantities.len(), false)?;
        }
        for average in &report.averages {
            exact_step(average.samples)?;
            exact_step(average.precision.block_samples)?;
            exact_step(average.precision.blocks)?;
        }
    }
    Ok(())
}

/// Writes the stats' floats to the summary; returns the members the head holds.
fn write_stats<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, s: &FluidStats) -> Result<StatsHead> {
    let floats = [s.time_step, s.end_time, s.tau_plus, s.tau_minus, s.magic, s.velocity, s.lattice_velocity, s.mach];
    write_summary(store, w, STATS, &floats)?;
    write_summary_optional(store, w, "tau_thermal", s.tau_thermal.map(|v| [v]))?;
    write_summary_optional(store, w, "eddy_viscosity_ratio", s.eddy_viscosity_ratio.map(|v| [v]))?;
    Ok(StatsHead {
        cells: s.cells,
        fluid_cells: s.fluid_cells,
        steps: s.steps,
        collision: s.collision,
        cell_updates: s.cell_updates,
        backend: s.backend.clone(),
    })
}

/// The stats from the head's members and the summary; what the solve reports but does not save reads back `None`.
fn read_stats<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, head: StatsHead) -> Result<FluidStats> {
    let [time_step, end_time, tau_plus, tau_minus, magic, velocity, lattice_velocity, mach] = summary(r, STATS)?;
    Ok(FluidStats {
        validity: None,
        cells: head.cells,
        fluid_cells: head.fluid_cells,
        steps: head.steps,
        time_step,
        end_time,
        tau_plus,
        tau_minus,
        magic,
        collision: head.collision,
        shear_dependent_tau: None,
        velocity,
        lattice_velocity,
        mach,
        cell_updates: head.cell_updates,
        backend: head.backend,
        tau_thermal: summary_optional::<_, 1>(r, "tau_thermal")?.map(|[v]| v),
        eddy_viscosity_ratio: summary_optional::<_, 1>(r, "eddy_viscosity_ratio")?.map(|[v]| v),
        frozen: None,
        free_surface: None,
        wall_links: None,
    })
}

/// `Invalid` unless `step` is exact in a float64 column.
fn exact_step(step: u64) -> Result<()> {
    if step > EXACT_STEP_LIMIT {
        return Err(Error::Invalid(format!("{step} is above {EXACT_STEP_LIMIT}, not exact in a float64 column")));
    }
    Ok(())
}

fn exact_step_value(v: f64) -> Result<u64> {
    if v.is_finite() && v >= 0.0 && v.fract() == 0.0 && v <= EXACT_STEP_LIMIT as f64 {
        Ok(v as u64)
    } else {
        Err(Error::Invalid(format!("a frame step {v} is not an exact step")))
    }
}

fn at<T: Copy>(values: &[T], i: usize) -> Result<T> {
    values.get(i).copied().ok_or_else(|| Error::Invalid(format!("row {i} is past {} rows", values.len())))
}

/// The sparse solid cells: their indices, ascending; written only when some cell is solid.
fn write_solid<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, solid: &[bool]) -> Result<()> {
    let cells = solid
        .iter()
        .enumerate()
        .filter(|(_, s)| **s)
        .map(|(i, _)| u32::try_from(i).map_err(|_| Error::Limit(format!("solid cell {i} does not fit a u32"))))
        .collect::<Result<Vec<u32>>>()?;
    if !cells.is_empty() {
        w.column_u32(store, "solid", "cell", &cells)?;
    }
    Ok(())
}

fn read_solid<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, n: usize) -> Result<Vec<bool>> {
    let mut solid = vec![false; n];
    for c in r.column_u32("solid", "cell")? {
        let slot = usize::try_from(c).ok().and_then(|i| solid.get_mut(i));
        let slot = slot.ok_or_else(|| Error::Invalid(format!("solid cell {c} is past the {n} cells of the grid")))?;
        *slot = true;
    }
    Ok(solid)
}

/// The optional body of each monitor: its text, and a flag for whether it is present.
fn write_bodies<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, table: &str, bodies: &[Option<&str>]) -> Result<()> {
    let text: Vec<String> = bodies.iter().map(|b| b.unwrap_or("").to_string()).collect();
    w.strings(store, &format!("tables/{table}/body"), &text)?;
    let present: Vec<bool> = bodies.iter().map(Option::is_some).collect();
    w.column_bool(store, table, "body_present", &present)
}

fn read_bodies<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, table: &str, count: usize) -> Result<Vec<Option<String>>> {
    let text = r.strings(&format!("tables/{table}/body"))?;
    check_count(&format!("the {table} bodies"), text.len(), count, false)?;
    let present = r.column_bool(table, "body_present")?;
    check_count(&format!("the {table} body flags"), present.len(), count, false)?;
    Ok(text.into_iter().zip(present).map(|(t, p)| p.then_some(t)).collect())
}

fn write_forces<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, forces: &[ForceHistory]) -> Result<()> {
    if forces.is_empty() {
        return Ok(());
    }
    let names: Vec<String> = forces.iter().map(|f| f.name.clone()).collect();
    w.strings(store, "tables/forces/name", &names)?;
    let bodies: Vec<Option<&str>> = forces.iter().map(|f| f.body.as_deref()).collect();
    write_bodies(store, w, "forces", &bodies)?;
    let at = ragged_offsets(forces.iter().map(|f| f.force.len()))?;
    let values: Vec<f64> = forces.iter().flat_map(|f| flat(&f.force)).collect();
    w.ragged_f64(store, "tables/forces/force", 3, &at, &values)
}

fn read_forces<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<ForceHistory>> {
    let names = r.strings("tables/forces/name")?;
    let count = names.len();
    let mut bodies = read_bodies(r, "forces", count)?.into_iter();
    let mut force = ragged::<_, 3>(r, "tables/forces/force", count)?.into_iter();
    names
        .into_iter()
        .map(|name| Ok(ForceHistory { name, body: next_of(&mut bodies, "a force body")?, force: next_of(&mut force, "a force")? }))
        .collect()
}

fn write_heat<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, heat: &[HeatHistory]) -> Result<()> {
    if heat.is_empty() {
        return Ok(());
    }
    let names: Vec<String> = heat.iter().map(|h| h.name.clone()).collect();
    w.strings(store, "tables/heat/name", &names)?;
    let bodies: Vec<Option<&str>> = heat.iter().map(|h| h.body.as_deref()).collect();
    write_bodies(store, w, "heat", &bodies)?;
    let at = ragged_offsets(heat.iter().map(|h| h.power.len()))?;
    let values: Vec<f64> = heat.iter().flat_map(|h| h.power.iter().copied()).collect();
    w.ragged_f64(store, "tables/heat/power", 1, &at, &values)
}

fn read_heat<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<HeatHistory>> {
    let names = r.strings("tables/heat/name")?;
    let count = names.len();
    let mut bodies = read_bodies(r, "heat", count)?.into_iter();
    let mut power = scalars(ragged::<_, 1>(r, "tables/heat/power", count)?).into_iter();
    names
        .into_iter()
        .map(|name| Ok(HeatHistory { name, body: next_of(&mut bodies, "a heat body")?, power: next_of(&mut power, "a heat power")? }))
        .collect()
}

fn write_zones<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, zones: &[ZoneHistory]) -> Result<()> {
    if zones.is_empty() {
        return Ok(());
    }
    let names: Vec<String> = zones.iter().map(|z| z.name.clone()).collect();
    w.strings(store, "tables/zones/name", &names)?;
    let fan: Vec<bool> = zones.iter().map(|z| z.fan).collect();
    w.column_bool(store, "zones", "fan", &fan)?;
    let actuator: Vec<bool> = zones.iter().map(|z| z.actuator_disk).collect();
    w.column_bool(store, "zones", "actuator_disk", &actuator)?;
    let share: Vec<f64> = zones.iter().map(|z| z.share).collect();
    w.column_f64(store, "zones", "share", 1, &share)?;
    let at = ragged_offsets(zones.iter().map(|z| z.flow.len()))?;
    let flow: Vec<f64> = zones.iter().flat_map(|z| z.flow.iter().copied()).collect();
    w.ragged_f64(store, "tables/zones/flow", 1, &at, &flow)?;
    let at = ragged_offsets(zones.iter().map(|z| z.pressure.len()))?;
    let pressure: Vec<f64> = zones.iter().flat_map(|z| z.pressure.iter().copied()).collect();
    w.ragged_f64(store, "tables/zones/pressure", 1, &at, &pressure)?;
    let at = ragged_offsets(zones.iter().map(|z| z.fan_rise.len()))?;
    let fan_rise: Vec<f64> = zones.iter().flat_map(|z| z.fan_rise.iter().copied()).collect();
    w.ragged_f64(store, "tables/zones/fan_rise", 1, &at, &fan_rise)
}

fn read_zones<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<ZoneHistory>> {
    let names = r.strings("tables/zones/name")?;
    let count = names.len();
    let mut fan = column(r.column_bool("zones", "fan")?, count, "the zone fans")?.into_iter();
    let mut actuator = column(r.column_bool("zones", "actuator_disk")?, count, "the actuator disks")?.into_iter();
    let mut share = column(r.column_f64("zones", "share", 1)?, count, "the zone shares")?.into_iter();
    let mut flow = scalars(ragged::<_, 1>(r, "tables/zones/flow", count)?).into_iter();
    let mut pressure = scalars(ragged::<_, 1>(r, "tables/zones/pressure", count)?).into_iter();
    let mut fan_rise = scalars(ragged::<_, 1>(r, "tables/zones/fan_rise", count)?).into_iter();
    names
        .into_iter()
        .map(|name| {
            Ok(ZoneHistory {
                name,
                fan: next_of(&mut fan, "a zone fan")?,
                actuator_disk: next_of(&mut actuator, "an actuator disk")?,
                flow: next_of(&mut flow, "a zone flow")?,
                pressure: next_of(&mut pressure, "a zone pressure")?,
                fan_rise: next_of(&mut fan_rise, "a fan rise")?,
                share: next_of(&mut share, "a zone share")?,
            })
        })
        .collect()
}

/// A table column checked against its row count.
fn column<T>(values: Vec<T>, count: usize, what: &str) -> Result<Vec<T>> {
    check_count(what, values.len(), count, false)?;
    Ok(values)
}

fn write_surface<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, s: &SurfaceHistory) -> Result<()> {
    if s.volume.is_empty() {
        return Ok(());
    }
    w.column_f64(store, "surface", "min", 3, &flat(&s.min))?;
    w.column_f64(store, "surface", "max", 3, &flat(&s.max))?;
    w.column_f64(store, "surface", "volume", 1, &s.volume)
}

fn read_surface<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<SurfaceHistory> {
    Ok(SurfaceHistory {
        min: records::<3>(&r.column_f64("surface", "min", 3)?)?,
        max: records::<3>(&r.column_f64("surface", "max", 3)?)?,
        volume: r.column_f64("surface", "volume", 1)?,
    })
}

fn write_solids<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, solids: &[SolidResult]) -> Result<()> {
    if solids.is_empty() {
        return Ok(());
    }
    let bodies: Vec<String> = solids.iter().map(|s| s.body.clone()).collect();
    w.strings(store, "tables/solids/body", &bodies)?;
    let power: Vec<f64> = solids.iter().map(|s| s.power).collect();
    w.column_f64(store, "solids", "power", 1, &power)?;
    let share: Vec<f64> = solids.iter().map(|s| s.power_share).collect();
    w.column_f64(store, "solids", "power_share", 1, &share)?;
    let scale: Vec<f64> = solids.iter().map(|s| s.capacity_scale).collect();
    w.column_f64(store, "solids", "capacity_scale", 1, &scale)?;
    let limit: Vec<f64> = solids.iter().map(|s| s.limit.unwrap_or(f64::NAN)).collect();
    w.column_f64(store, "solids", "limit", 1, &limit)?;
    let limit_present: Vec<bool> = solids.iter().map(|s| s.limit.is_some()).collect();
    w.column_bool(store, "solids", "limit_present", &limit_present)?;
    let at = ragged_offsets(solids.iter().map(|s| s.cells.len()))?;
    let cells: Vec<u32> = solids.iter().flat_map(|s| s.cells.iter().copied()).collect();
    w.ragged_u32(store, "tables/solids/cells", &at, &cells)?;
    let at = ragged_offsets(solids.iter().map(|s| s.radiated.len()))?;
    let radiated: Vec<f64> = solids.iter().flat_map(|s| s.radiated.iter().copied()).collect();
    w.ragged_f64(store, "tables/solids/radiated", 1, &at, &radiated)
}

fn read_solids<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<SolidResult>> {
    let bodies = r.strings("tables/solids/body")?;
    let count = bodies.len();
    let mut power = column(r.column_f64("solids", "power", 1)?, count, "the solid powers")?.into_iter();
    let mut share = column(r.column_f64("solids", "power_share", 1)?, count, "the power shares")?.into_iter();
    let mut scale = column(r.column_f64("solids", "capacity_scale", 1)?, count, "the capacity scales")?.into_iter();
    let mut limit = column(r.column_f64("solids", "limit", 1)?, count, "the limits")?.into_iter();
    let mut limit_present = column(r.column_bool("solids", "limit_present")?, count, "the limit flags")?.into_iter();
    let mut radiated = scalars(ragged::<_, 1>(r, "tables/solids/radiated", count)?).into_iter();
    let mut cells = ragged_u32(r, "tables/solids/cells", count)?.into_iter();
    bodies
        .into_iter()
        .map(|body| {
            let value = next_of(&mut limit, "a limit")?;
            Ok(SolidResult {
                body,
                cells: next_of(&mut cells, "a solid's cells")?,
                power: next_of(&mut power, "a solid's power")?,
                power_share: next_of(&mut share, "a power share")?,
                capacity_scale: next_of(&mut scale, "a capacity scale")?,
                limit: next_of(&mut limit_present, "a limit flag")?.then_some(value),
                radiated: next_of(&mut radiated, "a solid's radiation")?,
            })
        })
        .collect()
}

/// The steady report: its tolerance and window in the summary, its samples in the table `steady_samples` (each
/// sample's values flattened with a count per quantity, its changes with a presence flag each) and its averages in
/// `steady_averages`. Returns the members the head holds.
fn write_steady<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, report: &SteadyReport) -> Result<SteadyHead> {
    write_summary(store, w, "steady", &[report.tolerance, report.window])?;
    let samples = &report.samples;
    if !samples.is_empty() {
        w.column_f64(store, SAMPLES, "step", 1, &samples.iter().map(|s| s.step as f64).collect::<Vec<f64>>())?;
        w.column_f64(store, SAMPLES, "time", 1, &samples.iter().map(|s| s.time).collect::<Vec<f64>>())?;
        let counts_at = ragged_offsets(samples.iter().map(|s| s.values.len()))?;
        let counts = samples.iter().flat_map(|s| s.values.iter().map(|v| u32::try_from(v.len()))).collect::<std::result::Result<Vec<u32>, _>>();
        let counts = counts.map_err(|_| Error::Limit("a steady sample's value is too long".into()))?;
        w.ragged_u32(store, "tables/steady_samples/value_counts", &counts_at, &counts)?;
        let values_at = ragged_offsets(samples.iter().map(|s| s.values.iter().map(Vec::len).sum()))?;
        let values: Vec<f64> = samples.iter().flat_map(|s| s.values.iter().flatten().copied()).collect();
        w.ragged_f64(store, "tables/steady_samples/values", 1, &values_at, &values)?;
        let changes: Vec<f64> = samples.iter().flat_map(|s| s.changes.iter().map(|c| c.unwrap_or(f64::NAN))).collect();
        let changes_at = ragged_offsets(samples.iter().map(|s| s.changes.len()))?;
        w.ragged_f64(store, "tables/steady_samples/changes", 1, &changes_at, &changes)?;
        let present: Vec<u32> = samples.iter().flat_map(|s| s.changes.iter().map(|c| u32::from(c.is_some()))).collect();
        w.ragged_u32(store, "tables/steady_samples/change_present", &changes_at, &present)?;
    }
    let averages = &report.averages;
    if !averages.is_empty() {
        w.column_f64(store, AVERAGES, "from", 1, &averages.iter().map(|a| a.from).collect::<Vec<f64>>())?;
        w.column_f64(store, AVERAGES, "samples", 1, &averages.iter().map(|a| a.samples as f64).collect::<Vec<f64>>())?;
        for (name, of) in AVERAGE_STATS {
            let at = ragged_offsets(averages.iter().map(|a| of(a).len()))?;
            let values: Vec<f64> = averages.iter().flat_map(|a| of(a).iter().copied()).collect();
            w.ragged_f64(store, &format!("tables/steady_averages/{name}"), 1, &at, &values)?;
        }
        w.column_f64(store, AVERAGES, "block_samples", 1, &averages.iter().map(|a| a.precision.block_samples as f64).collect::<Vec<f64>>())?;
        w.column_f64(store, AVERAGES, "blocks", 1, &averages.iter().map(|a| a.precision.blocks as f64).collect::<Vec<f64>>())?;
        for (name, of) in PRECISION_STATS {
            let at = ragged_offsets(averages.iter().map(|a| of(&a.precision).len()))?;
            let values: Vec<f64> = averages.iter().flat_map(|a| of(&a.precision).iter().copied()).collect();
            w.ragged_f64(store, &format!("tables/steady_averages/{name}"), 1, &at, &values)?;
        }
    }
    Ok(SteadyHead { reason: report.reason, quantities: report.quantities.clone(), message: report.message.clone() })
}

fn read_steady<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, head: SteadyHead) -> Result<SteadyReport> {
    let [tolerance, window] = summary(r, "steady")?;
    let steps = r.column_f64(SAMPLES, "step", 1)?;
    let count = steps.len();
    let times = r.column_f64(SAMPLES, "time", 1)?;
    check_count("the steady sample times", times.len(), count, false)?;
    let counts = ragged_u32(r, "tables/steady_samples/value_counts", count)?;
    let values = scalars(ragged::<_, 1>(r, "tables/steady_samples/values", count)?);
    let changes = scalars(ragged::<_, 1>(r, "tables/steady_samples/changes", count)?);
    let present = ragged_u32(r, "tables/steady_samples/change_present", count)?;
    let mut samples = Vec::with_capacity(count);
    for ((((step, time), counts), values), (changes, present)) in
        steps.into_iter().zip(times).zip(counts).zip(values).zip(changes.into_iter().zip(present))
    {
        check_count("a steady sample's change flags", present.len(), changes.len(), false)?;
        let changes = changes.into_iter().zip(present).map(|(c, p)| (p != 0).then_some(c)).collect();
        samples.push(MonitorSample { step: exact_step_value(step)?, time, values: split(values, &counts)?, changes });
    }
    let froms = r.column_f64(AVERAGES, "from", 1)?;
    let count = froms.len();
    let sample_counts = r.column_f64(AVERAGES, "samples", 1)?;
    check_count("the steady average sample counts", sample_counts.len(), count, false)?;
    let mut stats = AVERAGE_STATS
        .iter()
        .map(|(name, _)| Ok(scalars(ragged::<_, 1>(r, &format!("tables/steady_averages/{name}"), count)?).into_iter()))
        .collect::<Result<Vec<_>>>()?;
    let mut precisions = read_precisions(r, count)?.into_iter();
    let mut averages = Vec::with_capacity(count);
    for (from, samples) in froms.into_iter().zip(sample_counts) {
        let mut next = |i: usize| -> Result<Vec<f64>> {
            next_of(stats.get_mut(i).ok_or_else(|| Error::Invalid("the steady averages".into()))?, "steady_averages")
        };
        let precision = precisions.next().unwrap_or_default();
        averages.push(Average { from, samples: exact_step_value(samples)?, mean: next(0)?, rms: next(1)?, min: next(2)?, max: next(3)?, precision });
    }
    Ok(SteadyReport { reason: head.reason, tolerance, window, quantities: head.quantities, samples, message: head.message, averages })
}

/// The precision of each of the `count` averages; none in a result stored before it was.
fn read_precisions<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, count: usize) -> Result<Vec<Precision>> {
    let lengths = r.column_f64(AVERAGES, "block_samples", 1)?;
    if lengths.is_empty() {
        return Ok(Vec::new());
    }
    let blocks = r.column_f64(AVERAGES, "blocks", 1)?;
    check_count("the steady averages' block lengths", lengths.len(), count, false)?;
    check_count("the steady averages' blocks", blocks.len(), count, false)?;
    let mut stats = PRECISION_STATS
        .iter()
        .map(|(name, _)| Ok(scalars(ragged::<_, 1>(r, &format!("tables/steady_averages/{name}"), count)?).into_iter()))
        .collect::<Result<Vec<_>>>()?;
    let mut out = Vec::with_capacity(count);
    for (length, blocks) in lengths.into_iter().zip(blocks) {
        let mut next = |i: usize| -> Result<Vec<f64>> {
            next_of(stats.get_mut(i).ok_or_else(|| Error::Invalid("the steady averages' precision".into()))?, "steady_averages")
        };
        out.push(Precision {
            block_samples: exact_step_value(length)?,
            blocks: exact_step_value(blocks)?,
            standard_error: next(0)?,
            half_width: next(1)?,
            correlation: next(2)?,
            drift: next(3)?,
        });
    }
    Ok(out)
}

/// `values` cut into consecutive pieces of `counts`; the counts must use every value.
fn split(values: Vec<f64>, counts: &[u32]) -> Result<Vec<Vec<f64>>> {
    let mut rest = values.as_slice();
    let mut out = Vec::with_capacity(counts.len());
    for &count in counts {
        let count = usize::try_from(count).map_err(|_| Error::Invalid("a steady value count is out of range".into()))?;
        let (piece, tail) = rest.split_at_checked(count).ok_or_else(|| Error::Invalid("a steady sample's values are short".into()))?;
        out.push(piece.to_vec());
        rest = tail;
    }
    if !rest.is_empty() {
        return Err(Error::Invalid("a steady sample has values past its counts".into()));
    }
    Ok(out)
}

/// The baffles as a table: the name, the area, and the temperature and heat flux of each side with a presence flag
/// each (an absent pair holds NaN).
fn write_baffles<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, baffles: &[BaffleResult]) -> Result<()> {
    if baffles.is_empty() {
        return Ok(());
    }
    let names: Vec<String> = baffles.iter().map(|b| b.name.clone()).collect();
    w.strings(store, "tables/baffles/name", &names)?;
    let area: Vec<f64> = baffles.iter().map(|b| b.area).collect();
    w.column_f64(store, "baffles", "area", 1, &area)?;
    write_pairs(store, w, "temperature", baffles.iter().map(|b| b.temperature).collect())?;
    write_pairs(store, w, "heat_flux", baffles.iter().map(|b| b.heat_flux).collect())
}

fn write_pairs<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, name: &str, values: Vec<Option<[f64; 2]>>) -> Result<()> {
    let flat: Vec<f64> = values.iter().flat_map(|v| v.unwrap_or([f64::NAN; 2])).collect();
    w.column_f64(store, "baffles", name, 2, &flat)?;
    let present: Vec<bool> = values.iter().map(Option::is_some).collect();
    w.column_bool(store, "baffles", &format!("{name}_present"), &present)
}

fn read_baffles<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<BaffleResult>> {
    let names = r.strings("tables/baffles/name")?;
    let count = names.len();
    let area = column(r.column_f64("baffles", "area", 1)?, count, "the baffle areas")?;
    let mut temperature = read_pairs(r, "temperature", count)?.into_iter();
    let mut heat_flux = read_pairs(r, "heat_flux", count)?.into_iter();
    names
        .into_iter()
        .zip(area)
        .map(|(name, area)| {
            Ok(BaffleResult {
                name,
                area,
                temperature: next_of(&mut temperature, "a baffle temperature")?,
                heat_flux: next_of(&mut heat_flux, "a baffle heat flux")?,
            })
        })
        .collect()
}

fn read_pairs<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, name: &str, count: usize) -> Result<Vec<Option<[f64; 2]>>> {
    let values = records::<2>(&column(r.column_f64("baffles", name, 2)?, count * 2, name)?)?;
    let present = column(r.column_bool("baffles", &format!("{name}_present"))?, count, name)?;
    Ok(values.into_iter().zip(present).map(|(v, p)| p.then_some(v)).collect())
}
