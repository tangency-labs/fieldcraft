//! The `heat` kind: a conduction solve's temperature over the step's nodes, its time frames, and its flux, reaction
//! and element tables.
//!
//! The frame set `frames` holds the temperature of each time (the frame axis is the time). The flux and the reaction
//! are fields over the nodes, absent when empty. The table `elements` holds each element's flux points (xyz then flux).

use fieldcraft_fem::heat::PointFlux;
use fieldcraft_solver::analysis::Stats;
use fieldcraft_solver::heat::{ElementFlux, HeatResult, LoadFlow};
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::common::{
    ascending, check_count, flat, frame_count, frame_of, head_value, read_element_table, read_head, read_named, records, summary,
    write_element_table, write_named, write_summary,
};
use crate::rstore::{Encoding, FrameData, StepReader, StepWriter};
use crate::store::{ReadStore, WriteStore};
use crate::zarr::codec::DataType;
use crate::{Error, Result};

pub const KIND: &str = "heat";
pub const SCHEMA: u32 = 2;

/// Schema 2 allows a step without a temperature history and records the end
/// time independently of the temperature frame set.
pub fn schema(r: &HeatResult) -> u32 {
    if r.frames.is_empty() || r.flux.is_empty() { SCHEMA } else { 1 }
}

/// The frame set of the temperatures, and its axis (the time of each frame).
const FRAMES: &str = "frames";
const TIME_AXIS: &str = "time";
/// The table of the loads' heat flows.
const LOADS: &str = "loads";

/// The head: the step's name and the stats; the totals are in the summary and the loads in the table `loads`.
#[derive(Serialize, Deserialize, Default)]
#[serde(default)]
struct Head {
    step: String,
    stats: Stats,
    #[serde(skip_serializing_if = "Option::is_none")]
    fields: Option<Fields>,
}

#[derive(Serialize, Deserialize)]
struct Fields {
    temperature: bool,
    heat_flux: bool,
    end_time: f64,
}

/// Checks the result, then writes it.
pub fn write<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, r: &HeatResult, enc: Encoding) -> Result<(Value, Vec<(String, u64)>)> {
    check(r)?;
    write_unchecked(store, w, r, enc)
}

/// Writes a result that `check` has passed (the caller checks it once).
pub(super) fn write_unchecked<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    r: &HeatResult,
    enc: Encoding,
) -> Result<(Value, Vec<(String, u64)>)> {
    w.labels(store, "nodes", &r.nodes)?;
    let frames = if r.frames.is_empty() { Vec::new() } else { vec![(FRAMES.to_string(), write_frames(store, w, &r.times, &r.frames, enc)?)] };
    if !r.flux.is_empty() {
        w.field_f64(store, "flux", "nodes", 3, Some("heat_flux"), &flat(&r.flux), enc)?;
    }
    if !r.reaction.is_empty() {
        w.field_f64(store, "reaction", "nodes", 1, Some("power"), &r.reaction, enc)?;
    }
    if !r.elements.is_empty() {
        write_elements(store, w, &r.elements)?;
    }
    w.strings(store, "warnings", &r.warnings)?;
    write_summary(store, w, "applied_total", &[r.applied_total])?;
    write_summary(store, w, "reaction_total", &[r.reaction_total])?;
    write_loads(store, w, &r.loads)?;
    let fields = (schema(r) == SCHEMA).then_some(Fields { temperature: !r.frames.is_empty(), heat_flux: !r.flux.is_empty(), end_time: r.end_time });
    let head = Head { step: r.step.clone(), stats: r.stats.clone(), fields };
    Ok((head_value(&head, "the heat head")?, frames))
}

pub fn read<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<HeatResult> {
    read_schema(r, 0)
}

pub(super) fn read_schema<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, schema: u32) -> Result<HeatResult> {
    let head: Head = read_head(r, "the heat head")?;
    if schema == SCHEMA && head.fields.is_none() {
        return Err(Error::Invalid("missing heat field declaration".into()));
    }
    let nodes = r.labels("nodes")?;
    let n = nodes.len();
    let count = frame_count(r, FRAMES)?;
    let mut times = r.axis(FRAMES)?;
    let temperatures = if count == 0 { Vec::new() } else { r.frames_f64(FRAMES, "temperature")? };
    let frames = (0..count).map(|k| frame_of(&temperatures, k, n).map(<[f64]>::to_vec)).collect::<Result<Vec<_>>>()?;
    let flux = records::<3>(&r.field_f64("flux", "nodes", 3)?)?;
    let reaction = r.field_f64("reaction", "nodes", 1)?;
    let end_time = if let Some(fields) = head.fields {
        if fields.temperature == frames.is_empty() || fields.heat_flux == flux.is_empty() {
            return Err(Error::Invalid("heat fields do not match their declaration".into()));
        }
        if !fields.temperature && fields.heat_flux {
            times.push(fields.end_time);
        }
        fields.end_time
    } else {
        times.last().copied().ok_or_else(|| Error::Invalid("missing temperature frames".into()))?
    };
    let result = HeatResult {
        end_time,
        step: head.step,
        nodes,
        times,
        frames,
        flux,
        elements: read_elements(r)?,
        reaction,
        loads: read_loads(r)?,
        applied_total: summary::<_, 1>(r, "applied_total")?[0],
        reaction_total: summary::<_, 1>(r, "reaction_total")?[0],
        stats: head.stats,
        warnings: r.strings("warnings")?,
        table_ranges: Vec::new(),
        history: None,
    };
    check(&result)?;
    Ok(result)
}

/// Writes the temperature frames, one per time; returns the durable frame count.
fn write_frames<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, times: &[f64], frames: &[Vec<f64>], enc: Encoding) -> Result<u64> {
    let mut set = w.frames(store, FRAMES, TIME_AXIS, frames.len() as u64)?;
    set.declare(store, "temperature", DataType::F64, "nodes", 1, Some("temperature"), enc)?;
    for (time, frame) in times.iter().zip(frames) {
        set.push(store, *time, &[FrameData::F64(frame)])?;
    }
    set.finish(store)
}

fn write_elements<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, elements: &[ElementFlux]) -> Result<()> {
    write_element_table(store, w, elements, |e| e.label, |e| e.kind, |e| e.points.as_slice(), point_values)
}

fn read_elements<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<ElementFlux>> {
    read_element_table(r, |label, kind, points| ElementFlux { label, kind, points }, point_of)
}

/// The record of one flux point: xyz, then flux.
fn point_values(p: &PointFlux) -> [f64; 6] {
    let [x, y, z] = p.xyz;
    let [fx, fy, fz] = p.flux;
    [x, y, z, fx, fy, fz]
}

fn point_of(v: [f64; 6]) -> PointFlux {
    let [x, y, z, fx, fy, fz] = v;
    PointFlux { xyz: [x, y, z], flux: [fx, fy, fz] }
}

/// A heat transfer result is checked for what reading it relies on: ascending nodes, one time per frame, and arrays of
/// the nodes' length.
pub fn check(h: &HeatResult) -> Result<()> {
    if !ascending(&h.nodes) {
        return Err(Error::Invalid("its nodes do not ascend".into()));
    }
    let states = if h.frames.is_empty() { usize::from(!h.flux.is_empty()) } else { h.frames.len() };
    if h.nodes.is_empty()
        || h.times.len() != states
        || !h.end_time.is_finite()
        || !ascending(&h.times)
        || h.times.iter().any(|t| !t.is_finite())
        || h.times.last().is_some_and(|t| *t != h.end_time)
    {
        return Err(Error::Invalid("invalid heat domain or frame times".into()));
    }
    // Historical schema 1 results can have nodal flux without an element table.
    if (h.flux.is_empty() && !h.elements.is_empty()) || (h.frames.is_empty() && !h.flux.is_empty() && h.elements.is_empty()) {
        return Err(Error::Invalid("incomplete heat flux output".into()));
    }
    if h.elements.iter().any(|e| e.points.is_empty()) || h.elements.windows(2).any(|w| matches!(w, [a, b] if a.label >= b.label)) {
        return Err(Error::Invalid("invalid heat integration-point domain".into()));
    }
    let names: std::collections::BTreeSet<_> = h.loads.iter().map(|load| &load.name).collect();
    if names.len() != h.loads.len() {
        return Err(Error::Invalid("duplicate heat load name".into()));
    }
    for f in &h.frames {
        check_count("a temperature frame", f.len(), h.nodes.len(), false)?;
    }
    check_count("the heat flux", h.flux.len(), h.nodes.len(), true)?;
    check_count("the reaction", h.reaction.len(), h.nodes.len(), true)?;
    Ok(())
}

/// The loads' heat flows as the table `loads`: each load's name, kind and heat.
fn write_loads<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, loads: &[LoadFlow]) -> Result<()> {
    let named: Vec<(String, f64)> = loads.iter().map(|l| (l.name.clone(), l.heat)).collect();
    write_named(store, w, LOADS, "heat", &named)?;
    if !loads.is_empty() {
        let kinds: Vec<String> = loads.iter().map(|l| l.kind.clone()).collect();
        w.strings(store, "tables/loads/kind", &kinds)?;
    }
    Ok(())
}

fn read_loads<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<LoadFlow>> {
    let named = read_named(r, LOADS, "heat")?;
    let kinds = r.strings("tables/loads/kind")?;
    check_count("the load kinds", kinds.len(), named.len(), false)?;
    Ok(named.into_iter().zip(kinds).map(|((name, heat), kind)| LoadFlow { name, kind, heat }).collect())
}
