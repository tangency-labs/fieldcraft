//! The `static` kind: a linear static result, one state over the step's nodes, its tables, and its nonlinear history.
//!
//! The node fields are arrays over `nodes`. A reaction or reaction moment is a support of the rows that carry a
//! force, so a zero row is not stored; its head flag tells an all-zero support from no reaction at all. A history's
//! frames are a frame set `frames`; `write` returns its count for the caller's commit, the one record of it.

use std::collections::BTreeMap;

use fieldcraft_fem::beam::BeamForces;
use fieldcraft_fem::element::PointStress;
use fieldcraft_fem::frame::Axes;
use fieldcraft_fem::pipe::PipeStress;
use fieldcraft_fem::shell::ShellStress;
use fieldcraft_solver::analysis::{BeamResult, ElementStress, PointResult, ShellResult, StaticResult, Stats};
use fieldcraft_solver::contact::ContactResult;
use fieldcraft_solver::coupled::{TransientCoupledFrame, TransientCoupledHistory};
use fieldcraft_solver::nonlinear::{CriticalKind, CriticalPoint, EndState, Frame, History, Increment, Iteration, PointFrame};
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::common::{
    ascending, check_count, flat, frame_of, from_serde_name, kind_names, next_of, parse_kinds, ragged, ragged_offsets, ragged_u32, read_named,
    records, scalars, serde_name, summary, write_named, write_summary,
};
use super::contacts;
use crate::rstore::frames::FrameData;
use crate::rstore::{Encoding, StepReader, StepWriter};
use crate::store::{ReadStore, WriteStore};
use crate::zarr::codec::DataType;
use crate::{Error, Result};

pub const KIND: &str = "static";
/// Schema for linear static, steady coupled and nonlinear static results (unchanged from the
/// original format-8 layout).
pub const BASE_SCHEMA: u32 = 1;
/// Highest static schema this reader accepts; schema 2 adds `transient_frames` for transient
/// coupled thermo-mechanical steps.
pub const SCHEMA: u32 = 2;

const TRANSIENT_FRAMES: &str = "transient_frames";

/// The schema written for `r`: schema 1 without transient coupled frames (byte-for-byte
/// identical to pre-transient files), schema 2 with transient coupled frames.
pub fn schema_for(r: &StaticResult) -> u32 {
    if r.transient_coupled.is_some() { SCHEMA } else { BASE_SCHEMA }
}

/// The head: the step's name, the totals, the stats, which optional members are present, and the history's counts.
#[derive(Serialize, Deserialize, Default)]
#[serde(default)]
struct Head {
    step: String,
    stats: Stats,
    temperature: bool,
    reaction: bool,
    reaction_moment: bool,
    nonlinear: bool,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    transient_coupled: bool,
    #[serde(flatten)]
    history: HistoryHead,
    /// The contact status names, in the order a status's index refers to; written when a result has contacts.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    contact_status_names: Vec<String>,
}

/// The history's head members: its total iterations and whether the end state has temperatures.
#[derive(Serialize, Deserialize, Default)]
#[serde(default)]
struct HistoryHead {
    iterations: usize,
    end_state_temperatures: bool,
}

/// The counts a history is checked against: the nodes, the dofs, the elements and the end-of-step contacts.
#[derive(Clone, Copy)]
struct Shape {
    nodes: usize,
    dofs: usize,
    elements: usize,
    contacts: usize,
}

/// A reaction's support array and the field over its rows.
#[derive(Clone, Copy)]
struct Support {
    name: &'static str,
    field: &'static str,
    quantity: &'static str,
}

/// The table of the end state's follower load magnitudes, by load name.
const FOLLOWER_LOADS: &str = "follower_loads";

const FORCE: Support = Support { name: "reacted_force", field: "reaction", quantity: "force" };
const MOMENT: Support = Support { name: "reacted_moment", field: "reaction_moment", quantity: "moment" };

/// Checks the result, then writes it; returns the head and the frame sets' durable counts, which the caller commits.
pub fn write<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, r: &StaticResult, enc: Encoding) -> Result<(Value, Vec<(String, u64)>)> {
    check(r)?;
    write_unchecked(store, w, r, enc)
}

/// Writes a result that `check` has passed (the caller checks it once).
pub(super) fn write_unchecked<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    r: &StaticResult,
    enc: Encoding,
) -> Result<(Value, Vec<(String, u64)>)> {
    let n = r.nodes.len();
    w.labels(store, "nodes", &r.nodes)?;
    w.field_f64(store, "displacement", "nodes", 3, Some("length"), &flat(&r.displacement), enc)?;
    if !r.rotation.is_empty() {
        w.field_f64(store, "rotation", "nodes", 3, Some("angle"), &flat(&r.rotation), enc)?;
    }
    let reaction = write_reaction(store, w, FORCE, &r.reaction, n, enc)?;
    let reaction_moment = write_reaction(store, w, MOMENT, &r.reaction_moment, n, enc)?;
    if !r.stress.is_empty() {
        w.field_f64(store, "stress", "nodes", 6, Some("pressure"), &flat(&r.stress), enc)?;
    }
    if !r.von_mises.is_empty() {
        w.field_f64(store, "von_mises", "nodes", 1, Some("pressure"), &r.von_mises, enc)?;
    }
    if let Some(temperature) = r.temperature.as_ref().filter(|t| !t.is_empty()) {
        w.field_f64(store, "temperature", "nodes", 1, Some("temperature"), temperature, enc)?;
    }
    if !r.plastic_strain.is_empty() {
        w.field_f64(store, "plastic_strain", "nodes", 1, Some("dimensionless"), &r.plastic_strain, enc)?;
    }
    if !r.elements.is_empty() {
        write_elements(store, w, &r.elements)?;
    }
    if !r.shells.is_empty() {
        write_shells(store, w, &r.shells)?;
    }
    if !r.beams.is_empty() {
        write_beams(store, w, &r.beams)?;
    }
    if !r.reference_points.is_empty() {
        write_points(store, w, &r.reference_points)?;
    }
    w.strings(store, "warnings", &r.warnings)?;
    write_summary(store, w, "applied_total", &r.applied_total)?;
    write_summary(store, w, "reaction_total", &r.reaction_total)?;

    let shape = Shape { nodes: n, dofs: r.stats.dofs, elements: r.elements.len(), contacts: r.contacts.len() };
    let status = contacts::status_names()?;
    let end_contacts: Vec<(Option<u32>, &ContactResult)> = r.contacts.iter().map(|c| (None, c)).collect();
    contacts::write(store, w, "contacts", &status, &end_contacts)?;
    let (nonlinear, history, mut frames) = match &r.nonlinear {
        Some(h) => {
            let (history, frames) = write_history(store, w, h, shape, &status, enc)?;
            (true, history, frames)
        }
        None => (false, HistoryHead::default(), Vec::new()),
    };
    let transient_coupled = match &r.transient_coupled {
        Some(tc) => {
            let count = write_transient_coupled(store, w, tc, n, enc)?;
            if count > 0 {
                frames.push((TRANSIENT_FRAMES.to_string(), count));
            }
            true
        }
        None => false,
    };
    let framed_contacts = r.nonlinear.as_ref().is_some_and(|h| h.frames.iter().any(|f| !f.contacts.is_empty()));
    let contact_status_names = if r.contacts.is_empty() && !framed_contacts { Vec::new() } else { status };
    let head = Head {
        step: r.step.clone(),
        stats: r.stats.clone(),
        temperature: r.temperature.is_some(),
        reaction,
        reaction_moment,
        nonlinear,
        transient_coupled,
        history,
        contact_status_names,
    };
    let head = serde_json::to_value(head).map_err(|e| Error::Invalid(format!("the static head: {e}")))?;
    Ok((head, frames))
}

pub fn read<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<StaticResult> {
    let head: Head = serde_json::from_value(r.head().clone()).map_err(|e| Error::Invalid(format!("the static head: {e}")))?;
    let nodes = r.labels("nodes")?;
    let n = nodes.len();
    let displacement = nodal::<_, 3>(r, "displacement")?;
    check_count("the displacement", displacement.len(), n, false)?;
    let rotation = nodal::<_, 3>(r, "rotation")?;
    check_count("the rotation", rotation.len(), n, true)?;
    let reaction = read_reaction(r, FORCE, head.reaction, n)?;
    let reaction_moment = read_reaction(r, MOMENT, head.reaction_moment, n)?;
    let stress = nodal::<_, 6>(r, "stress")?;
    check_count("the stress", stress.len(), n, true)?;
    let von_mises = r.field_f64("von_mises", "nodes", 1)?;
    check_count("the von Mises stress", von_mises.len(), n, true)?;
    let temperature = if head.temperature {
        let t = r.field_f64("temperature", "nodes", 1)?;
        check_count("the temperature", t.len(), n, true)?;
        Some(t)
    } else {
        None
    };
    let plastic_strain = r.field_f64("plastic_strain", "nodes", 1)?;
    check_count("the plastic strain", plastic_strain.len(), n, true)?;
    let elements = read_elements(r)?;
    let shells = read_shells(r)?;
    let beams = read_beams(r)?;
    let reference_points = read_points(r)?;
    let names = head.contact_status_names;
    let contact_list: Vec<ContactResult> = contacts::read(r, "contacts", &names)?.into_iter().map(|(_, c)| c).collect();
    let shape = Shape { nodes: n, dofs: head.stats.dofs, elements: elements.len(), contacts: contact_list.len() };
    let points: Vec<usize> = elements.iter().map(|e| e.plastic_strain.len()).collect();
    let nonlinear = if head.nonlinear { Some(read_history(r, head.history, shape, &points, &contact_list, &names)?) } else { None };
    let transient_coupled = if head.transient_coupled { Some(read_transient_coupled(r, n, reference_points.len())?) } else { None };
    Ok(StaticResult {
        step: head.step,
        nodes,
        displacement,
        rotation,
        reaction,
        reaction_moment,
        stress,
        von_mises,
        elements,
        shells,
        beams,
        reference_points,
        applied_total: summary(r, "applied_total")?,
        reaction_total: summary(r, "reaction_total")?,
        stats: head.stats,
        warnings: r.strings("warnings")?,
        table_ranges: Vec::new(),
        temperature,
        nonlinear,
        contacts: contact_list,
        plastic_strain,
        transient_coupled,
    })
}

/// Writes a reaction as the rows of `values` that carry a force; returns whether the reaction is present.
fn write_reaction<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    support: Support,
    values: &[[f64; 3]],
    n: usize,
    enc: Encoding,
) -> Result<bool> {
    if values.is_empty() {
        return Ok(false);
    }
    check_count(support.field, values.len(), n, false)?;
    let mut rows = Vec::new();
    let mut picked = Vec::new();
    for (i, v) in values.iter().enumerate() {
        if v.iter().any(|c| *c != 0.0) {
            rows.push(u32::try_from(i).map_err(|_| Error::Limit(format!("{} rows", values.len())))?);
            picked.extend_from_slice(v);
        }
    }
    w.support(store, support.name, "nodes", &rows)?;
    let on = format!("supports/{}", support.name);
    w.field_f64(store, support.field, &on, 3, Some(support.quantity), &picked, enc)?;
    Ok(true)
}

/// The dense reaction of `n` nodes: zero rows off the support.
fn read_reaction<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, support: Support, present: bool, n: usize) -> Result<Vec<[f64; 3]>> {
    if !present {
        return Ok(Vec::new());
    }
    let rows = r.support(support.name)?;
    let on = format!("supports/{}", support.name);
    let values = records::<3>(&r.field_f64(support.field, &on, 3)?)?;
    check_count(support.field, values.len(), rows.len(), false)?;
    let mut dense = vec![[0.0; 3]; n];
    for (row, value) in rows.iter().zip(values) {
        let slot = usize::try_from(*row).ok().and_then(|i| dense.get_mut(i));
        let slot = slot.ok_or_else(|| Error::Invalid(format!("the reaction `{}` is at row {row}, past {n} nodes", support.field)))?;
        *slot = value;
    }
    Ok(dense)
}

fn write_elements<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, elements: &[ElementStress]) -> Result<()> {
    let labels: Vec<u32> = elements.iter().map(|e| e.label).collect();
    w.column_u32(store, "elements", "label", &labels)?;
    let kinds = kind_names(elements.iter().map(|e| e.kind))?;
    w.strings(store, "tables/elements/kind", &kinds)?;
    let points = elements.iter().flat_map(|e| e.points.iter().flat_map(point_values)).collect::<Vec<f64>>();
    let at = ragged_offsets(elements.iter().map(|e| e.points.len()))?;
    w.ragged_f64(store, "tables/elements/points", 15, &at, &points)?;
    let nodal = elements.iter().flat_map(|e| flat(&e.nodal)).collect::<Vec<f64>>();
    let at = ragged_offsets(elements.iter().map(|e| e.nodal.len()))?;
    w.ragged_f64(store, "tables/elements/nodal", 6, &at, &nodal)?;
    let plastic = elements.iter().flat_map(|e| e.plastic_strain.iter().copied()).collect::<Vec<f64>>();
    let at = ragged_offsets(elements.iter().map(|e| e.plastic_strain.len()))?;
    w.ragged_f64(store, "tables/elements/plastic_strain", 1, &at, &plastic)?;
    Ok(())
}

fn read_elements<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<ElementStress>> {
    let labels = r.column_u32("elements", "label")?;
    let count = labels.len();
    let kinds = parse_kinds("an element", &r.strings("tables/elements/kind")?, count)?;
    let points = ragged::<_, 15>(r, "tables/elements/points", count)?;
    let nodal = ragged::<_, 6>(r, "tables/elements/nodal", count)?;
    let plastic = ragged::<_, 1>(r, "tables/elements/plastic_strain", count)?;
    let elements = labels
        .into_iter()
        .zip(kinds)
        .zip(points)
        .zip(nodal)
        .zip(plastic)
        .map(|((((label, kind), points), nodal), plastic)| ElementStress {
            label,
            kind,
            points: points.into_iter().map(point_of).collect(),
            nodal,
            plastic_strain: plastic.into_iter().map(|[v]| v).collect(),
        })
        .collect();
    Ok(elements)
}

fn write_shells<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, shells: &[ShellResult]) -> Result<()> {
    let labels: Vec<u32> = shells.iter().map(|s| s.label).collect();
    w.column_u32(store, "shells", "label", &labels)?;
    let kinds = kind_names(shells.iter().map(|s| s.kind))?;
    w.strings(store, "tables/shells/kind", &kinds)?;
    let axes = shells.iter().flat_map(|s| s.stress.axes.iter().flatten().copied()).collect::<Vec<f64>>();
    w.column_f64(store, "shells", "axes", 9, &axes)?;
    write_ragged_rows(store, w, "tables/shells/forces", shells.iter().map(|s| &s.stress.forces))?;
    write_ragged_rows(store, w, "tables/shells/bottom", shells.iter().map(|s| &s.stress.bottom))?;
    write_ragged_rows(store, w, "tables/shells/middle", shells.iter().map(|s| &s.stress.middle))?;
    write_ragged_rows(store, w, "tables/shells/top", shells.iter().map(|s| &s.stress.top))?;
    Ok(())
}

/// One ragged array with a list of records per table row.
fn write_ragged_rows<'a, S: WriteStore + ?Sized, const K: usize>(
    store: &mut S,
    w: &mut StepWriter,
    name: &str,
    lists: impl Iterator<Item = &'a Vec<[f64; K]>> + Clone,
) -> Result<()> {
    let at = ragged_offsets(lists.clone().map(Vec::len))?;
    let values = lists.flat_map(|l| l.iter().flatten().copied()).collect::<Vec<f64>>();
    w.ragged_f64(store, name, K, &at, &values)
}

fn read_shells<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<ShellResult>> {
    let labels = r.column_u32("shells", "label")?;
    let count = labels.len();
    let kinds = parse_kinds("a shell", &r.strings("tables/shells/kind")?, count)?;
    let axes = records::<9>(&r.column_f64("shells", "axes", 9)?)?;
    check_count("the shell axes", axes.len(), count, false)?;
    let forces = ragged::<_, 8>(r, "tables/shells/forces", count)?;
    let bottom = ragged::<_, 6>(r, "tables/shells/bottom", count)?;
    let middle = ragged::<_, 6>(r, "tables/shells/middle", count)?;
    let top = ragged::<_, 6>(r, "tables/shells/top", count)?;
    let shells = labels
        .into_iter()
        .zip(kinds)
        .zip(axes)
        .zip(forces)
        .zip(bottom)
        .zip(middle)
        .zip(top)
        .map(|((((((label, kind), axes), forces), bottom), middle), top)| ShellResult {
            label,
            kind,
            stress: ShellStress { axes: axes_of(&axes), forces, bottom, middle, top },
        })
        .collect();
    Ok(shells)
}

fn write_beams<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, beams: &[BeamResult]) -> Result<()> {
    let labels: Vec<u32> = beams.iter().map(|b| b.label).collect();
    w.column_u32(store, "beams", "label", &labels)?;
    let kinds = kind_names(beams.iter().map(|b| b.kind))?;
    w.strings(store, "tables/beams/kind", &kinds)?;
    let first = beams.iter().flat_map(|b| b.forces.axes[0].iter().flatten().copied()).collect::<Vec<f64>>();
    w.column_f64(store, "beams", "first_axes", 9, &first)?;
    let second = beams.iter().flat_map(|b| b.forces.axes[1].iter().flatten().copied()).collect::<Vec<f64>>();
    w.column_f64(store, "beams", "second_axes", 9, &second)?;
    let ends = beams.iter().flat_map(|b| flat(&b.forces.ends)).collect::<Vec<f64>>();
    w.column_f64(store, "beams", "ends", 12, &ends)?;
    let present: Vec<bool> = beams.iter().map(|b| b.pipe.is_some()).collect();
    w.column_bool(store, "beams", "pipe_present", &present)?;
    let pipe = beams
        .iter()
        .flat_map(|b| match &b.pipe {
            Some(p) => [p.radial[0], p.radial[1], p.hoop[0], p.hoop[1], p.axial[0], p.axial[1]],
            None => [0.0; 6],
        })
        .collect::<Vec<f64>>();
    w.column_f64(store, "beams", "pipe", 6, &pipe)?;
    Ok(())
}

fn read_beams<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<BeamResult>> {
    let labels = r.column_u32("beams", "label")?;
    let count = labels.len();
    let kinds = parse_kinds("a beam", &r.strings("tables/beams/kind")?, count)?;
    let first = records::<9>(&r.column_f64("beams", "first_axes", 9)?)?;
    let second = records::<9>(&r.column_f64("beams", "second_axes", 9)?)?;
    let ends = records::<12>(&r.column_f64("beams", "ends", 12)?)?;
    let present = r.column_bool("beams", "pipe_present")?;
    let pipe = records::<6>(&r.column_f64("beams", "pipe", 6)?)?;
    check_count("the beam axes", first.len(), count, false)?;
    check_count("the beam axes", second.len(), count, false)?;
    check_count("the beam ends", ends.len(), count, false)?;
    check_count("the beam pipe presence", present.len(), count, false)?;
    check_count("the beam pipes", pipe.len(), count, false)?;
    labels
        .into_iter()
        .zip(kinds)
        .zip(first)
        .zip(second)
        .zip(ends)
        .zip(present)
        .zip(pipe)
        .map(|((((((label, kind), first), second), ends), present), [r0, r1, h0, h1, a0, a1])| {
            Ok(BeamResult {
                label,
                kind,
                forces: BeamForces { axes: [axes_of(&first), axes_of(&second)], ends: beam_ends(&ends)? },
                pipe: present.then_some(PipeStress { radial: [r0, r1], hoop: [h0, h1], axial: [a0, a1] }),
            })
        })
        .collect()
}

fn write_points<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, points: &[PointResult]) -> Result<()> {
    let names: Vec<String> = points.iter().map(|p| p.name.clone()).collect();
    let labels: Vec<u32> = points.iter().map(|p| p.label).collect();
    w.column_u32(store, "reference_points", "label", &labels)?;
    w.strings(store, "tables/reference_points/name", &names)?;
    let displacement = points.iter().flat_map(|p| p.displacement).collect::<Vec<f64>>();
    w.column_f64(store, "reference_points", "displacement", 6, &displacement)?;
    let reaction = points.iter().flat_map(|p| p.reaction).collect::<Vec<f64>>();
    w.column_f64(store, "reference_points", "reaction", 6, &reaction)?;
    Ok(())
}

fn read_points<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<PointResult>> {
    let labels = r.column_u32("reference_points", "label")?;
    let count = labels.len();
    let names = r.strings("tables/reference_points/name")?;
    check_count("the reference point names", names.len(), count, false)?;
    let displacement = records::<6>(&r.column_f64("reference_points", "displacement", 6)?)?;
    let reaction = records::<6>(&r.column_f64("reference_points", "reaction", 6)?)?;
    check_count("the reference point displacements", displacement.len(), count, false)?;
    check_count("the reference point reactions", reaction.len(), count, false)?;
    let points = names
        .into_iter()
        .zip(labels)
        .zip(displacement)
        .zip(reaction)
        .map(|(((name, label), displacement), reaction)| PointResult { name, label, displacement, reaction })
        .collect();
    Ok(points)
}

/// Writes the nonlinear history under the step: its increments, critical points, frame set and end state.
fn write_history<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    h: &History,
    shape: Shape,
    status: &[String],
    enc: Encoding,
) -> Result<(HistoryHead, Vec<(String, u64)>)> {
    write_increments(store, w, &h.increments)?;
    write_critical_points(store, w, &h.critical_points)?;
    let frames = write_frames(store, w, &h.frames, shape.nodes, status, enc)?;
    write_end_state(store, w, &h.end_state)?;
    let follower: Vec<(String, f64)> = h.end_state.follower_mags.iter().map(|(name, v)| (name.clone(), *v)).collect();
    write_named(store, w, FOLLOWER_LOADS, "magnitude", &follower)?;
    let head = HistoryHead { iterations: h.iterations, end_state_temperatures: h.end_state.temperatures.is_some() };
    let sets = if frames == 0 { Vec::new() } else { vec![("frames".to_string(), frames)] };
    Ok((head, sets))
}

fn write_increments<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, incs: &[Increment]) -> Result<()> {
    if incs.is_empty() {
        return Ok(());
    }
    let number = incs.iter().map(|i| u32_of("the increment number", i.number)).collect::<Result<Vec<u32>>>()?;
    w.column_u32(store, "increments", "number", &number)?;
    let load: Vec<f64> = incs.iter().map(|i| i.load_factor).collect();
    w.column_f64(store, "increments", "load_factor", 1, &load)?;
    let size: Vec<f64> = incs.iter().map(|i| i.size).collect();
    w.column_f64(store, "increments", "size", 1, &size)?;
    let converged: Vec<bool> = incs.iter().map(|i| i.converged).collect();
    w.column_bool(store, "increments", "converged", &converged)?;
    let cutback: Vec<String> = incs.iter().map(|i| i.cutback.clone().unwrap_or_default()).collect();
    w.strings(store, "tables/increments/cutback", &cutback)?;
    let cutback_present: Vec<bool> = incs.iter().map(|i| i.cutback.is_some()).collect();
    w.column_bool(store, "increments", "cutback_present", &cutback_present)?;
    let pivots = incs.iter().map(|i| u32_of("the increment's negative pivots", i.negative_pivots)).collect::<Result<Vec<u32>>>()?;
    w.column_u32(store, "increments", "negative_pivots", &pivots)?;
    let augmentations = incs.iter().map(|i| u32_of("the increment's augmentations", i.augmentations)).collect::<Result<Vec<u32>>>()?;
    w.column_u32(store, "increments", "augmentations", &augmentations)?;

    let at = ragged_offsets(incs.iter().map(|i| i.iterations.len()))?;
    let values: Vec<f64> =
        incs.iter().flat_map(|i| i.iterations.iter()).flat_map(|it| [it.force, it.displacement, it.energy, it.line_search]).collect();
    w.ragged_f64(store, "tables/increments/iterations", 4, &at, &values)?;
    let its = || incs.iter().flat_map(|i| i.iterations.iter());
    let iteration_pivots = its().map(|it| u32_of("an iteration's negative pivots", it.negative_pivots)).collect::<Result<Vec<u32>>>()?;
    w.ragged_u32(store, "tables/increments/iteration_negative_pivots", &at, &iteration_pivots)?;
    let iteration_augmentations = its().map(|it| u32_of("an iteration's augmentation", it.augmentation)).collect::<Result<Vec<u32>>>()?;
    w.ragged_u32(store, "tables/increments/iteration_augmentation", &at, &iteration_augmentations)?;
    Ok(())
}

fn read_increments<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<Increment>> {
    let numbers = r.column_u32("increments", "number")?;
    let count = numbers.len();
    let load = r.column_f64("increments", "load_factor", 1)?;
    check_count("the increment load factors", load.len(), count, false)?;
    let size = r.column_f64("increments", "size", 1)?;
    check_count("the increment sizes", size.len(), count, false)?;
    let converged = r.column_bool("increments", "converged")?;
    check_count("the increment convergence flags", converged.len(), count, false)?;
    let cutback = r.strings("tables/increments/cutback")?;
    check_count("the increment cutbacks", cutback.len(), count, false)?;
    let cutback_present = r.column_bool("increments", "cutback_present")?;
    check_count("the increment cutback flags", cutback_present.len(), count, false)?;
    let pivots = r.column_u32("increments", "negative_pivots")?;
    check_count("the increment negative pivots", pivots.len(), count, false)?;
    let augmentations = r.column_u32("increments", "augmentations")?;
    check_count("the increment augmentations", augmentations.len(), count, false)?;
    let iterations = ragged::<_, 4>(r, "tables/increments/iterations", count)?;
    let iteration_pivots = ragged_u32(r, "tables/increments/iteration_negative_pivots", count)?;
    let iteration_augmentations = ragged_u32(r, "tables/increments/iteration_augmentation", count)?;

    let mut numbers = numbers.into_iter();
    let mut load = load.into_iter();
    let mut size = size.into_iter();
    let mut converged = converged.into_iter();
    let mut cutback = cutback.into_iter();
    let mut cutback_present = cutback_present.into_iter();
    let mut pivots = pivots.into_iter();
    let mut augmentations = augmentations.into_iter();
    let mut iterations = iterations.into_iter();
    let mut iteration_pivots = iteration_pivots.into_iter();
    let mut iteration_augmentations = iteration_augmentations.into_iter();

    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        let number = usize_of("an increment number", next_of(&mut numbers, "increments")?)?;
        let its = next_of(&mut iterations, "increments")?;
        let its_pivots = next_of(&mut iteration_pivots, "increments")?;
        let its_augmentations = next_of(&mut iteration_augmentations, "increments")?;
        check_count("an increment's iteration pivots", its_pivots.len(), its.len(), false)?;
        check_count("an increment's iteration augmentations", its_augmentations.len(), its.len(), false)?;
        let mut iterations_of = Vec::with_capacity(its.len());
        for ((it, pivots), augmentation) in its.into_iter().zip(its_pivots).zip(its_augmentations) {
            let [force, displacement, energy, line_search] = it;
            iterations_of.push(Iteration {
                force,
                displacement,
                energy,
                line_search,
                negative_pivots: usize_of("an iteration's negative pivots", pivots)?,
                augmentation: usize_of("an iteration's augmentation", augmentation)?,
            });
        }
        let is_cut = next_of(&mut cutback_present, "increments")?;
        let text = next_of(&mut cutback, "increments")?;
        out.push(Increment {
            number,
            load_factor: next_of(&mut load, "increments")?,
            size: next_of(&mut size, "increments")?,
            iterations: iterations_of,
            converged: next_of(&mut converged, "increments")?,
            cutback: is_cut.then_some(text),
            negative_pivots: usize_of("an increment's negative pivots", next_of(&mut pivots, "increments")?)?,
            augmentations: usize_of("an increment's augmentations", next_of(&mut augmentations, "increments")?)?,
        });
    }
    Ok(out)
}

fn write_critical_points<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, points: &[CriticalPoint]) -> Result<()> {
    if points.is_empty() {
        return Ok(());
    }
    let kinds = points.iter().map(|p| serde_name(p.kind)).collect::<Result<Vec<String>>>()?;
    w.strings(store, "tables/critical_points/kind", &kinds)?;
    let increment = points.iter().map(|p| u32_of("a critical point's increment", p.increment)).collect::<Result<Vec<u32>>>()?;
    w.column_u32(store, "critical_points", "increment", &increment)?;
    let before = points.iter().map(|p| u32_of("a critical point's negative pivots", p.negative_before)).collect::<Result<Vec<u32>>>()?;
    w.column_u32(store, "critical_points", "negative_before", &before)?;
    let after = points.iter().map(|p| u32_of("a critical point's negative pivots", p.negative_after)).collect::<Result<Vec<u32>>>()?;
    w.column_u32(store, "critical_points", "negative_after", &after)?;
    let load: Vec<f64> = points.iter().map(|p| p.load_factor).collect();
    w.column_f64(store, "critical_points", "load_factor", 1, &load)?;
    Ok(())
}

fn read_critical_points<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<CriticalPoint>> {
    let kinds = r.strings("tables/critical_points/kind")?;
    let count = kinds.len();
    let increment = r.column_u32("critical_points", "increment")?;
    check_count("the critical point increments", increment.len(), count, false)?;
    let before = r.column_u32("critical_points", "negative_before")?;
    check_count("the critical point pivots before", before.len(), count, false)?;
    let after = r.column_u32("critical_points", "negative_after")?;
    check_count("the critical point pivots after", after.len(), count, false)?;
    let load = r.column_f64("critical_points", "load_factor", 1)?;
    check_count("the critical point load factors", load.len(), count, false)?;

    let mut kinds = kinds.into_iter();
    let mut increment = increment.into_iter();
    let mut before = before.into_iter();
    let mut after = after.into_iter();
    let mut load = load.into_iter();
    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        let kind = from_serde_name::<CriticalKind>("a critical point kind", &next_of(&mut kinds, "critical_points")?)?;
        out.push(CriticalPoint {
            kind,
            increment: usize_of("a critical point's increment", next_of(&mut increment, "critical_points")?)?,
            load_factor: next_of(&mut load, "critical_points")?,
            negative_before: usize_of("a critical point's negative pivots", next_of(&mut before, "critical_points")?)?,
            negative_after: usize_of("a critical point's negative pivots", next_of(&mut after, "critical_points")?)?,
        });
    }
    Ok(out)
}

/// Writes the frame set `frames` (one frame per committed row) and its table; returns the frame count.
fn write_frames<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    frames: &[Frame],
    n: usize,
    status: &[String],
    enc: Encoding,
) -> Result<u64> {
    if frames.is_empty() {
        return Ok(0);
    }
    let stress = frames.iter().any(|f| !f.stress.is_empty());
    let plastic = frames.iter().any(Frame::has_plastic_strain);
    let count = u64::try_from(frames.len()).map_err(|_| Error::Limit("the frames".into()))?;
    let mut set = w.frames(store, "frames", "load_factor", count)?;
    set.declare(store, "displacement", DataType::F64, "nodes", 3, Some("length"), enc)?;
    if stress {
        set.declare(store, "stress", DataType::F64, "nodes", 6, Some("pressure"), enc)?;
    }
    if plastic {
        set.declare(store, "plastic_strain", DataType::F64, "nodes", 1, Some("dimensionless"), enc)?;
    }
    let blank =
        if stress { vec![f64::NAN; n.checked_mul(6).ok_or_else(|| Error::Limit("a frame's stress is too large".into()))?] } else { Vec::new() };
    let blank_plastic = if plastic { vec![f64::NAN; n] } else { Vec::new() };
    for f in frames {
        let displacement = flat(&f.displacement);
        let owned;
        let stress_values: &[f64] = if f.stress.is_empty() {
            &blank
        } else {
            owned = flat(&f.stress);
            &owned
        };
        let plastic_values: &[f64] = if f.plastic_strain.is_empty() { &blank_plastic } else { &f.plastic_strain };
        let mut data = vec![FrameData::F64(&displacement)];
        if stress {
            data.push(FrameData::F64(stress_values));
        }
        if plastic {
            data.push(FrameData::F64(plastic_values));
        }
        set.push(store, f.load_factor, &data)?;
    }

    let present: Vec<bool> = frames.iter().map(|f| !f.stress.is_empty()).collect();
    w.column_bool(store, "frames", "stress_present", &present)?;
    if plastic {
        let present: Vec<bool> = frames.iter().map(Frame::has_plastic_strain).collect();
        w.column_bool(store, "frames", "plastic_strain_present", &present)?;
        // Each frame's values at the integration points, element after element, as one row: the
        // elements' point counts are those of the result's elements.
        let at = ragged_offsets(frames.iter().map(|f| f.element_plastic_strain.iter().map(Vec::len).sum()))?;
        let values: Vec<f64> = frames.iter().flat_map(|f| f.element_plastic_strain.iter().flatten().copied()).collect();
        w.ragged_f64(store, "tables/frames/element_plastic_strain", 1, &at, &values)?;
    }
    let reaction_at = ragged_offsets(frames.iter().map(|f| f.reaction.len()))?;
    let rows = frames.iter().flat_map(|f| f.reaction.iter()).map(|(i, _)| u32_of("a reaction row", *i)).collect::<Result<Vec<u32>>>()?;
    w.ragged_u32(store, "tables/frames/reaction_rows", &reaction_at, &rows)?;
    let reaction: Vec<f64> = frames.iter().flat_map(|f| f.reaction.iter()).flat_map(|(_, v)| v.iter().copied()).collect();
    w.ragged_f64(store, "tables/frames/reaction", 3, &reaction_at, &reaction)?;
    let point_at = ragged_offsets(frames.iter().map(|f| f.reference_points.len()))?;
    let points: Vec<f64> =
        frames.iter().flat_map(|f| f.reference_points.iter()).flat_map(|p| p.displacement.iter().chain(&p.reaction).copied()).collect();
    w.ragged_f64(store, "tables/frames/reference_points", 12, &point_at, &points)?;

    let mut framed = Vec::new();
    for (i, f) in frames.iter().enumerate() {
        let index = u32_of("a frame index", i)?;
        for c in &f.contacts {
            framed.push((Some(index), c));
        }
    }
    contacts::write(store, w, "frame_contacts", status, &framed)?;
    set.finish(store)
}

/// Reads the committed frames back, checked against `n` nodes and the `frames` table's rows;
/// `points` is the number of plastic integration points of each element of the result.
fn read_frames<S: ReadStore + ?Sized>(
    r: &StepReader<'_, S>,
    n: usize,
    points: &[usize],
    frame_contacts: Vec<(Option<u32>, ContactResult)>,
) -> Result<Vec<Frame>> {
    let committed = r.frames("frames");
    if committed == 0 {
        return Ok(Vec::new());
    }
    let count = usize::try_from(committed).map_err(|_| Error::Limit("the frames".into()))?;
    let mut grouped: Vec<Vec<ContactResult>> = (0..count).map(|_| Vec::new()).collect();
    for (frame, contact) in frame_contacts {
        let index = frame.ok_or_else(|| Error::Invalid("a frame contact has no frame".into()))?;
        let slot = usize::try_from(index).ok().and_then(|i| grouped.get_mut(i));
        slot.ok_or_else(|| Error::Invalid(format!("a frame contact is at frame {index}, past {count} frames")))?.push(contact);
    }
    let axis = r.axis("frames")?;
    check_count("the frame axis", axis.len(), count, false)?;
    let present = r.column_bool("frames", "stress_present")?;
    check_count("the frame stress flags", present.len(), count, false)?;
    // Written only when a frame kept the plastic strain.
    let plastic_present = r.column_bool("frames", "plastic_strain_present")?;
    check_count("the frame plastic strain flags", plastic_present.len(), count, true)?;
    let plastic = plastic_present.contains(&true);
    let element_plastic = if plastic { scalars(ragged::<_, 1>(r, "tables/frames/element_plastic_strain", count)?) } else { Vec::new() };
    let reaction_rows = ragged_u32(r, "tables/frames/reaction_rows", count)?;
    let reaction_values = ragged::<_, 3>(r, "tables/frames/reaction", count)?;
    let reference = ragged::<_, 12>(r, "tables/frames/reference_points", count)?;

    // Each framed field is read once for the whole set, then split by frame.
    let displacement_all = r.frames_f64("frames", "displacement")?;
    let stress_all = if present.contains(&true) { r.frames_f64("frames", "stress")? } else { Vec::new() };
    let plastic_all = if plastic { r.frames_f64("frames", "plastic_strain")? } else { Vec::new() };
    let mut axis = axis.into_iter();
    let mut present = present.into_iter();
    let mut plastic_present = plastic_present.into_iter();
    let mut element_plastic = element_plastic.into_iter();
    let mut reaction_rows = reaction_rows.into_iter();
    let mut reaction_values = reaction_values.into_iter();
    let mut reference = reference.into_iter();
    let mut grouped = grouped.into_iter();
    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let rows = next_of(&mut reaction_rows, "frames")?;
        let values = next_of(&mut reaction_values, "frames")?;
        check_count("a frame's reaction values", values.len(), rows.len(), false)?;
        let indices = rows.iter().map(|&row| usize_of("a reaction row", row)).collect::<Result<Vec<usize>>>()?;
        if !ascending(&indices) || indices.iter().any(|&node| node >= n) {
            return Err(Error::Invalid("a frame's reactions are not at ascending nodes of the result".into()));
        }
        let reaction = indices.into_iter().zip(values).collect::<Vec<(usize, [f64; 3])>>();

        let displacement = records::<3>(frame_of(&displacement_all, i, 3 * n)?)?;
        let has_stress = next_of(&mut present, "frames")?;
        let stress = if has_stress { records::<6>(frame_of(&stress_all, i, 6 * n)?)? } else { Vec::new() };
        let (plastic_strain, element_plastic_strain) = if plastic {
            let at_points = next_of(&mut element_plastic, "frames")?;
            if next_of(&mut plastic_present, "frames")? {
                (frame_of(&plastic_all, i, n)?.to_vec(), split_points(at_points, points)?)
            } else if at_points.is_empty() {
                (Vec::new(), Vec::new())
            } else {
                return Err(Error::Invalid(format!("frame {i} has plastic strains at its points but none at its nodes")));
            }
        } else {
            (Vec::new(), Vec::new())
        };
        out.push(Frame {
            load_factor: next_of(&mut axis, "frames")?,
            displacement,
            reaction,
            reference_points: next_of(&mut reference, "frames")?.into_iter().map(point_frame_of).collect(),
            stress,
            contacts: next_of(&mut grouped, "frames")?,
            plastic_strain,
            element_plastic_strain,
        });
    }
    Ok(out)
}

/// A frame's plastic strains at the integration points, one row, split into the elements' `points`.
fn split_points(values: Vec<f64>, points: &[usize]) -> Result<Vec<Vec<f64>>> {
    let total = points.iter().try_fold(0usize, |a, p| a.checked_add(*p)).ok_or_else(|| Error::Limit("the plastic points".into()))?;
    check_count("a frame's plastic strains at the points", values.len(), total, false)?;
    let mut rest = values.as_slice();
    let mut out = Vec::with_capacity(points.len());
    for &p in points {
        let (head, tail) = rest.split_at_checked(p).ok_or_else(|| Error::Invalid("a frame's plastic strains are too few".into()))?;
        out.push(head.to_vec());
        rest = tail;
    }
    Ok(out)
}

fn write_end_state<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, es: &EndState) -> Result<()> {
    for (name, values) in [("u", &es.u), ("external", &es.external), ("dead_external", &es.dead_external), ("internal", &es.internal)] {
        w.column_f64(store, "end_state", name, 1, values)?;
    }
    let committed_at = ragged_offsets(es.committed.iter().map(Vec::len))?;
    let committed: Vec<f64> = es.committed.iter().flatten().copied().collect();
    w.ragged_f64(store, "tables/end_state_elements/committed", 1, &committed_at, &committed)?;

    let mult_at = ragged_offsets(es.contact.iter().map(|c| c.multipliers.len()))?;
    let multipliers: Vec<f64> = es.contact.iter().flat_map(|c| c.multipliers.iter().copied()).collect();
    w.ragged_f64(store, "tables/end_state_contacts/multipliers", 1, &mult_at, &multipliers)?;
    let traction_at = ragged_offsets(es.contact.iter().map(|c| c.traction.len()))?;
    let traction: Vec<f64> = es.contact.iter().flat_map(|c| c.traction.iter().flatten().copied()).collect();
    w.ragged_f64(store, "tables/end_state_contacts/traction", 3, &traction_at, &traction)?;
    let slipping_at = ragged_offsets(es.contact.iter().map(|c| c.slipping.len()))?;
    let slipping: Vec<u32> = es.contact.iter().flat_map(|c| c.slipping.iter().map(|s| u32::from(*s))).collect();
    w.ragged_u32(store, "tables/end_state_contacts/slipping", &slipping_at, &slipping)?;

    if let Some((weights, offsets)) = &es.temperatures {
        w.field_f64(store, "end_state_temperature_weights", "nodes", 1, None, weights, Encoding::LOSSLESS)?;
        w.field_f64(store, "end_state_temperature_offsets", "nodes", 1, None, offsets, Encoding::LOSSLESS)?;
    }
    Ok(())
}

fn read_history<S: ReadStore + ?Sized>(
    r: &StepReader<'_, S>,
    head: HistoryHead,
    shape: Shape,
    points: &[usize],
    contact_list: &[ContactResult],
    names: &[String],
) -> Result<History> {
    let HistoryHead { iterations, end_state_temperatures } = head;
    let follower = read_named(r, FOLLOWER_LOADS, "magnitude")?;
    let count = follower.len();
    let follower_mags: BTreeMap<String, f64> = follower.into_iter().collect();
    if follower_mags.len() != count {
        return Err(Error::Invalid("a follower load is named twice".into()));
    }
    let increments = read_increments(r)?;
    let critical_points = read_critical_points(r)?;
    let frame_contacts = contacts::read(r, "frame_contacts", names)?;
    let frames = read_frames(r, shape.nodes, points, frame_contacts)?;
    let end_state = read_end_state(r, end_state_temperatures, follower_mags, shape, contact_list)?;
    Ok(History { increments, frames, iterations, critical_points, end_state })
}

fn read_end_state<S: ReadStore + ?Sized>(
    r: &StepReader<'_, S>,
    temperatures: bool,
    follower_mags: BTreeMap<String, f64>,
    shape: Shape,
    contact_list: &[ContactResult],
) -> Result<EndState> {
    let column = |name: &str| -> Result<Vec<f64>> {
        let values = r.column_f64("end_state", name, 1)?;
        check_count(&format!("the end state's {name}"), values.len(), shape.dofs, false)?;
        Ok(values)
    };
    let u = column("u")?;
    let external = column("external")?;
    let dead_external = column("dead_external")?;
    let internal = column("internal")?;
    let committed = scalars(ragged::<_, 1>(r, "tables/end_state_elements/committed", shape.elements)?);
    let multipliers = scalars(ragged::<_, 1>(r, "tables/end_state_contacts/multipliers", shape.contacts)?);
    let traction = ragged::<_, 3>(r, "tables/end_state_contacts/traction", shape.contacts)?;
    let slipping = ragged_u32(r, "tables/end_state_contacts/slipping", shape.contacts)?;

    let mut multipliers = multipliers.into_iter();
    let mut traction = traction.into_iter();
    let mut slipping = slipping.into_iter();
    let mut contact = Vec::with_capacity(contact_list.len());
    for c in contact_list {
        let m = next_of(&mut multipliers, "end_state_contacts")?;
        check_count("an end-state contact's multipliers", m.len(), c.nodes.len(), false)?;
        let t = next_of(&mut traction, "end_state_contacts")?;
        check_count("an end-state contact's tractions", t.len(), c.nodes.len(), true)?;
        let flags = next_of(&mut slipping, "end_state_contacts")?;
        check_count("an end-state contact's slip states", flags.len(), c.nodes.len(), true)?;
        let slipping = flags
            .into_iter()
            .map(|flag| match flag {
                0 => Ok(false),
                1 => Ok(true),
                other => Err(Error::Invalid(format!("a slip flag {other} is not 0 or 1"))),
            })
            .collect::<Result<Vec<bool>>>()?;
        contact.push(fieldcraft_solver::contact::Committed { multipliers: m, traction: t, slipping });
    }
    let temperatures = if temperatures {
        let weights = r.field_f64("end_state_temperature_weights", "nodes", 1)?;
        check_count("the end state's temperature weights", weights.len(), shape.nodes, false)?;
        let offsets = r.field_f64("end_state_temperature_offsets", "nodes", 1)?;
        check_count("the end state's temperature offsets", offsets.len(), shape.nodes, false)?;
        Some((weights, offsets))
    } else {
        None
    };
    Ok(EndState { u, committed, contact, external, dead_external, internal, follower_mags, temperatures })
}

/// Writes the `transient_frames` frame set and sparse reaction / reference-point tables of a
/// transient coupled thermo-mechanical step; returns the committed frame count.
fn write_transient_coupled<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    tc: &TransientCoupledHistory,
    n: usize,
    enc: Encoding,
) -> Result<u64> {
    let frames = &tc.frames;
    if frames.is_empty() {
        return Ok(0);
    }
    let stress = frames.iter().any(TransientCoupledFrame::has_stress);
    let count = u64::try_from(frames.len()).map_err(|_| Error::Limit("the transient coupled frames".into()))?;
    let mut set = w.frames(store, TRANSIENT_FRAMES, "time", count)?;
    set.declare(store, "displacement", DataType::F64, "nodes", 3, Some("length"), enc)?;
    set.declare(store, "temperature", DataType::F64, "nodes", 1, Some("temperature"), enc)?;
    if stress {
        set.declare(store, "stress", DataType::F64, "nodes", 6, Some("pressure"), enc)?;
    }
    let blank =
        if stress { vec![f64::NAN; n.checked_mul(6).ok_or_else(|| Error::Limit("a frame's stress is too large".into()))?] } else { Vec::new() };
    for f in frames {
        let displacement = flat(&f.displacement);
        let owned;
        let stress_values: &[f64] = if f.stress.is_empty() {
            &blank
        } else {
            owned = flat(&f.stress);
            &owned
        };
        let mut data = vec![FrameData::F64(&displacement), FrameData::F64(&f.temperature)];
        if stress {
            data.push(FrameData::F64(stress_values));
        }
        set.push(store, f.time, &data)?;
    }
    let present: Vec<bool> = frames.iter().map(TransientCoupledFrame::has_stress).collect();
    w.column_bool(store, TRANSIENT_FRAMES, "stress_present", &present)?;
    let reaction_at = ragged_offsets(frames.iter().map(|f| f.reaction.len()))?;
    let rows = frames.iter().flat_map(|f| f.reaction.iter()).map(|(i, _)| u32_of("a reaction row", *i)).collect::<Result<Vec<u32>>>()?;
    w.ragged_u32(store, "tables/transient_frames/reaction_rows", &reaction_at, &rows)?;
    let reaction: Vec<f64> = frames.iter().flat_map(|f| f.reaction.iter()).flat_map(|(_, v)| v.iter().copied()).collect();
    w.ragged_f64(store, "tables/transient_frames/reaction", 3, &reaction_at, &reaction)?;
    let point_at = ragged_offsets(frames.iter().map(|f| f.reference_points.len()))?;
    let points: Vec<f64> =
        frames.iter().flat_map(|f| f.reference_points.iter()).flat_map(|p| p.displacement.iter().chain(&p.reaction).copied()).collect();
    w.ragged_f64(store, "tables/transient_frames/reference_points", 12, &point_at, &points)?;
    set.finish(store)
}

/// Reads the `transient_frames` frame set back and validates its counts and ascending reaction
/// indices.
fn read_transient_coupled<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, n: usize, point_count: usize) -> Result<TransientCoupledHistory> {
    let committed = r.frames(TRANSIENT_FRAMES);
    if committed == 0 {
        return Err(Error::Invalid("a transient coupled result has no committed frames".into()));
    }
    let count = usize::try_from(committed).map_err(|_| Error::Limit("the transient coupled frames".into()))?;
    let axis = r.axis(TRANSIENT_FRAMES)?;
    check_count("the transient coupled frame axis", axis.len(), count, false)?;
    let present = r.column_bool(TRANSIENT_FRAMES, "stress_present")?;
    check_count("the transient coupled frame stress flags", present.len(), count, false)?;
    let reaction_rows = ragged_u32(r, "tables/transient_frames/reaction_rows", count)?;
    let reaction_values = ragged::<_, 3>(r, "tables/transient_frames/reaction", count)?;
    let reference = ragged::<_, 12>(r, "tables/transient_frames/reference_points", count)?;

    let displacement_all = r.frames_f64(TRANSIENT_FRAMES, "displacement")?;
    let expected_disp =
        count.checked_mul(3).and_then(|c| c.checked_mul(n)).ok_or_else(|| Error::Limit("the transient coupled displacements".into()))?;
    check_count("the transient coupled frame displacements", displacement_all.len(), expected_disp, false)?;
    let temperature_all = r.frames_f64(TRANSIENT_FRAMES, "temperature")?;
    let expected_temp = count.checked_mul(n).ok_or_else(|| Error::Limit("the transient coupled temperatures".into()))?;
    check_count("the transient coupled frame temperatures", temperature_all.len(), expected_temp, false)?;
    let stress_all = if present.contains(&true) {
        let s = r.frames_f64(TRANSIENT_FRAMES, "stress")?;
        let expected_stress =
            count.checked_mul(6).and_then(|c| c.checked_mul(n)).ok_or_else(|| Error::Limit("the transient coupled stresses".into()))?;
        check_count("the transient coupled frame stresses", s.len(), expected_stress, false)?;
        s
    } else {
        Vec::new()
    };

    let mut axis = axis.into_iter();
    let mut present = present.into_iter();
    let mut reaction_rows = reaction_rows.into_iter();
    let mut reaction_values = reaction_values.into_iter();
    let mut reference = reference.into_iter();
    let mut frames: Vec<TransientCoupledFrame> = Vec::with_capacity(count);
    for i in 0..count {
        let rows = next_of(&mut reaction_rows, TRANSIENT_FRAMES)?;
        let values = next_of(&mut reaction_values, TRANSIENT_FRAMES)?;
        check_count("a transient coupled frame's reaction values", values.len(), rows.len(), false)?;
        let indices = rows.iter().map(|&row| usize_of("a reaction row", row)).collect::<Result<Vec<usize>>>()?;
        if !ascending(&indices) || indices.iter().any(|&node| node >= n) {
            return Err(Error::Invalid("a transient coupled frame's reactions are not at ascending nodes of the result".into()));
        }
        let reaction = indices.into_iter().zip(values).collect::<Vec<(usize, [f64; 3])>>();
        let displacement = records::<3>(frame_of(&displacement_all, i, 3 * n)?)?;
        let temperature = frame_of(&temperature_all, i, n)?.to_vec();
        let has_stress = next_of(&mut present, TRANSIENT_FRAMES)?;
        let stress = if has_stress { records::<6>(frame_of(&stress_all, i, 6 * n)?)? } else { Vec::new() };
        let reference_points: Vec<PointFrame> = next_of(&mut reference, TRANSIENT_FRAMES)?.into_iter().map(point_frame_of).collect();
        check_count("a transient coupled frame's reference points", reference_points.len(), point_count, false)?;
        let time = next_of(&mut axis, TRANSIENT_FRAMES)?;
        if !time.is_finite() {
            return Err(Error::Invalid("a transient coupled frame time must be finite".into()));
        }
        if let Some(prev) = frames.last()
            && time <= prev.time
        {
            return Err(Error::Invalid("a transient coupled history's frame times must be strictly increasing".into()));
        }
        frames.push(TransientCoupledFrame { time, displacement, reaction, reference_points, temperature, stress });
    }
    Ok(TransientCoupledHistory { frames })
}

/// The record of one point: xyz, then six strain and six stress components.
fn point_values(p: &PointStress) -> [f64; 15] {
    let [x, y, z] = p.xyz;
    let [e0, e1, e2, e3, e4, e5] = p.strain;
    let [s0, s1, s2, s3, s4, s5] = p.stress;
    [x, y, z, e0, e1, e2, e3, e4, e5, s0, s1, s2, s3, s4, s5]
}

fn point_of(p: [f64; 15]) -> PointStress {
    let [x, y, z, e0, e1, e2, e3, e4, e5, s0, s1, s2, s3, s4, s5] = p;
    PointStress { xyz: [x, y, z], strain: [e0, e1, e2, e3, e4, e5], stress: [s0, s1, s2, s3, s4, s5] }
}

/// A frame's point record: the displacement's six components, then the reaction's six.
fn point_frame_of(p: [f64; 12]) -> PointFrame {
    let [d0, d1, d2, d3, d4, d5, r0, r1, r2, r3, r4, r5] = p;
    PointFrame { displacement: [d0, d1, d2, d3, d4, d5], reaction: [r0, r1, r2, r3, r4, r5] }
}

fn axes_of(a: &[f64; 9]) -> Axes {
    let [a0, a1, a2, a3, a4, a5, a6, a7, a8] = *a;
    [[a0, a1, a2], [a3, a4, a5], [a6, a7, a8]]
}

fn beam_ends(e: &[f64; 12]) -> Result<[[f64; 6]; 2]> {
    records::<6>(e)?.try_into().map_err(|_| Error::Invalid("the beam ends are not two rows".into()))
}

/// One nodal field over `nodes` as records of `K` components; absent is empty.
fn nodal<S: ReadStore + ?Sized, const K: usize>(r: &StepReader<'_, S>, name: &str) -> Result<Vec<[f64; K]>> {
    records::<K>(&r.field_f64(name, "nodes", K)?)
}

fn u32_of(what: &str, v: usize) -> Result<u32> {
    u32::try_from(v).map_err(|_| Error::Limit(format!("{what} {v} does not fit a u32")))
}

fn usize_of(what: &str, v: u32) -> Result<usize> {
    usize::try_from(v).map_err(|_| Error::Invalid(format!("{what} {v} is out of range")))
}

/// A static step's result is checked for what reading it relies on: ascending nodes, arrays of the lengths of what
/// they follow, and its nonlinear frames, end state and contacts.
pub fn check(s: &StaticResult) -> Result<()> {
    if !ascending(&s.nodes) {
        return Err(Error::Invalid("its nodes do not ascend".into()));
    }
    let n = s.nodes.len();
    check_count("the displacement", s.displacement.len(), n, false)?;
    check_count("the rotation", s.rotation.len(), n, true)?;
    check_count("the reaction", s.reaction.len(), n, true)?;
    check_count("the reaction moment", s.reaction_moment.len(), n, true)?;
    check_count("the stress", s.stress.len(), n, true)?;
    check_count("the von Mises stress", s.von_mises.len(), n, true)?;
    check_count("the temperature", s.temperature.as_ref().map_or(0, Vec::len), n, true)?;
    check_count("the plastic strain", s.plastic_strain.len(), n, true)?;
    if s.nonlinear.is_some() && s.transient_coupled.is_some() {
        return Err(Error::Invalid("a static result cannot carry both nonlinear and transient coupled histories".into()));
    }
    if let Some(h) = &s.nonlinear {
        for f in &h.frames {
            check_count("a frame's displacement", f.displacement.len(), n, false)?;
            check_count("a frame's stress", f.stress.len(), n, true)?;
            check_count("a frame's plastic strain", f.plastic_strain.len(), n, true)?;
            // At the points: none, or as many per element as the result's elements have.
            if f.plastic_strain.is_empty() != f.element_plastic_strain.is_empty()
                || (!f.element_plastic_strain.is_empty()
                    && (f.element_plastic_strain.len() != s.elements.len()
                        || f.element_plastic_strain.iter().zip(&s.elements).any(|(p, e)| p.len() != e.plastic_strain.len())))
            {
                return Err(Error::Invalid("a frame's plastic strains at the points do not match the result's elements".into()));
            }
            check_count("a frame's reference points", f.reference_points.len(), s.reference_points.len(), false)?;
            if !f.reaction.windows(2).all(|w| matches!(w, [a, b] if a.0 < b.0)) || f.reaction.iter().any(|(i, _)| *i >= n) {
                return Err(Error::Invalid("a frame's reactions are not at ascending nodes of the result".into()));
            }
        }
        let es = &h.end_state;
        let dofs = s.stats.dofs;
        check_count("the end state's displacement", es.u.len(), dofs, false)?;
        check_count("the end state's external forces", es.external.len(), dofs, false)?;
        check_count("the end state's dead external forces", es.dead_external.len(), dofs, false)?;
        check_count("the end state's internal forces", es.internal.len(), dofs, false)?;
        check_count("the end state's element histories", es.committed.len(), s.elements.len(), false)?;
        check_count("the end state's contact states", es.contact.len(), s.contacts.len(), false)?;
        for (cc, cr) in es.contact.iter().zip(&s.contacts) {
            check_count("an end-state contact's multipliers", cc.multipliers.len(), cr.nodes.len(), false)?;
            check_count("an end-state contact's tractions", cc.traction.len(), cr.nodes.len(), true)?;
            check_count("an end-state contact's slip states", cc.slipping.len(), cr.nodes.len(), true)?;
        }
        if let Some((weights, offsets)) = &es.temperatures {
            check_count("the end state's temperature weights", weights.len(), n, false)?;
            check_count("the end state's temperature offsets", offsets.len(), n, false)?;
        }
    }
    if let Some(tc) = &s.transient_coupled {
        if tc.frames.is_empty() {
            return Err(Error::Invalid("a transient coupled history has no frames".into()));
        }
        if let Some(first) = tc.frames.first()
            && !first.time.is_finite()
        {
            return Err(Error::Invalid("a transient coupled history's frame time must be finite".into()));
        }
        for w in tc.frames.windows(2) {
            if let [a, b] = w
                && (!a.time.is_finite() || !b.time.is_finite() || b.time <= a.time)
            {
                return Err(Error::Invalid("a transient coupled history's frame times must be finite and strictly increasing".into()));
            }
        }
        for f in &tc.frames {
            check_count("a transient coupled frame's displacement", f.displacement.len(), n, false)?;
            check_count("a transient coupled frame's temperature", f.temperature.len(), n, false)?;
            check_count("a transient coupled frame's stress", f.stress.len(), n, true)?;
            check_count("a transient coupled frame's reference points", f.reference_points.len(), s.reference_points.len(), false)?;
            if !f.reaction.windows(2).all(|w| matches!(w, [a, b] if a.0 < b.0)) || f.reaction.iter().any(|(i, _)| *i >= n) {
                return Err(Error::Invalid("a transient coupled frame's reactions are not at ascending nodes of the result".into()));
            }
        }
    }
    let frame_contacts = s.nonlinear.iter().flat_map(|h| &h.frames).flat_map(|f| &f.contacts);
    for c in s.contacts.iter().chain(frame_contacts) {
        if !ascending(&c.nodes) {
            return Err(Error::Invalid(format!("contact `{}`'s nodes do not ascend", c.name)));
        }
        let m = c.nodes.len();
        check_count("a contact's pressure", c.pressure.len(), m, false)?;
        check_count("a contact's gap", c.gap.len(), m, false)?;
        check_count("a contact's status", c.status.len(), m, false)?;
        check_count("a contact's multipliers", c.multiplier.len(), m, true)?;
        check_count("a contact's shear", c.shear.len(), m, true)?;
        check_count("a contact's slip", c.slip.len(), m, true)?;
    }
    Ok(())
}
