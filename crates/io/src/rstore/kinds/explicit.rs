//! The `explicit` and `implicit_dynamic` kinds: an explicit run's frame set, history, controlling elements, erosions,
//! contact summaries, mass scaling and summary energies. Both kinds share this mapping.
//!
//! A frame field is declared when any frame has it; its `<field>_present` column is the record of that. A frame
//! without a declared field pushes NaN (false for `failed`), and the table `frames` holds `<field>_present` so a read gives it back empty.
//! The energies, the scalars of the run and the mass scaling's floats may be NaN after an unstable run, so they live
//! in the one-row table `summary`, never in the head.

use std::borrow::Cow;
use std::collections::HashSet;

use fieldcraft_explicit::contact::Adjustment;
use fieldcraft_explicit::{
    BeamForces, BeamFrame, ContactSummary, ControllingElement, Energies, ErodedElement, ExplicitResult, Failure, Frame, History, MassScalingSummary,
    ReferencePointFrame, ReferencePointResult, ShellFrame, ShellStress,
};
use fieldcraft_fem::frame::Axes;
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::common::{
    ascending, check_count, flat, frame_count, frame_of, from_serde_name, head_value, next_of, ragged, ragged_offsets, ragged_u32, read_head,
    read_named, records, scalars, serde_name, summary, write_named, write_summary,
};
use crate::rstore::frames::FrameData;
use crate::rstore::{Encoding, StepReader, StepWriter};
use crate::store::{ReadStore, WriteStore};
use crate::zarr::codec::DataType;
use crate::{Error, Result};

pub const EXPLICIT: &str = "explicit";
pub const IMPLICIT_DYNAMIC: &str = "implicit_dynamic";
pub const SCHEMA: u32 = 1;

/// The head: the step's name, its increment count, whether it completed, its mass scaling and its declared frame fields.
#[derive(Serialize, Deserialize, Default)]
#[serde(default)]
struct Head {
    step: String,
    increments: u64,
    completed: bool,
    /// The mass scaling's element count; its floats are in the summary and its sections in `mass_scaling_sections`.
    mass_scaling: Option<MassScalingHead>,
}

#[derive(Serialize, Deserialize)]
struct MassScalingHead {
    elements: usize,
}

/// The table of the mass scaling's added mass per section.
const MASS_SCALING_SECTIONS: &str = "mass_scaling_sections";

/// A frame's f64 field: its entity list, its components per entity and its quantity.
#[derive(Clone, Copy)]
struct Field {
    name: &'static str,
    on: &'static str,
    components: usize,
    quantity: &'static str,
}

/// The f64 frame fields, in the order of `values_of`.
const FIELDS: [Field; 9] = [
    Field { name: "displacement", on: "nodes", components: 3, quantity: "length" },
    Field { name: "velocity", on: "nodes", components: 3, quantity: "velocity" },
    Field { name: "stress", on: "elements", components: 6, quantity: "pressure" },
    Field { name: "strain", on: "elements", components: 6, quantity: "dimensionless" },
    Field { name: "plastic_strain", on: "elements", components: 1, quantity: "dimensionless" },
    Field { name: "damage", on: "elements", components: 1, quantity: "dimensionless" },
    Field { name: "temperature", on: "elements", components: 1, quantity: "temperature" },
    Field { name: "rotation", on: "nodes", components: 3, quantity: "angle" },
    Field { name: "angular_velocity", on: "nodes", components: 3, quantity: "angular_velocity" },
];

/// The boolean frame field: one flag per element.
const FAILED: &str = "failed";

/// The twelve energy components, in the struct's field order.
fn energy_values(e: &Energies) -> [f64; 12] {
    [e.kinetic, e.internal, e.hourglass, e.viscous, e.external, e.constraint, e.contact, e.added_kinetic, e.friction, e.plastic, e.eroded, e.balance]
}

fn energies_of(
    [kinetic, internal, hourglass, viscous, external, constraint, contact, added_kinetic, friction, plastic, eroded, balance]: [f64; 12],
) -> Energies {
    Energies { kinetic, internal, hourglass, viscous, external, constraint, contact, added_kinetic, friction, plastic, eroded, balance }
}

/// The count of a frame field's entities: its list's length.
fn entities(on: &str, nodes: usize, elements: usize) -> usize {
    if on == "nodes" { nodes } else { elements }
}

/// The values of a field over `rows` entities, `components` each.
fn field_len(rows: usize, components: usize) -> Result<usize> {
    rows.checked_mul(components).ok_or_else(|| Error::Limit("a frame field is too large".into()))
}

/// The number of values of frame field `i` (its `FIELDS` index): its records times their components, 0 when absent.
fn count_of(f: &Frame, i: usize) -> usize {
    let entries = match i {
        0 => f.displacement.len(),
        1 => f.velocity.len(),
        2 => f.stress.len(),
        3 => f.strain.len(),
        4 => f.plastic_strain.len(),
        5 => f.damage.len(),
        6 => f.temperature.len(),
        7 => f.rotation.len(),
        _ => f.angular_velocity.len(),
    };
    entries.saturating_mul(FIELDS[i].components)
}

/// Frame field `i`'s values, flat: borrowed for the scalar fields, flattened for the records.
fn flat_field(f: &Frame, i: usize) -> Cow<'_, [f64]> {
    match i {
        0 => Cow::Owned(flat(f.displacement.as_slice())),
        1 => Cow::Owned(flat(f.velocity.as_slice())),
        2 => Cow::Owned(flat(f.stress.as_slice())),
        3 => Cow::Owned(flat(f.strain.as_slice())),
        4 => Cow::Borrowed(f.plastic_strain.as_slice()),
        5 => Cow::Borrowed(f.damage.as_slice()),
        6 => Cow::Borrowed(f.temperature.as_slice()),
        7 => Cow::Owned(flat(f.rotation.as_slice())),
        _ => Cow::Owned(flat(f.angular_velocity.as_slice())),
    }
}

/// Checks the result, then writes it.
pub fn write<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, r: &ExplicitResult, enc: Encoding) -> Result<(Value, Vec<(String, u64)>)> {
    check(r)?;
    write_unchecked(store, w, r, enc)
}

/// Writes a result that `check` has passed (the caller checks it once).
pub(super) fn write_unchecked<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    r: &ExplicitResult,
    enc: Encoding,
) -> Result<(Value, Vec<(String, u64)>)> {
    w.labels(store, "nodes", &r.nodes)?;
    w.labels(store, "elements", &r.elements)?;
    write_reference_points(store, w, &r.reference_points)?;
    write_frames(store, w, &r.frames, r.nodes.len(), r.elements.len(), enc)?;
    write_history(store, w, &r.history, r.reference_points.len())?;
    write_controlling(store, w, &r.controlling)?;
    write_eroded(store, w, &r.eroded)?;
    write_contacts(store, w, &r.contacts)?;
    write_run_summary(store, w, r)?;
    if let Some(m) = &r.mass_scaling {
        write_summary(store, w, "mass_scaling", &[m.target_increment, m.added_mass, m.fraction])?;
        write_named(store, w, MASS_SCALING_SECTIONS, "added_mass", &m.sections)?;
    }
    w.strings(store, "warnings", &r.warnings)?;
    let count = u64::try_from(r.frames.len()).map_err(|_| Error::Limit("the frames".into()))?;
    let mass_scaling = r.mass_scaling.as_ref().map(|m| MassScalingHead { elements: m.elements });
    let head = Head { step: r.step.clone(), increments: r.increments, completed: r.completed, mass_scaling };
    let head = head_value(&head, "the explicit head")?;
    // A run with no frames opens no frame set, so it commits no count.
    let sets = if count == 0 { Vec::new() } else { vec![("frames".to_string(), count)] };
    Ok((head, sets))
}

pub fn read<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<ExplicitResult> {
    let head: Head = read_head(r, "the explicit head")?;
    let nodes = r.labels("nodes")?;
    let elements = r.labels("elements")?;
    let reference_points = read_reference_points(r)?;
    let frames = read_frames(r, nodes.len(), elements.len(), reference_points.len())?;
    let history = read_history(r, reference_points.len())?;
    let run = read_run_summary(r)?;
    let mass_scaling = match head.mass_scaling {
        Some(m) => {
            let [target_increment, added_mass, fraction] = summary::<_, 3>(r, "mass_scaling")?;
            let sections = read_named(r, MASS_SCALING_SECTIONS, "added_mass")?;
            Some(MassScalingSummary { target_increment, elements: m.elements, added_mass, fraction, sections })
        }
        None => None,
    };
    Ok(ExplicitResult {
        step: head.step,
        nodes,
        elements,
        frames,
        history,
        controlling: read_controlling(r)?,
        initial_increment: run.initial_increment,
        increments: head.increments,
        time: run.time,
        completed: head.completed,
        total_mass: run.total_mass,
        energy: run.energy,
        initial_kinetic: run.initial_kinetic,
        eroded: read_eroded(r)?,
        contacts: read_contacts(r)?,
        mass_scaling,
        reference_points,
        warnings: r.strings("warnings")?,
    })
}

/// Write a list of per-step/per-frame reference-point records split into RStore-sized fields (≤ 6 components).
fn write_rp_rows<'a, S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    prefix: &str,
    rows: impl Iterator<Item = &'a [ReferencePointFrame]>,
) -> Result<()> {
    let rows: Vec<&[ReferencePointFrame]> = rows.collect();
    let at = ragged_offsets(rows.iter().map(|r| r.len()))?;
    let disps: Vec<f64> = rows.iter().flat_map(|r| r.iter()).flat_map(|p| p.displacement).collect();
    let vels: Vec<f64> = rows.iter().flat_map(|r| r.iter()).flat_map(|p| p.velocity).collect();
    let omegas: Vec<f64> = rows.iter().flat_map(|r| r.iter()).flat_map(|p| p.angular_velocity).collect();
    let reacts: Vec<f64> = rows.iter().flat_map(|r| r.iter()).flat_map(|p| p.reaction).collect();
    w.ragged_f64(store, &format!("{prefix}_displacement"), 6, &at, &disps)?;
    w.ragged_f64(store, &format!("{prefix}_velocity"), 3, &at, &vels)?;
    w.ragged_f64(store, &format!("{prefix}_angular_velocity"), 3, &at, &omegas)?;
    w.ragged_f64(store, &format!("{prefix}_reaction"), 6, &at, &reacts)
}

/// Read an optional set of per-step/per-frame reference-point ragged fields split under `prefix`.
fn read_rp_rows<S: ReadStore + ?Sized>(
    r: &StepReader<'_, S>,
    prefix: &str,
    count: usize,
    rp_count: usize,
    allow_empty: bool,
    what: &str,
) -> Result<Option<Vec<Vec<ReferencePointFrame>>>> {
    let Some(disps) = read_optional_ragged_f64::<_, 6>(r, &format!("{prefix}_displacement"), count)? else {
        for suffix in ["velocity", "angular_velocity"] {
            if read_optional_ragged_f64::<_, 3>(r, &format!("{prefix}_{suffix}"), count)?.is_some() {
                return Err(Error::Invalid(format!("missing `{prefix}_displacement` for `{prefix}_{suffix}`")));
            }
        }
        if read_optional_ragged_f64::<_, 6>(r, &format!("{prefix}_reaction"), count)?.is_some() {
            return Err(Error::Invalid(format!("missing `{prefix}_displacement` for `{prefix}_reaction`")));
        }
        return Ok(None);
    };
    let vels = ragged::<_, 3>(r, &format!("{prefix}_velocity"), count)?;
    let omegas = ragged::<_, 3>(r, &format!("{prefix}_angular_velocity"), count)?;
    let reacts = ragged::<_, 6>(r, &format!("{prefix}_reaction"), count)?;
    let mut out = Vec::with_capacity(count);
    for (((d_row, v_row), w_row), r_row) in disps.into_iter().zip(vels).zip(omegas).zip(reacts) {
        check_count(what, d_row.len(), rp_count, allow_empty)?;
        check_count(what, v_row.len(), d_row.len(), false)?;
        check_count(what, w_row.len(), d_row.len(), false)?;
        check_count(what, r_row.len(), d_row.len(), false)?;
        out.push(
            d_row
                .into_iter()
                .zip(v_row)
                .zip(w_row)
                .zip(r_row)
                .map(|(((displacement, velocity), angular_velocity), reaction)| ReferencePointFrame {
                    displacement,
                    velocity,
                    angular_velocity,
                    reaction,
                })
                .collect(),
        );
    }
    Ok(Some(out))
}

fn write_reference_points<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, points: &[ReferencePointResult]) -> Result<()> {
    if points.is_empty() {
        return Ok(());
    }
    let labels: Vec<u32> = points.iter().map(|p| p.label).collect();
    let names: Vec<String> = points.iter().map(|p| p.name.clone()).collect();
    let masses: Vec<f64> = points.iter().map(|p| p.mass).collect();
    let coms: Vec<f64> = points.iter().flat_map(|p| p.center_of_mass).collect();
    let disps: Vec<f64> = points.iter().flat_map(|p| p.displacement).collect();
    let vels: Vec<f64> = points.iter().flat_map(|p| p.velocity).collect();
    let omegas: Vec<f64> = points.iter().flat_map(|p| p.angular_velocity).collect();
    let reacts: Vec<f64> = points.iter().flat_map(|p| p.reaction).collect();
    w.column_u32(store, "reference_points", "label", &labels)?;
    w.strings(store, "tables/reference_points/name", &names)?;
    w.column_f64(store, "reference_points", "mass", 1, &masses)?;
    w.column_f64(store, "reference_points", "center_of_mass", 3, &coms)?;
    w.column_f64(store, "reference_points", "displacement", 6, &disps)?;
    w.column_f64(store, "reference_points", "velocity", 3, &vels)?;
    w.column_f64(store, "reference_points", "angular_velocity", 3, &omegas)?;
    w.column_f64(store, "reference_points", "reaction", 6, &reacts)
}

fn read_reference_points<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<ReferencePointResult>> {
    let labels = r.column_u32("reference_points", "label")?;
    let count = labels.len();
    let names = r.strings("tables/reference_points/name")?;
    check_count("the reference point names", names.len(), count, false)?;
    let masses = r.column_f64("reference_points", "mass", 1)?;
    check_count("the reference point masses", masses.len(), count, false)?;
    let coms = records::<3>(&r.column_f64("reference_points", "center_of_mass", 3)?)?;
    check_count("the reference point centres of mass", coms.len(), count, false)?;
    let disps = records::<6>(&r.column_f64("reference_points", "displacement", 6)?)?;
    check_count("the reference point displacements", disps.len(), count, false)?;
    let vels = records::<3>(&r.column_f64("reference_points", "velocity", 3)?)?;
    check_count("the reference point velocities", vels.len(), count, false)?;
    let omegas = records::<3>(&r.column_f64("reference_points", "angular_velocity", 3)?)?;
    check_count("the reference point angular velocities", omegas.len(), count, false)?;
    let reacts = records::<6>(&r.column_f64("reference_points", "reaction", 6)?)?;
    check_count("the reference point reactions", reacts.len(), count, false)?;
    let mut seen_names = HashSet::with_capacity(count);
    let mut seen_labels = HashSet::with_capacity(count);
    let mut out = Vec::with_capacity(count);
    for (((((((name, label), mass), center_of_mass), displacement), velocity), angular_velocity), reaction) in
        names.into_iter().zip(labels).zip(masses).zip(coms).zip(disps).zip(vels).zip(omegas).zip(reacts)
    {
        if !seen_names.insert(name.clone()) {
            return Err(Error::Invalid(format!("the explicit result lists reference point `{name}` twice")));
        }
        if !seen_labels.insert(label) {
            return Err(Error::Invalid(format!("the explicit result lists reference point label {label} twice")));
        }
        out.push(ReferencePointResult { name, label, mass, center_of_mass, displacement, velocity, angular_velocity, reaction });
    }
    Ok(out)
}

/// Writes the frame set `frames` and its table.
fn write_frames<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    frames: &[Frame],
    nodes: usize,
    elements: usize,
    enc: Encoding,
) -> Result<()> {
    if frames.is_empty() {
        return Ok(());
    }
    let count = u64::try_from(frames.len()).map_err(|_| Error::Limit("the frames".into()))?;
    let declared: Vec<usize> = (0..FIELDS.len()).filter(|&i| frames.iter().any(|f| count_of(f, i) > 0)).collect();
    let failed = frames.iter().any(|f| !f.failed.is_empty());

    let mut set = w.frames(store, "frames", "time", count)?;
    let mut blanks: Vec<Vec<f64>> = Vec::with_capacity(declared.len());
    for &i in &declared {
        let field = FIELDS[i];
        set.declare(store, field.name, DataType::F64, field.on, field.components, Some(field.quantity), enc)?;
        blanks.push(vec![f64::NAN; field_len(entities(field.on, nodes, elements), field.components)?]);
    }
    if failed {
        set.declare(store, FAILED, DataType::Bool, "elements", 1, None, Encoding::LOSSLESS)?;
    }
    let failed_blank = vec![false; elements];
    for f in frames {
        // One frame's flat values at a time: the writer copies them into the chunk before the next frame.
        let flats: Vec<Cow<'_, [f64]>> = declared.iter().map(|&i| flat_field(f, i)).collect();
        let mut data: Vec<FrameData<'_>> = Vec::with_capacity(declared.len() + usize::from(failed));
        for (flat, blank) in flats.iter().zip(&blanks) {
            let values: &[f64] = if flat.is_empty() { blank } else { flat };
            data.push(FrameData::F64(values));
        }
        if failed {
            data.push(FrameData::Bool(if f.failed.is_empty() { &failed_blank } else { &f.failed }));
        }
        set.push(store, f.time, &data)?;
    }
    set.finish(store)?;

    for &i in &declared {
        let present: Vec<bool> = frames.iter().map(|f| count_of(f, i) > 0).collect();
        w.column_bool(store, "frames", &format!("{}_present", FIELDS[i].name), &present)?;
    }
    if failed {
        let present: Vec<bool> = frames.iter().map(|f| !f.failed.is_empty()).collect();
        w.column_bool(store, "frames", &format!("{FAILED}_present"), &present)?;
    }
    if frames.iter().any(|f| !f.beams.is_empty()) {
        write_frame_beams(store, w, frames)?;
    }
    if frames.iter().any(|f| !f.shells.is_empty()) {
        write_frame_shells(store, w, frames)?;
    }
    if frames.iter().any(|f| !f.reference_points.is_empty()) {
        write_rp_rows(store, w, "tables/frames/rp", frames.iter().map(|f| f.reference_points.as_slice()))?;
    }
    Ok(())
}

fn write_frame_shells<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, frames: &[Frame]) -> Result<()> {
    let frame_at = ragged_offsets(frames.iter().map(|f| f.shells.len()))?;
    let all = || frames.iter().flat_map(|f| f.shells.iter());
    let labels: Vec<u32> = all().map(|s| s.label).collect();
    w.ragged_u32(store, "tables/frames/shell_label", &frame_at, &labels)?;
    let axes: Vec<f64> = all().flat_map(|s| s.stress.axes.iter().flatten().copied()).collect();
    w.ragged_f64(store, "tables/frames/shell_axes", 9, &frame_at, &axes)?;
    let write_rows = |store: &mut S, w: &mut StepWriter, name: &str, k: usize, counts: Vec<usize>, values: Vec<f64>| -> Result<()> {
        let at = ragged_offsets(counts)?;
        w.ragged_f64(store, name, k, &at, &values)
    };
    write_rows(
        store,
        w,
        "tables/frame_shells/forces",
        8,
        all().map(|s| s.stress.forces.len()).collect(),
        all().flat_map(|s| flat(&s.stress.forces)).collect(),
    )?;
    write_rows(
        store,
        w,
        "tables/frame_shells/bottom",
        6,
        all().map(|s| s.stress.bottom.len()).collect(),
        all().flat_map(|s| flat(&s.stress.bottom)).collect(),
    )?;
    write_rows(
        store,
        w,
        "tables/frame_shells/middle",
        6,
        all().map(|s| s.stress.middle.len()).collect(),
        all().flat_map(|s| flat(&s.stress.middle)).collect(),
    )?;
    write_rows(store, w, "tables/frame_shells/top", 6, all().map(|s| s.stress.top.len()).collect(), all().flat_map(|s| flat(&s.stress.top)).collect())
}

fn read_frame_shells<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, count: usize) -> Result<Vec<Vec<ShellFrame>>> {
    let (label_offsets, label_values) = r.ragged_u32("tables/frames/shell_label")?;
    let axes = read_optional_ragged_f64::<_, 9>(r, "tables/frames/shell_axes", count)?;
    let labels_absent = label_offsets.is_empty() && label_values.is_empty();
    let total_shells = label_values.len();
    let forces = read_optional_ragged_f64::<_, 8>(r, "tables/frame_shells/forces", total_shells)?;
    let bottom = read_optional_ragged_f64::<_, 6>(r, "tables/frame_shells/bottom", total_shells)?;
    let middle = read_optional_ragged_f64::<_, 6>(r, "tables/frame_shells/middle", total_shells)?;
    let top = read_optional_ragged_f64::<_, 6>(r, "tables/frame_shells/top", total_shells)?;
    if labels_absent && axes.is_none() && forces.is_none() && bottom.is_none() && middle.is_none() && top.is_none() {
        return Ok(vec![Vec::new(); count]);
    }
    let (Some(axes), Some(forces), Some(bottom), Some(middle), Some(top)) = (axes, forces, bottom, middle, top) else {
        return Err(Error::Invalid("the frame shell tables are incomplete".into()));
    };
    if labels_absent {
        return Err(Error::Invalid("the frame shell labels are missing".into()));
    }
    check_count("tables/frames/shell_label", label_offsets.len().saturating_sub(1), count, false)?;
    let labels = label_offsets
        .windows(2)
        .map(|w| {
            let [start, end] = w else {
                return Err(Error::Invalid("the offsets of `tables/frames/shell_label` are not pairs".into()));
            };
            let start = usize::try_from(*start).map_err(|_| Error::Invalid("the offsets of `tables/frames/shell_label` are out of range".into()))?;
            let end = usize::try_from(*end).map_err(|_| Error::Invalid("the offsets of `tables/frames/shell_label` are out of range".into()))?;
            if start > end || end > label_values.len() {
                return Err(Error::Invalid("the offsets of `tables/frames/shell_label` are out of range".into()));
            }
            label_values
                .get(start..end)
                .map(<[u32]>::to_vec)
                .ok_or_else(|| Error::Invalid("the items of `tables/frames/shell_label` are out of range".into()))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut forces = forces.into_iter();
    let mut bottom = bottom.into_iter();
    let mut middle = middle.into_iter();
    let mut top = top.into_iter();
    let mut out = Vec::with_capacity(count);
    for (ls, ax) in labels.into_iter().zip(axes) {
        check_count("a frame's shell axes", ax.len(), ls.len(), false)?;
        let mut frame_shells = Vec::with_capacity(ls.len());
        for (label, a) in ls.into_iter().zip(ax) {
            frame_shells.push(ShellFrame {
                label,
                stress: ShellStress {
                    axes: axes_of(&a),
                    forces: next_of(&mut forces, "frame_shells")?,
                    bottom: next_of(&mut bottom, "frame_shells")?,
                    middle: next_of(&mut middle, "frame_shells")?,
                    top: next_of(&mut top, "frame_shells")?,
                },
            });
        }
        out.push(frame_shells);
    }
    Ok(out)
}

fn write_frame_beams<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, frames: &[Frame]) -> Result<()> {
    let at = ragged_offsets(frames.iter().map(|f| f.beams.len()))?;
    let all = || frames.iter().flat_map(|f| f.beams.iter());
    let labels: Vec<u32> = all().map(|b| b.label).collect();
    w.ragged_u32(store, "tables/frames/beam_label", &at, &labels)?;
    let first: Vec<f64> = all().flat_map(|b| b.forces.axes[0].iter().flatten().copied()).collect();
    w.ragged_f64(store, "tables/frames/beam_first_axes", 9, &at, &first)?;
    let second: Vec<f64> = all().flat_map(|b| b.forces.axes[1].iter().flatten().copied()).collect();
    w.ragged_f64(store, "tables/frames/beam_second_axes", 9, &at, &second)?;
    let ends: Vec<f64> = all().flat_map(|b| flat(&b.forces.ends)).collect();
    w.ragged_f64(store, "tables/frames/beam_ends", 12, &at, &ends)
}

fn axes_of(a: &[f64; 9]) -> Axes {
    let [a0, a1, a2, a3, a4, a5, a6, a7, a8] = *a;
    [[a0, a1, a2], [a3, a4, a5], [a6, a7, a8]]
}

fn beam_ends(e: &[f64; 12]) -> Result<[[f64; 6]; 2]> {
    records::<6>(e)?.try_into().map_err(|_| Error::Invalid("the beam ends are not two rows".into()))
}

fn read_optional_ragged_f64<S: ReadStore + ?Sized, const K: usize>(
    r: &StepReader<'_, S>,
    name: &str,
    count: usize,
) -> Result<Option<Vec<Vec<[f64; K]>>>> {
    let (offsets, values) = r.ragged_f64(name, K)?;
    if offsets.is_empty() && values.is_empty() {
        return Ok(None);
    }
    check_count(name, offsets.len().saturating_sub(1), count, false)?;
    let items = records::<K>(&values)?;
    let rows = offsets
        .windows(2)
        .map(|w| {
            let [start, end] = w else {
                return Err(Error::Invalid(format!("the offsets of `{name}` are not pairs")));
            };
            let start = usize::try_from(*start).map_err(|_| Error::Invalid(format!("the offsets of `{name}` are out of range")))?;
            let end = usize::try_from(*end).map_err(|_| Error::Invalid(format!("the offsets of `{name}` are out of range")))?;
            if start > end || end > items.len() {
                return Err(Error::Invalid(format!("the offsets of `{name}` are not within its {} items", items.len())));
            }
            items.get(start..end).map(<[[f64; K]]>::to_vec).ok_or_else(|| Error::Invalid(format!("the items of `{name}` are out of range")))
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(Some(rows))
}

fn read_frame_beams<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, count: usize) -> Result<Vec<Vec<BeamFrame>>> {
    let (label_offsets, label_values) = r.ragged_u32("tables/frames/beam_label")?;
    let first = read_optional_ragged_f64::<_, 9>(r, "tables/frames/beam_first_axes", count)?;
    let second = read_optional_ragged_f64::<_, 9>(r, "tables/frames/beam_second_axes", count)?;
    let ends = read_optional_ragged_f64::<_, 12>(r, "tables/frames/beam_ends", count)?;
    let labels_absent = label_offsets.is_empty() && label_values.is_empty();
    if labels_absent && first.is_none() && second.is_none() && ends.is_none() {
        return Ok(vec![Vec::new(); count]);
    }
    let (Some(first), Some(second), Some(ends)) = (first, second, ends) else {
        return Err(Error::Invalid("the frame beam tables are incomplete".into()));
    };
    if labels_absent {
        return Err(Error::Invalid("the frame beam labels are missing".into()));
    }
    check_count("tables/frames/beam_label", label_offsets.len().saturating_sub(1), count, false)?;
    let labels = label_offsets
        .windows(2)
        .map(|w| {
            let [start, end] = w else {
                return Err(Error::Invalid("the offsets of `tables/frames/beam_label` are not pairs".into()));
            };
            let start = usize::try_from(*start).map_err(|_| Error::Invalid("the offsets of `tables/frames/beam_label` are out of range".into()))?;
            let end = usize::try_from(*end).map_err(|_| Error::Invalid("the offsets of `tables/frames/beam_label` are out of range".into()))?;
            if start > end || end > label_values.len() {
                return Err(Error::Invalid("the offsets of `tables/frames/beam_label` are out of range".into()));
            }
            label_values
                .get(start..end)
                .map(<[u32]>::to_vec)
                .ok_or_else(|| Error::Invalid("the items of `tables/frames/beam_label` are out of range".into()))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut out = Vec::with_capacity(count);
    for (((ls, fs), ss), es) in labels.into_iter().zip(first).zip(second).zip(ends) {
        let n = ls.len();
        check_count("a frame's beam first axes", fs.len(), n, false)?;
        check_count("a frame's beam second axes", ss.len(), n, false)?;
        check_count("a frame's beam ends", es.len(), n, false)?;
        let frame_beams = ls
            .into_iter()
            .zip(fs)
            .zip(ss)
            .zip(es)
            .map(|(((label, f), s), e)| Ok(BeamFrame { label, forces: BeamForces { axes: [axes_of(&f), axes_of(&s)], ends: beam_ends(&e)? } }))
            .collect::<Result<Vec<_>>>()?;
        out.push(frame_beams);
    }
    Ok(out)
}

/// Reads the frame set back. A field is declared when its `<field>_present` column exists (the store is the one
/// record of it); its flags say which frames hold it, and an absent field is empty.
fn read_frames<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, nodes: usize, elements: usize, reference_points: usize) -> Result<Vec<Frame>> {
    if r.frames("frames") == 0 {
        return Ok(Vec::new());
    }
    let count = frame_count(r, "frames")?;
    let presence = |name: &str| -> Result<Option<Vec<bool>>> {
        let flags = r.column_bool("frames", &format!("{name}_present"))?;
        if flags.is_empty() {
            return Ok(None);
        }
        check_count(&format!("the `{name}` presence"), flags.len(), count, false)?;
        Ok(Some(flags))
    };
    let mut fields: Vec<Option<Vec<bool>>> = Vec::with_capacity(FIELDS.len());
    for field in FIELDS {
        fields.push(presence(field.name)?);
    }
    let failed = presence(FAILED)?;
    let mut axis = r.axis("frames")?.into_iter();

    // Each field is read once for the whole set; a frame takes its slice of the values.
    let mut columns: Vec<Option<Vec<f64>>> = Vec::with_capacity(FIELDS.len());
    for (field, present) in FIELDS.iter().zip(&fields) {
        columns.push(match present {
            Some(flags) if flags.contains(&true) => Some(r.frames_f64("frames", field.name)?),
            _ => None,
        });
    }
    let failed_column = match &failed {
        Some(flags) if flags.contains(&true) => Some(r.frames_bool("frames", FAILED)?),
        _ => None,
    };
    let mut beams = read_frame_beams(r, count)?.into_iter();
    let mut shells = read_frame_shells(r, count)?.into_iter();
    let mut ref_points = read_rp_rows(r, "tables/frames/rp", count, reference_points, true, "a frame's reference points")?
        .unwrap_or_else(|| vec![Vec::new(); count])
        .into_iter();
    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let mut values: Vec<Vec<f64>> = Vec::with_capacity(FIELDS.len());
        for (field, (present, column)) in FIELDS.iter().zip(fields.iter().zip(&columns)) {
            let here = present.as_ref().is_some_and(|p| p.get(i).copied().unwrap_or(false));
            values.push(match column {
                Some(all) if here => frame_of(all, i, field_len(entities(field.on, nodes, elements), field.components)?)?.to_vec(),
                _ => Vec::new(),
            });
        }
        let failed_here = failed.as_ref().is_some_and(|p| p.get(i).copied().unwrap_or(false));
        let failed_flags = match &failed_column {
            Some(all) if failed_here => frame_of(all, i, elements)?.to_vec(),
            _ => Vec::new(),
        };
        let [displacement, velocity, stress, strain, plastic_strain, damage, temperature, rotation, angular_velocity] =
            <[Vec<f64>; 9]>::try_from(values).map_err(|_| Error::Invalid("a frame's fields are not all there".into()))?;
        out.push(Frame {
            time: next_of(&mut axis, "frames")?,
            displacement: records::<3>(&displacement)?,
            velocity: records::<3>(&velocity)?,
            stress: records::<6>(&stress)?,
            strain: records::<6>(&strain)?,
            plastic_strain,
            damage,
            temperature,
            failed: failed_flags,
            rotation: records::<3>(&rotation)?,
            angular_velocity: records::<3>(&angular_velocity)?,
            beams: next_of(&mut beams, "frames")?,
            shells: next_of(&mut shells, "frames")?,
            reference_points: next_of(&mut ref_points, "frames")?,
        });
    }
    Ok(out)
}

fn write_history<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, h: &History, reference_points: usize) -> Result<()> {
    let samples = h.time.len();
    check_count("the history increments", h.increment.len(), samples, false)?;
    check_count("the history energies", h.energies.len(), samples, false)?;
    check_count("the history momentum", h.momentum.len(), samples, false)?;
    check_count("the history constraint forces", h.constraint_force.len(), samples, false)?;
    check_count("the history contact forces", h.contact_force.len(), samples, false)?;
    check_count("the history displacements", h.displacement.len(), samples, false)?;
    check_count("the history velocities", h.velocity.len(), samples, false)?;
    check_count("the constraint moment history", h.constraint_moment.len(), samples, true)?;
    check_count("the rotation history", h.rotation.len(), samples, true)?;
    check_count("the angular velocity history", h.angular_velocity.len(), samples, true)?;
    check_count("the reference point history", h.reference_points.len(), samples, true)?;
    for list in h.displacement.iter().chain(&h.velocity) {
        check_count("a history sample's nodal values", list.len(), h.nodes.len(), true)?;
    }
    for list in h.rotation.iter().chain(&h.angular_velocity) {
        check_count("a history sample's rotational values", list.len(), h.nodes.len(), false)?;
    }
    for list in &h.reference_points {
        check_count("a history sample's reference points", list.len(), reference_points, false)?;
    }
    if !h.nodes.is_empty() {
        w.column_u32(store, "history_nodes", "label", &h.nodes)?;
    }
    if samples == 0 {
        return Ok(());
    }
    w.column_f64(store, "history", "time", 1, &h.time)?;
    w.column_f64(store, "history", "increment", 1, &h.increment)?;
    let energies: Vec<f64> = h.energies.iter().flat_map(energy_values).collect();
    w.column_f64(store, "history", "energies", 12, &energies)?;
    w.column_f64(store, "history", "momentum", 3, &flat(&h.momentum))?;
    w.column_f64(store, "history", "constraint_force", 3, &flat(&h.constraint_force))?;
    if !h.constraint_moment.is_empty() {
        w.column_f64(store, "history", "constraint_moment", 3, &flat(&h.constraint_moment))?;
    }
    ragged_scalars(store, w, "tables/history/contact_force", &h.contact_force)?;
    ragged_records(store, w, "tables/history/displacement", &h.displacement)?;
    ragged_records(store, w, "tables/history/velocity", &h.velocity)?;
    if !h.rotation.is_empty() {
        ragged_records(store, w, "tables/history/rotation", &h.rotation)?;
    }
    if !h.angular_velocity.is_empty() {
        ragged_records(store, w, "tables/history/angular_velocity", &h.angular_velocity)?;
    }
    if !h.reference_points.is_empty() {
        write_rp_rows(store, w, "tables/history/rp", h.reference_points.iter().map(Vec::as_slice))?;
    }
    Ok(())
}

fn ragged_scalars<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, name: &str, lists: &[Vec<f64>]) -> Result<()> {
    let at = ragged_offsets(lists.iter().map(Vec::len))?;
    let values: Vec<f64> = lists.iter().flatten().copied().collect();
    w.ragged_f64(store, name, 1, &at, &values)
}

fn ragged_records<S: WriteStore + ?Sized, const K: usize>(store: &mut S, w: &mut StepWriter, name: &str, lists: &[Vec<[f64; K]>]) -> Result<()> {
    let at = ragged_offsets(lists.iter().map(Vec::len))?;
    let values: Vec<f64> = lists.iter().flatten().flatten().copied().collect();
    w.ragged_f64(store, name, K, &at, &values)
}

fn read_history<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, reference_points_count: usize) -> Result<History> {
    let nodes = r.column_u32("history_nodes", "label")?;
    let time = r.column_f64("history", "time", 1)?;
    let samples = time.len();
    let increment = r.column_f64("history", "increment", 1)?;
    check_count("the history increments", increment.len(), samples, false)?;
    let energies = records::<12>(&r.column_f64("history", "energies", 12)?)?;
    check_count("the history energies", energies.len(), samples, false)?;
    let momentum = records::<3>(&r.column_f64("history", "momentum", 3)?)?;
    check_count("the history momentum", momentum.len(), samples, false)?;
    let constraint_force = records::<3>(&r.column_f64("history", "constraint_force", 3)?)?;
    check_count("the history constraint forces", constraint_force.len(), samples, false)?;
    let constraint_moment = records::<3>(&r.column_f64("history", "constraint_moment", 3)?)?;
    check_count("the constraint moment history", constraint_moment.len(), samples, true)?;
    let contact_force = scalars(ragged::<_, 1>(r, "tables/history/contact_force", samples)?);
    let displacement = ragged::<_, 3>(r, "tables/history/displacement", samples)?;
    let velocity = ragged::<_, 3>(r, "tables/history/velocity", samples)?;
    let rotation = read_optional_ragged_f64::<_, 3>(r, "tables/history/rotation", samples)?.unwrap_or_default();
    let angular_velocity = read_optional_ragged_f64::<_, 3>(r, "tables/history/angular_velocity", samples)?.unwrap_or_default();
    let reference_points =
        read_rp_rows(r, "tables/history/rp", samples, reference_points_count, false, "a history sample's reference points")?.unwrap_or_default();
    for list in displacement.iter().chain(&velocity) {
        check_count("a history sample's nodal values", list.len(), nodes.len(), true)?;
    }
    for list in rotation.iter().chain(&angular_velocity) {
        check_count("a history sample's rotational values", list.len(), nodes.len(), false)?;
    }
    Ok(History {
        time,
        increment,
        energies: energies.into_iter().map(energies_of).collect(),
        momentum,
        constraint_force,
        contact_force,
        nodes,
        displacement,
        velocity,
        constraint_moment,
        rotation,
        angular_velocity,
        reference_points,
    })
}

fn write_controlling<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, controlling: &[ControllingElement]) -> Result<()> {
    if controlling.is_empty() {
        return Ok(());
    }
    let labels: Vec<u32> = controlling.iter().map(|c| c.label).collect();
    w.column_u32(store, "controlling", "label", &labels)?;
    let increments: Vec<f64> = controlling.iter().map(|c| c.increment).collect();
    w.column_f64(store, "controlling", "increment", 1, &increments)
}

fn read_controlling<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<ControllingElement>> {
    let labels = r.column_u32("controlling", "label")?;
    let increments = r.column_f64("controlling", "increment", 1)?;
    check_count("the controlling increments", increments.len(), labels.len(), false)?;
    Ok(labels.into_iter().zip(increments).map(|(label, increment)| ControllingElement { label, increment }).collect())
}

fn write_eroded<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, eroded: &[ErodedElement]) -> Result<()> {
    if eroded.is_empty() {
        return Ok(());
    }
    let labels: Vec<u32> = eroded.iter().map(|e| e.label).collect();
    w.column_u32(store, "eroded", "label", &labels)?;
    let times: Vec<f64> = eroded.iter().map(|e| e.time).collect();
    w.column_f64(store, "eroded", "time", 1, &times)?;
    let energies: Vec<f64> = eroded.iter().map(|e| e.internal_energy).collect();
    w.column_f64(store, "eroded", "internal_energy", 1, &energies)?;
    let failures = eroded.iter().map(|e| serde_name(e.failure)).collect::<Result<Vec<String>>>()?;
    w.strings(store, "tables/eroded/failure", &failures)
}

fn read_eroded<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<ErodedElement>> {
    let labels = r.column_u32("eroded", "label")?;
    let count = labels.len();
    let times = r.column_f64("eroded", "time", 1)?;
    check_count("the erosion times", times.len(), count, false)?;
    let energies = r.column_f64("eroded", "internal_energy", 1)?;
    check_count("the erosion energies", energies.len(), count, false)?;
    let failures = r.strings("tables/eroded/failure")?;
    check_count("the erosion failures", failures.len(), count, false)?;
    let failures = failures.iter().map(|name| from_serde_name::<Failure>("an erosion failure", name)).collect::<Result<Vec<Failure>>>()?;
    Ok(labels
        .into_iter()
        .zip(times)
        .zip(energies)
        .zip(failures)
        .map(|(((label, time), internal_energy), failure)| ErodedElement { label, time, failure, internal_energy })
        .collect())
}

fn write_contacts<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, contacts: &[ContactSummary]) -> Result<()> {
    if contacts.is_empty() {
        return Ok(());
    }
    let names: Vec<String> = contacts.iter().map(|c| c.name.clone()).collect();
    w.strings(store, "tables/contacts/name", &names)?;
    let column = |f: fn(&ContactSummary) -> f64| -> Vec<f64> { contacts.iter().map(f).collect() };
    w.column_f64(store, "contacts", "peak_force", 1, &column(|c| c.peak_force))?;
    w.column_f64(store, "contacts", "peak_time", 1, &column(|c| c.peak_time))?;
    w.column_f64(store, "contacts", "max_penetration", 1, &column(|c| c.max_penetration))?;
    w.column_f64(store, "contacts", "friction", 1, &column(|c| c.friction))?;
    w.column_f64(store, "contacts", "first_contact", 1, &column(|c| c.first_contact.unwrap_or(f64::NAN)))?;
    w.column_bool(store, "contacts", "first_contact_present", &contacts.iter().map(|c| c.first_contact.is_some()).collect::<Vec<_>>())?;
    w.column_f64(store, "contacts", "last_contact", 1, &column(|c| c.last_contact.unwrap_or(f64::NAN)))?;
    w.column_bool(store, "contacts", "last_contact_present", &contacts.iter().map(|c| c.last_contact.is_some()).collect::<Vec<_>>())?;
    write_adjustments(store, w, contacts)
}

/// Each contact's adjusted nodes as ragged rows of the table `contacts`: the node, element, face and depth.
fn write_adjustments<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, contacts: &[ContactSummary]) -> Result<()> {
    let at = ragged_offsets(contacts.iter().map(|c| c.adjusted.len()))?;
    let all = || contacts.iter().flat_map(|c| c.adjusted.iter());
    w.ragged_u32(store, "tables/contacts/adjusted_node", &at, &all().map(|a| a.node).collect::<Vec<u32>>())?;
    w.ragged_u32(store, "tables/contacts/adjusted_element", &at, &all().map(|a| a.element).collect::<Vec<u32>>())?;
    w.ragged_u32(store, "tables/contacts/adjusted_face", &at, &all().map(|a| u32::from(a.face)).collect::<Vec<u32>>())?;
    w.ragged_f64(store, "tables/contacts/adjusted_depth", 1, &at, &all().map(|a| a.depth).collect::<Vec<f64>>())
}

fn read_adjustments<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, count: usize) -> Result<Vec<Vec<Adjustment>>> {
    let nodes = ragged_u32(r, "tables/contacts/adjusted_node", count)?;
    let elements = ragged_u32(r, "tables/contacts/adjusted_element", count)?;
    let faces = ragged_u32(r, "tables/contacts/adjusted_face", count)?;
    let depths = scalars(ragged::<_, 1>(r, "tables/contacts/adjusted_depth", count)?);
    nodes
        .into_iter()
        .zip(elements)
        .zip(faces)
        .zip(depths)
        .map(|(((nodes, elements), faces), depths)| {
            check_count("a contact's adjusted elements", elements.len(), nodes.len(), false)?;
            check_count("a contact's adjusted faces", faces.len(), nodes.len(), false)?;
            check_count("a contact's adjusted depths", depths.len(), nodes.len(), false)?;
            nodes
                .into_iter()
                .zip(elements)
                .zip(faces)
                .zip(depths)
                .map(|(((node, element), face), depth)| {
                    let face = u8::try_from(face).map_err(|_| Error::Invalid(format!("an adjusted face {face} is not a face")))?;
                    Ok(Adjustment { node, element, face, depth })
                })
                .collect()
        })
        .collect()
}

fn read_contacts<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<Vec<ContactSummary>> {
    let names = r.strings("tables/contacts/name")?;
    let count = names.len();
    let column = |name: &str| -> Result<Vec<f64>> {
        let values = r.column_f64("contacts", name, 1)?;
        check_count(&format!("the contact `{name}`"), values.len(), count, false)?;
        Ok(values)
    };
    let mut peak_force = column("peak_force")?.into_iter();
    let mut peak_time = column("peak_time")?.into_iter();
    let mut max_penetration = column("max_penetration")?.into_iter();
    let mut friction = column("friction")?.into_iter();
    let mut first_contact = column("first_contact")?.into_iter();
    let mut last_contact = column("last_contact")?.into_iter();
    let flags = |name: &str| -> Result<std::vec::IntoIter<bool>> {
        let values = r.column_bool("contacts", name)?;
        check_count(&format!("the contact `{name}`"), values.len(), count, false)?;
        Ok(values.into_iter())
    };
    let mut first_present = flags("first_contact_present")?;
    let mut last_present = flags("last_contact_present")?;
    let mut adjusted = read_adjustments(r, count)?.into_iter();

    let mut out = Vec::with_capacity(count);
    for name in names {
        let adjusted = next_of(&mut adjusted, "contacts")?;
        out.push(ContactSummary {
            name,
            adjusted,
            peak_force: next_of(&mut peak_force, "contacts")?,
            peak_time: next_of(&mut peak_time, "contacts")?,
            first_contact: optional(next_of(&mut first_present, "contacts")?, next_of(&mut first_contact, "contacts")?),
            last_contact: optional(next_of(&mut last_present, "contacts")?, next_of(&mut last_contact, "contacts")?),
            max_penetration: next_of(&mut max_penetration, "contacts")?,
            friction: next_of(&mut friction, "contacts")?,
        });
    }
    Ok(out)
}

fn optional(present: bool, value: f64) -> Option<f64> {
    present.then_some(value)
}

fn write_run_summary<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, r: &ExplicitResult) -> Result<()> {
    write_summary(store, w, "energy", &energy_values(&r.energy))?;
    write_summary(store, w, "initial_kinetic", &[r.initial_kinetic])?;
    write_summary(store, w, "time", &[r.time])?;
    write_summary(store, w, "total_mass", &[r.total_mass])?;
    write_summary(store, w, "initial_increment", &[r.initial_increment])
}

/// The run's energies and scalars, which may be NaN.
struct RunSummary {
    energy: Energies,
    initial_kinetic: f64,
    time: f64,
    total_mass: f64,
    initial_increment: f64,
}

fn read_run_summary<S: ReadStore + ?Sized>(r: &StepReader<'_, S>) -> Result<RunSummary> {
    let scalar = |name: &str| -> Result<f64> { Ok(summary::<_, 1>(r, name)?[0]) };
    Ok(RunSummary {
        energy: energies_of(summary(r, "energy")?),
        initial_kinetic: scalar("initial_kinetic")?,
        time: scalar("time")?,
        total_mass: scalar("total_mass")?,
        initial_increment: scalar("initial_increment")?,
    })
}

/// An explicit result is checked for what reading it relies on: ascending node and element labels, and per frame the
/// arrays of the lengths of the nodes and elements they follow.
pub fn check(e: &ExplicitResult) -> Result<()> {
    if !ascending(&e.nodes) || !ascending(&e.elements) {
        return Err(Error::Invalid("its node or element labels do not ascend".into()));
    }
    if !e.reference_points.is_empty() {
        let mut seen_names = HashSet::with_capacity(e.reference_points.len());
        let mut seen_labels = HashSet::with_capacity(e.reference_points.len());
        for rp in &e.reference_points {
            if !seen_names.insert(rp.name.as_str()) {
                return Err(Error::Invalid(format!("the explicit result lists reference point `{}` twice", rp.name)));
            }
            if !seen_labels.insert(rp.label) {
                return Err(Error::Invalid(format!("the explicit result lists reference point label {} twice", rp.label)));
            }
        }
    }
    for f in &e.frames {
        check_count("a frame's displacement", f.displacement.len(), e.nodes.len(), true)?;
        check_count("a frame's velocity", f.velocity.len(), e.nodes.len(), true)?;
        check_count("a frame's rotation", f.rotation.len(), e.nodes.len(), true)?;
        check_count("a frame's angular velocity", f.angular_velocity.len(), e.nodes.len(), true)?;
        if f.rotation.is_empty() != f.angular_velocity.is_empty() {
            return Err(Error::Invalid("a frame's rotation and angular velocity must be both present or both empty".into()));
        }
        check_count("a frame's stress", f.stress.len(), e.elements.len(), true)?;
        check_count("a frame's strain", f.strain.len(), e.elements.len(), true)?;
        check_count("a frame's plastic strain", f.plastic_strain.len(), e.elements.len(), true)?;
        check_count("a frame's damage", f.damage.len(), e.elements.len(), true)?;
        check_count("a frame's temperature", f.temperature.len(), e.elements.len(), true)?;
        check_count("a frame's erosion", f.failed.len(), e.elements.len(), true)?;
        check_count("a frame's reference points", f.reference_points.len(), e.reference_points.len(), true)?;
        if !f.beams.is_empty() {
            let mut seen = HashSet::with_capacity(f.beams.len());
            for beam in &f.beams {
                if !seen.insert(beam.label) {
                    return Err(Error::Invalid(format!("a frame lists beam element {} twice", beam.label)));
                }
                if e.elements.binary_search(&beam.label).is_err() {
                    return Err(Error::Invalid(format!("a frame's beam element {} is not in the solved elements", beam.label)));
                }
            }
        }
        if !f.shells.is_empty() {
            let mut seen = HashSet::with_capacity(f.shells.len());
            for shell in &f.shells {
                if !seen.insert(shell.label) {
                    return Err(Error::Invalid(format!("a frame lists shell element {} twice", shell.label)));
                }
                if e.elements.binary_search(&shell.label).is_err() {
                    return Err(Error::Invalid(format!("a frame's shell element {} is not in the solved elements", shell.label)));
                }
            }
        }
    }
    let samples = e.history.time.len();
    check_count("the constraint moment history", e.history.constraint_moment.len(), samples, true)?;
    check_count("the rotation history", e.history.rotation.len(), samples, true)?;
    check_count("the angular velocity history", e.history.angular_velocity.len(), samples, true)?;
    check_count("the reference point history", e.history.reference_points.len(), samples, true)?;
    if e.history.rotation.is_empty() != e.history.angular_velocity.is_empty() {
        return Err(Error::Invalid("the rotation and angular velocity histories must be both present or both empty".into()));
    }
    for list in e.history.rotation.iter().chain(&e.history.angular_velocity) {
        check_count("a history sample's rotational values", list.len(), e.history.nodes.len(), false)?;
    }
    for list in &e.history.reference_points {
        check_count("a history sample's reference points", list.len(), e.reference_points.len(), false)?;
    }
    Ok(())
}
