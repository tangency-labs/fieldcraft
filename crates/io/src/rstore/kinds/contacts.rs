//! The contact tables of a static result: one row per contact, its per-node members ragged, and a `frame` column for
//! the contacts of a frame set. The end-of-step contacts and the per-frame contacts share this layout.

use fieldcraft_solver::contact::{ContactResult, Status};

use super::common::{ascending, check_count, from_serde_name, next_of, ragged, ragged_offsets, ragged_u32, records, scalars, serde_name};
use crate::rstore::{StepReader, StepWriter};
use crate::store::{ReadStore, WriteStore};
use crate::{Error, Result};

/// The status names in the order the head lists them: a status is stored as its index in this list.
pub(crate) fn status_names() -> Result<Vec<String>> {
    [Status::Open, Status::Closed, Status::Stick, Status::Slip].into_iter().map(serde_name).collect()
}

/// Writes the contacts as rows of `tables/<table>`, each with its frame (`Some` for every row of a framed table, `None`
/// for none). Nothing is written for no contacts.
pub(crate) fn write<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    table: &str,
    names: &[String],
    contacts: &[(Option<u32>, &ContactResult)],
) -> Result<()> {
    let Some((first, _)) = contacts.first() else {
        return Ok(());
    };
    let framed = first.is_some();
    if contacts.iter().any(|(frame, _)| frame.is_some() != framed) {
        return Err(Error::Invalid(format!("the contacts of `{table}` mix framed and unframed rows")));
    }
    for (_, c) in contacts {
        check_contact(c)?;
    }
    let column = |name: &str| format!("tables/{table}/{name}");
    let labels: Vec<String> = contacts.iter().map(|(_, c)| c.name.clone()).collect();
    w.strings(store, &column("name"), &labels)?;
    if framed {
        let frames: Vec<u32> = contacts.iter().filter_map(|(frame, _)| *frame).collect();
        w.column_u32(store, table, "frame", &frames)?;
    }
    let force: Vec<f64> = contacts.iter().flat_map(|(_, c)| c.force).collect();
    w.column_f64(store, table, "force", 3, &force)?;
    let normal: Vec<f64> = contacts.iter().map(|(_, c)| c.normal_force).collect();
    w.column_f64(store, table, "normal_force", 1, &normal)?;
    let penetration: Vec<f64> = contacts.iter().map(|(_, c)| c.penetration).collect();
    w.column_f64(store, table, "penetration", 1, &penetration)?;
    // Columns of their own only where a contact has them: a result without them reads as before.
    optional(store, w, table, "closed_area", contacts.iter().map(|(_, c)| c.closed_area))?;
    optional(store, w, table, "interference", contacts.iter().map(|(_, c)| c.interference))?;
    let augmentations = contacts
        .iter()
        .map(|(_, c)| u32::try_from(c.augmentations).map_err(|_| Error::Limit(format!("the augmentations of `{}`", c.name))))
        .collect::<Result<Vec<u32>>>()?;
    w.column_u32(store, table, "augmentations", &augmentations)?;

    let nodes_at = ragged_offsets(contacts.iter().map(|(_, c)| c.nodes.len()))?;
    let nodes: Vec<u32> = contacts.iter().flat_map(|(_, c)| c.nodes.iter().copied()).collect();
    w.ragged_u32(store, &column("nodes"), &nodes_at, &nodes)?;
    let pressure: Vec<f64> = contacts.iter().flat_map(|(_, c)| c.pressure.iter().copied()).collect();
    w.ragged_f64(store, &column("pressure"), 1, &nodes_at, &pressure)?;

    let multiplier_at = ragged_offsets(contacts.iter().map(|(_, c)| c.multiplier.len()))?;
    let multiplier: Vec<f64> = contacts.iter().flat_map(|(_, c)| c.multiplier.iter().copied()).collect();
    w.ragged_f64(store, &column("multiplier"), 1, &multiplier_at, &multiplier)?;

    let shear_at = ragged_offsets(contacts.iter().map(|(_, c)| c.shear.len()))?;
    let shear: Vec<f64> = contacts.iter().flat_map(|(_, c)| c.shear.iter().flatten().copied()).collect();
    w.ragged_f64(store, &column("shear"), 3, &shear_at, &shear)?;
    let slip_at = ragged_offsets(contacts.iter().map(|(_, c)| c.slip.len()))?;
    let slip: Vec<f64> = contacts.iter().flat_map(|(_, c)| c.slip.iter().flatten().copied()).collect();
    w.ragged_f64(store, &column("slip"), 3, &slip_at, &slip)?;

    let gap: Vec<f64> = contacts.iter().flat_map(|(_, c)| c.gap.iter().map(|g| g.unwrap_or(f64::NAN))).collect();
    w.ragged_f64(store, &column("gap"), 1, &nodes_at, &gap)?;
    let gap_present: Vec<u32> = contacts.iter().flat_map(|(_, c)| c.gap.iter().map(|g| u32::from(g.is_some()))).collect();
    w.ragged_u32(store, &column("gap_present"), &nodes_at, &gap_present)?;

    let mut status = Vec::new();
    for (_, c) in contacts {
        for s in &c.status {
            status.push(status_index(names, *s)?);
        }
    }
    w.ragged_u32(store, &column("status"), &nodes_at, &status)?;
    Ok(())
}

/// Writes a member some contacts have as the column `name`, NaN where a contact has none; no column when none has it.
fn optional<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    table: &str,
    name: &str,
    values: impl Iterator<Item = Option<f64>> + Clone,
) -> Result<()> {
    if values.clone().all(|v| v.is_none()) {
        return Ok(());
    }
    w.column_f64(store, table, name, 1, &values.map(|v| v.unwrap_or(f64::NAN)).collect::<Vec<_>>())
}

/// Reads a column [`optional`] wrote back: `None` for each of the `count` contacts that has none.
fn read_optional<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, table: &str, name: &str, count: usize) -> Result<Vec<Option<f64>>> {
    let values = r.column_f64(table, name, 1)?;
    check_count(&format!("the column `{name}` of `{table}`"), values.len(), count, true)?;
    Ok(if values.is_empty() { vec![None; count] } else { values.into_iter().map(|v| (!v.is_nan()).then_some(v)).collect() })
}

/// Reads the contacts of `tables/<table>` back, each with its frame (`None` for an unframed table).
pub(crate) fn read<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, table: &str, names: &[String]) -> Result<Vec<(Option<u32>, ContactResult)>> {
    let column = |name: &str| format!("tables/{table}/{name}");
    let labels = r.strings(&column("name"))?;
    let count = labels.len();
    let frame = r.column_u32(table, "frame")?;
    check_count(&format!("the frames of `{table}`"), frame.len(), count, true)?;
    let force = records::<3>(&r.column_f64(table, "force", 3)?)?;
    check_count(&format!("the forces of `{table}`"), force.len(), count, false)?;
    let normal = r.column_f64(table, "normal_force", 1)?;
    check_count(&format!("the normal forces of `{table}`"), normal.len(), count, false)?;
    let penetration = r.column_f64(table, "penetration", 1)?;
    check_count(&format!("the penetrations of `{table}`"), penetration.len(), count, false)?;
    let closed_area = read_optional(r, table, "closed_area", count)?;
    let interference = read_optional(r, table, "interference", count)?;
    let augmentations = r.column_u32(table, "augmentations")?;
    check_count(&format!("the augmentations of `{table}`"), augmentations.len(), count, false)?;
    let nodes = ragged_u32(r, &column("nodes"), count)?;
    let pressure = scalars(ragged::<_, 1>(r, &column("pressure"), count)?);
    let multiplier = scalars(ragged::<_, 1>(r, &column("multiplier"), count)?);
    let shear = ragged::<_, 3>(r, &column("shear"), count)?;
    let slip = ragged::<_, 3>(r, &column("slip"), count)?;
    let gap = scalars(ragged::<_, 1>(r, &column("gap"), count)?);
    let gap_present = ragged_u32(r, &column("gap_present"), count)?;
    let status = ragged_u32(r, &column("status"), count)?;

    let framed = !frame.is_empty();
    let frames: Vec<Option<u32>> = if framed { frame.into_iter().map(Some).collect() } else { vec![None; count] };
    let mut frames = frames.into_iter();
    let mut labels = labels.into_iter();
    let mut force = force.into_iter();
    let mut normal = normal.into_iter();
    let mut penetration = penetration.into_iter();
    let mut closed_area = closed_area.into_iter();
    let mut interference = interference.into_iter();
    let mut augmentations = augmentations.into_iter();
    let mut nodes = nodes.into_iter();
    let mut pressure = pressure.into_iter();
    let mut multiplier = multiplier.into_iter();
    let mut shear = shear.into_iter();
    let mut slip = slip.into_iter();
    let mut gap = gap.into_iter();
    let mut gap_present = gap_present.into_iter();
    let mut status = status.into_iter();

    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        let name = next_of(&mut labels, table)?;
        let frame = next_of(&mut frames, table)?;
        let augmentations = next_of(&mut augmentations, table)?;
        let gap_values = next_of(&mut gap, table)?;
        let gap_flags = next_of(&mut gap_present, table)?;
        let gap = gap_values
            .into_iter()
            .zip(gap_flags)
            .map(|(value, flag)| match flag {
                0 => Ok(None),
                1 => Ok(Some(value)),
                other => Err(Error::Invalid(format!("the gap flag {other} of `{name}` is not 0 or 1"))),
            })
            .collect::<Result<Vec<Option<f64>>>>()?;
        let status = next_of(&mut status, table)?.into_iter().map(|index| status_of(names, index)).collect::<Result<Vec<Status>>>()?;
        let contact = ContactResult {
            name,
            nodes: next_of(&mut nodes, table)?,
            pressure: next_of(&mut pressure, table)?,
            multiplier: next_of(&mut multiplier, table)?,
            shear: next_of(&mut shear, table)?,
            slip: next_of(&mut slip, table)?,
            gap,
            status,
            force: next_of(&mut force, table)?,
            normal_force: next_of(&mut normal, table)?,
            closed_area: next_of(&mut closed_area, table)?,
            interference: next_of(&mut interference, table)?,
            penetration: next_of(&mut penetration, table)?,
            augmentations: usize::try_from(augmentations).map_err(|_| Error::Invalid(format!("the augmentations of `{table}` are out of range")))?,
        };
        check_contact(&contact)?;
        out.push((frame, contact));
    }
    Ok(out)
}

/// The shape of one contact's per-node members: nodes ascend; pressure, gap and status hold one row per node, and the
/// multipliers, shear and slip hold one per node or none.
fn check_contact(c: &ContactResult) -> Result<()> {
    if !ascending(&c.nodes) {
        return Err(Error::Invalid(format!("contact `{}`'s nodes do not ascend", c.name)));
    }
    let m = c.nodes.len();
    check_count(&format!("contact `{}`'s pressure", c.name), c.pressure.len(), m, false)?;
    check_count(&format!("contact `{}`'s gap", c.name), c.gap.len(), m, false)?;
    check_count(&format!("contact `{}`'s status", c.name), c.status.len(), m, false)?;
    check_count(&format!("contact `{}`'s multipliers", c.name), c.multiplier.len(), m, true)?;
    check_count(&format!("contact `{}`'s shear", c.name), c.shear.len(), m, true)?;
    check_count(&format!("contact `{}`'s slip", c.name), c.slip.len(), m, true)
}

/// A status as its index in the head's list of names.
fn status_index(names: &[String], status: Status) -> Result<u32> {
    let name = serde_name(status)?;
    let index =
        names.iter().position(|n| *n == name).ok_or_else(|| Error::Invalid(format!("the contact status `{name}` is not in the head's list")))?;
    u32::try_from(index).map_err(|_| Error::Limit("the contact status list is too long".into()))
}

/// The status at an index of the head's list; an index past the list is `Invalid`.
fn status_of(names: &[String], index: u32) -> Result<Status> {
    let name = usize::try_from(index)
        .ok()
        .and_then(|i| names.get(i))
        .ok_or_else(|| Error::Invalid(format!("the contact status index {index} is not in the head's list")))?;
    from_serde_name::<Status>("a contact status", name)
}
