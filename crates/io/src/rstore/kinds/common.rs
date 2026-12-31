//! Helpers every kind's mapping shares: records and their flat values, ragged offsets and rows, serde names of
//! enums, row counts, heads.

use std::ops::Range;

use fieldcraft_model::ElementKind;
use serde::Serialize;
use serde::de::DeserializeOwned;
use serde_json::Value;

use crate::rstore::{StepReader, StepWriter};
use crate::store::{ReadStore, WriteStore};
use crate::{Error, Result};

pub(super) fn flat<const K: usize>(items: &[[f64; K]]) -> Vec<f64> {
    items.iter().flatten().copied().collect()
}

/// Offsets of consecutive records of the given sizes: they start at 0 and end at the item count.
pub(super) fn ragged_offsets(counts: impl IntoIterator<Item = usize>) -> Result<Vec<u64>> {
    let mut out = vec![0u64];
    let mut total = 0u64;
    for count in counts {
        let size = u64::try_from(count).map_err(|_| Error::Limit("a ragged record is too large".into()))?;
        total = total.checked_add(size).ok_or_else(|| Error::Limit("a ragged array's items overflow".into()))?;
        out.push(total);
    }
    Ok(out)
}

/// The element kind names of a table column, as their serde names.
pub(super) fn kind_names(kinds: impl Iterator<Item = ElementKind>) -> Result<Vec<String>> {
    kinds.map(serde_name).collect()
}

pub(super) fn parse_kinds(what: &str, names: &[String], count: usize) -> Result<Vec<ElementKind>> {
    check_count(&format!("{what} kinds"), names.len(), count, false)?;
    names.iter().map(|name| from_serde_name::<ElementKind>(&format!("{what} kind"), name)).collect()
}

/// The serde name of a value, as the text a column holds.
pub(super) fn serde_name<T: Serialize>(value: T) -> Result<String> {
    serde_json::to_value(value).ok().and_then(|v| v.as_str().map(str::to_string)).ok_or_else(|| Error::Invalid("a value has no serde name".into()))
}

/// The value a serde name denotes; an unknown name is `Invalid`.
pub(super) fn from_serde_name<T: DeserializeOwned>(what: &str, name: &str) -> Result<T> {
    serde_json::from_value::<T>(Value::String(name.to_string())).map_err(|_| Error::Invalid(format!("{what} `{name}` is not a known name")))
}

/// Flat values as records of `K` components each.
pub(super) fn records<const K: usize>(values: &[f64]) -> Result<Vec<[f64; K]>> {
    let (chunks, rest) = values.as_chunks::<K>();
    if !rest.is_empty() {
        return Err(Error::Invalid(format!("{} values are not whole records of {K}", values.len())));
    }
    Ok(chunks.to_vec())
}

/// The records of a ragged array, one list per row of the table (`count` rows).
pub(super) fn ragged<S: ReadStore + ?Sized, const K: usize>(r: &StepReader<'_, S>, name: &str, count: usize) -> Result<Vec<Vec<[f64; K]>>> {
    let (offsets, values) = r.ragged_f64(name, K)?;
    split_ragged::<K>(name, count, &offsets, &values)
}

/// The rows of an already decoded ragged array of `K`-component records (`count` rows).
fn split_ragged<const K: usize>(name: &str, count: usize, offsets: &[u64], values: &[f64]) -> Result<Vec<Vec<[f64; K]>>> {
    check_count(name, offsets.len().saturating_sub(1), count, false)?;
    let items = records::<K>(values)?;
    offsets
        .windows(2)
        .map(|w| {
            let range = span(w, items.len(), name)?;
            items.get(range).map(<[[f64; K]]>::to_vec).ok_or_else(|| Error::Invalid(format!("the items of `{name}` are out of range")))
        })
        .collect()
}

/// The scalars of a ragged array a newer writer added, one list per row of the table (`count` rows): empty lists
/// where the array was not written.
pub(super) fn added_scalars<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, name: &str, count: usize) -> Result<Vec<Vec<f64>>> {
    // Decoded once: each decode spends the reader's budget.
    let (offsets, values) = r.ragged_f64(name, 1)?;
    if offsets.is_empty() { Ok(vec![Vec::new(); count]) } else { Ok(scalars(split_ragged::<1>(name, count, &offsets, &values)?)) }
}

/// The records of a ragged `u32` array, one list per row of the table (`count` rows).
pub(super) fn ragged_u32<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, name: &str, count: usize) -> Result<Vec<Vec<u32>>> {
    let (offsets, values) = r.ragged_u32(name)?;
    check_count(name, offsets.len().saturating_sub(1), count, false)?;
    offsets
        .windows(2)
        .map(|w| {
            let range = span(w, values.len(), name)?;
            values.get(range).map(<[u32]>::to_vec).ok_or_else(|| Error::Invalid(format!("the items of `{name}` are out of range")))
        })
        .collect()
}

/// The scalar of each one-component record, one list per row.
pub(super) fn scalars(lists: Vec<Vec<[f64; 1]>>) -> Vec<Vec<f64>> {
    lists.into_iter().map(|list| list.into_iter().map(|[v]| v).collect()).collect()
}

/// The next row of a column whose length was checked against the table's rows; running out is `Invalid`.
pub(super) fn next_of<I: Iterator>(rows: &mut I, what: &str) -> Result<I::Item> {
    rows.next().ok_or_else(|| Error::Invalid(format!("`{what}` has fewer rows than its table")))
}

/// The item range of one row of offsets (a window of two), checked against the item count.
fn span(w: &[u64], items: usize, name: &str) -> Result<Range<usize>> {
    let bad = || Error::Invalid(format!("the offsets of `{name}` are not within its {items} items"));
    let [start, end] = w else {
        return Err(bad());
    };
    let start = usize::try_from(*start).map_err(|_| bad())?;
    let end = usize::try_from(*end).map_err(|_| bad())?;
    if start > end || end > items {
        return Err(bad());
    }
    Ok(start..end)
}

/// The values of frame `frame` in a whole-set read of `len` values per frame; a short set is `Invalid`.
pub(super) fn frame_of<T>(all: &[T], frame: usize, len: usize) -> Result<&[T]> {
    let start = frame.checked_mul(len).ok_or_else(|| Error::Limit("a frame set is too large".into()))?;
    all.get(start..start + len).ok_or_else(|| Error::Invalid(format!("frame {frame} is past the values of its set")))
}

/// Strictly ascending values.
pub(super) fn ascending<T: PartialOrd>(values: &[T]) -> bool {
    values.windows(2).all(|w| matches!(w, [a, b] if a < b))
}

pub(super) fn check_count(what: &str, got: usize, n: usize, allow_empty: bool) -> Result<()> {
    if got == n || (allow_empty && got == 0) { Ok(()) } else { Err(Error::Invalid(format!("{what} has {got} values for {n}"))) }
}

/// The committed frames of a set, as a count.
pub(super) fn frame_count<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, set: &str) -> Result<usize> {
    usize::try_from(r.frames(set)).map_err(|_| Error::Limit(format!("the frames of `{set}` overflow")))
}

/// Writes an element table: the labels, the kind names and each element's points as ragged 6-value records.
pub(super) fn write_element_table<S: WriteStore + ?Sized, E, P>(
    store: &mut S,
    w: &mut StepWriter,
    elements: &[E],
    label: impl Fn(&E) -> u32,
    kind: impl Fn(&E) -> ElementKind,
    points: impl Fn(&E) -> &[P],
    value: impl Fn(&P) -> [f64; 6],
) -> Result<()> {
    let labels: Vec<u32> = elements.iter().map(&label).collect();
    w.column_u32(store, "elements", "label", &labels)?;
    let kinds = kind_names(elements.iter().map(&kind))?;
    w.strings(store, "tables/elements/kind", &kinds)?;
    let values: Vec<f64> = elements.iter().flat_map(|e| points(e).iter().flat_map(&value)).collect();
    let at = ragged_offsets(elements.iter().map(|e| points(e).len()))?;
    w.ragged_f64(store, "tables/elements/points", 6, &at, &values)
}

/// Reads an element table written by [`write_element_table`]: `element` builds an element from its label, kind and points,
/// and `point` builds a point from its 6 values.
pub(super) fn read_element_table<S: ReadStore + ?Sized, E, P>(
    r: &StepReader<'_, S>,
    element: impl Fn(u32, ElementKind, Vec<P>) -> E,
    point: impl Fn([f64; 6]) -> P,
) -> Result<Vec<E>> {
    let labels = r.column_u32("elements", "label")?;
    let count = labels.len();
    let kinds: Vec<ElementKind> = parse_kinds("an element", &r.strings("tables/elements/kind")?, count)?;
    let (offsets, values) = r.ragged_f64("tables/elements/points", 6)?;
    check_count("the element point offsets", offsets.len().saturating_sub(1), count, false)?;
    let items = records::<6>(&values)?;
    let points = offsets
        .windows(2)
        .map(|w| {
            let [start, end] = w else {
                return Err(Error::Invalid("the element point offsets are not pairs".into()));
            };
            let range = usize::try_from(*start).ok().zip(usize::try_from(*end).ok());
            let slice = range.and_then(|(s, e)| items.get(s..e));
            slice
                .map(|s| s.iter().copied().map(&point).collect::<Vec<P>>())
                .ok_or_else(|| Error::Invalid(format!("the element point offsets are not within its {} items", items.len())))
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(labels.into_iter().zip(kinds).zip(points).map(|((label, kind), points)| element(label, kind, points)).collect())
}

/// The step's head as the kind's head struct.
pub(super) fn read_head<T: DeserializeOwned, S: ReadStore + ?Sized>(r: &StepReader<'_, S>, what: &str) -> Result<T> {
    serde_json::from_value(r.head().clone()).map_err(|e| Error::Invalid(format!("{what}: {e}")))
}

/// A kind's head struct as the head value.
pub(super) fn head_value<T: Serialize>(head: &T, what: &str) -> Result<Value> {
    serde_json::to_value(head).map_err(|e| Error::Invalid(format!("{what}: {e}")))
}

/// The one-row table that holds a step's scalars JSON cannot hold (NaN, ±infinity), bit for bit: the head keeps
/// only names, counts, flags and floats its kind's check holds finite.
pub(super) const SUMMARY: &str = "summary";

/// Writes `values` as the summary column `name`: one row of `values.len()` components.
pub(super) fn write_summary<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, name: &str, values: &[f64]) -> Result<()> {
    w.column_f64(store, SUMMARY, name, values.len(), values)
}

/// Writes an optional summary value: its components (NaN when absent) and the flag `<name>_present`.
pub(super) fn write_summary_optional<S: WriteStore + ?Sized, const K: usize>(
    store: &mut S,
    w: &mut StepWriter,
    name: &str,
    value: Option<[f64; K]>,
) -> Result<()> {
    write_summary(store, w, name, &value.unwrap_or([f64::NAN; K]))?;
    w.column_bool(store, SUMMARY, &format!("{name}_present"), &[value.is_some()])
}

/// The summary column `name`, one row of `K` components.
pub(super) fn summary<S: ReadStore + ?Sized, const K: usize>(r: &StepReader<'_, S>, name: &str) -> Result<[f64; K]> {
    let values = r.column_f64(SUMMARY, name, K)?;
    <[f64; K]>::try_from(values.as_slice()).map_err(|_| Error::Invalid(format!("the summary `{name}` is not one row of {K}")))
}

/// An optional summary value written by [`write_summary_optional`].
pub(super) fn summary_optional<S: ReadStore + ?Sized, const K: usize>(r: &StepReader<'_, S>, name: &str) -> Result<Option<[f64; K]>> {
    // The value is read either way: it is stored (NaN) for an absent value too.
    let value = summary(r, name)?;
    match r.column_bool(SUMMARY, &format!("{name}_present"))?.as_slice() {
        [true] => Ok(Some(value)),
        [false] => Ok(None),
        _ => Err(Error::Invalid(format!("the summary flag `{name}_present` is not one row"))),
    }
}

/// A named list of floats (load heats, follower magnitudes, section masses) as the table `table`: a text column
/// `name` and a float column `column`; nothing is written for an empty list.
pub(super) fn write_named<S: WriteStore + ?Sized>(
    store: &mut S,
    w: &mut StepWriter,
    table: &str,
    column: &str,
    items: &[(String, f64)],
) -> Result<()> {
    if items.is_empty() {
        return Ok(());
    }
    let names: Vec<String> = items.iter().map(|(name, _)| name.clone()).collect();
    w.strings(store, &format!("tables/{table}/name"), &names)?;
    let values: Vec<f64> = items.iter().map(|(_, v)| *v).collect();
    w.column_f64(store, table, column, 1, &values)
}

/// The list [`write_named`] wrote; empty when the table is absent.
pub(super) fn read_named<S: ReadStore + ?Sized>(r: &StepReader<'_, S>, table: &str, column: &str) -> Result<Vec<(String, f64)>> {
    let names = r.strings(&format!("tables/{table}/name"))?;
    let values = r.column_f64(table, column, 1)?;
    check_count(&format!("the `{table}` values"), values.len(), names.len(), false)?;
    Ok(names.into_iter().zip(values).collect())
}
