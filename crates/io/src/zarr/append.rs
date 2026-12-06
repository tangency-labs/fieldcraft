//! Arrays that grow along axis 0 as their rows arrive. A chunk-row is the set of chunks sharing one index
//! along axis 0; appended rows are buffered until their chunk-row is full or flushed. A chunk a durable row
//! touched is replaced atomically (`set`); a chunk no durable row touched is written new (`set_new`); a
//! chunk that is all fill is erased. A reader given the durable row count sees exactly those rows.

use super::array::{Array, chunk_box, copy_box, filled, for_each_index, intersect};
use super::meta::ArrayMeta;
use super::{checked_product, invalid, limit};
use crate::store::{Key, WriteStore};
use crate::{Error, Result};

/// An array growing along axis 0, written as rows arrive. `meta.shape[0]` is the planned row count; the rows
/// committed so far are the caller's to record (P4 records them in the step group).
pub struct AppendArray {
    prefix: Key,
    meta: ArrayMeta,
    /// Rows a `flush` has made durable: a reader may read this many.
    durable: u64,
    /// Rows appended, flushed or not.
    rows: u64,
    /// The rows of the open chunk-row (`rows % chunk_shape[0]` of them), element bytes in C order.
    tail: Vec<u8>,
}

impl AppendArray {
    /// Erases `prefix` (as `write_array` does: no chunk of an earlier array may survive), writes
    /// `<prefix>/zarr.json` and starts at row 0. Refused before any write when the metadata is unusable.
    pub fn create<S: WriteStore + ?Sized>(store: &mut S, prefix: &Key, meta: ArrayMeta) -> Result<AppendArray> {
        let document = meta.to_bytes()?;
        meta.chunk_bytes()?;
        row_bytes(&meta)?;
        store.erase_prefix(prefix)?;
        store.set(&prefix.join("zarr.json")?, &document)?;
        Ok(AppendArray { prefix: prefix.clone(), meta, durable: 0, rows: 0, tail: Vec::new() })
    }

    /// Reopens after `rows` committed rows (resume): reads back the chunk-row holding row `rows` if it is partial,
    /// keeping only its first `rows % chunk_shape[0]` rows; rows beyond `rows` are dropped. Reading those rows
    /// back takes at most `max_bytes` (the caller's memory cap; more is `Error::Limit`).
    pub fn reopen<S: WriteStore + ?Sized>(store: &mut S, prefix: &Key, rows: u64, max_bytes: u64) -> Result<AppendArray> {
        let array = Array::open(&*store, prefix)?;
        let meta = array.meta().clone();
        if rows > planned_rows(&meta)? {
            return Err(invalid(format!("{rows} rows reopened in an array of {} planned", planned_rows(&meta)?)));
        }
        let in_row = rows % chunk_rows(&meta)?;
        let tail = if in_row > 0 { array.read_rows(rows - in_row..rows, max_bytes)? } else { Vec::new() };
        Ok(AppendArray { prefix: prefix.clone(), meta, durable: rows, rows, tail })
    }

    /// Appends whole rows (`bytes.len()` a multiple of the row bytes). A chunk-row that fills is written
    /// at once. Past `shape[0]` is `Error::Limit`. When the store refuses a chunk-row, the rows of that
    /// chunk-row and after are not appended; the rows before it stay appended.
    pub fn append<S: WriteStore + ?Sized>(&mut self, store: &mut S, bytes: &[u8]) -> Result<()> {
        let row = row_bytes(&self.meta)?;
        let mut rest = bytes;
        let total = rows_in(bytes.len(), row)?;
        let planned = planned_rows(&self.meta)?;
        if self.rows.checked_add(total).is_none_or(|after| after > planned) {
            return Err(Error::Limit(format!("appending {total} rows past the {planned} planned")));
        }
        let c0 = chunk_rows(&self.meta)?;
        while !rest.is_empty() {
            let in_row = self.rows % c0;
            let take = (c0 - in_row).min(rows_in(rest.len(), row)?);
            let (piece, after) = rest.split_at(byte_len(take, row)?);
            let old_len = self.tail.len();
            // The open chunk-row grows only from the caller's rows, never from sizes read from a store.
            self.tail.try_reserve(piece.len()).map_err(|_| limit("no memory for an array's open chunk-row"))?;
            self.tail.extend_from_slice(piece);
            if in_row + take == c0 {
                let start = self.rows - in_row;
                let touched = self.durable > start;
                let index_row = self.rows / c0;
                if let Err(e) = write_chunk_row(store, &self.prefix, &self.meta, index_row, &self.tail, c0, touched) {
                    self.tail.truncate(old_len);
                    return Err(e);
                }
                self.tail.clear();
            }
            self.rows += take;
            rest = after;
        }
        Ok(())
    }

    /// Makes every appended row durable: the partial chunk-row is written (padded with the fill value).
    /// Returns the rows now durable.
    pub fn flush<S: WriteStore + ?Sized>(&mut self, store: &mut S) -> Result<u64> {
        let c0 = chunk_rows(&self.meta)?;
        let in_row = self.rows % c0;
        if in_row > 0 {
            let start = self.rows - in_row;
            let touched = self.durable > start;
            write_chunk_row(store, &self.prefix, &self.meta, self.rows / c0, &self.tail, in_row, touched)?;
        }
        self.durable = self.rows;
        Ok(self.durable)
    }

    /// Flushes, sets `shape[0]` to the durable rows and rewrites `zarr.json`. Chunks past the new grid, left by
    /// a crash, are never read.
    pub fn finish<S: WriteStore + ?Sized>(mut self, store: &mut S) -> Result<ArrayMeta> {
        let durable = self.flush(store)?;
        match self.meta.shape.first_mut() {
            Some(n) => *n = durable,
            None => return Err(invalid("an array has a dimension")),
        }
        store.set(&self.prefix.join("zarr.json")?, &self.meta.to_bytes()?)?;
        Ok(self.meta)
    }

    /// Rows appended so far, flushed or not.
    pub fn rows(&self) -> u64 {
        self.rows
    }
}

fn planned_rows(meta: &ArrayMeta) -> Result<u64> {
    meta.shape.first().copied().ok_or_else(|| invalid("an array has a dimension"))
}

fn chunk_rows(meta: &ArrayMeta) -> Result<u64> {
    meta.chunk_shape.first().copied().ok_or_else(|| invalid("an array has a dimension"))
}

/// Bytes of one row: the product of `shape[1..]` and the element size. A zero row is refused: its rows
/// carry no bytes to count.
fn row_bytes(meta: &ArrayMeta) -> Result<usize> {
    let bytes = checked_product(meta.data_type.size() as u64, meta.shape.iter().skip(1)).ok_or_else(|| limit("a row's size overflows"))?;
    if bytes == 0 {
        return Err(invalid("the rows of an appended array hold bytes"));
    }
    usize::try_from(bytes).map_err(|_| limit("a row does not fit in memory"))
}

/// Whole rows in `len` bytes of rows `row` bytes long; a length that is not whole is `Error::Invalid`.
fn rows_in(len: usize, row: usize) -> Result<u64> {
    let rows = len.checked_div(row).ok_or_else(|| invalid("an appended row holds bytes"))?;
    if rows * row != len {
        return Err(invalid(format!("{len} bytes are not whole rows of {row} bytes")));
    }
    Ok(rows as u64)
}

/// Bytes of `rows` rows of `row` bytes each.
fn byte_len(rows: u64, row: usize) -> Result<usize> {
    usize::try_from(rows).ok().and_then(|n| n.checked_mul(row)).ok_or_else(|| limit("an append's size overflows"))
}

/// Writes the chunks of chunk-row `index_row` from `tail`, whose first `rows_here` rows are the chunk-row's
/// rows so far. A chunk a durable row touched (`touched` for the row's chunks) is replaced with `set`; any
/// other chunk is written new. A chunk that is all fill is erased, so no stale bytes stay under a fill row.
fn write_chunk_row<S: WriteStore + ?Sized>(
    store: &mut S,
    prefix: &Key,
    meta: &ArrayMeta,
    index_row: u64,
    tail: &[u8],
    rows_here: u64,
    touched: bool,
) -> Result<()> {
    let size = meta.data_type.size();
    let chunk_shape = &meta.chunk_shape;
    let chunk_len = meta.chunk_bytes()?;
    let fill_chunk = filled(&meta.fill_element(), chunk_len)?;
    let mut chunk = fill_chunk.clone();

    // The chunk-row's first chunk index is `index_row` on axis 0 and zero on the others.
    let mut first = vec![0u64; meta.shape.len()];
    if let Some(n) = first.first_mut() {
        *n = index_row;
    }
    let (tail_origin, _) = chunk_box(&first, chunk_shape)?;
    let tail_extent: Vec<u64> = std::iter::once(rows_here).chain(meta.shape.iter().skip(1).copied()).collect();
    let tail_hi: Vec<u64> = tail_origin
        .iter()
        .zip(&tail_extent)
        .map(|(&o, &e)| o.checked_add(e).ok_or_else(|| limit("a chunk-row's position overflows")))
        .collect::<Result<_>>()?;

    // Every chunk of the chunk-row: axis 0 fixed at `index_row`, the other axes over the whole grid.
    let grid = meta.grid();
    let hi: Vec<u64> = std::iter::once(index_row.checked_add(1).ok_or_else(|| limit("a chunk-row's index overflows"))?)
        .chain(grid.iter().skip(1).copied())
        .collect();
    for_each_index(&first, &hi, |index| {
        let (origin, end) = chunk_box(index, chunk_shape)?;
        let (from, to) = intersect(&origin, &end, &tail_origin, &tail_hi);
        chunk.clone_from(&fill_chunk);
        if from.iter().zip(&to).all(|(a, b)| a < b) {
            copy_box(tail, &tail_origin, &tail_extent, &mut chunk, &origin, chunk_shape, &from, &to, size)?;
        }
        let key = prefix.join(&meta.chunk_key(index)?)?;
        if chunk == fill_chunk {
            store.erase(&key)
        } else if touched {
            store.set(&key, &meta.pipeline.encode(meta.data_type, &chunk)?)
        } else {
            store.set_new(&key, &meta.pipeline.encode(meta.data_type, &chunk)?)
        }
    })
}
