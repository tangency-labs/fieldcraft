//! Arrays of the results store: whole, chunk, row-range and region reads, and whole-array writes with
//! fill-value sparsity. Chunks are read and written through the codec pipeline of the array's metadata
//! ([`Pipeline`](super::codec::Pipeline)); a chunk key that is absent reads as the fill value.
//!
//! Every size is computed from the metadata with checked products and capped before anything is
//! allocated or fetched; an output over the caller's `max_bytes` is refused before any chunk is read.

use std::ops::Range;

use super::codec::MAX_ENCODED_SLACK;
use super::meta::{ArrayMeta, MAX_META_BYTES};
use super::{checked_product, invalid, limit};
use crate::store::{Key, ReadStore, WriteStore};
use crate::{Error, Result};

/// An array in a store: the metadata of `<prefix>/zarr.json`, read through `store`.
pub struct Array<'s, S: ?Sized> {
    store: &'s S,
    prefix: Key,
    meta: ArrayMeta,
}

impl<'s, S: ReadStore + ?Sized> Array<'s, S> {
    /// Reads `<prefix>/zarr.json` (at most [`MAX_META_BYTES`]); no array there is `Error::Invalid`.
    pub fn open(store: &'s S, prefix: &Key) -> Result<Array<'s, S>> {
        let key = prefix.join("zarr.json")?;
        let bytes = store.get(&key, MAX_META_BYTES)?.ok_or_else(|| invalid(format!("no array at `{}`", prefix.as_str())))?;
        Ok(Array { store, prefix: prefix.clone(), meta: ArrayMeta::from_bytes(&bytes)? })
    }

    /// The array at `prefix` with metadata already read from its `zarr.json`, so it is not read again.
    pub(crate) fn from_meta(store: &'s S, prefix: Key, meta: ArrayMeta) -> Array<'s, S> {
        Array { store, prefix, meta }
    }

    pub fn meta(&self) -> &ArrayMeta {
        &self.meta
    }

    /// One chunk's decoded element bytes at its full chunk size (edge chunks padded with the fill
    /// value). An absent key is all fill.
    pub fn read_chunk(&self, index: &[u64]) -> Result<Vec<u8>> {
        let size = self.meta.chunk_bytes()?;
        let key = self.chunk_key(index)?;
        let max = size as u64 + MAX_ENCODED_SLACK as u64;
        match self.store.get(&key, max)? {
            None => filled(&self.meta.fill_element(), size),
            Some(encoded) => self.meta.pipeline.decode(self.meta.data_type, &encoded, size),
        }
    }

    /// Rows `rows` of axis 0, every other axis whole, as element bytes in C order. More than `max_bytes`
    /// is `Error::Limit`.
    pub fn read_rows(&self, rows: Range<u64>, max_bytes: u64) -> Result<Vec<u8>> {
        let ranges: Vec<Range<u64>> = std::iter::once(rows).chain(self.meta.shape.iter().skip(1).map(|&n| 0..n)).collect();
        self.read_region(&ranges, max_bytes)
    }

    /// What reading rows `rows` costs, from the metadata alone, before any chunk is read.
    pub fn read_rows_cost(&self, rows: Range<u64>) -> Result<ReadCost> {
        let ranges: Vec<Range<u64>> = std::iter::once(rows).chain(self.meta.shape.iter().skip(1).map(|&n| 0..n)).collect();
        self.region_cost(&ranges)
    }

    /// The hyper-rectangle `ranges` (one per axis), as element bytes in C order. Only the chunks it meets
    /// are read. Ranges outside the shape are `Error::Invalid`; an output over `max_bytes` is `Error::Limit`.
    pub fn read_region(&self, ranges: &[Range<u64>], max_bytes: u64) -> Result<Vec<u8>> {
        self.check_ranges(ranges)?;
        let size = self.meta.data_type.size();
        let out_bytes =
            ranges.iter().try_fold(size as u64, |acc, r| acc.checked_mul(r.end - r.start)).ok_or_else(|| limit("the region's size overflows"))?;
        if out_bytes > max_bytes {
            return Err(Error::Limit(format!("a region of {out_bytes} bytes is over the {max_bytes} allowed")));
        }
        let out_bytes = usize::try_from(out_bytes).map_err(|_| limit("the region does not fit in memory"))?;
        let mut out = filled(&self.meta.fill_element(), out_bytes)?;

        let chunk = &self.meta.chunk_shape;
        let region_lo: Vec<u64> = ranges.iter().map(|r| r.start).collect();
        let region_hi: Vec<u64> = ranges.iter().map(|r| r.end).collect();
        let out_extent: Vec<u64> = ranges.iter().map(|r| r.end - r.start).collect();
        let chunk_lo: Vec<u64> = ranges.iter().zip(chunk).map(|(r, &c)| r.start / c).collect();
        let chunk_hi: Vec<u64> = ranges.iter().zip(chunk).map(|(r, &c)| r.end.div_ceil(c)).collect();
        for_each_index(&chunk_lo, &chunk_hi, |index| {
            let data = self.read_chunk(index)?;
            let (origin, end) = chunk_box(index, chunk)?;
            let (lo, hi) = intersect(&origin, &end, &region_lo, &region_hi);
            copy_box(&data, &origin, chunk, &mut out, &region_lo, &out_extent, &lo, &hi, size)
        })?;
        Ok(out)
    }

    fn chunk_key(&self, index: &[u64]) -> Result<Key> {
        self.prefix.join(&self.meta.chunk_key(index)?)
    }

    /// Ranges outside the shape are `Error::Invalid`.
    fn check_ranges(&self, ranges: &[Range<u64>]) -> Result<()> {
        let shape = &self.meta.shape;
        if ranges.len() != shape.len() {
            return Err(invalid(format!("{} ranges for an array of {} dimensions", ranges.len(), shape.len())));
        }
        for (range, &n) in ranges.iter().zip(shape) {
            if range.start > range.end || range.end > n {
                return Err(invalid(format!("range {range:?} is outside an axis of {n}")));
            }
        }
        Ok(())
    }

    /// The cost of reading `ranges`: its output bytes, and the decoded bytes of every chunk it meets at full chunk
    /// size (a missing chunk decodes to fill at that size, so it counts too). Checked products; no chunk is read.
    fn region_cost(&self, ranges: &[Range<u64>]) -> Result<ReadCost> {
        self.check_ranges(ranges)?;
        let overflow = || limit("a read's size overflows");
        let size = self.meta.data_type.size() as u64;
        let output = ranges.iter().try_fold(size, |acc, r| acc.checked_mul(r.end - r.start)).ok_or_else(overflow)?;
        if output == 0 {
            return Ok(ReadCost { output: 0, decoded: 0 });
        }
        let chunks = ranges
            .iter()
            .zip(&self.meta.chunk_shape)
            .try_fold(1u64, |acc, (r, &c)| acc.checked_mul(r.end.div_ceil(c) - r.start / c))
            .ok_or_else(overflow)?;
        let decoded = chunks.checked_mul(self.meta.chunk_bytes()? as u64).ok_or_else(overflow)?;
        Ok(ReadCost { output, decoded })
    }
}

/// What a read costs: the bytes it returns and the bytes it decodes, both known from the metadata.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReadCost {
    pub output: u64,
    pub decoded: u64,
}

/// Replaces whatever is at `prefix` with the array: erases the prefix, writes `<prefix>/zarr.json`, then
/// every chunk that is not all fill with `set_new` (an all-fill chunk is left absent). Not atomic: an
/// array being read is rewritten through a new prefix. `data` is the whole array's element bytes in C
/// order and must be exactly the array's size, else `Error::Invalid`.
pub fn write_array<S: WriteStore + ?Sized>(store: &mut S, prefix: &Key, meta: &ArrayMeta, data: &[u8]) -> Result<()> {
    let size = meta.data_type.size();
    let total = checked_product(size as u64, &meta.shape).ok_or_else(|| limit("the array's size overflows"))?;
    if data.len() as u64 != total {
        return Err(invalid(format!("{} bytes of data for an array of {total}", data.len())));
    }
    // Chunks of an earlier array at this prefix may lie outside the new grid: none may survive.
    store.erase_prefix(prefix)?;
    store.set(&prefix.join("zarr.json")?, &meta.to_bytes()?)?;

    let chunk_bytes = meta.chunk_bytes()?;
    let fill_chunk = filled(&meta.fill_element(), chunk_bytes)?;
    let mut chunk = fill_chunk.clone();
    let origin_of_array = vec![0u64; meta.shape.len()];
    for_each_index(&origin_of_array, &meta.grid(), |index| {
        let (origin, end) = chunk_box(index, &meta.chunk_shape)?;
        let (lo, hi) = intersect(&origin_of_array, &meta.shape, &origin, &end);
        chunk.clone_from(&fill_chunk);
        copy_box(data, &origin_of_array, &meta.shape, &mut chunk, &origin, &meta.chunk_shape, &lo, &hi, size)?;
        if chunk != fill_chunk {
            let key = prefix.join(&meta.chunk_key(index)?)?;
            store.set_new(&key, &meta.pipeline.encode(meta.data_type, &chunk)?)?;
        }
        Ok(())
    })
}

/// `len` bytes of `fill`, repeated: the element bytes of a fill value, one element long at least.
pub(crate) fn filled(fill: &[u8], len: usize) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    out.try_reserve_exact(len).map_err(|_| limit("no memory for an array's buffer"))?;
    out.extend_from_slice(fill.get(..len.min(fill.len())).unwrap_or_default());
    // Doubling copies: a few large copies in place of one push per byte.
    while out.len() < len {
        let more = out.len().min(len - out.len());
        out.extend_from_within(..more);
    }
    Ok(out)
}

/// Calls `f` with every index `lo..hi` per axis, in C order (last axis fastest). An empty box calls nothing.
pub(crate) fn for_each_index(lo: &[u64], hi: &[u64], mut f: impl FnMut(&[u64]) -> Result<()>) -> Result<()> {
    if lo.iter().zip(hi).any(|(l, h)| l >= h) {
        return Ok(());
    }
    let mut index = lo.to_vec();
    loop {
        f(&index)?;
        let mut axis = index.len();
        loop {
            if axis == 0 {
                return Ok(());
            }
            axis -= 1;
            index[axis] += 1;
            if index[axis] < hi[axis] {
                break;
            }
            index[axis] = lo[axis];
        }
    }
}

/// The array-coordinate box of chunk `index`: its origin and its end (not clipped to the shape).
pub(crate) fn chunk_box(index: &[u64], chunk: &[u64]) -> Result<(Vec<u64>, Vec<u64>)> {
    let overflow = || limit("a chunk's position overflows");
    let origin: Vec<u64> = index.iter().zip(chunk).map(|(&i, &c)| i.checked_mul(c).ok_or_else(overflow)).collect::<Result<_>>()?;
    let end: Vec<u64> = origin.iter().zip(chunk).map(|(&o, &c)| o.checked_add(c).ok_or_else(overflow)).collect::<Result<_>>()?;
    Ok((origin, end))
}

/// The intersection of two boxes, per axis (empty when some axis has `lo >= hi`).
pub(crate) fn intersect(a_lo: &[u64], a_hi: &[u64], b_lo: &[u64], b_hi: &[u64]) -> (Vec<u64>, Vec<u64>) {
    let lo = a_lo.iter().zip(b_lo).map(|(&a, &b)| a.max(b)).collect();
    let hi = a_hi.iter().zip(b_hi).map(|(&a, &b)| a.min(b)).collect();
    (lo, hi)
}

/// The C-order element position of `index` in the block at `origin` of extent `extent`.
fn element_offset(index: &[u64], origin: &[u64], extent: &[u64]) -> Result<u64> {
    let mut offset = 0u64;
    for ((&i, &o), &e) in index.iter().zip(origin).zip(extent) {
        let relative = i.checked_sub(o).ok_or_else(|| invalid("a box lies outside its block"))?;
        offset = offset.checked_mul(e).and_then(|v| v.checked_add(relative)).ok_or_else(|| limit("an element offset overflows"))?;
    }
    Ok(offset)
}

/// Copies the box `lo..hi` from `from` (a block at `from_origin` of extent `from_extent`) into `to` (a
/// block at `to_origin` of extent `to_extent`), element by element of `size` bytes. Each run along the
/// last axis is one copy.
pub(crate) fn copy_box(
    from: &[u8],
    from_origin: &[u64],
    from_extent: &[u64],
    to: &mut [u8],
    to_origin: &[u64],
    to_extent: &[u64],
    lo: &[u64],
    hi: &[u64],
    size: usize,
) -> Result<()> {
    let (Some(&lo_last), Some(&hi_last)) = (lo.last(), hi.last()) else {
        return Err(invalid("a box has at least one axis"));
    };
    let run_elements = hi_last.checked_sub(lo_last).ok_or_else(|| invalid("a box is inverted"))?;
    let run = usize::try_from(run_elements).ok().and_then(|n| n.checked_mul(size)).ok_or_else(|| limit("a copy run overflows"))?;
    let mut row_hi = hi.to_vec();
    if let Some(last) = row_hi.last_mut() {
        *last = lo_last + 1;
    }
    for_each_index(lo, &row_hi, |index| {
        let from_at = element_offset(index, from_origin, from_extent)?;
        let to_at = element_offset(index, to_origin, to_extent)?;
        let from_at = usize::try_from(from_at).ok().and_then(|n| n.checked_mul(size)).ok_or_else(|| limit("a copy offset overflows"))?;
        let to_at = usize::try_from(to_at).ok().and_then(|n| n.checked_mul(size)).ok_or_else(|| limit("a copy offset overflows"))?;
        let source = from.get(from_at..from_at + run).ok_or_else(|| invalid("a block is shorter than its extent"))?;
        let target = to.get_mut(to_at..to_at + run).ok_or_else(|| invalid("a block is shorter than its extent"))?;
        target.copy_from_slice(source);
        Ok(())
    })
}

/// Element bytes of `width` each must be whole.
fn whole_elements(bytes: &[u8], width: usize) -> Result<()> {
    if !bytes.len().is_multiple_of(width) {
        return Err(invalid(format!("{} bytes are not whole {width}-byte elements", bytes.len())));
    }
    Ok(())
}

/// Bool elements are one byte, 0 or 1; any other byte is `Error::Invalid`.
pub fn to_bool(bytes: &[u8]) -> Result<Vec<bool>> {
    bytes
        .iter()
        .map(|&b| match b {
            0 => Ok(false),
            1 => Ok(true),
            _ => Err(invalid(format!("bool byte {b} is neither 0 nor 1"))),
        })
        .collect()
}

pub fn from_bool(values: &[bool]) -> Vec<u8> {
    values.iter().map(|&v| u8::from(v)).collect()
}

macro_rules! typed_view {
    ($to:ident, $from:ident, $t:ty, $width:literal) => {
        /// Little-endian elements of the type; a length that is not whole elements is `Error::Invalid`.
        pub fn $to(bytes: &[u8]) -> Result<Vec<$t>> {
            whole_elements(bytes, $width)?;
            bytes
                .chunks_exact($width)
                .map(|c| <[u8; $width]>::try_from(c).map(<$t>::from_le_bytes).map_err(|_| invalid("an element is not whole")))
                .collect()
        }

        pub fn $from(values: &[$t]) -> Vec<u8> {
            values.iter().flat_map(|v| v.to_le_bytes()).collect()
        }
    };
}

typed_view!(to_f32, from_f32, f32, 4);
typed_view!(to_f64, from_f64, f64, 8);
typed_view!(to_u32, from_u32, u32, 4);
typed_view!(to_u64, from_u64, u64, 8);
typed_view!(to_i32, from_i32, i32, 4);
