//! Sparse symmetric matrices in compressed rows, both triangles stored.
//!
//! Assembly works on the node graph: a node's row holds every node it shares an element with,
//! and each node pair is a dense block of their degrees of freedom ([`DofLayout`]: a node's are
//! contiguous), so the pattern is built once from the element connectivity and the stiffness and
//! mass share it. Sums run in a fixed order (elements by
//! label, then the element's own node order), so assembled values are the same bit for bit on
//! every run and platform.
//!
//! Assembly is real: elements are real, and [`NodeGraph::zero_matrix`] builds the real pattern.
//! A complex-symmetric matrix (a harmonic response's K − ω²M + iωC) is built from the real
//! matrices on that shared pattern with [`Csr::map_values`] and [`Csr::add_scaled`], so the
//! element code never needs a complex type.

use fieldcraft_fem::{DofLayout, DofSet};

use crate::scalar::Scalar;
use crate::{Error, Result};

/// Rows per parallel block of a product.
const ROWS: usize = 4096;

/// Layout slots owned together by one parallel scatter task and one pattern-build band.
///
/// Each band's rows form a contiguous slice of [`Csr::val`] (~70–300 KB for a 3D mesh, fitting
/// inside a core's L2 cache) while keeping enough independent bands per assembly round for work
/// stealing. The band width is a constant of the algorithm, never derived from the thread count.
const SCATTER_SLOTS: usize = 64;

/// A square sparse matrix in compressed rows with sorted column indices; `f64` unless the
/// matrix is complex symmetric.
#[derive(Debug, Clone, PartialEq)]
pub struct Csr<T = f64> {
    pub n: usize,
    pub ptr: Vec<usize>,
    pub idx: Vec<usize>,
    pub val: Vec<T>,
}

impl<T: Scalar> Csr<T> {
    /// The row's column indices and values.
    pub fn row(&self, r: usize) -> (&[usize], &[T]) {
        let (a, b) = (self.ptr.get(r).copied().unwrap_or(0), self.ptr.get(r + 1).copied().unwrap_or(0));
        (self.idx.get(a..b).unwrap_or_default(), self.val.get(a..b).unwrap_or_default())
    }

    fn row_dot(&self, r: usize, x: &[T]) -> T {
        let (cols, vals) = self.row(r);
        cols.iter().zip(vals).map(|(c, v)| *v * x.get(*c).copied().unwrap_or(T::ZERO)).sum()
    }

    fn apply_rows(&self, x: &[T], y: &mut [T], combine: impl Fn(&mut T, T) + Sync + Send) {
        let n = self.n.min(y.len());
        fieldcraft_parallel::chunks_mut(y.get_mut(..n).unwrap_or_default(), ROWS, |b, block| {
            for (i, yr) in block.iter_mut().enumerate() {
                combine(yr, self.row_dot(b * ROWS + i, x));
            }
        });
    }

    /// y = A x.
    /// Rows are computed in parallel blocks; each row's sum runs in column order.
    pub fn mul(&self, x: &[T], y: &mut [T]) {
        self.apply_rows(x, y, |yr, sum| *yr = sum);
    }

    /// y += A x.
    /// Rows are computed in parallel blocks; each row's sum runs in column order.
    pub fn mul_add(&self, x: &[T], y: &mut [T]) {
        self.apply_rows(x, y, |yr, sum| *yr += sum);
    }

    pub fn diagonal(&self) -> Vec<T> {
        (0..self.n)
            .map(|r| {
                let (cols, vals) = self.row(r);
                cols.binary_search(&r).ok().and_then(|i| vals.get(i)).copied().unwrap_or(T::ZERO)
            })
            .collect()
    }

    /// Make the matrix exactly symmetric by copying the lower triangle (what the factorization
    /// reads) onto the upper one; the pattern must be structurally symmetric.
    pub fn mirror_lower(&mut self) {
        let n = self.n;
        let ptr = &self.ptr;
        let idx = &self.idx;
        let val = &mut self.val;
        // As `r` advances in ascending order, every row `c > r` only needs to scan its lower
        // triangle monotonically; a per-row cursor replaces the O(nnz log deg) binary search
        // with an O(nnz) sweep while keeping identical behavior on asymmetric patterns too.
        let mut cursor: Vec<usize> = (0..n).map(|r| ptr.get(r).copied().unwrap_or(0)).collect();
        for r in 0..n {
            let start = cursor.get(r).copied().unwrap_or(0);
            let end = ptr.get(r + 1).copied().unwrap_or(0).min(idx.len());
            let Some(row_cols) = idx.get(start..end) else { continue };
            for (offset, &c) in row_cols.iter().enumerate() {
                if c <= r {
                    continue;
                }
                let (Some(cur_slot), Some(&ce_raw)) = (cursor.get_mut(c), ptr.get(c + 1)) else {
                    continue;
                };
                let ce = ce_raw.min(idx.len());
                let mut cur = *cur_slot;
                while cur < ce {
                    let Some(&col) = idx.get(cur) else { break };
                    match col.cmp(&r) {
                        std::cmp::Ordering::Less => cur += 1,
                        std::cmp::Ordering::Equal => {
                            if let Some(&v) = val.get(cur)
                                && let Some(x) = val.get_mut(start + offset)
                            {
                                *x = v;
                            }
                            cur += 1;
                            break;
                        }
                        std::cmp::Ordering::Greater => break,
                    }
                }
                *cur_slot = cur;
            }
        }
    }

    /// `self + a·other` on the same pattern.
    pub fn add_scaled(&self, a: T, other: &Csr<T>) -> Result<Csr<T>> {
        if self.ptr != other.ptr || self.idx != other.idx {
            return Err(Error::Internal("matrices with different patterns".into()));
        }
        let val = self.val.iter().zip(&other.val).map(|(x, y)| *x + a * *y).collect();
        Ok(Csr { n: self.n, ptr: self.ptr.clone(), idx: self.idx.clone(), val })
    }

    /// The same pattern with every value mapped, e.g. a real stiffness as the real part of a
    /// complex matrix.
    pub fn map_values<U: Scalar>(&self, f: impl Fn(T) -> U) -> Csr<U> {
        Csr { n: self.n, ptr: self.ptr.clone(), idx: self.idx.clone(), val: self.val.iter().map(|v| f(*v)).collect() }
    }
}

/// The node-block pattern of a mesh: for each node, the sorted nodes it shares an element with
/// (itself included).
#[derive(Debug, Clone)]
pub struct NodeGraph {
    pub adjacency: Vec<Vec<usize>>,
}

impl NodeGraph {
    pub fn new(nodes: usize, elements: impl Iterator<Item = impl AsRef<[usize]>>) -> NodeGraph {
        let mut adjacency: Vec<Vec<usize>> = vec![Vec::new(); nodes];
        for e in elements {
            let e = e.as_ref();
            for &a in e {
                if let Some(row) = adjacency.get_mut(a) {
                    row.extend_from_slice(e);
                }
            }
        }
        // Each row on its own: in parallel, with the same result.
        fieldcraft_parallel::for_each_mut(&mut adjacency, |_, row| {
            row.sort_unstable();
            row.dedup();
        });
        NodeGraph { adjacency }
    }

    /// [`NodeGraph::new`] for elements at hand as slices, given up as soon as the graph holds
    /// more than `most` node pairs, with the number it had reached. The rows are built one at
    /// a time, each from the elements of its node, where `new` first stores every pair as often
    /// as the elements name it (an element of m nodes names m² pairs, and a pair belongs to
    /// every element its two nodes share): so the graph of a system over a caller's limit is
    /// never held in memory, and the graph of one within it never with its duplicates.
    pub fn bounded(nodes: usize, elements: &[&[usize]], most: usize) -> std::result::Result<NodeGraph, usize> {
        let mut of_node: Vec<Vec<usize>> = vec![Vec::new(); nodes];
        for (e, element) in elements.iter().enumerate() {
            for &a in *element {
                if let Some(list) = of_node.get_mut(a) {
                    list.push(e);
                }
            }
        }
        let mut adjacency = Vec::with_capacity(nodes);
        let (mut row, mut pairs) = (Vec::new(), 0usize);
        for list in &of_node {
            row.clear();
            for element in list.iter().filter_map(|e| elements.get(*e)) {
                row.extend_from_slice(element);
            }
            row.sort_unstable();
            row.dedup();
            pairs += row.len();
            if pairs > most {
                return Err(pairs);
            }
            adjacency.push(row.clone());
        }
        Ok(NodeGraph { adjacency })
    }

    /// The graph with more blocks, each coupling all its slots (contact: the slots a contact
    /// element couples change with the deformation).
    pub fn with_blocks<'a>(&self, blocks: impl Iterator<Item = &'a [usize]>) -> NodeGraph {
        let mut adjacency = self.adjacency.clone();
        let mut touched = Vec::new();
        for b in blocks {
            for &a in b {
                if let Some(row) = adjacency.get_mut(a) {
                    row.extend_from_slice(b);
                    touched.push(a);
                }
            }
        }
        touched.sort_unstable();
        touched.dedup();
        for a in touched {
            if let Some(row) = adjacency.get_mut(a) {
                row.sort_unstable();
                row.dedup();
            }
        }
        NodeGraph { adjacency }
    }

    /// Nonzeros of the dof-level matrix: a dense block per node pair.
    pub fn entries(&self, layout: &DofLayout) -> usize {
        self.adjacency.iter().enumerate().map(|(a, row)| layout.range(a).len() * row.iter().map(|b| layout.range(*b).len()).sum::<usize>()).sum()
    }

    /// A zero matrix over the degrees of freedom of the graph's layout slots (the mesh nodes
    /// `0..nodes`, and reference points when the graph has rows for them) on this pattern.
    pub fn zero_matrix(&self, layout: &DofLayout) -> Csr {
        let active_slots = self.adjacency.len().min(layout.slots());
        let n = active_slots.checked_sub(1).map_or(0, |last| layout.range(last).end);
        let mut ptr = Vec::with_capacity(n + 1);
        ptr.push(0);
        let mut total = 0usize;
        for (a, row) in self.adjacency.iter().take(active_slots).enumerate() {
            let row_len: usize = row.iter().map(|b| layout.range(*b).len()).sum();
            for _ in layout.range(a) {
                total += row_len;
                ptr.push(total);
            }
        }
        let mut idx = vec![0usize; total];
        if active_slots > 0 && total > 0 {
            let bands = active_slots.div_ceil(SCATTER_SLOTS);
            let mut rest = idx.as_mut_slice();
            let mut slices: Vec<(usize, usize, &mut [usize])> = Vec::with_capacity(bands);
            for b in 0..bands {
                let s0 = b * SCATTER_SLOTS;
                let s1 = (s0 + SCATTER_SLOTS).min(active_slots);
                let r0 = layout.range(s0).start.min(n);
                let r1 = layout.range(s1 - 1).end.min(n);
                let len = ptr.get(r1).copied().unwrap_or(0).saturating_sub(ptr.get(r0).copied().unwrap_or(0));
                if let Some((mine, after)) = std::mem::take(&mut rest).split_at_mut_checked(len) {
                    slices.push((s0, s1, mine));
                    rest = after;
                }
            }
            fieldcraft_parallel::for_each_mut(&mut slices, |_, (s0, s1, slice)| {
                let mut pos = 0usize;
                for a in *s0..*s1 {
                    let Some(row) = self.adjacency.get(a) else { continue };
                    let count = layout.range(a).len();
                    if count == 0 {
                        continue;
                    }
                    let first_start = pos;
                    for &b in row {
                        for col in layout.range(b) {
                            if let Some(dst) = slice.get_mut(pos) {
                                *dst = col;
                            }
                            pos += 1;
                        }
                    }
                    let row_len = pos - first_start;
                    for _ in 1..count {
                        if first_start + row_len <= pos && pos + row_len <= slice.len() {
                            slice.copy_within(first_start..first_start + row_len, pos);
                        }
                        pos += row_len;
                    }
                }
            });
        }
        let val = vec![0.0; total];
        Csr { n, ptr, idx, val }
    }
}

/// Most kinds a node carries ([`fieldcraft_fem::DofKind::ALL`]).
const MAX_KINDS: usize = fieldcraft_fem::DofKind::ALL.len();

/// Where node b's block lies in node a's rows of a matrix built by [`NodeGraph::zero_matrix`],
/// for the degrees of freedom `kinds` of both: the value index of (row r, column c) is
/// `rows[r] + cols[c]`. The rows of a node share one pattern, so this is one search per node
/// pair.
struct Block {
    rows: [usize; MAX_KINDS],
    cols: [usize; MAX_KINDS],
}

impl Block {
    fn new<T>(k: &Csr<T>, layout: &DofLayout, a: usize, b: usize, kinds: DofSet) -> Result<Block> {
        let first = layout.range(a).start;
        let (start, end) = (k.ptr.get(first).copied().unwrap_or(0), k.ptr.get(first + 1).copied().unwrap_or(0));
        let pattern = k.idx.get(start..end).ok_or_else(|| Error::Internal("pattern".into()))?;
        let at = pattern.binary_search(&layout.range(b).start).map_err(|_| Error::Internal("entry outside the pattern".into()))?;
        let missing = |kind| Error::Internal(format!("an element degree of freedom ({kind:?}) its node does not have"));
        let mut block = Block { rows: [0; MAX_KINDS], cols: [0; MAX_KINDS] };
        for ((row, col), kind) in block.rows.iter_mut().zip(&mut block.cols).zip(kinds.iter()) {
            let r = layout.dof(a, kind).ok_or_else(|| missing(kind))?;
            *row = k.ptr.get(r).copied().unwrap_or(0) + at;
            *col = layout.kinds(b).position(kind).ok_or_else(|| missing(kind))?;
        }
        Ok(block)
    }
}

fn add_at<T: Scalar>(k: &mut Csr<T>, at: usize, v: T) {
    if let Some(x) = k.val.get_mut(at) {
        *x += v;
    }
}

/// Add an element matrix into a matrix built by [`NodeGraph::zero_matrix`]: row-major over the
/// element's degrees of freedom, node by node and `kinds` in order within a node; `nodes` are
/// the element's layout slots.
pub fn add_block<T: Scalar>(k: &mut Csr<T>, layout: &DofLayout, nodes: &[usize], kinds: DofSet, data: &[T]) -> Result<()> {
    let per = kinds.len();
    let width = per * nodes.len();
    if data.len() != width * width {
        return Err(Error::Internal("element matrix size".into()));
    }
    for (i, &a) in nodes.iter().enumerate() {
        for (j, &b) in nodes.iter().enumerate() {
            let block = Block::new(k, layout, a, b, kinds)?;
            for r in 0..per {
                for c in 0..per {
                    add_at(k, block.rows[r] + block.cols[c], data.get((per * i + r) * width + per * j + c).copied().unwrap_or(T::ZERO));
                }
            }
        }
    }
    Ok(())
}

/// Add an n × n element matrix to the block of each of `kinds` (a solid's consistent mass on its
/// translations).
pub fn add_scalar<T: Scalar>(k: &mut Csr<T>, layout: &DofLayout, nodes: &[usize], kinds: DofSet, data: &[T]) -> Result<()> {
    let n = nodes.len();
    if data.len() != n * n {
        return Err(Error::Internal("element matrix size".into()));
    }
    for (i, &a) in nodes.iter().enumerate() {
        for (j, &b) in nodes.iter().enumerate() {
            let block = Block::new(k, layout, a, b, kinds)?;
            let v = data.get(i * n + j).copied().unwrap_or(T::ZERO);
            for c in 0..kinds.len() {
                add_at(k, block.rows[c] + block.cols[c], v);
            }
        }
    }
    Ok(())
}

/// Add a per-node diagonal to each of `kinds` (a solid's lumped mass on its translations).
pub fn add_diagonal<T: Scalar>(k: &mut Csr<T>, layout: &DofLayout, nodes: &[usize], kinds: DofSet, diagonal: &[T]) -> Result<()> {
    for (&a, v) in nodes.iter().zip(diagonal) {
        let block = Block::new(k, layout, a, a, kinds)?;
        for c in 0..kinds.len() {
            add_at(k, block.rows[c] + block.cols[c], *v);
        }
    }
    Ok(())
}

/// Add an element matrix over the global unknowns `dofs` (row-major, `dofs.len()` wide), every
/// pair of which must be in the pattern: an element whose slots carry different kinds (a
/// generalized plane strain element and its reference point).
pub fn add_dofs<T: Scalar>(k: &mut Csr<T>, dofs: &[usize], data: &[T]) -> Result<()> {
    let width = dofs.len();
    if data.len() != width * width {
        return Err(Error::Internal("element matrix size".into()));
    }
    for (r, &i) in dofs.iter().enumerate() {
        for (c, &j) in dofs.iter().enumerate() {
            add_entry(k, i, j, data.get(r * width + c).copied().unwrap_or(T::ZERO))?;
        }
    }
    Ok(())
}

/// Add `v` to entry (`i`, `j`), which must be in the pattern.
pub fn add_entry<T: Scalar>(k: &mut Csr<T>, i: usize, j: usize, v: T) -> Result<()> {
    let (start, end) = (k.ptr.get(i).copied().unwrap_or(0), k.ptr.get(i + 1).copied().unwrap_or(0));
    let at = k.idx.get(start..end).and_then(|cols| cols.binary_search(&j).ok()).ok_or_else(|| Error::Internal("entry outside the pattern".into()))?;
    add_at(k, start + at, v);
    Ok(())
}

/// One element's contribution to a [`Csr`] matrix, matching [`add_block`], [`add_scalar`],
/// [`add_diagonal`] and [`add_dofs`].
#[derive(Debug, Clone, Copy)]
pub enum ElementMatrix<'a, T = f64> {
    /// Dense `(per·m) × (per·m)` block over `nodes` and `kinds` (as [`add_block`]).
    Block { nodes: &'a [usize], kinds: DofSet, data: &'a [T] },
    /// Scalar `m × m` matrix applied to each kind in `kinds` (as [`add_scalar`]).
    Scalar { nodes: &'a [usize], kinds: DofSet, data: &'a [T] },
    /// Per-node diagonal applied to each kind in `kinds` (as [`add_diagonal`]).
    Diagonal { nodes: &'a [usize], kinds: DofSet, data: &'a [T] },
    /// Dense `w × w` matrix over explicit global degrees of freedom (as [`add_dofs`]).
    Dofs { dofs: &'a [usize], data: &'a [T] },
}

/// Reusable bucket workspace for deterministic parallel scatter into [`Csr`] matrices.
///
/// Layout slots are partitioned into fixed bands of [`SCATTER_SLOTS`] consecutive slots, never
/// derived from the thread count. Each band owns a disjoint contiguous slice of [`Csr::val`] and
/// accumulates every element row touching that band in strict element order (and local-node order
/// within an element). Every nonzero entry therefore receives the exact same floating-point
/// additions in the exact same order as serial assembly, producing bit-identical values regardless
/// of thread count.
pub struct Scatter {
    /// Per slot band: `(element_index, local_row_index)` pairs in strict ascending order.
    buckets: Vec<Vec<(u32, u32)>>,
    /// Band indices populated in the current batch.
    touched: Vec<usize>,
}

impl Scatter {
    /// Allocate a scatter workspace for a layout with `slots` layout slots.
    pub fn new(slots: usize) -> Scatter {
        let bands = slots.div_ceil(SCATTER_SLOTS);
        Scatter { buckets: vec![Vec::new(); bands], touched: Vec::new() }
    }

    fn ensure_bands(&mut self, slots: usize) {
        let bands = slots.div_ceil(SCATTER_SLOTS);
        if self.buckets.len() < bands {
            self.buckets.resize_with(bands, Vec::new);
        }
    }

    fn clear(&mut self) {
        for &b in &self.touched {
            if let Some(bucket) = self.buckets.get_mut(b) {
                bucket.clear();
            }
        }
        self.touched.clear();
    }

    fn push(&mut self, active_slots: usize, slot: usize, elem: u32, local: u32) -> Result<()> {
        if slot >= active_slots {
            return Err(Error::Internal("entry outside the pattern".into()));
        }
        let band = slot / SCATTER_SLOTS;
        let Some(bucket) = self.buckets.get_mut(band) else {
            return Err(Error::Internal("scatter band out of range".into()));
        };
        if bucket.is_empty() {
            self.touched.push(band);
        }
        bucket.push((elem, local));
        Ok(())
    }

    fn bucket<T: Scalar>(&mut self, layout: &DofLayout, entries: &[ElementMatrix<'_, T>]) -> Result<()> {
        let active_slots = layout.slots();
        for (e, entry) in entries.iter().enumerate() {
            let elem = u32::try_from(e).map_err(|_| Error::Internal("too many elements in scatter batch".into()))?;
            match *entry {
                ElementMatrix::Block { nodes, kinds, data } => {
                    let per = kinds.len();
                    let width = per.saturating_mul(nodes.len());
                    if data.len() != width.saturating_mul(width) {
                        return Err(Error::Internal("element matrix size".into()));
                    }
                    for (i, &a) in nodes.iter().enumerate() {
                        let local = u32::try_from(i).map_err(|_| Error::Internal("too many nodes in element".into()))?;
                        self.push(active_slots, a, elem, local)?;
                    }
                }
                ElementMatrix::Scalar { nodes, data, .. } => {
                    let n = nodes.len();
                    if data.len() != n.saturating_mul(n) {
                        return Err(Error::Internal("element matrix size".into()));
                    }
                    for (i, &a) in nodes.iter().enumerate() {
                        let local = u32::try_from(i).map_err(|_| Error::Internal("too many nodes in element".into()))?;
                        self.push(active_slots, a, elem, local)?;
                    }
                }
                ElementMatrix::Diagonal { nodes, data, .. } => {
                    for (i, &a) in nodes.iter().take(data.len()).enumerate() {
                        let local = u32::try_from(i).map_err(|_| Error::Internal("too many nodes in element".into()))?;
                        self.push(active_slots, a, elem, local)?;
                    }
                }
                ElementMatrix::Dofs { dofs, data } => {
                    let width = dofs.len();
                    if data.len() != width.saturating_mul(width) {
                        return Err(Error::Internal("element matrix size".into()));
                    }
                    for (r, &dof) in dofs.iter().enumerate() {
                        let (slot, _) = layout.locate(dof).ok_or_else(|| Error::Internal("entry outside the pattern".into()))?;
                        let local = u32::try_from(r).map_err(|_| Error::Internal("too many degrees of freedom in element".into()))?;
                        self.push(active_slots, slot, elem, local)?;
                    }
                }
            }
        }
        Ok(())
    }

    /// Scatter `entries` into `k` in parallel by fixed layout-slot ownership.
    ///
    /// Every nonzero entry receives the exact same additions in the exact same order as serial
    /// [`add_block`] / [`add_scalar`] / [`add_diagonal`] / [`add_dofs`] over `entries`.
    pub fn add<T: Scalar>(&mut self, k: &mut Csr<T>, layout: &DofLayout, entries: &[ElementMatrix<'_, T>]) -> Result<()> {
        if entries.is_empty() {
            return Ok(());
        }
        let active_slots = layout.slots();
        self.ensure_bands(active_slots);
        if let Err(err) = self.bucket(layout, entries) {
            self.clear();
            return Err(err);
        }
        if self.touched.is_empty() {
            return Ok(());
        }
        self.touched.sort_unstable();
        let (ptr, idx, n, mut tasks) = match split_band_slices(k, layout, active_slots, &self.touched) {
            Ok(split) => split,
            Err(err) => {
                self.clear();
                return Err(err);
            }
        };
        let buckets = &self.buckets;
        fieldcraft_parallel::for_each_mut(&mut tasks, |_, (band, val_offset, val_slice, err)| {
            let bucket = buckets.get(*band).map(Vec::as_slice).unwrap_or_default();
            if let Err(e) = scatter_bucket(ptr, idx, n, *val_offset, val_slice, layout, entries, bucket) {
                *err = Some(e);
            }
        });
        let first_err = tasks.into_iter().find_map(|(_, _, _, err)| err);
        self.clear();
        match first_err {
            Some(err) => Err(err),
            None => Ok(()),
        }
    }
}

fn split_band_slices<'a, T>(
    k: &'a mut Csr<T>,
    layout: &DofLayout,
    active_slots: usize,
    touched: &[usize],
) -> Result<(&'a [usize], &'a [usize], usize, Vec<(usize, usize, &'a mut [T], Option<Error>)>)> {
    let Csr { n, ptr, idx, val } = k;
    let n = *n;
    let ptr = ptr.as_slice();
    let idx = idx.as_slice();
    let mut cursor = 0usize;
    let mut rest = val.as_mut_slice();
    let mut tasks = Vec::with_capacity(touched.len());
    for &band in touched {
        let s0 = band * SCATTER_SLOTS;
        let s1 = (s0 + SCATTER_SLOTS).min(active_slots);
        let last = s1.checked_sub(1).ok_or_else(|| Error::Internal("empty scatter band".into()))?;
        let r0 = layout.range(s0).start.min(n);
        let r1 = layout.range(last).end.min(n);
        let (Some(&val_start), Some(&val_end)) = (ptr.get(r0), ptr.get(r1)) else {
            return Err(Error::Internal("row pointer out of bounds".into()));
        };
        let skip = val_start.checked_sub(cursor).ok_or_else(|| Error::Internal("non-monotone row pointers".into()))?;
        let len = val_end.checked_sub(val_start).ok_or_else(|| Error::Internal("non-monotone row pointers".into()))?;
        let (_, tail) = rest.split_at_mut_checked(skip).ok_or_else(|| Error::Internal("row pointer out of bounds".into()))?;
        let (mine, after) = tail.split_at_mut_checked(len).ok_or_else(|| Error::Internal("row pointer out of bounds".into()))?;
        tasks.push((band, val_start, mine, None));
        rest = after;
        cursor = val_end;
    }
    Ok((ptr, idx, n, tasks))
}

fn slot_rows<'a>(
    ptr: &[usize],
    idx: &'a [usize],
    n: usize,
    val_offset: usize,
    layout: &DofLayout,
    a: usize,
    kinds: DofSet,
) -> Result<(&'a [usize], [usize; MAX_KINDS])> {
    let first = layout.range(a).start;
    if first >= n && !kinds.is_empty() {
        return Err(Error::Internal("entry outside the pattern".into()));
    }
    let (start, end) = (ptr.get(first).copied().unwrap_or(0), ptr.get(first + 1).copied().unwrap_or(0));
    let pattern = idx.get(start..end).ok_or_else(|| Error::Internal("pattern".into()))?;
    let missing = |kind| Error::Internal(format!("an element degree of freedom ({kind:?}) its node does not have"));
    let mut row_starts = [0usize; MAX_KINDS];
    if layout.kinds(a) == kinds {
        let per = kinds.len();
        for (r, row_out) in row_starts.iter_mut().take(per).enumerate() {
            let row = first + r;
            if row >= n {
                return Err(Error::Internal("entry outside the pattern".into()));
            }
            let p = *ptr.get(row).ok_or_else(|| Error::Internal("entry outside the pattern".into()))?;
            *row_out = p.checked_sub(val_offset).ok_or_else(|| Error::Internal("row outside band".into()))?;
        }
    } else {
        for (row_out, kind) in row_starts.iter_mut().zip(kinds.iter()) {
            let r = layout.dof(a, kind).ok_or_else(|| missing(kind))?;
            if r >= n {
                return Err(Error::Internal("entry outside the pattern".into()));
            }
            let p = *ptr.get(r).ok_or_else(|| Error::Internal("entry outside the pattern".into()))?;
            *row_out = p.checked_sub(val_offset).ok_or_else(|| Error::Internal("row outside band".into()))?;
        }
    }
    Ok((pattern, row_starts))
}

fn slot_cols(pattern: &[usize], layout: &DofLayout, b: usize, kinds: DofSet) -> Result<(usize, bool, [usize; MAX_KINDS])> {
    let at = pattern.binary_search(&layout.range(b).start).map_err(|_| Error::Internal("entry outside the pattern".into()))?;
    let b_kinds = layout.kinds(b);
    if b_kinds == kinds {
        return Ok((at, true, [0; MAX_KINDS]));
    }
    let missing = |kind| Error::Internal(format!("an element degree of freedom ({kind:?}) its node does not have"));
    let mut col_offsets = [0usize; MAX_KINDS];
    for (col, kind) in col_offsets.iter_mut().zip(kinds.iter()) {
        *col = b_kinds.position(kind).ok_or_else(|| missing(kind))?;
    }
    Ok((at, false, col_offsets))
}

fn scatter_bucket<T: Scalar>(
    ptr: &[usize],
    idx: &[usize],
    n: usize,
    val_offset: usize,
    val_slice: &mut [T],
    layout: &DofLayout,
    entries: &[ElementMatrix<'_, T>],
    bucket: &[(u32, u32)],
) -> Result<()> {
    for &(elem_idx, local_idx) in bucket {
        let Some(entry) = entries.get(elem_idx as usize) else {
            return Err(Error::Internal("scatter element index".into()));
        };
        let i = local_idx as usize;
        match *entry {
            ElementMatrix::Block { nodes, kinds, data } => {
                let Some(&a) = nodes.get(i) else {
                    return Err(Error::Internal("scatter node index".into()));
                };
                let per = kinds.len();
                let width = per * nodes.len();
                let (pattern, row_starts) = slot_rows(ptr, idx, n, val_offset, layout, a, kinds)?;
                for (j, &b) in nodes.iter().enumerate() {
                    let (at, contiguous, col_offsets) = slot_cols(pattern, layout, b, kinds)?;
                    let col_base = per * j;
                    for r in 0..per {
                        let data_row = (per * i + r) * width + col_base;
                        let dst_row = row_starts[r] + at;
                        if contiguous {
                            if let (Some(dst), Some(src)) = (val_slice.get_mut(dst_row..dst_row + per), data.get(data_row..data_row + per)) {
                                for (x, v) in dst.iter_mut().zip(src) {
                                    *x += *v;
                                }
                            }
                        } else {
                            for c in 0..per {
                                let v = data.get(data_row + c).copied().unwrap_or(T::ZERO);
                                if let Some(x) = val_slice.get_mut(dst_row + col_offsets[c]) {
                                    *x += v;
                                }
                            }
                        }
                    }
                }
            }
            ElementMatrix::Scalar { nodes, kinds, data } => {
                let Some(&a) = nodes.get(i) else {
                    return Err(Error::Internal("scatter node index".into()));
                };
                let count = nodes.len();
                let per = kinds.len();
                let (pattern, row_starts) = slot_rows(ptr, idx, n, val_offset, layout, a, kinds)?;
                for (j, &b) in nodes.iter().enumerate() {
                    let (at, contiguous, col_offsets) = slot_cols(pattern, layout, b, kinds)?;
                    let v = data.get(i * count + j).copied().unwrap_or(T::ZERO);
                    for c in 0..per {
                        let col = if contiguous { c } else { col_offsets[c] };
                        if let Some(x) = val_slice.get_mut(row_starts[c] + at + col) {
                            *x += v;
                        }
                    }
                }
            }
            ElementMatrix::Diagonal { nodes, kinds, data } => {
                let Some(&a) = nodes.get(i) else {
                    return Err(Error::Internal("scatter node index".into()));
                };
                let per = kinds.len();
                let (pattern, row_starts) = slot_rows(ptr, idx, n, val_offset, layout, a, kinds)?;
                let (at, contiguous, col_offsets) = slot_cols(pattern, layout, a, kinds)?;
                let v = data.get(i).copied().unwrap_or(T::ZERO);
                for c in 0..per {
                    let col = if contiguous { c } else { col_offsets[c] };
                    if let Some(x) = val_slice.get_mut(row_starts[c] + at + col) {
                        *x += v;
                    }
                }
            }
            ElementMatrix::Dofs { dofs, data } => {
                let Some(&row) = dofs.get(i) else {
                    return Err(Error::Internal("scatter dof index".into()));
                };
                if row >= n {
                    return Err(Error::Internal("entry outside the pattern".into()));
                }
                let width = dofs.len();
                let (start, end) = (ptr.get(row).copied().unwrap_or(0), ptr.get(row + 1).copied().unwrap_or(0));
                let cols = idx.get(start..end).ok_or_else(|| Error::Internal("pattern".into()))?;
                let local_start = start.checked_sub(val_offset).ok_or_else(|| Error::Internal("row outside band".into()))?;
                let data_row = i * width;
                for (c, &col) in dofs.iter().enumerate() {
                    let at = cols.binary_search(&col).map_err(|_| Error::Internal("entry outside the pattern".into()))?;
                    let v = data.get(data_row + c).copied().unwrap_or(T::ZERO);
                    if let Some(x) = val_slice.get_mut(local_start + at) {
                        *x += v;
                    }
                }
            }
        }
    }
    Ok(())
}

/// Add `src` into `dst`, whose pattern must be equal to or a superset of `src`'s.
pub(crate) fn add_csr(dst: &mut Csr, src: &Csr) -> Result<()> {
    if dst.n != src.n {
        return Err(Error::Internal(format!("sparse matrix size mismatch: {} vs {}", dst.n, src.n)));
    }
    if dst.ptr == src.ptr && dst.idx == src.idx {
        dst.val.iter_mut().zip(&src.val).for_each(|(x, v)| *x += v);
        return Ok(());
    }
    for r in 0..src.n {
        let (src_cols, src_vals) = src.row(r);
        let da = dst.ptr.get(r).copied().ok_or_else(|| Error::Internal("pattern".into()))?;
        let db = dst.ptr.get(r + 1).copied().ok_or_else(|| Error::Internal("pattern".into()))?;
        let dst_cols = dst.idx.get(da..db).ok_or_else(|| Error::Internal("pattern".into()))?;
        let dst_vals = dst.val.get_mut(da..db).ok_or_else(|| Error::Internal("pattern".into()))?;
        if dst_cols == src_cols {
            dst_vals.iter_mut().zip(src_vals).for_each(|(x, v)| *x += v);
            continue;
        }
        let mut j = 0;
        for (&sc, &sv) in src_cols.iter().zip(src_vals) {
            if sv == 0.0 {
                continue;
            }
            while dst_cols.get(j).is_some_and(|&dc| dc < sc) {
                j += 1;
            }
            if dst_cols.get(j) == Some(&sc) {
                let x = dst_vals.get_mut(j).ok_or_else(|| Error::Internal("pattern".into()))?;
                *x += sv;
                j += 1;
            } else {
                return Err(Error::Internal("entry outside the pattern".into()));
            }
        }
    }
    Ok(())
}

/// Add `(i, j, v)` entries to `k`, extending its pattern if any `(i, j)` is absent.
/// Errors, leaving `k` unchanged, when an index is outside the matrix.
pub fn add_entries_expanding(k: &mut Csr, entries: &[(usize, usize, f64)]) -> Result<()> {
    if entries.iter().any(|&(i, j, _)| i >= k.n || j >= k.n) {
        return Err(Error::Internal("entry outside the matrix".into()));
    }
    if entries.is_empty() {
        return Ok(());
    }
    let all_present = entries.iter().all(|&(i, j, _)| {
        i < k.n && j < k.n && {
            let (start, end) = (k.ptr.get(i).copied().unwrap_or(0), k.ptr.get(i + 1).copied().unwrap_or(0));
            k.idx.get(start..end).is_some_and(|cols| cols.binary_search(&j).is_ok())
        }
    });
    if all_present {
        for &(i, j, v) in entries {
            let (start, end) = (k.ptr.get(i).copied().unwrap_or(0), k.ptr.get(i + 1).copied().unwrap_or(0));
            if let Some(at) = k.idx.get(start..end).and_then(|cols| cols.binary_search(&j).ok()) {
                add_at(k, start + at, v);
            }
        }
        return Ok(());
    }
    let mut extra: Vec<Vec<(usize, f64)>> = vec![Vec::new(); k.n];
    for &(i, j, v) in entries {
        if let Some(row) = extra.get_mut(i) {
            row.push((j, v));
        }
    }
    let mut ptr = Vec::with_capacity(k.n + 1);
    ptr.push(0);
    let mut idx = Vec::with_capacity(k.idx.len() + entries.len());
    let mut val = Vec::with_capacity(k.val.len() + entries.len());
    for (r, add) in extra.iter().enumerate() {
        let (cols, vals) = k.row(r);
        if add.is_empty() {
            idx.extend_from_slice(cols);
            val.extend_from_slice(vals);
        } else {
            let mut merged: Vec<(usize, f64)> = cols.iter().copied().zip(vals.iter().copied()).collect();
            merged.extend_from_slice(add);
            merged.sort_by_key(|t| t.0);
            let mut prev: Option<usize> = None;
            for (c, v) in merged {
                if prev == Some(c)
                    && let Some(last) = val.last_mut()
                {
                    *last += v;
                } else {
                    idx.push(c);
                    val.push(v);
                    prev = Some(c);
                }
            }
        }
        ptr.push(idx.len());
    }
    k.ptr = ptr;
    k.idx = idx;
    k.val = val;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The bounded graph is the graph, whatever the elements name (a node twice, a node the
    /// graph has no row for, a node of no element), and it is given up at the first row that
    /// takes it over the limit.
    #[test]
    fn the_bounded_graph_is_the_graph_or_stops_at_its_limit() {
        let elements: Vec<Vec<usize>> = vec![vec![0, 1, 2, 3], vec![2, 3, 4, 5], vec![5, 5, 6], vec![1, 9], vec![]];
        let slices: Vec<&[usize]> = elements.iter().map(Vec::as_slice).collect();
        let graph = NodeGraph::new(8, elements.iter());
        let pairs: usize = graph.adjacency.iter().map(Vec::len).sum();
        assert_eq!(NodeGraph::bounded(8, &slices, pairs).unwrap().adjacency, graph.adjacency);
        assert_eq!(graph.adjacency[1], vec![0, 1, 2, 3, 9]);
        assert!(graph.adjacency[7].is_empty());
        assert_eq!(NodeGraph::bounded(8, &slices, pairs - 1).unwrap_err(), pairs);
        assert_eq!(NodeGraph::bounded(8, &slices, 3).unwrap_err(), 4);
        assert!(NodeGraph::bounded(0, &slices, 0).unwrap().adjacency.is_empty());
    }

    #[test]
    fn assemble_mirror_multiply() {
        // Two "elements" sharing node 1.
        let g = NodeGraph::new(3, [vec![0usize, 1], vec![1, 2]].into_iter());
        assert_eq!(g.adjacency, vec![vec![0, 1], vec![0, 1, 2], vec![1, 2]]);
        let layout = DofLayout::uniform(0..3, DofSet::TRANSLATIONS);
        let mut k = g.zero_matrix(&layout);
        let mut e = vec![0.0; 36];
        for i in 0..6 {
            e[i * 6 + i] = 2.0;
            e[i * 6 + (i + 3) % 6] = -1.0;
        }
        add_block(&mut k, &layout, &[0, 1], DofSet::TRANSLATIONS, &e).unwrap();
        add_block(&mut k, &layout, &[1, 2], DofSet::TRANSLATIONS, &e).unwrap();
        assert_eq!(k.diagonal(), vec![2.0, 2.0, 2.0, 4.0, 4.0, 4.0, 2.0, 2.0, 2.0]);
        let x = vec![1.0; 9];
        let mut y = vec![0.0; 9];
        k.mul(&x, &mut y);
        assert_eq!(y, vec![1.0; 3].into_iter().chain([2.0; 3]).chain([1.0; 3]).collect::<Vec<_>>());
        let mut y_acc = vec![10.0; 9];
        k.mul_add(&x, &mut y_acc);
        assert_eq!(y_acc, y.iter().map(|v| v + 10.0).collect::<Vec<_>>());
        // Mirroring keeps a symmetric matrix as it is.
        let mut mirrored = k.clone();
        mirrored.mirror_lower();
        assert_eq!(mirrored, k);
        assert!(add_block(&mut k, &layout, &[0, 2], DofSet::TRANSLATIONS, &e).is_err(), "nodes 0 and 2 share no element");
        // Scalar (per component) and diagonal additions land on each component.
        let mut m = g.zero_matrix(&layout);
        add_scalar(&mut m, &layout, &[0, 1], DofSet::TRANSLATIONS, &[2.0, 1.0, 1.0, 2.0]).unwrap();
        add_diagonal(&mut m, &layout, &[2], DofSet::TRANSLATIONS, &[5.0]).unwrap();
        assert_eq!(m.diagonal(), vec![2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 5.0, 5.0, 5.0]);
        assert_eq!(m.row(0).1, &[2.0, 0.0, 0.0, 1.0, 0.0, 0.0]);
        let s = k.add_scaled(-1.0, &k).unwrap();
        assert!(s.val.iter().all(|v| *v == 0.0));
    }

    #[test]
    fn mixed_kinds_per_node_assemble_into_their_blocks() {
        // A solid on nodes 0 and 1 (translations) and a beam-like element on 1 and 2 (six each):
        // node 1 carries six, and the solid's block lands on its translations.
        let mut b = DofLayout::builder();
        b.node(10, DofSet::TRANSLATIONS).node(11, DofSet::STRUCTURAL).node(12, DofSet::STRUCTURAL);
        let layout = b.build();
        let g = NodeGraph::new(3, [vec![0usize, 1], vec![1, 2]].into_iter());
        let mut k = g.zero_matrix(&layout);
        assert_eq!((k.n, k.idx.len(), g.entries(&layout)), (15, 3 * 9 + 6 * 15 + 6 * 12, 189));
        let solid: Vec<f64> = (0..36).map(|i| i as f64).collect();
        add_block(&mut k, &layout, &[0, 1], DofSet::TRANSLATIONS, &solid).unwrap();
        let beam = vec![1.0; 144];
        add_block(&mut k, &layout, &[1, 2], DofSet::STRUCTURAL, &beam).unwrap();
        // Row Uy of node 1 (global 4): the solid's row 4 on node 0's translations and node 1's.
        let (cols, vals) = k.row(4);
        let at = |c: usize| vals[cols.binary_search(&c).unwrap()];
        assert_eq!([at(0), at(1), at(2)], [24.0, 25.0, 26.0]);
        assert_eq!([at(3), at(4), at(5)], [27.0 + 1.0, 28.0 + 1.0, 29.0 + 1.0]);
        assert_eq!(at(6), 1.0, "rotation Rx of node 1 from the beam only");
        // A translations element cannot claim rotations its node lacks.
        assert!(add_block(&mut k, &layout, &[0, 1], DofSet::STRUCTURAL, &beam).is_err());
    }

    #[test]
    fn add_entries_expanding_refuses_out_of_range_and_accumulates_valid() {
        let mut k = Csr { n: 2, ptr: vec![0, 1, 2], idx: vec![0, 1], val: vec![1.0, 2.0] };
        assert!(add_entries_expanding(&mut k, &[(0, 1, 3.0), (0, 2, 9.0)]).is_err());
        assert!(add_entries_expanding(&mut k, &[(2, 0, 8.0)]).is_err());
        assert_eq!(k.row(0), (&[0][..], &[1.0][..]), "a refused call leaves the matrix unchanged");
        add_entries_expanding(&mut k, &[(0, 1, 3.0), (0, 1, 4.0), (1, 1, 5.0)]).unwrap();
        assert_eq!(k.row(0), (&[0, 1][..], &[1.0, 7.0][..]));
        assert_eq!(k.row(1), (&[1][..], &[7.0][..]));
    }

    fn reference_mirror_lower<T: Scalar>(a: &Csr<T>) -> Csr<T> {
        let mut out = a.clone();
        for r in 0..out.n {
            let (start, end) = (out.ptr.get(r).copied().unwrap_or(0), out.ptr.get(r + 1).copied().unwrap_or(0));
            for at in start..end {
                let Some(&c) = out.idx.get(at) else { continue };
                if c <= r {
                    continue;
                }
                let (cs, ce) = (out.ptr.get(c).copied().unwrap_or(0), out.ptr.get(c + 1).copied().unwrap_or(0));
                let mirror = out.idx.get(cs..ce).and_then(|cols| cols.binary_search(&r).ok()).and_then(|i| out.val.get(cs + i)).copied();
                if let (Some(v), Some(x)) = (mirror, out.val.get_mut(at)) {
                    *x = v;
                }
            }
        }
        out
    }

    #[test]
    fn mirror_lower_matches_binary_search_on_symmetric_and_asymmetric_patterns() {
        // Empty and 1x1 edge cases.
        let mut empty = Csr { n: 0, ptr: vec![0], idx: Vec::new(), val: Vec::<f64>::new() };
        let empty_ref = reference_mirror_lower(&empty);
        empty.mirror_lower();
        assert_eq!(empty, empty_ref);

        let mut single = Csr { n: 1, ptr: vec![0, 1], idx: vec![0], val: vec![42.5] };
        let single_ref = reference_mirror_lower(&single);
        single.mirror_lower();
        assert_eq!(single, single_ref);

        // Symmetric 3x3x3 grid pattern with intentionally skewed upper vs lower values and -0.0.
        let (nx, ny, nz) = (3usize, 3usize, 3usize);
        let node = |ix: usize, iy: usize, iz: usize| (iz * ny + iy) * nx + ix;
        let mut elems = Vec::new();
        for iz in 0..nz - 1 {
            for iy in 0..ny - 1 {
                for ix in 0..nx - 1 {
                    elems.push([
                        node(ix, iy, iz),
                        node(ix + 1, iy, iz),
                        node(ix, iy + 1, iz),
                        node(ix + 1, iy + 1, iz),
                        node(ix, iy, iz + 1),
                        node(ix + 1, iy, iz + 1),
                        node(ix, iy + 1, iz + 1),
                        node(ix + 1, iy + 1, iz + 1),
                    ]);
                }
            }
        }
        let graph = NodeGraph::new(nx * ny * nz, elems.iter());
        let layout = DofLayout::uniform(0..(nx * ny * nz) as u32, DofSet::TRANSLATIONS);
        let mut sym = graph.zero_matrix(&layout);
        for r in 0..sym.n {
            for at in sym.ptr[r]..sym.ptr[r + 1] {
                let c = sym.idx[at];
                sym.val[at] = if r > c && (r + c).is_multiple_of(11) {
                    -0.0
                } else if r == c {
                    100.0 + r as f64
                } else {
                    (r as f64 * 1.375 - c as f64 * 0.625) / (1.0 + ((r ^ c) % 7) as f64)
                };
            }
        }
        let sym_ref = reference_mirror_lower(&sym);
        let mut sym_got = sym.clone();
        sym_got.mirror_lower();
        assert_eq!(sym_got.ptr, sym_ref.ptr);
        assert_eq!(sym_got.idx, sym_ref.idx);
        assert!(sym_got.val.iter().zip(&sym_ref.val).all(|(a, b)| a.to_bits() == b.to_bits()));

        // Asymmetric pattern: missing lower mirrors, missing upper mirrors, missing diagonals, empty row.
        let rows: Vec<Vec<(usize, f64)>> = vec![
            vec![(0, 1.0), (1, 10.0), (3, 30.0), (5, 50.0)],
            vec![(0, -10.5), (1, 2.0), (2, 20.0), (4, 40.0)],
            vec![(0, -99.0), (2, 3.0), (5, 52.0)],
            vec![(0, -30.5), (1, -31.5), (4, 43.0)],
            vec![],
            vec![(1, -51.5), (2, -52.5), (3, -53.5), (5, 6.0)],
        ];
        let mut ptr = vec![0];
        let mut idx = Vec::new();
        let mut val = Vec::new();
        for row in &rows {
            for &(c, v) in row {
                idx.push(c);
                val.push(v);
            }
            ptr.push(idx.len());
        }
        let asym = Csr { n: rows.len(), ptr, idx, val };
        let asym_ref = reference_mirror_lower(&asym);
        let mut asym_got = asym.clone();
        asym_got.mirror_lower();
        assert_eq!(asym_got.ptr, asym_ref.ptr);
        assert_eq!(asym_got.idx, asym_ref.idx);
        assert!(asym_got.val.iter().zip(&asym_ref.val).all(|(a, b)| a.to_bits() == b.to_bits()));

        // Complex-valued CSR uses the same cursor sweep.
        let complex = sym.map_values(|v| num_complex::Complex64::new(v, -0.25 * v));
        let complex_ref = reference_mirror_lower(&complex);
        let mut complex_got = complex.clone();
        complex_got.mirror_lower();
        assert_eq!(complex_got.ptr, complex_ref.ptr);
        assert_eq!(complex_got.idx, complex_ref.idx);
        assert!(complex_got.val.iter().zip(&complex_ref.val).all(|(a, b)| a.re.to_bits() == b.re.to_bits() && a.im.to_bits() == b.im.to_bits()));
    }

    /// Fixed-band parallel scatter must reproduce serial `add_block`, `add_scalar`,
    /// `add_diagonal`, and `add_dofs` bit for bit across 1, 2, 4, and 7 threads, including across
    /// mixed-kind nodes, repeated nodes within an element, and order-sensitive floating-point sums.
    #[test]
    fn parallel_scatter_is_bit_identical_to_serial_across_threads() {
        // 600 mesh nodes + 1 reference point = 601 slots (10 bands of SCATTER_SLOTS = 64).
        let n_nodes = 600usize;
        let mut builder = DofLayout::builder();
        for i in 0..n_nodes {
            let kinds = if i % 5 == 0 { DofSet::STRUCTURAL } else { DofSet::TRANSLATIONS };
            builder.node(i as u32 + 1, kinds);
        }
        builder.point(1000, DofSet::STRUCTURAL);
        let layout = builder.build();
        let ref_slot = layout.point_slot(0);

        // Overlapping 4-node elements spanning multiple bands, plus a few with a repeated node and
        // a few coupling the reference point via explicit DOF lists.
        let mut block_nodes: Vec<Vec<usize>> = Vec::new();
        for e in 0..800usize {
            let a = (e * 7) % n_nodes;
            let b = (a + 1) % n_nodes;
            let c = (a + 37) % n_nodes;
            let d = if e % 53 == 0 { a } else { (a + 131) % n_nodes };
            block_nodes.push(vec![a, b, c, d]);
        }
        let mut dof_elems: Vec<Vec<usize>> = Vec::new();
        let mut dof_slots: Vec<Vec<usize>> = Vec::new();
        for e in 0..40usize {
            let a = (e * 13) % n_nodes;
            let b = (a + 5) % n_nodes;
            let slots = vec![a, b, ref_slot];
            let mut dofs = layout.element_dofs(&[a, b], DofSet::PLANE).unwrap();
            dofs.extend(layout.range(ref_slot).take(3));
            dof_slots.push(slots);
            dof_elems.push(dofs);
        }

        let graph = NodeGraph::new(layout.slots(), block_nodes.iter().chain(&dof_slots));

        // Values whose magnitudes span 1e-6..1e6 with alternating signs so any reordering changes
        // the rounded f64 bits.
        let scale = [1e-6, 1e-3, 1.0, 1e3, 1e6, -1e-5, -1e2, -1e5];
        let val = |seed: usize| -> f64 { libm::sin(seed as f64 * 0.618_033_988_7 + 0.1234) * scale[seed % scale.len()] };

        let block_data: Vec<Vec<f64>> = (0..block_nodes.len()).map(|e| (0..12 * 12).map(|k| val(e * 149 + k)).collect()).collect();
        let scalar_data: Vec<Vec<f64>> = (0..block_nodes.len()).map(|e| (0..4 * 4).map(|k| val(e * 31 + k + 7)).collect()).collect();
        let diag_data: Vec<Vec<f64>> = (0..block_nodes.len()).map(|e| (0..4).map(|k| val(e * 17 + k + 3)).collect()).collect();
        let dof_data: Vec<Vec<f64>> = (0..dof_elems.len())
            .map(|e| {
                let w = dof_elems[e].len();
                (0..w * w).map(|k| val(e * 97 + k + 19)).collect()
            })
            .collect();

        // Serial reference via add_block / add_scalar / add_diagonal / add_dofs.
        let mut serial_k = graph.zero_matrix(&layout);
        let mut serial_m = graph.zero_matrix(&layout);
        let mut serial_l = graph.zero_matrix(&layout);
        for e in 0..block_nodes.len() {
            add_block(&mut serial_k, &layout, &block_nodes[e], DofSet::TRANSLATIONS, &block_data[e]).unwrap();
            add_scalar(&mut serial_m, &layout, &block_nodes[e], DofSet::TRANSLATIONS, &scalar_data[e]).unwrap();
            add_diagonal(&mut serial_l, &layout, &block_nodes[e], DofSet::TRANSLATIONS, &diag_data[e]).unwrap();
        }
        for e in 0..dof_elems.len() {
            add_dofs(&mut serial_k, &dof_elems[e], &dof_data[e]).unwrap();
        }

        let mut k_entries: Vec<ElementMatrix<'_>> = (0..block_nodes.len())
            .map(|e| ElementMatrix::Block { nodes: &block_nodes[e], kinds: DofSet::TRANSLATIONS, data: &block_data[e] })
            .collect();
        k_entries.extend((0..dof_elems.len()).map(|e| ElementMatrix::Dofs { dofs: &dof_elems[e], data: &dof_data[e] }));
        let m_entries: Vec<ElementMatrix<'_>> = (0..block_nodes.len())
            .map(|e| ElementMatrix::Scalar { nodes: &block_nodes[e], kinds: DofSet::TRANSLATIONS, data: &scalar_data[e] })
            .collect();
        let l_entries: Vec<ElementMatrix<'_>> = (0..block_nodes.len())
            .map(|e| ElementMatrix::Diagonal { nodes: &block_nodes[e], kinds: DofSet::TRANSLATIONS, data: &diag_data[e] })
            .collect();

        let assert_bits = |actual: &Csr, expected: &Csr, label: &str| {
            assert_eq!(actual.ptr, expected.ptr, "{label}: ptr");
            assert_eq!(actual.idx, expected.idx, "{label}: idx");
            assert_eq!(actual.val.len(), expected.val.len(), "{label}: len");
            for (i, (a, b)) in actual.val.iter().zip(&expected.val).enumerate() {
                assert_eq!(a.to_bits(), b.to_bits(), "{label}: entry {i} ({a:?} vs {b:?})");
            }
        };

        for threads in [1, 2, 4, 7] {
            let (pk, pm, pl) = fieldcraft_parallel::with_threads(threads, || {
                let mut scatter = Scatter::new(layout.slots());
                let mut k = graph.zero_matrix(&layout);
                let mut m = graph.zero_matrix(&layout);
                let mut l = graph.zero_matrix(&layout);
                scatter.add(&mut k, &layout, &k_entries).unwrap();
                scatter.add(&mut m, &layout, &m_entries).unwrap();
                scatter.add(&mut l, &layout, &l_entries).unwrap();
                (k, m, l)
            });
            assert_bits(&pk, &serial_k, &format!("block+dofs ({threads}T)"));
            assert_bits(&pm, &serial_m, &format!("scalar ({threads}T)"));
            assert_bits(&pl, &serial_l, &format!("diagonal ({threads}T)"));
        }

        // Error handling and clean workspace reuse after an error.
        let mut scatter = Scatter::new(layout.slots());
        let mut k = graph.zero_matrix(&layout);
        assert!(scatter.add(&mut k, &layout, &[ElementMatrix::Block { nodes: &[0, 1], kinds: DofSet::TRANSLATIONS, data: &[0.0] }]).is_err());
        assert!(scatter.add(&mut k, &layout, &[ElementMatrix::Block { nodes: &[0, 1], kinds: DofSet::STRUCTURAL, data: &[0.0; 144] }]).is_err());
        assert!(
            scatter.add(&mut k, &layout, &[ElementMatrix::Block { nodes: &[layout.slots()], kinds: DofSet::TRANSLATIONS, data: &[0.0; 9] }]).is_err()
        );
        let mut fresh = graph.zero_matrix(&layout);
        scatter.add(&mut fresh, &layout, &k_entries).unwrap();
        assert_bits(&fresh, &serial_k, "reuse after error");
    }
}
