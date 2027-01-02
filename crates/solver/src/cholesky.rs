//! Sparse Cholesky factorization A = L Lᵀ of a symmetric positive definite matrix: supernodal,
//! left-looking, multithreaded, with a fixed operation order.
//!
//! **Symbolic.** The elimination tree (J. W. H. Liu, *The role of elimination trees in sparse
//! factorization*, SIAM J. Matrix Anal. Appl. 11(1):134–172, 1990) and the column counts of L
//! come from the row subtrees (T. A. Davis, *Direct Methods for Sparse Linear Systems*, SIAM 2006,
//! §4.1–4.4), so the factor's size is checked against a cap before any memory is committed. The
//! columns are renumbered in a postorder of the tree (an equivalent ordering: the same fill,
//! Liu 1990), so every subtree is a contiguous range of columns, and consecutive columns with
//! nested structures are merged into **fundamental supernodes** (J. W. H. Liu, E. G. Ng, B. W.
//! Peyton, *On finding supernodes for sparse matrix computations*, SIAM J. Matrix Anal. Appl.
//! 14(1):242–252, 1993): a supernode's columns share one row structure and are stored as one
//! dense lower trapezoid, so the factor holds exactly the entries of L. A matrix made of blocks
//! of three indistinguishable unknowns (a solid model's nodes) has its tree and counts from the
//! compressed matrix of the blocks (`uniform_blocks`; C. Ashcraft, *Compressed graphs and the
//! minimum degree algorithm*, SIAM J. Sci. Comput. 16(6):1404–1411, 1995), the same ones.
//!
//! **Numeric** (left-looking supernodal Cholesky: E. Ng, B. W. Peyton, *Block sparse Cholesky
//! algorithms on advanced uniprocessor computers*, SIAM J. Sci. Comput. 14(5):1034–1056, 1993;
//! E. Rothberg, A. Gupta, *An efficient block-oriented approach to parallel sparse Cholesky
//! factorization*, SIAM J. Sci. Comput. 15(6):1413–1439, 1994): a supernode starts as its
//! columns of A, receives the update L_K L_Kᵀ of every descendant supernode K whose rows reach
//! it (K in increasing order), and is then factored densely by panels of [`PANEL`] columns: a
//! panel is updated with the supernode's columns before it, its diagonal block is factored column
//! by column, and the rows below are solved against that block.
//!
//! **Threads and determinism.** Each entry of L is computed by one task, by a sequence of
//! operations fixed by the matrix and the constants [`TILE`] and [`PANEL`]: sums over a
//! supernode's columns run in column order from zero, and updates are subtracted in supernode
//! order. Disjoint subtrees of the supernodal tree are factored concurrently (a supernode reads
//! only its descendants), the dense work of a large supernode is split into row tiles, and the
//! products of the updates a supernode receives are computed several at a time and subtracted
//! in supernode order; none of this changes any entry's sequence of operations, so the factor
//! is the same bit for bit on any number of threads and on every platform (multiplications and
//! additions are never fused).
//!
//! A pivot at or below `PIVOT_TOLERANCE` times the matrix's own diagonal entry means the matrix
//! is singular to working precision (an unconstrained rigid-body motion, a disconnected part, a
//! zero-stiffness direction); the factorization stops and names the column: the first such column
//! in the postorder, whichever thread meets it.

use fieldcraft_parallel as parallel;

use crate::scalar::{PackedError, Scalar};
use crate::{Error, Result};

/// Relative pivot size below which the matrix counts as singular.
pub const PIVOT_TOLERANCE: f64 = 1e-10;

/// Rows per tile of the dense kernels (a tile's partial sums stay in registers and L1).
pub const TILE: usize = 64;

/// Columns per panel of a supernode's dense factorization.
pub const PANEL: usize = 64;

/// Rows of a micro-tile of [`products`] (a multiple dividing [`TILE`]).
const MR: usize = crate::scalar::PACKED_ROWS;

/// Columns of a micro-tile of [`products`], an even number: they are summed two at a time, so
/// 2 MR sums stay in the sixteen registers every processor has.
const NR: usize = 4;

/// Bytes that the products of a supernode's updates take while a batch holds them
/// ([`Context::assemble`]): each product's whole tiles ([`product_entries`]), its coefficients
/// and its row positions ([`product_held`]), which a parallel batch holds all at once. Only the
/// supernodes above the subtree tasks hold a batch, and they are factored one after another
/// ([`Symbolic::factor`]). Beyond this, the batches take only the thread's packed rows
/// ([`Scalar::with_packed`]); whatever the number of threads and whatever the scalar.
const BATCH_BYTES: usize = 32 << 20;

/// Dense work (multiply–adds) from which a kernel's tiles run in parallel.
const PARALLEL_WORK: usize = 1 << 21;

/// Columns of the matrix that one task copies ([`UpperColumns::from_symmetric`]) or whose rows
/// it sorts ([`Pattern::new`]).
const SORTED: usize = 1024;

/// Entries of an update from which its subtraction runs in parallel, column by column
/// ([`subtract`]).
const PARALLEL_ENTRIES: usize = 1 << 16;

/// Columns from which symbolic column counting runs in parallel ([`symbolic_by_columns`]).
const PARALLEL_COUNT_COLUMNS: usize = 2048;

/// Contiguous row ranges symbolic column counting splits the matrix into.
const COUNT_CHUNKS: usize = 64;

/// Minimum rows per task in parallel symbolic column counting.
const MIN_COUNT_BLOCK: usize = 128;

/// Maximum rows per task in parallel symbolic column counting: fits below `u16::MAX` so per-row
/// visit tags (`1..=block`) and per-column local counts never overflow `u16`.
const MAX_COUNT_BLOCK: usize = 32_768;

// Runs of the parallel branches on this thread, counted for the tests (the branch is decided on
// the thread that calls it, and the tests read the count there).
#[cfg(test)]
thread_local! {
    static PARALLEL_BATCHES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    static PARALLEL_SUBTRACTIONS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    static PARALLEL_COLUMN_COUNTS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Counts one run of a parallel branch (see [`PARALLEL_BATCHES`]).
#[cfg(test)]
fn count_run(counter: &'static std::thread::LocalKey<std::cell::Cell<usize>>) {
    counter.with(|c| c.set(c.get() + 1));
}

/// Subtrees are handed to threads in pieces of about this fraction of the total work.
const SUBTREE_SHARE: usize = 256;

/// The upper triangle of a symmetric matrix by columns: column k holds A(i, k) for i ≤ k, rows
/// sorted.
#[derive(Debug, Clone)]
pub struct UpperColumns<T = f64> {
    pub n: usize,
    pub ptr: Vec<usize>,
    pub idx: Vec<usize>,
    pub val: Vec<T>,
}

impl<T: Scalar> UpperColumns<T> {
    /// From a symmetric matrix stored by full rows (row k's entries with column ≤ k are column k
    /// of the upper triangle).
    pub fn from_symmetric(a: &crate::sparse::Csr<T>) -> UpperColumns<T> {
        // Every row's share is counted, then the rows are copied by the thousand, in parallel:
        // each task writes its own part of the columns.
        let counts = parallel::map_grained(a.n, SORTED, |k| a.row(k).0.iter().filter(|c| **c <= k).count());
        let mut ptr = Vec::with_capacity(a.n + 1);
        ptr.push(0usize);
        for count in &counts {
            ptr.push(ptr.last().copied().unwrap_or(0) + count);
        }
        let total = ptr.last().copied().unwrap_or(0);
        let (mut idx, mut val) = (vec![0usize; total], vec![T::ZERO; total]);
        let mut pieces: Vec<(std::ops::Range<usize>, &mut [usize], &mut [T])> = Vec::new();
        let (mut rest_idx, mut rest_val) = (idx.as_mut_slice(), val.as_mut_slice());
        for rows in parallel::blocks(a.n, SORTED) {
            let entries = ptr.get(rows.end).copied().unwrap_or(0).saturating_sub(ptr.get(rows.start).copied().unwrap_or(0));
            let entries = entries.min(rest_idx.len()).min(rest_val.len());
            let (own_idx, tail_idx) = std::mem::take(&mut rest_idx).split_at_mut(entries);
            let (own_val, tail_val) = std::mem::take(&mut rest_val).split_at_mut(entries);
            pieces.push((rows, own_idx, own_val));
            (rest_idx, rest_val) = (tail_idx, tail_val);
        }
        parallel::for_each_mut(&mut pieces, |_, (rows, own_idx, own_val)| {
            let mut slots = own_idx.iter_mut().zip(own_val.iter_mut());
            for k in rows.clone() {
                let (cols, vals) = a.row(k);
                for ((c, v), (i, x)) in cols.iter().zip(vals).filter(|(c, _)| **c <= k).zip(&mut slots) {
                    (*i, *x) = (*c, *v);
                }
            }
        });
        drop(pieces);
        UpperColumns { n: a.n, ptr, idx, val }
    }
}

impl<T> UpperColumns<T> {
    fn column(&self, k: usize) -> (&[usize], &[T]) {
        let (a, b) = (self.ptr.get(k).copied().unwrap_or(0), self.ptr.get(k + 1).copied().unwrap_or(0));
        (self.idx.get(a..b).unwrap_or_default(), self.val.get(a..b).unwrap_or_default())
    }
}

const NONE: usize = usize::MAX;

/// The elimination tree: parent of each column, `NONE` at roots.
fn etree<T>(a: &UpperColumns<T>) -> Vec<usize> {
    let mut parent = vec![NONE; a.n];
    let mut ancestor = vec![NONE; a.n];
    for k in 0..a.n {
        let (rows, _) = a.column(k);
        for &i0 in rows {
            let mut i = i0;
            // Walk from i up to the root of its current subtree, compressing the path to k.
            while i != NONE && i < k {
                let next = ancestor.get(i).copied().unwrap_or(NONE);
                if let Some(x) = ancestor.get_mut(i) {
                    *x = k;
                }
                if next == NONE
                    && let Some(p) = parent.get_mut(i)
                {
                    *p = k;
                }
                i = next;
            }
        }
    }
    parent
}

/// Borrowed sparsity pattern of [`UpperColumns`], independent of its scalar type `T` so parallel
/// symbolic tasks do not require `T: Sync`.
#[derive(Clone, Copy)]
struct UpperPattern<'a> {
    n: usize,
    ptr: &'a [usize],
    idx: &'a [usize],
}

impl<'a> UpperPattern<'a> {
    fn from_upper<T>(a: &'a UpperColumns<T>) -> Self {
        Self { n: a.n, ptr: &a.ptr, idx: &a.idx }
    }

    fn column(&self, k: usize) -> &'a [usize] {
        let (a, b) = (self.ptr.get(k).copied().unwrap_or(0), self.ptr.get(k + 1).copied().unwrap_or(0));
        self.idx.get(a..b).unwrap_or_default()
    }
}

/// Column entry counts of L (including the diagonal), walking each row's elimination-tree subtree
/// serially (Davis 2006, §4.2).
fn column_counts_serial(a: UpperPattern<'_>, parent: &[usize]) -> Vec<usize> {
    let n = a.n;
    let mut counts = vec![1usize; n];
    let mut mark = vec![NONE; n];
    for k in 0..n {
        if let Some(m) = mark.get_mut(k) {
            *m = k;
        }
        for &i0 in a.column(k) {
            if i0 >= k {
                continue;
            }
            let mut i = i0;
            while let Some(m) = mark.get_mut(i) {
                if *m == k {
                    break;
                }
                *m = k;
                if let Some(c) = counts.get_mut(i) {
                    *c += 1;
                }
                i = parent.get(i).copied().unwrap_or(NONE);
            }
        }
    }
    counts
}

/// Per-column off-diagonal entry counts contributed by rows in `range`.
///
/// `range.len()` must not exceed [`MAX_COUNT_BLOCK`] (`<= u16::MAX`) so visit tags
/// `1..=range.len()` and per-column increments (`<= range.len()`) never overflow `u16`.
fn count_row_range(a: UpperPattern<'_>, parent: &[usize], range: std::ops::Range<usize>) -> Vec<u16> {
    let end = range.end.min(a.n);
    if range.start >= end {
        return Vec::new();
    }
    // Pair `(mark, count)` so each tree-walk step touches one cache line and checks bounds once.
    let mut state = vec![(0u16, 0u16); end];
    for (step, k) in (range.start..end).enumerate() {
        let tag = (step + 1) as u16;
        if let Some(slot) = state.get_mut(k) {
            slot.0 = tag;
        }
        for &i0 in a.column(k) {
            if i0 >= k {
                continue;
            }
            let mut i = i0;
            while let Some(slot) = state.get_mut(i) {
                if slot.0 == tag {
                    break;
                }
                slot.0 = tag;
                slot.1 += 1;
                i = parent.get(i).copied().unwrap_or(NONE);
            }
        }
    }
    state.into_iter().map(|(_, count)| count).collect()
}

/// Column entry counts of L (including the diagonal), partitioning rows into fixed contiguous
/// ranges across [`fieldcraft_parallel`] workers and reducing per-range contributions in range
/// order. Produces the exact same counts as [`column_counts_serial`] for any thread count.
fn column_counts_parallel(a: UpperPattern<'_>, parent: &[usize]) -> Vec<usize> {
    let n = a.n;
    let mut counts = vec![1usize; n];
    if n == 0 {
        return counts;
    }
    let block = n.div_ceil(COUNT_CHUNKS).clamp(MIN_COUNT_BLOCK, MAX_COUNT_BLOCK);
    let ranges: Vec<std::ops::Range<usize>> = parallel::blocks(n, block).collect();
    // Bound live partial-count buffers to `BATCH_BYTES`, processing one round at a time.
    let limit = BATCH_BYTES / std::mem::size_of::<u16>();
    let mut from = 0;
    while from < ranges.len() {
        let to = batch_end(from, ranges.len(), limit, |i| ranges.get(i).map_or(0, |r| r.end));
        let batch = ranges.get(from..to).unwrap_or_default();
        let partials = parallel::map(batch.len(), |i| {
            let range = batch.get(i).cloned().unwrap_or(0..0);
            count_row_range(a, parent, range)
        });
        parallel::chunks_mut(&mut counts, SORTED, |block_idx, slice| {
            let col_start = block_idx * SORTED;
            for partial in &partials {
                if let Some(src) = partial.get(col_start..) {
                    for (dst, &c) in slice.iter_mut().zip(src) {
                        *dst += usize::from(c);
                    }
                }
            }
        });
        from = to;
    }
    counts
}

/// The entries of the Cholesky factor of `a`'s pattern, in its own order, without values.
pub(crate) fn factor_entries<T>(a: &UpperColumns<T>) -> usize {
    symbolic(a).1.iter().sum()
}

/// Unknowns of a block that share one structure, when the matrix is made of such blocks
/// ([`uniform_blocks`]): the three displacement components of a node or a shape function.
const BLOCK: usize = 3;

/// The matrix of the blocks of [`BLOCK`] consecutive unknowns, when every block's unknowns
/// have one structure: each couples with the whole of every block it couples with, its own
/// included (a solid model: three displacements a node, each with every displacement of the
/// nodes around). Its pattern has a ninth of the entries; `None` for any other matrix. Such
/// unknowns are indistinguishable, and the blocks' matrix is the compressed graph of Ashcraft
/// (1995, see the module's head).
fn uniform_blocks<T>(a: &UpperColumns<T>) -> Option<UpperColumns<T>> {
    if a.n == 0 || !a.n.is_multiple_of(BLOCK) {
        return None;
    }
    let mut ptr = Vec::with_capacity(a.n / BLOCK + 1);
    ptr.push(0);
    let mut idx = Vec::with_capacity(a.idx.len() / (BLOCK * BLOCK) + a.n / BLOCK);
    for q in 0..a.n / BLOCK {
        // The first unknown's column: whole blocks above, then itself.
        let (&own, above) = a.column(BLOCK * q).0.split_last()?;
        if own != BLOCK * q || !above.len().is_multiple_of(BLOCK) {
            return None;
        }
        for block in above.chunks(BLOCK) {
            let first = *block.first()?;
            if !first.is_multiple_of(BLOCK) || !block.iter().enumerate().all(|(i, row)| *row == first + i) {
                return None;
            }
            idx.push(first / BLOCK);
        }
        idx.push(q);
        // The others': the same above, then the block's unknowns up to themselves.
        for c in 1..BLOCK {
            let rows = a.column(BLOCK * q + c).0;
            let (same, within) = rows.split_at_checked(above.len())?;
            if same != above || within.len() != c + 1 || !within.iter().enumerate().all(|(i, row)| *row == BLOCK * q + i) {
                return None;
            }
        }
        ptr.push(idx.len());
    }
    Some(UpperColumns { n: a.n / BLOCK, ptr, idx, val: Vec::new() })
}

/// The elimination tree and the entry count of each column of L, without computing values. A
/// matrix of uniform blocks ([`uniform_blocks`]) has them from the blocks' matrix, a ninth of
/// the work: within a block every unknown's parent is the next one, the last one's is the first
/// unknown of the block's parent, and unknown c of a block whose column of blocks has `count`
/// of them has BLOCK · count − c entries (the rows of the blocks below, and its own block's
/// from itself on).
fn symbolic<T>(a: &UpperColumns<T>) -> (Vec<usize>, Vec<usize>) {
    let Some(blocks) = uniform_blocks(a) else { return symbolic_by_columns(a) };
    let (block_parent, block_counts) = symbolic_by_columns(&blocks);
    let (mut parent, mut counts) = (Vec::with_capacity(a.n), Vec::with_capacity(a.n));
    for (q, (above, count)) in block_parent.iter().zip(&block_counts).enumerate() {
        for c in 0..BLOCK {
            parent.push(if c + 1 < BLOCK {
                BLOCK * q + c + 1
            } else if *above == NONE {
                NONE
            } else {
                BLOCK * above
            });
            counts.push(BLOCK * count - c);
        }
    }
    (parent, counts)
}

/// [`symbolic`] column by column, for any matrix. Large matrices walk row subtrees in parallel
/// across fixed contiguous row ranges and merge per-range column counts deterministically in
/// range order; small matrices and single-threaded runs take the serial fast path.
fn symbolic_by_columns<T>(a: &UpperColumns<T>) -> (Vec<usize>, Vec<usize>) {
    let parent = etree(a);
    let pattern = UpperPattern::from_upper(a);
    let counts = if a.n >= PARALLEL_COUNT_COLUMNS && parallel::current_threads() > 1 {
        #[cfg(test)]
        count_run(&PARALLEL_COLUMN_COUNTS);
        column_counts_parallel(pattern, &parent)
    } else {
        column_counts_serial(pattern, &parent)
    };
    (parent, counts)
}

/// A postorder of a forest given by parents, children in increasing order: `post[k]` is the
/// k-th node.
fn postorder(parent: &[usize]) -> Vec<usize> {
    let n = parent.len();
    // Children as linked lists in increasing order (built from the largest child down).
    let mut head = vec![NONE; n];
    let mut next = vec![NONE; n];
    for j in (0..n).rev() {
        let Some(&p) = parent.get(j) else { continue };
        if let (Some(h), Some(x)) = (head.get(p).copied(), next.get_mut(j)) {
            *x = h;
            if let Some(h) = head.get_mut(p) {
                *h = j;
            }
        }
    }
    let mut post = Vec::with_capacity(n);
    let mut stack = Vec::new();
    for root in (0..n).filter(|j| parent.get(*j) == Some(&NONE)) {
        stack.push(root);
        while let Some(&top) = stack.last() {
            let child = head.get(top).copied().unwrap_or(NONE);
            if child == NONE {
                post.push(top);
                stack.pop();
            } else {
                // Detach the first remaining child and descend into it.
                if let Some(h) = head.get_mut(top) {
                    *h = next.get(child).copied().unwrap_or(NONE);
                }
                stack.push(child);
            }
        }
    }
    post
}

/// Why a factorization stopped.
#[derive(Debug, Clone, PartialEq)]
pub enum FactorError {
    /// The pivot of this column is not positive (relative to the diagonal).
    NotPositiveDefinite { column: usize },
    /// The symmetric indefinite factorization ([`crate::ldlt`]) found no pivot in this column's
    /// supernode that is not negligible next to the column's entries: the matrix is singular to
    /// working precision there.
    Singular { column: usize },
    /// The factor would hold more entries than allowed.
    TooLarge { entries: usize, limit: usize },
    /// The memory for the factor could not be had.
    OutOfMemory { entries: usize },
    /// A broken internal invariant (a bug), reported instead of a panic.
    Internal(String),
    /// The command was cancelled ([`fieldcraft_model::progress`]) between supernodes.
    Cancelled,
}

impl FactorError {
    /// The column a numeric failure names.
    fn column(&self) -> Option<usize> {
        match self {
            FactorError::NotPositiveDefinite { column } | FactorError::Singular { column } => Some(*column),
            _ => None,
        }
    }

    /// The same failure at another column.
    fn at(self, column: usize) -> FactorError {
        match self {
            FactorError::NotPositiveDefinite { .. } => FactorError::NotPositiveDefinite { column },
            FactorError::Singular { .. } => FactorError::Singular { column },
            e => e,
        }
    }
}

/// One supernode's update to a later one: supernode `k`'s rows from position `p1` on reach the
/// later one, whose columns they meet at positions `p1..p2`.
#[derive(Debug, Clone, Copy)]
struct Update {
    k: usize,
    p1: usize,
    p2: usize,
}

/// The supernodal structure (postorder numbering).
#[derive(Debug, Clone)]
pub(crate) struct Structure {
    /// First column of each supernode, and `n` at the end.
    first: Vec<usize>,
    /// Row structure of each supernode (its own columns first, then the rows below), sorted.
    rptr: Vec<usize>,
    rows: Vec<usize>,
}

impl Structure {
    pub(crate) fn cols(&self, s: usize) -> std::ops::Range<usize> {
        self.first.get(s).copied().unwrap_or(0)..self.first.get(s + 1).copied().unwrap_or(0)
    }

    pub(crate) fn rows(&self, s: usize) -> &[usize] {
        let (a, b) = (self.rptr.get(s).copied().unwrap_or(0), self.rptr.get(s + 1).copied().unwrap_or(0));
        self.rows.get(a..b).unwrap_or_default()
    }

    /// Entries of the supernode's lower trapezoid.
    pub(crate) fn size(&self, s: usize) -> usize {
        trapezoid(self.rows(s).len(), self.cols(s).len())
    }
}

/// Entries of an m-row, w-column lower trapezoid (column c holds rows c..m).
pub(crate) fn trapezoid(m: usize, w: usize) -> usize {
    (0..w).map(|c| m.saturating_sub(c)).sum()
}

/// Where column c of an m-row trapezoid starts.
pub(crate) fn offset(m: usize, c: usize) -> usize {
    c * m - c * c.saturating_sub(1) / 2
}

/// A dense lower trapezoid of m rows: one supernode's values, column by column, column c
/// holding rows c..m of the supernode's row structure.
pub(crate) struct Panel<'a, T> {
    pub(crate) m: usize,
    pub(crate) data: &'a [T],
}

impl<T: Scalar> Panel<'_, T> {
    /// L(r, c) for r ≥ c.
    pub(crate) fn at(&self, r: usize, c: usize) -> T {
        self.data.get(offset(self.m, c) + r - c).copied().unwrap_or(T::ZERO)
    }

    /// Rows r..r+len of column c (r ≥ c).
    pub(crate) fn column(&self, c: usize, r: usize, len: usize) -> &[T] {
        let start = offset(self.m, c) + r - c;
        self.data.get(start..start + len).unwrap_or_default()
    }
}

/// The pivots of a symmetric indefinite factor's block diagonal D, per column of a supernode
/// ([`crate::ldlt`]): a 1 × 1 pivot, or the first or second column of a 2 × 2 one. D's entries
/// sit on the trapezoid's diagonal, and a 2 × 2 pivot's off-diagonal entry below its first
/// column's diagonal (where L's unit block has a zero).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Pivot {
    One,
    First,
    Second,
}

/// `row` (entries for the columns k0.. of a trapezoid) ← `row` D, with D the block diagonal the
/// trapezoid holds for those columns and `pivots` its pivots from column k0.
pub(crate) fn times_d<T: Scalar>(row: &mut [T], l: &Panel<T>, k0: usize, pivots: &[Pivot]) {
    let mut k = 0;
    while k < row.len() {
        let d = |r: usize, c: usize| l.at(k0 + r, k0 + c);
        if pivots.get(k) == Some(&Pivot::First) {
            let (a, b) = (row.get(k).copied().unwrap_or(T::ZERO), row.get(k + 1).copied().unwrap_or(T::ZERO));
            let (d11, d21, d22) = (d(k, k), d(k + 1, k), d(k + 1, k + 1));
            if let Some(x) = row.get_mut(k) {
                *x = a * d11 + b * d21;
            }
            if let Some(x) = row.get_mut(k + 1) {
                *x = a * d21 + b * d22;
            }
            k += 2;
        } else {
            if let Some(x) = row.get_mut(k) {
                *x *= d(k, k);
            }
            k += 1;
        }
    }
}

/// `len` times `zero`, or [`FactorError::OutOfMemory`] (with the entries asked for) where a
/// `vec!` would abort the program: the workspace of the dense kernels is taken through this.
fn zeros<T: Clone>(len: usize, zero: T) -> std::result::Result<Vec<T>, FactorError> {
    let mut values = Vec::new();
    values.try_reserve_exact(len).map_err(|_| FactorError::OutOfMemory { entries: len })?;
    values.resize(len, zero);
    Ok(values)
}

/// Entries of the tiles [`products`] returns for `mu` rows and `wu` columns: a tile holds
/// [`TILE`] rows of each of its columns whatever its height, so one row of one column takes
/// [`TILE`] entries.
fn product_entries(mu: usize, wu: usize) -> usize {
    (0..mu.div_ceil(TILE)).fold(0, |sum: usize, t| {
        let end = mu.min((t + 1).saturating_mul(TILE));
        sum.saturating_add(wu.min(end).saturating_mul(TILE))
    })
}

/// Entries a product holds while a batch keeps it: its tiles ([`product_entries`]), the
/// coefficients [`products`] builds them from (Y transposed, wu·kw, and its k-major blocks,
/// ⌈wu/NR⌉·kw·NR, all in memory at once for the products of a parallel batch) and the positions
/// of its rows in J's structure (one entry each).
fn product_held(mu: usize, wu: usize, kw: usize) -> usize {
    let coefficients = wu.saturating_mul(kw).saturating_add(wu.div_ceil(NR).saturating_mul(kw).saturating_mul(NR));
    product_entries(mu, wu).saturating_add(coefficients).saturating_add(mu)
}

/// The end of the batch of updates that starts at `from`, of `len` updates: as many as hold
/// `limit` entries together (`entries(i)` of update i), and always one.
fn batch_end(from: usize, len: usize, limit: usize, entries: impl Fn(usize) -> usize) -> usize {
    let (mut to, mut held) = (from, 0usize);
    while to < len {
        let more = entries(to);
        if to > from && held.saturating_add(more) > limit {
            break;
        }
        held = held.saturating_add(more);
        to += 1;
    }
    to
}

/// S(i, c) = Σ_k L(p + i, k) Y(p + c, k) over the columns k in `cols` of a trapezoid, for rows i
/// in 0..mu and columns c in 0..wu (meaningful for i ≥ c), each sum in column order. Y is L
/// (Cholesky), or L D with D the block diagonal the trapezoid holds when `pivots` (of the
/// columns `cols`) are given. Returned by row tiles: tile t holds rows t·TILE.. as
/// `tile[c * TILE + i]`.
pub(crate) fn products<T: Scalar>(
    l: &Panel<T>,
    cols: std::ops::Range<usize>,
    p: usize,
    mu: usize,
    wu: usize,
    pivots: Option<&[Pivot]>,
) -> std::result::Result<Vec<Vec<T>>, FactorError> {
    let (k0, kw) = (cols.start, cols.len());
    // Rows p..p+wu of the columns, transposed so that column c's coefficients are contiguous.
    let mut yt = zeros(wu.saturating_mul(kw), T::ZERO)?;
    for k in 0..kw {
        for (c, y) in l.column(k0 + k, p, wu).iter().enumerate() {
            if let Some(slot) = yt.get_mut(c * kw + k) {
                *slot = *y;
            }
        }
    }
    if let Some(pivots) = pivots {
        for row in yt.chunks_mut(kw.max(1)) {
            times_d(row, l, k0, pivots);
        }
    }
    // Y by blocks of NR columns, k-major (zero past wu): what a micro-tile reads at each k.
    let mut yp = zeros(wu.div_ceil(NR).saturating_mul(kw), [T::ZERO; NR])?;
    for (c, row) in yt.chunks(kw.max(1)).enumerate().take(wu) {
        for (k, y) in row.iter().enumerate() {
            if let Some(slot) = yp.get_mut((c / NR) * kw + k).and_then(|b| b.get_mut(c % NR)) {
                *slot = *y;
            }
        }
    }
    let tiles = mu.div_ceil(TILE);
    let tile = |t: usize| -> std::result::Result<Vec<T>, FactorError> {
        let i0 = t * TILE;
        let h = TILE.min(mu - i0);
        let cols = wu.min(i0 + h);
        let mut out = zeros(cols.saturating_mul(TILE), T::ZERO)?;
        // The tile's rows of every column by blocks of MR rows, k-major, padded to TILE rows:
        // in the buffer the thread keeps ([`Scalar::with_packed`]), so a tile takes no memory
        // of its own for them, which is as much again as it reads.
        let packed = (TILE / MR).saturating_mul(kw);
        T::with_packed(packed, |xp| -> std::result::Result<(), FactorError> {
            if h < TILE {
                xp.fill([T::ZERO; MR]);
            }
            for k in 0..kw {
                // A column the panel does not hold (a range past its end) is an error: the rows
                // the thread keeps hold values of an earlier tile, which must not be multiplied.
                let column = l.column(k0 + k, p + i0, h);
                if column.len() != h {
                    return Err(internal("a tile's column outside its panel"));
                }
                for (r, rows) in column.chunks(MR).enumerate() {
                    if let Some(slot) = xp.get_mut(r * kw + k).and_then(|block| block.get_mut(..rows.len())) {
                        slot.copy_from_slice(rows);
                    }
                }
            }
            // Micro-tiles of MR rows and NR columns, two columns a pass (their 2 MR sums stay
            // in registers): each S(i, c) is summed over k in order from 0, the same operations
            // as one column at a time.
            for (b, ys) in yp.chunks(kw.max(1)).enumerate().take(cols.div_ceil(NR)) {
                for (r, xs) in xp.chunks(kw.max(1)).enumerate() {
                    for pair in 0..NR / 2 {
                        let (mut first, mut second) = ([T::ZERO; MR], [T::ZERO; MR]);
                        for (x, y) in xs.iter().zip(ys) {
                            let (x, y0, y1) = (*x, y[2 * pair], y[2 * pair + 1]);
                            for i in 0..MR {
                                first[i] += x[i] * y0;
                            }
                            for i in 0..MR {
                                second[i] += x[i] * y1;
                            }
                        }
                        for (j, a) in [first, second].iter().enumerate() {
                            let c = b * NR + 2 * pair + j;
                            if c < cols
                                && let Some(dst) = out.get_mut(c * TILE + r * MR..c * TILE + (r + 1) * MR)
                            {
                                dst.copy_from_slice(a);
                            }
                        }
                    }
                }
            }
            Ok(())
        })
        .map_err(|e| match e {
            PackedError::OutOfMemory => FactorError::OutOfMemory { entries: packed.saturating_mul(MR) },
            PackedError::InUse => internal("the packed rows of a tile are in use"),
        })??;
        Ok(out)
    };
    if mu.saturating_mul(wu).saturating_mul(kw) >= PARALLEL_WORK {
        parallel::map(tiles, tile).into_iter().collect()
    } else {
        (0..tiles).map(tile).collect()
    }
}

/// own(rel(i), rel(c)) −= S(i, c) for i ≥ c, with S in the tiles of [`products`]; `rel` rises
/// with its argument. Every entry takes one subtraction, so a large update is subtracted column
/// by column in parallel: the columns of `own` are apart in memory. An error when a column of
/// the update is not in `own` after the one before it (a broken structure).
pub(crate) fn subtract<T: Scalar>(
    own: &mut [T],
    m: usize,
    tiles: &[Vec<T>],
    mu: usize,
    wu: usize,
    rel: impl Fn(usize) -> usize + Sync,
) -> std::result::Result<(), FactorError> {
    // Column c of the update into its column of `own`, which starts at the row rel(c).
    let column = |c: usize, target: &mut [T]| {
        let cc = rel(c);
        for (t, tile) in tiles.iter().enumerate().skip(c / TILE) {
            let i0 = t * TILE;
            let h = TILE.min(mu.saturating_sub(i0));
            for i in i0.max(c)..i0 + h {
                if let (Some(x), Some(s)) = (target.get_mut(rel(i).wrapping_sub(cc)), tile.get(c * TILE + i - i0)) {
                    *x -= *s;
                }
            }
        }
    };
    // The columns the update reaches, each a slice of `own`: they rise with c. A small update
    // is subtracted as they are found.
    let together = mu.saturating_mul(wu) >= PARALLEL_ENTRIES;
    let mut columns: Vec<&mut [T]> = Vec::new();
    if together {
        columns.try_reserve_exact(wu.min(mu)).map_err(|_| FactorError::OutOfMemory { entries: wu.min(mu) })?;
    }
    let (mut rest, mut at) = (own, 0usize);
    for c in 0..wu.min(mu) {
        let cc = rel(c);
        let start = offset(m, cc);
        let outside = || internal("a column of an update outside its supernode");
        let ahead = start.checked_sub(at).filter(|_| cc < m).ok_or_else(outside)?;
        let (_, tail) = std::mem::take(&mut rest).split_at_mut_checked(ahead).ok_or_else(outside)?;
        let (target, tail) = tail.split_at_mut_checked(m - cc).ok_or_else(outside)?;
        if together {
            columns.push(target);
        } else {
            column(c, target);
        }
        rest = tail;
        at = start + m - cc;
    }
    if together {
        #[cfg(test)]
        count_run(&PARALLEL_SUBTRACTIONS);
    }
    parallel::for_each_mut(&mut columns, |c, target| column(c, target));
    Ok(())
}

/// Rows c1..m of the panel c0..c1 solved against its factored diagonal block, by tiles of
/// [`TILE`] rows (`tile[c * TILE + i]`): L(r, c) −= L(r, k) L(c, k) for the panel's k < c in
/// order, then ÷ L(c, c).
fn solve_below(l: &Panel<f64>, c0: usize, c1: usize) -> Vec<Vec<f64>> {
    let (m, pw) = (l.m, c1 - c0);
    let tiles = (m - c1).div_ceil(TILE);
    let tile = |t: usize| -> Vec<f64> {
        let i0 = c1 + t * TILE;
        let h = TILE.min(m - i0);
        let mut buf = vec![0.0; pw * TILE];
        for c in 0..pw {
            if let Some(dst) = buf.get_mut(c * TILE..c * TILE + h) {
                dst.copy_from_slice(l.column(c0 + c, i0, h));
            }
        }
        for c in 0..pw {
            let (done, rest) = buf.split_at_mut(c * TILE);
            let Some(target) = rest.get_mut(..TILE) else { continue };
            for (k, src) in done.as_chunks::<TILE>().0.iter().enumerate() {
                let lck = l.at(c0 + c, c0 + k);
                for (y, x) in target.iter_mut().zip(src) {
                    *y -= x * lck;
                }
            }
            let d = l.at(c0 + c, c0 + c);
            for y in target.iter_mut() {
                *y /= d;
            }
        }
        buf
    };
    if (m - c1).saturating_mul(pw).saturating_mul(pw) >= PARALLEL_WORK { parallel::map(tiles, tile) } else { (0..tiles).map(tile).collect() }
}

/// The lower triangle of the matrix in postorder, as the pattern: column j holds A(i, j) for
/// i ≥ j, rows sorted. It belongs to the symbolic analysis, so one analysis serves every matrix
/// with this pattern (the values come from [`Symbolic::numeric`]).
pub(crate) struct Pattern {
    ptr: Vec<usize>,
    idx: Vec<usize>,
    /// For each entry of the upper columns: its position in `idx`, and its (row, column) in
    /// postorder.
    slot: Vec<usize>,
    coords: Vec<(usize, usize)>,
    /// The upper columns' pattern, which a matrix given to [`Symbolic::numeric`] must have.
    upper_ptr: Vec<usize>,
    upper_idx: Vec<usize>,
}

impl Pattern {
    fn new<T>(a: &UpperColumns<T>, inverse: &[usize]) -> Pattern {
        let n = a.n;
        let new = |i: usize| inverse.get(i).copied().unwrap_or(0);
        let mut ptr = vec![0usize; n + 1];
        for k in 0..n {
            for &i in a.column(k).0 {
                if let Some(c) = ptr.get_mut(new(i).min(new(k)) + 1) {
                    *c += 1;
                }
            }
        }
        for j in 0..n {
            let before = ptr.get(j).copied().unwrap_or(0);
            if let Some(c) = ptr.get_mut(j + 1) {
                *c += before;
            }
        }
        // (row, upper entry) by column, then sorted by row.
        let mut entries = vec![(0usize, 0usize); ptr.last().copied().unwrap_or(0)];
        let mut next = ptr.clone();
        let mut coords = vec![(0usize, 0usize); a.idx.len()];
        for k in 0..n {
            let first = a.ptr.get(k).copied().unwrap_or(0);
            for (t, &i) in a.column(k).0.iter().enumerate() {
                let (r, c) = (new(i).max(new(k)), new(i).min(new(k)));
                if let Some(x) = coords.get_mut(first + t) {
                    *x = (r, c);
                }
                if let Some(slot) = next.get_mut(c) {
                    if let Some(p) = entries.get_mut(*slot) {
                        *p = (r, first + t);
                    }
                    *slot += 1;
                }
            }
        }
        // Every column's rows in order: columns by the thousand, in parallel.
        let mut pieces: Vec<(std::ops::Range<usize>, &mut [(usize, usize)])> = Vec::new();
        let mut rest = entries.as_mut_slice();
        for columns in parallel::blocks(n, SORTED) {
            let (s, e) = (ptr.get(columns.start).copied().unwrap_or(0), ptr.get(columns.end).copied().unwrap_or(0));
            let entries = e.saturating_sub(s).min(rest.len());
            let (piece, tail) = std::mem::take(&mut rest).split_at_mut(entries);
            pieces.push((columns, piece));
            rest = tail;
        }
        parallel::for_each_mut(&mut pieces, |_, (columns, piece)| {
            let mut rest = std::mem::take(piece);
            for j in columns.clone() {
                let (s, e) = (ptr.get(j).copied().unwrap_or(0), ptr.get(j + 1).copied().unwrap_or(0));
                let len = e.saturating_sub(s).min(rest.len());
                let (column, tail) = std::mem::take(&mut rest).split_at_mut(len);
                column.sort_by_key(|p| p.0);
                rest = tail;
            }
        });
        drop(pieces);
        let mut slot = vec![0usize; a.idx.len()];
        for (pos, &(_, e)) in entries.iter().enumerate() {
            if let Some(x) = slot.get_mut(e) {
                *x = pos;
            }
        }
        let idx = entries.into_iter().map(|p| p.0).collect();
        Pattern { ptr, idx, slot, coords, upper_ptr: a.ptr.clone(), upper_idx: a.idx.clone() }
    }

    /// Positions of column j in `idx`.
    fn range(&self, j: usize) -> std::ops::Range<usize> {
        self.ptr.get(j).copied().unwrap_or(0)..self.ptr.get(j + 1).copied().unwrap_or(0)
    }

    /// The rows of column j, sorted.
    fn rows(&self, j: usize) -> &[usize] {
        self.idx.get(self.range(j)).unwrap_or_default()
    }
}

/// The values of the matrix in postorder, on a [`Pattern`]: entries, diagonal and the largest
/// magnitude of each row (= column) of the whole symmetric matrix.
pub(crate) struct Lower<T> {
    val: Vec<T>,
    diag: Vec<T>,
    pub(crate) scale: Vec<f64>,
}

/// What a supernode's factorization reads: the matrix, the structure and the updates each
/// supernode receives.
pub(crate) struct Context<'a, T> {
    pub(crate) a: &'a Lower<T>,
    pattern: &'a Pattern,
    pub(crate) s: &'a Structure,
    updates: &'a [Vec<Update>],
    /// Entries of update products computed and held at once (always one update's; 0 for one
    /// update at a time): the result does not depend on it.
    batch: usize,
}

/// What the numeric factorization of one kind keeps per supernode.
pub(crate) trait Supernode<T>: Send + Sync {
    /// The supernode's values: its lower trapezoid by columns.
    fn values(&self) -> &[T];
    /// The pivots of D (symmetric indefinite factors), `None` for Cholesky.
    fn pivots(&self) -> Option<&[Pivot]>;
    /// Local pivot position to symbolic column within this supernode; identity for Cholesky.
    #[inline]
    fn order(&self) -> Option<&[usize]> {
        None
    }
}

impl<T: Scalar> Supernode<T> for Vec<T> {
    #[inline]
    fn values(&self) -> &[T] {
        self
    }
    #[inline]
    fn pivots(&self) -> Option<&[Pivot]> {
        None
    }
}

/// Shared triangular solve, with Cholesky's diagonal or LDLᵀ's unit L and block diagonal D: the
/// group of one of [`solve_group`].
pub(crate) fn solve_supernodes<T: Scalar, S: Supernode<T>>(n: usize, perm: &[usize], s: &Structure, blocks: &[S], b: &mut [T]) -> Result<()> {
    if b.len() != n {
        return Err(Error::Internal("right-hand side length".into()));
    }
    solve_group::<T, S, 1>(perm, s, blocks, &mut [b])
}

/// The most right-hand sides [`solve_supernodes_many`] solves together.
const GROUP: usize = 6;

/// [`solve_supernodes`] for several right-hand sides at once, the factor read once for a group
/// of up to [`GROUP`] (a triangular solve is bound by reading the factor): every group is solved
/// by [`solve_group`], whose operations on each right-hand side do not depend on the group size,
/// so each is the same bit for bit as solved alone.
pub(crate) fn solve_supernodes_many<T: Scalar, S: Supernode<T>>(
    n: usize,
    perm: &[usize],
    s: &Structure,
    blocks: &[S],
    bs: &mut [&mut [T]],
) -> Result<()> {
    if bs.iter().any(|b| b.len() != n) {
        return Err(Error::Internal("right-hand side length".into()));
    }
    for group in bs.chunks_mut(GROUP) {
        match group.len() {
            1 => solve_group::<T, S, 1>(perm, s, blocks, group)?,
            2 => solve_group::<T, S, 2>(perm, s, blocks, group)?,
            3 => solve_group::<T, S, 3>(perm, s, blocks, group)?,
            4 => solve_group::<T, S, 4>(perm, s, blocks, group)?,
            5 => solve_group::<T, S, 5>(perm, s, blocks, group)?,
            _ => solve_group::<T, S, GROUP>(perm, s, blocks, group)?,
        }
    }
    Ok(())
}

/// The supernodal triangular solve for `K` right-hand sides (`bs`, each of the factor's size),
/// interleaved as `x[i][j]` for unknown i of right-hand side j so the factor is read once for
/// them (`K` a const so the inner loops stay in registers). Each right-hand side goes through
/// the same operations in the same order whatever `K`, so it is the same bit for bit in any
/// group; [`solve_supernodes`] is the group of one.
fn solve_group<T: Scalar, S: Supernode<T>, const K: usize>(perm: &[usize], s: &Structure, blocks: &[S], bs: &mut [&mut [T]]) -> Result<()> {
    let mut x: Vec<[T; K]> = perm.iter().map(|&p| std::array::from_fn(|j| bs.get(j).and_then(|b| b.get(p)).copied().unwrap_or(T::ZERO))).collect();
    let mut scratch: Vec<[T; K]> = Vec::new();
    // L z = P b, then D⁻¹, by supernodes; the supernode's own unknowns are left in pivot
    // order for the backward pass.
    for (k, blk) in blocks.iter().enumerate() {
        let rows = s.rows(k);
        let (m, f, w) = (rows.len(), s.cols(k).start, s.cols(k).len());
        let t = Panel { m, data: blk.values() };
        let (own, tail) = x.get_mut(f..).and_then(|v| v.split_at_mut_checked(w)).ok_or_else(|| Error::Internal("solve supernode range".into()))?;
        let pivots = blk.pivots();
        let order = blk.order();
        scratch.clear();
        let y = if let Some(order) = order {
            scratch.extend(order.iter().map(|&c| own.get(c).copied().unwrap_or([T::ZERO; K])));
            scratch.as_mut_slice()
        } else {
            &mut *own
        };
        for q in 0..w {
            let end = q + if pivots.and_then(|p| p.get(q)) == Some(&Pivot::First) { 2 } else { 1 };
            let mut yq = y.get(q).copied().unwrap_or([T::ZERO; K]);
            if pivots.is_none() {
                let d = t.data.get(offset(m, q)).copied().unwrap_or(T::ONE);
                for v in &mut yq {
                    *v /= d;
                }
                if let Some(v) = y.get_mut(q) {
                    *v = yq;
                }
            }
            for (v, l) in y.get_mut(end..w).unwrap_or_default().iter_mut().zip(t.column(q, end, w - end)) {
                for j in 0..K {
                    v[j] -= *l * yq[j];
                }
            }
            for (&r, l) in rows.get(w..).unwrap_or_default().iter().zip(t.column(q, w, m - w)) {
                if let Some(v) = tail.get_mut(r.wrapping_sub(f + w)) {
                    for j in 0..K {
                        v[j] -= *l * yq[j];
                    }
                }
            }
        }
        if pivots.is_some() {
            let mut c = 0;
            while c < w {
                if pivots.and_then(|p| p.get(c)) == Some(&Pivot::First) {
                    let (d11, d21, d22) = (t.at(c, c), t.at(c + 1, c), t.at(c + 1, c + 1));
                    let det = d11 * d22 - d21 * d21;
                    let (p, q) = (y.get(c).copied().unwrap_or([T::ZERO; K]), y.get(c + 1).copied().unwrap_or([T::ZERO; K]));
                    if let Some(v) = y.get_mut(c) {
                        *v = std::array::from_fn(|j| (d22 * p[j] - d21 * q[j]) / det);
                    }
                    if let Some(v) = y.get_mut(c + 1) {
                        *v = std::array::from_fn(|j| (d11 * q[j] - d21 * p[j]) / det);
                    }
                    c += 2;
                } else {
                    let d = t.at(c, c);
                    if let Some(v) = y.get_mut(c) {
                        for e in v.iter_mut() {
                            *e /= d;
                        }
                    }
                    c += 1;
                }
            }
        }
        if order.is_some() {
            own.copy_from_slice(&scratch);
        }
    }
    // Lᵀ x = z, supernodes in reverse; each scatters its unknowns back from pivot order.
    for (k, blk) in blocks.iter().enumerate().rev() {
        let rows = s.rows(k);
        let (m, f, w) = (rows.len(), s.cols(k).start, s.cols(k).len());
        let t = Panel { m, data: blk.values() };
        let (own, tail) = x.get_mut(f..).and_then(|v| v.split_at_mut_checked(w)).ok_or_else(|| Error::Internal("solve supernode range".into()))?;
        let pivots = blk.pivots();
        let order = blk.order();
        scratch.clear();
        let y = if order.is_some() {
            scratch.extend_from_slice(own);
            scratch.as_mut_slice()
        } else {
            &mut *own
        };
        for c in (0..w).rev() {
            // Reverse pivot groups, keeping ascending columns within each 2 × 2 group.
            let (q, end) = match pivots.and_then(|p| p.get(c)) {
                Some(Pivot::Second) if c > 0 => (c - 1, c + 1),
                Some(Pivot::First) => (c + 1, c + 2),
                _ => (c, c + 1),
            };
            let mut sum = y.get(q).copied().unwrap_or([T::ZERO; K]);
            for (v, l) in y.get(end..w).unwrap_or_default().iter().zip(t.column(q, end, w - end)) {
                for j in 0..K {
                    sum[j] -= *l * v[j];
                }
            }
            for (&r, l) in rows.get(w..).unwrap_or_default().iter().zip(t.column(q, w, m - w)) {
                let v = tail.get(r.wrapping_sub(f + w)).copied().unwrap_or([T::ZERO; K]);
                for j in 0..K {
                    sum[j] -= *l * v[j];
                }
            }
            if pivots.is_none() {
                let d = t.data.get(offset(m, q)).copied().unwrap_or(T::ONE);
                for e in &mut sum {
                    *e /= d;
                }
            }
            if let Some(v) = y.get_mut(q) {
                *v = sum;
            }
        }
        if let Some(order) = order {
            for (pos, &c) in order.iter().enumerate() {
                if let (Some(v), Some(src)) = (own.get_mut(c), scratch.get(pos)) {
                    *v = *src;
                }
            }
        }
    }
    for (&p, v) in perm.iter().zip(&x) {
        for (j, b) in bs.iter_mut().enumerate() {
            if let (Some(t), Some(e)) = (b.get_mut(p), v.get(j)) {
                *t = *e;
            }
        }
    }
    Ok(())
}

fn internal(what: &str) -> FactorError {
    FactorError::Internal(format!("supernodal factorization: {what}"))
}

impl<T: Scalar> Context<'_, T> {
    /// Supernode `j` assembled into `own`: its columns of A minus the update L_K Y_Kᵀ of every
    /// descendant K that reaches it (Y = L, or L D), in supernode order; the descendants are
    /// `done[k - base]`.
    pub(crate) fn assemble<S: Supernode<T>>(&self, j: usize, done: &[S], base: usize, own: &mut [T]) -> std::result::Result<(), FactorError> {
        let rows = self.s.rows(j);
        let cols = self.s.cols(j);
        let (m, w, f) = (rows.len(), cols.len(), cols.start);
        if own.len() != trapezoid(m, w) {
            return Err(internal("supernode size"));
        }
        own.fill(T::ZERO);
        // The columns of A.
        for c in 0..w {
            let range = self.pattern.range(f + c);
            let (ai, av) = (self.pattern.idx.get(range.clone()).unwrap_or_default(), self.a.val.get(range).unwrap_or_default());
            for (r, v) in ai.iter().zip(av) {
                let at = rows.binary_search(r).map_err(|_| internal("an entry of A outside the structure"))?;
                if at < c {
                    return Err(internal("an entry above the diagonal"));
                }
                if let Some(x) = own.get_mut(offset(m, c) + at - c) {
                    *x = *v;
                }
            }
        }
        // The descendants' updates, subtracted in supernode order. Their products are computed
        // several at a time, as many as hold `self.batch` entries together: each is a sum over
        // one descendant's own columns, the same whichever thread computes it and whenever.
        let list = self.updates.get(j).map(Vec::as_slice).unwrap_or_default();
        // An update's product by tiles, and where its rows are in J's structure.
        let product = |u: &Update| -> std::result::Result<(Vec<Vec<T>>, Vec<usize>), FactorError> {
            let done_k = done.get(u.k.wrapping_sub(base)).ok_or_else(|| internal("an update from outside the subtree"))?;
            let (kr, kw) = (self.s.rows(u.k), self.s.cols(u.k).len());
            let below = kr.get(u.p1..).unwrap_or_default();
            let (mu, wu) = (below.len(), u.p2 - u.p1);
            // Positions of K's rows in J's structure (both sorted).
            let mut relative = Vec::new();
            relative.try_reserve_exact(mu).map_err(|_| FactorError::OutOfMemory { entries: mu })?;
            let mut at = 0;
            for r in below {
                while rows.get(at).is_some_and(|x| x < r) {
                    at += 1;
                }
                if rows.get(at) != Some(r) {
                    return Err(internal("an update row outside the structure"));
                }
                relative.push(at);
            }
            let tiles = products(&Panel { m: kr.len(), data: done_k.values() }, 0..kw, u.p1, mu, wu, done_k.pivots())?;
            Ok((tiles, relative))
        };
        let mut take = |u: &Update, (tiles, relative): (Vec<Vec<T>>, Vec<usize>)| {
            subtract(own, m, &tiles, relative.len(), u.p2 - u.p1, |i| relative.get(i).copied().unwrap_or(0))
        };
        let size = |u: &Update| self.s.rows(u.k).len().saturating_sub(u.p1).saturating_mul(u.p2 - u.p1);
        // What a product holds while it waits: its whole tiles, far more than its entries when
        // the update has few rows.
        let held =
            |i: usize| list.get(i).map_or(0, |u| product_held(self.s.rows(u.k).len().saturating_sub(u.p1), u.p2 - u.p1, self.s.cols(u.k).len()));
        let mut from = 0;
        while from < list.len() {
            let to = batch_end(from, list.len(), self.batch, held);
            let several = list.get(from..to).unwrap_or_default();
            // Little work is done here, by the thread that has it.
            let work = several.iter().fold(0usize, |sum, u| sum.saturating_add(size(u).saturating_mul(self.s.cols(u.k).len())));
            if several.len() > 1 && work >= PARALLEL_WORK {
                #[cfg(test)]
                count_run(&PARALLEL_BATCHES);
                let found = parallel::map(several.len(), |i| several.get(i).map_or_else(|| Err(internal("an update is missing")), product));
                for (u, result) in several.iter().zip(found) {
                    take(u, result?)?;
                }
            } else {
                // One after another: each product is subtracted while it is in the cache.
                for u in several {
                    take(u, product(u)?)?;
                }
            }
            from = to;
        }
        Ok(())
    }
}

/// Cholesky's numeric factorization of a supernode (real: the diagonal is a square root).
impl Context<'_, f64> {
    /// Factor supernode `j` into `own`; its descendants' values are `done[k - base]`. Fails with
    /// the first column (postorder) whose pivot is not positive.
    fn supernode(&self, j: usize, done: &[Vec<f64>], base: usize, own: &mut [f64]) -> std::result::Result<(), FactorError> {
        self.assemble(j, done, base, own)?;
        let rows = self.s.rows(j);
        let cols = self.s.cols(j);
        let (m, w, f) = (rows.len(), cols.len(), cols.start);
        // Dense factorization by panels.
        for c0 in (0..w).step_by(PANEL) {
            let c1 = (c0 + PANEL).min(w);
            let pw = c1 - c0;
            if c0 > 0 {
                // The panel minus its products with the columns before it.
                let tiles = products(&Panel { m, data: own }, 0..c0, c0, m - c0, pw, None)?;
                subtract(own, m, &tiles, m - c0, pw, |i| c0 + i)?;
            }
            // The diagonal block, column by column.
            for c in c0..c1 {
                let dst = offset(m, c);
                for k in c0..c {
                    let src = offset(m, k) + c - k;
                    let lck = own.get(src).copied().unwrap_or(0.0);
                    for r in 0..c1 - c {
                        let x = own.get(src + r).copied().unwrap_or(0.0);
                        if let Some(y) = own.get_mut(dst + r) {
                            *y -= x * lck;
                        }
                    }
                }
                let d = own.get(dst).copied().unwrap_or(0.0);
                let diag = self.a.diag.get(f + c).copied().unwrap_or(0.0);
                if !(d > PIVOT_TOLERANCE * diag.abs()) || !d.is_finite() {
                    return Err(FactorError::NotPositiveDefinite { column: f + c });
                }
                let d = d.sqrt();
                if let Some(x) = own.get_mut(dst) {
                    *x = d;
                }
                for x in own.get_mut(dst + 1..dst + c1 - c).unwrap_or_default() {
                    *x /= d;
                }
            }
            // The rows below the panel, by tiles.
            if c1 < m {
                let solved = solve_below(&Panel { m, data: own }, c0, c1);
                for (t, tile) in solved.iter().enumerate() {
                    let i0 = c1 + t * TILE;
                    let h = TILE.min(m - i0);
                    for c in 0..pw {
                        let start = offset(m, c0 + c) + i0 - (c0 + c);
                        if let (Some(dst), Some(src)) = (own.get_mut(start..start + h), tile.get(c * TILE..c * TILE + h)) {
                            dst.copy_from_slice(src);
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

/// The symbolic factorization shared by the Cholesky and the symmetric indefinite (LDLᵀ,
/// [`crate::ldlt`]) factors: the postorder, the supernodes and their row structures, the updates
/// each supernode receives, the matrix in that order, and the subtree tasks of the numeric
/// phase.
pub(crate) struct Symbolic {
    pub(crate) n: usize,
    /// `perm[k]`: the original column that is column k of the factor.
    pub(crate) perm: Vec<usize>,
    pub(crate) structure: Structure,
    pattern: Pattern,
    updates: Vec<Vec<Update>>,
    /// Subtrees factored as parallel tasks, and the supernodes above them, in order.
    tasks: Vec<std::ops::Range<usize>>,
    top: Vec<usize>,
    /// Entries of L.
    pub(crate) entries: usize,
}

impl Symbolic {
    /// The structure of the factor of `a`, refused before any numeric memory is taken when the
    /// factor would hold more than `max_entries` entries.
    pub(crate) fn new<T>(a: &UpperColumns<T>, max_entries: usize) -> std::result::Result<Symbolic, FactorError> {
        let n = a.n;
        let internal = |what: &str| FactorError::Internal(format!("supernodal structure: {what}"));
        let (parent0, counts0) = symbolic(a);
        let total: usize = counts0.iter().sum();
        if total > max_entries {
            return Err(FactorError::TooLarge { entries: total, limit: max_entries });
        }
        // Postorder: the same tree and counts, renumbered.
        let perm = postorder(&parent0);
        if perm.len() != n {
            return Err(internal("postorder"));
        }
        let mut inverse = vec![0usize; n];
        for (k, &j) in perm.iter().enumerate() {
            if let Some(x) = inverse.get_mut(j) {
                *x = k;
            }
        }
        let parent: Vec<usize> =
            perm.iter().map(|&j| parent0.get(j).copied().filter(|p| *p != NONE).and_then(|p| inverse.get(p).copied()).unwrap_or(NONE)).collect();
        let counts: Vec<usize> = perm.iter().map(|&j| counts0.get(j).copied().unwrap_or(1)).collect();
        let pattern = Pattern::new(a, &inverse);

        // Fundamental supernodes: column j joins column j − 1's supernode when it is j − 1's
        // parent, j − 1 is its only child, and their structures nest.
        let mut children = vec![0usize; n];
        for &p in &parent {
            if let Some(c) = children.get_mut(p) {
                *c += 1;
            }
        }
        let mut first = vec![0usize];
        for j in 1..n {
            let joins = parent.get(j - 1) == Some(&j) && children.get(j) == Some(&1) && counts.get(j - 1).copied() == counts.get(j).map(|c| c + 1);
            if !joins {
                first.push(j);
            }
        }
        if n > 0 {
            first.push(n);
        }
        let ns = first.len().saturating_sub(1);
        let mut snode = vec![0usize; n];
        for s in 0..ns {
            for j in first.get(s).copied().unwrap_or(0)..first.get(s + 1).copied().unwrap_or(0) {
                if let Some(x) = snode.get_mut(j) {
                    *x = s;
                }
            }
        }
        // The supernodal tree and the row structures: a supernode's rows are its columns, the
        // rows of A below them and its children's rows past their own columns.
        let sparent: Vec<usize> = (0..ns)
            .map(|s| {
                let last = first.get(s + 1).copied().unwrap_or(1).saturating_sub(1);
                parent.get(last).copied().filter(|p| *p != NONE).and_then(|p| snode.get(p).copied()).unwrap_or(NONE)
            })
            .collect();
        let mut kids: Vec<Vec<usize>> = vec![Vec::new(); ns];
        for (s, &p) in sparent.iter().enumerate() {
            if let Some(k) = kids.get_mut(p) {
                k.push(s);
            }
        }
        let mut rptr = vec![0usize];
        let mut rows: Vec<usize> = Vec::new();
        let mut mark = vec![NONE; n];
        let mut set = Vec::new();
        for s in 0..ns {
            let (f, l) = (first.get(s).copied().unwrap_or(0), first.get(s + 1).copied().unwrap_or(0));
            set.clear();
            let mut add = |r: usize, set: &mut Vec<usize>| {
                if let Some(x) = mark.get_mut(r)
                    && *x != s
                {
                    *x = s;
                    set.push(r);
                }
            };
            for j in f..l {
                add(j, &mut set);
                for &r in pattern.rows(j) {
                    add(r, &mut set);
                }
            }
            for &c in kids.get(s).map(Vec::as_slice).unwrap_or_default() {
                let (cs, ce) = (rptr.get(c).copied().unwrap_or(0), rptr.get(c + 1).copied().unwrap_or(0));
                let cw = first.get(c + 1).copied().unwrap_or(0) - first.get(c).copied().unwrap_or(0);
                for &r in rows.get(cs + cw..ce).unwrap_or_default() {
                    add(r, &mut set);
                }
            }
            set.sort_unstable();
            if set.len() != counts.get(f).copied().unwrap_or(0) || set.first() != Some(&f) {
                return Err(internal("a supernode's rows differ from its column count"));
            }
            rows.extend_from_slice(&set);
            rptr.push(rows.len());
        }
        let structure = Structure { first, rptr, rows };

        // The updates each supernode receives, from its descendants in increasing order.
        let mut updates: Vec<Vec<Update>> = vec![Vec::new(); ns];
        for k in 0..ns {
            let kr = structure.rows(k);
            let mut p = structure.cols(k).len();
            while let Some(target) = kr.get(p).and_then(|r| snode.get(*r)).copied() {
                let end = structure.cols(target).end;
                let mut q = p;
                while kr.get(q).is_some_and(|r| *r < end) {
                    q += 1;
                }
                if let Some(list) = updates.get_mut(target) {
                    list.push(Update { k, p1: p, p2: q });
                }
                p = q;
            }
        }

        // Tasks: subtrees (contiguous ranges of supernodes in postorder) of at most a share of the
        // work each; the supernodes above them are factored afterwards, in order.
        let mut subtree: Vec<usize> = (0..ns)
            .map(|s| {
                let (m, w) = (structure.rows(s).len(), structure.cols(s).len());
                (0..w).map(|c| (m - c).saturating_mul(m - c)).fold(0usize, usize::saturating_add)
            })
            .collect();
        let mut start: Vec<usize> = (0..ns).collect();
        for s in 0..ns {
            if let Some(&p) = sparent.get(s)
                && p != NONE
            {
                let (ws, ss) = (subtree.get(s).copied().unwrap_or(0), start.get(s).copied().unwrap_or(s));
                if let Some(x) = subtree.get_mut(p) {
                    *x = x.saturating_add(ws);
                }
                if let Some(x) = start.get_mut(p) {
                    *x = (*x).min(ss);
                }
            }
        }
        let all = (0..ns).filter(|s| sparent.get(*s) == Some(&NONE)).filter_map(|s| subtree.get(s).copied()).fold(0, usize::saturating_add);
        let share = (all / SUBTREE_SHARE).max(PARALLEL_WORK);
        let fits = |s: usize| subtree.get(s).is_some_and(|w| *w <= share);
        let mut tasks: Vec<std::ops::Range<usize>> = Vec::new();
        let mut top: Vec<usize> = Vec::new();
        let mut s = 0;
        while s < ns {
            // The largest fitting subtree whose first supernode is s.
            let mut root = NONE;
            let mut r = s;
            while r != NONE && start.get(r) == Some(&s) && fits(r) {
                root = r;
                r = sparent.get(r).copied().unwrap_or(NONE);
            }
            if root == NONE {
                top.push(s);
                s += 1;
            } else {
                tasks.push(s..root + 1);
                s = root + 1;
            }
        }

        Ok(Symbolic { n, perm, structure, pattern, updates, tasks, top, entries: total })
    }

    /// Supernodes.
    pub(crate) fn supernodes(&self) -> usize {
        self.structure.first.len().saturating_sub(1)
    }

    /// The original column of factor column `column`.
    pub(crate) fn original(&self, column: usize) -> usize {
        self.perm.get(column).copied().unwrap_or(column)
    }

    /// The values of `a` in the analysed order. `a` must have the pattern the analysis was made
    /// from.
    pub(crate) fn numeric<T: Scalar>(&self, a: &UpperColumns<T>) -> std::result::Result<Lower<T>, FactorError> {
        let p = &self.pattern;
        if a.ptr != p.upper_ptr || a.idx != p.upper_idx || a.val.len() != p.slot.len() {
            return Err(internal("the matrix's pattern differs from the analysed one"));
        }
        let mut val = vec![T::ZERO; p.idx.len()];
        let mut diag = vec![T::ZERO; self.n];
        let mut scale = vec![0.0f64; self.n];
        for (e, (&v, &(r, c))) in a.val.iter().zip(&p.coords).enumerate() {
            if let Some(x) = p.slot.get(e).and_then(|&at| val.get_mut(at)) {
                *x = v;
            }
            if r == c
                && let Some(d) = diag.get_mut(c)
            {
                *d = v;
            }
            for x in [r, c] {
                if let Some(s) = scale.get_mut(x) {
                    *s = s.max(v.modulus());
                }
            }
        }
        Ok(Lower { val, diag, scale })
    }

    /// Zeroed memory for every supernode's trapezoid, taken without aborting.
    pub(crate) fn allocate<T: Scalar>(&self) -> std::result::Result<Vec<Vec<T>>, FactorError> {
        let ns = self.supernodes();
        let mut values: Vec<Vec<T>> = Vec::new();
        values.try_reserve_exact(ns).map_err(|_| FactorError::OutOfMemory { entries: self.entries })?;
        values.resize_with(ns, Vec::new);
        // Each supernode's memory is taken and zeroed by a task: the system hands it out page
        // by page as it is first written, which is most of the time this takes.
        // One that is refused stays empty.
        parallel::for_each_mut(&mut values, |s, v| {
            if v.try_reserve_exact(self.structure.size(s)).is_ok() {
                v.resize(self.structure.size(s), T::ZERO);
            }
        });
        if values.iter().enumerate().any(|(s, v)| v.len() != self.structure.size(s)) {
            return Err(FactorError::OutOfMemory { entries: self.entries });
        }
        Ok(values)
    }

    /// Run `supernode(context, j, done, base, own)` over every supernode, children before
    /// parents: the subtree tasks in parallel, each through its supernodes in order, then the
    /// supernodes above them in order. A numeric failure is the first failing column in
    /// postorder (the one a pass in order would meet first, whichever thread meets it), named by
    /// its original column.
    pub(crate) fn factor<T: Scalar, S: Supernode<T>>(
        &self,
        a: &Lower<T>,
        values: &mut [S],
        supernode: impl Fn(&Context<T>, usize, &[S], usize, &mut S) -> std::result::Result<(), FactorError> + Sync,
    ) -> std::result::Result<(), FactorError> {
        // A supernode above the tasks has the threads to itself and computes the products of
        // its updates in batches of [`BATCH_BYTES`]. Inside a task the other threads have
        // subtrees of their own, and the products are computed and subtracted one at a time: no
        // task holds a batch, so the batches take [`BATCH_BYTES`] in all. One thread has nothing
        // to compute at the same time: it subtracts each product while it is in the cache.
        let batch = if parallel::current_threads() > 1 { BATCH_BYTES / std::mem::size_of::<T>().max(1) } else { 0 };
        let context = Context { a, pattern: &self.pattern, s: &self.structure, updates: &self.updates, batch };
        let within = Context { batch: 0, ..context };
        // The workspace of the dense kernels is asked for without aborting; what is missing is
        // reported as the factorization's.
        let whole = |e: FactorError| match e {
            FactorError::OutOfMemory { .. } => FactorError::OutOfMemory { entries: self.entries },
            e => e,
        };
        // The tasks run in parallel, each through its supernodes in order.
        let mut pieces: Vec<(std::ops::Range<usize>, &mut [S], Option<FactorError>)> = Vec::with_capacity(self.tasks.len());
        let mut rest: &mut [S] = values;
        let mut at = 0;
        for range in &self.tasks {
            let (_, tail) = std::mem::take(&mut rest).split_at_mut(range.start - at);
            let (piece, tail) = tail.split_at_mut(range.len());
            pieces.push((range.clone(), piece, None));
            rest = tail;
            at = range.end;
        }
        let broken = std::sync::Mutex::new(None::<FactorError>);
        // The pool's threads do not report: they ask the caller's progress whether to stop.
        let progress = fieldcraft_model::progress::current();
        let cancelled = || progress.as_ref().is_some_and(|p| p.is_cancelled());
        parallel::for_each_mut(&mut pieces, |_, (range, piece, failed)| {
            for j in range.clone() {
                if cancelled() {
                    if let Ok(mut b) = broken.lock() {
                        b.get_or_insert(FactorError::Cancelled);
                    }
                    break;
                }
                let (done, own) = piece.split_at_mut(j - range.start);
                let Some(own) = own.first_mut() else { break };
                match supernode(&within, j, done, range.start, own) {
                    Ok(()) => {}
                    Err(e) if e.column().is_some() => {
                        *failed = Some(e);
                        break;
                    }
                    Err(e) => {
                        if let Ok(mut b) = broken.lock() {
                            b.get_or_insert(e);
                        }
                        break;
                    }
                }
            }
        });
        if let Some(e) = broken.into_inner().unwrap_or_else(std::sync::PoisonError::into_inner) {
            return Err(whole(e));
        }
        // The first failing column in postorder is the one a pass in order would meet first:
        // the supernodes above the tasks run up to it.
        let earliest = pieces.iter_mut().filter_map(|p| p.2.take()).min_by_key(|e| e.column());
        drop(pieces);
        let named = |e: FactorError| match e.column() {
            Some(c) => e.at(self.original(c)),
            None => e,
        };
        for &j in &self.top {
            if cancelled() {
                return Err(FactorError::Cancelled);
            }
            if earliest.as_ref().and_then(FactorError::column).is_some_and(|c| self.structure.cols(j).start > c) {
                break;
            }
            let (done, own) = values.split_at_mut(j);
            let Some(own) = own.first_mut() else { break };
            supernode(&context, j, done, 0, own).map_err(|e| whole(named(e)))?;
        }
        match earliest {
            Some(e) => Err(named(e)),
            None => Ok(()),
        }
    }
}

/// A Cholesky factor: L in supernodes, for the matrix with its columns in postorder.
#[derive(Debug, Clone)]
pub struct Factor {
    pub n: usize,
    /// `perm[k]`: the original column that is column k of the factor.
    perm: Vec<usize>,
    structure: Structure,
    /// The values of each supernode (a lower trapezoid by columns).
    values: Vec<Vec<f64>>,
    entries: usize,
}

/// What the Cholesky factorization of a matrix takes ([`work`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Work {
    /// Entries in L.
    pub entries: usize,
    /// The multiplications that form L: a column with c entries is scaled and then taken off
    /// the columns of its c − 1 rows below the diagonal, one product for every entry of those
    /// columns it reaches, c (c − 1) / 2 in all.
    pub multiplications: f64,
}

/// The size of the Cholesky factor of `a` and the work of forming it, counted from the
/// structure alone: nothing is factored and no memory is taken for the factor, so the count is
/// there for a matrix whose factor would not fit as well. For a caller that weighs the
/// factorization against another way to solve the system.
pub fn work<T>(a: &UpperColumns<T>) -> Work {
    let (_, counts) = symbolic(a);
    Work {
        entries: counts.iter().fold(0usize, |sum, count| sum.saturating_add(*count)),
        multiplications: counts.iter().map(|count| *count as f64 * count.saturating_sub(1) as f64 / 2.0).sum(),
    }
}

/// The structure of the Cholesky factor of a matrix, with none of its numbers yet
/// ([`Factor::plan`]): how many entries the factor will hold is known, and no memory is taken
/// for them. A caller that has another way to solve a system whose factor does not fit learns
/// so here, and one that goes on can first free what the factorization does not read.
pub struct Plan<'a> {
    symbolic: Symbolic,
    matrix: &'a UpperColumns,
}

impl Plan<'_> {
    /// Entries in L.
    pub fn entries(&self) -> usize {
        self.symbolic.entries
    }

    /// The factor of the plan's matrix: [`Factor::new`] is a plan and this.
    pub fn factor(&self) -> std::result::Result<Factor, FactorError> {
        Factor::from_symbolic(&self.symbolic, self.matrix)
    }
}

impl Factor {
    pub fn new(a: &UpperColumns, max_entries: usize) -> std::result::Result<Factor, FactorError> {
        Factor::plan(a, max_entries)?.factor()
    }

    /// The first half of [`Factor::new`]: the structure of the factor of `a`, refused when it
    /// would hold more than `max_entries` entries.
    pub fn plan(a: &UpperColumns, max_entries: usize) -> std::result::Result<Plan<'_>, FactorError> {
        Ok(Plan { symbolic: Symbolic::new(a, max_entries)?, matrix: a })
    }

    pub(crate) fn from_symbolic(symbolic: &Symbolic, a: &UpperColumns) -> std::result::Result<Factor, FactorError> {
        let lower = symbolic.numeric(a)?;
        let mut values = symbolic.allocate()?;
        symbolic.factor(&lower, &mut values, |context, j, done, base, own| context.supernode(j, done, base, own))?;
        Ok(Factor { n: symbolic.n, perm: symbolic.perm.clone(), structure: symbolic.structure.clone(), values, entries: symbolic.entries })
    }

    /// Entries in L.
    pub fn entries(&self) -> usize {
        self.entries
    }

    /// Solve A x = b in place.
    pub fn solve(&self, b: &mut [f64]) -> Result<()> {
        solve_supernodes(self.n, &self.perm, &self.structure, &self.values, b)
    }

    /// Solve A x = b in place for each of `bs`, reading the factor once: each the same bit for
    /// bit as [`Factor::solve`].
    pub fn solve_many(&self, bs: &mut [&mut [f64]]) -> Result<()> {
        solve_supernodes_many(self.n, &self.perm, &self.structure, &self.values, bs)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ldlt::LdltFactor;
    use crate::sparse::Csr;
    use num_complex::Complex64;

    /// [`products`] one output column at a time, its sum over k in order: the reference the
    /// micro-tiles reorganise.
    fn products_by_columns(
        l: &Panel<'_, f64>,
        cols: std::ops::Range<usize>,
        p: usize,
        mu: usize,
        wu: usize,
        pivots: Option<&[Pivot]>,
    ) -> Vec<Vec<f64>> {
        let (k0, kw) = (cols.start, cols.len());
        let mut yt = vec![0.0; wu * kw];
        for k in 0..kw {
            for (c, y) in l.column(k0 + k, p, wu).iter().enumerate() {
                yt[c * kw + k] = *y;
            }
        }
        if let Some(pivots) = pivots {
            for row in yt.chunks_mut(kw.max(1)) {
                times_d(row, l, k0, pivots);
            }
        }
        (0..mu.div_ceil(TILE))
            .map(|t| {
                let i0 = t * TILE;
                let h = TILE.min(mu - i0);
                let mut x = vec![0.0; kw * TILE];
                for k in 0..kw {
                    x[k * TILE..k * TILE + h].copy_from_slice(l.column(k0 + k, p + i0, h));
                }
                let cols = wu.min(i0 + h);
                let mut out = vec![0.0; cols * TILE];
                for c in 0..cols {
                    let mut acc = [0.0f64; TILE];
                    for (xs, b) in x.as_chunks::<TILE>().0.iter().zip(&yt[c * kw..(c + 1) * kw]) {
                        for (a, xi) in acc.iter_mut().zip(xs) {
                            *a += xi * b;
                        }
                    }
                    out[c * TILE..(c + 1) * TILE].copy_from_slice(&acc);
                }
                out
            })
            .collect()
    }

    /// The micro-tiled products equal the column-at-a-time ones bit for bit: panels narrower and
    /// wider than a micro-tile, row counts across tile edges, with and without a block diagonal
    /// of 1 × 1 and 2 × 2 pivots.
    #[test]
    fn micro_tiled_products_are_the_column_sums_bit_for_bit() {
        let mut state = 11u64;
        let mut random = move || {
            state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            (state >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        for (m, w, k0, kw, p, mu, wu) in
            [(5, 3, 0, 3, 3, 2, 1), (40, 12, 0, 7, 7, 33, 5), (90, 20, 2, 9, 11, 79, 13), (200, 70, 0, 64, 64, 136, 6), (300, 90, 5, 30, 40, 260, 50)]
        {
            let data: Vec<f64> = (0..trapezoid(m, w)).map(|_| random()).collect();
            let l = Panel { m, data: &data };
            let pivots: Vec<Pivot> = (0..kw)
                .map(|k| {
                    [Pivot::One, Pivot::First, Pivot::Second][if k % 5 == 1 && k + 1 < kw {
                        1
                    } else if k % 5 == 2 {
                        2
                    } else {
                        0
                    }]
                })
                .collect();
            for piv in [None, Some(&pivots[..])] {
                let got = products(&l, k0..k0 + kw, p, mu, wu, piv).unwrap();
                let expected = products_by_columns(&l, k0..k0 + kw, p, mu, wu, piv);
                let bits = |t: &Vec<Vec<f64>>| t.iter().map(|v| v.iter().map(|x| x.to_bits()).collect::<Vec<u64>>()).collect::<Vec<_>>();
                assert_eq!(bits(&got), bits(&expected), "m {m}, cols {k0}..{}, p {p}, mu {mu}, wu {wu}, pivots {}", k0 + kw, piv.is_some());
            }
        }
    }

    fn dense_to_csr(a: &[Vec<f64>]) -> Csr {
        let n = a.len();
        let mut ptr = vec![0];
        let mut idx = Vec::new();
        let mut val = Vec::new();
        for row in a {
            for (j, v) in row.iter().enumerate() {
                if *v != 0.0 {
                    idx.push(j);
                    val.push(*v);
                }
            }
            ptr.push(idx.len());
        }
        Csr { n, ptr, idx, val }
    }

    fn check_solve(csr: &Csr, f: &Factor, tol: f64) {
        let n = csr.n;
        let x: Vec<f64> = (0..n).map(|i| (i as f64 * 0.37).sin()).collect();
        let mut b = vec![0.0; n];
        csr.mul(&x, &mut b);
        f.solve(&mut b).unwrap();
        let err = b.iter().zip(&x).map(|(p, q)| (p - q).abs()).fold(0.0, f64::max);
        assert!(err < tol, "{err}");
    }

    #[test]
    fn factor_and_solve_a_sparse_spd_matrix() {
        // A 2D Laplacian-like matrix on a 7 × 5 grid plus a diagonal shift: sparse with fill.
        let (w, h) = (7, 5);
        let n = w * h;
        let mut a = vec![vec![0.0; n]; n];
        for i in 0..w {
            for j in 0..h {
                let k = i * h + j;
                a[k][k] = 4.5;
                if i + 1 < w {
                    a[k][k + h] = -1.0;
                    a[k + h][k] = -1.0;
                }
                if j + 1 < h {
                    a[k][k + 1] = -1.0;
                    a[k + 1][k] = -1.0;
                }
            }
        }
        let csr = dense_to_csr(&a);
        let f = Factor::new(&UpperColumns::from_symmetric(&csr), usize::MAX).unwrap();
        check_solve(&csr, &f, 1e-13);
        // The cap is checked before the numeric factorization.
        assert!(matches!(Factor::new(&UpperColumns::from_symmetric(&csr), 10), Err(FactorError::TooLarge { .. })));
        // The plan alone says how large the factor is, and refuses one over the cap with that
        // size; the factor it leads to solves the system.
        let columns = UpperColumns::from_symmetric(&csr);
        let plan = Factor::plan(&columns, usize::MAX).unwrap();
        assert_eq!(plan.entries(), f.entries());
        check_solve(&csr, &plan.factor().unwrap(), 1e-13);
        let entries = f.entries();
        assert!(
            matches!(Factor::plan(&columns, entries - 1), Err(FactorError::TooLarge { entries: found, limit }) if found == entries && limit == entries - 1)
        );
        assert!(Factor::plan(&columns, entries).is_ok());
        // The work, counted without the factor: its entries, and for a column with c of them
        // c (c − 1) / 2 products. The columns are those of an elimination of the pattern in
        // the matrix's own order, which has the fill of any postorder of it.
        let mut pattern: Vec<Vec<bool>> = a.iter().map(|row| row.iter().map(|value| *value != 0.0).collect()).collect();
        let mut columns_of = Vec::new();
        for j in 0..n {
            let below: Vec<usize> = (j + 1..n).filter(|i| pattern[*i][j]).collect();
            for i in &below {
                for k in &below {
                    pattern[*i][*k] = true;
                }
            }
            columns_of.push(below.len() + 1);
        }
        let counted = work(&columns);
        assert_eq!(counted.entries, columns_of.iter().sum::<usize>());
        assert_eq!(counted.entries, entries);
        assert_eq!(counted.multiplications, columns_of.iter().map(|c| (c * (c - 1) / 2) as f64).sum::<f64>());
        assert!(counted.multiplications > entries as f64);
        // A singular matrix (a pure Laplacian has the constant vector in its null space).
        let mut sing = a.clone();
        for (k, row) in sing.iter_mut().enumerate() {
            let off: f64 = row.iter().enumerate().filter(|(j, _)| *j != k).map(|(_, v)| -v).sum();
            row[k] = off;
        }
        let e = Factor::new(&UpperColumns::from_symmetric(&dense_to_csr(&sing)), usize::MAX).unwrap_err();
        assert_eq!(e, FactorError::NotPositiveDefinite { column: n - 1 });
        // A cancelled command stops between supernodes, in Cholesky and LDLᵀ alike.
        let p = fieldcraft_model::progress::Progress::new();
        p.cancel();
        fieldcraft_model::progress::scoped(Some(p), || {
            let upper = UpperColumns::from_symmetric(&csr);
            assert_eq!(Factor::new(&upper, usize::MAX).unwrap_err(), FactorError::Cancelled);
            assert_eq!(crate::ldlt::LdltFactor::new(&upper, usize::MAX).unwrap_err(), FactorError::Cancelled);
        });
        // Empty and 1 × 1 matrices.
        let empty = Csr { n: 0, ptr: vec![0], idx: vec![], val: vec![] };
        let f = Factor::new(&UpperColumns::from_symmetric(&empty), 10).unwrap();
        assert_eq!(f.entries(), 0);
        f.solve(&mut []).unwrap();
        let f = Factor::new(&UpperColumns::from_symmetric(&dense_to_csr(&[vec![4.0]])), 10).unwrap();
        let mut b = [2.0];
        f.solve(&mut b).unwrap();
        assert_eq!(b, [0.5]);
    }

    /// Two 3D grids (3 coupled unknowns per point, in grid order) joined by a dense separator
    /// ordered last, as nested dissection orders them, and a separate 5 × 5 block: subtrees run
    /// as parallel tasks, the separator is a supernode of several panels whose kernels run in
    /// parallel tiles. The factor solves the system and is the same bit for bit on any number of
    /// threads.
    #[test]
    fn supernodes_panels_and_threads() {
        let (nx, ny, nz) = (8, 8, 6);
        let point = |i: usize, j: usize, k: usize| i + nx * (j + ny * k);
        let per = 3 * nx * ny * nz;
        let sep = 400;
        let n = 2 * per + sep + 5;
        let mut rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        let pair = |rows: &mut Vec<Vec<(usize, f64)>>, a: usize, b: usize, v: f64| {
            rows[a].push((b, v));
            rows[b].push((a, v));
        };
        for base in [0, per] {
            for k in 0..nz {
                for j in 0..ny {
                    for i in 0..nx {
                        let p = base + 3 * point(i, j, k);
                        for a in 0..3 {
                            rows[p + a].push((p + a, 7.0));
                            for b in a + 1..3 {
                                pair(&mut rows, p + a, p + b, 0.25);
                            }
                        }
                        let next = [
                            (i + 1 < nx).then(|| point(i + 1, j, k)),
                            (j + 1 < ny).then(|| point(i, j + 1, k)),
                            (k + 1 < nz).then(|| point(i, j, k + 1)),
                        ];
                        for q in next.into_iter().flatten() {
                            for a in 0..3 {
                                pair(&mut rows, p + a, base + 3 * q + a, -1.0);
                            }
                        }
                    }
                }
            }
        }
        let s0 = 2 * per;
        for a in 0..sep {
            rows[s0 + a].push((s0 + a, 20.0));
            for b in a + 1..sep {
                pair(&mut rows, s0 + a, s0 + b, 0.5 / (1.0 + (b - a) as f64).powi(2));
            }
            pair(&mut rows, s0 + a, (7 * a) % per, -0.1);
            pair(&mut rows, s0 + a, per + (11 * a) % per, -0.1);
        }
        let d0 = s0 + sep;
        for a in 0..5 {
            rows[d0 + a].push((d0 + a, 10.0));
            for b in a + 1..5 {
                pair(&mut rows, d0 + a, d0 + b, 1.0 / (1.0 + (a + b) as f64));
            }
        }
        let mut ptr = vec![0];
        let mut idx = Vec::new();
        let mut val = Vec::new();
        for row in &mut rows {
            row.sort_by_key(|e| e.0);
            for (c, v) in row.iter() {
                idx.push(*c);
                val.push(*v);
            }
            ptr.push(idx.len());
        }
        let csr = Csr { n, ptr, idx, val };
        let upper = UpperColumns::from_symmetric(&csr);
        let one = parallel::with_threads(1, || Factor::new(&upper, usize::MAX)).unwrap();
        let supernodes = one.structure.first.len() - 1;
        let widest = (0..supernodes).map(|s| one.structure.cols(s).len()).max().unwrap();
        assert!(widest > 2 * PANEL, "a supernode spans panels: {widest}");
        check_solve(&csr, &one, 1e-12);
        // Several right-hand sides at once: each the same bit for bit as solved alone.
        let rhs: Vec<Vec<f64>> = (0..5).map(|s| (0..n).map(|i| ((i * 7 + s * 13) as f64 * 0.11).sin()).collect()).collect();
        let alone: Vec<Vec<f64>> = rhs
            .iter()
            .map(|b| {
                let mut x = b.clone();
                one.solve(&mut x).unwrap();
                x
            })
            .collect();
        let mut together = rhs.clone();
        one.solve_many(&mut together.iter_mut().map(Vec::as_mut_slice).collect::<Vec<_>>()).unwrap();
        let bits = |v: &[Vec<f64>]| v.iter().map(|x| x.iter().map(|y| y.to_bits()).collect::<Vec<_>>()).collect::<Vec<_>>();
        assert_eq!(bits(&together), bits(&alone));
        for threads in [2, 7] {
            let other = parallel::with_threads(threads, || Factor::new(&upper, usize::MAX)).unwrap();
            assert!(one.values.iter().flatten().zip(other.values.iter().flatten()).all(|(a, b)| a.to_bits() == b.to_bits()), "{threads} threads");
        }
        // The products of a supernode's updates one at a time, a few at a time or all at once:
        // they are subtracted in the same order, so the factor is the same.
        let symbolic = Symbolic::new(&upper, usize::MAX).unwrap();
        assert!(symbolic.updates.iter().any(|list| list.len() > 8), "a supernode with many updates");
        let lower = symbolic.numeric(&upper).unwrap();
        for batch in [0, 4096, usize::MAX] {
            let mut values = symbolic.allocate().unwrap();
            let runs = parallel::with_threads(5, || {
                PARALLEL_BATCHES.with(|c| c.set(0));
                symbolic
                    .factor(&lower, &mut values, |context, j, done, base, own| Context { batch, ..*context }.supernode(j, done, base, own))
                    .unwrap();
                PARALLEL_BATCHES.with(std::cell::Cell::get)
            });
            // Only an unlimited batch runs the parallel branch, which the test must reach.
            assert_eq!(runs > 0, batch == usize::MAX, "parallel batches of {batch}");
            assert!(one.values.iter().flatten().zip(values.iter().flatten()).all(|(a, b)| a.to_bits() == b.to_bits()), "batches of {batch}");
        }
        // The same structure in Complex64, a symmetric matrix (not Hermitian) factored by LDLᵀ
        // on one thread and on five: the same solution bit for bit, and the parallel batches
        // run on five threads only.
        let complex = Csr { n, ptr: csr.ptr.clone(), idx: csr.idx.clone(), val: csr.val.iter().map(|v| Complex64::new(*v, 0.5 * v)).collect() };
        let complex_upper = UpperColumns::from_symmetric(&complex);
        let rhs: Vec<Complex64> = (0..n).map(|i| Complex64::new((i as f64 * 0.7).sin(), (i as f64 * 0.3).cos())).collect();
        let solve_with = |threads: usize| {
            parallel::with_threads(threads, || {
                PARALLEL_BATCHES.with(|c| c.set(0));
                let factor = LdltFactor::<Complex64>::new(&complex_upper, usize::MAX).unwrap();
                let mut x = rhs.clone();
                factor.solve(&mut x).unwrap();
                (x, PARALLEL_BATCHES.with(std::cell::Cell::get))
            })
        };
        let (x_one, runs_one) = solve_with(1);
        let (x_five, runs_five) = solve_with(5);
        assert_eq!(runs_one, 0);
        assert!(runs_five > 0, "the complex factor runs a parallel batch");
        assert!(x_one.iter().zip(&x_five).all(|(a, b)| a.re.to_bits() == b.re.to_bits() && a.im.to_bits() == b.im.to_bits()));
        let residual = (0..n)
            .map(|i| {
                let row = csr.ptr[i]..csr.ptr[i + 1];
                let ax: Complex64 = row.map(|k| complex.val[k] * x_one[complex.idx[k]]).sum();
                (ax - rhs[i]).norm()
            })
            .fold(0.0, f64::max);
        assert!(residual < 1e-10, "complex residual {residual}");
        // A batch is held only by the supernodes above the subtree tasks, which are factored one
        // after another: the batches take BATCH_BYTES in all, whatever the number of threads.
        // One thread holds none.
        assert!(!symbolic.tasks.is_empty() && !symbolic.top.is_empty());
        for threads in [5, 1] {
            let seen = std::sync::Mutex::new(Vec::new());
            let mut values = symbolic.allocate().unwrap();
            let several = parallel::with_threads(threads, || {
                symbolic
                    .factor(&lower, &mut values, |context, j, done, base, own| {
                        seen.lock().unwrap().push((j, context.batch));
                        context.supernode(j, done, base, own)
                    })
                    .unwrap();
                parallel::current_threads() > 1
            });
            assert!(threads > 1 || !several);
            let seen = seen.into_inner().unwrap();
            assert_eq!(seen.len(), symbolic.supernodes());
            for (j, batch) in seen {
                let above = several && symbolic.top.contains(&j);
                assert_eq!(batch, if above { BATCH_BYTES / std::mem::size_of::<f64>() } else { 0 }, "supernode {j}, {threads} threads");
            }
            assert!(one.values.iter().flatten().zip(values.iter().flatten()).all(|(a, b)| a.to_bits() == b.to_bits()), "{threads} threads");
        }
    }

    /// A large update (over PARALLEL_ENTRIES entries) is subtracted column by column in parallel,
    /// and each entry takes the one subtraction the naive loop gives, bit for bit on any number
    /// of threads; a small one takes the serial branch.
    #[test]
    fn a_large_update_is_subtracted_in_parallel_bit_for_bit() {
        let (m, w) = (400, 300);
        let (mu, wu) = (400, 300);
        assert!(mu * wu >= PARALLEL_ENTRIES);
        let tiles: Vec<Vec<f64>> = (0..mu.div_ceil(TILE)).map(|t| (0..wu * TILE).map(|x| ((t * 7919 + x) as f64 * 1e-3).sin()).collect()).collect();
        let start: Vec<f64> = (0..trapezoid(m, w)).map(|x| (x as f64 * 0.5).cos()).collect();
        let mut naive = start.clone();
        for c in 0..wu {
            for i in c..mu {
                naive[offset(m, c) + i - c] -= tiles[i / TILE][c * TILE + i % TILE];
            }
        }
        let expected: Vec<u64> = naive.iter().map(|v| v.to_bits()).collect();
        for threads in [1, 5] {
            let (bits, runs) = parallel::with_threads(threads, || {
                PARALLEL_SUBTRACTIONS.with(|c| c.set(0));
                let mut own = start.clone();
                subtract(&mut own, m, &tiles, mu, wu, |i| i).unwrap();
                (own.iter().map(|v| v.to_bits()).collect::<Vec<_>>(), PARALLEL_SUBTRACTIONS.with(std::cell::Cell::get))
            });
            assert_eq!(bits, expected, "{threads} threads");
            assert_eq!(runs, 1, "the parallel branch ran on {threads} threads");
        }
        // Below PARALLEL_ENTRIES the subtraction is serial.
        let small = vec![vec![1.0; TILE * 2]];
        let runs = parallel::with_threads(5, || {
            PARALLEL_SUBTRACTIONS.with(|c| c.set(0));
            let mut own = vec![0.0; trapezoid(4, 2)];
            subtract(&mut own, 4, &small, 4, 2, |i| i).unwrap();
            PARALLEL_SUBTRACTIONS.with(std::cell::Cell::get)
        });
        assert_eq!(runs, 0);
    }

    /// A tile whose column the panel does not hold is an internal error, even when the thread's
    /// packed rows hold values from an earlier tile: they are not multiplied in its place. The
    /// first product fills the thread's rows with 1.5; the second asks for rows past the panel's
    /// end, in a full tile and in a partial one.
    #[test]
    fn a_tile_past_its_panel_is_an_error() {
        let data = vec![1.5f64; 64];
        let panel = Panel { m: 64, data: &data };
        assert!(products(&panel, 0..1, 0, 64, 1, None).is_ok());
        assert!(matches!(products(&panel, 0..1, 0, 128, 1, None), Err(FactorError::Internal(_))));
        assert!(matches!(products(&panel, 0..1, 0, 100, 1, None), Err(FactorError::Internal(_))));
    }

    /// The dense kernels ask for their workspace without aborting, and a factorization reports
    /// what a kernel could not have as its own lack of memory.
    #[test]
    fn a_kernel_without_memory_is_an_error() {
        assert_eq!(zeros(3, 1.5), Ok(vec![1.5; 3]));
        assert_eq!(zeros(usize::MAX, 0.0), Err(FactorError::OutOfMemory { entries: usize::MAX }));
        // More columns than any memory holds: refused before a value is read.
        let refused = products(&Panel { m: 1, data: &[1.0] }, 0..1, 0, 1, usize::MAX / 16, None);
        assert!(matches!(refused, Err(FactorError::OutOfMemory { .. })), "{refused:?}");
        let dense = vec![vec![4.0, 1.0, 0.0], vec![1.0, 4.0, 1.0], vec![0.0, 1.0, 4.0]];
        let upper = UpperColumns::from_symmetric(&dense_to_csr(&dense));
        let symbolic = Symbolic::new(&upper, usize::MAX).unwrap();
        let lower = symbolic.numeric(&upper).unwrap();
        let mut values: Vec<Vec<f64>> = symbolic.allocate().unwrap();
        let failed = symbolic.factor(&lower, &mut values, |_, _, _, _, _| Err(FactorError::OutOfMemory { entries: 1 }));
        assert_eq!(failed, Err(FactorError::OutOfMemory { entries: symbolic.entries }));
    }

    /// An update whose columns are not in its supernode, one after another, is an error: the
    /// subtraction does not stop short and leave a wrong factor.
    #[test]
    fn an_update_outside_its_supernode_is_an_error() {
        let (m, w) = (4, 2);
        let tiles = vec![vec![1.0; 2 * TILE]];
        let mut own = vec![0.0; trapezoid(m, w)];
        assert_eq!(subtract(&mut own, m, &tiles, 2, 2, |i| i), Ok(()));
        assert_eq!(own.iter().filter(|x| **x == -1.0).count(), 3);
        for rel in [(|i| 1 - i.min(1)) as fn(usize) -> usize, |i| 4 + i, |i| i + 2] {
            let mut own = vec![0.0; trapezoid(m, w)];
            let failed = subtract(&mut own, m, &tiles, 2, 2, rel);
            assert!(matches!(failed, Err(FactorError::Internal(_))), "{failed:?}");
        }
    }

    /// A batch counts what its products take, whole tiles: updates of one row are not held by
    /// the million because each has one entry.
    #[test]
    fn a_batch_counts_the_tiles_of_its_products() {
        for (mu, wu) in [(1, 1), (2, 1), (33, 5), (64, 64), (65, 3), (136, 6), (200, 130), (260, 50)] {
            // A trapezoid of one column above the rows of the product.
            let data = vec![0.0; trapezoid(1 + mu, 1)];
            let tiles = products(&Panel { m: 1 + mu, data: &data }, 0..1, 1, mu, wu, None).unwrap();
            assert_eq!(tiles.iter().map(Vec::len).sum::<usize>(), product_entries(mu, wu), "{mu} rows, {wu} columns");
        }
        assert_eq!(product_entries(1, 1), TILE);
        assert_eq!(product_entries(0, 0), 0);
        // 100 rows and 5 columns of a 3-column block: tiles 320 + 320, coefficients 5 · 3 + 2 · 3 · 4,
        // and 100 row positions.
        assert_eq!(product_held(100, 5, 3), 640 + 39 + 100);
        assert_eq!(product_held(0, 0, 3), 0);
        // 4096 entries hold 64 updates of one row and one column, not 4096 of them.
        assert_eq!(batch_end(0, 10_000, 4096, |_| product_entries(1, 1)), 4096 / TILE);
        assert_eq!(batch_end(128, 10_000, 4096, |_| product_entries(1, 1)), 128 + 4096 / TILE);
        // An update larger than the limit goes alone; the list's end ends the batch.
        assert_eq!(batch_end(3, 10, 10, |_| 1000), 4);
        assert_eq!(batch_end(3, 10, 0, |_| 1000), 4);
        assert_eq!(batch_end(3, 10, usize::MAX, |_| usize::MAX), 10);
        assert_eq!(batch_end(10, 10, 4096, |_| 1), 10);
    }

    /// A matrix of blocks of three unknowns has its tree and its column counts from the
    /// blocks' matrix, the same as column by column; any other matrix is taken column by column.
    #[test]
    fn the_structure_of_uniform_blocks_is_the_structure_by_columns() {
        let nodes = 40;
        let mut seed = 7u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) as usize
        };
        let mut dense = vec![vec![0.0; BLOCK * nodes]; BLOCK * nodes];
        let couple = |dense: &mut Vec<Vec<f64>>, a: usize, b: usize| {
            for i in 0..BLOCK {
                for j in 0..BLOCK {
                    dense[BLOCK * a + i][BLOCK * b + j] = if a == b && i == j { 100.0 } else { 0.5 };
                    dense[BLOCK * b + j][BLOCK * a + i] = dense[BLOCK * a + i][BLOCK * b + j];
                }
            }
        };
        for a in 0..nodes {
            couple(&mut dense, a, a);
            for _ in 0..3 {
                let b = next() % nodes;
                couple(&mut dense, a.max(b), a.min(b));
            }
        }
        let upper = UpperColumns::from_symmetric(&dense_to_csr(&dense));
        let blocks = uniform_blocks(&upper).expect("blocks of three");
        assert_eq!((blocks.n, blocks.ptr.len()), (nodes, nodes + 1));
        assert_eq!(symbolic(&upper), symbolic_by_columns(&upper));
        let f = Factor::new(&upper, usize::MAX).unwrap();
        check_solve(&dense_to_csr(&dense), &f, 1e-10);
        // One entry short of a block, one unknown short of whole blocks: column by column.
        let (a, b) = (BLOCK * (nodes - 1), 1);
        assert!(dense[a][b] == 0.0 || dense[a][b] == 0.5);
        let mut other = dense.clone();
        let was = other[a][b];
        other[a][b] = if was == 0.0 { 0.5 } else { 0.0 };
        other[b][a] = other[a][b];
        let ragged = UpperColumns::from_symmetric(&dense_to_csr(&other));
        assert!(uniform_blocks(&ragged).is_none());
        assert_eq!(symbolic(&ragged), symbolic_by_columns(&ragged));
        let shorter: Vec<Vec<f64>> = dense.iter().take(BLOCK * nodes - 1).map(|row| row[..BLOCK * nodes - 1].to_vec()).collect();
        assert!(uniform_blocks(&UpperColumns::from_symmetric(&dense_to_csr(&shorter))).is_none());
    }

    /// The stiffness matrix the static analysis factors for a block of n³ hex8 elements held
    /// at its base: assembled, reduced by the constraints and in the fill-reducing order, as
    /// `solve_static` builds it. With `roller`, one more node is held in x alone.
    fn solid_stiffness(n: usize, roller: bool) -> Csr {
        use crate::analysis::{Setup, assemble, budget, pattern, reduction};
        use fieldcraft_model::{
            BoundaryCondition, Elastic, ElementKind, Formulation, Material, Model, Procedure, Section, SectionKind, Set, Step, Target,
        };
        let mut model = Model::default();
        let label = |i: usize, j: usize, k: usize| (1 + i + (n + 1) * (j + (n + 1) * k)) as u32;
        let (mut base, mut elements) = (Vec::new(), Vec::new());
        for k in 0..=n {
            for j in 0..=n {
                for i in 0..=n {
                    model.set_node(label(i, j, k), [i as f64, j as f64, k as f64]).unwrap();
                    if k == 0 {
                        base.push(label(i, j, k));
                    }
                }
            }
        }
        for k in 0..n {
            for j in 0..n {
                for i in 0..n {
                    let e = (1 + i + n * (j + n * k)) as u32;
                    let corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)];
                    model.set_element(e, ElementKind::Hex8, corners.iter().map(|(a, b, c)| label(i + a, j + b, k + c)).collect()).unwrap();
                    elements.push(e);
                }
            }
        }
        model.add_set("all", Set { elements, ..Set::default() }).unwrap();
        model.add_set("base", Set { nodes: base, ..Set::default() }).unwrap();
        model.add_set("corner", Set { nodes: vec![label(n, n, n)], ..Set::default() }).unwrap();
        model.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: 1000.0, poisson: 0.3 }), ..Material::default() }).unwrap();
        model
            .add_section(
                "solid",
                Section {
                    set: "all".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Solid {},
                    formulation: Formulation::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        let mut step = Step::new("Load", Procedure::Static {});
        model.add_boundary_condition("fixed", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
        step.boundary_conditions.insert("fixed".into());
        if roller {
            let values = [Some(0.0), None, None, None, None, None];
            model.add_boundary_condition("roller", BoundaryCondition::Displacement { target: Target::Set("corner".into()), values }).unwrap();
            step.boundary_conditions.insert("roller".into());
        }
        model.add_step(step, None).unwrap();
        let resolved = model.resolve().unwrap();
        let step = model.select_step(None, |p| matches!(p, Procedure::Static {}), "static").unwrap();
        let limits = crate::Limits::default();
        let mesh = crate::system::Mesh::new(&model, &resolved, limits.max_dofs).unwrap();
        let graph = pattern(&mesh);
        let setup = Setup { model: &model, resolved: &resolved, mesh: &mesh, step, sector: None };
        let reduced = reduction(&setup, true, &graph, budget(&limits, &mesh, &graph, 1), &mut Vec::new()).unwrap();
        let [kff] = reduced.reduce([&assemble(&mesh, &graph, None).unwrap().k]).unwrap();
        kff
    }

    /// The matrix a solid model's static analysis factors, ordered and constrained, is made of
    /// uniform blocks when its supports hold whole nodes, and its analysis by blocks is the
    /// analysis column by column. A node held in one direction alone leaves a block of two, and
    /// the whole matrix is analysed column by column.
    #[test]
    fn a_solid_models_stiffness_is_analysed_by_blocks() {
        let n = 5;
        let held = solid_stiffness(n, false);
        assert_eq!(held.n, BLOCK * n * (n + 1) * (n + 1));
        let upper = UpperColumns::from_symmetric(&held);
        let blocks = uniform_blocks(&upper).expect("whole nodes are held");
        assert_eq!(blocks.n, n * (n + 1) * (n + 1));
        assert_eq!(symbolic(&upper), symbolic_by_columns(&upper));
        check_solve(&held, &Factor::new(&upper, usize::MAX).unwrap(), 1e-9);
        let rolling = solid_stiffness(n, true);
        assert_eq!(rolling.n, held.n - 1);
        let upper = UpperColumns::from_symmetric(&rolling);
        assert!(uniform_blocks(&upper).is_none());
        assert_eq!(symbolic(&upper), symbolic_by_columns(&upper));
        check_solve(&rolling, &Factor::new(&upper, usize::MAX).unwrap(), 1e-9);
    }

    /// The matrix in another order keeps every column's rows sorted and every value, and its
    /// upper triangle by columns is the rows' entries up to the diagonal, however many columns
    /// a task takes.
    #[test]
    fn the_matrix_is_copied_and_reordered_whole() {
        let n = 3 * SORTED + 17;
        let mut seed = 99u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) as usize
        };
        // A band with a few entries far off it, by full rows.
        let mut rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        for i in 0..n {
            rows[i].push((i, 10.0 + i as f64));
            for j in [i.saturating_sub(1), i.saturating_sub(7), next() % (i + 1)] {
                if j < i && !rows[i].iter().any(|(c, _)| *c == j) {
                    let v = 1.0 + (next() % 100) as f64 / 100.0;
                    rows[i].push((j, v));
                    rows[j].push((i, v));
                }
            }
        }
        let (mut ptr, mut idx, mut val) = (vec![0], Vec::new(), Vec::new());
        for row in &mut rows {
            row.sort_by_key(|(c, _)| *c);
            idx.extend(row.iter().map(|(c, _)| *c));
            val.extend(row.iter().map(|(_, v)| *v));
            ptr.push(idx.len());
        }
        let upper = UpperColumns::from_symmetric(&Csr { n, ptr, idx, val });
        for k in 0..n {
            let expected: Vec<(usize, f64)> = rows[k].iter().copied().filter(|(c, _)| *c <= k).collect();
            let (r, v) = upper.column(k);
            assert_eq!(r.iter().copied().zip(v.iter().copied()).collect::<Vec<_>>(), expected, "column {k}");
        }
        // Reversed: column j of the lower triangle is the old column n − 1 − j, its rows turned,
        // and every entry of the upper columns is found where its row and column say.
        let inverse: Vec<usize> = (0..n).map(|i| n - 1 - i).collect();
        let pattern = Pattern::new(&upper, &inverse);
        for j in 0..n {
            let r = pattern.rows(j);
            assert!(r.windows(2).all(|w| w[0] < w[1]) && r.first() == Some(&j), "column {j}: {r:?}");
            let mut expected: Vec<usize> = rows[n - 1 - j].iter().filter(|(c, _)| *c <= n - 1 - j).map(|(c, _)| n - 1 - c).collect();
            expected.sort_unstable();
            assert_eq!(r, expected.as_slice(), "column {j}");
        }
        for (entry, &(row, column)) in pattern.coords.iter().enumerate() {
            let at = pattern.slot[entry];
            assert!(pattern.range(column).contains(&at) && pattern.idx[at] == row, "entry {entry}");
        }
    }

    #[test]
    fn postorder_lists_children_first() {
        assert_eq!(postorder(&[2, 2, 4, 4, NONE, NONE]), vec![0, 1, 2, 3, 4, 5]);
        assert_eq!(postorder(&[4, 3, 3, 4, NONE]), vec![0, 1, 2, 3, 4]);
        assert_eq!(postorder(&[NONE, 0]), vec![1, 0]);
        assert_eq!(postorder(&[3, NONE, 1, NONE]), vec![2, 1, 0, 3]);
    }

    /// A 3D 27-point hex-grid graph (`dims[0] × dims[1] × dims[2]` nodes) ordered by nested
    /// dissection, expanded to `dofs_per_node` unknowns per node (optionally dropping the last
    /// unknown so `uniform_blocks` returns `None`, as with a single roller constraint).
    fn grid_3d_upper(dims: [usize; 3], dofs_per_node: usize, drop_last_dof: bool) -> UpperColumns<f64> {
        let [nx, ny, nz] = dims;
        let nodes = nx * ny * nz;
        let id = |i: usize, j: usize, k: usize| i + nx * (j + ny * k);
        let mut xyz = Vec::with_capacity(nodes);
        let mut adj = vec![Vec::new(); nodes];
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let u = id(i, j, k);
                    xyz.push([i as f64, j as f64, k as f64]);
                    let row = &mut adj[u];
                    for dk in -1isize..=1 {
                        let kk = k as isize + dk;
                        if !(0..nz as isize).contains(&kk) {
                            continue;
                        }
                        for dj in -1isize..=1 {
                            let jj = j as isize + dj;
                            if !(0..ny as isize).contains(&jj) {
                                continue;
                            }
                            for di in -1isize..=1 {
                                let ii = i as isize + di;
                                if (0..nx as isize).contains(&ii) {
                                    row.push(id(ii as usize, jj as usize, kk as usize));
                                }
                            }
                        }
                    }
                    row.sort_unstable();
                }
            }
        }
        let order = crate::ordering::nested_dissection(&xyz, &adj);
        let mut pos = vec![0usize; nodes];
        for (p, &v) in order.iter().enumerate() {
            pos[v] = p;
        }
        let n = nodes * dofs_per_node - usize::from(drop_last_dof);
        let mut ptr = Vec::with_capacity(n + 1);
        ptr.push(0);
        let mut idx = Vec::new();
        let mut upper_nodes = Vec::new();
        for (p, &v) in order.iter().enumerate() {
            upper_nodes.clear();
            upper_nodes.extend(adj[v].iter().map(|&w| pos[w]).filter(|&q| q < p));
            upper_nodes.sort_unstable();
            upper_nodes.dedup();
            for d in 0..dofs_per_node {
                let col = p * dofs_per_node + d;
                if col >= n {
                    break;
                }
                for &q in &upper_nodes {
                    for b in 0..dofs_per_node {
                        idx.push(q * dofs_per_node + b);
                    }
                }
                for b in 0..=d {
                    idx.push(p * dofs_per_node + b);
                }
                ptr.push(idx.len());
            }
        }
        UpperColumns { n, ptr, idx, val: Vec::new() }
    }

    /// Deterministic unstructured sparse graph with multiple disconnected components, varying
    /// vertex degrees, and irregular longer-range couplings (a multi-root elimination forest).
    fn unstructured_upper(n: usize) -> UpperColumns<f64> {
        let mut seed = 0x05EE_DCAF_E884_u64;
        let mut next = || {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            (seed >> 33) as usize
        };
        let split1 = n * 4 / 9;
        let split2 = n * 8 / 9;
        let mut ptr = Vec::with_capacity(n + 1);
        ptr.push(0);
        let mut idx = Vec::new();
        let mut rows = Vec::new();
        for k in 0..n {
            rows.clear();
            let comp_start = if k < split1 {
                0
            } else if k < split2 {
                split1
            } else {
                split2
            };
            let local = k - comp_start;
            if local > 0 {
                let deg = 2 + (next() % 5);
                let window = local.min(48);
                for _ in 0..deg {
                    let offset = 1 + (next() % window);
                    rows.push(k - offset);
                }
                if local.is_multiple_of(37) {
                    let far = 1 + (next() % local.min(256));
                    rows.push(k - far);
                }
            }
            rows.push(k);
            rows.sort_unstable();
            rows.dedup();
            idx.extend_from_slice(&rows);
            ptr.push(idx.len());
        }
        UpperColumns { n, ptr, idx, val: Vec::new() }
    }

    /// Parallel symbolic column counts and resulting supernodal symbolic structures are identical
    /// to the serial walk on 1, 2, 4, and 7 threads across structured 3D grids and unstructured
    /// multi-component graphs, while small systems keep the serial fast path.
    #[test]
    fn symbolic_column_counts_match_serial_across_thread_counts() {
        // Small & edge-case graphs stay on the serial fast path, and calling the parallel helper
        // directly still produces exact counts.
        for small_n in [0, 1, 120] {
            let small = unstructured_upper(small_n);
            let parent = etree(&small);
            let serial = column_counts_serial(UpperPattern::from_upper(&small), &parent);
            for threads in [1, 2, 4, 7] {
                let (got_parent, got_counts, par_direct, runs) = parallel::with_threads(threads, || {
                    PARALLEL_COLUMN_COUNTS.with(|c| c.set(0));
                    let (p, c) = symbolic_by_columns(&small);
                    let r = PARALLEL_COLUMN_COUNTS.with(std::cell::Cell::get);
                    let direct = column_counts_parallel(UpperPattern::from_upper(&small), &parent);
                    (p, c, direct, r)
                });
                assert_eq!(runs, 0, "small n={small_n} stays serial on {threads} threads");
                assert_eq!(got_parent, parent, "small n={small_n}, {threads} threads");
                assert_eq!(got_counts, serial, "small n={small_n}, {threads} threads");
                assert_eq!(par_direct, serial, "small direct n={small_n}, {threads} threads");
            }
        }

        // Large graphs (>= PARALLEL_COUNT_COLUMNS): structured 3D mesh, unstructured multi-root
        // graph, and 3-DOF/node 3D mesh (ragged / non-uniform blocks).
        let cases = [
            ("structured 3D grid 12x12x16", grid_3d_upper([12, 12, 16], 1, false)),
            ("unstructured multi-component 2500", unstructured_upper(2_500)),
            ("structured 3D 3-DOF ragged 10x10x10", grid_3d_upper([10, 10, 10], 3, true)),
        ];
        for (name, upper) in &cases {
            assert!(upper.n >= PARALLEL_COUNT_COLUMNS, "{name}: n={} below parallel threshold", upper.n);
            let ref_parent = etree(upper);
            let ref_counts = column_counts_serial(UpperPattern::from_upper(upper), &ref_parent);
            let ref_sym = parallel::with_threads(1, || Symbolic::new(upper, usize::MAX).unwrap());
            for threads in [1, 2, 4, 7] {
                let (got_parent, got_counts, par_direct, runs, sym) = parallel::with_threads(threads, || {
                    PARALLEL_COLUMN_COUNTS.with(|c| c.set(0));
                    let (p, c) = symbolic_by_columns(upper);
                    let r = PARALLEL_COLUMN_COUNTS.with(std::cell::Cell::get);
                    let direct = column_counts_parallel(UpperPattern::from_upper(upper), &ref_parent);
                    let s = Symbolic::new(upper, usize::MAX).unwrap();
                    (p, c, direct, r, s)
                });
                assert_eq!(runs, usize::from(threads > 1), "{name}: parallel branch count on {threads} threads");
                assert_eq!(got_parent, ref_parent, "{name}: etree on {threads} threads");
                assert_eq!(got_counts, ref_counts, "{name}: symbolic_by_columns counts on {threads} threads");
                assert_eq!(par_direct, ref_counts, "{name}: column_counts_parallel on {threads} threads");
                assert_eq!(sym.entries, ref_sym.entries, "{name}: symbolic entries on {threads} threads");
                assert_eq!(sym.perm, ref_sym.perm, "{name}: postorder perm on {threads} threads");
                assert_eq!(sym.structure.first, ref_sym.structure.first, "{name}: supernodes on {threads} threads");
                assert_eq!(sym.structure.rptr, ref_sym.structure.rptr, "{name}: row ptrs on {threads} threads");
                assert_eq!(sym.structure.rows, ref_sym.structure.rows, "{name}: row pattern on {threads} threads");
            }
        }

        // Uniform 3-DOF blocks (compressed graph above threshold: 14x14x12 = 2352 blocks = 7056 DOFs).
        let blocked = grid_3d_upper([14, 14, 12], 3, false);
        assert!(uniform_blocks(&blocked).is_some());
        let (ref_p, ref_c) = parallel::with_threads(1, || symbolic(&blocked));
        for threads in [2, 4, 7] {
            let (p, c, runs) = parallel::with_threads(threads, || {
                PARALLEL_COLUMN_COUNTS.with(|c| c.set(0));
                let (p, c) = symbolic(&blocked);
                (p, c, PARALLEL_COLUMN_COUNTS.with(std::cell::Cell::get))
            });
            assert_eq!(runs, 1, "uniform blocks parallel branch on {threads} threads");
            assert_eq!(p, ref_p, "uniform blocks etree on {threads} threads");
            assert_eq!(c, ref_c, "uniform blocks counts on {threads} threads");
        }
    }

    /// A+B benchmark comparing serial vs parallel symbolic column counts on large 3D mesh graphs
    /// (41k–55k DOFs). Run with `--ignored --nocapture`.
    #[test]
    #[ignore = "measurement; run with --ignored --nocapture"]
    fn bench_parallel_symbolic_column_counts() {
        let threads = parallel::default_threads();
        let cases = [
            ("3D hex grid 36x36x32 (1 DOF/node)", grid_3d_upper([36, 36, 32], 1, false)),
            ("3D hex grid 27x27x25 (3 DOF/node, roller BC)", grid_3d_upper([27, 27, 25], 3, true)),
        ];
        println!("| case | n | nnz(L) | threads | serial ms | parallel ms | speedup |");
        println!("|---|---:|---:|---:|---:|---:|---:|");
        for (name, upper) in &cases {
            let parent = etree(upper);
            let pattern = UpperPattern::from_upper(upper);
            // Warm up allocator and thread pool.
            let ref_counts = column_counts_serial(pattern, &parent);
            let par_counts = parallel::with_threads(threads, || column_counts_parallel(pattern, &parent));
            assert_eq!(ref_counts, par_counts, "{name}: counts mismatch");

            let runs = 3;
            let mut serial_ms = f64::INFINITY;
            let mut parallel_ms = f64::INFINITY;
            for _ in 0..runs {
                let t0 = std::time::Instant::now();
                let s = column_counts_serial(pattern, &parent);
                serial_ms = serial_ms.min(t0.elapsed().as_secs_f64() * 1e3);
                assert_eq!(s, ref_counts);

                let t1 = std::time::Instant::now();
                let p = parallel::with_threads(threads, || column_counts_parallel(pattern, &parent));
                parallel_ms = parallel_ms.min(t1.elapsed().as_secs_f64() * 1e3);
                assert_eq!(p, ref_counts);
            }
            let nnz_l: usize = ref_counts.iter().sum();
            let speedup = serial_ms / parallel_ms.max(1e-9);
            println!("| {name} | {} | {nnz_l} | {threads} | {serial_ms:.2} | {parallel_ms:.2} | {speedup:.2}x |", upper.n);
        }
    }

    #[test]
    fn cancelled_progress_never_leaks_to_concurrent_factor() {
        use std::sync::atomic::{AtomicBool, Ordering};
        use std::sync::{Arc, Condvar, Mutex};
        use std::time::{Duration, Instant};

        struct Release<'a>(&'a (Mutex<bool>, Condvar));
        impl Drop for Release<'_> {
            fn drop(&mut self) {
                let (lock, cvar) = self.0;
                *lock.lock().unwrap() = true;
                cvar.notify_all();
            }
        }

        crate::init_parallel_progress();

        let upper = UpperColumns::from_symmetric(&dense_to_csr(&[vec![4.0, 1.0], vec![1.0, 3.0]]));
        let p = fieldcraft_model::progress::Progress::new();
        p.cancel();
        let k1_started = Arc::new(AtomicBool::new(false));
        let k1_saw_cancelled = Arc::new(AtomicBool::new(false));
        let done = Arc::new((Mutex::new(false), Condvar::new()));

        std::thread::scope(|scope| {
            let holder = {
                let k1_started = k1_started.clone();
                let k1_saw_cancelled = k1_saw_cancelled.clone();
                let done = done.clone();
                let p = p.clone();
                scope.spawn(move || {
                    parallel::with_threads(2, || {
                        fieldcraft_model::progress::scoped(Some(p), || {
                            parallel::map(2, |k| {
                                if k == 1 {
                                    let saw = fieldcraft_model::progress::current().is_some_and(|cur| cur.is_cancelled());
                                    k1_saw_cancelled.store(saw, Ordering::Release);
                                    k1_started.store(true, Ordering::Release);
                                    let (lock, cvar) = &*done;
                                    let mut guard = lock.lock().unwrap();
                                    let deadline = Instant::now() + Duration::from_secs(5);
                                    while !*guard {
                                        let Some(left) = deadline.checked_duration_since(Instant::now()) else {
                                            break;
                                        };
                                        let (next, _) = cvar.wait_timeout(guard, left).unwrap();
                                        guard = next;
                                    }
                                } else {
                                    let t0 = Instant::now();
                                    while !k1_started.load(Ordering::Acquire) && t0.elapsed() < Duration::from_millis(500) {
                                        std::thread::yield_now();
                                    }
                                }
                            });
                        });
                    });
                })
            };
            let _release = Release(&done);

            let wait_start = Instant::now();
            while !k1_started.load(Ordering::Acquire) && wait_start.elapsed() < Duration::from_secs(5) {
                std::thread::yield_now();
            }
            assert!(k1_started.load(Ordering::Acquire), "holder worker k=1 did not start");

            for _ in 0..8 {
                parallel::with_threads(2, || Factor::new(&upper, usize::MAX).unwrap());
            }

            drop(_release);
            holder.join().unwrap();
            assert!(k1_saw_cancelled.load(Ordering::Acquire), "holder worker must see the cancelled progress via capture/enter");
        });
    }
}
