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

    /// y = A x.
    /// Rows are computed in parallel blocks; each row's sum runs in column order.
    pub fn mul(&self, x: &[T], y: &mut [T]) {
        let n = self.n.min(y.len());
        fieldcraft_parallel::chunks_mut(y.get_mut(..n).unwrap_or_default(), ROWS, |b, block| {
            for (i, yr) in block.iter_mut().enumerate() {
                let (cols, vals) = self.row(b * ROWS + i);
                *yr = cols.iter().zip(vals).map(|(c, v)| *v * x.get(*c).copied().unwrap_or(T::ZERO)).sum();
            }
        });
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
        let n = self.adjacency.len().checked_sub(1).map_or(0, |last| layout.range(last).end);
        let mut ptr = Vec::with_capacity(n + 1);
        ptr.push(0);
        let mut idx = Vec::with_capacity(self.entries(layout));
        for (a, row) in self.adjacency.iter().enumerate() {
            for _ in layout.range(a) {
                for &b in row {
                    idx.extend(layout.range(b));
                }
                ptr.push(idx.len());
            }
        }
        let val = vec![0.0; idx.len()];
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
}
