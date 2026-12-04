//! The order in which the device stores the cells of a finite-volume zone.
//!
//! Cells of one line (a walk of face neighbours from a wall, see `fieldcraft_fv::lines`) are one
//! device thread's column: a chunk of [`LANES`] lines is stored as `layers` interleaved rows, so a
//! workgroup reads a row with consecutive addresses. This is the sliced, interleaved layout of
//! SELL-C-σ with σ = C (M. Kreutzer, G. Hager, G. Wellein, H. Fehske, A. R. Bishop, SIAM J. Sci.
//! Comput. 36(5):C401–C423, 2014), without sorting by length. Lines and the single cells that
//! are in no longer line are ordered along a 3-D Hilbert curve, whose index is Skilling's
//! transform (J. Skilling, "Programming the Hilbert curve", AIP Conf. Proc. 707:381–387, 2004).
use fieldcraft_fv::lines::Lines;
use fieldcraft_fv::mesh::Mesh;

use crate::{Error, Result};

/// Lines per chunk: one device thread per line, so a chunk is one workgroup's lanes.
pub const LANES: usize = 64;
/// Marks a padding slot (a lane past its line's end) in `cell_of_slot`.
pub const NO_CELL: u32 = u32::MAX;
/// Bits per axis of the Hilbert key: 3 × 21 = 63 bits, the largest that fits one u64.
pub const BITS: u32 = 21;
/// The largest slot count: `NO_CELL` is `u32::MAX`, so slots stop one short of it.
const MAX_SLOTS: usize = u32::MAX as usize - 1;

/// A chunk of `lines` lines, each lane `j` at `base + i·LANES + j` for cell `i` of its line; the
/// chunk spans `layers · LANES` slots.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Chunk {
    pub base: u32,
    pub layers: u32,
    pub lines: u32,
}

/// How the lines are ordered before they are packed into chunks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Order {
    /// Along the Hilbert curve of each line's first cell.
    #[default]
    Hilbert,
    /// In the lines' own order (the mesh's).
    Mesh,
    /// Permuted from a fixed seed: no locality, for measuring what locality is worth.
    Shuffled,
}

/// The seed of the `Shuffled` order's permutation.
const SHUFFLE_SEED: u64 = 0x2545_f491_4f6c_dd1d;

/// The device order of a mesh's cells and faces for a set of lines.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Layout {
    cell_of_slot: Vec<u32>,
    slot_of_cell: Vec<u32>,
    chunks: Vec<Chunk>,
    face_order: Vec<u32>,
}

impl Layout {
    /// The layout of `mesh` for `lines` in the Hilbert order.
    pub fn new(mesh: &Mesh, lines: &Lines) -> Result<Layout> {
        Layout::with_order(mesh, lines, Order::Hilbert)
    }

    /// The layout of `mesh` for `lines`: multi-cell lines in chunks, then one-cell lines, then the
    /// cells in no line (receivers) in cell order, each group in `order`. Faces are sorted by
    /// (owner slot, neighbour slot). `Error::Limit` when the slots exceed `u32`; `Error::Invalid`
    /// when the lines do not partition the cells in lines.
    pub fn with_order(mesh: &Mesh, lines: &Lines, order: Order) -> Result<Layout> {
        let cells = mesh.cells();
        let (min, extent) = bounds(mesh.centres());
        let mut long = Vec::new();
        let mut single = Vec::new();
        for k in 0..lines.count() {
            let line = lines.line(k);
            let first = *line.first().ok_or_else(|| Error::Invalid(format!("line {k} is empty")))?;
            let centre = mesh.centres().get(first as usize).ok_or_else(|| Error::Invalid(format!("cell {first} out of range")))?;
            let key = hilbert(quantise(*centre, min, extent));
            match line.len() {
                1 => single.push((key, k)),
                _ => long.push((key, k)),
            }
        }
        arrange(&mut long, order);
        arrange(&mut single, order);

        let mut cell_of_slot = Vec::new();
        let mut slot_of_cell = vec![NO_CELL; cells];
        let mut chunks = Vec::new();
        for order in [&long, &single] {
            for group in order.chunks(LANES) {
                pack(lines, group, &mut cell_of_slot, &mut slot_of_cell, &mut chunks)?;
            }
        }
        let assigned = (0..cells).filter(|&c| lines.line_of(c).is_some()).count();
        if assigned != cell_of_slot.iter().filter(|&&c| c != NO_CELL).count() {
            return Err(Error::Invalid("the lines do not partition the cells in lines".into()));
        }
        for (c, entry) in slot_of_cell.iter_mut().enumerate() {
            if lines.line_of(c).is_none() {
                *entry = cell_of_slot.len() as u32;
                push_slot(&mut cell_of_slot, c as u32)?;
            }
        }
        let face_order = face_order(mesh, &slot_of_cell)?;
        Ok(Layout { cell_of_slot, slot_of_cell, chunks, face_order })
    }

    pub fn slots(&self) -> usize {
        self.cell_of_slot.len()
    }

    pub fn cell_of_slot(&self) -> &[u32] {
        &self.cell_of_slot
    }

    pub fn slot_of_cell(&self) -> &[u32] {
        &self.slot_of_cell
    }

    pub fn chunks(&self) -> &[Chunk] {
        &self.chunks
    }

    pub fn face_order(&self) -> &[u32] {
        &self.face_order
    }

    /// Padding slots over all slots (0 with no slots).
    pub fn padding(&self) -> f64 {
        if self.cell_of_slot.is_empty() {
            return 0.0;
        }
        let padding = self.cell_of_slot.iter().filter(|&&c| c == NO_CELL).count();
        padding as f64 / self.cell_of_slot.len() as f64
    }
}

/// Orders (Hilbert key, line index) entries: by key for `Hilbert`, by index for `Mesh`, and by index
/// then a Fisher–Yates shuffle from the fixed seed for `Shuffled`.
fn arrange(list: &mut [(u64, usize)], order: Order) {
    match order {
        Order::Hilbert => list.sort_unstable(),
        Order::Mesh => list.sort_unstable_by_key(|&(_, k)| k),
        Order::Shuffled => {
            list.sort_unstable_by_key(|&(_, k)| k);
            let mut s = SHUFFLE_SEED;
            for i in (1..list.len()).rev() {
                s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let j = ((s >> 33) % (i as u64 + 1)) as usize;
                list.swap(i, j);
            }
        }
    }
}

/// Appends a slot holding `cell`, refusing to exceed the slot limit.
fn push_slot(cell_of_slot: &mut Vec<u32>, cell: u32) -> Result<()> {
    if cell_of_slot.len() >= MAX_SLOTS {
        return Err(Error::Limit(format!("the device layout holds at most {MAX_SLOTS} slots")));
    }
    cell_of_slot.push(cell);
    Ok(())
}

/// Stores one chunk: its lines in lanes 0.., each line's cell `i` in row `i`; the chunk has as
/// many rows as its longest line.
fn pack(lines: &Lines, group: &[(u64, usize)], cell_of_slot: &mut Vec<u32>, slot_of_cell: &mut [u32], chunks: &mut Vec<Chunk>) -> Result<()> {
    let layers = group.iter().map(|&(_, k)| lines.line(k).len()).max().unwrap_or(0);
    let base = cell_of_slot.len();
    let size = layers.checked_mul(LANES).ok_or_else(|| Error::Limit("a chunk exceeds the slot limit".into()))?;
    let end = base
        .checked_add(size)
        .filter(|&e| e <= MAX_SLOTS)
        .ok_or_else(|| Error::Limit(format!("the device layout holds at most {MAX_SLOTS} slots")))?;
    cell_of_slot.resize(end, NO_CELL);
    for (lane, &(_, k)) in group.iter().enumerate() {
        for (row, &cell) in lines.line(k).iter().enumerate() {
            if lines.line_of(cell as usize) != Some(k) {
                return Err(Error::Invalid(format!("cell {cell} is in line {k} but not in its own line")));
            }
            let slot = base + row * LANES + lane;
            let entry = slot_of_cell.get_mut(cell as usize).ok_or_else(|| Error::Invalid(format!("cell {cell} out of range")))?;
            if *entry != NO_CELL {
                return Err(Error::Invalid(format!("cell {cell} is in two lines")));
            }
            *entry = slot as u32;
            cell_of_slot[slot] = cell;
        }
    }
    chunks.push(Chunk { base: base as u32, layers: layers as u32, lines: group.len() as u32 });
    Ok(())
}

/// Faces sorted by (owner slot, neighbour slot or `u32::MAX` on a boundary, face index).
fn face_order(mesh: &Mesh, slot_of_cell: &[u32]) -> Result<Vec<u32>> {
    let slot = |c: usize| -> Result<u32> {
        slot_of_cell.get(c).copied().filter(|&s| s != NO_CELL).ok_or_else(|| Error::Invalid(format!("cell {c} has no slot")))
    };
    let faces = mesh.faces();
    // Every face index below fits u32 by this check, so the `as u32` below cannot truncate.
    u32::try_from(faces.len()).map_err(|_| Error::Limit("the mesh has more faces than u32 indexes".into()))?;
    let mut keyed = Vec::with_capacity(faces.len());
    for (f, face) in faces.iter().enumerate() {
        let owner = slot(face.owner as usize)?;
        let neighbour = match face.neighbour() {
            Some(n) => slot(n)?,
            None => u32::MAX,
        };
        keyed.push((owner, neighbour, f as u32));
    }
    keyed.sort_unstable();
    Ok(keyed.into_iter().map(|(_, _, f)| f).collect())
}

/// The componentwise minimum and extent of the points (zero extent for no points).
fn bounds(points: &[[f64; 3]]) -> ([f64; 3], [f64; 3]) {
    let Some(first) = points.first() else { return ([0.0; 3], [0.0; 3]) };
    let (mut min, mut max) = (*first, *first);
    for p in points {
        for k in 0..3 {
            min[k] = min[k].min(p[k]);
            max[k] = max[k].max(p[k]);
        }
    }
    (min, [0, 1, 2].map(|k| max[k] - min[k]))
}

/// A point's coordinates on the 2^BITS − 1 grid of its box; an axis of zero extent gives 0.
fn quantise(p: [f64; 3], min: [f64; 3], extent: [f64; 3]) -> [u32; 3] {
    let top = ((1u64 << BITS) - 1) as f64;
    [0, 1, 2].map(|k| if extent[k] > 0.0 { ((p[k] - min[k]) / extent[k] * top).floor().clamp(0.0, top) as u32 } else { 0 })
}

/// The 3-D Hilbert index of `q` (each coordinate below 2^BITS): Skilling's AxesToTranspose
/// (J. Skilling 2004), the transposed bits interleaved most significant first.
pub fn hilbert(q: [u32; 3]) -> u64 {
    let mut x = q;
    let top = 1u32 << (BITS - 1);
    // Undo the excess work of the Gray code: for each level, invert or exchange the low bits.
    let mut level = top;
    while level > 1 {
        let p = level - 1;
        for i in 0..3 {
            if x[i] & level != 0 {
                x[0] ^= p;
            } else {
                let t = (x[0] ^ x[i]) & p;
                x[0] ^= t;
                x[i] ^= t;
            }
        }
        level >>= 1;
    }
    // Gray encode.
    x[1] ^= x[0];
    x[2] ^= x[1];
    let mut t = 0;
    let mut level = top;
    while level > 1 {
        if x[2] & level != 0 {
            t ^= level - 1;
        }
        level >>= 1;
    }
    for v in x.iter_mut() {
        *v ^= t;
    }
    let mut key = 0u64;
    for b in (0..BITS).rev() {
        for v in x {
            key = (key << 1) | u64::from((v >> b) & 1);
        }
    }
    key
}

#[cfg(test)]
mod tests {
    use fieldcraft_fv::Limits;
    use fieldcraft_fv::boundary::receivers;
    use fieldcraft_fv::lines::Lines;
    use fieldcraft_fv::mesh::{Mesh, Side};
    use fieldcraft_mesh::block::{Block, block};
    use fieldcraft_model::ElementKind;

    use super::*;

    const PATCH_OF_FACE: [u16; 6] = [0, 1, 2, 3, 4, 5];

    /// The box [0, size] with `divisions` cells along each axis, as the fv tests build it.
    fn box_block(kind: ElementKind, size: [f64; 3], divisions: [usize; 3]) -> Block {
        let [sx, sy, sz] = size;
        Block {
            kind,
            corners: [[0.0, 0.0, 0.0], [sx, 0.0, 0.0], [sx, sy, 0.0], [0.0, sy, 0.0], [0.0, 0.0, sz], [sx, 0.0, sz], [sx, sy, sz], [0.0, sy, sz]],
            divisions,
            bias: [1.0; 3],
            curves: Vec::new(),
        }
    }

    fn box_mesh(kind: ElementKind, size: [f64; 3], divisions: [usize; 3]) -> Mesh {
        let bm = block(&box_block(kind, size, divisions)).expect("block");
        Mesh::from_block(&bm, kind, PATCH_OF_FACE, &[], &Limits::default()).expect("mesh")
    }

    fn lines_of(mesh: &Mesh, walls: &[bool], excluded: &[bool]) -> Lines {
        Lines::new(mesh, walls, excluded, 1024).expect("lines")
    }

    /// Walls on patch 0 (z = 0), no receivers.
    const Z0_WALL: [bool; 6] = [true, false, false, false, false, false];

    #[test]
    fn hilbert_steps_to_a_neighbour() {
        for (side, shift) in [(2u32, BITS - 1), (4u32, BITS - 2)] {
            let mut keyed = Vec::new();
            for x in 0..side {
                for y in 0..side {
                    for z in 0..side {
                        let p = [x, y, z].map(|v| v << shift);
                        keyed.push((hilbert(p), p));
                    }
                }
            }
            keyed.sort_unstable();
            assert!(keyed.windows(2).all(|w| w[0].0 != w[1].0), "keys of a {side}³ grid are distinct");
            for w in keyed.windows(2) {
                let diffs = [0, 1, 2].map(|k| w[0].1[k].abs_diff(w[1].1[k]));
                let moved = diffs.iter().filter(|&&d| d != 0).count();
                assert!(moved == 1 && diffs.contains(&(1 << shift)), "{:?} → {:?} is not a neighbour step", w[0].1, w[1].1);
            }
        }
    }

    #[test]
    fn slots_are_a_permutation() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [8, 6, 5]);
        let excluded = vec![false; mesh.cells()];
        let lines = lines_of(&mesh, &Z0_WALL, &excluded);
        let layout = Layout::new(&mesh, &lines).expect("layout");
        for (s, &c) in layout.cell_of_slot().iter().enumerate() {
            if c != NO_CELL {
                assert_eq!(layout.slot_of_cell()[c as usize] as usize, s);
            }
        }
        for c in 0..mesh.cells() {
            assert_eq!(layout.cell_of_slot()[layout.slot_of_cell()[c] as usize] as usize, c);
        }
        let padding = layout.cell_of_slot().iter().filter(|&&c| c == NO_CELL).count();
        assert!((layout.padding() * layout.slots() as f64 - padding as f64).abs() < 1e-9);
        println!("padding of the wall-line layout: {:.4}", layout.padding());
    }

    #[test]
    fn a_line_runs_down_its_lane() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [8, 6, 5]);
        let excluded = vec![false; mesh.cells()];
        let lines = lines_of(&mesh, &Z0_WALL, &excluded);
        let layout = Layout::new(&mesh, &lines).expect("layout");
        let slots = layout.cell_of_slot();
        let mut lanes = 0;
        for chunk in layout.chunks() {
            let base = chunk.base as usize;
            let layers = chunk.layers as usize;
            for j in 0..LANES {
                let lane: Vec<u32> = (0..layers).map(|i| slots[base + i * LANES + j]).collect();
                if j >= chunk.lines as usize {
                    assert!(lane.iter().all(|&c| c == NO_CELL), "lane {j} past the chunk's lines is padding");
                    continue;
                }
                lanes += 1;
                let len = lane.iter().take_while(|&&c| c != NO_CELL).count();
                assert!(len > 0 && lane[len..].iter().all(|&c| c == NO_CELL), "lane {j} is a prefix of cells then padding");
                assert!((0..lines.count()).any(|k| lines.line(k) == &lane[..len]), "lane {j} is one line of the lines, in order");
            }
        }
        assert_eq!(lanes, lines.count(), "every line has one lane");
    }

    #[test]
    fn one_cell_lines_follow_the_columns() {
        let mesh = box_mesh(ElementKind::Wedge6, [1.0, 1.0, 1.0], [8, 6, 5]);
        let walls = [false, false, true, false, false, false];
        let excluded = vec![false; mesh.cells()];
        let lines = lines_of(&mesh, &walls, &excluded);
        assert_eq!(lines.longest(), 1, "every line of the wedge box is one cell");
        let layout = Layout::new(&mesh, &lines).expect("layout");
        let cells = mesh.cells();
        assert!(layout.chunks().iter().all(|c| c.layers == 1), "one-cell lines have one layer");
        assert_eq!(layout.chunks().len(), cells.div_ceil(LANES), "one chunk per 64 cells");
        let padding = layout.cell_of_slot().iter().filter(|&&c| c == NO_CELL).count();
        assert_eq!(padding, layout.chunks().len() * LANES - cells, "no padding but the last chunk's");
    }

    #[test]
    fn receivers_come_last() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [8, 6, 5]);
        let excluded = receivers(&mesh, &[1]).expect("receivers");
        let lines = lines_of(&mesh, &Z0_WALL, &excluded);
        let layout = Layout::new(&mesh, &lines).expect("layout");
        let recv: Vec<usize> = (0..mesh.cells()).filter(|&c| excluded[c]).collect();
        assert!(!recv.is_empty(), "the receiver port has cells");
        let first = layout.slots() - recv.len();
        for (i, &c) in recv.iter().enumerate() {
            assert_eq!(layout.slot_of_cell()[c] as usize, first + i, "receiver {c} is in the last slots, ascending");
            assert_eq!(layout.cell_of_slot()[first + i] as usize, c);
        }
    }

    /// Single cells along the Hilbert key fill each chunk with a compact block: more faces stay inside a chunk than in row order.
    #[test]
    fn hilbert_order_is_local() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [32, 32, 1]);
        let excluded = vec![false; mesh.cells()];
        let lines = lines_of(&mesh, &[false; 6], &excluded);
        let layout = Layout::new(&mesh, &lines).expect("layout");
        let (mut hilbert_inside, mut identity_inside) = (0usize, 0usize);
        let (mut hilbert_sum, mut identity_sum, mut count) = (0.0, 0.0, 0usize);
        for face in mesh.faces() {
            let Side::Cell { cell, .. } = face.side else { continue };
            let (owner, cell) = (face.owner as usize, cell as usize);
            let (sp, sn) = (layout.slot_of_cell()[owner] as usize, layout.slot_of_cell()[cell] as usize);
            hilbert_inside += usize::from(sp / LANES == sn / LANES);
            identity_inside += usize::from(owner / LANES == cell / LANES);
            hilbert_sum += sp.abs_diff(sn) as f64;
            identity_sum += owner.abs_diff(cell) as f64;
            count += 1;
        }
        println!(
            "interior faces inside one chunk: Hilbert {hilbert_inside}, identity {identity_inside} of {count}; mean slot distance {:.3} and {:.3}",
            hilbert_sum / count as f64,
            identity_sum / count as f64
        );
        // 16 squares of 8×8 cells with 112 faces inside each; row order: two rows per chunk, 992 x-faces + 512 y-faces.
        assert_eq!(hilbert_inside, 1792);
        assert_eq!(identity_inside, 1504);
    }

    #[test]
    fn faces_follow_their_owners() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [8, 6, 5]);
        let excluded = vec![false; mesh.cells()];
        let lines = lines_of(&mesh, &Z0_WALL, &excluded);
        let layout = Layout::new(&mesh, &lines).expect("layout");
        let mut seen = vec![false; mesh.faces().len()];
        for &f in layout.face_order() {
            let slot = seen.get_mut(f as usize).expect("face index in range");
            assert!(!*slot, "face {f} appears once");
            *slot = true;
        }
        assert!(seen.iter().all(|&s| s), "face order is a permutation");
        let owner_slot = |f: &u32| layout.slot_of_cell()[mesh.faces()[*f as usize].owner as usize];
        assert!(layout.face_order().windows(2).all(|w| owner_slot(&w[0]) <= owner_slot(&w[1])));
    }

    /// Every order packs the cells into a layout: slots and cells invert each other, and every lane is one line.
    #[test]
    fn every_order_is_a_layout() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [8, 6, 5]);
        let excluded = vec![false; mesh.cells()];
        let lines = lines_of(&mesh, &Z0_WALL, &excluded);
        for order in [Order::Mesh, Order::Shuffled] {
            let layout = Layout::with_order(&mesh, &lines, order).expect("layout");
            for c in 0..mesh.cells() {
                assert_eq!(layout.cell_of_slot()[layout.slot_of_cell()[c] as usize] as usize, c, "{order:?}");
            }
            let mut lanes = 0;
            for chunk in layout.chunks() {
                let base = chunk.base as usize;
                for j in 0..chunk.lines as usize {
                    let lane: Vec<u32> = (0..chunk.layers as usize).map(|i| layout.cell_of_slot()[base + i * LANES + j]).collect();
                    let len = lane.iter().take_while(|&&c| c != NO_CELL).count();
                    assert!(len > 0 && lane[len..].iter().all(|&c| c == NO_CELL), "{order:?}: lane {j} is cells then padding");
                    assert!((0..lines.count()).any(|k| lines.line(k) == &lane[..len]), "{order:?}: lane {j} is one line");
                    lanes += 1;
                }
            }
            assert_eq!(lanes, lines.count(), "{order:?}: every line has one lane");
        }
    }

    /// Interior faces whose two cells share a chunk.
    fn faces_in_one_chunk(mesh: &Mesh, layout: &Layout) -> usize {
        let chunk = |c: u32| layout.slot_of_cell()[c as usize] as usize / LANES;
        mesh.faces()
            .iter()
            .filter(|face| matches!(face.side, Side::Cell { .. }))
            .filter(|face| match face.side {
                Side::Cell { cell, .. } => chunk(face.owner) == chunk(cell),
                _ => false,
            })
            .count()
    }

    /// A shuffled order loses the blocks the mesh order keeps, and the Hilbert order keeps the most.
    #[test]
    fn shuffling_loses_the_blocks() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [32, 32, 1]);
        let excluded = vec![false; mesh.cells()];
        let lines = lines_of(&mesh, &[false; 6], &excluded);
        let inside = |order: Order| faces_in_one_chunk(&mesh, &Layout::with_order(&mesh, &lines, order).expect("layout"));
        let (shuffled, in_mesh_order, hilbert) = (inside(Order::Shuffled), inside(Order::Mesh), inside(Order::Hilbert));
        assert!(shuffled < in_mesh_order && in_mesh_order < hilbert, "shuffled {shuffled}, mesh {in_mesh_order}, Hilbert {hilbert}");
    }
}
