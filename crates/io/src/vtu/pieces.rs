//! Partitioned grids: the PVTU index of one time and the serial pieces it lists, joined into one
//! frame.
//!
//! **Points stay the piece's own.** A point's index means nothing outside its piece, so the joined
//! grid has every piece's points one after another. Points of two pieces at the same place are not
//! welded: their values may differ.
//!
//! **Each cell counts once.** A piece may repeat cells another piece owns and marks them in the
//! cell array `vtkGhostType`, whose bit 1 is a duplicate (`vtkDataSetAttributes::DUPLICATECELL`,
//! [ghost arrays](https://vtk.org/doc/nightly/html/classvtkDataSetAttributes.html)). Those copies
//! are left out, with the points only they use. Where the files do not settle who owns a cell the
//! index is refused: a ghost level without the array, another bit in it, or the same cell in two
//! pieces and a ghost in neither.
//!
//! **The arrays agree.** Every piece has the arrays the index declares, and the same arrays with
//! the same component counts as the pieces before it.

use std::collections::{BTreeMap, BTreeSet};
use std::hash::{DefaultHasher, Hash, Hasher};

use fieldcraft_model::units::Unit;
use roxmltree::Node;

use super::{attr, bad, components, decode, document_frame, index_document, one, reference, root};
use crate::external::{Cell, FRAME_BYTES, Field, Frame, Grid, MAX_CELLS, MAX_FRAME_BYTES, MAX_POINTS, charge_storage};
use crate::{Error, Result};

/// The most pieces one index may list.
pub const MAX_PIECES: usize = 4096;

/// The array that marks ghost cells and points, 0 for the piece's own.
const GHOSTS: &str = "vtkGhostType";
/// Its value for a copy of what another piece owns.
const DUPLICATE: f64 = 1.0;

/// Component counts by array name.
type Arrays = BTreeMap<String, usize>;

/// What a PVTU index lists.
#[derive(Debug, Clone, PartialEq)]
pub struct Index {
    /// The pieces' files, relative to the index, in its order.
    pub files: Vec<String>,
    /// Whether the index says its pieces carry ghost cells.
    ghosts: bool,
    point_arrays: Arrays,
    cell_arrays: Arrays,
}

/// Read a PVTU index. The caller confines each file to the index's directory and reads it.
pub fn index(bytes: &[u8]) -> Result<Index> {
    let doc = index_document(bytes)?;
    let grid = one(root(&doc, "PUnstructuredGrid")?, "PUnstructuredGrid")?;
    let mut files = Vec::new();
    for piece in grid.children().filter(|n| n.has_tag_name("Piece")) {
        if files.len() >= MAX_PIECES {
            return Err(Error::Limit(format!("a PVTU lists more than {MAX_PIECES} pieces")));
        }
        let file = reference(piece, "Source", &["vtu"])?;
        if files.contains(&file) {
            return Err(bad(format!("the PVTU lists the piece {file} twice")));
        }
        files.push(file);
    }
    if files.is_empty() {
        return Err(bad("PVTU has no Piece"));
    }
    // One piece is the whole grid, whatever the index says of its arrays.
    if files.len() == 1 {
        return Ok(Index { files, ghosts: false, point_arrays: Arrays::new(), cell_arrays: Arrays::new() });
    }
    let ghosts = grid.attribute("GhostLevel").unwrap_or("0").trim().parse::<u32>().map_err(|_| bad("GhostLevel must be a whole number"))? > 0;
    let declared = |tag: &str| -> Result<Arrays> {
        let mut arrays = Arrays::new();
        if !grid.children().any(|n| n.has_tag_name(tag)) {
            return Ok(arrays);
        }
        for node in one(grid, tag)?.children().filter(|n| n.has_tag_name("PDataArray")) {
            let name = attr(node, "Name")?;
            if arrays.insert(name.to_owned(), components(node)?).is_some() {
                return Err(bad(format!("{tag} declares an array twice")));
            }
        }
        arrays.remove(GHOSTS);
        Ok(arrays)
    };
    let (point_arrays, cell_arrays) = (declared("PPointData")?, declared("PCellData")?);
    Ok(Index { files, ghosts, point_arrays, cell_arrays })
}

/// The pieces of one index, joined as they are read.
#[derive(Debug)]
pub struct Joiner<'a> {
    index: &'a Index,
    unit: Option<&'a Unit>,
    budget: usize,
    frame: Frame,
    /// The file and number of cells of each piece, in order.
    owned: Vec<(&'a str, usize)>,
    /// The identity of each ghost cell left out, to check it against an owner in the joined grid.
    ghost_places: Vec<CellPlace>,
}

impl<'a> Joiner<'a> {
    /// Join the pieces of `index` as the frame at `time`, within `remaining` bytes of storage.
    pub fn new(index: &'a Index, time: f64, remaining: usize, unit: Option<&'a Unit>) -> Result<Joiner<'a>> {
        let mut budget = remaining.min(MAX_FRAME_BYTES);
        charge_storage(&mut budget, FRAME_BYTES)?;
        let frame = Frame {
            time,
            displacement_unit: unit.cloned(),
            grid: Grid { points: Vec::new(), cells: Vec::new() },
            point_data: BTreeMap::new(),
            cell_data: BTreeMap::new(),
        };
        Ok(Joiner { index, unit, budget, frame, owned: Vec::new(), ghost_places: Vec::new() })
    }

    /// Add the piece `file`, whose contents are `bytes`.
    pub fn add(&mut self, file: &'a str, bytes: &[u8]) -> Result<()> {
        // A process without a part of the grid writes an empty piece.
        let Some(piece) = document_frame(bytes, |vtk, payload| decode(vtk, payload, self.frame.time, self.budget, MAX_FRAME_BYTES, self.unit))?
        else {
            // An empty piece keeps no data, but its declared arrays must still be the index's.
            let (point, cell) = document_frame(bytes, |vtk, _| empty_arrays(vtk))?;
            same_arrays("point", &self.index.point_arrays, None, &point)?;
            same_arrays("cell", &self.index.cell_arrays, None, &cell)?;
            return Ok(());
        };
        // Filtering holds the decoded piece and its filtered copy at once, so the decoded size must fit.
        let mut live = self.budget;
        charge_storage(&mut live, piece.storage_bytes())?;
        let (piece, ghosts) = owned_part(piece, self.index.ghosts)?;
        let first = self.owned.is_empty();
        for (place, declared, joined, own) in [
            ("point", &self.index.point_arrays, &self.frame.point_data, &piece.point_data),
            ("cell", &self.index.cell_arrays, &self.frame.cell_data, &piece.cell_data),
        ] {
            same_arrays(place, declared, (!first).then_some(joined), own)?;
        }
        charge_storage(&mut self.budget, piece.storage_bytes())?;
        let grid = &mut self.frame.grid;
        let start = grid.points.len();
        if start + piece.grid.points.len() > MAX_POINTS || grid.cells.len() + piece.grid.cells.len() > MAX_CELLS {
            return Err(Error::Limit(format!("the pieces have more than {MAX_POINTS} points or {MAX_CELLS} cells together")));
        }
        self.owned.push((file, piece.grid.cells.len()));
        self.ghost_places.extend(ghosts);
        // At most MAX_POINTS, so the offset fits.
        let offset = start as u32;
        grid.points.extend(piece.grid.points);
        grid.cells.extend(piece.grid.cells.into_iter().map(|mut c| {
            c.points.iter_mut().for_each(|p| *p += offset);
            c
        }));
        for (joined, own) in [(&mut self.frame.point_data, piece.point_data), (&mut self.frame.cell_data, piece.cell_data)] {
            for (name, field) in own {
                match joined.get_mut(&name) {
                    Some(all) => all.values.extend(field.values),
                    None => {
                        joined.insert(name, field);
                    }
                }
            }
        }
        Ok(())
    }

    /// The frame of every piece, and the number of ghost cells left out of it.
    pub fn finish(self) -> Result<(Frame, usize)> {
        self.frame.check()?;
        let owners: BTreeSet<CellPlace> = self.frame.grid.cells.iter().map(|c| cell_place(&self.frame.grid, c)).collect();
        if self.ghost_places.iter().any(|ghost| !owners.contains(ghost)) {
            return Err(bad("a ghost cell has no owner among the pieces: its copy is refused rather than dropped"));
        }
        let ghost_cells = self.ghost_places.len();
        if let Some((a, b)) = shared_cell(&self.frame.grid, &self.owned) {
            return Err(bad(format!("a cell of piece {a} is also in piece {b}, and neither marks it as a ghost: its owner is ambiguous")));
        }
        Ok((self.frame, ghost_cells))
    }
}

/// Whether each of `n` items is a ghost, from the array taken out of `fields`; `None` without it.
fn take_ghosts(fields: &mut BTreeMap<String, Field>, what: &str) -> Result<Option<Vec<bool>>> {
    let Some(marks) = fields.remove(GHOSTS) else { return Ok(None) };
    if marks.components != 1 {
        return Err(bad(format!("the {what} array {GHOSTS} must have one component")));
    }
    let ghost = |v: &f64| match *v {
        0.0 => Ok(false),
        DUPLICATE => Ok(true),
        other => Err(bad(format!("a {what} has {GHOSTS} {other}, which does not say who owns it; 0 (owned) and 1 (duplicate) are read"))),
    };
    marks.values.iter().map(ghost).collect::<Result<Vec<_>>>().map(Some)
}

/// The identity of a cell: its type and its points' coordinates, sorted, so one cell in two pieces matches.
type CellPlace = (u8, Vec<[u64; 3]>);

fn cell_place(grid: &Grid, c: &Cell) -> CellPlace {
    // Adding zero turns −0 into 0.
    let mut at: Vec<[u64; 3]> = c.points.iter().filter_map(|p| grid.points.get(*p as usize)).map(|p| p.map(|x| (x + 0.0).to_bits())).collect();
    at.sort_unstable();
    (c.vtk_type, at)
}

/// `piece` without its ghost cells and the points only they use, and the identity of those cells.
fn owned_part(mut piece: Frame, expected: bool) -> Result<(Frame, Vec<CellPlace>)> {
    let cells = take_ghosts(&mut piece.cell_data, "cell")?;
    let points = take_ghosts(&mut piece.point_data, "point")?;
    if cells.is_none() && expected && !piece.grid.cells.is_empty() {
        return Err(bad(format!("the index gives its pieces ghost cells, but this piece has no {GHOSTS} cell array to tell them by")));
    }
    let owned: Vec<bool> = cells.map_or_else(|| vec![true; piece.grid.cells.len()], |g| g.into_iter().map(|g| !g).collect());
    let ghosts: Vec<CellPlace> = piece.grid.cells.iter().zip(&owned).filter(|(_, o)| !**o).map(|(c, _)| cell_place(&piece.grid, c)).collect();
    // Without ghost cells the piece is kept as it is, unless it marks ghost points that must go.
    if ghosts.is_empty() && !points.as_ref().is_some_and(|p| p.iter().any(|c| *c)) {
        return Ok((piece, Vec::new()));
    }
    let (mut in_owned, mut in_ghost) = (vec![false; piece.grid.points.len()], vec![false; piece.grid.points.len()]);
    for (cell, owned) in piece.grid.cells.iter().zip(&owned) {
        let used = if *owned { &mut in_owned } else { &mut in_ghost };
        for p in &cell.points {
            if let Some(u) = used.get_mut(*p as usize) {
                *u = true;
            }
        }
    }
    // A point in no cell stays unless it is itself a copy.
    let copies = points.unwrap_or_else(|| vec![false; in_owned.len()]);
    let kept: Vec<bool> = in_owned.iter().zip(&in_ghost).zip(&copies).map(|((own, ghost), copy)| *own || !(*ghost || *copy)).collect();
    let mut next = 0u32;
    let renumbered: Vec<u32> = kept
        .iter()
        .map(|k| {
            let at = next;
            next += u32::from(*k);
            at
        })
        .collect();
    let grid = Grid {
        points: select(piece.grid.points, &kept),
        cells: select(piece.grid.cells, &owned)
            .into_iter()
            .map(|c| Cell { vtk_type: c.vtk_type, points: c.points.iter().filter_map(|p| renumbered.get(*p as usize).copied()).collect() })
            .collect(),
    };
    let part = |fields: BTreeMap<String, Field>, keep: &[bool]| {
        let part = |f: Field| {
            let tuples = f.values.chunks(usize::from(f.components).max(1)).zip(keep).filter(|(_, k)| **k);
            Field { components: f.components, values: tuples.flat_map(|(t, _)| t.iter().copied()).collect() }
        };
        fields.into_iter().map(|(name, f)| (name, part(f))).collect::<BTreeMap<_, _>>()
    };
    let (point_data, cell_data) = (part(piece.point_data, &kept), part(piece.cell_data, &owned));
    Ok((Frame { time: piece.time, displacement_unit: piece.displacement_unit, grid, point_data, cell_data }, ghosts))
}

fn select<T>(items: Vec<T>, keep: &[bool]) -> Vec<T> {
    items.into_iter().zip(keep).filter(|(_, k)| **k).map(|(item, _)| item).collect()
}

/// The names and component counts of the arrays an empty piece declares, with no values.
fn empty_arrays(vtk: Node<'_, '_>) -> Result<(BTreeMap<String, Field>, BTreeMap<String, Field>)> {
    let piece = one(one(vtk, "UnstructuredGrid")?, "Piece")?;
    let declared = |tag: &str| -> Result<BTreeMap<String, Field>> {
        let mut out = BTreeMap::new();
        let Some(data) = piece.children().find(|n| n.has_tag_name(tag)) else { return Ok(out) };
        for node in data.children().filter(|n| n.has_tag_name("DataArray")) {
            let name = attr(node, "Name")?;
            let components = u8::try_from(components(node)?).map_err(bad)?;
            if out.insert(name.to_owned(), Field { components, values: Vec::new() }).is_some() {
                return Err(bad(format!("{tag} declares the array `{}` twice", name.escape_debug())));
            }
        }
        Ok(out)
    };
    Ok((declared("PointData")?, declared("CellData")?))
}

/// Refuse a piece whose arrays are not the declared ones or not those of the pieces before it.
fn same_arrays(place: &str, declared: &Arrays, joined: Option<&BTreeMap<String, Field>>, own: &BTreeMap<String, Field>) -> Result<()> {
    let described = |n: Option<usize>| n.map_or("is missing".to_string(), |n| format!("has {n} component(s)"));
    let differs = |name: &str, want: Option<usize>, by: &str| {
        let got = own.get(name).map(|f| usize::from(f.components));
        if got == want {
            return Ok(());
        }
        Err(bad(format!("the {place} array `{}` {} here but {} in {by}", name.escape_debug(), described(got), described(want))))
    };
    declared.iter().try_for_each(|(name, n)| differs(name, Some(*n), "the index"))?;
    let Some(joined) = joined else { return Ok(()) };
    let component_count = |name: &String| joined.get(name).map(|f| usize::from(f.components));
    joined.keys().chain(own.keys()).try_for_each(|name| differs(name, component_count(name), "the pieces before it"))
}

/// The files of two pieces that both hold the same cell: one type at exactly the same points. The
/// first such cell in the grid's order.
fn shared_cell<'a>(grid: &Grid, owned: &[(&'a str, usize)]) -> Option<(&'a str, &'a str)> {
    let place = |c: &Cell| cell_place(grid, c);
    let pieces = owned.iter().enumerate().flat_map(|(k, (_, n))| std::iter::repeat_n(k, *n));
    let mut order: Vec<(u64, usize, usize)> = grid
        .cells
        .iter()
        .zip(pieces)
        .enumerate()
        .map(|(i, (c, piece))| {
            let mut hasher = DefaultHasher::new();
            place(c).hash(&mut hasher);
            (hasher.finish(), i, piece)
        })
        .collect();
    order.sort_unstable();
    let mut first: Option<(usize, usize, usize)> = None;
    for pair in order.windows(2) {
        let [(ha, a, pa), (hb, b, pb)] = pair else { continue };
        if ha == hb
            && pa != pb
            && first.is_none_or(|(f, _, _)| *a < f)
            && let (Some(x), Some(y)) = (grid.cells.get(*a), grid.cells.get(*b))
            && place(x) == place(y)
        {
            first = Some((*a, *pa, *pb));
        }
    }
    let (_, a, b) = first?;
    Some((owned.get(a)?.0, owned.get(b)?.0))
}
