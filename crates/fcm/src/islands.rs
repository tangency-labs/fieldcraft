//! The separate pieces of material in a cell.
//!
//! A cell carries one polynomial, and a polynomial cannot tell the two sides of a narrow gap
//! apart: where one cell holds the two flanges of a sheet metal corner, the two jaws of a slit
//! clamp or two fins of a heat sink, its unknowns would join them, and the part would be solved
//! as if the gap were welded shut. So the material of a cut cell is sorted into its *islands*,
//! the pieces that are not connected inside the cell, and every island gets shape functions of
//! its own on the cell: the cell is laid over itself once per island, each copy integrated over
//! its island alone (A. Hansbo, P. Hansbo, *A finite element method for the simulation of strong
//! and weak discontinuities in solid mechanics*, Comput. Methods Appl. Mech. Engrg.
//! 193(33–35):3523–3540, 2004; the same space as the phantom nodes of J.-H. Song, P. M. A.
//! Areias, T. Belytschko, *A method for dynamic crack and shear band propagation with phantom
//! nodes*, Int. J. Numer. Methods Engrg. 67(6):868–893, 2006). Two islands of neighbouring cells
//! share the functions of the face between them where the material goes on from the one into
//! the other ([`links`]), and only there (`space.rs`).
//!
//! # Islands
//! The surface in the cell bounds its material, so the islands are found from the surface:
//! 1. The triangles that have a piece in the cell are grouped by the edges they share that
//!    touch the cell, its boundary included ([`sheets`]): one group is one connected sheet of
//!    surface, with material behind all of it. One group is one island, and most cut cells stop
//!    here. The boundary counts so that a face of the part in a plane of the cell is joined to
//!    its walls; it also makes one sheet of two flanks that meet in an edge lying in a face of
//!    the cell, and the cell then holds them as one island, as a cell at the root of a gap
//!    does.
//! 2. Two groups bound the same island when material joins them. The quadrature of the cell
//!    ([`crate::grid`]) says so: a segment of a line that lies inside the part and ends on two
//!    triangles joins their groups (the two faces of a plate, the inside and the outside of a
//!    bend). A segment that ends on no triangle belongs to the group of the nearest piece of
//!    surface: no surface lies between a point and the surface nearest to it.
//! 3. Groups that are still apart are joined when a straight line between a point of the one's
//!    material and a point of the other's crosses no triangle. At most [`MOST_SAMPLES`] points
//!    of a group's material are kept for this.
//! 4. A group no material was found behind (a face of the part in a face of the cell, on which
//!    no line of the quadrature ends, or a sliver between the lines) goes with the group whose
//!    material a straight line reaches from a point just behind one of its largest pieces,
//!    and with the largest group where no such line is found. That is a guess, so its pieces
//!    of surface are kept ([`CutLeaf::unplaced`]), and a support or a load on one is refused.
//!
//! Steps 2 to 4 are those of a cell left to the quadrature ([`quadrature`]). A cell that is
//! integrated from its triangles, as most are, sorts the sheets of step 1 into islands by the
//! sign of each sheet's volume and by counts of crossings from a point just behind a sheet
//! (`exact.rs`, *Islands*), with no line of a quadrature; a sheet with no volume of its own
//! goes with the largest island there too where no such point tells.
//!
//! A joining in steps 2 and 3 is a proof that the two groups bound one piece of material, to
//! the tolerances of the lines: where a segment ends, and on which triangle, is rounded
//! arithmetic ([`grid::Span`]), and a line within [`NEAR`] of a triangle counts as crossing
//! it. Step 4 takes the point just behind the group for material that the group bounds, and
//! where no line from it is found the largest group is assumed, not proved.
//! What is left apart is separated by the surface on every line that was tried: a gap. A piece
//! of material that is connected only around a corner no line was tried on would be taken for
//! two islands; its functions then still join in every neighbouring cell its material goes on
//! into.

use std::cmp::Ordering;
use std::collections::BTreeSet;

use crate::grid::{self, NO_TRIANGLE, Piece, Triangles, cross, dot, sub};
use crate::inside::Solid;
use crate::moments::{Moments, Tables};
use crate::reach::{Corners, holds, point, touches};
use crate::refine::Tree;
use crate::space::Kind;
use crate::{Error, Result};

/// Barycentric coordinates and positions along a segment within this much of a triangle's edge
/// or of the segment's ends count as crossing: a line through an edge two triangles share must
/// not slip between them by rounding, and a line that is taken to cross is the safe mistake.
const NEAR: f64 = 1e-9; // unit-factors: barycentric, relative to the triangle and the segment
/// Leaves whose gaps' sides one task finds ([`sides`]).
const LEAVES: usize = 16;
/// Points kept of each group's material for the module's third step ([`quadrature`]). A cap on
/// work, chosen and derived from nothing: two groups are tried with every pair of their
/// points, so more points try more lines and find more joinings around corners, at a cost that
/// grows with the square of this.
const MOST_SAMPLES: usize = 16;

/// Disjoint sets of the indices `0..len`.
#[derive(Debug, Clone)]
pub(crate) struct Sets {
    parent: Vec<u32>,
}

impl Sets {
    pub fn new(len: usize) -> Sets {
        Sets { parent: (0..len as u32).collect() }
    }

    /// The representative of the set `i` is in: the lowest index of the set.
    pub fn find(&mut self, i: usize) -> usize {
        let mut root = i;
        // Bounded by the number of indices: the parents lead strictly down.
        for _ in 0..self.parent.len() {
            let Some(&up) = self.parent.get(root) else { return i };
            if up as usize == root {
                break;
            }
            root = up as usize;
        }
        let mut at = i;
        while at != root {
            let Some(up) = self.parent.get_mut(at) else { break };
            at = std::mem::replace(up, root as u32) as usize;
        }
        root
    }

    /// Make the sets of `a` and `b` one; `(kept, absorbed)` when they were two.
    pub fn join(&mut self, a: usize, b: usize) -> Option<(usize, usize)> {
        let (a, b) = (self.find(a), self.find(b));
        if a == b {
            return None;
        }
        let (kept, absorbed) = (a.min(b), a.max(b));
        if let Some(up) = self.parent.get_mut(absorbed) {
            *up = kept as u32;
        }
        Some((kept, absorbed))
    }
}

/// Whether the segment from `p` to `q` crosses the triangle (T. Möller, B. Trumbore, *Fast,
/// minimum storage ray-triangle intersection*, J. Graphics Tools 2(1):21–28, 1997), within
/// [`NEAR`]. A segment in the triangle's plane does not cross it.
pub(crate) fn crosses(p: [f64; 3], q: [f64; 3], triangle: &[[f64; 3]; 3]) -> bool {
    let [a, b, c] = *triangle;
    let (along, first, second) = (sub(q, p), sub(b, a), sub(c, a));
    let h = cross(along, second);
    let determinant = dot(first, h);
    if determinant == 0.0 || !determinant.is_finite() {
        return false;
    }
    let s = sub(p, a);
    let u = dot(s, h) / determinant;
    let g = cross(s, first);
    let v = dot(along, g) / determinant;
    let t = dot(second, g) / determinant;
    u >= -NEAR && v >= -NEAR && u + v <= 1.0 + NEAR && (-NEAR..=1.0 + NEAR).contains(&t)
}

/// Whether the straight line from `p` to `q` crosses none of the triangles `reach`.
fn clear(p: [f64; 3], q: [f64; 3], reach: &[u32], surface: &Triangles) -> bool {
    !reach.iter().any(|t| surface.corners.get(*t as usize).is_some_and(|triangle| crosses(p, q, triangle)))
}

/// The square of the distance from `p` to a triangle.
pub(crate) fn distance_squared(p: [f64; 3], triangle: &[[f64; 3]; 3]) -> f64 {
    let d = sub(p, closest_point(p, triangle));
    dot(d, d)
}

/// The point of a triangle closest to `p` (C. Ericson, *Real-Time Collision Detection*, Morgan
/// Kaufmann 2005, section 5.1.5: by the Voronoi region of the triangle the point is in).
fn closest_point(p: [f64; 3], triangle: &[[f64; 3]; 3]) -> [f64; 3] {
    let [a, b, c] = *triangle;
    let (ab, ac, ap) = (sub(b, a), sub(c, a), sub(p, a));
    let away = |x: [f64; 3]| {
        let d = sub(p, x);
        dot(d, d)
    };
    let on = |from: [f64; 3], along: [f64; 3], s: f64| [from[0] + s * along[0], from[1] + s * along[1], from[2] + s * along[2]];
    let (d1, d2) = (dot(ab, ap), dot(ac, ap));
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = sub(p, b);
    let (d3, d4) = (dot(ab, bp), dot(ac, bp));
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 && d1 - d3 > 0.0 {
        return on(a, ab, d1 / (d1 - d3));
    }
    let cp = sub(p, c);
    let (d5, d6) = (dot(ab, cp), dot(ac, cp));
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 && d2 - d6 > 0.0 {
        return on(a, ac, d2 / (d2 - d6));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && d4 - d3 >= 0.0 && d5 - d6 >= 0.0 && (d4 - d3) + (d5 - d6) > 0.0 {
        return on(b, sub(c, b), (d4 - d3) / ((d4 - d3) + (d5 - d6)));
    }
    let sum = va + vb + vc;
    if !(sum != 0.0 && sum.is_finite()) {
        // A triangle of no area: the nearest of its corners.
        let mut nearest = a;
        for corner in [b, c] {
            if away(corner) < away(nearest) {
                nearest = corner;
            }
        }
        return nearest;
    }
    let (v, w) = (vb / sum, vc / sum);
    [a[0] + v * ab[0] + w * ac[0], a[1] + v * ab[1] + w * ac[1], a[2] + v * ab[2] + w * ac[2]]
}

/// The piece nearest to `x` (the first of several as near).
fn nearest(pieces: &[Piece], x: [f64; 3]) -> Option<usize> {
    let mut best: Option<(usize, f64)> = None;
    for (index, piece) in pieces.iter().enumerate() {
        let distance = distance_squared(x, &piece.corners);
        if best.is_none_or(|(_, least)| distance < least) {
            best = Some((index, distance));
        }
    }
    best.map(|(index, _)| index)
}

/// The island of a cell that holds the point `x` of the cell's material: the island of the
/// piece of surface nearest to it (no surface lies between a point and the surface nearest to
/// it, so that piece bounds the material the point is in). `of_piece` is the island of each of
/// the cell's `pieces` ([`CutLeaf::of_piece`]); a cell of one island has none, and the island
/// is 0.
pub(crate) fn island_at(pieces: &[Piece], of_piece: &[u16], x: [f64; 3]) -> usize {
    if of_piece.is_empty() {
        return 0;
    }
    nearest(pieces, x).and_then(|piece| of_piece.get(piece)).map_or(0, |island| usize::from(*island))
}

/// The sheets of surface in a cell ([`sheets`]).
#[derive(Debug, Clone)]
pub(crate) struct Sheets {
    /// The triangles that have a piece in the cell, in increasing order.
    pub owned: Vec<u32>,
    /// Their sets by the edges they share that touch the cell: a sheet is a set, named by the
    /// first of its triangles.
    pub sets: Sets,
    /// The number of those sets.
    pub groups: usize,
}

impl Sheets {
    /// The most sets of moments the cell can keep beyond its first: none where it has one
    /// sheet, which is one piece of material, and else one for every sheet (a piece of
    /// material has a sheet of its own, but for the one the cell's highest corner is in).
    pub fn beyond(&self) -> usize {
        if self.groups > 1 { self.groups } else { 0 }
    }
}

/// The sheets of surface in the cell from `lo` to `hi`: the triangles that have a piece in it,
/// in increasing order, their sets by the edges they share that touch the cell (the module's
/// first step), and the number of those sets. Whether an edge touches the cell, its boundary
/// included, is decided exactly (`reach.rs`: the edge as a triangle of no area). Found once for
/// a cell, and read by both of its integrations.
///
/// Every sheet gets sums of its own, `k`³ numbers each (`k` Legendre polynomials along an
/// axis, [`Tables::k`]): a cell with more sheets than [`MOST_SHEET_NUMBERS`] has room for is
/// refused here, before a sum is allocated.
pub(crate) fn sheets(lo: [f64; 3], hi: [f64; 3], pieces: &[Piece], surface: &Triangles, k: usize) -> Result<Sheets> {
    let mut owned: Vec<u32> = pieces.iter().map(|piece| piece.triangle).collect();
    owned.sort_unstable();
    owned.dedup();
    let mut sets = Sets::new(owned.len());
    let mut groups = owned.len();
    for (i, t) in owned.iter().enumerate() {
        let (Some(corners), Some(across)) = (surface.corners.get(*t as usize), surface.across.get(*t as usize)) else { continue };
        for edge in 0..3 {
            let (from, to) = (corners[edge], corners[(edge + 1) % 3]);
            if let Ok(j) = owned.binary_search(&across[edge])
                && j > i
                && touches(&Corners::new(&[from, to, to])?, lo, hi)?
                && sets.join(i, j).is_some()
            {
                groups -= 1;
            }
        }
    }
    if groups > 1 && groups.saturating_mul(k.saturating_mul(k).saturating_mul(k)) > MOST_SHEET_NUMBERS {
        return Err(Error::Limit(format!(
            "a cell holds {groups} separate sheets of surface, more than the integrals of one cell are kept for at this degree (use a smaller cell size)"
        )));
    }
    Ok(Sheets { owned, sets, groups })
}

/// The numbers the sums of one cell's sheets of surface may hold ([`sheets`]). The triangles'
/// integration keeps a sum for every sheet, one for every island and the moments of every
/// island it returns, all three for a time (`exact.rs`); the quadrature keeps one for every
/// sheet with material behind it. A cap on memory, chosen and derived from nothing: 2²²
/// numbers are 32 MiB, three times that at the end of the triangles' integration, in every
/// thread that integrates a cell; the moments that are returned stay with the cell (what all
/// the cells of a solve keep of them has a cap of its own, `ISLAND_NUMBERS` in `solve.rs`).
/// At degree 8 it is 853 sheets in one cell, at degree 2 some 33 000. A cell of one sheet, or
/// of a part whose pieces are not told apart, has one sum whatever the cap.
pub(crate) const MOST_SHEET_NUMBERS: usize = 1 << 22;

/// The refusal of a cell that used up its looks ([`MOST_LINE_LOOKS`]).
pub(crate) fn too_many_sheets() -> Error {
    Error::Limit(
        "the surface has too many separate sheets in one cell to tell which of them bound one piece of material (use a smaller cell size)".into(),
    )
}

/// What the quadrature of a cut cell leaves behind.
#[derive(Debug, Clone)]
pub(crate) struct CutLeaf {
    /// The Legendre moments of the material of each island of the cell, in the cell's natural
    /// coordinates: at least one.
    pub inside: Vec<Moments>,
    /// Those of the cell's volume outside the part.
    pub outside: Moments,
    /// The quadrature points.
    pub points: usize,
    /// The island of each piece of surface the cell owns, in their order; empty when the cell
    /// has one island.
    pub of_piece: Vec<u16>,
    /// The pieces among them, by their place in that order, that were put with the cell's
    /// largest island for want of an island of their own: those of a sheet that holds no
    /// material of its own (a face of the part in a face of the cell, or a sheet around less
    /// than the rounding of the sums) and that no point behind it places, and those whose
    /// island holds less material than is told from none (`exact.rs`).
    /// A cell of one island has them as well, and they go with it. Empty when the cell has
    /// one sheet of surface, when its pieces are not told apart, and when it holds no
    /// material. A free piece of surface adds nothing to the
    /// cell's matrices; a support or a load on such a piece is refused (`solve.rs`). What
    /// reads the island of a piece otherwise ([`links`], [`sides`], [`island_at`]) takes it
    /// with the largest.
    pub unplaced: Vec<u32>,
    /// Whether the moments are exact, from the triangles in the cell (`exact.rs`), and not a
    /// quadrature's.
    pub exact: bool,
    /// Whether the quadrature's octree stopped at its depth where the surface is still curved
    /// ([`grid::visit_cut_quadrature`]).
    pub depth_limited: bool,
}

impl CutLeaf {
    pub fn islands(&self) -> usize {
        self.inside.len().max(1)
    }
}

/// The groups of a cell's triangles while its quadrature runs, each with the moments of the
/// material found behind it and a few points of that material.
struct Groups {
    sets: Sets,
    inside: Vec<Option<Moments>>,
    samples: Vec<Vec<[f64; 3]>>,
    /// The runs of points each group was given.
    runs: Vec<usize>,
}

impl Groups {
    fn join(&mut self, a: usize, b: usize) {
        let Some((kept, absorbed)) = self.sets.join(a, b) else { return };
        let moved = self.inside.get_mut(absorbed).and_then(Option::take);
        if let (Some(moved), Some(slot)) = (moved, self.inside.get_mut(kept)) {
            match slot {
                Some(total) => total.absorb(&moved),
                None => *slot = Some(moved),
            }
        }
        // The points of both, in turn, as many as one group keeps: a group's points stay
        // [`MOST_SAMPLES`] at most however many groups it is joined from, and each of the two
        // keeps points in it.
        let moved = self.samples.get_mut(absorbed).map(std::mem::take).unwrap_or_default();
        if let Some(samples) = self.samples.get_mut(kept) {
            let own = std::mem::take(samples);
            let mut turns = [own.into_iter(), moved.into_iter()];
            while samples.len() < MOST_SAMPLES {
                let before = samples.len();
                for points in &mut turns {
                    samples.extend(points.next());
                }
                if samples.len() == before {
                    break;
                }
            }
            samples.truncate(MOST_SAMPLES);
        }
        let moved = self.runs.get_mut(absorbed).map(std::mem::take).unwrap_or(0);
        if let Some(runs) = self.runs.get_mut(kept) {
            *runs += moved;
        }
    }

    fn weight(&self, root: usize) -> f64 {
        self.inside.get(root).and_then(Option::as_ref).map_or(0.0, Moments::total)
    }

    /// Whether no material was found behind the group.
    fn empty(&self, root: usize) -> bool {
        !(self.weight(root) > 0.0)
    }

    /// The groups, in the order of their lowest triangle (a group is named by it).
    fn roots(&mut self) -> Vec<usize> {
        (0..self.runs.len()).filter(|i| self.sets.find(*i) == *i).collect()
    }
}

/// Integrate the cut cell from `lo` to `hi`, of size `h`, and sort its material into islands:
/// from the triangles in the cell, exactly (`exact.rs`), wherever that decides them, and by
/// [`quadrature`] in the cells it leaves. `sheets` are the cell's sheets of surface
/// ([`sheets`]); with none the cell is one island whatever it holds.
#[allow(clippy::too_many_arguments)]
pub(crate) fn integrate(
    tables: &Tables,
    lo: [f64; 3],
    hi: [f64; 3],
    h: f64,
    reach: &[u32],
    pieces: &[Piece],
    surface: &Triangles,
    solid: &Solid,
    rules: [&[(f64, f64)]; 3],
    depth: usize,
    max_points: usize,
    sheets: Option<&Sheets>,
) -> Result<CutLeaf> {
    match crate::exact::integrate(tables, lo, hi, reach, pieces, surface, solid, [rules[1], rules[2]], sheets, MOST_LINE_LOOKS)? {
        Some(leaf) => Ok(leaf),
        None => quadrature(tables, lo, hi, h, reach, pieces, surface, solid, rules, depth, max_points, sheets, MOST_LINE_LOOKS),
    }
}

/// The cut cell from `lo` to `hi`, of size `h`, by quadrature ([`grid::visit_spans`]) and the
/// module's steps: what [`integrate`] falls back to, and what the exact moments are
/// tested against. The third step tries the pairs of groups again after each joining, so its
/// work grows faster than the number of groups, of which a cell of a part has few: every
/// triangle one of its lines, or one of the lines of the step after it and of the points that
/// step takes behind a group, is held against is taken from `looks` ([`MOST_LINE_LOOKS`]), and
/// a cell that uses them up refuses the solve.
/// `hi` is the corner as the grid has it, which the surface was sorted by:
/// `lo + h` can differ from it in its last bit, and which edges touch the cell is decided
/// exactly.
#[allow(clippy::too_many_arguments)]
pub(crate) fn quadrature(
    tables: &Tables,
    lo: [f64; 3],
    hi: [f64; 3],
    h: f64,
    reach: &[u32],
    pieces: &[Piece],
    surface: &Triangles,
    solid: &Solid,
    rules: [&[(f64, f64)]; 3],
    depth: usize,
    max_points: usize,
    sheets: Option<&Sheets>,
    looks: usize,
) -> Result<CutLeaf> {
    // The triangles that have a piece here, and their groups by the edges they share here.
    let Some(Sheets { owned, sets, .. }) = sheets.filter(|sheets| sheets.groups > 1) else {
        let (mut inside, mut outside) = (Moments::new(tables), Moments::new(tables));
        let (points, depth_limited) = grid::visit_cut_quadrature(lo, h, reach, surface, solid, rules, depth, max_points, |point| {
            if point.inside { inside.add(point.xi, point.weight) } else { outside.add(point.xi, point.weight) }
        })?;
        return Ok(CutLeaf { inside: vec![inside], outside, points, of_piece: Vec::new(), unplaced: Vec::new(), exact: false, depth_limited });
    };
    let slot = |t: u32| if t == NO_TRIANGLE { None } else { owned.binary_search(&t).ok() };

    // Several sheets of surface: the material behind each, joined where a line through the
    // material ends on two of them.
    let mut found =
        Groups { sets: sets.clone(), inside: vec![None; owned.len()], samples: vec![Vec::new(); owned.len()], runs: vec![0; owned.len()] };
    let mut outside = Moments::new(tables);
    let physical = |xi: [f64; 3]| [lo[0] + 0.5 * (xi[0] + 1.0) * h, lo[1] + 0.5 * (xi[1] + 1.0) * h, lo[2] + 0.5 * (xi[2] + 1.0) * h];
    let (points, depth_limited) = grid::visit_spans(lo, h, reach, surface, solid, rules, depth, max_points, |span| {
        if !span.inside {
            span.points.iter().for_each(|point| outside.add(point.xi, point.weight));
            return;
        }
        if span.points.is_empty() {
            return;
        }
        let mut middle = [0.0; 3];
        for point in span.points {
            for a in 0..3 {
                middle[a] += point.xi[a] / span.points.len() as f64;
            }
        }
        let middle = physical(middle);
        let group = match (slot(span.ends[0]), slot(span.ends[1])) {
            (Some(lower), Some(upper)) => {
                found.join(lower, upper);
                Some(lower)
            }
            (Some(end), None) | (None, Some(end)) => Some(end),
            (None, None) => nearest(pieces, middle).and_then(|piece| pieces.get(piece)).and_then(|piece| slot(piece.triangle)),
        };
        let Some(group) = group.map(|group| found.sets.find(group)) else { return };
        if let Some(moments) = found.inside.get_mut(group) {
            let moments = moments.get_or_insert_with(|| Moments::new(tables));
            span.points.iter().for_each(|point| moments.add(point.xi, point.weight));
        }
        // A few points of the group's material, spread over the runs: the first, the second, the
        // fourth, the eighth…
        if let (Some(runs), Some(samples)) = (found.runs.get_mut(group), found.samples.get_mut(group)) {
            *runs += 1;
            if runs.is_power_of_two() && samples.len() < MOST_SAMPLES {
                samples.push(middle);
            }
        }
    })?;

    // Groups still apart whose material a straight line joins. Every joining leaves one group
    // fewer, so the passes end.
    // What is left of the work the lines of this cell may do, and the steps behind the pieces
    // of a group with no material: each looks at every triangle that reaches the cell.
    let mut left = looks;
    for _ in 0..owned.len() {
        let apart: Vec<usize> = found.roots().into_iter().filter(|root| !found.empty(*root)).collect();
        let mut joined = None;
        'pairs: for (i, first) in apart.iter().enumerate() {
            for second in apart.iter().skip(i + 1) {
                let (Some(from), Some(to)) = (found.samples.get(*first), found.samples.get(*second)) else { continue };
                for p in from {
                    for q in to {
                        left = left.checked_sub(reach.len()).ok_or_else(too_many_sheets)?;
                        if clear(*p, *q, reach, surface) {
                            joined = Some((*first, *second));
                            break 'pairs;
                        }
                    }
                }
            }
        }
        let Some((first, second)) = joined else { break };
        found.join(first, second);
    }
    // A group no material was found behind is a face of the part in a face of the cell, on
    // which no line ends, or a sliver between the lines. It goes with the group whose material
    // a straight line reaches from a point just behind one of its largest pieces: that is the
    // material the group bounds. (The pieces of those groups, sorted once for the cell: such a
    // group is joined to another only in its own turn, so its pieces are the same then.)
    let empty: Vec<usize> = found.roots().into_iter().filter(|root| found.empty(*root)).collect();
    let sorted = if empty.is_empty() {
        Vec::new()
    } else {
        crate::exact::by_sheet(pieces, |piece| slot(piece.triangle).map(|group| found.sets.find(group)).filter(|root| found.empty(*root)))
    };
    for root in empty {
        let points = crate::exact::behind(pieces, &sorted, root, reach, surface, lo, hi, h, &mut left)?;
        let filled: Vec<usize> = found.roots().into_iter().filter(|other| !found.empty(*other)).collect();
        let mut bounded = None;
        'points: for x in &points {
            for other in &filled {
                for q in found.samples.get(*other).into_iter().flatten() {
                    left = left.checked_sub(reach.len()).ok_or_else(too_many_sheets)?;
                    if clear(*x, *q, reach, surface) {
                        bounded = Some(*other);
                        break 'points;
                    }
                }
            }
        }
        if let Some(other) = bounded {
            found.join(other, root);
        }
    }
    // And with the largest where no such line is found: a guess, so the pieces of such a
    // group are kept ([`CutLeaf::unplaced`]). Not in a cell that no material was found in:
    // there is none there for a piece to be wrongly put with, as the triangles have it.
    let all = found.roots();
    let largest = all.iter().copied().fold(None, |best: Option<usize>, root| match best {
        Some(best) if found.weight(best) >= found.weight(root) => Some(best),
        _ => Some(root),
    });
    let mut unplaced = Vec::new();
    if largest.is_some_and(|largest| found.weight(largest) > 0.0) {
        for (index, piece) in pieces.iter().enumerate() {
            if slot(piece.triangle).map(|group| found.sets.find(group)).is_some_and(|root| found.empty(root)) {
                unplaced.push(index as u32);
            }
        }
    }
    if let Some(largest) = largest {
        for root in all {
            if found.empty(root) {
                found.join(largest, root);
            }
        }
    }
    // The islands, in the order of their lowest triangle.
    let islands = found.roots();
    let mut inside = Vec::with_capacity(islands.len());
    for root in &islands {
        inside.push(found.inside.get_mut(*root).and_then(Option::take).unwrap_or_else(|| Moments::new(tables)));
    }
    if islands.len() <= 1 {
        return Ok(CutLeaf { inside, outside, points, of_piece: Vec::new(), unplaced, exact: false, depth_limited });
    }
    if islands.len() > usize::from(u16::MAX) {
        return Err(Error::Limit(format!("a cell holds {} separate pieces of material (use a smaller cell size)", islands.len())));
    }
    let of_piece = pieces
        .iter()
        .map(|piece| {
            let root = slot(piece.triangle).map(|group| found.sets.find(group));
            root.and_then(|root| islands.binary_search(&root).ok()).unwrap_or(0) as u16
        })
        .collect();
    Ok(CutLeaf { inside, outside, points, of_piece, unplaced, exact: false, depth_limited })
}

/// A cell that holds material, as [`links`] reads it: its box, the triangles of the surface
/// that touch the box, its boundary included ([`grid::Sorted::touching`]), the pieces of
/// surface it owns and the island of each ([`CutLeaf::of_piece`]; empty for one island).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Held<'a> {
    pub lo: [f64; 3],
    pub hi: [f64; 3],
    pub touching: &'a [u32],
    pub pieces: &'a [Piece],
    pub of_piece: &'a [u16],
}

/// The line in a cell's face that an edge of the surface there lies on ([`links`]): two edges
/// on one line are one edge of the part's cross-section, as two cells or two triangles have
/// it, whatever the last digits of their ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Line {
    /// An edge of a triangle that lies in the face's plane, by the coordinates of its two
    /// corners in the face: the two triangles that share the edge have the same.
    Edge([u64; 4]),
    /// Where this triangle crosses the plane.
    Cut(u32),
}

/// Where the material of one cell goes on into a neighbour: `[node, island, node, island]` for
/// every two islands of two leaves that share a face (or a part of one, between cells of
/// different levels) and touch through it. `held` gives a leaf by its node.
///
/// Material goes on through the face where a point of the face is inside the part and not on
/// its surface: the part then holds a neighbourhood of the point, on both sides of the face.
/// All three are decided exactly: that the point is one of the face (comparisons of
/// coordinates), that it lies on no triangle of the surface ([`holds`], over the triangles
/// that touch the cell: a point of the surface proves nothing, and the inside test would put
/// it on a side of its own choosing) and that it is inside ([`Solid::contains`]). What is left
/// is to find such a point wherever there is one, and that is rounded arithmetic, which
/// decides nothing: a point is a proof only when the exact tests say so. The part's
/// cross-section in the face is bounded by the edges in which the surface meets the plane,
/// which are edges of the pieces of surface the two cells own. So the points tried are the
/// middle of the face, which settles a face no surface meets, and for every such edge the two
/// points half-way from its middle, straight across it, to the next edge or to the border of
/// the face: where material lies along an edge, that point is in it, however thin the strip
/// and however flat the angle at which the surface leaves the plane (a fixed step behind the
/// edge would miss the strip beside an edge at which the surface is tangent to the plane, and
/// the cell on its other side would be cut loose from the part). The next edge is the nearest
/// that lies on another line ([`Line`]): the same edge as the other cell's piece or the next
/// triangle has it differs from this one in its last digits at most, and is told by the line
/// and by no tolerance.
///
/// The search of one face looks at `looks` edges and triangles at most ([`MOST_FACE_LOOKS`]),
/// one for every edge a line across is held against and every triangle a point is. A face on
/// which that is not enough is not taken for one that no material goes through: the solve is
/// refused as one past a limit.
///
/// The islands that touch at such a point are those of the pieces of surface nearest to it in
/// the two cells ([`island_at`]). A clip of material below the rounding of a sheet's volume is
/// no island of its cell (`exact.rs`) and is taken for the cell's largest there: a point in
/// such a clip links the neighbour to that island, whatever side of a gap the clip is of.
pub(crate) fn links<'a>(
    tree: &Tree,
    solid: &Solid,
    surface: &Triangles,
    held: &(dyn Fn(usize) -> Option<Held<'a>> + Sync),
    looks: usize,
) -> Result<Vec<[u32; 4]>> {
    let leaves = tree.leaves();
    let found = fieldcraft_parallel::map_grained(leaves.len(), LEAVES, |index| -> Result<Vec<[u32; 4]>> {
        let mut out = Vec::new();
        let Some(&node) = leaves.get(index) else { return Ok(out) };
        let Some(cell) = tree.nodes.get(node as usize).filter(|cell| cell.material()) else { return Ok(out) };
        let Some(own) = held(node as usize) else { return Ok(out) };
        let level = usize::from(cell.level);
        // The triangles that touch the cell as the exact tests read them, once for its faces.
        let mut near: Option<Vec<Corners>> = None;
        for axis in 0..3 {
            for (upper, step) in [(false, -1i64), (true, 1)] {
                let mut beside = cell.ijk.map(i64::from);
                beside[axis] += step;
                let Some(other_node) = tree.covering(level, beside) else { continue };
                let Some(other_cell) = tree.nodes.get(other_node).filter(|other| other.is_leaf() && other.material()) else { continue };
                // Every pair once: from the finer of the two, or from below.
                if usize::from(other_cell.level) == level && !upper {
                    continue;
                }
                // Two cells wholly inside the part: all of the face between them is.
                if cell.kind == Kind::Inside && other_cell.kind == Kind::Inside {
                    out.push([node, 0, other_node as u32, 0]);
                    continue;
                }
                let Some(other) = held(other_node) else { continue };
                let plane = if upper { own.hi[axis] } else { own.lo[axis] };
                // The face the two cells share is all of the finer one's: the own cell's.
                let (b, c) = ((axis + 1) % 3, (axis + 2) % 3);
                let (lo, hi) = ([own.lo[b], own.lo[c]], [own.hi[b], own.hi[c]]);
                // The surface at the face: of the triangles that touch the own cell, whose face
                // it is, those that reach the plane.
                if near.is_none() {
                    let mut all = Vec::with_capacity(own.touching.len());
                    for t in own.touching {
                        if let Some(triangle) = surface.corners.get(*t as usize) {
                            all.push(Corners::new(triangle)?);
                        }
                    }
                    near = Some(all);
                }
                let at_face: Vec<&Corners> = near.iter().flatten().filter(|triangle| triangle.spans(axis, plane)).collect();
                // The edges of the surface in the face, each with the line it lies on.
                let mut edges: Vec<(Line, [[f64; 2]; 2])> = Vec::new();
                let mut add = |ends: [[f64; 2]; 2], cut: Option<u32>| {
                    // From its lower end, so that one edge of two triangles is one entry.
                    let ends = if (ends[0][0], ends[0][1]) > (ends[1][0], ends[1][1]) { [ends[1], ends[0]] } else { ends };
                    // (Zero has one key, whatever its sign.)
                    let line = cut.map_or(Line::Edge([ends[0][0], ends[0][1], ends[1][0], ends[1][1]].map(|x| (x + 0.0).to_bits())), Line::Cut);
                    edges.extend(clipped(ends, lo, hi).map(|clip| (line, clip)));
                };
                for piece in own.pieces.iter().chain(other.pieces) {
                    let on = piece.corners.map(|corner| corner[axis] == plane);
                    if on.iter().filter(|on| **on).count() < 2 {
                        continue;
                    }
                    let Some(whole) = surface.corners.get(piece.triangle as usize) else { continue };
                    let in_face = |corner: &[f64; 3]| [corner[b], corner[c]];
                    let flat = whole.map(|corner| corner[axis] == plane);
                    const SIDES: [(usize, usize); 3] = [(0, 1), (1, 2), (2, 0)];
                    if flat.iter().filter(|flat| **flat).count() < 2 {
                        // The triangle crosses the plane, and the piece ends where it does.
                        for (from, to) in SIDES {
                            if on[from] && on[to] {
                                add([in_face(&piece.corners[from]), in_face(&piece.corners[to])], Some(piece.triangle));
                            }
                        }
                    } else {
                        // An edge of the triangle lies in the plane, or all three do.
                        for (from, to) in SIDES {
                            if flat[from] && flat[to] {
                                add([in_face(&whole[from]), in_face(&whole[to])], None);
                            }
                        }
                    }
                }
                edges.sort_by(|a, b| {
                    let key = |edge: &[[f64; 2]; 2]| [edge[0][0], edge[0][1], edge[1][0], edge[1][1]];
                    a.0.cmp(&b.0).then_with(|| {
                        key(&a.1).iter().zip(&key(&b.1)).map(|(x, y)| x.total_cmp(y)).find(|order| order.is_ne()).unwrap_or(Ordering::Equal)
                    })
                });
                edges.dedup();
                let one_island_each = own.of_piece.is_empty() && other.of_piece.is_empty();
                let mut touching: BTreeSet<(u16, u16)> = BTreeSet::new();
                // What is left of the work the search of this face may do.
                let mut left = looks;
                let spent = || {
                    Error::Limit(
                        "the surface has too many triangles in one cell to find where the cell's material goes on into the next (use a smaller cell size)"
                            .into(),
                    )
                };
                // Whether the material goes on through the face at a point, and between which
                // islands. Where the point is comes from rounded arithmetic and decides
                // nothing; whether it is a point of the face, off the surface and inside the
                // part is exact.
                let try_at = |at: [f64; 2], touching: &mut BTreeSet<(u16, u16)>, left: &mut usize| -> Result<()> {
                    if !(lo[0] <= at[0] && at[0] <= hi[0] && lo[1] <= at[1] && at[1] <= hi[1]) {
                        return Ok(());
                    }
                    let mut x = [0.0; 3];
                    (x[axis], x[b], x[c]) = (plane, at[0], at[1]);
                    *left = left.checked_sub(at_face.len()).ok_or_else(spent)?;
                    let at = point(x)?;
                    if at_face.iter().any(|triangle| holds(triangle, &at)) {
                        return Ok(());
                    }
                    if !solid.contains(x)? {
                        return Ok(());
                    }
                    touching.insert((island_at(own.pieces, own.of_piece, x) as u16, island_at(other.pieces, other.of_piece, x) as u16));
                    Ok(())
                };
                // The middle of the face settles a face that no edge of the surface runs
                // through; the two sides of every edge are tried below.
                try_at([0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])], &mut touching, &mut left)?;
                'edges: for (index, (line, edge)) in edges.iter().enumerate() {
                    // Two cells of one island each touch or do not: one point settles it.
                    if one_island_each && !touching.is_empty() {
                        break;
                    }
                    let middle = [0.5 * (edge[0][0] + edge[1][0]), 0.5 * (edge[0][1] + edge[1][1])];
                    let along = [edge[1][0] - edge[0][0], edge[1][1] - edge[0][1]];
                    let length = (along[0] * along[0] + along[1] * along[1]).sqrt();
                    if !(length > 0.0) {
                        continue;
                    }
                    for sign in [1.0, -1.0] {
                        let across = [-sign * along[1] / length, sign * along[0] / length];
                        // How far it is to the border of the face, and to the next edge.
                        let mut reach = f64::INFINITY;
                        for k in 0..2 {
                            if across[k] > 0.0 {
                                reach = reach.min((hi[k] - middle[k]) / across[k]);
                            } else if across[k] < 0.0 {
                                reach = reach.min((lo[k] - middle[k]) / across[k]);
                            }
                        }
                        left = left.checked_sub(edges.len()).ok_or_else(spent)?;
                        // Another clip of the line the edge lies on is the same edge again, as
                        // the other cell's piece or the next triangle has it, and no next one.
                        for (other_index, (other_line, crossed)) in edges.iter().enumerate() {
                            if other_index != index
                                && other_line != line
                                && let Some(at) = ray_meets(middle, across, crossed)
                            {
                                reach = reach.min(at);
                            }
                        }
                        // Nothing on this side: the face or the next edge is at the edge.
                        if !(reach > 0.0 && reach.is_finite()) {
                            continue;
                        }
                        try_at([middle[0] + 0.5 * reach * across[0], middle[1] + 0.5 * reach * across[1]], &mut touching, &mut left)?;
                        if one_island_each && !touching.is_empty() {
                            break 'edges;
                        }
                    }
                }
                out.extend(touching.into_iter().map(|(first, second)| [node, u32::from(first), other_node as u32, u32::from(second)]));
            }
        }
        Ok(out)
    });
    let mut all = Vec::new();
    for list in found {
        all.extend(list?);
    }
    Ok(all)
}

/// The part of the segment `ends` in the rectangle `lo`–`hi`, its border included (Y.-D. Liang,
/// B. A. Barsky, *A new concept and method for line clipping*, ACM Trans. Graph. 3(1):1–22,
/// 1984); `None` when it has no length there.
fn clipped(ends: [[f64; 2]; 2], lo: [f64; 2], hi: [f64; 2]) -> Option<[[f64; 2]; 2]> {
    let along = [ends[1][0] - ends[0][0], ends[1][1] - ends[0][1]];
    let (mut from, mut to) = (0.0f64, 1.0f64);
    for k in 0..2 {
        if along[k] == 0.0 {
            if ends[0][k] < lo[k] || ends[0][k] > hi[k] {
                return None;
            }
            continue;
        }
        let (s, t) = ((lo[k] - ends[0][k]) / along[k], (hi[k] - ends[0][k]) / along[k]);
        from = from.max(s.min(t));
        to = to.min(s.max(t));
    }
    let at = |s: f64| [ends[0][0] + s * along[0], ends[0][1] + s * along[1]];
    (from < to).then(|| [at(from), at(to)])
}

/// How far along the ray from `start` in the direction `across` (of unit length) it meets the
/// segment `edge`; `None` when it does not, or runs along it.
fn ray_meets(start: [f64; 2], across: [f64; 2], edge: &[[f64; 2]; 2]) -> Option<f64> {
    let along = [edge[1][0] - edge[0][0], edge[1][1] - edge[0][1]];
    let determinant = across[0] * along[1] - across[1] * along[0];
    if determinant == 0.0 || !determinant.is_finite() {
        return None;
    }
    let to = [edge[0][0] - start[0], edge[0][1] - start[1]];
    let at = (to[0] * along[1] - to[1] * along[0]) / determinant;
    let on = (to[0] * across[1] - to[1] * across[0]) / determinant;
    (at >= 0.0 && (0.0..=1.0).contains(&on)).then_some(at)
}

/// The pieces of surface one island of a cell owns, and the box around them.
struct Shore {
    pieces: Vec<Piece>,
    lo: [f64; 3],
    hi: [f64; 3],
}

/// The islands of a cell that its pieces of surface are sorted into: up to the highest that
/// owns one, and one where the cell does not tell its pieces apart.
fn islands_with_pieces(held: &Held) -> usize {
    held.of_piece.iter().copied().max().map_or(1, |most| usize::from(most) + 1)
}

/// The pieces of every island of a cell ([`Held::of_piece`]; all of them are the one island's
/// where that is empty), sorted out once for all the pairs of islands [`sides`] measures.
fn shores(held: &Held) -> Vec<Shore> {
    let islands = islands_with_pieces(held);
    let mut shores: Vec<Shore> = (0..islands).map(|_| Shore { pieces: Vec::new(), lo: [f64::INFINITY; 3], hi: [f64::NEG_INFINITY; 3] }).collect();
    for (index, piece) in held.pieces.iter().enumerate() {
        let island = held.of_piece.get(index).copied().unwrap_or(0);
        let Some(shore) = shores.get_mut(usize::from(island)) else { continue };
        for corner in piece.corners {
            for i in 0..3 {
                shore.lo[i] = shore.lo[i].min(corner[i]);
                shore.hi[i] = shore.hi[i].max(corner[i]);
            }
        }
        shore.pieces.push(*piece);
    }
    shores
}

/// The least distance between the pieces of surface of two islands that face each other
/// ([`facing`], by the `normals` of their triangles), from the corners and the middle of each
/// piece of the one to the pieces of the other and back, or `most` when they are farther apart
/// than that or none face each other; infinite when one has none. Two islands whose boxes are
/// farther apart than `most` are that far apart without a distance worked out. The search
/// takes what it looks at from `looks` and stops when none is left, with the least it has
/// found ([`MOST_LOOKS`]).
fn width(first: &Shore, second: &Shore, normals: &[[f64; 3]], most: f64, looks: &mut usize) -> f64 {
    if first.pieces.is_empty() || second.pieces.is_empty() {
        return f64::INFINITY;
    }
    // What the distances may round by: far below any gap, far above the last digits of the
    // coordinates.
    let size = [first.lo, first.hi, second.lo, second.hi].into_iter().flatten().fold(0.0f64, |most, x| most.max(x.abs()));
    let slack = (ROUNDING * size) * (ROUNDING * size);
    let farthest = most * most;
    let mut apart = 0.0;
    for i in 0..3 {
        let along = (first.lo[i] - second.hi[i]).max(second.lo[i] - first.hi[i]).max(0.0);
        apart += along * along;
    }
    // As [`nearer`] leaves out a point: the corners of the one island's pieces are at least
    // this far from the box of the other, and so are their middles, to rounding.
    if apart > BEYOND * farthest + slack {
        return farthest.sqrt();
    }
    let least = nearer(&first.pieces, second, normals, farthest, slack, looks);
    nearer(&second.pieces, first, normals, least, slack, looks).sqrt()
}

/// Whether two pieces of surface whose triangles have these outward unit normals face each
/// other, as the two sides of a gap do: the normals are more than a right angle apart, by
/// more than [`OPPOSED`]. One surface that goes on from a cell into the next has normals
/// alike, and two walls that meet in a corner of a right angle or wider are no gap: the right
/// angle is half-way between normals alike and normals opposed. A rounded sign: it decides
/// which cells are divided for a gap and what [`crate::Stats::holding`] counts, never where
/// material is.
fn facing(one: [f64; 3], other: [f64; 3]) -> bool {
    dot(one, other) < -OPPOSED
}

/// What the cosine of the angle between two unit normals has to be below zero by for them to
/// be opposed ([`facing`]): a right angle of a part comes out of rounded coordinates a little
/// under or over, and is none. A margin above that rounding, and no bound: a triangle's
/// normal is the cross product of two edges, differences of coordinates that are each rounded
/// by ε L at most (ε = 2⁻⁵³, L the largest coordinate), so its direction is rounded by a few
/// ε L / h for the triangle's least height h and the cosine by twice that, which is below
/// this while h is above a few millionths of L. A corner that was moved onto a plane of the
/// grid ([`grid::SNAP`] of a finest cell at most) can tilt a triangle no higher than such a
/// cell by as much as this. As an angle past the right one it is 10⁻⁹ rad, far below any that
/// a part is drawn with.
const OPPOSED: f64 = 1e-9; // unit-factors: a cosine

/// What a distance is taken to round by at most in [`width`], as a fraction of the largest
/// coordinate of the two islands' pieces. It only widens what is looked at: a piece is left
/// out of the search no sooner for it, and every distance that could be the least is still
/// worked out. Chosen, and derived from nothing; it decides nothing.
const ROUNDING: f64 = 1e-9; // unit-factors: a ratio of two lengths
/// How many times the least squared distance found a bound has to be for a piece to be left
/// out: a little more than once, for the rounding of the two.
const BEYOND: f64 = 1.000_001;
/// What the search for the widths of one cell's gaps may look at ([`sides`]): a pair of islands
/// counts for one, and so does every point of a piece of surface, and every piece a point is
/// held against or that is sorted for it ([`nearer`]). A cap on work, chosen and derived
/// from nothing: 2²⁴, a little more than twice what two islands of a thousand pieces each
/// take when no piece can be left out, which the surface of a part in one cell is far from.
/// It holds for each cell and each time the gaps are measured, so the work of a solve is
/// bounded by it times the cells. A cell that uses it up is counted
/// ([`crate::Stats::unmeasured_cells`]).
pub(crate) const MOST_LOOKS: usize = 1 << 24;
/// What the search for where material goes on through one face may look at ([`links`]): the
/// edges of the surface in the face that a line across is held against, and the triangles a
/// point is. A cap on work, chosen and derived from nothing: 2³⁰, which some sixteen thousand
/// edges in one face of a cell take when every one of them has to be tried (two cells of one
/// piece of material each stop at the first point found). It is so high because a face that
/// uses it up refuses the solve: below it the search is slow before it is refused.
pub(crate) const MOST_FACE_LOOKS: usize = 1 << 30;
/// What the lines between the sheets of one cut cell may look at when the quadrature sorts
/// its material into islands ([`quadrature`]): every triangle that a line from a point of
/// one sheet's material to a point of another's is held against, which is every triangle
/// that reaches the cell. So for the points that are taken behind a sheet with no material
/// of its own, by the quadrature and by the triangles' integration (`exact.rs`: every step
/// behind a piece, and the way from a point to the cell's corner); each of the two
/// integrations of a cell has this much. A cap on work, chosen and derived from nothing:
/// 2³⁰, as much as a face has in [`MOST_FACE_LOOKS`]. A cell that uses it up refuses the
/// solve: with fewer lines two sheets around one piece of material could be left as two, and
/// a sheet that a point would have placed could be put with the largest piece.
pub(crate) const MOST_LINE_LOOKS: usize = 1 << 30;

/// The least squared distance from the corners and the middle of each piece of `from` to the
/// pieces of `to` that face it ([`facing`]; a piece whose triangle has no normal in `normals`
/// faces none), or `least` when none is below it. Every distance that could be the least is
/// worked out; the pieces whose box lies farther from a point than the least
/// found so far are left out, which finds them along the axis the pieces spread farthest on.
/// That is what makes a dense surface affordable: two islands of a thousand pieces each are
/// four million distances from every point to every piece. Every point and every piece a
/// point is held against is taken from `looks`, and sorting the pieces counts as one for each,
/// taken before they are sorted; with too few left the search stops with the least found so
/// far, which is then the least there is or more.
fn nearer(from: &[Piece], to: &Shore, normals: &[[f64; 3]], mut least: f64, slack: f64, looks: &mut usize) -> f64 {
    let normal = |piece: &Piece| normals.get(piece.triangle as usize).copied().unwrap_or([0.0; 3]);
    let Shore { pieces: to, lo, hi } = to;
    // Not sorted with fewer looks left than there are pieces to sort.
    if *looks == 0 || *looks < to.len() {
        *looks = 0;
        return least;
    }
    *looks -= to.len();
    let boxes: Vec<([f64; 3], [f64; 3])> = to
        .iter()
        .map(|piece| {
            let [p, q, r] = piece.corners;
            ([0, 1, 2].map(|i| p[i].min(q[i]).min(r[i])), [0, 1, 2].map(|i| p[i].max(q[i]).max(r[i])))
        })
        .collect();
    let axis = if hi[0] - lo[0] >= hi[1] - lo[1] && hi[0] - lo[0] >= hi[2] - lo[2] {
        0
    } else if hi[1] - lo[1] >= hi[2] - lo[2] {
        1
    } else {
        2
    };
    // The pieces by the middle of their box along the axis, and how far a box reaches from it.
    let middle = |piece: usize| boxes.get(piece).map_or(0.0, |(low, high)| 0.5 * (low[axis] + high[axis]));
    let mut order: Vec<usize> = (0..to.len()).collect();
    order.sort_by(|a, b| middle(*a).total_cmp(&middle(*b)).then(a.cmp(b)));
    let middles: Vec<f64> = order.iter().map(|piece| middle(*piece)).collect();
    let reach = boxes.iter().fold(0.0f64, |most, (low, high)| most.max(0.5 * (high[axis] - low[axis])));
    let beyond = |bound: f64, least: f64| bound > BEYOND * least + slack;
    for piece in from {
        let [p, q, r] = piece.corners;
        let centre = [0, 1, 2].map(|i| (p[i] + q[i] + r[i]) / 3.0);
        let own = normal(piece);
        for x in [p, q, r, centre] {
            if *looks == 0 {
                return least;
            }
            // The point is a look itself, also when the next lines leave it out.
            *looks -= 1;
            // Not a point farther from all of them than the least found.
            let mut from_all = 0.0;
            for i in 0..3 {
                let apart = (lo[i] - x[i]).max(x[i] - hi[i]).max(0.0);
                from_all += apart * apart;
            }
            if beyond(from_all, least) {
                continue;
            }
            let measure = |at: usize, least: &mut f64| {
                let Some((other, (low, high))) = order.get(at).and_then(|piece| Some((to.get(*piece)?, boxes.get(*piece)?))) else { return };
                if !facing(own, normal(other)) {
                    return;
                }
                let mut bound = 0.0;
                for i in 0..3 {
                    let apart = (low[i] - x[i]).max(x[i] - high[i]).max(0.0);
                    bound += apart * apart;
                }
                if !beyond(bound, *least) {
                    *least = least.min(distance_squared(x, &other.corners));
                }
            };
            // From the pieces beside the point outwards, each way until the boxes lie too far.
            let start = middles.partition_point(|middle| *middle < x[axis]);
            for (at, middle) in middles.iter().enumerate().skip(start) {
                let apart = middle - x[axis] - reach;
                if *looks == 0 || (apart > 0.0 && beyond(apart * apart, least)) {
                    break;
                }
                *looks -= 1;
                measure(at, &mut least);
            }
            for (at, middle) in middles.iter().enumerate().take(start).rev() {
                let apart = x[axis] - middle - reach;
                if *looks == 0 || (apart > 0.0 && beyond(apart * apart, least)) {
                    break;
                }
                *looks -= 1;
                measure(at, &mut least);
            }
        }
    }
    least
}

/// The two sides of a gap: two islands (`[node, island, node, island]`) that lie in one cell or
/// in two cells that share a face and that no link joins, and how far their pieces of surface
/// that face each other are apart ([`width`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Sides {
    pub islands: [u32; 4],
    pub width: f64,
}

/// Every two sides of a gap ([`Sides`]) among the leaves of `tree`, given the `links` between
/// their islands ([`links`]) and the outward unit `normals` of the surface's triangles. A
/// width above `most` is given as `most`, and so is that of two islands none of whose pieces
/// face each other: what the caller takes for no gap to speak of, and need not be found.
/// Every pair of islands of a cell is measured, and every pair of two cells across a face that
/// no link joins.
///
/// The search of one leaf looks at `looks` pairs of islands and pieces at most
/// ([`MOST_LOOKS`]). The leaves that use them up are counted, in the second number: the pair
/// such a leaf stopped in has the least width found so far, which is its width or more, and the
/// leaf's pairs after that one are not measured.
pub(crate) fn sides<'a>(
    tree: &Tree,
    links: &[[u32; 4]],
    held: &(dyn Fn(usize) -> Option<Held<'a>> + Sync),
    normals: &[[f64; 3]],
    most: f64,
    looks: usize,
) -> (Vec<Sides>, usize) {
    let mut joined: BTreeSet<[u32; 4]> = BTreeSet::new();
    for link in links {
        joined.insert(*link);
        joined.insert([link[2], link[3], link[0], link[1]]);
    }
    // Leaf by leaf, a few to a task: the widths are distances between all the pieces of two
    // islands, and the sides come out in the leaves' order whichever thread finds them.
    let leaves = tree.leaves();
    let of_leaf = |index: usize| -> (Vec<Sides>, bool) {
        let mut found = Vec::new();
        let mut left = looks;
        let mut between = |islands: [u32; 4], first: &Shore, second: &Shore, left: &mut usize| {
            let apart = width(first, second, normals, most, left);
            // A width of nothing is a gap as well: two pieces that no material joins and that
            // touch, in a corner or all along a slit.
            if apart.is_finite() {
                found.push(Sides { islands, width: apart });
            }
        };
        let Some(&node) = leaves.get(index) else { return (found, false) };
        let Some(cell) = tree.nodes.get(node as usize).filter(|cell| cell.material()) else { return (found, false) };
        let Some(own) = held(node as usize) else { return (found, false) };
        // The pieces of an island are sorted out when the first pair is measured: most leaves
        // hold one island and are joined to all their neighbours, and measure none.
        let islands = islands_with_pieces(&own);
        let mut own_shores: Option<Vec<Shore>> = None;
        let level = usize::from(cell.level);
        // Two islands of one cell.
        for first in 0..islands {
            for second in first + 1..islands {
                if left == 0 {
                    return (found, true);
                }
                left -= 1;
                let mine = own_shores.get_or_insert_with(|| shores(&own));
                if let (Some(one), Some(another)) = (mine.get(first), mine.get(second)) {
                    between([node, first as u32, node, second as u32], one, another, &mut left);
                }
            }
        }
        // Two islands of two cells that share a face, with no link between them.
        for axis in 0..3 {
            for (upper, step) in [(false, -1i64), (true, 1)] {
                let mut beside = cell.ijk.map(i64::from);
                beside[axis] += step;
                let Some(other_node) = tree.covering(level, beside) else { continue };
                let Some(other_cell) = tree.nodes.get(other_node).filter(|other| other.is_leaf() && other.material()) else { continue };
                if usize::from(other_cell.level) == level && !upper {
                    continue;
                }
                let Some(other) = held(other_node) else { continue };
                // A cell wholly inside the part is joined to all that touches it.
                if own.pieces.is_empty() || other.pieces.is_empty() {
                    continue;
                }
                let (others, mut other_shores) = (islands_with_pieces(&other), None);
                for first in 0..islands {
                    for second in 0..others {
                        if left == 0 {
                            return (found, true);
                        }
                        left -= 1;
                        let pair = [node, first as u32, other_node as u32, second as u32];
                        if joined.contains(&pair) {
                            continue;
                        }
                        let mine = own_shores.get_or_insert_with(|| shores(&own));
                        let theirs = other_shores.get_or_insert_with(|| shores(&other));
                        if let (Some(one), Some(another)) = (mine.get(first), theirs.get(second)) {
                            between(pair, one, another, &mut left);
                        }
                    }
                }
            }
        }
        (found, left == 0)
    };
    let mut all = Vec::new();
    let mut stopped = 0;
    for (found, short) in fieldcraft_parallel::map_grained(leaves.len(), LEAVES, of_leaf) {
        all.extend(found);
        stopped += usize::from(short);
    }
    (all, stopped)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_width_of_a_gap_is_the_least_of_all_the_distances() {
        // Two sheets of triangles a little apart, tilted and shifted against each other, in
        // several sizes, the lower looking up and the upper looking down at it; every distance
        // worked out for comparison. A piece's triangle is the sheet's number: 0 looks up, 1
        // down.
        const NORMALS: [[f64; 3]; 2] = [[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]];
        fn held<'a>(pieces: &'a [Piece], of_piece: &'a [u16]) -> Vec<Shore> {
            shores(&Held { lo: [0.0; 3], hi: [1.0; 3], touching: &[], pieces, of_piece })
        }
        let sheet = |n: usize, at: f64, tilt: f64, shift: f64, seed: usize, triangle: u32| -> Vec<Piece> {
            let mut pieces = Vec::new();
            for i in 0..n {
                for j in 0..n {
                    let point = |di: usize, dj: usize| {
                        let (x, y) = ((i + di) as f64 / n as f64 + shift, (j + dj) as f64 / n as f64);
                        let wave = 0.01 * (((i + di) * 7 + (j + dj) * 13 + seed) as f64).sin();
                        [x, y, at + tilt * x + wave]
                    };
                    pieces.push(Piece { corners: [point(0, 0), point(1, 0), point(0, 1)], triangle });
                    pieces.push(Piece { corners: [point(1, 0), point(1, 1), point(0, 1)], triangle });
                }
            }
            pieces
        };
        let every = |a: &[Piece], b: &[Piece]| {
            let mut least = f64::INFINITY;
            for (from, to) in [(a, b), (b, a)] {
                for piece in from {
                    let [p, q, r] = piece.corners;
                    for x in [p, q, r, [0, 1, 2].map(|i| (p[i] + q[i] + r[i]) / 3.0)] {
                        for other in to {
                            least = least.min(distance_squared(x, &other.corners));
                        }
                    }
                }
            }
            least.sqrt()
        };
        for (n, m, apart, tilt, shift) in [
            (1, 1, 0.3, 0.0, 0.0),
            (6, 9, 0.05, 0.02, 0.0),
            (12, 5, 0.2, -0.3, 0.4),
            (9, 9, 0.0, 0.0, 0.0),
            (7, 11, 0.5, 0.0, 3.0),
            (10, 3, 1e-7, 0.0, 0.1),
        ] {
            let (a, b) = (sheet(n, 0.0, 0.0, 0.0, 1, 0), sheet(m, apart, tilt, shift, 5, 1));
            // As islands 0 and 1 of one cell, and as the one island of each of two cells.
            let both: Vec<Piece> = a.iter().chain(&b).copied().collect();
            let of_piece: Vec<u16> = (0..both.len()).map(|piece| u16::from(piece >= a.len())).collect();
            let expected = every(&a, &b);
            let one = held(&both[..], &of_piece[..]);
            assert_eq!(one.len(), 2);
            let mut looks = usize::MAX;
            assert_eq!(width(&one[0], &one[1], &NORMALS, f64::INFINITY, &mut looks).to_bits(), expected.to_bits(), "{n} by {m}, {apart} apart");
            let (lower, upper) = (held(&b[..], &[]), held(&a[..], &[]));
            assert_eq!(width(&lower[0], &upper[0], &NORMALS, f64::INFINITY, &mut looks).to_bits(), expected.to_bits(), "{n} by {m}, two cells");
            // Up to a distance: the least where it is below, else that distance.
            for most in [0.5 * expected, expected, 1.05 * expected, 2.0 * expected + 1e-3] {
                assert_eq!(width(&one[0], &one[1], &NORMALS, most, &mut looks).to_bits(), expected.min(most).to_bits(), "{n} by {m}, up to {most}");
            }
            // What the whole search looks at, and that less is used up.
            let mut looks = usize::MAX;
            width(&one[0], &one[1], &NORMALS, f64::INFINITY, &mut looks);
            let used = usize::MAX - looks;
            assert!(used > both.len(), "{n} by {m}: {used} looks");
            // With too little to look at, the least found so far, which is the width or more;
            // with something left over, the width.
            let all = 8 * both.len() * both.len();
            for allowed in [0, 1, 7, 40, 1000, all] {
                let mut looks = allowed;
                let found = width(&one[0], &one[1], &NORMALS, f64::INFINITY, &mut looks);
                assert!(found >= expected, "{n} by {m}, {allowed} looks: {found} against {expected}");
                assert_eq!(looks == 0, allowed <= used, "{n} by {m}: {allowed} looks of the {used} it takes leave {looks}");
                if looks > 0 {
                    assert_eq!(found.to_bits(), expected.to_bits(), "{n} by {m}, {allowed} looks");
                }
            }
            let mut none = 0;
            assert_eq!(width(&one[0], &one[1], &NORMALS, f64::INFINITY, &mut none), f64::INFINITY, "nothing is looked at with nothing allowed");
            // Two sheets that look the same way are one surface going on, or the two faces of
            // a wall, and no gap however near; nor are two whose triangles have no normal.
            let mut looks = usize::MAX;
            for normals in [&[NORMALS[0]; 2][..], &[NORMALS[1]; 2], &[]] {
                assert_eq!(width(&one[0], &one[1], normals, 7.0, &mut looks), 7.0, "{n} by {m}, {normals:?}");
            }
        }
        // Two walls that meet in a right angle do not face each other, also when rounding
        // leaves the angle a little over, nor do two that open wider; two that close in on
        // each other do, and touch along their edge.
        let floor = [Piece { corners: [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], triangle: 0 }];
        let wall = [Piece { corners: [[0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], triangle: 1 }];
        for (lean, apart) in [(0.0, 7.0), (1e-12, 7.0), (-0.1, 7.0), (0.1, 0.0)] {
            let normals = [[0.0, 0.0, 1.0], [libm::sqrt(1.0 - lean * lean), 0.0, -lean]];
            let mut looks = usize::MAX;
            assert_eq!(width(&held(&floor, &[])[0], &held(&wall, &[])[0], &normals, 7.0, &mut looks), apart, "a wall leaning over by {lean}");
        }
        // Sheets three of their size apart along x: farther than `most`, and that without a
        // piece looked at.
        let (a, b) = (sheet(4, 0.0, 0.0, 0.0, 1, 0), sheet(4, 0.0, 0.0, 3.0, 5, 1));
        let mut looks = 100;
        assert_eq!(width(&held(&a[..], &[])[0], &held(&b[..], &[])[0], &NORMALS, 0.5, &mut looks), 0.5);
        assert_eq!(looks, 100);
        // A point is a look, also one that is left out for being farther from all the pieces
        // than the least found: with the least at nothing every point of `a` is, and the
        // search has looked at the pieces it sorted and at the four points of each piece.
        let mut looks = 1000;
        assert_eq!(nearer(&a, &held(&b[..], &[])[0], &NORMALS, 0.0, 0.0, &mut looks), 0.0);
        assert_eq!(looks, 1000 - b.len() - 4 * a.len());
        // An island with no pieces is infinitely far: island 0 of a cell whose pieces are all
        // island 1's.
        let of_piece = vec![1u16; a.len()];
        let one = held(&a[..], &of_piece[..]);
        assert_eq!((one.len(), one[0].pieces.len(), one[1].pieces.len()), (2, 0, a.len()));
        assert_eq!(width(&one[0], &one[1], &NORMALS, 1.0, &mut looks), f64::INFINITY);
    }

    #[test]
    fn sets_join_and_find_the_lowest() {
        let mut sets = Sets::new(5);
        assert_eq!(sets.join(3, 4), Some((3, 4)));
        assert_eq!(sets.join(1, 4), Some((1, 3)));
        assert_eq!(sets.join(3, 1), None);
        assert_eq!([0, 1, 2, 3, 4].map(|i| sets.find(i)), [0, 1, 2, 1, 1]);
    }

    #[test]
    fn a_segment_crosses_a_triangle_it_passes_through() {
        let triangle = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        assert!(crosses([0.2, 0.2, -1.0], [0.2, 0.2, 1.0], &triangle));
        // Short of it, beside it, and in its plane.
        assert!(!crosses([0.2, 0.2, -1.0], [0.2, 0.2, -0.1], &triangle));
        assert!(!crosses([0.8, 0.8, -1.0], [0.8, 0.8, 1.0], &triangle));
        assert!(!crosses([-1.0, 0.2, 0.0], [2.0, 0.2, 0.0], &triangle));
        // Through an edge counts.
        assert!(crosses([0.5, 0.0, -1.0], [0.5, 0.0, 1.0], &triangle));
    }

    #[test]
    fn the_distance_to_a_triangle_is_to_its_face_edge_or_corner() {
        let triangle = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
        let close = |a: f64, b: f64| (a - b).abs() < 1e-12;
        assert!(close(distance_squared([0.5, 0.5, 3.0], &triangle), 9.0));
        assert!(close(distance_squared([1.0, -2.0, 0.0], &triangle), 4.0));
        assert!(close(distance_squared([-1.0, -1.0, 0.0], &triangle), 2.0));
        assert!(close(distance_squared([2.0, 2.0, 0.0], &triangle), 2.0));
        assert!(close(distance_squared([3.0, 0.0, 4.0], &triangle), 17.0));
    }
}
