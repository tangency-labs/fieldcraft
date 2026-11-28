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
//!    and with the largest group where no such line is found.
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

use std::collections::BTreeSet;

use crate::grid::{self, NO_TRIANGLE, Piece, Triangles, cross, dot, sub};
use crate::inside::Solid;
use crate::moments::{Moments, Tables};
use crate::reach::{Corners, holds_seen_along, touches};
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

/// The sheets of surface in the cell from `lo` to `hi`: the triangles that have a piece in it,
/// in increasing order, their sets by the edges they share that touch the cell (the module's
/// first step), and the number of those sets. Whether an edge touches the cell, its boundary
/// included, is decided exactly (`reach.rs`: the edge as a triangle of no area).
pub(crate) fn sheets(lo: [f64; 3], hi: [f64; 3], pieces: &[Piece], surface: &Triangles) -> Result<(Vec<u32>, Sets, usize)> {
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
    Ok((owned, sets, groups))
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
}

/// Integrate the cut cell from `lo` to `hi`, of size `h`, and sort its material into islands:
/// from the triangles in the cell, exactly (`exact.rs`), wherever that decides them, and by
/// [`quadrature`] in the cells it leaves. With `separate` off the cell is one island whatever it
/// holds.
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
    separate: bool,
) -> Result<CutLeaf> {
    match crate::exact::integrate(tables, lo, hi, reach, pieces, surface, solid, [rules[1], rules[2]], separate)? {
        Some(leaf) => Ok(leaf),
        None => quadrature(tables, lo, hi, h, reach, pieces, surface, solid, rules, depth, max_points, separate),
    }
}

/// The cut cell from `lo` to `hi`, of size `h`, by quadrature ([`grid::visit_spans`]) and the
/// module's steps: what [`integrate`] falls back to, and what the exact moments are
/// tested against. The third step tries the pairs of groups again after each joining, so its
/// work grows faster than the number of groups, of which a cell of a part has few. `hi` is the
/// corner as the grid has it, which the surface was sorted by:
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
    separate: bool,
) -> Result<CutLeaf> {
    // The triangles that have a piece here, and their groups by the edges they share here.
    let (owned, sets, groups) = if separate { sheets(lo, hi, pieces, surface)? } else { (Vec::new(), Sets::new(0), 1) };
    let slot = |t: u32| if t == NO_TRIANGLE { None } else { owned.binary_search(&t).ok() };
    if !separate || groups <= 1 {
        let (mut inside, mut outside) = (Moments::new(tables), Moments::new(tables));
        let (points, depth_limited) = grid::visit_cut_quadrature(lo, h, reach, surface, solid, rules, depth, max_points, |point| {
            if point.inside { inside.add(point.xi, point.weight) } else { outside.add(point.xi, point.weight) }
        })?;
        return Ok(CutLeaf { inside: vec![inside], outside, points, of_piece: Vec::new(), exact: false, depth_limited });
    }

    // Several sheets of surface: the material behind each, joined where a line through the
    // material ends on two of them.
    let mut found = Groups { sets, inside: vec![None; owned.len()], samples: vec![Vec::new(); owned.len()], runs: vec![0; owned.len()] };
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
    let roots = |found: &mut Groups| -> Vec<usize> {
        let all: BTreeSet<usize> = (0..owned.len()).map(|i| found.sets.find(i)).collect();
        all.into_iter().collect()
    };
    for _ in 0..owned.len() {
        let apart: Vec<usize> = roots(&mut found).into_iter().filter(|root| found.weight(*root) > 0.0).collect();
        let mut joined = None;
        'pairs: for (i, first) in apart.iter().enumerate() {
            for second in apart.iter().skip(i + 1) {
                let (Some(from), Some(to)) = (found.samples.get(*first), found.samples.get(*second)) else { continue };
                if from.iter().any(|p| to.iter().any(|q| clear(*p, *q, reach, surface))) {
                    joined = Some((*first, *second));
                    break 'pairs;
                }
            }
        }
        let Some((first, second)) = joined else { break };
        found.join(first, second);
    }
    // A group no material was found behind is a face of the part in a face of the cell, on
    // which no line ends, or a sliver between the lines. It goes with the group whose material
    // a straight line reaches from a point just behind one of its largest pieces: that is the
    // material the group bounds.
    for root in roots(&mut found) {
        if found.weight(root) > 0.0 {
            continue;
        }
        let points =
            crate::exact::behind(pieces, reach, surface, lo, hi, h, |piece| slot(piece.triangle).map(|group| found.sets.find(group)) == Some(root));
        let filled: Vec<usize> = roots(&mut found).into_iter().filter(|other| found.weight(*other) > 0.0).collect();
        let reaches =
            |x: &[f64; 3], other: usize| found.samples.get(other).is_some_and(|samples| samples.iter().any(|q| clear(*x, *q, reach, surface)));
        let bounded = points.iter().find_map(|x| filled.iter().copied().find(|other| reaches(x, *other)));
        if let Some(other) = bounded {
            found.join(other, root);
        }
    }
    // And with the largest where no such line is found.
    let all = roots(&mut found);
    let largest = all.iter().copied().fold(None, |best: Option<usize>, root| match best {
        Some(best) if found.weight(best) >= found.weight(root) => Some(best),
        _ => Some(root),
    });
    if let Some(largest) = largest {
        for root in all {
            if !(found.weight(root) > 0.0) {
                found.join(largest, root);
            }
        }
    }
    // The islands, in the order of their lowest triangle.
    let islands = roots(&mut found);
    let mut inside = Vec::with_capacity(islands.len());
    for root in &islands {
        inside.push(found.inside.get_mut(*root).and_then(Option::take).unwrap_or_else(|| Moments::new(tables)));
    }
    if islands.len() <= 1 {
        return Ok(CutLeaf { inside, outside, points, of_piece: Vec::new(), exact: false, depth_limited });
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
    Ok(CutLeaf { inside, outside, points, of_piece, exact: false, depth_limited })
}

/// A cell that holds material, as [`links`] reads it: its box, the pieces of surface it owns and
/// the island of each ([`CutLeaf::of_piece`]; empty for one island).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Held<'a> {
    pub lo: [f64; 3],
    pub hi: [f64; 3],
    pub pieces: &'a [Piece],
    pub of_piece: &'a [u16],
}

/// Where the material of one cell goes on into a neighbour: `[node, island, node, island]` for
/// every two islands of two leaves that share a face (or a part of one, between cells of
/// different levels) and touch through it. `held` gives a leaf by its node.
///
/// Material goes on through the face where a point of the face is inside the part and not on
/// its surface: the part then holds a neighbourhood of the point, on both sides of the face.
/// Whether a point is inside is exact ([`Solid::contains`]), and so is whether it lies on a
/// face of the part that lies in the plane, where the material is on one side only
/// (`reach.rs`). What is left is to find such a point wherever there is one. The part's
/// cross-section in the face is bounded by the edges in which the surface meets the plane,
/// which are edges of the pieces of surface the two cells own. So the points tried are the
/// middle of the face, which settles a face no surface meets (it is left out where one of
/// those edges runs through it, to rounding: a point of an edge is on the surface, and the
/// inside test would put it on a side of its own choosing), and for every such edge the two
/// points half-way from its middle, straight across it, to the next edge or to the border of
/// the face: where material lies along an edge, that point is in it, however thin the strip
/// above that rounding ([`ROUNDING`] of the cell's size, or [`CLIPPED`] of the numbers there
/// are at the face's coordinates where that is more; a side on which the next edge or the
/// border is no further than that is not tried) and however flat the angle at which the surface leaves the plane (a fixed step
/// behind the
/// edge would miss the strip beside an edge at which the surface is tangent to the plane, and
/// the cell on its other side would be cut loose from the part). Where such a point is found
/// is rounded arithmetic and decides nothing: a point is a proof only when the exact tests say
/// it is inside.
///
/// The islands that touch at such a point are those of the pieces of surface nearest to it in
/// the two cells ([`island_at`]). A clip of material below the rounding of a sheet's volume is
/// no island of its cell (`exact.rs`) and is taken for the cell's largest there: a point in
/// such a clip links the neighbour to that island, whatever side of a gap the clip is of.
pub(crate) fn links<'a>(tree: &Tree, solid: &Solid, surface: &Triangles, held: &(dyn Fn(usize) -> Option<Held<'a>> + Sync)) -> Result<Vec<[u32; 4]>> {
    let leaves = tree.leaves();
    let found = fieldcraft_parallel::map_grained(leaves.len(), LEAVES, |index| -> Result<Vec<[u32; 4]>> {
        let mut out = Vec::new();
        let Some(&node) = leaves.get(index) else { return Ok(out) };
        let Some(cell) = tree.nodes.get(node as usize).filter(|cell| cell.material()) else { return Ok(out) };
        let Some(own) = held(node as usize) else { return Ok(out) };
        let level = usize::from(cell.level);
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
                let size = own.hi[axis] - own.lo[axis];
                // The edges of the surface in the face, and the triangles that lie in its plane.
                let mut edges: Vec<[[f64; 2]; 2]> = Vec::new();
                let mut in_plane: Vec<u32> = Vec::new();
                for piece in own.pieces.iter().chain(other.pieces) {
                    let on = piece.corners.map(|corner| corner[axis] == plane);
                    if on == [true; 3] {
                        in_plane.push(piece.triangle);
                    }
                    for (from, to) in [(0, 1), (1, 2), (2, 0)] {
                        if on[from] && on[to] {
                            let ends = [[piece.corners[from][b], piece.corners[from][c]], [piece.corners[to][b], piece.corners[to][c]]];
                            // From its lower end, so that the same edge of the two cells' pieces
                            // is the same entry.
                            let ends = if (ends[0][0], ends[0][1]) > (ends[1][0], ends[1][1]) { [ends[1], ends[0]] } else { ends };
                            edges.extend(clipped(ends, lo, hi));
                        }
                    }
                }
                edges.sort_by(|a, b| {
                    let key = |edge: &[[f64; 2]; 2]| [edge[0][0], edge[0][1], edge[1][0], edge[1][1]];
                    key(a).iter().zip(&key(b)).map(|(x, y)| x.total_cmp(y)).find(|order| order.is_ne()).unwrap_or(std::cmp::Ordering::Equal)
                });
                edges.dedup();
                in_plane.sort_unstable();
                in_plane.dedup();
                let mut flat: Vec<Corners> = Vec::with_capacity(in_plane.len());
                for t in &in_plane {
                    if let Some(triangle) = surface.corners.get(*t as usize) {
                        flat.push(Corners::new(triangle)?);
                    }
                }
                let one_island_each = own.of_piece.is_empty() && other.of_piece.is_empty();
                let mut touching: BTreeSet<(u16, u16)> = BTreeSet::new();
                // Whether the material goes on through the face at a point of it, and between
                // which islands.
                let try_at = |at: [f64; 2], touching: &mut BTreeSet<(u16, u16)>| -> Result<()> {
                    let mut x = [0.0; 3];
                    (x[axis], x[b], x[c]) = (plane, at[0], at[1]);
                    for triangle in &flat {
                        if holds_seen_along(triangle, axis, x)? {
                            return Ok(());
                        }
                    }
                    if !solid.contains(x)? {
                        return Ok(());
                    }
                    touching.insert((island_at(own.pieces, own.of_piece, x) as u16, island_at(other.pieces, other.of_piece, x) as u16));
                    Ok(())
                };
                // What a distance in the face rounds by: [`ROUNDING`] of the cell's size, or what
                // two clips of one edge can differ by where the coordinates are so large that
                // this is more ([`CLIPPED`]). Not a fraction of the coordinates: far from the
                // origin that is wider than a strip of material the cell resolves.
                let far = [plane, lo[0], lo[1], hi[0], hi[1]].into_iter().fold(0.0f64, |most, x| most.max(x.abs()));
                let rounding = (ROUNDING * size).max(CLIPPED * f64::EPSILON * far);
                // The middle of the face, unless an edge of the surface runs through it: a point
                // of an edge is on the surface, and the inside test would put it on a side of its
                // own choosing. The two sides of every edge are tried below.
                let centre = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
                if !edges.iter().any(|edge| on_segment(centre, edge, rounding)) {
                    try_at(centre, &mut touching)?;
                }
                'edges: for (index, edge) in edges.iter().enumerate() {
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
                        // An edge through the middle itself is the same edge again, as the other
                        // cell's piece has it, and no next one.
                        for (other_index, crossed) in edges.iter().enumerate() {
                            if other_index != index
                                && let Some(at) = ray_meets(middle, across, crossed)
                                && at > rounding
                            {
                                reach = reach.min(at);
                            }
                        }
                        // No further than rounding: the face ends at the edge on this side.
                        if !(reach > rounding && reach.is_finite()) {
                            continue;
                        }
                        try_at([middle[0] + 0.5 * reach * across[0], middle[1] + 0.5 * reach * across[1]], &mut touching)?;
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

/// Whether `at` lies within `near` of the segment `ends`.
fn on_segment(at: [f64; 2], ends: &[[f64; 2]; 2], near: f64) -> bool {
    let (along, to) = ([ends[1][0] - ends[0][0], ends[1][1] - ends[0][1]], [at[0] - ends[0][0], at[1] - ends[0][1]]);
    let length = along[0] * along[0] + along[1] * along[1];
    let t = if length > 0.0 { ((to[0] * along[0] + to[1] * along[1]) / length).clamp(0.0, 1.0) } else { 0.0 };
    let off = [to[0] - t * along[0], to[1] - t * along[1]];
    off[0] * off[0] + off[1] * off[1] <= near * near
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

/// The least distance between the pieces of surface of two islands, from the corners and the
/// middle of each piece of the one to the pieces of the other and back, or `most` when they are
/// farther apart than that; infinite when one has none.
fn width(first: &Held, first_island: u16, second: &Held, second_island: u16, most: f64) -> f64 {
    let of = |held: &Held, island: u16| -> Vec<Piece> {
        held.pieces
            .iter()
            .enumerate()
            .filter(|(index, _)| held.of_piece.get(*index).copied().unwrap_or(0) == island)
            .map(|(_, piece)| *piece)
            .collect()
    };
    let (a, b) = (of(first, first_island), of(second, second_island));
    if a.is_empty() || b.is_empty() {
        return f64::INFINITY;
    }
    // What the distances may round by: far below any gap, far above the last digits of the
    // coordinates.
    let size = a.iter().chain(&b).flat_map(|piece| piece.corners).flatten().fold(0.0f64, |most, x| most.max(x.abs()));
    let slack = (ROUNDING * size) * (ROUNDING * size);
    let least = nearer(&b, &a, nearer(&a, &b, most * most, slack), slack);
    least.sqrt()
}

/// What a distance is taken to round by at most, as a fraction of a length: in [`width`] of
/// the largest coordinate of the two islands' pieces, where it only widens what is looked at
/// (pieces are left out of the search no sooner), and in [`links`] of the cell's size, where
/// it decides which edges are one and which side of an edge is tried. A tolerance against
/// rounding, far below a gap or a strip a model resolves; it is chosen, and derived from
/// nothing.
const ROUNDING: f64 = 1e-9; // unit-factors: a ratio of two lengths
/// What two clips of one edge are taken to differ by at most, in the numbers there are at their
/// coordinates (ε times the coordinate's size): a clipped corner is a + t (b − a), with a
/// rounding in t, one in the product and one in the sum, so a few of those numbers. A
/// tolerance, not a proved bound.
const CLIPPED: f64 = 4.0;
/// How many times the least squared distance found a bound has to be for a piece to be left
/// out: a little more than once, for the rounding of the two.
const BEYOND: f64 = 1.000_001;

/// The least squared distance from the corners and the middle of each piece of `from` to the
/// pieces of `to`, or `least` when none is below it. Every distance that could be the least is
/// worked out; the pieces whose box lies farther from a point than the least
/// found so far are left out, which finds them along the axis the pieces spread farthest on.
/// That is what makes a dense surface affordable: two islands of a thousand pieces each are
/// four million distances from every point to every piece.
fn nearer(from: &[Piece], to: &[Piece], mut least: f64, slack: f64) -> f64 {
    let boxes: Vec<([f64; 3], [f64; 3])> = to
        .iter()
        .map(|piece| {
            let [p, q, r] = piece.corners;
            ([0, 1, 2].map(|i| p[i].min(q[i]).min(r[i])), [0, 1, 2].map(|i| p[i].max(q[i]).max(r[i])))
        })
        .collect();
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for (low, high) in &boxes {
        for i in 0..3 {
            lo[i] = lo[i].min(low[i]);
            hi[i] = hi[i].max(high[i]);
        }
    }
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
        for x in [p, q, r, centre] {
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
                if apart > 0.0 && beyond(apart * apart, least) {
                    break;
                }
                measure(at, &mut least);
            }
            for (at, middle) in middles.iter().enumerate().take(start).rev() {
                let apart = x[axis] - middle - reach;
                if apart > 0.0 && beyond(apart * apart, least) {
                    break;
                }
                measure(at, &mut least);
            }
        }
    }
    least
}

/// The two sides of a gap: two islands (`[node, island, node, island]`) that lie in one cell or
/// in two cells that share a face and that no link joins, and how far their pieces of surface
/// are apart.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Sides {
    pub islands: [u32; 4],
    pub width: f64,
}

/// Every two sides of a gap ([`Sides`]) among the leaves of `tree`, given the `links` between
/// their islands ([`links`]). A width above `most` is given as `most`: what the caller takes
/// for no gap to speak of, and need not be found. Every pair of islands of a cell is measured,
/// and every pair of two cells across a face that no link joins.
pub(crate) fn sides<'a>(tree: &Tree, links: &[[u32; 4]], held: &(dyn Fn(usize) -> Option<Held<'a>> + Sync), most: f64) -> Vec<Sides> {
    let mut joined: BTreeSet<[u32; 4]> = BTreeSet::new();
    for link in links {
        joined.insert(*link);
        joined.insert([link[2], link[3], link[0], link[1]]);
    }
    let islands_of = |side: &Held| side.of_piece.iter().copied().max().map_or(1, |most| most + 1);
    // Leaf by leaf, a few to a task: the widths are distances between all the pieces of two
    // islands, and the sides come out in the leaves' order whichever thread finds them.
    let leaves = tree.leaves();
    let of_leaf = |index: usize| -> Vec<Sides> {
        let mut found = Vec::new();
        let mut between = |islands: [u32; 4], apart: f64| {
            if apart.is_finite() && apart > 0.0 {
                found.push(Sides { islands, width: apart });
            }
        };
        let Some(&node) = leaves.get(index) else { return found };
        let Some(cell) = tree.nodes.get(node as usize).filter(|cell| cell.material()) else { return found };
        let Some(own) = held(node as usize) else { return found };
        // Two islands of one cell.
        let islands = islands_of(&own);
        for first in 0..islands {
            for second in first + 1..islands {
                between([node, u32::from(first), node, u32::from(second)], width(&own, first, &own, second, most));
            }
        }
        // Two islands of two cells that share a face, with no link between them.
        let level = usize::from(cell.level);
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
                for first in 0..islands {
                    for second in 0..islands_of(&other) {
                        let pair = [node, u32::from(first), other_node as u32, u32::from(second)];
                        if !joined.contains(&pair) {
                            between(pair, width(&own, first, &other, second, most));
                        }
                    }
                }
            }
        }
        found
    };
    fieldcraft_parallel::map_grained(leaves.len(), LEAVES, of_leaf).into_iter().flatten().collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_width_of_a_gap_is_the_least_of_all_the_distances() {
        // Two sheets of triangles a little apart, tilted and shifted against each other, in
        // several sizes; every distance worked out for comparison.
        let sheet = |n: usize, at: f64, tilt: f64, shift: f64, seed: usize| -> Vec<Piece> {
            let mut pieces = Vec::new();
            for i in 0..n {
                for j in 0..n {
                    let point = |di: usize, dj: usize| {
                        let (x, y) = ((i + di) as f64 / n as f64 + shift, (j + dj) as f64 / n as f64);
                        let wave = 0.01 * (((i + di) * 7 + (j + dj) * 13 + seed) as f64).sin();
                        [x, y, at + tilt * x + wave]
                    };
                    pieces.push(Piece { corners: [point(0, 0), point(1, 0), point(0, 1)], triangle: 0 });
                    pieces.push(Piece { corners: [point(1, 0), point(1, 1), point(0, 1)], triangle: 0 });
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
            let (a, b) = (sheet(n, 0.0, 0.0, 0.0, 1), sheet(m, apart, tilt, shift, 5));
            // As islands 0 and 1 of one cell, and as the one island of each of two cells.
            let both: Vec<Piece> = a.iter().chain(&b).copied().collect();
            let of_piece: Vec<u16> = (0..both.len()).map(|piece| u16::from(piece >= a.len())).collect();
            let held = |pieces, of_piece| Held { lo: [0.0; 3], hi: [1.0; 3], pieces, of_piece };
            let expected = every(&a, &b);
            let one = held(&both[..], &of_piece[..]);
            assert_eq!(width(&one, 0, &one, 1, f64::INFINITY).to_bits(), expected.to_bits(), "{n} by {m}, {apart} apart");
            assert_eq!(width(&held(&b[..], &[]), 0, &held(&a[..], &[]), 0, f64::INFINITY).to_bits(), expected.to_bits(), "{n} by {m}, two cells");
            // Up to a distance: the least where it is below, else that distance.
            for most in [0.5 * expected, expected, 2.0 * expected + 1e-3] {
                assert_eq!(width(&one, 0, &one, 1, most).to_bits(), expected.min(most).to_bits(), "{n} by {m}, up to {most}");
            }
        }
        // An island with no pieces is infinitely far.
        let a = sheet(2, 0.0, 0.0, 0.0, 1);
        let held = Held { lo: [0.0; 3], hi: [1.0; 3], pieces: &a, of_piece: &[] };
        assert_eq!(width(&held, 0, &held, 1, 1.0), f64::INFINITY);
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
