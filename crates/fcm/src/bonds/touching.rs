//! Where faces of several bodies touch, before anything is solved: what a [`Bond`](super::Bond)
//! between them would join.
//!
//! Two faces touch where they meet as a bond finds Γ ([`super::met`], the same function): a
//! triangle of the one and a triangle of the other that face each other, the second covering
//! the first as seen along the first's normal and no farther from its plane than the
//! tolerance. The area is that of the polygons they meet in, less those no higher than what
//! their cuts are rounded by ([`super::fan`]), so faces that only share an edge do not touch.
//! The solve meets a pair from the triangle of the less rigid body, and seen along the other's
//! normal a pair of inclined triangles may meet in a sliver that is no area; so a pair counts
//! only where each triangle meets the other, and its area is measured on the earlier body's.
//! It is then the area a bond of the two faces joins when the bodies are solved with the same
//! tolerance, up to that measure and to what each solve moves its own surface onto the planes
//! of its cells; the search reads the triangles as they are given.
//!
//! A face that stands on another, the wall of a hole on the face the hole ends at, does not
//! touch it, though some triangles of a round wall lean towards it. Seen along the other
//! face's normal the wall is a curve, and a triangle within its body's chordal tolerance c of
//! the wall lies within c of that curve on either side: it is no wider than 2c. A thin
//! triangle of a face seen from in front is no wider either, so a triangle is passed over
//! only where it is none of those: it rises along the normal by more than 2c, which one that
//! lies flat within c does not, and its own plane stands, seen larger across the normal than
//! along it, which one that slopes along its length does not. So a pair counts only where
//! neither triangle is seen edge-on along the other's normal ([`edge_on`]); a bond that names
//! such a wall is still joined along that strip by the solve. A face steeper than it is flat,
//! no wider than 2c as it is seen and higher than 2c, has the triangles of a wall that leans
//! and is passed over with it.
//!
//! The triangles of the second body are put in a grid of boxes as large as its triangles are
//! on average (a few large triangles beside many small ones lie in many boxes, each counted),
//! and each triangle of the first body that reaches the second body's box looks only at those
//! in the boxes its own box reaches, widened by the tolerance, within the box of the second
//! body (the boxes are counted from its corner, so a body far from the origin is searched as
//! near it). A look wider than the boxes that hold triangles visits those boxes instead of
//! every box it spans. Everything is visited in the order of the bodies, their triangles and
//! the boxes, and the areas are summed in that order: the same surfaces give the same areas,
//! bit for bit.

use std::collections::BTreeMap;

use fieldcraft_mesh::surface::BoundarySurface;

use super::{MAX_PARTS, met, reach_of};
use crate::grid::{cross, dot, sub};
use crate::{Error, Result};

/// What finding where faces touch may look at, at most: every box of the grid a triangle is
/// put in or looked up in, and every pair of triangles compared.
pub const MAX_TOUCH_LOOKS: usize = 1 << 30;

/// Pairs of faces [`touching`] reports, at most.
pub const MAX_TOUCHES: usize = 1 << 16;

/// Triangles one body puts in the boxes of its grid, counted once for each box, at most: the
/// grid holds no more numbers than this, and no more boxes.
pub const MAX_BOX_ENTRIES: usize = 1 << 24;

/// Looks taken between two checks of whether the command was cancelled.
const LOOKS_A_CHECK: usize = 1 << 12;

/// Two faces of two bodies that touch.
#[derive(Debug, Clone, PartialEq)]
pub struct Touch {
    /// A body (its index among the surfaces) and its face (the tag of its triangles).
    pub first: (usize, u32),
    /// A later body and its face.
    pub second: (usize, u32),
    /// The area of the first face that the second covers within the tolerance.
    pub area: f64,
}

/// Where faces of the bodies `surfaces` touch: every pair of a face of a body and a face of a
/// later one with some area in common within `tolerance(first, second)` (a length, for the
/// bodies `first` < `second`), in the order of the bodies and then of the faces. `chordal(body)`
/// is the chordal tolerance body `body` was triangulated within (a length, or none): a pair
/// of triangles of which one is seen edge-on within it is passed over ([`edge_on`]). Refused
/// with [`Error::Limit`] past [`MAX_TOUCH_LOOKS`] looks, [`MAX_BOX_ENTRIES`] triangles in the
/// boxes of a body or [`MAX_TOUCHES`] pairs. Once this thread's command is cancelled the search
/// stops with an error that says so ([`Error::is_cancelled`]).
pub fn touching(surfaces: &[&BoundarySurface], tolerance: impl Fn(usize, usize) -> f64, chordal: impl Fn(usize) -> f64) -> Result<Vec<Touch>> {
    touching_within(surfaces, tolerance, chordal, MAX_TOUCH_LOOKS)
}

/// What several searches of [`touching_shared`] may still take between them: looks and pairs of
/// faces, spent as each search takes them, so a command that searches body pair by body pair
/// is held to the limits of one search of all its bodies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TouchBudget {
    /// Looks left ([`MAX_TOUCH_LOOKS`] for a fresh budget).
    pub looks: usize,
    /// Pairs of faces left to report ([`MAX_TOUCHES`] for a fresh budget).
    pub touches: usize,
}

impl Default for TouchBudget {
    fn default() -> Self {
        TouchBudget { looks: MAX_TOUCH_LOOKS, touches: MAX_TOUCHES }
    }
}

/// [`touching`] spending `budget`: the looks it takes and the pairs it reports come off it, and
/// a search past what is left is refused with [`Error::Limit`] as one past the limits is.
pub fn touching_shared(
    surfaces: &[&BoundarySurface],
    tolerance: impl Fn(usize, usize) -> f64,
    chordal: impl Fn(usize) -> f64,
    budget: &mut TouchBudget,
) -> Result<Vec<Touch>> {
    Error::check()?;
    let found = search(surfaces, tolerance, chordal, budget);
    Error::check()?;
    found
}

/// [`touching`] with at most `looks` looks.
pub(super) fn touching_within(
    surfaces: &[&BoundarySurface],
    tolerance: impl Fn(usize, usize) -> f64,
    chordal: impl Fn(usize) -> f64,
    looks: usize,
) -> Result<Vec<Touch>> {
    // Before the triangles of all the bodies are gathered, which takes no looks, and once more
    // at the end: a command cancelled since the last check is said to be, whatever was found
    // and whether or not it was refused.
    Error::check()?;
    let found = search(surfaces, tolerance, chordal, &mut TouchBudget { looks, touches: MAX_TOUCHES });
    Error::check()?;
    found
}

/// The search of [`touching_within`].
fn search(
    surfaces: &[&BoundarySurface],
    tolerance: impl Fn(usize, usize) -> f64,
    chordal: impl Fn(usize) -> f64,
    budget: &mut TouchBudget,
) -> Result<Vec<Touch>> {
    if surfaces.len() > MAX_PARTS {
        return Err(Error::Limit(format!("faces that touch are found among {MAX_PARTS} bodies at most, not {}", surfaces.len())));
    }
    // The band a triangle of each body lies in where its surface is seen edge-on.
    let bands = (0..surfaces.len())
        .map(|body| {
            let within = chordal(body);
            if within >= 0.0 && within.is_finite() {
                Ok(2.0 * within)
            } else {
                Err(Error::Invalid(format!("the chordal tolerance {within} of body {body} is not a length")))
            }
        })
        .collect::<Result<Vec<f64>>>()?;
    let mut looks = Looks::new(budget.looks);
    let found = search_with(surfaces, &tolerance, &bands, &mut looks, budget.touches);
    // What this search took comes off the budget, whether or not it was refused.
    budget.looks = looks.left;
    let areas = found?;
    budget.touches = budget.touches.saturating_sub(areas.len());
    Ok(areas.into_iter().map(|((first, second), area)| Touch { first, second, area }).collect())
}

/// The pairs of faces of [`search`] and their areas, within `looks` and at most `touches` pairs.
#[allow(clippy::type_complexity, reason = "the search's own map, returned whole")]
fn search_with(
    surfaces: &[&BoundarySurface],
    tolerance: &impl Fn(usize, usize) -> f64,
    bands: &[f64],
    looks: &mut Looks,
    touches: usize,
) -> Result<BTreeMap<((usize, u32), (usize, u32)), f64>> {
    let bodies: Vec<Vec<Facet>> = surfaces.iter().map(|s| facets(s)).collect();
    // How far each surface reaches: a pair's cuts are rounded by the farther of its two, as
    // the solve rounds them, and no other body changes that.
    let reaches: Vec<f64> = surfaces.iter().map(|s| s.points().iter().flatten().fold(0.0f64, |most, x| most.max(x.abs()))).collect();
    let mut areas: BTreeMap<((usize, u32), (usize, u32)), f64> = BTreeMap::new();
    for (second, theirs) in bodies.iter().enumerate() {
        let Some(grid) = Boxes::of(theirs, looks)? else { continue };
        for (first, ours) in bodies.iter().enumerate().take(second) {
            let tolerance = tolerance(first, second);
            let reach = [first, second].map(|body| reaches.get(body).copied().unwrap_or(0.0)).iter().fold(0.0f64, |a, b| a.max(*b));
            let [own, their] = [first, second].map(|body| bands.get(body).copied().unwrap_or(0.0));
            if !(tolerance > 0.0 && tolerance.is_finite()) {
                return Err(Error::Invalid(format!(
                    "the tolerance {tolerance} of where faces of bodies {first} and {second} touch is not a positive length"
                )));
            }
            for facet in ours {
                let (lo, hi) = reach_of(&facet.corners, tolerance);
                let mut near = grid.near(lo, hi, looks)?;
                near.sort_unstable();
                near.dedup();
                for index in near {
                    looks.take(1)?;
                    let Some(other) = theirs.get(index) else { continue };
                    if (0..3).any(|a| other.lo[a] > hi[a] || other.hi[a] < lo[a]) {
                        continue;
                    }
                    let doubled = shared(facet, other, tolerance, reach);
                    if doubled > 0.0 && !edge_on(facet.normal, &other.corners, their) && !edge_on(other.normal, &facet.corners, own) {
                        let key = ((first, facet.face), (second, other.face));
                        if !areas.contains_key(&key) && areas.len() >= touches {
                            return Err(Error::Limit(format!("more than {MAX_TOUCHES} pairs of faces touch")));
                        }
                        *areas.entry(key).or_insert(0.0) += 0.5 * doubled;
                    }
                }
            }
        }
    }
    Ok(areas)
}

/// The looks a search may take, counted as it takes them: a box at a time, a pair of triangles
/// at a time, and the triangles of a box at once, which are only copied. So the search is
/// stopped here once its command was cancelled.
struct Looks {
    most: usize,
    left: usize,
    /// Looks taken since the last check of whether the command was cancelled.
    unchecked: usize,
}

impl Looks {
    /// `most` looks, none taken.
    fn new(most: usize) -> Looks {
        Looks { most, left: most, unchecked: 0 }
    }

    /// Takes `count` looks: refused past the most, and stopped where the command was cancelled.
    fn take(&mut self, count: usize) -> Result<()> {
        self.left = self.left.checked_sub(count).ok_or_else(|| self.too_many())?;
        self.unchecked = self.unchecked.saturating_add(count);
        if self.unchecked >= LOOKS_A_CHECK {
            self.unchecked = 0;
            Error::check()?;
        }
        Ok(())
    }

    /// The refusal of a search past its limits.
    fn too_many(&self) -> Error {
        Error::Limit(format!(
            "finding where faces touch takes more than {} looks at boxes and pairs of triangles, or more than {MAX_BOX_ENTRIES} triangles in the boxes of a body (use coarser triangulations, or a smaller tolerance)",
            self.most
        ))
    }
}

/// Twice the area in which the triangles `ours` and `theirs` of two bodies meet, measured on
/// `ours`: none unless each meets the other ([`met`] sees the other along its own normal).
fn shared(ours: &Facet, theirs: &Facet, tolerance: f64, reach: f64) -> f64 {
    let doubled =
        |a: &Facet, b: &Facet| -> f64 { met(&a.corners, a.normal, &b.corners, b.normal, tolerance, 0.0, reach).iter().map(|(_, d)| d).sum() };
    let measured = doubled(ours, theirs);
    if measured > 0.0 && doubled(theirs, ours) > 0.0 { measured } else { 0.0 }
}

/// Whether the triangle `corners` is seen edge-on along `normal` (a unit vector), as far as a
/// `band` tells: it is no higher than the band on its longest side as it is seen, it rises
/// along the normal by more than the band, and it stands more than it lies, seen larger
/// across the normal than along it.
fn edge_on(normal: [f64; 3], corners: &[[f64; 3]; 3], band: f64) -> bool {
    let [a, b, c] = *corners;
    let [ab, bc, ca] = [sub(b, a), sub(c, b), sub(a, c)];
    // The rise, and the square of the longest side as it is seen.
    let (mut rise, mut longest) = (0.0f64, 0.0f64);
    for side in [ab, bc, ca] {
        let along = dot(side, normal);
        rise = rise.max(along.abs());
        longest = longest.max(dot(side, side) - along * along);
    }
    let doubled = cross(ab, bc);
    // Twice the area as it is seen is the longest side as it is seen times the height on it.
    let seen = dot(doubled, normal).abs();
    // The square of the area is that of what is seen along the normal and that of what is seen across it.
    let across = dot(doubled, doubled) - seen * seen;
    rise > band && across > seen * seen && !(seen > band * longest.sqrt())
}

/// A triangle of a body's surface with its face, unit outward normal and box.
struct Facet {
    corners: [[f64; 3]; 3],
    face: u32,
    normal: [f64; 3],
    lo: [f64; 3],
    hi: [f64; 3],
}

/// The triangles of a surface that have a normal (counter-clockwise seen from outside).
fn facets(surface: &BoundarySurface) -> Vec<Facet> {
    let points = surface.points();
    let tags = surface.tri_face();
    let one_face = tags.is_empty();
    let mut out = Vec::with_capacity(surface.triangles().len());
    for (at, triangle) in surface.triangles().iter().enumerate() {
        let corner = |v: u32| points.get(v as usize).copied();
        let (Some(a), Some(b), Some(c)) = (corner(triangle[0]), corner(triangle[1]), corner(triangle[2])) else { continue };
        let face = if one_face { 0 } else { tags.get(at).copied().unwrap_or(0) };
        let doubled = cross(sub(b, a), sub(c, a));
        let length = dot(doubled, doubled).sqrt();
        if !(length > 0.0 && length.is_finite()) {
            continue;
        }
        let corners = [a, b, c];
        let (lo, hi) = reach_of(&corners, 0.0);
        out.push(Facet { corners, face, normal: doubled.map(|x| x / length), lo, hi });
    }
    out
}

/// The triangles of a body by the boxes of a grid they lie in, and the box of them all.
struct Boxes {
    size: f64,
    lists: BTreeMap<[i64; 3], Vec<usize>>,
    lo: [f64; 3],
    hi: [f64; 3],
}

/// Boxes of a grid along an axis that a triangle or a look may span, at most, counted from the
/// corner of the grid: this keeps the count of boxes within what an `i64` holds.
const MOST_SPAN: f64 = 1e12; // unit-factors: a count of grid boxes, not a conversion

/// The boxes from `from` to `to` along each axis, inclusive.
type Span = [(i64, i64); 3];

impl Boxes {
    /// The grid of `facets`, with boxes as large as the largest side of their boxes is on
    /// average, or `None` for a body with no triangles; refused past the `looks` or
    /// [`MAX_BOX_ENTRIES`] entries.
    fn of(facets: &[Facet], looks: &mut Looks) -> Result<Option<Boxes>> {
        if facets.is_empty() {
            return Ok(None);
        }
        let largest = |f: &Facet| (0..3).map(|a| f.hi[a] - f.lo[a]).fold(0.0f64, f64::max);
        let size = facets.iter().map(largest).sum::<f64>() / facets.len() as f64;
        // A body of flat triangles in one plane, each a point along an axis, still has a size
        // along the others; one whose triangles are all points has no facet at all.
        let size = if size > 0.0 && size.is_finite() { size } else { return Ok(None) };
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for facet in facets {
            (lo, hi) = ([0, 1, 2].map(|a| lo[a].min(facet.lo[a])), [0, 1, 2].map(|a| hi[a].max(facet.hi[a])));
        }
        let mut grid = Boxes { size, lists: BTreeMap::new(), lo, hi };
        let mut entries = MAX_BOX_ENTRIES;
        for (index, facet) in facets.iter().enumerate() {
            let (span, count) = grid.span(facet.lo, facet.hi).ok_or_else(|| looks.too_many())?;
            let count = count.ok_or_else(|| looks.too_many())?;
            entries = entries.checked_sub(count).ok_or_else(|| looks.too_many())?;
            for_each_box(&span, |key| {
                looks.take(1)?;
                grid.lists.entry(key).or_default().push(index);
                Ok(())
            })?;
        }
        Ok(Some(grid))
    }

    /// The boxes that reach from `lo` to `hi`, counted from the corner of the grid, and how
    /// many they are (`None` for a count a `usize` does not hold); `None` past [`MOST_SPAN`].
    fn span(&self, lo: [f64; 3], hi: [f64; 3]) -> Option<(Span, Option<usize>)> {
        let along = |a: usize| {
            let from = ((lo[a] - self.lo[a]) / self.size).floor();
            let to = ((hi[a] - self.lo[a]) / self.size).floor();
            (from.is_finite() && to.is_finite() && from.abs() < MOST_SPAN && to.abs() < MOST_SPAN && to - from < MOST_SPAN)
                .then_some((from as i64, to as i64))
        };
        let span = [along(0)?, along(1)?, along(2)?];
        let count = span.iter().try_fold(1usize, |n, (from, to)| n.checked_mul(usize::try_from(to - from + 1).ok()?));
        Some((span, count))
    }

    /// The triangles in the boxes that reach from `lo` to `hi`, in the order of the boxes:
    /// none where that misses the box of them all; refused past the `looks`. Only the boxes
    /// within the box of them all are looked at: a look far wider than the body (a large
    /// tolerance) holds no triangle beyond it.
    fn near(&self, lo: [f64; 3], hi: [f64; 3], looks: &mut Looks) -> Result<Vec<usize>> {
        let mut out = Vec::new();
        if (0..3).any(|a| lo[a] > self.hi[a] || hi[a] < self.lo[a]) {
            return Ok(out);
        }
        let (lo, hi) = ([0, 1, 2].map(|a| lo[a].max(self.lo[a])), [0, 1, 2].map(|a| hi[a].min(self.hi[a])));
        let (span, count) = self.span(lo, hi).ok_or_else(|| looks.too_many())?;
        let mut take = |list: &Vec<usize>, looks: &mut Looks| -> Result<()> {
            looks.take(list.len())?;
            out.extend_from_slice(list);
            Ok(())
        };
        if count.is_some_and(|count| count <= self.lists.len()) {
            for_each_box(&span, |key| {
                looks.take(1)?;
                self.lists.get(&key).map_or(Ok(()), |list| take(list, looks))
            })?;
        } else {
            // Fewer boxes hold triangles than the look spans (more than a `usize` counts, it may
            // be): those, in the same order.
            let within = |key: &[i64; 3]| (0..3).all(|a| span.get(a).is_some_and(|(from, to)| (*from..=*to).contains(&key[a])));
            for (key, list) in &self.lists {
                looks.take(1)?;
                if within(key) {
                    take(list, looks)?;
                }
            }
        }
        Ok(out)
    }
}

/// Calls `f` with every box of `span`, in the order of the boxes (by x, then y, then z), up to
/// the first it fails for.
fn for_each_box(span: &Span, mut f: impl FnMut([i64; 3]) -> Result<()>) -> Result<()> {
    let [x, y, z] = *span;
    for i in x.0..=x.1 {
        for j in y.0..=y.1 {
            for k in z.0..=z.1 {
                f([i, j, k])?;
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solve::tests::blocks;
    use fieldcraft_mesh::surface::SurfaceOptions;
    use fieldcraft_model::progress::{self, Progress};

    fn found(surfaces: &[&BoundarySurface], tolerance: f64) -> Vec<((usize, u32), (usize, u32), f64)> {
        touching(surfaces, |_, _| tolerance, |_| 0.0).unwrap().into_iter().map(|t| (t.first, t.second, t.area)).collect()
    }

    /// A drum on the plane z = `z`, about the axis through (`x`, `y`): `sides` corners on a
    /// circle of radius `radius` below and as many `height` above, those above half a side
    /// further round, as a triangulation of a round wall puts them. Its bottom is face 0, its
    /// top face 1 and its wall face 2.
    fn drum([x, y, z]: [f64; 3], radius: f64, height: f64, sides: u32) -> BoundarySurface {
        let ring = |turn: f64, z: f64| {
            (0..sides).map(move |i| {
                let angle = std::f64::consts::TAU * (f64::from(i) + turn) / f64::from(sides);
                [x + radius * libm::cos(angle), y + radius * libm::sin(angle), z]
            })
        };
        let points: Vec<[f64; 3]> = ring(0.0, z).chain(ring(0.5, z + height)).collect();
        let (mut triangles, mut tags) = (Vec::new(), Vec::new());
        for i in 1..sides - 1 {
            triangles.extend([[0, i + 1, i], [sides, sides + i, sides + i + 1]]);
            tags.extend([0, 1]);
        }
        for i in 0..sides {
            let next = (i + 1) % sides;
            triangles.extend([[i, next, sides + i], [next, sides + next, sides + i]]);
            tags.extend([2, 2]);
        }
        BoundarySurface::new(&points, &triangles, &tags, &SurfaceOptions { weld_tolerance: 0.0, ..SurfaceOptions::default() }).unwrap()
    }

    /// The wall of a round pin that stands on a block does not touch the block's top.
    #[test]
    fn a_wall_that_stands_on_a_face_does_not_touch_it() {
        let block = blocks(&[([0.0; 3], [1.0, 1.0, 1.0])]);
        let (radius, sides) = (0.25, 24);
        let pin = drum([0.5, 0.5, 1.0], radius, 0.5, sides);
        let half = std::f64::consts::PI / f64::from(sides);
        // The wall's triangles are as far from the round wall as its chords are.
        let chordal = radius * (1.0 - libm::cos(half));
        let bottom = 0.5 * f64::from(sides) * radius * radius * libm::sin(2.0 * half);
        // Read as they are, the triangles that lean towards the block cover a strip of its top
        // along the pin's edge: all of it within a tolerance above the pin's height.
        let strip = found(&[&block, &pin], 0.6).iter().find(|t| (t.0, t.1) == ((0, 5), (1, 2))).map(|t| t.2);
        assert!(strip.is_some_and(|area| (area - f64::from(sides) * radius * libm::sin(half) * chordal).abs() < 1e-12), "{strip:?}");
        for tolerance in [1e-6, 0.1, 0.6] {
            for order in [[&block, &pin], [&pin, &block]] {
                let pairs = touching(&order, |_, _| tolerance, |_| chordal).unwrap();
                assert_eq!(pairs.len(), 1, "{tolerance}: {pairs:?}");
                // Faces 5 and 0 in the one order, 0 and 5 in the other.
                assert_eq!(pairs[0].first.1 + pairs[0].second.1, 5, "{tolerance}: {pairs:?}");
                assert!((pairs[0].area - bottom).abs() < 1e-12, "{tolerance}: {pairs:?}");
            }
        }
    }

    /// A triangle that leans is seen edge-on within a band; a thin one that lies is not.
    #[test]
    fn a_triangle_is_seen_edge_on_within_a_band() {
        let up = [0.0, 0.0, 1.0];
        // Leaning: 1 high along z, and 0.01 wide seen from above; seen along y it is 1 wide.
        let leaning = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [1.0, 0.01, 1.0]];
        assert!(!edge_on(up, &leaning, 0.009) && edge_on(up, &leaning, 0.011));
        assert!(!edge_on([0.0, 1.0, 0.0], &leaning, 0.9));
        // Lying flat, 0.01 wide: seen from above it is as thin, and it does not stand.
        let lying = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [1.0, 0.01, 0.0]];
        assert!(!edge_on(up, &lying, 0.011));
        // Seen along its own plane it is a line.
        assert!(edge_on([0.0, 1.0, 0.0], &lying, 0.0) && edge_on([0.0, 1.0, 0.0], &lying, 0.009));
        // Sloping along its length, 0.001 wide: it rises by 0.1, a hundredth of its length, and
        // its plane still faces up.
        let sloping = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.1], [0.0, 0.001, 0.0]];
        assert!(!edge_on(up, &sloping, 0.002));
        // As thin and standing: its plane is a wall's, however narrow it is.
        let standing = [[0.0, 0.0, 0.0], [0.001, 0.0, 0.0], [0.0005, 0.00001, 1.0]];
        assert!(edge_on(up, &standing, 0.002));
        // Steep and 0.0015 high: within a band of 0.002 it may lie flat, above one of 0.001 it
        // is a wall's.
        let small = [[0.0, 0.0, 0.0], [0.0, 0.001, 0.0], [0.001, 0.0, 0.0015]];
        assert!(!edge_on(up, &small, 0.002) && edge_on(up, &small, 0.001));
    }

    /// A chordal tolerance that is no length is refused.
    #[test]
    fn a_hostile_chordal_tolerance_is_refused() {
        let one = blocks(&[([0.0; 3], [1.0; 3])]);
        let two = blocks(&[([0.0, 0.0, 1.0], [1.0; 3])]);
        for chordal in [-1.0, f64::NAN, f64::INFINITY] {
            assert!(matches!(touching(&[&one, &two], |_, _| 1e-9, |_| chordal), Err(Error::Invalid(_))), "{chordal}");
        }
    }

    /// Faces touch over the area they share, not along an edge or beyond the tolerance.
    #[test]
    fn faces_touch_over_what_they_share() {
        // The top of the lower box (tag 5) on the bottom of the upper (tag 4), in either order.
        let lower = blocks(&[([0.0; 3], [1.0, 1.0, 1.0])]);
        let upper = blocks(&[([0.25, 0.5, 1.0], [1.0, 1.0, 0.5])]);
        let shared = 0.75 * 0.5;
        let both = found(&[&lower, &upper], 1e-9);
        assert_eq!(both.len(), 1, "{both:?}");
        assert_eq!((both[0].0, both[0].1), ((0, 5), (1, 4)));
        assert!((both[0].2 - shared).abs() < 1e-12, "{both:?}");
        let swapped = found(&[&upper, &lower], 1e-9);
        assert_eq!((swapped[0].0, swapped[0].1), ((0, 4), (1, 5)));
        assert!((swapped[0].2 - shared).abs() < 1e-12, "{swapped:?}");
        // Apart by twice the tolerance: nothing; within it: the same area.
        let lifted = blocks(&[([0.25, 0.5, 1.0 + 2e-6], [1.0, 1.0, 0.5])]);
        assert!(found(&[&lower, &lifted], 1e-6).is_empty());
        let near = found(&[&lower, &lifted], 3e-6);
        assert!(near.len() == 1 && (near[0].2 - shared).abs() < 1e-12, "{near:?}");
        // Along an edge only, the top of the one and the bottom of the other beside it: they
        // face each other and share no area.
        let beside = blocks(&[([1.0, 0.0, 1.0], [1.0, 1.0, 1.0])]);
        assert!(found(&[&lower, &beside], 1e-9).is_empty());
        // The same where the edge is rounded: 0.1 + 0.2 is above 0.3, so the two faces overlap
        // in a strip as wide as that rounding, which is no area.
        let short = blocks(&[([0.1, 0.0, 0.0], [0.2, 1.0, 1.0])]);
        let after = blocks(&[([0.3, 0.0, 1.0], [1.0, 1.0, 1.0])]);
        assert!(found(&[&short, &after], 1e-9).is_empty());
        // Side by side: the right face of the one (1) and the left of the other (0).
        let next = blocks(&[([1.0, 0.0, 0.0], [1.0, 1.0, 1.0])]);
        let side = found(&[&lower, &next], 1e-9);
        assert_eq!(side.len(), 1);
        assert_eq!((side[0].0, side[0].1), ((0, 1), (1, 0)));
        assert!((side[0].2 - 1.0).abs() < 1e-12, "{side:?}");
    }

    /// Each pair is reported once, the earlier body first, and the same far from the origin.
    #[test]
    fn every_pair_is_reported_once_wherever_the_bodies_are() {
        let stack = |shift: f64| [0.0, 1.0, 2.0].map(|z| blocks(&[([shift, shift, shift + z], [1.0, 1.0, 1.0])]));
        let near = stack(0.0);
        let far = stack(1e5);
        let at = |s: &[BoundarySurface; 3]| found(&[&s[0], &s[1], &s[2]], 1e-6);
        let (here, there) = (at(&near), at(&far));
        let pairs: Vec<_> = here.iter().map(|(a, b, _)| (*a, *b)).collect();
        assert_eq!(pairs, [((0, 5), (1, 4)), ((1, 5), (2, 4))]);
        assert_eq!(pairs, there.iter().map(|(a, b, _)| (*a, *b)).collect::<Vec<_>>());
        for ((_, _, a), (_, _, b)) in here.iter().zip(&there) {
            assert!((a - 1.0).abs() < 1e-12 && (b - 1.0).abs() < 1e-9, "{a} {b}");
        }
    }

    /// Faces that look the same way, both tops in one plane, do not touch.
    #[test]
    fn faces_that_look_the_same_way_do_not_touch() {
        let big = blocks(&[([0.0; 3], [2.0, 2.0, 1.0])]);
        let small = blocks(&[([0.5, 0.5, 0.5], [1.0, 1.0, 0.5])]);
        let pairs = found(&[&big, &small], 1e-9);
        assert!(pairs.iter().all(|(a, b, _)| !(a.1 == 5 && b.1 == 5)), "{pairs:?}");
    }

    /// A bad tolerance, too many bodies and too few looks are refused, not run.
    #[test]
    fn hostile_searches_are_refused() {
        let one = blocks(&[([0.0; 3], [1.0; 3])]);
        let two = blocks(&[([0.0, 0.0, 1.0], [1.0; 3])]);
        for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(matches!(touching(&[&one, &two], |_, _| tolerance, |_| 0.0), Err(Error::Invalid(_))), "{tolerance}");
        }
        let many: Vec<&BoundarySurface> = std::iter::repeat_n(&one, MAX_PARTS + 1).collect();
        assert!(matches!(touching(&many, |_, _| 1e-9, |_| 0.0), Err(Error::Limit(_))));
        assert!(matches!(touching_within(&[&one, &two], |_, _| 1e-9, |_| 0.0, 20), Err(Error::Limit(_))));
        assert_eq!(touching_within(&[&one, &two], |_, _| 1e-9, |_| 0.0, 10_000).map(|t| t.len()).ok(), Some(1));
    }

    /// Searches sharing a budget spend it between them: the looks and pairs one takes are not
    /// there for the next, which is refused once they run out, as one search of every body is.
    #[test]
    fn a_shared_budget_is_spent_across_searches() {
        let one = blocks(&[([0.0; 3], [1.0; 3])]);
        let two = blocks(&[([0.0, 0.0, 1.0], [1.0; 3])]);
        let mut fresh = TouchBudget::default();
        assert_eq!(touching_shared(&[&one, &two], |_, _| 1e-9, |_| 0.0, &mut fresh).map(|t| t.len()).ok(), Some(1));
        let used = MAX_TOUCH_LOOKS - fresh.looks;
        assert!(used > 0 && fresh.touches == MAX_TOUCHES - 1, "{fresh:?}");
        // A budget for about one and a half searches: the first passes, the second is refused.
        let mut budget = TouchBudget { looks: used + used / 2, touches: MAX_TOUCHES };
        assert!(touching_shared(&[&one, &two], |_, _| 1e-9, |_| 0.0, &mut budget).is_ok());
        assert!(matches!(touching_shared(&[&one, &two], |_, _| 1e-9, |_| 0.0, &mut budget), Err(Error::Limit(_))));
        // And the face pairs: one left is taken by the first search, none by the second.
        let mut budget = TouchBudget { looks: MAX_TOUCH_LOOKS, touches: 1 };
        assert!(touching_shared(&[&one, &two], |_, _| 1e-9, |_| 0.0, &mut budget).is_ok());
        assert!(matches!(touching_shared(&[&one, &two], |_, _| 1e-9, |_| 0.0, &mut budget), Err(Error::Limit(_))));
    }

    /// Every box, every triangle of a box and every pair compared is a look.
    #[test]
    fn every_look_is_counted() {
        let [one, two] = [0.0, 1.0].map(|z| blocks(&[([0.0, 0.0, z], [1.0; 3])]));
        // The boxes are as large as the cubes, and a corner at 1 lies in the next: each cube has
        // 2 × 2 × 2, and each of its 12 triangles lies in 4 of them.
        let grids = 2 * 12 * 4;
        // Of the lower cube the 2 triangles of the top and the 8 of the sides reach the upper,
        // whose 4 lowest boxes hold 6 triangles each: 2 of its bottom and 2 of a side along x
        // and along y. The top and the sides at 1 look at the 4 boxes and compare the 10
        // triangles in them; the sides at 0 look at 2 boxes and compare 8.
        let wide = 4 + 4 * 6 + 10;
        let narrow = 2 + 2 * 6 + 8;
        let looks = grids + (2 + 4) * wide + 4 * narrow;
        let within = |looks: usize| touching_within(&[&one, &two], |_, _| 1e-9, |_| 0.0, looks);
        assert_eq!(within(looks).unwrap().len(), 1);
        assert!(matches!(within(looks - 1), Err(Error::Limit(_))));
    }

    /// A search whose command is cancelled while it looks stops as cancelled.
    #[test]
    fn a_cancelled_search_stops() {
        let sides = 64;
        let [under, on] = [0.0, 1.0].map(|z| drum([0.0, 0.0, z], 1.0, 1.0, sides));
        // As far from the round wall as its chords are, so that the walls touch nothing.
        let chordal = 1.0 - libm::cos(std::f64::consts::PI / f64::from(sides));
        let progress = Progress::new();
        // The tolerance is asked for once the later body lies in its boxes, before a pair is looked at.
        let search = |cancel: bool| {
            let tolerance = |_, _| {
                if cancel {
                    progress.cancel();
                }
                1e-9
            };
            progress::scoped(Some(progress.clone()), || touching(&[&under, &on], tolerance, |_| chordal))
        };
        assert_eq!(search(false).unwrap().len(), 1);
        let stopped = search(true);
        assert!(stopped.as_ref().is_err_and(Error::is_cancelled), "{stopped:?}");
        // Cancelled before it starts, it stops before anything else, a length it would refuse too.
        let before = progress::scoped(Some(progress), || touching(&[&under, &on], |_, _| 1e-9, |_| f64::NAN));
        assert!(before.as_ref().is_err_and(Error::is_cancelled), "{before:?}");
        // Cancelled in a search too short for a check while it looks, whether it ends or is refused.
        let [one, two] = [0.0, 1.0].map(|z| blocks(&[([0.0, 0.0, z], [1.0; 3])]));
        for looks in [LOOKS_A_CHECK - 1, 100] {
            let progress = Progress::new();
            let cancel = |_, _| {
                progress.cancel();
                1e-9
            };
            let short = progress::scoped(Some(progress.clone()), || touching_within(&[&one, &two], cancel, |_| 0.0, looks));
            assert!(short.as_ref().is_err_and(Error::is_cancelled), "{looks}: {short:?}");
        }
    }

    /// Each pair of bodies is searched within its own tolerance.
    #[test]
    fn each_pair_has_its_own_tolerance() {
        // Gaps of 2e-6: the first pair is searched within 1e-6, the second within 3e-6.
        let stack = [0.0, 1.0 + 2e-6, 2.0 + 4e-6].map(|z| blocks(&[([0.0, 0.0, z], [1.0, 1.0, 1.0])]));
        let tolerance = |first: usize, second: usize| if (first, second) == (1, 2) { 3e-6 } else { 1e-6 };
        let pairs: Vec<_> =
            touching(&[&stack[0], &stack[1], &stack[2]], tolerance, |_| 0.0).unwrap().into_iter().map(|t| (t.first, t.second)).collect();
        assert_eq!(pairs, [((1, 5), (2, 4))]);
    }

    /// A body far away does not hide two small bodies that touch.
    #[test]
    fn a_far_body_changes_no_pair() {
        let small = blocks(&[([0.0; 3], [1e-5; 3])]);
        let on = blocks(&[([0.0, 0.0, 1e-5], [1e-5; 3])]);
        let far = blocks(&[([9e8, 0.0, 0.0], [1.0; 3])]);
        // Rounded by how far the far body reaches, the small shared face would be no area.
        let pairs = found(&[&small, &on, &far], 1e-12);
        assert_eq!(pairs.len(), 1, "{pairs:?}");
        assert_eq!((pairs[0].0, pairs[0].1), ((0, 5), (1, 4)));
        assert!((pairs[0].2 - 1e-10).abs() < 1e-20, "{pairs:?}");
    }

    /// A tolerance far larger than the bodies looks only at the boxes the bodies fill.
    #[test]
    fn a_large_tolerance_looks_at_the_bodies_only() {
        let one = blocks(&[([0.0; 3], [1.0; 3])]);
        let two = blocks(&[([0.0, 0.0, 1.0], [1.0; 3])]);
        // Unclipped, one look would span 800 boxes along each axis.
        let pairs = touching_within(&[&one, &two], |_, _| 400.0, |_| 0.0, 10_000).unwrap();
        assert!(pairs.iter().any(|t| (t.first, t.second) == ((0, 5), (1, 4))), "{pairs:?}");
    }

    /// A large look into a body of far apart pieces visits the boxes that hold triangles.
    #[test]
    fn a_large_look_into_a_sparse_body_is_cheap() {
        let apart = blocks(&[([0.0; 3], [1.0; 3]), ([1e3; 3], [1.0; 3])]);
        let on = blocks(&[([0.0, 0.0, 1.0], [1.0; 3])]);
        // Clipped to the body, one look still spans a thousand boxes along each axis.
        for order in [[&apart, &on], [&on, &apart]] {
            let pairs = touching_within(&order, |_, _| 400.0, |_| 0.0, 100_000).unwrap();
            assert!(pairs.iter().any(|t| t.first.1 + t.second.1 == 9), "{pairs:?}");
        }
        // Spanning more boxes than a `usize` counts, the look still visits only those that
        // hold triangles.
        let farther = blocks(&[([0.0, 0.0, 1.0], [1.0; 3]), ([1e7; 3], [1.0; 3])]);
        let under = blocks(&[([0.0; 3], [1.0; 3])]);
        for order in [[&farther, &under], [&under, &farther]] {
            let pairs = touching_within(&order, |_, _| 2e7, |_| 0.0, 100_000).unwrap();
            assert!(pairs.iter().any(|t| t.first.1 + t.second.1 == 9), "{pairs:?}");
        }
    }

    /// Two inclined triangles that meet only as seen along one's normal share no area.
    #[test]
    fn a_pair_counts_only_where_each_meets_the_other() {
        let facet = |corners: [[f64; 3]; 3]| {
            let doubled = cross(sub(corners[1], corners[0]), sub(corners[2], corners[0]));
            let length = dot(doubled, doubled).sqrt();
            let (lo, hi) = reach_of(&corners, 0.0);
            Facet { corners, face: 0, normal: doubled.map(|x| x / length), lo, hi }
        };
        // Found by a random search: a looks up, b down and slightly inclined.
        let a = facet([
            [0.057099396073175046, 0.978933978146858, 0.0],
            [0.21043577200562646, 0.5252642775653197, 0.0],
            [0.9401107077001708, 0.3419484827213185, 0.0],
        ]);
        let b = facet([
            [0.10092541681851863, 0.9396894289282003, -0.00999555248136218],
            [0.8023627395422018, 0.8386634194298143, -0.03176995083779035],
            [0.9239307157385963, 0.3927954839896538, -0.0355437299843098],
        ]);
        let one_way = |x: &Facet, y: &Facet| -> f64 { met(&x.corners, x.normal, &y.corners, y.normal, 0.01, 0.0, 1.0).iter().map(|(_, d)| d).sum() };
        assert!(one_way(&a, &b) > 0.0 && one_way(&b, &a) == 0.0);
        assert_eq!((shared(&a, &b, 0.01, 1.0), shared(&b, &a, 0.01, 1.0)), (0.0, 0.0));
    }
}
