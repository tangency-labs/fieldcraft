//! Sections for two-dimensional flow: a layer of quadrilaterals off the walls, free quadrilaterals
//! elsewhere ([`flow_section`], `mesh.flow`).
//!
//! **Wall layer.** Every wall curve is divided by the size field (at the wall size, when one is
//! given), and each of its nodes marches along its normal through the same heights: the first
//! cell, then each cell `growth` times the one under it. This is the algebraic (extrusion) grid
//! off a curve: J. F. Thompson, Z. U. A. Warsi, C. W. Mastin, *Numerical Grid Generation:
//! Foundations and Applications*, North-Holland, 1985, ch. VIII; Y. Kallinderis, A. Khawaja,
//! H. McMorris, *Hybrid prismatic/tetrahedral grid generation for viscous flows around complex
//! geometries*, AIAA J. 34(2):291–298, 1996 (layers marched off the body, the rest unstructured).
//! - A node between two pieces of a wall marches along their miter, `(n₁ + n₂) / (1 + n₁·n₂)`,
//!   whose height over both is the layer's.
//! - Between two corners (turns above [`crate::planar::CORNER_ANGLE`]) the tangential part of the
//!   corners' miters is blended linearly along the wall, so the layer closes up into an inner
//!   corner and opens round an outer one without its columns crossing.
//! - Where a wall meets a face without a layer (an inlet), the layer's last column climbs along
//!   that face, and the face's division starts above it.
//!
//! **Layer count.** Given, or as many as keep the cells flat: up to the last whose height is at
//! most the length of the wall's cells, so the free quadrilaterals start from square ones. When
//! that many do not fit, the thickest layer loses one until they do.
//!
//! **Free part.** [`crate::quad::free_quad_mesh`] on the layer's front, at the size field graded
//! away from the front's own cells. The layer's quadrilaterals pass the same exact validity test.

use std::collections::{BTreeMap, BTreeSet};

use crate::planar::{CORNER_ANGLE, Curve};
use crate::predicates::{Sign, orient2d_finite};
use crate::quad::{QuadOptions, free_quad_mesh, oriented_loops};
use crate::quality::{Validity, planar_corner, planar_quad_validity};
use crate::size::{SizeField, curve_divisions, divide_polyline, even_divisions, ideal_divisions};
use crate::{Error, Result};

type P = [f64; 2];

/// The most cells through a wall layer.
pub const MAX_LAYERS: usize = 200;
/// The largest growth of a layer's cells.
pub const MAX_GROWTH: f64 = 2.0;
/// The most a wall cell turns round a curve (radians): 24 cells round a circle, so a smooth wall's
/// miters stay within 1 % of its normals' length.
const WALL_TURN: f64 = std::f64::consts::PI / 12.0;
/// The smallest `1 + n₁·n₂` of two pieces of a wall: a turn of 120°, whose miter is twice the
/// layer's height.
const LEAST_MITER: f64 = 0.5;
/// The farthest a layer's column climbs a neighbouring face, over its height: a face at 30° to
/// the wall.
const MAX_CLIMB: f64 = 2.0;
/// Fewest boundary nodes of a loop ([`crate::quad`]).
const LOOP_NODES: usize = 6;

/// The layer of cells off the walls.
#[derive(Debug, Clone, PartialEq)]
pub struct WallLayer {
    /// The first cell's height.
    pub first: f64,
    /// Each cell's height over that of the one under it, 1 to [`MAX_GROWTH`].
    pub growth: f64,
    /// Cells through the layer; until they are as high as the wall's cells are long when `None`.
    pub layers: Option<usize>,
    /// The length of the cells along the walls; the size field's when `None`.
    pub size: Option<f64>,
}

/// What [`flow_section`] meshes with.
pub struct FlowOptions<'a> {
    /// The ids of the curves that carry the layer.
    pub walls: &'a BTreeSet<u32>,
    pub layer: WallLayer,
    /// How fast the size grows away from the layer's front, per unit length.
    pub grading: f64,
    /// The point of curve `id`'s exact geometry nearest a point of its polyline, when known.
    pub onto: &'a dyn Fn(u32, P) -> Option<P>,
    pub quad: QuadOptions,
}

/// One run of wall curves with its layer.
#[derive(Debug, Clone, PartialEq)]
pub struct Stack {
    /// The curves under it.
    pub curves: Vec<u32>,
    /// Cells along the wall and through the layer.
    pub cells: usize,
    pub layers: usize,
    pub thickness: f64,
    /// Whether it has fewer layers than asked for by its cells' shape: more did not fit.
    pub shortened: bool,
}

/// A section meshed for flow.
#[derive(Debug, Clone, PartialEq)]
pub struct FlowSection {
    pub nodes: Vec<P>,
    /// Counterclockwise quadrilaterals, the layers' last.
    pub quads: Vec<[u32; 4]>,
    /// Element edges on a curve with an id: (element index, edge number from 1, curve id).
    pub edges: Vec<(usize, u8, u32)>,
    pub stacks: Vec<Stack>,
    /// How many of `quads` are in the layers.
    pub layer_quads: usize,
    /// The smallest corner scaled Jacobian.
    pub min_scaled_jacobian: f64,
}

/// A boundary curve with both its ends, the region on its left.
struct Side {
    id: Option<u32>,
    wall: bool,
    pts: Vec<P>,
}

/// A run of wall curves: closed, or between two sides without a layer.
struct Chain {
    ring: usize,
    nodes: Vec<P>,
    /// Per piece between two nodes, its curve.
    ids: Vec<u32>,
    /// Nodes where the wall turns a corner.
    corner: BTreeSet<usize>,
    /// The sides before and after an open run (indices in its ring).
    ends: Option<(usize, usize)>,
    /// The marching directions at the nodes, each a miter of height 1.
    miters: Vec<P>,
}

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1]]
}
fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
fn along(a: P, b: P, t: f64) -> P {
    [a[0] + t * b[0], a[1] + t * b[1]]
}
fn len(a: P) -> f64 {
    dot(a, a).sqrt()
}
/// The left normal of a direction.
fn left(t: P) -> P {
    [-t[1], t[0]]
}
fn at(points: &[P], i: usize) -> P {
    points.get(i).copied().unwrap_or_default()
}
fn direction(a: P, b: P) -> Result<P> {
    let d = sub(b, a);
    let l = len(d);
    if l > 0.0 && l.is_finite() { Ok([d[0] / l, d[1] / l]) } else { Err(Error::Invalid("a boundary curve has a piece of no length".into())) }
}
fn lift(points: &[P]) -> Vec<[f64; 3]> {
    points.iter().map(|p| [p[0], p[1], 0.0]).collect()
}
fn area(ring: &[P]) -> f64 {
    let n = ring.len();
    let o = at(ring, 0);
    (0..n)
        .map(|i| {
            let (a, b) = (sub(at(ring, i), o), sub(at(ring, (i + 1) % n), o));
            a[0] * b[1] - b[0] * a[1]
        })
        .sum::<f64>()
        / 2.0
}

/// Which way a simple loop turns, exactly: the sign of the turn at its lexicographically smallest
/// point, a vertex of its convex hull (as the free mesher's own loops are oriented). Zero for a loop
/// with no area.
fn turn(ring: &[P]) -> Result<Sign> {
    let smallest = |x: &P, y: &P| x[0].total_cmp(&y[0]).then(x[1].total_cmp(&y[1]));
    let Some((i, corner)) = ring.iter().copied().enumerate().min_by(|x, y| smallest(&x.1, &y.1)) else { return Ok(Sign::Zero) };
    // Its neighbours, past points on the corner itself.
    let next = |k: usize| ring.get((i + k) % ring.len()).copied().filter(|p| *p != corner);
    let after = (1..ring.len()).find_map(next);
    let before = (1..ring.len()).rev().find_map(next);
    match (before, after) {
        (Some(before), Some(after)) => orient2d_finite(before, corner, after),
        _ => Ok(Sign::Zero),
    }
}

/// The loops as sides, the first counterclockwise and the holes clockwise, each loop that has
/// both kinds starting with a wall after a side without a layer.
fn sides(loops: &[Vec<Curve>], walls: &BTreeSet<u32>) -> Result<Vec<Vec<Side>>> {
    let mut out = Vec::with_capacity(loops.len());
    for (l, curves) in loops.iter().enumerate() {
        let n = curves.len();
        let mut ring: Vec<Side> = Vec::with_capacity(n);
        for (i, c) in curves.iter().enumerate() {
            let next = curves.get((i + 1) % n).and_then(|c| c.points.first());
            let mut pts: Vec<P> = Vec::with_capacity(c.points.len() + 1);
            for p in c.points.iter().chain(next) {
                if pts.last() != Some(p) {
                    pts.push(*p);
                }
            }
            if pts.len() < 2 {
                return Err(Error::Invalid(format!("loop {l} has a curve of no length")));
            }
            ring.push(Side { id: c.id, wall: c.id.is_some_and(|id| walls.contains(&id)), pts });
        }
        let points: Vec<P> = ring.iter().flat_map(|s| s.pts.iter().skip(1).copied()).collect();
        let turn = turn(&points)?;
        if turn == Sign::Zero {
            return Err(Error::Invalid(format!("loop {l} has no area")));
        }
        if (turn == Sign::Positive) != (l == 0) {
            ring.reverse();
            ring.iter_mut().for_each(|s| s.pts.reverse());
        }
        let start = (0..n).find(|&i| {
            let before = ring.get((i + n - 1) % n).is_some_and(|s| !s.wall);
            before && ring.get(i).is_some_and(|s| s.wall)
        });
        ring.rotate_left(start.unwrap_or(0));
        out.push(ring);
    }
    Ok(out)
}

/// The size along the walls: the field, no longer than the wall size.
struct WallSize<'a>(&'a dyn SizeField, f64);
impl SizeField for WallSize<'_> {
    fn size(&self, p: [f64; 3]) -> f64 {
        self.0.size(p).min(self.1)
    }
}

/// The size away from the fronts: the field, no longer than each front cell's own length plus
/// the growth over the distance to it.
struct Graded<'a> {
    field: &'a dyn SizeField,
    growth: f64,
    /// Per front: its pieces with their lengths, the shortest, and its bounds.
    fronts: Vec<(Vec<(P, P, f64)>, f64, P, P)>,
}

impl<'a> Graded<'a> {
    fn new(field: &'a dyn SizeField, growth: f64, fronts: &[(&[P], bool)]) -> Self {
        let fronts = fronts
            .iter()
            .map(|(nodes, closed)| {
                let last = nodes.first().filter(|_| *closed);
                let ends: Vec<P> = nodes.iter().chain(last).copied().collect();
                let pieces: Vec<(P, P, f64)> = ends.windows(2).map(|w| (w[0], w[1], len(sub(w[1], w[0])))).collect();
                let shortest = pieces.iter().map(|p| p.2).fold(f64::INFINITY, f64::min);
                let bound = |pick: fn(f64, f64) -> f64, from: f64| ends.iter().fold([from; 2], |b, p| [pick(b[0], p[0]), pick(b[1], p[1])]);
                (pieces, shortest, bound(f64::min, f64::INFINITY), bound(f64::max, f64::NEG_INFINITY))
            })
            .collect();
        Graded { field, growth, fronts }
    }
}

impl SizeField for Graded<'_> {
    fn size(&self, p: [f64; 3]) -> f64 {
        let mut h = self.field.size(p);
        let p = [p[0], p[1]];
        for (pieces, shortest, lo, hi) in &self.fronts {
            let outside = [0, 1].map(|k| (lo[k] - p[k]).max(p[k] - hi[k]).max(0.0));
            if shortest + self.growth * len(outside) >= h {
                continue;
            }
            for (a, b, l) in pieces {
                let (d, r) = (sub(*b, *a), sub(p, *a));
                let t = if *l > 0.0 { (dot(r, d) / (l * l)).clamp(0.0, 1.0) } else { 0.0 };
                h = h.min(l + self.growth * len(sub(r, [t * d[0], t * d[1]])));
            }
        }
        h
    }
}

/// The wall runs of `ring`, divided and with their marching directions.
fn chains(r: usize, ring: &[Side], field: &dyn SizeField, o: &FlowOptions) -> Result<Vec<Chain>> {
    let n = ring.len();
    let closed = ring.iter().all(|s| s.wall);
    let mut counts = vec![0usize; n];
    for (count, s) in counts.iter_mut().zip(ring).filter(|(_, s)| s.wall) {
        let turns = curve_divisions(&s.pts, f64::INFINITY, WALL_TURN) as f64;
        *count = even_divisions(ideal_divisions(field, &lift(&s.pts))?.max(turns))?;
    }
    if closed {
        while counts.iter().sum::<usize>() < LOOP_NODES {
            if let Some(c) = counts.iter_mut().max() {
                *c += 2;
            }
        }
    }
    let mut out: Vec<Chain> = Vec::new();
    for (i, s) in ring.iter().enumerate().filter(|(_, s)| s.wall) {
        let id = s.id.unwrap_or_default();
        let count = counts.get(i).copied().unwrap_or(2);
        let mut nodes: Vec<P> = divide_polyline(field, &lift(&s.pts), count)?.iter().map(|p| [p[0], p[1]]).collect();
        // The nodes between the curve's ends go onto its exact geometry.
        for p in nodes.iter_mut().take(count).skip(1) {
            if let Some(q) = (o.onto)(id, *p) {
                *p = q;
            }
        }
        let joined = i > 0 && ring.get(i - 1).is_some_and(|b| b.wall);
        match out.last_mut().filter(|_| joined) {
            Some(c) => {
                if corner(ring.get(i - 1), Some(s)) {
                    c.corner.insert(c.nodes.len() - 1);
                }
                c.nodes.extend(nodes.into_iter().skip(1));
                c.ids.extend(std::iter::repeat_n(id, count));
            }
            None => out.push(Chain {
                ring: r,
                nodes,
                ids: vec![id; count],
                corner: BTreeSet::new(),
                ends: (!closed).then_some(((i + n - 1) % n, 0)),
                miters: Vec::new(),
            }),
        }
        if let Some((_, after)) = out.last_mut().and_then(|c| c.ends.as_mut()) {
            *after = (i + 1) % n;
        }
    }
    for c in &mut out {
        if closed {
            c.nodes.pop();
            if corner(ring.last(), ring.first()) {
                c.corner.insert(0);
            }
        }
        c.miters = miters(c)?;
    }
    Ok(out)
}

/// Whether the boundary turns a corner from one side to the next.
fn corner(a: Option<&Side>, b: Option<&Side>) -> bool {
    let (Some(a), Some(b)) = (a, b) else { return false };
    let k = a.pts.len();
    let (u, w) = (sub(at(&a.pts, k - 1), at(&a.pts, k.saturating_sub(2))), sub(at(&b.pts, 1), at(&b.pts, 0)));
    crate::vec3::angle_deg([u[0], u[1], 0.0], [w[0], w[1], 0.0]) > CORNER_ANGLE.to_degrees()
}

impl Chain {
    fn pieces(&self) -> usize {
        self.ids.len()
    }
    fn piece(&self, i: usize) -> Result<P> {
        direction(at(&self.nodes, i), at(&self.nodes, (i + 1) % self.nodes.len().max(1)))
    }
    /// The pieces before and after node `i`; at a run's end, its one piece twice.
    fn beside(&self, i: usize) -> Result<(P, P)> {
        let n = self.pieces();
        let (before, after) = match self.ends {
            None => ((i + n - 1) % n, i % n),
            Some(_) => (i.saturating_sub(1), i.min(n - 1)),
        };
        Ok((self.piece(before)?, self.piece(after)?))
    }
    /// The mean length of the wall's cells.
    fn spacing(&self) -> f64 {
        let n = self.nodes.len().max(1);
        let total: f64 = (0..self.pieces()).map(|i| len(sub(at(&self.nodes, (i + 1) % n), at(&self.nodes, i)))).sum();
        total / self.pieces().max(1) as f64
    }
}

fn miters(c: &Chain) -> Result<Vec<P>> {
    (0..c.nodes.len())
        .map(|i| {
            let (a, b) = c.beside(i)?;
            let (na, nb) = (left(a), left(b));
            let scale = 1.0 + dot(na, nb);
            if scale < LEAST_MITER {
                return Err(Error::Measured(
                    crate::Kind::Unsupported,
                    crate::message![
                        "the wall turns by more than 120° at ",
                        crate::message::point(at(&c.nodes, i)),
                        ", which a wall layer cannot follow: leave out one of the faces that meet there, round the edge, or use shorter wall cells"
                    ],
                ));
            }
            Ok([(na[0] + nb[0]) / scale, (na[1] + nb[1]) / scale])
        })
        .collect()
}

/// Where the polyline `pts`, from the foot of a layer, first is `h` above it along `n`: the point
/// and the length up to it.
fn climb(pts: &[P], n: P, h: f64) -> Option<(P, f64)> {
    let o = at(pts, 0);
    let mut run = 0.0;
    for w in pts.windows(2) {
        let d = sub(w[1], w[0]);
        let (a, b) = (dot(sub(w[0], o), n), dot(sub(w[1], o), n));
        if b >= h && b > a {
            let t = ((h - a) / (b - a)).clamp(0.0, 1.0);
            let p = along(w[0], d, t);
            return (len(sub(p, o)) <= MAX_CLIMB * h).then_some((p, run + t * len(d)));
        }
        run += len(d);
    }
    None
}

/// Chain `c`'s nodes at height `h`, and the lengths its ends take of the sides beside it; `None`
/// where a side does not reach that high.
fn level(c: &Chain, ring: &[Side], h: f64) -> Result<Option<(Vec<P>, [f64; 2])>> {
    let n = c.nodes.len();
    let mut out: Vec<P> = c.nodes.iter().zip(&c.miters).map(|(x, m)| along(*x, *m, h)).collect();
    let mut taken = [0.0; 2];
    if let Some((before, after)) = c.ends {
        let mut down: Vec<P> = ring.get(before).map(|s| s.pts.clone()).unwrap_or_default();
        down.reverse();
        let up = ring.get(after).map(|s| s.pts.as_slice()).unwrap_or_default();
        for (k, (side, node)) in [(down.as_slice(), 0), (up, n - 1)].into_iter().enumerate() {
            let Some((p, run)) = climb(side, at(&c.miters, node), h) else { return Ok(None) };
            if let (Some(x), Some(t)) = (out.get_mut(node), taken.get_mut(k)) {
                (*x, *t) = (p, run);
            }
        }
    }
    // The stretches of wall between corners (and a run's ends), as node numbers that may pass the
    // start of a closed wall.
    let mut stops: Vec<usize> = c.corner.iter().copied().collect();
    match (c.ends, stops.first().copied()) {
        (Some(_), _) => {
            stops.insert(0, 0);
            stops.push(n - 1);
        }
        (None, Some(first)) => stops.push(first + n),
        (None, None) => {}
    }
    let base = out.clone();
    for w in stops.windows(2) {
        let (from, to) = (w[0], w[1]);
        let (a, b) = (from % n, to % n);
        let (first, last) = (c.beside(a)?.1, c.beside(b)?.0);
        // How far the ends' columns lean along the wall.
        let lean = [(a, first), (b, last)].map(|(i, t)| dot(sub(at(&base, i), at(&c.nodes, i)), t));
        let node = |i: usize| at(&c.nodes, i % n);
        let total: f64 = (from..to).map(|i| len(sub(node(i + 1), node(i)))).sum();
        let mut run = 0.0;
        for i in from + 1..to {
            run += len(sub(node(i), node(i - 1)));
            let f = run / total;
            let (t0, t1) = c.beside(i % n)?;
            let sum = [t0[0] + t1[0], t0[1] + t1[1]];
            let l = len(sum);
            if let Some(x) = out.get_mut(i % n)
                && l > 0.0
            {
                *x = along(*x, sum, ((1.0 - f) * lean[0] + f * lean[1]) / l);
            }
        }
    }
    Ok(Some((out, taken)))
}

/// The part of a polyline from `from` along it to `to` before its end, whose ends are `first` and
/// `last`; `None` when nothing is left.
fn trimmed(pts: &[P], from: f64, to: f64, first: P, last: P) -> Option<Vec<P>> {
    let total: f64 = pts.windows(2).map(|w| len(sub(w[1], w[0]))).sum();
    let end = total - to;
    // Closer than this to a cut, a vertex of the polyline is the cut itself.
    let eps = f64::EPSILON.sqrt() * total;
    if !(end - from > eps) {
        return None;
    }
    let mut out = vec![first];
    let mut run = 0.0;
    for w in pts.windows(2) {
        run += len(sub(w[1], w[0]));
        if run > from + eps && run < end - eps {
            out.push(w[1]);
        }
    }
    out.push(last);
    Some(out)
}

/// A layer's nodes level by level, the wall's first and the front last, and what its ends take
/// of the sides beside it.
struct Built {
    levels: Vec<Vec<P>>,
    taken: [f64; 2],
}

/// The heights of `layers` cells from `first`, each `growth` times the one before, from 0.
fn heights(layer: &WallLayer, layers: usize) -> Vec<f64> {
    let (mut h, mut cell) = (0.0, layer.first);
    let mut out = vec![0.0];
    for _ in 0..layers {
        h += cell;
        cell *= layer.growth;
        out.push(h);
    }
    out
}

/// Chain `c` with `layers` cells through it; `None` when it does not reach that high or a cell
/// folds.
fn build(c: &Chain, ring: &[Side], layer: &WallLayer, layers: usize) -> Result<Option<Built>> {
    let mut levels = vec![c.nodes.clone()];
    let mut taken = [0.0; 2];
    for h in heights(layer, layers).into_iter().skip(1) {
        let Some((nodes, t)) = level(c, ring, h)? else { return Ok(None) };
        levels.push(nodes);
        taken = t;
    }
    let n = c.nodes.len();
    for w in levels.windows(2) {
        for i in 0..c.pieces() {
            let j = (i + 1) % n;
            let q = [at(&w[0], i), at(&w[0], j), at(&w[1], j), at(&w[1], i)];
            if !matches!(planar_quad_validity(&q), Ok(Validity::Valid)) {
                return Ok(None);
            }
        }
    }
    Ok(Some(Built { levels, taken }))
}

/// Per loop and side, what is left of it between the layers at its ends; `None` for a wall.
type Rest = Vec<Vec<Option<Vec<P>>>>;

/// What the chains' `fronts` (their nodes, and what they take of the sides beside them) leave of
/// the sides without a layer; `None` where two layers meet on one.
fn rest(rings: &[Vec<Side>], chains: &[Chain], fronts: &[(&[P], [f64; 2])]) -> Option<Rest> {
    rings
        .iter()
        .enumerate()
        .map(|(r, ring)| {
            ring.iter()
                .enumerate()
                .map(|(i, s)| {
                    if s.wall {
                        return Some(None);
                    }
                    let (mut from, mut to) = (0.0, 0.0);
                    let (mut first, mut last) = (at(&s.pts, 0), at(&s.pts, s.pts.len() - 1));
                    for (c, (front, taken)) in chains.iter().zip(fronts).filter(|(c, _)| c.ring == r) {
                        let Some((before, after)) = c.ends else { continue };
                        if after == i {
                            (from, first) = (taken[1], at(front, front.len() - 1));
                        }
                        if before == i {
                            (to, last) = (taken[0], at(front, 0));
                        }
                    }
                    trimmed(&s.pts, from, to, first, last).map(Some)
                })
                .collect()
        })
        .collect()
}

/// The boundary the free part would have, loop by loop, as polygons.
fn polygons(rings: &[Vec<Side>], chains: &[Chain], fronts: &[(&[P], [f64; 2])], rest: &Rest) -> Vec<Vec<P>> {
    let mut out = Vec::with_capacity(rings.len());
    for (r, (ring, rest)) in rings.iter().zip(rest).enumerate() {
        let mut polygon: Vec<P> = Vec::new();
        for i in 0..ring.len() {
            if let Some(Some(open)) = rest.get(i) {
                polygon.extend(open.iter().take(open.len() - 1));
            }
            // An open run is followed by the side its last node starts.
            for (c, (front, _)) in chains.iter().zip(fronts).filter(|(c, _)| c.ring == r) {
                match c.ends {
                    Some((before, _)) if before == i => polygon.extend(front.iter().take(front.len() - 1)),
                    None if i == 0 => polygon.extend(front.iter()),
                    _ => {}
                }
            }
        }
        out.push(polygon);
    }
    out
}

/// Whether `polygons` bound a region the free mesher takes, with the loops still turning the way
/// they did (a layer that passed through its own middle turns the other way) and the outer loop
/// still the outer one (two fronts that passed each other whole swap places).
fn regular(polygons: &[Vec<P>]) -> Result<bool> {
    for (l, polygon) in polygons.iter().enumerate() {
        if turn(polygon)? != if l == 0 { Sign::Positive } else { Sign::Negative } {
            return Ok(false);
        }
    }
    // `oriented_loops` takes the largest loop as the outer one, whichever it is.
    let areas: Vec<f64> = polygons.iter().map(|p| area(p)).collect();
    let outer = areas.first().copied().unwrap_or(0.0);
    if !areas.iter().skip(1).all(|a| -a < outer) {
        return Ok(false);
    }
    match oriented_loops(polygons) {
        Ok(_) => Ok(true),
        // Loops that cross, touch or lie outside one another: the layer does not fit. Anything else (a cancelled
        // command, a limit) is no answer to that.
        Err(Error::Invalid(_)) => Ok(false),
        Err(e) => Err(e),
    }
}

/// The layers of every chain, as many as fit; refused before any is built when they could pass `max_elements`.
fn stack(rings: &[Vec<Side>], chains: &[Chain], layer: &WallLayer, max_elements: usize) -> Result<Vec<(Built, bool)>> {
    let ring = |c: &Chain| rings.get(c.ring).map(Vec::as_slice).unwrap_or_default();
    let wanted: Vec<usize> = chains
        .iter()
        .map(|c| {
            layer.layers.unwrap_or_else(|| {
                let (mut n, mut cell) = (1, layer.first * layer.growth);
                while cell <= c.spacing() && n < MAX_LAYERS {
                    n += 1;
                    cell *= layer.growth;
                }
                n
            })
        })
        .collect();
    let most = chains.iter().zip(&wanted).map(|(c, n)| c.pieces().saturating_mul(*n)).fold(0, usize::saturating_add);
    if most >= max_elements {
        return Err(Error::Limit(format!("the wall layer would have up to {most} quadrilaterals; the limit is {max_elements}")));
    }
    let mut counts = wanted.clone();
    let mut built: Vec<Option<Built>> = chains.iter().map(|_| None).collect();
    // Every round takes a layer off a chain or ends.
    for _ in 0..=wanted.iter().sum::<usize>() {
        let mut short = None;
        for (k, c) in chains.iter().enumerate() {
            let (Some(slot), Some(&n)) = (built.get_mut(k), counts.get(k)) else { continue };
            if slot.is_none() {
                *slot = build(c, ring(c), layer, n)?;
            }
            if slot.is_none() {
                short = Some(k);
                break;
            }
        }
        if short.is_none() {
            let fronts: Vec<(&[P], [f64; 2])> =
                built.iter().flatten().map(|b| (b.levels.last().map(Vec::as_slice).unwrap_or_default(), b.taken)).collect();
            let fits = |fronts: &[(&[P], [f64; 2])]| match rest(rings, chains, fronts) {
                Some(r) => regular(&polygons(rings, chains, fronts, &r)),
                None => Ok(false),
            };
            // Layers chosen here also leave room for a wall cell more off each, so the free part
            // has space to mesh; a chain with a single layer, or a count asked for, may come as close as it likes.
            let room = || -> Result<bool> {
                let mut more = Vec::with_capacity(chains.len());
                for (c, &n) in chains.iter().zip(&counts) {
                    let top = heights(layer, n).last().copied().unwrap_or(0.0);
                    match level(c, ring(c), if n > 1 { top + c.spacing() } else { top })? {
                        Some(l) => more.push(l),
                        None => return Ok(false),
                    }
                }
                let more: Vec<(&[P], [f64; 2])> = more.iter().map(|(p, t)| (p.as_slice(), *t)).collect();
                fits(&more)
            };
            let free = layer.layers.is_none() && counts.iter().any(|&n| n > 1);
            if fits(&fronts)? && (!free || room()?) {
                return Ok(built.into_iter().flatten().zip(counts.iter().zip(&wanted).map(|(n, w)| n < w)).collect());
            }
        }
        // The chain that failed, else the thickest layer, loses a cell.
        let k = short.or_else(|| (0..counts.len()).max_by(|&a, &b| counts.get(a).cmp(&counts.get(b)).then(b.cmp(&a)))).unwrap_or(0);
        match counts.get_mut(k) {
            Some(n) if *n > 1 && layer.layers.is_none() => *n -= 1,
            _ => break,
        }
        if let Some(slot) = built.get_mut(k) {
            *slot = None;
        }
    }
    let n = layer.layers.unwrap_or(1);
    let top = heights(layer, n).last().copied().unwrap_or(0.0);
    Err(Error::invalid(crate::message![
        format!("a wall layer of {n} cell{} (", if n == 1 { "" } else { "s" }),
        crate::message::length(top),
        ") does not fit: it meets another wall, passes the end of a face beside it, or meets one at less than 30°. Use fewer or thinner cells, or give the layer to the face beside it too"
    ]))
}

/// Mesh the region bounded by `loops` (the first the outer boundary, the others holes) with a
/// layer of quadrilaterals off the curves `o.walls` and free quadrilaterals of `field` elsewhere
/// (see the module docs).
pub fn flow_section(loops: &[Vec<Curve>], field: &dyn SizeField, o: &FlowOptions) -> Result<FlowSection> {
    let layer = &o.layer;
    for (what, v) in [("the first cell's height", Some(layer.first)), ("the wall cells' length", layer.size), ("the grading", Some(o.grading))] {
        if v.is_some_and(|v| !(v > 0.0 && v.is_finite())) {
            return Err(Error::Invalid(format!("{what} must be a positive number")));
        }
    }
    if !(1.0..=MAX_GROWTH).contains(&layer.growth) {
        return Err(Error::Invalid(format!("the layer's growth must be from 1 to {MAX_GROWTH}, got {}", layer.growth)));
    }
    if layer.layers.is_some_and(|n| !(1..=MAX_LAYERS).contains(&n)) {
        return Err(Error::Invalid(format!("a wall layer has 1 to {MAX_LAYERS} cells through it")));
    }
    if loops.is_empty() || loops.iter().any(Vec::is_empty) {
        return Err(Error::Invalid("a region needs at least one loop of curves".into()));
    }
    fieldcraft_model::check_coordinates(&loops.iter().flatten().flat_map(|c| c.points.iter().flatten().copied()).collect::<Vec<_>>())?;
    let rings = sides(loops, o.walls)?;
    let outline: Vec<Vec<P>> = rings.iter().map(|r| r.iter().flat_map(|s| s.pts.iter().skip(1).copied()).collect()).collect();
    oriented_loops(&outline)?;
    let wall_size = WallSize(field, layer.size.unwrap_or(f64::INFINITY));
    let mut runs: Vec<Chain> = Vec::new();
    for (r, ring) in rings.iter().enumerate() {
        runs.extend(chains(r, ring, &wall_size, o)?);
    }
    if runs.is_empty() {
        return Err(Error::Invalid("none of the wall faces borders the section".into()));
    }
    let stacks = stack(&rings, &runs, layer, o.quad.max_elements)?;
    let layer_quads: usize = runs.iter().zip(&stacks).map(|(c, (b, _))| c.pieces() * (b.levels.len() - 1)).sum();

    // The free part's boundary: the fronts, and the other sides divided by the graded field.
    let fronts: Vec<(&[P], [f64; 2])> = stacks.iter().map(|(b, _)| (b.levels.last().map(Vec::as_slice).unwrap_or_default(), b.taken)).collect();
    let graded = Graded::new(field, o.grading, &fronts.iter().zip(&runs).map(|(f, c)| (f.0, c.ends.is_none())).collect::<Vec<_>>());
    let mut open = rest(&rings, &runs, &fronts).ok_or_else(|| Error::Failed("the sides between the layers".into()))?;
    for (r, ring) in open.iter_mut().enumerate() {
        let front: usize = fronts.iter().zip(&runs).filter(|(_, c)| c.ring == r).map(|(_, c)| c.pieces()).sum();
        let mut counts = Vec::new();
        for pts in ring.iter().flatten() {
            let turns = curve_divisions(pts, f64::INFINITY, WALL_TURN) as f64;
            counts.push(even_divisions(ideal_divisions(&graded, &lift(pts))?.max(turns))?);
        }
        while front + counts.iter().sum::<usize>() < LOOP_NODES {
            match counts.iter_mut().max() {
                Some(c) => *c += 2,
                None => break,
            }
        }
        for (pts, n) in ring.iter_mut().flatten().zip(counts) {
            *pts = divide_polyline(&graded, &lift(pts), n)?.iter().map(|p| [p[0], p[1]]).collect();
        }
    }
    let boundary = polygons(&rings, &runs, &fronts, &open);
    let options = QuadOptions { max_elements: o.quad.max_elements.saturating_sub(layer_quads), ..o.quad.clone() };
    let free = free_quad_mesh(&boundary, &graded, &options)?;

    // Where each side's and each front's nodes are in it, in the order `polygons` lists them.
    let mut on: BTreeMap<(u32, u32), u32> = BTreeMap::new();
    let mut front_ids: Vec<Vec<u32>> = vec![Vec::new(); runs.len()];
    let mut offset = 0usize;
    for (r, ((ring, open), polygon)) in rings.iter().zip(&open).zip(&boundary).enumerate() {
        let n = polygon.len();
        let id = |k: usize| (offset + k % n) as u32;
        let mut next = 0;
        for (i, s) in ring.iter().enumerate() {
            if let Some(Some(pts)) = open.get(i) {
                for k in next..next + pts.len() - 1 {
                    if let Some(tag) = s.id {
                        on.insert((id(k).min(id(k + 1)), id(k).max(id(k + 1))), tag);
                    }
                }
                next += pts.len() - 1;
            }
            for (c, ids) in runs.iter().zip(&mut front_ids).filter(|(c, _)| c.ring == r) {
                if c.ends.map_or(i == 0, |(before, _)| before == i) {
                    *ids = (next..next + c.nodes.len()).map(id).collect();
                    next += c.pieces();
                }
            }
        }
        offset += n;
    }

    let (mut nodes, mut quads) = (free.nodes, free.quads);
    let mut edges = Vec::new();
    for (e, q) in quads.iter().enumerate() {
        for k in 0..4 {
            let (a, b) = (q[k], q[(k + 1) % 4]);
            if let Some(tag) = on.get(&(a.min(b), a.max(b))) {
                edges.push((e, k as u8 + 1, *tag));
            }
        }
    }
    let mut report = Vec::with_capacity(runs.len());
    for ((c, (b, shortened)), front) in runs.iter().zip(&stacks).zip(front_ids) {
        let layers = b.levels.len() - 1;
        let mut ids: Vec<Vec<u32>> = Vec::with_capacity(layers + 1);
        for l in b.levels.iter().take(layers) {
            let first = u32::try_from(nodes.len() + l.len()).map_err(|_| Error::Limit("too many nodes".into()))? - l.len() as u32;
            ids.push((first..first + l.len() as u32).collect());
            nodes.extend(l);
        }
        ids.push(front);
        let beside = |side: usize| rings.get(c.ring).and_then(|r| r.get(side)).and_then(|s| s.id);
        let n = c.nodes.len();
        for (k, w) in ids.windows(2).enumerate() {
            for (i, wall) in c.ids.iter().enumerate() {
                let j = (i + 1) % n;
                let get = |l: &[u32], i: usize| l.get(i).copied().ok_or_else(|| Error::Failed("a layer lost a node".into()));
                let e = quads.len();
                quads.push([get(&w[0], i)?, get(&w[0], j)?, get(&w[1], j)?, get(&w[1], i)?]);
                if k == 0 {
                    edges.push((e, 1, *wall));
                }
                if let Some((before, after)) = c.ends {
                    if let Some(tag) = beside(after).filter(|_| i + 1 == c.pieces()) {
                        edges.push((e, 2, tag));
                    }
                    if let Some(tag) = beside(before).filter(|_| i == 0) {
                        edges.push((e, 4, tag));
                    }
                }
            }
        }
        let mut curves = c.ids.clone();
        curves.dedup();
        report.push(Stack {
            curves,
            cells: c.pieces(),
            layers,
            thickness: heights(layer, layers).last().copied().unwrap_or(0.0),
            shortened: *shortened,
        });
    }
    let min_scaled_jacobian = quads
        .iter()
        .map(|q| {
            let p = q.map(|v| at(&nodes, v as usize));
            (0..4).map(|i| planar_corner(&p, i).1.unwrap_or(0.0)).fold(1.0, f64::min)
        })
        .fold(1.0, f64::min);
    Ok(FlowSection { nodes, quads, edges, stacks: report, layer_quads, min_scaled_jacobian })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::size::UniformSize;

    fn none(_: u32, _: P) -> Option<P> {
        None
    }

    fn polygon(points: &[P], first: u32) -> Vec<Curve> {
        points.iter().enumerate().map(|(i, p)| Curve { id: Some(first + i as u32), points: vec![*p] }).collect()
    }

    fn circle(r: f64, id: u32) -> Vec<Curve> {
        let points = (0..90).map(|i| (f64::from(i) * 4.0).to_radians()).map(|a| [r * a.cos(), r * a.sin()]).collect();
        vec![Curve { id: Some(id), points }]
    }

    fn rectangle(x: [f64; 2], y: [f64; 2]) -> Vec<Curve> {
        polygon(&[[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]], 1)
    }

    fn mesh(loops: &[Vec<Curve>], size: f64, walls: &[u32], layer: WallLayer) -> Result<FlowSection> {
        let walls = walls.iter().copied().collect();
        let onto = |id: u32, p: P| if id == 9 { Some([0.5 * p[0] / len(p), 0.5 * p[1] / len(p)]) } else { none(id, p) };
        flow_section(loops, &UniformSize(size), &FlowOptions { walls: &walls, layer, grading: 0.3, onto: &onto, quad: QuadOptions::default() })
    }

    fn layer(first: f64, growth: f64, layers: Option<usize>, size: Option<f64>) -> WallLayer {
        WallLayer { first, growth, layers, size }
    }

    /// The mesh fills the region of area `want`, every edge lies in two elements or on a tagged
    /// curve, and every element is valid. Gives the length tagged with each curve.
    fn check(m: &FlowSection, want: f64) -> BTreeMap<u32, f64> {
        let mut total = 0.0;
        let mut shared: BTreeMap<(u32, u32), i32> = BTreeMap::new();
        for q in &m.quads {
            let p = q.map(|v| m.nodes[v as usize]);
            assert_eq!(planar_quad_validity(&p).unwrap(), Validity::Valid, "{p:?}");
            total += area(&p);
            for k in 0..4 {
                let (a, b) = (q[k], q[(k + 1) % 4]);
                *shared.entry((a.min(b), a.max(b))).or_default() += 1;
            }
        }
        assert!((total - want).abs() < 1e-9 * want, "area {total} vs {want}");
        let mut lengths = BTreeMap::new();
        let mut tagged = BTreeSet::new();
        for (e, k, id) in &m.edges {
            let q = m.quads[*e];
            let (a, b) = (q[usize::from(*k) - 1], q[usize::from(*k) % 4]);
            assert!(tagged.insert((a.min(b), a.max(b))), "an edge is tagged once");
            *lengths.entry(*id).or_insert(0.0) += len(sub(m.nodes[a as usize], m.nodes[b as usize]));
        }
        for (edge, n) in &shared {
            assert_eq!(*n, if tagged.contains(edge) { 1 } else { 2 }, "{edge:?}");
        }
        assert!(tagged.iter().all(|e| shared.contains_key(e)));
        lengths
    }

    /// A layer past the element cap is refused by its count, before its levels are built.
    #[test]
    fn a_layer_past_the_cap_is_refused() {
        let walls = BTreeSet::from([1]);
        let quad = QuadOptions { max_elements: 1000, ..QuadOptions::default() };
        let o = FlowOptions { walls: &walls, layer: layer(1e-6, 1.0, Some(200), Some(0.01)), grading: 0.3, onto: &none, quad };
        let e = flow_section(&[rectangle([0.0, 1.0], [0.0, 1.0])], &UniformSize(0.1), &o).unwrap_err();
        assert!(matches!(&e, Error::Limit(m) if m.contains("the limit is 1000")), "{e}");
    }

    #[test]
    fn a_cylinder_in_a_box_has_a_layer_of_the_asked_heights() {
        let loops = [rectangle([-4.0, 8.0], [-4.0, 4.0]), circle(0.5, 9)];
        let m = mesh(&loops, 0.8, &[9], layer(0.0195, 1.2, None, Some(0.05))).unwrap();
        let [s] = m.stacks.as_slice() else { panic!("one layer: {:?}", m.stacks) };
        // 0.0195 · 1.2⁵ = 0.0485 is the last cell under the wall cells' π / 64 = 0.0491 or so.
        assert_eq!((s.layers, s.shortened), (6, false), "{s:?}");
        assert!((s.cells as f64 * 0.05 - std::f64::consts::PI).abs() < 0.06, "{s:?}");
        // The region's hole is the polygon of the wall's nodes.
        let hole: f64 = m
            .edges
            .iter()
            .filter(|e| e.2 == 9)
            .map(|(e, k, _)| {
                let q = m.quads[*e].map(|v| m.nodes[v as usize]);
                let (a, b) = (q[usize::from(*k) - 1], q[usize::from(*k) % 4]);
                0.5 * (a[0] * b[1] - b[0] * a[1])
            })
            .sum();
        assert!(hole < 0.0 && (hole + 0.25 * std::f64::consts::PI).abs() < 2e-3, "{hole}");
        let lengths = check(&m, 96.0 + hole);
        assert!((lengths[&1] - 12.0).abs() < 1e-12 && (lengths[&4] - 8.0).abs() < 1e-12, "{lengths:?}");
        // The wall's nodes are on the exact circle, and the next ones a first cell off its chords.
        let mut wall = BTreeSet::new();
        for (e, k, _) in m.edges.iter().filter(|e| e.2 == 9) {
            wall.extend([m.quads[*e][usize::from(*k) - 1], m.quads[*e][usize::from(*k) % 4]]);
        }
        assert_eq!(wall.len(), s.cells);
        let radius = |v: u32| len(m.nodes[v as usize]);
        assert!(wall.iter().all(|v| (radius(*v) - 0.5).abs() < 1e-12));
        let first = m.quads[m.quads.len() - m.layer_quads];
        let height = (radius(first[3]) - 0.5) / 0.0195;
        assert!((1.0..1.002).contains(&height), "{height}");
        assert!(m.min_scaled_jacobian > 0.3, "{}", m.min_scaled_jacobian);
    }

    #[test]
    fn channel_walls_hand_their_layers_to_the_inlet_and_the_outlet() {
        let loops = [rectangle([0.0, 6.0], [0.0, 1.0])];
        let m = mesh(&loops, 0.1, &[1, 3], layer(0.01, 1.25, Some(5), None)).unwrap();
        assert_eq!(m.stacks.len(), 2);
        let lengths = check(&m, 6.0);
        for (id, l) in [(1, 6.0), (2, 1.0), (3, 6.0), (4, 1.0)] {
            assert!((lengths[&id] - l).abs() < 1e-12, "{lengths:?}");
        }
        // The columns stand straight up from the walls, at the heights of the series.
        let ys: BTreeSet<u64> = m.nodes.iter().filter(|p| p[0] == 0.0 && p[1] < 0.09).map(|p| (p[1] * 1e6).round() as u64).collect();
        let want: BTreeSet<u64> = heights(&layer(0.01, 1.25, None, None), 5).iter().map(|h| (h * 1e6).round() as u64).collect();
        assert_eq!(ys, want);
    }

    #[test]
    fn layers_close_into_inner_corners_and_open_round_outer_ones() {
        // A backward-facing step: the wall turns out at its edge and in at its foot.
        let outline = [[0.0, 1.0], [2.0, 1.0], [2.0, 0.0], [8.0, 0.0], [8.0, 3.0], [0.0, 3.0]];
        let loops = [polygon(&outline, 1)];
        let m = mesh(&loops, 0.25, &[1, 2, 3, 5], layer(0.02, 1.2, None, Some(0.1))).unwrap();
        assert_eq!(m.stacks.len(), 2, "{:?}", m.stacks);
        let lengths = check(&m, 22.0);
        for (id, l) in [(1, 2.0), (2, 1.0), (3, 6.0), (4, 3.0), (5, 8.0), (6, 2.0)] {
            assert!((lengths[&id] - l).abs() < 1e-12, "{lengths:?}");
        }
        // A closed box, all walls, and a square obstacle in a stream.
        let cavity = mesh(&[rectangle([0.0, 1.0], [0.0, 1.0])], 0.05, &[1, 2, 3, 4], layer(0.01, 1.2, None, None)).unwrap();
        check(&cavity, 1.0);
        let square: Vec<Curve> = polygon(&[[-0.5, -0.5], [-0.5, 0.5], [0.5, 0.5], [0.5, -0.5]], 11);
        let loops = [rectangle([-4.0, 8.0], [-4.0, 4.0]), square];
        check(&mesh(&loops, 0.8, &[11, 12, 13, 14], layer(0.02, 1.2, None, Some(0.1))).unwrap(), 95.0);
    }

    #[test]
    fn the_loops_orientation_does_not_change_the_region() {
        let outline = [[-4.0, -4.0], [8.0, -4.0], [8.0, 4.0], [-4.0, 4.0]];
        // From the same corner, the other way round.
        let mut reversed = outline;
        reversed[1..].reverse();
        let of = |outline: &[P]| mesh(&[polygon(outline, 1), circle(0.5, 9)], 0.8, &[9], layer(0.02, 1.2, None, Some(0.1))).unwrap();
        let (m, n) = (of(&outline), of(&reversed));
        let areas = |m: &FlowSection| m.quads.iter().map(|q| area(&q.map(|v| m.nodes[v as usize]))).collect::<Vec<f64>>();
        for m in [&m, &n] {
            assert!(areas(m).iter().all(|a| *a > 0.0));
        }
        // The same region: the same area, and the same layers round the hole.
        let (a, b): (f64, f64) = (areas(&m).iter().sum(), areas(&n).iter().sum());
        assert!((a - b).abs() < 1e-12 * a, "{a} against {b}");
        assert_eq!(m.stacks, n.stacks);
    }

    #[test]
    fn a_narrow_gap_shortens_the_layers_and_refuses_a_count_that_does_not_fit() {
        // Walls 0.3 apart with cells 0.1 long: layers up to 0.1 cells high would meet.
        let loops = [rectangle([0.0, 3.0], [0.0, 0.3])];
        let m = mesh(&loops, 0.1, &[1, 3], layer(0.01, 1.2, None, None)).unwrap();
        assert!(m.stacks.iter().any(|s| s.shortened), "{:?}", m.stacks);
        check(&m, 0.9);
        let e = mesh(&loops, 0.1, &[1, 3], layer(0.05, 1.2, Some(8), None)).unwrap_err();
        assert!(e.message().render(&crate::message::Bare).contains("does not fit"), "{e}");
    }

    /// Fronts that passed each other whole bound a proper annulus again, with the hole's front outside.
    #[test]
    fn fronts_that_swapped_places_do_not_fit() {
        let square = |r: f64| vec![[-r, -r], [r, -r], [r, r], [-r, r]];
        let hole = |r: f64| square(r).into_iter().rev().collect::<Vec<P>>();
        assert!(regular(&[square(2.0), hole(1.0)]).unwrap());
        assert!(!regular(&[square(1.0), hole(2.0)]).unwrap());
        assert!(!regular(&[square(2.0), square(1.0)]).unwrap() && !regular(&[square(2.0), hole(2.0)]).unwrap());
    }

    #[test]
    fn hostile_layers_and_faces_beside_a_wall_are_refused() {
        let loops = [rectangle([0.0, 1.0], [0.0, 1.0])];
        for bad in [
            layer(0.0, 1.2, None, None),
            layer(f64::NAN, 1.2, None, None),
            layer(0.01, 0.9, None, None),
            layer(0.01, f64::INFINITY, None, None),
            layer(0.01, 1.2, Some(0), None),
            layer(0.01, 1.2, Some(MAX_LAYERS + 1), None),
            layer(0.01, 1.2, None, Some(-1.0)),
        ] {
            assert!(mesh(&loops, 0.1, &[1], bad).is_err());
        }
        assert!(mesh(&loops, 0.1, &[7], layer(0.01, 1.2, None, None)).is_err(), "no such wall");
        assert!(mesh(&[], 0.1, &[1], layer(0.01, 1.2, None, None)).is_err());
        // A flat bottom whose front half has no layer: there is nothing for the layer's end to climb.
        let flat = [polygon(&[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]], 1)];
        assert!(mesh(&flat, 0.1, &[2], layer(0.01, 1.2, None, None)).is_err());
        // The tail of a wedge turns by more than 120°.
        let wedge = polygon(&[[0.0, 0.0], [-1.0, 0.1], [-1.0, -0.1]], 11);
        let e = mesh(&[rectangle([-4.0, 4.0], [-4.0, 4.0]), wedge], 0.5, &[11, 12, 13], layer(0.01, 1.2, None, Some(0.05))).unwrap_err();
        assert!(e.message().render(&crate::message::Bare).contains("120°"), "{e}");
    }
}
