//! The blocks of a face with round holes: straight lines right across it that put every hole in a
//! box of its own, so each box is an O-grid and the rest of the face rectangles, whose rows and
//! columns run from edge to edge.
//!
//! On a planar face with four corners the lines run along its sides ([`super::blocks::outline_frame`]).
//! On a cylinder between two rims (a tube's wall with holes through it) they are the rings across
//! its axis and the lines along it, the unrolled wall's two directions. A line along the axis is
//! where a plane through the axis cuts the wall, so it comes with the line facing it: the lines
//! are chosen for the holes on both sides at once, and a hole through both walls has one pair.
//!
//! In each direction the holes whose extents overlap share a band. A band's lines lie
//! [`FRAME_RADII`] hole radii from its holes' centres (the O-grid's frame: Tam and Armstrong,
//! *2D finite element mesh generation by medial axis subdivision*, Advances in Engineering
//! Software 13(5–6):313–324, 1991), and two bands too close for that share the line half-way
//! between their holes, where the medial axis of two facing walls runs. Every line crossing the
//! whole face, a row or column of blocks is one chain of opposite sides, which interval
//! assignment gives one count (Tam and Armstrong, *Finite element mesh control by integer
//! programming*, IJNME 36:2581–2605, 1993; Mitchell, *High fidelity interval assignment*, 6th
//! International Meshing Roundtable, 1997).

use std::f64::consts::{PI, TAU};

use super::blocks::{FRAME_RADII, FaceLoops, outline_frame, range_along, runs_through};
use crate::tet::geometry::AnalyticSurface;
use crate::vec3::{add, atan2, cross, dist, dot, norm, scale, sub, unit};

type P = [f64; 3];

/// Most holes a face is laid out round.
const MAX_HOLES: usize = 256;

/// Two angles nearer than this are one: far above the rounding of an angle read from a loop's
/// points, far below any element's.
const ROUNDING: f64 = 1e-9; // unit-factors: radians

/// The two directions of a face: straight on a plane, along and round the axis on a cylinder.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Chart {
    /// A point and the unit directions along the outline's first side and across it.
    Plane {
        origin: P,
        u: P,
        v: P,
    },
    Cylinder(Wall),
}

/// A round hole in its box: a point on the hole's axis at the face, its radius, the face's normal
/// there, and the directions of the box's diagonals when the hole is in its middle.
#[derive(Debug, Clone, PartialEq)]
pub struct BoxedHole {
    pub centre: P,
    pub radius: f64,
    pub normal: P,
    pub diagonals: Option<[P; 2]>,
}

/// The planes that cut a face into blocks round its holes ([`hole_blocks`]).
#[derive(Debug, Clone, PartialEq)]
pub struct HoleBlocks {
    /// The planes that cut the whole face one after another, each a point and a unit normal
    /// towards the next: the lines across the outline's first side, or a cylinder's rings.
    pub first: Vec<(P, P)>,
    /// The planes that then cut every piece: the lines along that side, each normal towards the
    /// next, or the planes through a cylinder's axis in the order of their angle.
    pub second: Vec<(P, P)>,
    /// Whether the second planes go through an axis, each cutting a ring in two places.
    pub round: bool,
    pub holes: Vec<BoxedHole>,
    /// Where the planes cross the face's boundary.
    pub ends: Vec<P>,
    chart: Chart,
    /// The second lines' angles, when `round`.
    angles: Vec<f64>,
}

/// A hole's middle, half its extent and half its frame's in one direction.
type Extent = (f64, f64, f64);

/// The extent from `a` to `b`, its frame [`FRAME_RADII`] times as wide.
fn extent((a, b): (f64, f64)) -> Extent {
    (0.5 * (a + b), 0.5 * (b - a), 0.5 * FRAME_RADII * (b - a))
}

/// The lines in one direction and, per hole, how far those beside it are from its middle.
type Lines = (Vec<f64>, Vec<(f64, f64)>);

/// The lines in both directions (`first` and `second` give a direction's for its extents; a unit
/// of the second's is `per` long) that box every hole well ([`well_cut`]): where a band shared
/// with a larger hole makes a box too long, the hole's frame grows across it to the box's square.
fn settled(
    mut us: Vec<Extent>,
    mut vs: Vec<Extent>,
    per: f64,
    first: impl Fn(&[Extent]) -> Option<Lines>,
    second: impl Fn(&[Extent]) -> Option<Lines>,
) -> Option<(Lines, Lines)> {
    // A frame that grows may widen its own band, and so another box: once each way per hole.
    for _ in 0..=2 * us.len() {
        let (a, b) = (first(&us)?, second(&vs)?);
        let mut grown = false;
        let mut settled = true;
        for ((hu, hv), (&du, &dv)) in us.iter_mut().zip(vs.iter_mut()).zip(a.1.iter().zip(&b.1)) {
            let dv = (dv.0 * per, dv.1 * per);
            if well_cut(du, dv) {
                continue;
            }
            settled = false;
            let (wide_u, wide_v) = (du.0.max(du.1), dv.0.max(dv.1));
            let (frame, to) = if wide_u < wide_v { (&mut hu.2, wide_v) } else { (&mut hv.2, wide_u / per) };
            if *frame < to {
                *frame = to;
                grown = true;
            }
        }
        if settled {
            return Some((a, b));
        }
        if !grown {
            return None;
        }
    }
    None
}

/// The lines round the bands of `holes` between `lo` and `hi` (see the module docs), ascending;
/// `None` when two lines, or a line and an end, are not more than `size` apart.
fn lines_between(holes: &[Extent], lo: f64, hi: f64, size: f64) -> Option<Vec<f64>> {
    let bands = bands(holes);
    let mut out = Vec::new();
    let first = bands.first()?;
    if first.wide.0 - lo > size {
        out.push(first.wide.0);
    }
    for w in bands.windows(2) {
        between(&w[0], &w[1], 0.0, size, &mut out);
    }
    let last = bands.last()?;
    if hi - last.wide.1 > size {
        out.push(last.wide.1);
    }
    let all: Vec<f64> = std::iter::once(lo).chain(out.iter().copied()).chain([hi]).collect();
    all.windows(2).all(|w| w[1] - w[0] > size).then_some(out)
}

/// As [`lines_between`], on a circle of half a turn: the angles in `[0, π)` of planes through an
/// axis, each a line on both sides of it. `size` is an angle. At least two.
fn lines_round(holes: &[Extent], size: f64) -> Option<Vec<f64>> {
    // From the end of the hole with the widest gap after it, so no hole runs over the start.
    let gap = |end: f64| holes.iter().map(|&(c, r, _)| (c - r - end).rem_euclid(PI)).fold(f64::INFINITY, f64::min);
    let clear = |end: f64| holes.iter().all(|&(c, r, _)| r < 0.5 * PI && (end - (c - r)).rem_euclid(PI) >= 2.0 * r - ROUNDING);
    let start = holes.iter().map(|&(c, r, _)| c + r).filter(|&e| clear(e)).max_by(|a, b| gap(*a).total_cmp(&gap(*b)))?;
    // A hole's start just before the origin by rounding is not a whole turn on.
    let turned: Vec<Extent> = holes.iter().map(|&(c, r, w)| ((c - r - start + ROUNDING).rem_euclid(PI) - ROUNDING + r, r, w)).collect();
    let bands = bands(&turned);
    let mut out = Vec::new();
    for w in bands.windows(2) {
        between(&w[0], &w[1], 0.0, size, &mut out);
    }
    between(bands.last()?, bands.first()?, PI, size, &mut out);
    let mut out: Vec<f64> = out.into_iter().map(|t| (t + start).rem_euclid(PI)).collect();
    out.sort_by(f64::total_cmp);
    apart_round(&out, size).then_some(out)
}

/// Whether `angles` (ascending, of half a turn) are two or more, each more than `size` from the
/// next round the half turn.
fn apart_round(angles: &[f64], size: f64) -> bool {
    let wrapped = angles.first().map(|a| a + PI);
    angles.len() >= 2 && angles.iter().zip(angles.iter().skip(1).copied().chain(wrapped)).all(|(a, b)| b - a > size)
}

/// Holes whose extents overlap: from the first's start to the last's end, and the same out to
/// their frames.
struct Band {
    tight: (f64, f64),
    wide: (f64, f64),
}

fn bands(holes: &[Extent]) -> Vec<Band> {
    let mut sorted = holes.to_vec();
    sorted.sort_by(|a, b| (a.0 - a.1).total_cmp(&(b.0 - b.1)));
    let mut out: Vec<Band> = Vec::new();
    for (c, r, w) in sorted {
        let (tight, wide) = ((c - r, c + r), (c - w, c + w));
        match out.last_mut() {
            Some(b) if tight.0 < b.tight.1 => {
                b.tight.1 = b.tight.1.max(tight.1);
                b.wide = (b.wide.0.min(wide.0), b.wide.1.max(wide.1));
            }
            _ => out.push(Band { tight, wide }),
        }
    }
    out
}

/// The lines between band `a` and the next, `b` moved on by `turn`: each band's own, or the one
/// half-way between their holes.
fn between(a: &Band, b: &Band, turn: f64, size: f64, out: &mut Vec<f64>) {
    if b.wide.0 + turn - a.wide.1 > size {
        out.extend([a.wide.1, b.wide.0 + turn]);
    } else {
        out.push(0.5 * (a.tight.1 + b.tight.0 + turn));
    }
}

/// A hole's box in one direction: how far the lines of `lines` either side of its middle are from
/// it; `None` when one is missing, crosses the hole or leaves less than half an element (`size`)
/// between them.
fn beside(hole: Extent, size: f64, lines: impl Iterator<Item = f64> + Clone) -> Option<(f64, f64)> {
    let (c, r, _) = hole;
    let below = lines.clone().filter(|&l| l <= c).fold(f64::NEG_INFINITY, f64::max);
    let above = lines.filter(|&l| l > c).fold(f64::INFINITY, f64::min);
    let (a, b) = (c - below, above - c);
    (a.is_finite() && b.is_finite() && a.min(b) - r > 0.5 * size).then_some((a, b))
}

/// Whether the cuts from the corners of a box to its hole's middle turn by 30° or more from its
/// sides (tan² 30° = 1/3), below which the mesher moves nodes to better an element's corner
/// ([`super::quad`]): `u` and `v` are how far its sides are from the middle.
fn well_cut(u: (f64, f64), v: (f64, f64)) -> bool {
    [u.0, u.1].into_iter().all(|a| [v.0, v.1].into_iter().all(|b| 3.0 * a.min(b).powi(2) >= a.max(b).powi(2)))
}

/// The directions of the diagonals of a box about its middle, `u` and `v` its sides' directions;
/// `None` when the hole is off its middle by more than `tol`.
fn diagonals(u: P, v: P, du: (f64, f64), dv: (f64, f64), tol: f64) -> Option<[P; 2]> {
    let centred = |d: (f64, f64)| (d.0 - d.1).abs() <= tol;
    if !centred(du) || !centred(dv) {
        return None;
    }
    let (a, b) = (scale(u, 0.5 * (du.0 + du.1)), scale(v, 0.5 * (dv.0 + dv.1)));
    Some([unit(add(a, b))?, unit(sub(a, b))?])
}

/// The blocks of the face of loops `f` on `surface` round its holes, when it is planar with four
/// corners or a cylinder's wall between two rims, and no hole has corners; `None` where straight
/// lines cannot put each hole well inside a box of its own, with room for an element (`size`)
/// between them. A wall about the axis of one of `others` takes that one's lines along the axis
/// where they suit its holes, so the two walls of a tube line up.
/// `tol`: how far the loops may stray from the exact edges.
pub fn hole_blocks(f: &FaceLoops, surface: &AnalyticSurface, size: f64, tol: f64, others: &[HoleBlocks]) -> Option<HoleBlocks> {
    if !(size > 0.0 && size.is_finite()) || f.loops.len() > MAX_HOLES {
        return None;
    }
    let blocks = match *surface {
        AnalyticSurface::Plane { normal, .. } => plate(f, normal, size, tol),
        AnalyticSurface::Cylinder { origin, axis, radius } => tube(f, origin, axis, radius, size, tol, others),
        _ => None,
    }?;
    Some(HoleBlocks { ends: blocks.first.iter().chain(&blocks.second).flat_map(|&(p, d)| crossings(f, p, d)).collect(), ..blocks })
}

fn plate(f: &FaceLoops, normal: P, size: f64, tol: f64) -> Option<HoleBlocks> {
    let outline = f.loops.first()?;
    if f.loops.len() < 2 || f.corners.iter().skip(1).any(|c| !c.is_empty()) {
        return None;
    }
    let (origin, u, v) = outline_frame(f, normal)?;
    let extents = |d: P| -> Vec<Extent> { f.loops.iter().skip(1).map(|l| range_along(l, origin, d)).map(extent).collect() };
    let (us, vs) = (extents(u), extents(v));
    let ((u0, u1), (v0, v1)) = (range_along(outline, origin, u), range_along(outline, origin, v));
    let lines = |holes: &[Extent], lo: f64, hi: f64| -> Option<Lines> {
        let lines = lines_between(holes, lo, hi, size)?;
        let all = std::iter::once(lo).chain(lines.iter().copied()).chain([hi]);
        let boxes = holes.iter().map(|&h| beside(h, size, all.clone())).collect::<Option<_>>()?;
        Some((lines, boxes))
    };
    let ((first, across_u), (second, across_v)) = settled(us.clone(), vs.clone(), 1.0, |us| lines(us, u0, u1), |vs| lines(vs, v0, v1))?;
    let plane = |d: P| move |t: &f64| (add(origin, scale(d, *t)), d);
    let planes = |ts: &[f64], d: P| -> Vec<(P, P)> { ts.iter().map(plane(d)).collect() };
    let (across, along) = (planes(&first, u), planes(&second, v));
    if !across.iter().all(|&(p, d)| runs_through(f, p, d, false, size)) || !along.iter().all(|&(p, d)| runs_through(f, p, d, true, size)) {
        return None;
    }
    let mut holes = Vec::new();
    let mut boxes: Vec<(f64, f64)> = Vec::new();
    for ((&hu, &hv), (&du, &dv)) in us.iter().zip(&vs).zip(across_u.iter().zip(&across_v)) {
        // One hole to a box.
        let corner = (hu.0 - du.0, hv.0 - dv.0);
        if boxes.contains(&corner_key(corner, size)) {
            return None;
        }
        boxes.push(corner_key(corner, size));
        holes.push(BoxedHole {
            centre: add(origin, add(scale(u, hu.0), scale(v, hv.0))),
            radius: hu.1.max(hv.1),
            normal: unit(normal)?,
            diagonals: diagonals(u, v, du, dv, tol),
        });
    }
    let chart = Chart::Plane { origin, u, v };
    Some(HoleBlocks { first: across, second: along, round: false, holes, ends: Vec::new(), chart, angles: Vec::new() })
}

/// A box's lowest corner in whole steps of half `size`: two boxes' corners are more than `size`
/// apart, so theirs differ.
fn corner_key(corner: (f64, f64), size: f64) -> (f64, f64) {
    ((2.0 * corner.0 / size).round(), (2.0 * corner.1 / size).round())
}

/// A cylinder unrolled: a point on its axis, the axis, the direction its angles are measured
/// from and the one a quarter turn on (all unit), and its radius.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Wall {
    origin: P,
    axis: P,
    e1: P,
    e2: P,
    radius: f64,
}

impl Wall {
    /// The cylinder of `radius` about the axis through `origin`, its angles from the world axis
    /// least along that.
    pub(super) fn new(origin: P, axis: P, radius: f64) -> Option<Wall> {
        let axis = unit(axis)?;
        let k = (0..3).min_by(|&i, &j| axis[i].abs().total_cmp(&axis[j].abs()))?;
        let mut x = [0.0; 3];
        x[k] = 1.0;
        let e1 = unit(sub(x, scale(axis, dot(x, axis))))?;
        (radius > 0.0 && radius.is_finite()).then(|| Wall { origin, axis, e1, e2: cross(axis, e1), radius })
    }

    /// The angle and height of `p`.
    pub(super) fn unrolled(&self, p: P) -> (f64, f64) {
        let d = sub(p, self.origin);
        (atan2(dot(d, self.e2), dot(d, self.e1)), dot(d, self.axis))
    }

    /// The unit direction from the axis at `angle`.
    fn out(&self, angle: f64) -> P {
        add(scale(self.e1, libm::cos(angle)), scale(self.e2, libm::sin(angle)))
    }

    /// The point of the axis at `height`.
    fn on_axis(&self, height: f64) -> P {
        add(self.origin, scale(self.axis, height))
    }

    /// The point at `angle` and `height`.
    pub(super) fn at(&self, angle: f64, height: f64) -> P {
        add(self.on_axis(height), scale(self.out(angle), self.radius))
    }

    /// `p` moved onto the cylinder, straight away from or to its axis (`p` itself on the axis).
    pub(super) fn onto(&self, p: P) -> P {
        let foot = self.on_axis(self.unrolled(p).1);
        unit(sub(p, foot)).map_or(p, |d| add(foot, scale(d, self.radius)))
    }
}

/// `angle` within half a turn of zero.
pub(super) fn wrapped(angle: f64) -> f64 {
    (angle + PI).rem_euclid(TAU) - PI
}

/// `cycle`'s angles about the axis, each the last plus the turn between them, its heights, and
/// how far it goes round in all.
fn unroll(cycle: &[P], wall: &Wall) -> Option<(Vec<f64>, Vec<f64>, f64)> {
    let at: Vec<(f64, f64)> = cycle.iter().map(|&p| wall.unrolled(p)).collect();
    let (&(first, _), &(last, _)) = (at.first()?, at.last()?);
    let mut angles = vec![first];
    for w in at.windows(2) {
        angles.push(angles.last().copied().unwrap_or(first) + wrapped(w[1].0 - w[0].0));
    }
    let turn = angles.last().copied()? + wrapped(first - last) - first;
    Some((angles, at.into_iter().map(|a| a.1).collect(), turn))
}

fn span(xs: &[f64]) -> (f64, f64) {
    xs.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &x| (lo.min(x), hi.max(x)))
}

fn tube(f: &FaceLoops, origin: P, axis: P, radius: f64, size: f64, tol: f64, others: &[HoleBlocks]) -> Option<HoleBlocks> {
    let own = Wall::new(origin, axis, radius)?;
    // Angles are measured as on a wall about the same axis, so theirs compare.
    let shared = others.iter().find_map(|o| match o.chart {
        Chart::Cylinder(w) if same_axis((w.origin, w.axis), (own.origin, own.axis), tol) => Some((Wall { radius, ..w }, o.angles.as_slice())),
        _ => None,
    });
    let wall = shared.map_or(own, |(w, _)| w);
    // The rims go round the axis; the holes do not.
    let (mut rims, mut round, mut along): (Vec<(f64, f64)>, Vec<Extent>, Vec<Extent>) = Default::default();
    for (cycle, corners) in f.loops.iter().zip(&f.corners) {
        let (angles, heights, turn) = unroll(cycle, &wall)?;
        let ((a0, a1), (z0, z1)) = (span(&angles), span(&heights));
        if turn.abs() > PI {
            rims.push((z0, z1));
        } else if corners.is_empty() {
            round.push(extent((a0, a1)));
            along.push(extent((z0, z1)));
        } else {
            return None;
        }
    }
    rims.sort_by(|a, b| a.0.total_cmp(&b.0));
    let ([low, high], false) = (rims.as_slice(), round.is_empty()) else { return None };
    // The rings end on the wall at the rims' nearest points.
    let rings_of = |holes: &[Extent]| -> Option<Lines> {
        let rings = lines_between(holes, low.1, high.0, size)?;
        let all = std::iter::once(low.1).chain(rings.iter().copied()).chain([high.0]);
        let boxes = holes.iter().map(|&h| beside(h, size, all.clone())).collect::<Option<_>>()?;
        Some((rings, boxes))
    };
    let round_of = |angles: Vec<f64>, holes: &[Extent]| -> Option<Lines> {
        // Every line's angle on both sides of the axis, within a turn of the hole.
        let near = |h: Extent| {
            let turns = (h.0 / PI).floor();
            angles.iter().flat_map(move |&a| (-2..=2).map(move |k| a + (turns + f64::from(k)) * PI))
        };
        let boxes =
            apart_round(&angles, size / radius).then(|| holes.iter().map(|&h| beside(h, size / radius, near(h))).collect::<Option<_>>())??;
        Some((angles, boxes))
    };
    let all = |second: &dyn Fn(&[Extent]) -> Option<Lines>| settled(along.clone(), round.clone(), radius, rings_of, second);
    let ((rings, across_a), (angles, across_r)) = shared
        .and_then(|(_, a)| all(&|holes| round_of(a.to_vec(), holes)))
        .or_else(|| all(&|holes| round_of(lines_round(holes, size / radius)?, holes)))?;
    let mut holes = Vec::new();
    let mut boxes: Vec<(f64, f64)> = Vec::new();
    for ((&hr, &ha), (&dr, &da)) in round.iter().zip(&along).zip(across_r.iter().zip(&across_a)) {
        // One hole to a box.
        let corner = corner_key(((hr.0 - dr.0).rem_euclid(TAU) * radius, ha.0 - da.0), size);
        if boxes.contains(&corner) {
            return None;
        }
        boxes.push(corner);
        let out = wall.out(hr.0);
        let across = (radius * libm::sin(dr.0), radius * libm::sin(dr.1));
        holes.push(BoxedHole {
            centre: wall.at(hr.0, ha.0),
            radius: ha.1,
            normal: out,
            diagonals: diagonals(cross(wall.axis, out), wall.axis, across, da, tol),
        });
    }
    Some(HoleBlocks {
        first: rings.iter().map(|&z| (wall.on_axis(z), wall.axis)).collect(),
        second: angles.iter().map(|&t| (wall.origin, wall.out(t + 0.5 * PI))).collect(),
        round: true,
        holes,
        ends: Vec::new(),
        chart: Chart::Cylinder(wall),
        angles,
    })
}

/// Whether two axes (a point and a unit direction) are one line, within `tol` at their points.
fn same_axis(a: (P, P), b: (P, P), tol: f64) -> bool {
    let off = sub(b.0, a.0);
    norm(cross(a.1, b.1)) <= f64::EPSILON.sqrt() && norm(sub(off, scale(a.1, dot(off, a.1)))) <= tol
}

/// Where the plane through `point` of normal `d` crosses the loops of `f`.
pub fn crossings(f: &FaceLoops, point: P, d: P) -> Vec<P> {
    let side = |p: P| dot(sub(p, point), d);
    f.loops
        .iter()
        .flat_map(|cycle| cycle.iter().zip(cycle.iter().skip(1).chain(cycle.first())))
        .filter(|(a, b)| (side(**a) > 0.0) != (side(**b) > 0.0))
        .map(|(&a, &b)| add(a, scale(sub(b, a), side(a) / (side(a) - side(b)))))
        .collect()
}

impl HoleBlocks {
    /// Whether `p` lies on the face's surface, within `tol`.
    pub fn on_surface(&self, p: P, tol: f64) -> bool {
        match self.chart {
            Chart::Plane { origin, u, v } => dot(sub(p, origin), cross(u, v)).abs() <= tol,
            Chart::Cylinder(wall) => dist(p, wall.onto(p)) <= tol,
        }
    }

    /// The rims of a wall with holes, its loops `f`: those of them that are circles about the axis.
    pub fn rims_between(&self, f: &FaceLoops, tol: f64) -> Vec<(f64, f64)> {
        f.loops
            .iter()
            .filter_map(|l| self.rims(&FaceLoops { loops: vec![l.clone()], corners: Vec::new(), corner_at: Vec::new() }, tol))
            .flatten()
            .collect()
    }

    /// The rims of the face of loops `f`, each its height along the axis of these blocks and its
    /// radius, when its loops are circles about that axis (within `tol`).
    pub fn rims(&self, f: &FaceLoops, tol: f64) -> Option<Vec<(f64, f64)>> {
        let Chart::Cylinder(wall) = self.chart else { return None };
        f.loops
            .iter()
            .map(|cycle| {
                let (_, heights, turn) = unroll(cycle, &wall)?;
                let radii: Vec<f64> = cycle.iter().zip(&heights).map(|(&p, &z)| dist(p, wall.on_axis(z))).collect();
                let ((z0, z1), (r0, r1)) = (span(&heights), span(&radii));
                (turn.abs() > PI && z1 - z0 <= tol && r1 - r0 <= tol && r0 > tol).then_some((0.5 * (z0 + z1), r1))
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const N: P = [0.0, 0.0, 1.0];
    const PLANE: AnalyticSurface = AnalyticSurface::Plane { normal: N, point: [0.0; 3] };
    const WALL: AnalyticSurface = AnalyticSurface::Cylinder { origin: [0.0; 3], axis: N, radius: 100.0 };

    fn turn(n: u32) -> impl DoubleEndedIterator<Item = f64> {
        (0..n).map(move |k| TAU * f64::from(k) / f64::from(n))
    }

    /// A `length` × `width` plate with holes (centre, radius).
    fn plate_with(length: f64, width: f64, holes: &[([f64; 2], f64)]) -> FaceLoops {
        let mut loops = vec![vec![[0.0, 0.0, 0.0], [length, 0.0, 0.0], [length, width, 0.0], [0.0, width, 0.0]]];
        loops.extend(holes.iter().map(|&(c, r)| turn(64).rev().map(|t| [c[0] + r * t.cos(), c[1] + r * t.sin(), 0.0]).collect()));
        FaceLoops::of(loops, 30f64.to_radians().cos())
    }

    /// A 400 long tube wall of radius `radius` with holes of radius `r` at (angle, height).
    fn wall_with(radius: f64, r: f64, holes: &[(f64, f64)]) -> FaceLoops {
        let at = |t: f64, z: f64| [radius * t.cos(), radius * t.sin(), z];
        let mut loops = vec![turn(96).map(|t| at(t, 0.0)).collect(), turn(96).rev().map(|t| at(t, 400.0)).collect::<Vec<P>>()];
        loops.extend(holes.iter().map(|&(a, z)| turn(64).rev().map(|t| at(a + (r * t.cos() / radius).asin(), z + r * t.sin())).collect()));
        FaceLoops::of(loops, 30f64.to_radians().cos())
    }

    fn along(planes: &[(P, P)], k: usize) -> Vec<f64> {
        planes.iter().map(|p| p.0[k]).collect()
    }

    fn near(a: &[f64], b: &[f64]) -> bool {
        a.len() == b.len() && a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-6)
    }

    #[test]
    fn holes_in_line_share_their_lines() {
        let holes: Vec<([f64; 2], f64)> = [100.0, 300.0].iter().flat_map(|&x| [75.0, 225.0].map(|y| ([x, y], 15.0))).collect();
        let b = hole_blocks(&plate_with(400.0, 300.0, &holes), &PLANE, 8.0, 0.1, &[]).unwrap();
        assert!(near(&along(&b.first, 0), &[70.0, 130.0, 270.0, 330.0]), "{b:?}");
        // The second direction runs down the plate from its first side.
        let mut rows = along(&b.second, 1);
        rows.sort_by(f64::total_cmp);
        assert!(near(&rows, &[45.0, 105.0, 195.0, 255.0]), "{b:?}");
        assert!(b.holes.len() == 4 && b.holes.iter().all(|h| h.diagonals.is_some()) && b.ends.len() == 16, "{b:?}");
    }

    #[test]
    fn close_holes_share_the_line_between_them() {
        let b = hole_blocks(&plate_with(300.0, 200.0, &[([120.0, 100.0], 20.0), ([180.0, 100.0], 20.0)]), &PLANE, 8.0, 0.1, &[]).unwrap();
        assert!(near(&along(&b.first, 0), &[80.0, 150.0, 220.0]), "{b:?}");
    }

    /// A small hole in the row of a larger one: its box, as tall as the larger one's, is as wide.
    #[test]
    fn a_small_hole_beside_a_large_one_has_a_square_box() {
        let b = hole_blocks(&plate_with(500.0, 300.0, &[([140.0, 150.0], 30.0), ([360.0, 150.0], 15.0)]), &PLANE, 8.0, 0.1, &[]).unwrap();
        assert!(near(&along(&b.first, 0), &[80.0, 200.0, 300.0, 420.0]) && b.second.len() == 2, "{b:?}");
        assert!(b.holes.iter().all(|h| h.diagonals.is_some()), "{b:?}");
    }

    /// Staggered so a straight line past one hole would cross the other, or no element fits
    /// between: not laid out.
    #[test]
    fn holes_no_straight_line_parts_are_not_laid_out() {
        for holes in [[([120.0, 60.0], 20.0), ([150.0, 85.0], 20.0)], [([120.0, 100.0], 20.0), ([162.0, 100.0], 20.0)]] {
            assert_eq!(hole_blocks(&plate_with(300.0, 200.0, &holes), &PLANE, 8.0, 0.1, &[]), None, "{holes:?}");
        }
        // A hole smaller than an element, and a hostile size.
        assert_eq!(hole_blocks(&plate_with(300.0, 200.0, &[([120.0, 100.0], 1.0)]), &PLANE, 8.0, 0.1, &[]), None);
        assert_eq!(hole_blocks(&plate_with(300.0, 200.0, &[([120.0, 100.0], 20.0)]), &PLANE, f64::NAN, 0.1, &[]), None);
    }

    #[test]
    fn a_hole_through_both_walls_of_a_tube_has_one_pair_of_planes() {
        let b = hole_blocks(&wall_with(100.0, 30.0, &[(0.0, 200.0), (PI, 200.0)]), &WALL, 8.0, 0.1, &[]).unwrap();
        assert!(near(&along(&b.first, 2), &[140.0, 260.0]) && b.round && b.second.len() == 2 && b.holes.len() == 2, "{b:?}");
        // Each plane through the axis, twice the hole's half angle from its middle.
        let half = 2.0 * 0.3f64.asin();
        assert!(b.second.iter().all(|(_, d)| (d[1].abs() - half.cos()).abs() < 1e-3 && d[2].abs() < 1e-12), "{b:?}");
        // Both rims are crossed on both sides by each.
        assert_eq!(b.ends.len(), 8, "{b:?}");
        // The bore's wall takes the same planes, whichever its own would be.
        let AnalyticSurface::Cylinder { origin, axis, .. } = WALL else { return };
        let bore = AnalyticSurface::Cylinder { origin, axis: scale(axis, -1.0), radius: 94.0 };
        let inner = hole_blocks(&wall_with(94.0, 30.0, &[(0.0, 200.0), (PI, 200.0)]), &bore, 8.0, 0.1, std::slice::from_ref(&b)).unwrap();
        assert_eq!(inner.second, b.second);
    }

    #[test]
    fn holes_round_a_tube_are_each_boxed_wherever_the_angles_start() {
        for start in [0.0, 0.4, 1.3, 2.9, 4.4] {
            let holes = [(start, 200.0), (start + 0.5 * PI, 200.0)];
            let b = hole_blocks(&wall_with(100.0, 20.0, &holes), &WALL, 8.0, 0.1, &[]).unwrap();
            assert_eq!((b.second.len(), b.holes.len()), (4, 2), "{start}: {b:?}");
        }
    }

    /// A wall with no hole, and one split along its length (not between two rims).
    #[test]
    fn other_walls_are_left_alone() {
        assert_eq!(hole_blocks(&wall_with(100.0, 30.0, &[]), &WALL, 8.0, 0.1, &[]), None);
        assert_eq!(hole_blocks(&plate_with(400.0, 300.0, &[]), &WALL, 8.0, 0.1, &[]), None);
    }
}
