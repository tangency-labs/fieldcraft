//! The blocks of a face with round holes: lines across it that put every hole in a box of its own,
//! so each box is an O-grid and the rest of the face four-sided blocks, whose rows and columns run
//! from edge to edge.
//!
//! **Three faces.** On a planar face with four corners the lines run along its sides
//! ([`super::blocks::outline_frame`]). On a cylinder between two rims (a tube's wall with holes
//! through it) they are the rings across its axis and the lines along it. On a planar face with a
//! round outline (a flange, with a bore or none) they are the circles about its centre and the
//! radii, the directions such a face is swept in (a face between two loops that turn by nothing
//! maps as a tube: Shepherd, Mitchell, Knupp and White, *Methods for multisweep automation*, 9th
//! International Meshing Roundtable, 2000). Inside the innermost circle, or where a ring is more
//! than [`WIDEST_RING`] times as wide outside as inside, the radii stop: the mesher's butterfly or
//! its stepped O-grid ([`super::mapped`]) is there instead.
//!
//! **Bands.** In each direction the holes whose extents overlap share a band. A band's lines lie
//! [`FRAME_RADII`] hole radii from its holes' centres (the O-grid's frame: Tam and Armstrong,
//! *2D finite element mesh generation by medial axis subdivision*, Advances in Engineering
//! Software 13(5–6):313–324, 1991), and two bands too close for that share the line half-way
//! between their holes, where the medial axis of two facing walls runs. Every line crossing the
//! whole face, a row or column of blocks is one chain of opposite sides, which interval
//! assignment gives one count (Tam and Armstrong, *Finite element mesh control by integer
//! programming*, IJNME 36:2581–2605, 1993; Mitchell, *High fidelity interval assignment*, 6th
//! International Meshing Roundtable, 1997). Round an axis, rings whose holes no radius parts all
//! together take radii of their own.
//!
//! **Staggered holes.** Holes no straight line across a plate parts share one box, whose outside
//! is as straight as any. The box is cut again wherever a straight line from one side of it to the
//! other parts its holes. Where none does, each hole takes a ring of its own ([`Plate::ring`]), and
//! what lies between the rings is meshed freely. Slanted cuts would keep the grid going, but skewed
//! where the stress is highest, which a four-node membrane bears badly (MacNeal and Harder, *A
//! proposed standard set of problems to test finite element accuracy*, Finite Elements in Analysis
//! and Design 1:3–20, 1985), and their counts would run on out of the box; the ring is square to
//! its hole, and the irregular nodes stay inside.
//!
//! **Crossing bores.** Where one hole opens on the wall of another, their boxes meet round the
//! edge of the body: the count of the whole side of one is, through the walls, that of the other's.
//! Were the other's box only a part of that side, a side would need as many edges as a part of it
//! (a + b = a, which no counts meet: Mitchell 1997), so the two are made as wide as each other
//! ([`Frame::Held`]), and no wider than they need be ([`CROSSED_RADII`]).
//!
//! **Lines of the faces beside.** A line of one face ends on its edge, where the face over it takes
//! it on ([`HoleBlocks::with_held`]): one set of node positions for every side a line crosses, so
//! the rows are straight round a whole block, not only counted alike.

use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use super::blocks::{FRAME_RADII, FaceLoops, outline_frame, range_along, runs_through};
use crate::tet::geometry::AnalyticSurface;
use crate::vec3::{add, atan2, cross, dist, dot, norm, scale, sub, unit};

type P = [f64; 3];
type Uv = (f64, f64);
/// A point and a unit normal.
pub type Plane = (P, P);

/// Most holes a face is laid out round.
const MAX_HOLES: usize = 256;
/// Most lines of the faces beside it a face takes on in one direction.
const MAX_HELD: usize = 64;

/// Two angles nearer than this are one: far above the rounding of an angle read from a loop's
/// points, far below any element's.
const ROUNDING: f64 = 1e-9; // unit-factors: radians

/// The widest a ring with no holes may be, its outer radius over its inner: its elements keep one
/// count all round, so they are this many times longer at its outside. Twice as wide, a whole row
/// of elements would halve in number: the transition templates' job.
const WIDEST_RING: f64 = 2.0;

/// The most a sector may turn: a cut between two radii is a wedge, so under half a turn, and a
/// four-sided block of this turn still has corners the mesher takes for corners.
const WIDEST_SECTOR: f64 = TAU / 3.0;

/// The fewest sides of the polygon a circle's cut is made of: each turns from the last by half of
/// [`super::DEFAULT_CORNER_ANGLE`], so the mesher takes none of its vertices for a corner.
const FEWEST_SIDES: usize = 24;

/// The most: a circle of a body, its radius at most half the body's diagonal, needs
/// π / acos(1 − 2·10⁻⁵) = 497 at the finest tessellation there is
/// ([`crate::MIN_RELATIVE_TOLERANCE`]). One that needs more is not cut.
const MOST_SIDES: usize = 512;

/// The least angle (its sine) a cut inside a shared box may make with the sides it ends on (a
/// tapered outline's): 45°, which a corner cut to a hole's centre halves to no less than
/// [`super::POOR_ANGLE`].
const LEAST_SLANT: f64 = FRAC_1_SQRT_2; // the sine of an angle

/// A split of a face's piece: what lies on the positive side of every plane becomes the next new
/// piece, the rest keeps the piece's number. Piece 0 is the face, new pieces are numbered from 1.
#[derive(Debug, Clone, PartialEq)]
pub struct Cut {
    pub piece: usize,
    pub planes: Vec<Plane>,
}

/// A round hole in its box: a point on the hole's axis at the face, its radius, the face's normal
/// there, and the directions of the box's corners from it, in order round the normal (`None` where
/// the hole shares its box still).
#[derive(Debug, Clone, PartialEq)]
pub struct BoxedHole {
    pub centre: P,
    pub radius: f64,
    pub normal: P,
    pub corners: Option<[P; 4]>,
}

impl BoxedHole {
    /// Whether the bore of this hole, on a plane face, opens as `other` on a wall it crosses, whose
    /// middle there is off the bore's axis when the two axes pass each other.
    pub fn opens_as(&self, other: &BoxedHole, tol: f64) -> bool {
        let off = norm(cross(sub(other.centre, self.centre), self.normal));
        (self.radius - other.radius).abs() <= 2.0 * tol && off <= 0.5 * self.radius
    }

    /// Whether this is a hole of `radius` about `axis`.
    pub fn on_axis(&self, axis: Plane, radius: f64, tol: f64) -> bool {
        same_axis((self.centre, self.normal), axis, tol) && (self.radius - radius).abs() <= tol
    }
}

/// A rim of a face round an axis: its height along it, its radius, and the unit directions from the
/// axis of the lines that end on it, in order round it.
#[derive(Debug, Clone, PartialEq)]
pub struct Rim {
    pub height: f64,
    pub radius: f64,
    pub lines: Vec<P>,
}

/// The cuts of a face into blocks round its holes ([`hole_blocks`]).
#[derive(Debug, Clone, PartialEq)]
pub struct HoleBlocks {
    /// The cuts, in order.
    pub cuts: Vec<Cut>,
    pub holes: Vec<BoxedHole>,
    /// Where the lines end on the face's outline or rims.
    pub ends: Vec<P>,
    /// A face round an axis: its rims with lines on them (none on a plate).
    pub rims: Vec<Rim>,
    layout: Layout,
}

#[derive(Debug, Clone, PartialEq)]
enum Layout {
    Plate(Plate),
    /// The wall unrolled, whether the face is a plane across its axis, and each ring's angles.
    Round(Wall, bool, Vec<Vec<f64>>),
}

/// A line `n · (u, v) = c` in a plate's frame.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Line {
    n: Uv,
    c: f64,
}

impl Line {
    fn side(&self, p: Uv) -> f64 {
        self.n.0 * p.0 + self.n.1 * p.1 - self.c
    }
}

/// Holes that share a box, the box (column, row), its cuts (the piece of the box each splits, the
/// new piece on the line's positive side) and its holes.
#[derive(Debug, Clone, PartialEq)]
struct Shared {
    cell: (usize, usize),
    cuts: Vec<(usize, Line)>,
    holes: Vec<Held>,
}

/// A hole in a piece of a shared box: the piece, the hole, and the piece's corners when it is alone
/// there, else the outer radius of the ring round it, when there is room for one.
#[derive(Debug, Clone, PartialEq)]
struct Held {
    piece: usize,
    hole: usize,
    corners: Option<Vec<Uv>>,
    ring: Option<f64>,
}

/// A plate's layout: its frame, its outline's corners in it, the lines across `u` and across `v`,
/// ascending, its holes (centre and radius) and the boxes that hold them.
#[derive(Debug, Clone, PartialEq)]
struct Plate {
    origin: P,
    u: P,
    v: P,
    outline: Vec<Uv>,
    lines: [Vec<f64>; 2],
    holes: Vec<(Uv, f64)>,
    boxes: Vec<Shared>,
    /// How far a ring's polygon may stray from its circle.
    tol: f64,
}

/// A hole's middle, half its extent and half its frame's in one direction.
type Extent = (f64, f64, f64);

/// The extent from `a` to `b`, its frame [`FRAME_RADII`] times as wide.
fn extent((a, b): (f64, f64)) -> Extent {
    (0.5 * (a + b), 0.5 * (b - a), 0.5 * FRAME_RADII * (b - a))
}

/// The extent of several, the frame as far beyond it as the largest one's is beyond its own.
fn joined(all: impl Iterator<Item = Extent>) -> Extent {
    let (lo, hi, beyond) =
        all.fold((f64::INFINITY, f64::NEG_INFINITY, 0.0f64), |(lo, hi, b), (c, r, w)| (lo.min(c - r), hi.max(c + r), b.max(w - r)));
    (0.5 * (lo + hi), 0.5 * (hi - lo), 0.5 * (hi - lo) + beyond)
}

/// The lines in one direction and, per hole, how far those beside it are from its middle.
type Lines = (Vec<f64>, Vec<(f64, f64)>);

/// The least a box may be across for its length and still be [`well_cut`]: tan 30° = 1/√3, and over
/// it by more than the rounding of the lines set from it.
const LEAST_SQUARE: f64 = 0.577_350_269_189_625_8 * (1.0 + ROUNDING); // a ratio of lengths

/// The lines in both directions (`first` and `second` give a direction's for its extents; a unit
/// of the second's is `per` long) that box every hole well ([`well_cut`]): where a band shared
/// with a larger hole makes a box too long, the hole's frame grows across it to `square` times its
/// longer half: 1 for the box's square, [`LEAST_SQUARE`] for no more than it must.
/// Only the boxes of a hole of its own (`alone`) need be well cut: one of several is cut again.
fn settled(
    mut us: Vec<Extent>,
    mut vs: Vec<Extent>,
    alone: &[bool],
    per: f64,
    square: f64,
    first: impl Fn(&[Extent]) -> Option<Lines>,
    second: impl Fn(&[Extent]) -> Option<Lines>,
) -> Option<(Lines, Lines)> {
    // A frame that grows may widen its own band, and so another box: once each way per hole.
    for _ in 0..=2 * us.len() {
        let (a, b) = (first(&us)?, second(&vs)?);
        let mut grown = false;
        let mut settled = true;
        for (((hu, hv), (&du, &dv)), &alone) in us.iter_mut().zip(vs.iter_mut()).zip(a.1.iter().zip(&b.1)).zip(alone) {
            let dv = (dv.0 * per, dv.1 * per);
            if !alone || well_cut(du, dv) {
                continue;
            }
            settled = false;
            let (wide_u, wide_v) = (du.0.max(du.1), dv.0.max(dv.1));
            let (frame, to) = if wide_u < wide_v { (&mut hu.2, square * wide_v) } else { (&mut hv.2, square * wide_u / per) };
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

/// As [`lines_between`], round a circle of `turn`: angles in `[0, turn)`, ascending. Half a turn's are
/// those of planes through an axis, each a line on both sides of it. `size` is an angle. At least
/// two.
fn lines_round(holes: &[Extent], size: f64, turn: f64) -> Option<Vec<f64>> {
    // From the end of the hole with the widest gap after it, so no hole runs over the start.
    let gap = |end: f64| holes.iter().map(|&(c, r, _)| (c - r - end).rem_euclid(turn)).fold(f64::INFINITY, f64::min);
    let clear = |end: f64| holes.iter().all(|&(c, r, _)| r < 0.5 * turn && (end - (c - r)).rem_euclid(turn) >= 2.0 * r - ROUNDING);
    let start = holes.iter().map(|&(c, r, _)| c + r).filter(|&e| clear(e)).max_by(|a, b| gap(*a).total_cmp(&gap(*b)))?;
    // A hole's start just before the origin by rounding is not a whole turn on.
    let turned: Vec<Extent> = holes.iter().map(|&(c, r, w)| ((c - r - start + ROUNDING).rem_euclid(turn) - ROUNDING + r, r, w)).collect();
    let bands = bands(&turned);
    let mut out = Vec::new();
    for w in bands.windows(2) {
        between(&w[0], &w[1], 0.0, size, &mut out);
    }
    between(bands.last()?, bands.first()?, turn, size, &mut out);
    let mut out: Vec<f64> = out.into_iter().map(|t| (t + start).rem_euclid(turn)).collect();
    out.sort_by(f64::total_cmp);
    apart_round(&out, size, turn).then_some(out)
}

/// Whether `angles` (ascending, of `turn`) are two or more, each more than `size` from the next
/// round it.
fn apart_round(angles: &[f64], size: f64, turn: f64) -> bool {
    let wrapped = angles.first().map(|a| a + turn);
    angles.len() >= 2 && angles.iter().zip(angles.iter().skip(1).copied().chain(wrapped)).all(|(a, b)| b - a > size)
}

/// `angles` (ascending, of a whole turn) with more evenly between two further apart than
/// [`WIDEST_SECTOR`], but not through one of `holes`; `None` where a hole's sector is then half a
/// turn or more.
fn filled(angles: &[f64], holes: &[Extent]) -> Option<Vec<f64>> {
    let wrapped = angles.first().map(|a| a + TAU);
    let mut out = Vec::new();
    for (&a, b) in angles.iter().zip(angles.iter().skip(1).copied().chain(wrapped)) {
        let holed = holes.iter().any(|h| (h.0 - a).rem_euclid(TAU) < b - a);
        if holed && b - a >= PI {
            return None;
        }
        let parts = if holed { 1 } else { ((b - a) / WIDEST_SECTOR - ROUNDING).ceil().max(1.0) as usize };
        out.extend((0..parts).map(|k| (a + (b - a) * k as f64 / parts as f64).rem_euclid(TAU)));
    }
    out.sort_by(f64::total_cmp);
    Some(out)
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

/// How far out from its hole a plate's box goes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Frame {
    /// This many of the hole's radii, [`FRAME_RADII`] unless another bore crosses the hole's.
    Radii(f64),
    /// To the nearest held nodes past the hole's frame: as wide as the boxes they are the ends of.
    Held,
}

/// The frame of a bore that another crosses, in hole radii. The other's box is as wide, so many
/// more of its own smaller radii; and past 1.5 radii the stress round a hole in tension is within a
/// half of the stress far off (Kirsch, 1898: 1.52 times it, 3 at the hole), which the plain grid
/// outside resolves as well.
pub const CROSSED_RADII: f64 = 1.5;

/// The blocks of the face of loops `f` on `surface` round its holes, when it is planar with four
/// corners or a round outline, or a cylinder's wall between two rims, and no hole has corners;
/// `None` where its holes cannot be boxed with room for an element (`size`) between the lines, or
/// it has none. A face like one of `others` (parallel, with the same holes) takes that one's
/// layout, and one about the same axis its lines where they suit its holes, so the two faces of a
/// plate and the two walls of a tube line up; a wall between two O-grids takes the lines through
/// their boxes' corners. `held`: nodes other faces hold on this one's outline, onto which its lines
/// move where they come within an element. `frame`: how far out its boxes go. `tol`: how far the loops may stray from the exact edges.
pub fn hole_blocks(
    f: &FaceLoops,
    surface: &AnalyticSurface,
    size: f64,
    tol: f64,
    others: &[&HoleBlocks],
    held: &[P],
    frame: Frame,
) -> Option<HoleBlocks> {
    if !(size > 0.0 && size.is_finite()) || f.loops.len() > MAX_HOLES {
        return None;
    }
    match *surface {
        AnalyticSurface::Plane { normal, .. } if f.corners.first()?.len() == 4 => {
            let plate = plate(f, normal, size, tol, others, held, frame)?;
            (!plate.holes.is_empty()).then(|| plate.blocks(f, &plate.run_on(size)))
        }
        AnalyticSurface::Plane { normal, .. } => disc(f, normal, size, tol, others),
        AnalyticSurface::Cylinder { origin, axis, radius } => tube(f, origin, axis, radius, size, tol, others),
        _ => None,
    }
}

/// The layout of a plain four-cornered planar face, with no lines yet ([`HoleBlocks::with_held`]).
pub fn plain_blocks(f: &FaceLoops, surface: &AnalyticSurface, tol: f64) -> Option<HoleBlocks> {
    let AnalyticSurface::Plane { normal, .. } = *surface else { return None };
    if f.loops.len() != 1 {
        return None;
    }
    let (origin, u, v) = outline_frame(f, normal)?;
    let mut plate = Plate { origin, u, v, outline: Vec::new(), lines: Default::default(), holes: Vec::new(), boxes: Vec::new(), tol };
    plate.outline = f.corners.first()?.iter().map(|&p| plate.uv(p)).collect();
    Some(HoleBlocks { cuts: Vec::new(), holes: Vec::new(), ends: Vec::new(), rims: Vec::new(), layout: Layout::Plate(plate) })
}

fn plate(f: &FaceLoops, normal: P, size: f64, tol: f64, others: &[&HoleBlocks], held: &[P], frame: Frame) -> Option<Plate> {
    let outline = f.loops.first()?;
    if f.loops.len() < 2 || f.corners.iter().skip(1).any(|c| !c.is_empty()) {
        return None;
    }
    // A parallel face with the same outline and holes: its layout, moved here.
    let alike = others.iter().find_map(|o| match &o.layout {
        Layout::Plate(p) => p.moved_to(f, normal, tol),
        Layout::Round(..) => None,
    });
    if let Some(p) = alike {
        return Some(p);
    }
    let (origin, u, v) = outline_frame(f, normal)?;
    let (radii, wide) = match frame {
        Frame::Radii(radii) => (radii, false),
        Frame::Held => (FRAME_RADII, true),
    };
    let framed = |e: Extent| (e.0, e.1, radii * e.1);
    let extents = |d: P| -> Vec<Extent> { f.loops.iter().skip(1).map(|l| framed(extent(range_along(l, origin, d)))).collect() };
    let (us, vs) = (extents(u), extents(v));
    let mut plate = Plate { origin, u, v, outline: Vec::new(), lines: Default::default(), holes: Vec::new(), boxes: Vec::new(), tol };
    plate.outline = f.corners.first()?.iter().map(|&p| plate.uv(p)).collect();
    plate.holes = us.iter().zip(&vs).map(|(a, b)| ((a.0, b.0), a.1.max(b.1))).collect();
    let ranges = [range_along(outline, origin, u), range_along(outline, origin, v)];
    let held = plate.held(held, tol);
    // Each hole in a box of its own; where no lines give that, the two nearest boxes' holes share
    // one, and so on.
    let mut groups: Vec<Vec<usize>> = (0..us.len()).map(|k| vec![k]).collect();
    let (lines, cells) = loop {
        // On the nodes held beside, where there is room; else on the lines' own places.
        let found = [true, false].into_iter().find_map(|snap| plate.boxed(f, &groups, (&us, &vs), ranges, snap.then_some((&held, wide)), size));
        if let Some(found) = found {
            break found;
        }
        let hull = |g: &[usize]| {
            let of = |e: &[Extent]| joined(g.iter().filter_map(|&k| e.get(k).copied()));
            (of(&us), of(&vs))
        };
        let hulls: Vec<(Extent, Extent)> = groups.iter().map(|g| hull(g)).collect();
        let apart = |a: &(Extent, Extent), b: &(Extent, Extent)| {
            let gap = |a: Extent, b: Extent| (a.0 - b.0).abs() - a.1 - b.1;
            gap(a.0, b.0).max(gap(a.1, b.1))
        };
        let (_, i, j) = hulls
            .iter()
            .enumerate()
            .flat_map(|(i, a)| hulls.iter().enumerate().skip(i + 1).map(move |(j, b)| (apart(a, b), i, j)))
            .min_by(|x, y| x.0.total_cmp(&y.0).then((x.1, x.2).cmp(&(y.1, y.2))))?;
        let taken = groups.remove(j);
        groups.get_mut(i)?.extend(taken);
    };
    plate.lines = lines;
    for (group, cell) in groups.into_iter().zip(cells) {
        let piece = plate.cell(cell);
        plate.boxes.push(plate.shared(cell, piece, group, size));
    }
    Some(plate)
}

/// `poly` (convex, in order) on either side of `line`: its negative side, then its positive one.
fn clip(poly: &[Uv], line: &Line) -> [Vec<Uv>; 2] {
    let mut out = [Vec::new(), Vec::new()];
    for (&a, &b) in poly.iter().zip(poly.iter().skip(1).chain(poly.first())) {
        let (sa, sb) = (line.side(a), line.side(b));
        if sa <= 0.0 {
            out[0].push(a);
        }
        if sa >= 0.0 {
            out[1].push(a);
        }
        if sa * sb < 0.0 {
            let t = sa / (sa - sb);
            let x = (a.0 + t * (b.0 - a.0), a.1 + t * (b.1 - a.1));
            out[0].push(x);
            out[1].push(x);
        }
    }
    out
}

/// Whether `line` parts four-cornered `poly` from one side to the opposite one, more than `size`
/// from every corner: the lesser sine of its angles with the two.
fn across(poly: &[Uv], line: &Line, size: f64) -> Option<f64> {
    let mut hit = None;
    let mut least = 1.0f64;
    let mut hits = 0;
    for (k, (&a, &b)) in poly.iter().zip(poly.iter().skip(1).chain(poly.first())).enumerate() {
        let (sa, sb) = (line.side(a), line.side(b));
        if (sa > 0.0) == (sb > 0.0) {
            continue;
        }
        let d = (b.0 - a.0, b.1 - a.1);
        let l = libm::hypot(d.0, d.1);
        let t = sa / (sa - sb);
        if t * l <= size || (1.0 - t) * l <= size || hit.is_some_and(|h| h + 2 != k) {
            return None;
        }
        (hit, hits) = (Some(k), hits + 1);
        least = least.min((sa - sb).abs() / l);
    }
    (poly.len() == 4 && hits == 2).then_some(least)
}

impl Plate {
    fn uv(&self, p: P) -> Uv {
        let d = sub(p, self.origin);
        (dot(d, self.u), dot(d, self.v))
    }

    fn at(&self, (u, v): Uv) -> P {
        add(self.origin, add(scale(self.u, u), scale(self.v, v)))
    }

    /// This layout for the face of loops `f` and normal `normal`, when that is parallel, a shift
    /// along the normal from this one's, with the same outline and holes.
    fn moved_to(&self, f: &FaceLoops, normal: P, tol: f64) -> Option<Plate> {
        let n = cross(self.u, self.v);
        let first = *f.corners.first()?.first()?;
        let level = |p: P| (dot(sub(p, first), n)).abs() <= tol;
        if norm(cross(n, unit(normal)?)) > f64::EPSILON.sqrt() || !f.loops.iter().flatten().all(|&p| level(p)) {
            return None;
        }
        let near = |a: Uv, b: Uv| libm::hypot(a.0 - b.0, a.1 - b.1) <= 2.0 * tol;
        let corners = f.corners.first()?;
        let same_outline = corners.len() == self.outline.len() && corners.iter().all(|&c| self.outline.iter().any(|&o| near(self.uv(c), o)));
        let same_holes = f.loops.len() == self.holes.len() + 1
            && f.loops.iter().skip(1).all(|l| {
                let ((a0, a1), (b0, b1)) = (range_along(l, self.origin, self.u), range_along(l, self.origin, self.v));
                let r = 0.5 * (a1 - a0).max(b1 - b0);
                self.holes.iter().any(|&(c, s)| near((0.5 * (a0 + a1), 0.5 * (b0 + b1)), c) && (r - s).abs() <= tol)
            });
        (same_outline && same_holes).then(|| Plate { origin: add(self.origin, scale(n, dot(sub(first, self.origin), n))), ..self.clone() })
    }

    /// Whether the outline is a rectangle along the frame, within `tol`.
    fn rectangle(&self, tol: f64) -> bool {
        let ((u0, u1), (v0, v1)) = self.ranges();
        self.outline.iter().all(|&(u, v)| (u - u0).abs().min((u1 - u).abs()) <= tol && (v - v0).abs().min((v1 - v).abs()) <= tol)
    }

    fn ranges(&self) -> (Uv, Uv) {
        (span(&self.outline.iter().map(|p| p.0).collect::<Vec<_>>()), span(&self.outline.iter().map(|p| p.1).collect::<Vec<_>>()))
    }

    /// Where `points` hold the sides of a rectangular outline: the `u` of those on the sides along
    /// `u`, each with its side (the nearer first), and the `v` of those on the others.
    fn held(&self, points: &[P], tol: f64) -> [Vec<(f64, bool)>; 2] {
        let mut out = [Vec::new(), Vec::new()];
        if !self.rectangle(tol) {
            return out;
        }
        let (us, vs) = self.ranges();
        let n = cross(self.u, self.v);
        for &p in points.iter().filter(|&&p| dot(sub(p, self.origin), n).abs() <= tol) {
            let (u, v) = self.uv(p);
            for (k, x, y, (x0, x1), (y0, y1)) in [(0, u, v, us, vs), (1, v, u, vs, us)] {
                let far = (y - y1).abs() <= tol;
                if (far || (y - y0).abs() <= tol)
                    && x - x0 > tol
                    && x1 - x > tol
                    && !out[k].iter().any(|&(o, s): &(f64, bool)| (o - x).abs() <= tol && s == far)
                {
                    out[k].push((x, far));
                }
            }
        }
        for side in &mut out {
            side.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        }
        out
    }

    /// The lines in both directions that put each of `groups` of holes in a box of its own, and
    /// the boxes; on the coordinates `held` where one is within an element (`size`) of a line.
    fn boxed(
        &self,
        f: &FaceLoops,
        groups: &[Vec<usize>],
        (us, vs): (&[Extent], &[Extent]),
        [(u0, u1), (v0, v1)]: [(f64, f64); 2],
        held: Option<(&[Vec<(f64, bool)>; 2], bool)>,
        size: f64,
    ) -> Option<([Vec<f64>; 2], Vec<(usize, usize)>)> {
        let snaps = held;
        let held = held.map(|h| h.0);
        let of = |e: &[Extent]| -> Vec<Extent> { groups.iter().map(|g| joined(g.iter().filter_map(|&k| e.get(k).copied()))).collect() };
        let lines = |holes: &[Extent], lo: f64, hi: f64, held: Option<&Vec<(f64, bool)>>| -> Option<Lines> {
            // Out to the nearest held node past each side of every hole's frame.
            let widest = || -> Option<Vec<f64>> {
                let (held, Some((_, true))) = (held?, snaps) else { return None };
                let mut out = Vec::new();
                for h in holes {
                    let past = |below: bool| {
                        let out = held.iter().map(|x| if below { h.0 - x.0 } else { x.0 - h.0 });
                        out.filter(|&d| d >= h.1 + 0.5 * (h.2 - h.1)).min_by(f64::total_cmp)
                    };
                    out.extend([h.0 - past(true)?, h.0 + past(false)?]);
                }
                out.sort_by(f64::total_cmp);
                out.dedup_by(|a, b| *a - *b <= self.tol);
                Some(out)
            };
            let mut lines = match widest() {
                Some(lines) => lines,
                None => lines_between(holes, lo, hi, size)?,
            };
            for l in &mut lines {
                let nearest = held.into_iter().flatten().map(|h| h.0).min_by(|a, b| (a - *l).abs().total_cmp(&(b - *l).abs()));
                *l = nearest.filter(|h| (h - *l).abs() <= size).unwrap_or(*l);
            }
            let all = || std::iter::once(lo).chain(lines.iter().copied()).chain([hi]);
            if !all().zip(all().skip(1)).all(|(a, b)| b - a > size) {
                return None;
            }
            let boxes = holes.iter().map(|&h| beside(h, size, all())).collect::<Option<_>>()?;
            Some((lines, boxes))
        };
        let alone: Vec<bool> = groups.iter().map(|g| g.len() == 1).collect();
        // A box widened to another bore's is no longer than it must be.
        let square = if snaps.is_some_and(|s| s.1) { LEAST_SQUARE } else { 1.0 };
        let ((first, _), (second, _)) =
            settled(of(us), of(vs), &alone, 1.0, square, |h| lines(h, u0, u1, held.map(|h| &h[0])), |h| lines(h, v0, v1, held.map(|h| &h[1])))?;
        let through = |ts: &[f64], d: P, across: bool| ts.iter().all(|&t| runs_through(f, add(self.origin, scale(d, t)), d, across, size));
        if !through(&first, self.u, false) || !through(&second, self.v, true) {
            return None;
        }
        // One group to a box.
        let cells: Vec<(usize, usize)> =
            of(us).iter().zip(&of(vs)).map(|(a, b)| (first.partition_point(|&l| l < a.0), second.partition_point(|&l| l < b.0))).collect();
        let distinct = cells.iter().collect::<std::collections::BTreeSet<_>>().len() == cells.len();
        distinct.then_some(([first, second], cells))
    }

    /// The corners of the box in column `i` and row `j`.
    fn cell(&self, (i, j): (usize, usize)) -> Vec<Uv> {
        let mut poly = self.outline.clone();
        for (k, n, lines) in [(i, (1.0, 0.0), &self.lines[0]), (j, (0.0, 1.0), &self.lines[1])] {
            if let Some(&c) = k.checked_sub(1).and_then(|k| lines.get(k)) {
                poly = std::mem::take(&mut clip(&poly, &Line { n, c })[1]);
            }
            if let Some(&c) = lines.get(k) {
                poly = std::mem::take(&mut clip(&poly, &Line { n, c })[0]);
            }
        }
        poly
    }

    /// The cuts that part the holes `group` of the box `cell` with corners `poly`, each piece's
    /// ends cut off where it runs on past a hole's frame; a piece whose holes no cut parts is left.
    fn shared(&self, cell: (usize, usize), poly: Vec<Uv>, group: Vec<usize>, size: f64) -> Shared {
        let mut out = Shared { cell, cuts: Vec::new(), holes: Vec::new() };
        let several = group.len() > 1;
        let mut todo = vec![(0usize, poly, group)];
        while let Some((piece, mut poly, holes)) = todo.pop() {
            if let [one] = holes.as_slice() {
                if several {
                    self.trimmed(piece, &mut poly, *one, size, &mut out.cuts);
                }
                out.holes.push(Held { piece, hole: *one, corners: Some(poly), ring: None });
            } else if let Some((line, before)) = self.parting(&poly, &holes, size) {
                let [a, b] = clip(&poly, &line);
                let (near, far): (Vec<usize>, Vec<usize>) = holes.into_iter().partition(|k| before.contains(k));
                out.cuts.push((piece, line));
                todo.push((out.cuts.len(), b, far));
                todo.push((piece, a, near));
            } else {
                out.holes.extend(holes.iter().map(|&k| Held { piece, hole: k, corners: None, ring: self.ring(k, &holes, &poly, size) }));
            }
        }
        out
    }

    /// The outer radius of hole `k`'s ring in a piece (corners `poly`) it shares with `holes`: out to
    /// the hole's frame, or as far as leaves an element (`size`) between it, the next hole's ring and
    /// the piece's sides; `None` where that is less than half an element.
    fn ring(&self, k: usize, holes: &[usize], poly: &[Uv], size: f64) -> Option<f64> {
        let &(c, r) = self.holes.get(k)?;
        let others = holes.iter().filter(|&&o| o != k).filter_map(|&o| self.holes.get(o));
        let between = others.map(|&(d, s)| 0.5 * (libm::hypot(c.0 - d.0, c.1 - d.1) - r - s - size)).fold(f64::INFINITY, f64::min);
        let sides = poly
            .iter()
            .zip(poly.iter().skip(1).chain(poly.first()))
            .map(|(a, b)| {
                let d = (b.0 - a.0, b.1 - a.1);
                ((c.0 - a.0) * d.1 - (c.1 - a.1) * d.0).abs() / libm::hypot(d.0, d.1).max(f64::MIN_POSITIVE) - r - size
            })
            .fold(f64::INFINITY, f64::min);
        let width = ((FRAME_RADII - 1.0) * r).min(between).min(sides);
        (width >= 0.5 * size).then_some(r + width)
    }

    /// The best straight line across `poly` between some of `holes` and the rest, and those before
    /// it: the gap half-way through which leaves most room beside the holes (as much as the smallest
    /// one's radius is enough) at the squarest corners, and then the most even parts.
    fn parting(&self, poly: &[Uv], holes: &[usize], size: f64) -> Option<(Line, Vec<usize>)> {
        let mut best: Option<(f64, usize, Line, Vec<usize>)> = None;
        for n in [(1.0, 0.0), (0.0, 1.0)] {
            let mut at: Vec<(f64, f64, usize)> =
                holes.iter().filter_map(|&h| self.holes.get(h).map(|&(c, r)| (n.0 * c.0 + n.1 * c.1, r, h))).collect();
            at.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.2.cmp(&b.2)));
            for i in 1..at.len() {
                let (Some(before), Some(after)) = (at.get(..i), at.get(i..)) else { continue };
                let lo = before.iter().map(|h| h.0 + h.1).fold(f64::NEG_INFINITY, f64::max);
                let hi = after.iter().map(|h| h.0 - h.1).fold(f64::INFINITY, f64::min);
                let room = 0.5 * (hi - lo);
                let line = Line { n, c: 0.5 * (lo + hi) };
                if room <= 0.5 * size {
                    continue;
                }
                let Some(square) = across(poly, &line, size).filter(|&s| s >= LEAST_SLANT) else { continue };
                let least = at.iter().map(|h| h.1).fold(f64::INFINITY, f64::min);
                let score = square * (room / least).min(1.0);
                let even = i.min(at.len() - i);
                if best.as_ref().is_none_or(|b| score > b.0 + ROUNDING || (score > b.0 - ROUNDING && even > b.1)) {
                    best = Some((score, even, line, before.iter().map(|h| h.2).collect()));
                }
            }
        }
        best.map(|b| (b.2, b.3))
    }

    /// Cut off the ends of `piece` (corners `poly`) that reach half as far again past hole `one`'s
    /// frame, at the frame.
    fn trimmed(&self, piece: usize, poly: &mut Vec<Uv>, one: usize, size: f64, cuts: &mut Vec<(usize, Line)>) {
        let Some(&(c, r)) = self.holes.get(one) else { return };
        for n in [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)] {
            let line = Line { n, c: n.0 * c.0 + n.1 * c.1 + FRAME_RADII * r };
            let past = poly.iter().map(|&p| line.side(p)).fold(f64::NEG_INFINITY, f64::max);
            if past > 0.5 * FRAME_RADII * r && across(poly, &line, size).is_some_and(|s| s >= LEAST_SLANT) {
                cuts.push((piece, line));
                *poly = std::mem::take(&mut clip(poly, &line)[0]);
            }
        }
    }

    /// The lines on which the cuts inside the shared boxes run on through the blocks beside them,
    /// from where they end on a box's sides: across `u` and across `v`, those with room for an
    /// element (`size`) beside them.
    fn run_on(&self, size: f64) -> [Vec<f64>; 2] {
        let (us, vs) = self.ranges();
        let mut out = [Vec::new(), Vec::new()];
        for b in &self.boxes {
            let poly = self.cell(b.cell);
            let ((u0, u1), (v0, v1)) = (span(&poly.iter().map(|p| p.0).collect::<Vec<_>>()), span(&poly.iter().map(|p| p.1).collect::<Vec<_>>()));
            for (u, v) in b.cuts.iter().flat_map(|(_, line)| meets(&poly, line)) {
                // On the side it ends on; not at a cut inside the box, whose line stops there.
                let on_row = (v - v0).abs().min((v1 - v).abs()) < (u - u0).abs().min((u1 - u).abs());
                let (k, x, (lo, hi)) = if on_row { (0, u, us) } else { (1, v, vs) };
                if self.lines[k].iter().chain([&lo, &hi]).chain(&out[k]).all(|&y| (x - y).abs() > size) {
                    out[k].push(x);
                }
            }
        }
        out
    }

    /// The plane of `line`, its normal towards the line's positive side.
    fn plane(&self, line: &Line) -> Plane {
        (self.at((line.n.0 * line.c, line.n.1 * line.c)), add(scale(self.u, line.n.0), scale(self.v, line.n.1)))
    }

    /// The layout's cuts, with `more` lines across `u` and across `v` through its empty blocks.
    fn blocks(&self, f: &FaceLoops, more: &[Vec<f64>; 2]) -> HoleBlocks {
        let mut cuts: Vec<Cut> = Vec::new();
        let mut ends = Vec::new();
        let straight = [(1.0, 0.0), (0.0, 1.0)];
        let mut cut = |piece: usize, line: Line| -> usize {
            cuts.push(Cut { piece, planes: vec![self.plane(&line)] });
            cuts.len()
        };
        let mut run = |mut last: usize, n: Uv, lines: &[f64]| -> Vec<usize> {
            let mut pieces = vec![last];
            for &c in lines {
                last = cut(last, Line { n, c });
                pieces.push(last);
            }
            pieces
        };
        let columns = run(0, straight[0], &self.lines[0]);
        for (i, column) in columns.into_iter().enumerate() {
            for (j, piece) in run(column, straight[1], &self.lines[1]).into_iter().enumerate() {
                if self.boxes.iter().any(|b| b.cell == (i, j)) {
                    continue;
                }
                let inside = |k: usize, at: usize| -> Vec<f64> {
                    let l = &self.lines[k];
                    let (lo, hi) = (at.checked_sub(1).and_then(|a| l.get(a)).copied(), l.get(at).copied());
                    let mut own: Vec<f64> = more[k].iter().copied().filter(|&x| lo.is_none_or(|l| x > l) && hi.is_none_or(|h| x < h)).collect();
                    own.sort_by(f64::total_cmp);
                    own
                };
                let (us, vs) = (inside(0, i), inside(1, j));
                for part in run(piece, straight[0], &us) {
                    run(part, straight[1], &vs);
                }
                let corners = self.cell((i, j));
                for (n, c) in us.iter().map(|&c| (straight[0], c)).chain(vs.iter().map(|&c| (straight[1], c))) {
                    ends.extend(meets(&corners, &Line { n, c }).into_iter().map(|p| self.at(p)));
                }
            }
        }
        // The pieces' numbers in each box, found again in the order they were made.
        let (nu, nv) = (self.lines[0].len(), self.lines[1].len());
        let mut holes = Vec::new();
        let normal = cross(self.u, self.v);
        for b in &self.boxes {
            let mut pieces = vec![self.piece_of(b.cell, more)];
            for (piece, line) in &b.cuts {
                let Some(&on) = pieces.get(*piece) else { continue };
                cuts.push(Cut { piece: on, planes: vec![self.plane(line)] });
                pieces.push(cuts.len());
            }
            let corners = self.cell(b.cell);
            for (_, line) in &b.cuts {
                ends.extend(meets(&corners, line).into_iter().map(|p| self.at(p)));
            }
            for held in &b.holes {
                let (Some(&on), Some(&(c, radius))) = (pieces.get(held.piece), self.holes.get(held.hole)) else { continue };
                let centre = self.at(c);
                let mut corners = held.corners.as_deref().and_then(|p| <[Uv; 4]>::try_from(p).ok());
                if let Some(ring) = held.ring {
                    // The ring in quarters, on the diagonals.
                    corners = Some([(1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)].map(|d: Uv| (c.0 + d.0 * ring, c.1 + d.1 * ring)));
                }
                let mut corners = corners.and_then(|p| corners_round(centre, normal, p.map(|q| self.at(q))));
                if let (Some(ring), Some(round)) = (held.ring, corners) {
                    match Wall::new(centre, normal, ring).and_then(|wall| circle_planes(&wall, ring, self.tol)) {
                        Some(planes) => {
                            cuts.push(Cut { piece: on, planes });
                            cuts.extend(sector_cuts(cuts.len(), centre, normal, &round));
                        }
                        // No ring: meshed freely with the rest of its box.
                        None => corners = None,
                    }
                }
                holes.push(BoxedHole { centre, radius, normal, corners });
            }
        }
        for (k, n) in straight.into_iter().enumerate().take(usize::from(nu + nv > 0) * 2) {
            for &c in &self.lines[k] {
                let (p, d) = self.plane(&Line { n, c });
                ends.extend(f.loops.first().into_iter().flat_map(|l| crossed(l, p, d)));
            }
        }
        HoleBlocks { cuts, holes, ends, rims: Vec::new(), layout: Layout::Plate(self.clone()) }
    }

    /// The number of the piece in column `i` and row `j`, as [`Plate::blocks`] makes them.
    fn piece_of(&self, (i, j): (usize, usize), more: &[Vec<f64>; 2]) -> usize {
        let (nu, nv) = (self.lines[0].len(), self.lines[1].len());
        // The columns first; then column by column its rows, each empty block's own lines after
        // the rows of its column.
        let extra = |i: usize, j: usize| -> usize {
            if self.boxes.iter().any(|b| b.cell == (i, j)) {
                return 0;
            }
            let count = |k: usize, at: usize| {
                let l = &self.lines[k];
                let (lo, hi) = (at.checked_sub(1).and_then(|a| l.get(a)).copied(), l.get(at).copied());
                more[k].iter().filter(|&&x| lo.is_none_or(|l| x > l) && hi.is_none_or(|h| x < h)).count()
            };
            let (a, b) = (count(0, i), count(1, j));
            a + (a + 1) * b
        };
        if j == 0 {
            return i;
        }
        nu + (0..i).map(|i| nv + (0..=nv).map(|j| extra(i, j)).sum::<usize>()).sum::<usize>() + j
    }
}

/// Where `line` meets the sides of `poly`.
fn meets(poly: &[Uv], line: &Line) -> Vec<Uv> {
    poly.iter()
        .zip(poly.iter().skip(1).chain(poly.first()))
        .filter_map(|(&a, &b)| {
            let (sa, sb) = (line.side(a), line.side(b));
            ((sa > 0.0) != (sb > 0.0)).then(|| (a.0 + (b.0 - a.0) * sa / (sa - sb), a.1 + (b.1 - a.1) * sa / (sa - sb)))
        })
        .collect()
}

/// The unit directions across `normal` from `centre` to `corners`, in order round it, when each is
/// less than half a turn from the next.
fn corners_round(centre: P, normal: P, corners: [P; 4]) -> Option<[P; 4]> {
    let wall = Wall::new(centre, normal, 1.0)?;
    let mut angles = corners.map(|c| wall.unrolled(c).0.rem_euclid(TAU));
    angles.sort_by(f64::total_cmp);
    let wrapped = angles[0] + TAU;
    let convex = angles.iter().zip(angles.iter().skip(1).chain([&wrapped])).all(|(a, b)| b - a > ROUNDING && b - a < PI - ROUNDING);
    convex.then(|| angles.map(|a| wall.out(a)))
}

/// The cuts of `piece`, all round `axis` through `point`, into the sectors between the unit
/// directions `lines` from it (in order round it, each less than half a turn from the next), new
/// pieces numbered from `next`: the first sectors are the new ones, `piece` keeps the last.
pub fn sector_cuts(piece: usize, point: P, axis: P, lines: &[P]) -> Vec<Cut> {
    lines
        .windows(2)
        .filter_map(|w| <[P; 2]>::try_from(w).ok())
        .map(|[a, b]| Cut { piece, planes: vec![(point, cross(axis, a)), (point, scale(cross(axis, b), -1.0))] })
        .collect()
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
    pub(super) fn out(&self, angle: f64) -> P {
        add(scale(self.e1, libm::cos(angle)), scale(self.e2, libm::sin(angle)))
    }

    /// The unit directions from the axis at `angles`.
    pub(super) fn outs(&self, angles: &[f64]) -> Vec<P> {
        angles.iter().map(|&a| self.out(a)).collect()
    }

    /// The unit direction of the axis.
    pub(super) fn direction(&self) -> P {
        self.axis
    }

    /// The point of the axis at `height`.
    pub(super) fn on_axis(&self, height: f64) -> P {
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

/// The rows and each ring's angles that box the holes of a face round an axis: `round` and `along`
/// their extents in angle and across, between `lo` and `hi`; `per` the radius an angle is measured
/// at. The angles are the first of `given` that suit the holes, else lines of their own (half a
/// turn of them, each a line on both sides, on a tube), else each ring's own.
fn rings(
    (round, along): (&[Extent], &[Extent]),
    (lo, hi): (f64, f64),
    size: f64,
    per: f64,
    given: &[Vec<f64>],
    tube: bool,
) -> Option<(Vec<f64>, Vec<Vec<f64>>)> {
    let rows_of = |holes: &[Extent]| -> Option<Lines> {
        let rows = lines_between(holes, lo, hi, size)?;
        let all = std::iter::once(lo).chain(rows.iter().copied()).chain([hi]);
        let boxes = holes.iter().map(|&h| beside(h, size, all.clone())).collect::<Option<_>>()?;
        Some((rows, boxes))
    };
    let step = size / per;
    let suits = |angles: Vec<f64>, holes: &[Extent]| -> Option<Lines> {
        // Every line's angle within a turn of the hole.
        let near = |h: Extent| {
            let turns = (h.0 / TAU).floor();
            angles.iter().flat_map(move |&a| (-2..=2).map(move |k| a + (turns + f64::from(k)) * TAU))
        };
        let boxes = apart_round(&angles, step, TAU).then(|| holes.iter().map(|&h| beside(h, step, near(h))).collect::<Option<_>>())??;
        Some((angles, boxes))
    };
    let own = |holes: &[Extent]| -> Option<Vec<f64>> {
        let half = || lines_round(holes, step, PI).map(|a| a.iter().copied().chain(a.iter().map(|x| x + PI)).collect::<Vec<_>>());
        let lines = if tube { half().or_else(|| lines_round(holes, step, TAU)) } else { lines_round(holes, step, TAU) };
        filled(&lines?, holes)
    };
    // One hole to a box.
    let single = |rows: &[f64], angles: &[f64]| {
        let cells: std::collections::BTreeSet<(usize, usize)> =
            round.iter().zip(along).map(|(a, z)| (sector_of(angles, a.0), rows.partition_point(|&l| l < z.0))).collect();
        cells.len() == round.len()
    };
    let alone = vec![true; round.len()];
    let whole = |rows: Vec<f64>, angles: Vec<f64>| {
        let n = rows.len() + 1;
        single(&rows, &angles).then(|| (rows, vec![angles; n]))
    };
    let settle = |second: &dyn Fn(&[Extent]) -> Option<Lines>| settled(along.to_vec(), round.to_vec(), &alone, per, 1.0, rows_of, second);
    for a in given.iter().cloned().chain(given.iter().filter_map(|a| cleared(a, round, step))) {
        if let Some(found) = settle(&|h| suits(a.clone(), h)).and_then(|(r, a)| whole(r.0, a.0)) {
            return Some(found);
        }
    }
    if let Some(found) = settle(&|h| suits(own(h)?, h)).and_then(|(r, a)| whole(r.0, a.0)) {
        return Some(found);
    }
    // Boxes longer than wide still part the holes.
    let (rows, _) = rows_of(along)?;
    if let Some(found) = own(round).and_then(|a| suits(a, round)).and_then(|a| whole(rows.clone(), a.0)) {
        return Some(found);
    }
    // Each ring's holes on their own; one without holes takes the next ring's that has some.
    let mut angles: Vec<Option<Vec<f64>>> = Vec::with_capacity(rows.len() + 1);
    for k in 0..=rows.len() {
        let mine: Vec<Extent> = round.iter().zip(along).filter(|(_, z)| rows.partition_point(|&l| l < z.0) == k).map(|(&a, _)| a).collect();
        let lines = if mine.is_empty() { None } else { Some(suits(own(&mine)?, &mine)?.0) };
        if let Some(a) = &lines
            && mine.iter().map(|h| sector_of(a, h.0)).collect::<std::collections::BTreeSet<_>>().len() != mine.len()
        {
            return None;
        }
        angles.push(lines);
    }
    let nearest = |k: usize| (0..angles.len()).filter_map(|i| angles.get(i)?.clone().map(|a| (i.abs_diff(k), a))).min_by_key(|x| x.0).map(|x| x.1);
    let all = (0..angles.len()).map(nearest).collect::<Option<Vec<_>>>()?;
    Some((rows, all))
}

/// `angles` (of a whole turn) with the sector round each of `holes` that one of them runs through or
/// within an element (`step`) of turned to have the hole in its middle, as wide as it was or as the
/// hole needs: a ring round the rim keeps its even quarters then, and what the sector leaves of
/// them at its two ends is as much, so their counts agree. `None` when none is moved.
fn cleared(angles: &[f64], holes: &[Extent], step: f64) -> Option<Vec<f64>> {
    let mut out = angles.to_vec();
    let mut moved = false;
    for h in holes {
        let clear = h.1 + step;
        if out.iter().all(|&a| wrapped(a - h.0).abs() >= clear) {
            continue;
        }
        let n = out.len();
        let k = sector_of(&out, h.0);
        let (a, b) = (*out.get(k)?, *out.get((k + 1) % n)?);
        let half = (0.5 * (b - a).rem_euclid(TAU)).max(clear);
        *out.get_mut(k)? = (h.0 - half).rem_euclid(TAU);
        *out.get_mut((k + 1) % n)? = (h.0 + half).rem_euclid(TAU);
        out.sort_by(f64::total_cmp);
        moved = true;
    }
    moved.then_some(out)
}

/// The sector of `angles` (ascending, of a whole turn) that `angle` is in: the index of the line
/// before it.
fn sector_of(angles: &[f64], angle: f64) -> usize {
    let a = angle.rem_euclid(TAU);
    let k = angles.partition_point(|&l| l <= a);
    if k == 0 { angles.len().saturating_sub(1) } else { k - 1 }
}

/// The angles that `others` cut a face about the axis of `wall` at: on a wall or a disc about it
/// ([`Layout::Round`]), measured as there (the wall that comes with them), or, on a wall that is a
/// hole of theirs, the corners of that hole's box.
fn given(wall: Wall, others: &[&HoleBlocks], tol: f64) -> (Wall, Vec<Vec<f64>>) {
    let same = |w: &Wall| same_axis((w.origin, w.axis), (wall.origin, wall.axis), tol);
    let shared = others.iter().find_map(|o| match &o.layout {
        Layout::Round(w, ..) if same(w) => Some(Wall { radius: wall.radius, ..*w }),
        _ => None,
    });
    let wall = shared.unwrap_or(wall);
    let mut out: Vec<Vec<f64>> = Vec::new();
    for o in others {
        if let Layout::Round(w, _, angles) = &o.layout
            && same(w)
        {
            out.extend(angles.iter().filter(|a| !a.is_empty()).cloned());
        }
        for h in &o.holes {
            if same_axis((h.centre, h.normal), (wall.origin, wall.axis), tol)
                && (h.radius - wall.radius).abs() <= tol
                && let Some(corners) = h.corners
            {
                let mut a = corners.map(|d| wall.unrolled(add(wall.origin, d)).0.rem_euclid(TAU)).to_vec();
                a.sort_by(f64::total_cmp);
                out.push(a);
            }
        }
    }
    out.dedup();
    (wall, out)
}

fn tube(f: &FaceLoops, origin: P, axis: P, radius: f64, size: f64, tol: f64, others: &[&HoleBlocks]) -> Option<HoleBlocks> {
    // Angles are measured as on a face about the same axis, so theirs compare.
    let (wall, given) = given(Wall::new(origin, axis, radius)?, others, tol);
    // The rims go round the axis; the holes do not.
    let (mut rims, mut round, mut along): (Vec<(f64, f64)>, Vec<Extent>, Vec<Extent>) = Default::default();
    for (cycle, corners) in f.loops.iter().zip(&f.corners) {
        let (angles, heights, turn) = unroll(cycle, &wall)?;
        let (a, z) = (span(&angles), span(&heights));
        if turn.abs() > PI {
            rims.push(z);
        } else if corners.is_empty() {
            round.push(extent(a));
            along.push(extent(z));
        } else {
            return None;
        }
    }
    rims.sort_by(|a, b| a.0.total_cmp(&b.0));
    let ([low, high], false) = (rims.as_slice(), round.is_empty()) else { return None };
    // The rings end on the wall at the rims' nearest points.
    let (rows, angles) = rings((&round, &along), (low.1, high.0), size, radius, &given, true)?;
    let mut cuts: Vec<Cut> = Vec::new();
    let mut pieces = vec![0];
    for &z in &rows {
        cuts.push(Cut { piece: pieces.last().copied().unwrap_or(0), planes: vec![(wall.on_axis(z), wall.axis)] });
        pieces.push(cuts.len());
    }
    for (&piece, angles) in pieces.iter().zip(&angles) {
        cuts.extend(sector_cuts(piece, wall.origin, wall.axis, &wall.outs(angles)));
    }
    let bounds: Vec<f64> = std::iter::once(low.1).chain(rows.iter().copied()).chain([high.0]).collect();
    let holes = round
        .iter()
        .zip(&along)
        .filter_map(|(a, z)| {
            let ((a0, a1), (z0, z1)) = box_of(&angles, &bounds, a.0, z.0)?;
            let (centre, normal) = (wall.at(a.0, z.0), wall.out(a.0));
            let corners = corners_round(centre, normal, [(a0, z0), (a1, z0), (a1, z1), (a0, z1)].map(|(a, z)| wall.at(a, z)));
            Some(BoxedHole { centre, radius: z.1, normal, corners })
        })
        .collect();
    let level = |z: &(f64, f64)| (z.1 - z.0 <= tol).then_some(0.5 * (z.0 + z.1));
    let rims: Vec<Rim> = [(low, angles.first()), (high, angles.last())]
        .into_iter()
        .filter_map(|(z, a)| Some(Rim { height: level(z)?, radius, lines: wall.outs(a?) }))
        .collect();
    Some(HoleBlocks { cuts, holes, ends: rim_ends(&wall, &rims), rims, layout: Layout::Round(wall, false, angles) })
}

/// The sides (in angle and across) of the box round the point at `angle` and `z`: the lines of its
/// ring's `angles` and the `bounds` about it.
fn box_of(angles: &[Vec<f64>], bounds: &[f64], angle: f64, z: f64) -> Option<(Uv, Uv)> {
    let k = bounds.partition_point(|&b| b < z).checked_sub(1)?;
    let lines = angles.get(k)?;
    let s = sector_of(lines, angle);
    let (a, b) = (*lines.get(s)?, *lines.get((s + 1) % lines.len().max(1))?);
    Some(((a, if b > a { b } else { b + TAU }), (*bounds.get(k)?, *bounds.get(k + 1)?)))
}

/// Where the lines of `rims` end on them.
fn rim_ends(wall: &Wall, rims: &[Rim]) -> Vec<P> {
    rims.iter().flat_map(|r| r.lines.iter().map(|&d| add(wall.on_axis(r.height), scale(d, r.radius)))).collect()
}

/// The centre and radius of round `cycle` in the plane of unit normal `n`, when every point of it
/// is on that circle within `tol`: through three of its points a third of it apart.
pub(super) fn circle(cycle: &[P], n: P, tol: f64) -> Option<(P, f64)> {
    let k = cycle.len();
    let (&a, &b, &c) = (cycle.first()?, cycle.get(k / 3)?, cycle.get(2 * k / 3)?);
    let (u, w) = (sub(b, a), sub(c, a));
    let area = dot(cross(u, w), n);
    if k < 6 || area.abs() <= tol * tol {
        return None;
    }
    let to = scale(cross(n, sub(scale(u, dot(w, w)), scale(w, dot(u, u)))), 0.5 / area);
    let (centre, radius) = (add(a, scale(to, -1.0)), norm(to));
    let on = |centre: P| cycle.iter().all(|&p| (dist(p, centre) - radius).abs() <= tol);
    if on(centre) { Some((centre, radius)) } else { Some((add(a, to), radius)).filter(|&(c, _)| on(c)) }
}

/// The planes whose common inside is the regular polygon inscribed in the circle of `radius` round
/// the axis of `wall`, within `tol` of it, the four a quarter turn apart first; `None` where that
/// takes more than [`MOST_SIDES`].
pub(super) fn circle_planes(wall: &Wall, radius: f64, tol: f64) -> Option<Vec<Plane>> {
    let sides = PI / libm::acos((1.0 - tol / radius).clamp(0.0, 1.0));
    if !(sides <= MOST_SIDES as f64) {
        return None;
    }
    let quarter = ((sides / 4.0).ceil() as usize).max(FEWEST_SIDES / 4);
    let n = 4 * quarter;
    let inner = radius * libm::cos(PI / n as f64);
    let plane = |k: usize| {
        let d = wall.out(TAU * k as f64 / n as f64);
        (add(wall.origin, scale(d, inner)), scale(d, -1.0))
    };
    Some((0..quarter).flat_map(|i| (0..4).map(move |q| q * quarter + i)).map(plane).collect())
}

/// A flange's face: a round outline, a bore about its centre or none, and round holes.
fn disc(f: &FaceLoops, normal: P, size: f64, tol: f64, others: &[&HoleBlocks]) -> Option<HoleBlocks> {
    if f.loops.len() < 2 || f.corners.iter().any(|c| !c.is_empty()) {
        return None;
    }
    let n = unit(normal)?;
    let (centre, outer) = circle(f.loops.first()?, n, tol)?;
    let (wall, given) = given(Wall::new(centre, n, outer)?, others, tol);
    // Measured in this face's plane.
    let wall = Wall { origin: wall.on_axis(wall.unrolled(centre).1), ..wall };
    let (mut bore, mut round, mut across, mut circles): (f64, Vec<Extent>, Vec<Extent>, Vec<Option<(P, f64)>>) = Default::default();
    for cycle in f.loops.iter().skip(1) {
        let (angles, _, turn) = unroll(cycle, &wall)?;
        let radii: Vec<f64> = cycle.iter().map(|&p| dist(p, wall.origin)).collect();
        let (r0, r1) = span(&radii);
        if turn.abs() > PI {
            // The bore: about the same centre, and the only one.
            if r1 - r0 > 2.0 * tol || bore > 0.0 {
                return None;
            }
            bore = r1;
        } else {
            round.push(extent(span(&angles)));
            across.push(extent((r0, r1)));
            circles.push(circle(cycle, n, tol));
        }
    }
    let nearest = across.iter().min_by(|a, b| (a.0 - a.1).total_cmp(&(b.0 - b.1)))?;
    // Without a bore, a circle inside the holes: their frame's, or half-way to them.
    let core = if bore > 0.0 { bore } else { (nearest.0 - nearest.2).max(0.5 * (nearest.0 - nearest.1)) };
    if core <= size {
        return None;
    }
    let (rows, angles) = rings((&round, &across), (core, outer), size, nearest.0, &given, false)?;
    let bounds: Vec<f64> = std::iter::once(core).chain(rows.iter().copied()).chain([outer]).collect();
    // From the outside in: each circle's inside is the next piece.
    let mut cuts: Vec<Cut> = Vec::new();
    let mut pieces = vec![0];
    let circles_in = rows.iter().rev().copied().chain((bore <= 0.0).then_some(core));
    for r in circles_in {
        cuts.push(Cut { piece: pieces.last().copied().unwrap_or(0), planes: circle_planes(&wall, r, tol)? });
        pieces.push(cuts.len());
    }
    // An empty ring too wide for one count keeps no radii; nor does the middle.
    let cells: std::collections::BTreeSet<usize> = across.iter().filter_map(|r| bounds.partition_point(|&b| b < r.0).checked_sub(1)).collect();
    let mut rims = Vec::new();
    for (k, ring) in angles.iter().enumerate() {
        let (Some(&r0), Some(&r1), Some(&piece)) = (bounds.get(k), bounds.get(k + 1), pieces.get(angles.len() - 1 - k)) else { continue };
        if !cells.contains(&k) && r1 > WIDEST_RING * r0 {
            continue;
        }
        let lines = wall.outs(ring);
        cuts.extend(sector_cuts(piece, wall.origin, wall.axis, &lines));
        for (at, radius) in [(k == 0 && bore > 0.0, r0), (k + 1 == angles.len(), r1)] {
            if at {
                rims.push(Rim { height: 0.0, radius, lines: lines.clone() });
            }
        }
    }
    let holes = round
        .iter()
        .zip(&across)
        .zip(&circles)
        .filter_map(|((a, r), c)| {
            let ((a0, a1), (r0, r1)) = box_of(&angles, &bounds, a.0, r.0)?;
            let at = |a: f64, r: f64| add(wall.origin, scale(wall.out(a), r));
            let (centre, radius) = c.unwrap_or((at(a.0, r.0), r.1));
            Some(BoxedHole { centre, radius, normal: n, corners: corners_round(centre, n, [at(a0, r0), at(a1, r0), at(a1, r1), at(a0, r1)]) })
        })
        .collect();
    Some(HoleBlocks { cuts, holes, ends: rim_ends(&wall, &rims), rims, layout: Layout::Round(wall, true, angles) })
}

/// Whether two axes (a point and a unit direction) are one line, within `tol` at their points.
fn same_axis(a: (P, P), b: (P, P), tol: f64) -> bool {
    let off = sub(b.0, a.0);
    norm(cross(a.1, b.1)) <= f64::EPSILON.sqrt() && norm(sub(off, scale(a.1, dot(off, a.1)))) <= tol
}

/// Where the plane through `point` of normal `d` crosses loop `cycle`.
fn crossed(cycle: &[P], point: P, d: P) -> Vec<P> {
    let side = |p: P| dot(sub(p, point), d);
    cycle
        .iter()
        .zip(cycle.iter().skip(1).chain(cycle.first()))
        .filter(|(a, b)| (side(**a) > 0.0) != (side(**b) > 0.0))
        .map(|(&a, &b)| add(a, scale(sub(b, a), side(a) / (side(a) - side(b)))))
        .collect()
}

impl HoleBlocks {
    /// Whether `p` lies on the face's surface, within `tol`.
    pub fn on_surface(&self, p: P, tol: f64) -> bool {
        match &self.layout {
            Layout::Plate(plate) => dot(sub(p, plate.origin), cross(plate.u, plate.v)).abs() <= tol,
            Layout::Round(wall, true, _) => dot(sub(p, wall.origin), wall.axis).abs() <= tol,
            Layout::Round(wall, false, _) => dist(p, wall.onto(p)) <= tol,
        }
    }

    /// These blocks with a line more from each of `held`, the nodes other faces hold on the
    /// outline of this one (loops `f`), when it is a rectangle: each through the blocks without a
    /// hole in its row or column, where an element (`size`) fits beside it. A face with no blocks
    /// takes only the nodes nothing on the side over it faces: its grid's lines run straight
    /// between the others already.
    pub fn with_held(&self, f: &FaceLoops, held: &[P], size: f64, tol: f64) -> HoleBlocks {
        let Layout::Plate(plate) = &self.layout else { return self.clone() };
        let held = plate.held(held, tol);
        let plain = plate.holes.is_empty();
        let (us, vs) = plate.ranges();
        let mut more = plate.run_on(size);
        for (k, (lo, hi)) in [us, vs].into_iter().enumerate() {
            for &(x, far) in &held[k] {
                let faced = held[k].iter().any(|&(y, other)| other != far && (x - y).abs() <= 0.5 * size);
                let taken = [lo, hi].iter().chain(&plate.lines[k]).chain(&more[k]).any(|&y| (x - y).abs() <= size);
                if !(plain && faced) && !taken && more[k].len() < MAX_HELD {
                    more[k].push(x);
                }
            }
        }
        plate.blocks(f, &more)
    }

    /// The rims of the face of loops `f`, each its height along the axis of these blocks and its
    /// radius, when its loops are circles about that axis (within `tol`).
    pub fn rims_of(&self, f: &FaceLoops, tol: f64) -> Option<Vec<(f64, f64)>> {
        let Layout::Round(wall, ..) = &self.layout else { return None };
        f.loops
            .iter()
            .map(|cycle| {
                let (_, heights, turn) = unroll(cycle, wall)?;
                let radii: Vec<f64> = cycle.iter().zip(&heights).map(|(&p, &z)| dist(p, wall.on_axis(z))).collect();
                let ((z0, z1), (r0, r1)) = (span(&heights), span(&radii));
                (turn.abs() > PI && z1 - z0 <= tol && r1 - r0 <= tol && r0 > tol).then_some((0.5 * (z0 + z1), r1))
            })
            .collect()
    }

    /// The axis of a face round one: a point on it, where heights are measured from, and its
    /// direction.
    pub fn axis(&self) -> Option<Plane> {
        match &self.layout {
            Layout::Round(wall, ..) => Some((wall.origin, wall.axis)),
            Layout::Plate(_) => None,
        }
    }
}

/// Whether a face between two rims (each a height and a radius) takes radii from one to the other:
/// not a flat ring too wide for one count ([`WIDEST_RING`]).
pub fn takes_radii(rims: &[(f64, f64)]) -> bool {
    let (lo, hi) = span(&rims.iter().map(|r| r.1).collect::<Vec<_>>());
    hi <= WIDEST_RING * lo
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

    fn near(a: &[f64], b: &[f64]) -> bool {
        a.len() == b.len() && a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-6)
    }

    /// Where the whole planes across axis `k` cut, in order, each once.
    fn lines(b: &HoleBlocks, k: usize) -> Vec<f64> {
        let mut at: Vec<f64> = b
            .cuts
            .iter()
            .filter(|c| c.planes.len() == 1)
            .flat_map(|c| &c.planes)
            .filter(|(_, n)| n[k].abs() > 1.0 - 1e-9)
            .map(|(p, _)| p[k])
            .collect();
        at.sort_by(f64::total_cmp);
        at.dedup_by(|a, b| (*a - *b).abs() < 1e-6);
        at
    }

    /// The cuts round a ring of a hole's own: a polygon of many planes.
    fn rings_of(b: &HoleBlocks) -> usize {
        b.cuts.iter().filter(|c| c.planes.len() >= FEWEST_SIDES).count()
    }

    fn blocks_of(f: &FaceLoops, surface: &AnalyticSurface, size: f64) -> Option<HoleBlocks> {
        hole_blocks(f, surface, size, 0.1, &[], &[], Frame::Radii(FRAME_RADII))
    }

    #[test]
    fn holes_in_line_share_their_lines() {
        let holes: Vec<([f64; 2], f64)> = [100.0, 300.0].iter().flat_map(|&x| [75.0, 225.0].map(|y| ([x, y], 15.0))).collect();
        let b = blocks_of(&plate_with(400.0, 300.0, &holes), &PLANE, 8.0).unwrap();
        assert!(near(&lines(&b, 0), &[70.0, 130.0, 270.0, 330.0]) && near(&lines(&b, 1), &[45.0, 105.0, 195.0, 255.0]), "{b:?}");
        assert!(b.holes.len() == 4 && b.holes.iter().all(|h| h.corners.is_some()) && rings_of(&b) == 0, "{b:?}");
    }

    #[test]
    fn close_holes_share_the_line_between_them() {
        let b = blocks_of(&plate_with(300.0, 200.0, &[([120.0, 100.0], 20.0), ([180.0, 100.0], 20.0)]), &PLANE, 8.0).unwrap();
        assert!(near(&lines(&b, 0), &[80.0, 150.0, 220.0]), "{b:?}");
    }

    /// A small hole in the row of a larger one: its box, as tall as the larger one's, is as wide.
    #[test]
    fn a_small_hole_beside_a_large_one_has_a_square_box() {
        let b = blocks_of(&plate_with(500.0, 300.0, &[([140.0, 150.0], 30.0), ([360.0, 150.0], 15.0)]), &PLANE, 8.0).unwrap();
        assert!(near(&lines(&b, 0), &[80.0, 200.0, 300.0, 420.0]) && near(&lines(&b, 1), &[90.0, 210.0]), "{b:?}");
        assert!(b.holes.len() == 2 && b.holes.iter().all(|h| h.corners.is_some()) && rings_of(&b) == 0, "{b:?}");
    }

    /// A circle's polygon keeps within the tolerance however many sides that takes (200 mm at
    /// 0.05 mm: 141, so 144), and one that would take too many is not made.
    #[test]
    fn a_circle_s_cut_keeps_within_the_tolerance() {
        for (radius, tol, sides) in [(200.0, 0.05, 144), (10.0, 0.5, 24)] {
            let wall = Wall::new([0.0; 3], N, radius).unwrap();
            let planes = circle_planes(&wall, radius, tol).unwrap();
            assert_eq!(planes.len(), sides, "{radius} at {tol}");
            assert!(planes.iter().all(|(p, _)| (0.0..=tol).contains(&(radius - norm(*p)))), "{radius} at {tol}");
        }
        let wall = Wall::new([0.0; 3], N, 200.0).unwrap();
        for tol in [1e-6, 0.0, f64::NAN] {
            assert_eq!(circle_planes(&wall, 200.0, tol), None, "{tol}");
        }
    }

    /// Staggered so that no straight line parts them: one box, two radii from the holes' middles,
    /// and in it a ring round each.
    #[test]
    fn staggered_holes_share_a_box_with_a_ring_each() {
        let b = blocks_of(&plate_with(400.0, 300.0, &[([150.0, 130.0], 20.0), ([190.0, 175.0], 20.0)]), &PLANE, 8.0).unwrap();
        assert!(near(&lines(&b, 0), &[110.0, 230.0]) && near(&lines(&b, 1), &[90.0, 215.0]), "{b:?}");
        assert!(rings_of(&b) == 2 && b.holes.len() == 2 && b.holes.iter().all(|h| h.corners.is_some()), "{b:?}");
    }

    /// Holes closer than an element have no ring; one smaller than an element, no box; and a
    /// hostile size gives nothing.
    #[test]
    fn holes_with_no_room_are_left_to_the_free_mesh() {
        let b = blocks_of(&plate_with(300.0, 200.0, &[([120.0, 100.0], 20.0), ([162.0, 100.0], 20.0)]), &PLANE, 8.0).unwrap();
        assert!(rings_of(&b) == 0 && b.holes.iter().all(|h| h.corners.is_none()), "{b:?}");
        assert_eq!(blocks_of(&plate_with(300.0, 200.0, &[([120.0, 100.0], 1.0)]), &PLANE, 8.0), None);
        for size in [f64::NAN, f64::INFINITY, 0.0, -1.0] {
            assert_eq!(blocks_of(&plate_with(300.0, 200.0, &[([120.0, 100.0], 20.0)]), &PLANE, size), None, "{size}");
        }
    }

    /// A bore another crosses has a narrower box, and the other's is as wide: on the nodes that box
    /// holds past its own frame.
    #[test]
    fn a_crossing_bore_s_box_is_as_wide_as_the_other_s() {
        let crossed = plate_with(200.0, 200.0, &[([100.0, 100.0], 40.0)]);
        let b = hole_blocks(&crossed, &PLANE, 8.0, 0.1, &[], &[], Frame::Radii(CROSSED_RADII)).unwrap();
        assert!(near(&lines(&b, 0), &[40.0, 160.0]) && near(&lines(&b, 1), &[40.0, 160.0]), "{b:?}");
        let held = [[40.0, 0.0, 0.0], [160.0, 0.0, 0.0]];
        let small = plate_with(200.0, 200.0, &[([100.0, 100.0], 20.0)]);
        let b = hole_blocks(&small, &PLANE, 8.0, 0.1, &[], &held, Frame::Held).unwrap();
        assert!(near(&lines(&b, 0), &[40.0, 160.0]), "{b:?}");
        // Off the other's middle, the box is only as tall as its longer half needs: 1/√3 of 60 + 15.
        let tall = 75.0 / 3f64.sqrt();
        let off = plate_with(200.0, 200.0, &[([115.0, 100.0], 20.0)]);
        let b = hole_blocks(&off, &PLANE, 8.0, 0.1, &[], &held, Frame::Held).unwrap();
        assert!(near(&lines(&b, 0), &[40.0, 160.0]) && near(&lines(&b, 1), &[100.0 - tall, 100.0 + tall]), "{b:?}");
    }

    #[test]
    fn a_hole_through_both_walls_of_a_tube_has_the_same_lines_on_both() {
        let b = blocks_of(&wall_with(100.0, 30.0, &[(0.0, 200.0), (PI, 200.0)]), &WALL, 8.0).unwrap();
        assert!(near(&lines(&b, 2), &[140.0, 260.0]) && b.holes.len() == 2 && b.rims.len() == 2, "{b:?}");
        // Each line's plane goes through the axis, twice the hole's half angle from its middle.
        let half = 2.0 * 0.3f64.asin();
        let at = &b.rims[0].lines;
        assert!(at.len() == 4 && at.iter().all(|d| (d[0].abs() - half.cos()).abs() < 1e-3 && d[2].abs() < 1e-12), "{b:?}");
        // The bore's wall takes the same, whichever its own would be.
        let AnalyticSurface::Cylinder { origin, axis, .. } = WALL else { return };
        let bore = AnalyticSurface::Cylinder { origin, axis: scale(axis, -1.0), radius: 94.0 };
        let inner =
            hole_blocks(&wall_with(94.0, 30.0, &[(0.0, 200.0), (PI, 200.0)]), &bore, 8.0, 0.1, &[&b], &[], Frame::Radii(FRAME_RADII)).unwrap();
        assert!(inner.rims.len() == 2 && !b.rims[0].lines.is_empty(), "{inner:?}");
        assert_eq!(inner.rims[0].lines.len(), b.rims[0].lines.len(), "{inner:?}");
        assert!(inner.rims[0].lines.iter().all(|d| b.rims[0].lines.iter().any(|e| dist(*d, *e) < 1e-9)), "{inner:?}");
    }

    #[test]
    fn holes_round_a_tube_are_each_boxed_wherever_the_angles_start() {
        for start in [0.0, 0.4, 1.3, 2.9, 4.4] {
            let holes = [(start, 200.0), (start + 0.5 * PI, 200.0)];
            let b = blocks_of(&wall_with(100.0, 20.0, &holes), &WALL, 8.0).unwrap();
            assert!(b.holes.len() == 2 && b.holes.iter().all(|h| h.corners.is_some()), "{start}: {b:?}");
        }
    }

    /// A sector whose line would cut its hole turns to have it in its middle, a quarter still.
    #[test]
    fn a_sector_turns_to_clear_its_hole() {
        let deg = |a: &[f64]| a.iter().map(|t| t.to_radians()).collect::<Vec<_>>();
        let hole = (23f64.to_radians(), 33f64.to_radians(), 66f64.to_radians());
        let out = cleared(&deg(&[45.0, 135.0, 225.0, 315.0]), &[hole], 8f64.to_radians()).unwrap();
        assert!(near(&out, &deg(&[68.0, 135.0, 225.0, 338.0])), "{out:?}");
        assert_eq!(cleared(&deg(&[80.0, 170.0, 260.0, 325.0]), &[hole], 8f64.to_radians()), None);
    }

    /// A wall with no hole, and one split along its length (not between two rims).
    #[test]
    fn other_walls_are_left_alone() {
        assert_eq!(blocks_of(&wall_with(100.0, 30.0, &[]), &WALL, 8.0), None);
        assert_eq!(blocks_of(&plate_with(400.0, 300.0, &[]), &WALL, 8.0), None);
        assert_eq!(blocks_of(&plate_with(400.0, 300.0, &[]), &PLANE, 8.0), None);
    }
}
