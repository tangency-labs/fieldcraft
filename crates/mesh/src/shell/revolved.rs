//! The blocks of faces of revolution whose rims are not plain circles: a cylinder with
//! notches in its rim, a pipe cut to the shape of the one it meets, a dished end.
//!
//! **Lines from the reflex corners.** Such a face is swept round its axis, and its grid is one of
//! rings and generators. Going along a rim, its steps are along the axis or round it, whichever is
//! the longer part of each (submapping's edge classes: Whiteley, White, Benzley and Blacker, *Two
//! and three-quarter dimensional meshing facilitators*, Engineering with Computers 12:144–154,
//! 1996). Where the two meet at the end nearer the rest of the face, the grid needs a node with a
//! third element at it (a corner of three quarters of a turn: Mitchell, *High fidelity interval
//! assignment*, 6th International Meshing Roundtable, 1997), and a generator from there to the other
//! rim leaves a four-sided block on each side of it. On a rounded corner that is where its tangent
//! is half-way between the two, so the elements share the turn evenly.
//!
//! **Holes** take a box between two generators and two rings, the ring at the rim itself where the
//! hole is near it, and the box as high as it is wide.
//!
//! **The faces beside.** A generator that ends on a rim runs on over the face of revolution about
//! the same axis there, so the rows are straight over a wall, its knuckle and its floor. It stops
//! where that face narrows to under half towards its axis (a cone's middle): the lines would run
//! together there, and the mesher's stepped band takes over ([`super::mapped`]).

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use super::COLLAPSE_BELOW;
use super::blocks::{FRAME_RADII, FaceLoops};
use super::hole_blocks::{Cut, Plane, Wall, circle, circle_planes, sector_cuts, wrapped};
use crate::tet::geometry::AnalyticSurface;
use crate::vec3::{add, cross, dist, dot, norm, scale, sub};

type P = [f64; 3];

/// Most lines or rings one face takes.
const MAX_LINES: usize = 128;
/// Most rounds of running lines on from face to face.
const MAX_ROUNDS: usize = 16;
/// The widest sector a face is left in: a four-sided block of 100° at most.
const WIDEST: f64 = TAU / 3.6;
/// Two angles nearer than this are one, and two axes: far above rounding, far below any element's.
const ROUNDING: f64 = 1e-9; // unit-factors: radians
/// A face narrowing to less than this of its outer radius is stepped, not run through by lines.
const NARROW: f64 = 0.5;
/// Where the rings and radii of [`super::RoundFaces::Mixed`] stop, of the wide rim's radius. With one count from the rim,
/// where the elements are the size wide, they are ρ times that at ρ of its radius, and with half the count 2ρ times: as
/// far above the size as the one count is below it at ρ = 1/√2, and nearer to it further in, where the one count is no
/// longer the right one.
pub const RINGS_TO: f64 = FRAC_1_SQRT_2;
/// The least rows of elements between a rim and the ring that parts the rows: with one, every element would touch both,
/// and the count of either would be the other's. Inside the ring the field's rows need as many by each of its two rims.
const RING_ROWS: f64 = 2.0;
/// A hole's box, half its width, in hole radii: at most the frame round a hole in a plane ([`FRAME_RADII`]), and at least
/// the square whose corners are that far from the centre, where the box is squeezed between the rims.
const BOX: (f64, f64) = (FRAME_RADII, FRAME_RADII * FRAC_1_SQRT_2);
/// The rows of elements a wide rim's lines run past its deepest notch before they stop: the one the notch shapes and
/// a level one. The rest of the face needs as many by each of its own two edges.
const NOTCH_ROWS: f64 = 2.0;

/// A loop of a face about an axis, point by point: its angle (running on round the axis), its
/// height and its distance from the axis.
struct Loop {
    at: Vec<(f64, f64, f64)>,
    /// How far it goes round in all.
    turn: f64,
}

impl Loop {
    fn of(cycle: &[P], frame: &Wall) -> Option<Loop> {
        let mut at: Vec<(f64, f64, f64)> = Vec::with_capacity(cycle.len());
        for &p in cycle {
            let (t, z) = frame.unrolled(p);
            let t = at.last().map_or(t, |l| l.0 + wrapped(t - l.0));
            at.push((t, z, dist(p, frame.on_axis(z))));
        }
        let (first, last) = (at.first()?.0, at.last()?.0);
        Some(Loop { turn: last + wrapped(first - last) - first, at })
    }

    fn round(&self) -> bool {
        self.turn.abs() > PI
    }

    /// The steps of the loop, the last back to its start.
    fn steps(&self) -> impl Iterator<Item = [(f64, f64, f64); 2]> + '_ {
        let close = self.at.first().map(|&(t, z, r)| (t + self.turn, z, r));
        self.at.iter().copied().zip(self.at.iter().copied().skip(1).chain(close)).map(|(a, b)| [a, b])
    }

    /// Where the loop crosses the generator at `angle`: its height and radius there, and whether the
    /// loop runs level there (within `tol`).
    fn crossing(&self, angle: f64, tol: f64) -> Vec<(f64, f64, bool)> {
        self.steps()
            .filter_map(|[a, b]| {
                let (da, db) = (wrapped(a.0 - angle), wrapped(b.0 - angle));
                let hit = (da > 0.0) != (db > 0.0) && (da - db).abs() < PI;
                let f = da / (da - db);
                let level = (a.1 - b.1).abs() <= tol && (a.2 - b.2).abs() <= tol;
                hit.then_some((a.1 + f * (b.1 - a.1), a.2 + f * (b.2 - a.2), level))
            })
            .collect()
    }

    fn mean(&self, k: impl Fn(&(f64, f64, f64)) -> f64) -> f64 {
        self.at.iter().map(k).sum::<f64>() / self.at.len().max(1) as f64
    }
}

/// A face about the axis: its rims (the one the way the axis runs last), its holes, and the
/// coordinate that runs from rim to rim on it, the height or (`flat`) the radius.
struct Turned {
    rims: Vec<Loop>,
    holes: Vec<Loop>,
    /// The part of a turn a face with one outline covers; `None` for one all the way round.
    sector: Option<(f64, f64)>,
    cone: bool,
    lines: Vec<f64>,
    rows: Vec<f64>,
    /// The boxes round its holes: the angle of the middle and the heights of its lower and upper side.
    boxes: Vec<(f64, f64, f64)>,
    slope: f64,
    corners: Vec<Corner>,
    /// The height a face that narrows is cut at: its lines stop there. Whether it is taken from the
    /// end the axis points to.
    stop: Option<(f64, bool)>,
    narrow: bool,
    /// Whether one rim is more than [`super::STEEP_BAND`] times the other.
    steep: bool,
}

/// A reflex corner of a rim: its angle, height and distance from the axis, and the way its side
/// along the axis comes to it.
#[derive(Clone, Copy)]
struct Corner {
    at: (f64, f64, f64),
    side: [(f64, f64, f64); 2],
}

/// The cuts of one face.
pub struct RevolvedBlocks {
    pub face: usize,
    pub cuts: Vec<Cut>,
    /// Whether the first cut's new piece is the inside of a face [`super::RoundFaces`] names, past the ring its
    /// lines stop at.
    pub inner: bool,
}

fn axis_of(surface: &AnalyticSurface) -> Option<Plane> {
    match *surface {
        AnalyticSurface::Cylinder { origin, axis, .. } => Some((origin, axis)),
        AnalyticSurface::Cone { apex, axis, .. } => Some((apex, axis)),
        AnalyticSurface::Torus { center, axis, .. } => Some((center, axis)),
        _ => None,
    }
}

/// A rim's reflex corners: where a run of steps along the axis meets one round
/// it, at the end nearer the rest of the face (`inward`: whether that is the way the axis runs).
/// Runs along the axis shorter than half an element (`size`) are none.
fn reflex(rim: &Loop, inward: bool, size: f64) -> Vec<Corner> {
    let steps: Vec<_> = rim.steps().collect();
    let n = steps.len();
    let part = |s: &[(f64, f64, f64); 2]| {
        let [a, b] = s;
        let rise = libm::hypot(b.1 - a.1, b.2 - a.2);
        (rise, 0.5 * (a.2 + b.2) * (b.0 - a.0).abs())
    };
    let mut along: Vec<bool> = steps.iter().map(|s| part(s).0 > part(s).1).collect();
    let Some(start) = (0..n).find(|&i| !along[i] && along[(i + 1) % n]) else { return Vec::new() };
    let mut out = Vec::new();
    let mut i = 1;
    while i <= n {
        let first = (start + i) % n;
        if !along[first] {
            i += 1;
            continue;
        }
        let mut j = i;
        while j < i + n && along[(start + j) % n] {
            j += 1;
        }
        let run: Vec<usize> = (i..j).map(|k| (start + k) % n).collect();
        let length: f64 = run.iter().map(|&k| part(&steps[k]).0).sum();
        if length <= 0.5 * size {
            run.iter().for_each(|&k| along[k] = false);
        } else {
            let (a, b) = (steps[run[0]][0], steps[run[run.len() - 1]][1]);
            // The way to the rest of the face, along the axis or, on a flat cone, across it.
            let nearer = if inward { b.1 > a.1 } else { b.1 < a.1 };
            let Some(&side) = run.iter().map(|&k| &steps[k]).max_by(|x, y| part(x).0.total_cmp(&part(y).0)) else { break };
            out.push(if nearer { Corner { at: b, side } } else { Corner { at: a, side: [side[1], side[0]] } });
        }
        i = j;
    }
    out
}

/// Sorted angles in one turn, those nearer than `gap` to one before left out.
fn tidy(mut angles: Vec<f64>, gap: f64) -> Vec<f64> {
    angles.iter_mut().for_each(|a| *a = a.rem_euclid(TAU));
    angles.sort_by(f64::total_cmp);
    let mut out: Vec<f64> = Vec::new();
    for a in angles {
        if out.iter().all(|b| wrapped(a - b).abs() > gap) {
            out.push(a);
        }
    }
    out
}

impl Turned {
    fn of(f: &FaceLoops, surface: &AnalyticSurface, frame: &Wall) -> Option<Turned> {
        let loops: Vec<Loop> = f.loops.iter().map(|c| Loop::of(c, frame)).collect::<Option<_>>()?;
        let (mut rims, holes): (Vec<Loop>, Vec<Loop>) = loops.into_iter().partition(Loop::round);
        rims.sort_by(|a, b| a.mean(|p| p.1).total_cmp(&b.mean(|p| p.1)));
        let (rims, holes, sector) = match (rims.len(), holes.len()) {
            (2, _) => (rims, holes, None),
            (0, 1) => {
                let l = holes.first()?;
                let (lo, hi) = l.at.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| (lo.min(p.0), hi.max(p.0)));
                (holes, Vec::new(), Some((lo, hi)))
            }
            _ => return None,
        };
        let radii: Vec<f64> = rims.iter().map(|r| r.mean(|p| p.2)).collect();
        let (lo, hi) = radii.iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), &r| (lo.min(r), hi.max(r)));
        Some(Turned {
            narrow: sector.is_none() && lo < NARROW * hi,
            steep: hi > super::STEEP_BAND * lo,
            rims,
            holes,
            sector,
            cone: matches!(surface, AnalyticSurface::Cone { .. }),
            lines: Vec::new(),
            rows: Vec::new(),
            boxes: Vec::new(),
            slope: 1.0,
            corners: Vec::new(),
            stop: None,
        })
    }

    /// The face's lines from its rims' reflex corners and round its holes; `false` where a hole has
    /// no room for a box.
    fn lay_out(&mut self, size: f64, tol: f64, rings_to: Option<f64>) -> bool {
        // A face that narrows and gets no blocks is left whole.
        if self.narrow && rings_to.is_none() {
            return false;
        }
        let ([low, high], None) = (self.rims.as_slice(), self.sector) else { return true };
        let corners: Vec<Corner> = [reflex(low, true, size), reflex(high, false, size)].concat();
        let mut lines: Vec<f64> = corners.iter().map(|c| c.at.0).collect();
        // How much of a length along the face is height.
        let (z0, z1) = (low.mean(|p| p.1), high.mean(|p| p.1));
        let slope = (z1 - z0).abs() / libm::hypot(z1 - z0, high.mean(|p| p.2) - low.mean(|p| p.2)).max(f64::MIN_POSITIVE);
        // A ring through the corners too: the rows on both sides of a line are level.
        for z in corners.iter().map(|c| c.at.1) {
            if !self.rows.iter().any(|x| (x - z).abs() <= size * slope) {
                self.rows.push(z);
            }
        }
        self.corners = corners;
        if self.narrow && !lines.is_empty() {
            // Stop the lines [`NOTCH_ROWS`] past the deepest notch of the wide rim.
            let wide_low = low.mean(|p| p.2) > high.mean(|p| p.2);
            let wide = if wide_low { low } else { high };
            if !self.cone {
                return false;
            }
            let Some(deepest) = wide.at.iter().min_by(|a, b| a.2.total_cmp(&b.2)) else { return false };
            let narrow = if wide_low { high } else { low };
            let (r, z) = (narrow.mean(|p| p.2), narrow.mean(|p| p.1));
            let long = libm::hypot(deepest.2 - r, deepest.1 - z);
            if long < 2.0 * NOTCH_ROWS * size {
                return false;
            }
            // Or as far in as the rings are asked to go.
            let to = rings_to.unwrap_or(1.0) * wide.mean(|p| p.2);
            let part = (NOTCH_ROWS * size / long).max(((deepest.2 - to) / (deepest.2 - r)).min(0.5));
            self.stop = Some((deepest.1 + (z - deepest.1) * part, wide_low));
        }
        self.slope = slope;
        let radius = 0.5 * (low.mean(|p| p.2) + high.mean(|p| p.2));
        for hole in &self.holes {
            let ends =
                |k: fn(&(f64, f64, f64)) -> f64| hole.at.iter().map(k).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| (a.min(x), b.max(x)));
            let ((t0, t1), (z0, z1)) = (ends(|p| p.0), ends(|p| p.1));
            let (t, z) = (0.5 * (t0 + t1), 0.5 * (z0 + z1));
            let r = (0.5 * (z1 - z0)).max(0.5 * (t1 - t0) * radius);
            let wide = BOX.0 * r / radius;
            let near = |rim: &Loop, top: bool| {
                rim.at.iter().filter(|p| wrapped(p.0 - t).abs() <= wide).map(|p| if top { p.1 - z } else { z - p.1 }).fold(f64::INFINITY, f64::min)
            };
            let (below, above) = (near(low, false), near(high, true));
            // To a rim itself where that is about as far as the box goes.
            let half = if below.min(above) < BOX.0 * r + size { below.min(above) } else { BOX.0 * r };
            // Room between the hole and its box for a row that the remesher would not collapse.
            if half < BOX.1 * r || half < r + COLLAPSE_BELOW * size {
                return false;
            }
            lines.extend([t - half / radius, t + half / radius]);
            self.boxes.push((t, z - half, z + half));
            for (room, row) in [(below, z - half), (above, z + half)] {
                if room - half > size {
                    if !self.rows.iter().any(|x| (x - row).abs() <= size) {
                        self.rows.push(row);
                    }
                } else if room - half > 2.0 * tol {
                    // Too narrow a strip for a row, and more than the tessellation's distance at the box and at the rim.
                    return false;
                }
            }
        }
        self.rows.sort_by(f64::total_cmp);
        self.lines = tidy(lines, 0.5 * size / radius);
        self.fill();
        // A line runs from rim to rim: not where it would run through a hole, the lines filled in between included.
        let through = |hole: &Loop| {
            let (t0, t1) = hole.at.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| (a.min(p.0), b.max(p.0)));
            self.lines.iter().any(|l| wrapped(l - 0.5 * (t0 + t1)).abs() < 0.5 * (t1 - t0))
        };
        if self.holes.iter().any(through) {
            return false;
        }
        self.lines.len() <= MAX_LINES
    }

    /// Lines in the middle of what is wider than [`WIDEST`].
    fn fill(&mut self) {
        if self.lines.is_empty() || self.sector.is_some() {
            return;
        }
        let mut more = Vec::new();
        for (k, &a) in self.lines.iter().enumerate() {
            let b = self.lines.get(k + 1).copied().unwrap_or_else(|| self.lines.first().copied().unwrap_or(a) + TAU);
            let parts = ((b - a) / WIDEST).ceil().max(1.0) as usize;
            more.extend((1..parts).map(|i| a + (b - a) * i as f64 / parts as f64));
        }
        self.lines.extend(more);
        self.lines = tidy(std::mem::take(&mut self.lines), 0.0);
    }

    /// Where its lines end on its level rims, or on the ring they stop at: angle, height, radius.
    fn ends(&self, tol: f64) -> Vec<(f64, f64, f64)> {
        let wide = |z: f64| self.stop.is_none_or(|(s, low)| if low { z < s } else { z > s });
        self.lines
            .iter()
            .flat_map(|&t| self.rims.iter().flat_map(move |r| r.crossing(t, tol)).filter(|c| c.2).map(move |(z, r, _)| (t, z, r)))
            .filter(|e| wide(e.1))
            .collect()
    }

    /// Whether the face takes a line on from a point of a rim of it.
    fn takes(&self, (t, z, r): (f64, f64, f64), size: f64, tol: f64) -> bool {
        let meets = self.rims.iter().any(|rim| rim.crossing(t, tol).iter().any(|c| c.2 && (c.0 - z).abs() <= tol && (c.1 - r).abs() <= tol));
        let clear = |x: f64| wrapped(x - t).abs() * r > 0.5 * size;
        let inside = self.sector.is_none_or(|(a, b)| clear(a) && clear(b) && b - a < PI);
        meets && inside && self.holes.is_empty() && (!self.narrow || self.stop.is_some()) && self.lines.iter().all(|&l| clear(l))
    }

    /// The reflex corner a line at angle `t` starts from.
    fn corner(&self, t: f64) -> Option<&Corner> {
        self.corners.iter().find(|c| wrapped(c.at.0 - t).abs() <= ROUNDING)
    }

    /// The distance of the face from the axis at height `z`, between its rims.
    fn radius(&self, z: f64) -> f64 {
        let [low, high] = self.rims.as_slice() else { return 0.0 };
        let [(z0, r0), (z1, r1)] = [low, high].map(|l| (l.mean(|p| p.1), l.mean(|p| p.2)));
        if (z1 - z0).abs() > f64::MIN_POSITIVE { r0 + (r1 - r0) * (z - z0) / (z1 - z0) } else { r0 }
    }

    /// Whether the ring at height `row` crosses sector `k` of the face, clear of its rims in the
    /// middle of it and not through a hole's box.
    fn crosses(&self, row: f64, k: usize, size: f64) -> bool {
        let ([low, high], Some(&a)) = (self.rims.as_slice(), self.lines.get(k)) else { return false };
        let b = self.lines.get(k + 1).copied().unwrap_or_else(|| self.lines.first().copied().unwrap_or(a) + TAU);
        let clear = 0.5 * size * self.slope;
        let boxed = self.boxes.iter().any(|&(t, z0, z1)| (t - a).rem_euclid(TAU) < b - a && row > z0 + clear && row < z1 - clear);
        let stopped = self.stop.is_some_and(|(z, wide_low)| if wide_low { row > z - clear } else { row < z + clear });
        let middle = 0.5 * (a + b);
        !boxed
            && !stopped
            && low.crossing(middle, 0.0).iter().all(|c| c.0 < row - clear)
            && high.crossing(middle, 0.0).iter().all(|c| c.0 > row + clear)
    }

    fn cuts(&self, frame: &Wall, size: f64) -> Vec<Cut> {
        let mut cuts: Vec<Cut> = Vec::new();
        let (origin, axis) = (frame.on_axis(0.0), frame.direction());
        if let Some((z, low)) = self.stop {
            // The narrow rest is the new piece.
            cuts.push(Cut { piece: 0, planes: vec![(frame.on_axis(z), if low { axis } else { scale(axis, -1.0) })] });
        }
        let mut pieces = vec![0];
        if let Some((a, _)) = self.sector {
            // One plane each: the outline covers under half a turn.
            let mut order: Vec<f64> = self.lines.iter().map(|&t| a + (t - a).rem_euclid(TAU)).collect();
            order.sort_by(f64::total_cmp);
            for t in frame.outs(&order) {
                cuts.push(Cut { piece: cuts.len(), planes: vec![(origin, cross(axis, t))] });
            }
            return cuts;
        }
        let sectors = if self.stop.is_some() {
            // Each line runs on along the side that comes to its corner: a radius would cut a sliver
            // off beside a side that leans.
            let planes: Vec<Plane> = self
                .lines
                .iter()
                .map(|&t| {
                    let at = |(t, z, r): (f64, f64, f64)| add(frame.on_axis(z), scale(frame.out(t), r));
                    match self.corner(t) {
                        Some(c) => {
                            let out = sub(at(c.side[0]), at(c.side[1]));
                            let out = if dot(out, frame.out(t)) < 0.0 { scale(out, -1.0) } else { out };
                            let n = cross(axis, out);
                            (at(c.at), scale(n, 1.0 / norm(n).max(f64::MIN_POSITIVE)))
                        }
                        None => (origin, cross(axis, frame.out(t))),
                    }
                })
                .collect();
            planes.windows(2).map(|w| Cut { piece: 0, planes: vec![w[0], (w[1].0, scale(w[1].1, -1.0))] }).collect()
        } else {
            sector_cuts(0, origin, axis, &frame.outs(&self.lines))
        };
        let from = cuts.len();
        pieces.extend((0..sectors.len()).map(|k| from + k + 1));
        cuts.extend(sectors);
        for &row in &self.rows {
            for (k, piece) in pieces.iter_mut().enumerate() {
                // Piece 0 is the last sector.
                let sector = if k == 0 { self.lines.len() - 1 } else { k - 1 };
                if !self.crosses(row, sector, size) {
                    continue;
                }
                // Through the corners themselves at its two lines, which may lie a hair apart.
                let [a, b] = [sector, (sector + 1) % self.lines.len()].map(|l| {
                    let t = self.lines[l];
                    let near = |c: &&Corner| (c.at.1 - row).abs() <= size * self.slope;
                    let (z, r) = self.corner(t).filter(near).map_or((row, self.radius(row)), |c| (c.at.1, c.at.2));
                    add(frame.on_axis(z), scale(frame.out(t), r))
                });
                let along = sub(b, a);
                let level = sub(axis, scale(along, dot(axis, along) / dot(along, along).max(f64::MIN_POSITIVE)));
                cuts.push(Cut { piece: *piece, planes: vec![(a, level)] });
                *piece = cuts.len();
            }
        }
        cuts
    }
}

/// The blocks of the faces of revolution of a body (their loops and surfaces, by number) with a
/// rim that is not a circle, and of those their lines run on over; with `rings_to`, those that
/// narrow towards the axis too ([`super::RoundFaces::rings_to`]). Lengths within `tol` are one.
/// And whether a line could still have run on when the caps on their rounds and number were reached.
pub fn revolved_blocks(
    faces: &[Option<FaceLoops>],
    surfaces: &[Option<AnalyticSurface>],
    size: f64,
    tol: f64,
    rings_to: Option<f64>,
) -> (Vec<RevolvedBlocks>, bool) {
    let axes: BTreeMap<usize, Plane> = surfaces
        .iter()
        .enumerate()
        .filter_map(|(f, s)| Some((f, s.as_ref().and_then(axis_of)?)))
        .filter(|(f, _)| faces.get(*f).is_some_and(Option::is_some))
        .collect();
    let mut out = Vec::new();
    let mut stopped = false;
    let mut seen: BTreeSet<usize> = BTreeSet::new();
    for (&f, &(origin, axis)) in &axes {
        if seen.contains(&f) {
            continue;
        }
        let Some(frame) = Wall::new(origin, axis, 1.0) else { continue };
        let along = frame.direction();
        let coaxial = |(o, a): Plane| {
            let off = sub(o, origin);
            norm(cross(a, along)) <= ROUNDING * norm(a) && norm(sub(off, scale(along, dot(off, along)))) <= tol
        };
        let mut stack: BTreeMap<usize, Turned> = BTreeMap::new();
        for &g in axes.iter().filter(|(_, a)| coaxial(**a)).map(|(g, _)| g) {
            seen.insert(g);
            if let (Some(Some(loops)), Some(Some(surface))) = (faces.get(g), surfaces.get(g))
                && let Some(turned) = Turned::of(loops, surface, &frame)
            {
                stack.insert(g, turned);
            }
        }
        // Only where a rim has reflex corners: other faces have layouts of their own.
        let shaped = |t: &Turned| {
            t.sector.is_none() && matches!(t.rims.as_slice(), [a, b] if !reflex(a, true, size).is_empty() || !reflex(b, false, size).is_empty())
        };
        if !stack.values().any(shaped) {
            continue;
        }
        let refused: Vec<usize> = stack.iter_mut().filter_map(|(&g, t)| (!t.lay_out(size, tol, rings_to)).then_some(g)).collect();
        for g in refused {
            stack.remove(&g);
        }
        // The round after the last only looks whether a line would run on.
        for round in 0..=MAX_ROUNDS {
            let mut changed = false;
            let ends: Vec<(usize, Vec<(f64, f64, f64)>)> = stack.iter().map(|(&g, t)| (g, t.ends(tol))).collect();
            for (&g, t) in &mut stack {
                for &end in ends.iter().filter(|(h, _)| *h != g).flat_map(|(_, e)| e) {
                    if !t.takes(end, size, tol) {
                        continue;
                    }
                    if round < MAX_ROUNDS && t.lines.len() < MAX_LINES {
                        t.lines.push(end.0.rem_euclid(TAU));
                        changed = true;
                    } else {
                        stopped = true;
                    }
                }
                t.lines.sort_by(f64::total_cmp);
            }
            if !changed {
                break;
            }
        }
        for (g, t) in &mut stack {
            t.fill();
            if !t.lines.is_empty() {
                out.push(RevolvedBlocks { face: *g, cuts: t.cuts(&frame, size), inner: t.stop.is_some() && t.steep });
            }
        }
    }
    (out, stopped)
}

/// The ring that parts the rows by the wide rim of a plane or conical face from its middle, at
/// `rings_to` of that rim's radius: the inside is the new piece. `None` unless the face lies between
/// two circles about its axis, one more than `steep` times the other, with room for two rows
/// outside the ring and four inside it ([`RING_ROWS`]).
pub fn ring_cut(f: &FaceLoops, surface: &AnalyticSurface, size: f64, tol: f64, steep: f64, rings_to: f64) -> Option<Cut> {
    let [a, b] = f.loops.as_slice() else { return None };
    let fits = |wide: f64, narrow: f64, long: f64| {
        let at = (1.0 - rings_to) * wide / (wide - narrow);
        (wide > steep * narrow && at * long >= RING_ROWS * size && (1.0 - at) * long >= 2.0 * RING_ROWS * size).then_some(at)
    };
    match *surface {
        AnalyticSurface::Plane { normal, .. } => {
            let n = scale(normal, 1.0 / norm(normal).max(f64::MIN_POSITIVE));
            let ((ca, ra), (cb, rb)) = (circle(a, n, tol)?, circle(b, n, tol)?);
            let (centre, wide, narrow) = if ra > rb { (ca, ra, rb) } else { (cb, rb, ra) };
            if dist(ca, cb) > tol {
                return None;
            }
            fits(wide, narrow, wide - narrow)?;
            let ring = rings_to * wide;
            Some(Cut { piece: 0, planes: circle_planes(&Wall::new(centre, n, ring)?, ring, tol)? })
        }
        AnalyticSurface::Cone { apex, axis, .. } => {
            let frame = Wall::new(apex, axis, 1.0)?;
            let rims = [Loop::of(a, &frame)?, Loop::of(b, &frame)?];
            if !rims.iter().all(|l| l.round() && l.at.iter().all(|p| (p.1 - l.mean(|q| q.1)).abs() <= tol)) {
                return None;
            }
            let [(za, ra), (zb, rb)] = rims.map(|l| (l.mean(|p| p.1), l.mean(|p| p.2)));
            let ((z0, wide), (z1, narrow)) = if ra > rb { ((za, ra), (zb, rb)) } else { ((zb, rb), (za, ra)) };
            let at = fits(wide, narrow, libm::hypot(wide - narrow, z1 - z0))?;
            let inward = scale(frame.direction(), if z1 > z0 { 1.0 } else { -1.0 });
            Some(Cut { piece: 0, planes: vec![(frame.on_axis(z0 + at * (z1 - z0)), inward)] })
        }
        _ => None,
    }
}
