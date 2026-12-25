//! Mapped and submapped quadrilaterals on the faces of an all-quad shell mesh that admit them.
//!
//! **Mapped.** A face whose triangles form a disk bounded by one loop that turns at exactly four
//! corners (vertices where the boundary turns by more than [`super::ShellOptions::corner_angle`],
//! as [`Work::classify`] finds corners) has four sides. Opposite sides must have equal counts:
//! the counts start from the remeshed triangles' (about the length over twice the size) and the
//! shorter side of a pair takes the larger count, its longest edges split, the splits carried to
//! every face on those edges, until no pair differs (at most [`MAX_SUBPASSES`] rounds; a face
//! still unequal then keeps the triangles' method). The face is then the transfinite (Coons) grid
//! of its four sides (W. J. Gordon, C. A. Hall, *Construction of curvilinear co-ordinate systems
//! and applications to mesh generation*, IJNME 7(4):461–477, 1973;
//! [`crate::quad::transfinite_grid`]), its interior nodes on the face (its exact surface when
//! known).
//!
//! **Submapped.** A planar face whose loops' corners all turn by right angles in one frame (an L,
//! T, C or U in plan, six corners or more, or an outline with right-angled holes) is cut by the
//! lines through its
//! corners into rectangles, each mapped, as submapping does (M. Whiteley, D. White, S. Benzley,
//! T. Blacker, *Two and three-quarter dimensional meshing facilitators*, Engineering with
//! Computers 12:144–154, 1996: corners classed by their angle, the sides running in the i and j
//! directions, virtual edges where the face is cut): a node is put where each line meets the
//! boundary (a virtual vertex, held like a corner), and every boundary segment between such
//! points that spans one interval of the lines takes the largest count of the segments spanning
//! the same interval, as the mapped sides do. The face is then the lattice of the lines and those
//! counts inside its loop: a tensor grid, structured across the whole face.
//!
//! **O-grid.** A planar face with four corners round one hole without corners (a plate with a
//! round hole) is cut from each corner towards the hole's centre into four four-sided blocks,
//! each between a side, the arc of the hole facing it and two cuts: the cuts from convex corners
//! of medial-axis subdivision (Tam and Armstrong, *2D finite element mesh generation by medial
//! axis subdivision*, Advances in Engineering Software 13(5–6):313–324, 1991), as the hex
//! cross-section decomposition cuts round a hole ([`crate::hex`]). A held node goes where each
//! cut meets the hole, each arc takes its side's count (the larger of the two) where it can, every
//! cut the count of its mean length at the element size, and each block is a transfinite grid.
//! Where an arc cannot take its side's count (a flange's bore against its rim), the block steps
//! its count down by the 1:3 edge-refinement template ([`Work::stepped_ring`]; Garimella, IMR 2009;
//! Schneiders 1996), two edges per template, in one or a few concentric transition rows, each a
//! whole circle round the ring, with plain mapped bands between them. A round outline round a round
//! hole (an annulus) is the same ring, its corners and the hole's cut nodes both circles' quarter
//! nodes.
//!
//! **Quarter nodes.** Each circle a ring, band or butterfly uses holds four nodes, decided once
//! for all of them: on the four directions a quarter turn apart in the circle's plane from the
//! world axis least along its normal ([`Work::quarter_frame`]), the node there or its edge split
//! there. Coaxial circles share the directions, so the faces on a set of coaxial circles (a
//! flange's faces, its bore's wall, a hub's end) hold the same four nodes on each circle and their
//! blocks meet node to node.
//!
//! The rings, bands and butterflies hold and split nodes on their loops while they are planned;
//! a plan that does not keep one (each refusal with its reason, [`super::ShellReport::left_out`])
//! is undone and made again without it, so a face left to the free method and its neighbours keep
//! the mesh they had.
//!
//! **Band.** A curved face between two round loops on one axis (a bore's or a boss's wall) is the
//! same ring of four blocks between its rims' quarter nodes, which face each other, so each block
//! runs straight along the wall; the rims take one count where they can, else the blocks step.
//! The cuts across a curved band take the count the face's curvature asks for across it where
//! that is more than the size's (a torus knuckle's minor radius; [`super::directed_length`]),
//! while its rims keep the count round the axis that the hoop's own radius asks for.
//!
//! **Butterfly.** A planar face bounded by one round loop (a disk: a pipe end, a cylinder's cap,
//! a boss's top) is the five-block butterfly of the projection mesher's round sections
//! ([`crate::project::topology::Topology::butterfly`]): its circle's quarter nodes held, a square in the middle with its corners on the lines from the centre to them at
//! [`BUTTERFLY_INSET`] of the way, and four blocks between the square's sides and the arcs, each a
//! transfinite grid; opposite arcs take equal counts, the square's sides theirs.
//!
//! A loop is round when its curves meet smoothly ([`Work::round`]), or, every edge of it held (a
//! sweep's cross-section region, its nodes placed by the caller), when its nodes lie on one
//! circle.
//!
//! Every curve along a mapped or submapped face's sides has its nodes spaced evenly by arc length
//! between the corners and virtual vertices on it. A move that would fold a triangle of a face
//! meshed freely is not made; the triangles of the faces the grids replace do not hold a node
//! back, and a face whose grid then cannot be made is planned again without one.
//! Either grid is built on the side nodes the split gives every face (each triangle edge and its
//! midpoint), so it conforms with its neighbours whichever method they use; a grid whose boundary
//! nodes are not its lattice's, or with a corner that does not turn left about the face normal, is
//! not used, and the face keeps the triangles' method.

use std::collections::{BTreeMap, BTreeSet};

use super::{MAX_SUBPASSES, Place, Work, edge_groups, edge_list, index};
use crate::Result;
use crate::predicates::{Sign, corner_turn_sign};
use crate::quad::transfinite_grid;
use crate::tet::geometry::{AnalyticSurface, closest_on_segment};
use crate::vec3::{add, cross, dist, dot, norm, scale, sub};

type P = [f64; 3];

/// The butterfly's square has its corners at this fraction of the way from the centre to the
/// circle: the projection mesher's butterfly inset (`mesh.hex.project`, `inset`,
/// [`crate::project::topology::Topology::butterfly`]).
pub(super) const BUTTERFLY_INSET: f64 = 0.55;

/// A boundary node is on a lattice line of a submapped face within this fraction of the element
/// size: far below the half spacing at which two lattice lines would be confused, far above the
/// rounding of nodes spaced along a straight side.
const LATTICE_MATCH: f64 = 1e-6; // unit-factors: a fraction of the element size

/// Two components of a unit normal nearer than this are equal: far above the rounding of a circle
/// through a rim's points.
const SAME_COMPONENT: f64 = 1e-6; // unit-factors: a component of a unit vector

/// The axes the unit vector `n` has its least and its largest component along, the first of those
/// that are equal but for rounding: the rims of one band, whose normals differ by that, take the
/// same.
pub(super) fn least_and_most(n: P) -> (usize, usize) {
    let size = n.map(f64::abs);
    let (lo, hi) = size.iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), &c| (lo.min(c), hi.max(c)));
    let first = |near: f64| size.iter().position(|c| (c - near).abs() <= SAME_COMPONENT).unwrap_or(0);
    (first(lo), first(hi))
}

/// The pieces a cut across a curved ring or band is measured in for its curvature count
/// ([`Work::curvature_count`]): a knuckle's arc of up to a quarter turn turns by under 6° in each
/// piece, whose chord is then within 0.1% of its arc.
const CUT_PIECES: usize = 16;

/// A four-sided face: each side runs from one corner to the next with the face on its left
/// (the order of the face's triangles), the first side from the loop's first corner.
pub(super) struct Sided {
    pub face: u32,
    pub sides: [Vec<u32>; 4],
}

impl Sided {
    /// Whether opposite sides have the same number of edges.
    fn balanced(&self) -> bool {
        self.sides[0].len() == self.sides[2].len() && self.sides[1].len() == self.sides[3].len()
    }
}

/// A planar face whose loops' sides all run along two directions at right angles: its loops,
/// frame and lattice lines.
pub(super) struct Rectilinear {
    pub face: u32,
    /// The boundary loops (the outline and any holes) with the face on their left, each from its
    /// first corner.
    cycles: Vec<Vec<u32>>,
    origin: P,
    eu: P,
    ev: P,
    /// The face normal on the triangles' side.
    n: P,
    /// Per loop, its corners' coordinates (u, v), in the loop's order.
    corners: Vec<Vec<(f64, f64)>>,
    /// The lattice lines: the corners' u and v coordinates, ascending, each once.
    us: Vec<f64>,
    vs: Vec<f64>,
    tol: f64,
}

impl Rectilinear {
    fn uv(&self, p: P) -> (f64, f64) {
        let d = sub(p, self.origin);
        (dot(d, self.eu), dot(d, self.ev))
    }

    fn at(&self, u: f64, v: f64) -> P {
        add(self.origin, add(scale(self.eu, u), scale(self.ev, v)))
    }

    /// Whether (u, v) is inside the face: inside its outline and out of its holes (even–odd over
    /// every loop's polygon; never asked on a line).
    fn inside(&self, u: f64, v: f64) -> bool {
        super::blocks::inside(&self.corners, u, v)
    }
}

/// A planar face with four corners round one smooth hole: an O-grid of four mapped blocks, each
/// between a side, the arc of the hole facing it and the two cuts from the side's corners
/// towards the hole's centre.
pub(super) struct Ringed {
    pub face: u32,
    /// The outline's sides, each from its corner to the next (in the loop's order).
    sides: [Vec<u32>; 4],
    /// The hole's arcs: arc `k` (facing side `k`) from the held node on the cut of corner
    /// `k + 1` to that on the cut of corner `k`, in the hole loop's order.
    arcs: [Vec<u32>; 4],
}

/// A planar face bounded by one round loop: a butterfly of five mapped blocks.
pub(super) struct Disked {
    pub face: u32,
    /// The loop's arcs between its four held nodes, each from one to the next in the loop's
    /// order (the face on their left).
    arcs: [Vec<u32>; 4],
    centre: P,
}

impl Disked {
    /// Whether opposite arcs have the same number of edges, as the square's sides need.
    fn balanced(&self) -> bool {
        self.arcs[0].len() == self.arcs[2].len() && self.arcs[1].len() == self.arcs[3].len()
    }
}

/// The working mesh's state the ring and butterfly planning changes, to undo it.
struct Snapshot {
    points: Vec<P>,
    place: Vec<Place>,
    tris: Vec<[u32; 3]>,
    face: Vec<u32>,
    corner_curves: BTreeMap<u32, Vec<u32>>,
    curve_of: BTreeMap<(u32, u32), u32>,
    report: super::ShellReport,
}

impl Snapshot {
    fn of(w: &Work) -> Self {
        Snapshot {
            points: w.points.clone(),
            place: w.place.clone(),
            tris: w.tris.clone(),
            face: w.face.clone(),
            corner_curves: w.corner_curves.clone(),
            curve_of: w.curve_of.clone(),
            report: w.report.clone(),
        }
    }

    fn restore(&self, w: &mut Work) {
        w.points.clone_from(&self.points);
        w.place.clone_from(&self.place);
        w.tris.clone_from(&self.tris);
        w.face.clone_from(&self.face);
        w.corner_curves.clone_from(&self.corner_curves);
        w.curve_of.clone_from(&self.curve_of);
        w.report = self.report.clone();
    }
}

/// The faces [`Work::plan_faces`] meshes as grids.
pub(super) struct Plans {
    pub sided: Vec<Sided>,
    pub rects: Vec<Rectilinear>,
    pub rings: Vec<Ringed>,
    pub disks: Vec<Disked>,
}

/// The index of the line of `ls` within `tol` of `x`.
fn line_of(ls: &[f64], x: f64, tol: f64) -> Option<usize> {
    let i = ls.partition_point(|&l| l < x - tol);
    ls.get(i).filter(|&&l| (l - x).abs() <= tol).map(|_| i)
}

/// How many times a band thins its count by three from its longer rim to its shorter, `ratio` times
/// shorter: none up to [`STEEP_BAND`].
fn thirds(ratio: f64) -> u32 {
    if ratio > STEEP_BAND && ratio.is_finite() { (libm::log(ratio) / libm::log(3.0)).floor().clamp(1.0, 8.0) as u32 } else { 0 }
}

/// A band whose rims' lengths are more than this apart thins its count on the way. At its best one count, the geometric
/// mean of the two rims' own, the elements are the square root of the ratio times as wide as the size at one rim and as narrow
/// at the other: at 4, twice and half, where splitting an element in two, or joining two, gives the size itself.
pub const STEEP_BAND: f64 = 4.0;

/// The cosine of the most a side of a four-sided block of a curved face may turn at a node: 60°.
const SIDE_TURN: f64 = 0.5;

/// `count` equal steps from 0 to 1.
fn even(count: usize) -> Vec<f64> {
    (0..=count).map(|j| j as f64 / count.max(1) as f64).collect()
}

/// How far, in degrees round the hole, a node other faces hold on it may be from an O-grid's cut and
/// still be its end: a sixth of a quarter, so no arc is over twice as long as another.
const CUT_TURN: f64 = 15.0;

/// The longest an element of an O-grid may be along its cuts for its width across them: the aspect
/// ratio of 4 to which a quadrilateral is acceptable (Robinson, *CRE method of element
/// testing and the Jacobian shape parameters*, Engineering Computations 4(2):113–118, 1987).
const LONGEST: f64 = 4.0; // a ratio of lengths

/// The steps from 0 to 1 along a cut of `length` from elements `outer` wide to ones `inner` wide,
/// the width changing evenly: each `size` long, or [`LONGEST`] times its width where that is less
/// (evenly spaced where that is more steps than a grid may have nodes; `None` where the even steps
/// are too).
fn graded(length: f64, size: f64, outer: f64, inner: f64) -> Option<Vec<f64>> {
    let long = |t: f64| (LONGEST * (outer + t * (inner - outer))).min(size);
    let count = ((length / size).round() as usize).max(1);
    if count > crate::quad::MAX_GRID_NODES {
        return None;
    }
    if !(inner > 0.0 && outer > 0.0) || long(0.0).min(long(1.0)) >= size {
        return Some(even(count));
    }
    // The elements up to each of many even points of the cut (the midpoint rule), then the points a
    // whole share of them apart.
    const POINTS: usize = 256;
    let mut upto = vec![0.0];
    for i in 0..POINTS {
        let t = (i as f64 + 0.5) / POINTS as f64;
        upto.push(upto.last().copied().unwrap_or(0.0) + length / POINTS as f64 / long(t));
    }
    let total = upto.last().copied().unwrap_or(0.0);
    if !(total < crate::quad::MAX_GRID_NODES as f64) {
        return Some(even(count));
    }
    let count = (total.round() as usize).max(1);
    let at = |x: f64| {
        let k = upto.partition_point(|&u| u < x).clamp(1, POINTS);
        let (a, b) = (upto.get(k - 1).copied().unwrap_or(0.0), upto.get(k).copied().unwrap_or(total));
        (k as f64 - 1.0 + if b > a { (x - a) / (b - a) } else { 0.0 }) / POINTS as f64
    };
    Some((0..=count).map(|j| if j == count { 1.0 } else { at(total * j as f64 / count as f64) }).collect())
}

/// The arc length along the polyline `poly` (cumulative lengths `along`) of the foot of `p` on
/// its nearest segment.
fn curve_arc(poly: &[P], along: &[f64], p: P) -> f64 {
    let mut best = (f64::INFINITY, 0.0);
    for (k, w) in poly.windows(2).enumerate() {
        let q = closest_on_segment(p, w[0], w[1]);
        let d = dist(p, q);
        if d < best.0 {
            best = (d, along.get(k).copied().unwrap_or(0.0) + dist(w[0], q));
        }
    }
    best.1
}

/// A mapped grid's quadrilaterals, each with the curve of its element edges 1–4 on the face's
/// boundary (`None` inside the face or on no known curve).
pub(super) type Grid = Vec<([u32; 4], [Option<u32>; 4])>;

impl Work<'_> {
    /// The triangles of each face (of `only`, when given), by face number.
    fn face_triangles(&self, only: Option<&BTreeSet<u32>>) -> BTreeMap<u32, Vec<usize>> {
        let mut by_face: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for (t, &f) in self.face.iter().enumerate() {
            if only.is_none_or(|o| o.contains(&f)) {
                by_face.entry(f).or_default().push(t);
            }
        }
        by_face
    }

    /// The four-sided faces (of `only`, when given), by face number.
    fn four_sided(&self, cos_corner: f64, only: Option<&BTreeSet<u32>>) -> Vec<Sided> {
        self.face_triangles(only).into_iter().filter_map(|(f, tris)| self.sided(f, &tris, cos_corner)).collect()
    }

    /// The boundary loops of the triangles `tris` of one face, with the face on their left, when
    /// they form a disk with holes (one loop per hole besides the outline) and no curve runs
    /// inside them.
    fn boundary_loops(&self, tris: &[usize]) -> Option<Vec<Vec<u32>>> {
        // Each edge of the face's triangles: its uses and its direction in the last one.
        let mut uses: BTreeMap<(u32, u32), (usize, (u32, u32))> = BTreeMap::new();
        let mut vertices: BTreeSet<u32> = BTreeSet::new();
        for &t in tris {
            let tri = self.tris.get(t)?;
            for k in 0..3 {
                let (u, v) = (tri[k], tri[(k + 1) % 3]);
                vertices.insert(u);
                let e = uses.entry((u.min(v), u.max(v))).or_insert((0, (u, v)));
                e.0 += 1;
                e.1 = (u, v);
            }
        }
        if uses.values().any(|e| e.0 > 2) {
            return None;
        }
        let mut next: BTreeMap<u32, u32> = BTreeMap::new();
        for &(n, (u, v)) in uses.values() {
            if n == 1 && next.insert(u, v).is_some() {
                return None;
            }
        }
        // The loops, each from its smallest vertex.
        let mut loops: Vec<Vec<u32>> = Vec::new();
        let mut seen: BTreeSet<u32> = BTreeSet::new();
        for &start in next.keys() {
            if seen.contains(&start) {
                continue;
            }
            let mut cycle = vec![start];
            seen.insert(start);
            let mut v = start;
            for _ in 0..next.len() {
                v = *next.get(&v)?;
                if v == start {
                    break;
                }
                if !seen.insert(v) {
                    return None;
                }
                cycle.push(v);
            }
            if v != start {
                return None;
            }
            loops.push(cycle);
        }
        // A curve inside the face (a free edge imprinted on it, which another face stands on)
        // has its nodes on no loop: a grid over the loops would drop it.
        let on_loops: BTreeSet<u32> = loops.iter().flatten().copied().collect();
        if vertices.iter().any(|v| !matches!(self.place_of(*v), Place::Face(_)) && !on_loops.contains(v)) {
            return None;
        }
        // A disk with a hole per loop past the first: Euler characteristic 2 − loops.
        (vertices.len() + tris.len() + loops.len() == uses.len() + 2).then_some(loops)
    }

    /// The first point of curve `c`'s polyline strictly between `from` and `to` along it (the
    /// way from `from` to `to` is the shorter round a closed curve), else `to`: the direction a
    /// curve leaves a corner, on its own geometry. `None` for no such curve.
    pub(super) fn next_towards(&self, c: u32, from: P, to: P) -> Option<P> {
        let curve = self.curves.get(c as usize)?;
        let mut poly = curve.points.clone();
        let ring = curve.closed || (poly.len() > 2 && poly.first() == poly.last());
        if curve.closed
            && let Some(&p0) = poly.first()
        {
            poly.push(p0);
        }
        let mut along = vec![0.0];
        for w in poly.windows(2) {
            along.push(along.last().copied().unwrap_or(0.0) + dist(w[0], w[1]));
        }
        let total = along.last().copied().unwrap_or(0.0);
        let (s0, s1) = (curve_arc(&poly, &along, from), curve_arc(&poly, &along, to));
        let forward = if ring { (s1 - s0).rem_euclid(total) <= 0.5 * total } else { s1 >= s0 };
        let span = if ring { if forward { (s1 - s0).rem_euclid(total) } else { (s0 - s1).rem_euclid(total) } } else { (s1 - s0).abs() };
        let tol = LATTICE_MATCH * self.size;
        let ahead = |s: f64| {
            let d = if forward { s - s0 } else { s0 - s };
            if ring { d.rem_euclid(total) } else { d }
        };
        let best =
            poly.iter().zip(&along).map(|(&p, &s)| (ahead(s), p)).filter(|&(d, _)| d > tol && d < span - tol).min_by(|x, y| x.0.total_cmp(&y.0));
        Some(best.map_or(to, |b| b.1))
    }

    /// The direction curve edge `v`–`q` leaves `v` in, on its curve: the three-point one-sided
    /// difference over the curve's next two polyline points towards `q` (exact on a parabola;
    /// Fornberg, *Generation of finite difference formulas on arbitrarily spaced grids*, Math.
    /// Comp. 51:699–706, 1988), so a coarse arc's chord does not read as a turn. Off a curve, the
    /// edge itself.
    pub(super) fn leaves(&self, v: u32, q: u32) -> P {
        let (pv, pq) = (self.pt(v), self.pt(q));
        let Some(c) = self.edge_curve(v, q) else { return sub(pq, pv) };
        let p1 = self.next_towards(c, pv, pq).unwrap_or(pq);
        let p2 = self.next_towards(c, p1, pq).unwrap_or(pq);
        let (a, b) = (dist(p1, pv), dist(p2, p1));
        if b == 0.0 || a == 0.0 {
            return sub(p1, pv);
        }
        let (w0, w1, w2) = (-(2.0 * a + b) / (a * (a + b)), (a + b) / (a * b), -a / (b * (a + b)));
        add(add(scale(pv, w0), scale(p1, w1)), scale(p2, w2))
    }

    /// Whether an element corner at `v` on the edges to `prev` and `next` sits on two boundary
    /// edges where the boundary turns by under the 20° rule ([`super::POOR_ANGLE`]): inside a
    /// curve, or at a corner node its curves leave nearly straight. Such an element is straight
    /// at `v` once its edges are curved (Dey, O'Bara and Shephard, *Towards curvilinear meshing in
    /// 3D: the case of quadratic simplices*, CAD 33(3):199–209, 2001).
    pub(super) fn flat_ear(&self, prev: u32, v: u32, next: u32, curve_of: &BTreeMap<(u32, u32), Option<u32>>) -> bool {
        let on = |a: u32, b: u32| curve_of.contains_key(&(a.min(b), a.max(b)));
        on(prev, v)
            && on(v, next)
            && (matches!(self.place_of(v), Place::Curve(_))
                || 180.0 - crate::vec3::angle_deg(self.leaves(v, prev), self.leaves(v, next)) < super::POOR_ANGLE)
    }

    /// The positions in `cycle` of its corners: corner vertices where the loop turns by more
    /// than the corner angle (its cosine `cos_corner`).
    fn turning(&self, cycle: &[u32], cos_corner: f64) -> Vec<usize> {
        let n = cycle.len();
        (0..n)
            .filter(|&i| {
                let (a, p, b) = (cycle[(i + n - 1) % n], cycle[i], cycle[(i + 1) % n]);
                // Measured along the curves: a held curve's geometry, not its coarse chord.
                let towards = |q: u32| self.edge_curve(p, q).and_then(|c| self.next_towards(c, self.pt(p), self.pt(q))).unwrap_or(self.pt(q));
                let (ta, tb) = (towards(a), towards(b));
                let (d1, d2) = (sub(self.pt(p), ta), sub(tb, self.pt(p)));
                let l = norm(d1) * norm(d2);
                self.place_of(p) == Place::Corner && !(l > 0.0 && dot(d1, d2) >= cos_corner * l)
            })
            .collect()
    }

    /// Face `f` (its triangles `tris`) as a [`Sided`], when it is a disk with four corners.
    fn sided(&self, f: u32, tris: &[usize], cos_corner: f64) -> Option<Sided> {
        let loops = self.boundary_loops(tris)?;
        let [cycle] = loops.as_slice() else { return None };
        let n = cycle.len();
        let mut corners = self.turning(cycle, cos_corner);
        if corners.len() > 4 && !matches!(self.target.analytic(f), Some(AnalyticSurface::Plane { .. })) {
            // A block beside a rounded corner of a rim ([`super::revolved`]): its side runs on past
            // the end of a line there, turning by about half a right angle.
            let square = self.turning(cycle, SIDE_TURN);
            corners.retain(|c| square.contains(c));
        }
        let [c0, c1, c2, c3] = corners.as_slice() else { return None };
        let side = |from: usize, to: usize| -> Vec<u32> {
            let len = (to + n - from) % n;
            (0..=len).map(|k| cycle[(from + k) % n]).collect()
        };
        Some(Sided { face: f, sides: [side(*c0, *c1), side(*c1, *c2), side(*c2, *c3), side(*c3, *c0)] })
    }

    /// Face `f` (its triangles `tris`) as a [`Rectilinear`], when it is planar and every loop
    /// of it (four corners or more each) has its sides along two directions at right angles:
    /// one loop of six corners or more, or an outline with holes.
    pub(super) fn rectilinear(&self, f: u32, tris: &[usize], cos_corner: f64) -> Option<Rectilinear> {
        if !matches!(self.target.analytic(f), Some(AnalyticSurface::Plane { .. })) {
            return None;
        }
        let loops = self.boundary_loops(tris)?;
        let turning: Vec<Vec<usize>> = loops.iter().map(|c| self.turning(c, cos_corner)).collect();
        if turning.iter().any(|t| t.len() < 4) || (loops.len() == 1 && turning.iter().all(|t| t.len() < 6)) {
            return None;
        }
        let normal = tris.iter().filter_map(|&t| self.tris.get(t)).fold([0.0; 3], |s, t| add(s, self.tri_normal(t)));
        let tol = LATTICE_MATCH * self.size;
        let positions: Vec<Vec<P>> = loops.iter().map(|c| c.iter().map(|&v| self.pt(v)).collect()).collect();
        let axes = super::blocks::axes(&positions, &turning, normal, tol)?;
        let mut r = Rectilinear {
            face: f,
            cycles: Vec::new(),
            origin: axes.origin,
            eu: axes.eu,
            ev: axes.ev,
            n: axes.n,
            corners: axes.corners,
            us: Vec::new(),
            vs: Vec::new(),
            tol,
        };
        for (cycle, turns) in loops.iter().zip(&turning) {
            let first = *turns.first()?;
            r.cycles.push(cycle.get(first..).into_iter().flatten().chain(cycle.get(..first).into_iter().flatten()).copied().collect());
        }
        // Lattice lines through the corners, and through every other node held on the loops
        // (where a curve of a neighbouring face meets a side: the end of a cut that splits the
        // face beside it), which submapping takes as a vertex of its side.
        let held: Vec<(f64, f64)> = r.cycles.iter().flatten().filter(|&&v| self.place_of(v) == Place::Corner).map(|&v| r.uv(self.pt(v))).collect();
        r.us = super::blocks::lines(r.corners.iter().flatten().chain(&held).map(|c| c.0).collect(), tol);
        r.vs = super::blocks::lines(r.corners.iter().flatten().chain(&held).map(|c| c.1).collect(), tol);
        Some(r)
    }

    /// The rectilinear faces of `only` (else of every face but `not`).
    fn rectilinear_faces(&self, cos_corner: f64, only: Option<&BTreeSet<u32>>, not: &BTreeSet<u32>) -> Vec<Rectilinear> {
        self.face_triangles(only)
            .into_iter()
            .filter(|(f, _)| !not.contains(f))
            .filter_map(|(f, tris)| self.rectilinear(f, &tris, cos_corner))
            .collect()
    }

    /// The boundary segments of `r`: the runs of its loop between corners and nodes on a lattice
    /// line across their side, each with whether it runs along u and the interval it spans;
    /// `None` when one spans other than one interval.
    fn segments(&self, r: &Rectilinear) -> Option<Vec<(bool, usize, Vec<u32>)>> {
        // Breaks: the corners, and the nodes on a lattice line across the side they are on.
        let mut out = Vec::new();
        for cycle in &r.cycles {
            let n = cycle.len();
            let mut run: Vec<u32> = Vec::new();
            let mut axis: Option<bool> = None;
            for i in 0..=n {
                let v = *cycle.get(i % n)?;
                let (pu, pv) = r.uv(self.pt(v));
                if let Some(&last) = run.last() {
                    let (_, lv) = r.uv(self.pt(last));
                    let along_u = (pv - lv).abs() <= r.tol;
                    if axis.is_some_and(|a| a != along_u) {
                        return None;
                    }
                    axis = Some(along_u);
                    run.push(v);
                    let on_line = if along_u { line_of(&r.us, pu, r.tol) } else { line_of(&r.vs, pv, r.tol) };
                    if on_line.is_some() {
                        // The interval the run spans: between two consecutive lines.
                        let (Some(&a), Some(&b)) = (run.first(), run.last()) else { return None };
                        let (a, b) = (r.uv(self.pt(a)), r.uv(self.pt(b)));
                        let (x0, x1, ls) = if along_u { (a.0, b.0, &r.us) } else { (a.1, b.1, &r.vs) };
                        let (lo, hi) = (line_of(ls, x0.min(x1), r.tol)?, line_of(ls, x0.max(x1), r.tol)?);
                        if hi != lo + 1 {
                            return None;
                        }
                        out.push((along_u, lo, std::mem::take(&mut run)));
                        run.push(v);
                        axis = None;
                    }
                } else {
                    run.push(v);
                }
            }
        }
        Some(out)
    }

    /// Put a held node where each lattice line of `r` crosses a side of it: an existing node
    /// there, else the side's edge split at that point. `false` where a split would fold a
    /// triangle.
    fn add_virtual(&mut self, r: &Rectilinear) -> Result<bool> {
        for cycle in &r.cycles {
            let n = cycle.len();
            for i in 0..n {
                let (Some(&a), Some(&b)) = (cycle.get(i), cycle.get((i + 1) % n)) else { continue };
                let (pa, pb) = (self.pt(a), self.pt(b));
                let ((ua, va), (ub, vb)) = (r.uv(pa), r.uv(pb));
                let along_u = (vb - va).abs() <= r.tol;
                let (x0, x1, ls) = if along_u { (ua, ub, &r.us) } else { (va, vb, &r.vs) };
                // The lines crossing the edge, from `a` on, each split off in turn.
                let mut ts: Vec<f64> =
                    ls.iter().filter(|&&l| l > x0.min(x1) + r.tol && l < x0.max(x1) - r.tol).map(|&l| (l - x0) / (x1 - x0)).collect();
                ts.sort_by(f64::total_cmp);
                let mut from = a;
                for t in ts {
                    match self.split_at(from, b, add(pa, scale(sub(pb, pa), t)))? {
                        Some(mv) => from = mv,
                        None => return Ok(false),
                    }
                }
                for v in [a, b] {
                    let (u, w) = r.uv(self.pt(v));
                    let x = if along_u { u } else { w };
                    if line_of(ls, x, r.tol).is_some() {
                        self.hold(v);
                    }
                }
            }
        }
        Ok(true)
    }

    /// Hold curve node `v` like a corner, ending its curve's runs there.
    fn hold(&mut self, v: u32) {
        if let Place::Curve(c) = self.place_of(v) {
            if let Some(p) = self.place.get_mut(v as usize) {
                *p = Place::Corner;
            }
            let list = self.corner_curves.entry(v).or_default();
            if !list.contains(&c) {
                list.push(c);
                list.sort_unstable();
            }
        }
    }

    /// Split the triangles on edge `a`–`b` at `p` (on the edge) through a new held node, which
    /// it returns; `None` when a half would fold or lose its area.
    fn split_at(&mut self, a: u32, b: u32, p: P) -> Result<Option<u32>> {
        if self.held.contains_key(&(a.min(b), a.max(b))) {
            return Ok(None);
        }
        let on: Vec<usize> = self.tris.iter().enumerate().filter(|(_, t)| t.contains(&a) && t.contains(&b)).map(|(t, _)| t).collect();
        if on.is_empty() || !on.iter().all(|&t| self.tris.get(t).is_some_and(|tri| self.splits_cleanly(tri, a, b, p))) {
            return Ok(None);
        }
        if self.tris.len() + on.len() > self.max_elements {
            return Err(crate::Error::Limit(format!("refining reached the {} elements allowed: mesh coarser or allow more", self.max_elements)));
        }
        let curve = self.edge_curve(a, b);
        let mv = index(self.points.len())?;
        self.points.push(p);
        self.place.push(curve.map_or(Place::Corner, Place::Curve));
        self.split_curve_edge(a, b, mv);
        self.hold(mv);
        for t in on {
            let Some(tri) = self.tris.get(t).copied() else { continue };
            let Some(k) = (0..3).find(|&k| {
                let (u, v) = (tri[k], tri[(k + 1) % 3]);
                (u == a && v == b) || (u == b && v == a)
            }) else {
                continue;
            };
            let (u, v, x) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
            let f = self.face.get(t).copied().unwrap_or(0);
            if let Some(slot) = self.tris.get_mut(t) {
                *slot = [u, mv, x];
            }
            self.tris.push([mv, v, x]);
            self.face.push(f);
        }
        self.report.splits += 1;
        Ok(Some(mv))
    }

    /// The faces to map and to submap, their sides' counts made equal and their curves' nodes
    /// spaced evenly.
    ///
    /// The counts are assigned first ([`Work::assign_counts`]), then the runs split to them.
    pub(super) fn plan_faces(&mut self, corner_angle: f64) -> Result<Plans> {
        let cos_corner = libm::cos(corner_angle.to_radians());
        self.find_round_faces(cos_corner);
        let mut sided = self.four_sided(cos_corner, None);
        let mapped: BTreeSet<u32> = sided.iter().map(|s| s.face).collect();
        // Virtual vertices where the lattice lines meet the boundary, one face at a time. A node
        // held for one face's lattice on a side it shares draws a line across the face beside it
        // too, so the faces are taken again until none holds a new node.
        let mut submapped: BTreeSet<u32> = BTreeSet::new();
        let mut failed: BTreeSet<u32> = BTreeSet::new();
        let held = |w: &Self| w.place.iter().filter(|p| **p == Place::Corner).count();
        for _ in 0..MAX_SUBPASSES {
            let before = held(self);
            for r in self.rectilinear_faces(cos_corner, None, &mapped) {
                if failed.contains(&r.face) {
                    continue;
                }
                let Some(r) =
                    self.face_triangles(Some(&BTreeSet::from([r.face]))).remove(&r.face).and_then(|t| self.rectilinear(r.face, &t, cos_corner))
                else {
                    continue;
                };
                if self.add_virtual(&r)? {
                    submapped.insert(r.face);
                } else {
                    submapped.remove(&r.face);
                    failed.insert(r.face);
                }
            }
            if held(self) == before {
                break;
            }
        }
        // The rings and butterflies hold and split nodes on their loops; a plan that does not
        // keep one undoes all of that and is made again without it, so a face left to the free
        // method (and the faces beside it) keeps the mesh it had.
        let before = Snapshot::of(self);
        let mut left_out: BTreeMap<u32, &'static str> = BTreeMap::new();
        let faces = self.face.iter().collect::<BTreeSet<_>>().len();
        for _ in 0..=faces {
            let (plans, failed) = self.plan_grids(cos_corner, sided, &mapped, &submapped, &left_out)?;
            if failed.is_empty() {
                self.report.left_out = left_out.into_iter().map(|(f, why)| (f, why.to_string())).collect();
                return Ok(plans);
            }
            before.restore(self);
            left_out.extend(failed);
            sided = self.four_sided(cos_corner, Some(&mapped));
        }
        Err(crate::Error::Failed("the grid plan left out every ring and butterfly and still did not settle".into()))
    }

    /// The rings, bands and butterflies of the faces not `left_out`, the counts of every grid
    /// assigned and their runs split to them, and the curves along them spaced: the plans, and
    /// the ring, band and butterfly faces not kept, each with why (none when the plans stand).
    fn plan_grids(
        &mut self,
        cos_corner: f64,
        mut sided: Vec<Sided>,
        mapped: &BTreeSet<u32>,
        submapped: &BTreeSet<u32>,
        left_out: &BTreeMap<u32, &'static str>,
    ) -> Result<(Plans, BTreeMap<u32, &'static str>)> {
        let round = self.round.clone();
        let taken = |f: &u32| mapped.contains(f) || submapped.contains(f) || left_out.contains_key(f) || round.contains(f);
        let mut failed: BTreeMap<u32, &'static str> = BTreeMap::new();
        // Held nodes where the cuts of an O-grid meet its hole.
        let mut ringed: BTreeSet<u32> = BTreeSet::new();
        for (f, tris) in self.face_triangles(None) {
            if taken(&f) || self.annulus_loops(f, &tris, cos_corner).is_none() {
                continue;
            }
            if self.ring_virtual(f, cos_corner)? {
                ringed.insert(f);
            } else {
                failed.insert(f, "an O-grid's cut nodes could not be held on its loops");
            }
        }
        // Bands between two round rims: their quarter nodes, the same on a rim a ring shares.
        for (f, tris) in self.face_triangles(None) {
            if taken(&f) || ringed.contains(&f) || failed.contains_key(&f) || self.band_parts(f, &tris, cos_corner).is_none() {
                continue;
            }
            if self.band_virtual(f, cos_corner)? {
                ringed.insert(f);
            } else {
                failed.insert(f, "a band's quarter nodes could not be held on its rims");
            }
        }
        // The quarter nodes round a disk.
        let mut disked: BTreeSet<u32> = BTreeSet::new();
        for (f, tris) in self.face_triangles(None) {
            if taken(&f) || ringed.contains(&f) || failed.contains_key(&f) {
                continue;
            }
            let Some(cycle) = self.disk_loop(f, &tris, cos_corner) else { continue };
            if self.hold_quarters(&cycle)?
                && self.face_triangles(Some(&BTreeSet::from([f]))).remove(&f).is_some_and(|t| self.disk_parts(f, &t, cos_corner).is_some())
            {
                disked.insert(f);
            } else {
                failed.insert(f, "a butterfly's quarter nodes could not be held on its loop");
            }
        }
        if !failed.is_empty() {
            return Ok((Plans { sided, rects: Vec::new(), rings: Vec::new(), disks: Vec::new() }, failed));
        }
        if !submapped.is_empty() || !ringed.is_empty() || !disked.is_empty() {
            sided = self.four_sided(cos_corner, Some(mapped));
        }
        let mut rects = self.rectilinear_faces(cos_corner, Some(submapped), mapped);
        // A mapped or submapped face left out is meshed freely, as a ring left out is.
        sided.retain(|s| !left_out.contains_key(&s.face));
        rects.retain(|r| !left_out.contains_key(&r.face));
        let mut rings = self.ringed_faces(cos_corner, &ringed);
        let mut disks = self.disked_faces(cos_corner, &disked);
        let (dropped, targets) = self.assign_counts(&sided, &rects, &rings, &disks);
        for f in ringed.iter().chain(&disked) {
            if !rings.iter().any(|r| r.face == *f) && !disks.iter().any(|d| d.face == *f) {
                failed.insert(*f, "its held nodes did not make the grid's sides");
            } else if dropped.contains(f) {
                failed.insert(*f, "the interval assignment could not give its counts");
            }
        }
        if !failed.is_empty() {
            return Ok((Plans { sided, rects, rings, disks }, failed));
        }
        sided.retain(|s| !dropped.contains(&s.face));
        rects.retain(|r| !dropped.contains(&r.face));
        // Split each run to its count: its longest edges first, as many as it lacks.
        for _ in 0..MAX_SUBPASSES {
            let mut wanted: BTreeSet<(u32, u32)> = BTreeSet::new();
            for (key, nodes) in self.runs_of(&self.grid_chains(&sided, &rects, &rings, &disks)) {
                let lack = targets.get(&key).map_or(0, |&t| t.saturating_sub(nodes.len().saturating_sub(1)));
                let mut edges: Vec<(f64, u32, u32)> =
                    nodes.windows(2).map(|w| (dist(self.pt(w[0]), self.pt(w[1])), w[0].min(w[1]), w[0].max(w[1]))).collect();
                edges.sort_by(|x, y| y.0.total_cmp(&x.0).then((x.1, x.2).cmp(&(y.1, y.2))));
                wanted.extend(edges.into_iter().take(lack).map(|e| (e.1, e.2)));
            }
            if wanted.is_empty() {
                break;
            }
            let edges = edge_list(&self.tris);
            let picked: Vec<(u32, u32, std::ops::Range<usize>)> =
                edge_groups(&edges).into_iter().filter(|(a, b, _)| wanted.contains(&(*a, *b))).collect();
            self.split_apart(&edges, picked.into_iter())?;
            sided = self.four_sided(cos_corner, Some(mapped));
            rects = self.rectilinear_faces(cos_corner, Some(submapped), mapped);
            rings = self.ringed_faces(cos_corner, &ringed);
            disks = self.disked_faces(cos_corner, &disked);
            sided.retain(|s| !dropped.contains(&s.face) && !left_out.contains_key(&s.face));
            rects.retain(|r| !dropped.contains(&r.face) && !left_out.contains_key(&r.face));
        }
        // A ring or butterfly whose counts did not come out as it needs is not kept: opposite
        // arcs of a butterfly equal; each block of a ring of unsplit elements (whose edges are
        // the chains') stepping by an even count, two edges per template.
        for f in &ringed {
            if !rings.iter().any(|r| r.face == *f) {
                failed.insert(*f, "its ring did not survive the splits to its counts");
            }
        }
        for f in &disked {
            if !disks.iter().any(|d| d.face == *f && d.balanced()) {
                failed.insert(*f, "its butterfly's opposite arcs did not come out equal");
            }
        }
        if !self.halve {
            for r in &rings {
                if r.sides.iter().zip(&r.arcs).any(|(a, b)| (a.len() + b.len()) % 2 != 0) {
                    failed.insert(r.face, "a block of its unsplit ring steps by an odd count");
                }
            }
        }
        if !failed.is_empty() {
            return Ok((Plans { sided, rects, rings, disks }, failed));
        }
        sided.retain(Sided::balanced);
        // Every interval's segments of the same count.
        rects.retain(|r| {
            self.interval_groups(r).is_some_and(|groups| groups.iter().all(|g| g.iter().all(|seg| seg.len() == g.first().map_or(0, Vec::len))))
        });
        let chains = self.grid_chains(&sided, &rects, &rings, &disks);
        let grids: BTreeSet<u32> = sided
            .iter()
            .map(|s| s.face)
            .chain(rects.iter().map(|r| r.face))
            .chain(rings.iter().map(|r| r.face))
            .chain(disks.iter().map(|d| d.face))
            .collect();
        self.space_curves(&chains, &grids);
        // A ring, band or butterfly is kept only when its grid is valid and the elements of the
        // free faces beside it, on the nodes it held, split and spaced, are too: each grid built
        // on a trial copy and dropped again, so the planning decides what the meshing will do.
        let edges = edge_list(&self.tris);
        let curve_of = self.curve_edge_map(&edges, &edge_groups(&edges));
        let trial = Snapshot::of(self);
        let mut mids: BTreeMap<(u32, u32), u32> = BTreeMap::new();
        // Its own elements keep the 20° rule (Remacle et al.'s, as the free faces beside it do).
        const POOR_GRID: &str = "an element of its grid would have a corner within 20 degrees of 0 or 180";
        let poor = |w: &Self, g: &Grid| g.iter().any(|(q, _)| crate::quality::shape::quad_eta(q.map(|v| w.pt(v))) < 2.0 * super::POOR_ANGLE / 180.0);
        // In the meshing's order (mapped, submapped, rings, butterflies): the mid nodes are shared.
        // A face without a grid here goes back to its triangles, which the spacing did not keep
        // from folding: it is planned again without one, and they are kept then.
        const TURNED: &str = "its grid would turn a corner over";
        for s in &sided {
            match self.mapped_grid(s, &curve_of, &mut mids)? {
                None => {
                    failed.insert(s.face, TURNED);
                }
                Some(g) if poor(self, &g) => {
                    failed.insert(s.face, POOR_GRID);
                }
                Some(_) => {}
            }
        }
        for r in &rects {
            match self.submapped_grid(r, &curve_of, &mut mids)? {
                None => {
                    failed.insert(r.face, TURNED);
                }
                Some(g) if poor(self, &g) => {
                    failed.insert(r.face, POOR_GRID);
                }
                Some(_) => {}
            }
        }
        for r in &rings {
            match self.ring_grid(r, &curve_of, &mut mids)? {
                None => {
                    failed.insert(r.face, TURNED);
                }
                Some(g) if poor(self, &g) => {
                    failed.insert(r.face, POOR_GRID);
                }
                Some(_) => {}
            }
        }
        for d in &disks {
            match self.disk_grid(d, &curve_of, &mut mids)? {
                None => {
                    failed.insert(d.face, TURNED);
                }
                Some(g) if poor(self, &g) => {
                    failed.insert(d.face, POOR_GRID);
                }
                Some(_) => {}
            }
        }
        trial.restore(self);
        // The ring, band and butterfly faces each node of their loops belongs to.
        let mut owners: BTreeMap<u32, BTreeSet<u32>> = BTreeMap::new();
        for (face, chain) in rings
            .iter()
            .flat_map(|r| r.sides.iter().chain(&r.arcs).map(move |c| (r.face, c)))
            .chain(disks.iter().flat_map(|d| d.arcs.iter().map(move |c| (d.face, c))))
        {
            for &v in chain {
                owners.entry(v).or_default().insert(face);
            }
        }
        let tapering = &self.tapering;
        for (t, tri) in self.tris.iter().enumerate() {
            let Some(&f) = self.face.get(t) else { continue };
            if grids.contains(&f) || (self.round_faces.lays_fields() && self.round.contains(&f)) {
                continue;
            }
            let mut near: BTreeSet<u32> = tri.iter().filter_map(|v| owners.get(v)).flatten().copied().collect();
            if near.is_empty() {
                continue;
            }
            let why = if !self.element_valid(tri, f, &curve_of)? {
                Some(
                    "an element of the free face beside it would turn over (a grid it could be if that face's paving were made again round \
                     its nodes)",
                )
            } else if self.element_poor(tri, f, &curve_of) {
                // One poor triangle beside a round face is worth its radii.
                near.retain(|g| !tapering.contains(g));
                Some(
                    "an element of the free face beside it would have a corner within 20 degrees of 0 or 180 (a grid it could be if that \
                     face's paving were made again round its nodes)",
                )
            } else {
                None
            };
            if let Some(why) = why {
                for g in near {
                    failed.entry(g).or_insert(why);
                }
            }
        }
        if !failed.is_empty() {
            return Ok((Plans { sided, rects, rings, disks }, failed));
        }
        Ok((Plans { sided, rects, rings, disks }, BTreeMap::new()))
    }

    /// Every chain the grids balance: the sides of the four-sided faces, the segments of the
    /// submapped ones, the sides and arcs of the O-grids and the arcs of the butterflies.
    fn grid_chains(&self, sided: &[Sided], rects: &[Rectilinear], rings: &[Ringed], disks: &[Disked]) -> Vec<Vec<u32>> {
        let mut chains: Vec<Vec<u32>> = sided.iter().flat_map(|s| s.sides.iter().cloned()).collect();
        chains.extend(rects.iter().filter_map(|r| self.segments(r)).flatten().map(|(_, _, seg)| seg));
        chains.extend(rings.iter().flat_map(|r| r.sides.iter().chain(&r.arcs).cloned()));
        chains.extend(disks.iter().flat_map(|d| d.arcs.iter().cloned()));
        chains
    }

    /// The runs of `chains`: the stretches of one curve between nodes held fixed (corners), by
    /// their ends and curve, each with its nodes. Splitting adds no corner, so a run keeps its
    /// key while it is split.
    fn runs_of(&self, chains: &[Vec<u32>]) -> BTreeMap<(u32, u32, u32), Vec<u32>> {
        let mut out = BTreeMap::new();
        for chain in chains {
            for (key, nodes) in self.chain_runs(chain) {
                out.entry(key).or_insert(nodes);
            }
        }
        out
    }

    /// The runs of `chain` in its order; a stretch on no known curve is left out.
    fn chain_runs(&self, chain: &[u32]) -> Vec<((u32, u32, u32), Vec<u32>)> {
        let mut out = Vec::new();
        let mut i = 0;
        while i + 1 < chain.len() {
            let c = self.edge_curve(chain[i], chain[i + 1]);
            let mut j = i + 1;
            while j + 1 < chain.len() && self.place_of(chain[j]) != Place::Corner && self.edge_curve(chain[j], chain[j + 1]) == c {
                j += 1;
            }
            let (a, b) = (chain[i], chain[j]);
            if let (Some(c), Some(run)) = (c, chain.get(i..=j)) {
                let nodes = if a <= b { run.to_vec() } else { run.iter().rev().copied().collect() };
                out.push(((a.min(b), a.max(b), c), nodes));
            }
            i = j;
        }
        out
    }

    /// The stretches of side `a` of a four-sided face and those of its opposite side `b` facing
    /// them, between held nodes at the same place along both (nearer each other than half an
    /// element, where one grid line ends at both): other faces' cuts that meet both sides, as a
    /// plate's two faces cut alike do on its edge. With as many edges in each pair, the grid's
    /// lines run straight from cut to cut. None when no held nodes face each other.
    fn facing_stretches(&self, a: &[u32], b: &[u32]) -> Vec<[Vec<u32>; 2]> {
        let back: Vec<u32> = b.iter().rev().copied().collect();
        // Each held node inside a side: its position in it and its fraction of the length.
        let held = |side: &[u32]| -> (Vec<(usize, f64)>, f64) {
            let mut length = 0.0;
            let mut at = Vec::new();
            for (i, w) in side.windows(2).enumerate() {
                if i > 0 && self.place_of(w[0]) == Place::Corner {
                    at.push((i, length));
                }
                length += dist(self.pt(w[0]), self.pt(w[1]));
            }
            (at.into_iter().map(|(i, l)| (i, l / length.max(f64::MIN_POSITIVE))).collect(), length)
        };
        let ((ha, la), (hb, lb)) = (held(a), held(&back));
        let near = 0.5 * self.size / la.max(lb).max(f64::MIN_POSITIVE);
        let (mut i, mut j) = (0, 0);
        let mut pairs = Vec::new();
        while let (Some(&(p, x)), Some(&(q, y))) = (ha.get(i), hb.get(j)) {
            if (x - y).abs() < near {
                pairs.push((p, q));
                (i, j) = (i + 1, j + 1);
            } else if x < y {
                i += 1;
            } else {
                j += 1;
            }
        }
        if pairs.is_empty() {
            return Vec::new();
        }
        pairs.push((a.len().saturating_sub(1), back.len().saturating_sub(1)));
        let mut from = (0, 0);
        let mut out = Vec::new();
        for to in pairs {
            if let (Some(x), Some(y)) = (a.get(from.0..=to.0), back.get(from.1..=to.1)) {
                out.push([x.to_vec(), y.to_vec()]);
            }
            from = to;
        }
        out
    }

    /// Interval assignment on the grids' runs (Mitchell, *High fidelity interval assignment*,
    /// 6th IMR, 1997, increments only): each constraint (a four-sided face's opposite sides, a
    /// submapped face's segments across one interval, an O-grid's side and the arc facing it, its
    /// opposite sides of one length, a butterfly's opposite arcs)
    /// raises its shorter chains' runs to the longest's count, one edge at a time to the run
    /// with the longest edges. An O-grid's side and arc are a preference: where the arc cannot
    /// take the side's count (a flange's bore against its rim), the preference is given up and
    /// the block steps its count by transition templates ([`Work::ring_grid`]), the face kept. So
    /// are equal counts on its opposite sides, and the facing stretches of a four-sided face's
    /// sides ([`Work::facing_stretches`]). A run beside a face meshed freely may rise only to the most edges
    /// its length field allows before the remesher would collapse them
    /// ([`super::COLLAPSE_BELOW`]), or its count as it is when that is more: the face whose
    /// constraint asks for more is not a grid, and the assignment starts over without it, so a
    /// fine count never runs on through grids into a coarse free mesh. A run between grids is
    /// not bounded: the grid on its other side takes the count.
    ///
    /// Constraints that come round to where they began can ask a side for as many edges as a part
    /// of it, a + b = a, which no counts meet (Mitchell, 1997): the end face of a bore that another
    /// crosses, whose O-grid's side runs along the other's box and beyond. The counts then still
    /// rise after [`MAX_SUBPASSES`] rounds, and of the O-grids they rise through the widest, which
    /// has most room for transition rows between plain ones, steps its count. Returns the faces
    /// left out and each run's count.
    fn assign_counts(
        &self,
        sided: &[Sided],
        rects: &[Rectilinear],
        rings: &[Ringed],
        disks: &[Disked],
    ) -> (BTreeSet<u32>, BTreeMap<(u32, u32, u32), usize>) {
        // Each constraint: its face, whether it is a preference (an O-grid's side and arc, whose
        // block steps its count by transition templates when they differ, its opposite sides, or the
        // facing stretches of a four-sided face's sides, whose grid leans where they differ), and
        // the chains (as run keys) whose counts it makes equal.
        let mut constraints: Vec<(u32, bool, Vec<Vec<(u32, u32, u32)>>)> = Vec::new();
        // The O-grids' widths, from their sides' corners to the ends of the arcs facing them.
        let mut widths: BTreeMap<u32, f64> = BTreeMap::new();
        let keys = |chain: &[u32]| self.chain_runs(chain).into_iter().map(|(k, _)| k).collect::<Vec<_>>();
        let length = |nodes: &[u32]| nodes.windows(2).map(|w| dist(self.pt(w[0]), self.pt(w[1]))).sum::<f64>();
        for s in sided {
            for k in 0..2 {
                for facing in self.facing_stretches(&s.sides[k], &s.sides[k + 2]) {
                    constraints.push((s.face, true, facing.iter().map(|part| keys(part.as_slice())).collect()));
                }
                constraints.push((s.face, false, vec![keys(s.sides[k].as_slice()), keys(s.sides[k + 2].as_slice())]));
            }
        }
        for r in rects {
            for g in self.interval_groups(r).into_iter().flatten() {
                constraints.push((r.face, false, g.iter().map(|seg| keys(seg.as_slice())).collect()));
            }
        }
        // The bands that narrow a lot: their finer rims' quarters, and the most rows that can each turn
        // three edges into one ([`thirds`]).
        type Runs = Vec<(u32, u32, u32)>;
        let mut steep: Vec<(u32, Vec<Runs>, Vec<Runs>, u32)> = Vec::new();
        for r in rings {
            let ends = r.sides.iter().zip(&r.arcs).filter_map(|(a, b)| Some(dist(self.pt(*a.first()?), self.pt(*b.last()?))));
            widths.insert(r.face, ends.fold(f64::INFINITY, f64::min));
            for (a, b) in r.sides.iter().zip(&r.arcs) {
                let (la, lb) = (length(a), length(b));
                // Not a small hole in a wide square box, whose corners a ring of its own count goes round.
                let thirds = if self.tapering.contains(&r.face) { thirds(la.max(lb) / la.min(lb).max(f64::MIN_POSITIVE)) } else { 0 };
                if thirds > 0 {
                    let (fine, coarse) = if la > lb { (keys(a), keys(b)) } else { (keys(b), keys(a)) };
                    match steep.iter_mut().find(|s| s.0 == r.face) {
                        Some(s) => {
                            s.1.push(fine);
                            s.2.push(coarse);
                            s.3 = s.3.min(thirds);
                        }
                        None => steep.push((r.face, vec![fine], vec![coarse], thirds)),
                    }
                    continue;
                }
                constraints.push((r.face, true, vec![keys(a.as_slice()), keys(b.as_slice())]));
            }
            // As many on opposite sides of one length, so the lines of the grids beyond them run on
            // past the hole (a wedge's shorter side, towards a flange's bore, keeps fewer).
            let [a, b, c, d] = &r.sides;
            for (x, y) in [(a, c), (b, d)] {
                if (length(x) - length(y)).abs() <= 0.5 * self.size {
                    constraints.push((r.face, true, vec![keys(x.as_slice()), keys(y.as_slice())]));
                }
            }
        }
        for d in disks {
            for k in 0..2 {
                constraints.push((d.face, false, vec![keys(d.arcs[k].as_slice()), keys(d.arcs[k + 2].as_slice())]));
            }
        }
        let runs = self.runs_of(&self.grid_chains(sided, rects, rings, disks));
        // Per run: its length, its count, and its bound when a face beside it is meshed freely.
        // A run of held edges keeps its count, whatever lies beside it.
        let held: BTreeSet<(u32, u32, u32)> =
            runs.iter().filter(|(_, n)| n.windows(2).any(|w| self.held.contains_key(&(w[0].min(w[1]), w[0].max(w[1]))))).map(|(k, _)| *k).collect();
        // Any other starts at its edges, or at the fewest the remesher keeps where nodes held on
        // it moved and left an edge longer than that (a quarter node of a band's rim).
        let first: BTreeMap<(u32, u32, u32), usize> = runs
            .iter()
            .map(|(k, n)| {
                let now = n.len().saturating_sub(1);
                (*k, if held.contains(k) { now } else { now.max(self.least_edges(n)) })
            })
            .collect();
        let lengths: BTreeMap<(u32, u32, u32), f64> = runs.iter().map(|(k, n)| (*k, length(n))).collect();
        let most: BTreeMap<(u32, u32, u32), usize> = runs
            .iter()
            .map(|(k, n)| {
                let now = n.len().saturating_sub(1);
                (*k, if held.contains(k) { now } else { self.most_edges(n).max(now) })
            })
            .collect();
        let mut dropped: BTreeSet<u32> = BTreeSet::new();
        // Preferences given up: the O-grid keeps its face and steps its count instead.
        let mut relaxed: BTreeSet<usize> = BTreeSet::new();
        // The whole rows each steep band asks for: two that share a wall can round each other's counts
        // up without end, and then one of them asks for a row less.
        let mut whole: BTreeMap<u32, u32> = steep.iter().map(|s| (s.0, s.3)).collect();
        let mut count = first.clone();
        // Each start over leaves out one face or more, or gives up one preference.
        let asked = whole.values().map(|&n| n as usize).sum::<usize>();
        'start: for _ in 0..=constraints.len() + asked {
            // A face the fields lay anew takes any count its rims are given, as a grid does.
            let laid = self.round.iter().copied().filter(|_| self.round_faces.lays_fields());
            let grids: BTreeSet<u32> = constraints.iter().map(|c| c.0).filter(|f| !dropped.contains(f)).chain(laid).collect();
            let bounded =
                |k: &(u32, u32, u32)| held.contains(k) || self.curves.get(k.2 as usize).is_some_and(|c| c.faces.iter().any(|f| !grids.contains(f)));
            count = first.clone();
            // The preferences that raised a count in the later half of the rounds: a rise takes some
            // to come all the way round.
            let mut raising: BTreeSet<usize> = BTreeSet::new();
            for round in 0..MAX_SUBPASSES {
                let mut changed = false;
                for (ci, (face, soft, chains)) in constraints.iter().enumerate().filter(|(i, c)| !dropped.contains(&c.0) && !relaxed.contains(i)) {
                    let sum = |chain: &[(u32, u32, u32)], count: &BTreeMap<(u32, u32, u32), usize>| {
                        chain.iter().map(|k| count.get(k).copied().unwrap_or(0)).sum::<usize>()
                    };
                    let top = chains.iter().map(|c| sum(c, &count)).max().unwrap_or(0);
                    for chain in chains {
                        for _ in sum(chain, &count)..top {
                            // The run with the longest edges takes the next one.
                            let Some(k) = chain
                                .iter()
                                .max_by(|x, y| {
                                    let per = |k: &(u32, u32, u32)| {
                                        lengths.get(k).copied().unwrap_or(0.0) / count.get(k).copied().unwrap_or(1).max(1) as f64
                                    };
                                    per(x).total_cmp(&per(y)).then(y.cmp(x))
                                })
                                .copied()
                            else {
                                break;
                            };
                            let n = count.entry(k).or_insert(0);
                            *n += 1;
                            changed = true;
                            if *soft && 2 * round >= MAX_SUBPASSES {
                                raising.insert(ci);
                            }
                            if bounded(&k) && *n > most.get(&k).copied().unwrap_or(0) {
                                if *soft {
                                    relaxed.insert(ci);
                                } else {
                                    // Before a grid goes, the steep band with the most whole rows
                                    // gives one up.
                                    let steepest = whole.iter_mut().max_by_key(|(_, n)| **n).filter(|(_, n)| **n > 0);
                                    match steepest {
                                        Some((_, rows)) => *rows -= 1,
                                        None => {
                                            dropped.insert(*face);
                                        }
                                    }
                                }
                                continue 'start;
                            }
                        }
                    }
                }
                // A steep band's finer rim takes a multiple of a power of three, so its first thinning
                // rows are whole; where free faces leave no room for it, it steps as it can.
                let sum =
                    |chain: &Runs, count: &BTreeMap<(u32, u32, u32), usize>| chain.iter().map(|k| count.get(k).copied().unwrap_or(0)).sum::<usize>();
                for (face, quarters, inner, _) in &steep {
                    let asks = whole.get(face).copied().unwrap_or(0);
                    // As many whole rows as round no quarter up by more than a sixth.
                    let up = |n: usize, rows: u32| n.next_multiple_of(3usize.pow(rows));
                    let Some(rows) = (1..=asks).rev().find(|&r| {
                        quarters.iter().all(|q| {
                            let n = sum(q, &count);
                            r == 1 || 6 * up(n, r) <= 7 * n
                        })
                    }) else {
                        continue;
                    };
                    // The shorter rim's quarters all as many, so every block thins in the same rows.
                    let even = inner.iter().map(|q| sum(q, &count)).max().unwrap_or(0);
                    let goals = quarters.iter().map(|q| (q, up(sum(q, &count), rows))).chain(inner.iter().map(|q| (q, even)));
                    for (fine, goal) in goals.collect::<Vec<_>>() {
                        let now = sum(fine, &count);
                        for _ in now..goal {
                            let per = |k: &(u32, u32, u32)| lengths.get(k).copied().unwrap_or(0.0) / count.get(k).copied().unwrap_or(1).max(1) as f64;
                            let room = |k: &&(u32, u32, u32)| !bounded(k) || count.get(*k).copied().unwrap_or(0) < most.get(*k).copied().unwrap_or(0);
                            let Some(k) = fine.iter().filter(room).max_by(|x, y| per(x).total_cmp(&per(y)).then(y.cmp(x))).copied() else {
                                whole.insert(*face, asks.saturating_sub(1));
                                continue 'start;
                            };
                            *count.entry(k).or_insert(0) += 1;
                            changed = true;
                        }
                    }
                }
                if !changed {
                    break 'start;
                }
            }
            // Still rising: the widest O-grid it rises through steps, all round; else a grid leans.
            let width = |ci: usize| constraints.get(ci).and_then(|c| widths.get(&c.0)).copied().unwrap_or(0.0);
            let Some(&widest) = raising.iter().max_by(|x, y| width(**x).total_cmp(&width(**y)).then(y.cmp(x))) else { break };
            let face = constraints.get(widest).map(|c| c.0).filter(|f| widths.contains_key(f));
            relaxed.insert(widest);
            relaxed.extend(constraints.iter().enumerate().filter(|(_, c)| c.1 && Some(c.0) == face).map(|(i, _)| i));
        }
        (dropped, count)
    }

    /// Face `f`'s outline with its four corners' positions in it, its hole loop, the hole's
    /// centre and the face normal (its mean on a cylinder), when `f` is planar or a patch of a
    /// cylinder with an outline of four corners, or planar with a round one ([`Work::quarters`]),
    /// round one round hole. A cylinder's patch faces its hole all over (every node's normal
    /// within a quarter turn of the mean), so the cuts drawn along the mean normal reach the hole.
    fn hole_parts(&self, f: u32, tris: &[usize], cos_corner: f64) -> Option<(Vec<u32>, [usize; 4], Vec<u32>, P, P)> {
        let (outer, hole, round_outer) = self.annulus_loops(f, tris, cos_corner)?;
        let turns: [usize; 4] = if round_outer { self.quarters(&outer)? } else { self.turning(&outer, cos_corner).try_into().ok()? };
        let normal = tris.iter().filter_map(|&t| self.tris.get(t)).fold([0.0; 3], |s, t| add(s, self.tri_normal(t)));
        let ln = norm(normal);
        if ln <= 0.0 {
            return None;
        }
        let normal = scale(normal, 1.0 / ln);
        let centre = if matches!(self.target.analytic(f), Some(AnalyticSurface::Plane { .. })) {
            // The hole's circle from its curves' own points: its nodes' box is off centre
            // wherever no node sits on an extreme of the circle.
            self.circle_of(&hole)?.0
        } else {
            if !outer.iter().all(|&v| self.face_normal_at(f, self.pt(v)).is_some_and(|n| dot(n, normal) > 0.0)) {
                return None;
            }
            self.curve_centroid(&hole)?
        };
        Some((outer, turns, hole, centre, normal))
    }

    /// The middle of the curve round loop `cycle` by its length, from its nodes: on the axis of a
    /// round hole through a cylinder, whose rim lies in no plane.
    fn curve_centroid(&self, cycle: &[u32]) -> Option<P> {
        let (mut sum, mut length) = ([0.0; 3], 0.0);
        for (i, &v) in cycle.iter().enumerate() {
            let (a, b) = (self.pt(v), self.pt(*cycle.get((i + 1) % cycle.len())?));
            let l = dist(a, b);
            sum = add(sum, scale(add(a, b), 0.5 * l));
            length += l;
        }
        (length > 0.0).then(|| scale(sum, 1.0 / length))
    }

    /// Face `f`'s outline and hole, and whether the outline is round, when `f` is planar with
    /// two loops, the hole round (an annulus's outline is the larger circle), or a patch of a
    /// cylinder with two, one of them round.
    fn annulus_loops(&self, f: u32, tris: &[usize], cos_corner: f64) -> Option<(Vec<u32>, Vec<u32>, bool)> {
        let curved = match self.target.analytic(f) {
            Some(AnalyticSurface::Plane { .. }) => false,
            Some(AnalyticSurface::Cylinder { .. }) => true,
            _ => return None,
        };
        let loops = self.boundary_loops(tris)?;
        let [a, b] = loops.as_slice() else { return None };
        let (outer, hole, round_outer) = match (self.round_loop(f, a, cos_corner), self.round_loop(f, b, cos_corner)) {
            (false, true) => (a, b, false),
            (true, false) => (b, a, false),
            // A cylinder between two rims is a band ([`Work::band_parts`]).
            (true, true) if curved => return None,
            (true, true) => {
                let size = |c: &[u32]| {
                    let (lo, hi) = self.loop_box(c);
                    dist(lo, hi)
                };
                if size(a) >= size(b) { (a, b, true) } else { (b, a, true) }
            }
            (false, false) => return None,
        };
        Some((outer.clone(), hole.clone(), round_outer))
    }

    /// The box of `cycle`'s nodes.
    fn loop_box(&self, cycle: &[u32]) -> (P, P) {
        cycle.iter().map(|&v| self.pt(v)).fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), p| {
            ([0, 1, 2].map(|k| lo[k].min(p[k])), [0, 1, 2].map(|k| hi[k].max(p[k])))
        })
    }

    /// The middle of `cycle`'s box: a circle's centre whatever its polygon's nodes (their mean
    /// leans to where they crowd).
    fn loop_centre(&self, cycle: &[u32]) -> P {
        super::blocks::box_centre(cycle.iter().map(|&v| self.pt(v)))
    }

    /// Whether `cycle`, a boundary loop of face `f`, is round: its curves meet smoothly
    /// ([`Work::round`]), or every edge of it is held and its nodes lie on one circle about
    /// [`Work::loop_centre`], within [`LATTICE_MATCH`] of the size (a sweep's cross-section
    /// region, each node a corner of its own held edges, where the polygon's turn at a node says
    /// nothing of the circle).
    fn round_loop(&self, f: u32, cycle: &[u32], cos_corner: f64) -> bool {
        if self.round(f, cycle, cos_corner) {
            return true;
        }
        let n = cycle.len();
        let held = n >= 4 && (0..n).all(|i| self.held.contains_key(&(cycle[i].min(cycle[(i + 1) % n]), cycle[i].max(cycle[(i + 1) % n]))));
        if !held {
            return false;
        }
        let c = self.loop_centre(cycle);
        let radii: Vec<f64> = cycle.iter().map(|&v| dist(self.pt(v), c)).collect();
        let (lo, hi) = radii.iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), &r| (lo.min(r), hi.max(r)));
        lo > 0.0 && hi - lo <= LATTICE_MATCH * self.size
    }

    /// The positions in round `cycle` of its four quarter nodes, in the loop's order
    /// ([`Work::quarter_nodes`]).
    pub(super) fn quarters(&self, cycle: &[u32]) -> Option<[usize; 4]> {
        let mut at = self.quarter_nodes(cycle)?;
        at.sort_unstable();
        Some(at)
    }

    /// The quarter directions of round `cycle`'s circle: its centre and its plane's normal
    /// ([`Work::circle_of`], the normal's largest component positive), and the four directions
    /// in the plane a quarter turn apart from the world axis least along the normal. Coaxial
    /// circles share them, so every ring, band and butterfly on a set of coaxial circles holds
    /// the same four nodes on each.
    fn quarter_frame(&self, cycle: &[u32]) -> Option<(P, P, [P; 4])> {
        let (c, n) = self.circle_of(cycle)?;
        let (least, big) = least_and_most(n);
        let n = if n[big] < 0.0 { scale(n, -1.0) } else { n };
        let mut x = [0.0; 3];
        x[least] = 1.0;
        let e1 = sub(x, scale(n, dot(x, n)));
        let l = norm(e1);
        if l <= 0.0 {
            return None;
        }
        let e1 = scale(e1, 1.0 / l);
        let e2 = cross(n, e1);
        Some((c, n, [e1, e2, scale(e1, -1.0), scale(e2, -1.0)]))
    }

    /// The positions in round `cycle` of its four quarter nodes, in the order of the quarter
    /// directions ([`Work::quarter_frame`]): on each direction, the held node nearest it, within
    /// half the turn to the next direction. A loop every node of which is fixed (a
    /// cross-section's, [`super::ShellOptions::held`]) has the nodes a quarter of it apart by count, `⌊k n / 4⌋` from its first,
    /// so opposite arcs of an even loop take equal counts. `None` when a direction has no held
    /// node or two directions share one.
    fn quarter_nodes(&self, cycle: &[u32]) -> Option<[usize; 4]> {
        let n = cycle.len();
        if n < 4 {
            return None;
        }
        if cycle.iter().all(|v| self.fixed.contains(v)) {
            return Some(std::array::from_fn(|k| k * n / 4));
        }
        let (c, normal, dirs) = self.quarter_frame(cycle)?;
        let mut at = [0usize; 4];
        for (k, d) in dirs.iter().enumerate() {
            at[k] = (0..n)
                .filter(|&i| self.place_of(cycle[i]) == Place::Corner)
                .filter_map(|i| {
                    let q = sub(self.pt(cycle[i]), c);
                    let q = sub(q, scale(normal, dot(q, normal)));
                    let cosine = dot(q, *d) / norm(q).max(f64::MIN_POSITIVE);
                    (cosine > std::f64::consts::FRAC_1_SQRT_2).then_some((cosine, i))
                })
                .max_by(|x, y| x.0.total_cmp(&y.0).then(y.1.cmp(&x.1)))?
                .1;
        }
        (at.iter().collect::<BTreeSet<_>>().len() == 4).then_some(at)
    }

    /// Hold `cycle`'s four quarter nodes ([`Work::quarter_frame`]): on each direction, the node
    /// of the edge it crosses nearer to it, moved along its curve onto the direction where no
    /// triangle round it folds (no node is added: a split would leave a piece shorter than the
    /// remesher keeps, [`super::COLLAPSE_BELOW`]). A loop every node of which is fixed holds
    /// the nodes a quarter of it apart by count. `false` where a direction meets no edge.
    fn hold_quarters(&mut self, cycle: &[u32]) -> Result<bool> {
        if cycle.iter().all(|v| self.fixed.contains(v)) {
            let n = cycle.len();
            if n < 4 {
                return Ok(false);
            }
            for k in 0..4 {
                if let Some(&v) = cycle.get(k * n / 4) {
                    self.hold(v);
                }
            }
            return Ok(true);
        }
        let Some((c, normal, dirs)) = self.quarter_frame(cycle) else { return Ok(false) };
        let around = self.vertex_tris();
        for d in dirs {
            let Some((x, y, p)) = self.facing(cycle, c, normal, d) else { return Ok(false) };
            let v = if dist(p, self.pt(x)) <= dist(p, self.pt(y)) { x } else { y };
            if let Place::Curve(curve) = self.place_of(v)
                && !self.fixed.contains(&v)
            {
                let target = self.on_curve(curve, p);
                if self.keeps_triangles(v, target, around.of(v), &[])
                    && let Some(slot) = self.points.get_mut(v as usize)
                {
                    *slot = target;
                }
            }
            self.hold(v);
        }
        Ok(true)
    }

    /// Note the faces [`super::RoundFaces`] gives no grid.
    pub(super) fn find_round_faces(&mut self, cos_corner: f64) {
        self.tapering = self.tapering_faces(cos_corner);
        if !self.round_faces.keeps_grids() {
            self.round = self.tapering.clone();
            if self.round_faces.lays_fields() {
                self.round.extend(self.inner_faces);
            }
        }
    }

    /// The faces between two round rims, one more than [`STEEP_BAND`] times the other
    /// ([`super::RoundFaces`]); a cone's wide rim may have notches.
    fn tapering_faces(&self, cos_corner: f64) -> BTreeSet<u32> {
        let length = |c: &[u32]| (0..c.len()).map(|i| dist(self.pt(c[i]), self.pt(c[(i + 1) % c.len()]))).sum::<f64>();
        self.face_triangles(None)
            .into_iter()
            .filter(|(f, tris)| {
                let cone = matches!(self.target.analytic(*f), Some(AnalyticSurface::Cone { .. }));
                let rims = match self.annulus_loops(*f, tris, cos_corner) {
                    _ if cone => self.boundary_loops(tris).and_then(|l| <[Vec<u32>; 2]>::try_from(l).ok()).map(|[a, b]| (a, b)),
                    Some((a, b, round)) => round.then_some((a, b)),
                    None => self.band_parts(*f, tris, cos_corner).map(|(a, b, ..)| (a, b)),
                };
                rims.is_some_and(|(a, b)| {
                    let (a, b) = (length(&a), length(&b));
                    thirds(a.max(b) / a.min(b).max(f64::MIN_POSITIVE)) > 0
                })
            })
            .map(|(f, _)| f)
            .collect()
    }

    /// Face `f`'s loop when `f` is planar, or a cap of a sphere, and bounded by one round loop.
    fn disk_loop(&self, f: u32, tris: &[usize], cos_corner: f64) -> Option<Vec<u32>> {
        if !matches!(self.target.analytic(f), Some(AnalyticSurface::Plane { .. } | AnalyticSurface::Sphere { .. })) {
            return None;
        }
        let loops = self.boundary_loops(tris)?;
        let [cycle] = loops.as_slice() else { return None };
        self.round_loop(f, cycle, cos_corner).then(|| cycle.clone())
    }

    /// Face `f`'s loop, the positions of its four held nodes ([`Work::quarters`]) and its centre,
    /// when `f` is planar and bounded by one round loop.
    fn disk_parts(&self, f: u32, tris: &[usize], cos_corner: f64) -> Option<(Vec<u32>, [usize; 4], P)> {
        let cycle = self.disk_loop(f, tris, cos_corner)?;
        let at = self.quarters(&cycle)?;
        let centre = self.loop_centre(&cycle);
        Some((cycle, at, centre))
    }

    /// The butterfly faces of `faces`: their arcs between the held nodes.
    fn disked_faces(&self, cos_corner: f64, faces: &BTreeSet<u32>) -> Vec<Disked> {
        self.face_triangles(Some(faces))
            .into_iter()
            .filter_map(|(f, tris)| {
                let (cycle, at, centre) = self.disk_parts(f, &tris, cos_corner)?;
                let n = cycle.len();
                let chain =
                    |from: usize, to: usize| -> Vec<u32> { (0..=(to + n - from) % n).filter_map(|j| cycle.get((from + j) % n).copied()).collect() };
                Some(Disked { face: f, arcs: [0, 1, 2, 3].map(|k| chain(at[k], at[(k + 1) % 4])), centre })
            })
            .collect()
    }

    /// Whether `cycle`, a boundary loop of face `f`, is a round hole: curves that meet smoothly
    /// (a circle split by the neighbouring faces' edges, such as its wall's quarters), its only
    /// corners nodes held on a closed curve (an O-grid's cuts) or where two of `f`'s curves meet
    /// turning by less than the corner angle (its cosine `cos_corner`), measured on the curves'
    /// own fine polylines. Other curves ending there (the seams between the wall's quarters) lie
    /// off `f`. The turn of its polygon at a node says nothing of that: a coarse circle turns by
    /// more than the corner angle at every node.
    fn round(&self, f: u32, cycle: &[u32], cos_corner: f64) -> bool {
        // From `v` towards the next point of curve `c` along it, from whichever end is at `v`.
        let leaving = |c: u32, v: P| -> Option<P> {
            let pts = &self.curves.get(c as usize)?.points;
            let (first, last) = (*pts.first()?, *pts.last()?);
            let next = if dist(first, v) <= dist(last, v) { *pts.get(1)? } else { *pts.get(pts.len().checked_sub(2)?)? };
            let d = sub(next, v);
            let l = norm(d);
            (l > 0.0).then(|| scale(d, 1.0 / l))
        };
        !cycle.is_empty()
            && cycle.iter().all(|&v| match self.place_of(v) {
                Place::Curve(_) => true,
                Place::Corner => match self
                    .corner_curves
                    .get(&v)
                    .into_iter()
                    .flatten()
                    .copied()
                    .filter(|&c| self.curves.get(c as usize).is_some_and(|k| k.faces.contains(&f)))
                    .collect::<Vec<_>>()
                    .as_slice()
                {
                    // A node held inside one curve (a ring's or a butterfly's): the curve runs
                    // on through it.
                    [c] => self.curves.get(*c as usize).is_some_and(|k| {
                        let p = self.pt(v);
                        let near = LATTICE_MATCH * self.size;
                        k.closed || k.points.first().zip(k.points.last()).is_some_and(|(a, b)| dist(*a, p) > near && dist(*b, p) > near)
                    }),
                    [a, b] => {
                        let p = self.pt(v);
                        leaving(*a, p).zip(leaving(*b, p)).is_some_and(|(x, y)| dot(x, y) <= -cos_corner)
                    }
                    _ => false,
                },
                _ => false,
            })
    }

    /// Hold a node of face `f`'s hole on each cut from a corner of its outline to the hole's
    /// centre: the hole's node there, else its edge split there. A hole whose curves already
    /// meet at four points on the cuts (its wall split on the frame's diagonals) has its cut ends:
    /// those. Points further round ([`CUT_TURN`]: a wall whose lines clear another bore) are nodes
    /// of its arcs, whose elements are then as wide all the way round.
    /// `false` where a cut meets no edge of the hole or a split would fold a triangle.
    fn ring_virtual(&mut self, f: u32, cos_corner: f64) -> Result<bool> {
        let Some(tris) = self.face_triangles(Some(&BTreeSet::from([f]))).remove(&f) else { return Ok(false) };
        let Some((outer, hole, round_outer)) = self.annulus_loops(f, &tris, cos_corner) else { return Ok(false) };
        // An annulus: both circles' quarter nodes, the same as any band or ring on them holds.
        if round_outer {
            if !self.hold_quarters(&outer)? || !self.hold_quarters(&hole)? {
                return Ok(false);
            }
            let Some(tris) = self.face_triangles(Some(&BTreeSet::from([f]))).remove(&f) else { return Ok(false) };
            return Ok(self.hole_parts(f, &tris, cos_corner).is_some());
        }
        if self.hole_parts(f, &tris, cos_corner).is_none() {
            return Ok(false);
        }
        // A fixed hole (a cross-section's): each cut holds the node nearest it.
        if hole.iter().all(|v| self.fixed.contains(v)) {
            let Some((outer, turns, hole, centre, _)) = self.hole_parts(f, &tris, cos_corner) else { return Ok(false) };
            for k in turns {
                let Some(c) = outer.get(k).map(|&v| self.pt(v)) else { return Ok(false) };
                let nearest = hole.iter().copied().min_by(|&x, &y| {
                    let d = |v: u32| dist(self.pt(v), closest_on_segment(self.pt(v), c, centre));
                    d(x).total_cmp(&d(y)).then(x.cmp(&y))
                });
                if let Some(v) = nearest {
                    self.hold(v);
                }
            }
            return Ok(true);
        }
        let corners: Vec<u32> = hole.iter().copied().filter(|&v| self.place_of(v) == Place::Corner).collect();
        if corners.len() == 4
            && let Some((outer, turns, _, centre, n)) = self.hole_parts(f, &tris, cos_corner)
        {
            let on_cut = |k: &usize| {
                let c = outer.get(*k).map(|&c| sub(self.pt(c), centre));
                c.is_some_and(|c| {
                    corners.iter().any(|&v| {
                        let h = sub(self.pt(v), centre);
                        libm::atan2(dot(cross(c, h), n), dot(c, h)).abs().to_degrees() <= CUT_TURN
                    })
                })
            };
            if turns.iter().all(on_cut) {
                return Ok(true);
            }
        }
        // The cuts' ends so far: each its own node, however close together the cuts are.
        let mut ends: BTreeSet<u32> = BTreeSet::new();
        for k in 0..4 {
            let Some(tris) = self.face_triangles(Some(&BTreeSet::from([f]))).remove(&f) else { return Ok(false) };
            let Some((outer, turns, hole, centre, n)) = self.hole_parts(f, &tris, cos_corner) else { return Ok(false) };
            let Some(c) = outer.get(turns[k]).map(|&v| self.pt(v)) else { return Ok(false) };
            // The hole's edge the cut crosses, in the face's plane.
            let positions: Vec<P> = hole.iter().map(|&v| self.pt(v)).collect();
            let Some((i, t)) = super::blocks::ray_hit(&positions, centre, c, n) else { return Ok(false) };
            let (Some(&a), Some(&b)) = (hole.get(i), hole.get((i + 1) % hole.len())) else { return Ok(false) };
            let (pa, pb) = (self.pt(a), self.pt(b));
            let p = add(pa, scale(sub(pb, pa), t));
            let near = LATTICE_MATCH * self.size;
            // The nearest node other faces' curves meet at, less than half an element from the cut, is
            // its end; on a small hole, less than r/√2: the ends of two cuts square to each other are
            // r√2 apart, so no node is that near both.
            let beside = (0.5 * self.size).min(std::f64::consts::FRAC_1_SQRT_2 * dist(p, centre));
            let held = hole.iter().copied().filter(|v| self.place_of(*v) == Place::Corner && !ends.contains(v));
            let held = held.map(|v| (dist(p, self.pt(v)), v)).min_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
            if let Some((_, v)) = held.filter(|h| h.0 < beside) {
                ends.insert(v);
            } else if dist(p, pa) <= near {
                self.hold(a);
                ends.insert(a);
            } else if dist(p, pb) <= near {
                self.hold(b);
                ends.insert(b);
            } else {
                // On the hole's curve: on its edge's chord it would dent the hole.
                let Some(on) = self.edge_curve(a, b).and_then(|e| self.curve_hit(e, centre, c, n, p)) else { return Ok(false) };
                let Some(v) = self.split_at(a, b, on)? else { return Ok(false) };
                ends.insert(v);
            }
        }
        Ok(true)
    }

    /// Where the ray from `centre` towards `towards` (in the plane of normal `n`) crosses curve
    /// `c`, the crossing nearest `near`.
    fn curve_hit(&self, c: u32, centre: P, towards: P, n: P, near: P) -> Option<P> {
        let curve = self.curves.get(c as usize)?;
        let last = if curve.closed { curve.points.last().zip(curve.points.first()).map(|(&a, &b)| [a, b]) } else { None };
        let segments = curve.points.windows(2).filter_map(|w| <[P; 2]>::try_from(w).ok()).chain(last);
        segments
            .filter_map(|s| {
                let (i, t) = super::blocks::ray_hit(&s, centre, towards, n)?;
                let (a, b) = (*s.get(i)?, *s.get((i + 1) % 2)?);
                Some(add(a, scale(sub(b, a), t)))
            })
            .min_by(|x, y| dist(*x, near).total_cmp(&dist(*y, near)))
    }

    /// The O-grid faces of `faces`: their outline sides and the hole arcs facing them.
    fn ringed_faces(&self, cos_corner: f64, faces: &BTreeSet<u32>) -> Vec<Ringed> {
        self.face_triangles(Some(faces))
            .into_iter()
            .filter_map(|(f, tris)| self.ringed(f, &tris, cos_corner).or_else(|| self.banded(f, &tris, cos_corner)))
            .collect()
    }

    /// The element count a cut from `c` to `h` across the curved face `f` takes from the face's
    /// curvature metric ([`super::directed_length`]: across a torus's knuckle, its minor radius's
    /// length), measured along the cut on the face in [`CUT_PIECES`] pieces; `None` where the
    /// metric asks for no less than the remesh length anywhere along it (a plane, a cylinder's
    /// or cone's straight generator), which keeps the size's count.
    fn curvature_count(&self, f: u32, c: u32, h: u32) -> Option<f64> {
        if !self.anisotropic {
            return None;
        }
        let s = self.target.analytic(f)?;
        let line = self.cut_line(f, c, h, &even(CUT_PIECES));
        let mut finer = false;
        let count: f64 = line
            .windows(2)
            .map(|w| {
                let l = super::directed_length(s, w[0], w[1], self.per_radius, self.min_length);
                finer |= l < self.size;
                dist(w[0], w[1]) / l.min(self.size)
            })
            .sum();
        (finer && count.is_finite()).then_some(self.per_edge() as f64 * count)
    }

    /// The nodes of a cut from `c` to `h` at the fractions `steps` of it, its ends exact (the blocks' grids
    /// match their sides' corners exactly) and, on a curved face, its inner points on the face.
    fn cut_line(&self, f: u32, c: u32, h: u32, steps: &[f64]) -> Vec<P> {
        let planar = matches!(self.target.analytic(f), Some(AnalyticSurface::Plane { .. }));
        let (pc, ph) = (self.pt(c), self.pt(h));
        let count = steps.len().saturating_sub(1);
        steps
            .iter()
            .enumerate()
            .map(|(j, &t)| match j {
                0 => pc,
                _ if j == count => ph,
                _ => {
                    let p = add(pc, scale(sub(ph, pc), t));
                    if planar { p } else { self.on_geometry(Place::Face(f), p) }
                }
            })
            .collect()
    }

    /// The centre and unit normal of the circle round loop `cycle`, from its curves' own points
    /// (on the circle, however the loop's nodes are spread or split onto chords): the
    /// circumcentre of the first point, the point farthest from it and the point farthest from
    /// the line through those two. `None` when the points are collinear.
    fn circle_of(&self, cycle: &[u32]) -> Option<(P, P)> {
        let n = cycle.len();
        let curves: BTreeSet<u32> = (0..n).filter_map(|i| self.edge_curve(cycle[i], cycle[(i + 1) % n])).collect();
        let pts: Vec<P> = curves.iter().filter_map(|&c| self.curves.get(c as usize)).flat_map(|c| c.points.iter().copied()).collect();
        let p0 = *pts.first()?;
        let far = |key: &dyn Fn(P) -> f64| pts.iter().copied().max_by(|x, y| key(*x).total_cmp(&key(*y)));
        let p1 = far(&|p| dist(p, p0))?;
        let u = sub(p1, p0);
        let p2 = far(&|p| norm(cross(sub(p, p0), u)))?;
        // Circumcentre of p0, p1, p2.
        let (a, b) = (sub(p1, p0), sub(p2, p0));
        let w = cross(a, b);
        let ww = dot(w, w);
        if ww <= 0.0 {
            return None;
        }
        let c = add(p0, scale(add(scale(cross(w, a), dot(b, b)), scale(cross(b, w), dot(a, a))), 0.5 / ww));
        Some((c, scale(w, 1.0 / ww.sqrt())))
    }

    /// Face `f`'s two rims (the first loop with its four held nodes' positions, [`Work::quarters`],
    /// and the other), their circles' centres and the unit axis between them, when `f` is a
    /// curved band between two round loops on one axis, each in a plane across it (a bore's or a
    /// boss's wall; not a bent pipe's, whose wall the straight cuts would leave).
    fn band_parts(&self, f: u32, tris: &[usize], cos_corner: f64) -> Option<(Vec<u32>, Vec<u32>, P, P, P)> {
        if matches!(self.target.analytic(f), Some(AnalyticSurface::Plane { .. })) {
            return None;
        }
        let loops = self.boundary_loops(tris)?;
        let [a, b] = loops.as_slice() else { return None };
        if !self.round_loop(f, a, cos_corner) || !self.round_loop(f, b, cos_corner) {
            return None;
        }
        // The surface's own axis where it has one: a rim cut between its samples has points on their
        // chords, which would put its circle's centre a little off.
        let ((ca, na), (cb, _)) = match self.target.analytic(f) {
            Some(
                AnalyticSurface::Cylinder { origin: o, axis, .. }
                | AnalyticSurface::Cone { apex: o, axis, .. }
                | AnalyticSurface::Torus { center: o, axis, .. },
            ) => {
                let n = scale(*axis, 1.0 / norm(*axis).max(f64::MIN_POSITIVE));
                let foot = |c: &[u32]| c.first().map(|&v| add(*o, scale(n, dot(sub(self.pt(v), *o), n))));
                ((foot(a)?, n), (foot(b)?, n))
            }
            _ => (self.circle_of(a)?, self.circle_of(b)?),
        };
        let d = sub(cb, ca);
        let tol = LATTICE_MATCH * self.size;
        // The axis: rim `a`'s normal, towards `b`, through both centres.
        let axis = if dot(na, d) < 0.0 { scale(na, -1.0) } else { na };
        if dot(d, axis) <= tol || norm(cross(d, axis)) > tol {
            return None;
        }
        let across = |c: &[u32], o: P| c.iter().all(|&v| dot(sub(self.pt(v), o), axis).abs() <= tol);
        (across(a, ca) && across(b, cb)).then(|| (a.clone(), b.clone(), ca, cb, axis))
    }

    /// The edge of `cycle` (about `centre`) that the half-plane from the axis `axis` towards
    /// `towards` crosses: its ends and the crossing point.
    fn facing(&self, cycle: &[u32], centre: P, axis: P, towards: P) -> Option<(u32, u32, P)> {
        let d0 = sub(towards, scale(axis, dot(towards, axis)));
        let l = norm(d0);
        if l <= 0.0 {
            return None;
        }
        let e1 = scale(d0, 1.0 / l);
        let e2 = cross(axis, e1);
        let flat = |v: u32| {
            let q = sub(self.pt(v), centre);
            (dot(q, e1), dot(q, e2))
        };
        let n = cycle.len();
        let mut hit = None;
        for i in 0..n {
            let (a, b) = (cycle[i], cycle[(i + 1) % n]);
            let ((xa, ya), (xb, yb)) = (flat(a), flat(b));
            if (ya > 0.0) != (yb > 0.0) {
                let t = ya / (ya - yb);
                if xa + t * (xb - xa) > 0.0 {
                    hit = Some((a, b, add(self.pt(a), scale(sub(self.pt(b), self.pt(a)), t))));
                }
            }
        }
        hit
    }

    /// Hold the quarter nodes of band `f`'s two rims ([`Work::hold_quarters`]): on coaxial rims
    /// they face each other, so the band's blocks run straight along the wall. `false` where they
    /// could not be held.
    fn band_virtual(&mut self, f: u32, cos_corner: f64) -> Result<bool> {
        let Some(tris) = self.face_triangles(Some(&BTreeSet::from([f]))).remove(&f) else { return Ok(false) };
        let Some((a, b, ..)) = self.band_parts(f, &tris, cos_corner) else { return Ok(false) };
        Ok(self.hold_quarters(&a)? && self.hold_quarters(&b)?)
    }

    /// Face `f` as a band of four blocks: the [`Ringed`] whose sides are its first rim's arcs
    /// between its quarter nodes and whose arcs are the other rim's between the quarter nodes
    /// facing them, each block's cuts along the wall.
    fn banded(&self, f: u32, tris: &[usize], cos_corner: f64) -> Option<Ringed> {
        let (a, b, ..) = self.band_parts(f, tris, cos_corner)?;
        let (qa, qb) = (self.quarter_nodes(&a)?, self.quarter_nodes(&b)?);
        // The quarters in rim `a`'s loop order, each with the other rim's on its direction.
        let mut order = [0usize, 1, 2, 3];
        order.sort_by_key(|&k| qa[k]);
        let (at, facing) = (order.map(|k| qa[k]), order.map(|k| qb[k]));
        let chain = |cycle: &[u32], from: usize, to: usize| -> Vec<u32> {
            let n = cycle.len();
            (0..=(to + n - from) % n).filter_map(|j| cycle.get((from + j) % n).copied()).collect()
        };
        let sides = [0, 1, 2, 3].map(|k| chain(&a, at[k], at[(k + 1) % 4]));
        let arcs = [0, 1, 2, 3].map(|k| chain(&b, facing[(k + 1) % 4], facing[k]));
        // The arcs go once round the other rim: it runs the other way round the axis.
        if arcs.iter().map(|c| c.len().saturating_sub(1)).sum::<usize>() != b.len() {
            return None;
        }
        Some(Ringed { face: f, sides, arcs })
    }

    /// Face `f` as a [`Ringed`]: its hole holds one node on each corner's cut.
    fn ringed(&self, f: u32, tris: &[usize], cos_corner: f64) -> Option<Ringed> {
        let (outer, turns, hole, centre, _) = self.hole_parts(f, tris, cos_corner)?;
        let held: Vec<usize> = (0..hole.len()).filter(|&i| hole.get(i).is_some_and(|&v| self.place_of(v) == Place::Corner)).collect();
        if held.len() < 4 {
            return None;
        }
        // Each corner's held node: the one nearest its cut.
        let mut at = [0usize; 4];
        for k in 0..4 {
            let c = self.pt(*outer.get(turns[k])?);
            at[k] = *held.iter().min_by(|&&x, &&y| {
                let d = |i: usize| hole.get(i).map_or(f64::INFINITY, |&v| dist(self.pt(v), closest_on_segment(self.pt(v), c, centre)));
                d(x).total_cmp(&d(y)).then(x.cmp(&y))
            })?;
        }
        if at.iter().collect::<BTreeSet<_>>().len() != 4 {
            return None;
        }
        let chain = |cycle: &[u32], from: usize, to: usize| -> Vec<u32> {
            let n = cycle.len();
            (0..=(to + n - from) % n).filter_map(|j| cycle.get((from + j) % n).copied()).collect()
        };
        let sides = [0, 1, 2, 3].map(|k| chain(&outer, turns[k], turns[(k + 1) % 4]));
        let arcs = [0, 1, 2, 3].map(|k| chain(&hole, at[(k + 1) % 4], at[k]));
        // Other held nodes may lie on the arcs (a seam's, where two curves of the hole meet):
        // each arc is then several runs.
        Some(Ringed { face: f, sides, arcs })
    }

    /// The nodes a grid puts along `chain` on face `f`, with the curve of each element edge: the
    /// chain's nodes, and each edge's midpoint between them when the elements split
    /// ([`Work::halve`]).
    fn grid_chain(
        &mut self,
        chain: &[u32],
        f: u32,
        curve_of: &BTreeMap<(u32, u32), Option<u32>>,
        mids: &mut BTreeMap<(u32, u32), u32>,
    ) -> Result<(Vec<u32>, Vec<Option<u32>>)> {
        let (mut nodes, mut halves) = (Vec::new(), Vec::new());
        for w in chain.windows(2) {
            let (a, b) = (w[0], w[1]);
            let c = curve_of.get(&(a.min(b), a.max(b))).copied().flatten();
            if self.halve {
                let m = self.midpoint(a, b, f, curve_of, mids)?;
                nodes.extend([a, m]);
                halves.extend([c, c]);
            } else {
                nodes.push(a);
                halves.push(c);
            }
        }
        if let Some(&last) = chain.last() {
            nodes.push(last);
        }
        Ok((nodes, halves))
    }

    /// Element edges per remesh edge: two where every element is split.
    pub(super) fn per_edge(&self) -> usize {
        if self.halve { 2 } else { 1 }
    }

    /// The O-grid of `r`: four transfinite blocks on its sides, its hole's arcs and the cuts
    /// between, on the side nodes and their midpoints (made in `mids`, as the split makes them),
    /// or `None` when a corner of it would not turn left about the face normal.
    pub(super) fn ring_grid(
        &mut self,
        r: &Ringed,
        curve_of: &BTreeMap<(u32, u32), Option<u32>>,
        mids: &mut BTreeMap<(u32, u32), u32>,
    ) -> Result<Option<Grid>> {
        let f = r.face;
        let mut finals: Vec<(Vec<u32>, Vec<Option<u32>>)> = Vec::with_capacity(8);
        for chain in r.sides.iter().chain(&r.arcs) {
            finals.push(self.grid_chain(chain, f, curve_of, mids)?);
        }
        let (sides, arcs) = finals.split_at(4);
        if sides.iter().zip(arcs).any(|(s, a)| s.0.len() < 2 || a.0.len() < 2) {
            return Ok(None);
        }
        // The cuts: corner k (side k's start) to the held node at arc k's end, all with one count.
        let corner = |k: usize| sides.get(k).and_then(|s| s.0.first().copied());
        let held = |k: usize| arcs.get(k).and_then(|a| a.0.last().copied());
        let mut ends = Vec::with_capacity(4);
        for k in 0..4 {
            let (Some(c), Some(h)) = (corner(k), held(k)) else { return Ok(None) };
            ends.push((c, h));
        }
        let mean = ends.iter().map(|&(c, h)| dist(self.pt(c), self.pt(h))).sum::<f64>() / 4.0;
        // The remesh runs at twice the elements' size.
        let size = self.size / self.per_edge() as f64;
        let mut count = ((mean / size).round() as usize).max(1);
        // A band across a curved face (a knuckle) takes the count its curvature asks for across.
        let curved: Vec<f64> = ends.iter().filter_map(|&(c, h)| self.curvature_count(f, c, h)).collect();
        if !curved.is_empty() {
            let across = curved.iter().sum::<f64>() / curved.len() as f64;
            count = count.max((across.round() as usize).max(1));
        }
        if sides.iter().zip(arcs).any(|(s, a)| s.0.len() != a.0.len()) {
            return self.stepped_ring(f, sides, arcs, &ends, count);
        }
        // One count from the sides to the arcs: the elements narrow towards the hole, and get
        // shorter there with it where they would be too long for their width.
        let narrowest = |chains: &[(Vec<u32>, Vec<Option<u32>>)]| {
            let length = |c: &[u32]| c.windows(2).map(|w| dist(self.pt(w[0]), self.pt(w[1]))).sum::<f64>() / c.len().saturating_sub(1).max(1) as f64;
            chains.iter().map(|c| length(&c.0)).fold(f64::INFINITY, f64::min)
        };
        // The curvature's count, where it asks for more, as the size that gives it.
        let size = if curved.is_empty() { size } else { size.min(mean / count as f64) };
        let Some(steps) = graded(mean, size, narrowest(sides), narrowest(arcs)) else { return Ok(None) };
        let count = steps.len() - 1;
        // Cut positions; their inner nodes made once the grid is known to be valid.
        let cut_pos: Vec<Vec<P>> = ends.iter().map(|&(c, h)| self.cut_line(f, c, h, &steps)).collect();
        // Each block: bottom side k, right cut k + 1, top arc k reversed, left cut k.
        let mut blocks: Vec<(Vec<P>, usize)> = Vec::with_capacity(4);
        for k in 0..4 {
            let (Some(side), Some(arc), Some(left), Some(right)) = (sides.get(k), arcs.get(k), cut_pos.get(k), cut_pos.get((k + 1) % 4)) else {
                return Ok(None);
            };
            let bottom: Vec<P> = side.0.iter().map(|&v| self.pt(v)).collect();
            let top: Vec<P> = arc.0.iter().rev().map(|&v| self.pt(v)).collect();
            let grid = transfinite_grid(&bottom, right, &top, left)?;
            let nu = bottom.len() - 1;
            let mut pos = grid;
            for j in 1..count {
                for i in 1..nu {
                    if let Some(p) = pos.get_mut(j * (nu + 1) + i) {
                        *p = self.on_geometry(Place::Face(f), *p);
                    }
                }
            }
            for j in 0..count {
                for i in 0..nu {
                    let c =
                        [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)].map(|(a, b)| pos.get(b * (nu + 1) + a).copied().unwrap_or([f64::NAN; 3]));
                    for q in 0..4 {
                        let Some(n) = self.face_normal_at(f, c[q]) else { return Ok(None) };
                        if corner_turn_sign(c[(q + 3) % 4], c[q], c[(q + 1) % 4], n)? != Sign::Positive {
                            return Ok(None);
                        }
                    }
                }
            }
            blocks.push((pos, nu));
        }
        // The cuts' inner nodes, shared by the blocks on either side.
        let mut cuts: Vec<Vec<u32>> = Vec::with_capacity(4);
        for (k, &(c, h)) in ends.iter().enumerate() {
            let mut ids = vec![c];
            for j in 1..count {
                let v = index(self.points.len())?;
                self.points.push(cut_pos.get(k).and_then(|p| p.get(j)).copied().unwrap_or([f64::NAN; 3]));
                self.place.push(Place::Face(f));
                ids.push(v);
            }
            ids.push(h);
            cuts.push(ids);
        }
        let mut out = Grid::new();
        for (k, (pos, nu)) in blocks.into_iter().enumerate() {
            let (Some(side), Some(arc), Some(left), Some(right)) = (sides.get(k), arcs.get(k), cuts.get(k), cuts.get((k + 1) % 4)) else {
                return Ok(None);
            };
            let top: Vec<u32> = arc.0.iter().rev().copied().collect();
            let top_halves: Vec<Option<u32>> = arc.1.iter().rev().copied().collect();
            let mut ids = Vec::with_capacity(pos.len());
            for j in 0..=count {
                for i in 0..=nu {
                    let id = match (i, j) {
                        (_, 0) => side.0.get(i).copied(),
                        (_, _) if j == count => top.get(i).copied(),
                        (0, _) => left.get(j).copied(),
                        (_, _) if i == nu => right.get(j).copied(),
                        _ => None,
                    };
                    ids.push(match id {
                        Some(v) => v,
                        None => {
                            let v = index(self.points.len())?;
                            self.points.push(pos.get(j * (nu + 1) + i).copied().unwrap_or([f64::NAN; 3]));
                            self.place.push(Place::Face(f));
                            v
                        }
                    });
                }
            }
            for j in 0..count {
                for i in 0..nu {
                    let q = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)].map(|(a, b)| ids.get(b * (nu + 1) + a).copied().unwrap_or(0));
                    let bottom = if j == 0 { side.1.get(i).copied().flatten() } else { None };
                    let upper = if j + 1 == count { top_halves.get(i).copied().flatten() } else { None };
                    out.push((q, [bottom, None, upper, None]));
                }
            }
        }
        Ok(Some(out))
    }

    /// The butterfly of `d`: a square about its centre with its corners at [`BUTTERFLY_INSET`] of
    /// the way to the held nodes, four transfinite blocks between the arcs and the square's
    /// sides, and the square a transfinite grid, on the arcs' nodes and their midpoints (made in
    /// `mids`, as the split makes them); `None` when opposite arcs differ or a corner would not
    /// turn left about the face normal.
    pub(super) fn disk_grid(
        &mut self,
        d: &Disked,
        curve_of: &BTreeMap<(u32, u32), Option<u32>>,
        mids: &mut BTreeMap<(u32, u32), u32>,
    ) -> Result<Option<Grid>> {
        let f = d.face;
        let mut arcs: Vec<(Vec<u32>, Vec<Option<u32>>)> = Vec::with_capacity(4);
        for chain in &d.arcs {
            arcs.push(self.grid_chain(chain, f, curve_of, mids)?);
        }
        // Edges along each side of the square: those of the arc it faces.
        let n: Vec<usize> = arcs.iter().map(|a| a.0.len().saturating_sub(1)).collect();
        let (Some(&n0), Some(&n1), Some(&n2), Some(&n3)) = (n.first(), n.get(1), n.get(2), n.get(3)) else { return Ok(None) };
        if n0 != n2 || n1 != n3 || n0 == 0 || n1 == 0 {
            return Ok(None);
        }
        let mut held: Vec<u32> = Vec::with_capacity(4);
        for a in &arcs {
            let Some(&h) = a.0.first() else { return Ok(None) };
            held.push(h);
        }
        let corner_pos: Vec<P> =
            held.iter().map(|&h| self.on_geometry(Place::Face(f), add(d.centre, scale(sub(self.pt(h), d.centre), BUTTERFLY_INSET)))).collect();
        // Ends exact: the transfinite grids match their sides' corners exactly.
        let flat = matches!(self.target.analytic(f), Some(AnalyticSurface::Plane { .. }));
        let line = |a: P, b: P, m: usize| -> Vec<P> {
            (0..=m)
                .map(|j| match j {
                    0 => a,
                    _ if j == m => b,
                    _ => {
                        let p = add(a, scale(sub(b, a), j as f64 / m as f64));
                        if flat { p } else { self.on_geometry(Place::Face(f), p) }
                    }
                })
                .collect()
        };
        let mean = held.iter().zip(&corner_pos).map(|(&h, &c)| dist(self.pt(h), c)).sum::<f64>() / 4.0;
        // The remesh runs at twice the elements' size.
        let m = ((self.per_edge() as f64 * mean / self.size).round() as usize).max(1);
        let at = |v: &[P], k: usize| v.get(k % 4).copied().unwrap_or([f64::NAN; 3]);
        // Spoke k from held node k to square corner k; square side k from corner k to k + 1.
        let spokes: Vec<Vec<P>> = (0..4).map(|k| line(self.pt(held[k]), at(&corner_pos, k), m)).collect();
        let square: Vec<Vec<P>> = (0..4).map(|k| line(at(&corner_pos, k), at(&corner_pos, k + 1), n[k])).collect();
        // Ring block k: bottom arc k, right spoke k + 1, top square side k, left spoke k.
        let mut blocks: Vec<Vec<P>> = Vec::with_capacity(5);
        for k in 0..4 {
            let bottom: Vec<P> = arcs[k].0.iter().map(|&v| self.pt(v)).collect();
            blocks.push(transfinite_grid(&bottom, &spokes[(k + 1) % 4], &square[k], &spokes[k])?);
        }
        // The square: bottom side 0, right side 1, top side 2 reversed, left side 3 reversed.
        let rev = |v: &[P]| -> Vec<P> { v.iter().rev().copied().collect() };
        blocks.push(transfinite_grid(&square[0], &square[1], &rev(&square[2]), &rev(&square[3]))?);
        let dims: [(usize, usize); 5] = [(n0, m), (n1, m), (n2, m), (n3, m), (n0, n1)];
        for (pos, &(nu, nv)) in blocks.iter_mut().zip(&dims) {
            for j in 1..nv {
                for i in 1..nu {
                    if let Some(p) = pos.get_mut(j * (nu + 1) + i) {
                        *p = self.on_geometry(Place::Face(f), *p);
                    }
                }
            }
            for j in 0..nv {
                for i in 0..nu {
                    let c =
                        [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)].map(|(a, b)| pos.get(b * (nu + 1) + a).copied().unwrap_or([f64::NAN; 3]));
                    for q in 0..4 {
                        let Some(nrm) = self.face_normal_at(f, c[q]) else { return Ok(None) };
                        if corner_turn_sign(c[(q + 3) % 4], c[q], c[(q + 1) % 4], nrm)? != Sign::Positive {
                            return Ok(None);
                        }
                    }
                }
            }
        }
        // The shared lines' nodes: the square's corners, the spokes' and the sides' inner nodes.
        let new_node = |w: &mut Self, p: P| -> Result<u32> {
            let v = index(w.points.len())?;
            w.points.push(p);
            w.place.push(Place::Face(f));
            Ok(v)
        };
        let mut corners: Vec<u32> = Vec::with_capacity(4);
        for &p in &corner_pos {
            corners.push(new_node(self, p)?);
        }
        let mut spoke_ids: Vec<Vec<u32>> = Vec::with_capacity(4);
        for (k, spoke) in spokes.iter().enumerate() {
            let mut ids = vec![held[k]];
            for &p in spoke.iter().take(m).skip(1) {
                ids.push(new_node(self, p)?);
            }
            ids.push(corners[k]);
            spoke_ids.push(ids);
        }
        let mut side_ids: Vec<Vec<u32>> = Vec::with_capacity(4);
        for (k, side) in square.iter().enumerate() {
            let mut ids = vec![corners[k]];
            for &p in side.iter().take(n[k]).skip(1) {
                ids.push(new_node(self, p)?);
            }
            ids.push(corners[(k + 1) % 4]);
            side_ids.push(ids);
        }
        let mut out = Grid::new();
        for (b, (pos, &(nu, nv))) in blocks.iter().zip(&dims).enumerate() {
            let fixed = |i: usize, j: usize| -> Option<u32> {
                if b < 4 {
                    match (i, j) {
                        (_, 0) => arcs[b].0.get(i).copied(),
                        (_, _) if j == nv => side_ids[b].get(i).copied(),
                        (0, _) => spoke_ids[b].get(j).copied(),
                        (_, _) if i == nu => spoke_ids[(b + 1) % 4].get(j).copied(),
                        _ => None,
                    }
                } else {
                    match (i, j) {
                        (_, 0) => side_ids[0].get(i).copied(),
                        (_, _) if i == nu => side_ids[1].get(j).copied(),
                        (_, _) if j == nv => side_ids[2].get(nu - i).copied(),
                        (0, _) => side_ids[3].get(nv - j).copied(),
                        _ => None,
                    }
                }
            };
            let mut ids = Vec::with_capacity(pos.len());
            for j in 0..=nv {
                for i in 0..=nu {
                    ids.push(match fixed(i, j) {
                        Some(v) => v,
                        None => new_node(self, pos.get(j * (nu + 1) + i).copied().unwrap_or([f64::NAN; 3]))?,
                    });
                }
            }
            for j in 0..nv {
                for i in 0..nu {
                    let q = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)].map(|(a, c)| ids.get(c * (nu + 1) + a).copied().unwrap_or(0));
                    let bottom = if b < 4 && j == 0 { arcs[b].1.get(i).copied().flatten() } else { None };
                    out.push((q, [bottom, None, None, None]));
                }
            }
        }
        Ok(Some(out))
    }

    /// An O-grid whose sides and arcs differ in count: each block between side `k` (bottom) and
    /// arc `k` (top) in layers, every layer stepping its count down from the finer chain towards
    /// the coarser by the 1:3 edge-refinement template (a quadrilateral with one edge trisected
    /// cut into four through two inner nodes: R. Garimella, *Conformal refinement of unstructured
    /// quadrilateral meshes*, 18th International Meshing Roundtable, 2009, fig. 1(b); R.
    /// Schneiders, *Refining quadrilateral and hexahedral element meshes*, 5th International
    /// Conference on Numerical Grid Generation, 1996). The count steps in as few transition rows
    /// as fit (a template takes three edges of its row into one), each row a whole circle round
    /// the ring, the rows evenly between the side and the arc with plain mapped bands between
    /// them, and each row's templates evenly along it. Each step takes two edges, so a block's
    /// chains must differ by an even count. The layers' nodes are on the block's Coons patch, at
    /// parameters blending from the finer chain's to the coarser's; the cuts take one count
    /// `layers` (at least two per transition row and one more). `None` when a block's counts differ by an odd count or a corner
    /// would not turn left about the face normal.
    fn stepped_ring(
        &mut self,
        f: u32,
        sides: &[(Vec<u32>, Vec<Option<u32>>)],
        arcs: &[(Vec<u32>, Vec<Option<u32>>)],
        ends: &[(u32, u32)],
        layers: usize,
    ) -> Result<Option<Grid>> {
        /// A node of the ring: an existing one, a new one (by its index in `news`), or the inner
        /// node of cut `k` at level `j`.
        #[derive(Clone, Copy)]
        enum Node {
            Id(u32),
            New(usize),
            Cut(usize, usize),
        }
        // Per block: its bottom (side) and top (arc, reversed to run as the side does) nodes.
        let mut chains: Vec<(Vec<u32>, Vec<u32>)> = Vec::with_capacity(4);
        for k in 0..4 {
            let (Some(side), Some(arc)) = (sides.get(k), arcs.get(k)) else { return Ok(None) };
            let top: Vec<u32> = arc.0.iter().rev().copied().collect();
            let (b, t) = (side.0.len() - 1, top.len() - 1);
            if (b + t) % 2 != 0 {
                return Ok(None);
            }
            chains.push((side.0.clone(), top));
        }
        // The templates of each transition row of one block, its count stepping from its finer
        // chain (`fine` edges) to its coarser (`coarse`) in `rows` rows of templates, the counts
        // between in geometric progression, each row taking at most a third of its edges (a
        // template turns three into one); `None` when they do not fit.
        let split = |fine: usize, coarse: usize, rows: usize| -> Option<Vec<usize>> {
            let mut n = fine;
            let mut out = Vec::with_capacity(rows);
            for i in 0..rows {
                let next = if i + 1 == rows {
                    coarse
                } else {
                    let goal = fine as f64 * libm::pow(coarse as f64 / fine as f64, (i + 1) as f64 / rows as f64);
                    let mut g = (goal.round() as usize).min(n);
                    if !(n - g).is_multiple_of(2) {
                        g += 1;
                    }
                    g.clamp((n - 2 * (n / 3)).max(coarse), n)
                };
                if next > n || !(n - next).is_multiple_of(2) || (n - next) / 2 > n / 3 {
                    return None;
                }
                out.push((n - next) / 2);
                n = next;
            }
            (n == coarse).then_some(out)
        };
        // The fewest transition rows every block fits in, the same rows for all four so each row
        // is a whole circle round the ring.
        let most_steps = chains.iter().map(|(b, t)| b.len().abs_diff(t.len()) / 2).max().unwrap_or(0);
        let mut rows_of_steps = 1;
        let reach = |c: &[u32]| c.windows(2).map(|w| dist(self.pt(w[0]), self.pt(w[1]))).sum::<f64>();
        let (long, short) = chains.iter().map(|(b, t)| (reach(b), reach(t))).fold((0.0f64, 0.0f64), |(l, s), (b, t)| (l + b.max(t), s + b.min(t)));
        let steep = self.tapering.contains(&f) && thirds(long / short.max(f64::MIN_POSITIVE)) > 0;
        // A band that narrows a lot: the most whole rows of templates, three edges into one, that
        // every block has, then the fewest rows for what is left.
        let whole = |fine: usize, coarse: usize, rows: u32, rest: usize| -> Option<Vec<usize>> {
            let (mut n, mut out) = (fine, Vec::new());
            for _ in 0..rows {
                if !n.is_multiple_of(3) || n / 3 < coarse {
                    return None;
                }
                n /= 3;
                out.push(n);
            }
            if rest > 0 {
                out.extend(split(n, coarse, rest)?);
            } else if n != coarse {
                return None;
            }
            Some(out)
        };
        let thinned: Option<Vec<Vec<usize>>> = if steep {
            (1..=8u32).rev().find_map(|rows| {
                (0..=4).find_map(|rest| {
                    chains.iter().map(|(b, t)| whole((b.len() - 1).max(t.len() - 1), (b.len() - 1).min(t.len() - 1), rows, rest)).collect()
                })
            })
        } else {
            None
        };
        let plans: Vec<Vec<usize>> = loop {
            if let Some(p) = thinned {
                rows_of_steps = p.first().map_or(1, Vec::len);
                break p;
            }
            let plans: Option<Vec<Vec<usize>>> =
                chains.iter().map(|(b, t)| split((b.len() - 1).max(t.len() - 1), (b.len() - 1).min(t.len() - 1), rows_of_steps)).collect();
            if let Some(p) = plans {
                break p;
            }
            rows_of_steps += 1;
            if rows_of_steps > most_steps.max(1) {
                return Ok(None);
            }
        };
        // The transition rows evenly between the finer chain and the coarser, plain mapped bands
        // between them.
        let levels = layers.max(2 * rows_of_steps + 1);
        // In a band that narrows a lot, each where the elements before it are as much too short along
        // it as those after it are too long.
        let at: Vec<usize> = if steep {
            let edges = |i: usize| -> f64 {
                chains.iter().zip(&plans).map(|((b, t), p)| (b.len().max(t.len()) - 1) as f64 - 2.0 * p.iter().take(i).sum::<usize>() as f64).sum()
            };
            let size = self.size / self.per_edge() as f64;
            let mut at: Vec<usize> = Vec::with_capacity(rows_of_steps);
            for i in 0..rows_of_steps {
                // A row that is not whole leans its neighbours over: it goes where they are square.
                let whole = plans.iter().zip(&chains).all(|(p, (b, t))| {
                    let n = (b.len().max(t.len()) - 1) - 2 * p.iter().take(i).sum::<usize>();
                    p.get(i).is_some_and(|x| 3 * x == n)
                });
                let around = if whole { (edges(i) * edges(i + 1)).sqrt() } else { edges(i) };
                let there = (long - size * around) / (long - short);
                let first = at.last().map_or(1, |x| x + 2);
                let last = levels - 1 - 2 * (rows_of_steps - 1 - i);
                at.push(((there * levels as f64).round().max(0.0) as usize).clamp(first, last.max(first)));
            }
            at
        } else {
            (0..rows_of_steps).map(|i| (i + 1) * levels / (rows_of_steps + 1)).collect()
        };
        // The rows of one block (fine indices surviving to each level) and the templates' starts
        // in each: a transition row's templates evenly along it (a share of the row each, the
        // template in its middle), the others plain.
        let steps = |fine: usize, coarse: usize, plan: &[usize]| -> Option<(Vec<Vec<usize>>, Vec<Vec<usize>>)> {
            let mut rows: Vec<Vec<usize>> = vec![(0..=fine).collect()];
            let mut starts_by_layer: Vec<Vec<usize>> = Vec::with_capacity(levels);
            for j in 0..levels {
                let row = rows.last()?;
                let n = row.len() - 1;
                let t = at.iter().position(|&x| x == j).and_then(|i| plan.get(i)).copied().unwrap_or(0);
                if 3 * t > n {
                    return None;
                }
                let starts: Vec<usize> = (0..t).map(|r| (2 * r * n + n - 3 * t) / (2 * t)).collect();
                let dropped: BTreeSet<usize> = starts.iter().flat_map(|&p| [p + 1, p + 2]).collect();
                let next: Vec<usize> = row.iter().enumerate().filter(|(i, _)| !dropped.contains(i)).map(|(_, &x)| x).collect();
                starts_by_layer.push(starts);
                rows.push(next);
            }
            (rows.last().map(Vec::len) == Some(coarse + 1)).then_some((rows, starts_by_layer))
        };
        // Cut positions by level, the held end exact.
        let cut_pos: Vec<Vec<P>> = ends.iter().map(|&(c, h)| self.cut_line(f, c, h, &even(levels))).collect();
        // The fraction of arc length at each node of `pts`.
        let fractions = |pts: &[P]| -> Vec<f64> {
            let mut acc = vec![0.0];
            for w in pts.windows(2) {
                acc.push(acc.last().copied().unwrap_or(0.0) + dist(w[0], w[1]));
            }
            let total = acc.last().copied().unwrap_or(0.0);
            acc.iter().map(|&a| if total > 0.0 { a / total } else { 0.0 }).collect()
        };
        // The point at fraction `u` along `pts` (fractions `fr`).
        let along = |pts: &[P], fr: &[f64], u: f64| -> P {
            let i = fr.partition_point(|&x| x < u).clamp(1, fr.len().saturating_sub(1).max(1));
            let (Some(&a), Some(&b), Some(&fa), Some(&fb)) = (pts.get(i - 1), pts.get(i), fr.get(i - 1), fr.get(i)) else {
                return pts.first().copied().unwrap_or([f64::NAN; 3]);
            };
            let t = if fb > fa { (u - fa) / (fb - fa) } else { 0.0 };
            add(a, scale(sub(b, a), t))
        };
        let mut news: Vec<P> = Vec::new();
        let mut blocks: Vec<Vec<[Node; 4]>> = Vec::with_capacity(4);
        for (k, (bottom_ids, top_ids)) in chains.iter().enumerate() {
            let bottom: Vec<P> = bottom_ids.iter().map(|&v| self.pt(v)).collect();
            let top: Vec<P> = top_ids.iter().map(|&v| self.pt(v)).collect();
            let (fb, ft) = (fractions(&bottom), fractions(&top));
            let (p00, p10, p01, p11) = (bottom[0], bottom[bottom.len() - 1], top[0], top[top.len() - 1]);
            // The block's Coons patch at (u, s), s from the side (0) to the arc (1).
            let coons = |u: f64, s: f64| -> P {
                let (b, t) = (along(&bottom, &fb, u), along(&top, &ft, u));
                let (l, r) = (add(p00, scale(sub(p01, p00), s)), add(p10, scale(sub(p11, p10), s)));
                let edges = add(add(scale(b, 1.0 - s), scale(t, s)), add(scale(l, 1.0 - u), scale(r, u)));
                let corners =
                    add(add(scale(p00, (1.0 - u) * (1.0 - s)), scale(p10, u * (1.0 - s))), add(scale(p01, (1.0 - u) * s), scale(p11, u * s)));
                sub(edges, corners)
            };
            // Canonical frame: the finer chain at level 0.
            let fine_bottom = bottom_ids.len() >= top_ids.len();
            let (fine_ids, coarse_ids, fine_fr, coarse_fr) =
                if fine_bottom { (bottom_ids, top_ids, &fb, &ft) } else { (top_ids, bottom_ids, &ft, &fb) };
            let (nf, nc) = (fine_ids.len() - 1, coarse_ids.len() - 1);
            // Rows of fine indices, and the templates' starts in each.
            let Some((rows, templates)) = plans.get(k).and_then(|plan| steps(nf, nc, plan)) else { return Ok(None) };
            let Some(last) = rows.last() else { return Ok(None) };
            if last.len() != coarse_ids.len() {
                return Ok(None);
            }
            // Each fine index's parameter on the coarser chain: its survivors' there, linear
            // between them.
            let target = |i: usize| -> f64 {
                let r = last.partition_point(|&x| x < i);
                match (last.get(r), r.checked_sub(1).and_then(|q| last.get(q))) {
                    (Some(&x), _) if x == i => coarse_fr.get(r).copied().unwrap_or(0.0),
                    (Some(&hi), Some(&lo)) => {
                        let (ul, uh, u) = (fine_fr[lo], fine_fr[hi], fine_fr[i]);
                        let w = if uh > ul { (u - ul) / (uh - ul) } else { 0.0 };
                        let (cl, ch) = (coarse_fr.get(r - 1).copied().unwrap_or(0.0), coarse_fr.get(r).copied().unwrap_or(1.0));
                        cl + w * (ch - cl)
                    }
                    _ => fine_fr.get(i).copied().unwrap_or(0.0),
                }
            };
            // The node at canonical level `j` (half levels for the templates' inner nodes) of fine
            // index `i`.
            let mut made: BTreeMap<(usize, usize), Node> = BTreeMap::new();
            let mut node = |j2: usize, i: usize, news: &mut Vec<P>| -> Node {
                if let Some(&n) = made.get(&(j2, i)) {
                    return n;
                }
                let level = j2 / 2;
                let real = if fine_bottom { level } else { levels - level };
                let n = if j2.is_multiple_of(2) && level == 0 {
                    Node::Id(fine_ids[i])
                } else if j2.is_multiple_of(2) && level == levels {
                    let r = last.partition_point(|&x| x < i);
                    Node::Id(coarse_ids.get(r).copied().unwrap_or(0))
                } else if j2.is_multiple_of(2) && (i == 0 || i == nf) {
                    let cut = if i == 0 { k } else { (k + 1) % 4 };
                    Node::Cut(cut, real)
                } else {
                    let sc = j2 as f64 / (2 * levels) as f64;
                    let u = (1.0 - sc) * fine_fr[i] + sc * target(i);
                    news.push(coons(u, if fine_bottom { sc } else { 1.0 - sc }));
                    Node::New(news.len() - 1)
                };
                made.insert((j2, i), n);
                n
            };
            let mut quads: Vec<[Node; 4]> = Vec::new();
            for (j, (row, starts)) in rows.iter().zip(&templates).enumerate() {
                let n = row.len() - 1;
                let (lo, mid, hi) = (2 * j, 2 * j + 1, 2 * j + 2);
                let mut p = 0;
                let mut si = 0;
                while p < n {
                    let q = if starts.get(si) == Some(&p) {
                        si += 1;
                        let [a0, a1, a2, a3] = [row[p], row[p + 1], row[p + 2], row[p + 3]];
                        let (na0, na1, na2, na3) =
                            (node(lo, a0, &mut news), node(lo, a1, &mut news), node(lo, a2, &mut news), node(lo, a3, &mut news));
                        let (pp, qq) = (node(mid, a1, &mut news), node(mid, a2, &mut news));
                        let (aa, bb) = (node(hi, a0, &mut news), node(hi, a3, &mut news));
                        p += 3;
                        vec![[na0, na1, pp, aa], [na1, na2, qq, pp], [na2, na3, bb, qq], [pp, qq, bb, aa]]
                    } else {
                        let (a, b) = (row[p], row[p + 1]);
                        p += 1;
                        vec![[node(lo, a, &mut news), node(lo, b, &mut news), node(hi, b, &mut news), node(hi, a, &mut news)]]
                    };
                    // The finer chain on top turns the canonical frame over: reverse the order.
                    quads.extend(q.into_iter().map(|c| if fine_bottom { c } else { [c[3], c[2], c[1], c[0]] }));
                }
            }
            blocks.push(quads);
        }
        // Inner positions onto the face, then every corner checked before any node is made.
        for p in news.iter_mut() {
            *p = self.on_geometry(Place::Face(f), *p);
        }
        let pos = |n: Node| -> P {
            match n {
                Node::Id(v) => self.pt(v),
                Node::New(i) => news.get(i).copied().unwrap_or([f64::NAN; 3]),
                Node::Cut(k, j) => cut_pos.get(k).and_then(|c| c.get(j)).copied().unwrap_or([f64::NAN; 3]),
            }
        };
        for q in blocks.iter().flatten() {
            let c = q.map(pos);
            for i in 0..4 {
                let Some(n) = self.face_normal_at(f, c[i]) else { return Ok(None) };
                if corner_turn_sign(c[(i + 3) % 4], c[i], c[(i + 1) % 4], n)? != Sign::Positive {
                    return Ok(None);
                }
            }
        }
        // The nodes: each cut's inner ones (shared by the blocks either side), then the new ones.
        let mut cut_ids: Vec<Vec<u32>> = Vec::with_capacity(4);
        for (k, &(c, h)) in ends.iter().enumerate() {
            let mut ids = vec![c];
            for j in 1..levels {
                let v = index(self.points.len())?;
                self.points.push(cut_pos.get(k).and_then(|p| p.get(j)).copied().unwrap_or([f64::NAN; 3]));
                self.place.push(Place::Face(f));
                ids.push(v);
            }
            ids.push(h);
            cut_ids.push(ids);
        }
        let mut new_ids: Vec<u32> = Vec::with_capacity(news.len());
        for &p in &news {
            new_ids.push(index(self.points.len())?);
            self.points.push(p);
            self.place.push(Place::Face(f));
        }
        // The curve of each element edge along a side or an arc.
        let mut on: BTreeMap<(u32, u32), Option<u32>> = BTreeMap::new();
        for (ids, halves) in sides.iter().chain(arcs) {
            for (w, &c) in ids.windows(2).zip(halves) {
                on.insert((w[0].min(w[1]), w[0].max(w[1])), c);
            }
        }
        let id = |n: Node| -> u32 {
            match n {
                Node::Id(v) => v,
                Node::New(i) => new_ids.get(i).copied().unwrap_or(0),
                Node::Cut(k, j) => cut_ids.get(k).and_then(|c| c.get(j)).copied().unwrap_or(0),
            }
        };
        let mut out = Grid::new();
        for q in blocks.iter().flatten() {
            let v = q.map(id);
            let tag = |i: usize| on.get(&(v[i].min(v[(i + 1) % 4]), v[i].max(v[(i + 1) % 4]))).copied().flatten();
            out.push((v, [tag(0), tag(1), tag(2), tag(3)]));
        }
        Ok(Some(out))
    }

    /// The boundary segments of `r` grouped by the interval they span (along u, then along v),
    /// or `None` when a segment spans other than one interval.
    fn interval_groups(&self, r: &Rectilinear) -> Option<Vec<Vec<Vec<u32>>>> {
        let mut groups: BTreeMap<(bool, usize), Vec<Vec<u32>>> = BTreeMap::new();
        for (axis, i, seg) in self.segments(r)? {
            groups.entry((axis, i)).or_default().push(seg);
        }
        Some(groups.into_values().collect())
    }

    /// Space evenly, by arc length, the nodes of every curve along `chains` between the corners
    /// (and held nodes) on it, whatever becomes of the triangles of `grids`: those faces' grids
    /// replace them. Where a triangle that stays stands in a node's way, the free faces' own nodes
    /// about it are smoothed out of it, round after round: the rows of a grid beside a free face
    /// would bend to a node left off its place. The report says when the rounds ran out first.
    fn space_curves(&mut self, chains: &[Vec<u32>], grids: &BTreeSet<u32>) {
        let free = |t: &usize| self.face.get(*t).is_none_or(|f| !grids.contains(f));
        let around = super::Rows::build(self.points.len(), || {
            self.tris.iter().enumerate().filter(|(t, _)| free(t)).flat_map(|(t, tri)| tri.iter().map(move |&v| (v, t as u32)))
        });
        for _ in 0..MAX_SUBPASSES {
            let mut done: BTreeSet<(u32, u32)> = BTreeSet::new();
            let mut blocked: BTreeSet<u32> = BTreeSet::new();
            for side in chains {
                let mut i = 0;
                while i + 1 < side.len() {
                    let c = self.edge_curve(side[i], side[i + 1]);
                    let mut j = i + 1;
                    while j + 1 < side.len() && self.place_of(side[j]) != Place::Corner && self.edge_curve(side[j], side[j + 1]) == c {
                        j += 1;
                    }
                    if let (Some(c), Some(run)) = (c, side.get(i..=j))
                        && done.insert((side[i].min(side[j]), side[i].max(side[j])))
                    {
                        self.space_run(c, run, &around, &mut blocked);
                    }
                    i = j;
                }
            }
            self.report.stopped.spacing = !blocked.is_empty();
            if blocked.is_empty() {
                break;
            }
            self.give_way(&blocked, &around);
        }
    }

    /// Smooth the nodes inside faces about those of `blocked`, two rings out, in the triangles that
    /// stay (`around`): each to the middle of its neighbours where that folds no triangle.
    fn give_way(&mut self, blocked: &BTreeSet<u32>, around: &super::Rows) {
        let beside = |w: &Self, vs: &BTreeSet<u32>| -> BTreeSet<u32> {
            vs.iter().flat_map(|&v| around.of(v)).filter_map(|&t| w.tris.get(t as usize)).flatten().copied().collect()
        };
        let near = beside(self, &beside(self, blocked));
        for v in near {
            let place = self.place_of(v);
            if !matches!(place, Place::Face(_)) || self.fixed.contains(&v) {
                continue;
            }
            let mut ring = beside(self, &BTreeSet::from([v]));
            ring.remove(&v);
            if ring.is_empty() {
                continue;
            }
            let middle = scale(ring.iter().fold([0.0; 3], |s, &u| add(s, self.pt(u))), 1.0 / ring.len() as f64);
            let q = self.on_geometry(place, middle);
            self.move_towards(v, q, around);
        }
    }

    /// Move `v` to `p`, or as far towards it (halves and quarters of the way) as keeps the triangles
    /// `around` it; whether it got there.
    fn move_towards(&mut self, v: u32, p: P, around: &super::Rows) -> bool {
        let (from, place) = (self.pt(v), self.place_of(v));
        for part in [1.0, 0.5, 0.25] {
            let q = if part == 1.0 { p } else { self.on_geometry(place, add(from, scale(sub(p, from), part))) };
            if self.keeps_triangles(v, q, around.of(v), &[]) {
                if let Some(x) = self.points.get_mut(v as usize) {
                    *x = q;
                }
                return part == 1.0;
            }
        }
        false
    }

    /// Move the nodes inside `run` (nodes of curve `c` between two held ones) to even
    /// arc-length steps along the curve between its ends, each where its triangles that stay
    /// (`around`) keep their facing and area; the others, moved as far as they do, are added to
    /// `blocked`.
    fn space_run(&mut self, c: u32, run: &[u32], around: &super::Rows, blocked: &mut BTreeSet<u32>) {
        let (Some(&first), Some(&last)) = (run.first(), run.last()) else { return };
        if self.place_of(first) != Place::Corner || self.place_of(last) != Place::Corner {
            return;
        }
        let Some(curve) = self.curves.get(c as usize) else { return };
        if curve.points.len() < 2 {
            return;
        }
        let closed = curve.closed;
        let mut poly = curve.points.clone();
        if closed && let Some(&p0) = poly.first() {
            poly.push(p0);
        }
        let mut along = vec![0.0];
        for w in poly.windows(2) {
            along.push(along.last().copied().unwrap_or(0.0) + dist(w[0], w[1]));
        }
        let arc = |p: P| curve_arc(&poly, &along, p);
        let (s0, mut s1) = (arc(self.pt(first)), arc(self.pt(last)));
        let m = run.len().saturating_sub(1);
        let total = along.last().copied().unwrap_or(0.0);
        if closed {
            // Round a closed curve the way the run goes: past its second node.
            let next = run.get(1).map_or(s0, |&v| arc(self.pt(v)));
            let ahead = (next - s0).rem_euclid(total) < 0.5 * total;
            let span = if ahead { (s1 - s0).rem_euclid(total) } else { -(s0 - s1).rem_euclid(total) };
            s1 = s0 + span;
        }
        if m < 2 || s0 == s1 || !(total > 0.0) {
            return;
        }
        for (i, &v) in run.iter().enumerate().take(m).skip(1) {
            if self.place_of(v) != Place::Curve(c) || self.fixed.contains(&v) {
                continue;
            }
            let mut s = s0 + (s1 - s0) * i as f64 / m as f64;
            if closed {
                s = s.rem_euclid(total);
            }
            let k = along.partition_point(|&x| x <= s).clamp(1, poly.len() - 1);
            let (Some(&a), Some(&b), Some(&la), Some(&lb)) = (poly.get(k - 1), poly.get(k), along.get(k - 1), along.get(k)) else { continue };
            let t = if lb > la { ((s - la) / (lb - la)).clamp(0.0, 1.0) } else { 0.0 };
            let p = add(a, scale(sub(b, a), t));
            if !self.move_towards(v, p, around) {
                blocked.insert(v);
            }
        }
    }

    /// The submapped grid of `r`: the lattice of its lines and counts inside its loop, on its
    /// boundary nodes and their midpoints (made in `mids`, as the split makes them), or `None`
    /// when the boundary's counts are not the lattice's or a corner would not turn left.
    ///
    /// The lattice is one of indices (Whiteley et al. 1996): each interval between two of `r`'s
    /// lines takes the count of the boundary segments across it, and each boundary node its
    /// place in its segment. A point inside takes each coordinate from its own family of lattice
    /// lines, blended by index between the boundary nodes the line ends on (transfinite
    /// interpolation along it, Gordon and Hall 1973), so nodes facing each other across the face
    /// need not lie level: a line between them leans.
    pub(super) fn submapped_grid(
        &mut self,
        r: &Rectilinear,
        curve_of: &BTreeMap<(u32, u32), Option<u32>>,
        mids: &mut BTreeMap<(u32, u32), u32>,
    ) -> Result<Option<Grid>> {
        let f = r.face;
        // Each loop's nodes with the midpoints, and the curve of each boundary half edge.
        let mut loops: Vec<Vec<u32>> = Vec::with_capacity(r.cycles.len());
        let mut halves: BTreeMap<(u32, u32), Option<u32>> = BTreeMap::new();
        for cycle in &r.cycles {
            let n = cycle.len();
            let mut nodes = Vec::with_capacity(2 * n);
            for i in 0..n {
                let (Some(&a), Some(&b)) = (cycle.get(i), cycle.get((i + 1) % n)) else { return Ok(None) };
                let c = curve_of.get(&(a.min(b), a.max(b))).copied().flatten();
                if self.halve {
                    let m = self.midpoint(a, b, f, curve_of, mids)?;
                    nodes.extend([a, m]);
                    halves.insert((a.min(m), a.max(m)), c);
                    halves.insert((m.min(b), m.max(b)), c);
                } else {
                    nodes.push(a);
                    halves.insert((a.min(b), a.max(b)), c);
                }
            }
            loops.push(nodes);
        }
        let (us, vs) = (&r.us, &r.vs);
        // Per interval between two lines, the edges of the boundary segments across it.
        let mut counts: [Vec<Option<usize>>; 2] = [vec![None; us.len().saturating_sub(1)], vec![None; vs.len().saturating_sub(1)]];
        // Each loop as runs: (along u, the line it lies on, the lines at its ends, its nodes).
        let mut runs: Vec<(bool, usize, usize, usize, Vec<u32>)> = Vec::new();
        for nodes in &loops {
            let n = nodes.len();
            // Start at a node on a line of each family (a corner).
            let Some(start) = (0..n).find(|&i| {
                nodes.get(i).is_some_and(|&v| {
                    let (u, w) = r.uv(self.pt(v));
                    line_of(us, u, r.tol).is_some() && line_of(vs, w, r.tol).is_some()
                })
            }) else {
                return Ok(None);
            };
            let mut run: Vec<u32> = Vec::new();
            for k in 0..=n {
                let Some(&v) = nodes.get((start + k) % n) else { return Ok(None) };
                run.push(v);
                if run.len() < 2 {
                    continue;
                }
                let (Some(&a), Some(&b)) = (run.first(), run.get(1)) else { return Ok(None) };
                let ((ua, va), (_, vb)) = (r.uv(self.pt(a)), r.uv(self.pt(b)));
                let along_u = (vb - va).abs() <= r.tol;
                let (ls, across) = if along_u { (us, vs) } else { (vs, us) };
                let (u, w) = r.uv(self.pt(v));
                let x = if along_u { u } else { w };
                let Some(at) = line_of(ls, x, r.tol) else { continue };
                // A break: the run ends on a line of its own family.
                let (x0, y0) = if along_u { (ua, va) } else { (va, ua) };
                let (Some(from), Some(on)) = (line_of(ls, x0, r.tol), line_of(across, y0, r.tol)) else { return Ok(None) };
                if from.abs_diff(at) != 1 {
                    return Ok(None);
                }
                let edges = run.len() - 1;
                let slot = counts[usize::from(!along_u)].get_mut(from.min(at));
                match slot {
                    Some(Some(c)) if *c != edges => return Ok(None),
                    Some(c) => *c = Some(edges),
                    None => return Ok(None),
                }
                runs.push((along_u, on, from, at, std::mem::take(&mut run)));
                run.push(v);
            }
        }
        // Each line's index in the lattice of the face.
        let offsets = |c: &[Option<usize>]| -> Option<Vec<usize>> {
            let mut at = vec![0usize];
            for x in c {
                at.push(at.last().copied().unwrap_or(0) + (*x)?);
            }
            Some(at)
        };
        let (Some(iu), Some(iv)) = (offsets(&counts[0]), offsets(&counts[1])) else { return Ok(None) };
        let (nu, nv) = (iu.last().copied().unwrap_or(0), iv.last().copied().unwrap_or(0));
        if nu == 0 || nv == 0 || (nu + 1).saturating_mul(nv + 1) > crate::quad::MAX_GRID_NODES {
            return Ok(None);
        }
        let mut on_boundary: BTreeMap<(usize, usize), u32> = BTreeMap::new();
        for (along_u, on, from, at, nodes) in &runs {
            let (Some(&k0), Some(&k1)) = (if *along_u { (iu.get(*from), iu.get(*at)) } else { (iv.get(*from), iv.get(*at)) }) else {
                return Ok(None);
            };
            let Some(&fixed) = (if *along_u { iv.get(*on) } else { iu.get(*on) }) else { return Ok(None) };
            for (k, &v) in nodes.iter().enumerate() {
                let moving = if k1 >= k0 { k0 + k } else { k0 - k };
                let key = if *along_u { (moving, fixed) } else { (fixed, moving) };
                if on_boundary.insert(key, v).is_some_and(|w| w != v) {
                    return Ok(None);
                }
            }
        }
        // Each coarse cell (between two lines each way) inside the face or not.
        let interval = |ix: &[usize], i: usize| ix.partition_point(|&x| x <= i).saturating_sub(1);
        let cell_inside = |i: usize, j: usize| -> bool {
            let (a, b) = (interval(&iu, i), interval(&iv, j));
            match (us.get(a), us.get(a + 1), vs.get(b), vs.get(b + 1)) {
                (Some(&u0), Some(&u1), Some(&v0), Some(&v1)) => r.inside(0.5 * (u0 + u1), 0.5 * (v0 + v1)),
                _ => false,
            }
        };
        let inside =
            |i: isize, j: isize| -> bool { i >= 0 && j >= 0 && (i as usize) < nu && (j as usize) < nv && cell_inside(i as usize, j as usize) };
        // The boundary nodes on each column and each row, by index along it.
        let mut columns: BTreeMap<usize, Vec<(usize, f64)>> = BTreeMap::new();
        let mut rows: BTreeMap<usize, Vec<(usize, f64)>> = BTreeMap::new();
        for (&(i, j), &v) in &on_boundary {
            let (u, w) = r.uv(self.pt(v));
            columns.entry(i).or_default().push((j, u));
            rows.entry(j).or_default().push((i, w));
        }
        // A coordinate along a line at index `k`, blended between the boundary nodes on either
        // side of it.
        let blend = |hits: Option<&Vec<(usize, f64)>>, k: usize| -> Option<f64> {
            let hits = hits?;
            let lo = hits.iter().filter(|h| h.0 < k).max_by_key(|h| h.0)?;
            let hi = hits.iter().filter(|h| h.0 > k).min_by_key(|h| h.0)?;
            let t = (k - lo.0) as f64 / (hi.0 - lo.0) as f64;
            Some(lo.1 + t * (hi.1 - lo.1))
        };
        // Each lattice point an inside cell uses: on the boundary exactly where a cell around it
        // is outside, and then one of the boundary nodes.
        let mut ids: BTreeMap<(usize, usize), u32> = BTreeMap::new();
        let mut fresh: BTreeMap<(usize, usize), P> = BTreeMap::new();
        let mut boundary_points = 0usize;
        for j in 0..=nv {
            for i in 0..=nu {
                let (si, sj) = (i as isize, j as isize);
                let around = [inside(si - 1, sj - 1), inside(si, sj - 1), inside(si - 1, sj), inside(si, sj)];
                if !around.iter().any(|&x| x) {
                    continue;
                }
                let edge = !around.iter().all(|&x| x);
                match (edge, on_boundary.get(&(i, j))) {
                    (true, Some(&v)) => {
                        boundary_points += 1;
                        ids.insert((i, j), v);
                    }
                    (false, None) => {
                        let (Some(u), Some(w)) = (blend(columns.get(&i), j), blend(rows.get(&j), i)) else { return Ok(None) };
                        fresh.insert((i, j), r.at(u, w));
                    }
                    _ => return Ok(None),
                }
            }
        }
        if boundary_points != on_boundary.len() {
            return Ok(None);
        }
        let pos = |k: (usize, usize), ids: &BTreeMap<(usize, usize), u32>| -> Option<P> {
            ids.get(&k).map(|&v| self.pt(v)).or_else(|| fresh.get(&k).copied())
        };
        let cell = |i: usize, j: usize| [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)];
        for j in 0..nv {
            for i in 0..nu {
                if !inside(i as isize, j as isize) {
                    continue;
                }
                let Some(c) = cell(i, j).into_iter().map(|k| pos(k, &ids)).collect::<Option<Vec<P>>>() else { return Ok(None) };
                for k in 0..4 {
                    if corner_turn_sign(c[(k + 3) % 4], c[k], c[(k + 1) % 4], r.n)? != Sign::Positive {
                        return Ok(None);
                    }
                }
            }
        }
        for (k, p) in fresh {
            let v = index(self.points.len())?;
            self.points.push(p);
            self.place.push(Place::Face(f));
            ids.insert(k, v);
        }
        let mut out = Grid::new();
        for j in 0..nv {
            for i in 0..nu {
                if !inside(i as isize, j as isize) {
                    continue;
                }
                let Some(q) = cell(i, j).into_iter().map(|k| ids.get(&k).copied()).collect::<Option<Vec<u32>>>() else { return Ok(None) };
                let [a, b, c, d] = q.as_slice() else { return Ok(None) };
                let q = [*a, *b, *c, *d];
                let on = |x: u32, y: u32| halves.get(&(x.min(y), x.max(y))).copied().flatten();
                out.push((q, [on(q[0], q[1]), on(q[1], q[2]), on(q[2], q[3]), on(q[3], q[0])]));
            }
        }
        Ok(Some(out))
    }

    /// The mapped grid of `s` on its side nodes and their midpoints (made in `mids`, as the split
    /// makes them), or `None` when a corner of it would not turn left about the face normal.
    pub(super) fn mapped_grid(
        &mut self,
        s: &Sided,
        curve_of: &BTreeMap<(u32, u32), Option<u32>>,
        mids: &mut BTreeMap<(u32, u32), u32>,
    ) -> Result<Option<Grid>> {
        let f = s.face;
        // Each side's nodes with the midpoints, and the curve of each half edge.
        let mut nodes: [Vec<u32>; 4] = Default::default();
        let mut halves: [Vec<Option<u32>>; 4] = Default::default();
        for k in 0..4 {
            (nodes[k], halves[k]) = self.grid_chain(&s.sides[k], f, curve_of, mids)?;
        }
        let [bottom, right, mut top, mut left] = nodes;
        let [hb, hr, mut ht, mut hl] = halves;
        top.reverse();
        left.reverse();
        ht.reverse();
        hl.reverse();
        if bottom.len() != top.len() || left.len() != right.len() || bottom.len() < 2 || left.len() < 2 {
            return Ok(None);
        }
        let (nu, nv) = (bottom.len() - 1, left.len() - 1);
        let at = |ids: &[u32]| ids.iter().map(|&v| self.pt(v)).collect::<Vec<P>>();
        let grid = transfinite_grid(&at(&bottom), &at(&right), &at(&top), &at(&left))?;
        // The side nodes keep their ids; the interior ones go onto the face.
        let side_id = |i: usize, j: usize| -> Option<u32> {
            match (i, j) {
                (_, 0) => bottom.get(i).copied(),
                (_, _) if j == nv => top.get(i).copied(),
                (0, _) => left.get(j).copied(),
                (_, _) if i == nu => right.get(j).copied(),
                _ => None,
            }
        };
        let mut pos: Vec<P> = Vec::with_capacity(grid.len());
        for j in 0..=nv {
            for i in 0..=nu {
                pos.push(match side_id(i, j) {
                    Some(v) => self.pt(v),
                    None => self.on_geometry(Place::Face(f), grid.get(j * (nu + 1) + i).copied().unwrap_or([0.0; 3])),
                });
            }
        }
        let corner = |i: usize, j: usize| [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)].map(|(a, b)| b * (nu + 1) + a);
        for j in 0..nv {
            for i in 0..nu {
                let c = corner(i, j).map(|k| pos.get(k).copied().unwrap_or([0.0; 3]));
                for k in 0..4 {
                    let Some(n) = self.face_normal_at(f, c[k]) else { return Ok(None) };
                    if corner_turn_sign(c[(k + 3) % 4], c[k], c[(k + 1) % 4], n)? != Sign::Positive {
                        return Ok(None);
                    }
                }
            }
        }
        let mut ids: Vec<u32> = Vec::with_capacity(pos.len());
        for j in 0..=nv {
            for i in 0..=nu {
                ids.push(match side_id(i, j) {
                    Some(v) => v,
                    None => {
                        let v = index(self.points.len())?;
                        self.points.push(pos.get(j * (nu + 1) + i).copied().unwrap_or([0.0; 3]));
                        self.place.push(Place::Face(f));
                        v
                    }
                });
            }
        }
        let mut out = Grid::with_capacity(nu * nv);
        for j in 0..nv {
            for i in 0..nu {
                let q = corner(i, j).map(|k| ids.get(k).copied().unwrap_or(0));
                let on = |h: &[Option<u32>], k: usize, edge: bool| if edge { h.get(k).copied().flatten() } else { None };
                out.push((q, [on(&hb, i, j == 0), on(&hr, j, i + 1 == nu), on(&ht, i, j + 1 == nv), on(&hl, j, i == 0)]));
            }
        }
        Ok(Some(out))
    }
}
