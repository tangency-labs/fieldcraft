//! The outline of what a section plane cuts: closed loops round each connected region with its
//! area, perimeter and centroid, and open curves where the plane cuts a skin that bounds nothing.
//!
//! The loops come from the outer surface alone, so no edge between two elements or two triangles
//! inside a region is ever in them. Each surface triangle the plane crosses gives one segment,
//! directed by the triangle's own turn (counter-clockwise seen from outside) so that the material
//! lies to the left of it, seen from the side the plane's normal points to. Two triangles that
//! share an edge run along it in opposite directions, so at every crossed edge of a closed surface
//! as many segments arrive as leave, and following them closes. A loop round material then turns
//! counter-clockwise (its area is above 0) and a loop round a hole clockwise.
//!
//! Areas and centroids are those of a polygon (the shoelace formula and its first moments: P.
//! Bourke, *Calculating the area and centroid of a polygon*, 1988), exact for the triangles given.
//!
//! A point on the plane counts as kept, as in [`crate::section`], here within the rounding of the
//! coordinates: a plane through a layer of nodes cuts just beyond them, and one along a flat face
//! cuts the whole section or nothing, never a part of it.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_model::Model;

use crate::Vec3;
use crate::section::{Plane, inside};

/// Most loops an outline may have: which loop a hole is in is looked for among all of them.
pub const MAX_LOOPS: usize = 4096;

/// A loop whose area is below this share of its perimeter squared is a line (the plane touches
/// the surface along an edge there), not a region: the rounding of an area worked out from
/// coordinates of about 16 digits.
const SLIVER: f64 = 1e-14;

/// A triangle of a surface: its corners by number (the same number is the same point) and where
/// they are, counter-clockwise seen from outside.
pub type Triangle = [(u32, Vec3); 3];

/// A closed curve on the plane.
#[derive(Clone, Debug, PartialEq)]
pub struct Loop {
    /// Its corners in order, the first not repeated: material to the left of the way round.
    pub points: Vec<Vec3>,
    /// The area it encloses.
    pub area: f64,
    pub length: f64,
}

/// A connected cut region.
#[derive(Clone, Debug, PartialEq)]
pub struct Region {
    pub outer: Loop,
    pub holes: Vec<Loop>,
    /// Inside the outer loop and outside the holes.
    pub area: f64,
    pub centroid: Vec3,
}

impl Region {
    /// The length of the outer loop and of the holes.
    pub fn perimeter(&self) -> f64 {
        self.outer.length + self.holes.iter().map(|h| h.length).sum::<f64>()
    }

    /// Whether `p` (taken onto the plane) is in the material of this region.
    pub fn contains(&self, plane: &Plane, p: Vec3) -> bool {
        let flat = Flat::new(plane, plane.origin);
        let q = flat.at(p);
        let within = |l: &Loop| inside(&l.points.iter().map(|p| flat.at(*p)).collect::<Vec<_>>(), q);
        within(&self.outer) && !self.holes.iter().any(within)
    }
}

/// Connected segments that enclose nothing: a cut shell, or a surface with a gap in it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Curve {
    pub length: f64,
    /// The mean of its points, weighted by length.
    pub centre: Vec3,
    /// Every end meets another.
    pub closed: bool,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Outline {
    /// The largest first.
    pub regions: Vec<Region>,
    /// The longest first.
    pub curves: Vec<Curve>,
    /// Loops round a hole that is in no region: the surface is turned inside out there.
    pub stray_holes: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TooManyLoops;

/// A plane and the distance within which a point is on it.
#[derive(Clone, Copy, Debug)]
pub struct Cut {
    plane: Plane,
    tolerance: f64,
}

impl Cut {
    /// Cut by `plane` a surface with points at `points`: a point within the rounding of their
    /// largest coordinate is on it.
    pub fn new(plane: Plane, points: impl Iterator<Item = Vec3>) -> Cut {
        /// Roundings in the few sums and products a distance takes.
        const ROUNDINGS: f64 = 64.0;
        let reach = |p: Vec3| p.x.abs().max(p.y.abs()).max(p.z.abs());
        let largest = points.map(reach).fold(reach(plane.origin), f64::max);
        Cut { plane, tolerance: ROUNDINGS * f64::EPSILON * largest }
    }

    pub fn plane(&self) -> &Plane {
        &self.plane
    }

    fn away(&self, p: Vec3) -> bool {
        self.plane.distance(p) > self.tolerance
    }

    /// Whether the plane cuts between the points `p`.
    pub fn crosses(&self, p: impl Iterator<Item = Vec3>) -> bool {
        let (mut away, mut kept) = (false, false);
        for p in p {
            if self.away(p) { away = true } else { kept = true }
        }
        away && kept
    }

    /// Where the edge from `kept` to `away` meets the plane.
    fn crossing(&self, kept: Vec3, away: Vec3) -> Vec3 {
        let (dk, da) = (self.plane.distance(kept), self.plane.distance(away));
        let t = dk / (dk - da);
        kept + (away - kept) * if t.is_finite() { t.clamp(0.0, 1.0) } else { 0.5 }
    }
}

/// The plane's own coordinates, from `from`: near the section, so no digits are lost.
struct Flat {
    from: Vec3,
    u: Vec3,
    v: Vec3,
}

impl Flat {
    fn new(plane: &Plane, from: Vec3) -> Flat {
        let (u, v) = plane.basis();
        Flat { from, u, v }
    }

    fn at(&self, p: Vec3) -> [f64; 2] {
        [(p - self.from).dot(self.u), (p - self.from).dot(self.v)]
    }

    fn lift(&self, q: [f64; 2]) -> Vec3 {
        self.from + self.u * q[0] + self.v * q[1]
    }
}

/// The segments a plane cuts from a surface, between numbered points.
#[derive(Default)]
struct Segments {
    points: Vec<Vec3>,
    /// From, to.
    ends: Vec<(usize, usize)>,
}

fn segments(cut: &Cut, tris: &[Triangle]) -> Segments {
    let mut out = Segments::default();
    // A crossed edge's point, by its two nodes, the lower first.
    let mut numbers: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    for t in tris {
        let [a, b, c] = *t;
        // One corner stands alone on its side: the way round enters the kept side on one edge
        // and leaves it on another.
        let (mut enters, mut leaves) = (None, None);
        for (p, q) in [(a, b), (b, c), (c, a)] {
            let (from, to) = (cut.away(p.1), cut.away(q.1));
            if from == to || p.0 == q.0 {
                continue;
            }
            let (kept, away) = if from { (q.1, p.1) } else { (p.1, q.1) };
            let n = *numbers.entry((p.0.min(q.0), p.0.max(q.0))).or_insert_with(|| {
                out.points.push(cut.crossing(kept, away));
                out.points.len() - 1
            });
            if from { enters = Some(n) } else { leaves = Some(n) }
        }
        if let (Some(s), Some(e)) = (enters, leaves)
            && s != e
        {
            out.ends.push((s, e));
        }
    }
    out
}

/// The connected groups of `count` points joined by `ends`: per point, the lowest of its group.
fn groups(count: usize, ends: &[(usize, usize)]) -> Vec<usize> {
    let mut parent: Vec<usize> = (0..count).collect();
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while let Some(&p) = parent.get(i)
            && p != i
        {
            // Halve the path on the way up.
            let up = parent.get(p).copied().unwrap_or(p);
            if let Some(slot) = parent.get_mut(i) {
                *slot = up;
            }
            i = up;
        }
        i
    }
    for &(a, b) in ends {
        let (a, b) = (root(&mut parent, a), root(&mut parent, b));
        if let Some(slot) = parent.get_mut(a.max(b)) {
            *slot = a.min(b);
        }
    }
    (0..count).map(|i| root(&mut parent, i)).collect()
}

/// The groups of `segments` for which `take` holds (all of them when `None`), as curves.
fn curves(segments: &Segments, group: &[usize], take: impl Fn(usize) -> bool) -> Vec<Curve> {
    let at = |i: usize| segments.points.get(i).copied().unwrap_or(Vec3::ZERO);
    let mut sums: BTreeMap<usize, (f64, Vec3)> = BTreeMap::new();
    let mut degree: BTreeMap<usize, usize> = BTreeMap::new();
    for &(s, e) in &segments.ends {
        let Some(&g) = group.get(s).filter(|g| take(**g)) else { continue };
        let (a, b) = (at(s), at(e));
        let length = a.dist(b);
        let sum = sums.entry(g).or_insert((0.0, Vec3::ZERO));
        sum.0 += length;
        sum.1 = sum.1 + (a + b) * (0.5 * length);
        *degree.entry(s).or_default() += 1;
        *degree.entry(e).or_default() += 1;
    }
    let open: BTreeSet<usize> = degree.iter().filter(|(_, d)| *d % 2 == 1).filter_map(|(p, _)| group.get(*p).copied()).collect();
    let mut out: Vec<Curve> = sums
        .into_iter()
        .filter(|(_, (length, _))| *length > 0.0)
        .map(|(g, (length, moment))| Curve { length, centre: moment * (1.0 / length), closed: !open.contains(&g) })
        .collect();
    out.sort_by(|a, b| b.length.total_cmp(&a.length));
    out
}

/// The outline `cut` makes through a surface that bounds material (`tris`, each corner's number
/// shared by the triangles that meet there). Where the surface has a gap, what is connected to it
/// is a curve, with no area.
pub fn outline(cut: &Cut, tris: &[Triangle]) -> Result<Outline, TooManyLoops> {
    let segments = segments(cut, tris);
    let group = groups(segments.points.len(), &segments.ends);
    // As many segments leave each point as arrive, or its whole group is open.
    let mut balance: Vec<i64> = vec![0; segments.points.len()];
    let mut leaving: Vec<Vec<usize>> = vec![Vec::new(); segments.points.len()];
    for (i, &(s, e)) in segments.ends.iter().enumerate() {
        if let Some(b) = balance.get_mut(s) {
            *b += 1;
        }
        if let Some(b) = balance.get_mut(e) {
            *b -= 1;
        }
        if let Some(l) = leaving.get_mut(s) {
            l.push(i);
        }
    }
    let gaps: BTreeSet<usize> = balance.iter().zip(&group).filter(|(b, _)| **b != 0).map(|(_, g)| *g).collect();
    let curves = curves(&segments, &group, |g| gaps.contains(&g));

    let Some(&from) = segments.points.first() else { return Ok(Outline::default()) };
    let flat = Flat::new(cut.plane(), from);
    let at: Vec<[f64; 2]> = segments.points.iter().map(|p| flat.at(*p)).collect();
    let mut used = vec![false; segments.ends.len()];
    let mut loops: Vec<Ring> = Vec::new();
    for start in 0..segments.ends.len() {
        let Some(&(first, _)) = segments.ends.get(start) else { continue };
        if used.get(start).copied().unwrap_or(true) || group.get(first).is_none_or(|g| gaps.contains(g)) {
            continue;
        }
        let ring = Ring::new(walk(&segments.ends, &leaving, &at, &mut used, start), &segments.points, &at);
        if let Some(ring) = ring {
            loops.push(ring);
        }
        if loops.len() > MAX_LOOPS {
            return Err(TooManyLoops);
        }
    }
    let (regions, stray_holes) = regions(loops, &flat);
    Ok(Outline { regions, curves, stray_holes })
}

/// The curves `cut` makes through a skin that bounds nothing (shells, by their mid-surface).
pub fn skin(cut: &Cut, tris: &[Triangle]) -> Vec<Curve> {
    let segments = segments(cut, tris);
    let group = groups(segments.points.len(), &segments.ends);
    curves(&segments, &group, |_| true)
}

/// Follow unused segments from segment `start` until its first point comes round again: the
/// points passed. Where several leave a point (regions that touch there) the one furthest to the
/// left is taken, which keeps to the material it came along.
fn walk(ends: &[(usize, usize)], leaving: &[Vec<usize>], at: &[[f64; 2]], used: &mut [bool], start: usize) -> Vec<usize> {
    let mut ring = Vec::new();
    let mut way = [0.0, 0.0];
    let mut i = start;
    let Some(&(first, _)) = ends.get(start) else { return ring };
    for _ in 0..ends.len() {
        let Some(&(s, e)) = ends.get(i) else { break };
        if let Some(slot) = used.get_mut(i) {
            *slot = true;
        }
        ring.push(s);
        if e == first {
            break;
        }
        let direction = |s: usize, e: usize| match (at.get(s), at.get(e)) {
            (Some(a), Some(b)) => [b[0] - a[0], b[1] - a[1]],
            _ => [0.0, 0.0],
        };
        let d = direction(s, e);
        if d != [0.0, 0.0] {
            way = d;
        }
        // Grows with the angle turned to the left: −2 straight back by the right, 0 straight on,
        // 2 straight back by the left.
        let turn = |j: usize| {
            let [x, y] = ends.get(j).map_or([0.0, 0.0], |&(s, e)| direction(s, e));
            let (sine, cosine) = (way[0] * y - way[1] * x, way[0] * x + way[1] * y);
            let length = (sine * sine + cosine * cosine).sqrt();
            let rest = if length > 0.0 { 1.0 - cosine / length } else { 0.0 };
            if sine < 0.0 { -rest } else { rest }
        };
        let free = leaving.get(e).into_iter().flatten().copied().filter(|&j| !used.get(j).copied().unwrap_or(true));
        let Some(next) = free.max_by(|&a, &b| turn(a).total_cmp(&turn(b)).then(b.cmp(&a))) else { break };
        i = next;
    }
    ring
}

/// A loop with its corners on the plane, and its area and first moments with their sign.
struct Ring {
    points: Vec<Vec3>,
    flat: Vec<[f64; 2]>,
    area: f64,
    moment: [f64; 2],
    length: f64,
}

impl Ring {
    /// `None` for a loop that encloses nothing.
    fn new(numbers: Vec<usize>, points: &[Vec3], at: &[[f64; 2]]) -> Option<Ring> {
        let mut corners: Vec<(Vec3, [f64; 2])> = numbers.into_iter().filter_map(|n| Some((*points.get(n)?, *at.get(n)?))).collect();
        // A plane through a node crosses all its edges at the node.
        corners.dedup_by(|a, b| a.0 == b.0);
        while corners.len() > 1 && corners.first().map(|c| c.0) == corners.last().map(|c| c.0) {
            corners.pop();
        }
        let (points, flat): (Vec<Vec3>, Vec<[f64; 2]>) = corners.into_iter().unzip();
        // From the loop's own first corner, so a small loop far away loses no digits.
        let from = *flat.first()?;
        let (mut area, mut moment, mut length) = (0.0, [0.0, 0.0], 0.0);
        for (a, b) in flat.iter().zip(flat.iter().cycle().skip(1)) {
            let (a, b) = ([a[0] - from[0], a[1] - from[1]], [b[0] - from[0], b[1] - from[1]]);
            let cross = a[0] * b[1] - b[0] * a[1];
            area += cross / 2.0;
            moment = [moment[0] + (a[0] + b[0]) * cross / 6.0, moment[1] + (a[1] + b[1]) * cross / 6.0];
            let (x, y) = (b[0] - a[0], b[1] - a[1]);
            length += (x * x + y * y).sqrt();
        }
        let moment = [moment[0] + from[0] * area, moment[1] + from[1] * area];
        (area.abs() > SLIVER * length * length).then_some(Ring { points, flat, area, moment, length })
    }

    /// Two corners of the smallest box round it.
    fn bounds(&self) -> ([f64; 2], [f64; 2]) {
        self.flat.iter().fold(([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]), |(lo, hi), p| {
            ([lo[0].min(p[0]), lo[1].min(p[1])], [hi[0].max(p[0]), hi[1].max(p[1])])
        })
    }

    /// The middle of its longest side: on the loop, and away from corners it may share.
    fn probe(&self) -> [f64; 2] {
        let sides = self.flat.iter().zip(self.flat.iter().cycle().skip(1));
        let length = |(a, b): &(&[f64; 2], &[f64; 2])| (a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]);
        let longest = sides.max_by(|a, b| length(a).total_cmp(&length(b)));
        longest.map_or([0.0, 0.0], |(a, b)| [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0])
    }

    fn into_loop(self) -> Loop {
        Loop { points: self.points, area: self.area.abs(), length: self.length }
    }
}

/// The loops round material, each with the holes in it (a hole is in the smallest that holds it),
/// and how many holes are in none.
fn regions(loops: Vec<Ring>, flat: &Flat) -> (Vec<Region>, usize) {
    let (outers, holes): (Vec<Ring>, Vec<Ring>) = loops.into_iter().partition(|l| l.area > 0.0);
    let mut out: Vec<(Ring, Vec<Ring>)> = outers.into_iter().map(|o| (o, Vec::new())).collect();
    out.sort_by(|a, b| a.0.area.total_cmp(&b.0.area));
    let bounds: Vec<_> = out.iter().map(|(o, _)| o.bounds()).collect();
    let mut stray = 0;
    for hole in holes {
        let p = hole.probe();
        let boxed = |(lo, hi): &([f64; 2], [f64; 2])| (0..2).all(|k| lo[k] <= p[k] && p[k] <= hi[k]);
        let owner = out.iter().zip(&bounds).position(|((o, _), b)| o.area >= -hole.area && boxed(b) && inside(&o.flat, p));
        if let Some((_, held)) = owner.and_then(|i| out.get_mut(i)) {
            held.push(hole);
        } else {
            stray += 1;
        }
    }
    let mut regions: Vec<Region> = out
        .into_iter()
        .filter_map(|(outer, holes)| {
            let all = || std::iter::once(&outer).chain(&holes);
            let area: f64 = all().map(|l| l.area).sum();
            if !(area > 0.0) {
                return None;
            }
            let moment = all().fold([0.0, 0.0], |m, l| [m[0] + l.moment[0], m[1] + l.moment[1]]);
            let centroid = flat.lift(moment.map(|m| m / area));
            Some(Region { area, centroid, outer: outer.into_loop(), holes: holes.into_iter().map(Ring::into_loop).collect() })
        })
        .collect();
    regions.sort_by(|a, b| b.area.total_cmp(&a.area));
    (regions, stray)
}

/// What a cut meets of a mesh.
#[derive(Clone, Debug, Default)]
pub struct MeshSkin {
    /// The solid elements' faces that no other of them shares.
    pub solids: Vec<Triangle>,
    /// The shells, by their mid-surface.
    pub shells: Vec<Triangle>,
    /// Some face is curved or may be (a quadratic element's): its triangles are flat.
    pub flattened: bool,
}

/// The triangles an element face with these many nodes (corners first, then the mid-side nodes in
/// the same order) is measured as: through its mid-side nodes, which both faces at an edge share.
fn face_triangles(nodes: usize) -> &'static [[usize; 3]] {
    match nodes {
        3 => &[[0, 1, 2]],
        4 => &[[0, 1, 2], [0, 2, 3]],
        6 => &[[0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5]],
        8 => &[[0, 4, 7], [1, 5, 4], [2, 6, 5], [3, 7, 6], [4, 5, 6], [4, 6, 7]],
        _ => &[],
    }
}

/// The skin of the elements `cut` meets, those `take` takes, with their nodes at `pos`.
pub fn mesh_skin(model: &Model, pos: &impl Fn(u32) -> Option<Vec3>, take: &impl Fn(u32) -> bool, cut: &Cut) -> MeshSkin {
    let mut out = MeshSkin::default();
    // The faces of the solids cut, by their corners in order: a face the plane crosses is a face
    // of cut elements only, so an inner one is met twice.
    let mut faces: BTreeMap<[u32; 4], (Vec<(u32, Vec3)>, usize)> = BTreeMap::new();
    for (_, e) in model.elements().iter().filter(|(l, _)| take(**l)) {
        let dimension = e.kind.dimension();
        if dimension < 2 {
            continue;
        }
        let Some(at) = e.nodes.iter().map(|&n| pos(n).map(|p| (n, p))).collect::<Option<Vec<(u32, Vec3)>>>() else { continue };
        if !cut.crosses(at.iter().map(|n| n.1)) {
            continue;
        }
        out.flattened |= e.kind.is_quadratic();
        // A shell's second face is its first from the other side.
        let sides = e.kind.faces().iter().take(if dimension == 2 { 1 } else { usize::MAX });
        for local in sides {
            let nodes: Vec<(u32, Vec3)> = local.iter().filter_map(|&i| at.get(i).copied()).collect();
            if nodes.len() != local.len() || !cut.crosses(nodes.iter().map(|n| n.1)) {
                continue;
            }
            if dimension == 2 {
                push_face(&mut out.shells, &nodes);
                continue;
            }
            let corners = if matches!(nodes.len(), 3 | 6) { 3 } else { 4 };
            let mut key = [u32::MAX; 4];
            for (k, n) in key.iter_mut().zip(nodes.iter().take(corners)) {
                *k = n.0;
            }
            key.sort_unstable();
            faces.entry(key).or_insert((nodes, 0)).1 += 1;
        }
    }
    for (nodes, _) in faces.into_values().filter(|(_, count)| *count == 1) {
        push_face(&mut out.solids, &nodes);
    }
    out
}

fn push_face(out: &mut Vec<Triangle>, nodes: &[(u32, Vec3)]) {
    out.extend(face_triangles(nodes.len()).iter().filter_map(|t| {
        let [a, b, c] = t.map(|i| nodes.get(i).copied());
        Some([a?, b?, c?])
    }));
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The twelve triangles of the box from `lo` to `hi`, its corners numbered from `first`;
    /// `inward` turns them round (a hole's wall).
    fn cuboid(lo: [f64; 3], hi: [f64; 3], first: u32, inward: bool) -> Vec<Triangle> {
        let p = |i: u32| {
            let pick = |k: u32| if (i >> k) & 1 == 1 { hi[k as usize] } else { lo[k as usize] };
            (first + i, Vec3::new(pick(0), pick(1), pick(2)))
        };
        let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
        let tris = quads.into_iter().flat_map(|[a, b, c, d]| [[a, b, c], [a, c, d]]);
        tris.map(|[a, b, c]| if inward { [p(a), p(c), p(b)] } else { [p(a), p(b), p(c)] }).collect()
    }

    fn at_x(x: f64, tris: &[Triangle]) -> (Cut, Outline) {
        let plane = Plane::new(Vec3::new(x, 0.0, 0.0), Vec3::X).unwrap();
        let cut = Cut::new(plane, tris.iter().flatten().map(|p| p.1));
        let o = outline(&cut, tris).unwrap();
        (cut, o)
    }

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() < 1e-9, "{a} is not {b}");
    }

    #[test]
    fn a_box_and_a_hollow_box_measure_as_their_rectangles() {
        let mut tris = cuboid([0.0; 3], [12.0, 8.0, 4.0], 0, false);
        let (_, o) = at_x(5.0, &tris);
        assert_eq!((o.regions.len(), o.curves.len()), (1, 0));
        let r = &o.regions[0];
        close(r.area, 32.0);
        close(r.perimeter(), 24.0);
        assert!(r.centroid.dist(Vec3::new(5.0, 4.0, 2.0)) < 1e-9, "{:?}", r.centroid);
        // A closed void inside, off the centre.
        tris.extend(cuboid([1.0, 1.0, 1.0], [11.0, 3.0, 3.0], 8, true));
        let (cut, o) = at_x(5.0, &tris);
        let r = &o.regions[0];
        assert_eq!((o.regions.len(), r.holes.len()), (1, 1));
        close(r.area, 28.0);
        close(r.perimeter(), 32.0);
        close(r.centroid.y, (32.0 * 4.0 - 4.0 * 2.0) / 28.0);
        assert!(r.contains(cut.plane(), Vec3::new(9.0, 6.0, 2.0)) && !r.contains(cut.plane(), Vec3::new(5.0, 2.0, 2.0)));
        // An island in the void is a region of its own.
        tris.extend(cuboid([2.0, 1.5, 1.5], [10.0, 2.5, 2.5], 16, false));
        let (_, o) = at_x(5.0, &tris);
        assert_eq!(o.regions.iter().map(|r| r.holes.len()).collect::<Vec<_>>(), [1, 0]);
        close(o.regions[1].area, 1.0);
        // The other way round the normal, the same.
        let plane = Plane::new(Vec3::new(5.0, 0.0, 0.0), -Vec3::X).unwrap();
        let flipped = outline(&Cut::new(plane, tris.iter().flatten().map(|p| p.1)), &tris).unwrap();
        close(flipped.regions[0].area, 28.0);
        assert_eq!(flipped.regions.len(), 2);
    }

    /// On a flat end the plane takes the whole section or nothing, whatever the rounding.
    #[test]
    fn a_plane_along_a_face_cuts_all_or_nothing() {
        let mut tris = cuboid([0.1 + 0.2, 0.0, 0.0], [12.0, 8.0, 4.0], 0, false);
        // One corner of that end is one rounding further in.
        for p in tris.iter_mut().flatten().filter(|p| p.0 == 0) {
            p.1.x = 0.3;
        }
        for x in [0.3, 0.1 + 0.2] {
            let (_, o) = at_x(x, &tris);
            assert_eq!(o.regions.len(), 1);
            close(o.regions[0].area, 32.0);
        }
        assert_eq!(at_x(12.0, &tris).1, Outline::default());
        assert_eq!(at_x(20.0, &tris).1, Outline::default());
    }

    /// Two boxes that share one long edge touch at a point of the section: two regions.
    #[test]
    fn regions_that_touch_at_a_point_stay_apart() {
        let mut tris = cuboid([0.0; 3], [2.0, 1.0, 1.0], 0, false);
        // Corners 0 and 1 of the second box are 6 and 7 of the first.
        let second = cuboid([0.0, 1.0, 1.0], [2.0, 2.0, 2.0], 10, false);
        tris.extend(second.into_iter().map(|t| t.map(|(n, p)| (if n < 12 { n - 4 } else { n }, p))));
        let (_, o) = at_x(1.0, &tris);
        assert_eq!(o.regions.len(), 2);
        for r in &o.regions {
            close(r.area, 1.0);
            close(r.perimeter(), 4.0);
        }
    }

    #[test]
    fn a_surface_with_a_gap_has_a_length_and_no_area() {
        let tris = cuboid([0.0; 3], [12.0, 8.0, 4.0], 0, false);
        // Without the side y = 8.
        let open: Vec<Triangle> = tris.iter().filter(|t| !t.iter().all(|p| p.1.y == 8.0)).copied().collect();
        let (cut, o) = at_x(5.0, &open);
        assert!(o.regions.is_empty());
        assert_eq!(o.curves.len(), 1);
        close(o.curves[0].length, 20.0);
        assert!(!o.curves[0].closed);
        // As a skin the whole box closes, still without an area.
        let round = skin(&cut, &tris);
        assert!(round.len() == 1 && round[0].closed);
        close(round[0].length, 24.0);
    }

    /// A polygon of n sides in a circle has the area n/2 sin(2π/n) r²: the error falls as 1/n².
    #[test]
    fn a_faceted_cylinder_converges_to_the_circle() {
        let area = |n: u32| {
            let p = |i: u32, end: u32| {
                let a = std::f64::consts::TAU * f64::from(i % n) / f64::from(n);
                (i % n + end * n, Vec3::new(f64::from(end), a.cos(), a.sin()))
            };
            let mut tris = Vec::new();
            for i in 0..n {
                let (a, b, c, d) = (p(i, 0), p(i + 1, 0), p(i + 1, 1), p(i, 1));
                tris.extend([[a, c, d], [a, b, c]]);
            }
            // The ends are not cut, so they may be left open.
            let (_, o) = at_x(0.5, &tris);
            assert_eq!(o.regions.len(), 1, "{n}");
            o.regions[0].area
        };
        let error = |n: u32| (std::f64::consts::PI - area(n)) / std::f64::consts::PI;
        assert!(error(32) > 0.0 && error(32) < 0.01);
        assert!((error(32) / error(64) - 4.0).abs() < 0.05, "{} {}", error(32), error(64));
    }
}
