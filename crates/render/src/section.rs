//! Section views: a plane cuts the drawn model, what lies on one side of it is taken away and the
//! cut is closed with caps, so the inside of a part and the field in it show on the plane.
//!
//! Three pieces, all pure geometry so the window's viewport and the headless pictures cut alike:
//!
//! - [`clip_scene`] keeps the part of every drawn triangle and line on the kept side of the plane
//!   (Sutherland–Hodgman clipping of each polygon against one half-space: I. E. Sutherland,
//!   G. W. Hodgman, *Reentrant polygon clipping*, CACM 17(1):32–42, 1974).
//! - [`mesh_caps`] slices the solid elements: each is split into linear tetrahedra (a quadratic
//!   tetrahedron into eight through its mid-side nodes, so a field varies over the cap as its
//!   nodes say), and each tetrahedron the plane crosses gives a triangle or a quadrilateral whose
//!   corners lie on its edges (the marching-tetrahedra cases: A. Doi, A. Koide, *An efficient
//!   method of triangulating equi-valued surfaces by using tetrahedral cells*, IEICE Trans.
//!   E74(1):214–224, 1991). Each corner keeps the two nodes and the fraction between them, so a
//!   nodal field is interpolated linearly along the edge onto the plane.
//! - [`surface_caps`] closes the cut of a closed tessellated body (a design body that is not
//!   meshed): the plane meets its triangles in segments, chained into closed loops; loops inside
//!   an odd number of others are holes; each region is triangulated by ear clipping with its
//!   holes bridged to the outer loop (D. Eberly, *Triangulation by Ear Clipping*, Geometric
//!   Tools, 2002–2015, §§ 3–5).
//!
//! The plane's normal points to the side taken away. A point exactly on the plane is kept, and
//! counts as kept wherever an edge is classified, so the segments of neighbouring triangles meet
//! at the same points and the loops close.

use std::collections::BTreeMap;

use fieldcraft_model::{Element, ElementKind, Model};

use crate::{Rgb, Scene, SceneLine, SceneTri, Vec3};

/// Most points a cap's loops may have in all: a body tessellated finer is left uncapped (its
/// cut still shows, open). Ear clipping is quadratic in a loop's size.
pub const MAX_CAP_POINTS: usize = 200_000;
/// Most corners one loop may have and still be triangulated.
const MAX_LOOP: usize = 20_000;

/// A section plane: `origin` on it, `normal` (unit) toward the side taken away.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Plane {
    pub origin: Vec3,
    pub normal: Vec3,
}

impl Plane {
    /// The plane through `origin` with normal `normal` (any length); `None` when the normal is
    /// zero or a value is not finite.
    pub fn new(origin: Vec3, normal: Vec3) -> Option<Plane> {
        let normal = normal.normalized()?;
        (origin.is_finite() && normal.is_finite()).then_some(Plane { origin, normal })
    }

    /// Signed distance of `p`: above 0 on the side taken away.
    pub fn distance(&self, p: Vec3) -> f64 {
        (p - self.origin).dot(self.normal)
    }

    /// Whether `p` is taken away.
    fn away(&self, p: Vec3) -> bool {
        self.distance(p) > 0.0
    }

    /// Two unit vectors in the plane, at right angles, with `normal` a right-handed frame.
    fn basis(&self) -> (Vec3, Vec3) {
        let n = self.normal;
        let helper = if n.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
        let u = n.cross(helper).normalized().unwrap_or(Vec3::Y);
        (u, n.cross(u))
    }
}

/// Where edge `a`–`b` meets the plane, from `a`: called only for an edge one end of which is taken
/// away and the other kept, so the denominator is above 0.
fn crossing(plane: &Plane, a: Vec3, b: Vec3) -> f64 {
    let (da, db) = (plane.distance(a), plane.distance(b));
    let t = da / (da - db);
    if t.is_finite() { t.clamp(0.0, 1.0) } else { 0.5 }
}

/// The part of convex polygon `poly` on the kept side of `plane`.
fn clip_polygon(plane: &Plane, poly: &[Vec3]) -> Vec<Vec3> {
    let mut out = Vec::with_capacity(poly.len() + 1);
    for (i, &a) in poly.iter().enumerate() {
        let Some(&b) = poly.get((i + 1) % poly.len()) else { continue };
        if !plane.away(a) {
            out.push(a);
        }
        if plane.away(a) != plane.away(b) {
            // From the kept end, so the crossing does not depend on the direction walked.
            let (k, w) = if plane.away(a) { (b, a) } else { (a, b) };
            out.push(k + (w - k) * crossing(plane, k, w));
        }
    }
    out
}

/// The part of segment `a`–`b` on the kept side of `plane`, as [`clip_scene`] draws it; `None`
/// when all of it is taken away.
pub fn clip_segment(plane: &Plane, a: Vec3, b: Vec3) -> Option<(Vec3, Vec3)> {
    match (plane.away(a), plane.away(b)) {
        (false, false) => Some((a, b)),
        (true, true) => None,
        (false, true) => Some((a, a + (b - a) * crossing(plane, a, b))),
        (true, false) => Some((b + (a - b) * crossing(plane, b, a), b)),
    }
}

/// The part of triangle `p` on the kept side of `plane`, as [`clip_scene`] draws it: the triangle
/// itself, the one or two triangles of its kept piece, or none.
pub fn clip_triangle(plane: &Plane, p: [Vec3; 3]) -> Vec<[Vec3; 3]> {
    match p.iter().filter(|q| plane.away(**q)).count() {
        0 => vec![p],
        3 => Vec::new(),
        _ => {
            let piece = clip_polygon(plane, &p);
            (1..piece.len().saturating_sub(1)).filter_map(|k| Some([*piece.first()?, *piece.get(k)?, *piece.get(k + 1)?])).collect()
        }
    }
}

/// Keep the part of `scene`'s opaque triangles, lines and points on the kept side of `plane`.
/// Translucent fills, labels and the lines drawn over everything (symbols) are left as they are.
pub fn clip_scene(scene: &mut Scene, plane: &Plane) {
    let tris = std::mem::take(&mut scene.tris);
    for t in tris {
        let away = t.p.iter().filter(|p| plane.away(**p)).count();
        match away {
            0 => scene.tris.push(t),
            3 => {}
            _ => {
                let piece = clip_polygon(plane, &t.p);
                for k in 1..piece.len().saturating_sub(1) {
                    if let (Some(&a), Some(&b), Some(&c)) = (piece.first(), piece.get(k), piece.get(k + 1)) {
                        scene.tris.push(SceneTri { p: [a, b, c], normals: t.normals.map(|_| [t.normal_at(a), t.normal_at(b), t.normal_at(c)]), ..t });
                    }
                }
            }
        }
    }
    let lines = std::mem::take(&mut scene.lines);
    for l in lines {
        if let Some((a, b)) = clip_segment(plane, l.a, l.b) {
            scene.lines.push(SceneLine { a, b, ..l });
        }
    }
    scene.points.retain(|p| !plane.away(p.p));
}

/// A point of a mesh cap: on the edge from node `a` to node `b`, at fraction `t` from `a`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CapPoint {
    pub p: Vec3,
    pub a: u32,
    pub b: u32,
    pub t: f64,
}

impl CapPoint {
    /// A nodal field at this point, linear along its edge.
    pub fn value(&self, at: &impl Fn(u32) -> f64) -> f64 {
        let (va, vb) = (at(self.a), at(self.b));
        // A node with weight exactly zero does not count, even when it is undefined.
        if self.t == 0.0 {
            va
        } else if self.t == 1.0 {
            vb
        } else {
            va + (vb - va) * self.t
        }
    }
}

/// A triangle of a mesh cap, of an element of `kind`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CapTri {
    pub p: [CapPoint; 3],
    pub kind: ElementKind,
    pub element: u32,
}

impl CapTri {
    pub fn positions(&self) -> [Vec3; 3] {
        self.p.map(|c| c.p)
    }

    /// A nodal field at the corners.
    pub fn values(&self, at: &impl Fn(u32) -> f64) -> [f64; 3] {
        self.p.map(|c| c.value(at))
    }
}

/// The linear tetrahedra, as positions in the node list, a solid element of `kind` is cut into
/// for slicing; none for shells and line elements.
fn sub_tets(kind: ElementKind) -> &'static [[usize; 4]] {
    match kind {
        ElementKind::Tet4 => &[[0, 1, 2, 3]],
        // The four corner tetrahedra and the inner octahedron cut along the diagonal between the
        // mid-side nodes of edges 1-2 (4) and 3-4 (9), around which nodes 5, 8, 7 and 6 lie in turn.
        ElementKind::Tet10 => &[[0, 4, 6, 7], [4, 1, 5, 8], [6, 5, 2, 9], [7, 8, 9, 3], [4, 9, 5, 8], [4, 9, 8, 7], [4, 9, 7, 6], [4, 9, 6, 5]],
        // Six tetrahedra around the diagonal from node 1 to node 7.
        ElementKind::Hex8 | ElementKind::Hex20 => &[[0, 1, 2, 6], [0, 2, 3, 6], [0, 3, 7, 6], [0, 7, 4, 6], [0, 4, 5, 6], [0, 5, 1, 6]],
        ElementKind::Wedge6 => &[[0, 1, 2, 3], [1, 2, 3, 4], [2, 3, 4, 5]],
        ElementKind::Pyramid5 | ElementKind::Pyramid13 => &[[0, 1, 2, 4], [0, 2, 3, 4]],
        _ => &[],
    }
}

/// The caps of the solid elements `plane` cuts: every element but the `hidden` ones, its nodes at
/// `pos` (a deformed shape's, or `None` for a node not drawn). Elements come in label order.
pub fn mesh_caps(model: &Model, pos: &impl Fn(u32) -> Option<Vec3>, hidden: &std::collections::BTreeSet<u32>, plane: &Plane) -> Vec<CapTri> {
    element_caps(model.elements().iter().filter(|(l, _)| !hidden.contains(l)).map(|(&l, e)| (l, e)), pos, plane)
}

/// [`mesh_caps`], stopping once it has more than `limit` triangles: the caller refuses such a cap, so it is never built whole.
pub fn mesh_caps_within(
    model: &Model,
    pos: &impl Fn(u32) -> Option<Vec3>,
    hidden: &std::collections::BTreeSet<u32>,
    plane: &Plane,
    limit: usize,
) -> Vec<CapTri> {
    caps_within(model.elements().iter().filter(|(l, _)| !hidden.contains(l)).map(|(&l, e)| (l, e)), pos, plane, limit)
}

/// [`mesh_caps`] of the `elements` given with their labels, in their order. An element whose faces only touch
/// the plane gives a cap when it lies on the side taken away.
pub fn element_caps<'a>(elements: impl Iterator<Item = (u32, &'a Element)>, pos: &impl Fn(u32) -> Option<Vec3>, plane: &Plane) -> Vec<CapTri> {
    caps_within(elements, pos, plane, usize::MAX)
}

fn caps_within<'a>(
    elements: impl Iterator<Item = (u32, &'a Element)>,
    pos: &impl Fn(u32) -> Option<Vec3>,
    plane: &Plane,
    limit: usize,
) -> Vec<CapTri> {
    let mut out = Vec::new();
    for (label, e) in elements {
        let tets = sub_tets(e.kind);
        if tets.is_empty() {
            continue;
        }
        let Some(at) = e.nodes.iter().map(|&n| pos(n).map(|p| (n, p))).collect::<Option<Vec<(u32, Vec3)>>>() else { continue };
        // Most elements are far from the plane: skip them on their corners' sides.
        let sides: Vec<bool> = at.iter().map(|(_, p)| plane.away(*p)).collect();
        if sides.iter().all(|s| *s) || sides.iter().all(|s| !*s) {
            continue;
        }
        for tet in tets {
            let Some(v) = tet.iter().map(|&i| at.get(i).copied()).collect::<Option<Vec<(u32, Vec3)>>>() else { continue };
            let (away, kept): (Vec<(u32, Vec3)>, Vec<(u32, Vec3)>) = v.into_iter().partition(|(_, p)| plane.away(*p));
            // Each crossing from its kept end, so a shared edge gives the same point either side.
            let cut = |k: (u32, Vec3), w: (u32, Vec3)| {
                let t = crossing(plane, k.1, w.1);
                CapPoint { p: k.1 + (w.1 - k.1) * t, a: k.0, b: w.0, t }
            };
            let poly: Vec<CapPoint> = match (away.as_slice(), kept.as_slice()) {
                ([w], [k0, k1, k2]) => vec![cut(*k0, *w), cut(*k1, *w), cut(*k2, *w)],
                ([w0, w1, w2], [k]) => vec![cut(*k, *w0), cut(*k, *w1), cut(*k, *w2)],
                // Two each side: the quadrilateral's corners in turn round it.
                ([w0, w1], [k0, k1]) => vec![cut(*k0, *w0), cut(*k0, *w1), cut(*k1, *w1), cut(*k1, *w0)],
                _ => continue,
            };
            for k in 1..poly.len().saturating_sub(1) {
                if let (Some(&a), Some(&b), Some(&c)) = (poly.first(), poly.get(k), poly.get(k + 1)) {
                    out.push(CapTri { p: [a, b, c], kind: e.kind, element: label });
                    if out.len() > limit {
                        return out;
                    }
                }
            }
        }
    }
    out
}

/// A point's identity: its coordinates' bits.
type Key = [u64; 3];

fn key(p: Vec3) -> Key {
    [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
}

/// The triangles closing the cut `plane` makes through a closed tessellated surface (`tris`), all
/// facing along the plane's normal. A surface cut into loops that do not close, or with more than
/// [`MAX_CAP_POINTS`] points on the plane, gives none.
pub fn surface_caps(tris: impl Iterator<Item = [Vec3; 3]>, plane: &Plane) -> Vec<[Vec3; 3]> {
    // The crossing of an edge, by its ends' keys (lower first), computed from that order.
    let mut points: BTreeMap<(Key, Key), Vec3> = BTreeMap::new();
    let mut point = |a: Vec3, b: Vec3| -> (Key, Key) {
        let (ka, kb) = (key(a), key(b));
        let (lo, hi, pl, ph) = if ka <= kb { (ka, kb, a, b) } else { (kb, ka, b, a) };
        points.entry((lo, hi)).or_insert_with(|| {
            // From the kept end.
            let (k, w) = if plane.away(pl) { (ph, pl) } else { (pl, ph) };
            k + (w - k) * crossing(plane, k, w)
        });
        (lo, hi)
    };
    // Segments between edge crossings.
    let mut segments: Vec<((Key, Key), (Key, Key))> = Vec::new();
    for p in tris {
        let away = p.map(|q| plane.away(q));
        let mut ends = Vec::with_capacity(2);
        for i in 0..3 {
            let (a, b) = (p[i], p[(i + 1) % 3]);
            if away[i] != away[(i + 1) % 3] {
                ends.push(point(a, b));
            }
        }
        if let [s, e] = ends.as_slice() {
            segments.push((*s, *e));
        }
        if segments.len() > MAX_CAP_POINTS {
            return Vec::new();
        }
    }
    // Chain the segments into loops: every crossing point is the end of exactly two segments
    // on a closed surface.
    let mut by_end: BTreeMap<(Key, Key), Vec<usize>> = BTreeMap::new();
    for (i, (s, e)) in segments.iter().enumerate() {
        by_end.entry(*s).or_default().push(i);
        by_end.entry(*e).or_default().push(i);
    }
    let mut used = vec![false; segments.len()];
    let (u, v) = plane.basis();
    let flat = |p: Vec3| [(p - plane.origin).dot(u), (p - plane.origin).dot(v)];
    let mut loops: Vec<Vec<[f64; 2]>> = Vec::new();
    for start in 0..segments.len() {
        if used.get(start).copied().unwrap_or(true) {
            continue;
        }
        let Some(&(first, mut at)) = segments.get(start) else { continue };
        if let Some(slot) = used.get_mut(start) {
            *slot = true;
        }
        let mut ring = vec![first];
        let mut closed = false;
        for _ in 0..segments.len() {
            if at == first {
                closed = true;
                break;
            }
            ring.push(at);
            let next = by_end.get(&at).and_then(|ids| ids.iter().copied().find(|&i| !used.get(i).copied().unwrap_or(true)));
            let Some(i) = next else { break };
            if let Some(slot) = used.get_mut(i) {
                *slot = true;
            }
            let Some(&(s, e)) = segments.get(i) else { break };
            at = if s == at { e } else { s };
        }
        if !closed {
            // An open surface, or one that touches the plane along an edge: no cap.
            return Vec::new();
        }
        let ring: Vec<[f64; 2]> = ring.iter().filter_map(|k| points.get(k)).map(|p| flat(*p)).collect();
        let ring = dedup_ring(ring);
        if ring.len() >= 3 && ring.len() <= MAX_LOOP {
            loops.push(ring);
        }
    }
    let lift = |q: [f64; 2]| plane.origin + u * q[0] + v * q[1];
    regions(loops).into_iter().flat_map(|(outer, holes)| ear_clip(&bridge(outer, holes))).map(|t| t.map(lift)).collect()
}

/// `ring` without consecutive repeated points (and the last one if it repeats the first).
fn dedup_ring(mut ring: Vec<[f64; 2]>) -> Vec<[f64; 2]> {
    ring.dedup();
    while ring.len() > 1 && ring.first() == ring.last() {
        ring.pop();
    }
    ring
}

fn area2(ring: &[[f64; 2]]) -> f64 {
    let n = ring.len();
    (0..n)
        .map(|i| {
            let (a, b) = (ring[i], ring[(i + 1) % n]);
            a[0] * b[1] - b[0] * a[1]
        })
        .sum()
}

/// Whether `p` is inside `ring` (even–odd rule).
fn inside(ring: &[[f64; 2]], p: [f64; 2]) -> bool {
    let n = ring.len();
    let mut c = false;
    for i in 0..n {
        let (a, b) = (ring[i], ring[(i + n - 1) % n]);
        if (a[1] > p[1]) != (b[1] > p[1]) && p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0] {
            c = !c;
        }
    }
    c
}

/// The regions the `loops` bound: each loop inside an even number of others is an outer
/// boundary (made counter-clockwise), with the loops directly inside it as its holes (made
/// clockwise).
fn regions(loops: Vec<Vec<[f64; 2]>>) -> Vec<(Vec<[f64; 2]>, Vec<Vec<[f64; 2]>>)> {
    let probe = |l: &Vec<[f64; 2]>| l.first().copied().unwrap_or([0.0, 0.0]);
    let containers: Vec<Vec<usize>> = loops
        .iter()
        .enumerate()
        .map(|(i, l)| (0..loops.len()).filter(|&j| j != i && loops.get(j).is_some_and(|o| inside(o, probe(l)))).collect())
        .collect();
    let depth = |i: usize| containers.get(i).map_or(0, Vec::len);
    let mut out: Vec<(usize, Vec<[f64; 2]>, Vec<Vec<[f64; 2]>>)> = Vec::new();
    for (i, l) in loops.iter().enumerate() {
        if depth(i) % 2 == 0 {
            let mut outer = l.clone();
            if area2(&outer) < 0.0 {
                outer.reverse();
            }
            out.push((i, outer, Vec::new()));
        }
    }
    for (i, l) in loops.iter().enumerate() {
        if depth(i) % 2 == 1 {
            // The deepest outer loop containing it holds it.
            let owner = containers.get(i).and_then(|c| c.iter().copied().filter(|&j| depth(j) % 2 == 0).max_by_key(|&j| depth(j)));
            if let Some(slot) = out.iter_mut().find(|(j, _, _)| Some(*j) == owner) {
                let mut hole = l.clone();
                if area2(&hole) > 0.0 {
                    hole.reverse();
                }
                slot.2.push(hole);
            }
        }
    }
    out.into_iter().map(|(_, o, h)| (o, h)).collect()
}

fn cross(o: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
}

/// Whether segments `p`–`q` and `a`–`b` cross at a point inside both (touching ends do not count).
fn crosses(p: [f64; 2], q: [f64; 2], a: [f64; 2], b: [f64; 2]) -> bool {
    let (d1, d2, d3, d4) = (cross(a, b, p), cross(a, b, q), cross(p, q, a), cross(p, q, b));
    d1 * d2 < 0.0 && d3 * d4 < 0.0
}

/// One loop of `outer` with every hole joined to it by a pair of coincident bridge edges, the
/// holes taken by their largest x first (Eberly § 4): each hole's rightmost point joins the
/// nearest point of the loop so far that it sees.
fn bridge(outer: Vec<[f64; 2]>, mut holes: Vec<Vec<[f64; 2]>>) -> Vec<[f64; 2]> {
    let rightmost = |h: &Vec<[f64; 2]>| h.iter().enumerate().max_by(|a, b| a.1[0].total_cmp(&b.1[0])).map(|(i, p)| (i, *p));
    holes.sort_by(|a, b| rightmost(b).map_or(0.0, |r| r.1[0]).total_cmp(&rightmost(a).map_or(0.0, |r| r.1[0])));
    let mut ring = outer;
    for hole in holes {
        let Some((hi, m)) = rightmost(&hole) else { continue };
        let n = ring.len();
        let visible = |j: usize| -> bool {
            let Some(&c) = ring.get(j) else { return false };
            (0..n).all(|k| {
                let (a, b) = (ring[k], ring[(k + 1) % n]);
                k == j || (k + 1) % n == j || !crosses(m, c, a, b)
            }) && (0..hole.len()).all(|k| {
                let (a, b) = (hole[k], hole[(k + 1) % hole.len()]);
                k == hi || (k + 1) % hole.len() == hi || !crosses(m, c, a, b)
            })
        };
        // The nearest visible point of the ring, preferring those to the right.
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&a, &b| {
            let d = |j: usize| ring.get(j).map_or(f64::INFINITY, |c| (c[0] - m[0]).powi(2) + (c[1] - m[1]).powi(2));
            let right = |j: usize| ring.get(j).is_some_and(|c| c[0] >= m[0]);
            right(b).cmp(&right(a)).then(d(a).total_cmp(&d(b)))
        });
        let Some(j) = order.into_iter().find(|&j| visible(j)) else { continue };
        let mut joined = Vec::with_capacity(n + hole.len() + 2);
        joined.extend_from_slice(ring.get(..=j).unwrap_or_default());
        for k in 0..=hole.len() {
            if let Some(&p) = hole.get((hi + k) % hole.len()) {
                joined.push(p);
            }
        }
        if let Some(&c) = ring.get(j) {
            joined.push(c);
        }
        joined.extend_from_slice(ring.get(j + 1..).unwrap_or_default());
        ring = joined;
    }
    ring
}

/// Ear clipping of a counter-clockwise ring (Eberly § 2): cut off a convex corner whose triangle
/// holds no reflex corner, until a triangle is left. A ring that stops having ears (it crosses
/// itself) is fanned from its first point for what remains.
fn ear_clip(ring: &[[f64; 2]]) -> Vec<[[f64; 2]; 3]> {
    let mut idx: Vec<usize> = (0..ring.len()).collect();
    let mut out = Vec::with_capacity(ring.len());
    let at = |i: usize| ring.get(i).copied().unwrap_or([0.0, 0.0]);
    let mut guard = ring.len().saturating_mul(ring.len()).min(MAX_LOOP * 64);
    let mut k = 0;
    while idx.len() > 3 && guard > 0 {
        guard -= 1;
        let n = idx.len();
        let (ip, ic, inx) = (idx[(k + n - 1) % n], idx[k % n], idx[(k + 1) % n]);
        let (a, b, c) = (at(ip), at(ic), at(inx));
        let convex = cross(a, b, c) > 0.0;
        let empty = convex
            && idx.iter().all(|&j| {
                if j == ip || j == ic || j == inx {
                    return true;
                }
                let p = at(j);
                // Coincident bridge points are corners of the ring, not inside the ear.
                if p == a || p == b || p == c {
                    return true;
                }
                !(cross(a, b, p) >= 0.0 && cross(b, c, p) >= 0.0 && cross(c, a, p) >= 0.0)
            });
        if empty {
            out.push([a, b, c]);
            idx.remove(k % n);
            k = k.saturating_sub(1);
        } else {
            k += 1;
        }
        if k > 2 * n {
            break;
        }
    }
    if idx.len() >= 3 {
        let first = at(idx[0]);
        for w in idx.windows(2).skip(1) {
            out.push([first, at(w[0]), at(w[1])]);
        }
    }
    out
}

/// Scene triangles of the mesh caps, coloured by `color` of each element kind.
pub fn cap_scene(caps: &[CapTri], plane: &Plane, color: &impl Fn(ElementKind) -> Rgb, out: &mut Vec<SceneTri>) {
    out.extend(caps.iter().map(|c| SceneTri::flat(c.positions(), plane.normal, color(c.kind))));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn box_tris(lo: [f64; 3], hi: [f64; 3]) -> Vec<[Vec3; 3]> {
        let c = |i: usize| {
            Vec3::new(if i & 1 == 0 { lo[0] } else { hi[0] }, if i & 2 == 0 { lo[1] } else { hi[1] }, if i & 4 == 0 { lo[2] } else { hi[2] })
        };
        let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
        quads.iter().flat_map(|q| [[c(q[0]), c(q[1]), c(q[2])], [c(q[0]), c(q[2]), c(q[3])]]).collect()
    }

    fn area(t: &[Vec3; 3]) -> f64 {
        (t[1] - t[0]).cross(t[2] - t[0]).len() / 2.0
    }

    #[test]
    fn a_box_cut_through_the_middle_is_capped_with_its_cross_section() {
        let plane = Plane::new(Vec3::new(0.0, 0.3, 0.0), Vec3::Y).unwrap();
        let caps = surface_caps(box_tris([-1.0, -1.0, -2.0], [1.0, 1.0, 2.0]).into_iter(), &plane);
        let total: f64 = caps.iter().map(area).sum();
        assert!((total - 8.0).abs() < 1e-12, "{total}");
        assert!(caps.iter().flatten().all(|p| (p.y - 0.3).abs() < 1e-12));
    }

    #[test]
    fn a_hollow_box_gets_a_cap_with_a_hole() {
        let plane = Plane::new(Vec3::ZERO, Vec3::Y).unwrap();
        let mut tris = box_tris([-2.0, -2.0, -2.0], [2.0, 2.0, 2.0]);
        // The inner box's faces turned inward.
        tris.extend(box_tris([-1.0, -1.0, -1.0], [1.0, 1.0, 1.0]).into_iter().map(|[a, b, c]| [a, c, b]));
        let caps = surface_caps(tris.into_iter(), &plane);
        // The ring between the squares of side 4 and 2: nothing covers the hole.
        let total: f64 = caps.iter().map(area).sum();
        assert!((total - 12.0).abs() < 1e-9, "{total}");
    }

    #[test]
    fn an_open_cut_gives_no_cap() {
        let plane = Plane::new(Vec3::ZERO, Vec3::Y).unwrap();
        let mut tris = box_tris([-1.0, -1.0, -1.0], [1.0, 1.0, 1.0]);
        tris.truncate(10);
        assert!(surface_caps(tris.into_iter(), &plane).is_empty());
    }

    fn one_tet10() -> Model {
        let mut m = Model::default();
        let c = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let mids = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)];
        for (i, p) in c.iter().enumerate() {
            m.set_node(i as u32 + 1, *p).unwrap();
        }
        for (k, (a, b)) in mids.iter().enumerate() {
            let p = [(c[*a][0] + c[*b][0]) / 2.0, (c[*a][1] + c[*b][1]) / 2.0, (c[*a][2] + c[*b][2]) / 2.0];
            m.set_node(k as u32 + 5, p).unwrap();
        }
        m.set_element(1, ElementKind::Tet10, (1..=10).collect()).unwrap();
        m
    }

    #[test]
    fn a_quadratic_tet_cap_carries_a_linear_field_exactly() {
        let m = one_tet10();
        let pos = |l: u32| m.node(l).map(|n| Vec3::from(n.xyz));
        let plane = Plane::new(Vec3::new(0.25, 0.0, 0.0), Vec3::X).unwrap();
        let caps = mesh_caps(&m, &pos, &Default::default(), &plane);
        // The cut is the triangle x = 1/4 of the tetrahedron: legs 3/4, area 9/32.
        let total: f64 = caps.iter().map(|c| area(&c.positions())).sum();
        assert!((total - 9.0 / 32.0).abs() < 1e-12, "{total}");
        // A field 2y + 3z at the nodes is reproduced at every cap corner.
        let f = |l: u32| m.node(l).map_or(f64::NAN, |n| 2.0 * n.xyz[1] + 3.0 * n.xyz[2]);
        for c in &caps {
            for (p, v) in c.positions().iter().zip(c.values(&f)) {
                assert!((v - (2.0 * p.y + 3.0 * p.z)).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn clipping_keeps_the_side_behind_the_plane() {
        let plane = Plane::new(Vec3::ZERO, Vec3::X).unwrap();
        let mut s = Scene::default();
        let p = [Vec3::new(-1.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), Vec3::new(-1.0, 1.0, 0.0)];
        s.tris.push(SceneTri::flat(p, Vec3::Z, Rgb(1, 2, 3)));
        s.lines.push(SceneLine { a: p[0], b: p[1], color: Rgb(0, 0, 0), width: 1.0 });
        clip_scene(&mut s, &plane);
        let total: f64 = s.tris.iter().map(|t| area(&t.p)).sum();
        // The part of the triangle with x ≤ 0: 3/4 of its area 1.
        assert!((total - 0.75).abs() < 1e-12, "{total}");
        assert!(s.tris.iter().flat_map(|t| t.p).all(|q| q.x <= 1e-12));
        assert_eq!(s.lines.first().map(|l| l.b.x), Some(0.0));
    }

    /// A point at a node's end of its edge takes that node's value; the other node, undefined, does not count.
    #[test]
    fn a_cap_point_ignores_an_undefined_node_of_zero_weight() {
        let at = |n: u32| if n == 1 { 1.0 } else { f64::NAN };
        let p = |t: f64| CapPoint { p: Vec3::ZERO, a: 1, b: 2, t };
        assert_eq!(p(0.0).value(&at), 1.0);
        assert!(p(0.5).value(&at).is_nan());
        let flip = |n: u32| if n == 2 { 3.0 } else { f64::NAN };
        assert_eq!(CapPoint { p: Vec3::ZERO, a: 1, b: 2, t: 1.0 }.value(&flip), 3.0);
    }
}
