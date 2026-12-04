//! Imprinting: a free edge of one face that lies on another face becomes an edge of that face
//! too, so the two meet in a T-junction (a leg trimmed against a wall it does not split).
//!
//! 1. **Vertices.** Each vertex of a free edge within the distance of a triangle of another face
//!    is put into that face's triangulation: it becomes the triangle's vertex it is nearest (when
//!    within the snap distance), splits the edge it lies on, or splits the triangle in three.
//! 2. **Segments.** Each free edge whose two ends went into other faces is recovered as a chain
//!    of their edges: from one end, the edge is followed through the fan of triangles round the
//!    current vertex (the one nearest its plane, where sheets meet); where it leaves the fan
//!    through an edge, that edge and the free edge are both split at the crossing (or at the
//!    vertex there, when the crossing is within the snap distance of it), until the far end is
//!    reached. The edge may cross from one face to the next on its way.
//!
//! Only free edges move or split, by at most the distance, and every split keeps the triangles'
//! orientation and faces; a segment that cannot be followed (it leaves the face) is left free and
//! counted. The walk is the straight walk through a triangulation (O. Devillers, S. Pion,
//! M. Teillaud, *Walking in a triangulation*, IJFCS 13(2):181–199, 2002), its crossings
//! inserted as Steiner points on the edges crossed, as a conforming triangulation inserts a
//! segment. Which edge it leaves through is decided by exact orientations ([`wedge`]).
//!
//! The nearest triangles are found through a bounding-box tree over the input triangles (the
//! projection's [`Tree`]), each input triangle listing the triangles split from it: its size
//! follows the triangles, however unevenly the faces are tessellated.

use std::collections::BTreeMap;

use super::{FOLD_COSINE, P, index, normal};
use crate::predicates::{Axis, Point3, Sign, orient2d_projected, snap_to_domain};
use crate::tet::geometry::{Tree, closest_on_triangle};
use crate::vec3::{add, dist, dot, norm, scale, sub};
use crate::{Error, Result};

/// Most steps following one free edge through a face.
const MAX_WALK: usize = 100_000;
/// A vertex snaps onto a vertex or an edge of the triangle it lands in when within this fraction
/// of the triangle's shortest edge (and of the distance). Splitting an equilateral triangle's edge
/// a fifth from its end leaves a triangle with an 11° angle (the law of sines: sin C =
/// 0.2 sin 60° / √0.84); nearer the end it would be a sliver that the remesher only collapses.
const SNAP_FRACTION: f64 = 0.2;

/// A free edge is followed through a triangle only when it lies within [`super::FOLD_ANGLE`] of
/// the triangle's plane: the sine of that angle, from its cosine.
pub(super) fn off_plane() -> f64 {
    (1.0 - FOLD_COSINE * FOLD_COSINE).sqrt()
}

/// What [`imprint`] did.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Imprinted {
    /// Free-edge vertices put into another face.
    pub vertices: usize,
    /// Free edges recovered in another face (each now a junction of three triangles or more).
    pub edges: usize,
    /// Free edges with both ends put into other faces that could not be followed through them.
    pub left: usize,
}

struct Soup<'a> {
    points: &'a mut Vec<P>,
    tris: Vec<[u32; 3]>,
    face: Vec<u32>,
    alive: Vec<bool>,
    /// Per vertex, the triangles (alive or not) that use it.
    vt: Vec<Vec<u32>>,
    /// The tree over the input triangles' boxes, grown by twice the distance: a vertex moves by
    /// at most the distance when it is put into a face, and once more when the vertex it went
    /// into is put into another, so the triangles split from an input triangle stay in its box.
    tree: Tree,
    /// Per triangle, the input triangle it was split from; per input triangle, those split from
    /// it (alive or not).
    origin: Vec<u32>,
    children: Vec<Vec<u32>>,
    distance: f64,
    max_elements: usize,
    live: usize,
    /// Per vertex merged into another ([`Soup::merge`]), the vertex it went into.
    merged: BTreeMap<u32, u32>,
}

impl Soup<'_> {
    fn pt(&self, v: u32) -> P {
        self.points.get(v as usize).copied().unwrap_or([0.0; 3])
    }

    fn tri(&self, t: u32) -> Option<[u32; 3]> {
        if self.alive.get(t as usize) == Some(&true) { self.tris.get(t as usize).copied() } else { None }
    }

    fn face_of(&self, t: u32) -> u32 {
        self.face.get(t as usize).copied().unwrap_or(u32::MAX)
    }

    /// Add triangle `tri` of face `f`, split from input triangle `from`.
    fn add_tri(&mut self, tri: [u32; 3], f: u32, from: u32) -> Result<()> {
        if self.live >= self.max_elements {
            return Err(Error::Limit(format!("imprinting reached the {} elements allowed", self.max_elements)));
        }
        let t = index(self.tris.len())?;
        self.tris.push(tri);
        self.face.push(f);
        self.alive.push(true);
        self.live += 1;
        for v in tri {
            if let Some(l) = self.vt.get_mut(v as usize) {
                l.push(t);
            }
        }
        self.origin.push(from);
        if let Some(c) = self.children.get_mut(from as usize) {
            c.push(t);
        }
        Ok(())
    }

    fn origin_of(&self, t: u32) -> u32 {
        self.origin.get(t as usize).copied().unwrap_or(u32::MAX)
    }

    fn kill(&mut self, t: u32) {
        if let Some(a) = self.alive.get_mut(t as usize)
            && *a
        {
            *a = false;
            self.live -= 1;
        }
    }

    fn add_point(&mut self, p: P) -> Result<u32> {
        let v = index(self.points.len())?;
        self.points.push(p);
        self.vt.push(Vec::new());
        Ok(v)
    }

    /// The live triangles with edge `u`–`v`.
    fn edge_tris(&self, u: u32, v: u32) -> Vec<u32> {
        self.vt.get(u as usize).into_iter().flatten().copied().filter(|&t| self.tri(t).is_some_and(|tri| tri.contains(&v))).collect()
    }

    /// Split every triangle on edge `u`–`v` through vertex `x`.
    fn split_edge(&mut self, u: u32, v: u32, x: u32) -> Result<()> {
        for t in self.edge_tris(u, v) {
            let Some(tri) = self.tri(t) else { continue };
            let Some(k) = (0..3).find(|&k| {
                let (a, b) = (tri[k], tri[(k + 1) % 3]);
                (a == u && b == v) || (a == v && b == u)
            }) else {
                continue;
            };
            let (a, b, c) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
            let (f, from) = (self.face_of(t), self.origin_of(t));
            self.kill(t);
            self.add_tri([a, x, c], f, from)?;
            self.add_tri([x, b, c], f, from)?;
        }
        Ok(())
    }

    /// Split triangle `t` in three through vertex `x`.
    fn split_tri(&mut self, t: u32, x: u32) -> Result<()> {
        let Some([a, b, c]) = self.tri(t) else { return Ok(()) };
        let (f, from) = (self.face_of(t), self.origin_of(t));
        self.kill(t);
        self.add_tri([a, b, x], f, from)?;
        self.add_tri([b, c, x], f, from)?;
        self.add_tri([c, a, x], f, from)
    }

    /// Make vertex `from` vertex `into`: its triangles use `into`, those that collapse go.
    fn merge(&mut self, from: u32, into: u32) {
        let list = self.vt.get(from as usize).cloned().unwrap_or_default();
        for t in list {
            let Some(tri) = self.tri(t) else { continue };
            if tri.contains(&into) {
                self.kill(t);
                continue;
            }
            if let Some(slot) = self.tris.get_mut(t as usize) {
                *slot = tri.map(|v| if v == from { into } else { v });
            }
            if let Some(l) = self.vt.get_mut(into as usize) {
                l.push(t);
            }
        }
        if let Some(l) = self.vt.get_mut(from as usize) {
            l.clear();
        }
        self.merged.insert(from, into);
    }

    /// The live vertex `v` went into, following its merges.
    fn resolve(&self, mut v: u32) -> u32 {
        for _ in 0..=self.merged.len() {
            match self.merged.get(&v) {
                Some(&to) if to != v => v = to,
                _ => break,
            }
        }
        v
    }

    /// The faces of the live triangles at `v`.
    fn faces_at(&self, v: u32) -> Vec<u32> {
        let mut f: Vec<u32> = self.vt.get(v as usize).into_iter().flatten().filter(|&&t| self.tri(t).is_some()).map(|&t| self.face_of(t)).collect();
        f.sort_unstable();
        f.dedup();
        f
    }

    /// The nearest live triangle within the distance of `p` on a face not in `skip`, with the
    /// closest point on it.
    fn nearest(&self, p: P, skip: &[u32]) -> Option<(u32, P)> {
        // Every triangle split from an input triangle has its face.
        let accept = |i: u32| !skip.contains(&self.face_of(i));
        // The nearest live triangle split from input triangle `i` (the lowest on a tie), its
        // squared distance and closest point; none alive is infinitely far.
        let nearest_child = |i: u32| {
            let mut best = (f64::INFINITY, [f64::INFINITY, f64::INFINITY, f64::INFINITY, -1.0]);
            for &t in self.children.get(i as usize).into_iter().flatten() {
                let Some(tri) = self.tri(t) else { continue };
                let x = tri.map(|v| self.pt(v));
                let q = closest_on_triangle(p, x[0], x[1], x[2]);
                let e = sub(q, p);
                let d2 = dot(e, e);
                // The triangle index travels through the f64 exactly (counts are far below 2^53).
                if d2 < best.0 {
                    best = (d2, [q[0], q[1], q[2], f64::from(t)]);
                }
            }
            best
        };
        let r = self.tree.nearest4(p, &accept, &nearest_child)?;
        let q = [r[0], r[1], r[2]];
        (r[3] >= 0.0 && dist(p, q) <= self.distance).then_some((r[3] as u32, q))
    }

    /// How close to a vertex or edge a point snaps onto it, near edges of length `shortest`.
    fn snap(&self, shortest: f64) -> f64 {
        self.distance.min(SNAP_FRACTION * shortest)
    }

    /// Put free vertex `v` into the nearest other face; returns the vertex it became.
    fn attach(&mut self, v: u32) -> Result<Option<u32>> {
        let own = self.faces_at(v);
        if own.is_empty() {
            return Ok(None);
        }
        let p = self.pt(v);
        let Some((t, q)) = self.nearest(p, &own) else { return Ok(None) };
        let Some(tri) = self.tri(t) else { return Ok(None) };
        let x = tri.map(|u| self.pt(u));
        let snap = self.snap(dist(x[0], x[1]).min(dist(x[1], x[2])).min(dist(x[2], x[0])));
        // Snaps move the vertex no further than the distance from where it was.
        let reach = self.distance;
        if let Some(k) = (0..3).filter(|&k| dist(q, x[k]) <= snap && dist(p, x[k]) <= reach).min_by(|&a, &b| dist(q, x[a]).total_cmp(&dist(q, x[b])))
        {
            let w = tri[k];
            self.merge(v, w);
            return Ok(Some(w));
        }
        let on_edge = (0..3)
            .map(|k| {
                let (a, b) = (x[k], x[(k + 1) % 3]);
                (crate::tet::geometry::closest_on_segment(q, a, b), k)
            })
            .filter(|(c, _)| dist(*c, q) <= snap && dist(*c, p) <= reach)
            .min_by(|a, b| dist(a.0, q).total_cmp(&dist(b.0, q)));
        if let Some(pv) = self.points.get_mut(v as usize) {
            *pv = on_edge.map_or(q, |(c, _)| c);
        }
        match on_edge {
            Some((_, k)) => self.split_edge(tri[k], tri[(k + 1) % 3], v)?,
            None => self.split_tri(t, v)?,
        }
        Ok(Some(v))
    }

    /// Follow free edge `a`–`b` (of faces `own`) from `a` through the other faces; whether it
    /// got to `b`.
    fn walk(&mut self, a: u32, b: u32, own: &[u32]) -> Result<bool> {
        let other = |s: &Self, t: u32| s.tri(t).is_some() && !own.contains(&s.face_of(t));
        let mut cur = a;
        for _ in 0..MAX_WALK {
            if cur == b || self.edge_tris(cur, b).iter().any(|&t| other(self, t)) {
                return Ok(true);
            }
            let target = self.pt(b);
            let c = self.pt(cur);
            let d = sub(target, c);
            if norm(d) <= 0.0 {
                return Ok(false);
            }
            // The triangle of the fan round `cur` the edge leaves through: of those whose corner
            // at `cur` it passes through, the one nearest its plane (where sheets meet, the
            // others lie across it).
            let fan: Vec<u32> = self.vt.get(cur as usize).into_iter().flatten().copied().filter(|&t| other(self, t)).collect();
            let mut exit: Option<(f64, u32, u32, P, f64)> = None;
            let off_plane = off_plane();
            for t in fan {
                let Some(tri) = self.tri(t) else { continue };
                let Some(k) = (0..3).find(|&k| tri[k] == cur) else { continue };
                let (p, q) = (tri[(k + 1) % 3], tri[(k + 2) % 3]);
                let (pp, qp) = (self.pt(p), self.pt(q));
                let n = normal(c, pp, qp);
                let off = dot(d, n).abs() / (norm(d) * norm(n)).max(f64::MIN_POSITIVE);
                if off > off_plane || exit.is_some_and(|e| e.0 <= off) {
                    continue;
                }
                let Some(u) = crossing(c, pp, qp, target, n) else { continue };
                let x = add(pp, scale(sub(qp, pp), u));
                // The crossing must lie on what is left of the free edge: ahead of `cur`, and not
                // beyond `b` (by more than the snap distance, where it becomes `b`'s neighbour).
                let along = dot(sub(x, c), d) / norm(d);
                if along <= 0.0 || along > norm(d) + self.snap(dist(pp, qp)) {
                    continue;
                }
                exit = Some((off, p, q, x, dist(pp, qp)));
            }
            let Some((_, p, q, x, len)) = exit else { return Ok(false) };
            let snap = self.snap(len);
            let next = if dist(x, self.pt(p)) <= snap {
                p
            } else if dist(x, self.pt(q)) <= snap {
                q
            } else {
                let nv = self.add_point(x)?;
                self.split_edge(p, q, nv)?;
                nv
            };
            if next == cur {
                return Ok(false);
            }
            // The free edge goes through the crossing too.
            self.split_edge(cur, b, next)?;
            cur = next;
        }
        Ok(false)
    }
}

/// Imprint the free edges of `tris` on the other faces they lie on within `distance`.
pub fn imprint(points: &mut Vec<P>, tris: &mut Vec<[u32; 3]>, face: &mut Vec<u32>, distance: f64, max_elements: usize) -> Result<Imprinted> {
    let mut report = Imprinted::default();
    if !(distance > 0.0 && distance.is_finite()) {
        return Ok(report);
    }
    // The free edges, each with the face of its one triangle.
    let edges = super::edge_list(tris);
    let free: Vec<(u32, u32, u32)> = super::edge_groups(&edges)
        .into_iter()
        .filter(|(_, _, r)| r.len() == 1)
        .filter_map(|(a, b, r)| Some((a, b, *face.get(edges.get(r.start)?.2 as usize)?)))
        .collect();
    if free.is_empty() {
        return Ok(report);
    }
    let reach = 2.0 * distance;
    let boxes: Vec<(P, P)> = tris
        .iter()
        .map(|tri| {
            let x = tri.map(|v| points.get(v as usize).copied().unwrap_or([0.0; 3]));
            ([0, 1, 2].map(|k| x[0][k].min(x[1][k]).min(x[2][k]) - reach), [0, 1, 2].map(|k| x[0][k].max(x[1][k]).max(x[2][k]) + reach))
        })
        .collect();
    let n = points.len();
    let mut soup = Soup {
        points,
        tris: Vec::with_capacity(tris.len()),
        face: Vec::with_capacity(tris.len()),
        alive: Vec::with_capacity(tris.len()),
        vt: vec![Vec::new(); n],
        tree: Tree::build(&boxes),
        origin: Vec::with_capacity(tris.len()),
        children: vec![Vec::new(); tris.len()],
        distance,
        max_elements,
        live: 0,
        merged: BTreeMap::new(),
    };
    for (i, (tri, f)) in tris.iter().zip(face.iter()).enumerate() {
        soup.add_tri(*tri, *f, index(i)?)?;
    }
    // 1. Vertices.
    let mut vertices: Vec<u32> = free.iter().flat_map(|&(a, b, _)| [a, b]).collect();
    vertices.sort_unstable();
    vertices.dedup();
    let mut became: BTreeMap<u32, u32> = BTreeMap::new();
    for v in vertices {
        if let Some(to) = soup.attach(v)? {
            became.insert(v, to);
            report.vertices += 1;
        }
    }
    // 2. Segments.
    for (a, b, f) in free {
        // An end that went into another face, or one already shared with another face (a corner
        // the two faces have in common); followed to the vertex it is now.
        let end = |v: u32| became.get(&v).copied().or_else(|| soup.faces_at(v).iter().any(|&g| g != f).then_some(v)).map(|v| soup.resolve(v));
        let (Some(va), Some(vb)) = (end(a), end(b)) else { continue };
        // Two shared corners and no attachment: the edge was never put into another face.
        if !became.contains_key(&a) && !became.contains_key(&b) {
            continue;
        }
        if va == vb {
            continue;
        }
        if soup.walk(va, vb, &[f])? {
            report.edges += 1;
        } else {
            report.left += 1;
        }
    }
    let (mut new_tris, mut new_face) = (Vec::new(), Vec::new());
    for (t, tri) in soup.tris.iter().enumerate() {
        if soup.alive.get(t) == Some(&true) {
            new_tris.push(*tri);
            new_face.push(soup.face.get(t).copied().unwrap_or(0));
        }
    }
    *tris = new_tris;
    *face = new_face;
    Ok(report)
}

/// The coordinate axis most nearly along `n`: dropping it projects a plane of normal `n` with the
/// least distortion.
fn dominant(n: P) -> Axis {
    if n[0].abs() >= n[1].abs() && n[0].abs() >= n[2].abs() {
        Axis::X
    } else if n[1].abs() >= n[2].abs() {
        Axis::Y
    } else {
        Axis::Z
    }
}

/// When the direction from `c` to `target` lies in the corner of triangle `c, p, q` (normal `n`)
/// at `c`, its edges included, the exact orientations of `p` and of `q` against the line from
/// `c` to `target` (opposite, or one of them zero) and the axis dropped: exact orientation tests
/// ([`crate::predicates`]) in the coordinate plane most nearly the triangle's, the target
/// projected into it.
fn wedge(c: P, p: P, q: P, target: P, n: P) -> Option<(Sign, Sign, Axis)> {
    let drop = dominant(n);
    let point = |x: P| Point3::new(snap_to_domain(x[0]), snap_to_domain(x[1]), snap_to_domain(x[2])).ok();
    let (c, p, q, t) = (point(c)?, point(p)?, point(q)?, point(target)?);
    let o = orient2d_projected(&c, &p, &q, drop);
    let (sp, sq) = (orient2d_projected(&c, &t, &p, drop), orient2d_projected(&c, &t, &q, drop));
    // In the corner: p on the line's right of o's sense or on it, q on its left or on it.
    (o != Sign::Zero && sp != o && sq != -o).then_some((sp, sq, drop))
}

/// Where the line from `c` towards `target` leaves triangle `c, p, q` (normal `n`) through its
/// edge `p`–`q`, as the fraction `u` of the way from `p` to `q`; none when the direction is not in
/// the triangle's corner at `c` ([`wedge`]). The side each end lies on is exact; the values of
/// the orientations (`u = a / (a − b)` for `a`, `b` those of `p` and `q`) only place the point.
fn crossing(c: P, p: P, q: P, target: P, n: P) -> Option<f64> {
    let (sp, sq, drop) = wedge(c, p, q, target, n)?;
    match (sp, sq) {
        // The target is `c` itself, seen along the axis.
        (Sign::Zero, Sign::Zero) => None,
        (Sign::Zero, _) => Some(0.0),
        (_, Sign::Zero) => Some(1.0),
        _ => {
            let (i, j) = drop.projected();
            let orient = |x: P| (target[i] - c[i]) * (x[j] - c[j]) - (target[j] - c[j]) * (x[i] - c[i]);
            let (a, b) = (orient(p), orient(q));
            let u = a / (a - b);
            Some(if u.is_finite() { u.clamp(0.0, 1.0) } else { 0.5 })
        }
    }
}
