//! Virtual topology: a face split in two along its curve through a plane, for meshing only.
//!
//! A partition cuts whole bodies into cells with the kernel; a [`FaceSplit`] splits one face of
//! a body along the curve where a plane crosses it, in what the meshers take from the body (the
//! B-rep is unchanged): the face's triangles are cut along the plane, the pieces on the plane's
//! negative side are `split:<name>:a` and the others `split:<name>:b` (the partition's
//! convention), both on the face's surface, and the cut is a new edge between them, so the
//! meshers put a row of nodes along it. Edges of the face that the plane crosses are cut there
//! too. Splits apply after the merges ([`crate::virtual_faces`]), by persistent names, whenever
//! the design is opened; a merge cannot name a split face.

use std::collections::BTreeMap;

use crate::edges::EDGE_TOLERANCE;
use crate::{Design, Error, Face, FeatureError, Result, Shape, SurfaceMesh};

/// The largest coordinate a split plane may have.
const MAX_COORD: f64 = 1e9; // unit-factors: a cap on hostile input
/// A split plane's normal must be longer than this.
const MIN_NORMAL: f64 = 1e-12; // unit-factors: the length of a direction vector
/// A point within this of the plane, relative to the coordinates' size, is on it.
const ON_PLANE: f64 = 1e-12; // unit-factors: relative to the coordinates' size

/// Most splits a design takes.
pub const MAX_SPLITS: usize = 1024;

/// A face of a body split by a plane.
#[derive(Debug, Clone, PartialEq)]
pub struct FaceSplit {
    /// Names the two faces (`split:<name>:a|b`).
    pub name: String,
    pub body: String,
    pub face: String,
    /// A point on the plane and its normal (any length but zero).
    pub point: [f64; 3],
    pub normal: [f64; 3],
}

/// A split of one face of a [`Shape`] by a plane: see [`Shape::split_face`].
#[derive(Debug, Clone, PartialEq, Default)]
pub struct PlaneSplit {
    pub name: String,
    pub face: String,
    pub point: [f64; 3],
    pub normal: [f64; 3],
    /// More planes (a point and a normal each): the `b` side is then what lies on the positive
    /// side of every plane, a convex region of the face (a sector between two planes through an
    /// axis, the inside of a many-sided ring), and the `a` side the rest.
    pub within: Vec<([f64; 3], [f64; 3])>,
}

/// Most planes one [`PlaneSplit`] takes.
const MAX_PLANES: usize = 1024;
/// The face number the part of a region a further plane leaves out has while it is cut.
const LEFT_OUT: u32 = u32::MAX;

/// One split as a body applies it: the face it cuts (kept as the `a` side), the `b` face's
/// index, the plane (unit normal) and any more planes the `b` side is within.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Cut {
    a: u32,
    b: u32,
    point: [f64; 3],
    normal: [f64; 3],
    within: Vec<([f64; 3], [f64; 3])>,
}

impl Cut {
    pub(crate) fn faces(&self) -> (u32, u32) {
        (self.a, self.b)
    }
}

fn signed(c: &Cut, p: [f64; 3]) -> f64 {
    (0..3).map(|k| (p[k] - c.point[k]) * c.normal[k]).sum()
}

impl Design {
    /// The design with `splits` applied in order (after its partitions and merges). A split that
    /// fails (a body or face that is not there, a plane that does not cross the face) is listed
    /// in [`Design::errors`] (feature `split <name>`) and changes nothing. A split on a solid a
    /// midsurface stands for waits for the solid to come back.
    pub fn split(mut self, splits: &[FaceSplit]) -> Result<Design> {
        if splits.len() > MAX_SPLITS {
            return Err(Error::Invalid(format!("a design takes at most {MAX_SPLITS} face splits")));
        }
        for sp in splits {
            // The solid is out of the design while a midsurface stands for it.
            if self.midsurface_stands_for(&sp.body) {
                continue;
            }
            let feature = format!("split {}", sp.name);
            let Some(body) = self.bodies.iter_mut().find(|b| b.name == sp.body) else {
                self.errors.push(FeatureError { feature, message: format!("no body `{}`", sp.body), bodies: vec![sp.body.clone()] });
                continue;
            };
            match body.split_face(&sp.name, &sp.face, sp.point, sp.normal) {
                Ok(split) => *body = split,
                Err(e) => self.errors.push(FeatureError { feature, message: e.to_string(), bodies: vec![sp.body.clone()] }),
            }
        }
        if self.bodies.iter().any(|b| !b.cuts.is_empty()) {
            let opened = self.source.iter().map(|s| self.bodies.iter().find(|b| b.name == s.name).unwrap_or(s).clone()).collect();
            self.opened = std::sync::Arc::new(opened);
        }
        Ok(self)
    }
}

impl Shape {
    /// This shape with face `face` split along the plane through `point` normal to `normal`:
    /// `split:<name>:a` on its negative side, `split:<name>:b` on the other.
    pub fn split_face(&self, name: &str, face: &str, point: [f64; 3], normal: [f64; 3]) -> Result<Shape> {
        self.split_faces(&[PlaneSplit { name: name.into(), face: face.into(), point, normal, within: Vec::new() }])
    }

    /// This shape with each of `splits` made in turn, as [`Shape::split_face`] makes one (a split
    /// may name a face an earlier one made), or the first error: the body is tessellated once for
    /// all of them.
    pub fn split_faces(&self, splits: &[PlaneSplit]) -> Result<Shape> {
        let mut shape = self.clone();
        let mut mesh: Option<SurfaceMesh> = None;
        for PlaneSplit { name, face, point, normal, within } in splits {
            let plane = |(point, normal): ([f64; 3], [f64; 3])| {
                let len = normal.iter().map(|v| v * v).sum::<f64>().sqrt();
                let sound = point.iter().chain(&normal).all(|v| v.is_finite() && v.abs() <= MAX_COORD) && len > MIN_NORMAL;
                sound.then(|| (point, normal.map(|v| v / len)))
            };
            let planes = std::iter::once((*point, *normal)).chain(within.iter().copied()).map(plane).collect::<Option<Vec<_>>>();
            let Some(((point, normal), within)) = planes.as_deref().and_then(<[_]>::split_first).map(|(f, w)| (*f, w.to_vec())) else {
                return Err(Error::Invalid("a split needs a plane with a finite point and a non-zero normal".into()));
            };
            if within.len() >= MAX_PLANES {
                return Err(Error::Invalid(format!("a split takes at most {MAX_PLANES} planes")));
            }
            let named = shape.faces_named(face);
            let [a] = named.as_slice() else {
                return Err(Error::Invalid(format!("body `{}` has no face `{face}` (or several pieces of it: name one)", self.name)));
            };
            let a = *a;
            let (an, bn) = (format!("split:{name}:a"), format!("split:{name}:b"));
            if shape.faces.iter().any(|f| f.name == an || f.name == bn) {
                return Err(Error::Invalid(format!("body `{}` already has the faces of a split `{name}`", self.name)));
            }
            let b = u32::try_from(shape.faces.len()).map_err(|_| Error::Invalid("too many faces".into()))?;
            let original = shape.faces.get(a as usize).cloned().ok_or_else(|| Error::Invalid("no such face".into()))?;
            let members = if original.members.is_empty() { vec![original.name.clone()] } else { original.members.clone() };
            if let Some(f) = shape.faces.get_mut(a as usize) {
                *f = Face { name: an, exact: original.exact, members: members.clone(), kept_surface: original.kept_surface };
            }
            shape.faces.push(Face { name: bn, exact: original.exact, members, kept_surface: original.kept_surface });
            let c = Cut { a, b, point, normal, within };
            let mut cut_mesh = match mesh.take() {
                Some(m) => m,
                None => self.tessellate((self.size()? * EDGE_TOLERANCE).max(1e-4))?,
            };
            apply(&mut cut_mesh, std::slice::from_ref(&c));
            shape.cuts.push(c);
            // The plane must cross the face: both pieces have triangles.
            for side in [a, b] {
                if !cut_mesh.tri_face.contains(&side) {
                    return Err(Error::Invalid(format!("the plane does not cross face `{face}` of body `{}`", self.name)));
                }
            }
            mesh = Some(cut_mesh);
        }
        Ok(shape)
    }
}

/// `mesh` with each of `cuts` applied in order (see the module docs).
pub(crate) fn apply(mesh: &mut SurfaceMesh, cuts: &[Cut]) {
    for c in cuts {
        cut(mesh, c);
        for &(point, normal) in &c.within {
            // The region cut again: its part on the plane's negative side goes back to the rest.
            cut(mesh, &Cut { a: c.b, b: LEFT_OUT, point, normal, within: Vec::new() });
            for f in &mut mesh.tri_face {
                *f = match *f {
                    f if f == c.b => c.a,
                    LEFT_OUT => c.b,
                    f => f,
                };
            }
            // So do its edges; the earlier planes' cuts along it bound nothing now.
            let (edges, faces) = (std::mem::take(&mut mesh.edges), std::mem::take(&mut mesh.edge_faces));
            for (points, mut faces) in edges.into_iter().zip(faces) {
                let inner = faces.contains(&c.a) && faces.contains(&c.b);
                for f in &mut faces {
                    *f = match *f {
                        f if f == c.b => c.a,
                        LEFT_OUT => c.b,
                        f => f,
                    };
                }
                if !(inner && faces.iter().all(|f| *f == c.a)) {
                    mesh.edges.push(points);
                    mesh.edge_faces.push(faces);
                }
            }
        }
    }
}

fn lerp(p: [f64; 3], q: [f64; 3], t: f64) -> [f64; 3] {
    [p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1]), p[2] + t * (q[2] - p[2])]
}

fn cut(mesh: &mut SurfaceMesh, c: &Cut) {
    let scale = mesh.positions.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs())).max(1.0);
    let eps = ON_PLANE * scale;
    let side = |d: f64| {
        if d > eps {
            1
        } else if d < -eps {
            -1
        } else {
            0
        }
    };
    // A new point on the side (u, v) where the plane crosses it, once per side.
    let mut made: BTreeMap<(u32, u32), u32> = BTreeMap::new();
    let mut segments: Vec<(u32, u32)> = Vec::new();
    // The sides on the plane of the triangles it does not cross, by their end points (a tessellation may
    // repeat points), with the side of the plane their triangle is on.
    let mut beside: BTreeMap<[[u64; 3]; 2], i32> = BTreeMap::new();
    let n = mesh.triangles.len();
    for t in 0..n {
        let (Some(&tri), Some(&tag)) = (mesh.triangles.get(t), mesh.tri_face.get(t)) else { continue };
        if tag != c.a {
            continue;
        }
        let pos = |i: u32, m: &SurfaceMesh| m.positions.get(i as usize).copied().unwrap_or([0.0; 3]);
        let s = tri.map(|i| side(signed(c, pos(i, mesh))));
        let tag_of = |sg: i32| if sg > 0 { c.b } else { c.a };
        if s.iter().all(|&x| x >= 0) || s.iter().all(|&x| x <= 0) {
            let sg = s.iter().copied().find(|&x| x != 0).unwrap_or(-1);
            if let Some(f) = mesh.tri_face.get_mut(t) {
                *f = tag_of(sg);
            }
            // A side on the plane between triangles of both sides is the cut too.
            for (u, v) in [(0, 1), (1, 2), (2, 0)].into_iter().filter(|&(u, v)| s[u] == 0 && s[v] == 0) {
                let mut key = [tri[u], tri[v]].map(|i| pos(i, mesh).map(f64::to_bits));
                key.sort_unstable();
                if beside.insert(key, sg).is_some_and(|other| other != sg) {
                    segments.push((tri[u], tri[v]));
                }
            }
            continue;
        }
        let mut point_on = |u: u32, v: u32, m: &mut SurfaceMesh| -> u32 {
            let key = (u.min(v), u.max(v));
            if let Some(&i) = made.get(&key) {
                return i;
            }
            let (p, q) = (pos(key.0, m), pos(key.1, m));
            let (dp, dq) = (signed(c, p), signed(c, q));
            let x = lerp(p, q, dp / (dp - dq));
            let i = u32::try_from(m.positions.len()).unwrap_or(u32::MAX);
            m.positions.push(x);
            made.insert(key, i);
            i
        };
        let rot = |k: usize| [tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]];
        let rs = |k: usize| [s[k], s[(k + 1) % 3], s[(k + 2) % 3]];
        let mut out: Vec<([u32; 3], i32)> = Vec::with_capacity(3);
        if let Some(k) = (0..3).find(|&k| s[k] == 0) {
            // A corner on the plane, the other two on either side.
            let ([z, u, v], [_, su, sv]) = (rot(k), rs(k));
            let m = point_on(u, v, mesh);
            out.push(([z, u, m], su));
            out.push(([z, m, v], sv));
            segments.push((z, m));
        } else {
            // One corner alone on its side.
            let k = (0..3).find(|&k| s[k] != s[(k + 1) % 3] && s[k] != s[(k + 2) % 3]).unwrap_or(0);
            let ([l, u, v], [sl, su, _]) = (rot(k), rs(k));
            let (pu, pv) = (point_on(l, u, mesh), point_on(l, v, mesh));
            out.push(([l, pu, pv], sl));
            out.push(([pu, u, v], su));
            out.push(([pu, v, pv], su));
            segments.push((pu, pv));
        }
        let mut first = true;
        for (tri, sg) in out {
            if first {
                if let (Some(slot), Some(f)) = (mesh.triangles.get_mut(t), mesh.tri_face.get_mut(t)) {
                    *slot = tri;
                    *f = tag_of(sg);
                }
                first = false;
            } else {
                mesh.triangles.push(tri);
                mesh.tri_face.push(tag_of(sg));
            }
        }
    }
    // The face's edges: cut where the plane crosses them, each piece on its side's face.
    let mut edges = Vec::with_capacity(mesh.edges.len() + 1);
    let mut edge_faces = Vec::with_capacity(mesh.edges.len() + 1);
    for (points, faces) in std::mem::take(&mut mesh.edges).into_iter().zip(std::mem::take(&mut mesh.edge_faces)) {
        if !faces.contains(&c.a) {
            edges.push(points);
            edge_faces.push(faces);
            continue;
        }
        let mut piece: Vec<[f64; 3]> = Vec::new();
        let mut piece_side = 0;
        // Where the piece last touched the plane after a point on a side (its index in `piece`):
        // a polyline that goes on to the other side from there is cut at that point.
        let mut on_plane: Option<usize> = None;
        let mut flush = |piece: &mut Vec<[f64; 3]>, sg: i32| {
            if piece.len() >= 2 {
                let on = if sg > 0 { c.b } else { c.a };
                edges.push(std::mem::take(piece));
                edge_faces.push(faces.iter().map(|&f| if f == c.a { on } else { f }).collect());
            }
            piece.clear();
        };
        for (k, &p) in points.iter().enumerate() {
            let sp = side(signed(c, p));
            if k > 0
                && let Some(&q) = points.get(k - 1)
            {
                let sq = side(signed(c, q));
                if sp != 0 && sq != 0 && sp != sq {
                    let (dq, dp) = (signed(c, q), signed(c, p));
                    let x = lerp(q, p, dq / (dq - dp));
                    piece.push(x);
                    flush(&mut piece, piece_side);
                    piece.push(x);
                } else if sp != 0
                    && piece_side != 0
                    && sp != piece_side
                    && let Some(i) = on_plane
                {
                    // Crossed through a point on the plane (an edge sampled there): the piece
                    // ends at it and the next starts from it.
                    let rest = piece.split_off(i);
                    if let Some(&x) = rest.first() {
                        piece.push(x);
                    }
                    flush(&mut piece, piece_side);
                    piece = rest;
                }
            }
            if sp != 0 {
                piece_side = sp;
                on_plane = None;
            } else if piece_side != 0 && on_plane.is_none() {
                on_plane = Some(piece.len());
            }
            piece.push(p);
        }
        flush(&mut piece, piece_side);
    }
    // The cut: its segments chained into polylines, between the two faces. Copies of one point
    // (a tessellation may repeat points) are one point for the chaining.
    let close = (2.0 * mesh.weld_distance).max(eps);
    let mut canon: BTreeMap<u32, u32> = BTreeMap::new();
    let mut reps: Vec<(u32, [f64; 3])> = Vec::new();
    for &i in segments.iter().flat_map(|(u, v)| [u, v]) {
        if canon.contains_key(&i) {
            continue;
        }
        let p = mesh.positions.get(i as usize).copied().unwrap_or([0.0; 3]);
        let r = match reps.iter().find(|(_, q)| (0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>().sqrt() <= close) {
            Some((r, _)) => *r,
            None => {
                reps.push((i, p));
                i
            }
        };
        canon.insert(i, r);
    }
    let segments: Vec<(u32, u32)> =
        segments.iter().map(|(u, v)| (canon.get(u).copied().unwrap_or(*u), canon.get(v).copied().unwrap_or(*v))).filter(|(u, v)| u != v).collect();
    for line in chain(&segments) {
        let points: Vec<[f64; 3]> = line.iter().filter_map(|&i| mesh.positions.get(i as usize).copied()).collect();
        if points.len() >= 2 {
            edges.push(points);
            edge_faces.push(vec![c.a, c.b]);
        }
    }
    mesh.edges = edges;
    mesh.edge_faces = edge_faces;
}

/// Segments (point index pairs) chained end to end into polylines, in a fixed order.
fn chain(segments: &[(u32, u32)]) -> Vec<Vec<u32>> {
    let mut at: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (i, &(u, v)) in segments.iter().enumerate() {
        at.entry(u).or_default().push(i);
        at.entry(v).or_default().push(i);
    }
    let mut used = vec![false; segments.len()];
    let mut lines = Vec::new();
    // Start at ends (points on one segment) first, then what is left (closed loops).
    let ends: Vec<usize> = at.values().filter(|s| s.len() == 1).flatten().copied().collect();
    let starts: Vec<usize> = ends.into_iter().chain(0..segments.len()).collect();
    for s in starts {
        if used.get(s).copied().unwrap_or(true) {
            continue;
        }
        let Some(&(u, v)) = segments.get(s) else { continue };
        // From an end segment, start at its free point.
        let (mut line, mut last) = if at.get(&v).is_some_and(|x| x.len() == 1) { (vec![v, u], u) } else { (vec![u, v], v) };
        if let Some(x) = used.get_mut(s) {
            *x = true;
        }
        while let Some(&next) = at.get(&last).and_then(|x| x.iter().find(|&&i| !used.get(i).copied().unwrap_or(true))) {
            if let Some(x) = used.get_mut(next) {
                *x = true;
            }
            let Some(&(a, b)) = segments.get(next) else { break };
            last = if a == last { b } else { a };
            line.push(last);
        }
        lines.push(line);
    }
    lines
}

#[cfg(test)]
mod tests {
    use crate::open_design;
    use crate::sample::{self, Plate};

    use super::*;

    /// Splits made together are the splits made one by one, and one that misses fails them all.
    #[test]
    fn splits_made_together_are_the_splits_made_in_turn() {
        let d = open_design(&sample::plate_design(&Plate::default()).unwrap()).unwrap();
        let b = &d.bodies[0];
        let surfaces = b.face_surfaces().unwrap();
        let top = surfaces.iter().position(|s| matches!(s, Some(crate::FaceSurface::Plane { normal, point }) if normal[2] > 0.5 && point[2] > 9.0));
        let top = b.faces()[top.unwrap()].name.clone();
        let split = |name: &str, face: &str, point: [f64; 3], normal: [f64; 3]| PlaneSplit {
            name: name.into(),
            face: face.into(),
            point,
            normal,
            within: Vec::new(),
        };
        let mut splits = vec![
            split("X", &top, [30.0, 0.0, 0.0], [2.0, 0.0, 0.0]),
            split("Y", "split:X:a", [0.0, 25.0, 0.0], [0.0, 1.0, 0.0]),
            split("Z", "split:X:b", [0.0, 25.0, 0.0], [0.0, 1.0, 0.0]),
        ];
        let together = b.split_faces(&splits).unwrap();
        let mut one = b.clone();
        for s in &splits {
            one = one.split_face(&s.name, &s.face, s.point, s.normal).unwrap();
        }
        assert_eq!((&together.faces, &together.cuts), (&one.faces, &one.cuts));
        splits.push(split("W", "split:Z:a", [90.0, 0.0, 0.0], [1.0, 0.0, 0.0]));
        assert!(b.split_faces(&splits).is_err());
    }

    /// The plate's top (z = 10, 40 × 30 with the Ø10 hole at (15, 15)) split at x = 30: two
    /// faces on the top's plane, a straight cut edge between them along x = 30, the top's rim
    /// edges at y = 0 and y = 30 cut there; triangles all on one side of the plane each.
    #[test]
    fn the_plates_top_splits_along_a_plane() {
        let d = open_design(&sample::plate_design(&Plate::default()).unwrap()).unwrap();
        let body = d.bodies[0].name.clone();
        let b = &d.bodies[0];
        let surfaces = b.face_surfaces().unwrap();
        let top = b
            .faces()
            .iter()
            .zip(&surfaces)
            .find(|(_, s)| matches!(s, Some(crate::FaceSurface::Plane { normal, point }) if normal[2] > 0.5 && point[2] > 9.0))
            .unwrap()
            .0
            .name
            .clone();
        let split = |x: f64| FaceSplit { name: "S".into(), body: body.clone(), face: top.clone(), point: [x, 0.0, 0.0], normal: [1.0, 0.0, 0.0] };
        let d = d.split(&[split(30.0)]).unwrap();
        assert!(d.errors.is_empty(), "{:?}", d.errors);
        let b = &d.bodies[0];
        assert_eq!(b.faces().len(), 8);
        let (fa, fb) = (b.face_index("split:S:a").unwrap(), b.face_index("split:S:b").unwrap());
        let s = b.face_surfaces().unwrap();
        assert_eq!(s[fa as usize], s[fb as usize]);
        let mesh = b.tessellate(0.01).unwrap();
        for (t, &f) in mesh.triangles.iter().zip(&mesh.tri_face) {
            let x = t.map(|i| mesh.positions[i as usize][0]);
            if f == fa {
                assert!(x.iter().all(|&v| v <= 30.0 + 1e-9), "{x:?}");
            } else if f == fb {
                assert!(x.iter().all(|&v| v >= 30.0 - 1e-9), "{x:?}");
            }
        }
        // The area is kept: 40 × 30 less the hole, split 30 × 30 − π25 and 10 × 30.
        let area = |f: u32| -> f64 {
            mesh.triangles
                .iter()
                .zip(&mesh.tri_face)
                .filter(|(_, g)| **g == f)
                .map(|(t, _)| {
                    let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
                    let (u, v) = ([b[0] - a[0], b[1] - a[1], b[2] - a[2]], [c[0] - a[0], c[1] - a[1], c[2] - a[2]]);
                    0.5 * ((u[1] * v[2] - u[2] * v[1]).powi(2) + (u[2] * v[0] - u[0] * v[2]).powi(2) + (u[0] * v[1] - u[1] * v[0]).powi(2)).sqrt()
                })
                .sum()
        };
        assert!((area(fb) - 300.0).abs() < 1e-6, "{}", area(fb));
        assert!((area(fa) - (900.0 - std::f64::consts::PI * 25.0)).abs() < 0.5, "{}", area(fa));
        let edges = b.edges().unwrap();
        let cut: Vec<_> = edges.iter().filter(|e| e.faces.contains(&fa) && e.faces.contains(&fb)).collect();
        assert_eq!(cut.len(), 1, "{:?}", edges.iter().map(|e| &e.name).collect::<Vec<_>>());
        assert!((cut[0].length - 30.0).abs() < 1e-9 && cut[0].points.iter().all(|p| (p[0] - 30.0).abs() < 1e-9));
        // The top's rim edges along x are cut at x = 30: four pieces where there were two.
        let rim = edges.iter().filter(|e| e.faces.iter().any(|&f| f == fa || f == fb) && !(e.faces.contains(&fa) && e.faces.contains(&fb))).count();
        assert_eq!(rim, 2 + 2 + 2 + 1, "four sides, the two along x in two pieces, and the hole's rim circle");
    }

    /// An edge that crosses the plane through one of its own points (an edge sampled there) is
    /// cut there, a piece on each side: the plate's top edges along x, sampled at x = 30 by the
    /// analysis tessellation, stayed whole.
    #[test]
    fn an_edge_crossing_the_plane_at_its_own_point_is_cut_there() {
        let mut mesh = SurfaceMesh {
            edges: vec![vec![[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [30.0, 0.0, 0.0], [40.0, 0.0, 0.0]]],
            edge_faces: vec![vec![0, 1]],
            ..SurfaceMesh::default()
        };
        let c = Cut { a: 0, b: 2, point: [30.0, 0.0, 0.0], normal: [1.0, 0.0, 0.0], within: Vec::new() };
        cut(&mut mesh, &c);
        assert_eq!(mesh.edges.len(), 2, "{:?}", mesh.edges);
        assert_eq!(mesh.edges[0], vec![[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [30.0, 0.0, 0.0]]);
        assert_eq!(mesh.edges[1], vec![[30.0, 0.0, 0.0], [40.0, 0.0, 0.0]]);
        assert_eq!(mesh.edge_faces, vec![vec![0, 1], vec![2, 1]]);
    }

    /// A plane along a side of the tessellation crosses no triangle there: the side is the edge between the two
    /// faces, whether its triangles share its points or repeat them.
    #[test]
    fn a_cut_along_a_side_of_the_tessellation_is_an_edge() {
        let positions = vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        for right in [[0, 3, 1], [4, 3, 5]] {
            let mut mesh =
                SurfaceMesh { positions: positions.clone(), triangles: vec![[0, 1, 2], right], tri_face: vec![0, 0], ..SurfaceMesh::default() };
            cut(&mut mesh, &Cut { a: 0, b: 1, point: [0.0; 3], normal: [1.0, 0.0, 0.0], within: Vec::new() });
            assert_eq!((&mesh.tri_face, &mesh.edge_faces), (&vec![0, 1], &vec![vec![0, 1]]), "{right:?}");
            assert_eq!((mesh.triangles.len(), mesh.edges[0].len()), (2, 2), "{right:?}: {:?}", mesh.edges);
        }
    }

    /// A corner of the plate's top cut out by two planes: a rectangle of its own, the rest one
    /// face, and the only edges between them the rectangle's two sides inside the top.
    #[test]
    fn a_split_within_several_planes_takes_out_their_corner() {
        let d = open_design(&sample::plate_design(&Plate::default()).unwrap()).unwrap();
        let b = &d.bodies[0];
        let surfaces = b.face_surfaces().unwrap();
        let top = surfaces.iter().position(|s| matches!(s, Some(crate::FaceSurface::Plane { normal, point }) if normal[2] > 0.5 && point[2] > 9.0));
        let split = PlaneSplit {
            name: "C".into(),
            face: b.faces()[top.unwrap()].name.clone(),
            point: [30.0, 0.0, 0.0],
            normal: [1.0, 0.0, 0.0],
            within: vec![([0.0, 25.0, 0.0], [0.0, 2.0, 0.0])],
        };
        let s = b.split_faces(std::slice::from_ref(&split)).unwrap();
        let (fa, fb) = (s.face_index("split:C:a").unwrap(), s.face_index("split:C:b").unwrap());
        let mesh = s.tessellate(0.01).unwrap();
        for (t, &f) in mesh.triangles.iter().zip(&mesh.tri_face) {
            let [x, y] = [0, 1].map(|k| t.iter().map(|&i| mesh.positions[i as usize][k]).sum::<f64>() / 3.0);
            if f == fa || f == fb {
                assert_eq!(f == fb, x > 30.0 && y > 25.0, "{x} {y}");
            }
            assert!(f != LEFT_OUT);
        }
        let between: f64 = s.edges().unwrap().iter().filter(|e| e.faces.contains(&fa) && e.faces.contains(&fb)).map(|e| e.length).sum();
        assert!((between - 15.0).abs() < 1e-9, "{between}");
        let far = PlaneSplit { within: vec![([100.0, 0.0, 0.0], [1.0, 0.0, 0.0])], ..split };
        assert!(b.split_faces(&[far]).is_err());
    }

    #[test]
    fn bad_splits_are_listed() {
        let d = open_design(&sample::plate_design(&Plate::default()).unwrap()).unwrap();
        let body = d.bodies[0].name.clone();
        let face = d.bodies[0].faces()[0].name.clone();
        let sp = |n: &str, b: &str, f: &str, x: f64, normal: [f64; 3]| FaceSplit {
            name: n.into(),
            body: b.into(),
            face: f.into(),
            point: [x, 0.0, 0.0],
            normal,
        };
        let d = d
            .split(&[
                sp("Far", &body, &face, 1000.0, [1.0, 0.0, 0.0]),
                sp("NoFace", &body, "nope", 20.0, [1.0, 0.0, 0.0]),
                sp("NoBody", "x", &face, 20.0, [1.0, 0.0, 0.0]),
                sp("Zero", &body, &face, 20.0, [0.0; 3]),
            ])
            .unwrap();
        assert_eq!(d.errors.len(), 4, "{:?}", d.errors);
        assert_eq!(d.bodies[0].faces().len(), 7);
    }
}
