//! Seam strips: a round wall a design cuts along a seam close to another of its edges has a face
//! there much narrower than an element. Meshed on its own it squeezes a row in, and the rows of
//! every face round the hole lean towards it. Such a strip is meshed as part of the face of the
//! same cylinder beside it (as the block mesher joins faces that meet smoothly,
//! [`crate::hex`]), then the elements on it get its face back.

use std::collections::{BTreeMap, BTreeSet};

use super::{Curve, P, ShellMesh, edge_groups, edge_list, index, normal};
use crate::Result;
use crate::tet::geometry::{AnalyticSurface, Tree, closest_on_triangle};
use crate::vec3::{add, cross, dist, dot, norm, scale, sub};

/// Two cylinders' unit axes point alike within this.
const SAME_AXIS: f64 = 1e-9; // unit-factors: the sine of an angle

/// The strips joined to the faces beside them, and all their triangles as they were.
#[derive(Debug, Default)]
pub(super) struct Strips {
    /// Per strip, the face it is meshed with.
    with: BTreeMap<u32, u32>,
    /// The triangles of those faces and their strips, with the face each belongs to.
    tris: Vec<([P; 3], u32)>,
}

/// Join each strip in `face` to the face beside it: one on the same cylinder (within `distance`),
/// across edges only the two share, when the strip is narrower than half the other and than half
/// a segment of the two divided evenly at about `size`. A node between them would then stand off
/// its even place by more than to the next one's.
pub(super) fn join(points: &[P], tris: &[[u32; 3]], face: &mut [u32], analytic: &[Option<AnalyticSurface>], size: f64, distance: f64) -> Strips {
    let pt = |v: u32| points.get(v as usize).copied().unwrap_or([0.0; 3]);
    let on = |f: u32| analytic.get(f as usize).copied().flatten();
    let edges = edge_list(tris);
    // The length two faces share.
    let mut shared: BTreeMap<(u32, u32), f64> = BTreeMap::new();
    for (a, b, r) in edge_groups(&edges) {
        if let Some([x, y]) = edges.get(r)
            && let (Some(&f), Some(&g)) = (face.get(x.2 as usize), face.get(y.2 as usize))
            && f != g
            && let (Some(p), Some(q)) = (on(f), on(g))
            && one_cylinder(&p, &q, distance)
        {
            *shared.entry((f.min(g), f.max(g))).or_default() += dist(pt(a), pt(b));
        }
    }
    let mut out = Strips::default();
    if shared.is_empty() {
        return out;
    }
    let mut area: BTreeMap<u32, f64> = BTreeMap::new();
    for (t, f) in tris.iter().zip(face.iter()) {
        *area.entry(*f).or_default() += 0.5 * norm(normal(pt(t[0]), pt(t[1]), pt(t[2])));
    }
    let mut hosts: BTreeSet<u32> = BTreeSet::new();
    for (&(f, g), &length) in &shared {
        let width = |f: u32| area.get(&f).copied().unwrap_or(0.0) / length;
        let (strip, host) = if width(f) < width(g) { (f, g) } else { (g, f) };
        let (narrow, wide) = (width(strip), width(host));
        let segment = (narrow + wide) / ((narrow + wide) / size).round().max(1.0);
        // One step only: a strip hosts nothing, and what hosts one is no strip.
        if narrow < 0.5 * wide.min(segment) && !hosts.contains(&strip) && !out.with.contains_key(&strip) && !out.with.contains_key(&host) {
            hosts.insert(host);
            out.with.insert(strip, host);
        }
    }
    for (t, f) in tris.iter().zip(face.iter_mut()) {
        if hosts.contains(f) || out.with.contains_key(f) {
            out.tris.push((t.map(pt), *f));
        }
        if let Some(&host) = out.with.get(f) {
            *f = host;
        }
    }
    out
}

fn one_cylinder(a: &AnalyticSurface, b: &AnalyticSurface, distance: f64) -> bool {
    match (a, b) {
        (AnalyticSurface::Cylinder { origin: o, axis: u, radius: r }, AnalyticSurface::Cylinder { origin: p, axis: v, radius: s }) => {
            let off = sub(*p, *o);
            norm(cross(*u, *v)) <= SAME_AXIS && (r - s).abs() <= distance && norm(sub(off, scale(*u, dot(off, *u)))) <= distance
        }
        _ => false,
    }
}

impl Strips {
    /// Give each element of the joined faces the face its centre lies on, and each strip at
    /// least the element nearest its middle, so no face is left without elements; then give the
    /// curves along a strip's elements its face too.
    pub(super) fn give_back(&self, mesh: &mut ShellMesh) -> Result<()> {
        if self.with.is_empty() {
            return Ok(());
        }
        let boxes: Vec<(P, P)> = self
            .tris
            .iter()
            .map(|(t, _)| ([0, 1, 2].map(|k| t[0][k].min(t[1][k]).min(t[2][k])), [0, 1, 2].map(|k| t[0][k].max(t[1][k]).max(t[2][k]))))
            .collect();
        let tree = Tree::build(&boxes);
        // Its strip and host, by host.
        let mut group: BTreeMap<u32, BTreeSet<u32>> = BTreeMap::new();
        for (&strip, &host) in &self.with {
            group.entry(host).or_insert_with(|| [host].into()).insert(strip);
        }
        let nearest = |c: P, among: &BTreeSet<u32>| -> Option<u32> {
            let of = |i: u32| self.tris.get(i as usize);
            let hit = tree.nearest4(c, &|i| of(i).is_some_and(|t| among.contains(&t.1)), &|i| {
                let Some((t, _)) = of(i) else { return (f64::INFINITY, [0.0; 4]) };
                let q = closest_on_triangle(c, t[0], t[1], t[2]);
                let d = sub(c, q);
                (dot(d, d), [f64::from(i), 0.0, 0.0, 0.0])
            })?;
            of(hit[0] as u32).map(|t| t.1)
        };
        let points = &mesh.points;
        let centre = |e: &[u32]| {
            let sum = e.iter().fold([0.0; 3], |s, &v| add(s, points.get(v as usize).copied().unwrap_or([0.0; 3])));
            scale(sum, 1.0 / e.len().max(1) as f64)
        };
        let elements: Vec<P> = mesh.quads.iter().map(|q| centre(q)).chain(mesh.triangles.iter().map(|t| centre(t))).collect();
        let mut faces: Vec<u32> = mesh.quad_face.iter().chain(&mesh.tri_face).copied().collect();
        let hosted: Vec<(usize, u32)> = faces.iter().enumerate().filter(|(_, f)| group.contains_key(f)).map(|(i, f)| (i, *f)).collect();
        for &(i, host) in &hosted {
            if let (Some(among), Some(&c)) = (group.get(&host), elements.get(i))
                && let (Some(f), Some(slot)) = (nearest(c, among), faces.get_mut(i))
            {
                *slot = f;
            }
        }
        let has: BTreeSet<u32> = faces.iter().copied().collect();
        for (&strip, &host) in self.with.iter().filter(|(strip, _)| !has.contains(strip)) {
            let (mut sum, mut total) = ([0.0; 3], 0.0);
            for (t, _) in self.tris.iter().filter(|(_, f)| *f == strip) {
                let a = 0.5 * norm(normal(t[0], t[1], t[2]));
                sum = add(sum, scale(add(add(t[0], t[1]), t[2]), a / 3.0));
                total += a;
            }
            let middle = scale(sum, 1.0 / total.max(f64::MIN_POSITIVE));
            let near = |i: usize| elements.get(i).map_or(f64::INFINITY, |c| dist(*c, middle));
            let of_host = hosted.iter().filter(|(i, h)| *h == host && faces.get(*i) == Some(&host));
            if let Some((i, _)) = of_host.min_by(|a, b| near(a.0).total_cmp(&near(b.0)))
                && let Some(slot) = faces.get_mut(*i)
            {
                *slot = strip;
            }
        }
        let tail = faces.split_off(mesh.quads.len().min(faces.len()));
        (mesh.quad_face, mesh.tri_face) = (faces, tail);
        self.split_curves(mesh)
    }

    /// Joined, a strip's rim and its host's are one curve of the host. The part along the strip's
    /// elements becomes a curve of the strip, for the elements on both its sides, and what is left
    /// stays the host's: a curve per piece, so each is matched to its own edge of the geometry.
    fn split_curves(&self, mesh: &mut ShellMesh) -> Result<()> {
        let ends = |e: u32, k: u8| -> Option<(u32, u32)> {
            let e = e as usize;
            let corners = match mesh.quads.get(e) {
                Some(q) => &q[..],
                None => &mesh.triangles.get(e.checked_sub(mesh.quads.len())?)?[..],
            };
            let k = usize::from(k.checked_sub(1)?);
            let (a, b) = (*corners.get(k)?, *corners.get((k + 1) % corners.len())?);
            Some((a.min(b), a.max(b)))
        };
        let face = |e: u32| mesh.quad_face.iter().chain(&mesh.tri_face).nth(e as usize);
        // The strip beside each edge on a curve of its host.
        let mut beside: BTreeMap<(u32, (u32, u32)), u32> = BTreeMap::new();
        for &(e, k, c) in &mesh.curve_edges {
            if let Some(strip) = face(e)
                && let Some(host) = self.with.get(strip)
                && mesh.curves.get(c as usize).is_some_and(|c| c.faces.contains(host))
                && let Some(edge) = ends(e, k)
            {
                beside.insert((c, edge), *strip);
            }
        }
        // The edges of each curve a strip takes from: the strips' and, under `None`, the host's.
        let cut: BTreeSet<u32> = beside.keys().map(|(c, _)| *c).collect();
        let mut parts: BTreeMap<(u32, Option<u32>), BTreeSet<(u32, u32)>> = BTreeMap::new();
        for &(e, k, c) in mesh.curve_edges.iter().filter(|e| cut.contains(&e.2)) {
            if let Some(edge) = ends(e, k) {
                parts.entry((c, beside.get(&(c, edge)).copied())).or_default().insert(edge);
            }
        }
        // The curve of a part at each of its nodes.
        let mut number: BTreeMap<(u32, Option<u32>, u32), u32> = BTreeMap::new();
        let (mut curves, mut kept) = (Vec::new(), Vec::new());
        for (&(c, strip), edges) in &parts {
            let Some(curve) = mesh.curves.get(c as usize) else { continue };
            let host = strip.and_then(|s| self.with.get(&s));
            let faces: BTreeSet<u32> = curve.faces.iter().map(|f| strip.filter(|_| Some(f) == host).unwrap_or(*f)).collect();
            for (i, (nodes, closed)) in in_line(edges).into_iter().enumerate() {
                let points = nodes.iter().filter_map(|v| mesh.points.get(*v as usize)).copied().collect();
                let part = Curve { faces: faces.iter().copied().collect(), points, closed };
                // The host's first piece keeps the curve's number.
                let own = strip.is_none() && i == 0;
                let at = if own { c } else { index(mesh.curves.len() + curves.len())? };
                number.extend(nodes.iter().map(|v| ((c, strip, *v), at)));
                if own { kept.push((c, part)) } else { curves.push(part) }
            }
        }
        let moved: Vec<Option<u32>> = mesh
            .curve_edges
            .iter()
            .map(|&(e, k, c)| {
                let edge = ends(e, k)?;
                number.get(&(c, beside.get(&(c, edge)).copied(), edge.0)).copied()
            })
            .collect();
        for (entry, to) in mesh.curve_edges.iter_mut().zip(moved) {
            entry.2 = to.unwrap_or(entry.2);
        }
        for (c, part) in kept {
            if let Some(curve) = mesh.curves.get_mut(c as usize) {
                *curve = part;
            }
        }
        mesh.curves.append(&mut curves);
        Ok(())
    }
}

/// The connected pieces of `edges`: the nodes of each one after another, from an end when it has one, and whether it closes.
fn in_line(edges: &BTreeSet<(u32, u32)>) -> Vec<(Vec<u32>, bool)> {
    let mut next: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for &(a, b) in edges {
        next.entry(a).or_default().push(b);
        next.entry(b).or_default().push(a);
    }
    let ends = next.iter().filter(|(_, n)| n.len() == 1).map(|(v, _)| (*v, false));
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    // From the ends first: what they leave closes.
    for (start, closed) in ends.chain(next.keys().map(|v| (*v, true))) {
        let mut at = Some(start).filter(|v| seen.insert(*v));
        let mut nodes = Vec::new();
        while let Some(v) = at {
            nodes.push(v);
            at = next.get(&v).into_iter().flatten().copied().find(|v| seen.insert(*v));
        }
        if !nodes.is_empty() {
            out.push((nodes, closed));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A row of four elements whose rim is one curve of the host, the strip under its second and last: the strip's pieces and
    /// the host's are a curve each, of the edges its elements have on it and no others.
    #[test]
    fn a_rim_in_pieces_is_a_curve_per_piece() {
        let mut mesh = ShellMesh::default();
        for x in 0..5 {
            mesh.points.extend([[f64::from(x), 0.0, 0.0], [f64::from(x), 1.0, 0.0]]);
        }
        mesh.quads = (0..4).map(|i| [2 * i, 2 * i + 2, 2 * i + 3, 2 * i + 1]).collect();
        mesh.quad_face = vec![0, 1, 0, 1];
        mesh.curves = vec![Curve { faces: vec![0], points: (0..5).map(|x| [f64::from(x), 0.0, 0.0]).collect(), closed: false }];
        mesh.curve_edges = (0..4).map(|e| (e, 1, 0)).collect();
        Strips { with: [(1, 0)].into(), tris: Vec::new() }.split_curves(&mut mesh).unwrap();
        assert_eq!(mesh.curves.len(), 4);
        for (e, &(element, _, c)) in mesh.curve_edges.iter().enumerate() {
            let curve = &mesh.curves[c as usize];
            assert_eq!(element as usize, e);
            assert_eq!(curve.faces, [mesh.quad_face[e]]);
            assert_eq!(curve.points, [[e as f64, 0.0, 0.0], [e as f64 + 1.0, 0.0, 0.0]]);
            assert!(!curve.closed);
        }
        assert_eq!(mesh.curve_edges[0].2, 0, "the host's first piece keeps the curve's number");
        assert_eq!(in_line(&[(0, 1), (1, 2), (0, 2), (5, 6)].into()), [(vec![5, 6], false), (vec![0, 1, 2], true)]);
    }
}
