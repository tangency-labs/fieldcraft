//! Seam strips: a round wall a design cuts along a seam close to another of its edges has a face
//! there much narrower than an element. Meshed on its own it squeezes a row in, and the rows of
//! every face round the hole lean towards it. Such a strip is meshed as part of the face of the
//! same cylinder beside it (as the block mesher joins faces that meet smoothly,
//! [`crate::hex`]), then the elements on it get its face back.

use std::collections::{BTreeMap, BTreeSet};

use super::{P, ShellMesh, edge_groups, edge_list, normal};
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
    /// least the element nearest its middle, so no face is left without elements.
    pub(super) fn give_back(&self, mesh: &mut ShellMesh) {
        if self.with.is_empty() {
            return;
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
    }
}
