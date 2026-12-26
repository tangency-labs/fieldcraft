//! Faces that touch all over: where two bodies stand face to face, each has a flat face there
//! with the same boundary. The pair is one surface, so it is meshed once and both faces get that
//! mesh, node for node. Meshed apart, the two would differ inside, and an edge both
//! triangulations happen to have would pass for a curve and cut the faces in two.

use std::collections::{BTreeMap, BTreeSet};

use super::{P, ShellMesh, corner_angles, edge_groups, edge_list, index, normal};
use crate::vec3::{dot, norm, sub};
use crate::{Error, Result};

/// A face left out of the meshing: it gets the mesh of `like`, turned over if they face apart.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Twin {
    face: u32,
    like: u32,
    turned: bool,
}

/// Take from `tris` the flat faces that cover an earlier face to within `distance`.
pub(super) fn take(points: &[P], tris: &mut Vec<[u32; 3]>, face: &mut Vec<u32>, distance: f64) -> Vec<Twin> {
    let mut boundary: BTreeMap<u32, Vec<(u32, u32)>> = BTreeMap::new();
    let edges = edge_list(tris);
    for (a, b, r) in edge_groups(&edges) {
        for f in odd_faces(edges.get(r).unwrap_or_default(), face) {
            boundary.entry(f).or_default().push((a, b));
        }
    }
    let mut alike: BTreeMap<&[(u32, u32)], Vec<u32>> = BTreeMap::new();
    for (f, edges) in &boundary {
        alike.entry(edges.as_slice()).or_default().push(*f);
    }
    alike.retain(|_, faces| faces.len() > 1);
    let wanted: BTreeSet<u32> = alike.values().flatten().copied().collect();
    let mut of: BTreeMap<u32, Vec<[P; 3]>> = BTreeMap::new();
    for (t, f) in tris.iter().zip(face.iter()).filter(|(_, f)| wanted.contains(f)) {
        of.entry(*f).or_default().push(t.map(|v| points.get(v as usize).copied().unwrap_or([0.0; 3])));
    }
    let mut twins: Vec<Twin> = Vec::new();
    for faces in alike.values() {
        let Some((&like, others)) = faces.split_first() else { continue };
        let Some((at, up)) = of.get(&like).and_then(|t| plane(t)) else { continue };
        let flat = |t: &[[P; 3]]| t.iter().flatten().all(|&p| dot(sub(p, at), up).abs() <= distance);
        if !of.get(&like).is_some_and(|t| flat(t)) {
            continue;
        }
        for &f in others {
            if let Some(t) = of.get(&f)
                && flat(t)
                && let Some((_, n)) = plane(t)
            {
                twins.push(Twin { face: f, like, turned: dot(n, up) < 0.0 });
            }
        }
    }
    twins.sort_unstable_by_key(|t| t.face);
    let gone: BTreeSet<u32> = twins.iter().map(|t| t.face).collect();
    let mut keep = face.iter().map(|f| !gone.contains(f));
    tris.retain(|_| keep.next().unwrap_or(true));
    face.retain(|f| !gone.contains(f));
    twins
}

/// The faces with an odd number of the triangles on an edge: those it bounds.
pub(super) fn odd_faces(group: &[(u32, u32, u32)], face: &[u32]) -> BTreeSet<u32> {
    let mut odd = BTreeSet::new();
    for f in group.iter().filter_map(|e| face.get(e.2 as usize)) {
        if !odd.remove(f) {
            odd.insert(*f);
        }
    }
    odd
}

/// A point and the unit normal of the largest triangle.
fn plane(tris: &[[P; 3]]) -> Option<(P, P)> {
    let (t, n) = tris.iter().map(|t| (t, normal(t[0], t[1], t[2]))).max_by(|a, b| norm(a.1).total_cmp(&norm(b.1)))?;
    let l = norm(n);
    (l > 0.0).then(|| (t[0], n.map(|c| c / l)))
}

/// `mesh` with each twin given the elements of the face it is like: its boundary nodes shared, and
/// those where another face stands on it (a fin, joined to both as it was), its other nodes its own.
pub(super) fn give(mut mesh: ShellMesh, twins: &[Twin], max_elements: usize) -> Result<ShellMesh> {
    if twins.is_empty() {
        return Ok(mesh);
    }
    let (quads, tris) = (mesh.quads.len(), mesh.triangles.len());
    let mut on_curve: BTreeMap<u32, Vec<(u8, u32)>> = BTreeMap::new();
    for &(e, k, c) in &mesh.curve_edges {
        on_curve.entry(e).or_default().push((k, c));
    }
    let mut quads_of: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (i, f) in mesh.quad_face.iter().enumerate() {
        quads_of.entry(*f).or_default().push(i);
    }
    let mut tris_of: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (i, f) in mesh.tri_face.iter().enumerate() {
        tris_of.entry(*f).or_default().push(i);
    }
    // The new elements' curve edges, numbered within their kind until all are made.
    let (mut quad_edges, mut tri_edges): (Vec<(usize, u8, u32)>, Vec<(usize, u8, u32)>) = (Vec::new(), Vec::new());
    let mut straight: (Vec<usize>, Vec<usize>) = (Vec::new(), Vec::new());
    let straightened: BTreeSet<u32> = mesh.report.straightened_elements.iter().copied().collect();
    for twin in twins {
        fieldcraft_model::progress::check()?;
        let (q, t) = (quads_of.get(&twin.like).cloned().unwrap_or_default(), tris_of.get(&twin.like).cloned().unwrap_or_default());
        if mesh.quads.len() + mesh.triangles.len() + q.len() + t.len() > max_elements {
            return Err(Error::Limit(format!("the faces that touch make more than the {max_elements} elements allowed")));
        }
        // The nodes on the face's boundary stay shared.
        let mut uses: BTreeMap<(u32, u32), (usize, Option<u32>)> = BTreeMap::new();
        let mut side = |a: u32, b: u32, m: Option<u32>| uses.entry((a.min(b), a.max(b))).or_insert((0, m)).0 += 1;
        for &i in &q {
            let mids = mesh.quad_mids.get(i);
            if let Some(x) = mesh.quads.get(i) {
                (0..4).for_each(|k| side(x[k], x[(k + 1) % 4], mids.map(|m| m[k])));
            }
        }
        for &i in &t {
            let mids = mesh.tri_mids.get(i);
            if let Some(x) = mesh.triangles.get(i) {
                (0..3).for_each(|k| side(x[k], x[(k + 1) % 3], mids.map(|m| m[k])));
            }
        }
        // The curves inside it that another face than the ones alike lies on.
        let alike: BTreeSet<u32> = twins.iter().filter(|t| t.like == twin.like).map(|t| t.face).chain([twin.like]).collect();
        let stands = |c: u32| mesh.curves.get(c as usize).is_some_and(|c| c.faces.iter().any(|f| !alike.contains(f)));
        let mut stood_on: Vec<Option<u32>> = Vec::new();
        for (corners, mids, e) in q
            .iter()
            .filter_map(|&i| Some((&mesh.quads.get(i)?[..], mesh.quad_mids.get(i).map(|m| &m[..]), i)))
            .chain(t.iter().filter_map(|&i| Some((&mesh.triangles.get(i)?[..], mesh.tri_mids.get(i).map(|m| &m[..]), quads + i))))
        {
            for &(k, _) in on_curve.get(&index(e)?).into_iter().flatten().filter(|(_, c)| stands(*c)) {
                let k = usize::from(k.saturating_sub(1));
                stood_on.extend([corners.get(k).copied(), corners.get((k + 1) % corners.len()).copied(), mids.and_then(|m| m.get(k).copied())]);
            }
        }
        let mut own: BTreeMap<u32, u32> = stood_on.into_iter().flatten().map(|v| (v, v)).collect();
        for ((a, b), (_, mid)) in uses.iter().filter(|(_, (n, _))| *n == 1) {
            for v in [Some(*a), Some(*b), *mid].into_iter().flatten() {
                own.insert(v, v);
            }
        }
        let points = &mut mesh.points;
        let mut node = |v: u32| -> Result<u32> {
            if let Some(&x) = own.get(&v) {
                return Ok(x);
            }
            let x = index(points.len())?;
            points.push(points.get(v as usize).copied().unwrap_or([0.0; 3]));
            own.insert(v, x);
            Ok(x)
        };
        for i in q {
            let Some(&[a, b, c, d]) = mesh.quads.get(i) else { continue };
            let new = mesh.quads.len();
            let x = [node(a)?, node(b)?, node(c)?, node(d)?];
            mesh.quads.push(if twin.turned { [x[0], x[3], x[2], x[1]] } else { x });
            mesh.quad_face.push(twin.face);
            if let Some(&[a, b, c, d]) = mesh.quad_mids.get(i) {
                let m = [node(a)?, node(b)?, node(c)?, node(d)?];
                mesh.quad_mids.push(if twin.turned { [m[3], m[2], m[1], m[0]] } else { m });
            }
            let e = index(i)?;
            for &(k, c) in on_curve.get(&e).into_iter().flatten() {
                quad_edges.push((new, if twin.turned { 5u8.saturating_sub(k) } else { k }, c));
            }
            if straightened.contains(&e) {
                straight.0.push(new);
            }
        }
        for i in t {
            let Some(&[a, b, c]) = mesh.triangles.get(i) else { continue };
            let new = mesh.triangles.len();
            let x = [node(a)?, node(b)?, node(c)?];
            mesh.triangles.push(if twin.turned { [x[0], x[2], x[1]] } else { x });
            mesh.tri_face.push(twin.face);
            if let Some(&[a, b, c]) = mesh.tri_mids.get(i) {
                let m = [node(a)?, node(b)?, node(c)?];
                mesh.tri_mids.push(if twin.turned { [m[2], m[1], m[0]] } else { m });
            }
            let e = index(quads + i)?;
            for &(k, c) in on_curve.get(&e).into_iter().flatten() {
                tri_edges.push((new, if twin.turned { 4u8.saturating_sub(k) } else { k }, c));
            }
            if straightened.contains(&e) {
                straight.1.push(new);
            }
        }
        for curve in mesh.curves.iter_mut().filter(|c| c.faces.contains(&twin.like)) {
            curve.faces.push(twin.face);
            curve.faces.sort_unstable();
        }
    }
    // Triangles are numbered after the quadrilaterals: those there were move up by the new ones.
    let all_quads = mesh.quads.len();
    let shift = index(all_quads - quads)?;
    let moved = |e: u32| if (e as usize) < quads { e } else { e.saturating_add(shift) };
    mesh.curve_edges.iter_mut().for_each(|e| e.0 = moved(e.0));
    for (e, k, c) in quad_edges {
        mesh.curve_edges.push((index(e)?, k, c));
    }
    for (e, k, c) in tri_edges {
        mesh.curve_edges.push((index(all_quads + e)?, k, c));
    }
    mesh.curve_edges.sort_unstable();
    mesh.report.straightened_elements.iter_mut().for_each(|e| *e = moved(*e));
    for e in straight.0.into_iter().chain(straight.1.into_iter().map(|t| all_quads + t)) {
        mesh.report.straightened_elements.push(index(e)?);
    }
    mesh.report.straightened_elements.sort_unstable();
    // The counts that read every element.
    let new = mesh.quads.iter().skip(quads).map(|q| &q[..]).chain(mesh.triangles.iter().skip(tris).map(|t| &t[..]));
    mesh.report.poor += corner_angles(&mesh.points, new).2;
    let mut uses: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    for e in mesh.quads.iter().map(|q| &q[..]).chain(mesh.triangles.iter().map(|t| &t[..])) {
        for (a, b) in e.iter().zip(e.iter().cycle().skip(1)) {
            *uses.entry((*a.min(b), *a.max(b))).or_default() += 1;
        }
    }
    mesh.report.free_edges = uses.values().filter(|&&n| n == 1).count();
    mesh.report.junction_edges = uses.values().filter(|&&n| n > 2).count();
    Ok(mesh)
}
