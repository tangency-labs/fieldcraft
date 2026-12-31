//! Edges that touch become one: where a face's edge runs along another face's edges with nodes at
//! other places (solids side by side, each closed, cut from one part), each is split at the other's
//! nodes, so both have the same edges and the mesh is one across them.
//!
//! The nodes on faces' edges are looked up along every such edge, in a bounding-box tree over the
//! edges. A node within the distance of an edge, and farther than it from the edge's ends, splits
//! the triangles on that edge. The surface does not move but for the distance, and a split that
//! would leave a triangle without area or turn it over is not made.

use std::collections::BTreeMap;

use super::{GRAIN, P, edge_groups, edge_list, exact, index, min_area, normal};
use crate::tet::geometry::{Tree, closest_on_segment};
use crate::vec3::{dist, dot, norm, sub};
use crate::{Error, Result};

/// Split the edges between faces at the nodes of other such edges within `distance` of them; the
/// number of splits.
pub(super) fn conform(points: &[P], tris: &mut Vec<[u32; 3]>, face: &mut Vec<u32>, distance: f64, max_elements: usize) -> Result<usize> {
    let pt = |v: u32| points.get(v as usize).copied().unwrap_or([0.0; 3]);
    let edges = edge_list(tris);
    let mut between: Vec<(u32, u32)> = Vec::new();
    let mut around: BTreeMap<(u32, u32), Vec<u32>> = BTreeMap::new();
    for (a, b, r) in edge_groups(&edges) {
        let group = edges.get(r).unwrap_or_default();
        if !super::twins::odd_faces(group, face).is_empty() {
            between.push((a, b));
        }
        around.insert((a, b), group.iter().map(|e| e.2).collect());
    }
    let mut nodes: Vec<u32> = between.iter().flat_map(|&(a, b)| [a, b]).collect();
    nodes.sort_unstable();
    nodes.dedup();
    let boxes: Vec<(P, P)> = between
        .iter()
        .map(|&(a, b)| {
            let (p, q) = (pt(a), pt(b));
            ([0, 1, 2].map(|k| p[k].min(q[k])), [0, 1, 2].map(|k| p[k].max(q[k])))
        })
        .collect();
    let tree = Tree::build(&boxes);
    // Per edge, the nodes inside it, by how far along it they are.
    let mut inside: BTreeMap<usize, Vec<(f64, u32)>> = BTreeMap::new();
    for (i, &v) in nodes.iter().enumerate() {
        if i.is_multiple_of(GRAIN) {
            fieldcraft_model::progress::check()?;
        }
        let p = pt(v);
        for k in tree.within(p, distance, &|_| true) {
            let Some(&(a, b)) = between.get(k as usize) else { continue };
            let (x, y) = (pt(a), pt(b));
            if v != a && v != b && dist(p, closest_on_segment(p, x, y)) <= distance && dist(p, x) > distance && dist(p, y) > distance {
                let along = sub(y, x);
                inside.entry(k as usize).or_default().push((dot(sub(p, x), along) / dot(along, along), v));
            }
        }
    }
    let mut splits = 0;
    for (k, mut list) in inside {
        let Some(&(a, b)) = between.get(k) else { continue };
        list.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        let mut from = a;
        for (_, x) in list {
            if split(points, tris, face, &mut around, (from, b), x)? {
                splits += 1;
                from = x;
            }
            if tris.len() > max_elements {
                return Err(Error::Limit(format!("matching the faces' edges makes more than the {max_elements} elements allowed")));
            }
        }
    }
    Ok(splits)
}

/// Split the triangles on edge `a`–`b` at node `x`, unless one would lose its area or turn over.
fn split(
    points: &[P],
    tris: &mut Vec<[u32; 3]>,
    face: &mut Vec<u32>,
    around: &mut BTreeMap<(u32, u32), Vec<u32>>,
    (a, b): (u32, u32),
    x: u32,
) -> Result<bool> {
    let key = |u: u32, v: u32| (u.min(v), u.max(v));
    let pt = |v: u32| points.get(v as usize).copied().unwrap_or([0.0; 3]);
    let Some(on) = around.get(&key(a, b)).cloned() else { return Ok(false) };
    // Each triangle u v w on the edge, u v along it, becomes u x w and x v w.
    let mut halves: Vec<(u32, [u32; 3], [u32; 3])> = Vec::with_capacity(on.len());
    for &t in &on {
        let Some(&tri) = tris.get(t as usize) else { return Ok(false) };
        let Some(k) = (0..3).find(|&k| key(tri[k], tri[(k + 1) % 3]) == key(a, b)) else { return Ok(false) };
        let (u, v, w) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
        let (one, two) = ([u, x, w], [x, v, w]);
        let before = tri.map(pt);
        let kept = |after: [P; 3]| {
            let size = dist(after[0], after[1]).max(dist(after[1], after[2])).max(dist(after[2], after[0]));
            0.5 * norm(normal(after[0], after[1], after[2])) > min_area(&after, size) && exact::same_facing(before, after)
        };
        if w == x || !kept(one.map(pt)) || !kept(two.map(pt)) {
            return Ok(false);
        }
        halves.push((t, one, two));
    }
    around.remove(&key(a, b));
    for (t, one, two) in halves {
        let new = index(tris.len())?;
        let f = face.get(t as usize).copied().unwrap_or(0);
        if let Some(slot) = tris.get_mut(t as usize) {
            *slot = one;
        }
        tris.push(two);
        face.push(f);
        let [u, _, w] = one;
        let [_, v, _] = two;
        around.entry(key(u, x)).or_default().push(t);
        around.entry(key(x, v)).or_default().push(new);
        around.entry(key(x, w)).or_default().extend([t, new]);
        for s in around.entry(key(v, w)).or_default().iter_mut().filter(|s| **s == t) {
            *s = new;
        }
    }
    Ok(true)
}
