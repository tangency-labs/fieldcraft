//! Two faces of two bodies that lie on each other in part: each one's outline put into the
//! other, so the region they share is bounded by edges of both ([`remainder`]); and the
//! T-junctions of surfaces tessellated apart along edges they share ([`split_t_junctions`]).
//!
//! The faces are put together as two open sheets and their free edges (their outlines) imprinted
//! on each other (the shell mesher's imprinting: the straight walk of Devillers, Pion and
//! Teillaud, its crossings inserted as Steiner points, as a conforming triangulation inserts a
//! segment). The
//! second face's triangles then fall into regions bounded by edges the first face has too
//! (flood fill across the others); a region lies on the first face where every triangle's centre
//! is within the reach of it, off it where none is, and the regions off it are the remainder.

use std::collections::{BTreeMap, BTreeSet};

use super::{P, imprint::imprint};
use crate::surface::weld::weld;
use crate::tet::geometry::closest_on_triangle;
use crate::vec3::{dist, sub};
use crate::{Error, Result};

/// A point is inside an edge when its parameter is this far from the ends (as stitching takes
/// it).
const INSIDE: f64 = 1e-9; // unit-factors: a fraction of the edge

/// What is left of a face off another it overlaps in part ([`remainder`]).
#[derive(Debug, Clone, PartialEq)]
pub enum Remainder {
    /// Its points and triangles.
    Part(Vec<P>, Vec<[u32; 3]>),
    /// No part of it is off the other.
    Covered,
    /// The outlines did not separate it: a region of it lies both on and off the other.
    Unseparated,
}

/// The triangles of face `g` (points, triangles) outside face `f` once each face's outline is put
/// into the other within `reach` (points within `weld_distance` are one). An outline that runs
/// along the other's (collinear rims) leaves it there and is not followed, which the regions do
/// not need: they are bounded by the other face's rim there. Where an outline could not be put
/// in (it crosses one already imprinted, or leaves the face and comes back), a region spans both
/// sides of it, which is [`Remainder::Unseparated`]: every triangle of a region must lie on `f`
/// (its centre within `reach`) or every one off it.
pub fn remainder(f: (&[P], &[[u32; 3]]), g: (&[P], &[[u32; 3]]), weld_distance: f64, reach: f64, max_elements: usize) -> Result<Remainder> {
    let base = u32::try_from(f.0.len()).map_err(|_| Error::Limit("too many points in a face".into()))?;
    let positions: Vec<P> = f.0.iter().chain(g.0).copied().collect();
    let triangles: Vec<[u32; 3]> = f.1.iter().copied().chain(g.1.iter().map(|t| t.map(|v| v + base))).collect();
    let welded = weld(&positions, &triangles, 0.0, weld_distance, max_elements)?;
    let mut points = welded.points;
    let mut tris = welded.triangles;
    let first_g = f.1.len() as u32;
    let mut face: Vec<u32> = welded.source_triangle.iter().map(|&t| u32::from(t >= first_g)).collect();
    // The vertices of each outline go into the other face (splitting the edges they lie on), and
    // the outline's edges are followed through it.
    imprint(&mut points, &mut tris, &mut face, reach, max_elements)?;
    // The edges of the first face's triangles bound the regions of the second's.
    let key = |a: u32, b: u32| (a.min(b), a.max(b));
    let mut f_edges: BTreeSet<(u32, u32)> = BTreeSet::new();
    let mut g_tris_on: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
    for (t, (tri, &fc)) in tris.iter().zip(&face).enumerate() {
        for k in 0..3 {
            let e = key(tri[k], tri[(k + 1) % 3]);
            if fc == 0 {
                f_edges.insert(e);
            } else {
                g_tris_on.entry(e).or_default().push(t);
            }
        }
    }
    let at = |v: u32| points.get(v as usize).copied().unwrap_or([f64::NAN; 3]);
    let f_tris: Vec<[P; 3]> = tris.iter().zip(&face).filter(|(_, fc)| **fc == 0).map(|(t, _)| t.map(at)).collect();
    let mut region = vec![usize::MAX; tris.len()];
    let mut outside: Vec<usize> = Vec::new();
    let mut next = 0usize;
    for start in 0..tris.len() {
        if face.get(start) != Some(&1) || region.get(start) != Some(&usize::MAX) {
            continue;
        }
        // Flood the region of `start` across edges the first face does not have.
        let mut members = vec![start];
        if let Some(r) = region.get_mut(start) {
            *r = next;
        }
        let mut i = 0;
        while let Some(&t) = members.get(i) {
            i += 1;
            let Some(tri) = tris.get(t) else { continue };
            for k in 0..3 {
                let e = key(tri[k], tri[(k + 1) % 3]);
                if f_edges.contains(&e) {
                    continue;
                }
                for &u in g_tris_on.get(&e).into_iter().flatten() {
                    if let Some(r) = region.get_mut(u)
                        && *r == usize::MAX
                    {
                        *r = next;
                        members.push(u);
                    }
                }
            }
        }
        next += 1;
        // The region lies on the first face, or off it: all its triangles' centres alike.
        let on_f = |t: usize| {
            tris.get(t).is_some_and(|tri| {
                let [a, b, c] = tri.map(at);
                let centre = [0, 1, 2].map(|k| (a[k] + b[k] + c[k]) / 3.0);
                f_tris.iter().any(|&[p, q, r]| dist(closest_on_triangle(centre, p, q, r), centre) <= reach)
            })
        };
        let on = members.iter().filter(|&&t| on_f(t)).count();
        if on == 0 {
            outside.extend(members);
        } else if on != members.len() {
            return Ok(Remainder::Unseparated);
        }
    }
    outside.sort_unstable();
    let mut new: BTreeMap<u32, u32> = BTreeMap::new();
    let mut out_points: Vec<P> = Vec::new();
    let mut out_tris = Vec::with_capacity(outside.len());
    for t in outside {
        let Some(tri) = tris.get(t) else { continue };
        let mut r = [0u32; 3];
        for (slot, &v) in r.iter_mut().zip(tri) {
            let id = u32::try_from(out_points.len()).map_err(|_| Error::Limit("too many points in a face".into()))?;
            *slot = *new.entry(v).or_insert_with(|| {
                out_points.push(at(v));
                id
            });
        }
        out_tris.push(r);
    }
    Ok(if out_tris.is_empty() { Remainder::Covered } else { Remainder::Part(out_points, out_tris) })
}

/// Split every edge of `triangles` (over `points`) through the points of them that lie inside
/// the edge within `reach` and away from its ends: where surfaces tessellated apart share an
/// edge, one has points the other's chord runs past, and the edge is then one for both. Each
/// split halves the triangles on the edge through the point (their `tags` kept), as stitching
/// splits an open edge. Returns the splits made.
pub fn split_t_junctions(points: &[P], triangles: &mut Vec<[u32; 3]>, tags: &mut Vec<u32>, reach: f64) -> Result<usize> {
    let at = |v: u32| points.get(v as usize).copied().unwrap_or([f64::NAN; 3]);
    // The edges and the triangles on each.
    let mut on: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
    for (t, tri) in triangles.iter().enumerate() {
        for k in 0..3 {
            let (u, v) = (tri[k], tri[(k + 1) % 3]);
            on.entry((u.min(v), u.max(v))).or_default().push(t);
        }
    }
    let used: BTreeSet<u32> = triangles.iter().flatten().copied().collect();
    // A grid of the points, cells as large as the mean edge.
    let mean = on.keys().map(|&(u, v)| dist(at(u), at(v))).sum::<f64>() / on.len().max(1) as f64;
    let cell = mean.max(reach);
    if !(cell > 0.0 && cell.is_finite() && reach >= 0.0) {
        return Ok(0);
    }
    let key = |p: P| p.map(|c| (c / cell).floor() as i64);
    let mut grid: BTreeMap<[i64; 3], Vec<u32>> = BTreeMap::new();
    for &v in &used {
        grid.entry(key(at(v))).or_default().push(v);
    }
    // Per edge, the points inside it, by their parameter along it.
    let mut splits: Vec<((u32, u32), Vec<(f64, u32)>)> = Vec::new();
    for &(u, v) in on.keys() {
        let (a, b) = (at(u), at(v));
        let d = sub(b, a);
        let len2 = d.iter().map(|x| x * x).sum::<f64>();
        if !(len2 > 0.0) {
            continue;
        }
        let lo = key([0, 1, 2].map(|k| a[k].min(b[k]) - reach));
        let hi = key([0, 1, 2].map(|k| a[k].max(b[k]) + reach));
        let mut inside: Vec<(f64, u32)> = Vec::new();
        for (c, list) in grid.range(lo..=hi) {
            if (0..3).any(|k| c[k] < lo[k] || c[k] > hi[k]) {
                continue;
            }
            for &w in list {
                if w == u || w == v {
                    continue;
                }
                let p = at(w);
                let s = [0, 1, 2].map(|k| (p[k] - a[k]) * d[k]).iter().sum::<f64>() / len2;
                let foot = [0, 1, 2].map(|k| a[k] + s * d[k]);
                if s > INSIDE && s < 1.0 - INSIDE && dist(p, foot) <= reach && dist(p, a) > reach && dist(p, b) > reach {
                    inside.push((s, w));
                }
            }
        }
        if !inside.is_empty() {
            inside.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
            inside.dedup_by_key(|x| x.1);
            splits.push(((u, v), inside));
        }
    }
    // Split each edge at its points in turn, from its first end.
    let mut made = 0;
    for ((u, v), inside) in splits {
        let mut from = u;
        for (_, w) in inside {
            let edge = (from.min(v), from.max(v));
            for t in on.remove(&edge).unwrap_or_default() {
                let Some(tri) = triangles.get(t).copied() else { continue };
                let Some(k) = (0..3).find(|&k| {
                    let (x, y) = (tri[k], tri[(k + 1) % 3]);
                    (x, y) == (from, v) || (x, y) == (v, from)
                }) else {
                    continue;
                };
                let (s, e, o) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
                if o == w {
                    // A triangle with the point as its own corner on this edge has no area.
                    continue;
                }
                let tag = tags.get(t).copied().unwrap_or(0);
                if let Some(slot) = triangles.get_mut(t) {
                    *slot = [s, w, o];
                }
                let t2 = triangles.len();
                triangles.push([w, e, o]);
                tags.push(tag);
                made += 1;
                // The edges the halves change.
                if let Some(list) = on.get_mut(&(e.min(o), e.max(o))) {
                    list.retain(|&x| x != t);
                    list.push(t2);
                }
                on.entry((s.min(w), s.max(w))).or_default().push(t);
                on.entry((w.min(e), w.max(e))).or_default().push(t2);
                on.entry((w.min(o), w.max(o))).or_default().extend([t, t2]);
            }
            from = w;
        }
    }
    Ok(made)
}
