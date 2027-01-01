//! Stitching: closing the gaps of a triangulated surface under a tolerance, so it is watertight
//! (an imported surface as a fluid obstacle; it is never volume-meshed).
//!
//! An imported surface (a 3MF from another tool, faces written apart) can be open along seams
//! where two sides were tessellated separately: their boundary points lie a little apart, or one
//! side has points where the other has a straight run (a T-junction). [`stitch`] closes such
//! gaps when they are under a tolerance:
//! 1. **Vertices.** Points on open edges closer than the tolerance become one point (the first in
//!    index order), and triangles that collapse go.
//! 2. **T-junctions.** A point on an open edge that lies within the tolerance of the inside of
//!    another open edge splits that edge's triangle in two through it.
//!
//! [`join_sheets`] does the T-junction step alone, without merging points, for one surface whose
//! sheets meet three at an edge: a midsurface's rib between two plate strips, which come with only
//! two of them sharing the edge. An open edge is split at the points of another face's triangles
//! within the tolerance of its inside (the shared edge's inner points are on no open edge), so the
//! third sheet shares every piece of it; points of the open edge's own face are left out, so a
//! sheet's own small holes and slots stay as they are.
//!
//! Closing gaps by matching boundary edges under a tolerance, a partly matching edge split at
//! the other's points, is the boundary stitching of G. Barequet and M. Sharir, *Filling gaps in
//! the boundary of a polyhedron*, CAGD 12(2):207–229, 1995, and G. Barequet and S. Kumar,
//! *Repairing CAD models*, Proc. IEEE Visualization 1997, 363–370; a split is kept only where
//! both halves certainly keep the triangle's side (a static error-bound filter, Shewchuk 1997).
//!
//! Only open edges are touched, so a surface without gaps is unchanged; tags stay with the
//! triangles (a split triangle's two halves keep its tag). The result is deterministic: no
//! hash-order iteration (a grid in a `BTreeMap`, points in index order).

use std::collections::BTreeMap;

use crate::{Error, Result, SurfaceMesh};

/// A point is inside an edge when its parameter is this far from the ends.
const INSIDE: f64 = 1e-9; // unit-factors: a fraction of the edge

/// Most vertices a surface stitched may have.
pub const MAX_VERTICES: usize = 20_000_000;
/// Most grid cells the T-junction search visits in one pass (a bound, far above what the grid
/// sized to the open edges needs).
const MAX_CELL_VISITS: usize = 200_000_000;
/// Most passes splitting T-junctions (each split can open another).
const MAX_PASSES: usize = 16;
/// Most passes [`join_sheets`] takes: one per junction point along a coarse edge at worst.
const MAX_JOIN_PASSES: usize = 100_000;

/// Most triangles a join may leave: twice the vertex cap, what a closed surface of
/// [`MAX_VERTICES`] vertices has (Euler: T ≈ 2V).
pub const MAX_JOINED_TRIANGLES: usize = 2 * MAX_VERTICES;

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// What [`stitch`] did.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct StitchReport {
    /// Open edges before and after.
    pub open_before: usize,
    pub open_after: usize,
    /// Points made one with another.
    pub merged: usize,
    /// Triangles split at a T-junction.
    pub split: usize,
    /// Triangles that collapsed and went.
    pub removed: usize,
}

fn dist2(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum()
}

/// For each point of `points` (indices into `positions`, in increasing order), the first of them
/// within `d` (in that order): a grid of cell `d`; identical coordinates only for `d` = 0.
fn cluster(positions: &[[f64; 3]], points: &[usize], d: f64) -> BTreeMap<usize, usize> {
    let mut rep = BTreeMap::new();
    if !(d > 0.0) {
        let mut first: BTreeMap<[u64; 3], usize> = BTreeMap::new();
        for &i in points {
            let Some(p) = positions.get(i) else { continue };
            rep.insert(i, *first.entry(p.map(f64::to_bits)).or_insert(i));
        }
        return rep;
    }
    let cell = |p: [f64; 3]| p.map(|c| (c / d).floor() as i64);
    let mut grid: BTreeMap<[i64; 3], Vec<usize>> = BTreeMap::new();
    for &i in points {
        let Some(&p) = positions.get(i) else { continue };
        let c = cell(p);
        let mut found: Option<usize> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    for &j in grid.get(&[c[0].saturating_add(dx), c[1].saturating_add(dy), c[2].saturating_add(dz)]).into_iter().flatten() {
                        if positions.get(j).is_some_and(|&q| dist2(p, q) <= d * d) && found.is_none_or(|f| j < f) {
                            found = Some(j);
                        }
                    }
                }
            }
        }
        match found {
            Some(j) => {
                rep.insert(i, j);
            }
            None => {
                grid.entry(c).or_default().push(i);
                rep.insert(i, i);
            }
        }
    }
    rep
}

/// The open edges of `triangles`: undirected sides on one triangle only, as (low, high) with
/// the triangle and its side.
fn open_edges(triangles: &[[u32; 3]]) -> Vec<((u32, u32), usize, usize)> {
    let mut sides: BTreeMap<(u32, u32), Vec<(usize, usize)>> = BTreeMap::new();
    for (t, tri) in triangles.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (tri[k], tri[(k + 1) % 3]);
            sides.entry((a.min(b), a.max(b))).or_default().push((t, k));
        }
    }
    sides.into_iter().filter_map(|(e, on)| if let [(t, k)] = on.as_slice() { Some((e, *t, *k)) } else { None }).collect()
}

/// `mesh` with its gaps under `tolerance` (mm) closed (see the module docs).
pub fn stitch(mesh: &SurfaceMesh, tolerance: f64) -> Result<(SurfaceMesh, StitchReport)> {
    if !(tolerance > 0.0 && tolerance.is_finite()) {
        // Its value is in the geometry's millimetres, which the caller may not show: not named.
        return Err(Error::Invalid("the stitch tolerance must be a finite, positive length".into()));
    }
    if mesh.positions.len() > MAX_VERTICES {
        return Err(Error::Invalid(format!("a surface stitched has at most {MAX_VERTICES} vertices")));
    }
    if mesh.positions.iter().flatten().any(|c| !c.is_finite()) {
        return Err(Error::Invalid("the surface has a vertex whose coordinates are not finite".into()));
    }
    let n = u32::try_from(mesh.positions.len()).map_err(|_| Error::Invalid("too many vertices".into()))?;
    if mesh.triangles.iter().flatten().any(|&v| v >= n) || mesh.tri_face.len() != mesh.triangles.len() {
        return Err(Error::Invalid("the surface has a triangle with a vertex out of range, or triangles without tags".into()));
    }
    let mut out = mesh.clone();
    let mut report = StitchReport::default();
    // Copies of one point (within the surface's own weld distance) are one point first.
    let all: Vec<usize> = (0..mesh.positions.len()).collect();
    let same = cluster(&mesh.positions, &all, mesh.weld_distance.max(0.0));
    let canon = |v: u32, map: &BTreeMap<usize, usize>| map.get(&(v as usize)).map_or(v, |&r| r as u32);
    for t in &mut out.triangles {
        *t = t.map(|v| canon(v, &same));
    }
    let open = open_edges(&out.triangles);
    report.open_before = open.len();
    // 1. Open points within the tolerance are one point.
    let mut points: Vec<usize> = open.iter().flat_map(|((a, b), _, _)| [*a as usize, *b as usize]).collect();
    points.sort_unstable();
    points.dedup();
    let snap = cluster(&out.positions, &points, tolerance);
    report.merged = snap.iter().filter(|(i, r)| i != r).count();
    for t in &mut out.triangles {
        *t = t.map(|v| canon(v, &snap));
    }
    let before = out.triangles.len();
    let keep: Vec<bool> = out.triangles.iter().map(|t| t[0] != t[1] && t[1] != t[2] && t[0] != t[2]).collect();
    let mut k = keep.iter();
    out.triangles.retain(|_| k.next().copied().unwrap_or(false));
    let mut k = keep.iter();
    out.tri_face.retain(|_| k.next().copied().unwrap_or(false));
    report.removed = before - out.triangles.len();
    // 2. T-junctions: an open point on the inside of another open edge splits its triangle.
    for _ in 0..MAX_PASSES {
        let open = open_edges(&out.triangles);
        let mut points: Vec<u32> = open.iter().flat_map(|((a, b), _, _)| [*a, *b]).collect();
        points.sort_unstable();
        points.dedup();
        // The open points in a grid with cells as large as the open edges are long on average
        // (and no smaller than the tolerance), so an edge looks at the few cells around it.
        let lengths: f64 =
            open.iter().filter_map(|((a, b), _, _)| Some(dist2(*out.positions.get(*a as usize)?, *out.positions.get(*b as usize)?).sqrt())).sum();
        let cell = (lengths / open.len().max(1) as f64).max(tolerance);
        let key = |p: [f64; 3]| p.map(|c| (c / cell).floor() as i64);
        let mut grid: BTreeMap<[i64; 3], Vec<u32>> = BTreeMap::new();
        for &v in &points {
            if let Some(&p) = out.positions.get(v as usize) {
                grid.entry(key(p)).or_default().push(v);
            }
        }
        let mut visits = 0usize;
        // The first edge (in order) each triangle side is split at, by the point nearest its start.
        let mut splits: BTreeMap<usize, (usize, u32)> = BTreeMap::new();
        for ((a, b), t, side) in &open {
            let (Some(&pa), Some(&pb)) = (out.positions.get(*a as usize), out.positions.get(*b as usize)) else { continue };
            let ab = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
            let l2 = dist2(pa, pb);
            if !(l2 > 0.0) {
                continue;
            }
            let mut best: Option<(f64, u32)> = None;
            let lo = key([0, 1, 2].map(|k| pa[k].min(pb[k]) - tolerance));
            let hi = key([0, 1, 2].map(|k| pa[k].max(pb[k]) + tolerance));
            let span = (0..3)
                .map(|k| usize::try_from(hi[k].saturating_sub(lo[k]).saturating_add(1)).unwrap_or(usize::MAX))
                .fold(1usize, usize::saturating_mul);
            visits = visits.saturating_add(span);
            if visits > MAX_CELL_VISITS {
                return Err(Error::Invalid(format!("the open edges are too many or too uneven to stitch ({} open edges)", open.len())));
            }
            let near = (lo[0]..=hi[0])
                .flat_map(|x| (lo[1]..=hi[1]).flat_map(move |y| (lo[2]..=hi[2]).map(move |z| [x, y, z])))
                .flat_map(|c| grid.get(&c).into_iter().flatten().copied());
            for v in near {
                if v == *a || v == *b {
                    continue;
                }
                let Some(&p) = out.positions.get(v as usize) else { continue };
                let s = ((p[0] - pa[0]) * ab[0] + (p[1] - pa[1]) * ab[1] + (p[2] - pa[2]) * ab[2]) / l2;
                if !(s > INSIDE && s < 1.0 - INSIDE) {
                    continue;
                }
                let q = [pa[0] + s * ab[0], pa[1] + s * ab[1], pa[2] + s * ab[2]];
                if dist2(p, q) <= tolerance * tolerance && best.is_none_or(|(bs, _)| s < bs) {
                    best = Some((s, v));
                }
            }
            if let Some((_, v)) = best {
                splits.entry(*t).or_insert((*side, v));
            }
        }
        if splits.is_empty() {
            break;
        }
        for (t, (side, v)) in splits {
            let (Some(&tri), Some(&tag)) = (out.triangles.get(t), out.tri_face.get(t)) else { continue };
            let (a, b, c) = (tri[side], tri[(side + 1) % 3], tri[(side + 2) % 3]);
            if let Some(slot) = out.triangles.get_mut(t) {
                *slot = [a, v, c];
            }
            out.triangles.push([v, b, c]);
            out.tri_face.push(tag);
            report.split += 1;
        }
    }
    report.open_after = open_edges(&out.triangles).len();
    Ok((out, report))
}

/// The T-junctions of one surface's sheets (see the module docs): every open edge split at the
/// points of other faces' triangles within `tolerance` (mm) of its inside, nothing merged. Only
/// the faces `joins` takes part, with their open edges and their points (a surface body's sheets
/// among solid skins meshed with them, which are left as they are).
pub fn join_sheets(mesh: &SurfaceMesh, tolerance: f64, joins: &dyn Fn(u32) -> bool) -> Result<(SurfaceMesh, StitchReport)> {
    if !(tolerance > 0.0 && tolerance.is_finite()) {
        return Err(Error::Invalid("the stitch tolerance must be a finite, positive length".into()));
    }
    if mesh.positions.len() > MAX_VERTICES {
        return Err(Error::Invalid(format!("a surface stitched has at most {MAX_VERTICES} vertices")));
    }
    if mesh.positions.iter().flatten().any(|c| !c.is_finite()) {
        return Err(Error::Invalid("the surface has a vertex whose coordinates are not finite".into()));
    }
    let n = u32::try_from(mesh.positions.len()).map_err(|_| Error::Invalid("too many vertices".into()))?;
    if mesh.triangles.iter().flatten().any(|&v| v >= n) || mesh.tri_face.len() != mesh.triangles.len() {
        return Err(Error::Invalid("the surface has a triangle with a vertex out of range, or triangles without tags".into()));
    }
    let mut out = mesh.clone();
    let mut report = StitchReport { open_before: open_edges(&out.triangles).len(), ..StitchReport::default() };
    // Each pass splits a triangle once, so a coarse edge along many junction points takes as many
    // passes; bounded by the points there are, and an error past the bound, never a partial join.
    let passes = mesh.positions.len().saturating_add(1).min(MAX_JOIN_PASSES);
    let mut done = false;
    for _ in 0..passes {
        let open = open_edges(&out.triangles);
        if open.is_empty() {
            done = true;
            break;
        }
        // Each point with the faces of the triangles it is a corner of.
        let mut faces_at: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
        for (tri, &tag) in out.triangles.iter().zip(&out.tri_face).filter(|(_, tag)| joins(**tag)) {
            for &v in tri {
                let f = faces_at.entry(v).or_default();
                if !f.contains(&tag) {
                    f.push(tag);
                }
            }
        }
        let lengths: f64 =
            open.iter().filter_map(|((a, b), _, _)| Some(dist2(*out.positions.get(*a as usize)?, *out.positions.get(*b as usize)?).sqrt())).sum();
        let cell = (lengths / open.len().max(1) as f64).max(tolerance);
        let key = |p: [f64; 3]| p.map(|c| (c / cell).floor() as i64);
        let mut grid: BTreeMap<[i64; 3], Vec<u32>> = BTreeMap::new();
        for &v in faces_at.keys() {
            if let Some(&p) = out.positions.get(v as usize) {
                grid.entry(key(p)).or_default().push(v);
            }
        }
        let mut visits = 0usize;
        let mut splits: BTreeMap<usize, (usize, u32)> = BTreeMap::new();
        for ((a, b), t, side) in &open {
            let (Some(&pa), Some(&pb), Some(&tag)) = (out.positions.get(*a as usize), out.positions.get(*b as usize), out.tri_face.get(*t)) else {
                continue;
            };
            if !joins(tag) {
                continue;
            }
            // The triangle's third corner: each half the split makes must keep its normal's side.
            let Some(&pc) = out.triangles.get(*t).and_then(|tri| tri.get((side + 2) % 3)).and_then(|&c| out.positions.get(c as usize)) else {
                continue;
            };
            let normal = cross(sub(pb, pa), sub(pc, pa));
            let ab = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
            let l2 = dist2(pa, pb);
            if !(l2 > 0.0) {
                continue;
            }
            let lo = key([0, 1, 2].map(|k| pa[k].min(pb[k]) - tolerance));
            let hi = key([0, 1, 2].map(|k| pa[k].max(pb[k]) + tolerance));
            let span = (0..3)
                .map(|k| usize::try_from(hi[k].saturating_sub(lo[k]).saturating_add(1)).unwrap_or(usize::MAX))
                .fold(1usize, usize::saturating_mul);
            visits = visits.saturating_add(span);
            if visits > MAX_CELL_VISITS {
                return Err(Error::Invalid(format!("the open edges are too many or too uneven to stitch ({} open edges)", open.len())));
            }
            let near = (lo[0]..=hi[0])
                .flat_map(|x| (lo[1]..=hi[1]).flat_map(move |y| (lo[2]..=hi[2]).map(move |z| [x, y, z])))
                .flat_map(|c| grid.get(&c).into_iter().flatten().copied());
            let mut best: Option<(f64, u32)> = None;
            for v in near {
                // Another sheet's point: never one of this face's own (its third corner, a hole's rim).
                if faces_at.get(&v).is_none_or(|f| f.contains(&tag)) {
                    continue;
                }
                let Some(&p) = out.positions.get(v as usize) else { continue };
                let s = ((p[0] - pa[0]) * ab[0] + (p[1] - pa[1]) * ab[1] + (p[2] - pa[2]) * ab[2]) / l2;
                if !(s > INSIDE && s < 1.0 - INSIDE) {
                    continue;
                }
                let q = [pa[0] + s * ab[0], pa[1] + s * ab[1], pa[2] + s * ab[2]];
                let keeps = |x: [f64; 3], y: [f64; 3]| keeps_side(x, y, pc, normal);
                if dist2(p, q) <= tolerance * tolerance && keeps(pa, p) && keeps(p, pb) && best.is_none_or(|(bs, _)| s < bs) {
                    best = Some((s, v));
                }
            }
            if let Some((_, v)) = best {
                splits.entry(*t).or_insert((*side, v));
            }
        }
        if splits.is_empty() {
            done = true;
            break;
        }
        // Each split adds a triangle: capped before any is added, so a join that would grow
        // past the cap is an error, never a partial join.
        if out.triangles.len().saturating_add(splits.len()) > MAX_JOINED_TRIANGLES {
            return Err(Error::Invalid(format!("joining the sheets would make more than {MAX_JOINED_TRIANGLES} triangles")));
        }
        for (t, (side, v)) in splits {
            let (Some(&tri), Some(&tag)) = (out.triangles.get(t), out.tri_face.get(t)) else { continue };
            let (a, b, c) = (tri[side], tri[(side + 1) % 3], tri[(side + 2) % 3]);
            if let Some(slot) = out.triangles.get_mut(t) {
                *slot = [a, v, c];
            }
            out.triangles.push([v, b, c]);
            out.tri_face.push(tag);
            report.split += 1;
        }
    }
    if !done {
        return Err(Error::Invalid(format!("joining the sheets needs more than {passes} passes of T-junction splits")));
    }
    report.open_after = open_edges(&out.triangles).len();
    Ok((out, report))
}

/// Whether the triangle `x`, `y`, `c` faces the side of `normal`, certainly: the sign of
/// (y − x) × (c − x) · normal taken only where it exceeds a bound on its rounding error (a static
/// error-bound filter as in Shewchuk, "Adaptive precision floating-point arithmetic and fast robust
/// geometric predicates", DCG 18, 1997, §4); a value within the bound (a half of zero area, a
/// point on another side's line) is no.
///
/// The three vectors are first scaled by powers of two (exact) to a largest component near one,
/// so the products neither underflow nor overflow and the bound holds at any scale of the input.
fn keeps_side(x: [f64; 3], y: [f64; 3], c: [f64; 3], normal: [f64; 3]) -> bool {
    let (u, v, normal) = (unit_scale(sub(y, x)), unit_scale(sub(c, x)), unit_scale(normal));
    let value = dot(cross(u, v), normal);
    // The permanent: the same sum with every product taken by its magnitude.
    let a = |p: f64| p.abs();
    let permanent = (a(u[1] * v[2]) + a(u[2] * v[1])) * a(normal[0])
        + (a(u[2] * v[0]) + a(u[0] * v[2])) * a(normal[1])
        + (a(u[0] * v[1]) + a(u[1] * v[0])) * a(normal[2]);
    // The differences, the products and the sums each round once: a few units of f64's epsilon
    // of the permanent bound them all; eight is generous.
    value > ERROR_BOUND * permanent
}

/// The rounding bound of [`keeps_side`], as a multiple of the permanent.
const ERROR_BOUND: f64 = 8.0 * f64::EPSILON;

/// `v` times the power of two that brings its largest component into [1, 2): exact, as long as
/// no component is more than about 2¹⁰²² times smaller than the largest (it would then round
/// towards zero, far below the error bound).
fn unit_scale(v: [f64; 3]) -> [f64; 3] {
    let largest = v.iter().fold(0.0f64, |m, c| m.max(c.abs()));
    if !(largest > 0.0 && largest.is_finite()) {
        return v;
    }
    // The exponent of the largest component; two steps keep each factor a normal number.
    let e = largest.log2().floor() as i32;
    let (half, rest) = (-e / 2, -e - (-e / 2));
    v.map(|c| c * 2f64.powi(half) * 2f64.powi(rest))
}

#[doc(hidden)]
/// The unit cube's surface, each face with its own four corners (a triangle soup by face),
/// tagged by face; the top face (+z) raised by `lift` and, with `t_junction`, its +x side
/// split at its middle on the side face only.
pub fn test_cube(lift: f64, t_junction: bool) -> SurfaceMesh {
    let mut m = SurfaceMesh::default();
    // Each face: four corners counter-clockwise from outside.
    let faces: [[[f64; 3]; 4]; 6] = [
        [[0., 0., 0.], [0., 1., 0.], [1., 1., 0.], [1., 0., 0.]],
        [[0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]],
        [[0., 0., 0.], [1., 0., 0.], [1., 0., 1.], [0., 0., 1.]],
        [[0., 1., 0.], [0., 1., 1.], [1., 1., 1.], [1., 1., 0.]],
        [[0., 0., 0.], [0., 0., 1.], [0., 1., 1.], [0., 1., 0.]],
        [[1., 0., 0.], [1., 1., 0.], [1., 1., 1.], [1., 0., 1.]],
    ];
    for (f, q) in faces.iter().enumerate() {
        let base = m.positions.len() as u32;
        let q = q.map(|p| if f == 1 { [p[0], p[1], p[2] + lift] } else { p });
        m.positions.extend(q);
        if t_junction && f == 5 {
            // The +x face's top side has a point at its middle: a fan from it.
            m.positions.push([1.0, 0.5, 1.0]);
            let mid = base + 4;
            for t in [[base, base + 1, mid], [base + 1, base + 2, mid], [base + 3, base, mid]] {
                m.triangles.push(t);
                m.tri_face.push(f as u32);
            }
            continue;
        }
        for t in [[base, base + 1, base + 2], [base, base + 2, base + 3]] {
            m.triangles.push(t);
            m.tri_face.push(f as u32);
        }
    }
    m
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_gap_under_the_tolerance_closes() {
        let (m, r) = stitch(&test_cube(0.01, false), 0.05).unwrap();
        assert!(r.open_before > 0 && r.open_after == 0, "{r:?}");
        assert_eq!(r.merged, 4, "the raised top's corners");
        assert!((m.enclosed_volume() - 1.0).abs() < 0.02, "{}", m.enclosed_volume());
        assert_eq!(m.triangles.len(), m.tri_face.len());
        // Over the tolerance: left open.
        let (_, r) = stitch(&test_cube(0.1, false), 0.05).unwrap();
        assert_eq!(r.open_after, r.open_before);
        // A closed surface is unchanged.
        let (m, r) = stitch(&test_cube(0.0, false), 0.05).unwrap();
        assert_eq!((r.open_before, r.open_after, r.merged, r.split, r.removed), (0, 0, 0, 0, 0));
        assert_eq!(m.triangles.len(), 12);
    }

    #[test]
    fn a_t_junction_splits_the_triangle_across() {
        let (m, r) = stitch(&test_cube(0.0, true), 1e-6).unwrap();
        assert!(r.open_before > 0, "{r:?}");
        assert_eq!((r.open_after, r.split), (0, 1), "{r:?}");
        assert_eq!(m.tri_face.iter().filter(|&&f| f == 1).count(), 3, "the top's triangle split in two");
        assert!((m.enclosed_volume() - 1.0).abs() < 1e-12);
    }

    /// A rib on a plate whose two halves share their edge in two pieces, the rib's own edge in one
    /// (#2193): the rib's edge is split at the shared edge's middle point, so all three faces
    /// share both pieces.
    #[test]
    fn an_open_edge_along_a_shared_edge_is_split_at_its_points() {
        // 0, 1, 2: the junction's ends and middle; 3, 4 one half's far side, 5, 6 the other's, 7, 8 the rib's top.
        let m = SurfaceMesh {
            positions: vec![
                [1., 0., 0.],
                [1., 0., 1.],
                [1., 0., 0.5],
                [0., 0., 0.],
                [0., 0., 1.],
                [2., 0., 0.],
                [2., 0., 1.],
                [1., 1., 0.],
                [1., 1., 1.],
            ],
            triangles: vec![[3, 0, 2], [3, 2, 4], [4, 2, 1], [0, 5, 2], [2, 5, 6], [2, 6, 1], [0, 1, 8], [0, 8, 7]],
            tri_face: vec![0, 0, 0, 1, 1, 1, 2, 2],
            ..SurfaceMesh::default()
        };
        let (out, r) = join_sheets(&m, 1e-6, &|_| true).unwrap();
        assert_eq!(r.split, 1, "{r:?}");
        let three = |a: u32, b: u32| {
            out.triangles.iter().filter(|t| (0..3).any(|k| [t[k], t[(k + 1) % 3]] == [a, b] || [t[k], t[(k + 1) % 3]] == [b, a])).count()
        };
        assert_eq!((three(0, 2), three(2, 1)), (3, 3), "{:?}", out.triangles);
    }

    /// Faces `joins` leaves out take no part: their points split nothing (a solid skin meshed
    /// with a surface body).
    #[test]
    fn faces_left_out_lend_no_points() {
        let m = SurfaceMesh {
            positions: vec![
                [1., 0., 0.],
                [1., 0., 1.],
                [1., 0., 0.5],
                [0., 0., 0.],
                [0., 0., 1.],
                [2., 0., 0.],
                [2., 0., 1.],
                [1., 1., 0.],
                [1., 1., 1.],
            ],
            triangles: vec![[3, 0, 2], [3, 2, 4], [4, 2, 1], [0, 5, 2], [2, 5, 6], [2, 6, 1], [0, 1, 8], [0, 8, 7]],
            tri_face: vec![0, 0, 0, 1, 1, 1, 2, 2],
            ..SurfaceMesh::default()
        };
        let (_, r) = join_sheets(&m, 1e-6, &|f| f == 2).unwrap();
        assert_eq!(r.split, 0, "the strips' points are left out: {r:?}");
    }

    /// A point on the line of another side of the triangle would leave a half of zero area: no
    /// split, whatever the rounding.
    #[test]
    fn a_split_into_a_zero_area_half_is_refused() {
        assert!(!super::keeps_side([0., 0., 0.], [1., 0., 0.], [2., 0., 0.], [0., 0., 1.]));
        assert!(super::keeps_side([0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]));
        // Three points on one line whose rounded cross product comes out positive (6.9e-18): the
        // bare sign would keep the split, the filter does not.
        let (x, y, c) = (
            [0.4837632216287021, 0.7181617337066333, 0.0],
            [0.6443063127356011, 1.0299937175940557, 0.0],
            [0.6656451624480355, 1.0714413799869098, 0.0],
        );
        assert!(super::dot(super::cross(super::sub(y, x), super::sub(c, x)), [0., 0., 1.]) > 0.0);
        assert!(!super::keeps_side(x, y, c, [0., 0., 1.]));
    }

    /// A sheet's own points never split its open edges: a triangle whose third corner lies within
    /// the tolerance of its open side, or a small hole's rim, are left as they are.
    #[test]
    fn a_sheets_own_points_do_not_split_it() {
        let m = SurfaceMesh {
            positions: vec![[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0.5, 0.4, 0.]],
            triangles: vec![[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]],
            tri_face: vec![0, 0, 0, 0],
            ..SurfaceMesh::default()
        };
        let (out, r) = join_sheets(&m, 0.41, &|_| true).unwrap();
        assert_eq!((r.split, out.triangles.len()), (0, 4), "{r:?}");
    }

    /// A point beyond a thin triangle's far corner would turn both halves over: not taken. And a
    /// coarse edge along many junction points is split at every one of them in one call.
    #[test]
    fn a_split_never_turns_a_triangle_over_and_takes_every_point() {
        let thin = SurfaceMesh {
            positions: vec![[0., 0., 0.], [10., 0., 0.], [5., 0.05, 0.], [5., 0.09, 0.], [5., 0.09, 1.], [6., 0.09, 1.]],
            triangles: vec![[0, 1, 2], [3, 4, 5]],
            tri_face: vec![0, 1],
            ..SurfaceMesh::default()
        };
        let (out, r) = join_sheets(&thin, 0.1, &|_| true).unwrap();
        assert_eq!((r.split, out.triangles.len()), (0, 2), "{r:?}");
        // Two strips sharing an edge in 20 pieces, a rib along it in one.
        let n = 20u32;
        let mut positions: Vec<[f64; 3]> = (0..=n).map(|k| [f64::from(k), 0., 0.]).collect();
        let (left, right, top) = (positions.len() as u32, positions.len() as u32 + 1, positions.len() as u32 + 2);
        positions.extend([[0., -1., 0.], [0., 1., 0.], [0., 0., 1.], [f64::from(n), 0., 1.]]);
        let mut triangles = Vec::new();
        let mut tri_face = Vec::new();
        for k in 0..n {
            triangles.push([left, k + 1, k]);
            triangles.push([right, k, k + 1]);
            tri_face.extend([0, 1]);
        }
        triangles.extend([[0, n, top + 1], [0, top + 1, top]]);
        tri_face.extend([2, 2]);
        let m = SurfaceMesh { positions, triangles, tri_face, ..SurfaceMesh::default() };
        let (_, r) = join_sheets(&m, 1e-6, &|_| true).unwrap();
        assert_eq!(r.split, (n - 1) as usize, "{r:?}");
    }

    /// The same surface scaled by 2⁻²⁷⁰, 1 and 2²⁷⁰ joins the same way: the orientation filter
    /// neither underflows into a wrong certified sign nor overflows.
    #[test]
    fn the_join_does_not_depend_on_the_scale() {
        let points = [[0., 0., 0.], [1., 1., 2.], [4., 2., 1.], [0.51, 4.5, -0.5], [0.51, 104.5, -0.5], [0.51, 104.5, 99.5]];
        let joined = |h: f64| {
            let m = SurfaceMesh {
                positions: points.iter().map(|p| p.map(|c| c * h)).collect(),
                triangles: vec![[0, 1, 2], [3, 4, 5]],
                tri_face: vec![0, 1],
                ..SurfaceMesh::default()
            };
            join_sheets(&m, 8.0 * h, &|_| true).unwrap().0.triangles
        };
        let unit = joined(1.0);
        assert_eq!(joined(2f64.powi(-270)), unit);
        assert_eq!(joined(2f64.powi(270)), unit);
        for v in [[3.0, -1e-300, 0.0], [1e-310, 0.0, 0.0], [0.0; 3]] {
            let w = unit_scale(v);
            assert!(w.iter().zip(&v).all(|(a, b)| a.signum() == b.signum() || *b == 0.0), "{v:?} {w:?}");
        }
    }

    #[test]
    fn hostile_input_is_an_error() {
        let c = test_cube(0.0, false);
        for t in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(stitch(&c, t).is_err());
            assert!(join_sheets(&c, t, &|_| true).is_err());
        }
        let mut bad = c.clone();
        bad.triangles.push([0, 1, 999]);
        bad.tri_face.push(0);
        assert!(stitch(&bad, 0.1).is_err());
        let mut untagged = c.clone();
        untagged.tri_face.pop();
        assert!(stitch(&untagged, 0.1).is_err());
        // A vertex that is not a number, or out at infinity, is refused, not a panic.
        for v in [f64::NAN, f64::INFINITY, -f64::INFINITY] {
            let mut odd = c.clone();
            odd.positions[3][0] = v;
            assert!(stitch(&odd, 0.1).is_err() && join_sheets(&odd, 0.1, &|_| true).is_err(), "{v}");
        }
        // Huge but finite coordinates stay within the visit bound.
        let mut far = c;
        far.positions[3] = [1e300, -1e300, 1e300];
        let _ = join_sheets(&far, 1e-6, &|_| true);
        let _ = stitch(&far, 1e-6);
    }

    /// A strip of 2000 squares along x, tessellated apart from a strip beside it whose points
    /// sit half-way between the first's (T-junctions all along a 4000-edge seam), closes
    /// quickly through the grid.
    #[test]
    fn a_long_seam_of_t_junctions_closes() {
        let n = 2000u32;
        let mut m = SurfaceMesh::default();
        // Strip A: y in [0, 1], points at x = 0..=n; strip B: y in [-1, 0], its seam points at
        // half-steps, its far side at whole steps.
        for i in 0..=n {
            m.positions.push([f64::from(i), 0.0, 0.0]);
            m.positions.push([f64::from(i), 1.0, 0.0]);
        }
        for i in 0..n {
            let (a, b, c, d) = (2 * i, 2 * i + 2, 2 * i + 3, 2 * i + 1);
            m.triangles.extend([[a, b, c], [a, c, d]]);
            m.tri_face.extend([0, 0]);
        }
        let base = m.positions.len() as u32;
        m.positions.push([0.0, 0.0, 0.0]);
        for i in 0..n {
            m.positions.push([f64::from(i) + 0.5, 0.0, 0.0]);
        }
        m.positions.push([f64::from(n), 0.0, 0.0]);
        let far = m.positions.len() as u32;
        for i in 0..=n {
            m.positions.push([f64::from(i), -1.0, 0.0]);
        }
        // Seam points s_0..s_{n+1} (0, 0.5, 1.5, …, n), far points f_0..f_n: a fan per step.
        for i in 0..n {
            let (s0, s1, f0, f1) = (base + i, base + i + 1, far + i, far + i + 1);
            m.triangles.extend([[s0, f0, f1], [s0, f1, s1]]);
            m.tri_face.extend([1, 1]);
        }
        let (s0, s1, f) = (base + n, base + n + 1, far + n);
        m.triangles.push([s0, f, s1]);
        m.tri_face.push(1);
        let started = std::time::Instant::now();
        let (out, r) = stitch(&m, 1e-6).unwrap();
        assert!(r.open_before > 4000, "{r:?}");
        assert!(r.split >= n as usize, "{r:?}");
        assert!(out.triangles.len() > m.triangles.len());
        assert!(started.elapsed().as_secs_f64() < 5.0, "{:?}", started.elapsed());
    }
}
