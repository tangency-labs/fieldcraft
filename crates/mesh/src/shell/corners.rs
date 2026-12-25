//! The corner nodes on curves put on the exact edges ([`ShellOptions::project_corners`](super::ShellOptions::project_corners)):
//! the finished mesh's first-order nodes along a B-rep edge lie on the tessellation's polyline,
//! up to the chordal tolerance off the edge, however fine the mesh. This moves each onto the edge
//! itself, by the geometry kernel's closest point ([`ExactGeometry::curve_point`]: point inversion
//! on the edge's own curve, any kind of curve, L. Piegl and W. Tiller, *The NURBS Book*, 2nd ed.,
//! Springer, 1997, §6.1), so a refinement study converges to the geometry rather than to the
//! tessellation.
//!
//! **Which nodes.** A node with exactly two element edges on curves, both on the same curve: a
//! node inside one curve. A curve's ends (a B-rep vertex, where the tessellation's point is the
//! vertex's own, also where an open curve comes back to its start) and a node where curves meet
//! stay where they are.
//!
//! **What is kept.** The kernel's answer is kept when it is finite, lies within
//! [`ExactGeometry::reach`] of the node (the polyline is within the chordal tolerance of the
//! edge, so a point further off is another edge, or a search that did not converge) and within
//! the reach of the node's own curve's polyline, with no other curve's within the reach too (the
//! kernel's point is on the B-rep edge nearest the node, which near a neighbouring edge may be that
//! one). Else the node stays, counted in `corner_fallbacks`.
//!
//! **No fold.** The move is made only where every element around the node keeps area, turns by at
//! most [`FOLD_ANGLE`](super::FOLD_ANGLE) and faces the same way, exactly, as the remesher's own
//! moves must (a quadrilateral checked by the triangle at each of its corners); else the node
//! stays, counted in `corners_kept`. The nodes are taken in order, each checked against the
//! nodes already moved, so the result does not depend on the thread count. A node the kernel
//! answers with its own point is not counted as moved. Once any node moved, the report's corner
//! angles and poor elements are measured again.

use std::collections::{BTreeMap, BTreeSet};

use super::{Curve, ExactGeometry, FOLD_COSINE, GRAIN, MIN_AREA, Segments, ShellMesh, corner_angles, exact, normal, only_curve_near};
use crate::Result;
use crate::vec3::{dist, dot, norm};

type P = [f64; 3];

/// The nodes of `mesh` inside one curve moved onto `geometry`'s point on its B-rep edge, where it is
/// kept and folds no element ([module docs](self)); `size` is the target edge length, the scale of
/// an element's least area; `quads_only` whether the mesh's report
/// measures the quadrilaterals' corners alone. The report counts the nodes moved, those `geometry` gave
/// no point to keep for, and those kept off the edge so as not to fold an element.
pub(super) fn project_corners(mesh: &mut ShellMesh, geometry: &dyn ExactGeometry, size: f64, quads_only: bool) -> Result<()> {
    fieldcraft_model::progress::stage("shell: corners on the edges", None, "");
    fieldcraft_model::progress::check()?;
    let ShellMesh { points, triangles, quads, curves, curve_edges, report, .. } = mesh;
    let curves: &[Curve] = curves;
    // The elements, quadrilaterals first as the curve edges number them.
    let elements: Vec<&[u32]> = quads.iter().map(|q| &q[..]).chain(triangles.iter().map(|t| &t[..])).collect();
    // Each curve edge once, then per node its curve edges' curves.
    let mut edges: BTreeSet<(u32, u32, u32)> = BTreeSet::new();
    for &(e, k, c) in curve_edges.iter() {
        let Some(el) = elements.get(e as usize) else { continue };
        let Some(k) = usize::from(k).checked_sub(1) else { continue };
        let (Some(&a), Some(&b)) = (el.get(k), el.get((k + 1) % el.len().max(1))) else { continue };
        if a != b {
            edges.insert((a.min(b), a.max(b), c));
        }
    }
    let mut on: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for &(a, b, c) in &edges {
        on.entry(a).or_default().push(c);
        on.entry(b).or_default().push(c);
    }
    // An open curve's ends, also where it comes back to its start (a loop's tip, two of its
    // element edges at one node).
    let is_end = |v: u32| {
        points.get(v as usize).is_some_and(|p| curves.iter().any(|c| !c.closed && (c.points.first() == Some(p) || c.points.last() == Some(p))))
    };
    let inside: BTreeMap<u32, u32> = on
        .into_iter()
        .filter_map(|(v, cs)| match cs[..] {
            [c, d] if c == d && !is_end(v) => Some((v, c)),
            _ => None,
        })
        .collect();
    if inside.is_empty() {
        return Ok(());
    }
    // The elements around each of those nodes.
    let mut around: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (e, el) in elements.iter().enumerate() {
        for v in el.iter() {
            if inside.contains_key(v) {
                around.entry(*v).or_default().push(e);
            }
        }
    }
    let reach = geometry.reach();
    let segments: Vec<Segments> = curves.iter().map(Segments::new).collect();
    let min_area = MIN_AREA * size * size;
    let (mut projected, mut fallbacks, mut kept) = (0usize, 0usize, 0usize);
    for (n, (&v, &c)) in inside.iter().enumerate() {
        if n.is_multiple_of(GRAIN) {
            fieldcraft_model::progress::check()?;
        }
        let (Some(&p), Some(curve), Some(own)) = (points.get(v as usize), curves.get(c as usize), segments.get(c as usize)) else { continue };
        let answer = kept_answer(geometry.curve_point(curve, p), p, reach)
            .filter(|q| own.within(curve, *q, reach) && only_curve_near(curves, &segments, c, *q, reach));
        let Some(q) = answer else {
            fallbacks += 1;
            continue;
        };
        let pts = &*points;
        let at = |u: u32| if u == v { q } else { pts.get(u as usize).copied().unwrap_or([0.0; 3]) };
        let before = |u: u32| pts.get(u as usize).copied().unwrap_or([0.0; 3]);
        let unfolded = around
            .get(&v)
            .into_iter()
            .flatten()
            .filter_map(|&e| elements.get(e))
            .all(|el| corner_triangles(el).all(|t| keeps(t.map(before), t.map(at), min_area)));
        if !unfolded {
            kept += 1;
            continue;
        }
        if let Some(x) = points.get_mut(v as usize)
            && *x != q
        {
            *x = q;
            projected += 1;
        }
    }
    if projected > 0 {
        let (lo, hi, poor) =
            if quads_only { corner_angles(points, quads.iter().map(|q| &q[..])) } else { corner_angles(points, elements.iter().copied()) };
        report.min_angle = lo;
        report.max_angle = hi;
        report.poor = poor;
    }
    report.corners_projected = projected;
    report.corner_fallbacks = fallbacks;
    report.corners_kept = kept;
    Ok(())
}

/// `answer` when it is finite and within `reach` of the node `p`.
fn kept_answer(answer: Option<P>, p: P, reach: f64) -> Option<P> {
    if !(reach > 0.0 && reach.is_finite()) {
        return None;
    }
    answer.filter(|q| q.iter().all(|c| c.is_finite()) && dist(*q, p) <= reach)
}

/// The triangles an element is checked by: a triangle itself (from its last corner, the same
/// turn), a quadrilateral's (or any other polygon's) triangle at each corner, of the corner and
/// its two neighbours.
fn corner_triangles(el: &[u32]) -> impl Iterator<Item = [u32; 3]> + '_ {
    let n = el.len();
    let corners = if n == 3 { 1 } else { n };
    (0..corners).filter_map(move |k| Some([*el.get((k + n - 1) % n)?, *el.get(k)?, *el.get((k + 1) % n)?]))
}

/// Whether triangle `after`, replacing `before`, keeps area (above `min_area`), turns by at most
/// [`FOLD_ANGLE`](super::FOLD_ANGLE) and faces the same way, exactly: the remesher's test.
fn keeps(before: [P; 3], after: [P; 3], min_area: f64) -> bool {
    let (nb, na) = (normal(before[0], before[1], before[2]), normal(after[0], after[1], after[2]));
    let (lb, la) = (norm(nb), norm(na));
    0.5 * la > min_area && dot(nb, na) > FOLD_COSINE * lb * la && exact::same_facing(before, after)
}
