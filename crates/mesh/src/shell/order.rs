//! Second-order shell meshes ([`ShellOptions::order`](super::ShellOptions::order) 2): a node on
//! the middle of every element edge, on the surface, so tri3 become tri6 and quad4 become quad8.
//!
//! **Placement.** Each edge of the finished first-order mesh gets one node, which every element
//! along it shares, so the mesh conforms across faces, bodies and T-junctions wherever the
//! corners do. By default it is the chord's midpoint: straight-sided elements, valid as the
//! first-order ones are, at no cost. With [`ShellOptions::project_midside`](super::ShellOptions::project_midside)
//! (opt-in, for the projections and the validity check below) it goes onto the geometry:
//! - an edge on a curve: the chord's midpoint put on the curve's polyline, then onto the
//!   exact curve of the B-rep edge there when the caller gives it ([`ExactCurve`]: a line or a
//!   circular arc, [`ShellOptions::curves`](super::ShellOptions::curves); the nearest within
//!   [`ShellOptions::curve_reach`](super::ShellOptions::curve_reach)), so a hole's rim in a flat
//!   plate gets its nodes on the circle; else onto the exact
//!   surfaces of the faces along the curve by alternating projections (one surface after the
//!   other, [`MAX_PROJECTIONS`] rounds at most), which near two smooth surfaces that cross converge
//!   to their intersection (A. S. Lewis and J. Malick, *Alternating projections on manifolds*,
//!   Math. Oper. Res. 33(1):216–234, 2008), so a circular rim's node lies on the circle and not on
//!   its chords. A node the projections would take further than [`REACH`] of the edge's length
//!   from the polyline stays on the polyline;
//! - an edge inside a face: the chord's midpoint put on the face
//!   ([`Tessellation::project_trimmed`]: its exact surface when the kernel gives one, else its
//!   tessellation, within the chordal tolerance);
//! - an edge between two faces on no known curve: the chord's midpoint.
//!
//! **Validity.** A curved element must not fold. Its Jacobian against the unit normal `n` of its
//! corners' plane, J(ξ, η) = (∂x/∂ξ × ∂x/∂η) · n, is a polynomial: of degree 2 on a six-node
//! triangle, of degree 3 in each of ξ and η on an eight-node quadrilateral. Written in the
//! Bernstein basis of that degree, its coefficients bound it from below over the whole element
//! (the convex-hull property), so all of them positive proves J > 0 everywhere (A. Johnen,
//! J.-F. Remacle and C. Geuzaine, *Geometrical validity of curvilinear finite elements*, J. Comput.
//! Phys. 233:359–372, 2013; P. L. George and H. Borouchaki, *Construction of tetrahedral meshes
//! of degree two*, Int. J. Numer. Methods Eng. 90(9):1156–1182, 2012). `n` stands for the
//! surface's normal: the remesher keeps every element within [`super::FOLD_ANGLE`] of the faces
//! it lies on. An element whose coefficients are not all positive has its curved mid-side node
//! furthest from its chord (relative to the edge's length) put back on the chord, and is checked
//! again; after [`MAX_ROUNDS`] rounds every curved node of an element still not valid goes back.
//! A straight-sided element is the first-order one, which the remesher has checked already.

use std::collections::{BTreeMap, BTreeSet};

use super::{Curve, GRAIN, ShellMesh, closest_on_curve, index};
use crate::Result;
use crate::tet::geometry::{AnalyticSurface, Tessellation, closest_on_segment, sin_cos};
use crate::vec3::{add, atan2, cross, dist, dot, mid, scale, sub, unit};

type P = [f64; 3];

/// Rounds of straightening that put back one node per element each, before every curved node of
/// an element still not valid goes back at once. A quadrilateral has four mid-side nodes: twice
/// that leaves room for a neighbour's node put back meanwhile.
const MAX_ROUNDS: usize = 8;
/// Most rounds of alternating projections of a curve's mid-side node onto its faces' surfaces.
const MAX_PROJECTIONS: usize = 16;
/// Alternating projections stop when a round moves the node by less than this fraction of the
/// edge's length: a few rounding errors of the coordinates.
const SETTLED: f64 = 64.0 * f64::EPSILON;
/// How far (a fraction of the edge's length) the projections may take a curve's mid-side node
/// from the curve's polyline: an arc's sagitta is a quarter of its chord where it turns by
/// 4 · atan(1/2) ≈ 106°, more than any element edge of a mesh that follows its curves turns.
const REACH: f64 = 0.25;

/// The exact curve of a B-rep edge ([`ShellOptions::curves`](super::ShellOptions::curves)), in
/// the mesh's coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ExactCurve {
    /// A straight edge from `start` to `end`.
    Line { start: P, end: P },
    /// A circle or an arc of one: its centre, the axis it turns counter-clockwise about from
    /// `start`, its radius and the angle it spans (radians; 2π for a whole circle).
    Arc { center: P, axis: P, radius: f64, start: P, span: f64 },
}

impl ExactCurve {
    /// The point of the edge closest to `p`: on an arc, `p`'s direction from the centre in the
    /// arc's plane, or the nearer end when that is past the arc. `None` on a circle's axis (every
    /// point is closest) or for an arc whose numbers do not make one.
    pub fn closest(&self, p: P) -> Option<P> {
        match *self {
            ExactCurve::Line { start, end } => Some(closest_on_segment(p, start, end)),
            ExactCurve::Arc { center, axis, radius, start, span } => {
                if !(radius > 0.0 && radius.is_finite() && span > 0.0 && span <= std::f64::consts::TAU) {
                    return None;
                }
                let n = unit(axis)?;
                let in_plane = |v: P| sub(v, scale(n, dot(v, n)));
                let u = unit(in_plane(sub(p, center)))?;
                let s = unit(in_plane(sub(start, center)))?;
                let t = cross(n, s);
                let mut angle = atan2(dot(u, t), dot(u, s));
                if angle < 0.0 {
                    angle += std::f64::consts::TAU;
                }
                if angle <= span {
                    return Some(add(center, scale(u, radius)));
                }
                // sin and cos of the span from those of span − π, within ±π.
                let (sin, cos) = sin_cos(span - std::f64::consts::PI);
                let first = add(center, scale(s, radius));
                let last = add(center, scale(add(scale(s, -cos), scale(t, -sin)), radius));
                Some(if dist(p, first) <= dist(p, last) { first } else { last })
            }
        }
    }

    /// Its bounding box: a line's ends, an arc's whole circle.
    fn bounds(&self) -> (P, P) {
        match *self {
            ExactCurve::Line { start, end } => ([0, 1, 2].map(|k| start[k].min(end[k])), [0, 1, 2].map(|k| start[k].max(end[k]))),
            ExactCurve::Arc { center, radius, .. } => (center.map(|c| c - radius), center.map(|c| c + radius)),
        }
    }
}

/// The exact curves (indices into `exact`) that `curve`'s polyline comes within `reach` of and
/// that may be its own: each one's faces (`faces`, by index; none known: any) are the curve's
/// (the same set: a curve bounding only one of them is another edge, as at a near-tangent
/// junction), its box and the curve's grown by `reach` overlap, and one of the curve's points
/// lies that close.
fn near_curves(curve: &Curve, exact: &[ExactCurve], faces: &[Vec<u32>], reach: f64) -> Vec<usize> {
    let (Some(lo), Some(hi)) = (
        curve.points.iter().copied().reduce(|a, b| [0, 1, 2].map(|k| a[k].min(b[k]))),
        curve.points.iter().copied().reduce(|a, b| [0, 1, 2].map(|k| a[k].max(b[k]))),
    ) else {
        return Vec::new();
    };
    exact
        .iter()
        .enumerate()
        .filter(|(i, _)| {
            faces.get(*i).is_none_or(|f| {
                if f.is_empty() {
                    return true;
                }
                let mut f = f.clone();
                f.sort_unstable();
                f.dedup();
                let mut own = curve.faces.clone();
                own.sort_unstable();
                own.dedup();
                f == own
            })
        })
        .filter(|(_, e)| {
            let (a, b) = e.bounds();
            (0..3).all(|k| a[k] - reach <= hi[k] && lo[k] <= b[k] + reach)
                && curve.points.iter().any(|&p| e.closest(p).is_some_and(|q| dist(p, q) <= reach))
        })
        .map(|(i, _)| i)
        .collect()
}

/// `p`, a point of a curve's polyline, on the nearest of `exact`'s curves `near` within `reach`
/// of it; none when no curve comes that close.
fn on_exact(p: P, near: &[usize], exact: &[ExactCurve], reach: f64) -> Option<P> {
    near.iter()
        .filter_map(|&i| exact.get(i)?.closest(p))
        .filter(|q| q.iter().all(|c| c.is_finite()))
        .map(|q| (dist(p, q), q))
        .filter(|(d, _)| *d <= reach)
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, q)| q)
}

/// `mesh` with a mid-side node on every element edge ([`ShellMesh::tri_mids`],
/// [`ShellMesh::quad_mids`]): on its chord, or with `project` on the geometry of `target`, the
/// surface the mesh was made on, and of `exact`, the B-rep edges' exact curves (with the faces
/// each bounds) the input's curves lie within `reach` of, the nodes put back on their chords
/// counted in the report.
pub(super) fn second_order(
    mut mesh: ShellMesh,
    target: &Tessellation,
    (exact, exact_faces): (&[ExactCurve], &[Vec<u32>]),
    reach: f64,
    project: bool,
) -> Result<ShellMesh> {
    fieldcraft_model::progress::stage("shell: second order", None, "");
    fieldcraft_model::progress::check()?;
    let tris = mesh.triangles.len();
    // The elements, triangles first, and their faces.
    let corners: Vec<&[u32]> = mesh.triangles.iter().map(|t| &t[..]).chain(mesh.quads.iter().map(|q| &q[..])).collect();
    let faces: Vec<u32> = mesh.tri_face.iter().chain(&mesh.quad_face).copied().collect();
    // Each edge's curve. The curve edges number the elements as `corners` does: triangles first.
    let mut curve_of: BTreeMap<(u32, u32), u32> = BTreeMap::new();
    for &(e, k, c) in &mesh.curve_edges {
        let Some(el) = corners.get(e as usize) else { continue };
        let Some(k) = usize::from(k).checked_sub(1) else { continue };
        let (Some(&a), Some(&b)) = (el.get(k), el.get((k + 1) % el.len().max(1))) else { continue };
        curve_of.insert((a.min(b), a.max(b)), c);
    }
    // One node per edge, numbered after the corners in the order the elements first use them,
    // with the face of its elements (none when they lie on different faces).
    let first = mesh.points.len();
    let mut edges: BTreeMap<(u32, u32), (u32, Option<u32>)> = BTreeMap::new();
    let mut order: Vec<(u32, u32)> = Vec::new();
    let mut mids: Vec<Vec<u32>> = Vec::with_capacity(corners.len());
    for (el, &f) in corners.iter().zip(&faces) {
        let n = el.len();
        let mut m = Vec::with_capacity(n);
        for k in 0..n {
            let (Some(&a), Some(&b)) = (el.get(k), el.get((k + 1) % n)) else { continue };
            let key = (a.min(b), a.max(b));
            let id = match edges.get_mut(&key) {
                Some((id, face)) => {
                    if *face != Some(f) {
                        *face = None;
                    }
                    *id
                }
                None => {
                    let id = index(first + order.len())?;
                    edges.insert(key, (id, Some(f)));
                    order.push(key);
                    id
                }
            };
            m.push(id);
        }
        mids.push(m);
    }
    // Each node on its chord and on the geometry, in parallel blocks of a fixed size.
    let points = &mesh.points;
    let pt = |v: u32| points.get(v as usize).copied().unwrap_or([0.0; 3]);
    let curves = &mesh.curves;
    // Per curve, the exact curves near it.
    let near: Vec<Vec<usize>> = if !project || exact.is_empty() || !(reach > 0.0 && reach.is_finite()) {
        Vec::new()
    } else {
        fieldcraft_parallel::map_grained(curves.len(), GRAIN, |c| {
            curves.get(c).map_or_else(Vec::new, |curve| near_curves(curve, exact, exact_faces, reach))
        })
    };
    let placed: Vec<(P, P, f64)> = fieldcraft_parallel::map_grained(order.len(), GRAIN, |i| {
        let Some(&(a, b)) = order.get(i) else { return ([0.0; 3], [0.0; 3], 0.0) };
        let (pa, pb) = (pt(a), pt(b));
        let (chord, length) = (mid(pa, pb), dist(pa, pb));
        if !project {
            return (chord, chord, length);
        }
        let on = match (curve_of.get(&(a, b)), edges.get(&(a, b)).and_then(|e| e.1)) {
            (Some(&c), _) => curves.get(c as usize).map_or(chord, |curve| {
                let on_polyline = closest_on_curve(curve, chord);
                let candidates = near.get(c as usize).map_or(&[][..], |n| &n[..]);
                match on_exact(on_polyline, candidates, exact, reach) {
                    Some(q) if dist(q, on_polyline) <= REACH * length => q,
                    _ => {
                        let surfaces: Vec<&AnalyticSurface> = curve.faces.iter().filter_map(|&f| target.analytic(f)).collect();
                        on_surfaces(on_polyline, &surfaces, length)
                    }
                }
            }),
            (None, Some(f)) => target.project_trimmed(f, chord).unwrap_or(chord),
            (None, None) => chord,
        };
        (chord, if on.iter().all(|c| c.is_finite()) { on } else { chord }, length)
    });
    let chords: Vec<P> = placed.iter().map(|x| x.0).collect();
    let lengths: Vec<f64> = placed.iter().map(|x| x.2).collect();
    mesh.points.extend(placed.iter().map(|x| x.1));
    // Straight-sided elements are the first-order ones: nothing to check.
    let (straightened, elements) = if project { straighten(&mut mesh.points, &corners, &mids, first, &chords, &lengths)? } else { (0, Vec::new()) };
    let (tri_mids, quad_mids) = mids.split_at(tris.min(mids.len()));
    mesh.tri_mids = tri_mids.iter().map(|m| [0, 1, 2].map(|k| m.get(k).copied().unwrap_or(0))).collect();
    mesh.quad_mids = quad_mids.iter().map(|m| [0, 1, 2, 3].map(|k| m.get(k).copied().unwrap_or(0))).collect();
    mesh.report.straightened = straightened;
    mesh.report.straightened_elements = elements;
    Ok(mesh)
}

/// `p`, a point of a curve's polyline, moved onto every one of `surfaces` (the exact surfaces of
/// the faces along the curve) by alternating projections; `p` itself when there are none, or
/// when they take it further than [`REACH`] of `length` (the edge's).
fn on_surfaces(p: P, surfaces: &[&AnalyticSurface], length: f64) -> P {
    if surfaces.is_empty() {
        return p;
    }
    let mut x = p;
    for _ in 0..MAX_PROJECTIONS {
        let before = x;
        for s in surfaces {
            if let Some(y) = s.project(x) {
                x = y;
            }
        }
        if dist(x, before) <= SETTLED * length {
            break;
        }
    }
    if x.iter().all(|c| c.is_finite()) && dist(x, p) <= REACH * length { x } else { p }
}

/// Puts the mid-side nodes of the elements that are not valid back on their chords ([module
/// docs](self)): `points` holds the corners, then from `first` the mid-side nodes, whose chord
/// midpoints are `chords` and edge lengths `lengths`; `corners` and `mids` give each element's
/// nodes. Returns the nodes put back and the elements (numbered as `corners`) found not valid.
fn straighten(points: &mut [P], corners: &[&[u32]], mids: &[Vec<u32>], first: usize, chords: &[P], lengths: &[f64]) -> Result<(usize, Vec<u32>)> {
    // A node already on its chord is straight.
    let mut straight: Vec<bool> = chords.iter().enumerate().map(|(i, c)| points.get(first + i) == Some(c)).collect();
    let mut found: BTreeSet<u32> = BTreeSet::new();
    let mut count = 0;
    for round in 0..=MAX_ROUNDS {
        fieldcraft_model::progress::check()?;
        let pts = &*points;
        let valid = fieldcraft_parallel::map_grained(corners.len(), GRAIN, |e| match (corners.get(e), mids.get(e)) {
            (Some(c), Some(m)) => positive(pts, c, m),
            _ => true,
        });
        let mut back: BTreeSet<usize> = BTreeSet::new();
        for (e, ok) in valid.into_iter().enumerate() {
            if ok {
                continue;
            }
            found.insert(index(e)?);
            let curved =
                mids.get(e).into_iter().flatten().filter_map(|&m| (m as usize).checked_sub(first)).filter(|&i| straight.get(i) == Some(&false));
            if round == MAX_ROUNDS {
                back.extend(curved);
            } else {
                let offset = |i: usize| match (points.get(first + i), chords.get(i), lengths.get(i)) {
                    (Some(&p), Some(&c), Some(&l)) if l > 0.0 => dist(p, c) / l,
                    _ => 0.0,
                };
                if let Some(i) = curved.max_by(|&i, &j| offset(i).total_cmp(&offset(j))) {
                    back.insert(i);
                }
            }
        }
        if back.is_empty() {
            break;
        }
        for i in back {
            if let (Some(p), Some(&c), Some(s)) = (points.get_mut(first + i), chords.get(i), straight.get_mut(i)) {
                *p = c;
                *s = true;
                count += 1;
            }
        }
    }
    Ok((count, found.into_iter().collect()))
}

/// Whether the element with corners `corners` and mid-side nodes `mids` (edge k from corner k to
/// k + 1) has a Jacobian proven positive ([`tri6_positive`], [`quad8_positive`]); true for other
/// node counts, which this does not curve.
fn positive(points: &[P], corners: &[u32], mids: &[u32]) -> bool {
    let pt = |v: &u32| points.get(*v as usize).copied().unwrap_or([0.0; 3]);
    match (corners, mids) {
        ([a, b, c], [d, e, f]) => tri6_positive(&[a, b, c, d, e, f].map(pt)),
        ([a, b, c, d], [e, f, g, h]) => quad8_positive(&[a, b, c, d, e, f, g, h].map(pt)),
        _ => true,
    }
}

/// Whether the Jacobian of a six-node triangle (corners 1, 2, 3, then the mid-side nodes of edges
/// 1–2, 2–3 and 3–1, the model's order) against its corners' normal has all six Bernstein
/// coefficients positive, so is positive over the whole element ([module docs](self)). J is
/// quadratic: its values at the six nodes give the coefficients, a corner's its value, an edge's
/// twice its value at the edge's middle less the mean of its ends'.
pub(crate) fn tri6_positive(x: &[P; 6]) -> bool {
    let Some(n) = unit(cross(sub(x[1], x[0]), sub(x[2], x[0]))) else { return false };
    // Shape functions in area coordinates L1 = 1 − ξ − η, L2 = ξ, L3 = η: corners Lᵢ(2Lᵢ − 1),
    // mid-side nodes 4 L₁L₂, 4 L₂L₃, 4 L₃L₁; their derivatives in ξ and η.
    let j = |l2: f64, l3: f64| {
        let l1 = 1.0 - l2 - l3;
        let d_xi = [1.0 - 4.0 * l1, 4.0 * l2 - 1.0, 0.0, 4.0 * (l1 - l2), 4.0 * l3, -4.0 * l3];
        let d_eta = [1.0 - 4.0 * l1, 0.0, 4.0 * l3 - 1.0, -4.0 * l2, 4.0 * l2, 4.0 * (l1 - l3)];
        let (mut a, mut b) = ([0.0; 3], [0.0; 3]);
        for (k, p) in x.iter().enumerate() {
            a = add(a, scale(*p, d_xi[k]));
            b = add(b, scale(*p, d_eta[k]));
        }
        dot(cross(a, b), n)
    };
    let f = [j(0.0, 0.0), j(1.0, 0.0), j(0.0, 1.0), j(0.5, 0.0), j(0.5, 0.5), j(0.0, 0.5)];
    let coefficients = [f[0], f[1], f[2], 2.0 * f[3] - 0.5 * (f[0] + f[1]), 2.0 * f[4] - 0.5 * (f[1] + f[2]), 2.0 * f[5] - 0.5 * (f[2] + f[0])];
    coefficients.iter().all(|&b| b > 0.0)
}

/// The corners of the eight-node quadrilateral in (ξ, η), counter-clockwise.
const QUAD_CORNERS: [(f64, f64); 4] = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
/// The samples of J along ξ and η: four, evenly spaced, determine a cubic.
const SAMPLES: [f64; 4] = [-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0];
/// A cubic's Bernstein coefficients from its values at [`SAMPLES`]: the inverse of the matrix of
/// the Bernstein polynomials of degree 3 at u = 0, 1/3, 2/3, 1 (u = (ξ + 1)/2), whose rows are
/// (1, 0, 0, 0), (8, 12, 6, 1)/27, (1, 6, 12, 8)/27 and (0, 0, 0, 1).
const TO_BERNSTEIN: [[f64; 4]; 4] =
    [[1.0, 0.0, 0.0, 0.0], [-5.0 / 6.0, 3.0, -1.5, 1.0 / 3.0], [1.0 / 3.0, -1.5, 3.0, -5.0 / 6.0], [0.0, 0.0, 0.0, 1.0]];

/// Whether the Jacobian of an eight-node quadrilateral (corners 1–4, then the mid-side nodes of
/// edges 1–2, 2–3, 3–4 and 4–1, the model's order) against the normal of its diagonals has all
/// sixteen Bernstein coefficients positive, so is positive over the whole element ([module
/// docs](self)). The serendipity map's ∂x/∂ξ is of degree 1 in ξ and 2 in η, ∂x/∂η the other way
/// round, so J is of degree 3 in each: its values on a 4 × 4 grid give the coefficients.
pub(crate) fn quad8_positive(x: &[P; 8]) -> bool {
    let Some(n) = unit(cross(sub(x[2], x[0]), sub(x[3], x[1]))) else { return false };
    let j = |s: f64, t: f64| {
        let (mut a, mut b) = ([0.0; 3], [0.0; 3]);
        let mut add_node = |k: usize, ds: f64, dt: f64| {
            a = add(a, scale(x[k], ds));
            b = add(b, scale(x[k], dt));
        };
        // Corners: ¼ (1 + ξξᵢ)(1 + ηηᵢ)(ξξᵢ + ηηᵢ − 1).
        for (k, &(si, ti)) in QUAD_CORNERS.iter().enumerate() {
            add_node(k, 0.25 * si * (1.0 + t * ti) * (2.0 * s * si + t * ti), 0.25 * ti * (1.0 + s * si) * (s * si + 2.0 * t * ti));
        }
        // Mid-side nodes on η = ∓1: ½ (1 − ξ²)(1 + ηηᵢ); on ξ = ±1: ½ (1 + ξξᵢ)(1 − η²).
        for (k, ti) in [(4, -1.0), (6, 1.0)] {
            add_node(k, -s * (1.0 + t * ti), 0.5 * (1.0 - s * s) * ti);
        }
        for (k, si) in [(5, 1.0), (7, -1.0)] {
            add_node(k, 0.5 * si * (1.0 - t * t), -t * (1.0 + s * si));
        }
        dot(cross(a, b), n)
    };
    let values: [[f64; 4]; 4] = SAMPLES.map(|s| SAMPLES.map(|t| j(s, t)));
    // Along ξ, then along η.
    let along_xi: [[f64; 4]; 4] = std::array::from_fn(|i| std::array::from_fn(|k| (0..4).map(|m| TO_BERNSTEIN[i][m] * values[m][k]).sum()));
    (0..4).all(|i| (0..4).all(|k| (0..4).map(|m| along_xi[i][m] * TO_BERNSTEIN[k][m]).sum::<f64>() > 0.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    const TRI: [P; 3] = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    const SQUARE: [P; 4] = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];

    fn tri6(m01: P) -> [P; 6] {
        [TRI[0], TRI[1], TRI[2], m01, mid(TRI[1], TRI[2]), mid(TRI[2], TRI[0])]
    }

    fn quad8(m01: P) -> [P; 8] {
        [SQUARE[0], SQUARE[1], SQUARE[2], SQUARE[3], m01, mid(SQUARE[1], SQUARE[2]), mid(SQUARE[2], SQUARE[3]), mid(SQUARE[3], SQUARE[0])]
    }

    #[test]
    fn straight_and_gently_curved_elements_are_valid() {
        assert!(tri6_positive(&tri6([0.5, 0.0, 0.0])));
        assert!(quad8_positive(&quad8([0.5, 0.0, 0.0])));
        // Bowed out of the element, or a little into it, or out of its plane.
        for m in [[0.5, -0.1, 0.0], [0.5, 0.1, 0.0], [0.5, 0.0, 0.2]] {
            assert!(tri6_positive(&tri6(m)), "{m:?}");
            assert!(quad8_positive(&quad8(m)), "{m:?}");
        }
        // Without area there is no normal to check against.
        assert!(!tri6_positive(&[TRI[0], TRI[1], TRI[0], mid(TRI[0], TRI[1]), mid(TRI[1], TRI[0]), TRI[0]]));
    }

    #[test]
    fn a_mid_side_node_pushed_past_the_element_folds_it() {
        // Past the opposite corner, and (the edge's Jacobian vanishing at its end) a quarter of
        // the way along the edge: J = 0 at the corner, not positive.
        for m in [[0.5, 1.2, 0.0], [0.25, 0.0, 0.0]] {
            assert!(!tri6_positive(&tri6(m)), "{m:?}");
            assert!(!quad8_positive(&quad8(m)), "{m:?}");
        }
    }

    #[test]
    fn a_folding_node_goes_back_on_its_chord_and_its_neighbour_keeps_its_curve() {
        // Two triangles sharing the edge 1–2; the first's edge 0–1 bowed past its opposite corner,
        // the shared edge bowed gently.
        let mut points = vec![TRI[0], TRI[1], TRI[2], [1.0, 1.0, 0.0]];
        let corners: [&[u32]; 2] = [&[0, 1, 2], &[1, 3, 2]];
        let keys = [(0, 1), (1, 2), (2, 0), (1, 3), (3, 2)];
        let chords: Vec<P> = keys.iter().map(|&(a, b)| mid(points[a], points[b])).collect();
        let lengths: Vec<f64> = keys.iter().map(|&(a, b)| dist(points[a], points[b])).collect();
        let mut placed = chords.clone();
        placed[0] = [0.5, 1.2, 0.0];
        placed[1] = add(chords[1], [0.02, 0.02, 0.0]);
        points.extend(&placed);
        let mids = vec![vec![4, 5, 6], vec![7, 8, 5]];
        let (count, elements) = straighten(&mut points, &corners, &mids, 4, &chords, &lengths).unwrap();
        assert_eq!((count, elements), (1, vec![0]));
        assert_eq!(points[4], chords[0]);
        assert_eq!(points[5], placed[1]);
    }

    #[test]
    fn the_closest_point_of_an_arc_or_a_line() {
        // A quarter arc of radius 2 about Z from (2, 0, 0) to (0, 2, 0).
        let arc = ExactCurve::Arc { center: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 2.0, start: [2.0, 0.0, 0.0], span: std::f64::consts::FRAC_PI_2 };
        let q = arc.closest([1.0, 1.0, 0.5]).unwrap();
        let r = 2.0 / 2f64.sqrt();
        assert!(dist(q, [r, r, 0.0]) < 1e-12, "{q:?}");
        // Past its end, and past its start: the nearer end.
        assert!(dist(arc.closest([-1.0, 3.0, 0.0]).unwrap(), [0.0, 2.0, 0.0]) < 1e-12);
        assert!(dist(arc.closest([3.0, -1.0, 0.0]).unwrap(), [2.0, 0.0, 0.0]) < 1e-12);
        // On its axis there is no one closest point.
        assert!(arc.closest([0.0, 0.0, 1.0]).is_none());
        // A whole circle turned the other way about its axis.
        let circle =
            ExactCurve::Arc { center: [1.0, 0.0, 0.0], axis: [0.0, 0.0, -1.0], radius: 1.0, start: [2.0, 0.0, 0.0], span: std::f64::consts::TAU };
        assert!(dist(circle.closest([1.0, -3.0, 0.0]).unwrap(), [1.0, -1.0, 0.0]) < 1e-12);
        let line = ExactCurve::Line { start: [0.0; 3], end: [1.0, 0.0, 0.0] };
        assert_eq!(line.closest([0.5, 1.0, 0.0]), Some([0.5, 0.0, 0.0]));
        assert_eq!(line.closest([2.0, 1.0, 0.0]), Some([1.0, 0.0, 0.0]));
    }

    #[test]
    fn a_rim_node_lands_on_both_surfaces() {
        let cylinder = AnalyticSurface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 1.0 };
        let plane = AnalyticSurface::Plane { normal: [0.0, 0.0, 1.0], point: [0.0, 0.0, 2.0] };
        // A chord's midpoint inside the rim, a little off the plane (the polyline's tolerance).
        let p = on_surfaces([0.9, 0.1, 2.001], &[&cylinder, &plane], 0.5);
        assert!((p[0].hypot(p[1]) - 1.0).abs() < 1e-12 && (p[2] - 2.0).abs() < 1e-12, "{p:?}");
        // Too far to be this edge's: stays.
        assert_eq!(on_surfaces([0.2, 0.0, 2.0], &[&cylinder], 0.5), [0.2, 0.0, 2.0]);
        assert_eq!(on_surfaces([0.2, 0.0, 2.0], &[], 0.5), [0.2, 0.0, 2.0]);
    }
}
