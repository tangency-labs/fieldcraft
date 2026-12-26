//! Second-order shell meshes ([`ShellOptions::order`](super::ShellOptions::order) 2): a node on
//! the middle of every element edge, on the surface, so tri3 become tri6 and quad4 become quad8.
//!
//! **Placement.** Each edge of the finished first-order mesh gets one node, which every element
//! along it shares, so the mesh conforms across faces, bodies and T-junctions wherever the
//! corners do. By default it is the chord's midpoint: straight-sided elements, valid as the
//! first-order ones are, at no cost. With [`ShellOptions::project_midside`](super::ShellOptions::project_midside)
//! (opt-in, for the projections and the validity check below), or near a refined region that asks
//! for it ([`MidsideRules`], which decide in place of the option there), it goes onto the geometry.
//! The exact geometry is the geometry kernel's, which the caller answers ([`ExactGeometry`]: the
//! mesher has no kernel): its closest point on any face's exact surface and on any B-rep edge's
//! own curve, splines, lofts and blends included, with no recogniser per kind of surface or
//! curve:
//! - an edge on a curve: the chord's midpoint put on the curve's polyline, then onto the B-rep
//!   edge there ([`ExactGeometry::curve_point`]);
//! - an edge inside a face: the chord's midpoint put on the face's tessellation, then onto the
//!   face's exact surface ([`ExactGeometry::face_points`]);
//! - an edge between two faces on no known curve: the chord's midpoint.
//!
//! The kernel's answer is kept only when it lies within [`ExactGeometry::reach`] of the
//! tessellation's point (the tessellation is within the chordal tolerance of the geometry, so a
//! point further off is another part of the surface, or a search that did not converge), and on a
//! curve only when no other curve's polyline lies within the reach of it too (the kernel's point
//! is on the B-rep edge nearest the node, which near a neighbouring edge may be that one). Where
//! there is no answer to keep, or no kernel, the node stays where the tessellation puts it, and
//! the report counts each such node that had a kernel to ask (`exact_fallbacks`), so a fallback is
//! never silent: inside a face the closest point of the face's triangles
//! ([`Tessellation::closest_on_face`]), on a curve the closest point of its polyline, both within
//! the chordal tolerance of the geometry.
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
//! it lies on. The coefficients are computed from the nodes relative to the element's first corner,
//! and one counts as positive only above a bound on its rounding error ([`ROUNDING`]), so
//! cancellation never proves a degenerate element valid. An element whose coefficients are not
//! all positive has its curved mid-side node
//! furthest from its chord (relative to the edge's length) put back on the chord, and is checked
//! again; after [`MAX_ROUNDS`] rounds every curved node of an element still not valid goes back.
//! A straight-sided element is the first-order one, which the remesher has checked already.

use std::collections::{BTreeMap, BTreeSet};

use super::{Curve, GRAIN, Segments, ShellMesh, index, only_curve_near};
use crate::Result;
use crate::size::MidsideRules;
use crate::tet::geometry::Tessellation;
use crate::vec3::{add, cross, dist, dot, mid, scale, sub, unit};

type P = [f64; 3];

/// The relative rounding error a Jacobian coefficient is held to ([`rounding_bound`]): each
/// sample of J is a sum of at most eight products per tangent, a cross product and a dot product
/// with a unit normal itself rounded, some twenty roundings along any path, so its error is within
/// γ₂₀ ≈ 20 u of the magnitude of its terms (N. J. Higham, *Accuracy and Stability of Numerical
/// Algorithms*, 2nd ed., SIAM, 2002, §3.1, γₙ = nu/(1 − nu), u = ε/2), and the coefficients'
/// sums of the samples add a few more; 64 ε = 128 u is well above both. A coefficient not above
/// its bound is not proven positive.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// Rounds of straightening that put back one node per element each, before every curved node of
/// an element still not valid goes back at once. A quadrilateral has four mid-side nodes: twice
/// that leaves room for a neighbour's node put back meanwhile.
const MAX_ROUNDS: usize = 8;

/// The exact geometry under a shell mesh, for its mid-side nodes
/// ([`ShellOptions::project_midside`](super::ShellOptions::project_midside)): the geometry
/// kernel's closest points, which the caller answers ([`super::shell_mesh_on`]). Faces and curves
/// are the mesher's input's (its face tags, [`ShellMesh::curves`]).
pub trait ExactGeometry {
    /// The points of face `face`'s exact surface nearest each of `points`, in order; `None` for
    /// one with no answer, and an empty list for a face with no exact surface here.
    fn face_points(&self, face: u32, points: &[P]) -> Vec<Option<P>>;
    /// The point nearest `p` of the B-rep edge under `curve`, on the edge's own curve (of a curve
    /// on no B-rep edge, such as a cut between pieces of one face, the point on that face's
    /// surface); `None` where there is none.
    fn curve_point(&self, curve: &Curve, p: P) -> Option<P>;
    /// How far an answer may lie from the tessellation's own point and still be kept: twice the
    /// tessellation's chordal tolerance, as far as two of its points of one place may lie apart.
    fn reach(&self) -> f64;
}

/// `mesh` with a mid-side node on every element edge ([`ShellMesh::tri_mids`],
/// [`ShellMesh::quad_mids`]): on its chord, or with `project` (near the regions of `rules`, where
/// they say so in place of it) on the geometry: `exact`'s where it answers near the surface the mesh was made on, `target` (the module's method), the nodes put
/// back on their chords and those `exact` gave no point for counted in the report.
pub(super) fn second_order(
    mut mesh: ShellMesh,
    target: &Tessellation,
    exact: Option<&dyn ExactGeometry>,
    project: bool,
    rules: &MidsideRules,
) -> Result<ShellMesh> {
    fieldcraft_model::progress::stage("shell: second order", None, "");
    fieldcraft_model::progress::check()?;
    let quads = mesh.quads.len();
    // The elements, quadrilaterals first as the curve edges number them ([`ShellMesh::curve_edges`]),
    // and their faces.
    let corners: Vec<&[u32]> = mesh.quads.iter().map(|q| &q[..]).chain(mesh.triangles.iter().map(|t| &t[..])).collect();
    let faces: Vec<u32> = mesh.quad_face.iter().chain(&mesh.tri_face).copied().collect();
    // Each edge's curve.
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
    // Each node on its chord and on the tessellation's geometry, in parallel blocks of a fixed
    // size.
    let points = &mesh.points;
    let pt = |v: u32| points.get(v as usize).copied().unwrap_or([0.0; 3]);
    let curves = &mesh.curves;
    let segments: Vec<Segments> = curves.iter().map(Segments::new).collect();
    let mut placed: Vec<Placed> = fieldcraft_parallel::map_grained(order.len(), GRAIN, |i| {
        let Some(&(a, b)) = order.get(i) else { return Placed { chord: [0.0; 3], at: [0.0; 3], length: 0.0, reference: [0.0; 3], on: On::Chord } };
        let (pa, pb) = (pt(a), pt(b));
        let (chord, length) = (mid(pa, pb), dist(pa, pb));
        if !rules.at(chord).unwrap_or(project) {
            return Placed { chord, at: chord, length, reference: chord, on: On::Chord };
        }
        let (reference, q, on) = match (curve_of.get(&(a, b)), edges.get(&(a, b)).and_then(|e| e.1)) {
            (Some(&c), _) => curves.get(c as usize).zip(segments.get(c as usize)).map_or((chord, chord, On::Chord), |(curve, s)| {
                let on_polyline = s.nearest(curve, chord);
                (on_polyline, on_polyline, On::Curve(c))
            }),
            (None, Some(f)) => {
                let q = target.closest_on_face(f, chord).unwrap_or(chord);
                (q, q, On::Face(f))
            }
            (None, None) => (chord, chord, On::Chord),
        };
        Placed { chord, at: if q.iter().all(|c| c.is_finite()) { q } else { chord }, length, reference, on }
    });
    let project = project || rules.projects();
    let fallbacks = match exact {
        Some(exact) if project => on_exact(&mut placed, curves, &segments, exact)?,
        _ => 0,
    };
    let chords: Vec<P> = placed.iter().map(|x| x.chord).collect();
    let lengths: Vec<f64> = placed.iter().map(|x| x.length).collect();
    mesh.points.extend(placed.iter().map(|x| x.at));
    // Straight-sided elements are the first-order ones: nothing to check.
    let (straightened, elements) = if project { straighten(&mut mesh.points, &corners, &mids, first, &chords, &lengths)? } else { (0, Vec::new()) };
    let (quad_mids, tri_mids) = mids.split_at(quads.min(mids.len()));
    mesh.tri_mids = tri_mids.iter().map(|m| [0, 1, 2].map(|k| m.get(k).copied().unwrap_or(0))).collect();
    mesh.quad_mids = quad_mids.iter().map(|m| [0, 1, 2, 3].map(|k| m.get(k).copied().unwrap_or(0))).collect();
    mesh.report.straightened = straightened;
    mesh.report.exact_fallbacks = fallbacks;
    mesh.report.straightened_elements = elements;
    Ok(mesh)
}

/// A mid-side node: its edge's chord midpoint and length, where it is placed, the tessellation's
/// point for it (on the curve's polyline or the face's tessellation, the chord midpoint
/// elsewhere) and what it lies on.
#[derive(Debug, Clone, Copy)]
struct Placed {
    chord: P,
    at: P,
    length: f64,
    reference: P,
    on: On,
}

/// Where a mid-side node lies: on a curve, inside a face, or on neither (it stays on its chord).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum On {
    Curve(u32),
    Face(u32),
    Chord,
}

/// The nodes of `placed` on a curve or inside a face moved onto `exact`'s answer for the
/// tessellation's point, where it answers within its reach of it ([module docs](self)). The
/// kernel is asked one face at a time and one node at a time on the curves, in order, so the
/// answers do not depend on the thread count. Returns the nodes it gave no answer to keep for,
/// which stay as placed.
fn on_exact(placed: &mut [Placed], curves: &[Curve], segments: &[Segments], exact: &dyn ExactGeometry) -> Result<usize> {
    let reach = exact.reach();
    if !(reach > 0.0 && reach.is_finite()) {
        return Ok(placed.iter().filter(|x| x.on != On::Chord).count());
    }
    let near = |q: Option<&P>, reference: P| q.copied().filter(|q| q.iter().all(|c| c.is_finite()) && dist(*q, reference) <= reach);
    let mut fallbacks = 0usize;
    // The nodes inside each face, asked of the kernel together.
    let mut by_face: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (i, x) in placed.iter().enumerate() {
        if let On::Face(f) = x.on {
            by_face.entry(f).or_default().push(i);
        }
    }
    for (f, nodes) in by_face {
        fieldcraft_model::progress::check()?;
        let asked: Vec<P> = nodes.iter().filter_map(|&i| placed.get(i).map(|x| x.reference)).collect();
        let answers = exact.face_points(f, &asked);
        for (k, &i) in nodes.iter().enumerate() {
            let Some(x) = placed.get_mut(i) else { continue };
            match near(answers.get(k).and_then(Option::as_ref), x.reference) {
                Some(q) => x.at = q,
                None => fallbacks += 1,
            }
        }
    }
    for (i, x) in placed.iter_mut().enumerate() {
        if i.is_multiple_of(GRAIN) {
            fieldcraft_model::progress::check()?;
        }
        let On::Curve(c) = x.on else { continue };
        let answer = curves.get(c as usize).and_then(|curve| exact.curve_point(curve, x.reference));
        match near(answer.as_ref(), x.reference).filter(|q| only_curve_near(curves, segments, c, *q, reach)) {
            Some(q) => x.at = q,
            None => fallbacks += 1,
        }
    }
    Ok(fallbacks)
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
    let x = from_first_corner(x);
    let Some(n) = unit(cross(sub(x[1], x[0]), sub(x[2], x[0]))) else { return false };
    // Shape functions in area coordinates L1 = 1 − ξ − η, L2 = ξ, L3 = η: corners Lᵢ(2Lᵢ − 1),
    // mid-side nodes 4 L₁L₂, 4 L₂L₃, 4 L₃L₁; their derivatives in ξ and η.
    let j = |l2: f64, l3: f64| {
        let l1 = 1.0 - l2 - l3;
        let d_xi = [1.0 - 4.0 * l1, 4.0 * l2 - 1.0, 0.0, 4.0 * (l1 - l2), 4.0 * l3, -4.0 * l3];
        let d_eta = [1.0 - 4.0 * l1, 0.0, 4.0 * l3 - 1.0, -4.0 * l2, 4.0 * l2, 4.0 * (l1 - l3)];
        let (mut a, mut b, mut size_a, mut size_b) = ([0.0; 3], [0.0; 3], 0.0f64, 0.0f64);
        for (k, p) in x.iter().enumerate() {
            a = add(a, scale(*p, d_xi[k]));
            b = add(b, scale(*p, d_eta[k]));
            size_a += d_xi[k].abs() * magnitude(*p);
            size_b += d_eta[k].abs() * magnitude(*p);
        }
        (dot(cross(a, b), n), size_a * size_b)
    };
    let s = [j(0.0, 0.0), j(1.0, 0.0), j(0.0, 1.0), j(0.5, 0.0), j(0.5, 0.5), j(0.0, 0.5)];
    let [f0, f1, f2, f3, f4, f5] = s.map(|v| v.0);
    let coefficients = [f0, f1, f2, 2.0 * f3 - 0.5 * (f0 + f1), 2.0 * f4 - 0.5 * (f1 + f2), 2.0 * f5 - 0.5 * (f2 + f0)];
    // Each coefficient sums its values with weights of at most 3 in all.
    let bound = rounding_bound(s.iter().map(|v| v.1), 3.0);
    coefficients.iter().all(|&b| b > bound)
}

/// An element's nodes relative to its first corner. Far from the origin, the Jacobian's terms in
/// absolute coordinates are large and cancel; relative ones are the element's own size, and each
/// subtraction is exact or within half an ulp of the difference.
fn from_first_corner<const N: usize>(x: &[P; N]) -> [P; N] {
    let o = x.first().copied().unwrap_or([0.0; 3]);
    x.map(|p| sub(p, o))
}

/// The sum of a point's coordinates' magnitudes.
fn magnitude(p: P) -> f64 {
    p.iter().map(|c| c.abs()).sum()
}

/// A bound on the rounding error of a Bernstein coefficient: [`ROUNDING`] times the largest
/// magnitude of the Jacobian's terms at the samples (`magnitudes`: per sample, the product of its
/// two tangents' sums of the magnitudes of their terms) and the sum of the magnitudes of the
/// weights the coefficient takes the samples with (`weights`).
fn rounding_bound(magnitudes: impl Iterator<Item = f64>, weights: f64) -> f64 {
    ROUNDING * weights * magnitudes.fold(0.0, f64::max)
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
    let x = from_first_corner(x);
    let Some(n) = unit(cross(sub(x[2], x[0]), sub(x[3], x[1]))) else { return false };
    let j = |s: f64, t: f64| {
        let (mut a, mut b, mut size_a, mut size_b) = ([0.0; 3], [0.0; 3], 0.0f64, 0.0f64);
        let mut add_node = |k: usize, ds: f64, dt: f64| {
            a = add(a, scale(x[k], ds));
            b = add(b, scale(x[k], dt));
            size_a += ds.abs() * magnitude(x[k]);
            size_b += dt.abs() * magnitude(x[k]);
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
        (dot(cross(a, b), n), size_a * size_b)
    };
    let sampled: [[(f64, f64); 4]; 4] = SAMPLES.map(|s| SAMPLES.map(|t| j(s, t)));
    let values: [[f64; 4]; 4] = sampled.map(|row| row.map(|v| v.0));
    // Each coefficient takes the samples with weights of at most (17/3)² < 33 in all: the
    // largest sum of the magnitudes of a row of TO_BERNSTEIN, squared.
    let bound = rounding_bound(sampled.iter().flatten().map(|v| v.1), 33.0);
    // Along ξ, then along η.
    let along_xi: [[f64; 4]; 4] = std::array::from_fn(|i| std::array::from_fn(|k| (0..4).map(|m| TO_BERNSTEIN[i][m] * values[m][k]).sum()));
    (0..4).all(|i| (0..4).all(|k| (0..4).map(|m| along_xi[i][m] * TO_BERNSTEIN[k][m]).sum::<f64>() > bound))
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

    /// Far from the origin, rounding must not prove a degenerate element valid: a quarter-point
    /// node (J = 0 at the corner, exactly, in these binary coordinates) 4 × 10⁸ out, and a valid
    /// element there still valid.
    #[test]
    fn far_from_the_origin_rounding_proves_nothing() {
        let b = 405_618_832.909_022_2;
        let h = 0.01;
        let corners = [[b, b, 0.0], [b + h, b, 0.0], [b, b + h, 0.0]];
        let quarter = [corners[0], corners[1], corners[2], [b + h / 4.0, b, 0.0], mid(corners[1], corners[2]), mid(corners[2], corners[0])];
        assert!(!tri6_positive(&quarter));
        let straight = [corners[0], corners[1], corners[2], mid(corners[0], corners[1]), mid(corners[1], corners[2]), mid(corners[2], corners[0])];
        assert!(tri6_positive(&straight));
        let far = SQUARE.map(|p| add(p, [1e6, 1e6, 1e6]));
        let square = |m01: P| [far[0], far[1], far[2], far[3], m01, mid(far[1], far[2]), mid(far[2], far[3]), mid(far[3], far[0])];
        assert!(quad8_positive(&square(mid(far[0], far[1]))));
        assert!(!quad8_positive(&square(add(far[0], [0.25, 0.0, 0.0]))));
    }

    /// The kernel's point for a node on one curve is kept only where no neighbouring edge could
    /// own it: with another curve's polyline within the reach it is not, however near its own.
    #[test]
    fn a_point_another_curve_may_own_is_not_kept() {
        let curve = |points: Vec<P>| Curve { faces: vec![0], points, closed: false };
        // Two parallel edges 0.01 apart, and one far off.
        let curves = vec![
            curve(vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]),
            curve(vec![[0.0, 0.01, 0.0], [1.0, 0.01, 0.0]]),
            curve(vec![[0.0, 5.0, 0.0], [1.0, 5.0, 0.0]]),
        ];
        let segments: Vec<Segments> = curves.iter().map(Segments::new).collect();
        let own = |c: u32, y: f64| only_curve_near(&curves, &segments, c, [0.5, y, 0.0], 0.007);
        assert!(own(0, 0.002) && !own(0, 0.009) && own(1, 0.009));
        // Nearest its own polyline, yet within the reach of the other: the second edge may lie
        // 0.006 below its polyline, and the point be on that edge.
        assert!(!own(0, 0.004));
        assert!(!own(3, 0.0), "no such curve");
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
}
