//! Where boundary vertices may go: projection onto the B-rep faces and the feature curves
//! between them.
//!
//! The quality stage inserts and moves boundary vertices; each one stays on its B-rep face (or
//! feature curve) by projection. [`BoundaryGeometry`] answers the projection. Two sources:
//! - [`AnalyticSurface`]: the exact surface of a face when the geometry kernel knows it (plane,
//!   cylinder, cone, sphere, torus), with closed-form closest points;
//! - [`ExactFaceSurfaces`]: the geometry kernel's closest point on any other face's exact
//!   surface (splines), when the caller gives one;
//! - [`Tessellation`]: the boundary surface's own triangles of that face, the fallback where
//!   neither answers (the projection is then accurate to the tessellation's chordal tolerance),
//!   counted when an exact surface was there but gave no point near the face.
//!
//! A point on a feature curve between faces `A` and `B` is projected onto the curve's polyline
//! in the tessellation, then refined by alternating projections onto `A` and `B` when both are
//! analytic (von Neumann's alternating projections converge to the intersection for surfaces
//! meeting transversally); the result is kept only when it stays close to the polyline.

use crate::size::{LocalSize, Region, SizeField};
use crate::surface::BoundarySurface;

use super::measure::{self, P, add, cross, dot, norm, scale, sub};

/// A cone's half-angle cosine is at least this.
const MIN_COSINE: f64 = 1e-12; // unit-factors: the cosine of an angle
/// A projection within this of a point, relative to its coordinates, is on it.
const ROUND_OFF: f64 = 1e-9; // unit-factors: relative to the coordinates' size
/// A curve turning less than this is straight.
pub(crate) const MIN_TURN: f64 = 1e-6; // unit-factors: an angle in radians

/// A face's exact surface. Axes are unit vectors.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum AnalyticSurface {
    Plane {
        normal: P,
        point: P,
    },
    Cylinder {
        origin: P,
        axis: P,
        radius: f64,
    },
    /// Apex, axis pointing into the cone, half-angle in radians.
    Cone {
        apex: P,
        axis: P,
        half_angle: f64,
    },
    Sphere {
        center: P,
        radius: f64,
    },
    Torus {
        center: P,
        axis: P,
        major: f64,
        minor: f64,
    },
}

fn unit(v: P) -> Option<P> {
    let l = norm(v);
    (l > 0.0 && l.is_finite()).then(|| scale(v, 1.0 / l))
}

/// `(sin x, cos x)` for `|x| ≤ π` from their Taylor series (to 20 terms, accurate to rounding),
/// so the result is the same on every platform (the C library's `sin` and `cos` are not
/// correctly rounded and differ between platforms).
pub fn sin_cos(x: f64) -> (f64, f64) {
    let x = x.clamp(-std::f64::consts::PI, std::f64::consts::PI);
    let (mut s, mut c) = (0.0, 0.0);
    let (mut ts, mut tc) = (x, 1.0);
    for k in 0..20 {
        s += ts;
        c += tc;
        let n = 2.0 * k as f64;
        ts *= -x * x / ((n + 2.0) * (n + 3.0));
        tc *= -x * x / ((n + 1.0) * (n + 2.0));
    }
    (s, c)
}

/// Any unit vector perpendicular to `a`.
fn perpendicular(a: P) -> P {
    let t = if a[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    unit(cross(a, t)).unwrap_or([0.0, 0.0, 1.0])
}

impl AnalyticSurface {
    /// The closest point on the (untrimmed) surface, or `None` where it is not unique (on an
    /// axis) or the surface's data is not finite.
    pub fn project(&self, p: P) -> Option<P> {
        let out = match *self {
            AnalyticSurface::Plane { normal, point } => {
                let n = unit(normal)?;
                sub(p, scale(n, dot(sub(p, point), n)))
            }
            AnalyticSurface::Cylinder { origin, axis, radius } => {
                let a = unit(axis)?;
                let d = sub(p, origin);
                let foot = add(origin, scale(a, dot(d, a)));
                let r = unit(sub(p, foot))?;
                add(foot, scale(r, radius))
            }
            AnalyticSurface::Sphere { center, radius } => add(center, scale(unit(sub(p, center))?, radius)),
            AnalyticSurface::Cone { apex, axis, half_angle } => {
                let a = unit(axis)?;
                let d = sub(p, apex);
                let along = dot(d, a);
                let radial = sub(d, scale(a, along));
                let r = unit(radial).unwrap_or_else(|| perpendicular(a));
                // The generator through p's half-plane: direction g = cos·a + sin·r.
                let (s, c) = sin_cos(half_angle);
                let g = add(scale(a, c), scale(r, s));
                let t = dot(d, g).max(0.0);
                add(apex, scale(g, t))
            }
            AnalyticSurface::Torus { center, axis, major, minor } => {
                let a = unit(axis)?;
                let d = sub(p, center);
                let radial = sub(d, scale(a, dot(d, a)));
                let r = unit(radial)?;
                let ring = add(center, scale(r, major));
                add(ring, scale(unit(sub(p, ring))?, minor))
            }
        };
        out.iter().all(|x| x.is_finite()).then_some(out)
    }

    /// Move a point of the surface by the displacement `d` in the surface's own parameters (UV):
    /// `p` is first put on the surface, `d` is resolved into the parameter steps along the
    /// surface's coordinate directions there (the tangential part of `d`; the normal part is
    /// dropped), and the surface is evaluated at the new parameters, so the result lies exactly
    /// on the surface. Parameters are local to `p` (angles measured from it), so the chart has no
    /// seam. A plane translates in its own plane; a cylinder, cone and torus turn about their
    /// axis (and a torus round its tube) by the arc length over the radius; a sphere follows the
    /// great circle in the direction of `d`. Angular steps are kept within half a turn. `None`
    /// where the parameters are singular (on an axis, at an apex) or the data is not finite.
    pub fn slide(&self, p: P, d: P) -> Option<P> {
        let q = self.project(p)?;
        let rotate = |r: P, t: P, angle: f64| {
            let (s, c) = sin_cos(angle.clamp(-std::f64::consts::PI, std::f64::consts::PI));
            add(scale(r, c), scale(t, s))
        };
        let out = match *self {
            AnalyticSurface::Plane { normal, .. } => {
                let n = unit(normal)?;
                add(q, sub(d, scale(n, dot(d, n))))
            }
            AnalyticSurface::Cylinder { origin, axis, radius } => {
                let a = unit(axis)?;
                let foot = add(origin, scale(a, dot(sub(q, origin), a)));
                let r = unit(sub(q, foot))?;
                let t = cross(a, r);
                let radial = rotate(r, t, dot(d, t) / radius);
                add(add(foot, scale(a, dot(d, a))), scale(radial, radius))
            }
            AnalyticSurface::Sphere { center, radius } => {
                let r = unit(sub(q, center))?;
                let tangent = sub(d, scale(r, dot(d, r)));
                let Some(t) = unit(tangent) else { return Some(q) };
                add(center, scale(rotate(r, t, norm(tangent) / radius), radius))
            }
            AnalyticSurface::Cone { apex, axis, half_angle } => {
                let a = unit(axis)?;
                let g0 = sub(q, apex);
                let along = norm(g0);
                let g = unit(g0)?;
                let r = unit(sub(g0, scale(a, dot(g0, a))))?;
                let t = cross(a, r);
                let rho = norm(sub(g0, scale(a, dot(g0, a))));
                let s = along + dot(d, g);
                if !(s > 0.0 && rho > 0.0) {
                    return None;
                }
                let r2 = rotate(r, t, dot(d, t) / rho);
                let (sa, ca) = sin_cos(half_angle);
                add(apex, scale(add(scale(a, ca), scale(r2, sa)), s))
            }
            AnalyticSurface::Torus { center, axis, major, minor } => {
                let a = unit(axis)?;
                let c = sub(q, center);
                let radial = sub(c, scale(a, dot(c, a)));
                let rho = norm(radial);
                let r = unit(radial)?;
                let ring = add(center, scale(r, major));
                let m = unit(sub(q, ring))?;
                let around = cross(a, r);
                let tube = cross(around, m);
                // Round the tube, then about the axis.
                let m2 = rotate(m, tube, dot(d, tube) / minor);
                let r2 = rotate(r, around, dot(d, around) / rho.max(f64::MIN_POSITIVE));
                let m3 = add(scale(r2, dot(m2, r)), scale(a, dot(m2, a)));
                add(add(center, scale(r2, major)), scale(m3, minor))
            }
        };
        out.iter().all(|x| x.is_finite()).then_some(out)
    }

    /// The unit normal (up to sign) at a point on the surface, if defined there.
    pub fn normal_at(&self, q: P) -> Option<P> {
        let n = match *self {
            AnalyticSurface::Plane { normal, .. } => normal,
            AnalyticSurface::Cylinder { origin, axis, .. } => {
                let a = unit(axis)?;
                let d = sub(q, origin);
                sub(d, scale(a, dot(d, a)))
            }
            AnalyticSurface::Sphere { center, .. } => sub(q, center),
            AnalyticSurface::Cone { apex, axis, .. } => {
                // Normal to both the generator through q and the circle through q.
                let a = unit(axis)?;
                let g = sub(q, apex);
                let tangent = cross(a, g);
                cross(g, tangent)
            }
            AnalyticSurface::Torus { center, axis, major, .. } => {
                let a = unit(axis)?;
                let d = sub(q, center);
                let r = unit(sub(d, scale(a, dot(d, a))))?;
                sub(q, add(center, scale(r, major)))
            }
        };
        unit(n)
    }

    /// The smallest radius of curvature at `p` (a cone's depends on the distance to its axis).
    pub fn radius_at(&self, p: P) -> f64 {
        match *self {
            AnalyticSurface::Cone { apex, axis, half_angle } => {
                let Some(a) = unit(axis) else { return f64::INFINITY };
                let d = sub(p, apex);
                let rho = norm(sub(d, scale(a, dot(d, a))));
                // Normal curvature of the circle of radius rho: cos(α)/rho.
                rho / sin_cos(half_angle).1.abs().max(MIN_COSINE)
            }
            AnalyticSurface::Plane { .. } => f64::INFINITY,
            AnalyticSurface::Cylinder { radius, .. } | AnalyticSurface::Sphere { radius, .. } => radius.abs(),
            AnalyticSurface::Torus { minor, .. } => minor.abs(),
        }
    }

    /// The point of the spine of a tube (the curve the centre of a rolling ball follows) nearest
    /// to `p`: a cylinder's axis point level with `p`, a torus's centre circle point in `p`'s
    /// meridian plane. `None` for the other surfaces and on the axis.
    fn spine(&self, p: P) -> Option<P> {
        match *self {
            AnalyticSurface::Cylinder { origin, axis, .. } => {
                let a = unit(axis)?;
                Some(add(origin, scale(a, dot(sub(p, origin), a))))
            }
            AnalyticSurface::Torus { center, axis, major, .. } => {
                let a = unit(axis)?;
                let d = sub(p, center);
                let r = unit(sub(d, scale(a, dot(d, a))))?;
                Some(add(center, scale(r, major)))
            }
            _ => None,
        }
    }
}

/// Where the tube `blend` (a fillet's cylinder or torus) touches `other` tangentially, nearest
/// to `p`: the ball rolling along the tube touches `other` at the foot of its centre, so the
/// contact is `other`'s closest point to the spine point near `p`. `None` unless that point lies
/// on the tube too (to rounding): the two do not touch there.
fn tangent_contact(blend: &AnalyticSurface, other: &AnalyticSurface, p: P) -> Option<P> {
    let centre = blend.spine(p)?;
    let q = other.project(centre)?;
    let on = blend.project(q)?;
    (measure::dist(on, q) <= ROUND_OFF * (1.0 + norm(q))).then_some(q)
}

/// sin 10°: faces meeting at a smaller angle are treated as tangent along their curve.
const TRANSVERSAL_SIN: f64 = 0.173_648_177_666_930_35;

/// The projections the quality stage needs.
pub trait BoundaryGeometry {
    /// The closest point to `p` on B-rep face `face`, near `p` (within a few element sizes).
    fn project_face(&self, face: u32, p: P) -> Option<P>;
    /// The closest point to `p` on the feature curve between faces `faces` (equal for a sharp
    /// edge inside one face).
    fn project_curve(&self, faces: [u32; 2], p: P) -> Option<P>;
}

/// Face points from one geometry, feature-curve points from another. During refinement and
/// improvement, face vertices stay on the tessellation and curve vertices go on the exact curves
/// (see [`super::quality_mesh`]).
pub struct ExactCurves<'a> {
    pub faces: &'a dyn BoundaryGeometry,
    pub curves: &'a dyn BoundaryGeometry,
}

impl BoundaryGeometry for ExactCurves<'_> {
    fn project_face(&self, face: u32, p: P) -> Option<P> {
        self.faces.project_face(face, p)
    }

    fn project_curve(&self, faces: [u32; 2], p: P) -> Option<P> {
        self.curves.project_curve(faces, p)
    }
}

/// A bounding-box tree over the boundary's triangles (or its feature segments) for
/// closest-point queries, filtered by tag (also the shell imprint's search over its triangles).
#[derive(Debug, Clone)]
pub(crate) struct Tree {
    nodes: Vec<Node>,
    items: Vec<u32>,
}

#[derive(Debug, Clone, Copy)]
struct Node {
    lo: P,
    hi: P,
    /// Children (left; right is left + 1) or a leaf over `items[start..end]`.
    left: Option<usize>,
    start: usize,
    end: usize,
}

const LEAF: usize = 6;

impl Tree {
    pub(crate) fn build(boxes: &[(P, P)]) -> Tree {
        Tree::build_over(boxes, (0..boxes.len() as u32).collect())
    }

    /// A tree over the items `items` (indices into `boxes`) only.
    pub(crate) fn build_over(boxes: &[(P, P)], mut items: Vec<u32>) -> Tree {
        let empty = Node { lo: [0.0; 3], hi: [0.0; 3], left: None, start: 0, end: 0 };
        let mut nodes = vec![empty];
        let mut work = vec![(0usize, 0usize, items.len())];
        while let Some((ni, start, end)) = work.pop() {
            let Some(slice) = items.get_mut(start..end) else { continue };
            let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for &i in slice.iter() {
                if let Some((a, b)) = boxes.get(i as usize) {
                    for k in 0..3 {
                        lo[k] = lo[k].min(a[k]);
                        hi[k] = hi[k].max(b[k]);
                    }
                }
            }
            let mut node = Node { lo, hi, left: None, start, end };
            if end - start > LEAF {
                let ext = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
                let axis = if ext[0] >= ext[1] && ext[0] >= ext[2] {
                    0
                } else if ext[1] >= ext[2] {
                    1
                } else {
                    2
                };
                let key = |i: &u32| boxes.get(*i as usize).map_or(0.0, |(a, b)| a[axis] + b[axis]);
                let mid = (end - start) / 2;
                slice.select_nth_unstable_by(mid, |a, b| key(a).total_cmp(&key(b)).then(a.cmp(b)));
                let left = nodes.len();
                nodes.push(empty);
                nodes.push(empty);
                node.left = Some(left);
                work.push((left, start, start + mid));
                work.push((left + 1, start + mid, end));
            }
            if let Some(n) = nodes.get_mut(ni) {
                *n = node;
            }
        }
        Tree { nodes, items }
    }

    /// The item nearest to `p` among those `accept` takes, by `distance` (squared, with the
    /// point and a fourth value carried along), searching boxes closer than the best so far.
    pub(crate) fn nearest4(&self, p: P, accept: &dyn Fn(u32) -> bool, distance: &dyn Fn(u32) -> (f64, [f64; 4])) -> Option<[f64; 4]> {
        let box_d2 = |n: &Node| -> f64 {
            (0..3)
                .map(|k| {
                    let d = (n.lo[k] - p[k]).max(0.0).max(p[k] - n.hi[k]);
                    d * d
                })
                .sum()
        };
        // Ties go to the lowest item, so the result does not depend on how the tree is built.
        let mut best: Option<(f64, u32, [f64; 4])> = None;
        let mut stack = vec![0usize];
        let mut steps = 0usize;
        while let Some(ni) = stack.pop() {
            steps += 1;
            if steps > 4 * self.nodes.len() + 16 {
                break;
            }
            let Some(n) = self.nodes.get(ni) else { continue };
            if best.is_some_and(|(d, _, _)| box_d2(n) > d) {
                continue;
            }
            match n.left {
                Some(l) => {
                    let (a, b) = (self.nodes.get(l), self.nodes.get(l + 1));
                    let (da, db) = (a.map_or(f64::INFINITY, box_d2), b.map_or(f64::INFINITY, box_d2));
                    if da <= db {
                        stack.push(l + 1);
                        stack.push(l);
                    } else {
                        stack.push(l);
                        stack.push(l + 1);
                    }
                }
                None => {
                    for &i in self.items.get(n.start..n.end).unwrap_or_default() {
                        if !accept(i) {
                            continue;
                        }
                        let (d, q) = distance(i);
                        if best.is_none_or(|(b, bi, _)| d < b || (d == b && i < bi)) {
                            best = Some((d, i, q));
                        }
                    }
                }
            }
        }
        best.map(|(_, _, q)| q)
    }

    /// The items `accept` takes whose boxes come within `radius` of `p`, in ascending order.
    pub(crate) fn within(&self, p: P, radius: f64, accept: &dyn Fn(u32) -> bool) -> Vec<u32> {
        let r2 = radius * radius;
        let near = |lo: P, hi: P| -> bool {
            let d2: f64 = (0..3)
                .map(|k| {
                    let d = (lo[k] - p[k]).max(0.0).max(p[k] - hi[k]);
                    d * d
                })
                .sum();
            d2 <= r2
        };
        let mut found = Vec::new();
        let mut stack = vec![0usize];
        let mut steps = 0usize;
        while let Some(ni) = stack.pop() {
            steps += 1;
            // A tree visits each node once: a longer walk is a malformed tree.
            if steps > self.nodes.len() {
                break;
            }
            let Some(n) = self.nodes.get(ni) else { continue };
            if !near(n.lo, n.hi) {
                continue;
            }
            match n.left {
                Some(l) => {
                    stack.push(l + 1);
                    stack.push(l);
                }
                None => found.extend(self.items.get(n.start..n.end).unwrap_or_default().iter().copied().filter(|&i| accept(i))),
            }
        }
        found.sort_unstable();
        found
    }
}

/// The closest point on triangle `abc` (Ericson, *Real-Time Collision Detection*, §5.1.5).
pub fn closest_on_triangle(p: P, a: P, b: P, c: P) -> P {
    let (ab, ac, ap) = (sub(b, a), sub(c, a), sub(p, a));
    let (d1, d2) = (dot(ab, ap), dot(ac, ap));
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = sub(p, b);
    let (d3, d4) = (dot(ab, bp), dot(ac, bp));
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return add(a, scale(ab, v));
    }
    let cp = sub(p, c);
    let (d5, d6) = (dot(ab, cp), dot(ac, cp));
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        return add(a, scale(ac, w));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return add(b, scale(sub(c, b), w));
    }
    let den = 1.0 / (va + vb + vc);
    let (v, w) = (vb * den, vc * den);
    let q = add(a, add(scale(ab, v), scale(ac, w)));
    if q.iter().all(|x| x.is_finite()) { q } else { a }
}

/// The closest point on segment `ab`.
pub fn closest_on_segment(p: P, a: P, b: P) -> P {
    let ab = sub(b, a);
    let l2 = dot(ab, ab);
    if !(l2 > 0.0) {
        return a;
    }
    let t = (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0);
    measure::lerp(a, b, t)
}

/// The exact surfaces of faces with no closed form ([`AnalyticSurface`]), from the geometry
/// kernel: free-form faces, by the tessellation's face tags.
pub trait ExactFaceSurfaces: Send + Sync {
    /// Whether face `face` has an exact surface here.
    fn has(&self, face: u32) -> bool;
    /// The point of face `face`'s exact surface nearest `p`, not held to the face's trims;
    /// `None` where there is none (no surface, no convergence).
    fn closest(&self, face: u32, p: P) -> Option<P>;
}

/// A [`Tessellation`]'s free-form exact surfaces, and how many answers it could not use.
#[derive(Clone, Default)]
struct Freeform {
    surfaces: Option<std::sync::Arc<dyn ExactFaceSurfaces>>,
    fallbacks: std::sync::Arc<std::sync::atomic::AtomicUsize>,
}

impl std::fmt::Debug for Freeform {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Freeform").field("surfaces", &self.surfaces.is_some()).field("fallbacks", &self.fallbacks).finish()
    }
}

/// The boundary surface as projection target, optionally with exact surfaces per face.
#[derive(Debug, Clone)]
pub struct Tessellation {
    points: Vec<P>,
    triangles: Vec<[u32; 3]>,
    tri_face: Vec<u32>,
    tri_tree: Tree,
    /// A tree over each face's own triangles: a query for one face searches only its triangles,
    /// not every triangle nearer the point (the same nearest triangle, far fewer boxes).
    face_trees: Vec<Tree>,
    /// Feature segments: vertices and the (sorted) face pair.
    segments: Vec<([u32; 2], [u32; 2])>,
    seg_tree: Tree,
    /// A tree over each face pair's segments.
    pair_trees: std::collections::BTreeMap<[u32; 2], Tree>,
    analytic: Vec<Option<AnalyticSurface>>,
    /// The outward normal of each planar face whose triangles all agree on it: the same
    /// everywhere, so [`Tessellation::face_normal`] need not look for the nearest triangle.
    plane_normals: Vec<Option<P>>,
    /// Faces made of several B-rep faces (virtual topology): each triangle's B-rep face (its
    /// piece) and each piece's exact surface, for a face with no one surface of its own. Empty
    /// when no face is merged.
    tri_piece: Vec<u32>,
    piece_analytic: Vec<Option<AnalyticSurface>>,
    /// The exact surfaces of faces with no closed form ([`Tessellation::with_exact_faces`]).
    freeform: Freeform,
    /// The B-rep edges points slide along by number ([`Tessellation::with_edges`]).
    edges: Vec<EdgeCurve>,
}

/// One B-rep edge as a target ([`Tessellation::slide_edge`]).
#[derive(Debug, Clone, PartialEq)]
pub struct EdgeCurve {
    /// Its polyline, start to end; a closed edge ends where it starts.
    pub points: Vec<P>,
    /// Two of the faces it bounds; one face twice for the free edge of a surface body.
    pub faces: [u32; 2],
}

/// The B-rep faces of merged faces: per triangle of the surface a [`Tessellation`] is built on
/// (as given to [`BoundarySurface::new`]) the B-rep face it lies on, and each B-rep face's exact
/// surface when known.
#[derive(Debug, Clone, Default)]
pub struct Pieces {
    pub tri_piece: Vec<u32>,
    pub analytic: Vec<Option<AnalyticSurface>>,
}

impl Tessellation {
    /// The projection target of a boundary surface; `analytic[face]` gives a face's exact
    /// surface when known.
    pub fn new(surface: &BoundarySurface, analytic: Vec<Option<AnalyticSurface>>) -> Tessellation {
        let face_of = |t: u32| surface.tri_face().get(t as usize).copied().unwrap_or(u32::MAX);
        let segments: Vec<([u32; 2], [u32; 2])> = surface
            .feature_edges()
            .iter()
            .map(|e| {
                let (fa, fb) = (face_of(e.triangles[0]), face_of(e.triangles[1]));
                (e.vertices, [fa.min(fb), fa.max(fb)])
            })
            .collect();
        Tessellation::build(surface.points().to_vec(), surface.triangles().to_vec(), surface.tri_face().to_vec(), segments, analytic)
    }

    /// The projection target of a face-tagged triangle surface that need not be closed (the
    /// faces of surface bodies): its faces only, with no feature curves (a projection onto a
    /// curve then finds none).
    pub fn of_faces(points: Vec<P>, triangles: Vec<[u32; 3]>, tri_face: Vec<u32>, analytic: Vec<Option<AnalyticSurface>>) -> Tessellation {
        Tessellation::build(points, triangles, tri_face, Vec::new(), analytic)
    }

    fn build(
        points: Vec<P>,
        triangles: Vec<[u32; 3]>,
        tri_face: Vec<u32>,
        segments: Vec<([u32; 2], [u32; 2])>,
        analytic: Vec<Option<AnalyticSurface>>,
    ) -> Tessellation {
        let pt = |v: u32| points.get(v as usize).copied().unwrap_or([0.0; 3]);
        let boxes: Vec<(P, P)> = triangles
            .iter()
            .map(|t| {
                let (a, b, c) = (pt(t[0]), pt(t[1]), pt(t[2]));
                ([0, 1, 2].map(|k| a[k].min(b[k]).min(c[k])), [0, 1, 2].map(|k| a[k].max(b[k]).max(c[k])))
            })
            .collect();
        let tri_tree = Tree::build(&boxes);
        let mut by_face: Vec<Vec<u32>> = Vec::new();
        for (t, &f) in tri_face.iter().enumerate() {
            let f = f as usize;
            if f >= by_face.len() {
                by_face.resize_with(f + 1, Vec::new);
            }
            if let Some(list) = by_face.get_mut(f) {
                list.push(t as u32);
            }
        }
        let plane_normals = by_face
            .iter()
            .zip(&analytic)
            .map(|(items, surface)| {
                let s = surface.as_ref().filter(|s| matches!(s, AnalyticSurface::Plane { .. }))?;
                let mut normals = items.iter().map(|&t| {
                    let tri = triangles.get(t as usize).copied()?;
                    outward(Some(s), tri.map(pt), [0.0; 3])
                });
                let first = normals.next()??;
                normals.all(|n| n == Some(first)).then_some(first)
            })
            .collect();
        let face_trees = by_face.into_iter().map(|items| Tree::build_over(&boxes, items)).collect();
        let seg_boxes: Vec<(P, P)> = segments
            .iter()
            .map(|(v, _)| {
                let (a, b) = (pt(v[0]), pt(v[1]));
                ([0, 1, 2].map(|k| a[k].min(b[k])), [0, 1, 2].map(|k| a[k].max(b[k])))
            })
            .collect();
        let seg_tree = Tree::build(&seg_boxes);
        let mut by_pair: std::collections::BTreeMap<[u32; 2], Vec<u32>> = std::collections::BTreeMap::new();
        for (i, (_, pair)) in segments.iter().enumerate() {
            by_pair.entry(*pair).or_default().push(i as u32);
        }
        let pair_trees = by_pair.into_iter().map(|(pair, items)| (pair, Tree::build_over(&seg_boxes, items))).collect();
        Tessellation {
            points,
            triangles,
            tri_face,
            tri_tree,
            face_trees,
            segments,
            seg_tree,
            pair_trees,
            analytic,
            plane_normals,
            tri_piece: Vec::new(),
            piece_analytic: Vec::new(),
            freeform: Freeform::default(),
            edges: Vec::new(),
        }
    }

    /// The same target with the body's B-rep edges, each slid along on its own
    /// ([`Tessellation::slide_edge`]): a surface body's outline is several edges of one face, which
    /// a pair of faces does not tell apart.
    pub fn with_edges(mut self, edges: Vec<EdgeCurve>) -> Tessellation {
        self.edges = edges;
        self
    }

    /// The same target with the exact surfaces of its free-form faces: a point of such a face
    /// goes onto its surface (when the answer lies near the face's triangles) instead of onto
    /// its triangles.
    pub fn with_exact_faces(mut self, surfaces: Option<std::sync::Arc<dyn ExactFaceSurfaces>>) -> Tessellation {
        self.freeform.surfaces = surfaces;
        self
    }

    /// How many projections onto a free-form face's exact surface found no point near the face
    /// and kept the tessellation's (a search that did not converge, or reached another part of
    /// the surface): each such point is off the exact surface by up to the chordal tolerance.
    pub fn exact_fallbacks(&self) -> usize {
        self.freeform.fallbacks.load(std::sync::atomic::Ordering::Relaxed)
    }

    /// The point of free-form face `face`'s exact surface nearest `p`, kept when it lies within
    /// `tol` of `near` (the face's tessellation point); a miss is counted. `None` without an
    /// exact surface for the face, or on a miss.
    fn freeform_point(&self, face: u32, p: P, near: P, tol: f64) -> Option<P> {
        let s = self.freeform.surfaces.as_ref().filter(|s| s.has(face))?;
        match s.closest(face, p) {
            Some(q) if measure::dist(q, near) <= tol => Some(q),
            _ => {
                self.freeform.fallbacks.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                None
            }
        }
    }

    /// The same target with the B-rep pieces of its merged faces (`surface` the boundary
    /// surface it was built on): a point on a merged face that lies on no one surface goes onto
    /// the exact surface of the piece it is on, trimmed to that piece, instead of its triangles.
    pub fn with_pieces(mut self, surface: &BoundarySurface, pieces: Pieces) -> Tessellation {
        if pieces.tri_piece.is_empty() {
            return self;
        }
        self.tri_piece = surface.source_triangle().iter().map(|&t| pieces.tri_piece.get(t as usize).copied().unwrap_or(u32::MAX)).collect();
        self.piece_analytic = pieces.analytic;
        self
    }

    fn pt(&self, v: u32) -> P {
        self.points.get(v as usize).copied().unwrap_or([0.0; 3])
    }

    /// The exact surface of a face, if known.
    pub fn analytic(&self, face: u32) -> Option<&AnalyticSurface> {
        self.analytic.get(face as usize).and_then(|a| a.as_ref())
    }

    /// The exact surface of a point of face `face` on its triangle `t`: the face's own, else
    /// that of the B-rep piece of a merged face the triangle lies on.
    fn exact(&self, face: u32, t: u32) -> Option<&AnalyticSurface> {
        self.analytic(face).or_else(|| {
            let piece = *self.tri_piece.get(t as usize)?;
            self.piece_analytic.get(piece as usize).and_then(|a| a.as_ref())
        })
    }

    /// Whether triangle `u` lies on the same piece of face `face` as triangle `t` (always, for
    /// a face with a surface of its own or without pieces).
    fn same_piece(&self, face: u32, t: u32, u: u32) -> bool {
        self.analytic(face).is_some() || self.tri_piece.get(t as usize) == self.tri_piece.get(u as usize)
    }

    /// The closest point to `p` of face `face`'s triangles: on the tessellation, within its
    /// chordal tolerance of the face, whatever kind of surface the face is.
    pub fn closest_on_face(&self, face: u32, p: P) -> Option<P> {
        self.nearest_triangle(face, p).map(|(q, _)| q)
    }

    /// The nearest triangle of face `face` to `p` and the closest point on it.
    fn nearest_triangle(&self, face: u32, p: P) -> Option<(P, u32)> {
        let accept = |t: u32| self.tri_face.get(t as usize) == Some(&face);
        let dist = |t: u32| {
            let tri = self.triangles.get(t as usize).copied().unwrap_or([0; 3]);
            let q = closest_on_triangle(p, self.pt(tri[0]), self.pt(tri[1]), self.pt(tri[2]));
            let d = sub(q, p);
            // The triangle index travels through the f64 exactly (counts are capped far below
            // 2^53).
            (dot(d, d), [q[0], q[1], q[2], f64::from(t)])
        };
        self.face_tree(face).nearest4(p, &accept, &dist).map(|r| ([r[0], r[1], r[2]], r[3] as u32))
    }

    /// The closest point on the face's triangles, the longest edge of the triangle it is on
    /// (the local scale of the tessellation) and that triangle.
    fn on_tessellation(&self, face: u32, p: P) -> Option<(P, f64, u32)> {
        let (q, t) = self.nearest_triangle(face, p)?;
        let tri = self.triangles.get(t as usize).copied().unwrap_or([0; 3]);
        let (a, b, c) = (self.pt(tri[0]), self.pt(tri[1]), self.pt(tri[2]));
        Some((q, measure::dist(a, b).max(measure::dist(b, c)).max(measure::dist(c, a)), t))
    }

    /// The B-rep face whose triangles lie nearest to `p`.
    pub fn nearest_face(&self, p: P) -> Option<u32> {
        let dist = |t: u32| {
            let tri = self.triangles.get(t as usize).copied().unwrap_or([0; 3]);
            let d = sub(closest_on_triangle(p, self.pt(tri[0]), self.pt(tri[1]), self.pt(tri[2])), p);
            (dot(d, d), [0.0, 0.0, 0.0, f64::from(t)])
        };
        let r = self.tri_tree.nearest4(p, &|_| true, &dist)?;
        // The triangle index travels through the f64 exactly (triangle counts are capped far
        // below 2^53).
        self.tri_face.get(r[3] as usize).copied()
    }

    /// The tree over `face`'s triangles (the whole boundary's for a face out of range, which
    /// the queries' filter then finds nothing in).
    fn face_tree(&self, face: u32) -> &Tree {
        self.face_trees.get(face as usize).unwrap_or(&self.tri_tree)
    }

    /// The closest point on the curve's polyline, and the length of the segment it is on.
    fn on_polyline(&self, faces: [u32; 2], p: P) -> Option<(P, f64)> {
        let key = [faces[0].min(faces[1]), faces[0].max(faces[1])];
        let accept = |s: u32| self.segments.get(s as usize).is_some_and(|(_, f)| *f == key);
        let dist = |s: u32| {
            let v = self.segments.get(s as usize).map_or([0; 2], |(v, _)| *v);
            let (a, b) = (self.pt(v[0]), self.pt(v[1]));
            let q = closest_on_segment(p, a, b);
            let d = sub(q, p);
            (dot(d, d), [q[0], q[1], q[2], measure::dist(a, b)])
        };
        self.pair_trees.get(&key).unwrap_or(&self.seg_tree).nearest4(p, &accept, &dist).map(|r| ([r[0], r[1], r[2]], r[3]))
    }
}

/// How far an exact surface's point may lie from the tessellation's point `near` (projecting
/// `p`; `len` the local triangle or segment size) and still be on the same part of the face:
/// the tessellation deviates from its surface by far less than half its elements' size, so a
/// point further away is on another part of the surface (the far side of a cylinder).
fn on_same_part(len: f64, p: P, near: P) -> f64 {
    (0.5 * len).max(2.0 * measure::dist(p, near))
}

/// How far off a face's triangles, in triangle sizes, a point of its surface may lie and still
/// be on the face, beyond the triangles' own gap to the surface (rounding only).
const PLANE_SLACK: f64 = 1e-6; // unit-factors: relative to the triangles' size

impl Tessellation {
    /// The closest point to `p` on the trimmed face `face`: the exact surface's closest point
    /// when it lies on the face (no further off the face's nearest triangle than twice that
    /// triangle's own chordal gap to the surface, which is rounding only for a plane), else the
    /// closest point of the face's triangles. Unlike [`BoundaryGeometry::project_face`] it never
    /// returns a point of the surface's extension beyond the face's boundary, whatever the
    /// distance from `p` — nor of the same surface's other faces: the pieces of one fillet split
    /// by a cut share their cylinder, and a point on one piece is off the others. On a merged
    /// face lying on no one surface, the surface is that of the piece its nearest triangle is
    /// on, trimmed to that piece.
    pub fn project_trimmed(&self, face: u32, p: P) -> Option<P> {
        let corners = |t: u32| {
            let tri = self.triangles.get(t as usize).copied().unwrap_or([0; 3]);
            (self.pt(tri[0]), self.pt(tri[1]), self.pt(tri[2]))
        };
        let (near, nearest) = self.nearest_triangle(face, p)?;
        let accept = |t: u32| self.tri_face.get(t as usize) == Some(&face) && self.same_piece(face, nearest, t);
        let Some(surface) = self.exact(face, nearest) else { return Some(self.trimmed_freeform(face, p, near, nearest)) };
        let Some(q) = surface.project(p) else { return Some(near) };
        // The nearest triangle to the surface's point, with its slack: the largest gap between
        // the triangle and the surface (at its edges' midpoints and centre: a chord's deepest
        // points), doubled, and a millionth of its size for rounding.
        let gap = |x: P| surface.project(x).map_or(0.0, |y| measure::dist(x, y));
        let dist = |t: u32| {
            let (a, b, c) = corners(t);
            let o = closest_on_triangle(q, a, b, c);
            let d = sub(o, q);
            let mid = |u: P, v: P| scale(add(u, v), 0.5);
            let deepest = [mid(a, b), mid(b, c), mid(c, a), scale(add(add(a, b), c), 1.0 / 3.0)].into_iter().map(gap).fold(0.0, f64::max);
            let size = measure::dist(a, b).max(measure::dist(b, c)).max(measure::dist(c, a));
            (dot(d, d), [o[0], o[1], o[2], 2.0 * deepest + PLANE_SLACK * size])
        };
        let r = self.face_tree(face).nearest4(q, &accept, &dist)?;
        Some(if measure::dist([r[0], r[1], r[2]], q) <= r[3] { q } else { near })
    }

    /// The outward unit normal of B-rep face `face` near `p`: the exact surface's (oriented like
    /// the nearest triangle; on a merged face, its piece's) when known, else the nearest
    /// triangle's.
    pub fn face_normal(&self, face: u32, p: P) -> Option<P> {
        if let Some(&Some(n)) = self.plane_normals.get(face as usize)
            && p.iter().all(|x| x.is_finite())
        {
            return Some(n);
        }
        let (_, t) = self.nearest_triangle(face, p)?;
        let tri = self.triangles.get(t as usize).copied().unwrap_or([0; 3]);
        outward(self.exact(face, t), tri.map(|v| self.pt(v)), p)
    }
}

/// The unit normal at `p` of `surface`, turned to the side the triangle `abc` faces; the
/// triangle's own without a surface or where that has none.
fn outward(surface: Option<&AnalyticSurface>, [a, b, c]: [P; 3], p: P) -> Option<P> {
    let flat = unit(cross(sub(b, a), sub(c, a)))?;
    match surface.and_then(|s| s.normal_at(p)) {
        Some(n) if dot(n, flat) < 0.0 => Some(scale(n, -1.0)),
        Some(n) => Some(n),
        None => Some(flat),
    }
}

impl Tessellation {
    /// [`Tessellation::project_trimmed`] on a free-form face: the exact surface's point
    /// (`near` the face's tessellation point, `nearest` its triangle) when it lies on the trimmed
    /// face, by the closed-form rule: no further from the face's nearest triangle than twice
    /// that triangle's own deepest gap to the surface (at its edges' midpoints and centre), and a
    /// millionth of its size for rounding. Else, and without an exact surface, `near`; a point
    /// refused is counted.
    fn trimmed_freeform(&self, face: u32, p: P, near: P, nearest: u32) -> P {
        let corners = |t: u32| {
            let tri = self.triangles.get(t as usize).copied().unwrap_or([0; 3]);
            (self.pt(tri[0]), self.pt(tri[1]), self.pt(tri[2]))
        };
        let size = |t: u32| {
            let (a, b, c) = corners(t);
            measure::dist(a, b).max(measure::dist(b, c)).max(measure::dist(c, a))
        };
        let Some(q) = self.freeform_point(face, p, near, on_same_part(size(nearest), p, near)) else { return near };
        let Some(s) = self.freeform.surfaces.as_ref() else { return near };
        let Some((o, t)) = self.nearest_triangle(face, q) else { return near };
        let (a, b, c) = corners(t);
        let mid = |u: P, v: P| scale(add(u, v), 0.5);
        let gap = |x: P| s.closest(face, x).map_or(0.0, |y| measure::dist(x, y));
        let deepest = [mid(a, b), mid(b, c), mid(c, a), scale(add(add(a, b), c), 1.0 / 3.0)].into_iter().map(gap).fold(0.0, f64::max);
        if measure::dist(o, q) <= 2.0 * deepest + PLANE_SLACK * size(t) {
            q
        } else {
            self.freeform.fallbacks.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            near
        }
    }
}

impl BoundaryGeometry for Tessellation {
    fn project_face(&self, face: u32, p: P) -> Option<P> {
        let (near, scale_len, t) = self.on_tessellation(face, p)?;
        // The exact surface's closest point, kept when it is near the tessellation's
        // ([`on_same_part`]); a free-form face's from the kernel, by the same rule.
        let tol = on_same_part(scale_len, p, near);
        match self.exact(face, t) {
            Some(s) => {
                let q = s.project(p)?;
                Some(if measure::dist(q, near) <= tol { q } else { near })
            }
            None => Some(self.freeform_point(face, p, near, tol).unwrap_or(near)),
        }
    }

    fn project_curve(&self, faces: [u32; 2], p: P) -> Option<P> {
        let (near, seg_len) = self.on_polyline(faces, p)?;
        self.onto_curve(faces, p, near, seg_len)
    }
}

impl Tessellation {
    /// The exact point near `p` of the curve between faces `faces`, `near` its polyline's closest
    /// point on a segment `seg_len` long; `near` itself where no exact point is found.
    fn onto_curve(&self, faces: [u32; 2], p: P, near: P, seg_len: f64) -> Option<P> {
        let tol = on_same_part(seg_len, p, near);
        let (Some(a), Some(b)) = (self.analytic(faces[0]), self.analytic(faces[1])) else {
            return Some(self.freeform_curve(faces, p, near, tol).unwrap_or(near));
        };
        // The exact point is found from `p` itself, so a point already on the curve stays where
        // it is (starting from the polyline instead slides it along the curve towards the
        // polyline's vertices a little on every call, #674); from the polyline's point when that
        // one strays.
        let near_enough = |q: Option<P>| q.filter(|q| measure::dist(*q, near) <= tol);
        let exact = |from: &dyn Fn(P) -> Option<P>| Some(near_enough(from(p)).or_else(|| near_enough(from(near))).unwrap_or(near));
        // A crease of the tessellation inside one face whose exact surface is known (a tube
        // tessellated with few facets round it): the point belongs on that surface.
        if faces[0] == faces[1] {
            return exact(&|x| a.project(x));
        }
        // Faces meeting tangentially (a blend's edge) define their curve badly: alternating
        // projections crawl along it. Where one is a fillet's tube the curve is where the
        // rolling ball touches the other face (#674); otherwise the polyline lies on both faces
        // to the tessellation's accuracy and is kept.
        let (Some(na), Some(nb)) = (a.normal_at(near), b.normal_at(near)) else { return Some(near) };
        if norm(cross(na, nb)) < TRANSVERSAL_SIN {
            return exact(&|x| tangent_contact(a, b, x).or_else(|| tangent_contact(b, a, x)));
        }
        exact(&|x| intersection(a, b, x))
    }
}

impl Tessellation {
    /// The point of the feature curve between faces `faces` near `p` (`near` its polyline's
    /// point), where one face or both have only a free-form exact surface: the two faces' exact
    /// surfaces meet there, found by alternating projections when they cross transversally (their
    /// normals, the tessellation's for a free-form face, at least 10° apart). Where they meet
    /// tangentially (a face split along a cut, a smooth join) the curve lies on both, and the
    /// point goes onto the first one's exact surface. The answer is kept within `tol` of `near`;
    /// a miss is counted. `None` then, and where a face has no exact surface (counted with the
    /// faces left on their tessellation).
    fn freeform_curve(&self, faces: [u32; 2], p: P, near: P, tol: f64) -> Option<P> {
        let s = self.freeform.surfaces.as_ref()?;
        let onto = |f: u32| -> Option<Box<dyn Fn(P) -> Option<P> + '_>> {
            match self.analytic(f) {
                Some(a) => Some(Box::new(move |x| a.project(x))),
                None if s.has(f) => Some(Box::new(move |x| s.closest(f, x))),
                None => None,
            }
        };
        let (pa, pb) = (onto(faces[0])?, onto(faces[1])?);
        let normal = |f: u32| self.analytic(f).and_then(|a| a.normal_at(near)).or_else(|| self.face_normal(f, near));
        let one_surface = faces[0] == faces[1] || norm(cross(normal(faces[0])?, normal(faces[1])?)) < TRANSVERSAL_SIN;
        // From `p`, then from the polyline's point when that answer strays; a search that does
        // not converge is not repeated (each step is a kernel search).
        let near_enough = |q: P| measure::dist(q, near) <= tol;
        // Two faces tangent here fix no line between them: only the cut's own point is corrected, as projecting
        // the displaced one would take it off the cut along the surface.
        let tangential = one_surface && faces[0] != faces[1];
        let attempt = |from: P| if one_surface { pa(if tangential { near } else { from }) } else { meet(&*pa, &*pb, from, true) };
        let found = match attempt(p) {
            Some(q) if near_enough(q) => Some(q),
            Some(_) => attempt(near).filter(|q| near_enough(*q)),
            None => None,
        };
        if found.is_none() {
            self.freeform.fallbacks.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
        found
    }
}

/// The point where the transversal surfaces `a` and `b` meet near `p`, by alternating
/// projections; `None` unless both agree there.
fn intersection(a: &AnalyticSurface, b: &AnalyticSurface, p: P) -> Option<P> {
    meet(&|x| a.project(x), &|x| b.project(x), p, false)
}

/// Most alternating projections of [`meet`].
const MEET_STEPS: usize = 40;

/// The point where two transversal surfaces, given by their closest-point maps `a` and `b`,
/// meet near `p`, by alternating projections (von Neumann); `None` unless both agree there.
///
/// With `give_up` (a free-form face's curve, where every step is a kernel search) the search
/// also stops once it cannot finish: alternating projections converge linearly (Kayalar and
/// Weinert, Math. Control Signals Systems 1, 1988), so a step `s` shrinking by the ratio `r` of
/// the last two reaches about `s·rⁿ` after the `n` steps left, and the search ends when that is
/// still above the stop (or the steps stop shrinking). Faces meeting at 10°, the
/// [`TRANSVERSAL_SIN`] limit, shrink a step by cos² 10° ≈ 0.97 each time and can take a few
/// hundred steps; those that cannot finish within [`MEET_STEPS`] are counted, not hidden.
fn meet(a: &dyn Fn(P) -> Option<P>, b: &dyn Fn(P) -> Option<P>, p: P, give_up: bool) -> Option<P> {
    let mut q = p;
    let mut last = f64::INFINITY;
    for k in 0..MEET_STEPS {
        let qb = b(a(q)?)?;
        let step = measure::dist(qb, q);
        q = qb;
        let stop = 1e-13 * (1.0 + norm(q));
        if step <= stop {
            break;
        }
        if give_up && last.is_finite() {
            let ratio = step / last;
            if !(ratio < 1.0) {
                return None;
            }
            // The step after the steps left, at this ratio (by repeated products: no `powi`,
            // whose rounding may differ between platforms).
            let reach = (k + 1..MEET_STEPS).fold(step, |s, _| s * ratio);
            if reach > stop {
                return None;
            }
        }
        last = step;
    }
    let gap = measure::dist(a(q)?, q);
    (gap <= ROUND_OFF * (1.0 + norm(q))).then_some(q)
}

impl Tessellation {
    /// Move a point of face `face` by the displacement `d` and keep it on the face: through the
    /// face's own parameters ([`AnalyticSurface::slide`]) when its exact surface is known and the
    /// result stays near the face's triangles (not on another part of the surface), else by
    /// projecting `p + d` onto the face's triangles (free-form faces: accurate to the
    /// tessellation's chordal tolerance, as [`BoundaryGeometry::project_face`]).
    pub fn slide_face(&self, face: u32, p: P, d: P) -> Option<P> {
        let target = add(p, d);
        let (near, scale_len, t) = self.on_tessellation(face, target)?;
        if let Some(q) = self.exact(face, t).and_then(|s| s.slide(p, d)) {
            let tol = on_same_part(scale_len, target, near);
            if measure::dist(q, near) <= tol {
                return Some(q);
            }
        }
        self.project_face(face, target)
    }

    /// Move a point of the feature curve between faces `faces` by `d` and keep it on the curve
    /// (the curve's closest point to `p + d`: the move along the curve's parameter).
    pub fn slide_curve(&self, faces: [u32; 2], p: P, d: P) -> Option<P> {
        self.project_curve(faces, add(p, d))
    }

    /// Move a point of B-rep edge `edge` ([`Tessellation::with_edges`]) by `d` and keep it on the
    /// edge: the edge's closest point to `p + d`, on the exact curve where two faces' exact
    /// surfaces cross, else on the polyline (and the face's exact surface when known). `None` past
    /// an end of an open edge: the point would leave the edge or fall on its vertex. A zero `d` keeps `p` as it is.
    pub fn slide_edge(&self, edge: u32, p: P, d: P) -> Option<P> {
        let e = self.edges.get(edge as usize)?;
        if d == [0.0; 3] {
            return Some(p);
        }
        let target = add(p, d);
        let mut best: Option<(f64, P, [P; 2])> = None;
        for w in e.points.windows(2) {
            let &[a, b] = w else { continue };
            let q = closest_on_segment(target, a, b);
            let off = measure::dist(q, target);
            if best.is_none_or(|(least, _, _)| off < least) {
                best = Some((off, q, [a, b]));
            }
        }
        let (_, near, [a, b]) = best?;
        let len = measure::dist(a, b);
        let (first, last) = (*e.points.first()?, *e.points.last()?);
        let same = |x: P, y: P| measure::dist(x, y) <= PLANE_SLACK * len;
        let open = !same(first, last);
        if open && (same(near, first) || same(near, last)) {
            return None;
        }
        // The exact curve's point can lie past an end its chord's point is short of.
        let past = |q: P| {
            let along = |end: P, inside: P| dot(sub(q, end), sub(inside, end)) <= PLANE_SLACK * len * len;
            open && ((a == first && along(a, b)) || (b == last && along(b, a)))
        };
        if e.faces[0] == e.faces[1] {
            // Off the edge the surface goes on: only the polyline's own point may be corrected.
            let on = match self.analytic(e.faces[0]) {
                Some(s) => s.project(near).filter(|q| measure::dist(*q, near) <= 0.5 * len),
                None => self.freeform_point(e.faces[0], near, near, 0.5 * len),
            };
            return Some(on.unwrap_or(near)).filter(|q| !past(*q));
        }
        self.onto_curve(e.faces, target, near, len).filter(|q| !past(*q))
    }
}

impl Tessellation {
    /// The local thickness at each vertex: the distance to the nearest triangle facing it from
    /// across the solid (a triangle that does not touch the vertex and whose outward normal
    /// points back against the vertex's, by more than 120°). Infinite where nothing faces it.
    /// Thin walls are this thick; elements larger than it would have to be flat.
    pub fn thickness(&self) -> Vec<f64> {
        let n = self.points.len();
        let mut normal = vec![[0.0; 3]; n];
        let tri_normal: Vec<P> = self
            .triangles
            .iter()
            .map(|t| {
                let (a, b, c) = (self.pt(t[0]), self.pt(t[1]), self.pt(t[2]));
                cross(sub(b, a), sub(c, a))
            })
            .collect();
        for (t, m) in self.triangles.iter().zip(&tri_normal) {
            for &v in t {
                if let Some(x) = normal.get_mut(v as usize) {
                    *x = add(*x, *m);
                }
            }
        }
        (0..n as u32)
            .map(|v| {
                let p = self.pt(v);
                let Some(nv) = normal.get(v as usize).and_then(|m| unit(*m)) else { return f64::INFINITY };
                let accept = |t: u32| {
                    let Some(tri) = self.triangles.get(t as usize) else { return false };
                    !tri.contains(&v) && tri_normal.get(t as usize).and_then(|m| unit(*m)).is_some_and(|m| dot(m, nv) < -0.5)
                };
                let dist = |t: u32| {
                    let tri = self.triangles.get(t as usize).copied().unwrap_or([0; 3]);
                    let q = closest_on_triangle(p, self.pt(tri[0]), self.pt(tri[1]), self.pt(tri[2]));
                    let d = sub(q, p);
                    (dot(d, d), [q[0], q[1], q[2], 0.0])
                };
                // Only what lies behind the surface (inside the solid) counts.
                self.tri_tree.nearest4(p, &accept, &dist).map_or(f64::INFINITY, |r| {
                    let q = [r[0], r[1], r[2]];
                    if dot(sub(q, p), nv) < 0.0 { measure::dist(q, p) } else { f64::INFINITY }
                })
            })
            .collect()
    }
}

/// The curvature of the boundary, sampled at its vertices: for each edge inside one B-rep face,
/// the turn of the normal between its two triangles over the distance between their centroids
/// (a discrete estimate of the normal curvature across the edge), or the exact surface's radius.
/// Returns the smallest radius of curvature at each surface vertex (infinite where flat).
pub fn curvature_radii(surface: &BoundarySurface, geometry: &Tessellation) -> Vec<f64> {
    let pts = surface.points();
    let tris = surface.triangles();
    let faces = surface.tri_face();
    let mut radius = vec![f64::INFINITY; pts.len()];
    let pt = |v: u32| pts.get(v as usize).copied().unwrap_or([0.0; 3]);
    let centroid = |t: &[u32; 3]| scale(add(add(pt(t[0]), pt(t[1])), pt(t[2])), 1.0 / 3.0);
    for (i, (t, nb)) in tris.iter().zip(surface.neighbors()).enumerate() {
        let face = faces.get(i).copied().unwrap_or(u32::MAX);
        if let Some(s) = geometry.analytic(face) {
            for &v in t {
                if let Some(r) = radius.get_mut(v as usize) {
                    *r = r.min(s.radius_at(pt(v)));
                }
            }
            continue;
        }
        let n = measure::triangle_normal(pt(t[0]), pt(t[1]), pt(t[2]));
        for (e, &j) in nb.iter().enumerate() {
            let Some(u) = tris.get(j as usize) else { continue };
            if j as usize <= i || faces.get(j as usize) != Some(&face) {
                continue;
            }
            let m = measure::triangle_normal(pt(u[0]), pt(u[1]), pt(u[2]));
            // The chord between the unit normals: the turn angle to second order, and only
            // correctly rounded operations (the same on every platform).
            let turn = norm(sub(n, m));
            let d = measure::dist(centroid(t), centroid(u));
            if !(turn > MIN_TURN) || !(d > 0.0) {
                continue;
            }
            let r = d / turn;
            for v in [t[e], t[(e + 1) % 3]] {
                if let Some(x) = radius.get_mut(v as usize) {
                    *x = x.min(r);
                }
            }
        }
    }
    radius
}

/// A size field from a global size and the boundary's curvature, graded: the size at `x` is
/// about `min(global, min_i (h_i + g |x − x_i|))` over curvature samples `h_i = θ r_i` (θ radians
/// per element along a curve of radius `r_i`), stored on a background grid relaxed by fast
/// sweeping and interpolated trilinearly.
///
/// An approximation of that field, not the field itself: the sweep measures distances along
/// the grid's axes, so off the axes through a seed the size grows faster than `g` per unit of
/// Euclidean length (by up to √2 in a coordinate plane and √3 along a cube diagonal), and
/// trilinear interpolation smooths the seeds' values over a cell. The exact field, without a
/// grid, is [`crate::size::RegionSize`].
#[derive(Debug, Clone)]
pub struct GradedSize {
    global: f64,
    lo: P,
    cell: f64,
    dims: [usize; 3],
    values: Vec<f64>,
}

/// The most nodes of the background grid.
pub const MAX_GRID_NODES: usize = 1 << 21;
/// The most grids [`GradedSize`] relaxes besides the first for local sizes with a growth rate of
/// their own ([`LocalSize::growth`]), one per rate.
pub const MAX_RATES: usize = 8;

/// The background grid of a [`GradedSize`]: its lowest node, its spacing and its node counts.
struct Grid {
    lo: P,
    cell: f64,
    dims: [usize; 3],
}

impl Grid {
    fn idx(&self, i: usize, j: usize, k: usize) -> usize {
        (k * self.dims[1] + j) * self.dims[0] + i
    }

    fn node(&self, i: usize, j: usize, k: usize) -> P {
        [self.lo[0] + i as f64 * self.cell, self.lo[1] + j as f64 * self.cell, self.lo[2] + k as f64 * self.cell]
    }

    /// Seed each sample's cell corners: the sample's size plus `g` times the distance to it.
    fn seed_samples(&self, values: &mut [f64], samples: &[(P, f64)], g: f64) {
        let dims = self.dims;
        for &(x, h) in samples {
            if !(h > 0.0 && h.is_finite()) {
                continue;
            }
            let c = [0, 1, 2].map(|k| ((x[k] - self.lo[k]) / self.cell).floor().max(0.0) as usize);
            for dk in 0..2 {
                for dj in 0..2 {
                    for di in 0..2 {
                        let (i, j, k) = (c[0] + di, c[1] + dj, c[2] + dk);
                        if i >= dims[0] || j >= dims[1] || k >= dims[2] {
                            continue;
                        }
                        let v = h + g * measure::dist(self.node(i, j, k), x);
                        if let Some(s) = values.get_mut(self.idx(i, j, k)) {
                            *s = s.min(v);
                        }
                    }
                }
            }
        }
    }

    /// Seed the grid nodes within a cell of each local region (boxes and balls: inside too) at
    /// the local size plus `g` times the distance. A region (or part of one) outside the grid
    /// seeds the grid's boundary nodes nearest it, at their true distance, so its refinement
    /// still reaches the grid. Local sizes not below `global` change nothing.
    fn seed_locals(&self, values: &mut [f64], locals: &[&LocalSize], g: f64, global: f64) {
        let (lo, cell, dims) = (self.lo, self.cell, self.dims);
        let reach = cell * 3f64.sqrt();
        // The nodes within `reach` of [a, b] along axis k, and whether [a, b] lies beyond
        // `reach` outside the grid along it: then the grid's nearest layer of nodes.
        let range = |a: f64, b: f64, k: usize| -> (usize, usize, bool) {
            let top = (dims[k] - 1) as f64;
            let first = ((a - reach - lo[k]) / cell).ceil();
            let last = ((b + reach - lo[k]) / cell).floor();
            let outside = first > top || last < 0.0;
            let (first, last) = (first.clamp(0.0, top), last.clamp(0.0, top));
            if first.is_finite() && last.is_finite() && first <= last { (first as usize, last as usize, outside) } else { (1, 0, false) }
        };
        let mut seed_near = |a: P, b: P, h: f64, distance: &dyn Fn(P) -> f64| {
            let r = [0, 1, 2].map(|k| range(a[k], b[k], k));
            let outside = r.iter().any(|x| x.2);
            // A region outside the grid only geometrically (a large ball beside a corner, its
            // bounds across the grid) has no node within `reach`: then a second pass seeds every
            // node in range, as the boundary layer of one outside by its bounds.
            let mut near = false;
            for all in [outside, true] {
                for k in r[2].0..=r[2].1 {
                    for j in r[1].0..=r[1].1 {
                        for i in r[0].0..=r[0].1 {
                            let d = distance(self.node(i, j, k));
                            near |= d <= reach;
                            // Any node may take h + g d at its true distance d (never finer
                            // than asked); a region outside the grid seeds the nodes nearest it
                            // whatever the distance, so its refinement reaches the grid.
                            if (d <= reach || all)
                                && let Some(s) = values.get_mut(self.idx(i, j, k))
                            {
                                *s = s.min(h + g * d);
                            }
                        }
                    }
                }
                if near || all {
                    break;
                }
            }
        };
        for l in locals {
            if !(l.size > 0.0 && l.size.is_finite() && l.size < global) {
                continue;
            }
            match &l.region {
                Region::Triangles(tris) => {
                    for t in tris {
                        let a = [0, 1, 2].map(|k| t[0][k].min(t[1][k]).min(t[2][k]));
                        let b = [0, 1, 2].map(|k| t[0][k].max(t[1][k]).max(t[2][k]));
                        seed_near(a, b, l.size, &|p| measure::dist(p, closest_on_triangle(p, t[0], t[1], t[2])));
                    }
                }
                region => {
                    let (a, b) = region.bounds();
                    seed_near(a, b, l.size, &|p| region.distance(p));
                }
            }
        }
    }

    /// Fast sweeping: eight sweep orders, each relaxing against the three axis neighbours behind
    /// the sweep direction (and diagonals through them over passes), so the values grow by at
    /// most `g` per unit length along the grid's axes. Off the axes the path through axis
    /// neighbours is longer than the straight line, so the values there are larger than
    /// `h + g d` with `d` the Euclidean distance (up to √3 times the growth, along a diagonal):
    /// never finer than asked, but coarser than the exact field off the axes.
    fn sweep(&self, values: &mut [f64], g: f64, global: f64) {
        if !(g > 0.0) {
            return;
        }
        let dims = self.dims;
        let step = g * self.cell;
        for _ in 0..2 {
            for dir in 0..8 {
                let rev = [dir & 1 != 0, dir & 2 != 0, dir & 4 != 0];
                for kk in 0..dims[2] {
                    let k = if rev[2] { dims[2] - 1 - kk } else { kk };
                    for jj in 0..dims[1] {
                        let j = if rev[1] { dims[1] - 1 - jj } else { jj };
                        for ii in 0..dims[0] {
                            let i = if rev[0] { dims[0] - 1 - ii } else { ii };
                            let mut best = values.get(self.idx(i, j, k)).copied().unwrap_or(global);
                            let back =
                                |x: usize, r: bool, n: usize| -> Option<usize> { if r { (x + 1 < n).then_some(x + 1) } else { x.checked_sub(1) } };
                            if let Some(pi) = back(i, rev[0], dims[0]) {
                                best = best.min(values.get(self.idx(pi, j, k)).copied().unwrap_or(global) + step);
                            }
                            if let Some(pj) = back(j, rev[1], dims[1]) {
                                best = best.min(values.get(self.idx(i, pj, k)).copied().unwrap_or(global) + step);
                            }
                            if let Some(pk) = back(k, rev[2], dims[2]) {
                                best = best.min(values.get(self.idx(i, j, pk)).copied().unwrap_or(global) + step);
                            }
                            if let Some(s) = values.get_mut(self.idx(i, j, k)) {
                                *s = best;
                            }
                        }
                    }
                }
            }
        }
    }
}

impl GradedSize {
    /// `samples`: points with their local size. `grading`: the largest change of size per unit
    /// length.
    ///
    /// `locals`: regions with their size ([`crate::size::LocalSize`]), seeded at every grid node
    /// within a cell of the region (boxes and balls: inside too) at the local size plus the
    /// grading times the distance, then graded with the rest. A local size with a growth rate of
    /// its own grows at it: those are graded on grids of their own rates ([`MAX_RATES`] at most)
    /// and the field is the smallest of the grids.
    pub fn new(global: f64, samples: &[(P, f64)], locals: &[LocalSize], lo: P, hi: P, grading: f64) -> GradedSize {
        let diag = measure::dist(lo, hi).max(f64::MIN_POSITIVE);
        let finest = samples.iter().map(|s| s.1).chain(locals.iter().map(|l| l.size)).filter(|h| *h > 0.0).fold(global, f64::min).max(diag * 1e-4);
        let mut cell = finest.max(diag / 64.0) * 0.5;
        let dims_for = |c: f64| [0, 1, 2].map(|k| (((hi[k] - lo[k]) / c).ceil().max(1.0) as usize) + 2);
        let mut dims = dims_for(cell);
        while dims.iter().product::<usize>() > MAX_GRID_NODES {
            cell *= 1.25;
            dims = dims_for(cell);
        }
        let lo = [lo[0] - cell, lo[1] - cell, lo[2] - cell];
        let grid = Grid { lo, cell, dims };
        let n = dims.iter().product::<usize>();
        let g = grading.max(0.0);
        // The samples and the controls at the field's rate on one grid; each control with a rate
        // of its own on a grid of its rate's; the field the smallest of them (Persson 2006: a
        // minimum of fields of slope at most g_c has slope at most max g_c).
        let mut values = vec![global; n];
        grid.seed_samples(&mut values, samples, g);
        let rate = |l: &LocalSize| l.growth.filter(|r| *r > 0.0 && r.is_finite()).unwrap_or(g);
        let own: Vec<&LocalSize> = locals.iter().filter(|l| rate(l) == g).collect();
        grid.seed_locals(&mut values, &own, g, global);
        grid.sweep(&mut values, g, global);
        // Only the controls that refine take a grid (seed_locals skips the others).
        let refines = |l: &&LocalSize| l.size > 0.0 && l.size.is_finite() && l.size < global;
        let mut rates: Vec<f64> = locals.iter().filter(refines).map(rate).filter(|r| *r != g).collect();
        rates.sort_by(f64::total_cmp);
        rates.dedup();
        // At most MAX_RATES grids more: past that, neighbouring rates share the grid of the
        // smallest of them, which grades no faster than any of them asks.
        let per = rates.len().div_ceil(MAX_RATES).max(1);
        for group in rates.chunks(per) {
            let (Some(&first), Some(&last)) = (group.first(), group.last()) else { continue };
            // Not the controls at the field's rate, between two of these though it may be: they
            // grow at it, on the first grid.
            let these: Vec<&LocalSize> = locals.iter().filter(refines).filter(|l| rate(l) != g && (first..=last).contains(&rate(l))).collect();
            let mut layer = vec![global; n];
            grid.seed_locals(&mut layer, &these, first, global);
            grid.sweep(&mut layer, first, global);
            for (v, l) in values.iter_mut().zip(&layer) {
                *v = v.min(*l);
            }
        }
        GradedSize { global, lo, cell, dims, values }
    }

    fn at(&self, i: usize, j: usize, k: usize) -> f64 {
        let i = i.min(self.dims[0] - 1);
        let j = j.min(self.dims[1] - 1);
        let k = k.min(self.dims[2] - 1);
        self.values.get((k * self.dims[1] + j) * self.dims[0] + i).copied().unwrap_or(self.global)
    }
}

impl SizeField for GradedSize {
    fn size(&self, p: [f64; 3]) -> f64 {
        let f = [0, 1, 2].map(|k| ((p[k] - self.lo[k]) / self.cell).clamp(0.0, (self.dims[k] - 1) as f64));
        if f.iter().any(|x| !x.is_finite()) {
            return self.global;
        }
        let c = f.map(|x| (x.floor() as usize).min(usize::MAX - 1));
        let t = [f[0] - c[0] as f64, f[1] - c[1] as f64, f[2] - c[2] as f64];
        let mut h = 0.0;
        for dk in 0..2 {
            for dj in 0..2 {
                for di in 0..2 {
                    let w = (if di == 1 { t[0] } else { 1.0 - t[0] })
                        * (if dj == 1 { t[1] } else { 1.0 - t[1] })
                        * (if dk == 1 { t[2] } else { 1.0 - t[2] });
                    h += w * self.at(c[0] + di, c[1] + dj, c[2] + dk);
                }
            }
        }
        if h > 0.0 && h.is_finite() { h.min(self.global) } else { self.global }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn analytic_projections() {
        let cyl = AnalyticSurface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 2.0], radius: 3.0 };
        let q = cyl.project([1.0, 1.0, 5.0]).unwrap();
        assert!((norm([q[0], q[1], 0.0]) - 3.0).abs() < 1e-12 && (q[2] - 5.0).abs() < 1e-12);
        let s = AnalyticSurface::Sphere { center: [1.0, 0.0, 0.0], radius: 2.0 };
        assert!((measure::dist(s.project([5.0, 0.0, 0.0]).unwrap(), [3.0, 0.0, 0.0])) < 1e-12);
        let pl = AnalyticSurface::Plane { normal: [0.0, 0.0, 1.0], point: [0.0, 0.0, 2.0] };
        assert_eq!(pl.project([1.0, 2.0, 7.0]), Some([1.0, 2.0, 2.0]));
        let t = AnalyticSurface::Torus { center: [0.0; 3], axis: [0.0, 0.0, 1.0], major: 5.0, minor: 1.0 };
        let q = t.project([7.0, 0.0, 0.0]).unwrap();
        assert!(measure::dist(q, [6.0, 0.0, 0.0]) < 1e-12);
        let cone = AnalyticSurface::Cone { apex: [0.0; 3], axis: [0.0, 0.0, 1.0], half_angle: std::f64::consts::FRAC_PI_4 };
        let q = cone.project([2.0, 0.0, 0.0]).unwrap();
        assert!((q[0] - q[2]).abs() < 1e-12 && (q[0] - 1.0).abs() < 1e-12, "{q:?}");
        assert!(cyl.project([0.0, 0.0, 1.0]).is_none());
        for x in [-3.0, -1.0, 0.0, 0.3, 1.5, 3.1] {
            let (s, c) = sin_cos(x);
            assert!((s - f64::sin(x)).abs() < 1e-15 && (c - f64::cos(x)).abs() < 1e-15, "{x}");
        }
    }

    /// A planar face's normal is its plane's, on the side its triangles face, wherever it is
    /// asked for; triangles that disagree leave it to the nearest one.
    #[test]
    fn a_planar_face_has_one_normal() {
        let points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
        let plane = AnalyticSurface::Plane { normal: [0.0, 0.0, 2.0], point: [0.0; 3] };
        let of = |triangles: Vec<[u32; 3]>| Tessellation::of_faces(points.clone(), triangles, vec![0, 0], vec![Some(plane)]);
        let (low, high) = ([0.9, 0.1, 0.0], [0.1, 0.9, 5.0]);
        let up = of(vec![[0, 1, 2], [0, 2, 3]]);
        let down = of(vec![[0, 2, 1], [0, 3, 2]]);
        let mixed = of(vec![[0, 1, 2], [0, 3, 2]]);
        assert!(up.plane_normals[0].is_some() && down.plane_normals[0].is_some() && mixed.plane_normals[0].is_none());
        for p in [low, high] {
            assert_eq!(up.face_normal(0, p), Some([0.0, 0.0, 1.0]));
            assert_eq!(down.face_normal(0, p), Some([0.0, 0.0, -1.0]));
            assert_eq!(up.face_normal(1, p), None);
        }
        assert_eq!(mixed.face_normal(0, low), Some([0.0, 0.0, 1.0]));
        assert_eq!(mixed.face_normal(0, high), Some([0.0, 0.0, -1.0]));
    }

    /// A free-form face's exact surface: a sphere of radius 2 about the origin, standing in for
    /// the kernel's answer, or an answer far off the face.
    struct Ball {
        far: bool,
    }

    impl ExactFaceSurfaces for Ball {
        fn has(&self, face: u32) -> bool {
            face == 0
        }

        fn closest(&self, _face: u32, p: P) -> Option<P> {
            if self.far { Some([0.0, 0.0, -2.0]) } else { unit(p).map(|u| scale(u, 2.0)) }
        }
    }

    /// A free-form face's points go onto its exact surface when the answer lies near the face's
    /// triangles; an answer far from them (another part of the surface, beyond the trims) is
    /// refused, the tessellation's point kept, and the miss counted (#1346 review). A face with
    /// no exact surface keeps to its triangles uncounted.
    #[test]
    fn free_form_faces_project_onto_their_exact_surface() {
        // One flat triangle near the top of the ball (face 0), one beside it (face 1).
        let points = vec![[-0.5, -0.5, 1.9], [0.5, -0.5, 1.9], [0.0, 0.6, 1.9], [0.5, 0.6, 1.9]];
        let triangles = vec![[0, 1, 2], [1, 3, 2]];
        let target = |far: bool| {
            Tessellation::of_faces(points.clone(), triangles.clone(), vec![0, 1], Vec::new())
                .with_exact_faces(Some(std::sync::Arc::new(Ball { far })))
        };
        let near = target(false);
        let q = near.project_face(0, [0.0, 0.0, 1.95]).unwrap();
        assert!(measure::dist(q, [0.0, 0.0, 2.0]) < 1e-12, "{q:?}");
        assert_eq!(near.exact_fallbacks(), 0);
        let on_flat = near.project_face(1, [0.4, 0.4, 1.95]).unwrap();
        assert!((on_flat[2] - 1.9).abs() < 1e-12 && near.exact_fallbacks() == 0, "{on_flat:?}");
        let far = target(true);
        let q = far.project_face(0, [0.0, 0.0, 1.95]).unwrap();
        assert!((q[2] - 1.9).abs() < 1e-12, "the tessellation's point: {q:?}");
        assert_eq!(far.exact_fallbacks(), 1);
        let q = far.project_trimmed(0, [0.0, 0.0, 1.95]).unwrap();
        assert!((q[2] - 1.9).abs() < 1e-12 && far.exact_fallbacks() == 2, "{q:?}");
        // Beyond the face's trims (past its triangles' edge) the exact surface's point is not on
        // the trimmed face: `project_trimmed` keeps the triangles' point and counts it.
        let q = near.project_trimmed(0, [1.0, 0.0, 1.9]).unwrap();
        assert!((q[2] - 1.9).abs() < 1e-12 && near.exact_fallbacks() == 1, "{q:?}");
        let inside = near.project_trimmed(0, [0.0, 0.0, 1.95]).unwrap();
        assert!(measure::dist(inside, [0.0, 0.0, 2.0]) < 1e-12 && near.exact_fallbacks() == 1, "{inside:?}");
    }

    /// The plane z = 0 as the exact surface of both faces.
    struct Flat;

    impl ExactFaceSurfaces for Flat {
        fn has(&self, _face: u32) -> bool {
            true
        }

        fn closest(&self, _face: u32, p: P) -> Option<P> {
            Some([p[0], p[1], 0.0])
        }
    }

    /// Two free-form faces that are tangent where they meet (one face split along a cut) fix no line between them: a
    /// point moved off the cut along their surface comes back to the cut, not to the surface beneath it.
    #[test]
    fn a_point_on_the_cut_of_a_free_form_face_stays_on_it() {
        // Two squares either side of the cut x = 0, a little above their exact plane.
        let z = 1e-3;
        let points = vec![[-1.0, 0.0, z], [0.0, 0.0, z], [1.0, 0.0, z], [1.0, 1.0, z], [0.0, 1.0, z], [-1.0, 1.0, z]];
        let t = Tessellation::of_faces(points, vec![[0, 1, 4], [0, 4, 5], [1, 2, 3], [1, 3, 4]], vec![0, 0, 1, 1], Vec::new())
            .with_exact_faces(Some(std::sync::Arc::new(Flat)));
        let q = t.onto_curve([0, 1], [0.1, 0.4, z], [0.0, 0.4, z], 1.0).unwrap();
        assert!(measure::dist(q, [0.0, 0.4, 0.0]) < 1e-12, "{q:?}");
        assert_eq!(t.exact_fallbacks(), 0);
    }

    #[test]
    fn closest_points() {
        let (a, b, c) = ([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        assert!(measure::dist(closest_on_triangle([0.2, 0.2, 3.0], a, b, c), [0.2, 0.2, 0.0]) < 1e-15);
        assert_eq!(closest_on_triangle([-1.0, -1.0, 0.0], a, b, c), a);
        let q = closest_on_triangle([1.0, 1.0, 0.0], a, b, c);
        assert!(measure::dist(q, [0.5, 0.5, 0.0]) < 1e-15);
        assert_eq!(closest_on_segment([0.5, 2.0, 0.0], a, b), [0.5, 0.0, 0.0]);
    }

    #[test]
    fn graded_size_takes_local_regions() {
        let boxed = LocalSize { region: Region::Box { lo: [8.0; 3], hi: [12.0; 3] }, size: 2.0, growth: None };
        let face = LocalSize { region: Region::Triangles(vec![[[0.0, 0.0, 20.0], [20.0, 0.0, 20.0], [0.0, 20.0, 20.0]]]), size: 1.0, growth: None };
        let f = GradedSize::new(8.0, &[], &[boxed, face], [0.0; 3], [20.0, 20.0, 20.0], 0.5);
        let inside = f.size([10.0, 10.0, 10.0]);
        assert!((inside - 2.0).abs() < 0.3, "{inside}");
        let on_face = f.size([5.0, 5.0, 20.0]);
        assert!((on_face - 1.0).abs() < 0.3, "{on_face}");
        // Four units off the box: about 2 + 0.5 × 4.
        let off = f.size([10.0, 10.0, 4.0]);
        assert!((off - 4.0).abs() < 0.6, "{off}");
        assert_eq!(f.size([20.0, 20.0, 0.0]), 8.0);
    }

    /// Local sizes with rates of their own grow at them, on the same field as the samples and the
    /// local sizes at the field's rate (#1595).
    #[test]
    fn graded_size_takes_each_local_sizes_own_rate() {
        let at = |lo: f64, growth: Option<f64>| LocalSize { region: Region::Box { lo: [lo, 4.0, 4.0], hi: [lo + 2.0, 6.0, 6.0] }, size: 1.0, growth };
        let field = |slow: Option<f64>| GradedSize::new(10.0, &[], &[at(0.0, slow), at(38.0, None)], [0.0; 3], [40.0, 10.0, 10.0], 0.5);
        let f = field(Some(0.1));
        // Six units off the slow box: 1 + 0.1 × 6; four off the other: 1 + 0.5 × 4.
        let slow = f.size([8.0, 5.0, 5.0]);
        assert!((slow - 1.6).abs() < 0.3, "{slow}");
        let fast = f.size([34.0, 5.0, 5.0]);
        assert!((fast - 3.0).abs() < 0.3, "{fast}");
        // At the field's rate the slow box's surroundings are coarser.
        let plain = field(None).size([8.0, 5.0, 5.0]);
        assert!((plain - 4.0).abs() < 0.3, "{plain}");
        // A rate of its own equal to the field's is the field's.
        assert_eq!(field(Some(0.5)).size([8.0, 5.0, 5.0]), plain);
    }

    /// A box outside the grid whose refinement reaches the body still refines it, at its own
    /// rate and at the field's (the grid's boundary nodes nearest it are seeded at their true
    /// distance).
    #[test]
    fn graded_size_takes_local_regions_outside_the_grid() {
        let outside = |growth: Option<f64>| LocalSize { region: Region::Box { lo: [-30.0, 0.0, 0.0], hi: [-25.0, 20.0, 20.0] }, size: 1.0, growth };
        let f = GradedSize::new(10.0, &[], &[outside(Some(0.05))], [0.0; 3], [20.0; 3], 0.5);
        // 25 units from the box at 0.05: about 1 + 0.05 × 25 = 2.25.
        let near = f.size([0.0, 10.0, 10.0]);
        assert!((near - 2.25).abs() < 0.3, "{near}");
        // 5 units off at the field's 0.5: about 1 + 0.5 × 5 = 3.5.
        let close = LocalSize { region: Region::Box { lo: [-6.0, 0.0, 0.0], hi: [-5.0, 20.0, 20.0] }, ..outside(None) };
        let f = GradedSize::new(10.0, &[], &[close], [0.0; 3], [20.0; 3], 0.5);
        let near = f.size([0.0, 10.0, 10.0]);
        assert!((near - 3.5).abs() < 0.5, "{near}");
        // Too far to reach the body: nothing changes.
        let far = LocalSize { region: Region::Box { lo: [-80.0, 0.0, 0.0], hi: [-75.0, 20.0, 20.0] }, ..outside(None) };
        assert_eq!(GradedSize::new(10.0, &[], &[far], [0.0; 3], [20.0; 3], 0.5).size([0.0, 10.0, 10.0]), 10.0);
    }

    /// A region outside the grid only geometrically, its bounds across the grid (a large ball
    /// beside a corner), still refines it: no node lies within a cell of it, so every node in
    /// range is seeded at its true distance (#1595).
    #[test]
    fn graded_size_takes_a_ball_beside_a_corner() {
        let ball = LocalSize { region: Region::Sphere { center: [-100.0, -100.0, 10.0], radius: 110.0 }, size: 1.0, growth: None };
        let f = GradedSize::new(10.0, &[], &[ball], [0.0; 3], [20.0; 3], 0.05);
        // 31.4 units from the ball at 0.05: about 2.57.
        let expected = 1.0 + 0.05 * (measure::dist([0.0, 0.0, 10.0], [-100.0, -100.0, 10.0]) - 110.0);
        let corner = f.size([0.0, 0.0, 10.0]);
        assert!((corner - expected).abs() < 0.05, "{corner}, expected {expected}");
    }

    /// A control at the field's rate grows at it, even when the rates of their own share grids
    /// in groups and one group's spans the field's (#1595).
    #[test]
    fn graded_size_keeps_field_rate_controls_off_the_other_grids() {
        let g = 0.2;
        let near = LocalSize { region: Region::Box { lo: [0.0; 3], hi: [2.0; 3] }, size: 1.0, growth: None };
        // Nine rates of their own: grids in pairs, the first .1 to .3.
        let rates = [0.1, 0.3, 0.4, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1];
        let mut locals = vec![near];
        locals.extend(rates.iter().map(|&r| LocalSize { region: Region::Sphere { center: [18.0; 3], radius: 0.5 }, size: 1.0, growth: Some(r) }));
        let f = GradedSize::new(10.0, &[], &locals, [0.0; 3], [20.0; 3], g);
        // Six units off the box at 0.2: 2.2 (at 0.1 it would be 1.6).
        let off = f.size([8.0, 1.0, 1.0]);
        assert!((off - 2.2).abs() < 0.1, "{off}");
    }

    /// Controls that do not refine take no grid of their own, so they never make the refining
    /// rates share one (#1595).
    #[test]
    fn graded_size_gives_grids_only_to_refining_rates() {
        let at =
            |x: f64, growth: f64| LocalSize { region: Region::Box { lo: [x, 4.0, 4.0], hi: [x + 1.0, 6.0, 6.0] }, size: 1.0, growth: Some(growth) };
        let mut locals: Vec<LocalSize> = (0..MAX_RATES).map(|k| at(5.0 * k as f64, 0.1 + 0.1 * k as f64)).collect();
        let alone = GradedSize::new(10.0, &[], &locals, [0.0; 3], [40.0, 10.0, 10.0], 0.05);
        locals.push(LocalSize { size: 20.0, ..at(0.0, 1.5) });
        let with_coarse = GradedSize::new(10.0, &[], &locals, [0.0; 3], [40.0, 10.0, 10.0], 0.05);
        assert_eq!(alone.values, with_coarse.values);
    }

    #[test]
    fn graded_size_grows_away_from_samples() {
        let f = GradedSize::new(10.0, &[([0.0; 3], 1.0)], &[], [0.0; 3], [20.0, 20.0, 20.0], 0.5);
        let near = f.size([0.0; 3]);
        let mid = f.size([4.0, 0.0, 0.0]);
        let far = f.size([20.0, 20.0, 20.0]);
        assert!((1.0..1.6).contains(&near), "{near}");
        assert!((mid - 3.0).abs() < 0.8, "{mid}");
        assert_eq!(far, 10.0);
        assert!(f.size([f64::NAN, 0.0, 0.0]) > 0.0);
    }

    /// A surface body's outline: a point slides along its own edge only, never past the edge's end
    /// or into the face; a rim between two exact surfaces is followed exactly.
    #[test]
    fn a_point_slides_along_one_edge() {
        let plane = AnalyticSurface::Plane { normal: [0.0, 0.0, 1.0], point: [0.0; 3] };
        let tube = AnalyticSurface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 1.0 };
        let mut rim: Vec<P> = (0..32)
            .map(|k| {
                let (s, c) = sin_cos(std::f64::consts::TAU * f64::from(k) / 32.0);
                [c, s, 0.0]
            })
            .collect();
        rim.push(rim[0]);
        // The same circle, open: its first chord ends at 0.02 rad.
        let arc: Vec<P> = [0.0, 0.02, 0.2]
            .map(|a| {
                let (s, c) = sin_cos(a);
                [c, s, 0.0]
            })
            .to_vec();
        let edges = vec![
            EdgeCurve { points: vec![[0.0; 3], [2.0, 0.0, 0.0]], faces: [0, 0] },
            EdgeCurve { points: vec![[2.0, 0.0, 0.0], [2.0, 2.0, 0.0]], faces: [0, 0] },
            EdgeCurve { points: rim, faces: [0, 1] },
            EdgeCurve { points: arc, faces: [0, 1] },
            EdgeCurve { points: vec![[0.8, 0.6, 0.0], [0.6, 0.8, 0.0]], faces: [1, 1] },
        ];
        let square = vec![[0.0; 3], [2.0, 0.0, 0.0], [2.0, 2.0, 0.0], [0.0, 2.0, 0.0]];
        let t = Tessellation::of_faces(square, vec![[0, 1, 2], [0, 2, 3]], vec![0, 0], vec![Some(plane), Some(tube)]).with_edges(edges);
        // Pulled into the face, it stays on the side.
        let q = t.slide_edge(0, [1.0, 0.0, 0.0], [0.3, 0.4, 0.0]).unwrap();
        assert!(measure::dist(q, [1.3, 0.0, 0.0]) < 1e-12, "{q:?}");
        // Past the corner is refused, though the next side is near.
        assert_eq!(t.slide_edge(0, [1.9, 0.0, 0.0], [0.2, 0.1, 0.0]), None);
        assert_eq!(t.slide_edge(0, [0.1, 0.0, 0.0], [-0.2, 0.0, 0.0]), None);
        // Round the closed rim, through its start, on both surfaces.
        for d in [[0.0, 0.1, 0.0], [0.0, -0.1, 0.02]] {
            let q = t.slide_edge(2, [1.0, 0.0, 0.0], d).unwrap();
            assert!(((q[0] * q[0] + q[1] * q[1]).sqrt() - 1.0).abs() < 1e-9 && q[2].abs() < 1e-9 && (q[1] - d[1]).abs() < 0.01, "{q:?}");
        }
        // The chord's nearest point is short of the arc's end, the circle's past it.
        let start = [1.0, 0.0, 0.0];
        assert_eq!(t.slide_edge(3, start, [-0.1, -0.0005, 0.0]), None);
        assert!(t.slide_edge(3, start, [0.0, 0.01, 0.0]).is_some());
        // No displacement leaves a point on an edge known by its chords alone where it is.
        let half = [0.5f64.sqrt(), 0.5f64.sqrt(), 0.0];
        assert_eq!(t.slide_edge(4, half, [0.0; 3]), Some(half));
        assert_eq!(t.slide_edge(5, [0.0; 3], [0.1, 0.0, 0.0]), None);
    }

    /// A slide in UV keeps the point exactly on every kind of surface, moves it by the tangential
    /// part of the displacement (to first order), and turns a cylinder point by arc / radius.
    #[test]
    fn slides_stay_on_the_surface() {
        let surfaces = [
            AnalyticSurface::Plane { normal: [0.0, 0.0, 1.0], point: [0.0, 0.0, 2.0] },
            AnalyticSurface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 3.0 },
            AnalyticSurface::Sphere { center: [1.0, 0.0, 0.0], radius: 2.0 },
            AnalyticSurface::Cone { apex: [0.0; 3], axis: [0.0, 0.0, 1.0], half_angle: 0.4 },
            AnalyticSurface::Torus { center: [0.0; 3], axis: [0.0, 0.0, 1.0], major: 5.0, minor: 1.0 },
        ];
        let probe = [2.5, 1.5, 2.2];
        for s in surfaces {
            let q = s.project(probe).unwrap();
            for d in [[0.01, 0.0, 0.0], [0.0, 0.02, 0.0], [0.0, 0.0, -0.015], [0.3, -0.2, 0.1]] {
                let moved = s.slide(q, d).unwrap();
                let back = s.project(moved).unwrap();
                assert!(measure::dist(moved, back) < 1e-12, "{s:?} {d:?}: {moved:?} off by {}", measure::dist(moved, back));
                let n = s.normal_at(q).unwrap();
                let tangential = sub(d, scale(n, dot(d, n)));
                if norm(d) < 0.05 {
                    assert!(measure::dist(moved, add(q, tangential)) < 0.05 * norm(d) + 1e-12, "{s:?} {d:?}");
                }
            }
        }
        let cyl = AnalyticSurface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 2.0 };
        let q = cyl.slide([2.0, 0.0, 1.0], [0.0, std::f64::consts::PI, 0.5]).unwrap();
        assert!(measure::dist(q, [0.0, 2.0, 1.5]) < 1e-12, "{q:?}");
        // On the axis the parameters are singular.
        assert!(cyl.slide([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]).is_none());
    }
}

/// A triangle of a face that faces the other way from the face's exact surface: its normal turns
/// by more than 90° from the surface's normal at its centroid, oriented as the face's triangles
/// are on the whole (by area).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReversedFacet {
    pub triangle: u32,
    pub face: u32,
    /// The angle between the triangle's normal and the face's, in degrees (above 90).
    pub angle: f64,
    /// The triangle's centroid.
    pub at: P,
}

/// The triangles that face the other way from their face's exact surface (`analytic`, by the
/// face tags `tri_face`), in triangle order: a tessellation defect, since such a triangle folds
/// the face over itself, though not across another triangle (SolidCraft from v0.40 gives them as
/// needles along a trim, their corners nearly in line). A face without an exact surface, and a
/// triangle with no area or where the surface has no normal, is passed over.
pub fn reversed_facets(points: &[P], triangles: &[[u32; 3]], tri_face: &[u32], analytic: &[Option<AnalyticSurface>]) -> Vec<ReversedFacet> {
    // Per triangle: its face, unit normal, area, centroid and the surface's unit normal there.
    let mut facets: Vec<(u32, u32, P, f64, P, P)> = Vec::new();
    for (t, tri) in triangles.iter().enumerate() {
        let Some(&face) = tri_face.get(t) else { continue };
        let Some(Some(surface)) = analytic.get(face as usize) else { continue };
        let [Some(a), Some(b), Some(c)] = tri.map(|v| points.get(v as usize).copied()) else { continue };
        let n = cross(sub(b, a), sub(c, a));
        let (Some(n_unit), centroid) = (unit(n), scale(add(add(a, b), c), 1.0 / 3.0)) else { continue };
        let on = surface.project(centroid).unwrap_or(centroid);
        let Some(exact) = surface.normal_at(on).and_then(unit) else { continue };
        facets.push((t as u32, face, n_unit, 0.5 * norm(n), centroid, exact));
    }
    // Each face's sense: the sign that turns the surface's normal the way its triangles face.
    let mut sense: std::collections::BTreeMap<u32, f64> = std::collections::BTreeMap::new();
    for &(_, face, n, area, _, exact) in &facets {
        *sense.entry(face).or_default() += area * dot(n, exact);
    }
    facets
        .into_iter()
        .filter_map(|(triangle, face, n, _, at, exact)| {
            let s = if sense.get(&face).copied().unwrap_or(0.0) < 0.0 { -1.0 } else { 1.0 };
            let d = s * dot(n, exact);
            (d < 0.0).then(|| ReversedFacet { triangle, face, angle: crate::vec3::angle_deg(n, scale(exact, s)), at })
        })
        .collect()
}
