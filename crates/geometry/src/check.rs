//! Geometry check before meshing: the features of a body that are small against the element
//! size an analyst intends to mesh it with, and so will force tiny or distorted elements.
//!
//! Four kinds, each measured on a fine tessellation of the B-rep (its edge polylines and its
//! triangles tagged by face) and compared with a fraction of the target size:
//! - **short edges**: an edge shorter than `short_edge × size`;
//! - **small faces**: a face whose area is below `small_face × size²`;
//! - **sliver faces**: a face that is not small but narrow, its mean width `2 × area / perimeter`
//!   (the width of a long strip, the radius of a disc) below `sliver × size`;
//! - **near faces**: two nearly parallel faces closer than `gap × size` without touching: a gap
//!   between bodies or cells that almost meet, faces that overlap, or a wall thinner than the gap.
//!
//! Every finding names the body, its persistent face and edge names, the measured value, the
//! limit it fell below and a point to look at. The check reads the geometry and changes nothing.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use fieldcraft_model::triangle_overlap::{cut_roundoff, doubled_area, projected_overlap};

use crate::edges::EDGE_TOLERANCE;
use crate::{Error, Result, Shape};

/// Most triangles the check looks at, over every body.
pub const MAX_TRIANGLES: usize = 1_000_000;

/// Most grid-cell insertions of the near-face search (a triangle goes into every cell its box
/// covers).
const MAX_CELL_ENTRIES: u64 = 20_000_000;
/// Grid cells and candidate entries visited, including repeated visits to the same triangle.
const MAX_LOOKS: usize = 1 << 30;

/// The thresholds of a check, as fractions of the target element size.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CheckOptions {
    /// The target element size (mm).
    pub size: f64,
    pub short_edge: f64,
    pub small_face: f64,
    pub sliver: f64,
    pub gap: f64,
    /// Faces whose normals differ from parallel (or opposite) by more than this (radians) are
    /// never near faces.
    pub parallel_angle: f64,
}

impl CheckOptions {
    /// The default thresholds for `size`.
    pub fn new(size: f64) -> Self {
        CheckOptions { size, short_edge: 0.3, small_face: 0.1, sliver: 0.3, gap: 0.3, parallel_angle: 10f64.to_radians() }
    }
}

/// What a finding is about.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Kind {
    ShortEdge,
    SmallFace,
    SliverFace,
    NearFaces,
}

impl Kind {
    pub const ALL: [Kind; 4] = [Kind::ShortEdge, Kind::SmallFace, Kind::SliverFace, Kind::NearFaces];

    pub fn name(self) -> &'static str {
        match self {
            Kind::ShortEdge => "short_edge",
            Kind::SmallFace => "small_face",
            Kind::SliverFace => "sliver_face",
            Kind::NearFaces => "near_faces",
        }
    }
}

/// One feature below its threshold.
#[derive(Debug, Clone, PartialEq)]
pub struct Finding {
    pub kind: Kind,
    pub body: String,
    /// The edge, for a short edge.
    pub edge: Option<String>,
    /// The face (small and sliver faces), the faces of the edge (short edges), or the two faces
    /// (near faces: the first on `body`, the second on `other_body`).
    pub faces: Vec<String>,
    /// The faces of `faces` by face index (each on its own body), for drawing them.
    pub face_indices: Vec<u32>,
    /// The edge's polyline, for a short edge (empty otherwise), for drawing it.
    pub path: Vec<[f64; 3]>,
    /// The body of the second face, for near faces.
    pub other_body: Option<String>,
    /// The measure: length (mm), area (mm²), width (mm) or distance (mm).
    pub value: f64,
    /// The limit `value` fell below, in the same unit.
    pub limit: f64,
    /// A point on the feature to look at.
    pub at: [f64; 3],
}

/// Checks `bodies` against `options`. Findings come grouped by kind, worst first within a kind.
pub fn check(bodies: &[&Shape], options: &CheckOptions) -> Result<Vec<Finding>> {
    let o = options;
    let fractions = [o.short_edge, o.small_face, o.sliver, o.gap];
    if !(o.size > 0.0 && o.size.is_finite()) || fractions.iter().any(|f| !(*f >= 0.0 && f.is_finite())) {
        return Err(Error::Invalid("the check needs a positive size and thresholds that are finite and not negative".into()));
    }
    if !(o.parallel_angle >= 0.0 && o.parallel_angle < std::f64::consts::FRAC_PI_2) {
        return Err(Error::Invalid("the parallel angle must be at least 0 and below 90°".into()));
    }
    let mut findings = Vec::new();
    let mut triangles = Vec::new();
    let mut adjacent = BTreeSet::new();
    let mut touch = 0.0f64;
    for (b, shape) in bodies.iter().enumerate() {
        let tolerance = (shape.size()? * EDGE_TOLERANCE).max(1e-4);
        touch = touch.max(2.0 * tolerance);
        let mesh = shape.tessellate(tolerance)?;
        if triangles.len() + mesh.triangles.len() > MAX_TRIANGLES {
            return Err(Error::Invalid(format!("the bodies have more than {MAX_TRIANGLES} triangles to check")));
        }
        let edges = shape.edges_of(&mesh);
        // Short edges, and each face's perimeter (a seam, both sides on one face, bounds nothing).
        let mut perimeter: BTreeMap<u32, f64> = BTreeMap::new();
        for e in &edges {
            let length = e.length;
            let distinct: BTreeSet<u32> = e.faces.iter().copied().collect();
            if !(e.faces.len() == 2 && distinct.len() == 1) {
                for &f in &distinct {
                    *perimeter.entry(f).or_default() += length;
                }
            }
            if let [f, g] = e.faces[..] {
                adjacent.insert((b, f.min(g), f.max(g)));
            }
            let limit = o.short_edge * o.size;
            if length < limit {
                findings.push(Finding {
                    kind: Kind::ShortEdge,
                    body: shape.name.clone(),
                    edge: Some(e.name.clone()),
                    faces: distinct.iter().map(|&f| shape.face_label(f)).collect(),
                    face_indices: distinct.iter().copied().collect(),
                    path: e.points.clone(),
                    other_body: None,
                    value: length,
                    limit,
                    at: e.point_at(0.5).unwrap_or_default(),
                });
            }
        }
        // Face areas, area centroids and the triangle centres to place them by.
        let mut faces: BTreeMap<u32, FaceSum> = BTreeMap::new();
        for (t, &f) in mesh.triangles.iter().zip(&mesh.tri_face) {
            let corner = |i: u32| mesh.positions.get(i as usize).copied();
            let (Some(p), Some(q), Some(r)) = (corner(t[0]), corner(t[1]), corner(t[2])) else { continue };
            let n = cross(sub(q, p), sub(r, p));
            let area = 0.5 * norm(n);
            let centre = [0, 1, 2].map(|k| (p[k] + q[k] + r[k]) / 3.0);
            let sum = faces.entry(f).or_default();
            sum.area += area;
            sum.moment = add(sum.moment, scale(centre, area));
            sum.centres.push(centre);
            if area > 0.0 && area.is_finite() {
                triangles.push(Tri { body: b, face: f, corners: [p, q, r], normal: scale(n, 0.5 / area) });
            }
        }
        for (&f, sum) in &faces {
            let at = sum.location();
            let small = o.small_face * o.size * o.size;
            if sum.area < small {
                findings.push(face_finding(Kind::SmallFace, shape, f, sum.area, small, at));
                continue;
            }
            let Some(p) = perimeter.get(&f).copied().filter(|p| *p > 0.0) else { continue };
            let width = 2.0 * sum.area / p;
            let limit = o.sliver * o.size;
            if width < limit {
                findings.push(face_finding(Kind::SliverFace, shape, f, width, limit, at));
            }
        }
    }
    findings.extend(near_faces(bodies, &triangles, &adjacent, touch, o)?);
    findings.sort_by(|a, b| a.kind.cmp(&b.kind).then(a.value.total_cmp(&b.value)));
    Ok(findings)
}

fn face_finding(kind: Kind, shape: &Shape, f: u32, value: f64, limit: f64, at: [f64; 3]) -> Finding {
    Finding {
        kind,
        body: shape.name.clone(),
        edge: None,
        faces: vec![shape.face_label(f)],
        face_indices: vec![f],
        path: Vec::new(),
        other_body: None,
        value,
        limit,
        at,
    }
}

#[derive(Default)]
struct FaceSum {
    area: f64,
    moment: [f64; 3],
    centres: Vec<[f64; 3]>,
}

impl FaceSum {
    /// The triangle centre nearest the area centroid: a point on the face (the centroid of a
    /// curved or ring-shaped face lies off it).
    fn location(&self) -> [f64; 3] {
        let c = if self.area > 0.0 { scale(self.moment, 1.0 / self.area) } else { self.centres.first().copied().unwrap_or_default() };
        self.centres.iter().copied().min_by(|a, b| norm(sub(*a, c)).total_cmp(&norm(sub(*b, c)))).unwrap_or(c)
    }
}

struct Tri {
    body: usize,
    face: u32,
    corners: [[f64; 3]; 3],
    /// Unit normal.
    normal: [f64; 3],
}

/// A qualifying separation and its endpoints, first on `a`, then on `b`.
/// The signed height is affine over the overlap, so its extremes are at vertices.
fn clearance(a: &Tri, b: &Tri, touch: f64, gap: f64) -> Option<(f64, [f64; 3], [f64; 3])> {
    let polygon = projected_overlap(&a.corners, a.normal, &b.corners, gap);
    let (&first, rest) = polygon.split_first()?;
    let point = |p: [f64; 4]| [p[0], p[1], p[2]];
    // A shared edge can leave repeated corners or a strip as thin as the rounding of the cuts.
    let least = cut_roundoff(&a.corners, &b.corners);
    if !rest.windows(2).any(|pair| doubled_area(&[point(first), point(pair[0]), point(pair[1])], least).is_some()) {
        return None;
    }

    let inside = |p: &[f64; 4]| touch < p[3].abs() && p[3].abs() < gap;
    let corner = polygon.iter().copied().filter(inside).min_by(|p, q| p[3].abs().total_cmp(&q[3].abs()));
    let p = if let Some(p) = corner {
        p
    } else {
        // The overlap can span the entire open band without a vertex in it. Keep the
        // existing local touch test and take a point between the two limits.
        let low = polygon.iter().min_by(|p, q| p[3].total_cmp(&q[3]))?;
        let high = polygon.iter().max_by(|p, q| p[3].total_cmp(&q[3]))?;
        let level = if low[3] <= touch && high[3] >= gap {
            touch.midpoint(gap)
        } else if low[3] <= -gap && high[3] >= -touch {
            -touch.midpoint(gap)
        } else {
            return None;
        };
        let t = (level - low[3]) / (high[3] - low[3]);
        let p = [0, 1, 2, 3].map(|i| low[i] + t * (high[i] - low[i]));
        if !inside(&p) {
            return None;
        }
        p
    };
    let on_a = add(a.corners[0], point(p));
    Some((p[3].abs(), on_a, add(on_a, scale(a.normal, p[3]))))
}

/// Search both normal directions for each pair of nearly parallel triangles, then keep
/// one finding per face pair. A qualifying separation is strictly between `touch` and `gap`.
fn near_faces(bodies: &[&Shape], tris: &[Tri], adjacent: &BTreeSet<(usize, u32, u32)>, touch: f64, o: &CheckOptions) -> Result<Vec<Finding>> {
    let gap = o.gap * o.size;
    if !gap.is_finite() {
        return Err(Error::Invalid("the near-face gap is too large".into()));
    }
    if gap <= touch || tris.is_empty() {
        return Ok(Vec::new());
    }
    // A uniform grid over the triangles' boxes, cells no smaller than the gap.
    let mut extents: Vec<f64> = tris.iter().map(|t| norm(sub(bbox(t).1, bbox(t).0))).collect();
    extents.sort_by(f64::total_cmp);
    let cell = extents.get(extents.len() / 2).copied().unwrap_or(gap).max(gap);
    let key = |p: [f64; 3]| p.map(|x| (x / cell).floor() as i64);
    let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    let mut entries = 0u64;
    for (i, t) in tris.iter().enumerate() {
        let (lo, hi) = bbox(t);
        let (lo, hi) = (key(lo), key(hi));
        entries = entries.saturating_add(grid_cell_count(lo, hi));
        if entries > MAX_CELL_ENTRIES {
            return Err(Error::Invalid("the near-face search is too large for these bodies; check them one at a time".into()));
        }
        for x in lo[0]..=hi[0] {
            for y in lo[1]..=hi[1] {
                for z in lo[2]..=hi[2] {
                    grid.entry([x, y, z]).or_default().push(i);
                }
            }
        }
    }
    let parallel = o.parallel_angle.cos();
    // Per face pair (the lower first): the smallest distance and where.
    let mut pairs: BTreeMap<((usize, u32), (usize, u32)), (f64, [f64; 3])> = BTreeMap::new();
    let mut looks = MAX_LOOKS;
    for a in tris {
        let (lo, hi) = bbox(a);
        let (lo, hi) = (lo.map(|x| x - gap), hi.map(|x| x + gap));
        let mut seen = BTreeSet::new();
        let (start, end) = (key(lo), key(hi));
        for x in start[0]..=end[0] {
            for y in start[1]..=end[1] {
                for z in start[2]..=end[2] {
                    let candidates = grid.get(&[x, y, z]).map_or(&[][..], Vec::as_slice);
                    looks = looks.checked_sub(1 + candidates.len()).ok_or_else(|| {
                        Error::Invalid("the near-face search has too many triangle pairs; check fewer bodies or use a smaller gap".into())
                    })?;
                    for &j in candidates {
                        let Some(b) = tris.get(j) else { continue };
                        if (a.body, a.face) >= (b.body, b.face) || !seen.insert(j) {
                            continue;
                        }
                        if a.body == b.body && adjacent.contains(&(a.body, a.face, b.face)) {
                            continue;
                        }
                        if dot(a.normal, b.normal).abs() < parallel {
                            continue;
                        }
                        let (b_lo, b_hi) = bbox(b);
                        if (0..3).any(|k| b_lo[k] > hi[k] || b_hi[k] < lo[k]) {
                            continue;
                        }
                        let forward = clearance(a, b, touch, gap).map(|(d, on_a, _)| (d, on_a));
                        let reverse = clearance(b, a, touch, gap).map(|(d, _, on_a)| (d, on_a));
                        for (d, at) in forward.into_iter().chain(reverse) {
                            let slot = pairs.entry(((a.body, a.face), (b.body, b.face))).or_insert((d, at));
                            if d < slot.0 {
                                *slot = (d, at);
                            }
                        }
                    }
                }
            }
        }
    }
    let mut out = Vec::new();
    for (((ba, fa), (bb, fb)), (d, at)) in pairs {
        let (Some(sa), Some(sb)) = (bodies.get(ba), bodies.get(bb)) else { continue };
        out.push(Finding {
            kind: Kind::NearFaces,
            body: sa.name.clone(),
            edge: None,
            faces: vec![sa.face_label(fa), sb.face_label(fb)],
            face_indices: vec![fa, fb],
            path: Vec::new(),
            other_body: Some(sb.name.clone()),
            value: d,
            limit: gap,
            at,
        });
    }
    Ok(out)
}

/// Count the inclusive grid box before iterating it. Its i64 bounds can span more
/// cells than fit in a usize on wasm32.
fn grid_cell_count(lo: [i64; 3], hi: [i64; 3]) -> u64 {
    (0..3).fold(1u64, |n, k| n.saturating_mul(hi[k].abs_diff(lo[k]).saturating_add(1)))
}

fn bbox(t: &Tri) -> ([f64; 3], [f64; 3]) {
    let [p, q, r] = t.corners;
    ([0, 1, 2].map(|k| p[k].min(q[k]).min(r[k])), [0, 1, 2].map(|k| p[k].max(q[k]).max(r[k])))
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn scale(a: [f64; 3], k: f64) -> [f64; 3] {
    a.map(|x| x * k)
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grid_cell_count_preserves_wide_spans_and_saturates() {
        assert_eq!(grid_cell_count([0; 3], [1 << 32, 0, 0]), (1 << 32) + 1);
        assert_eq!(grid_cell_count([i64::MIN; 3], [i64::MAX; 3]), u64::MAX);
        assert_eq!(grid_cell_count([0; 3], [1 << 32, 1 << 32, 0]), u64::MAX);
    }

    #[test]
    fn hostile_options_are_errors() {
        let body = crate::block([0.0; 3], [1.0; 3]).unwrap();
        for o in [
            CheckOptions::new(0.0),
            CheckOptions::new(f64::NAN),
            CheckOptions { gap: -1.0, ..CheckOptions::new(1.0) },
            CheckOptions { parallel_angle: 2.0, ..CheckOptions::new(1.0) },
        ] {
            assert!(check(&[&body], &o).is_err(), "{o:?}");
        }
    }

    /// A unit cube at size 1 has nothing small; at size 10 every edge is short and every face small.
    #[test]
    fn a_cube_is_clean_at_its_own_size() {
        let body = crate::block([0.0; 3], [1.0; 3]).unwrap();
        assert!(check(&[&body], &CheckOptions::new(1.0)).unwrap().is_empty());
        let f = check(&[&body], &CheckOptions::new(10.0)).unwrap();
        assert_eq!(f.iter().filter(|f| f.kind == Kind::ShortEdge).count(), 12);
        assert_eq!(f.iter().filter(|f| f.kind == Kind::SmallFace).count(), 6);
    }

    // Two triangulated squares. Reverse the diagonal on either square independently.
    fn square(body: usize, x: f64, z: f64, rise: f64, flip: bool) -> [Tri; 2] {
        let a = [x, x, z];
        let b = [x + 10.0, x, z + rise];
        let c = [x + 10.0, x + 10.0, z + rise];
        let d = [x, x + 10.0, z];
        let normal = [-rise, 0.0, 10.0];
        let normal = scale(normal, 1.0 / norm(normal));
        let triangles = if flip { [[a, b, d], [b, c, d]] } else { [[a, b, c], [a, c, d]] };
        triangles.map(|corners| Tri { body, face: 0, corners, normal })
    }

    fn check_squares(offset: f64, rise: f64) {
        let block = crate::block([0.0; 3], [10.0; 3]).unwrap();
        let bodies = [&block, &block];
        for flip_a in [false, true] {
            for flip_b in [false, true] {
                for first in [0, 1] {
                    let a = square(first, 0.0, 0.0, 0.0, flip_a);
                    let b = square(1 - first, offset, 0.1, rise, flip_b);
                    let tris: Vec<_> = a.into_iter().chain(b).collect();
                    let near = near_faces(&bodies, &tris, &BTreeSet::new(), 0.01, &CheckOptions::new(0.4)).unwrap();
                    assert_eq!(near.len(), 1, "first={first}, flips={flip_a},{flip_b}: {near:?}");
                    assert!((near[0].value - 0.1).abs() < 1e-9, "{near:?}");
                    let [x, y, z] = near[0].at;
                    assert!(x >= offset - 1e-9 && x <= 10.0 + 1e-9 && y >= offset - 1e-9 && y <= 10.0 + 1e-9, "{near:?}");
                    let height = if first == 0 { 0.0 } else { 0.1 + rise * (x - offset) / 10.0 };
                    assert!((z - height).abs() < 1e-9, "{near:?}");
                }
            }
        }
    }

    #[test]
    fn near_faces_at_a_small_corner_overlap() {
        check_squares(9.9, 0.0);
    }

    #[test]
    fn near_faces_at_the_low_end_of_a_tilted_gap() {
        check_squares(0.0, 0.3);
    }

    #[test]
    fn near_faces_excludes_the_limits_and_gaps_above_them() {
        let block = crate::block([0.0; 3], [10.0; 3]).unwrap();
        let bodies = [&block, &block];
        let options = CheckOptions { gap: 0.125, ..CheckOptions::new(1.0) };
        for z in [0.0, 0.01, 0.125, 0.25] {
            let a = square(0, 0.0, 0.0, 0.0, false);
            let b = square(1, 0.0, z, 0.0, true);
            let tris: Vec<_> = a.into_iter().chain(b).collect();
            let near = near_faces(&bodies, &tris, &BTreeSet::new(), 0.01, &options).unwrap();
            assert!(near.is_empty(), "z={z}: {near:?}");
        }
    }

    /// Two blocks 0.1 apart face each other across the gap; a block on the other's face touches it.
    #[test]
    fn near_faces_across_a_gap_but_not_a_contact() {
        let a = crate::block([0.0; 3], [10.0; 3]).unwrap();
        let b = crate::block([0.0, 0.0, 10.1], [10.0, 10.0, 20.0]).unwrap();
        let f = check(&[&a, &b], &CheckOptions::new(2.0)).unwrap();
        let near: Vec<&Finding> = f.iter().filter(|f| f.kind == Kind::NearFaces).collect();
        assert_eq!(near.len(), 1, "{f:?}");
        assert!((near[0].value - 0.1).abs() < 1e-9 && (near[0].at[2] - 10.0).abs() < 1e-9, "{:?}", near[0]);
        let c = crate::block([0.0, 0.0, 10.0], [10.0, 10.0, 20.0]).unwrap();
        assert!(check(&[&a, &c], &CheckOptions::new(2.0)).unwrap().is_empty());
    }
}
