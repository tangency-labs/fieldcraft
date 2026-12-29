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

use crate::edges::EDGE_TOLERANCE;
use crate::{Error, Result, Shape};

/// Most triangles the check looks at in one body, and in the near-face search of one body or one
/// pair of bodies.
pub const MAX_TRIANGLES: usize = 1_000_000;

/// Most triangles the check keeps over every body (each about a hundred bytes): a large
/// assembly is checked body by body and pair by pair within it (#2037).
pub const MAX_TOTAL_TRIANGLES: usize = 10_000_000;

/// Most grid-cell insertions of the near-face search (a triangle goes into every cell its box
/// covers).
const MAX_CELL_ENTRIES: usize = 20_000_000;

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
    check_within(bodies, options, MAX_TRIANGLES, MAX_PAIR_SCANS)
}

/// [`check`], searching for near faces in one pass over every body up to `one_search`
/// triangles, and body by body and pair by pair past it, the pairs looking through at most
/// `max_scans` triangles in all.
fn check_within(bodies: &[&Shape], options: &CheckOptions, one_search: usize, max_scans: usize) -> Result<Vec<Finding>> {
    let o = options;
    let fractions = [o.short_edge, o.small_face, o.sliver, o.gap];
    if !(o.size > 0.0 && o.size.is_finite()) || fractions.iter().any(|f| !(*f >= 0.0 && f.is_finite())) {
        return Err(Error::Invalid("the check needs a positive size and thresholds that are finite and not negative".into()));
    }
    if !(o.parallel_angle >= 0.0 && o.parallel_angle < std::f64::consts::FRAC_PI_2) {
        return Err(Error::Invalid("the parallel angle must be at least 0 and below 90°".into()));
    }
    let mut findings = Vec::new();
    // Per body: its triangles and their box.
    let mut triangles: Vec<Vec<Tri>> = Vec::with_capacity(bodies.len());
    let mut boxes: Vec<([f64; 3], [f64; 3])> = Vec::with_capacity(bodies.len());
    let mut total = 0usize;
    let mut adjacent = BTreeSet::new();
    let mut touch = 0.0f64;
    for (b, shape) in bodies.iter().enumerate() {
        let tolerance = (shape.size()? * EDGE_TOLERANCE).max(1e-4);
        touch = touch.max(2.0 * tolerance);
        let mesh = shape.tessellate(tolerance)?;
        if mesh.triangles.len() > MAX_TRIANGLES {
            return Err(Error::Invalid(format!("body `{}` has more than {MAX_TRIANGLES} triangles to check", shape.name)));
        }
        total += mesh.triangles.len();
        if total > MAX_TOTAL_TRIANGLES {
            return Err(Error::Invalid(format!("the bodies have more than {MAX_TOTAL_TRIANGLES} triangles to check; check fewer at a time")));
        }
        let mut own: Vec<Tri> = Vec::with_capacity(mesh.triangles.len());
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
                own.push(Tri { body: b, face: f, corners: [p, q, r], normal: scale(n, 0.5 / area) });
            }
        }
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for tri in &own {
            let (a, c) = bbox(tri);
            for k in 0..3 {
                lo[k] = lo[k].min(a[k]);
                hi[k] = hi[k].max(c[k]);
            }
        }
        boxes.push((lo, hi));
        triangles.push(own);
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
    // Near faces: one search over every body while they fit it, as they mostly do. Past that,
    // within each body and then between each pair of bodies whose boxes come within the gap: a
    // face pair is of one body or of two, so this finds what the one search would, the work of
    // each search bounded by its bodies alone.
    let gap = o.gap * o.size;
    // No near-face search at all (as `near_faces` itself skips it): nothing to split or cap.
    if gap <= touch {
        findings.sort_by(|a, b| a.kind.cmp(&b.kind).then(a.value.total_cmp(&b.value)));
        return Ok(findings);
    }
    if total <= one_search {
        let all: Vec<Tri> = triangles.into_iter().flatten().collect();
        findings.extend(near_faces(bodies, &all, &adjacent, touch, o, false)?);
        findings.sort_by(|a, b| a.kind.cmp(&b.kind).then(a.value.total_cmp(&b.value)));
        return Ok(findings);
    }
    for own in &triangles {
        findings.extend(near_faces(bodies, own, &adjacent, touch, o, false)?);
    }
    // Every triangle the pairs' filters look at, counted against one budget: many bodies all
    // within the gap of each other would otherwise scan their triangles once per pair.
    let mut scanned: usize = 0;
    for (a, b) in near_pairs(&boxes, gap)? {
        let (Some(ta), Some(tb)) = (triangles.get(a), triangles.get(b)) else { continue };
        scanned = scanned.saturating_add(ta.len()).saturating_add(tb.len());
        if scanned > max_scans {
            return Err(Error::Invalid(format!(
                "the pairs of bodies that come within the gap of each other have more than {max_scans} triangles to look through for near faces; check fewer bodies at a time, or with a smaller gap"
            )));
        }
        {
            let (Some(&(lo_a, hi_a)), Some(&(lo_b, hi_b))) = (boxes.get(a), boxes.get(b)) else { continue };
            if ta.is_empty() || tb.is_empty() {
                continue;
            }
            // Of each body, the triangles within the gap of the other's box: a face pair of the two
            // lies there, and a bolt beside a plate does not search the whole plate.
            let near = |tris: &[Tri], (lo, hi): ([f64; 3], [f64; 3])| -> Vec<Tri> {
                tris.iter()
                    .filter(|t| {
                        let (l, h) = bbox(t);
                        (0..3).all(|k| l[k] <= hi[k] + gap && h[k] >= lo[k] - gap)
                    })
                    .cloned()
                    .collect()
            };
            let mut pair = near(ta, (lo_b, hi_b));
            let theirs = near(tb, (lo_a, hi_a));
            if pair.is_empty() || theirs.is_empty() {
                continue;
            }
            if pair.len() + theirs.len() > MAX_TRIANGLES {
                return Err(Error::Invalid(format!(
                    "bodies `{}` and `{}` have more than {MAX_TRIANGLES} triangles to search for near faces",
                    bodies.get(a).map_or("", |s| s.name.as_str()),
                    bodies.get(b).map_or("", |s| s.name.as_str())
                )));
            }
            pair.extend(theirs);
            findings.extend(near_faces(bodies, &pair, &adjacent, touch, o, true)?);
        }
    }
    findings.sort_by(|a, b| a.kind.cmp(&b.kind).then(a.value.total_cmp(&b.value)));
    Ok(findings)
}

/// Most triangles the split search's pairs look through in all (each pair scans both its
/// bodies' triangles for those near the other): a bound on the whole search, as
/// [`MAX_BODY_PAIRS`] bounds the pairs and [`MAX_TRIANGLES`] each pair's own search.
pub const MAX_PAIR_SCANS: usize = 1 << 30;

/// Most pairs of bodies whose boxes come within the gap of each other that the split search
/// takes on: each is a search of its own, so this bounds their number, as [`MAX_TRIANGLES`]
/// bounds the triangles of each.
pub const MAX_BODY_PAIRS: usize = 1 << 20;

/// Most box comparisons the sweep in [`near_pairs`] makes: boxes that overlap along x but lie
/// apart along y or z are compared without making a pair, so the pairs alone do not bound it.
pub const MAX_BOX_TESTS: usize = 1 << 26;

/// The pairs `(a, b)`, `a < b`, of the bodies whose `boxes` come within `gap` of each other, in
/// that order: a sweep along x over the boxes sorted by their low x, so far-apart bodies cost
/// nothing; refused past [`MAX_BODY_PAIRS`] pairs or [`MAX_BOX_TESTS`] comparisons. Empty boxes
/// (bodies without triangles) pair with none.
fn near_pairs(boxes: &[([f64; 3], [f64; 3])], gap: f64) -> Result<Vec<(usize, usize)>> {
    near_pairs_within(boxes, gap, MAX_BOX_TESTS)
}

fn near_pairs_within(boxes: &[([f64; 3], [f64; 3])], gap: f64, max_tests: usize) -> Result<Vec<(usize, usize)>> {
    let mut order: Vec<usize> = (0..boxes.len()).filter(|&i| boxes.get(i).is_some_and(|(lo, hi)| (0..3).all(|k| lo[k] <= hi[k]))).collect();
    let low = |i: usize| boxes.get(i).map_or(f64::INFINITY, |b| b.0[0]);
    order.sort_by(|&i, &j| low(i).total_cmp(&low(j)).then(i.cmp(&j)));
    let mut pairs = Vec::new();
    let mut tests = 0usize;
    for (k, &a) in order.iter().enumerate() {
        let Some(&(lo_a, hi_a)) = boxes.get(a) else { continue };
        for &b in order.get(k + 1..).unwrap_or_default() {
            let Some(&(lo_b, hi_b)) = boxes.get(b) else { continue };
            if lo_b[0] > hi_a[0] + gap {
                break;
            }
            tests += 1;
            if tests > max_tests {
                return Err(Error::Invalid(format!(
                    "the bodies' boxes need more than {max_tests} comparisons to find the near ones (many bodies side by side along x); check fewer bodies at a time"
                )));
            }
            if (0..3).all(|d| lo_a[d] <= hi_b[d] + gap && lo_b[d] <= hi_a[d] + gap) {
                pairs.push((a.min(b), a.max(b)));
                if pairs.len() > MAX_BODY_PAIRS {
                    return Err(Error::Invalid(format!(
                        "more than {MAX_BODY_PAIRS} pairs of bodies come within the gap of each other; check fewer bodies at a time, or with a smaller gap"
                    )));
                }
            }
        }
    }
    pairs.sort_unstable();
    Ok(pairs)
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

#[derive(Clone)]
struct Tri {
    body: usize,
    face: u32,
    corners: [[f64; 3]; 3],
    /// Unit normal.
    normal: [f64; 3],
}

/// Pairs of nearly parallel faces closer than the gap but farther apart than `touch` (faces
/// within it are the same surface tessellated twice, such as the shared face of two cells),
/// measured from points on each triangle to their perpendicular foot on the other face; with
/// `across`, only pairs of faces of two bodies.
fn near_faces(
    bodies: &[&Shape],
    tris: &[Tri],
    adjacent: &BTreeSet<(usize, u32, u32)>,
    touch: f64,
    o: &CheckOptions,
    across: bool,
) -> Result<Vec<Finding>> {
    let gap = o.gap * o.size;
    if gap <= touch || tris.is_empty() {
        return Ok(Vec::new());
    }
    // A uniform grid over the triangles' boxes, cells no smaller than the gap.
    let mut extents: Vec<f64> = tris.iter().map(|t| norm(sub(bbox(t).1, bbox(t).0))).collect();
    extents.sort_by(f64::total_cmp);
    let cell = extents.get(extents.len() / 2).copied().unwrap_or(gap).max(gap);
    let key = |p: [f64; 3]| p.map(|x| (x / cell).floor() as i64);
    let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    let mut entries = 0usize;
    for (i, t) in tris.iter().enumerate() {
        let (lo, hi) = bbox(t);
        let (lo, hi) = (key(lo), key(hi));
        let count = (0..3).map(|k| (hi[k] - lo[k] + 1).max(1) as usize).product::<usize>();
        entries = entries.saturating_add(count);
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
    for a in tris {
        let [p, q, r] = a.corners;
        let c = [0, 1, 2].map(|k| (p[k] + q[k] + r[k]) / 3.0);
        for s in [c, mid(c, p), mid(c, q), mid(c, r)] {
            let (lo, hi) = (key(s.map(|x| x - gap)), key(s.map(|x| x + gap)));
            let mut seen = BTreeSet::new();
            for x in lo[0]..=hi[0] {
                for y in lo[1]..=hi[1] {
                    for z in lo[2]..=hi[2] {
                        for &j in grid.get(&[x, y, z]).into_iter().flatten() {
                            let Some(b) = tris.get(j) else { continue };
                            if !seen.insert(j) || (a.body, a.face) >= (b.body, b.face) || (across && a.body == b.body) {
                                continue;
                            }
                            if a.body == b.body && adjacent.contains(&(a.body, a.face.min(b.face), a.face.max(b.face))) {
                                continue;
                            }
                            if dot(a.normal, b.normal).abs() < parallel {
                                continue;
                            }
                            let foot = closest_on_triangle(s, b.corners);
                            let d = norm(sub(s, foot));
                            // Only a perpendicular foot: a point beside the other face is not over it.
                            if d <= touch || d >= gap || dot(sub(s, foot), b.normal).abs() < 0.999 * d {
                                continue;
                            }
                            let slot = pairs.entry(((a.body, a.face), (b.body, b.face))).or_insert((d, s));
                            if d < slot.0 {
                                *slot = (d, s);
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

fn bbox(t: &Tri) -> ([f64; 3], [f64; 3]) {
    let [p, q, r] = t.corners;
    ([0, 1, 2].map(|k| p[k].min(q[k]).min(r[k])), [0, 1, 2].map(|k| p[k].max(q[k]).max(r[k])))
}

/// The point of triangle `abc` closest to `p` (by its Voronoi regions: Ericson, *Real-Time
/// Collision Detection*, 2005, §5.1.5).
fn closest_on_triangle(p: [f64; 3], [a, b, c]: [[f64; 3]; 3]) -> [f64; 3] {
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
        return add(a, scale(ab, d1 / (d1 - d3)));
    }
    let cp = sub(p, c);
    let (d5, d6) = (dot(ab, cp), dot(ac, cp));
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        return add(a, scale(ac, d2 / (d2 - d6)));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        return add(b, scale(sub(c, b), (d4 - d3) / ((d4 - d3) + (d5 - d6))));
    }
    let denom = va + vb + vc;
    if !(denom.abs() > 0.0) {
        return a;
    }
    add(a, add(scale(ab, vb / denom), scale(ac, vc / denom)))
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
fn mid(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    scale(add(a, b), 0.5)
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
    fn closest_point_regions() {
        let t = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let near = |p, q: [f64; 3]| norm(sub(closest_on_triangle(p, t), q)) < 1e-12;
        assert!(near([0.2, 0.2, 3.0], [0.2, 0.2, 0.0]));
        assert!(near([-1.0, -1.0, 0.0], [0.0, 0.0, 0.0]));
        assert!(near([0.5, -2.0, 0.0], [0.5, 0.0, 0.0]));
        assert!(near([2.0, 2.0, 0.0], [0.5, 0.5, 0.0]));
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

    /// The pairs of bodies within the gap come from a sweep over their boxes: in order, none of
    /// far-apart or empty ones.
    #[test]
    fn near_pairs_sweep_the_boxes() {
        let unit = |x: f64| ([x, 0.0, 0.0], [x + 1.0, 1.0, 1.0]);
        let empty = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        // 3 at x 0, 1 at 1.05, 0 at 5, 2 empty: 3 and 1 within 0.1 of each other, 0 alone.
        let boxes = [unit(5.0), unit(1.05), empty, unit(0.0)];
        assert_eq!(near_pairs(&boxes, 0.1).unwrap(), vec![(1, 3)]);
        assert_eq!(near_pairs(&boxes, 0.01).unwrap(), Vec::<(usize, usize)>::new());
        assert_eq!(near_pairs(&boxes, 10.0).unwrap(), vec![(0, 1), (0, 3), (1, 3)]);
    }

    /// Past the one search's triangles, bodies are searched one by one and pair by pair, and find
    /// the same findings: the gap between two blocks, and none between blocks that touch or are
    /// far apart (#2037).
    #[test]
    fn body_by_body_finds_what_one_search_does() {
        let named = |name: &str, lo: [f64; 3], hi: [f64; 3]| {
            let mut s = crate::block(lo, hi).unwrap();
            s.name = name.into();
            s
        };
        let a = named("A", [0.0; 3], [10.0; 3]);
        let b = named("B", [0.0, 0.0, 10.1], [10.0, 10.0, 20.0]);
        let c = named("C", [0.0, 0.0, 20.0], [10.0, 10.0, 30.0]);
        let far = named("Far", [100.0, 0.0, 0.0], [110.0, 10.0, 10.0]);
        let bodies = [&a, &b, &c, &far];
        let o = CheckOptions::new(2.0);
        let round = |x: f64| (x * 1e9).round() as i64;
        type Key = (Kind, String, Option<String>, Vec<String>, i64, [i64; 3]);
        let key = |f: &Vec<Finding>| -> Vec<Key> {
            let mut k: Vec<_> =
                f.iter().map(|f| (f.kind, f.body.clone(), f.other_body.clone(), f.faces.clone(), round(f.value), f.at.map(round))).collect();
            k.sort();
            k
        };
        let one = check_within(&bodies, &o, MAX_TRIANGLES, MAX_PAIR_SCANS).unwrap();
        let split = check_within(&bodies, &o, 0, MAX_PAIR_SCANS).unwrap();
        assert_eq!(key(&one), key(&split));
        // The pairs' triangle scans are bounded in all: a budget below them refuses, and says why.
        let refused = check_within(&bodies, &o, 0, 10).unwrap_err().to_string();
        assert!(refused.contains("more than 10 triangles to look through"), "{refused}");
        let near: Vec<&Finding> = split.iter().filter(|f| f.kind == Kind::NearFaces).collect();
        assert_eq!(near.len(), 1, "{split:?}");
        // Between A's top and B's bottom, A's face at z = 10.
        assert_eq!((near[0].body.as_str(), near[0].other_body.as_deref()), ("A", Some("B")), "{:?}", near[0]);
        assert!((near[0].at[2] - 10.0).abs() < 1e-9, "{:?}", near[0]);
    }

    /// Boxes in a column along y overlap along x, so the sweep compares every pair without making
    /// one: the comparison budget refuses them instead of running on.
    #[test]
    fn boxes_side_by_side_along_x_hit_the_comparison_budget() {
        let boxes: Vec<([f64; 3], [f64; 3])> = (0..100).map(|i| ([0.0, 10.0 * f64::from(i), 0.0], [1.0, 10.0 * f64::from(i) + 1.0, 1.0])).collect();
        assert!(near_pairs_within(&boxes, 0.5, 100).is_err());
        assert_eq!(near_pairs_within(&boxes, 0.5, 100 * 99 / 2).unwrap(), Vec::new());
    }
}
