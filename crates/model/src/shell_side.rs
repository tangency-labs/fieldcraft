//! The loaded side of shell elements (#1357).
//!
//! A shell element has two faces ([`crate::ElementKind::faces`]): face 1 is the side its
//! right-hand normal points to, face 2 the other. A pressure pushes into the element from the face
//! it is put on. A set of geometry faces (or whole surface bodies, or shell element labels) holds
//! the shells but no faces, so it gives a pressure nothing to press on until it names a side: the
//! set's [`ShellSide`] picks, for each of its shell elements, the face on that side, and the set
//! then resolves to those element faces as well. The side is kept with the set's definition, so it
//! is decided again on the new elements after every remesh.
//!
//! - `positive` / `negative`: face 1 / face 2 of every element, by the element's own normal.
//! - `towards` / `away_from` a point, `towards_axis` / `away_from_axis` an axis: per element, the
//!   side facing the point (or the axis' nearest point), whatever way its normal turns. An element
//!   whose plane holds the point is refused as undecided.
//! - `inside` / `outside`: the side facing the volume the shells enclose. Over each connected
//!   region (elements joined by edges exactly two of them share, by corner nodes, so propagation
//!   stops at T-junctions), the elements' normals are made consistent by the edge directions (two
//!   neighbours with one outward normal run their shared edge in opposite directions); the sign of
//!   the region's signed volume ∮ x·n dA / 3 (the divergence theorem: the enclosed volume, positive
//!   for outward normals) then says which way is out. Measured from the region's area centroid,
//!   the sign is well defined on a surface with openings too (an open nozzle, a drain), and on an
//!   open curved panel it is the side the panel curves around. A flat region encloses nothing and
//!   is refused, as is a region whose normals cannot be made consistent (a Möbius strip).

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::{ElementFace, Error, Model, Result, check_coordinates};

/// Which side of its shell elements a set loads (module docs).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum ShellSide {
    /// Face 1 of every element: the side its normal points to.
    Positive {},
    /// Face 2 of every element: the side its normal points away from.
    Negative {},
    /// The side facing the enclosed volume.
    Inside {},
    /// The side facing away from the enclosed volume.
    Outside {},
    /// The side facing a point.
    Towards { point: [f64; 3] },
    /// The side facing away from a point.
    AwayFrom { point: [f64; 3] },
    /// The side facing an axis (through `point`, along `direction`).
    TowardsAxis { point: [f64; 3], direction: [f64; 3] },
    /// The side facing away from an axis.
    AwayFromAxis { point: [f64; 3], direction: [f64; 3] },
}

impl ShellSide {
    /// The name the side goes by in commands and messages.
    pub fn name(&self) -> &'static str {
        match self {
            ShellSide::Positive {} => "positive",
            ShellSide::Negative {} => "negative",
            ShellSide::Inside {} => "inside",
            ShellSide::Outside {} => "outside",
            ShellSide::Towards { .. } => "towards",
            ShellSide::AwayFrom { .. } => "away_from",
            ShellSide::TowardsAxis { .. } => "towards_axis",
            ShellSide::AwayFromAxis { .. } => "away_from_axis",
        }
    }

    /// Check its point and direction: finite coordinates within the model's range, and a
    /// direction that is not zero.
    pub fn validate(&self) -> Result<()> {
        match self {
            ShellSide::Positive {} | ShellSide::Negative {} | ShellSide::Inside {} | ShellSide::Outside {} => Ok(()),
            ShellSide::Towards { point } | ShellSide::AwayFrom { point } => check_coordinates(point),
            ShellSide::TowardsAxis { point, direction } | ShellSide::AwayFromAxis { point, direction } => {
                check_coordinates(point)?;
                check_coordinates(direction)?;
                if unit(*direction).is_none() {
                    return Err(Error::Invalid(format!("side `{}`: the axis direction must not be zero", self.name())));
                }
                Ok(())
            }
        }
    }
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add_scaled(a: [f64; 3], b: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]]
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

/// `a` over its length; `None` for no direction. One whose length squared is out of the range
/// where squares keep their digits is divided by its largest component first: below `least`, a square a last
/// digit of the largest one's is under the smallest number of full precision, and above `most` the sum of three
/// squares may pass the largest number there is.
fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let (least, most) = ((f64::MIN_POSITIVE / f64::EPSILON).sqrt(), (f64::MAX / 4.0).sqrt());
    let largest = a.iter().fold(0.0f64, |m, c| m.max(c.abs()));
    let a = if (least..=most).contains(&largest) { a } else { a.map(|c| c / largest) };
    let n = norm(a);
    (n > 0.0 && n.is_finite()).then(|| [a[0] / n, a[1] / n, a[2] / n])
}

/// One shell element, its positions measured from an origin of the caller's.
struct Shell {
    label: u32,
    corners: Vec<u32>,
    centre: [f64; 3],
    /// The centroid of its surface, which is not the mean of a tapered element's corners.
    centroid: [f64; 3],
    /// Its surface's area ∫ dA: more than the area vector's length on a curved or warped element.
    size: f64,
    /// The area vector ∫ n dA (its normal times its area).
    area: [f64; 3],
    /// ∫ (x − centre)·n dA: what a curved quadratic element encloses with its own centre, three
    /// times over. Zero for a linear element, which counts as its flat projection.
    bulge: f64,
    /// The farthest node from the centre.
    radius: f64,
    /// The largest distance of a node from the model's own origin: the size of the numbers the
    /// coordinates were rounded at.
    far: f64,
    quadratic: bool,
}

impl Shell {
    /// What the products of two edge vectors in the area vector are bounded by: edges are at most
    /// twice the radius, and the tangents of a quadratic element at most eight times (the sum of
    /// its shape functions' slopes).
    fn edge_product(&self) -> f64 {
        let reach = if self.quadratic { 8.0 } else { 2.0 };
        (reach * self.radius) * (reach * self.radius)
    }

    /// How far the element's area vector points towards `point`, or towards the nearest point of
    /// the axis through it along the unit vector `axis`, and what rounding can make of that when
    /// the point lies in the element's plane: the rounding of the area vector (a few ε times the
    /// edge products), of the projection on the axis (of the point and centre it starts from,
    /// however near the result), of the difference and of the dot product (Higham, Accuracy and
    /// Stability of Numerical Algorithms, 2nd ed., SIAM 2002, §3.1).
    fn facing(&self, point: [f64; 3], axis: Option<[f64; 3]>) -> (f64, f64) {
        let target = match axis {
            Some(u) => add_scaled(point, u, dot(sub(self.centre, point), u)),
            None => point,
        };
        let d = sub(target, self.centre);
        let from = norm(self.centre) + norm(target) + if axis.is_some() { norm(point) } else { 0.0 };
        let bound = 8.0 * f64::EPSILON * (norm(self.area) * (norm(d) + from) + self.edge_product() * norm(d));
        (dot(self.area, d), bound)
    }
}

/// The area vector ∫ n dA of a six-node triangle or eight-node quadrilateral `x` (positions from
/// any origin near it), ∫ x·n dA, the surface's centroid ∫ x dA / ∫ dA and its area ∫ dA (by the same
/// points: exact on a flat element). The first two integrands are polynomials of degree five at most in
/// each parameter, so three Gauss points a way are exact (on the triangle through the collapsed
/// square). `None` for another number of nodes. The shape functions are the standard ones
/// (Zienkiewicz, Taylor & Zhu, The Finite Element Method, 7th ed., 2013, ch. 6).
fn quadratic_patch(x: &[[f64; 3]]) -> Option<([f64; 3], f64, [f64; 3], f64)> {
    let g = 0.6f64.sqrt();
    let points = [(-g, 5.0 / 9.0), (0.0, 8.0 / 9.0), (g, 5.0 / 9.0)];
    let (mut area, mut moment, mut size, mut first) = ([0.0; 3], 0.0, 0.0, [0.0; 3]);
    for (a, wa) in points {
        for (b, wb) in points {
            // Per node: the shape function and its two slopes; and the point's weight.
            let (shape, w): (Vec<[f64; 3]>, f64) = match x.len() {
                6 => {
                    let r = (1.0 + a) / 2.0;
                    let s = (1.0 + b) / 2.0 * (1.0 - r);
                    let l = 1.0 - r - s;
                    let n = vec![
                        [l * (2.0 * l - 1.0), 1.0 - 4.0 * l, 1.0 - 4.0 * l],
                        [r * (2.0 * r - 1.0), 4.0 * r - 1.0, 0.0],
                        [s * (2.0 * s - 1.0), 0.0, 4.0 * s - 1.0],
                        [4.0 * l * r, 4.0 * (l - r), -4.0 * r],
                        [4.0 * r * s, 4.0 * s, 4.0 * r],
                        [4.0 * s * l, -4.0 * s, 4.0 * (l - s)],
                    ];
                    (n, wa * wb * (1.0 - r) / 4.0)
                }
                8 => {
                    let corner = |p: f64, q: f64| {
                        let (u, v) = (p * a, q * b);
                        [(1.0 + u) * (1.0 + v) * (u + v - 1.0) / 4.0, p * (1.0 + v) * (2.0 * u + v) / 4.0, q * (1.0 + u) * (u + 2.0 * v) / 4.0]
                    };
                    // The middle of the side at b = q, and of the side at a = p.
                    let along_a = |q: f64| [(1.0 - a * a) * (1.0 + q * b) / 2.0, -a * (1.0 + q * b), q * (1.0 - a * a) / 2.0];
                    let along_b = |p: f64| [(1.0 + p * a) * (1.0 - b * b) / 2.0, p * (1.0 - b * b) / 2.0, -b * (1.0 + p * a)];
                    let n = vec![
                        corner(-1.0, -1.0),
                        corner(1.0, -1.0),
                        corner(1.0, 1.0),
                        corner(-1.0, 1.0),
                        along_a(-1.0),
                        along_b(1.0),
                        along_a(1.0),
                        along_b(-1.0),
                    ];
                    (n, wa * wb)
                }
                _ => return None,
            };
            let (mut at, mut da, mut db) = ([0.0; 3], [0.0; 3], [0.0; 3]);
            for (p, [n, na, nb]) in x.iter().zip(shape) {
                at = add_scaled(at, *p, n);
                da = add_scaled(da, *p, na);
                db = add_scaled(db, *p, nb);
            }
            let normal = cross(da, db);
            area = add_scaled(area, normal, w);
            moment += w * dot(at, normal);
            size += w * norm(normal);
            first = add_scaled(first, at, w * norm(normal));
        }
    }
    let centroid = if size > 0.0 { first.map(|c| c / size) } else { [0.0; 3] };
    Some((area, moment, centroid, size))
}

/// The signed volume the region of `shells` encloses with every normal turned like its first's
/// (`agrees`, per shell), measured from its area centroid (module docs): positive when the
/// first's normal points out. `None` when it is within what rounding can make of it: a flat region,
/// which encloses nothing.
fn enclosed_volume(shells: &[Shell], agrees: &[bool]) -> Option<f64> {
    let sign = |i: usize| if agrees.get(i).copied().unwrap_or(true) { 1.0 } else { -1.0 };
    let total: f64 = shells.iter().map(|s| s.size).sum();
    let centroid = if total > 0.0 { shells.iter().fold([0.0; 3], |c, s| add_scaled(c, s.centroid, s.size / total)) } else { [0.0; 3] };
    let reach = norm(centroid) + shells.iter().map(|s| norm(s.centre) + s.radius).fold(0.0, f64::max);
    let (mut volume, mut magnitude, mut extent, mut far) = (0.0, 0.0, 0.0f64, 0.0f64);
    for (i, s) in shells.iter().enumerate() {
        let d = sub(s.centre, centroid);
        volume += sign(i) * (dot(s.area, d) + s.bulge) / 3.0;
        // What rounding can make of a term that is zero on a flat region: the area vector's
        // components are products of edges, each off by a few ε times that product; the offset
        // from the centroid is off by a few ε times the positions it is taken from (the centres
        // and their weighted mean, measured from an origin on the shells); and the dot product adds
        // its own (Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed., SIAM 2002,
        // §3.1).
        magnitude += (norm(s.area) + s.edge_product()) * (norm(d) + reach + s.radius) / 3.0;
        extent = extent.max(norm(d) + s.radius);
        far = far.max(s.far);
    }
    // A flat region gives a volume within that rounding, summed over the region (n ε Σ|terms|,
    // Higham §4.2), and within what the rounding of its nodes' own coordinates (ε times their
    // distance from the model's origin) moves: that sweeps the surface and the cone from the
    // centroid to its rim, whatever the number of elements.
    let arithmetic = (shells.len() as f64 + 16.0) * f64::EPSILON * magnitude;
    let coordinates = 8.0 * f64::EPSILON * far * (total + extent * extent);
    let bound = (arithmetic + coordinates).max(f64::MIN_POSITIVE);
    (volume.abs() > bound).then_some(volume)
}

/// A loop of free edges of a loaded surface (an opening): its centre and its vector area
/// ½ ∮ x × dx, run the way the faces beside it run their corners.
pub(crate) struct OpenLoop {
    pub centre: [f64; 3],
    pub area: [f64; 3],
}

/// An edge as a face runs it: from, to and its mid-side node.
type FaceEdge = (u32, u32, Option<u32>);

/// The most work cutting free edges at the corners on them may take: a corner compared with an
/// edge counts one, a cut made [`CUT_COST`] for the piece it stores. A second's work and some
/// hundred megabytes, reached only by a surface with tens of thousands of free edges side by side.
const MAX_CUT_WORK: usize = 100_000_000;
const CUT_COST: usize = 32;

/// The most faces along one edge whose curves are compared pair by pair ([`lone_curves`]).
const PAIRED_CURVES: usize = 32;

/// The whole numbers up to here are all floats, each apart from the next: 2^53.
const WHOLE_NUMBERS: f64 = (1u64 << f64::MANTISSA_DIGITS) as f64;

/// Of the curves between two corners, given by their middles, which run alone: no other's middle
/// is within `tolerance`. Past [`PAIRED_CURVES`] of them, more than a junction of plates has, the
/// middles are sorted into cells half the tolerance wide: two in one cell are within it, and one
/// alone in its cell is compared only with the cells it reaches, so the work stays in proportion
/// to their number.
fn lone_curves(middles: &[[f64; 3]], tolerance: f64) -> Vec<bool> {
    if middles.len() <= PAIRED_CURVES {
        let near = |i: usize, p: &[f64; 3]| middles.iter().enumerate().any(|(j, q)| i != j && norm(sub(*p, *q)) <= tolerance);
        return middles.iter().enumerate().map(|(i, p)| !near(i, p)).collect();
    }
    let cell = 0.5 * tolerance;
    let widest = middles.iter().flatten().fold(0.0f64, |m, c| m.max(c.abs()));
    // The cells' numbers are ones a float tells apart.
    if cell > 0.0 && widest / cell < WHOLE_NUMBERS {
        let of = |p: &[f64; 3]| p.map(|c| (c / cell).floor() as i64);
        let mut cells: BTreeMap<[i64; 3], Vec<[f64; 3]>> = BTreeMap::new();
        for p in middles {
            cells.entry(of(p)).or_default().push(*p);
        }
        let reached = || (-2i64..=2).flat_map(|i| (-2i64..=2).flat_map(move |j| (-2i64..=2).map(move |k| [i, j, k])));
        let lone = |p: &[f64; 3]| {
            let c = of(p);
            cells.get(&c).is_none_or(|own| own.len() == 1)
                && !reached().filter(|d| *d != [0i64; 3]).any(|d: [i64; 3]| {
                    let there = cells.get(&[c[0] + d[0], c[1] + d[1], c[2] + d[2]]);
                    there.is_some_and(|there| there.iter().any(|q| norm(sub(*p, *q)) <= tolerance))
                })
        };
        return middles.iter().map(lone).collect();
    }
    // A tolerance below the coordinates' own rounding: middles at exactly one place. Adding 0
    // makes −0 and 0 one place.
    let place = |p: &[f64; 3]| p.map(|c| (c + 0.0).to_bits());
    let mut at: BTreeMap<[u64; 3], usize> = BTreeMap::new();
    for p in middles {
        *at.entry(place(p)).or_default() += 1;
    }
    middles.iter().map(|p| at.get(&place(p)).copied() == Some(1)).collect()
}

/// The vector area ½ ∫ x × dx of one edge from `a` to `b`, straight or the quadratic curve
/// through the mid-side node `m` (points relative to any origin). On the quadratic curve
/// x(t) = a (1 − t)(1 − 2t) + 4 m t (1 − t) + b t (2t − 1), x × x' is a cubic in t, so Simpson's
/// rule over t ∈ [0, 1] is exact; on a straight edge it gives ½ a × b.
fn segment_area(a: [f64; 3], m: Option<[f64; 3]>, b: [f64; 3]) -> [f64; 3] {
    let Some(m) = m else {
        let c = cross(a, b);
        return [c[0] / 2.0, c[1] / 2.0, c[2] / 2.0];
    };
    let comb = |ka: f64, km: f64, kb: f64| [ka * a[0] + km * m[0] + kb * b[0], ka * a[1] + km * m[1] + kb * b[1], ka * a[2] + km * m[2] + kb * b[2]];
    // x' at t = 0, ½ and 1.
    let (d0, dh, d1) = (comb(-3.0, 4.0, -1.0), sub(b, a), comb(1.0, -4.0, 3.0));
    let s = add_scaled(add_scaled(cross(a, d0), cross(m, dh), 4.0), cross(b, d1), 1.0);
    [s[0] / 12.0, s[1] / 12.0, s[2] / 12.0]
}

/// Whether all `points` lie on one line, within the rounding of their coordinates: such a loop
/// encloses no area. (A loop of zero vector area need not: a figure eight's lobes cancel.)
fn collinear(points: &[[f64; 3]]) -> bool {
    let Some(&p) = points.first() else { return true };
    let (far, along) = points.iter().map(|q| sub(*q, p)).fold((0.0, [0.0; 3]), |(f, u), d| if norm(d) > f { (norm(d), d) } else { (f, u) });
    let Some(u) = unit(along) else { return true };
    let bound = 8.0 * f64::EPSILON * (norm(p) + far);
    points.iter().all(|q| norm(cross(sub(*q, p), u)) <= bound)
}

/// The labels of the first few elements, for a message.
fn listed(labels: &[u32]) -> String {
    const SHOWN: usize = 5;
    let shown: Vec<String> = labels.iter().take(SHOWN).map(u32::to_string).collect();
    match labels.len().saturating_sub(SHOWN) {
        0 => shown.join(", "),
        more => format!("{} and {more} more", shown.join(", ")),
    }
}

impl Model {
    /// A shell element, its positions measured from `origin`.
    fn shell(&self, label: u32, origin: [f64; 3]) -> std::result::Result<Shell, String> {
        let e = self.elements.get(&label).ok_or_else(|| format!("element {label} is not in the mesh"))?;
        // A tet has four corners too: only a 2D element is a shell.
        if e.kind.dimension() != 2 {
            return Err(format!("element {label} ({}) is not a shell", e.kind.name()));
        }
        let corners: Vec<u32> = e.nodes.get(..e.kind.corner_count()).map(<[u32]>::to_vec).unwrap_or_default();
        let mut far = 0.0f64;
        let mut xyz = Vec::with_capacity(e.nodes.len());
        for n in &e.nodes {
            let p = self.nodes.get(n).map(|p| p.xyz).ok_or_else(|| format!("node {n} is missing"))?;
            far = far.max(norm(p));
            xyz.push(sub(p, origin));
        }
        let quadratic = e.kind.is_quadratic();
        // A quadratic element's centre is its shape functions' mean (corners 0 and mid-sides ⅓ on
        // the triangle, −1/12 and ⅓ on the quadrilateral), which follows its curve.
        let (corner, mid) = match (quadratic, corners.len()) {
            (true, 3) => (0.0, 1.0 / 3.0),
            (true, _) => (-1.0 / 12.0, 1.0 / 3.0),
            (false, n) => (1.0 / n.max(1) as f64, 0.0),
        };
        let centre = xyz.iter().enumerate().fold([0.0; 3], |s, (i, p)| add_scaled(s, *p, if i < corners.len() { corner } else { mid }));
        let half = |v: [f64; 3]| [v[0] / 2.0, v[1] / 2.0, v[2] / 2.0];
        let (area, bulge, centroid, size) = match xyz.as_slice() {
            [a, b, c] => {
                let area = half(cross(sub(*b, *a), sub(*c, *a)));
                (area, 0.0, centre, norm(area))
            }
            // A quadrilateral's area vector is half the cross product of its diagonals, exact for
            // a warped one too (its projection on every plane). Its surface is the eight-node
            // one's with the edges' middles for mid-side nodes: both map the square alike.
            [a, b, c, d] => {
                let area = half(cross(sub(*c, *a), sub(*d, *b)));
                let [a, b, c, d] = [a, b, c, d].map(|p| sub(*p, centre));
                let middle = |p: [f64; 3], q: [f64; 3]| half(add_scaled(p, q, 1.0));
                let (_, _, middle, size) = quadratic_patch(&[a, b, c, d, middle(a, b), middle(b, c), middle(c, d), middle(d, a)])
                    .ok_or_else(|| format!("element {label} ({}) is not a shell", e.kind.name()))?;
                (area, 0.0, add_scaled(centre, middle, 1.0), size)
            }
            // A quadratic element is integrated over its curved surface, from its own centre.
            curved => {
                let local: Vec<[f64; 3]> = curved.iter().map(|p| sub(*p, centre)).collect();
                let (area, bulge, middle, size) =
                    quadratic_patch(&local).ok_or_else(|| format!("element {label} ({}) is not a shell", e.kind.name()))?;
                (area, bulge, add_scaled(centre, middle, 1.0), size)
            }
        };
        let radius = xyz.iter().map(|p| norm(sub(*p, centre))).fold(0.0, f64::max);
        Ok(Shell { label, corners, centre, centroid, size, area, bulge, radius, far, quadratic })
    }

    /// The shell elements `labels`, their positions measured from the first one's first node, so
    /// a small surface far from the model's origin keeps its digits.
    fn local_shells(&self, labels: &[u32]) -> std::result::Result<Vec<Shell>, String> {
        let first = labels.first().and_then(|l| self.elements.get(l)).and_then(|e| e.nodes.first()).and_then(|n| self.nodes.get(n));
        let origin = first.map_or([0.0; 3], |n| n.xyz);
        labels.iter().map(|&l| self.shell(l, origin)).collect()
    }

    /// The volume the region `members` of `shells` encloses ([`enclosed_volume`], `agrees` per
    /// shell), measured from its own first node: from another region's, however far, a small one's
    /// volume would drown in the rounding of the distance between them.
    fn region_volume(&self, shells: &[Shell], members: &[usize], agrees: &[bool]) -> std::result::Result<Option<f64>, String> {
        let (labels, turned): (Vec<u32>, Vec<bool>) =
            members.iter().filter_map(|&i| Some((shells.get(i)?.label, agrees.get(i).copied().unwrap_or(true)))).unzip();
        Ok(enclosed_volume(&self.local_shells(&labels)?, &turned))
    }

    /// The faces on `side` of the shell elements `shells`; the error says why the side could not
    /// be decided and on which elements (module docs).
    pub(crate) fn shell_side_faces(&self, shells: &[u32], side: &ShellSide) -> std::result::Result<Vec<ElementFace>, String> {
        let face = |element: u32, positive: bool| ElementFace { element, face: if positive { 1 } else { 2 } };
        let name = side.name();
        match side {
            ShellSide::Positive {} => Ok(shells.iter().map(|&e| face(e, true)).collect()),
            ShellSide::Negative {} => Ok(shells.iter().map(|&e| face(e, false)).collect()),
            ShellSide::Towards { point }
            | ShellSide::AwayFrom { point }
            | ShellSide::TowardsAxis { point, .. }
            | ShellSide::AwayFromAxis { point, .. } => {
                let away = matches!(side, ShellSide::AwayFrom { .. } | ShellSide::AwayFromAxis { .. });
                let axis = match side {
                    ShellSide::TowardsAxis { direction, .. } | ShellSide::AwayFromAxis { direction, .. } => {
                        Some(unit(*direction).ok_or_else(|| format!("side `{name}`: the axis direction must not be zero"))?)
                    }
                    _ => None,
                };
                let mut out = Vec::with_capacity(shells.len());
                let mut undecided = Vec::new();
                for &label in shells {
                    // Within the rounding, the point lies in the element's plane: no side faces it.
                    let (facing, bound) = self.shell(label, [0.0; 3])?.facing(*point, axis);
                    if !(facing.abs() > bound) {
                        undecided.push(label);
                        continue;
                    }
                    out.push(face(label, (facing > 0.0) != away));
                }
                if undecided.is_empty() {
                    Ok(out)
                } else {
                    let what = if axis.is_some() { "the axis passes through their plane" } else { "the point lies in their plane" };
                    Err(format!("side `{name}`: elements {} face neither way ({what}); choose another point", listed(&undecided)))
                }
            }
            ShellSide::Inside {} | ShellSide::Outside {} => self.enclosed_side_faces(shells, matches!(side, ShellSide::Inside {})),
        }
    }

    /// The openings of a surface of element faces: the loops of the edges that one face alone
    /// runs (an edge two or more faces share is not free; faces that share its corners but curve
    /// through mid-side nodes at different places do not share it, and leave the gap between the
    /// curves open; a linear face's edge is straight, so it runs through the chord's middle). By Stokes' theorem the faces' summed
    /// area vector Σ n dA equals the loops' summed vector area, so a uniform pressure p on the
    /// faces pushes a net force −p Σ area: zero on a closed surface, p × each opening's area on an
    /// open one. The edges of quadratic faces are the curves through their mid-side nodes, as in
    /// the pressure's integration. A loop whose points all lie on one line (a T-junction node on
    /// an edge of a closed surface) encloses nothing and is no opening. `None` when the free edges
    /// are too many to tell which run along each other ([`MAX_CUT_WORK`]).
    pub(crate) fn open_loops(&self, faces: &[ElementFace]) -> Option<Vec<OpenLoop>> {
        let xyz = |n: u32| self.nodes.get(&n).map(|p| p.xyz);
        // A mid-side node in the middle of its chord leaves the edge straight.
        let curved = |a: u32, b: u32, m: &u32| {
            let (Some(a), Some(b), Some(m)) = (xyz(a), xyz(b), xyz(*m)) else { return false };
            let chord = [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0, (a[2] + b[2]) / 2.0];
            norm(sub(m, chord)) > 16.0 * f64::EPSILON * (norm(a) + norm(b))
        };
        // Per undirected corner edge, the faces running it: from, to and the mid-side node.
        let mut edges: BTreeMap<(u32, u32), Vec<FaceEdge>> = BTreeMap::new();
        for f in faces {
            let nodes = self.face_nodes(*f).unwrap_or_default();
            // A face lists its corners, then for a quadratic element as many mid-side nodes, the
            // k-th on the edge from corner k to corner k + 1 ([`crate::ElementKind::faces`]).
            let quadratic = self.elements.get(&f.element).is_some_and(|e| e.kind.is_quadratic());
            let n = if quadratic { nodes.len() / 2 } else { nodes.len() };
            let (corners, mids) = nodes.split_at_checked(n).unwrap_or_default();
            for k in 0..n {
                let (Some(&a), Some(&b)) = (corners.get(k), corners.get((k + 1) % n)) else { continue };
                let mid = if quadratic { mids.get(k).copied().filter(|m| curved(a, b, m)) } else { None };
                if a != b {
                    edges.entry((a.min(b), a.max(b))).or_default().push((a, b, mid));
                }
            }
        }
        // A straight edge that runs through corners of other free edges (a coarse side on a finer
        // one) is cut there, so that it meets the finer side's pieces as they are.
        let mut next: BTreeMap<u32, Vec<(u32, Option<u32>)>> = BTreeMap::new();
        // Per straight piece, by its corners: how many more times it is run up than down. Runs
        // opposite ways close it; runs the same way (two surfaces side by side) add.
        let mut runs: BTreeMap<(u32, u32), i64> = BTreeMap::new();
        for (a, b, m) in self.cut_at_corners(&self.lone_edges(&edges), MAX_CUT_WORK)? {
            if m.is_some() {
                next.entry(a).or_default().push((b, m));
            } else {
                *runs.entry((a.min(b), a.max(b))).or_default() += if a < b { 1 } else { -1 };
            }
        }
        for ((low, high), up) in runs {
            let (a, b) = if up > 0 { (low, high) } else { (high, low) };
            for _ in 0..up.unsigned_abs() {
                next.entry(a).or_default().push((b, None));
            }
        }
        let starts: Vec<u32> = next.keys().copied().collect();
        let mut out = Vec::new();
        for start in starts {
            while let Some((first, mid)) = next.get_mut(&start).and_then(Vec::pop) {
                // The walk so far, and where in it each corner is left from.
                let mut chain = vec![(start, first, mid)];
                let mut left_at = BTreeMap::from([(start, 0usize)]);
                let mut current = first;
                // Each turn takes a free edge, once each, or is the last.
                loop {
                    // Back at a corner of the walk: the edges since are an opening of their own
                    // (two that touch at a corner are two), and the walk goes on from there.
                    if let Some(&k) = left_at.get(&current) {
                        let round = chain.split_off(k);
                        for (a, _, _) in &round {
                            left_at.remove(a);
                        }
                        out.extend(self.open_loop(&round));
                        if chain.is_empty() {
                            break;
                        }
                    }
                    let Some((n, m)) = next.get_mut(&current).and_then(Vec::pop) else {
                        // A walk that stopped short is closed by a straight segment.
                        chain.push((current, start, None));
                        out.extend(self.open_loop(&chain));
                        break;
                    };
                    left_at.insert(current, chain.len());
                    chain.push((current, n, m));
                    current = n;
                }
            }
        }
        Some(out)
    }

    /// Of the edges `edges` (the faces running each, by its corners), those one face alone runs.
    /// Two uses of an edge between the same corners run the same curve when their middles are at
    /// one place within the rounding of the coordinates (one mid-side node, or two there).
    fn lone_edges(&self, edges: &BTreeMap<(u32, u32), Vec<FaceEdge>>) -> Vec<FaceEdge> {
        let xyz = |n: u32| self.nodes.get(&n).map(|p| p.xyz);
        let mut out = Vec::new();
        for (&(a, b), users) in edges {
            let (a, b) = (xyz(a).unwrap_or_default(), xyz(b).unwrap_or_default());
            let chord = [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0, (a[2] + b[2]) / 2.0];
            let middles: Vec<[f64; 3]> = users.iter().map(|u| u.2.and_then(xyz).unwrap_or(chord)).collect();
            let lone = lone_curves(&middles, 16.0 * f64::EPSILON * (norm(a) + norm(b)));
            out.extend(users.iter().zip(lone).filter(|(_, lone)| *lone).map(|(user, _)| *user));
        }
        out
    }

    /// The free edges `free` with each straight one cut at the corners of the others that lie on
    /// it within the rounding of the coordinates; `None` when that takes more than `budget`
    /// ([`MAX_CUT_WORK`]).
    fn cut_at_corners(&self, free: &[FaceEdge], budget: usize) -> Option<Vec<FaceEdge>> {
        let xyz = |n: u32| self.nodes.get(&n).map(|p| p.xyz);
        let corners: BTreeSet<u32> = free.iter().flat_map(|e| [e.0, e.1]).collect();
        let mut along_x: Vec<([f64; 3], u32)> = corners.into_iter().filter_map(|n| Some((xyz(n)?, n))).collect();
        along_x.sort_by(|p, q| p.0[0].total_cmp(&q.0[0]).then(p.1.cmp(&q.1)));
        let (mut out, mut work) = (Vec::with_capacity(free.len()), 0usize);
        for &(a, b, m) in free {
            let (Some(p), Some(q), None) = (xyz(a), xyz(b), m) else {
                out.push((a, b, m));
                continue;
            };
            let near = 16.0 * f64::EPSILON * (norm(p) + norm(q));
            let (d, length) = (sub(q, p), norm(sub(q, p)));
            let from = along_x.partition_point(|c| c.0[0] < p[0].min(q[0]) - near);
            let mut on: Vec<(f64, u32)> = Vec::new();
            for &(x, n) in along_x.iter().skip(from).take_while(|c| c.0[0] <= p[0].max(q[0]) + near) {
                work = work.saturating_add(1);
                if work > budget {
                    return None;
                }
                let t = dot(sub(x, p), d) / (length * length);
                let inside = t * length > near && (1.0 - t) * length > near;
                if n != a && n != b && inside && norm(sub(x, add_scaled(p, d, t))) <= near {
                    on.push((t, n));
                    work = work.saturating_add(CUT_COST);
                }
            }
            on.sort_by(|s, t| s.0.total_cmp(&t.0).then(s.1.cmp(&t.1)));
            let mut last = a;
            for (_, n) in on {
                out.push((last, n, None));
                last = n;
            }
            out.push((last, b, None));
        }
        Some(out)
    }

    /// The opening the closed walk `chain` bounds (its edges: from, to and mid-side node); `None`
    /// when it encloses nothing.
    fn open_loop(&self, chain: &[FaceEdge]) -> Option<OpenLoop> {
        let xyz = |n: u32| self.nodes.get(&n).map(|p| p.xyz);
        let corners: Vec<[f64; 3]> = chain.iter().filter_map(|&(a, _, _)| xyz(a)).collect();
        let points: Vec<[f64; 3]> = corners.iter().copied().chain(chain.iter().filter_map(|&(_, _, m)| m.and_then(xyz))).collect();
        if corners.len() < 2 || collinear(&points) {
            return None;
        }
        let k = 1.0 / corners.len() as f64;
        let centre = corners.iter().fold([0.0; 3], |c, p| add_scaled(c, *p, k));
        let mut area = [0.0; 3];
        for &(a, b, m) in chain {
            let (Some(a), Some(b)) = (xyz(a), xyz(b)) else { continue };
            let m = m.and_then(xyz);
            area = add_scaled(area, segment_area(sub(a, centre), m.map(|m| sub(m, centre)), sub(b, centre)), 1.0);
        }
        Some(OpenLoop { centre, area })
    }

    /// The faces of `shells` facing the volume they enclose (`inside`) or away from it.
    fn enclosed_side_faces(&self, shells: &[u32], inside: bool) -> std::result::Result<Vec<ElementFace>, String> {
        let name = if inside { "inside" } else { "outside" };
        let shells = self.local_shells(shells)?;
        // Per undirected edge, the elements running it and whether each runs it from its smaller
        // node.
        let mut edges: BTreeMap<(u32, u32), Vec<(usize, bool)>> = BTreeMap::new();
        for (i, s) in shells.iter().enumerate() {
            let n = s.corners.len();
            for k in 0..n {
                let (Some(&a), Some(&b)) = (s.corners.get(k), s.corners.get((k + 1) % n)) else { continue };
                if a != b {
                    edges.entry((a.min(b), a.max(b))).or_default().push((i, a < b));
                }
            }
        }
        // Neighbours across manifold edges: the same orientation when they run the edge in
        // opposite directions.
        let mut next: Vec<Vec<(usize, bool)>> = vec![Vec::new(); shells.len()];
        for users in edges.values() {
            if let [(i, up_i), (j, up_j)] = users.as_slice()
                && i != j
            {
                let same = up_i != up_j;
                if let Some(v) = next.get_mut(*i) {
                    v.push((*j, same));
                }
                if let Some(v) = next.get_mut(*j) {
                    v.push((*i, same));
                }
            }
        }
        // Orientation of each element relative to its region's first: true when it agrees.
        let mut agrees: Vec<Option<bool>> = vec![None; shells.len()];
        let mut turned = vec![true; shells.len()];
        let mut out = Vec::with_capacity(shells.len());
        for seed in 0..shells.len() {
            if agrees.get(seed).copied().flatten().is_some() {
                continue;
            }
            if let Some(a) = agrees.get_mut(seed) {
                *a = Some(true);
            }
            let mut region = vec![seed];
            let mut consistent = true;
            let mut k = 0;
            while let Some(&f) = region.get(k) {
                k += 1;
                let here = agrees.get(f).copied().flatten().unwrap_or(true);
                for &(g, same) in next.get(f).map(Vec::as_slice).unwrap_or(&[]) {
                    let want = if same { here } else { !here };
                    match agrees.get(g).copied().flatten() {
                        None => {
                            if let Some(a) = agrees.get_mut(g) {
                                *a = Some(want);
                            }
                            region.push(g);
                        }
                        Some(had) if had != want => consistent = false,
                        Some(_) => {}
                    }
                }
            }
            let labels: Vec<u32> = region.iter().filter_map(|&i| shells.get(i).map(|s| s.label)).collect();
            if !consistent {
                return Err(format!(
                    "side `{name}`: the normals of the region of elements {} cannot be made to agree (a one-sided surface), so it has no inside",
                    listed(&labels)
                ));
            }
            for &i in &region {
                if let Some(t) = turned.get_mut(i) {
                    *t = agrees.get(i).copied().flatten().unwrap_or(true);
                }
            }
            let Some(volume) = self.region_volume(&shells, &region, &turned)? else {
                return Err(format!(
                    "side `{name}`: the region of elements {} is flat and encloses no volume; choose a side towards a point or an axis, or positive or negative",
                    listed(&labels)
                ));
            };
            // An element's normal points out when it agrees with the seed and the seed's normals
            // enclose a positive volume, or neither. The inside is then its face 2.
            let seed_out = volume > 0.0;
            for &i in &region {
                let Some(s) = shells.get(i) else { continue };
                let points_out = turned.get(i).copied().unwrap_or(true) == seed_out;
                out.push(ElementFace { element: s.label, face: if points_out == inside { 2 } else { 1 } });
            }
        }
        out.sort_unstable();
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{ElementKind, Set};

    /// The six faces of the unit cube as quad4 shells, each with its normal pointing out, except
    /// those in `inward`, numbered the other way.
    fn cube(inward: &[u32]) -> Model {
        let mut m = Model::default();
        let mut label = 1;
        for z in [0.0, 1.0] {
            for (x, y) in [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] {
                m.set_node(label, [x, y, z]).unwrap();
                label += 1;
            }
        }
        // Corners counter-clockwise seen from outside.
        let faces: [[u32; 4]; 6] = [[1, 4, 3, 2], [5, 6, 7, 8], [1, 2, 6, 5], [2, 3, 7, 6], [3, 4, 8, 7], [4, 1, 5, 8]];
        for (e, f) in (1..).zip(faces) {
            let nodes: Vec<u32> = if inward.contains(&e) { f.iter().rev().copied().collect() } else { f.to_vec() };
            m.set_element(e, ElementKind::Quad4, nodes).unwrap();
        }
        m
    }

    fn faces_on(m: &mut Model, elements: Vec<u32>, side: ShellSide) -> std::result::Result<Vec<ElementFace>, String> {
        let _ = m.remove_set("S");
        m.add_set("S", Set { elements, side: Some(side), ..Set::default() }).unwrap();
        m.resolve_set("S").map(|r| r.faces).map_err(|e| e.to_string())
    }

    fn face(element: u32, face: u8) -> ElementFace {
        ElementFace { element, face }
    }

    /// On a closed box of outward shells the inside is face 2 throughout; with two faces
    /// numbered inward, their inside is face 1. Towards the centre agrees, and the outside and
    /// away from the centre are the other faces.
    #[test]
    fn the_inside_of_a_closed_box_is_found_whatever_way_its_faces_turn() {
        let mut m = cube(&[2, 5]);
        let all: Vec<u32> = (1..=6).collect();
        let inside = faces_on(&mut m, all.clone(), ShellSide::Inside {}).unwrap();
        let expected: Vec<ElementFace> = all.iter().map(|&e| face(e, if [2, 5].contains(&e) { 1 } else { 2 })).collect();
        assert_eq!(inside, expected);
        assert_eq!(faces_on(&mut m, all.clone(), ShellSide::Towards { point: [0.5, 0.5, 0.5] }).unwrap(), expected);
        let outside: Vec<ElementFace> = expected.iter().map(|f| face(f.element, 3 - f.face)).collect();
        assert_eq!(faces_on(&mut m, all.clone(), ShellSide::Outside {}).unwrap(), outside);
        assert_eq!(faces_on(&mut m, all, ShellSide::AwayFrom { point: [0.5, 0.5, 0.5] }).unwrap(), outside);
    }

    /// A box with its top left out (an opening) still has an inside: the side it encloses.
    #[test]
    fn an_open_box_still_has_an_inside() {
        let mut m = cube(&[]);
        let open: Vec<u32> = vec![1, 3, 4, 5, 6];
        let inside = faces_on(&mut m, open.clone(), ShellSide::Inside {}).unwrap();
        assert_eq!(inside, open.iter().map(|&e| face(e, 2)).collect::<Vec<_>>());
    }

    /// The side of a vertical box's walls towards its vertical axis is the inside.
    #[test]
    fn towards_an_axis_faces_the_axis() {
        let mut m = cube(&[4]);
        let walls: Vec<u32> = vec![3, 4, 5, 6];
        let side = ShellSide::TowardsAxis { point: [0.5, 0.5, -3.0], direction: [0.0, 0.0, 2.0] };
        assert_eq!(faces_on(&mut m, walls.clone(), side).unwrap(), vec![face(3, 2), face(4, 1), face(5, 2), face(6, 2)]);
        let away = ShellSide::AwayFromAxis { point: [0.5, 0.5, 0.0], direction: [0.0, 0.0, 1.0] };
        assert_eq!(faces_on(&mut m, walls, away).unwrap(), vec![face(3, 1), face(4, 2), face(5, 1), face(6, 1)]);
    }

    /// Positive and negative take face 1 and face 2 of every shell as numbered.
    #[test]
    fn positive_and_negative_follow_the_element_normal() {
        let mut m = cube(&[2]);
        assert_eq!(faces_on(&mut m, vec![1, 2], ShellSide::Positive {}).unwrap(), vec![face(1, 1), face(2, 1)]);
        assert_eq!(faces_on(&mut m, vec![1, 2], ShellSide::Negative {}).unwrap(), vec![face(1, 2), face(2, 2)]);
    }

    /// A flat region has no inside, a point in an element's plane faces neither side, and a
    /// zero axis is refused when the set is defined: each is an error naming the elements, never
    /// a guess.
    #[test]
    fn an_undecided_side_is_refused() {
        let mut m = cube(&[]);
        let e = faces_on(&mut m, vec![1], ShellSide::Inside {}).unwrap_err();
        assert!(e.contains("flat") && e.contains("elements 1"), "{e}");
        let e = faces_on(&mut m, vec![1, 2], ShellSide::Towards { point: [3.0, 4.0, 0.0] }).unwrap_err();
        assert!(e.contains("elements 1 ") && e.contains("plane"), "{e}");
        let zero = ShellSide::TowardsAxis { point: [0.0; 3], direction: [0.0; 3] };
        assert!(m.add_set("Z", Set { elements: vec![1], side: Some(zero), ..Set::default() }).is_err());
        let far = ShellSide::Towards { point: [f64::NAN, 0.0, 0.0] };
        assert!(m.add_set("N", Set { elements: vec![1], side: Some(far), ..Set::default() }).is_err());
    }

    /// Two triangles in one tilted plane enclose nothing, whatever the rounding of their
    /// coordinates: the region is refused as flat.
    #[test]
    fn a_tilted_flat_region_is_refused() {
        let mut m = Model::default();
        for (n, p) in (1..).zip([[0.0, 0.0, 0.0], [2.0, 1.0, 5.0], [3.0, 3.0, 10.0], [1.0, 2.0, 5.0]]) {
            m.set_node(n, p).unwrap();
        }
        m.set_element(1, ElementKind::Tri3, vec![1, 2, 3]).unwrap();
        m.set_element(2, ElementKind::Tri3, vec![1, 3, 4]).unwrap();
        let e = faces_on(&mut m, vec![1, 2], ShellSide::Inside {}).unwrap_err();
        assert!(e.contains("flat"), "{e}");
    }

    /// A quadratic panel whose corners lie in one plane but whose mid-side nodes bulge out of it is
    /// curved, not flat: its inside is the side it curves around. With the mid-side nodes in the
    /// plane it is flat, tilted or not.
    #[test]
    fn a_curved_quadratic_panel_has_an_inside() {
        let tri = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5]];
        let quad = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.5, 0.0], [1.0, 0.5], [0.5, 1.0], [0.0, 0.5]];
        for (kind, points) in [(ElementKind::Tri6, tri.as_slice()), (ElementKind::Quad8, quad.as_slice())] {
            for (bow, up) in [(0.1, true), (-0.1, false)] {
                let mut m = Model::default();
                for (i, (n, [x, y])) in (1..).zip(points.iter().copied()).enumerate() {
                    m.set_node(n, [x, y, if i < kind.corner_count() { 0.0 } else { bow }]).unwrap();
                }
                m.set_element(1, kind, (1..).take(points.len()).collect()).unwrap();
                // Bulging along its normal, the element curves around its face 2.
                let inside = if up { 2 } else { 1 };
                assert_eq!(faces_on(&mut m, vec![1], ShellSide::Inside {}).unwrap(), vec![face(1, inside)], "{kind:?} {bow}");
                assert_eq!(faces_on(&mut m, vec![1], ShellSide::Outside {}).unwrap(), vec![face(1, 3 - inside)], "{kind:?} {bow}");
            }
            for [p, q] in [[0.0, 0.0], [0.3, 0.7]] {
                let mut m = Model::default();
                for (n, [x, y]) in (1..).zip(points.iter().copied()) {
                    m.set_node(n, [x, y, p * x + q * y]).unwrap();
                }
                m.set_element(1, kind, (1..).take(points.len()).collect()).unwrap();
                let e = faces_on(&mut m, vec![1], ShellSide::Inside {}).unwrap_err();
                assert!(e.contains("flat"), "{kind:?} {e}");
            }
        }
    }

    /// A point on an element's own edge, and an axis in its plane given by a far point, lie in its
    /// plane: refused, not decided by the rounding of the area vector or of the projection.
    #[test]
    fn a_point_or_axis_in_the_plane_is_refused_whatever_the_rounding() {
        let mut m = Model::default();
        let k = f64::from(1u32 << 27);
        let b = [97_285_283.0 / k, 83_977_842.0 / k, 95_511_607.0 / k];
        let c = [97_297_130.0 / k, 84_020_632.0 / k, 95_469_435.0 / k];
        for (n, p) in (1..).zip([[0.0; 3], b, c, [1.0, 0.0, 3.0], [0.0, 1.0, 0.0], [-1.0, -1.0, -3.0]]) {
            m.set_node(n, p).unwrap();
        }
        m.set_element(1, ElementKind::Tri3, vec![1, 2, 3]).unwrap();
        m.set_element(2, ElementKind::Tri3, vec![4, 5, 6]).unwrap();
        let point = [(b[0] + c[0]) / 2.0, (b[1] + c[1]) / 2.0, (b[2] + c[2]) / 2.0];
        assert!(faces_on(&mut m, vec![1], ShellSide::Towards { point }).unwrap_err().contains("plane"));
        let off = [point[0] + 1e-6, point[1], point[2]];
        assert!(faces_on(&mut m, vec![1], ShellSide::Towards { point: off }).is_ok());
        for k in [0.0, 1e6] {
            let side = ShellSide::TowardsAxis { point: [k, 2.0 * k, 3.0 * k], direction: [1.0, 2.0, 3.0] };
            assert!(faces_on(&mut m, vec![2], side).unwrap_err().contains("plane"), "{k}");
        }
    }

    /// A finely meshed small box far from the origin still has an inside: the rounding allowed for
    /// follows the box's own size and its nodes' coordinates, not their product with the number of
    /// elements.
    #[test]
    fn a_small_closed_box_far_away_has_an_inside() {
        const N: u32 = 40;
        let mut m = Model::default();
        let mut labels: BTreeMap<[u32; 3], u32> = BTreeMap::new();
        let mut elements = Vec::new();
        for axis in 0..3usize {
            for level in [0, N] {
                for i in 0..N {
                    for j in 0..N {
                        // Counter-clockwise round +axis; the lower side runs the other way.
                        let mut ring = [[i, j], [i + 1, j], [i + 1, j + 1], [i, j + 1]];
                        if level == 0 {
                            ring.reverse();
                        }
                        let nodes: Vec<u32> = ring
                            .iter()
                            .map(|[p, q]| {
                                let mut at = [0; 3];
                                at[axis] = level;
                                at[(axis + 1) % 3] = *p;
                                at[(axis + 2) % 3] = *q;
                                let next = labels.len() as u32 + 1;
                                *labels.entry(at).or_insert(next)
                            })
                            .collect();
                        elements.push(nodes);
                    }
                }
            }
        }
        for (at, label) in &labels {
            let [x, y, z] = at.map(|k| f64::from(k) * 1e-4 / f64::from(N));
            m.set_node(*label, [1e7 + x, y, z]).unwrap();
        }
        let all: Vec<u32> = (1..).take(elements.len()).collect();
        for (e, nodes) in (1..).zip(elements) {
            m.set_element(e, ElementKind::Quad4, nodes).unwrap();
        }
        let inside = faces_on(&mut m, all, ShellSide::Inside {}).unwrap();
        assert!(inside.iter().all(|f| f.face == 2));
    }

    /// A tiny closed box has an inside beside a unit one 1e7 away listed before it: each region is
    /// measured from its own node.
    #[test]
    fn a_far_region_does_not_flatten_a_small_one() {
        let mut m = cube(&[]);
        let unit: Vec<(u32, [f64; 3])> = (1..=8).map(|n| (n, m.nodes[&n].xyz)).collect();
        let faces: Vec<(u32, Vec<u32>)> = (1..=6).map(|e| (e, m.elements[&e].nodes.to_vec())).collect();
        for (n, [x, y, z]) in unit {
            m.set_node(n, [1e7 + x, y, z]).unwrap();
            m.set_node(n + 10, [1e-7 * x, 1e-7 * y, 1e-7 * z]).unwrap();
        }
        for (e, nodes) in faces {
            m.set_element(e + 6, ElementKind::Quad4, nodes.iter().map(|n| n + 10).collect()).unwrap();
        }
        let inside = faces_on(&mut m, (1..=12).collect(), ShellSide::Inside {}).unwrap();
        assert_eq!(inside, (1..=12).map(|e| face(e, 2)).collect::<Vec<_>>());
    }

    /// A side leaves plane stress elements alone: they are 2D but not shells, and a surface load
    /// on them acts on the set's edges. Without a 2D continuum section the same element is a
    /// shell.
    #[test]
    fn a_side_gives_planar_continuum_elements_no_faces() {
        use crate::{Elastic, ElementEdge, Formulation, Material, Section, SectionKind};
        let mut m = cube(&[]);
        let set = Set { elements: vec![1], edges: vec![ElementEdge { element: 1, edge: 1 }], side: Some(ShellSide::Positive {}), ..Set::default() };
        m.add_set("S", set).unwrap();
        assert_eq!(m.resolve_set("S").unwrap().faces, vec![face(1, 1)]);
        m.add_material("steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
        let kind = SectionKind::PlaneStress { thickness: 2.0 };
        m.add_section(
            "plate",
            Section { set: "S".into(), material: "steel".into(), kind, formulation: Formulation::default(), reference_point: None },
        )
        .unwrap();
        let resolved = m.resolve_set("S").unwrap();
        assert!(resolved.faces.is_empty(), "{:?}", resolved.faces);
        assert_eq!(resolved.edges, vec![ElementEdge { element: 1, edge: 1 }]);
    }

    /// A union's side is for the shells of the sets it includes, in place of their own; without
    /// one each keeps its own. Why a side cannot be decided is said for an included set too, and
    /// however many members are missing.
    #[test]
    fn a_union_takes_its_side_to_the_sets_it_includes() {
        let mut m = cube(&[2]);
        m.add_set("low", Set { elements: vec![1, 3, 4], ..Set::default() }).unwrap();
        m.add_set("high", Set { elements: vec![2, 5, 6], side: Some(ShellSide::Positive {}), ..Set::default() }).unwrap();
        let sets = || vec!["high".to_string(), "low".to_string()];
        m.add_set("all", Set { sets: sets(), side: Some(ShellSide::Inside {}), ..Set::default() }).unwrap();
        assert_eq!(m.resolve_set("all").unwrap().faces, vec![face(1, 2), face(2, 1), face(3, 2), face(4, 2), face(5, 2), face(6, 2)]);
        m.add_set("own", Set::of_sets(sets())).unwrap();
        assert_eq!(m.resolve_set("own").unwrap().faces, vec![face(2, 1), face(5, 1), face(6, 1)]);

        // The bottom encloses nothing on its own.
        m.add_set("flat", Set { elements: (1..=1).chain(100..130).collect(), side: Some(ShellSide::Inside {}), ..Set::default() }).unwrap();
        let union = Set::of_sets(vec!["flat".into()]);
        let why = m.resolve_draft(None, &union).unwrap_err();
        assert!(why.starts_with("set `flat`: side `inside`") && why.contains("flat and encloses"), "{why}");
        m.add_set("over", union).unwrap();
        let e = m.resolve_set("over").unwrap_err().to_string();
        assert!(e.contains("and 10 more") && e.contains("flat and encloses"), "{e}");
    }

    /// A plane stress section on a union whose included set names a side resolves: which elements
    /// are no shells is read from the members alone, not from sides that ask the same.
    #[test]
    fn a_planar_section_on_a_union_of_sided_sets_resolves() {
        use crate::{Elastic, Formulation, Material, Section, SectionKind};
        let mut m = cube(&[]);
        m.add_set("S", Set { elements: vec![1], side: Some(ShellSide::Positive {}), ..Set::default() }).unwrap();
        m.add_set("U", Set::of_sets(vec!["S".into()])).unwrap();
        m.add_material("steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
        let kind = SectionKind::PlaneStress { thickness: 2.0 };
        m.add_section(
            "plate",
            Section { set: "U".into(), material: "steel".into(), kind, formulation: Formulation::default(), reference_point: None },
        )
        .unwrap();
        for set in ["S", "U"] {
            let resolved = m.resolve_set(set).unwrap();
            assert_eq!((resolved.elements, resolved.faces), (vec![1], vec![]), "{set}");
        }
    }

    /// A pressure on the inside of a box with its top left out warns of the opening and the net
    /// force it leaves (p × its area); on the closed box it is quiet.
    #[test]
    fn an_opening_in_an_enclosing_pressure_is_named() {
        let warnings = |elements: Vec<u32>| {
            let mut m = cube(&[3]);
            m.add_set("S", Set { elements, side: Some(ShellSide::Inside {}), ..Set::default() }).unwrap();
            m.add_load("P", crate::Load::Pressure { set: "S".into(), magnitude: 2.0 }).unwrap();
            let loops = m.open_loops(&m.resolve_set("S").unwrap().faces).unwrap();
            let net = loops.iter().fold([0.0; 3], |s, l| add_scaled(s, l.area, 1.0));
            let messages: Vec<String> = m.check().into_iter().filter(|d| d.subject == "load `P`").map(|d| d.message).collect();
            (loops.len(), norm(net), messages)
        };
        let (loops, net, messages) = warnings(vec![1, 3, 4, 5, 6]);
        assert_eq!(loops, 1);
        assert!((net - 1.0).abs() < 1e-12, "{net}");
        assert!(messages.iter().any(|m| m.contains("open along 1 loop")), "{messages:?}");
        let (loops, net, messages) = warnings((1..=6).collect());
        assert_eq!((loops, net), (0, 0.0));
        assert!(!messages.iter().any(|m| m.contains("open along")), "{messages:?}");
    }

    /// A union without a side of its own keeps its sets' sides, so its openings are named too; a
    /// side of its own takes their place, and a plate loaded beside a closed box opens nothing.
    #[test]
    fn an_opening_is_named_through_a_union() {
        let named = |elements: Vec<u32>, side: Option<ShellSide>| {
            let mut m = cube(&[3]);
            for (n, [x, y]) in (9..).zip([[5.0, 0.0], [6.0, 0.0], [6.0, 1.0], [5.0, 1.0]]) {
                m.set_node(n, [x, y, 0.0]).unwrap();
            }
            m.set_element(7, ElementKind::Quad4, vec![9, 10, 11, 12]).unwrap();
            m.add_set("S", Set { elements, side: Some(ShellSide::Inside {}), ..Set::default() }).unwrap();
            m.add_set("Plate", Set { elements: vec![7], side: Some(ShellSide::Positive {}), ..Set::default() }).unwrap();
            m.add_set("U", Set { side, ..Set::of_sets(vec!["S".into(), "Plate".into()]) }).unwrap();
            m.add_load("P", crate::Load::Pressure { set: "U".into(), magnitude: 2.0 }).unwrap();
            m.check().iter().any(|d| d.subject == "load `P`" && d.message.contains("loaded on the inside") && d.message.contains("open along 1 loop"))
        };
        let open = vec![1, 3, 4, 5, 6];
        assert!(named(open.clone(), None));
        assert!(!named(open, Some(ShellSide::Positive {})));
        assert!(!named((1..=6).collect(), None));
    }

    /// A quadratic edge bowed out by its mid-side node widens the opening by the area between
    /// the chord and the curve (⅔ × chord × bow): the unit square with one edge bowed 0.3 out
    /// opens 1.2, as the pressure integrates it; with straight edges it opens 1.
    #[test]
    fn a_curved_edge_bounds_the_opening_it_draws() {
        let mut m = Model::default();
        let points = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.5, -0.3], [1.0, 0.5], [0.5, 1.0], [0.0, 0.5]];
        for (n, [x, y]) in (1..).zip(points) {
            m.set_node(n, [x, y, 0.0]).unwrap();
        }
        m.set_element(1, ElementKind::Quad8, (1..=8).collect()).unwrap();
        m.set_element(2, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        let opening = |element: u32| {
            let loops = m.open_loops(&[face(element, 1)]).unwrap();
            assert_eq!(loops.len(), 1);
            loops.first().unwrap().area
        };
        let curved = opening(1);
        assert!((curved[2] - 1.2).abs() < 1e-12 && curved[0].abs() < 1e-12 && curved[1].abs() < 1e-12, "{curved:?}");
        assert!((opening(2)[2] - 1.0).abs() < 1e-12);
    }

    /// The four faces of a tet10 close its surface: no opening, though each face lists six
    /// nodes (three corners and three mid-side nodes).
    #[test]
    fn a_closed_quadratic_solid_surface_has_no_opening() {
        let mut m = Model::default();
        let points = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.5, 0.0, 0.0],
            [0.5, 0.5, 0.0],
            [0.0, 0.5, 0.0],
            [0.0, 0.0, 0.5],
            [0.5, 0.0, 0.5],
            [0.0, 0.5, 0.5],
        ];
        for (n, p) in (1..).zip(points) {
            m.set_node(n, p).unwrap();
        }
        m.set_element(1, ElementKind::Tet10, (1..=10).collect()).unwrap();
        assert!(m.open_loops(&(1..=4).map(|f| face(1, f)).collect::<Vec<_>>()).unwrap().is_empty());
        assert_eq!(m.open_loops(&[face(1, 1), face(1, 2), face(1, 3)]).unwrap().len(), 1);
    }

    /// Two quadratic faces between the same corners whose mid-side nodes differ leave the gap
    /// between their curves open; mid-side nodes at one place, or a straight quadratic edge beside a
    /// linear one, leave none.
    #[test]
    fn edges_with_different_mid_side_nodes_leave_a_gap() {
        // Two unit squares side by side, sharing the edge x = 1 (nodes 2 and 3).
        let gap = |x: f64, linear: bool| {
            let mut m = Model::default();
            let points = [
                [0.0, 0.0],
                [1.0, 0.0],
                [1.0, 1.0],
                [0.0, 1.0],
                [0.5, 0.0],
                [1.0, 0.5],
                [0.5, 1.0],
                [0.0, 0.5],
                [2.0, 0.0],
                [2.0, 1.0],
                [1.5, 0.0],
                [2.0, 0.5],
                [1.5, 1.0],
                [x, 0.5],
            ];
            for (n, [x, y]) in (1..).zip(points) {
                m.set_node(n, [x, y, 0.0]).unwrap();
            }
            m.set_element(1, ElementKind::Quad8, (1..=8).collect()).unwrap();
            if linear {
                m.set_element(2, ElementKind::Quad4, vec![2, 9, 10, 3]).unwrap();
            } else {
                m.set_element(2, ElementKind::Quad8, vec![2, 9, 10, 3, 11, 12, 13, 14]).unwrap();
            }
            let loops = m.open_loops(&[face(1, 1), face(2, 1)]).unwrap();
            // The rim's loop, and the gap's if there is one; together the area of the two faces.
            (loops.len(), loops.iter().map(|l| l.area[2]).sum::<f64>())
        };
        for linear in [false, true] {
            let (loops, area) = gap(1.0, linear);
            assert_eq!(loops, 1, "linear {linear}");
            assert!((area - 2.0).abs() < 1e-12, "{area}");
        }
        // The second face's edge bows 0.3 away: ⅔ × 1 × 0.3 of its area is missing.
        let (_, area) = gap(1.3, false);
        assert!((area - 1.8).abs() < 1e-12, "{area}");
    }

    /// A closed box whose top is split in two where its walls are not leaves free edges along the
    /// T-junctions, but their loops lie on a line and enclose nothing: no opening is named.
    #[test]
    fn a_t_junction_on_a_closed_surface_is_no_opening() {
        let mut m = cube(&[]);
        m.remove_element(2).unwrap();
        m.set_node(9, [0.5, 0.0, 1.0]).unwrap();
        m.set_node(10, [0.5, 1.0, 1.0]).unwrap();
        m.set_element(7, ElementKind::Quad4, vec![5, 9, 10, 8]).unwrap();
        m.set_element(8, ElementKind::Quad4, vec![9, 6, 7, 10]).unwrap();
        let all = vec![1, 3, 4, 5, 6, 7, 8];
        let inside = faces_on(&mut m, all.clone(), ShellSide::Inside {}).unwrap();
        assert_eq!(inside, all.iter().map(|&e| face(e, 2)).collect::<Vec<_>>());
        assert!(m.open_loops(&inside).unwrap().is_empty());
    }

    /// A closed surface whose finer side meets a coarser one all round a square is closed: the
    /// cube's top replaced by a low roof of eight triangles, its rim nodes in the middle of the
    /// walls' top edges. Without one triangle, that triangle's hole is the only opening.
    #[test]
    fn a_finer_side_round_a_whole_square_is_no_opening() {
        let mut m = cube(&[]);
        m.remove_element(2).unwrap();
        for (n, at) in (9..).zip([[0.5, 0.0, 1.0], [1.0, 0.5, 1.0], [0.5, 1.0, 1.0], [0.0, 0.5, 1.0], [0.5, 0.5, 1.1]]) {
            m.set_node(n, at).unwrap();
        }
        let rim = [5, 9, 6, 10, 7, 11, 8, 12];
        for (e, k) in (7..).zip(0..8) {
            m.set_element(e, ElementKind::Tri3, vec![rim[k], rim[(k + 1) % 8], 13]).unwrap();
        }
        let faces: Vec<ElementFace> = [1, 3, 4, 5, 6].into_iter().chain(7..15).map(|e| face(e, 1)).collect();
        assert!(m.open_loops(&faces).unwrap().is_empty());
        let holed: Vec<ElementFace> = faces.iter().copied().filter(|f| f.element != 7).collect();
        let loops = m.open_loops(&holed).unwrap();
        assert_eq!(loops.len(), 1);
        // Triangle 5–9–13's own area vector: ½ (0.5, 0, 0) × (0.5, 0.5, 0.1), either way round.
        let (area, own) = (loops[0].area, [0.0, -0.025, 0.125]);
        assert!((norm(area) - norm(own)).abs() < 1e-12 && (dot(area, own).abs() - dot(own, own)).abs() < 1e-12, "{area:?}");
    }

    /// An axis direction of any length is the same axis.
    #[test]
    fn a_tiny_or_huge_direction_is_a_direction() {
        for k in [1e-320, 1e-200, 1e-160, 1.0, 1e200] {
            assert_eq!(unit([0.0, 0.0, k]), Some([0.0, 0.0, 1.0]), "{k}");
        }
        let u = unit([1.6e-162, 0.0, 1.6e-162]).unwrap();
        assert!((u[0] - 0.5f64.sqrt()).abs() < 1e-15 && u[0] == u[2], "{u:?}");
        assert_eq!((unit([0.0; 3]), unit([f64::NAN, 0.0, 0.0])), (None, None));
    }

    /// Two openings that touch at a corner are two, each with its own centre and area: a 4 × 4
    /// plate of unit cells without two cells that share only the corner in its middle.
    #[test]
    fn openings_that_touch_at_a_corner_are_two() {
        let mut m = Model::default();
        let node = |i: u32, j: u32| 1 + i + 5 * j;
        for j in 0..5 {
            for i in 0..5 {
                m.set_node(node(i, j), [f64::from(i), f64::from(j), 0.0]).unwrap();
            }
        }
        let mut faces = Vec::new();
        for (e, (i, j)) in (1..).zip((0..4).flat_map(|j| (0..4).map(move |i| (i, j))).filter(|c| ![(1, 1), (2, 2)].contains(c))) {
            m.set_element(e, ElementKind::Quad4, vec![node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)]).unwrap();
            faces.push(face(e, 1));
        }
        let mut loops: Vec<([f64; 3], f64)> = m.open_loops(&faces).unwrap().iter().map(|l| (l.centre, l.area[2])).collect();
        loops.sort_by(|a, b| a.0[0].total_cmp(&b.0[0]));
        assert_eq!(loops, [([1.5, 1.5, 0.0], -1.0), ([2.0, 2.0, 0.0], 16.0), ([2.5, 2.5, 0.0], -1.0)]);
    }

    /// The same with quadratic walls, whose straight rim edges keep their middle nodes on the
    /// roof's rim.
    #[test]
    fn a_finer_side_on_straight_quadratic_edges_is_no_opening() {
        let mut m = cube(&[]);
        for e in 1..=6 {
            let corners = m.elements().get(&e).unwrap().nodes.clone();
            m.remove_element(e).unwrap();
            if e == 2 {
                continue;
            }
            let mut nodes = corners.clone();
            for k in 0..4 {
                let (a, b) = (corners[k], corners[(k + 1) % 4]);
                let label = 100 * a.min(b) + a.max(b);
                let (p, q) = (m.node(a).unwrap().xyz, m.node(b).unwrap().xyz);
                m.set_node(label, std::array::from_fn(|i| 0.5 * (p[i] + q[i]))).unwrap();
                nodes.push(label);
            }
            m.set_element(e, ElementKind::Quad8, nodes).unwrap();
        }
        m.set_node(13, [0.5, 0.5, 1.1]).unwrap();
        let rim = [5, 506, 6, 607, 7, 708, 8, 508];
        for (e, k) in (7..).zip(0..8) {
            m.set_element(e, ElementKind::Tri3, vec![rim[k], rim[(k + 1) % 8], 13]).unwrap();
        }
        let faces: Vec<ElementFace> = [1, 3, 4, 5, 6].into_iter().chain(7..15).map(|e| face(e, 1)).collect();
        assert!(m.open_loops(&faces).unwrap().is_empty());
    }

    /// Two surfaces whose free edges run along each other the same way both keep their share:
    /// the openings' areas still sum to the faces'. Too little work allowed is no answer.
    #[test]
    fn edges_that_run_the_same_way_add() {
        let mut m = Model::default();
        let at =
            [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [3.0, 0.0, 0.0], [3.0, 0.0, 1.0], [1.0, 0.0, 1.0]];
        for (n, p) in (1..).zip(at) {
            m.set_node(n, p).unwrap();
        }
        m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        m.set_element(2, ElementKind::Quad4, vec![5, 6, 7, 8]).unwrap();
        let sum = m.open_loops(&[face(1, 1), face(2, 1)]).unwrap().iter().fold([0.0; 3], |s, l| add_scaled(s, l.area, 1.0));
        assert!(norm(sub(sum, [0.0, -2.0, 2.0])) < 1e-12, "{sum:?}");
        assert!(m.cut_at_corners(&[(1, 2, None), (5, 6, None)], 3).is_none());
        assert_eq!(m.cut_at_corners(&[(1, 2, None), (5, 6, None)], 1000).unwrap(), [(1, 5, None), (5, 2, None), (5, 2, None), (2, 6, None)]);
    }

    /// Curves between two corners pair up within the tolerance, a crowd of them too, in time
    /// proportional to their number.
    #[test]
    fn curves_along_one_edge_pair_up_and_a_crowd_does_in_proportion() {
        assert_eq!(lone_curves(&[[0.0; 3], [1e-9, 0.0, 0.0], [1.0, 0.0, 0.0]], 1e-8), [false, false, true]);
        let mut crowd: Vec<[f64; 3]> = (0..5_000).map(|k| [f64::from(k), 0.0, 0.0]).collect();
        crowd.push([7.0 + 0.9e-8, -0.0, 0.0]);
        let lone = lone_curves(&crowd, 1e-8);
        assert_eq!(lone.iter().enumerate().filter(|(_, l)| !**l).map(|(i, _)| i).collect::<Vec<_>>(), [7, 5_000]);
    }

    /// An open strip of tapered quadrilaterals has the outside of the same strip cut into
    /// triangles: the volume is measured from the surface's centroid, not the corners' mean,
    /// which here gives the other sign.
    #[test]
    fn tapered_quadrilaterals_and_their_triangles_have_one_outside() {
        let stations: [(f64, f64, f64); 4] = [(0.0, 0.0, 1.0), (1.0, -2.0, 1.0), (2.0, 1.0, 2.0), (3.0, 0.0, 1.0)];
        let mut sides = Vec::new();
        for triangles in [false, true] {
            let mut m = Model::default();
            for (n, (x, z, width)) in (1..).step_by(2).zip(stations) {
                m.set_node(n, [x, -width / 2.0, z]).unwrap();
                m.set_node(n + 1, [x, width / 2.0, z]).unwrap();
            }
            let mut elements = Vec::new();
            for k in [1, 3, 5] {
                let quad = vec![k, k + 2, k + 3, k + 1];
                let parts = if triangles { vec![quad[..3].to_vec(), vec![quad[0], quad[2], quad[3]]] } else { vec![quad] };
                for nodes in parts {
                    let kind = if triangles { ElementKind::Tri3 } else { ElementKind::Quad4 };
                    let label = elements.len() as u32 + 1;
                    m.set_element(label, kind, nodes).unwrap();
                    elements.push(label);
                }
            }
            let faces = faces_on(&mut m, elements, ShellSide::Outside {}).unwrap();
            assert!(faces.windows(2).all(|w| w[0].face == w[1].face), "{faces:?}");
            sides.push(faces[0].face);
        }
        assert_eq!(sides[0], sides[1]);
    }

    /// Curved patches weigh in the centroid by their surfaces' areas, not their area vectors'
    /// lengths: of two strips, one bent into a deep arch, those give the volume the other sign.
    #[test]
    fn curved_patches_weigh_by_their_surface_area() {
        let mut m = Model::default();
        // Each strip's profile: its start, middle and end (x, z).
        let strips: [[(f64, f64); 3]; 2] = [[(0.0, 0.0), (0.5, -0.5), (1.0, -2.0)], [(1.0, -2.0), (1.25, 3.0), (1.5, 0.0)]];
        for (n, (x, z)) in (1..).step_by(3).zip([strips[0][0], strips[0][1], strips[0][2], strips[1][1], strips[1][2]]) {
            for (n, y) in (n..).zip([-0.5, 0.0, 0.5]) {
                m.set_node(n, [x, y, z]).unwrap();
            }
        }
        m.set_element(1, ElementKind::Quad8, vec![1, 7, 9, 3, 4, 8, 6, 2]).unwrap();
        m.set_element(2, ElementKind::Quad8, vec![7, 13, 15, 9, 10, 14, 12, 8]).unwrap();
        assert_eq!(faces_on(&mut m, vec![1, 2], ShellSide::Outside {}).unwrap(), [face(1, 2), face(2, 2)]);
    }

    /// A warped four-node element and the eight-node one with the same surface have one centroid
    /// and one area, the area more than its area vector's length.
    #[test]
    fn a_warped_quad4_measures_as_its_quad8() {
        let mut m = Model::default();
        let corners = [[0.0, 0.0, 0.0], [2.0, 0.0, 1.0], [2.0, 1.0, 0.0], [0.0, 3.0, 1.0]];
        for (n, p) in (1..).zip(corners) {
            m.set_node(n, p).unwrap();
        }
        for k in 0..4 {
            let (p, q) = (corners[k], corners[(k + 1) % 4]);
            m.set_node(5 + k as u32, std::array::from_fn(|i| 0.5 * (p[i] + q[i]))).unwrap();
        }
        m.set_element(1, ElementKind::Quad4, (1..=4).collect()).unwrap();
        m.set_element(2, ElementKind::Quad8, (1..=8).collect()).unwrap();
        let (four, eight) = (m.shell(1, [0.0; 3]).unwrap(), m.shell(2, [0.0; 3]).unwrap());
        assert!(norm(sub(four.centroid, eight.centroid)) < 1e-12 && (four.size - eight.size).abs() < 1e-12);
        assert!(four.size > 1.01 * norm(four.area), "{} {}", four.size, norm(four.area));
    }

    /// The side is kept in the set's JSON and read back; a set without one writes none.
    #[test]
    fn the_side_round_trips_through_json() {
        let set = Set { elements: vec![1], side: Some(ShellSide::TowardsAxis { point: [0.0; 3], direction: [0.0, 0.0, 1.0] }), ..Set::default() };
        let json = serde_json::to_value(&set).unwrap();
        assert_eq!(json["side"], serde_json::json!({"type": "towards_axis", "point": [0.0, 0.0, 0.0], "direction": [0.0, 0.0, 1.0]}));
        assert_eq!(serde_json::from_value::<Set>(json).unwrap(), set);
        assert!(serde_json::to_value(Set { elements: vec![1], ..Set::default() }).unwrap().get("side").is_none());
        assert_eq!(serde_json::from_value::<ShellSide>(serde_json::json!({"type": "inside"})).unwrap(), ShellSide::Inside {});
    }
}
