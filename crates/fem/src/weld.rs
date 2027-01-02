//! Fatigue of a weld toe from its structural (hot-spot) stress: the stress on the plate's surface
//! at two points in front of the toe, extended in a straight line to the toe, which leaves out the
//! local peak of the notch that grows with every refinement of the mesh.
//!
//! The reading points are 0.4 t and 1.0 t in front of the toe, t the plate's thickness: E. Niemi,
//! W. Fricke, S. J. Maddox, *Structural Hot-Spot Stress Approach to Fatigue Analysis of Welded
//! Components*, 2nd ed., Springer, 2018, doi:10.1007/978-981-10-5568-3, for fine meshes (elements
//! no longer than 0.4 t). The line through them meets the toe at 5/3 σ(0.4 t) − 2/3 σ(1.0 t), which
//! is printed there rounded to 1.67 and 0.67; the exact fractions are used here, so a stress that
//! is linear in front of the toe gives its exact value.
//!
//! The life follows the class of the weld detail, the stress range its S-N line allows at 2·10⁶
//! cycles: N = 2·10⁶ (class / range)^m (the same book, chapter 2; M. Braun et al., Int. J. Fatigue
//! 138:105672, 2020, arXiv:2006.10151). The class, its slopes and its cut-off are the user's.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_model::nodal::face_shape;

use crate::contact::{Aabb, Grid, Vec3, bounds, closest_point};
use crate::fatigue::Cycle;
use crate::frame::{cross, dot, norm, sub};
use crate::{Error, Result};

/// The reading points' distances from the toe, in plate thicknesses.
pub const READ_AT: [f64; 2] = [0.4, 1.0];
/// The cycles at which a fatigue class is given.
pub const CLASS_CYCLES: f64 = 2_000_000.0;
/// How far a reading point may lie from the surface along its normal, in plate thicknesses: on a
/// curved plate the straight line in front of the toe leaves it.
const OFF_SURFACE: f64 = 0.5;
/// How far a reading point may lie beside the surface, in plate thicknesses: the facets of a
/// curved plate leave gaps between their normals. Beyond it the plate has ended.
const BESIDE_SURFACE: f64 = 0.05;
/// Two directions along the surface that cancel to less than this have no mean.
const NO_DIRECTION: f64 = 1e-6; // unit-factors: a relative tolerance of unit vectors
/// Lengths under this, in plate thicknesses, are the rounding of the coordinates.
const ROUNDING: f64 = 1e-6; // unit-factors: a relative tolerance of lengths
/// Most grid cells of the search.
const MAX_CELLS: usize = 1 << 22;
/// Toe nodes between two checks for cancellation.
const CHECK_EVERY: usize = 256;

/// The S-N line of a weld detail.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Class {
    /// The stress range allowed for [`CLASS_CYCLES`] cycles, any thickness factor included.
    pub range: f64,
    /// The line's slope m.
    pub slope: f64,
    /// The cycles after which the line goes on with another slope, and that slope: [`CLASS_CYCLES`] or later, since the
    /// class is a point of the first line.
    pub second: Option<(f64, f64)>,
    /// The stress range at and below which a cycle does no damage, any thickness factor included.
    pub cut_off: Option<f64>,
}

impl Class {
    /// Refuse a line that is not one.
    pub fn check(&self) -> Result<()> {
        let positive = |v: f64| v > 0.0 && v.is_finite();
        if let Some((knee, _)) = self.second
            && knee < CLASS_CYCLES
        {
            return Err(Error::Invalid(format!(
                "the knee at {knee} cycles is before the {CLASS_CYCLES} cycles the class is given at: the class would not be on the line's first slope"
            )));
        }
        let second = self.second.is_none_or(|(knee, slope)| positive(knee) && positive(slope));
        if positive(self.range) && positive(self.slope) && second && self.cut_off.is_none_or(positive) {
            Ok(())
        } else {
            Err(Error::Invalid("a fatigue class needs positive ranges, slopes and cycles".into()))
        }
    }

    /// The cycles to failure at a constant stress range: infinite at and below the cut-off.
    pub fn life(&self, range: f64) -> f64 {
        if !(range > 0.0) || self.cut_off.is_some_and(|c| range <= c) {
            return f64::INFINITY;
        }
        let first = CLASS_CYCLES * libm::pow(self.range / range, self.slope);
        match self.second {
            Some((knee, slope)) if first > knee => {
                let at_knee = self.range * libm::pow(CLASS_CYCLES / knee, 1.0 / self.slope);
                knee * libm::pow(at_knee / range, slope)
            }
            _ => first,
        }
    }

    /// The Palmgren–Miner damage of one block of `cycles`, their ranges times `scale`.
    pub fn damage(&self, cycles: &[Cycle], scale: f64) -> f64 {
        cycles.iter().map(|c| c.count / self.life(c.range * scale)).sum()
    }
}

/// The stress at the toe on the straight line through the stresses at [`READ_AT`].
pub fn hot_spot(read: [f64; 2]) -> f64 {
    let [near, far] = READ_AT;
    (far * read[0] - near * read[1]) / (far - near)
}

/// A face of the plate's surface in front of the toe: its node labels and their places, the
/// corners first and counter-clockwise seen from outside, then the mid-side nodes.
#[derive(Debug, Clone, PartialEq)]
pub struct PlateFace {
    pub nodes: Vec<u32>,
    pub xyz: Vec<Vec3>,
}

impl PlateFace {
    fn corners(&self) -> usize {
        if self.nodes.len().is_multiple_of(4) { 4 } else { 3 }
    }

    /// The unit outward normal of the corners' mean plane, if they span one.
    fn normal(&self) -> Option<Vec3> {
        let c = self.xyz.get(..self.corners())?;
        let sum = match c {
            [a, b, c] => cross(sub(*b, *a), sub(*c, *a)),
            [a, b, c, d] => cross(sub(*c, *a), sub(*d, *b)),
            _ => return None,
        };
        unit(sum)
    }
}

fn unit(v: Vec3) -> Option<Vec3> {
    let n = norm(v);
    (n > 0.0 && n.is_finite()).then(|| v.map(|c| c / n))
}

/// A reading point: the nodes of the face it is on with their shape functions, and the unit
/// direction in the face away from the toe.
#[derive(Debug, Clone, PartialEq)]
pub struct Reading {
    pub point: Vec3,
    pub weights: Vec<(u32, f64)>,
    pub direction: Vec3,
    /// How far the face it is in goes along the direction ahead.
    pub element_size: f64,
}

impl Reading {
    /// The stress across the toe line of a tensor field `at` the nodes (xx, yy, zz, xy, xz, yz);
    /// `None` where a node has none.
    pub fn stress(&self, at: impl Fn(u32) -> Option<[f64; 6]>) -> Option<f64> {
        let mut t = [0.0; 6];
        for (node, w) in &self.weights {
            let s = at(*node)?;
            for (a, b) in t.iter_mut().zip(s) {
                *a += w * b;
            }
        }
        let [x, y, z] = self.direction;
        Some(t[0] * x * x + t[1] * y * y + t[2] * z * z + 2.0 * (t[3] * x * y + t[4] * x * z + t[5] * y * z))
    }
}

/// A corner node of the toe.
#[derive(Debug, Clone, PartialEq)]
pub struct ToePoint {
    pub node: u32,
    pub xyz: Vec3,
    /// Its distance along the toe from the first node of its line.
    pub along: f64,
    /// The largest extent, away from the toe, of the faces that touch the toe here and of those the readings are in.
    pub element_size: f64,
    /// The readings at [`READ_AT`]; `None` where the plate does not reach that far.
    pub readings: Option<[Reading; 2]>,
}

/// The corner nodes of `toe` in order along it, with their readings on the `plate`'s surface of
/// thickness `t`. The toe has to be an edge of that surface: the faces in front of it only.
pub fn toe_points(plate: &[PlateFace], toe: &[u32], t: f64) -> Result<Vec<ToePoint>> {
    if !(t > 0.0 && t.is_finite()) {
        return Err(Error::Invalid("the plate's thickness must be positive".into()));
    }
    if plate.iter().any(|f| f.nodes.len() != f.xyz.len() || !matches!(f.nodes.len(), 3 | 4 | 6 | 8)) {
        return Err(Error::Invalid("a face has 3, 4, 6 or 8 nodes".into()));
    }
    if plate.iter().flat_map(|f| &f.xyz).flatten().any(|c| !c.is_finite()) {
        return Err(Error::Invalid("the surface's coordinates must be finite".into()));
    }
    let on_toe: BTreeSet<u32> = toe.iter().copied().collect();

    // The surface's edges with both ends on the toe, by their ends: the faces they are on.
    let mut edges: BTreeMap<(u32, u32), Vec<(usize, usize)>> = BTreeMap::new();
    let mut place: BTreeMap<u32, Vec3> = BTreeMap::new();
    let mut mid_side: BTreeSet<u32> = BTreeSet::new();
    for (f, face) in plate.iter().enumerate() {
        let n = face.corners();
        for (k, (node, x)) in face.nodes.iter().zip(&face.xyz).enumerate() {
            if !on_toe.contains(node) {
                continue;
            }
            if k >= n {
                mid_side.insert(*node);
                continue;
            }
            place.insert(*node, *x);
            if let Some(next) = face.nodes.get((k + 1) % n).filter(|b| on_toe.contains(b)) {
                edges.entry((*node.min(next), *node.max(next))).or_default().push((f, k));
            }
        }
    }
    if let Some(node) = on_toe.iter().find(|n| !place.contains_key(n) && !mid_side.contains(n)) {
        return Err(Error::Invalid(format!("node {node} of the toe is not on the surface")));
    }

    // Each toe node's directions into the surface and its neighbours along the toe.
    let mut ahead: BTreeMap<u32, (Vec3, Vec<usize>)> = BTreeMap::new();
    let mut next: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for ((a, b), on) in &edges {
        // An edge inside the surface, such as a triangle's across a corner of the toe, is not
        // part of the toe line.
        let [(f, k)] = on.as_slice() else { continue };
        let Some(face) = plate.get(*f) else { continue };
        let ends = face.xyz.get(*k).zip(face.xyz.get((k + 1) % face.corners()));
        let direction = ends.zip(face.normal()).and_then(|((x, y), n)| unit(cross(n, sub(*y, *x))));
        let Some(d) = direction else {
            return Err(Error::Invalid(format!("the surface's face at the toe nodes {a} and {b} has no area")));
        };
        for (node, other) in [(a, b), (b, a)] {
            let (sum, faces) = ahead.entry(*node).or_insert(([0.0; 3], Vec::new()));
            for (s, c) in sum.iter_mut().zip(d) {
                *s += c;
            }
            faces.push(*f);
            next.entry(*node).or_default().push(*other);
        }
    }
    if let Some((node, _)) = next.iter().find(|(_, n)| n.len() > 2) {
        return Err(Error::Invalid(format!("the toe branches at node {node}: give each of its lines by itself")));
    }
    if let Some(node) = place.keys().find(|n| !ahead.contains_key(n)) {
        return Err(Error::Invalid(format!(
            "node {node} of the toe is not on an edge of the surface: the surface is the faces in front of the toe only, on one side of it"
        )));
    }

    let part = parts(plate);
    let rim = rim(plate);
    let boxes: Vec<Aabb> = plate.iter().map(|f| bounds(&f.xyz, 0.0)).collect();
    let grid = Grid::new(&boxes, MAX_CELLS.min(8 * boxes.len().max(1)));
    let mut out = Vec::with_capacity(ahead.len());
    for (i, (node, along)) in in_order(&next, &place).into_iter().enumerate() {
        // The caller asks `progress::check` which it was.
        if i.is_multiple_of(CHECK_EVERY) && fieldcraft_model::progress::check().is_err() {
            return Err(Error::Invalid("the toe's readings were cancelled".into()));
        }
        let (Some(xyz), Some((sum, faces))) = (place.get(&node).copied(), ahead.get(&node)) else { continue };
        let direction = (norm(*sum) > NO_DIRECTION).then(|| unit(*sum)).flatten();
        let Some(d) = direction else {
            return Err(Error::Invalid(format!("the toe turns back on itself at node {node}")));
        };
        let reach = |f: &usize| plate.get(*f).map_or(0.0, |f| f.xyz.iter().map(|x| dot(sub(*x, xyz), d)).fold(0.0, f64::max));
        let touching = faces.iter().map(reach).fold(0.0, f64::max);
        let on = faces.first().and_then(|f| part.get(*f)).copied();
        let candidate = |f: usize| part.get(f).copied() == on;
        let read = |s: f64| reading(plate, &rim, candidate, &grid, [0, 1, 2].map(|k| xyz[k] + s * t * d[k]), d, t);
        let readings = read(READ_AT[0]).zip(read(READ_AT[1])).map(|(a, b)| [a, b]);
        let element_size = readings.iter().flatten().map(|r| r.element_size).fold(touching, f64::max);
        out.push(ToePoint { node, xyz, along, element_size, readings });
    }
    Ok(out)
}

/// The toe's nodes in order along each of its lines, with the distance from the line's first node:
/// open lines from the end with the lowest label, then closed ones from their lowest label.
fn in_order(next: &BTreeMap<u32, Vec<u32>>, place: &BTreeMap<u32, Vec3>) -> Vec<(u32, f64)> {
    let ends = next.iter().filter(|(_, n)| n.len() == 1).map(|(k, _)| *k);
    let mut seen = BTreeSet::new();
    let mut out = Vec::with_capacity(next.len());
    for start in ends.chain(next.keys().copied()) {
        let (mut node, mut along) = (start, 0.0);
        while seen.insert(node) {
            out.push((node, along));
            let Some(n) = next.get(&node).and_then(|n| n.iter().find(|n| !seen.contains(n))) else { break };
            if let Some((a, b)) = place.get(&node).zip(place.get(n)) {
                along += norm(sub(*b, *a));
            }
            node = *n;
        }
    }
    out
}

/// The connected part of the surface each face is on, by the lowest node label of it.
fn parts(plate: &[PlateFace]) -> Vec<u32> {
    // Union-find over the node labels: a root is its own parent.
    let mut parent: BTreeMap<u32, u32> = BTreeMap::new();
    fn root(parent: &mut BTreeMap<u32, u32>, mut n: u32) -> u32 {
        while let Some(&up) = parent.get(&n).filter(|up| **up != n) {
            let over = parent.get(&up).copied().unwrap_or(up);
            parent.insert(n, over);
            n = over;
        }
        n
    }
    for face in plate {
        for pair in face.nodes.windows(2) {
            if let &[a, b] = pair {
                let (a, b) = (root(&mut parent, a), root(&mut parent, b));
                parent.insert(a.min(b), a.min(b));
                parent.insert(a.max(b), a.min(b));
            }
        }
    }
    plate.iter().map(|f| f.nodes.first().map_or(0, |n| root(&mut parent, *n))).collect()
}

/// The corner nodes of the edges only one face of the surface has, the lower label first: where the surface ends.
fn rim(plate: &[PlateFace]) -> BTreeSet<(u32, u32)> {
    let mut faces: BTreeMap<(u32, u32), u32> = BTreeMap::new();
    for face in plate {
        let corners = face.nodes.get(..face.corners()).unwrap_or_default();
        for (a, b) in corners.iter().zip(corners.iter().cycle().skip(1)) {
            *faces.entry((*a.min(b), *a.max(b))).or_default() += 1;
        }
    }
    faces.into_iter().filter(|(_, n)| *n == 1).map(|(edge, _)| edge).collect()
}

/// Whether the surface ends at an edge of `face` before it reaches `x`, whose closest point on the face is `p`: beside
/// the face there, on the direction `ahead` too. At an edge another face shares, `x` is over the gap between the two
/// normals instead.
fn past_the_end(face: &PlateFace, rim: &BTreeSet<(u32, u32)>, p: &crate::contact::Projection, x: Vec3, ahead: Vec3, t: f64) -> bool {
    let off = sub(x, p.point);
    let above = dot(off, p.normal);
    let beside = [0, 1, 2].map(|k| off[k] - above * p.normal[k]);
    if dot(beside, ahead) <= ROUNDING * t {
        return false;
    }
    let Some(normal) = face.normal() else { return false };
    let corners = face.nodes.iter().zip(&face.xyz).take(face.corners());
    corners.clone().zip(corners.cycle().skip(1)).any(|((a, xa), (b, xb))| {
        rim.contains(&(*a.min(b), *a.max(b)))
            && unit(cross(sub(*xb, *xa), normal))
                .is_some_and(|out| dot(sub(p.point, *xa), out).abs() <= ROUNDING * t && dot(beside, out) > ROUNDING * t)
    })
}

/// The closest point to `x` of the surface's faces that are `candidate`s, if one is there, and the direction `ahead` in
/// it.
fn reading(
    plate: &[PlateFace],
    rim: &BTreeSet<(u32, u32)>,
    candidate: impl Fn(usize) -> bool,
    grid: &Grid,
    x: Vec3,
    ahead: Vec3,
    t: f64,
) -> Option<Reading> {
    let mut candidates = Vec::new();
    grid.candidates_in(&bounds(&[x], OFF_SURFACE * t), &mut candidates);
    let mut best: Option<(&PlateFace, crate::contact::Projection, Vec3)> = None;
    for &c in &candidates {
        let Some(face) = plate.get(c as usize).filter(|_| candidate(c as usize)) else { continue };
        let Some(p) = face.xyz.get(..face.corners()).and_then(|c| closest_point(c, x)) else { continue };
        // A face the point is beside is no reading, however close: another may be under it.
        if p.distance > OFF_SURFACE * t || p.lateral > BESIDE_SURFACE * t {
            continue;
        }
        // Nor is one that stands across the direction, or one the surface ends at.
        let out_of_face = dot(ahead, p.normal);
        let in_face = [0, 1, 2].map(|k| ahead[k] - out_of_face * p.normal[k]);
        let Some(direction) = unit(in_face).filter(|_| norm(in_face) > NO_DIRECTION && !past_the_end(face, rim, &p, x, ahead, t)) else { continue };
        if best.as_ref().is_none_or(|(_, b, _)| p.distance < b.distance) {
            best = Some((face, p, direction));
        }
    }
    let (face, p, direction) = best?;
    let shape = face_shape(face.nodes.len(), p.xi[0], p.xi[1]).ok()?;
    let (lo, hi) = face.xyz.iter().map(|x| dot(sub(*x, p.point), ahead)).fold((0.0, 0.0), |(lo, hi): (f64, f64), s| (lo.min(s), hi.max(s)));
    Some(Reading { point: p.point, weights: face.nodes.iter().copied().zip(shape).collect(), direction, element_size: hi - lo })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fatigue::rainflow_repeated;

    fn close(a: f64, b: f64, relative: f64) {
        assert!((a - b).abs() <= relative * b.abs().max(1.0), "{a} is not {b}");
    }

    const C90: Class = Class { range: 90.0, slope: 3.0, second: None, cut_off: None };

    /// A plate of 1 × 1 faces, `nx` along the direction ahead and `ny` along the toe at x = 0,
    /// placed by `at`. Node labels are 1 + i + (nx + 1) j.
    fn plate(nx: u32, ny: u32, at: impl Fn(f64, f64) -> Vec3) -> Vec<PlateFace> {
        let mut out = Vec::new();
        for j in 0..ny {
            for i in 0..nx {
                let corners = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)];
                out.push(PlateFace {
                    nodes: corners.map(|(i, j)| 1 + i + (nx + 1) * j).to_vec(),
                    xyz: corners.map(|(i, j)| at(f64::from(i), f64::from(j))).to_vec(),
                });
            }
        }
        out
    }

    /// The lives of the issue's checks: 90 MPa at 2·10⁶ cycles with a slope of 3.
    #[test]
    fn the_life_follows_the_class() {
        close(C90.life(90.0), 2_000_000.0, 1e-12);
        close(C90.life(120.0), 843_750.0, 1e-12);
        close(C90.life(180.0), 250_000.0, 1e-12);
        assert_eq!(C90.life(0.0), f64::INFINITY);
    }

    /// The second slope continues the line at the knee, and a range at the cut-off lasts for ever.
    #[test]
    fn a_second_slope_and_a_cut_off_continue_the_line() {
        let c = Class { second: Some((1e7, 5.0)), cut_off: Some(20.0), ..C90 };
        c.check().unwrap();
        let knee = 90.0 * libm::cbrt(0.2);
        close(c.life(knee * (1.0 + 1e-12)), 1e7, 1e-9);
        close(c.life(knee * (1.0 - 1e-12)), 1e7, 1e-9);
        close(c.life(knee / 2.0), 3.2e8, 1e-9);
        assert_eq!(c.life(20.0), f64::INFINITY);
        assert!(c.life(20.001).is_finite());
        assert!(Class { cut_off: Some(0.0), ..C90 }.check().is_err());
        assert!(Class { second: Some((f64::NAN, 5.0)), ..C90 }.check().is_err());
        assert!(Class { second: Some((CLASS_CYCLES, 5.0)), ..C90 }.check().is_ok());
        let early = Class { second: Some((1e6, 5.0)), ..C90 }.check().unwrap_err().to_string();
        assert!(early.contains("before the 2000000 cycles"), "{early}");
    }

    /// Miner's sum over a block with one cycle of the whole range and two of half of it.
    #[test]
    fn a_block_adds_its_cycles_damage() {
        let cycles = rainflow_repeated(&[0.0, 0.5, 0.0, 1.0, 0.0, 0.5]);
        close(C90.damage(&cycles, 180.0), 1.0 / 250_000.0 + 2.0 / 2_000_000.0, 1e-12);
        close(C90.damage(&rainflow_repeated(&[0.0, 1.0]), 90.0), 0.5e-6, 1e-12);
        assert_eq!(C90.damage(&cycles, 0.0), 0.0);
    }

    #[test]
    fn the_size_ahead_of_the_toe_counts_the_faces_read_in() {
        // Rows of 0.1 and 1.9: the toe touches the first, both readings of a thickness of 1 are in the second.
        let faces = plate(2, 1, |x, y| [if x < 1.5 { 0.1 * x } else { 2.0 }, y, 0.0]);
        for p in toe_points(&faces, &[1, 4], 1.0).unwrap() {
            assert!(p.readings.is_some());
            close(p.element_size, 1.9, 1e-12);
        }
    }

    /// A stress across the toe that is linear in front of it gives its value at the toe, on a
    /// plate at any angle; the stress along the toe and the shears of the plate do not count.
    #[test]
    fn a_linear_stress_is_exact_at_the_toe() {
        let (c, s) = (0.6, 0.8);
        // The direction ahead is (0.6, 0.8, 0) and the toe runs along Z.
        let faces = plate(6, 3, |x, y| [c * x, s * x, y]);
        let toe = [1, 8, 15, 22];
        let points = toe_points(&faces, &toe, 2.5).unwrap();
        assert_eq!(points.iter().map(|p| (p.node, p.along)).collect::<Vec<_>>(), [(1, 0.0), (8, 1.0), (15, 2.0), (22, 3.0)]);
        let field = |node: u32| {
            let i = f64::from((node - 1) % 7);
            let ahead = 100.0 - 7.0 * i;
            // σ = ahead d⊗d + 30 e⊗e, d the direction and e the toe's.
            Some([ahead * c * c, ahead * s * s, 30.0, ahead * c * s, 0.0, 0.0])
        };
        for p in &points {
            close(p.element_size, 1.0, 1e-12);
            let r = p.readings.as_ref().unwrap();
            let read = [r[0].stress(field).unwrap(), r[1].stress(field).unwrap()];
            close(read[0], 100.0 - 7.0 * 1.0, 1e-12);
            close(read[1], 100.0 - 7.0 * 2.5, 1e-12);
            close(hot_spot(read), 100.0, 1e-12);
        }
        assert_eq!(points[0].readings.as_ref().unwrap()[0].stress(|_| None), None);
    }

    /// On a pipe the readings follow the surface: a constant stress round it reads constant.
    #[test]
    fn a_curved_plate_is_followed() {
        let r = 20.0;
        let step = 0.05;
        let faces = plate(8, 2, |x, y| [r * libm::sin(step * x), y, r * libm::cos(step * x)]);
        let points = toe_points(&faces, &[1, 10, 19], 5.0).unwrap();
        let hoop = |node: u32| {
            let a = step * f64::from((node - 1) % 9);
            let (x, z) = (libm::cos(a), -libm::sin(a));
            Some([50.0 * x * x, 0.0, 50.0 * z * z, 0.0, 50.0 * x * z, 0.0])
        };
        for p in points {
            for r in p.readings.unwrap() {
                // The facets' chords are step/2 off the tangent at the nodes.
                close(r.stress(hoop).unwrap(), 50.0, 2e-3);
            }
        }
    }

    #[test]
    fn a_plate_that_ends_too_soon_has_no_readings() {
        let faces = plate(2, 1, |x, y| [x, y, 0.0]);
        let points = toe_points(&faces, &[1, 4], 2.0).unwrap();
        assert!(points.iter().all(|p| p.readings.is_some()));
        let points = toe_points(&faces, &[1, 4], 3.0).unwrap();
        assert!(points.len() == 2 && points.iter().all(|p| p.readings.is_none()));
    }

    /// Another part of the surface does not stand in for the plate where it ends, and a face beside the point does not
    /// hide the one it is over.
    #[test]
    fn readings_stay_on_the_toes_plate() {
        let short = plate(1, 1, |x, y| [0.6 * x, y, 0.0]);
        let mut both = short.clone();
        both.extend(plate(1, 1, |x, y| [0.8 + 1.2 * x, y, 0.0]).into_iter().map(|mut f| {
            f.nodes.iter_mut().for_each(|n| *n += 10);
            f
        }));
        for faces in [short, both] {
            let points = toe_points(&faces, &[1, 3], 1.0).unwrap();
            assert!(points.len() == 2 && points.iter().all(|p| p.readings.is_none()));
        }

        // The plate steps up to z = 0.3 past x = 0.5; a tongue at z = 0 ends at x = 0.8.
        let mut faces = plate(4, 1, |x, y| [0.5 * x, y, if x > 1.0 { 0.3 } else { 0.0 }]);
        faces.push(PlateFace { nodes: vec![2, 20, 21, 7], xyz: vec![[0.5, 0.0, 0.0], [0.8, 0.0, 0.0], [0.8, 1.0, 0.0], [0.5, 1.0, 0.0]] });
        let points = toe_points(&faces, &[1, 6], 1.0).unwrap();
        for p in points {
            let far = &p.readings.unwrap()[1];
            assert!((far.point[0] - 1.0).abs() < 0.2 && far.point[2] > 0.0, "{far:?}");
        }
    }

    /// A plate that ends a hair before the far point has no reading there; one that turns down at it has, whichever
    /// face is listed first.
    #[test]
    fn the_far_point_is_on_the_plate_at_its_full_distance() {
        let ends = |at: f64| toe_points(&plate(2, 1, |x, y| [0.5 * at * x, y, 0.0]), &[1, 4], 1.0).unwrap().iter().all(|p| p.readings.is_some());
        assert_eq!([0.96, 1.0 - 1e-9, 1.0, 1.2].map(ends), [false, true, true, true]);

        let mut faces = plate(2, 1, |x, y| if x < 1.5 { [x, y, 0.0] } else { [1.0, y, -1.0] });
        for _ in 0..2 {
            for p in toe_points(&faces, &[1, 4], 1.0).unwrap() {
                close(p.readings.unwrap()[1].point[0], 1.0, 1e-12);
            }
            faces.reverse();
        }
    }

    #[test]
    fn a_toe_off_the_surfaces_edge_is_refused() {
        let faces = plate(4, 2, |x, y| [x, y, 0.0]);
        let says = |toe: &[u32], t: f64| toe_points(&faces, toe, t).unwrap_err().to_string();
        // The line x = 2 has the surface on both sides; its ends are on the plate's edge.
        assert!(says(&[3, 8, 13], 1.0).contains("one side"), "{}", says(&[3, 8, 13], 1.0));
        assert!(says(&[1, 6, 99], 1.0).contains("99 of the toe is not on the surface"));
        assert!(says(&[1, 6], 0.0).contains("positive"));
        assert!(says(&[1, 6], f64::NAN).contains("positive"));
        assert!(toe_points(&faces, &[], 1.0).unwrap().is_empty());
        // Three faces round node 1, of which each has an edge of the toe to itself.
        let away = |k: f64| [libm::cos(k), libm::sin(k), 0.0];
        let fan: Vec<PlateFace> = [0.0, 2.0, 4.0]
            .into_iter()
            .zip([2, 4, 6])
            .map(|(k, n)| PlateFace { nodes: vec![1, n, n + 1], xyz: vec![[0.0; 3], away(k), away(k + 1.0)] })
            .collect();
        let branched = toe_points(&fan, &[1, 2, 4, 6], 0.1).unwrap_err().to_string();
        assert!(branched.contains("branches at node 1"), "{branched}");
        let broken = [PlateFace { nodes: vec![1, 2], xyz: vec![[0.0; 3]; 2] }];
        assert!(toe_points(&broken, &[1, 2], 1.0).is_err());
        let flat = [PlateFace { nodes: vec![1, 2, 3], xyz: vec![[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]] }];
        assert!(toe_points(&flat, &[1, 2], 1.0).unwrap_err().to_string().contains("no area"));
    }
}
