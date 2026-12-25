//! Forces of one surface mesh carried to another that does not match it: the tractions a fluid puts
//! on its wall faces, as nodal forces of a structure's faces.
//!
//! The method is the conservative load transfer of C. Farhat, M. Lesoinne, P. Le Tallec, *Load and
//! motion transfer algorithms for fluid/structure interaction problems with non-matching discrete
//! interfaces*, Comput. Methods Appl. Mech. Engrg. 157:95–114, 1998, §3: every quadrature point of
//! the source surface is paired with the closest point of the target surface, whose displacement is
//! the face's interpolation u = Σ Nᵢ uᵢ there. The work of the point's force f on that displacement,
//! f · Σ Nᵢ uᵢ, is the work of nodal forces Nᵢ f, so those are the target's loads.
//!
//! The shape functions sum to one, so the nodal forces add up to the source's whatever the two
//! meshes; their moment is the source's too, but for the gap between the paired points times the
//! force. A source point with no target face within the tolerance gives its force to none, and the
//! force left over is reported.
//!
//! The traction is constant over a source face (a finite-volume wall face has one value). A face is
//! cut into triangles about its centre and these evenly into smaller ones, no longer than the
//! target's faces are on average, each with the three-point rule that is exact to degree 2 (P. C.
//! Hammer, A. H. Stroud, *Numerical integration over simplexes*, Math. Tables Aids Comput.
//! 10:137–139, 1956). Matching triangles and parallelograms, whose shape functions are polynomials
//! of at most that degree in the plane, take the consistent nodal forces exactly. On another
//! quadrilateral they are not polynomials in x, and each nodal force has the rule's error, which
//! falls with the cuts; the sums above do not depend on it.

use std::collections::BTreeMap;

use fieldcraft_model::nodal::face_shape;

use crate::contact::{Aabb, Grid, Vec3, bounds, closest_point};
use crate::frame::{cross, dot, norm, sub};
use crate::{Error, Result};

/// Fewest and most pieces a source triangle's sides are cut into.
const MIN_CUTS: usize = 2;
/// A source face this many times longer than the target's faces is refused.
const MAX_CUTS: usize = 512;
/// Most Gauss–Newton steps onto a curved face, and halvings of one of them.
const MAX_PROJECTION_STEPS: usize = 30;
const MAX_HALVINGS: usize = 8;
/// Most quadrature points of one transfer.
const MAX_POINTS: usize = 50_000_000;
/// Most grid cells of the search.
const MAX_CELLS: usize = 1 << 22;
/// Units in the last place of the largest coordinate a point on a face may round off it.
const ROUNDING: f64 = 64.0;
/// Source faces between two checks for cancellation.
const CHECK_EVERY: usize = 256;

/// A source face and the force on it.
#[derive(Debug, Clone, PartialEq)]
pub struct SourceFace {
    /// Its corners, in order round it.
    pub corners: Vec<Vec3>,
    pub force: Vec3,
}

/// A target face: its node labels and their places, the corners first, then the mid-side nodes (3,
/// 4, 6 or 8 in the model's order).
#[derive(Debug, Clone, PartialEq)]
pub struct TargetFace {
    pub nodes: Vec<u32>,
    pub xyz: Vec<Vec3>,
}

/// A force and its moment about a point.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Resultant {
    pub force: Vec3,
    pub moment: Vec3,
}

impl Resultant {
    fn add(&mut self, at: Vec3, about: Vec3, f: Vec3) {
        let m = cross(sub(at, about), f);
        for k in 0..3 {
            self.force[k] += f[k];
            self.moment[k] += m[k];
        }
    }
}

/// What [`transfer`] did.
#[derive(Debug, Clone, PartialEq)]
pub struct Transfer {
    /// The force on each target node that takes some, by label.
    pub forces: BTreeMap<u32, Vec3>,
    /// The source's resultant, and that of `forces`.
    pub source: Resultant,
    pub target: Resultant,
    /// The source's area, and the part of it with a target face within the tolerance.
    pub area: f64,
    pub covered: f64,
    /// Σ |f| over the source, and the part of it given to no face.
    pub total: f64,
    pub lost: f64,
    /// The largest distance between two paired points.
    pub farthest: f64,
    /// The target faces no point reached, by index.
    pub untouched: Vec<usize>,
}

/// The mean of the largest box sides of `faces`: their size.
fn mean_size(faces: &[TargetFace]) -> f64 {
    let size = |f: &TargetFace| {
        let b = bounds(&f.xyz, 0.0);
        (0..3).map(|k| b[1][k] - b[0][k]).fold(0.0, f64::max)
    };
    if faces.is_empty() { 0.0 } else { faces.iter().map(size).sum::<f64>() / faces.len() as f64 }
}

/// Carry the forces of `source` to the nodes of `target`, pairing points at most `tolerance` apart;
/// moments are taken about `about` ([module docs](self)).
pub fn transfer(source: &[SourceFace], target: &[TargetFace], tolerance: f64, about: Vec3) -> Result<Transfer> {
    if !(tolerance >= 0.0 && tolerance.is_finite()) {
        return Err(Error::Invalid("the tolerance must be a length of zero or more".into()));
    }
    let finite = |points: &[Vec3]| points.iter().flatten().all(|c| c.is_finite());
    for (i, f) in source.iter().enumerate() {
        if f.corners.len() < 3 || !finite(&f.corners) || !finite(&[f.force]) {
            return Err(Error::Invalid(format!("source face {i} needs three corners or more and a force, all finite")));
        }
    }
    for (i, f) in target.iter().enumerate() {
        if !matches!(f.nodes.len(), 3 | 4 | 6 | 8) || f.xyz.len() != f.nodes.len() || !finite(&f.xyz) {
            return Err(Error::Invalid(format!("target face {i} needs 3, 4, 6 or 8 nodes with finite places")));
        }
    }
    // A point on a face is found there even with no tolerance: the round-off of the coordinates
    // at hand is allowed for.
    let largest = |points: &[Vec3]| points.iter().flatten().fold(0.0, |m: f64, c| m.max(c.abs()));
    let rounding = |m: f64| ROUNDING * f64::EPSILON * m;
    let size = mean_size(target);
    let boxes: Vec<Aabb> = target.iter().map(|f| bounds(&hull(&f.xyz), 0.0)).collect();
    let grid = Grid::new(&boxes, MAX_CELLS.min(8 * boxes.len().max(1)));

    let mut out = Transfer {
        forces: BTreeMap::new(),
        source: Resultant::default(),
        target: Resultant::default(),
        area: 0.0,
        covered: 0.0,
        total: 0.0,
        lost: 0.0,
        farthest: 0.0,
        untouched: Vec::new(),
    };
    let mut touched = vec![false; target.len()];
    let mut candidates = Vec::new();
    let mut points = 0usize;
    for (i, face) in source.iter().enumerate() {
        // The caller asks `progress::check` which it was.
        if i.is_multiple_of(CHECK_EVERY) && fieldcraft_model::progress::check().is_err() {
            return Err(Error::Invalid("the transfer was cancelled".into()));
        }
        let Some(pieces) = pieces(&face.corners, size, MAX_POINTS.saturating_sub(points)) else {
            return Err(Error::Invalid(format!(
                "the transfer needs more than {MAX_POINTS} points, or source face {i} is over {MAX_CUTS} times longer than the target's faces; use a finer source or a coarser target mesh"
            )));
        };
        points = points.saturating_add(pieces.len());
        let area: f64 = pieces.iter().map(|p| p.1).sum();
        if !(area > 0.0 && area.is_finite()) {
            return Err(Error::Invalid(format!("source face {i} has no area")));
        }
        for (x, a) in pieces {
            let f = face.force.map(|c| c * (a / area));
            out.source.add(x, about, f);
            out.area += a;
            out.total += libm::hypot(libm::hypot(f[0], f[1]), f[2]);
            let near = largest(&[x]);
            grid.candidates_in(&bounds(&[x], tolerance + rounding(near)), &mut candidates);
            // The closest face, the first of equally close ones.
            // Its index, face coordinates and distance.
            let mut best: Option<(usize, [f64; 2], f64)> = None;
            for &c in &candidates {
                let index = c as usize;
                let Some(t) = target.get(index) else { continue };
                let Some((xi, distance)) = nearest(&t.xyz, x) else { continue };
                if distance <= tolerance + rounding(near.max(largest(&t.xyz))) && best.is_none_or(|(.., b)| distance < b) {
                    best = Some((index, xi, distance));
                }
            }
            let Some((index, xi, distance)) = best else {
                out.lost += libm::hypot(libm::hypot(f[0], f[1]), f[2]);
                continue;
            };
            let Some(t) = target.get(index) else { continue };
            out.covered += a;
            out.farthest = out.farthest.max(distance);
            if let Some(seen) = touched.get_mut(index) {
                *seen = true;
            }
            let shape = face_shape(t.nodes.len(), xi[0], xi[1]).map_err(|e| Error::Invalid(e.to_string()))?;
            for ((node, at), n) in t.nodes.iter().zip(&t.xyz).zip(shape) {
                let share = f.map(|c| c * n);
                let sum = out.forces.entry(*node).or_insert([0.0; 3]);
                for k in 0..3 {
                    sum[k] += share[k];
                }
                out.target.add(*at, about, share);
            }
        }
    }
    if !(out.total.is_finite() && finite(&[out.source.force, out.source.moment, out.target.force, out.target.moment])) {
        return Err(Error::Invalid("the forces are too large to add up".into()));
    }
    out.untouched = touched.iter().enumerate().filter(|(_, t)| !**t).map(|(i, _)| i).collect();
    Ok(out)
}

/// Points whose convex hull holds a face of 3, 4, 6 or 8 nodes: the control points of its Bernstein form (G. Farin,
/// *Curves and Surfaces for CAGD*, 5th ed., Morgan Kaufmann 2002, §§5.1, 14.1, 17.1), as a quadratic face bulges past its nodes. A
/// side from a to b through its middle node m has the middle control point 2m − (a + b)/2; the inner one of an 8-node
/// face is Σm − ¾ Σc over its middle nodes m and corners c, from its shape functions' value at the centre, ½ Σm − ¼ Σc.
fn hull(xyz: &[Vec3]) -> Vec<Vec3> {
    let mut out = xyz.to_vec();
    let corners = xyz.len() / 2;
    if !matches!(xyz.len(), 6 | 8) {
        return out;
    }
    let (ends, middles) = xyz.split_at(corners);
    for (i, m) in middles.iter().enumerate() {
        if let (Some(a), Some(b)) = (ends.get(i), ends.get((i + 1) % corners)) {
            out.push([0, 1, 2].map(|k| 2.0 * m[k] - 0.5 * (a[k] + b[k])));
        }
    }
    if corners == 4 {
        out.push([0, 1, 2].map(|k| middles.iter().map(|m| m[k]).sum::<f64>() - 0.75 * ends.iter().map(|c| c[k]).sum::<f64>()));
    }
    out
}

/// The face coordinates of the point of a face of 3, 4, 6 or 8 nodes closest to `x`, and its
/// distance.
fn nearest(xyz: &[Vec3], x: Vec3) -> Option<([f64; 2], f64)> {
    // About the point: far from the origin the round-off of the places would drown the small steps of `onto_curved`.
    let local: Vec<Vec3> = xyz.iter().map(|p| sub(*p, x)).collect();
    let (xyz, x) = (local.as_slice(), [0.0; 3]);
    let corners = if xyz.len().is_multiple_of(4) { 4 } else { 3 };
    let corner = xyz.get(..corners)?;
    let p = closest_point(corner, x)?;
    let mut best = (p.xi, p.distance);
    // A skew quadrilateral's projection can stop short on its boundary: its edges are straight,
    // so each is tried too.
    if let &[a, b, c, d] = corner {
        let edges =
            [(a, b, [-1.0, -1.0], [1.0, -1.0]), (b, c, [1.0, -1.0], [1.0, 1.0]), (c, d, [1.0, 1.0], [-1.0, 1.0]), (d, a, [-1.0, 1.0], [-1.0, -1.0])];
        for (from, to, start, end) in edges {
            let edge = sub(to, from);
            let length = dot(edge, edge);
            let u = if length > 0.0 { (dot(sub(x, from), edge) / length).clamp(0.0, 1.0) } else { 0.0 };
            let distance = norm(sub(x, [0, 1, 2].map(|k| from[k] + u * edge[k])));
            if distance < best.1 {
                best = ([0, 1].map(|k| start[k] + u * (end[k] - start[k])), distance);
            }
        }
    }
    if xyz.len() == corners {
        return Some(best);
    }
    // The steps stop where the distance is stationary, which the foot of the flat face can be without being closest (over
    // the top of a dome): the corner and the middle node closest to the point are starts too.
    const TRIANGLE: [[f64; 2]; 6] = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5]];
    const SQUARE: [[f64; 2]; 8] = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0], [0.0, -1.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0]];
    let places: &[[f64; 2]] = if corners == 3 { &TRIANGLE } else { &SQUARE };
    let nodes: Vec<(f64, [f64; 2])> = xyz.iter().zip(places).map(|(p, xi)| (norm(sub(*p, x)), *xi)).collect();
    let closest = |of: &[(f64, [f64; 2])]| of.iter().min_by(|a, b| a.0.total_cmp(&b.0)).map(|n| n.1);
    let (ends, middles) = nodes.split_at(corners);
    let found = [Some(best.0), closest(ends), closest(middles)].into_iter().flatten().filter_map(|start| onto_curved(xyz, x, start));
    Some(found.min_by(|a, b| a.1.total_cmp(&b.1)).unwrap_or(best))
}

/// From `start`, Gauss–Newton steps (halved until they come closer) onto the quadratic face of 6
/// or 8 nodes, within its reference triangle or square; where the full step does not come closer,
/// steps along the reference axes and the triangle's long side.
fn onto_curved(xyz: &[Vec3], x: Vec3, start: [f64; 2]) -> Option<([f64; 2], f64)> {
    let triangle = xyz.len() == 6;
    let inside = |[s, t]: [f64; 2]| {
        if triangle {
            let over = 0.5 * (s.max(0.0) + t.max(0.0) - 1.0).max(0.0);
            let s1 = (s.max(0.0) - over).clamp(0.0, 1.0);
            [s1, (t.max(0.0) - over).clamp(0.0, 1.0 - s1)]
        } else {
            [s.clamp(-1.0, 1.0), t.clamp(-1.0, 1.0)]
        }
    };
    let at = |[s, t]: [f64; 2]| -> Option<Vec3> {
        let n = face_shape(xyz.len(), s, t).ok()?;
        Some([0, 1, 2].map(|k| xyz.iter().zip(&n).map(|(p, n)| p[k] * n).sum()))
    };
    let mut xi = inside(start);
    let mut distance = norm(sub(at(xi)?, x));
    // Central differences: exact for the quadratic terms.
    let h = 1e-6; // unit-factors: a step in face coordinates, not a conversion
    for _ in 0..MAX_PROJECTION_STEPS {
        let [s, t] = xi;
        let slope = |ahead: Vec3, behind: Vec3| sub(ahead, behind).map(|c| c / (2.0 * h));
        let (a, b) = (slope(at([s + h, t])?, at([s - h, t])?), slope(at([s, t + h])?, at([s, t - h])?));
        let r = sub(at(xi)?, x);
        let (haa, hab, hbb, ga, gb) = (dot(a, a), dot(a, b), dot(b, b), dot(a, r), dot(b, r));
        let det = haa * hbb - hab * hab;
        let along = |d: [f64; 2]| {
            let j = [0, 1, 2].map(|k| d[0] * a[k] + d[1] * b[k]);
            let u = -dot(j, r) / dot(j, j);
            [d[0] * u, d[1] * u]
        };
        let full = [-(hbb * ga - hab * gb) / det, -(haa * gb - hab * ga) / det];
        let mut closer = None;
        'steps: for step in [full, along([1.0, 0.0]), along([0.0, 1.0]), along([1.0, -1.0])] {
            let mut scale = 1.0;
            for _ in 0..MAX_HALVINGS {
                let next = inside([s + scale * step[0], t + scale * step[1]]);
                let d = norm(sub(at(next)?, x));
                if d < distance {
                    closer = Some((next, d));
                    break 'steps;
                }
                scale *= 0.5;
            }
        }
        let Some((next, d)) = closer else { break };
        let small = distance - d <= f64::EPSILON * distance;
        (xi, distance) = (next, d);
        if small {
            break;
        }
    }
    Some((xi, distance))
}

/// The quadrature points and weights (areas) of the triangles a face is cut into, their sides at most about `size`.
/// `None` when there would be more than `most` points, or more than [`MAX_CUTS`] cuts of a side.
fn pieces(corners: &[Vec3], size: f64, most: usize) -> Option<Vec<(Vec3, f64)>> {
    let count = corners.len() as f64;
    let centre = [0, 1, 2].map(|k| corners.iter().map(|c| c[k]).sum::<f64>() / count);
    // The cuts of each corner's triangle, counted before any point is made.
    let mut cuts = Vec::with_capacity(corners.len());
    let mut points = 0usize;
    for (i, &a) in corners.iter().enumerate() {
        let b = corners.get((i + 1) % corners.len()).copied().unwrap_or(a);
        let longest = norm(sub(a, centre)).max(norm(sub(b, centre))).max(norm(sub(b, a)));
        let wanted = if size > 0.0 { (longest / size).ceil() } else { 1.0 };
        if !(wanted <= MAX_CUTS as f64) {
            return None;
        }
        let n = (wanted as usize).max(MIN_CUTS);
        points = points.saturating_add(3 * n * n);
        cuts.push(n);
    }
    if points > most {
        return None;
    }
    let mut out = Vec::with_capacity(points);
    for ((i, &a), n) in corners.iter().enumerate().zip(cuts) {
        let b = corners.get((i + 1) % corners.len()).copied().unwrap_or(a);
        let (u, v) = (sub(a, centre), sub(b, centre));
        let area = 0.5 * norm(cross(u, v)) / (3 * n * n) as f64;
        let mut push = |s: f64, t: f64| out.push(([0, 1, 2].map(|k| centre[k] + (s * u[k] + t * v[k]) / n as f64), area));
        for p in 0..n {
            for q in 0..n - p {
                let (s, t) = (p as f64, q as f64);
                push(s + 1.0 / 6.0, t + 1.0 / 6.0);
                push(s + 2.0 / 3.0, t + 1.0 / 6.0);
                push(s + 1.0 / 6.0, t + 2.0 / 3.0);
                if p + q + 2 <= n {
                    push(s + 5.0 / 6.0, t + 5.0 / 6.0);
                    push(s + 1.0 / 3.0, t + 5.0 / 6.0);
                    push(s + 5.0 / 6.0, t + 1.0 / 3.0);
                }
            }
        }
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The faces of the box [0, a] × [0, b] × [0, c] cut `n` ways along each side: corners, and the
    /// area times the normal out of the box.
    fn faces([a, b, c]: Vec3, n: usize) -> Vec<(Vec<Vec3>, Vec3)> {
        let size = [a, b, c];
        let mut out = Vec::new();
        for axis in 0..3 {
            let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
            for (end, sign) in [(0.0, -1.0), (size[axis], 1.0)] {
                for i in 0..n {
                    for j in 0..n {
                        let at = |i: usize, j: usize| {
                            let mut x = [0.0; 3];
                            x[axis] = end;
                            x[u] = size[u] * i as f64 / n as f64;
                            x[v] = size[v] * j as f64 / n as f64;
                            x
                        };
                        let mut area = [0.0; 3];
                        area[axis] = sign * size[u] * size[v] / (n * n) as f64;
                        out.push((vec![at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)], area));
                    }
                }
            }
        }
        out
    }

    const BOX: Vec3 = [2.0, 1.0, 0.5];

    /// The box's faces as a target, its nodes labelled by place; with mid-side nodes when asked.
    fn target(n: usize, quadratic: bool) -> Vec<TargetFace> {
        let mut labels: BTreeMap<[i64; 3], u32> = BTreeMap::new();
        faces(BOX, n)
            .into_iter()
            .map(|(corners, _)| {
                let mut xyz = corners.clone();
                if quadratic {
                    xyz.extend((0..4).map(|i| [0, 1, 2].map(|k| 0.5 * (corners[i][k] + corners[(i + 1) % 4][k]))));
                }
                let nodes = xyz
                    .iter()
                    .map(|x| {
                        let next = labels.len() as u32 + 1;
                        *labels.entry(x.map(|c| (c * 65536.0).round() as i64)).or_insert(next)
                    })
                    .collect();
                TargetFace { nodes, xyz }
            })
            .collect()
    }

    /// The box's faces under the pressure `p` at their centres, pushing inwards.
    fn pressed(n: usize, p: impl Fn(Vec3) -> f64) -> Vec<SourceFace> {
        faces(BOX, n)
            .into_iter()
            .map(|(corners, area)| {
                let centre = [0, 1, 2].map(|k| corners.iter().map(|c| c[k]).sum::<f64>() / 4.0);
                SourceFace { force: area.map(|s| -p(centre) * s), corners }
            })
            .collect()
    }

    fn near(a: Vec3, b: Vec3, tolerance: f64) {
        assert!((0..3).all(|k| (a[k] - b[k]).abs() <= tolerance), "{a:?} is not {b:?}");
    }

    #[test]
    fn a_uniform_pressure_on_a_closed_body_has_no_resultant() {
        for (n, m, quadratic) in [(3, 5, false), (5, 3, false), (4, 3, true)] {
            let t = transfer(&pressed(n, |_| 7.0), &target(m, quadratic), 0.01, [0.3, 0.2, 0.1]).unwrap();
            near(t.target.force, [0.0; 3], 1e-12);
            near(t.target.moment, [0.0; 3], 1e-12);
            assert!(t.lost == 0.0 && t.untouched.is_empty());
            assert!((t.area - 7.0).abs() < 1e-12 && (t.covered - t.area).abs() < 1e-12, "{} {}", t.area, t.covered);
        }
    }

    /// p = γ (h − z): the force is γ V upwards, through the middle of the box (Archimedes).
    #[test]
    fn a_hydrostatic_pressure_lifts_with_the_weight_of_the_volume() {
        let gamma = 9810.0;
        for (n, m) in [(4, 6), (6, 4)] {
            let t = transfer(&pressed(n, |x| gamma * (3.0 - x[2])), &target(m, false), 0.01, [1.0, 0.5, 0.25]).unwrap();
            near(t.target.force, [0.0, 0.0, gamma * 1.0], 1e-8);
            near(t.target.moment, [0.0; 3], 1e-8);
            near(t.target.moment, t.source.moment, 1e-8);
        }
    }

    /// The nodal forces of a uniform pressure on matching linear faces are the consistent ones.
    #[test]
    fn matching_faces_take_the_consistent_nodal_forces() {
        let xyz = vec![[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 3.0, 0.0], [0.0, 3.0, 0.0]];
        let source = SourceFace { corners: xyz.clone(), force: [0.0, 0.0, -24.0] };
        let t = transfer(&[source], &[TargetFace { nodes: vec![4, 3, 2, 1], xyz }], 0.0, [0.0; 3]).unwrap();
        assert_eq!((t.forces.len(), t.lost), (4, 0.0));
        for f in t.forces.values() {
            near(*f, [0.0, 0.0, -6.0], 1e-12);
        }
    }

    /// A shear along the wall gives area times shear, also across a gap within the tolerance, whose
    /// moment differs by the gap times the force.
    #[test]
    fn a_shear_keeps_its_force_across_a_gap() {
        let square = |z: f64| vec![[0.0, 0.0, z], [1.0, 0.0, z], [1.0, 1.0, z], [0.0, 1.0, z]];
        let source = [SourceFace { corners: square(0.02), force: [0.4, 0.0, 0.0] }];
        let wall = [TargetFace { nodes: vec![1, 2, 3, 4], xyz: square(0.0) }];
        let t = transfer(&source, &wall, 0.05, [0.0; 3]).unwrap();
        near(t.target.force, [0.4, 0.0, 0.0], 1e-14);
        assert!((t.farthest - 0.02).abs() < 1e-14);
        assert!((t.source.moment[1] - t.target.moment[1] - 0.4 * 0.02).abs() < 1e-14);
        // Farther than the tolerance it reaches nothing.
        let none = transfer(&source, &wall, 0.01, [0.0; 3]).unwrap();
        assert!(none.forces.is_empty() && none.covered == 0.0 && (none.lost - none.total).abs() < 1e-14);
        assert_eq!(none.untouched, [0]);
    }

    /// The dome z = 2 − s² − t² over its nodes at z = 0 and 1: its top is found, though it lies outside the nodes' box,
    /// and a point under the middle is as close as its closest rim, not as the top the flat face leads to.
    #[test]
    fn a_dome_is_searched_past_its_nodes() {
        let corners = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
        let middles = [[0.0, -1.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0]];
        let xyz: Vec<Vec3> = corners.iter().map(|c| [c[0], c[1], 0.0]).chain(middles.iter().map(|c| [c[0], c[1], 1.0])).collect();
        let top = bounds(&hull(&xyz), 0.0)[1][2];
        assert!(top >= 2.0, "{top}");
        // r² + (2 − r²)² is least at r² = 3/2: √(7/4).
        let (_, distance) = nearest(&xyz, [0.0; 3]).unwrap();
        assert!((distance - 1.75_f64.sqrt()).abs() < 1e-9, "{distance}");

        // Far from the origin it is the same point (2²⁷ and the places are exact in binary).
        let (far, x) = (134_217_728.0, [0.3125, 0.4375, 0.5]);
        let moved: Vec<Vec3> = xyz.iter().map(|p| p.map(|c| c + far)).collect();
        assert_eq!(nearest(&moved, x.map(|c| c + far)), nearest(&xyz, x));

        // Small faces beside the dome make the search grid fine enough to leave its top out by the nodes' box.
        let small = (0..8u32).map(|j| {
            let (x, h) = (2.0 + 0.01 * f64::from(j), 0.005);
            let first = 9 + 4 * j;
            TargetFace { nodes: (first..first + 4).collect(), xyz: vec![[x, 0.0, 0.0], [x + h, 0.0, 0.0], [x + h, h, 0.0], [x, h, 0.0]] }
        });
        let target: Vec<TargetFace> = std::iter::once(TargetFace { nodes: (1..=8).collect(), xyz: xyz.clone() }).chain(small).collect();
        let h = 0.01;
        let source = SourceFace { corners: vec![[-h, -h, 2.0], [h, -h, 2.0], [h, h, 2.0], [-h, h, 2.0]], force: [0.0, 0.0, -1.0] };
        let t = transfer(&[source], &target, 0.01, [0.0; 3]).unwrap();
        assert_eq!(t.lost, 0.0);
        near(t.target.force, [0.0, 0.0, -1.0], 1e-12);
    }

    #[test]
    fn bad_input_is_refused() {
        let xyz = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let source = SourceFace { corners: xyz.clone(), force: [1.0, 0.0, 0.0] };
        let face = TargetFace { nodes: vec![1, 2, 3], xyz: xyz.clone() };
        let run = |s: SourceFace, t: TargetFace, tolerance: f64| transfer(&[s], &[t], tolerance, [0.0; 3]);
        assert!(run(source.clone(), face.clone(), f64::NAN).is_err());
        assert!(run(SourceFace { force: [f64::NAN; 3], ..source.clone() }, face.clone(), 0.1).is_err());
        assert!(run(SourceFace { corners: vec![xyz[0]; 3], ..source.clone() }, face.clone(), 0.1).is_err());
        let huge = SourceFace { force: [1.5e308, 0.0, 0.0], ..source.clone() };
        assert!(transfer(&[huge.clone(), huge], std::slice::from_ref(&face), 0.1, [0.0; 3]).is_err(), "the sum overflows");
        assert!(run(source, TargetFace { nodes: vec![1, 2], ..face }, 0.1).is_err());
    }
}
