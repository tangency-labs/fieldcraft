//! What the shape of a body asks of the elements on each of its faces: how tightly the face
//! curves, and how thick the wall behind it is.
//!
//! An element of size `h` on a surface of radius of curvature `ρ` turns by `h / ρ` (the
//! geometric size map of P. J. Frey and P.-L. George, *Mesh Generation: Application to Finite
//! Elements*, 2nd ed., Wiley–ISTE, 2008), and a wall of thickness `t` holds `t / h` elements
//! across it (S. J. Owen and S. Saigal, *Surface mesh sizing control*, Int. J. Numer. Meth.
//! Engng 47 (2000) 497–511). Both are measured at points spread evenly over the face. The face's
//! own values are those that all but [`LEFT_OUT`] of its area exceeds: a cone narrows to nothing
//! at its apex and a wedge at its edge, and one point there must not size the whole face.

use crate::surface::BoundarySurface;
use crate::tet::geometry::{AnalyticSurface, MIN_TURN, Tree, closest_on_triangle};

type P = [f64; 3];

/// The share of a face's area whose tighter curves and thinner walls are left out.
pub const LEFT_OUT: f64 = 0.05;
/// About how many points a face is measured at.
const POINTS: f64 = 200.0;
/// Most divisions of a triangle's side.
const MOST: usize = 16;
/// Two faces are the sides of one wall when their outward normals are more than 120° apart, as
/// in the tetrahedral mesher ([`crate::tet::geometry::Tessellation::thickness`]).
const FACING: f64 = -0.5;

/// What a face asks for; infinite where it asks for nothing.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FaceNeeds {
    /// The smallest radius of curvature.
    pub radius: f64,
    /// The distance through the solid to the nearest face that faces this one from behind.
    pub thickness: f64,
}

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: P) -> f64 {
    dot(a, a).sqrt()
}

/// The unit normal of a triangle and its area; no normal for one without area.
fn normal([a, b, c]: [P; 3]) -> (Option<P>, f64) {
    let (u, v) = (sub(b, a), sub(c, a));
    let n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
    let twice = norm(n);
    ((twice > 0.0 && twice.is_finite()).then(|| n.map(|x| x / twice)), 0.5 * twice)
}

/// The middles of the `k²` equal triangles a triangle divides into.
fn middles([a, b, c]: [P; 3], k: usize) -> Vec<P> {
    let at = |s: f64, t: f64| std::array::from_fn(|i| a[i] + (b[i] - a[i]) * s / k as f64 + (c[i] - a[i]) * t / k as f64);
    let mut out = Vec::with_capacity(k * k);
    for i in 0..k {
        for j in 0..k - i {
            out.push(at(i as f64 + 1.0 / 3.0, j as f64 + 1.0 / 3.0));
            if i + j + 1 < k {
                out.push(at(i as f64 + 2.0 / 3.0, j as f64 + 2.0 / 3.0));
            }
        }
    }
    out
}

/// The value that all but [`LEFT_OUT`] of the area exceeds, of `(value, area)` samples.
fn low(mut samples: Vec<(f64, f64)>) -> f64 {
    samples.sort_by(|a, b| a.0.total_cmp(&b.0));
    let most = LEFT_OUT * samples.iter().map(|s| s.1).sum::<f64>();
    let mut passed = 0.0;
    for (value, area) in samples {
        passed += area;
        if passed > most {
            return value;
        }
    }
    f64::INFINITY
}

/// What each of the `faces` B-rep faces of a closed surface asks for; `analytic[face]` is a face's
/// exact surface when known, else its curvature comes from the turns between its triangles.
pub fn face_needs(surface: &BoundarySurface, analytic: &[Option<AnalyticSurface>], faces: usize) -> Vec<FaceNeeds> {
    let triangles = surface.triangles();
    let point = |v: u32| surface.points().get(v as usize).copied().unwrap_or([0.0; 3]);
    let corners: Vec<[P; 3]> = triangles.iter().map(|t| t.map(point)).collect();
    let normals: Vec<(Option<P>, f64)> = corners.iter().map(|c| normal(*c)).collect();
    let boxes: Vec<(P, P)> = corners
        .iter()
        .map(|c| {
            let end = |pick: fn(f64, f64) -> f64| std::array::from_fn(|k| pick(pick(c[0][k], c[1][k]), c[2][k]));
            (end(f64::min), end(f64::max))
        })
        .collect();
    let tree = Tree::build(&boxes);
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); faces];
    for (i, f) in surface.tri_face().iter().enumerate() {
        if let Some(m) = members.get_mut(*f as usize) {
            m.push(i);
        }
    }
    // The wall behind `p` on a triangle of normal `n`.
    let wall = |p: P, n: P| -> f64 {
        let accept = |t: u32| normals.get(t as usize).and_then(|m| m.0).is_some_and(|m| dot(m, n) < FACING);
        let distance = |t: u32| {
            let Some([a, b, c]) = corners.get(t as usize).copied() else { return (f64::INFINITY, [0.0; 4]) };
            let d = sub(closest_on_triangle(p, a, b, c), p);
            // One in front is across a gap, not a wall.
            let d2 = if dot(d, n) < 0.0 { dot(d, d) } else { f64::INFINITY };
            (d2, [d2, 0.0, 0.0, 0.0])
        };
        tree.nearest4(p, &accept, &distance).map_or(f64::INFINITY, |r| r[0].sqrt())
    };
    // The smallest radius the turns to the neighbours in the same face make: the turn over the
    // shared edge in the distance between the middles, measured square to that edge.
    let turned = |i: usize| -> f64 {
        let (Some(c), Some((Some(n), _)), Some(near)) = (corners.get(i), normals.get(i), surface.neighbors().get(i)) else { return f64::INFINITY };
        let middle = |c: &[P; 3]| -> P { std::array::from_fn(|k| (c[0][k] + c[1][k] + c[2][k]) / 3.0) };
        let edges = [[c[0], c[1]], [c[1], c[2]], [c[2], c[0]]];
        near.iter()
            .zip(edges)
            .map(|(j, edge)| (*j as usize, edge))
            .filter(|(j, _)| surface.tri_face().get(*j) == surface.tri_face().get(i))
            .filter_map(|(j, [a, b])| {
                let turn = norm(sub(normals.get(j)?.0?, *n));
                let (d, e) = (sub(middle(corners.get(j)?), middle(c)), sub(b, a));
                let along = dot(d, e) / dot(e, e);
                let across = norm(std::array::from_fn(|k| d[k] - along * e[k]));
                (turn > MIN_TURN && across > 0.0).then_some(across / turn)
            })
            .fold(f64::INFINITY, f64::min)
    };
    fieldcraft_parallel::map(faces, |face| {
        let own = members.get(face).map(Vec::as_slice).unwrap_or_default();
        let exact = analytic.get(face).and_then(Option::as_ref);
        let whole: f64 = own.iter().filter_map(|i| normals.get(*i)).map(|n| n.1).sum();
        let (mut radii, mut walls) = (Vec::new(), Vec::new());
        for &i in own {
            let (Some(c), Some((Some(n), area))) = (corners.get(i), normals.get(i)) else { continue };
            let k = ((POINTS * area / whole).sqrt().ceil() as usize).clamp(1, MOST);
            let share = area / (k * k) as f64;
            let free = if exact.is_none() { turned(i) } else { f64::INFINITY };
            for p in middles(*c, k) {
                radii.push((exact.map_or(free, |s| s.radius_at(p)), share));
                walls.push((wall(p, *n), share));
            }
        }
        FaceNeeds { radius: low(radii), thickness: low(walls) }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::SurfaceOptions;

    /// A closed prism: a polygon (counterclockwise) from z = 0 to `height`, each side its own
    /// face from 0, then the bottom and the top. The polygon is convex, or star-shaped about its
    /// first corner.
    fn prism(polygon: &[[f64; 2]], height: f64) -> BoundarySurface {
        let n = polygon.len() as u32;
        let points: Vec<P> = [0.0, height].iter().flat_map(|z| polygon.iter().map(|p| [p[0], p[1], *z])).collect();
        let (mut triangles, mut face) = (Vec::new(), Vec::new());
        for i in 0..n {
            let j = (i + 1) % n;
            triangles.extend([[i, j, j + n], [i, j + n, i + n]]);
            face.extend([i, i]);
        }
        for i in 1..n - 1 {
            triangles.extend([[0, i + 1, i], [n, n + i, n + i + 1]]);
            face.extend([n, n + 1]);
        }
        BoundarySurface::new(&points, &triangles, &face, &SurfaceOptions::default()).unwrap()
    }

    /// The middles of a triangle's parts are inside it, one for each part, about its own middle.
    #[test]
    fn middles_cover_the_triangle() {
        let t = [[0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [0.0, 6.0, 0.0]];
        for k in 1..=4 {
            let m = middles(t, k);
            assert_eq!(m.len(), k * k);
            assert!(m.iter().all(|p| p[0] > 0.0 && p[1] > 0.0 && p[0] / 3.0 + p[1] / 6.0 < 1.0));
            let mean = |a: usize| m.iter().map(|p| p[a]).sum::<f64>() / m.len() as f64;
            assert!((mean(0) - 1.0).abs() < 1e-12 && (mean(1) - 2.0).abs() < 1e-12);
        }
    }

    /// Between a box's faces lie its own dimensions, however few triangles they have.
    #[test]
    fn a_boxs_walls_are_its_dimensions() {
        let s = prism(&[[0.0, 0.0], [20.0, 0.0], [20.0, 5.0], [0.0, 5.0]], 1.0);
        let needs = face_needs(&s, &[], 6);
        for (n, want) in needs.iter().zip([5.0, 20.0, 5.0, 20.0, 1.0, 1.0]) {
            assert!((n.thickness - want).abs() < 1e-12 && n.radius == f64::INFINITY, "{n:?} {want}");
        }
    }

    /// The legs of a channel are walls; the gap between them is not.
    #[test]
    fn a_gap_is_not_a_wall() {
        // A corner in the base, from which the whole section is seen: legs 1 thick, 8 apart, on a base 2 thick.
        let u = [[1.0, 2.0], [1.0, 12.0], [0.0, 12.0], [0.0, 0.0], [10.0, 0.0], [10.0, 12.0], [9.0, 12.0], [9.0, 2.0]];
        let points: Vec<P> = [0.0, 30.0].iter().flat_map(|z| u.iter().map(|p| [p[0], p[1], *z])).collect();
        let (mut triangles, mut face) = (Vec::new(), Vec::new());
        for i in 0..8u32 {
            let j = (i + 1) % 8;
            triangles.extend([[i, j, j + 8], [i, j + 8, i + 8]]);
            face.extend([i, i]);
        }
        for [a, b, c] in [[0u32, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 7], [7, 4, 5], [7, 5, 6]] {
            triangles.extend([[a, c, b], [a + 8, b + 8, c + 8]]);
            face.extend([8, 9]);
        }
        let s = BoundarySurface::new(&points, &triangles, &face, &SurfaceOptions::default()).unwrap();
        let needs = face_needs(&s, &[], 10);
        // The insides of the legs, facing each other over the gap; the base from inside; the ends.
        for (f, want) in [(0, 1.0), (6, 1.0), (7, 2.0), (8, 30.0), (9, 30.0)] {
            assert!((needs[f].thickness - want).abs() < 1e-9, "face {f}: {:?}", needs[f]);
        }
        assert!((needs[2].thickness - 1.0).abs() < 1e-9, "a leg from outside: {:?}", needs[2]);
    }

    /// A round bar as a polygon of one face curves with its radius, by its exact surface and by
    /// the turns between its triangles; a wedge is sized by what is behind most of its face.
    #[test]
    fn curves_and_wedges_are_measured_over_the_face() {
        let n = 48;
        let circle: Vec<[f64; 2]> = (0..n)
            .map(|i| {
                let a = std::f64::consts::TAU * f64::from(i) / f64::from(n);
                [3.0 * a.cos(), 3.0 * a.sin()]
            })
            .collect();
        let s = prism(&circle, 4.0);
        // One face all round: the sides' tags folded into 0, the ends 1 and 2.
        let tags: Vec<u32> = s.tri_face().iter().map(|f| f.saturating_sub(47)).collect();
        let s = BoundarySurface::new(s.points(), s.triangles(), &tags, &SurfaceOptions::default()).unwrap();
        let free = face_needs(&s, &[], 3)[0];
        // The middles of two right triangles on neighbouring facets are 2/3 of a facet apart: a
        // tessellation's own radius is at worst that much too small, never too large.
        assert!((free.radius / 2.0 - 1.0).abs() < 0.01, "{free:?}");
        let exact = AnalyticSurface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 3.0 };
        let needs = face_needs(&s, &[Some(exact)], 3);
        assert_eq!(needs[0].radius, 3.0);
        assert!((needs[1].thickness - 4.0).abs() < 1e-9 && needs[1].radius == f64::INFINITY);

        // A wedge 10 long and 2 high: thinner than 0.1 over a twentieth of its length.
        let wedge = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 2.0]], 5.0);
        let below = face_needs(&wedge, &[], 5)[0].thickness;
        assert!(below > 0.05 && below < 0.25, "{below}");
    }
}
