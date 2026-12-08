//! The refinement of a triangulation for sampling, on a unit square: sides no longer than the
//! spacing, conforming, in the triangles' orientation and over the same area; its caps.

use std::collections::BTreeMap;

use super::*;

/// A unit square in z = 0 of two triangles, counter-clockwise seen from +z, on faces 0 and 1.
fn square() -> (Vec<[f64; 3]>, Vec<[u32; 3]>, Vec<u32>) {
    (vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]], vec![[0, 1, 2], [0, 2, 3]], vec![0, 1])
}

/// The distance between two points.
fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    frame::norm(frame::sub(a, b))
}

/// Twice the signed area of a triangle's projection on z = 0.
fn twice_area(s: &Sampled<()>, t: [u32; 3]) -> f64 {
    let p = t.map(|i| s.points[i as usize]);
    (p[1][0] - p[0][0]) * (p[2][1] - p[0][1]) - (p[1][1] - p[0][1]) * (p[2][0] - p[0][0])
}

/// How many triangles have each side.
fn shared(s: &Sampled<()>) -> BTreeMap<(u32, u32), usize> {
    let mut out = BTreeMap::new();
    for t in &s.triangles {
        for k in 0..3 {
            *out.entry(side(t[k], t[(k + 1) % 3])).or_default() += 1;
        }
    }
    out
}

/// A side is on the square's boundary when its two ends are on one of its edges.
fn on_boundary(s: &Sampled<()>, (a, b): (u32, u32)) -> bool {
    let (p, q) = (s.points[a as usize], s.points[b as usize]);
    (0..2).any(|axis| [0.0, 1.0].iter().any(|edge| p[axis] == *edge && q[axis] == *edge))
}

/// Refined to a spacing, the square is conforming, keeps its faces and has no side longer.
#[test]
fn a_refined_triangulation_is_conforming_and_fine_enough() {
    let (points, triangles, faces) = square();
    for spacing in [0.5, 0.3, 0.1, 0.07] {
        let s = refine(&points, &triangles, &faces, |_, _| (spacing, ())).unwrap();
        assert_eq!(s.stopped, None, "{spacing}");
        assert_eq!((s.triangles.len(), s.points[..4].to_vec()), (s.tri_face.len(), points.clone()), "{spacing}");
        for (t, face) in s.triangles.iter().zip(&s.tri_face) {
            for k in 0..3 {
                assert!(distance(s.points[t[k] as usize], s.points[t[(k + 1) % 3] as usize]) <= spacing, "{spacing}: {t:?}");
            }
            // The first triangle had the points below the diagonal x = y, the second above.
            let centre = t.map(|i| s.points[i as usize]).iter().fold([0.0; 2], |c, p| [c[0] + p[0] / 3.0, c[1] + p[1] / 3.0]);
            assert_eq!(*face, u32::from(centre[1] > centre[0]), "{spacing}: {t:?}");
            assert!(twice_area(&s, *t) > 0.0, "{spacing}: {t:?}");
        }
        // The triangles cover the square once, and a side inside has two, one on the boundary
        // one: no point lies on a side it is not an end of.
        let area: f64 = s.triangles.iter().map(|t| twice_area(&s, *t) / 2.0).sum();
        assert!((area - 1.0).abs() < 1e-12, "{spacing}: {area}");
        for (side, count) in shared(&s) {
            assert_eq!(count, if on_boundary(&s, side) { 1 } else { 2 }, "{spacing}: {side:?}");
        }
    }
}

/// A coarse side beside a fine corner is halved as the longest side of a triangle split.
#[test]
fn a_fine_corner_beside_a_coarse_side_is_resolved() {
    // The side between the two coarse corners is never too long: halving only the sides that
    // are would run on endlessly, from those corners to points closing in on one another.
    let points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, 1.0, 0.0]];
    for fine in [0.45, 0.4, 0.3, 0.2] {
        let spacing = |x: [f64; 3]| if x[1] == 0.0 && (x[0] == 0.0 || x[0] == 1.0) { 2.0 } else { fine };
        let s = refine(&points, &[[0, 1, 2]], &[0], |x, _| (spacing(x), ())).unwrap();
        assert_eq!(s.stopped, None, "{fine}");
        for t in &s.triangles {
            for k in 0..3 {
                let (a, b) = (s.points[t[k] as usize], s.points[t[(k + 1) % 3] as usize]);
                assert!(distance(a, b) <= spacing(a).min(spacing(b)), "{fine}: {a:?} {b:?}");
            }
            assert!(twice_area(&s, *t) > 0.0, "{fine}: {t:?}");
        }
        let area: f64 = s.triangles.iter().map(|t| twice_area(&s, *t) / 2.0).sum();
        assert!((area - 0.5).abs() < 1e-12, "{fine}: {area}");
    }
}

/// A spacing below the coordinates' rounding is held at [`resolution`]: no point on another.
#[test]
fn no_point_is_added_on_top_of_another() {
    // A square a few hundred rounding units wide, far from the origin.
    let (corners, triangles, faces) = square();
    let points: Vec<[f64; 3]> = corners.iter().map(|p| [1.0 + 1e-13 * p[0], 1.0 + 1e-13 * p[1], 1.0]).collect();
    let floor = resolution(&points);
    assert!(floor > 0.0 && floor < 1e-14, "{floor}");
    let s = refine(&points, &triangles, &faces, |_, _| (floor, ())).unwrap();
    assert_eq!(s.stopped, None);
    let mut sorted: Vec<[u64; 3]> = s.points.iter().map(|p| p.map(f64::to_bits)).collect();
    sorted.sort_unstable();
    sorted.dedup();
    assert_eq!(sorted.len(), s.points.len());
    for t in &s.triangles {
        assert!(t[0] != t[1] && t[1] != t[2] && t[2] != t[0] && twice_area(&s, *t) > 0.0, "{t:?}");
    }
}

/// A cell's spacing is its size over the degree, at least the floor, unbounded for no size.
#[test]
fn the_spacing_is_held_at_the_floor() {
    assert_eq!(spacing(6.0, 2, 1.0), 3.0);
    assert_eq!(spacing(6.0, 0, 1.0), 6.0);
    assert_eq!(spacing(1e-20, 2, 1.0), 1.0);
    for size in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(spacing(size, 2, 1.0), f64::INFINITY, "{size}");
    }
}

/// A spacing far below what halving reaches, at one corner only, stops at the rounds' cap.
#[test]
fn the_rounds_are_capped() {
    let (points, triangles, faces) = square();
    let s = refine(&points, &triangles, &faces, |x, _| (if x == [0.0; 3] { 1e-30 } else { f64::INFINITY }, ())).unwrap();
    assert!(s.points.len() < MOST_POINTS / 8, "{}", s.points.len());
    assert_eq!(s.stopped, Some(Stopped::Rounds));
}

/// What is not a triangulation of its points is refused.
#[test]
fn a_broken_triangulation_is_refused() {
    let (points, triangles, _) = square();
    for (triangles, faces) in [(vec![[0, 1, 4]], vec![0]), (triangles, vec![0])] {
        let e = refine(&points, &triangles, &faces, |_, _| (0.5, ())).err().unwrap().to_string();
        assert!(e.contains("not a triangulation"), "{e}");
    }
}

/// A side takes the finer spacing of its ends: short near a fine corner, long far from it.
#[test]
fn a_side_takes_the_finer_spacing_of_its_ends() {
    let (points, triangles, faces) = square();
    let spacing = |x: [f64; 3]| if x[0] + x[1] < 0.5 { 0.1 } else { f64::INFINITY };
    let s = refine(&points, &triangles, &faces, |x, _| (spacing(x), ())).unwrap();
    assert_eq!(s.stopped, None);
    let mut longest = 0.0f64;
    for t in &s.triangles {
        for k in 0..3 {
            let (a, b) = (s.points[t[k] as usize], s.points[t[(k + 1) % 3] as usize]);
            let length = distance(a, b);
            assert!(length <= spacing(a).min(spacing(b)), "{a:?} {b:?}");
            longest = longest.max(length);
        }
    }
    assert!(longest > 0.5, "{longest}");
    // With no spacing at all, nothing is divided.
    let s = refine(&points, &triangles, &faces, |_, _| (f64::INFINITY, ())).unwrap();
    assert_eq!((s.points.len(), s.triangles, s.stopped), (4, triangles.clone(), None));
}

/// A spacing too fine for the points' cap stops the refinement conforming, and says so.
#[test]
fn the_points_are_capped() {
    let (points, triangles, faces) = square();
    let s = refine(&points, &triangles, &faces, |_, _| (1e-9, ())).unwrap();
    assert_eq!(s.stopped, Some(Stopped::Points));
    assert!(s.points.len() <= MOST_POINTS && s.points.len() > MOST_POINTS / 8, "{}", s.points.len());
    for (side, count) in shared(&s) {
        assert_eq!(count, if on_boundary(&s, side) { 1 } else { 2 }, "{side:?}");
    }
    // A triangulation that already has more points is kept as it is, and says so.
    let n = 501u32;
    let grid: Vec<[f64; 3]> = (0..n * n).map(|k| [f64::from(k % n), f64::from(k / n), 0.0]).collect();
    let mut cells = Vec::new();
    for j in 0..n - 1 {
        for i in 0..n - 1 {
            let k = j * n + i;
            cells.extend([[k, k + 1, k + n + 1], [k, k + n + 1, k + n]]);
        }
    }
    let faces = vec![0; cells.len()];
    let s = refine(&grid, &cells, &faces, |_, _| (0.5, ())).unwrap();
    assert!(grid.len() > MOST_POINTS);
    assert_eq!((s.stopped, s.points.len(), s.triangles.len()), (Some(Stopped::Points), grid.len(), cells.len()));
}

/// Each point is read with a face it lies on, one of its own body's.
#[test]
fn each_point_is_read_on_its_own_face() {
    // Two squares apart, faces 0 and 1 and faces 2 and 3, and a point of no triangle.
    let (mut points, mut triangles, mut faces) = square();
    points.extend(square().0.iter().map(|p| [p[0], p[1], 1.0]));
    triangles.extend(square().1.iter().map(|t| t.map(|i| i + 4)));
    faces.extend([2, 3]);
    points.push([5.0, 5.0, 5.0]);
    let s = refine(&points, &triangles, &faces, |_, face| (0.3, face)).unwrap();
    assert!(s.points.len() > 2 * 9, "{}", s.points.len());
    assert_eq!(s.values.get(8), Some(&None));
    for (p, face) in s.points.iter().zip(&s.values).skip(9) {
        let face = face.unwrap();
        assert_eq!(face >= 2, p[2] == 1.0, "{p:?}: {face}");
        // Off the diagonal, the face its triangles have.
        if p[0] != p[1] {
            assert_eq!(face % 2, u32::from(p[1] > p[0]), "{p:?}: {face}");
        }
    }
}
