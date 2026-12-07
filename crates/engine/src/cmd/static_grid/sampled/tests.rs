//! The surface the display draws, on a unit square.

use fieldcraft_fcm_step::sampled::refine;

use super::*;

/// A unit square in z = 0 of two triangles, counter-clockwise seen from +z, on faces 0 and 1.
fn square() -> (Vec<[f64; 3]>, Vec<[u32; 3]>, Vec<u32>) {
    (vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]], vec![[0, 1, 2], [0, 2, 3]], vec![0, 1])
}

/// What was read stays with its point, and the surface the display draws: every point a node labelled from [`GRID_LABELS`] in order,
/// every triangle with its points' labels and its normal, and as feature lines the square's
/// outline and the diagonal between its two faces, no side inside a face.
#[test]
fn the_display_has_the_faces_outlines() {
    let (points, triangles, faces) = square();
    let s = refine(&points, &triangles, &faces, |x| (0.3, x)).unwrap();
    // What was read at each point stays with it, and each point lies on its triangles' face.
    assert_eq!(s.values, s.points);
    for (p, face) in s.points.iter().zip(s.point_faces()) {
        if p[0] != p[1] {
            assert_eq!(face, Some(u32::from(p[1] > p[0])), "{p:?}");
        }
    }
    let d = display(&s).unwrap();
    assert_eq!(d.nodes.len(), s.points.len());
    assert!(d.nodes.iter().enumerate().all(|(i, n)| n.label == GRID_LABELS + i as u32 && n.p == Vec3::from(s.points[i])));
    assert_eq!(d.tris.len(), s.triangles.len());
    for (tri, t) in d.tris.iter().zip(&s.triangles) {
        assert_eq!(tri.nodes, t.map(|i| GRID_LABELS + i));
        assert!((tri.normal.z - 1.0).abs() < 1e-12, "{tri:?}");
    }
    let length: f64 = d.edges.iter().map(|e| (e.p[1] - e.p[0]).len()).sum();
    assert!((length - 4.0 - 2.0f64.sqrt()).abs() < 1e-12, "{length}");
    assert!(d.edges.iter().all(|e| e.feature));
    assert_eq!((d.bounds.min, d.bounds.max), (Vec3::ZERO, Vec3::new(1.0, 1.0, 0.0)));
}
