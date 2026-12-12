//! Where a face lies on its body, in a word a person reads ("bottom", "side", "end", "top"): the
//! forms, the hover label and the messages name faces and walls by it.

use crate::SurfaceMesh;

/// A unit vector's off-axis parts below this are taken for zero: it is along that axis.
fn off_axis() -> f64 {
    f64::EPSILON.sqrt()
}

/// The length of `d`.
fn norm(d: [f64; 3]) -> f64 {
    d.iter().map(|c| c * c).sum::<f64>().sqrt()
}

/// The axis `d` lies along (0 for X, 1 for Y, 2 for Z), and whether it points the other way.
pub fn along(d: [f64; 3]) -> Option<(usize, bool)> {
    let n = norm(d);
    if !(n > 0.0 && n.is_finite()) {
        return None;
    }
    let on = |i: usize| d.iter().enumerate().filter(|(j, _)| *j != i).all(|(_, c)| (c / n).abs() <= off_axis());
    (0..3).find(|&i| on(i)).map(|i| (i, d.get(i).is_some_and(|c| *c < 0.0)))
}

/// Where a planar face square to an axis lies on its body: square to Z, `bottom` when it lies
/// `below` the body's centre, else `top`; square to the body's `longest` extent (an axis 0..3),
/// `end`; else `side`. `None` for a curved face. `normal`: the sum of its triangles' normals
/// times their areas; `area`: their total.
pub fn place(normal: [f64; 3], area: f64, longest: usize, below: bool) -> Option<&'static str> {
    // A planar face's triangles share one normal: the sum is as long as the area.
    if !(area > 0.0) || 1.0 - norm(normal) / area > off_axis() {
        return None;
    }
    Some(match along(normal)? {
        (2, _) if below => "bottom",
        (2, _) => "top",
        (axis, _) if axis == longest => "end",
        _ => "side",
    })
}

/// [`place`] of each of `faces` faces of `mesh` (by face index), from its triangles and the
/// mesh's extent.
pub fn face_places(mesh: &SurfaceMesh, faces: usize) -> Vec<Option<&'static str>> {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in &mesh.positions {
        for ((l, h), v) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
            *l = l.min(*v);
            *h = h.max(*v);
        }
    }
    let extent = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    let longest = extent.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)).map_or(0, |(k, _)| k);
    let centre = 0.5 * (lo[2] + hi[2]);
    // Per face: the sum of its triangles' normals times their areas, their area, and the sum of
    // their heights times their areas.
    let mut sums = vec![([0.0; 3], 0.0, 0.0); faces];
    for (t, f) in mesh.triangles.iter().zip(&mesh.tri_face) {
        let p = |i: u32| mesh.positions.get(i as usize).copied().unwrap_or_default();
        let (a, b, c) = (p(t[0]), p(t[1]), p(t[2]));
        let (u, v) = ([b[0] - a[0], b[1] - a[1], b[2] - a[2]], [c[0] - a[0], c[1] - a[1], c[2] - a[2]]);
        // Twice the triangle's area along its normal.
        let n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
        let Some((sum, area, height)) = sums.get_mut(*f as usize) else { continue };
        let w = 0.5 * norm(n);
        *sum = [sum[0] + 0.5 * n[0], sum[1] + 0.5 * n[1], sum[2] + 0.5 * n[2]];
        *area += w;
        *height += w * (a[2] + b[2] + c[2]) / 3.0;
    }
    sums.into_iter().map(|(sum, area, height)| place(sum, area, longest, area > 0.0 && height / area < centre)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A slab's faces: its caps bottom and top, its ends across its longest extent, its sides.
    #[test]
    fn faces_lie_where_their_normals_say() {
        assert_eq!(place([0.0, 0.0, -4.0], 4.0, 0, true), Some("bottom"));
        assert_eq!(place([0.0, 0.0, 4.0], 4.0, 0, false), Some("top"));
        assert_eq!(place([8.0, 0.0, 0.0], 8.0, 0, false), Some("end"));
        assert_eq!(place([0.0, 8.0, 0.0], 8.0, 0, false), Some("side"));
        assert_eq!(place([0.0, 0.0, 3.0], 4.0, 2, false), None, "curved: its normals do not add up to its area");
        assert_eq!(along([0.0, -2.0, 0.0]), Some((1, true)));
        assert_eq!(along([3.0, 0.0, 4.0]), None);
        // A unit square at z = 0 (face 0) and one at z = 1 facing up (face 1), 4 long in x.
        let mesh = SurfaceMesh {
            positions: vec![[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [4.0, 1.0, 0.0], [0.0, 1.0, 1.0], [4.0, 0.0, 1.0], [4.0, 1.0, 1.0]],
            triangles: vec![[0, 2, 1], [3, 4, 5]],
            tri_face: vec![0, 1],
            ..SurfaceMesh::default()
        };
        let places = face_places(&mesh, 3);
        assert_eq!(places[0], Some("bottom"));
        assert_eq!(places[2], None, "a face without triangles");
    }
}
