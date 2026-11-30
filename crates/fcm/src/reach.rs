//! Whether a triangle of the surface reaches into a cell or touches it, and which of two cells
//! owns a triangle that lies in the plane between them: decided exactly.
//!
//! A cell is cut when the surface passes through it, and a piece of the surface that lies in the
//! grid plane between two cells belongs to the one the material is in. Both are decisions, so
//! neither is taken from the sign of a rounded number: they are signs of the orientation
//! determinants of the triangle's corners and the cell's corners, evaluated with adaptive
//! precision ([`fieldcraft_mesh::predicates`]; J. R. Shewchuk, *Adaptive precision
//! floating-point arithmetic and fast robust geometric predicates*, Discrete Comput. Geom.
//! 18(3):305–363, 1997), and comparisons of coordinates.
//!
//! # A triangle and the inside of a box
//! A triangle T (closed) and the inside of a box B (open) have a point in common exactly when 0
//! lies inside their Minkowski difference D = B − T, a convex polytope. It lies outside or on
//! the boundary when one of D's faces has it on its outer side, and the outward normals of the
//! faces of the sum of two polytopes are those of their own faces and the cross products of an
//! edge of one with an edge of the other (S. Gottschalk, M. C. Lin, D. Manocha, *OBBTree: a
//! hierarchical structure for rapid interference detection*, SIGGRAPH 1996, the separating axis
//! theorem; for a triangle and a box, T. Akenine-Möller, *Fast 3D triangle-box overlap
//! testing*, J. Graphics Tools 6(1):29–33, 2001). That leaves thirteen directions, and along
//! each the test is a sign:
//! - a face of the box: every corner of the triangle lies at or beyond its plane, a comparison
//!   of coordinates;
//! - the triangle's plane: the eight corners of the box all lie on one side of it or on it,
//!   eight signs of `orient3d`;
//! - an edge of the triangle with an axis of the box: seen along that axis, the four corners of
//!   the box's rectangle all lie on the side of the edge's line the triangle is not on, or on
//!   it; signs of `orient2d` in the projection. An edge along the axis projects to a point and
//!   gives no direction.
//!
//! Touching does not count: a triangle that only meets the box's boundary does not reach into
//! it. A triangle of no area reaches into nothing.
//!
//! # A triangle and a box with its boundary
//! The integration of a cell reads every triangle that has a point in common with the closed
//! cell ([`touches`]). That is the same test with the other strictness: along each of the
//! thirteen directions the two are apart only when they are strictly apart, a corner on a plane
//! or on an edge's line counting as not apart. A triangle of no area is a segment or a point
//! here, with the directions it has left, and touches what it meets.
//!
//! # A triangle in a grid plane
//! A triangle whose three corners have the plane's coordinate lies in the plane. It belongs to
//! the cell on the material side, the one its outward normal points away from, where it covers
//! some of that cell's face: the sign of its orientation seen along the plane's axis, and the
//! same test as above in the plane (the triangle against the inside of the face's rectangle).

use fieldcraft_mesh::predicates::{Axis, Point3, Sign, orient2d_projected, orient3d, snap_to_domain};

use crate::Result;

/// A point of the predicates' domain: coordinates of a magnitude below it are zero
/// ([`snap_to_domain`]), and one above it is refused.
pub(crate) fn point(x: [f64; 3]) -> Result<Point3> {
    Ok(Point3::new(snap_to_domain(x[0]), snap_to_domain(x[1]), snap_to_domain(x[2]))?)
}

/// The bounds of a box as the exact tests read them: in the predicates' domain, as the corners
/// of the triangles are ([`point`]), so that a comparison of coordinates and a sign of a
/// predicate read one set of numbers. (A bound below the domain's smallest magnitude is zero,
/// and so is a corner of a triangle in that plane; the grid keeps its planes further apart
/// than that, `Grid::over`.)
fn bounds(lo: [f64; 3], hi: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    (lo.map(snap_to_domain), hi.map(snap_to_domain))
}

/// A triangle of the surface as the exact tests read it.
#[derive(Debug, Clone)]
pub(crate) struct Corners {
    points: [Point3; 3],
    lo: [f64; 3],
    hi: [f64; 3],
    /// Its orientation seen along each axis: the sign of that component of its normal.
    facing: [Sign; 3],
}

impl Corners {
    pub(crate) fn new(triangle: &[[f64; 3]; 3]) -> Result<Corners> {
        let points = [point(triangle[0])?, point(triangle[1])?, point(triangle[2])?];
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in &points {
            let c = p.coords();
            for a in 0..3 {
                lo[a] = lo[a].min(c[a]);
                hi[a] = hi[a].max(c[a]);
            }
        }
        let facing = Axis::ALL.map(|axis| orient2d_projected(&points[0], &points[1], &points[2], axis));
        Ok(Corners { points, lo, hi, facing })
    }

    /// Whether the triangle has an area.
    pub(crate) fn has_area(&self) -> bool {
        self.facing.iter().any(|sign| !sign.is_zero())
    }

    /// Whether the triangle reaches the plane across `axis` at the coordinate `at`: its corners
    /// are not all on one side of it. Read as the exact tests read the two ([`point`]).
    pub(crate) fn spans(&self, axis: usize, at: f64) -> bool {
        let at = snap_to_domain(at);
        matches!((self.lo.get(axis), self.hi.get(axis)), (Some(lo), Some(hi)) if *lo <= at && at <= *hi)
    }
}

/// Whether the point `at` ([`point`]) lies on the triangle, its boundary included: in the
/// triangle's plane (the sign of `orient3d`) and, seen along an axis the triangle has an area
/// along, in it or on its boundary ([`holds_seen_along`]). A triangle of no area holds nothing.
pub(crate) fn holds(triangle: &Corners, at: &Point3) -> bool {
    let c = at.coords();
    // Not in the triangle's box: not on it.
    if (0..3).any(|a| c[a] < triangle.lo[a] || c[a] > triangle.hi[a]) {
        return false;
    }
    let Some(axis) = triangle.facing.iter().position(|sign| !sign.is_zero()) else { return false };
    let [p, q, r] = &triangle.points;
    orient3d(p, q, r, at).is_zero() && holds_seen_along(triangle, axis, at)
}

/// Whether the point `at` lies in the triangle or on its boundary, both seen along `axis`: for a
/// triangle and a point in one plane across that axis, whether the triangle holds the point. A
/// triangle of no area seen that way holds nothing.
fn holds_seen_along(triangle: &Corners, axis: usize, at: &Point3) -> bool {
    let (Some(&drop), Some(facing)) = (Axis::ALL.get(axis), triangle.facing.get(axis)) else { return false };
    if facing.is_zero() {
        return false;
    }
    let (mut left, mut right) = (false, false);
    for edge in 0..3 {
        match orient2d_projected(&triangle.points[edge], &triangle.points[(edge + 1) % 3], at, drop) {
            Sign::Positive => left = true,
            Sign::Negative => right = true,
            Sign::Zero => {}
        }
    }
    !(left && right)
}

/// The two axes after `axis` in cyclic order: the plane [`orient2d_projected`] projects onto
/// when it drops `axis`.
fn others(axis: usize) -> (usize, usize) {
    ((axis + 1) % 3, (axis + 2) % 3)
}

/// Whether, seen along `axis`, an edge of the triangle has the rectangle `lo`–`hi` on the side
/// the triangle is not on: on that side or on the edge's line, or with `strictly` on that side
/// only, no corner of the rectangle on the line. The rectangle's corners are taken at
/// `lo[axis]`, which the projection drops.
fn an_edge_separates(triangle: &Corners, axis: usize, lo: [f64; 3], hi: [f64; 3], strictly: bool) -> Result<bool> {
    let (u, v) = others(axis);
    let drop = Axis::ALL[axis];
    // The same for every edge: the corner across an edge is on the side the triangle faces.
    let own = triangle.facing[axis];
    let corner = |at_u: f64, at_v: f64| {
        let mut x = lo;
        x[u] = at_u;
        x[v] = at_v;
        point(x)
    };
    let corners = [corner(lo[u], lo[v])?, corner(hi[u], lo[v])?, corner(lo[u], hi[v])?, corner(hi[u], hi[v])?];
    for edge in 0..3 {
        let (from, to) = (&triangle.points[edge], &triangle.points[(edge + 1) % 3]);
        let (a, b) = (from.coords(), to.coords());
        if a[u] == b[u] && a[v] == b[v] {
            // The edge runs along the axis: no direction.
            continue;
        }
        let (mut left, mut right, mut on) = (false, false, false);
        for corner in &corners {
            match orient2d_projected(from, to, corner, drop) {
                Sign::Positive => left = true,
                Sign::Negative => right = true,
                Sign::Zero => on = true,
            }
        }
        // The triangle is on the left of its edge (or on its line): the rectangle must have
        // nothing there; and the same on the right.
        if (!strictly || !on) && ((own != Sign::Negative && !left) || (own != Sign::Positive && !right)) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the triangle reaches into the box `lo`–`hi`: whether it has a point strictly inside
/// it. Exact (the module's documentation).
pub(crate) fn reaches_into(triangle: &Corners, lo: [f64; 3], hi: [f64; 3]) -> Result<bool> {
    let (lo, hi) = bounds(lo, hi);
    if !triangle.has_area() {
        return Ok(false);
    }
    // The faces of the box.
    for a in 0..3 {
        if !(lo[a] < hi[a]) || triangle.hi[a] <= lo[a] || triangle.lo[a] >= hi[a] {
            return Ok(false);
        }
    }
    // A corner of the triangle strictly inside the box settles it.
    if triangle.points.iter().any(|p| {
        let c = p.coords();
        (0..3).all(|a| c[a] > lo[a] && c[a] < hi[a])
    }) {
        return Ok(true);
    }
    // The triangle's plane.
    let [p, q, r] = &triangle.points;
    let (mut above, mut below) = (false, false);
    for corner in 0..8usize {
        let x = [0, 1, 2].map(|a| if (corner >> a) & 1 == 1 { hi[a] } else { lo[a] });
        match orient3d(p, q, r, &point(x)?) {
            Sign::Positive => above = true,
            Sign::Negative => below = true,
            Sign::Zero => {}
        }
    }
    if !(above && below) {
        return Ok(false);
    }
    // The triangle's edges with the box's axes.
    for axis in 0..3 {
        if an_edge_separates(triangle, axis, lo, hi, false)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the triangle touches the box `lo`–`hi`: whether it has a point in the box or on its
/// boundary. Exact (the module's documentation). Every triangle that reaches into the box or is
/// owned in one of its planes touches it.
pub(crate) fn touches(triangle: &Corners, lo: [f64; 3], hi: [f64; 3]) -> Result<bool> {
    let (lo, hi) = bounds(lo, hi);
    // The faces of the box.
    for a in 0..3 {
        if !(lo[a] <= hi[a]) || triangle.hi[a] < lo[a] || triangle.lo[a] > hi[a] {
            return Ok(false);
        }
    }
    // A corner of the triangle in the box settles it.
    if triangle.points.iter().any(|p| {
        let c = p.coords();
        (0..3).all(|a| c[a] >= lo[a] && c[a] <= hi[a])
    }) {
        return Ok(true);
    }
    // The triangle's plane: apart when every corner of the box is strictly on one side of it. A
    // triangle of no area has no plane, and every corner is on it.
    let [p, q, r] = &triangle.points;
    let (mut above, mut below, mut on) = (false, false, false);
    for corner in 0..8usize {
        let x = [0, 1, 2].map(|a| if (corner >> a) & 1 == 1 { hi[a] } else { lo[a] });
        match orient3d(p, q, r, &point(x)?) {
            Sign::Positive => above = true,
            Sign::Negative => below = true,
            Sign::Zero => on = true,
        }
    }
    if !on && !(above && below) {
        return Ok(false);
    }
    // The triangle's edges with the box's axes.
    for axis in 0..3 {
        if an_edge_separates(triangle, axis, lo, hi, true)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the cell `lo`–`hi` owns the triangle as a piece of its boundary: the triangle lies
/// in the plane of one of the cell's faces, covers some of that face and has the cell on its
/// material side (its outward normal points away from the cell). Exact.
pub(crate) fn owns_in_plane(triangle: &Corners, lo: [f64; 3], hi: [f64; 3]) -> Result<bool> {
    let (lo, hi) = bounds(lo, hi);
    for axis in 0..3 {
        if triangle.lo[axis] != triangle.hi[axis] {
            continue;
        }
        // The triangle lies in a plane across this axis: outward below the cell, or above it.
        let at = triangle.lo[axis];
        let outward = if at == lo[axis] {
            Sign::Negative
        } else if at == hi[axis] {
            Sign::Positive
        } else {
            return Ok(false);
        };
        if triangle.facing[axis] != outward {
            return Ok(false);
        }
        let (u, v) = others(axis);
        for a in [u, v] {
            if !(lo[a] < hi[a]) || triangle.hi[a] <= lo[a] || triangle.lo[a] >= hi[a] {
                return Ok(false);
            }
        }
        return Ok(!an_edge_separates(triangle, axis, lo, hi, false)?);
    }
    Ok(false)
}

#[cfg(test)]
mod tests {
    use super::*;

    const LO: [f64; 3] = [0.0; 3];
    const HI: [f64; 3] = [1.0; 3];

    fn reaches(triangle: [[f64; 3]; 3]) -> bool {
        reaches_into(&Corners::new(&triangle).unwrap(), LO, HI).unwrap()
    }

    fn owned(triangle: [[f64; 3]; 3]) -> bool {
        owns_in_plane(&Corners::new(&triangle).unwrap(), LO, HI).unwrap()
    }

    fn touched(triangle: [[f64; 3]; 3]) -> bool {
        touches(&Corners::new(&triangle).unwrap(), LO, HI).unwrap()
    }

    /// A bound of a box below the smallest magnitude the predicates read is zero to the tests,
    /// as a corner of a triangle in that plane is: the face of a part that lies in such a plane
    /// touches the cell beside it and belongs to it.
    #[test]
    fn a_bound_below_the_domain_is_read_as_the_corners_are() {
        let tiny = 1e-40;
        assert_eq!(snap_to_domain(tiny), 0.0);
        // In the plane x = tiny, facing −x: a face of a part that lies above it.
        let face = Corners::new(&[[tiny, 0.2, 0.2], [tiny, 0.2, 0.8], [tiny, 0.8, 0.5]]).unwrap();
        let (lo, hi) = ([tiny, 0.0, 0.0], HI);
        assert!(touches(&face, lo, hi).unwrap());
        assert!(owns_in_plane(&face, lo, hi).unwrap());
        assert!(!reaches_into(&face, lo, hi).unwrap());
        // And the cell below it, which ends there, touches it without owning it.
        let (lo, hi) = ([-1.0, 0.0, 0.0], [tiny, 1.0, 1.0]);
        assert!(touches(&face, lo, hi).unwrap());
        assert!(!owns_in_plane(&face, lo, hi).unwrap());
    }

    /// What reaches into the box touches it, and so does what only meets its boundary: a
    /// triangle in a face, along an edge, at a corner, and one whose plane or whose edge passes
    /// through a corner of the box exactly. One unit in the last place further out it does not.
    #[test]
    fn a_triangle_touches_a_box_with_its_boundary() {
        assert!(touched([[-2.0, 0.5, 0.5], [2.0, 0.6, 0.5], [0.5, 2.0, 0.8]]));
        assert!(touched([[0.2, 0.2, 0.2], [0.4, 0.2, 0.2], [0.2, 0.4, 0.3]]), "wholly inside");
        assert!(!touched([[1.1, 0.2, 0.2], [1.1, 0.8, 0.2], [1.1, 0.5, 0.8]]), "beside it");
        assert!(touched([[1.0, 0.2, 0.2], [1.0, 0.8, 0.2], [1.0, 0.5, 0.8]]), "in a face");
        assert!(touched([[1.0, 1.0, -1.0], [1.0, 1.0, 2.0], [2.0, 2.0, 0.5]]), "along an edge");
        assert!(touched([[1.0, 1.0, 1.0], [2.0, 1.0, 1.0], [1.0, 2.0, 1.5]]), "at a corner");
        let above = f64::from_bits(1.0f64.to_bits() + 1);
        assert!(!touched([[above, 1.0, 1.0], [2.0, 1.0, 1.0], [above, 2.0, 1.5]]), "one unit beyond the corner");
        // The plane x + y + z = 3 passes through the corner (1, 1, 1); a little further it misses.
        assert!(touched([[3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 3.0]]));
        let beyond = f64::from_bits(3.0f64.to_bits() + 1);
        assert!(!touched([[beyond, 0.0, 0.0], [0.0, beyond, 0.0], [0.0, 0.0, beyond]]));
        // Seen along z, the edge from (2, 0) to (0, 2) passes through the corner (1, 1) exactly.
        assert!(touched([[2.0, 0.0, 0.5], [0.0, 2.0, 0.5], [2.0, 2.0, 0.5]]));
        assert!(!touched([[beyond - 1.0, 0.0, 0.5], [0.0, beyond - 1.0, 0.5], [2.0, 2.0, 0.5]]));
        // A large triangle whose box holds the cube, but whose edge passes it by.
        assert!(!touched([[3.5, -1.0, 0.5], [-1.0, 3.5, 0.5], [4.0, 4.0, 0.5]]));
    }

    /// A triangle of no area touches what it meets as the segment or the point it is.
    #[test]
    fn a_triangle_of_no_area_touches_as_a_segment() {
        assert!(touched([[-1.0, 0.5, 0.5], [0.5, 0.5, 0.5], [2.0, 0.5, 0.5]]), "through the box");
        assert!(touched([[0.5, 0.5, 0.5]; 3]), "a point in the box");
        assert!(touched([[1.0, 1.0, 1.0]; 3]), "a point on a corner");
        assert!(!touched([[1.5, 0.5, 0.5]; 3]), "a point outside");
        // A segment whose box overlaps the cube's and that passes the edge x = y = 1 by.
        assert!(!touched([[2.5, -0.5, 0.5], [0.5, 2.0, 0.5], [1.5, 0.75, 0.5]]));
        // The segment from (2, 0) to (0, 2) meets that edge.
        assert!(touched([[2.0, 0.0, 0.5], [0.0, 2.0, 0.5], [1.0, 1.0, 0.5]]));
    }

    /// Through the box, beside it, and past a corner on a diagonal plane.
    #[test]
    fn a_triangle_reaches_into_a_box_or_not() {
        assert!(reaches([[-2.0, 0.5, 0.5], [2.0, 0.6, 0.5], [0.5, 2.0, 0.8]]));
        assert!(reaches([[0.2, 0.2, 0.2], [0.4, 0.2, 0.2], [0.2, 0.4, 0.3]]), "wholly inside");
        assert!(!reaches([[1.1, 0.2, 0.2], [1.1, 0.8, 0.2], [1.1, 0.5, 0.8]]), "beside it");
        // The plane x + y + z = s cuts the unit cube for 0 < s < 3 only.
        let diagonal = |s: f64| [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]];
        assert!(reaches(diagonal(2.9)));
        assert!(!reaches(diagonal(3.5)));
        // A large triangle whose box holds the cube, but whose edge passes it by: only an edge
        // direction separates the two.
        assert!(!reaches([[3.5, -1.0, 0.5], [-1.0, 3.5, 0.5], [4.0, 4.0, 0.5]]));
        assert!(reaches([[1.9, -1.0, 0.5], [-1.0, 1.9, 0.5], [4.0, 4.0, 0.5]]));
    }

    /// Touching is not reaching: a triangle in a face's plane, along an edge, at a corner, and
    /// one whose plane passes through a corner of the box exactly.
    #[test]
    fn touching_the_box_is_not_reaching_into_it() {
        assert!(!reaches([[1.0, 0.2, 0.2], [1.0, 0.8, 0.2], [1.0, 0.5, 0.8]]), "in a face");
        assert!(!reaches([[1.0, 1.0, -1.0], [1.0, 1.0, 2.0], [2.0, 2.0, 0.5]]), "along an edge");
        assert!(!reaches([[1.0, 1.0, 1.0], [2.0, 1.0, 1.0], [1.0, 2.0, 1.5]]), "at a corner");
        assert!(!reaches([[3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 3.0]]), "its plane through the corner (1, 1, 1)");
        // The same plane moved by one unit in the last place of one coordinate reaches in.
        let below = f64::from_bits(3.0f64.to_bits() - 1);
        assert!(reaches([[below, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 3.0]]));
        // Seen along z, the edge from (2, 0) to (0, 2) passes through the corner (1, 1) exactly.
        assert!(!reaches([[2.0, 0.0, 0.5], [0.0, 2.0, 0.5], [2.0, 2.0, 0.5]]));
        assert!(reaches([[below - 1.0, 0.0, 0.5], [0.0, 2.0, 0.5], [2.0, 2.0, 0.5]]));
    }

    /// A triangle of no area reaches into nothing, also when it runs through the box.
    #[test]
    fn a_triangle_of_no_area_reaches_into_nothing() {
        assert!(!reaches([[-1.0, 0.5, 0.5], [0.5, 0.5, 0.5], [2.0, 0.5, 0.5]]));
        assert!(!reaches([[0.5, 0.5, 0.5]; 3]));
        assert!(!owned([[1.0, 0.2, 0.2], [1.0, 0.4, 0.4], [1.0, 0.8, 0.8]]));
    }

    /// A triangle in the plane between two cells belongs to the one its normal points away
    /// from, where it covers some of that cell's face.
    #[test]
    fn a_triangle_in_a_grid_plane_has_one_owner() {
        // In x = 1, normal along +x: the material is at lower x, in the unit cube.
        let outward = [[1.0, 0.2, 0.2], [1.0, 0.8, 0.2], [1.0, 0.5, 0.8]];
        let inward = [outward[0], outward[2], outward[1]];
        assert!(owned(outward));
        assert!(!owned(inward));
        // The cell on the other side, 1 ≤ x ≤ 2, owns the one turned over.
        let beyond = |t: [[f64; 3]; 3]| owns_in_plane(&Corners::new(&t).unwrap(), [1.0, 0.0, 0.0], [2.0, 1.0, 1.0]).unwrap();
        assert!(beyond(inward));
        assert!(!beyond(outward));
        // In the plane but beside the face, or touching it along an edge only: not owned.
        assert!(!owned([[1.0, 1.2, 0.2], [1.0, 1.8, 0.2], [1.0, 1.5, 0.8]]));
        assert!(!owned([[1.0, 1.0, 0.0], [1.0, 2.0, 0.0], [1.0, 1.0, 1.0]]));
        // In no plane of the cell.
        assert!(!owned([[0.5, 0.2, 0.2], [0.5, 0.8, 0.2], [0.5, 0.5, 0.8]]));
        // The lower face along z: owned when the normal points down.
        assert!(owned([[0.2, 0.2, 0.0], [0.2, 0.8, 0.0], [0.8, 0.2, 0.0]]));
        assert!(!owned([[0.2, 0.2, 0.0], [0.8, 0.2, 0.0], [0.2, 0.8, 0.0]]));
    }

    /// A coordinate outside the predicates' domain is an error, never a wrong answer.
    #[test]
    fn hostile_coordinates_are_refused() {
        assert!(Corners::new(&[[f64::NAN, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]).is_err());
        assert!(Corners::new(&[[1e300, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]).is_err());
        let triangle = Corners::new(&[[-2.0, 0.5, 0.5], [2.0, 0.6, -0.5], [0.5, 2.0, -0.8]]).unwrap();
        assert!(reaches_into(&triangle, [0.0; 3], [f64::INFINITY; 3]).is_err());
        assert!(touches(&triangle, [0.0; 3], [f64::INFINITY; 3]).is_err());
        assert!(!reaches_into(&triangle, [1.0; 3], [0.0; 3]).unwrap(), "a box of no size");
        assert!(!touches(&triangle, [1.0; 3], [0.0; 3]).unwrap(), "a box turned inside out");
    }
}
