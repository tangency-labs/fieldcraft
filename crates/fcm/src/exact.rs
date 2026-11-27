//! Cut cells integrated exactly, from the triangles of the surface in them.
//!
//! The surface is a closed triangulation, so the material in a cell is a polyhedron, and what a
//! cell matrix needs of it are the integrals of polynomials: the Legendre moments
//! M[i, j, k] = ∫ Pᵢ(ξ) Pⱼ(η) Pₖ(ζ) over the material ([`crate::moments`]). The divergence
//! theorem turns each into an integral over the boundary of the material, with no quadrature
//! point inside it and no decision about which side a point is on (B. Mirtich, *Fast and
//! accurate computation of polyhedral mass properties*, J. Graphics Tools 1(2):31–50, 1996,
//! reduces the moments of a polyhedron to its faces and then to their edges this way; for cells
//! cut by an interface, Y. Sudhakar, J. P. Moitinho de Almeida, W. A. Wall, *An accurate, robust,
//! and easy-to-implement method for integration over arbitrary polyhedra: application to
//! embedded interface methods*, J. Comput. Phys. 273:393–415, 2014). What follows is that
//! reduction for the moments of a cell, written so that the boundary of the cell itself needs no
//! polygon of its own.
//!
//! # The reduction
//! Take ξ along one axis of the cell and Qᵢ(ξ) = ∫ Pᵢ from −1 to ξ, so Qᵢ(−1) = 0 for every i and
//! Qᵢ(1) = 0 for every i but Q₀(1) = 2. The field (Qᵢ(ξ) Pⱼ(η) Pₖ(ζ), 0, 0) has the divergence
//! Pᵢ Pⱼ Pₖ, so
//!
//! M[i, j, k] = Σ over the surface in the cell of ∫ Qᵢ Pⱼ Pₖ n_ξ dS + 2 δᵢ₀ A[j, k],
//!
//! with A[j, k] = ∫ Pⱼ Pₖ over the material in the cell's upper face across ξ: the faces along
//! ξ have no n_ξ, and Qᵢ vanishes on the lower face. The same step in the plane of that face,
//! along η, leaves the cuts of the triangles by the plane and the material on one edge of the
//! face; along that edge it leaves the points where the cuts cross it and the cell's highest
//! corner:
//!
//! A[j, k] = Σ over the cuts of ∫ Qⱼ Pₖ dζ + 2 δⱼ₀ E[k],
//! E[k] = Σ over the crossings of ± Qₖ(ζ) + 2 δₖ₀ [the corner is inside].
//!
//! Every term but the last belongs to a triangle that reaches the cell, and the last is one
//! exact inside test ([`crate::inside`]). On a flat triangle the integrands are polynomials: a
//! clipped triangle is integrated in strips along η between its corners' ζ, by Gauss rules of
//! 2p + 1 points along a strip and 3p + 2 across the strips (degrees 4p + 1 and 6p + 2 for the
//! products of two shape functions of degree p), and a cut by 2p + 1 points. So the moments are
//! those of the triangulated body to rounding, whatever the number and the directions of its
//! triangles, at a cost that grows with their number and not with its square: no octree, and no
//! depth to choose.
//!
//! The axis ξ is the one the fewest triangles face. A triangle along ξ has no n_ξ and takes no
//! surface integral, so a wall, a hole or a bend along an axis of the grid costs only its cuts
//! by the face, which are line integrals.
//!
//! # Coincidences
//! The sums above are over closed chains: the cuts of the triangles by the plane of the face
//! close into polygons, and their crossings of the edge's line come in pairs. They stay closed
//! in every position because each level is taken just above the cell (the plane at ξ = 1⁺, the
//! line at η = 1⁺): a corner counts as above a plane only when its coordinate is larger, and the
//! point where an edge of a triangle crosses a plane is computed from the same two corners
//! whichever triangle asks. That is the perturbation of H. Edelsbrunner, E. P. Mücke,
//! *Simulation of Simplicity*, ACM Trans. Graph. 9(1):66–104, 1990, with the order ζ ≫ η ≫ ξ;
//! the integrands are continuous where the levels meet, so a face of the part in a grid plane is
//! counted once. The inside test of the corner perturbs in another order, so a cell whose
//! highest corner lies on the surface is not integrated here, nor is one whose volume comes
//! out below nothing or above the cell's: those are left to the quadrature of [`crate::grid`],
//! which integrates any cell.

use crate::Result;
use crate::cell::Volume;
use crate::grid::{self, Triangles, cross, dot, sub};
use crate::inside::Solid;
use crate::moments::{MAX_PRODUCT, Moments, Tables, legendre_values};

/// A cell whose highest corner is this close to a triangle, in cell sizes, is left to the
/// quadrature. The inside test of the corner and the levels above the cell must agree about
/// the surface there, and two things can part them within rounding of the corner: they perturb
/// a point on the surface in different orders, and where a cut crosses the cell's edge is a
/// rounded number, compared with the corner's coordinate. Both are of the order of the
/// rounding of the coordinates, about 1e-16 of them; the bound is far above that for any cell
/// size the grid accepts, and far below any distance a model resolves.
const CORNER: f64 = 1e-7;
/// A triangle whose normal has less than this part along the axis is along it: what its surface
/// integral would add is below rounding (about a hundred units in the last place of the unit
/// normal's component).
const ALONG: f64 = 1e-14;
/// The rounding of a cell's volume, as a part of it: the sums have a few thousand terms of the
/// order of the cell's volume, each to 1e-16, so 1e-13 or so; this is ten times that. A volume
/// of no more cannot be told from none, and the cell then holds none. Material of more than
/// this part is kept however little it is: a small piece wholly inside a cell is a piece of the
/// part, with its weight.
const ROUNDED: f64 = 1e-12; // unit-factors: relative to the cell's volume
/// A volume further than this outside 0 to the cell's, as a part of it, is no rounding
/// ([`ROUNDED`]) but a sign that the cell's position was not decided as the levels above it
/// were, and the cell is left to the quadrature. The bound is far above the rounding and below
/// the fictitious stiffness (`Options::FICTITIOUS`, 1e-8), under which a part of a cell does
/// not show in the solution.
const STRAY: f64 = 1e-9; // unit-factors: relative to the cell's volume
/// Edges of a clipped triangle that span one strip, at most (a triangle clipped by a box has
/// nine corners at most).
const MOST_EDGES: usize = 12;

/// Q₀ … Q_{count−1} at `x`, Qᵢ(x) = ∫ Pᵢ from −1 to x: Q₀ = x + 1 and
/// Qᵢ = (Pᵢ₊₁ − Pᵢ₋₁) / (2i + 1) (entries past `count` are zero).
fn primitives(count: usize, x: f64) -> [f64; MAX_PRODUCT] {
    let count = count.min(MAX_PRODUCT);
    let mut p = [0.0; MAX_PRODUCT + 1];
    p[0] = 1.0;
    p[1] = x;
    for k in 1..count {
        let kf = k as f64;
        p[k + 1] = ((2.0 * kf + 1.0) * x * p[k] - kf * p[k - 1]) / (kf + 1.0);
    }
    let mut q = [0.0; MAX_PRODUCT];
    if count > 0 {
        q[0] = x + 1.0;
    }
    for i in 1..count {
        q[i] = (p[i + 1] - p[i - 1]) / (2.0 * i as f64 + 1.0);
    }
    q
}

/// The cut of a triangle by the plane just above the cell, in the two coordinates of that plane
/// (η, ζ), directed so the material is on its left seen from above.
#[derive(Debug, Clone, Copy)]
struct Cut {
    from: [f64; 2],
    to: [f64; 2],
}

/// The cell and the axes the reduction runs along.
struct Frame {
    lo: [f64; 3],
    hi: [f64; 3],
    /// ξ, η and ζ: the axis of the flux and the next two in cyclic order.
    axes: [usize; 3],
    /// Legendre polynomials along an axis, 2p + 1.
    k: usize,
}

impl Frame {
    /// A coordinate along axis `a` in the cell's natural coordinate.
    fn natural(&self, a: usize, x: f64) -> f64 {
        2.0 * (x - self.lo[a]) / (self.hi[a] - self.lo[a]) - 1.0
    }

    /// The surface integral of one clipped triangle, `polygon` (convex, in natural coordinates
    /// ordered ξ, η, ζ), added to `tensor[i + K (j + K k)]`: Σ ∫ Qᵢ Pⱼ Pₖ dη dζ over its
    /// projection along ξ, times `sign` (that of the triangle's normal along ξ). `rules` are the
    /// Gauss rules along a strip and across the strips. Returns the points used.
    fn flux(&self, polygon: &[[f64; 3]], sign: f64, rules: [&[(f64, f64)]; 2], tensor: &mut [f64], rows: &mut Vec<f64>) -> usize {
        let k = self.k;
        let mut levels: Vec<f64> = polygon.iter().map(|corner| corner[2]).collect();
        levels.sort_by(f64::total_cmp);
        levels.dedup();
        rows.resize(k * k, 0.0);
        let mut points = 0;
        for strip in levels.windows(2) {
            let (z0, z1) = (strip[0], strip[1]);
            if !(z1 > z0) {
                continue;
            }
            // The edges that span the strip, each from its lower to its upper end: two of a
            // convex polygon, and more only where rounding doubles one.
            let mut spanning = [([0.0; 3], [0.0; 3]); MOST_EDGES];
            let mut count = 0;
            for (i, p) in polygon.iter().enumerate() {
                let Some(q) = polygon.get((i + 1) % polygon.len()) else { continue };
                let (lower, upper) = if p[2] <= q[2] { (p, q) } else { (q, p) };
                if lower[2] <= z0 && upper[2] >= z1 && count < MOST_EDGES {
                    spanning[count] = (*lower, *upper);
                    count += 1;
                }
            }
            if count < 2 {
                continue;
            }
            for (gz, wz) in rules[1] {
                let z = 0.5 * (z0 + z1) + 0.5 * (z1 - z0) * gz;
                // The strip's two ends at this ζ: (η, ξ), the lowest and the highest η.
                let (mut left, mut right) = ((f64::INFINITY, 0.0), (f64::NEG_INFINITY, 0.0));
                for (lower, upper) in &spanning[..count] {
                    let s = (z - lower[2]) / (upper[2] - lower[2]);
                    let (eta, xi) = (lower[1] + s * (upper[1] - lower[1]), lower[0] + s * (upper[0] - lower[0]));
                    if eta < left.0 {
                        left = (eta, xi);
                    }
                    if eta > right.0 {
                        right = (eta, xi);
                    }
                }
                let length = right.0 - left.0;
                if !(length > 0.0 && length.is_finite()) {
                    continue;
                }
                rows.fill(0.0);
                for (g, w) in rules[0] {
                    let s = 0.5 * (g + 1.0);
                    let (q, p) = (primitives(k, left.1 + s * (right.1 - left.1)), legendre_values(k, left.0 + s * length));
                    let weight = 0.5 * w * length;
                    for (row, pj) in rows.chunks_exact_mut(k).zip(&p) {
                        let wp = weight * pj;
                        for (sum, qi) in row.iter_mut().zip(&q) {
                            *sum += wp * qi;
                        }
                    }
                }
                let pz = legendre_values(k, z);
                let weight = sign * 0.5 * wz * (z1 - z0);
                for (plane, pk) in tensor.chunks_exact_mut(k * k).zip(&pz) {
                    let wp = weight * pk;
                    for (sum, row) in plane.iter_mut().zip(rows.iter()) {
                        *sum += wp * row;
                    }
                }
                points += rules[0].len();
            }
        }
        points
    }

    /// The cut of a triangle by the plane just above the cell: from where the triangle's
    /// boundary comes down through the plane to where it goes up again, which is the direction
    /// of the boundary of the part of the triangle above. `None` when the triangle lies wholly
    /// above or wholly not.
    fn above(&self, triangle: &[[f64; 3]; 3]) -> Option<Cut> {
        let [a, b, c] = self.axes;
        let up = triangle.map(|corner| corner[a] > self.hi[a]);
        // Where the edge from a corner at or below the plane to one above meets it: from the
        // same two corners in the same order for both triangles of the edge.
        let meet = |down: &[f64; 3], over: &[f64; 3]| {
            let s = (self.hi[a] - down[a]) / (over[a] - down[a]);
            [down[b] + s * (over[b] - down[b]), down[c] + s * (over[c] - down[c])]
        };
        let (mut from, mut to) = (None, None);
        for e in 0..3 {
            let (p, q) = (&triangle[e], &triangle[(e + 1) % 3]);
            match (up[e], up[(e + 1) % 3]) {
                (true, false) => from = Some(meet(q, p)),
                (false, true) => to = Some(meet(p, q)),
                _ => {}
            }
        }
        Some(Cut { from: from?, to: to? })
    }

    /// The line integral of one cut over its part in the face, 2 ∫ Qⱼ Pₖ dζ added to
    /// `tensor[K (j + K k)]`, and where the cut crosses the line just beyond the face's upper
    /// edge across η, 4 ± Qₖ added to `tensor[K² k]` when that is on the cell's edge. Returns
    /// the points used.
    fn face(&self, cut: &Cut, rule: &[(f64, f64)], tensor: &mut [f64]) -> usize {
        let ([_, b, c], k) = (self.axes, self.k);
        let (u, v) = (cut.from, cut.to);
        let (u_over, v_over) = (u[0] > self.hi[b], v[0] > self.hi[b]);
        if u_over && v_over {
            return 0;
        }
        // The part of the cut at or below the edge, as a range of its parameter.
        let (mut t0, mut t1) = (0.0f64, 1.0f64);
        if u_over != v_over {
            let (down, over) = if u_over { (v, u) } else { (u, v) };
            let s = (self.hi[b] - down[0]) / (over[0] - down[0]);
            let at = down[1] + s * (over[1] - down[1]);
            // Coming down from beyond the edge, the cut has the material on the side of
            // larger ζ behind it: going up ζ along the edge's line, the material ends here.
            let sign = if u_over {
                t0 = 1.0 - s;
                1.0
            } else {
                t1 = s;
                -1.0
            };
            if at <= self.hi[c] && at > self.lo[c] {
                let q = primitives(k, self.natural(c, at));
                for (plane, qk) in tensor.chunks_exact_mut(k * k).zip(&q) {
                    if let Some(first) = plane.first_mut() {
                        *first += 4.0 * sign * qk;
                    }
                }
            }
        }
        // Inside the face: ζ between its two edges, η above its lower edge (below it Qⱼ is
        // zero, so where that cut falls needs no care).
        let mut keep = |from: f64, to: f64, bound: f64, below: bool| {
            let d = to - from;
            if d == 0.0 {
                if (below && from > bound) || (!below && from < bound) {
                    t1 = t0;
                }
                return;
            }
            let at = (bound - from) / d;
            if (d > 0.0) == below { t1 = t1.min(at) } else { t0 = t0.max(at) }
        };
        keep(u[1], v[1], self.hi[c], true);
        keep(u[1], v[1], self.lo[c], false);
        keep(u[0], v[0], self.lo[b], false);
        let rise = 2.0 * (v[1] - u[1]) / (self.hi[c] - self.lo[c]);
        if !(t1 > t0) || rise == 0.0 || !rise.is_finite() {
            return 0;
        }
        for (g, w) in rule {
            let t = t0 + 0.5 * (g + 1.0) * (t1 - t0);
            let (eta, zeta) = (self.natural(b, u[0] + t * (v[0] - u[0])), self.natural(c, u[1] + t * (v[1] - u[1])));
            let (q, p) = (primitives(k, eta), legendre_values(k, zeta));
            let weight = 2.0 * 0.5 * w * (t1 - t0) * rise;
            for (plane, pk) in tensor.chunks_exact_mut(k * k).zip(&p) {
                let wp = weight * pk;
                for (row, qj) in plane.chunks_exact_mut(k).zip(&q) {
                    if let Some(first) = row.first_mut() {
                        *first += wp * qj;
                    }
                }
            }
        }
        rule.len()
    }

    /// The moments in the order of [`Moments`], from a tensor in the order of the frame's axes.
    fn moments(&self, tables: &Tables, tensor: &[f64]) -> Moments {
        let (k, [a, b, c]) = (self.k, self.axes);
        let stride = [1, k, k * k];
        let mut moments = Moments::new(tables);
        for (index, value) in tensor.iter().enumerate() {
            let (i, j, l) = (index % k, (index / k) % k, index / (k * k));
            if let Some(slot) = moments.m.get_mut(i * stride[a] + j * stride[b] + l * stride[c]) {
                *slot = *value;
            }
        }
        moments
    }
}

/// The square of the distance from `p` to a triangle.
fn distance_squared(p: [f64; 3], triangle: &[[f64; 3]; 3]) -> f64 {
    let d = sub(p, closest_point(p, triangle));
    dot(d, d)
}

/// The point of a triangle closest to `p` (C. Ericson, *Real-Time Collision Detection*, Morgan
/// Kaufmann 2005, section 5.1.5: by the Voronoi region of the triangle the point is in).
fn closest_point(p: [f64; 3], triangle: &[[f64; 3]; 3]) -> [f64; 3] {
    let [a, b, c] = *triangle;
    let (ab, ac, ap) = (sub(b, a), sub(c, a), sub(p, a));
    let away = |x: [f64; 3]| {
        let d = sub(p, x);
        dot(d, d)
    };
    let on = |from: [f64; 3], along: [f64; 3], s: f64| [from[0] + s * along[0], from[1] + s * along[1], from[2] + s * along[2]];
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
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 && d1 - d3 > 0.0 {
        return on(a, ab, d1 / (d1 - d3));
    }
    let cp = sub(p, c);
    let (d5, d6) = (dot(ab, cp), dot(ac, cp));
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 && d2 - d6 > 0.0 {
        return on(a, ac, d2 / (d2 - d6));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && d4 - d3 >= 0.0 && d5 - d6 >= 0.0 && (d4 - d3) + (d5 - d6) > 0.0 {
        return on(b, sub(c, b), (d4 - d3) / ((d4 - d3) + (d5 - d6)));
    }
    let sum = va + vb + vc;
    if !(sum != 0.0 && sum.is_finite()) {
        // A triangle of no area: the nearest of its corners.
        let mut nearest = a;
        for corner in [b, c] {
            if away(corner) < away(nearest) {
                nearest = corner;
            }
        }
        return nearest;
    }
    let (v, w) = (vb / sum, vc / sum);
    [a[0] + v * ab[0] + w * ac[0], a[1] + v * ab[1] + w * ac[1], a[2] + v * ab[2] + w * ac[2]]
}

/// The moments of the material in the cut cell from `lo` to `hi` and of the rest of the cell,
/// from the triangles `reach` that reach it (the module's reduction; `rules` are the Gauss rules
/// of 2p + 1 and of 3p + 2 points), and the points used. `None` when the cell is in a position
/// this does not decide with certainty, which the quadrature of [`crate::grid`] then integrates.
pub(crate) fn integrate(
    tables: &Tables,
    lo: [f64; 3],
    hi: [f64; 3],
    reach: &[u32],
    surface: &Triangles,
    solid: &Solid,
    rules: [&[(f64, f64)]; 2],
) -> Result<Option<(Volume, usize)>> {
    let k = tables.k;
    let h = hi[0] - lo[0];
    if !(0..3).all(|a| hi[a] - lo[a] > 0.0) || k == 0 || k > MAX_PRODUCT {
        return Ok(None);
    }
    let near = (CORNER * h) * (CORNER * h);
    if reach.iter().any(|t| surface.corners.get(*t as usize).is_some_and(|triangle| distance_squared(hi, triangle) <= near)) {
        return Ok(None);
    }
    // The axis the fewest triangles face, and of those the one they face least.
    let area = |triangle: &[[f64; 3]; 3]| cross(sub(triangle[1], triangle[0]), sub(triangle[2], triangle[0]));
    let (mut facing, mut faced) = ([0usize; 3], [0.0; 3]);
    for t in reach {
        let Some(normal) = surface.corners.get(*t as usize).map(area) else { continue };
        let length = dot(normal, normal).sqrt();
        for a in 0..3 {
            if normal[a].abs() > ALONG * length {
                facing[a] += 1;
                faced[a] += normal[a].abs();
            }
        }
    }
    let axis = (0..3).min_by(|x, y| facing[*x].cmp(&facing[*y]).then(faced[*x].total_cmp(&faced[*y]))).unwrap_or(0);
    let frame = Frame { lo, hi, axes: [axis, (axis + 1) % 3, (axis + 2) % 3], k };
    let [a, b, c] = frame.axes;

    let mut tensor = vec![0.0; k * k * k];
    let mut rows = Vec::new();
    let mut points = 0usize;
    for &t in reach {
        let Some(triangle) = surface.corners.get(t as usize) else { continue };
        let normal = area(triangle);
        if normal[a].abs() > ALONG * dot(normal, normal).sqrt() {
            let polygon: Vec<[f64; 3]> = grid::clip(triangle, lo, hi)
                .into_iter()
                .map(|(corner, _)| [frame.natural(a, corner[a]), frame.natural(b, corner[b]), frame.natural(c, corner[c])])
                .collect();
            if polygon.len() >= 3 {
                points += frame.flux(&polygon, normal[a].signum(), rules, &mut tensor, &mut rows);
            }
        }
        if let Some(cut) = frame.above(triangle) {
            points += frame.face(&cut, rules[0], &mut tensor);
        }
    }
    // The cell's highest corner: the one exact inside test.
    if solid.contains(hi)?
        && let Some(first) = tensor.first_mut()
    {
        *first += 8.0;
    }
    let volume = tensor.first().copied().unwrap_or(0.0);
    if !(-8.0 * STRAY..=8.0 * (1.0 + STRAY)).contains(&volume) {
        return Ok(None);
    }
    if volume <= 8.0 * ROUNDED {
        tensor.fill(0.0);
    }
    let inside = frame.moments(tables, &tensor);
    // What is not inside, of a whole cell: its moments are 8 for the constant and none else.
    let mut outside = Moments::new(tables);
    for (out, m) in outside.m.iter_mut().zip(&inside.m) {
        *out = -m;
    }
    if let Some(first) = outside.m.first_mut() {
        *first += 8.0;
    }
    Ok(Some((Volume { inside, outside }, points)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gauss::gauss_legendre;
    use crate::grid::{feature_flags, visit_cut_quadrature};
    use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};

    /// A surface with what the integration of its cells reads.
    struct Body {
        surface: BoundarySurface,
        corners: Vec<[[f64; 3]; 3]>,
        normals: Vec<[f64; 3]>,
        feature: Vec<[bool; 3]>,
        solid: Solid,
    }

    impl Body {
        fn new(points: &[[f64; 3]], triangles: &[[u32; 3]]) -> Body {
            let surface = BoundarySurface::new(points, triangles, &[], &SurfaceOptions::default()).unwrap();
            let corners: Vec<[[f64; 3]; 3]> = surface.triangles().iter().map(|t| t.map(|v| surface.points()[v as usize])).collect();
            let normals = corners
                .iter()
                .map(|t| {
                    let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
                    let length = dot(n, n).sqrt();
                    n.map(|x| x / length)
                })
                .collect();
            let feature = feature_flags(&surface);
            let solid = Solid::new(&corners).unwrap();
            Body { surface, corners, normals, feature, solid }
        }

        /// The cell from `lo` of size `h` at degree `p`: by the triangles (`None` when that
        /// leaves it to the quadrature) and by the quadrature with an octree of `depth` levels.
        /// Every triangle of the body is handed over: one that does not reach the cell adds
        /// nothing.
        fn cell(&self, lo: [f64; 3], h: f64, p: usize, depth: usize) -> (Option<Volume>, Volume) {
            let surface = Triangles { corners: &self.corners, normals: &self.normals, across: self.surface.neighbors(), feature: &self.feature };
            let hi = [lo[0] + h, lo[1] + h, lo[2] + h];
            let all: Vec<u32> = (0..self.corners.len() as u32).collect();
            let tables = Tables::new(p);
            let rules = [gauss_legendre(p + 1), gauss_legendre(2 * p + 1), gauss_legendre(3 * p + 2)];
            let exact = integrate(&tables, lo, hi, &all, &surface, &self.solid, [&rules[1], &rules[2]]).unwrap().map(|(volume, _)| volume);
            let mut octree = Volume { inside: Moments::new(&tables), outside: Moments::new(&tables) };
            let rules = [&rules[0][..], &rules[1][..], &rules[2][..]];
            visit_cut_quadrature(lo, h, &all, &surface, &self.solid, rules, depth, 10_000_000, |point| octree.add(&point)).unwrap();
            (exact, octree)
        }
    }

    /// The points and outward triangles of the box from `lo` to `hi`.
    fn block(lo: [f64; 3], hi: [f64; 3]) -> (Vec<[f64; 3]>, Vec<[u32; 3]>) {
        let at = |i: usize| [if i & 1 == 0 { lo[0] } else { hi[0] }, if i & 2 == 0 { lo[1] } else { hi[1] }, if i & 4 == 0 { lo[2] } else { hi[2] }];
        let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [1, 3, 7, 5], [0, 4, 6, 2]];
        let triangles = quads.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).collect();
        ((0..8).map(at).collect(), triangles)
    }

    /// The largest difference of two sets of moments; infinite when one of them is no number.
    fn largest_difference(first: &Moments, second: &Moments) -> f64 {
        first.m.iter().zip(&second.m).map(|(a, b)| (a - b).abs()).fold(0.0, |most, d| if d.is_nan() { f64::INFINITY } else { most.max(d) })
    }

    /// A cube of a two-thousandth of the cell's size, wholly inside the cell: a billionth of a
    /// tenth of its volume, far below the fictitious stiffness and far above rounding. The
    /// cell holds it, with its volume.
    #[test]
    fn a_little_material_is_not_rounded_away() {
        let side = 0.0005;
        let (points, triangles) = block([0.3; 3], [0.3 + side; 3]);
        let body = Body::new(&points, &triangles);
        let (exact, _) = body.cell([0.0; 3], 1.0, 2, 0);
        let inside = exact.expect("a cell in no special position").inside;
        // Of the natural cell, whose volume is 8.
        let held = 8.0 * side * side * side;
        assert!(held < 8.0 * STRAY && held > 8.0 * ROUNDED);
        assert!((inside.total() - held).abs() < 1e-6 * held, "{:e} against {held:e}", inside.total());
    }

    /// Flat faces, which the quadrature integrates exactly as well: the two agree in every
    /// moment, with the cell's highest corner outside the part, inside it, and the part wholly
    /// in the cell.
    #[test]
    fn flat_faces_give_the_moments_of_the_quadrature() {
        let reach = [0.7, 0.6, 0.5];
        let body =
            Body::new(&[[0.0; 3], [reach[0], 0.0, 0.0], [0.0, reach[1], 0.0], [0.0, 0.0, reach[2]]], &[[0, 3, 2], [0, 1, 3], [0, 2, 1], [1, 2, 3]]);
        for p in [1, 2, 3, 4] {
            for (lo, h) in [([-0.1, -0.2, -0.15], 1.0), ([0.1, 0.1, 0.05], 0.3), ([-0.1, -0.1, -0.1], 0.25), ([0.21, -0.03, 0.11], 0.4)] {
                let (exact, octree) = body.cell(lo, h, p, 0);
                let exact = exact.expect("a cell in no special position");
                let inside = largest_difference(&exact.inside, &octree.inside);
                let outside = largest_difference(&exact.outside, &octree.outside);
                assert!(inside < 1e-12 && outside < 1e-12, "degree {p}, cell {lo:?} of {h}: {inside:.1e} inside, {outside:.1e} outside");
            }
        }
    }

    /// A curved face (a prism of many sides): the moments are those of the prism itself to
    /// rounding, which the octree only approaches.
    /// ∫ x² over a regular polygon of n sides is A (R² / 12)(2 + cos(2π/n)), A its area.
    #[test]
    fn a_body_of_many_facets_is_integrated_to_rounding() {
        const SIDES: usize = 48;
        let (radius, height) = (0.8, 0.5);
        let mut points = vec![[0.0, 0.0, 0.0], [0.0, 0.0, height]];
        for i in 0..SIDES {
            let angle = 2.0 * std::f64::consts::PI * i as f64 / SIDES as f64;
            points.push([radius * libm::cos(angle), radius * libm::sin(angle), 0.0]);
            points.push([radius * libm::cos(angle), radius * libm::sin(angle), height]);
        }
        let mut triangles = Vec::new();
        for i in 0..SIDES as u32 {
            let (a, b) = (2 + 2 * i, 2 + 2 * ((i + 1) % SIDES as u32));
            triangles.extend([[0, b, a], [1, a + 1, b + 1], [a, b, b + 1], [a, b + 1, a + 1]]);
        }
        let body = Body::new(&points, &triangles);
        let turn = 2.0 * std::f64::consts::PI / SIDES as f64;
        let area = 0.5 * SIDES as f64 * radius * radius * libm::sin(turn);
        let (volume, second) = (height * area, height * area * radius * radius / 12.0 * (2.0 + libm::cos(turn)));
        let (lo, h, p) = ([-1.0, -1.1, -0.2], 2.0, 2);
        // ∫ x² over the material from the moments of P₀, P₁ and P₂ along x, with x = c + (h/2) ξ.
        let of = |moments: &Moments| {
            let k = 2 * p + 1;
            assert_eq!(moments.m.len(), k * k * k);
            let (m0, m1, m2) = (moments.m[0], moments.m[1], moments.m[2]);
            let (c, half) = (lo[0] + 0.5 * h, 0.5 * h);
            let scale = half * half * half;
            (scale * m0, scale * (c * c * m0 + 2.0 * c * half * m1 + half * half * (2.0 * m2 + m0) / 3.0))
        };
        let (exact, _) = body.cell(lo, h, p, 0);
        let exact = of(&exact.expect("a cell in no special position").inside);
        assert!((exact.0 - volume).abs() < 1e-13 * volume, "volume {} against {volume}", exact.0);
        assert!((exact.1 - second).abs() < 1e-13 * second, "second moment {} against {second}", exact.1);
        // The octree only approaches them, the closer the deeper it is: the measurement the
        // default depth rests on (`Options::DEPTH`).
        let errors: Vec<[f64; 2]> = (2..=5)
            .map(|depth| {
                let octree = of(&body.cell(lo, h, p, depth).1.inside);
                [(octree.0 - volume).abs() / volume, (octree.1 - second).abs() / second]
            })
            .collect();
        let shown: Vec<String> = errors.iter().map(|e| format!("{:.1e} and {:.1e}", e[0], e[1])).collect();
        println!("the octree's errors of the volume and the second moment at depths 2 to 5: {shown:?}");
        let [at_default, deepest] = [errors[crate::Options::DEPTH - 2], errors[3]];
        assert!(at_default[0] > 1e-9 && at_default[0] < 1e-4 && at_default[1] < 1e-4, "at the default depth: {errors:?}");
        assert!(deepest[0] < at_default[0] && deepest[1] < at_default[1], "two levels deeper: {errors:?}");
    }

    /// The cells of a cube: one the surface does not reach, one that holds a corner of it, one
    /// that touches a face of it from outside, and one whose highest corner lies on the
    /// surface, which is left to the quadrature.
    #[test]
    fn whole_cells_touching_cells_and_a_corner_on_the_surface() {
        let (points, triangles) = block([0.0; 3], [1.0; 3]);
        let body = Body::new(&points, &triangles);
        let material = |lo: [f64; 3]| body.cell(lo, 0.5, 2, 0).0.map(|volume| (volume.inside.total(), volume.outside.total()));
        let (inside, outside) = material([0.25; 3]).expect("the surface does not reach the cell");
        assert_eq!((inside, outside), (8.0, 0.0));
        // The corner of the cube in the cell: 0.4³ of 0.5³, of a volume of 8.
        let (inside, outside) = material([0.6; 3]).expect("a cell in no special position");
        assert!((inside - 8.0 * 0.512).abs() < 1e-13 && (outside - 8.0 * 0.488).abs() < 1e-13, "{inside} and {outside}");
        // On top of the cube, its lower face in the cube's upper face: no material.
        let (inside, outside) = material([0.25, 0.25, 1.0]).expect("a face of the part in a face of the cell");
        assert_eq!((inside, outside), (0.0, 8.0));
        assert!(material([0.5; 3]).is_none(), "the highest corner is a corner of the cube");
        assert!(material([0.25, 0.25, 0.5]).is_none(), "the highest corner lies on a face of the cube");
    }

    /// A cell of no size and a degree out of range are left to the caller, never a panic.
    #[test]
    fn hostile_cells_are_refused() {
        let (points, triangles) = block([0.0; 3], [1.0; 3]);
        let body = Body::new(&points, &triangles);
        let surface = Triangles { corners: &body.corners, normals: &body.normals, across: body.surface.neighbors(), feature: &body.feature };
        let tables = Tables::new(2);
        let rules = [gauss_legendre(5), gauss_legendre(8)];
        let rules = [&rules[0][..], &rules[1][..]];
        assert!(integrate(&tables, [0.5; 3], [0.5; 3], &[0, 1, 99], &surface, &body.solid, rules).unwrap().is_none());
        assert!(integrate(&tables, [0.1; 3], [f64::NAN; 3], &[0], &surface, &body.solid, rules).unwrap().is_none());
        // A triangle the surface does not have is skipped.
        let (volume, _) =
            integrate(&tables, [0.6; 3], [1.1; 3], &[0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 99], &surface, &body.solid, rules).unwrap().unwrap();
        assert!((volume.inside.total() - 8.0 * 0.512).abs() < 1e-13);
    }
}
