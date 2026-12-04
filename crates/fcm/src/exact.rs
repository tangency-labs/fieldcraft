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
//! triangles, with no octree and no depth to choose. In a cell of one sheet of surface the cost
//! grows with the number of triangles that reach the cell. In a cell of several sheets
//! (*Islands*, below) it grows faster than their number: there is a tensor for every sheet and
//! every island, and every sheet without a positive volume takes up to [`TRIES`] points behind
//! its pieces and walks a way from each over the triangles that reach the cell. A cell of a
//! part has few sheets, and the work is held to the triangles a cell may look at for it
//! ([`crate::islands::MOST_LINE_LOOKS`]).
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
//! highest corner lies on the surface is not integrated here; nor is one whose volume comes out
//! below nothing or above the cell's, or whose pieces of material cannot be told apart with
//! certainty (below). Those are left to the quadrature of [`crate::grid`], which integrates any
//! cell.
//!
//! # Islands
//! A cell that holds separate pieces of material ([`crate::islands`]) needs the moments of each.
//! Every term above belongs to a triangle, so to a sheet of surface (the triangles joined by the
//! edges they share that touch the cell, its boundary included: [`crate::islands::sheets`]),
//! and the terms of
//! one sheet alone are the moments of a region:
//! a sheet divides the cell in two, and counting its crossings on the way from a point to the
//! highest corner (up along ξ, then along η in the face, then along the edge) gives +1 on its
//! material side when the corner is on its other side, or −1 on its other side when the corner
//! is on its material side. The sign of a sheet's volume tells which. A positive sheet bounds a
//! piece of material from the corner's side and is an island; so is the material at the corner
//! when it is inside. A negative sheet cuts a hollow out of the island around it: the one whose
//! sheet is the smallest that holds a point just behind the negative sheet, or the corner's
//! when none does, which the same count of crossings from that point tells. A sheet with no
//! volume of its own (a face of the part in a face of the cell, which adds nothing to the
//! sums, or a sheet around less than the rounding of the sums) is given its island the same
//! way. The points tried are those just behind the sheet's largest pieces, [`TRIES`] of them
//! at most ([`behind`]), and the count is checked (the point is in the material, so the counts
//! of all sheets and the corner sum to one, and each sheet's is 0 or its sign). When none of
//! those points passes, a negative sheet sends the cell to the quadrature, and a sheet with no
//! volume goes with the largest island.
//!
//! Two flanks that meet only in an edge lying in a face of the cell are one sheet by the rule
//! above, and the cell holds them as one island, as a cell at the root of a gap does.
//!
//! A triangle that owns no piece of the cell belongs to no sheet. In a cell of one sheet it
//! adds to the one sum. In a cell of several, what such triangles add goes with the largest
//! island while it is within [`STRAY`] of the cell's volume in every moment; a cell in which it
//! is more (a face of the part in a face of the cell, with its material in the next cell) goes
//! to the quadrature.

use crate::Result;
use crate::grid::{self, Piece, Triangles, cross, dot, sub};
use crate::inside::Solid;
use crate::islands::{CutLeaf, Sheets, crosses, distance_squared, too_many_sheets};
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
/// part, with its weight. The same holds of a sheet of surface: one whose own surface integrals
/// come to no more cannot be told from one that bounds nothing here (a face of the part along
/// the axis of the reduction adds nothing to them), so it is no island: it goes with the
/// island a point just behind it is found in, and with the largest where no such point tells
/// (the module's *Islands*). A clip of material above it is a piece of its own, with unknowns
/// of its own, when it lies across a gap from the rest of the cell's material.
const ROUNDED: f64 = 1e-12; // unit-factors: relative to the cell's volume
/// A volume further than this outside 0 to the cell's, as a part of it, is no rounding
/// ([`ROUNDED`]) but a sign that the cell's position was not decided as the levels above it
/// were, and the cell is left to the quadrature. The bound is far above the rounding and below
/// the fictitious stiffness (`Options::FICTITIOUS`, 1e-8), under which a part of a cell does
/// not show in the solution. Neither is what triangles that own no piece of the cell add to a
/// moment beyond it.
const STRAY: f64 = 1e-9; // unit-factors: relative to the cell's volume
/// How far behind a piece of surface, in cell sizes, the point lies from which the sheets around
/// it are counted. A tolerance, chosen and derived from nothing: far enough from the piece for
/// the rounding of the coordinates not to put the point on it. Where the material behind the
/// piece is thinner than this, the point is taken closer ([`behind`]).
const BEHIND: f64 = 1e-6; // unit-factors: relative to the cell size
/// Pieces of a sheet tried for such a point, the largest first. A cap on work, chosen and
/// derived from nothing: with more, a point that passes is found for more sheets before the
/// cell is left to the quadrature or the sheet to the largest island.
const TRIES: usize = 6;

/// The `pieces` of the sheets that `sheet` names, sheet by sheet and in each the largest piece
/// first (of two as large, the one before the other in `pieces`): the order [`behind`] tries
/// them in. Sorted once for a cell, however many of its sheets a point is looked for behind.
pub(crate) fn by_sheet(pieces: &[Piece], mut sheet: impl FnMut(&Piece) -> Option<usize>) -> Vec<(usize, u32)> {
    let mut sorted: Vec<(usize, f64, u32)> = Vec::new();
    for (index, piece) in pieces.iter().enumerate() {
        if let Some(sheet) = sheet(piece) {
            let doubled = cross(sub(piece.corners[1], piece.corners[0]), sub(piece.corners[2], piece.corners[0]));
            sorted.push((sheet, dot(doubled, doubled), index as u32));
        }
    }
    sorted.sort_by(|x, y| x.0.cmp(&y.0).then(y.1.total_cmp(&x.1)).then(x.2.cmp(&y.2)));
    sorted.into_iter().map(|(sheet, _, index)| (sheet, index)).collect()
}

/// Points just behind the largest pieces of the sheet `sheet` ([`TRIES`] of them at most, the
/// largest first; `sorted` are the cell's pieces as [`by_sheet`] has them), each off the middle
/// of its piece by [`BEHIND`] of the cell's size `h`: the ones that lie inside the cell from
/// `lo` to `hi`.
///
/// A point is in the material its piece bounds only while no other triangle lies between the
/// two. Where one of the triangles `reach` does (material thinner than the step, with a gap
/// and other material beyond it), the step is halved until none does. Below [`ROUNDED`] of the
/// cell's size the piece gets no point: a slab that thin holds less than that of the cell's
/// volume, which is taken for none.
///
/// Every step is held against every triangle that reaches the cell, and each of those is taken
/// from `looks`, what is left of the cell's ([`crate::islands::MOST_LINE_LOOKS`]): when they
/// are used up the cell is refused ([`too_many_sheets`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn behind(
    pieces: &[Piece],
    sorted: &[(usize, u32)],
    sheet: usize,
    reach: &[u32],
    surface: &Triangles,
    lo: [f64; 3],
    hi: [f64; 3],
    h: f64,
    looks: &mut usize,
) -> Result<Vec<[f64; 3]>> {
    let first = sorted.partition_point(|(other, _)| *other < sheet);
    let mut points = Vec::new();
    for (_, index) in sorted.iter().skip(first).take_while(|(other, _)| *other == sheet).take(TRIES) {
        let Some(piece) = pieces.get(*index as usize) else { continue };
        let Some(normal) = surface.normals.get(piece.triangle as usize) else { continue };
        let middle = [0, 1, 2].map(|axis| (piece.corners[0][axis] + piece.corners[1][axis] + piece.corners[2][axis]) / 3.0);
        let mut step = BEHIND * h;
        while step > 0.0 && step >= ROUNDED * h {
            *looks = looks.checked_sub(reach.len()).ok_or_else(too_many_sheets)?;
            let x = [0, 1, 2].map(|axis| middle[axis] - step * normal[axis]);
            let between = |t: &u32| *t != piece.triangle && surface.corners.get(*t as usize).is_some_and(|triangle| crosses(middle, x, triangle));
            if !reach.iter().any(between) {
                if (0..3).all(|axis| x[axis] > lo[axis] && x[axis] < hi[axis]) {
                    points.push(x);
                }
                break;
            }
            step *= 0.5;
        }
    }
    Ok(points)
}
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
    triangle: u32,
}

/// Where a cut crosses the line just beyond the face's upper edge across η: the coordinate ζ,
/// and +1 when the material ends there going up ζ, −1 when it begins.
#[derive(Debug, Clone, Copy)]
struct Crossing {
    at: f64,
    sign: i32,
    triangle: u32,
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
    fn above(&self, triangle: &[[f64; 3]; 3], t: u32) -> Option<Cut> {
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
        Some(Cut { from: from?, to: to?, triangle: t })
    }

    /// The line integral of one cut over its part in the face, 2 ∫ Qⱼ Pₖ dζ added to
    /// `tensor[K (j + K k)]`, and where the cut crosses the line just beyond the face's upper
    /// edge across η, 4 ± Qₖ added to `tensor[K² k]` when that is on the cell's edge. Returns
    /// the crossing, wherever it is, and the points used.
    fn face(&self, cut: &Cut, rule: &[(f64, f64)], tensor: &mut [f64]) -> (Option<Crossing>, usize) {
        let ([_, b, c], k) = (self.axes, self.k);
        let (u, v) = (cut.from, cut.to);
        let (u_over, v_over) = (u[0] > self.hi[b], v[0] > self.hi[b]);
        if u_over && v_over {
            return (None, 0);
        }
        // The part of the cut at or below the edge, as a range of its parameter.
        let (mut t0, mut t1) = (0.0f64, 1.0f64);
        let mut crossing = None;
        if u_over != v_over {
            let (down, over) = if u_over { (v, u) } else { (u, v) };
            let s = (self.hi[b] - down[0]) / (over[0] - down[0]);
            let at = down[1] + s * (over[1] - down[1]);
            // Coming down from beyond the edge, the cut has the material on the side of
            // larger ζ behind it: going up ζ along the edge's line, the material ends here.
            let sign = if u_over {
                t0 = 1.0 - s;
                1
            } else {
                t1 = s;
                -1
            };
            crossing = Some(Crossing { at, sign, triangle: cut.triangle });
            if at <= self.hi[c] && at > self.lo[c] {
                let q = primitives(k, self.natural(c, at));
                for (plane, qk) in tensor.chunks_exact_mut(k * k).zip(&q) {
                    if let Some(first) = plane.first_mut() {
                        *first += 4.0 * f64::from(sign) * qk;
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
            return (crossing, 0);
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
        (crossing, rule.len())
    }

    /// The way from the point `x` in the cell to just beyond its highest corner, up along ξ,
    /// then along η in the plane just above the cell, then along ζ on the line just beyond the
    /// face's edge: every crossing of the surface on it is handed to `add` with its triangle,
    /// +1 where the material ends and −1 where it begins.
    fn way(&self, x: [f64; 3], reach: &[u32], surface: &Triangles, cuts: &[Cut], crossings: &[Crossing], add: &mut impl FnMut(u32, i32)) {
        let [a, b, c] = self.axes;
        for &t in reach {
            let Some(triangle) = surface.corners.get(t as usize) else { continue };
            if let Some(at) = grid::pierce(triangle, a, x[b], x[c])
                && at > x[a]
                && at <= self.hi[a]
            {
                let facing = cross(sub(triangle[1], triangle[0]), sub(triangle[2], triangle[0]))[a];
                if facing != 0.0 {
                    add(t, if facing > 0.0 { 1 } else { -1 });
                }
            }
        }
        for cut in cuts {
            let (u, v) = (cut.from, cut.to);
            if (u[1] > x[c]) != (v[1] > x[c]) {
                let at = u[0] + (x[c] - u[1]) / (v[1] - u[1]) * (v[0] - u[0]);
                if at > x[b] && at <= self.hi[b] {
                    add(cut.triangle, if v[1] > u[1] { 1 } else { -1 });
                }
            }
        }
        for crossing in crossings {
            if crossing.at > x[c] && crossing.at <= self.hi[c] {
                add(crossing.triangle, crossing.sign);
            }
        }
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

/// What is not in `inside`, of a whole cell: its moments are 8 for the constant and none else.
fn rest(tables: &Tables, inside: &[Moments]) -> Moments {
    let mut outside = Moments::new(tables);
    for moments in inside {
        for (out, m) in outside.m.iter_mut().zip(&moments.m) {
            *out -= m;
        }
    }
    if let Some(first) = outside.m.first_mut() {
        *first += 8.0;
    }
    outside
}

/// The moments of the material in the cut cell from `lo` to `hi`, and of its islands with
/// `sheets`, from the triangles `reach` that reach it (the module's reduction; `rules` are the
/// Gauss rules of 2p + 1 and of 3p + 2 points). `sheets` are the cell's sheets of surface
/// ([`crate::islands::sheets`]), and none where the pieces of material are not told apart.
/// `None` when the cell is in a position this does not decide with certainty, which the
/// quadrature of [`crate::grid`] then integrates.
///
/// Placing a sheet that is no island of its own takes points behind it and a way from each to
/// the cell's corner, and each is held against every triangle that reaches the cell: those are
/// taken from `looks` ([`crate::islands::MOST_LINE_LOOKS`]), and a cell that uses them up
/// refuses the solve, as it does in the quadrature.
#[allow(clippy::too_many_arguments)]
pub(crate) fn integrate(
    tables: &Tables,
    lo: [f64; 3],
    hi: [f64; 3],
    reach: &[u32],
    pieces: &[Piece],
    surface: &Triangles,
    solid: &Solid,
    rules: [&[(f64, f64)]; 2],
    sheets: Option<&Sheets>,
    looks: usize,
) -> Result<Option<CutLeaf>> {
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

    // The sheets of surface, each with a tensor of its own; one more for the triangles that own
    // no piece here. One tensor for all when the cell is one island whatever it holds.
    let sheets = sheets.filter(|sheets| sheets.groups > 1);
    let apart = sheets.is_some();
    let owned: &[u32] = sheets.map_or(&[], |sheets| &sheets.owned);
    let root_of: Vec<usize> = sheets.map_or_else(Vec::new, |sheets| {
        let mut sets = sheets.sets.clone();
        (0..owned.len()).map(|i| sets.find(i)).collect()
    });
    let stray = owned.len();
    let slot_of = |t: u32| {
        if !apart {
            return 0;
        }
        owned.binary_search(&t).ok().and_then(|i| root_of.get(i).copied()).unwrap_or(stray)
    };
    let mut tensors: Vec<Vec<f64>> = vec![Vec::new(); if apart { stray + 1 } else { 1 }];
    let (mut cuts, mut crossings): (Vec<Cut>, Vec<Crossing>) = (Vec::new(), Vec::new());
    let mut rows = Vec::new();
    let mut points = 0usize;
    for &t in reach {
        let Some(triangle) = surface.corners.get(t as usize) else { continue };
        let Some(tensor) = tensors.get_mut(slot_of(t)) else { continue };
        tensor.resize(k * k * k, 0.0);
        let normal = area(triangle);
        if normal[a].abs() > ALONG * dot(normal, normal).sqrt() {
            let polygon: Vec<[f64; 3]> = grid::clip(triangle, lo, hi)
                .into_iter()
                .map(|(corner, _)| [frame.natural(a, corner[a]), frame.natural(b, corner[b]), frame.natural(c, corner[c])])
                .collect();
            if polygon.len() >= 3 {
                points += frame.flux(&polygon, normal[a].signum(), rules, tensor, &mut rows);
            }
        }
        if let Some(cut) = frame.above(triangle, t) {
            let (crossing, used) = frame.face(&cut, rules[0], tensor);
            points += used;
            cuts.push(cut);
            crossings.extend(crossing);
        }
    }
    let corner = solid.contains(hi)?;
    let volume = |tensor: &[f64]| tensor.first().copied().unwrap_or(0.0);
    let plausible = |volume: f64| (-8.0 * STRAY..=8.0 * (1.0 + STRAY)).contains(&volume);
    // A tensor of numbers, with a volume there can be.
    let sound = |tensor: &[f64]| plausible(volume(tensor)) && tensor.iter().all(|value| value.is_finite());

    if !apart {
        let Some(tensor) = tensors.first_mut() else { return Ok(None) };
        tensor.resize(k * k * k, 0.0);
        if corner && let Some(first) = tensor.first_mut() {
            *first += 8.0;
        }
        if !sound(tensor) {
            return Ok(None);
        }
        if volume(tensor) <= 8.0 * ROUNDED {
            tensor.fill(0.0);
        }
        let inside = vec![frame.moments(tables, tensor)];
        let outside = rest(tables, &inside);
        return Ok(Some(CutLeaf { inside, outside, points, of_piece: Vec::new(), unplaced: Vec::new(), exact: true, depth_limited: false }));
    }

    // Triangles that own no piece of the cell add nothing, unless one lies in a face of it.
    if tensors.get(stray).is_some_and(|tensor| tensor.iter().any(|value| value.abs() > 8.0 * STRAY)) {
        return Ok(None);
    }
    // (A sheet is named by the first of its triangles.)
    let roots: Vec<usize> = (0..owned.len()).filter(|i| root_of.get(*i) == Some(i)).collect();
    let volumes: Vec<f64> = (0..owned.len()).map(|root| tensors.get(root).map_or(0.0, |tensor| volume(tensor))).collect();
    let kind = |root: usize| {
        let volume = volumes.get(root).copied().unwrap_or(0.0);
        if volume > 8.0 * ROUNDED {
            1
        } else if volume < -8.0 * ROUNDED {
            -1
        } else {
            0
        }
    };

    // The island of every sheet: a positive sheet is one; a negative sheet goes with the
    // smallest positive sheet around a point behind it (`Some`), or with the corner (`None`).
    // So does a sheet with no volume of its own: a face of the part in a face of the cell,
    // which adds nothing to the sums and still bounds one island and no other, or a sheet
    // around less than the rounding of the sums. Where no point behind such a sheet tells, it
    // goes with the largest island, below, and its pieces are kept as not placed.
    let mut home: Vec<Option<Option<usize>>> = vec![None; owned.len()];
    // The pieces of the sheets a point is looked for behind, sorted once for the cell, and
    // what is left of the cell's looks.
    let sorted = match roots.iter().any(|root| kind(*root) != 1) {
        true => by_sheet(pieces, |piece| Some(slot_of(piece.triangle)).filter(|root| *root != stray && kind(*root) != 1)),
        false => Vec::new(),
    };
    let mut left = looks;
    for &root in &roots {
        if kind(root) == 1 {
            if let Some(slot) = home.get_mut(root) {
                *slot = Some(Some(root));
            }
            continue;
        }
        let mut found = None;
        for x in behind(pieces, &sorted, root, reach, surface, lo, hi, h, &mut left)? {
            // The crossings of each sheet on the way from the point to the corner: the way is
            // held against every triangle that reaches the cell. Its cuts and crossings are
            // of those triangles, and so are the sheets counted here (a triangle with a piece
            // in the cell reaches it), so what a point costs is a few times that.
            left = left.checked_sub(reach.len()).ok_or_else(too_many_sheets)?;
            let mut count = vec![0i32; owned.len()];
            let mut sound = true;
            let mut add = |t: u32, sign: i32| match count.get_mut(slot_of(t)) {
                Some(sum) => *sum += sign,
                None => sound = false,
            };
            frame.way(x, reach, surface, &cuts, &crossings, &mut add);
            // The point is in the material and behind its own sheet.
            let total: i32 = count.iter().sum::<i32>() + i32::from(corner);
            sound &= total == 1 && count.get(root) == Some(&0);
            sound &= roots.iter().all(|other| {
                let crossed = count.get(*other).copied().unwrap_or(0);
                match kind(*other) {
                    1 => crossed == 0 || crossed == 1,
                    -1 => crossed == 0 || crossed == -1,
                    _ => crossed.abs() <= 1,
                }
            });
            if !sound {
                continue;
            }
            let around = roots.iter().copied().filter(|other| kind(*other) == 1 && count.get(*other) == Some(&1)).min_by(|x, y| {
                let size = |root: &usize| volumes.get(*root).copied().unwrap_or(0.0);
                size(x).total_cmp(&size(y)).then(x.cmp(y))
            });
            if around.is_none() && !corner {
                continue;
            }
            found = Some(around);
            break;
        }
        let Some(found) = found else {
            if kind(root) == 0 {
                continue;
            }
            return Ok(None);
        };
        if let Some(slot) = home.get_mut(root) {
            *slot = Some(found);
        }
    }

    // The islands: the positive sheets and the corner, each with the negative sheets it holds,
    // in the order of their lowest triangle.
    struct Island {
        /// The lowest sheet (the sheets are in the order of their lowest triangle).
        first: usize,
        tensor: Vec<f64>,
    }
    let mut islands: Vec<Island> = Vec::new();
    if corner {
        let mut tensor = vec![0.0; k * k * k];
        if let Some(first) = tensor.first_mut() {
            *first = 8.0;
        }
        islands.push(Island { first: usize::MAX, tensor });
    }
    // Where the island of a positive sheet is; the corner's is the first.
    let mut of_sheet: Vec<Option<usize>> = vec![None; owned.len()];
    for &root in &roots {
        if kind(root) == 1 {
            if let Some(slot) = of_sheet.get_mut(root) {
                *slot = Some(islands.len());
            }
            islands.push(Island { first: root, tensor: vec![0.0; k * k * k] });
        }
    }
    // The island a sheet's place names: the corner's (`None`) or a positive sheet's.
    let island_at = |place: Option<usize>| match place {
        None => corner.then_some(0),
        Some(root) => of_sheet.get(root).copied().flatten(),
    };
    let mut slivers: Vec<usize> = Vec::new();
    for &root in &roots {
        let (Some(tensor), Some(place)) = (tensors.get(root), home.get(root)) else { continue };
        let Some(island) = place.and_then(island_at).and_then(|index| islands.get_mut(index)) else {
            slivers.push(root);
            continue;
        };
        island.first = island.first.min(root);
        for (sum, value) in island.tensor.iter_mut().zip(tensor) {
            *sum += value;
        }
    }
    if islands.iter().any(|island| !plausible(volume(&island.tensor))) {
        return Ok(None);
    }
    // What holds no material of its own goes with the largest island.
    let mut most = 0;
    for (index, island) in islands.iter().enumerate() {
        if islands.get(most).is_some_and(|kept| volume(&island.tensor) > volume(&kept.tensor)) {
            most = index;
        }
    }
    let gone: Vec<bool> = islands.iter().enumerate().map(|(index, island)| index != most && volume(&island.tensor) <= 8.0 * ROUNDED).collect();
    let mut extra = vec![0.0; k * k * k];
    let mut lowest = usize::MAX;
    let absorbed = islands.iter().zip(&gone).filter(|(_, gone)| **gone).map(|(island, _)| (island.first, &island.tensor));
    // With them goes what the triangles that own no piece here added, which is within the
    // rounding of the sums (checked above): the islands then add up to what the cell holds
    // when its pieces are not told apart.
    for (first, tensor) in absorbed.chain(slivers.iter().chain(std::iter::once(&stray)).filter_map(|root| Some((*root, tensors.get(*root)?)))) {
        lowest = lowest.min(first);
        for (sum, value) in extra.iter_mut().zip(tensor) {
            *sum += value;
        }
    }
    let Some(kept) = islands.get_mut(most) else {
        // No sheet with material behind it and none at the corner: the cell holds none.
        let inside = vec![Moments::new(tables)];
        let outside = rest(tables, &inside);
        return Ok(Some(CutLeaf { inside, outside, points, of_piece: Vec::new(), unplaced: Vec::new(), exact: true, depth_limited: false }));
    };
    kept.first = kept.first.min(lowest);
    for (sum, value) in kept.tensor.iter_mut().zip(&extra) {
        *sum += value;
    }
    // The islands that are left, in the order of their lowest sheet.
    let mut order: Vec<usize> = (0..islands.len()).filter(|index| gone.get(*index) == Some(&false)).collect();
    order.sort_by_key(|index| islands.get(*index).map_or(usize::MAX, |island| island.first));
    if order.len() > usize::from(u16::MAX) {
        return Err(crate::Error::Limit(format!("a cell holds {} separate pieces of material (use a smaller cell size)", order.len())));
    }
    // The place of an island among those that are left; none for one that went with the largest.
    let mut rank_at: Vec<Option<usize>> = vec![None; islands.len()];
    for (rank, index) in order.iter().enumerate() {
        if let Some(slot) = rank_at.get_mut(*index) {
            *slot = Some(rank);
        }
    }
    let rank_of = |place: Option<usize>| island_at(place).and_then(|index| rank_at.get(index).copied().flatten());
    // The island of every piece. One whose sheet no point placed goes with the largest, which
    // is a guess, and so does one whose island holds no material to speak of, which the
    // largest is known not to be: such pieces are kept ([`CutLeaf::unplaced`]).
    // A cell that is left with one island has such pieces too, and no island to tell.
    let (mut of_piece, mut unplaced) = (Vec::new(), Vec::new());
    let several = order.len() > 1;
    if several {
        of_piece.reserve(pieces.len());
    }
    let largest = order.iter().position(|at| *at == most).unwrap_or(0);
    for (index, piece) in pieces.iter().enumerate() {
        let root = owned.binary_search(&piece.triangle).ok().and_then(|i| root_of.get(i).copied());
        let rank = root.and_then(|root| home.get(root).copied().flatten()).and_then(rank_of);
        if rank.is_none() {
            unplaced.push(index as u32);
        }
        if several {
            of_piece.push(rank.unwrap_or(largest) as u16);
        }
    }
    // The islands as they are now, with what was put with the largest: each holds numbers and
    // a volume there can be, and so do all of them together. A cell that fails this is left to
    // the quadrature, as one of a single piece is.
    let left = || order.iter().filter_map(|index| islands.get(*index));
    if left().any(|island| !sound(&island.tensor)) || !plausible(left().map(|island| volume(&island.tensor)).sum()) {
        return Ok(None);
    }
    let mut inside = Vec::with_capacity(order.len());
    for index in &order {
        let Some(island) = islands.get_mut(*index) else { continue };
        if volume(&island.tensor) <= 8.0 * ROUNDED {
            island.tensor.fill(0.0);
        }
        inside.push(frame.moments(tables, &island.tensor));
    }
    let outside = rest(tables, &inside);
    Ok(Some(CutLeaf { inside, outside, points, of_piece, unplaced, exact: true, depth_limited: false }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gauss::gauss_legendre;
    use crate::grid::{Grid, InBox, feature_flags, sort_into_box};
    use crate::islands;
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
            Body::with(points, triangles, &SurfaceOptions::default())
        }

        fn with(points: &[[f64; 3]], triangles: &[[u32; 3]], options: &SurfaceOptions) -> Body {
            let surface = BoundarySurface::new(points, triangles, &[], options).unwrap();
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
        /// leaves it to the quadrature) and by the quadrature, and whether the surface cuts it.
        fn cell(&self, lo: [f64; 3], h: f64, p: usize, separate: bool) -> (Option<CutLeaf>, CutLeaf, bool) {
            self.cell_at(lo, h, p, separate, 3)
        }

        /// The pieces of the surface the cell from `lo` of size `h` owns, in the order of a
        /// [`CutLeaf`]'s `of_piece`.
        fn pieces(&self, lo: [f64; 3], h: f64) -> Vec<Piece> {
            let all: Vec<u32> = (0..self.corners.len() as u32).collect();
            sort_into_box(&self.corners, &all, lo, [lo[0] + h, lo[1] + h, lo[2] + h]).unwrap().pieces
        }

        /// [`Body::cell`] with an octree of `depth` levels under the quadrature.
        fn cell_at(&self, lo: [f64; 3], h: f64, p: usize, separate: bool, depth: usize) -> (Option<CutLeaf>, CutLeaf, bool) {
            let surface = Triangles { corners: &self.corners, normals: &self.normals, across: self.surface.neighbors(), feature: &self.feature };
            let hi = [lo[0] + h, lo[1] + h, lo[2] + h];
            let all: Vec<u32> = (0..self.corners.len() as u32).collect();
            let InBox { touching: reach, pieces, cut } = sort_into_box(&self.corners, &all, lo, hi).unwrap();
            let tables = Tables::new(p);
            let rules = [gauss_legendre(p + 1), gauss_legendre(2 * p + 1), gauss_legendre(3 * p + 2)];
            let sheets = separate.then(|| islands::sheets(lo, hi, &pieces, &surface, tables.k).unwrap());
            let (sheets, looks) = (sheets.as_ref(), islands::MOST_LINE_LOOKS);
            let exact = integrate(&tables, lo, hi, &reach, &pieces, &surface, &self.solid, [&rules[1], &rules[2]], sheets, looks).unwrap();
            let rules = [&rules[0][..], &rules[1][..], &rules[2][..]];
            let octree =
                islands::quadrature(&tables, lo, hi, h, &reach, &pieces, &surface, &self.solid, rules, depth, 10_000_000, sheets, looks).unwrap();
            (exact, octree, cut)
        }
    }

    /// The points and outward triangles of the box from `lo` to `hi`, its points numbered from
    /// `first`.
    fn block(lo: [f64; 3], hi: [f64; 3], first: u32) -> (Vec<[f64; 3]>, Vec<[u32; 3]>) {
        let at = |i: usize| [if i & 1 == 0 { lo[0] } else { hi[0] }, if i & 2 == 0 { lo[1] } else { hi[1] }, if i & 4 == 0 { lo[2] } else { hi[2] }];
        let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [1, 3, 7, 5], [0, 4, 6, 2]];
        let triangles = quads.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).map(|t| t.map(|v| v + first)).collect();
        ((0..8).map(at).collect(), triangles)
    }

    /// A prism of `sides` sides around the z axis from z = 0 to `height`, with a hole of the
    /// radius `bore` through it when that is not zero: the points and outward triangles.
    fn prism(sides: usize, radius: f64, bore: f64, height: f64) -> (Vec<[f64; 3]>, Vec<[u32; 3]>) {
        let n = sides as u32;
        let ring = |r: f64, z: f64| {
            (0..sides).map(move |i| {
                let angle = 2.0 * std::f64::consts::PI * i as f64 / sides as f64;
                [r * libm::cos(angle), r * libm::sin(angle), z]
            })
        };
        let mut points: Vec<[f64; 3]> = ring(radius, 0.0).chain(ring(radius, height)).collect();
        let mut triangles = Vec::new();
        for i in 0..n {
            let j = (i + 1) % n;
            triangles.extend([[i, j, n + j], [i, n + j, n + i]]);
        }
        if bore > 0.0 {
            points.extend(ring(bore, 0.0).chain(ring(bore, height)));
            for i in 0..n {
                let j = (i + 1) % n;
                // The hole's wall faces the axis; the ends are rings between the two walls.
                triangles.extend([[2 * n + j, 2 * n + i, 3 * n + i], [2 * n + j, 3 * n + i, 3 * n + j]]);
                triangles.extend([[j, i, 2 * n + i], [j, 2 * n + i, 2 * n + j]]);
                triangles.extend([[n + i, n + j, 3 * n + j], [n + i, 3 * n + j, 3 * n + i]]);
            }
        } else {
            points.extend([[0.0, 0.0, 0.0], [0.0, 0.0, height]]);
            for i in 0..n {
                let j = (i + 1) % n;
                triangles.extend([[2 * n, j, i], [2 * n + 1, n + i, n + j]]);
            }
        }
        (points, triangles)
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
        let (points, triangles) = block([0.3; 3], [0.3 + side; 3], 0);
        let body = Body::new(&points, &triangles);
        // Of the natural cell, whose volume is 8.
        let held = 8.0 * side * side * side;
        assert!(held < 8.0 * STRAY && held > 8.0 * ROUNDED);
        for separate in [false, true] {
            let (exact, _, _) = body.cell([0.0; 3], 1.0, 2, separate);
            let inside = exact.expect("a cell in no special position").inside;
            assert_eq!(inside.len(), 1);
            assert!((inside[0].total() - held).abs() < 1e-6 * held, "{:e} against {held:e}", inside[0].total());
        }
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
                let (exact, octree, _) = body.cell(lo, h, p, true);
                let exact = exact.expect("a cell in no special position");
                assert_eq!(exact.inside.len(), 1);
                let difference = largest_difference(&exact.inside[0], &octree.inside[0]);
                assert!(difference < 1e-12, "degree {p}, cell at {lo:?}: the moments differ by {difference:.2e}");
                assert!(largest_difference(&exact.outside, &octree.outside) < 1e-12);
            }
        }
    }

    /// The same with the axes exchanged, so that the reduction runs along each of them.
    #[test]
    fn the_reduction_runs_along_any_axis() {
        let reach = [0.7, 0.6, 0.5];
        for turn in 0..3 {
            let at = |p: [f64; 3]| [p[turn], p[(turn + 1) % 3], p[(turn + 2) % 3]];
            let points = [[0.0; 3], [reach[0], 0.0, 0.0], [0.0, reach[1], 0.0], [0.0, 0.0, reach[2]]].map(at);
            let body = Body::new(&points, &[[0, 3, 2], [0, 1, 3], [0, 2, 1], [1, 2, 3]]);
            // The last two cells have faces of the part in their lower faces.
            for (lo, h) in [([0.1, 0.1, 0.05], 0.3), ([0.21, -0.03, 0.11], 0.4), ([0.0, 0.0, 0.0], 0.3), ([0.0, -0.1, 0.0], 0.3)] {
                let (exact, octree, _) = body.cell(at(lo), h, 3, true);
                let difference = largest_difference(&exact.expect("a cell in no special position").inside[0], &octree.inside[0]);
                assert!(difference < 1e-12, "turn {turn}, cell at {lo:?}: the moments differ by {difference:.2e}");
            }
        }
    }

    /// A prism of many sides, which the quadrature only approaches: over the cells of a grid the
    /// volume and the second moment are the prism's own to rounding, whatever its triangles'
    /// directions. The regular polygon's ∫ x² is A (R² / 12)(2 + cos(2π/n)), A its area.
    #[test]
    fn a_body_of_many_facets_is_integrated_to_rounding() {
        const SIDES: usize = 48;
        let (radius, height) = (0.8, 0.5);
        let (points, triangles) = prism(SIDES, radius, 0.0, height);
        // Turned out of the grid's axes, so every triangle faces every axis.
        let turned = |p: [f64; 3]| {
            let (c, s) = (0.8, 0.6);
            let q = [p[0], c * p[1] - s * p[2], s * p[1] + c * p[2]];
            [c * q[0] - s * q[1], s * q[0] + c * q[1], q[2]]
        };
        let turn = 2.0 * std::f64::consts::PI / SIDES as f64;
        let area = 0.5 * SIDES as f64 * radius * radius * libm::sin(turn);
        for (tilted, p) in [(false, 2), (true, 2), (true, 3)] {
            let points: Vec<[f64; 3]> = if tilted { points.iter().map(|p| turned(*p)).collect() } else { points.clone() };
            let body = Body::new(&points, &triangles);
            let grid = Grid::over([-1.3; 3], [1.3; 3], 0.45, [0.37, 0.21, 0.43], 1000).unwrap();
            let (mut volume, mut second, mut left) = (0.0, 0.0, 0);
            for cell in 0..grid.len() {
                let (lo, h) = (grid.lo(grid.coords(cell)), grid.spacing);
                let (exact, _, cut) = body.cell(lo, h, p, true);
                let (m0, m1, m2) = match (cut, exact) {
                    (true, Some(leaf)) => (leaf.inside[0].m[0], leaf.inside[0].m[1], leaf.inside[0].m[2]),
                    (true, None) => {
                        left += 1;
                        continue;
                    }
                    (false, _) if body.solid.contains([lo[0] + 0.5 * h, lo[1] + 0.5 * h, lo[2] + 0.5 * h]).unwrap() => (8.0, 0.0, 0.0),
                    _ => continue,
                };
                // x = c + (h/2) ξ, and ξ² = (2 P₂ + 1) / 3.
                let (c, half) = (lo[0] + 0.5 * h, 0.5 * h);
                volume += half.powi(3) * m0;
                second += half.powi(3) * (c * c * m0 + 2.0 * c * half * m1 + half * half * (2.0 * m2 + m0) / 3.0);
            }
            assert_eq!(left, 0, "no cell is left to the quadrature");
            assert!((volume - area * height).abs() < 1e-13, "tilted {tilted}: volume {volume} vs {}", area * height);
            if !tilted {
                let exact = height * area * radius * radius / 12.0 * (2.0 + libm::cos(turn));
                assert!((second - exact).abs() < 1e-13, "second moment {second} vs {exact}");
            }
        }
    }

    /// Two plates in one cell are two islands, each with the moments the quadrature gives it;
    /// a plate alone is one, though its two faces are two sheets of surface.
    #[test]
    fn the_sides_of_a_gap_are_islands() {
        let (mut points, mut triangles) = block([0.1, -1.0, -1.0], [0.3, 2.0, 2.0], 0);
        let (more, faces) = block([0.6, -1.0, -1.0], [0.8, 2.0, 2.0], 8);
        let plate = Body::new(&points, &triangles);
        points.extend(more);
        triangles.extend(faces);
        let plates = Body::new(&points, &triangles);
        for p in [2, 3] {
            for lo in [[0.013, 0.021, 0.017], [-0.21, 0.3, -0.4]] {
                let (exact, octree, _) = plates.cell(lo, 1.0, p, true);
                let exact = exact.expect("a cell in no special position");
                assert_eq!((exact.inside.len(), octree.inside.len()), (2, 2));
                assert_eq!(exact.of_piece, octree.of_piece);
                for (first, second) in exact.inside.iter().zip(&octree.inside) {
                    assert!(largest_difference(first, second) < 1e-12);
                }
                // Not told apart, they are one.
                let (joined, octree, _) = plates.cell(lo, 1.0, p, false);
                assert!(largest_difference(&joined.unwrap().inside[0], &octree.inside[0]) < 1e-12);
                let (exact, octree, _) = plate.cell(lo, 1.0, p, true);
                let exact = exact.unwrap();
                assert_eq!(exact.inside.len(), 1);
                assert!(exact.of_piece.is_empty());
                assert!(largest_difference(&exact.inside[0], &octree.inside[0]) < 1e-12);
            }
        }
    }

    /// A face of the part in the lowest plane of a cell is a sheet with no volume of its own,
    /// and no line of the quadrature ends on it. Its pieces are still those of the island it
    /// bounds, also where that is not the largest: two plates in one cell, the thinner one
    /// standing on the cell's lowest plane across each axis in turn. And also where the thinner
    /// one is thinner than the step behind a piece at which its material is first looked for
    /// ([`BEHIND`]), with the other plate beginning within that step.
    #[test]
    fn a_face_in_a_plane_of_the_cell_goes_with_the_island_it_bounds() {
        for (across, (thin_to, thick_from)) in [(0, (0.3, 0.4)), (1, (0.3, 0.4)), (2, (0.3, 0.4)), (0, (2e-7, 4e-7)), (2, (2e-7, 4e-7))] {
            let plate = |from: f64, to: f64, first: u32| {
                let (mut lo, mut hi) = ([-1.0; 3], [2.0; 3]);
                (lo[across], hi[across]) = (from, to);
                block(lo, hi, first)
            };
            let (mut points, mut triangles) = plate(0.0, thin_to, 0);
            let (more, faces) = plate(thick_from, 2.0, 8);
            points.extend(more);
            triangles.extend(faces);
            let plates = Body::new(&points, &triangles);
            let pieces = plates.pieces([0.0; 3], 1.0);
            let standing = |piece: &Piece| piece.triangle < 12 && piece.corners.iter().all(|corner| corner[across] == 0.0);
            assert!(pieces.iter().any(standing), "across {across}: the cell owns the face it stands on");
            // Of the natural cell, whose volume is 8.
            let (thin_holds, thick_holds) = (8.0 * thin_to, 8.0 * (1.0 - thick_from));
            for p in [2, 3] {
                let (exact, octree, _) = plates.cell([0.0; 3], 1.0, p, true);
                for (name, leaf) in [("triangles", exact.expect("the highest corner is inside the thick plate")), ("quadrature", octree)] {
                    let case = format!("across {across}, plates to {thin_to} and from {thick_from}, degree {p}, {name}");
                    assert_eq!(leaf.inside.len(), 2, "{case}");
                    let thin = usize::from(leaf.inside[0].total() > leaf.inside[1].total());
                    let (found_thin, found_thick) = (leaf.inside[thin].total(), leaf.inside[1 - thin].total());
                    assert!(
                        (found_thin - thin_holds).abs() < 1e-6 * thin_holds && (found_thick - thick_holds).abs() < 1e-6 * thick_holds,
                        "{case}: {found_thin:e}, {found_thick:e}"
                    );
                    assert_eq!(leaf.of_piece.len(), pieces.len());
                    for (piece, island) in pieces.iter().zip(&leaf.of_piece) {
                        let expected = if piece.triangle < 12 { thin } else { 1 - thin };
                        assert_eq!(usize::from(*island), expected, "{case}: a piece of triangle {}", piece.triangle);
                    }
                    assert!(leaf.unplaced.is_empty(), "{case}: every piece is placed");
                }
            }
        }
    }

    /// A sheet that holds no material and that no point behind it places is put with the
    /// largest island, and its pieces are kept as not placed ([`CutLeaf::unplaced`]): a wafer
    /// of 5e-13 of the cell on the cell's lowest plane, thinner than a point is looked for
    /// behind a piece ([`ROUNDED`]) and as thick as a surface must be to enclose a volume that
    /// can be measured, beside two plates. Without the second plate the cell has one island,
    /// and the wafer's pieces are kept all the same: they bound none of the plate. (The
    /// surface welds points that close unless it is told to weld none.)
    #[test]
    fn pieces_that_nothing_places_are_kept() {
        let plate = |from: f64, to: f64, first: u32| block([from, -1.0, -1.0], [to, 2.0, 2.0], first);
        for plates in [&[(0.3, 0.4), (0.6, 2.0)][..], &[(0.6, 2.0)][..]] {
            let (mut points, mut triangles) = plate(0.0, 5e-13, 0);
            for (index, (from, to)) in plates.iter().enumerate() {
                let (more, faces) = plate(*from, *to, 8 * (index as u32 + 1));
                points.extend(more);
                triangles.extend(faces);
            }
            let body = Body::with(&points, &triangles, &SurfaceOptions { weld_tolerance: 0.0, ..SurfaceOptions::default() });
            let pieces = body.pieces([0.0; 3], 1.0);
            let wafer: Vec<u32> = (0..pieces.len() as u32).filter(|index| pieces[*index as usize].triangle < 12).collect();
            assert!(wafer.len() >= 4, "the cell owns both faces of the wafer: {wafer:?}");
            let (exact, octree, _) = body.cell([0.0; 3], 1.0, 2, true);
            for (name, leaf) in [("triangles", exact.expect("the highest corner is inside the thick plate")), ("quadrature", octree)] {
                assert_eq!(leaf.inside.len(), plates.len(), "{name}");
                // Also beside one plate: the wafer's faces bound none of its material.
                assert_eq!(leaf.unplaced, wafer, "{name}");
                if plates.len() == 1 {
                    assert!(leaf.of_piece.is_empty(), "{name}: {:?}", leaf.of_piece);
                    continue;
                }
                // They are with the largest island, the plate that holds the highest corner.
                let largest = usize::from(leaf.inside[1].total() > leaf.inside[0].total());
                assert!(wafer.iter().all(|index| usize::from(leaf.of_piece[*index as usize]) == largest), "{name}: {:?}", leaf.of_piece);
            }
        }
    }

    /// A cell with more sheets of surface than its sums are kept for is refused where its
    /// sheets are found, before either integration allocates one
    /// ([`islands::MOST_SHEET_NUMBERS`]): 900 small boxes in one cell are 900 sheets, at degree
    /// 8 with 17³ numbers each. At degree 2, with 5³ each, the same cell is integrated, and has
    /// its 900 islands.
    #[test]
    fn a_cell_of_more_sheets_than_its_sums_are_kept_for_is_refused() {
        const ROW: usize = 30;
        let (mut points, mut triangles) = (Vec::new(), Vec::new());
        for index in 0..ROW * ROW {
            let (x, y) = (0.02 + (index % ROW) as f64 / 32.0, 0.02 + (index / ROW) as f64 / 32.0);
            let (corners, faces) = block([x, y, 0.4], [x + 0.01, y + 0.01, 0.6], 8 * index as u32);
            points.extend(corners);
            triangles.extend(faces);
        }
        let body = Body::with(&points, &triangles, &SurfaceOptions { weld_tolerance: 0.0, ..SurfaceOptions::default() });
        let surface = Triangles { corners: &body.corners, normals: &body.normals, across: body.surface.neighbors(), feature: &body.feature };
        let (lo, hi) = ([0.0; 3], [1.0; 3]);
        let all: Vec<u32> = (0..body.corners.len() as u32).collect();
        let InBox { touching: reach, pieces, .. } = sort_into_box(&body.corners, &all, lo, hi).unwrap();
        const { assert!(ROW * ROW * 17 * 17 * 17 > islands::MOST_SHEET_NUMBERS && ROW * ROW * 5 * 5 * 5 <= islands::MOST_SHEET_NUMBERS) };
        let refused = islands::sheets(lo, hi, &pieces, &surface, Tables::new(8).k);
        assert!(matches!(&refused, Err(crate::Error::Limit(text)) if text.contains("900 separate sheets of surface")), "{refused:?}");
        let tables = Tables::new(2);
        let rules = [gauss_legendre(5), gauss_legendre(8)];
        let sheets = islands::sheets(lo, hi, &pieces, &surface, tables.k).unwrap();
        assert_eq!((sheets.groups, sheets.beyond()), (ROW * ROW, ROW * ROW));
        let exact =
            integrate(&tables, lo, hi, &reach, &pieces, &surface, &body.solid, [&rules[0], &rules[1]], Some(&sheets), islands::MOST_LINE_LOOKS);
        let leaf = exact.unwrap().expect("boxes in no special position");
        assert_eq!((leaf.inside.len(), leaf.unplaced.len()), (ROW * ROW, 0));
    }

    /// A cell that holds no material has no piece that was put with material on a guess,
    /// by the triangles and by the quadrature alike: two wafers of 5e-13 of the cell on its
    /// lowest plane are two sheets, each around less than counts.
    #[test]
    fn a_cell_without_material_has_no_unplaced_pieces() {
        let (mut points, mut triangles) = block([0.0, 0.1, 0.1], [5e-13, 0.4, 0.9], 0);
        let (more, faces) = block([0.0, 0.6, 0.1], [5e-13, 0.9, 0.9], 8);
        points.extend(more);
        triangles.extend(faces);
        let body = Body::with(&points, &triangles, &SurfaceOptions { weld_tolerance: 0.0, ..SurfaceOptions::default() });
        assert!(body.pieces([0.0; 3], 1.0).len() >= 8);
        let (exact, octree, _) = body.cell([0.0; 3], 1.0, 2, true);
        for (name, leaf) in [("triangles", exact.expect("the highest corner is far from the wafers")), ("quadrature", octree)] {
            assert_eq!(leaf.inside.iter().map(Moments::total).sum::<f64>(), 0.0, "{name}");
            assert!(leaf.unplaced.is_empty() && leaf.of_piece.is_empty(), "{name}: {:?}", leaf.unplaced);
        }
    }

    /// The lines the quadrature joins sheets by have a cap on their work
    /// ([`islands::MOST_LINE_LOOKS`]): of two plates in a cell, the two faces of the thin one
    /// are joined by the material between them and the face of the thick one is a sheet
    /// apart, and the first line between the two looks at every triangle that reaches the
    /// cell. With fewer looks than that the cell is refused; with them all it has its two
    /// islands.
    #[test]
    fn the_lines_between_the_sheets_of_a_cell_have_a_cap() {
        let (mut points, mut triangles) = block([0.3, -1.0, -1.0], [0.4, 2.0, 2.0], 0);
        let (more, faces) = block([0.6, -1.0, -1.0], [2.0, 2.0, 2.0], 8);
        points.extend(more);
        triangles.extend(faces);
        let body = Body::new(&points, &triangles);
        let surface = Triangles { corners: &body.corners, normals: &body.normals, across: body.surface.neighbors(), feature: &body.feature };
        let (lo, hi) = ([0.0; 3], [1.0; 3]);
        let all: Vec<u32> = (0..body.corners.len() as u32).collect();
        let InBox { touching: reach, pieces, .. } = sort_into_box(&body.corners, &all, lo, hi).unwrap();
        let tables = Tables::new(2);
        let rules = [gauss_legendre(3), gauss_legendre(5), gauss_legendre(8)];
        let rules = [&rules[0][..], &rules[1][..], &rules[2][..]];
        let sheets = islands::sheets(lo, hi, &pieces, &surface, tables.k).unwrap();
        let run = |looks: usize| {
            islands::quadrature(&tables, lo, hi, 1.0, &reach, &pieces, &surface, &body.solid, rules, 3, 10_000_000, Some(&sheets), looks)
        };
        assert!(!reach.is_empty());
        let refused = run(reach.len() - 1);
        assert!(matches!(&refused, Err(crate::Error::Limit(text)) if text.contains("too many separate sheets in one cell")), "{refused:?}");

        // So has the way from a point behind a sheet to the cell's corner, which the triangles'
        // integration walks. Two of the three faces in the cell are sheets that are no island
        // of their own, with the corner on their material's side (the lower face of the thin
        // plate, and the face of the thick one, which holds the corner), of two pieces each: a
        // point is taken behind each piece, a step each, and the way from the first of them
        // places the sheet. With a look less than those steps and those ways take, the cell
        // is refused.
        let exact = |looks: usize| integrate(&tables, lo, hi, &reach, &pieces, &surface, &body.solid, [rules[1], rules[2]], Some(&sheets), looks);
        assert_eq!((sheets.groups, pieces.len()), (3, 6));
        let needed = 2 * (2 + 1) * reach.len();
        let refused = exact(needed - 1);
        assert!(matches!(&refused, Err(crate::Error::Limit(text)) if text.contains("too many separate sheets in one cell")), "{refused:?}");
        assert_eq!(exact(needed).unwrap().unwrap().inside.len(), 2);
        assert_eq!(run(islands::MOST_LINE_LOOKS).unwrap().inside.len(), 2);
    }

    /// So have the points that are taken behind a sheet with no material of its own, in either
    /// integration: a wafer too thin to hold any, beside one plate. Every step behind one of
    /// its pieces looks at every triangle that reaches the cell, so with fewer looks than that
    /// the cell is refused, and no sheet is put with the plate for want of them; with them all
    /// the cell has its one island, by both. The pieces are sorted once for the cell, sheet by
    /// sheet and the largest first.
    #[test]
    fn the_points_behind_the_sheets_of_a_cell_have_a_cap() {
        let (mut points, mut triangles) = block([0.0, -1.0, -1.0], [5e-13, 2.0, 2.0], 0);
        let (more, faces) = block([0.6, -1.0, -1.0], [2.0, 2.0, 2.0], 8);
        points.extend(more);
        triangles.extend(faces);
        let body = Body::with(&points, &triangles, &SurfaceOptions { weld_tolerance: 0.0, ..SurfaceOptions::default() });
        let surface = Triangles { corners: &body.corners, normals: &body.normals, across: body.surface.neighbors(), feature: &body.feature };
        let (lo, hi) = ([0.0; 3], [1.0; 3]);
        let all: Vec<u32> = (0..body.corners.len() as u32).collect();
        let InBox { touching: reach, pieces, .. } = sort_into_box(&body.corners, &all, lo, hi).unwrap();
        let tables = Tables::new(2);
        let rules = [gauss_legendre(3), gauss_legendre(5), gauss_legendre(8)];
        let rules = [&rules[0][..], &rules[1][..], &rules[2][..]];
        let sheets = islands::sheets(lo, hi, &pieces, &surface, tables.k).unwrap();
        let exact = |looks: usize| integrate(&tables, lo, hi, &reach, &pieces, &surface, &body.solid, [rules[1], rules[2]], Some(&sheets), looks);
        let octree = |looks: usize| {
            islands::quadrature(&tables, lo, hi, 1.0, &reach, &pieces, &surface, &body.solid, rules, 3, 10_000_000, Some(&sheets), looks)
        };
        assert!(!reach.is_empty());
        let refused = |result: Result<Option<CutLeaf>>| matches!(&result, Err(crate::Error::Limit(text)) if text.contains("too many separate sheets in one cell"));
        assert!(refused(exact(reach.len() - 1)));
        assert!(refused(octree(reach.len() - 1).map(Some)));
        for (name, leaf) in
            [("triangles", exact(islands::MOST_LINE_LOOKS).unwrap().unwrap()), ("quadrature", octree(islands::MOST_LINE_LOOKS).unwrap())]
        {
            assert_eq!(leaf.inside.len(), 1, "{name}");
            assert!(!leaf.unplaced.is_empty(), "{name}");
        }

        // Pieces by sheet, the largest first and of two as large the earlier, without those
        // of a sheet that is not asked for: here a piece's sheet is its triangle, and 9 is
        // left out.
        let piece = |size: f64, triangle: u32| Piece { corners: [[0.0; 3], [size, 0.0, 0.0], [0.0, size, 0.0]], triangle };
        let made = [piece(1.0, 5), piece(2.0, 3), piece(1.0, 3), piece(3.0, 9), piece(2.0, 5), piece(2.0, 5)];
        assert_eq!(by_sheet(&made, |piece| (piece.triangle != 9).then_some(piece.triangle as usize)), [(3, 1), (3, 2), (5, 4), (5, 5), (5, 0)]);
        // A step behind a piece takes its looks before it is held against the triangles, and
        // the search says when they are used up; a sheet with no pieces has no points. (The
        // wafer's triangles are the first twelve: its pieces as one sheet, the plate's as
        // another.)
        let sorted = by_sheet(&pieces, |piece| Some(usize::from(piece.triangle >= 12)));
        let mut looks = reach.len() - 1;
        assert!(matches!(behind(&pieces, &sorted, 0, &reach, &surface, lo, hi, 1.0, &mut looks), Err(crate::Error::Limit(_))));
        let mut looks = 1000 * reach.len();
        let found = behind(&pieces, &sorted, 1, &reach, &surface, lo, hi, 1.0, &mut looks).unwrap();
        assert!(!found.is_empty() && looks < 1000 * reach.len() && looks % reach.len() == 0, "{found:?}, {looks}");
        assert!(behind(&pieces, &sorted, 2, &reach, &surface, lo, hi, 1.0, &mut looks).unwrap().is_empty());
    }

    /// A tube through a cell: its outer wall and the wall of its hole are two sheets and one
    /// island, the hole's volume taken out of the outer wall's, wherever the cell's highest
    /// corner is (outside the tube with all of it in the cell, in its wall, in its hole).
    #[test]
    fn a_hollow_is_taken_out_of_the_island_around_it() {
        const SIDES: usize = 40;
        let (radius, bore) = (0.4, 0.25);
        let (points, triangles) = prism(SIDES, radius, bore, 3.0);
        let body = Body::new(&points.iter().map(|p| [p[0], p[1], p[2] - 1.0]).collect::<Vec<_>>(), &triangles);
        let polygon = |r: f64| 0.5 * SIDES as f64 * r * r * libm::sin(2.0 * std::f64::consts::PI / SIDES as f64);
        // The highest corners: (0.48, 0.53) outside the tube, (0.33, 0.31) outside it with a
        // part of it cut off, (0.25, 0.2) in its wall, (0.07, 0.09) in its hole.
        let cells = [
            ([-0.52, -0.47, 0.1], 1.0, true),
            ([-0.67, -0.69, 0.1], 1.0, false),
            ([-0.75, -0.8, 0.1], 1.0, false),
            ([-0.93, -0.91, 0.1], 1.0, false),
        ];
        for (lo, h, whole) in cells {
            let (exact, octree, _) = body.cell(lo, h, 3, true);
            let exact = exact.expect("a cell in no special position");
            assert_eq!((exact.inside.len(), octree.inside.len()), (1, 1), "cell at {lo:?}");
            let volume = 0.125 * h * h * h * exact.inside[0].m[0];
            if whole {
                assert!((volume - (polygon(radius) - polygon(bore)) * h).abs() < 1e-13, "cell at {lo:?}: {volume}");
            }
            // The octree's quadrature approaches the same moments.
            let difference = largest_difference(&exact.inside[0], &octree.inside[0]);
            assert!(volume > 0.02 && difference < 2e-4, "cell at {lo:?}: volume {volume}, the moments differ by {difference:.2e}");
        }
    }

    /// A face of the part in the plane of the cell's highest corner is left to the quadrature.
    #[test]
    fn a_corner_on_the_surface_is_left_to_the_quadrature() {
        let (points, triangles) = block([0.0; 3], [1.0; 3], 0);
        let body = Body::new(&points, &triangles);
        assert!(body.cell([0.5; 3], 0.5, 2, true).0.is_none());
        // The lowest corner on the surface is no hindrance.
        let (exact, octree, _) = body.cell([0.0; 3], 0.5, 2, true);
        assert!(largest_difference(&exact.unwrap().inside[0], &octree.inside[0]) < 1e-12);
    }

    /// The octree only approaches the moments of a curved face, the closer the deeper it is: the
    /// measurement the default depth rests on (`Options::DEPTH`). A prism of many sides in one
    /// cell, against its closed-form volume and second moment (∫ x² over a regular polygon of n
    /// sides is A (R² / 12)(2 + cos(2π/n)), A its area), which the triangles give to rounding.
    #[test]
    fn the_octree_approaches_the_exact_moments_with_its_depth() {
        const SIDES: usize = 48;
        let (radius, height) = (0.8, 0.5);
        let (points, triangles) = prism(SIDES, radius, 0.0, height);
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
        let exact = of(&body.cell_at(lo, h, p, false, 0).0.expect("a cell in no special position").inside[0]);
        assert!((exact.0 - volume).abs() < 1e-13 * volume, "volume {} against {volume}", exact.0);
        assert!((exact.1 - second).abs() < 1e-13 * second, "second moment {} against {second}", exact.1);
        let errors: Vec<[f64; 2]> = (2..=5)
            .map(|depth| {
                let octree = of(&body.cell_at(lo, h, p, false, depth).1.inside[0]);
                [(octree.0 - volume).abs() / volume, (octree.1 - second).abs() / second]
            })
            .collect();
        let shown: Vec<String> = errors.iter().map(|e| format!("{:.1e} and {:.1e}", e[0], e[1])).collect();
        println!("the octree's errors of the volume and the second moment at depths 2 to 5: {shown:?}");
        let [at_default, deepest] = [errors[crate::Options::DEPTH - 2], errors[3]];
        assert!(at_default[0] > 1e-9 && at_default[0] < 1e-4 && at_default[1] < 1e-4, "at the default depth: {errors:?}");
        assert!(deepest[0] < at_default[0] && deepest[1] < at_default[1], "two levels deeper: {errors:?}");
    }

    /// The cells of a cube: one the surface does not reach, one that holds a corner of it, and
    /// one that touches a face of it from outside.
    #[test]
    fn whole_cells_and_touching_cells() {
        let (points, triangles) = block([0.0; 3], [1.0; 3], 0);
        let body = Body::new(&points, &triangles);
        let material = |lo: [f64; 3]| body.cell(lo, 0.5, 2, true).0.map(|leaf| (leaf.inside[0].total(), leaf.outside.total(), leaf.inside.len()));
        let (inside, outside, islands) = material([0.25; 3]).expect("the surface does not reach the cell");
        assert_eq!((inside, outside, islands), (8.0, 0.0, 1));
        // The corner of the cube in the cell: 0.4³ of 0.5³, of a volume of 8.
        let (inside, outside, _) = material([0.6; 3]).expect("a cell in no special position");
        assert!((inside - 8.0 * 0.512).abs() < 1e-13 && (outside - 8.0 * 0.488).abs() < 1e-13, "{inside} and {outside}");
        // On top of the cube, its lower face in the cube's upper face: no material.
        let (inside, outside, _) = material([0.25, 0.25, 1.0]).expect("a face of the part in a face of the cell");
        assert_eq!((inside, outside), (0.0, 8.0));
    }

    /// A cell of no size and one with a corner that is no number are left to the caller, never
    /// a panic, and a triangle the surface does not have is skipped.
    #[test]
    fn hostile_cells_are_refused() {
        let (points, triangles) = block([0.0; 3], [1.0; 3], 0);
        let body = Body::new(&points, &triangles);
        let surface = Triangles { corners: &body.corners, normals: &body.normals, across: body.surface.neighbors(), feature: &body.feature };
        let tables = Tables::new(2);
        let rules = [gauss_legendre(5), gauss_legendre(8)];
        let rules = [&rules[0][..], &rules[1][..]];
        let looks = islands::MOST_LINE_LOOKS;
        assert!(integrate(&tables, [0.5; 3], [0.5; 3], &[0, 1, 99], &[], &surface, &body.solid, rules, None, looks).unwrap().is_none());
        assert!(integrate(&tables, [0.1; 3], [f64::NAN; 3], &[0], &[], &surface, &body.solid, rules, None, looks).unwrap().is_none());
        // A cell with no pieces has no sheets, and keeps no set beyond its first.
        let none = islands::sheets([0.5; 3], [0.5; 3], &[], &surface, tables.k).unwrap();
        assert_eq!((none.groups, none.beyond()), (0, 0));
        let all = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 99];
        let leaf = integrate(&tables, [0.6; 3], [1.1; 3], &all, &[], &surface, &body.solid, rules, None, looks).unwrap().unwrap();
        assert!((leaf.inside[0].total() - 8.0 * 0.512).abs() < 1e-13);
    }

    /// A corner of the far side of a gap is a piece of its own in a cell, however little of it the
    /// cell holds above the rounding of its volume. A slab through the upper cell and, across a
    /// gap, a block whose corner pokes into it: by nine ten-thousandths of a cell, which is
    /// less material than shows in a solution, and by a tenth. The upper cell has two islands
    /// either way, and the block in the lower cell is linked to the clip and not to the slab,
    /// which would weld the gap at the face between the two cells.
    #[test]
    fn a_clip_of_the_far_side_of_a_gap_is_an_island_of_its_own() {
        use crate::islands::Held;
        use crate::refine::Tree;
        use crate::space::Kind;
        // Two cells along y: the lower holds the block alone, the upper the slab and the clip.
        let grid = Grid { origin: [0.0, -1.0, 0.0], spacing: 1.0, cells: [1, 2, 1] };
        let tree = Tree::new(&grid, &[Kind::Cut, Kind::Cut]);
        let tables = Tables::new(2);
        let rules = [gauss_legendre(3), gauss_legendre(5), gauss_legendre(8)];
        let rules = [&rules[0][..], &rules[1][..], &rules[2][..]];
        for reach in [9e-4, 0.1] {
            let (mut points, mut triangles) = block([-1.0, 0.3, -1.0], [2.0, 0.7, 2.0], 0);
            let (more, faces) = block([-3.0, -3.0, -3.0], [reach; 3], 8);
            points.extend(more);
            triangles.extend(faces);
            let body = Body::new(&points, &triangles);
            let surface = Triangles { corners: &body.corners, normals: &body.normals, across: body.surface.neighbors(), feature: &body.feature };
            let all: Vec<u32> = (0..body.corners.len() as u32).collect();
            let cells: Vec<(InBox, CutLeaf)> = (0..2)
                .map(|cell| {
                    let (lo, hi) = (grid.lo(grid.coords(cell)), grid.hi(grid.coords(cell)));
                    let found = sort_into_box(&body.corners, &all, lo, hi).unwrap();
                    let sheets = islands::sheets(lo, hi, &found.pieces, &surface, tables.k).unwrap();
                    let (reach, sheets) = (&found.touching, Some(&sheets));
                    let leaf =
                        islands::integrate(&tables, lo, hi, 1.0, reach, &found.pieces, &surface, &body.solid, rules, 3, 10_000_000, sheets).unwrap();
                    (found, leaf)
                })
                .collect();
            let (lower, upper) = (&cells[0].1, &cells[1].1);
            assert!(lower.exact && upper.exact, "a clip of {reach}");
            assert_eq!((lower.islands(), upper.islands()), (1, 2), "a clip of {reach}");
            // The clip's island by one of its pieces, and its volume.
            let piece = cells[1].0.pieces.iter().position(|piece| piece.corners.iter().all(|c| c[1] < 0.2)).unwrap();
            let clip = usize::from(upper.of_piece[piece]);
            assert!((0.125 * upper.inside[clip].total() - reach * reach * reach).abs() < 1e-13, "a clip of {reach}: {}", upper.inside[clip].total());
            assert!((0.125 * upper.inside[1 - clip].total() - 0.4).abs() < 1e-13);
            let held = |node: usize| {
                let (found, leaf) = cells.get(node)?;
                let (lo, hi) = (grid.lo(grid.coords(node)), grid.hi(grid.coords(node)));
                Some(Held { lo, hi, touching: &found.touching, pieces: &found.pieces, of_piece: &leaf.of_piece })
            };
            let links = islands::links(&tree, &body.solid, &surface, &held, islands::MOST_FACE_LOOKS).unwrap();
            assert_eq!(links, vec![[0, 0, 1, clip as u32]], "a clip of {reach}");
            // The gap's sides are the clip and the slab in the upper cell. The block below has
            // no surface in its own cell that looks at the slab (its top is the clip's), so
            // across the face between the cells there is no gap to speak of.
            let slab = 1 - clip as u32;
            let (sides, stopped) = islands::sides(&tree, &links, &held, &body.normals, 10.0, usize::MAX);
            assert_eq!(stopped, 0);
            assert_eq!(sides.iter().map(|side| side.islands).collect::<Vec<_>>(), vec![[0, 0, 1, slab], [1, 0, 1, 1]], "a clip of {reach}");
            assert!(sides[0].width == 10.0 && (sides[1].width - (0.3 - reach)).abs() < 1e-12, "a clip of {reach}: {sides:?}");
            // With one pair to look at and no piece, the search of both cells stops and is
            // counted, and what it leaves is no gap to speak of.
            let (unmeasured, stopped) = islands::sides(&tree, &links, &held, &body.normals, 10.0, 1);
            assert_eq!(stopped, 2);
            // The upper cell's pair, and the lower cell's with the slab where that comes before
            // its pair with the clip, which a link joins.
            assert_eq!(unmeasured.len(), 1 + clip, "a clip of {reach}: {unmeasured:?}");
            assert!(unmeasured.iter().all(|side| side.width == 10.0), "a clip of {reach}: {unmeasured:?}");
        }
    }

    /// Whether material goes on through a face is decided exactly, with no width below which a
    /// strip counts for none: a plate a ten-thousand-millionth of a cell thick that runs
    /// through the face between two cells joins them. The two edges of its cross-section lie
    /// closer together than any rounding that could be allowed for, and the point between
    /// them is inside the part by the exact test. The search has a cap on its work, and a face
    /// that uses it up refuses the solve.
    #[test]
    fn a_strip_of_any_width_goes_on_through_a_face() {
        use crate::islands::Held;
        use crate::refine::Tree;
        use crate::space::Kind;
        let grid = Grid { origin: [0.0, -1.0, 0.0], spacing: 1.0, cells: [1, 2, 1] };
        let tree = Tree::new(&grid, &[Kind::Cut, Kind::Cut]);
        let (points, triangles) = block([0.3, -0.5, -1.0], [0.3 + 1e-10, 0.5, 2.0], 0);
        let body = Body::with(&points, &triangles, &SurfaceOptions { weld_tolerance: 0.0, ..SurfaceOptions::default() });
        let surface = Triangles { corners: &body.corners, normals: &body.normals, across: body.surface.neighbors(), feature: &body.feature };
        let all: Vec<u32> = (0..body.corners.len() as u32).collect();
        let cells: Vec<InBox> =
            (0..2).map(|cell| sort_into_box(&body.corners, &all, grid.lo(grid.coords(cell)), grid.hi(grid.coords(cell))).unwrap()).collect();
        assert!(cells.iter().all(|cell| !cell.pieces.is_empty()));
        let held = |node: usize| {
            let found = cells.get(node)?;
            Some(Held {
                lo: grid.lo(grid.coords(node)),
                hi: grid.hi(grid.coords(node)),
                touching: &found.touching,
                pieces: &found.pieces,
                of_piece: &[],
            })
        };
        assert_eq!(islands::links(&tree, &body.solid, &surface, &held, islands::MOST_FACE_LOOKS).unwrap(), vec![[0, 0, 1, 0]]);
        // The cap: the middle of the face is held against every triangle that reaches the
        // plane, so one look is not enough for it.
        let refused = islands::links(&tree, &body.solid, &surface, &held, 1);
        assert!(matches!(&refused, Err(crate::Error::Limit(message)) if message.contains("too many triangles in one cell")), "{refused:?}");
    }
}
