//! The background grid: which cells the surface cuts, the pieces of the surface in each cell and
//! the quadrature points of a cut cell.
//!
//! # Surface pieces
//! Shape functions are polynomials on one cell, so a surface integral is taken cell by cell. Each
//! triangle is clipped against the box of every cell it reaches (I. E. Sutherland, G. W. Hodgman,
//! *Reentrant polygon clipping*, Commun. ACM 17(1):32–42, 1974) and the polygon left is split
//! into a fan of triangles. Which cells a triangle has a piece in is not read from those
//! polygons, whose corners are rounded: a cell has a piece of every triangle that reaches into
//! it, and a triangle that lies in the plane between two cells belongs to the cell on the
//! material side, which its outward normal tells. Both are decided exactly (`reach.rs`), and
//! so is which triangles the integration of a cell reads: those that touch the cell.
//! Vertices within [`SNAP`] of a cell size from a grid plane are moved onto it first, so a face
//! of the part that lies on a grid plane lies on it exactly and is never split between the two
//! cells by rounding.
//!
//! # Cut cells
//! A cell that has a piece is cut. Any other cell lies wholly on one side of the surface (the
//! surface reaches at most its boundary), which its centre decides ([`crate::inside`]).
//!
//! # Quadrature of a cut cell
//! The solve integrates a cut cell from its triangles, with no quadrature (`exact.rs`), and
//! comes here for the cells whose position leaves that undecided. This quadrature integrates
//! any cell.
//!
//! The integrand of a cut cell jumps at the surface, which Gauss quadrature over the whole cell
//! would integrate badly. A box the surface reaches is integrated one axis at a time instead
//! (Fubini's theorem), each axis split where the integrand is not smooth:
//! - along a line, where it pierces a triangle, so every segment lies on one side of the surface.
//!   The segment's ends come from the triangles in floating point; which side it is on is the
//!   exact inside test of its midpoint;
//! - across the lines, the integral along a line is smooth except where a face ends or turns: at
//!   a feature edge of the surface (the boundary of a B-rep face, or a crease inside one), at an
//!   edge where the surface turns back along the lines, and where the surface leaves the box
//!   through one of the faces the lines end on. The second axis is split where such an edge
//!   crosses, and the third at the ends of those edges and where two of them cross.
//!
//! The lines run along the axis the box's triangles face most.
//!
//! **Flat faces are integrated exactly.** The integrand of a cell matrix is a polynomial of
//! degree 2p along each axis. Along a line, a Gauss rule of p + 1 points integrates it exactly.
//! Where the surface is flat, the end of a line's segment is a linear function of the other two
//! coordinates, so the integral along the line is a polynomial of degree 4p + 1 in the second
//! coordinate; between two edges, which are straight, its integral is in turn a polynomial of
//! degree 6p + 2 in the third. Rules of 2p + 1 and 3p + 2 points across the lines therefore
//! integrate a cell cut by flat faces exactly, whatever their directions (up to sixteen
//! intervals an axis of a box; beyond that, the closest split points are merged). With p + 1
//! points across the lines only the volume and faces along the axes would be exact, and the
//! matrices of the higher modes of a cell cut at an angle would not.
//!
//! **Curved faces need the octree.** The edges between the facets of a smooth curved face are
//! not split at, or the points would grow with the square of the tessellation's fineness. The
//! integral across the lines is then smooth but no polynomial, and what the rules miss falls
//! with the size of the box. So a box in which the surface is curved (two of its triangles that
//! meet in an edge that is no feature edge face different ways) is divided into eight, down to
//! a depth limit (the octree of Düster et al. 2008, refined only where it is needed); a box of
//! flat faces is not divided. A box the surface does not reach is wholly inside or outside by
//! its centre and gets the Gauss rule of the cell's degree. Whether a triangle reaches a box is
//! the separating axis test for a triangle and a box (T. Akenine-Möller, *Fast 3D triangle-box
//! overlap testing*, J. Graphics Tools 6(1):29–33, 2001) in floating point, with the box grown
//! slightly: it decides where the octree refines and which triangles a box's lines are split
//! at (a box none of them reaches takes the one rule, by its centre), so it bears on how
//! accurate the integral is, never on which side a point is on. With too
//! shallow an octree the matrices of a cell cut by a curved face are inexact, the more so the
//! higher the degree, and the stress there moves erratically from degree to degree.

use std::collections::BTreeSet;

use fieldcraft_mesh::predicates::MIN_MAGNITUDE;
use fieldcraft_mesh::surface::BoundarySurface;

use crate::inside::Solid;
use crate::reach::{Corners, owns_in_plane, reaches_into, touches};
use crate::{Error, Result};

/// Vertices this close to a grid plane, as a fraction of the cell size, are moved onto it.
pub const SNAP: f64 = 1e-9; // unit-factors: relative to the cell size
/// How much a box is grown for the overlap test, as a fraction of its size.
const GROW: f64 = 1e-9; // unit-factors: relative to the box
/// The smallest cell, in units of the rounding of the largest coordinate of the grid's planes:
/// planes a cell apart must stay apart as numbers. A plane is `origin + i · spacing`, rounded
/// twice, so it lies within 1.5 ε M of its place, M the largest magnitude of a plane; with a
/// spacing of at least 4 ε M two neighbours are at least ε M apart.
///
/// This keeps the planes apart; it does not make a grid that close to the limit accurate. A
/// cell a few ε M wide has only a few numbers between its planes, so the split points of a
/// cut cell's quadrature and the midpoints its spans are classified by are as coarse as that
/// there. The weight that can end on the wrong side is of the order of ε M over the width of
/// the span, which is nothing until the part lies some 2⁴⁰ cells from the origin.
const RESOLVED: f64 = 4.0;
/// The smallest cell, in units of the smallest magnitude the exact predicates read
/// ([`MIN_MAGNITUDE`]; a coordinate below it is zero to them, `reach.rs`). Two neighbouring
/// planes are at least a quarter of the spacing apart ([`RESOLVED`]), so with a spacing of
/// eight of those magnitudes no two of them are both read as zero.
const IN_DOMAIN: f64 = 8.0;
/// The deepest octree under a cut cell.
pub const MAX_DEPTH: usize = 8;

pub(crate) use fieldcraft_fem::frame::{cross, dot, sub};

/// A uniform grid of cubic cells: cell `(i, j, k)` spans `origin + (i, j, k) · spacing` to
/// `origin + (i + 1, j + 1, k + 1) · spacing` and has index `i + nx (j + ny k)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Grid {
    pub origin: [f64; 3],
    pub spacing: f64,
    pub cells: [usize; 3],
}

impl Grid {
    /// The grid of cells of size `spacing` over the box `lo`–`hi`, starting `offset` cells
    /// (each component in `[0, 1)`) before `lo`.
    pub fn over(lo: [f64; 3], hi: [f64; 3], spacing: f64, offset: [f64; 3], max_cells: usize) -> Result<Grid> {
        if !(spacing > 0.0 && spacing.is_finite()) {
            return Err(Error::Invalid(format!("cell size {spacing} is not a positive length")));
        }
        let mut grid = Grid { origin: [0.0; 3], spacing, cells: [1; 3] };
        let mut total = 1usize;
        for a in 0..3 {
            if !(lo[a].is_finite() && hi[a].is_finite() && hi[a] >= lo[a]) {
                return Err(Error::Invalid("the surface has no finite bounding box".into()));
            }
            if !(offset[a] >= 0.0 && offset[a] < 1.0) {
                return Err(Error::Invalid(format!("grid offset {} is not in [0, 1)", offset[a])));
            }
            let origin = lo[a] - offset[a] * spacing;
            let span = (hi[a] - origin) / spacing;
            if !(span.is_finite() && span <= max_cells as f64) {
                return Err(Error::Limit(format!("the grid would have more than {max_cells} cells (use a larger cell size)")));
            }
            let mut n = (span.ceil() as usize).max(1);
            // The last plane may fall short of the box by rounding.
            for _ in 0..2 {
                if origin + n as f64 * spacing < hi[a] {
                    n += 1;
                }
            }
            let farthest = origin.abs().max((origin + n as f64 * spacing).abs());
            if !(spacing >= RESOLVED * f64::EPSILON * farthest && spacing >= IN_DOMAIN * MIN_MAGNITUDE) {
                return Err(Error::Invalid(format!("cell size {spacing} is below the resolution of the coordinates")));
            }
            grid.origin[a] = origin;
            grid.cells[a] = n;
            total = total
                .checked_mul(n)
                .filter(|total| *total <= max_cells)
                .ok_or_else(|| Error::Limit(format!("the grid would have more than {max_cells} cells (use a larger cell size)")))?;
        }
        Ok(grid)
    }

    /// The number of cells.
    pub fn len(&self) -> usize {
        self.cells[0] * self.cells[1] * self.cells[2]
    }

    /// The index of cell `(i, j, k)`.
    pub fn index(&self, [i, j, k]: [usize; 3]) -> usize {
        i + self.cells[0] * (j + self.cells[1] * k)
    }

    /// The `(i, j, k)` of a cell index.
    pub fn coords(&self, c: usize) -> [usize; 3] {
        let (nx, ny) = (self.cells[0].max(1), self.cells[1].max(1));
        [c % nx, (c / nx) % ny, c / (nx * ny)]
    }

    /// The coordinate of grid plane `i` along `axis`.
    pub fn plane(&self, axis: usize, i: usize) -> f64 {
        self.origin[axis] + i as f64 * self.spacing
    }

    /// The lowest corner of a cell.
    pub fn lo(&self, [i, j, k]: [usize; 3]) -> [f64; 3] {
        [self.plane(0, i), self.plane(1, j), self.plane(2, k)]
    }

    /// The highest corner of a cell.
    pub fn hi(&self, [i, j, k]: [usize; 3]) -> [f64; 3] {
        [self.plane(0, i + 1), self.plane(1, j + 1), self.plane(2, k + 1)]
    }

    /// The centre of a cell.
    pub fn centre(&self, ijk: [usize; 3]) -> [f64; 3] {
        let (lo, hi) = (self.lo(ijk), self.hi(ijk));
        [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])]
    }

    /// `p` with every coordinate within [`SNAP`] cells of a grid plane moved onto that plane.
    pub fn snap(&self, p: [f64; 3]) -> [f64; 3] {
        let mut q = p;
        for a in 0..3 {
            let t = (p[a] - self.origin[a]) / self.spacing;
            let r = t.round();
            if (t - r).abs() < SNAP && r >= 0.0 && r <= self.cells[a] as f64 {
                q[a] = self.plane(a, r as usize);
            }
        }
        q
    }

    /// The cells along `axis` that hold the coordinate `x` or come within `near` cell sizes of
    /// it: the cell its position names first, then the one below and the one above. A cell's
    /// span is read from its planes as the grid has them ([`Grid::plane`]), not from the
    /// position `(x − origin) / spacing`: far from the origin rounding moves a plane by more
    /// than `near` cells from where the position puts it, and a point of a face in that plane
    /// belongs to the cell the plane bounds.
    pub fn holding(&self, axis: usize, x: f64, near: f64) -> [Option<usize>; 3] {
        let position = ((x - self.origin[axis]) / self.spacing).floor();
        let margin = near * self.spacing;
        // A position that is no finite number is in no cell: it fails the range test.
        [0.0, -1.0, 1.0].map(|shift| {
            let i = position + shift;
            let i = (i >= 0.0 && i < self.cells[axis] as f64).then_some(i as usize)?;
            (x >= self.plane(axis, i) - margin && x <= self.plane(axis, i + 1) + margin).then_some(i)
        })
    }

    /// The cells along `axis` a coordinate range can reach, widened by one on each side.
    fn range(&self, axis: usize, lo: f64, hi: f64) -> (usize, usize) {
        let n = self.cells[axis].max(1);
        let clamp = |t: f64| if !(t > 0.0) { 0 } else { (t as usize).min(n - 1) };
        (clamp(((lo - self.origin[axis]) / self.spacing).floor() - 1.0), clamp(((hi - self.origin[axis]) / self.spacing).floor() + 1.0))
    }
}

/// Whether a triangle and the box `centre ± half` overlap (touching counts).
pub fn overlaps(triangle: &[[f64; 3]; 3], centre: [f64; 3], half: [f64; 3]) -> bool {
    let v = [sub(triangle[0], centre), sub(triangle[1], centre), sub(triangle[2], centre)];
    // The box's face normals.
    for a in 0..3 {
        let (lo, hi) = (v[0][a].min(v[1][a]).min(v[2][a]), v[0][a].max(v[1][a]).max(v[2][a]));
        if lo > half[a] || hi < -half[a] {
            return false;
        }
    }
    // The triangle's normal.
    let edges = [sub(v[1], v[0]), sub(v[2], v[1]), sub(v[0], v[2])];
    let normal = cross(edges[0], edges[1]);
    let reach = half[0] * normal[0].abs() + half[1] * normal[1].abs() + half[2] * normal[2].abs();
    if dot(normal, v[0]).abs() > reach {
        return false;
    }
    // The nine cross products of a box axis and a triangle edge.
    for edge in edges {
        for a in 0..3 {
            let (b, c) = ((a + 1) % 3, (a + 2) % 3);
            let mut axis = [0.0; 3];
            axis[b] = -edge[c];
            axis[c] = edge[b];
            let p = [dot(axis, v[0]), dot(axis, v[1]), dot(axis, v[2])];
            let reach = half[b] * axis[b].abs() + half[c] * axis[c].abs();
            if p[0].min(p[1]).min(p[2]) > reach || p[0].max(p[1]).max(p[2]) < -reach {
                return false;
            }
        }
    }
    true
}

/// Where an edge of a clipped triangle comes from: 0, 1 or 2 for the triangle's own edge from
/// its first to its second corner, its second to its third, or its third to its first; from
/// `CUT` on, the cut by a face of the box (`CUT + 2 axis`, plus one for the upper face).
const CUT: u8 = 3;

/// The part of a triangle inside the box `lo`–`hi`: a convex polygon (empty when they do not
/// overlap), each corner with where the edge that leaves it comes from. A corner made by a cut
/// has the cut plane's coordinate exactly.
pub(crate) fn clip(triangle: &[[f64; 3]; 3], lo: [f64; 3], hi: [f64; 3]) -> Vec<([f64; 3], u8)> {
    let mut polygon: Vec<([f64; 3], u8)> = vec![(triangle[0], 0), (triangle[1], 1), (triangle[2], 2)];
    for a in 0..3 {
        for (side, (bound, below)) in [(lo[a], false), (hi[a], true)].into_iter().enumerate() {
            let keeps = |p: &[f64; 3]| if below { p[a] <= bound } else { p[a] >= bound };
            let mut kept = Vec::with_capacity(polygon.len() + 2);
            for (i, (p, origin)) in polygon.iter().enumerate() {
                let Some((q, _)) = polygon.get((i + 1) % polygon.len()) else { continue };
                let (p_in, q_in) = (keeps(p), keeps(q));
                if p_in {
                    kept.push((*p, *origin));
                }
                if p_in != q_in {
                    // The two ends lie on different sides, so their coordinates differ.
                    let s = (bound - p[a]) / (q[a] - p[a]);
                    let mut x = [p[0] + s * (q[0] - p[0]), p[1] + s * (q[1] - p[1]), p[2] + s * (q[2] - p[2])];
                    x[a] = bound;
                    // Leaving the box, the polygon goes on along the cut to where it comes back
                    // in; coming in, along the edge it was on.
                    kept.push((x, if p_in { CUT + 2 * a as u8 + side as u8 } else { *origin }));
                }
            }
            polygon = kept;
            if polygon.len() < 3 {
                return Vec::new();
            }
        }
    }
    polygon
}

/// A triangle of the surface inside one cell.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Piece {
    pub corners: [[f64; 3]; 3],
    /// The surface triangle it is a part of.
    pub triangle: u32,
}

/// The surface sorted into the grid's cells.
#[derive(Debug, Clone, Default)]
pub struct Sorted {
    /// For each cell, the surface triangles that touch its box, its boundary included (decided
    /// exactly, `reach.rs`): what the integration of the cell reads.
    pub touching: Vec<Vec<u32>>,
    /// For each cell, the pieces of the surface it owns.
    pub pieces: Vec<Vec<Piece>>,
    /// For each cell, whether the surface cuts it: whether a triangle reaches into it, or lies
    /// in one of its faces with the material on the cell's side (decided exactly,
    /// `reach.rs`). A cut cell's pieces can still be none: they are rounded, and one too
    /// small to have an area is left out.
    pub cut: Vec<bool>,
    /// The triangles that have an area and that no cell owns. Such a triangle lies in an outer
    /// plane of the grid with the material on the far side of it, so the surface is not the
    /// boundary of a body there: it is oriented inward, or two sides of the part closer
    /// together than [`SNAP`] of a cell were moved onto that one plane.
    pub unowned: Vec<u32>,
}

/// Sort triangles (already snapped to the grid, [`Grid::snap`]) into the grid's cells. Fails
/// when a coordinate is outside the domain of the exact predicates.
pub fn sort_surface(grid: &Grid, triangles: &[[[f64; 3]; 3]]) -> Result<Sorted> {
    let mut sorted =
        Sorted { touching: vec![Vec::new(); grid.len()], pieces: vec![Vec::new(); grid.len()], cut: vec![false; grid.len()], unowned: Vec::new() };
    for (t, triangle) in triangles.iter().enumerate() {
        let exact = Corners::new(triangle)?;
        let mut owned = false;
        let mut ranges = [(0usize, 0usize); 3];
        for a in 0..3 {
            let (lo, hi) = (triangle[0][a].min(triangle[1][a]).min(triangle[2][a]), triangle[0][a].max(triangle[1][a]).max(triangle[2][a]));
            ranges[a] = grid.range(a, lo, hi);
        }
        for k in ranges[2].0..=ranges[2].1 {
            for j in ranges[1].0..=ranges[1].1 {
                for i in ranges[0].0..=ranges[0].1 {
                    let ijk = [i, j, k];
                    let (lo, hi) = (grid.lo(ijk), grid.hi(ijk));
                    let cell = grid.index(ijk);
                    // The triangles a cell's integration reads are those that touch it, and
                    // whether the cell has a piece of one is a decision: both exact. A triangle
                    // that does not touch the cell has no piece in it.
                    if !touches(&exact, lo, hi)? {
                        continue;
                    }
                    if let Some(list) = sorted.touching.get_mut(cell) {
                        list.push(t as u32);
                    }
                    if !(reaches_into(&exact, lo, hi)? || owns_in_plane(&exact, lo, hi)?) {
                        continue;
                    }
                    owned = true;
                    if let Some(cut) = sorted.cut.get_mut(cell) {
                        *cut = true;
                    }
                    // The piece itself is a quantity: the clipped polygon, rounded, without the
                    // triangles of its fan that rounding leaves no area.
                    let polygon: Vec<[f64; 3]> = clip(triangle, lo, hi).into_iter().map(|(corner, _)| corner).collect();
                    let Some(pieces) = sorted.pieces.get_mut(cell) else { continue };
                    for pair in polygon.get(1..).unwrap_or_default().windows(2) {
                        let corners = [polygon[0], pair[0], pair[1]];
                        let area = cross(sub(corners[1], corners[0]), sub(corners[2], corners[0]));
                        if dot(area, area) > 0.0 {
                            pieces.push(Piece { corners, triangle: t as u32 });
                        }
                    }
                }
            }
        }
        if !owned && exact.has_area() {
            sorted.unowned.push(t as u32);
        }
    }
    Ok(sorted)
}

/// A quadrature point of a cell: natural coordinates in [−1, 1]³, its weight there (the weights
/// of a cell sum to 8) and whether it lies inside the part.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QuadPoint {
    pub xi: [f64; 3],
    pub weight: f64,
    pub inside: bool,
}

/// The surface as the quadrature of cut cells reads it, triangle by triangle.
#[derive(Debug, Clone, Copy)]
pub struct Triangles<'a> {
    /// The corners, snapped to the grid ([`Grid::snap`]).
    pub corners: &'a [[[f64; 3]; 3]],
    /// The outward unit normals.
    pub normals: &'a [[f64; 3]],
    /// The triangles across the edges from the first to the second corner, the second to the
    /// third and the third to the first ([`BoundarySurface::neighbors`]).
    pub across: &'a [[u32; 3]],
    /// Which of those edges are feature edges ([`feature_flags`]).
    pub feature: &'a [[bool; 3]],
}

/// For each triangle of a surface, which of its edges (from the first to the second corner, the
/// second to the third, the third to the first) are feature edges: the boundary of a B-rep face,
/// or a crease inside one.
pub fn feature_flags(surface: &BoundarySurface) -> Vec<[bool; 3]> {
    let features: BTreeSet<[u32; 2]> = surface.feature_edges().iter().map(|edge| edge.vertices).collect();
    surface.triangles().iter().map(|t| [0, 1, 2].map(|k| features.contains(&[t[k].min(t[(k + 1) % 3]), t[k].max(t[(k + 1) % 3])]))).collect()
}

/// The quadrature points of the cell at `lo` with size `h`, each handed to `visit`; their
/// number is returned. An octree of at most `depth` levels, refined where the surface of the
/// triangles `touching` (indices into the surface's) is curved, with a Gauss rule for each
/// direction of a leaf: `rules[0]` is the rule of a leaf the surface does not reach and of the
/// lines through one it does; `rules[1]` and `rules[2]` are the rules across the lines, along
/// the second and the third axis.
///
/// With the number comes whether the octree stopped at its depth in a leaf where the surface
/// is still curved: the integral of such a leaf is approximate, to what the depth resolves. It
/// tells of that limit alone. A leaf of flat faces is integrated exactly while its split
/// points are kept, and approximately where so many edges cross it that they are merged
/// ([`thin`]: more than [`MOST`] intervals an axis), which this does not tell.
#[allow(clippy::too_many_arguments)]
pub fn visit_cut_quadrature(
    lo: [f64; 3],
    h: f64,
    touching: &[u32],
    surface: &Triangles,
    solid: &Solid,
    rules: [&[(f64, f64)]; 3],
    depth: usize,
    max_points: usize,
    mut visit: impl FnMut(QuadPoint),
) -> Result<(usize, bool)> {
    let depth = depth.min(MAX_DEPTH);
    let triangles = surface.corners;
    let physical = |xi: [f64; 3]| [lo[0] + 0.5 * (xi[0] + 1.0) * h, lo[1] + 0.5 * (xi[1] + 1.0) * h, lo[2] + 0.5 * (xi[2] + 1.0) * h];
    let [rule, second_rule, third_rule] = rules;
    let per_leaf = rule.len() * rule.len() * rule.len();
    let mut count = 0usize;
    let mut stopped_curved = false;
    // Boxes still to do: the lowest corner in natural coordinates, the level and the triangles
    // that reach the parent. Children are pushed last to first, so they are done in order.
    let mut stack: Vec<([f64; 3], usize, Vec<u32>)> = vec![([-1.0; 3], 0, touching.to_vec())];
    while let Some((corner, level, candidates)) = stack.pop() {
        let size = 2.0 / (1u64 << level) as f64;
        let half = 0.5 * size;
        let centre = physical([corner[0] + half, corner[1] + half, corner[2] + half]);
        let reach = [0.5 * half * h * (1.0 + GROW); 3];
        let cut: Vec<u32> =
            candidates.into_iter().filter(|t| triangles.get(*t as usize).is_some_and(|triangle| overlaps(triangle, centre, reach))).collect();
        // At the deepest level the test only tells whether the octree stops short, once.
        if (level < depth || !stopped_curved) && curved(&cut, surface) {
            if level < depth {
                for child in (0..8usize).rev() {
                    let shift = |bit: usize| if (child >> bit) & 1 == 1 { half } else { 0.0 };
                    stack.push(([corner[0] + shift(0), corner[1] + shift(1), corner[2] + shift(2)], level + 1, cut.clone()));
                }
                continue;
            }
            stopped_curved = true;
        }
        let full = || Error::Limit(format!("a cut cell needs more than {max_points} quadrature points (lower the octree depth or the degree)"));
        if cut.is_empty() {
            // The surface does not reach the leaf: one side, the Gauss rule of the box.
            if count + per_leaf > max_points {
                return Err(full());
            }
            count += per_leaf;
            let inside = solid.contains(centre)?;
            for (gz, wz) in rule {
                for (gy, wy) in rule {
                    for (gx, wx) in rule {
                        let xi = [corner[0] + half * (gx + 1.0), corner[1] + half * (gy + 1.0), corner[2] + half * (gz + 1.0)];
                        visit(QuadPoint { xi, weight: wx * wy * wz * half * half * half, inside });
                    }
                }
            }
            continue;
        }
        // The lines run along the axis the leaf's triangles face most (by area).
        let mut facing = [0.0; 3];
        for t in &cut {
            let Some(triangle) = triangles.get(*t as usize) else { continue };
            let normal = cross(sub(triangle[1], triangle[0]), sub(triangle[2], triangle[0]));
            for a in 0..3 {
                facing[a] += normal[a].abs();
            }
        }
        let axis = if facing[0] >= facing[1] && facing[0] >= facing[2] {
            0
        } else if facing[1] >= facing[2] {
            1
        } else {
            2
        };
        let (b, c) = ((axis + 1) % 3, (axis + 2) % 3);
        // The leaf's box, and the edges of the triangles inside it, seen along the lines.
        let leaf_lo = physical(corner);
        let leaf_hi = physical([corner[0] + size, corner[1] + size, corner[2] + size]);
        let tiny = MERGE * (leaf_hi[axis] - leaf_lo[axis]);
        // The edges where the integral along a line is not smooth from line to line: a feature
        // edge, an edge where the surface turns back along the lines (its two triangles face
        // opposite ways along them), and the cut where the surface leaves the leaf through one
        // of the faces the lines end on.
        let facing = |normal: &[f64; 3]| {
            if normal[axis] > 0.0 {
                1
            } else if normal[axis] < 0.0 {
                -1
            } else {
                0
            }
        };
        let mut edges: Vec<[[f64; 2]; 2]> = Vec::new();
        for t in &cut {
            let index = *t as usize;
            let Some(triangle) = triangles.get(index) else { continue };
            let own = surface.normals.get(index).map_or(0, facing);
            let polygon = clip(triangle, leaf_lo, leaf_hi);
            for (i, (from, origin)) in polygon.iter().enumerate() {
                let Some((to, _)) = polygon.get((i + 1) % polygon.len()) else { continue };
                let splits = match *origin as usize {
                    edge @ 0..=2 => {
                        surface.feature.get(index).is_some_and(|flags| flags[edge])
                            || surface
                                .across
                                .get(index)
                                .and_then(|across| surface.normals.get(across[edge] as usize))
                                .is_none_or(|other| facing(other) != own)
                    }
                    cut => (cut - CUT as usize) / 2 == axis,
                };
                if splits {
                    edges.push([[from[b], from[c]], [to[b], to[c]]]);
                }
            }
        }
        // Across the lines, the integral along a line is smooth between the edges: split the
        // third axis at the edges' ends, then the second where an edge crosses.
        let mut third = vec![leaf_lo[c], leaf_hi[c]];
        third.extend(edges.iter().flatten().map(|end| end[1]).filter(|at| *at > leaf_lo[c] && *at < leaf_hi[c]));
        // And where two of the edges cross: the order in which a line across meets them changes
        // there.
        if edges.len() <= MOST_CROSSING {
            for (i, first) in edges.iter().enumerate() {
                for second in edges.iter().skip(i + 1) {
                    if let Some(at) = crossing(first, second).filter(|at| *at > leaf_lo[c] && *at < leaf_hi[c]) {
                        third.push(at);
                    }
                }
            }
        }
        thin(&mut third, tiny);
        let (mut second, mut first): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
        for span_c in third.windows(2) {
            for (gc, wc) in third_rule {
                let at_c = 0.5 * (span_c[0] + span_c[1]) + 0.5 * (span_c[1] - span_c[0]) * gc;
                let weight_c = wc * (span_c[1] - span_c[0]) / h;
                second.clear();
                second.extend([leaf_lo[b], leaf_hi[b]]);
                for [[b0, c0], [b1, c1]] in &edges {
                    if c0 != c1 && (at_c - c0) * (at_c - c1) <= 0.0 {
                        let at = b0 + (at_c - c0) / (c1 - c0) * (b1 - b0);
                        if at > leaf_lo[b] && at < leaf_hi[b] {
                            second.push(at);
                        }
                    }
                }
                thin(&mut second, tiny);
                for span_b in second.windows(2) {
                    for (gb, wb) in second_rule {
                        let at_b = 0.5 * (span_b[0] + span_b[1]) + 0.5 * (span_b[1] - span_b[0]) * gb;
                        let weight_b = wb * (span_b[1] - span_b[0]) / h;
                        // Along the line, split where it pierces a triangle.
                        first.clear();
                        first.extend([leaf_lo[axis], leaf_hi[axis]]);
                        for t in &cut {
                            if let Some(at) = triangles.get(*t as usize).and_then(|triangle| pierce(triangle, axis, at_b, at_c))
                                && at > leaf_lo[axis]
                                && at < leaf_hi[axis]
                            {
                                first.push(at);
                            }
                        }
                        tidy(&mut first, tiny);
                        // A line of s split points has s − 1 spans, each with the rule's points.
                        if count + first.len().saturating_sub(1) * rule.len() > max_points {
                            return Err(full());
                        }
                        let mut x = [0.0; 3];
                        x[b] = at_b;
                        x[c] = at_c;
                        for span in first.windows(2) {
                            x[axis] = 0.5 * (span[0] + span[1]);
                            let inside = solid.contains(x)?;
                            for (g, w) in rule {
                                let mut at = x;
                                at[axis] += 0.5 * (span[1] - span[0]) * g;
                                let xi = [2.0 * (at[0] - lo[0]) / h - 1.0, 2.0 * (at[1] - lo[1]) / h - 1.0, 2.0 * (at[2] - lo[2]) / h - 1.0];
                                visit(QuadPoint { xi, weight: weight_b * weight_c * w * (span[1] - span[0]) / h, inside });
                            }
                            count += rule.len();
                        }
                    }
                }
            }
        }
    }
    Ok((count, stopped_curved))
}

/// Leaves with more edges than this are not searched for crossing edges (the search is
/// quadratic): so many edges are the facets of a curved face seen edge-on, which [`thin`] merges.
const MOST_CROSSING: usize = 64;

/// Where two segments in the plane across the lines cross, strictly inside both: the second
/// coordinate of the point.
fn crossing(first: &[[f64; 2]; 2], second: &[[f64; 2]; 2]) -> Option<f64> {
    let [p, q] = *first;
    let [r, s] = *second;
    let (d, e) = ([q[0] - p[0], q[1] - p[1]], [s[0] - r[0], s[1] - r[1]]);
    let denominator = d[0] * e[1] - d[1] * e[0];
    if denominator == 0.0 || !denominator.is_finite() {
        return None;
    }
    let along_first = ((r[0] - p[0]) * e[1] - (r[1] - p[1]) * e[0]) / denominator;
    let along_second = ((r[0] - p[0]) * d[1] - (r[1] - p[1]) * d[0]) / denominator;
    (along_first > 0.0 && along_first < 1.0 && along_second > 0.0 && along_second < 1.0).then(|| p[1] + along_first * d[1])
}

/// Two triangles whose unit normals differ by less than this angle (its square, in radians)
/// across a smooth edge are one flat face to the octree.
const FLAT: f64 = 1e-12; // unit-factors: an angle squared

/// Whether the surface is curved where these triangles are: two of them that meet in an edge
/// that is not a feature edge face different ways. A leaf of flat faces only is not refined:
/// it is integrated exactly while its split points are kept ([`thin`] merges them beyond
/// [`MOST`] intervals an axis). This decides only where the octree refines.
fn curved(cut: &[u32], surface: &Triangles) -> bool {
    cut.iter().any(|t| {
        let index = *t as usize;
        let (Some(normal), Some(across), Some(feature)) = (surface.normals.get(index), surface.across.get(index), surface.feature.get(index)) else {
            return false;
        };
        (0..3).any(|edge| {
            !feature[edge]
                && surface.normals.get(across[edge] as usize).is_some_and(|other| {
                    let turn = cross(*normal, *other);
                    dot(turn, turn) > FLAT
                })
        })
    })
}

/// Split points closer than this fraction of the leaf are one.
const MERGE: f64 = 1e-12; // unit-factors: relative to the leaf

/// Sort the split points of an interval, whose two ends are among them, and drop every one
/// within `tiny` of the one before it or of the upper end: what is left are the ends of
/// intervals of positive length (a single point when the interval has none).
fn tidy(cuts: &mut Vec<f64>, tiny: f64) {
    cuts.sort_by(f64::total_cmp);
    let (Some(&lower), Some(&upper)) = (cuts.first(), cuts.last()) else { return };
    let mut kept = vec![lower];
    let mut last = lower;
    for &at in cuts.iter() {
        if at - last > tiny && upper - at > tiny {
            kept.push(at);
            last = at;
        }
    }
    if upper > lower {
        kept.push(upper);
    }
    *cuts = kept;
}

/// Intervals an axis of a leaf is split into across the lines, at most.
const MOST: usize = 16;

/// [`tidy`], then no more than [`MOST`] intervals: with more, split points closer than one
/// [`MOST`]-th of the interval are one. Few split points are kept as they are, so a thin wall or
/// a sliver is integrated exactly. Many of them are the facets of a curved face seen edge-on
/// (a hole along the lines, tessellated in triangles that tilt either way), whose band is as
/// narrow as the chordal tolerance; thinning them bounds the points of a leaf whatever the
/// tessellation's fineness, and what it costs falls with the leaf size.
fn thin(cuts: &mut Vec<f64>, tiny: f64) {
    tidy(cuts, tiny);
    if cuts.len() > MOST + 1
        && let (Some(&lower), Some(&upper)) = (cuts.first(), cuts.last())
    {
        tidy(cuts, (upper - lower) / MOST as f64);
    }
}

/// Lines through a triangle within this much of its edges, in barycentric coordinates, pierce
/// it: a line along an edge two triangles share must not slip between them by rounding. A
/// crossing found twice only makes a segment of no length.
const ON_EDGE: f64 = 1e-9; // unit-factors: barycentric, relative to the triangle

/// Where the line along `axis` through the other two coordinates `(ub, uc)` (those of the next
/// two axes in cyclic order) pierces a triangle: the coordinate along `axis`. `None` when the
/// line misses the triangle or runs in its plane.
fn pierce(triangle: &[[f64; 3]; 3], axis: usize, ub: f64, uc: f64) -> Option<f64> {
    let (b, c) = ((axis + 1) % 3, (axis + 2) % 3);
    let [p, q, r] = triangle;
    let (qb, qc, rb, rc) = (q[b] - p[b], q[c] - p[c], r[b] - p[b], r[c] - p[c]);
    let doubled = qb * rc - rb * qc;
    if doubled == 0.0 || !doubled.is_finite() {
        return None;
    }
    let (db, dc) = (ub - p[b], uc - p[c]);
    let at_q = (db * rc - rb * dc) / doubled;
    let at_r = (qb * dc - db * qc) / doubled;
    let at_p = 1.0 - at_q - at_r;
    (at_p >= -ON_EDGE && at_q >= -ON_EDGE && at_r >= -ON_EDGE).then(|| at_p * p[axis] + at_q * q[axis] + at_r * r[axis])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_grid_covers_its_box() {
        let grid = Grid::over([0.0, -1.0, 2.0], [1.0, 1.0, 2.5], 0.25, [0.0, 0.5, 0.25], 1000).unwrap();
        assert_eq!(grid.cells, [4, 9, 3]);
        assert_eq!(grid.origin, [0.0, -1.125, 1.9375]);
        assert_eq!(grid.coords(grid.index([3, 8, 2])), [3, 8, 2]);
        assert_eq!(grid.snap([0.25 + 1e-12, 0.3, 2.5]), [0.25, 0.3, 2.5]);
        assert!(matches!(Grid::over([0.0; 3], [1.0; 3], 0.001, [0.0; 3], 1000), Err(Error::Limit(_))));
        assert!(matches!(Grid::over([0.0; 3], [1.0; 3], f64::NAN, [0.0; 3], 1000), Err(Error::Invalid(_))));
        assert!(matches!(Grid::over([0.0; 3], [1.0; 3], 0.5, [1.0, 0.0, 0.0], 1000), Err(Error::Invalid(_))));
        assert!(matches!(Grid::over([1e20; 3], [1e20; 3], 1.0, [0.0; 3], 1000), Err(Error::Invalid(_))));
        // A grid of exactly as many cells as the limit allows.
        assert_eq!(Grid::over([0.0; 3], [1.0; 3], 1.0, [0.0; 3], 1).unwrap().cells, [1; 3]);
        assert_eq!(Grid::over([0.0; 3], [2.0, 2.0, 1.0], 1.0, [0.0; 3], 4).unwrap().cells, [2, 2, 1]);
        assert!(matches!(Grid::over([0.0; 3], [2.0, 2.0, 1.0], 1.0, [0.0; 3], 3), Err(Error::Limit(_))));
    }

    /// Cells whose planes would not stay apart as numbers are refused: far from the origin,
    /// where a plane and the next round onto each other, and below the smallest magnitude the
    /// exact tests read, where both would be zero to them. So is a count of cells no `usize`
    /// holds.
    #[test]
    fn cells_below_the_resolution_of_the_coordinates_are_refused() {
        // 2⁵², where neighbouring numbers are one apart: the planes of cells of 0.75 collapse.
        let far = 4_503_599_627_370_496.0;
        assert!(matches!(Grid::over([far; 3], [far + 3.0; 3], 0.75, [0.0; 3], 1000), Err(Error::Invalid(_))));
        let grid = Grid::over([far; 3], [far + 16.0; 3], 8.0, [0.0; 3], 1000).unwrap();
        assert!(grid.plane(0, 1) > grid.plane(0, 0) && grid.plane(0, 2) > grid.plane(0, 1));
        assert!(matches!(Grid::over([0.0; 3], [1e-37; 3], 1e-37, [0.0; 3], 1000), Err(Error::Invalid(_))));
        assert!(Grid::over([0.0; 3], [1e-30; 3], 1e-30, [0.0; 3], 1000).is_ok());
        // 2³² cells along two axes.
        let many = 4_294_967_296.0;
        assert!(matches!(Grid::over([0.0; 3], [many, many, 1.0], 1.0, [0.0; 3], usize::MAX), Err(Error::Limit(_))));
    }

    /// A point is held by the cells whose planes, as the grid has them, bound it. At 2⁵², where
    /// neighbouring numbers are one apart, plane 3 of cells of 4.5 is 14 above the origin, not
    /// 13.5: a point on it is at the position 3.11 and belongs to cell 2 as well as to cell 3.
    #[test]
    fn a_point_on_a_plane_is_held_by_both_of_its_cells_far_from_the_origin() {
        let far = 4_503_599_627_370_496.0;
        let grid = Grid::over([far; 3], [far + 18.0; 3], 4.5, [0.0; 3], 1000).unwrap();
        assert_eq!(grid.cells, [4; 3]);
        assert_eq!(grid.plane(0, 3), far + 14.0);
        assert_eq!(grid.holding(0, far + 14.0, 1e-6), [Some(3), Some(2), None]);
        assert_eq!(grid.holding(0, far + 12.0, 1e-6), [Some(2), None, None]);
        // Near the origin: a point within the margin of a plane, on it, inside a cell, at the
        // two ends of the grid and outside it.
        let grid = Grid::over([0.0; 3], [1.0; 3], 0.25, [0.0; 3], 1000).unwrap();
        assert_eq!(grid.holding(1, 0.5 - 1e-9, 1e-6), [Some(1), None, Some(2)]);
        assert_eq!(grid.holding(1, 0.5, 1e-6), [Some(2), Some(1), None]);
        assert_eq!(grid.holding(1, 0.6, 1e-6), [Some(2), None, None]);
        assert_eq!(grid.holding(1, -1e-9, 1e-6), [None, None, Some(0)]);
        assert_eq!(grid.holding(1, 1.0, 1e-6), [None, Some(3), None]);
        assert_eq!(grid.holding(1, 1.1, 1e-6), [None; 3]);
        assert_eq!(grid.holding(1, f64::NAN, 1e-6), [None; 3]);
    }

    /// The tetrahedron between the coordinate planes and the plane through `reach` on the axes,
    /// as a surface with outward triangles.
    fn corner(reach: [f64; 3]) -> BoundarySurface {
        let points = [[0.0; 3], [reach[0], 0.0, 0.0], [0.0, reach[1], 0.0], [0.0, 0.0, reach[2]]];
        let triangles = [[0, 3, 2], [0, 1, 3], [0, 2, 1], [1, 2, 3]];
        BoundarySurface::new(&points, &triangles, &[0, 1, 2, 3], &fieldcraft_mesh::surface::SurfaceOptions::default()).unwrap()
    }

    /// ∫ xᵃ yᵇ zᶜ over the part of a cell inside `surface`, by the cut-cell quadrature for
    /// degree `p` (or with the rule of p + 1 points in every direction), the points used and
    /// whether the octree stopped at its depth where the surface is curved.
    fn monomial(surface: &BoundarySurface, lo: [f64; 3], h: f64, p: usize, powers: [i32; 3], depth: usize, plain: bool) -> (f64, usize, bool) {
        let corners: Vec<[[f64; 3]; 3]> = surface.triangles().iter().map(|t| t.map(|v| surface.points()[v as usize])).collect();
        let normals: Vec<[f64; 3]> = corners
            .iter()
            .map(|t| {
                let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
                let length = dot(n, n).sqrt();
                n.map(|x| x / length)
            })
            .collect();
        let feature = feature_flags(surface);
        let triangles = Triangles { corners: &corners, normals: &normals, across: surface.neighbors(), feature: &feature };
        let solid = Solid::new(&corners).unwrap();
        let touching: Vec<u32> = (0..corners.len() as u32).collect();
        let rules = [crate::gauss::gauss_legendre(p + 1), crate::gauss::gauss_legendre(2 * p + 1), crate::gauss::gauss_legendre(3 * p + 2)];
        let rules = if plain { [&rules[0][..], &rules[0][..], &rules[0][..]] } else { [&rules[0][..], &rules[1][..], &rules[2][..]] };
        let mut sum = 0.0;
        let (count, stopped_curved) = visit_cut_quadrature(lo, h, &touching, &triangles, &solid, rules, depth, 10_000_000, |point| {
            if point.inside {
                let x = [0, 1, 2].map(|a| lo[a] + 0.5 * (point.xi[a] + 1.0) * h);
                sum += point.weight * 0.125 * h * h * h * x[0].powi(powers[0]) * x[1].powi(powers[1]) * x[2].powi(powers[2]);
            }
        })
        .unwrap();
        (sum, count, stopped_curved)
    }

    /// A cell cut by an inclined flat face: every monomial of degree 2p along each axis, which
    /// is what a product of two shape functions holds, is integrated exactly, with no octree.
    /// ∫ xᵃ yᵇ zᶜ over the tetrahedron is Xᵃ⁺¹ Yᵇ⁺¹ Zᶜ⁺¹ a! b! c! / (a + b + c + 3)!.
    #[test]
    fn a_cell_cut_by_an_inclined_flat_face_is_integrated_exactly() {
        let reach = [0.7, 0.6, 0.5];
        let surface = corner(reach);
        let (lo, h) = ([-0.1, -0.2, -0.15], 1.0);
        let factorial = |n: i32| (1..=n).map(f64::from).product::<f64>();
        for p in [1, 2, 3] {
            let top = 2 * p as i32;
            for powers in [[0, 0, 0], [top, 0, 0], [0, top, 1], [1, 2, top], [top, top, top], [top - 1, top, top - 1]] {
                let [a, b, c] = powers;
                let exact = reach[0].powi(a + 1) * reach[1].powi(b + 1) * reach[2].powi(c + 1) * factorial(a) * factorial(b) * factorial(c)
                    / factorial(a + b + c + 3);
                let (sum, count, stopped_curved) = monomial(&surface, lo, h, p, powers, 0, false);
                assert!((sum - exact).abs() < 1e-12 * exact, "degree {p}, powers {powers:?}: {sum} vs {exact}");
                // Flat faces: a deeper octree is not used, and none is missed at depth 0.
                assert!(!stopped_curved);
                assert_eq!(monomial(&surface, lo, h, p, powers, 3, false).1, count);
            }
            // The rule of p + 1 points across the lines gives the volume and no more.
            let (volume, ..) = monomial(&surface, lo, h, p, [0, 0, 0], 0, true);
            assert!((volume - reach[0] * reach[1] * reach[2] / 6.0).abs() < 1e-14);
            let exact = (reach[0] * reach[1] * reach[2]).powi(top + 1) * factorial(top).powi(3) / factorial(3 * top + 3);
            let (plain, ..) = monomial(&surface, lo, h, p, [top, top, top], 0, true);
            assert!((plain - exact).abs() > 1e-6 * exact, "degree {p}: the plain rule is not exact, {plain} vs {exact}");
        }
    }

    /// A curved face (a prism of many sides, its side one smooth face) refines the octree down
    /// to the depth limit, and the quadrature says that it stopped there.
    #[test]
    fn the_octree_refines_where_the_surface_is_curved() {
        const SIDES: usize = 48;
        let (radius, height) = (0.8, 0.5);
        let mut points = vec![[0.0, 0.0, 0.0], [0.0, 0.0, height]];
        for i in 0..SIDES {
            let angle = 2.0 * std::f64::consts::PI * i as f64 / SIDES as f64;
            points.push([radius * libm::cos(angle), radius * libm::sin(angle), 0.0]);
            points.push([radius * libm::cos(angle), radius * libm::sin(angle), height]);
        }
        let (mut triangles, mut tags) = (Vec::new(), Vec::new());
        for i in 0..SIDES as u32 {
            let (a, b) = (2 + 2 * i, 2 + 2 * ((i + 1) % SIDES as u32));
            triangles.extend([[0, b, a], [1, a + 1, b + 1], [a, b, b + 1], [a, b + 1, a + 1]]);
            tags.extend([0, 1, 2, 2]);
        }
        let surface = BoundarySurface::new(&points, &triangles, &tags, &fieldcraft_mesh::surface::SurfaceOptions::default()).unwrap();
        // The regular polygon's x² over its area: A (R² / 12)(2 + cos(2π/n)), A its area.
        let turn = 2.0 * std::f64::consts::PI / SIDES as f64;
        let area = 0.5 * SIDES as f64 * radius * radius * libm::sin(turn);
        let exact = height * area * radius * radius / 12.0 * (2.0 + libm::cos(turn));
        let (lo, h) = ([-1.0, -1.1, -0.2], 2.0);
        // The facets' edges are not split at, so the octree's answer is not the prism's own
        // integral to rounding, but it is far closer to it than the prism is to the cylinder
        // (whose area differs by a sixth of the facets' angle squared).
        let tessellation = turn * turn / 6.0;
        let mut points = 0usize;
        for depth in [0, 1, 2, 3, 4] {
            let (sum, count, stopped_curved) = monomial(&surface, lo, h, 2, [2, 0, 0], depth, false);
            assert!(stopped_curved, "depth {depth}: the surface is still curved in the leaves");
            let error = (sum - exact).abs() / exact;
            println!("depth {depth}: {count} points, error {error:.2e}");
            assert!(count > points, "depth {depth} refines: {count} points after {points}");
            assert!(error < 0.1 * tessellation, "depth {depth}: error {error:.2e}");
            points = count;
        }
    }

    #[test]
    fn triangle_box_overlap() {
        let (centre, half) = ([0.0; 3], [1.0; 3]);
        // Through the box, touching a face, beside it, and past a corner on a diagonal plane.
        assert!(overlaps(&[[-2.0, 0.0, 0.0], [2.0, 0.1, 0.0], [0.0, 2.0, 0.3]], centre, half));
        assert!(overlaps(&[[1.0, -0.5, -0.5], [1.0, 0.5, -0.5], [1.0, 0.0, 0.5]], centre, half));
        assert!(!overlaps(&[[1.1, -0.5, -0.5], [1.1, 0.5, -0.5], [1.1, 0.0, 0.5]], centre, half));
        assert!(!overlaps(&[[3.5, 0.0, 0.0], [0.0, 3.5, 0.0], [0.0, 0.0, 3.5]], centre, half));
        assert!(overlaps(&[[2.9, 0.0, 0.0], [0.0, 2.9, 0.0], [0.0, 0.0, 2.9]], centre, half));
    }

    #[test]
    fn pieces_keep_the_area_and_a_plane_between_cells_goes_to_one_of_them() {
        let grid = Grid::over([0.0; 3], [2.0, 2.0, 1.0], 1.0, [0.0; 3], 100).unwrap();
        let area = |pieces: &[Piece]| -> f64 {
            pieces.iter().map(|p| 0.5 * dot(cross(sub(p.corners[1], p.corners[0]), sub(p.corners[2], p.corners[0])), [1.0, 0.0, 0.0]).abs()).sum()
        };
        // A triangle in the plane x = 1 between cells, with its normal along +x: the material
        // is at lower x.
        let triangle = [[1.0, 0.0, 0.0], [1.0, 2.0, 0.0], [1.0, 0.0, 1.0]];
        let sorted = sort_surface(&grid, &[triangle]).unwrap();
        let owned: Vec<f64> = sorted.pieces.iter().map(|p| area(p)).collect();
        assert!((owned.iter().sum::<f64>() - 1.0).abs() < 1e-14, "{owned:?}");
        assert!(owned[grid.index([0, 0, 0])] > 0.0 && owned[grid.index([0, 1, 0])] > 0.0, "{owned:?}");
        assert_eq!(owned[grid.index([1, 0, 0])], 0.0);
        assert_eq!(owned[grid.index([1, 1, 0])], 0.0);
        assert!(!sorted.touching[grid.index([1, 0, 0])].is_empty(), "the other cell is still reached");
        assert_eq!(sorted.cut, [true, false, true, false], "the cells the triangle belongs to are cut");
        // Turned over, the other two cells own it.
        let turned = [triangle[0], triangle[2], triangle[1]];
        let turned = sort_surface(&grid, &[turned]).unwrap();
        let owned: Vec<f64> = turned.pieces.iter().map(|p| area(p)).collect();
        assert!((owned.iter().sum::<f64>() - 1.0).abs() < 1e-14, "{owned:?}");
        assert_eq!(owned[grid.index([0, 0, 0])], 0.0);
        assert_eq!(turned.cut, [false, true, false, true]);
    }
}
