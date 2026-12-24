//! Field transfer between non-matching meshes: the value of a nodal field of one mesh (the
//! source, such as a moulding or thermal analysis) at the nodes of another (the target, the
//! structural mesh), by consistent interpolation.
//!
//! Each target point is located in a source solid element, and the element's own shape
//! functions are evaluated there: u(p) = Σ Nᵢ(ξ(p)) uᵢ, with ξ(p) the natural coordinates of the
//! point. This is the consistent (pointwise) interpolation of A. de Boer, A. H. van Zuijlen,
//! H. Bijl, *Review of coupling methods for non-matching meshes*, Comput. Methods Appl. Mech.
//! Engrg. 196(8):1515–1525, 2007, §2.1: it reproduces every field the source's shape functions
//! reproduce, so a uniform field and a field linear in x, y, z transfer exactly (every
//! isoparametric element contains the complete linear polynomials), whatever the two meshes.
//!
//! The natural coordinates are found by Newton's method on x(ξ) = p, the inverse of the
//! isoparametric map x(ξ) = Σ Nᵢ(ξ) xᵢ (Zienkiewicz, Taylor & Zhu 2013, §6.5), started from the
//! reference element's centroid. A point inside no element (a node of a curved surface just
//! outside the faceted source, say) takes the value at the closest point of the closest
//! element found within a tolerance: Newton's ξ clamped to the reference element, which for the
//! small gaps between two meshes of one part is the nearest point of the element's surface.
//! Candidates come from a bucket grid of the element boxes ([`crate::contact::Grid`]), so each
//! point tries a handful of elements.

use fieldcraft_model::ElementKind;

use crate::contact::{Aabb, Grid, bounds};
use crate::dense::inverse3;
use crate::element::{ElementType, Family, element_type};
use crate::{Error, Result};

/// Newton iterations of the inverse map.
const MAX_NEWTON: usize = 30;

/// Newton stops when no natural coordinate moves by more than this.
pub const NEWTON_TOLERANCE: f64 = 1e-13;

/// Largest `Σ_a Σ_i |∂N_i/∂ξ_a|` over the reference domain of every solid element [`Locator`]
/// accepts:
/// - `hex8`: `1` per axis (`∑ (1 + η c_b)(1 + ζ c_c)/4 = 1`), `3` total.
/// - `wedge6`: `2 + 2 + 1 = 5` everywhere (`L_i ≥ 0, ∑ L_i = 1`).
/// - `tet4`: constant `2` per axis, `6` total.
/// - `tet10`: affine derivatives → convex on the reference simplex, attained at `(1,0,0), (0,1,0), (0,0,1)` (`28`).
/// - `hex20`: per axis, the 8 corners sum `|2 ξ c₀ + η c₁ + ζ c₂ − 1| (1 + η c₁)(1 + ζ c₂)/8 ≤ 5`,
///   the 4 along-axis midside nodes sum `2|ξ| ≤ 2`, and the remaining 8 midside nodes sum
///   `(1 − η²) + (1 − ζ²) ≤ 2`; at most `9` per axis and at most `27` total (`< 28`).
/// - `pyramid5`: in `u = ξ/(1−ζ), v = η/(1−ζ) ∈ [−1, 1]`, `∑ |∂corner_i/∂ξ| = 1`, `∂/∂η = 1`,
///   `∑ |∂corner_i/∂ζ| = ∑ (1 − c₀c₁ u v)/4 = 1`, plus `∂N₄/∂ζ = 1`: `4` identically everywhere.
/// - `pyramid13`: with `u = ξ/d, v = η/d ∈ [−1, 1]` and `d = 1 − ζ ∈ (0, 1]`, `N[4] = ζ(2ζ − 1)`
///   (`|∂N₄/∂ζ| = |4ζ − 1| ≤ 3`) and `N[0..4] = −corner_i (1 + c₀ ξ + c₁ η)`
///   (`∑ |∂N[0..4]/∂ζ| ≤ 3 − 2ζ`), giving `∑ |∂/∂ξ| ≤ 6 + |1 − 2ζ| ≤ 7`,
///   `∑ |∂/∂η| ≤ 7`, and `∑ |∂/∂ζ| ≤ (3 − 2ζ) + |4ζ − 1| + 4(1 − ζ) + 4 = 11 − 6ζ + |4ζ − 1| ≤ 12`,
///   or at most `26` total (`< 28`) all the way to the apex `ζ → 1`.
///
/// Together with [`NEWTON_TOLERANCE`], the mean-value theorem bounds the interpolation error from
/// Newton's inverse map by `MAX_SHAPE_GRADIENT * NEWTON_TOLERANCE` of the nodal field's magnitude.
pub const MAX_SHAPE_GRADIENT: f64 = 28.0;

/// How far outside the reference element (in natural coordinates) a point still counts as
/// inside: round-off on a face shared by two elements.
const INSIDE: f64 = 1e-10;

/// A gap below this fraction of the element's size is round-off, not a point outside.
const ROUND_OFF_GAP: f64 = 1e-9; // unit-factors: relative to the element's size

/// Most grid cells of a locator.
const MAX_CELLS: usize = 1 << 22;

/// A source mesh's solid elements, ready to locate points in.
#[derive(Debug, Clone)]
pub struct Locator {
    elements: Vec<(&'static ElementType, Vec<[f64; 3]>)>,
    grid: Grid,
    mean_size: f64,
}

/// Where a point lies in the source mesh.
#[derive(Debug, Clone, PartialEq)]
pub struct Hit {
    /// The element, by its index in the list the locator was made from.
    pub element: usize,
    /// The element's shape functions at the point (at the closest point of the element when the
    /// point is outside it): the weights of its nodal values, summing to one.
    pub weights: Vec<f64>,
    /// How far the point is from the element: zero inside it.
    pub distance: f64,
}

impl Locator {
    /// A locator over solid elements given by kind and node coordinates (in the model's node
    /// order). Only the solid kinds the kernels have are accepted (tet4, tet10, wedge6, pyramid5,
    /// pyramid13, hex8, hex20); a node count that does not match the kind, or a coordinate that is not
    /// finite, is refused.
    pub fn new(elements: Vec<(ElementKind, Vec<[f64; 3]>)>) -> Result<Locator> {
        let mut out = Vec::with_capacity(elements.len());
        let mut boxes: Vec<Aabb> = Vec::with_capacity(elements.len());
        let mut size = 0.0;
        for (i, (kind, xyz)) in elements.into_iter().enumerate() {
            let ty = element_type(kind)?;
            if !matches!(ty.family, Family::Tetrahedron | Family::Wedge | Family::Pyramid | Family::Hexahedron) {
                return Err(Error::NotSupported(format!("locating points in {} elements (solid elements only)", kind.name())));
            }
            if xyz.len() != ty.nodes {
                return Err(Error::Invalid(format!("source element {i}: {} nodes for a {}", xyz.len(), kind.name())));
            }
            if xyz.iter().flatten().any(|c| !c.is_finite()) {
                return Err(Error::Invalid(format!("source element {i}: a coordinate is not finite")));
            }
            let eb = crate::locate::bounds(kind, &xyz)?;
            let nb = bounds(&xyz, 0.0);
            size += (0..3).map(|k| nb[1][k] - nb[0][k]).fold(0.0, f64::max);
            boxes.push([eb.min, eb.max]);
            out.push((ty, xyz));
        }
        let mean_size = if out.is_empty() { 0.0 } else { size / out.len() as f64 };
        Ok(Locator { grid: Grid::new(&boxes, MAX_CELLS.min(8 * boxes.len().max(1))), elements: out, mean_size })
    }

    /// The number of elements.
    pub fn len(&self) -> usize {
        self.elements.len()
    }

    pub fn is_empty(&self) -> bool {
        self.elements.is_empty()
    }

    /// The mean size of the elements (the largest side of their boxes).
    pub fn mean_size(&self) -> f64 {
        self.mean_size
    }

    /// The element holding `p`, the first in element order when it is on a face they share;
    /// else the closest element within `tolerance` (a length, zero or more); `None` when there
    /// is none or `p` is not finite.
    pub fn locate(&self, p: [f64; 3], tolerance: f64) -> Option<Hit> {
        if p.iter().any(|c| !c.is_finite()) {
            return None;
        }
        let tolerance = if tolerance.is_finite() { tolerance.max(0.0) } else { 0.0 };
        let mut candidates = Vec::new();
        self.grid.candidates_in(&bounds(&[p], tolerance), &mut candidates);
        let mut best: Option<Hit> = None;
        for index in candidates {
            let i = index as usize;
            let Some((ty, xyz)) = self.elements.get(i) else { continue };
            let Some((xi, distance)) = natural(ty, xyz, p) else { continue };
            if distance > tolerance || best.as_ref().is_some_and(|b| b.distance <= distance) {
                continue;
            }
            let weights = (ty.shape)(xi).values().to_vec();
            best = Some(Hit { element: i, weights, distance });
            if distance == 0.0 {
                break;
            }
        }
        best
    }
}

/// The natural coordinates of `p` in an element (clamped to the reference element) and the
/// distance from `p` to the point they map to (zero when `p` is inside); `None` when the map
/// cannot be inverted there (a degenerate element).
pub fn natural(ty: &ElementType, xyz: &[[f64; 3]], p: [f64; 3]) -> Option<([f64; 3], f64)> {
    let position = |xi: [f64; 3]| -> ([f64; 3], crate::shape::Shape) {
        let s = (ty.shape)(xi);
        let mut x = [0.0; 3];
        for (n, c) in s.values().iter().zip(xyz) {
            for k in 0..3 {
                x[k] += n * c[k];
            }
        }
        (x, s)
    };
    let mut xi = centroid(ty.family);
    for _ in 0..MAX_NEWTON {
        let (x, s) = position(xi);
        // J[a][b] = ∂x_b/∂ξ_a; its inverse inv[b][a] = ∂ξ_a/∂x_b.
        let mut j = [[0.0; 3]; 3];
        for (d, c) in s.derivatives().iter().zip(xyz) {
            for a in 0..3 {
                for b in 0..3 {
                    j[a][b] += d[a] * c[b];
                }
            }
        }
        let (inv, _) = inverse3(&j)?;
        let r = [0, 1, 2].map(|k| p[k] - x[k]);
        let step = [0, 1, 2].map(|a| (0..3).map(|b| inv[b][a] * r[b]).sum::<f64>());
        if step.iter().any(|v| !v.is_finite()) {
            return None;
        }
        // A point far outside a curved element can send Newton away: keep ξ near the element.
        xi = [0, 1, 2].map(|a| (xi[a] + step[a]).clamp(-3.0, 3.0));
        if step.iter().all(|v| v.abs() < NEWTON_TOLERANCE) {
            break;
        }
    }
    let mut clamped = project(ty.family, xi);
    let outside = (0..3).map(|k| (clamped[k] - xi[k]).abs()).fold(0.0, f64::max);
    if outside > INSIDE {
        // An outside query projected purely in natural coordinates can miss the true closest
        // physical boundary point on a skewed or curved element; refine ‖x(ξ) − p‖² over the
        // reference polyhedron via active-set projected Gauss–Newton with strict decrease.
        let dist2 = |pt: [f64; 3]| (0..3).map(|k| (pt[k] - p[k]).powi(2)).sum::<f64>();
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let (mut x_cur, _) = position(clamped);
        let mut best_d2 = dist2(x_cur);
        let poly_faces = faces(ty.family);
        for _ in 0..MAX_NEWTON {
            let s = (ty.shape)(clamped);
            let mut j = [[0.0; 3]; 3];
            for (d, c) in s.derivatives().iter().zip(xyz) {
                for a in 0..3 {
                    for b in 0..3 {
                        j[a][b] += d[a] * c[b];
                    }
                }
            }
            let r = [0, 1, 2].map(|k| x_cur[k] - p[k]);
            let g = [0, 1, 2].map(|a| dot(j[a], r));
            let at_faces: Vec<[f64; 3]> = poly_faces.iter().filter(|&&(n, b)| dot(n, clamped) >= b - INSIDE).map(|&(n, _)| n).collect();
            // Exact projection of -g onto the feasible tangent cone {d : n·d ≤ 0 ∀ n ∈ at_faces}:
            // among all subsets S ⊆ at_faces whose orthogonal projection of -g is feasible, the
            // one with largest norm is the KKT optimal active set (drops faces with negative
            // multipliers even when face normals are non-orthogonal, e.g. sloping pyramid faces).
            let mut best_active: Vec<[f64; 3]> = Vec::new();
            let mut sd_dir = [0.0; 3];
            let mut best_norm2 = 0.0_f64;
            let n_at = at_faces.len().min(6);
            let mut subset: Vec<[f64; 3]> = Vec::with_capacity(n_at);
            for mask in 0usize..(1usize << n_at) {
                subset.clear();
                for (bit, &n) in at_faces.iter().take(n_at).enumerate() {
                    if (mask & (1 << bit)) != 0 {
                        subset.push(n);
                    }
                }
                let tangent = orthonormal_tangent(&subset);
                if tangent.is_empty() {
                    continue;
                }
                let mut d = [0.0; 3];
                for &t in &tangent {
                    let s = -dot(t, g);
                    for a in 0..3 {
                        d[a] += s * t[a];
                    }
                }
                let n2 = dot(d, d);
                if n2 <= best_norm2 {
                    continue;
                }
                let tol = INSIDE * n2.sqrt();
                if at_faces.iter().all(|&n| dot(n, d) <= tol) {
                    best_norm2 = n2;
                    sd_dir = d;
                    best_active.clone_from(&subset);
                }
            }
            if best_norm2 == 0.0 {
                break;
            }
            let mut active = best_active;
            let mut gn_dir = None;
            for _ in 0..3 {
                let tangent = orthonormal_tangent(&active);
                if tangent.is_empty() {
                    break;
                }
                gn_dir = gauss_newton_tangent(&tangent, &j, &r).filter(|&d| dot(d, g) < 0.0);
                if let Some(d) = gn_dir
                    && let Some(&n) = at_faces.iter().find(|&&n| dot(n, d) > 0.0 && !active.contains(&n))
                {
                    active.push(n);
                    continue;
                }
                break;
            }
            let jd = [0, 1, 2].map(|b| (0..3).map(|a| sd_dir[a] * j[a][b]).sum::<f64>());
            let denom = dot(jd, jd);
            let cauchy = (denom > 0.0).then(|| {
                let scale = dot(sd_dir, sd_dir) / denom;
                sd_dir.map(|v| v * scale)
            });
            let mut improved = false;
            'search: for dir in [gn_dir, cauchy].into_iter().flatten() {
                if !dir.iter().all(|v| v.is_finite()) {
                    continue;
                }
                let max_dir = dir.iter().map(|v| v.abs()).fold(0.0, f64::max);
                if max_dir <= NEWTON_TOLERANCE {
                    continue;
                }
                let mut alpha = 1.0;
                for _ in 0..MAX_NEWTON {
                    if alpha * max_dir <= NEWTON_TOLERANCE {
                        break;
                    }
                    let cand = project(ty.family, [0, 1, 2].map(|a| clamped[a] + alpha * dir[a]));
                    let (x_cand, _) = position(cand);
                    let d2 = dist2(x_cand);
                    if d2 < best_d2 {
                        let moved = (0..3).map(|a| (cand[a] - clamped[a]).abs()).fold(0.0, f64::max);
                        clamped = cand;
                        x_cur = x_cand;
                        best_d2 = d2;
                        improved = moved > NEWTON_TOLERANCE;
                        break 'search;
                    }
                    alpha *= 0.5;
                }
            }
            if !improved {
                break;
            }
        }
        return Some((clamped, best_d2.sqrt()));
    }
    let (x, _) = position(clamped);
    let gap = (0..3).map(|k| (x[k] - p[k]).powi(2)).sum::<f64>().sqrt();
    // Inside, unless Newton did not converge (then the clamped point says how far).
    let scale = bounds(xyz, 0.0);
    let size = (0..3).map(|k| scale[1][k] - scale[0][k]).fold(0.0, f64::max);
    Some((clamped, if gap <= ROUND_OFF_GAP * size { 0.0 } else { gap }))
}

/// The centroid of a family's reference element.
fn centroid(family: Family) -> [f64; 3] {
    match family {
        Family::Tetrahedron => [0.25; 3],
        Family::Wedge => [1.0 / 3.0, 1.0 / 3.0, 0.0],
        Family::Pyramid => [0.0, 0.0, 0.25],
        Family::Hexahedron => [0.0; 3],
        Family::Triangle => [1.0 / 3.0, 1.0 / 3.0, 0.0],
        Family::Quadrilateral => [0.0; 3],
    }
}

/// `xi` moved into a family's reference element: the closest point for the tetrahedron, the
/// wedge and the hexahedron; for the pyramid, ζ clamped and then ξ, η to that height's square.
fn project(family: Family, xi: [f64; 3]) -> [f64; 3] {
    let [a, b, c] = xi;
    match family {
        Family::Hexahedron | Family::Quadrilateral => xi.map(|v| v.clamp(-1.0, 1.0)),
        Family::Tetrahedron => simplex(&xi),
        Family::Wedge => {
            let t = simplex(&[a, b]);
            [t[0], t[1], c.clamp(-1.0, 1.0)]
        }
        Family::Triangle => {
            let t = simplex(&[a, b]);
            [t[0], t[1], 0.0]
        }
        Family::Pyramid => {
            let z = c.clamp(0.0, 1.0);
            let h = 1.0 - z;
            [a.clamp(-h, h), b.clamp(-h, h), z]
        }
    }
}

/// Half-space inequalities `n · ξ ≤ b` of a family's reference polyhedron.
fn faces(family: Family) -> &'static [([f64; 3], f64)] {
    match family {
        Family::Hexahedron | Family::Quadrilateral => &[
            ([-1.0, 0.0, 0.0], 1.0),
            ([1.0, 0.0, 0.0], 1.0),
            ([0.0, -1.0, 0.0], 1.0),
            ([0.0, 1.0, 0.0], 1.0),
            ([0.0, 0.0, -1.0], 1.0),
            ([0.0, 0.0, 1.0], 1.0),
        ],
        Family::Tetrahedron => &[([-1.0, 0.0, 0.0], 0.0), ([0.0, -1.0, 0.0], 0.0), ([0.0, 0.0, -1.0], 0.0), ([1.0, 1.0, 1.0], 1.0)],
        Family::Wedge => &[([-1.0, 0.0, 0.0], 0.0), ([0.0, -1.0, 0.0], 0.0), ([1.0, 1.0, 0.0], 1.0), ([0.0, 0.0, -1.0], 1.0), ([0.0, 0.0, 1.0], 1.0)],
        Family::Triangle => &[([-1.0, 0.0, 0.0], 0.0), ([0.0, -1.0, 0.0], 0.0), ([1.0, 1.0, 0.0], 1.0)],
        Family::Pyramid => {
            &[([0.0, 0.0, -1.0], 0.0), ([1.0, 0.0, 1.0], 1.0), ([-1.0, 0.0, 1.0], 1.0), ([0.0, 1.0, 1.0], 1.0), ([0.0, -1.0, 1.0], 1.0)]
        }
    }
}

/// Orthonormal basis of the tangent subspace orthogonal to all `active` constraint normals.
fn orthonormal_tangent(active: &[[f64; 3]]) -> Vec<[f64; 3]> {
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let mut normals: Vec<[f64; 3]> = Vec::new();
    for &n in active {
        let mut v = n;
        for &q in &normals {
            let c = dot(v, q);
            for k in 0..3 {
                v[k] -= c * q[k];
            }
        }
        let len = dot(v, v).sqrt();
        if len > INSIDE {
            normals.push(v.map(|x| x / len));
        }
    }
    let mut tangent = Vec::new();
    for e in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] {
        let mut v = e;
        for &q in normals.iter().chain(&tangent) {
            let c = dot(v, q);
            for k in 0..3 {
                v[k] -= c * q[k];
            }
        }
        let len = dot(v, v).sqrt();
        if len > INSIDE {
            tangent.push(v.map(|x| x / len));
        }
    }
    tangent
}

/// Exact reduced Gauss–Newton direction in the tangent subspace `tangent` without regularization;
/// returns `None` when the reduced normal matrix is singular.
fn gauss_newton_tangent(tangent: &[[f64; 3]], jac: &[[f64; 3]; 3], res: &[f64; 3]) -> Option<[f64; 3]> {
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let k = tangent.len();
    if k == 0 {
        return None;
    }
    let jt: Vec<[f64; 3]> = tangent.iter().map(|t| [0, 1, 2].map(|b| (0..3).map(|a| t[a] * jac[a][b]).sum::<f64>())).collect();
    let alpha = match k {
        1 => {
            let g00 = dot(jt[0], jt[0]);
            if g00 <= 0.0 {
                return None;
            }
            vec![-dot(jt[0], *res) / g00]
        }
        2 => {
            let (g00, g01, g11) = (dot(jt[0], jt[0]), dot(jt[0], jt[1]), dot(jt[1], jt[1]));
            let (b0, b1) = (-dot(jt[0], *res), -dot(jt[1], *res));
            let det = g00 * g11 - g01 * g01;
            if det == 0.0 {
                return None;
            }
            vec![(g11 * b0 - g01 * b1) / det, (g00 * b1 - g01 * b0) / det]
        }
        3 => {
            let mut g = [[0.0; 3]; 3];
            let mut b = [0.0; 3];
            for r in 0..3 {
                b[r] = -dot(jt[r], *res);
                for c in 0..3 {
                    g[r][c] = dot(jt[r], jt[c]);
                }
            }
            let (inv, _) = inverse3(&g)?;
            vec![0, 1, 2].into_iter().map(|r| (0..3).map(|c| inv[r][c] * b[c]).sum::<f64>()).collect()
        }
        _ => return None,
    };
    let mut dir = [0.0; 3];
    for (a, t) in alpha.iter().zip(tangent) {
        if !a.is_finite() {
            return None;
        }
        for c in 0..3 {
            dir[c] += a * t[c];
        }
    }
    Some(dir)
}

/// The closest point of the corner simplex {x ≥ 0, Σ x ≤ 1} (two or three coordinates) to `x`:
/// the positive part when its sum is at most one, else the projection onto the face Σ x = 1
/// (by the sorted threshold of Held, Wolfe & Crowder 1974).
fn simplex<const N: usize>(x: &[f64; N]) -> [f64; N] {
    let positive = x.map(|v| v.max(0.0));
    if positive.iter().sum::<f64>() <= 1.0 {
        return positive;
    }
    let mut sorted = *x;
    sorted.sort_by(|a, b| b.total_cmp(a));
    let mut sum = 0.0;
    let mut theta = 0.0;
    for (i, v) in sorted.iter().enumerate() {
        sum += v;
        let t = (sum - 1.0) / (i + 1) as f64;
        if v - t > 0.0 {
            theta = t;
        }
    }
    x.map(|v| (v - theta).max(0.0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::element::ELEMENT_TYPES;

    /// A structured mesh of the box [0, a] × [0, b] × [0, c] in `n` cells per side, of `kind`
    /// (hex8 or hex20 cells, each hex split into six tet4 or tet10, or into two wedge6), with
    /// the interior nodes moved by `wobble` so no face is planar.
    fn box_mesh(kind: ElementKind, n: [usize; 3], size: [f64; 3], wobble: f64) -> Vec<(ElementKind, Vec<[f64; 3]>)> {
        let at = |i: f64, j: f64, k: f64| -> [f64; 3] {
            let u = [i / n[0] as f64, j / n[1] as f64, k / n[2] as f64];
            let inner = u.iter().all(|v| *v > 1e-9 && *v < 1.0 - 1e-9);
            let w = if inner { wobble * (7.0 * u[0] + 3.0 * u[1]).sin() * (5.0 * u[2]).cos() } else { 0.0 };
            [size[0] * u[0] + w, size[1] * u[1] - 0.5 * w, size[2] * u[2] + 0.3 * w]
        };
        let mut out = Vec::new();
        for i in 0..n[0] {
            for j in 0..n[1] {
                for k in 0..n[2] {
                    let (i, j, k) = (i as f64, j as f64, k as f64);
                    let c = [
                        at(i, j, k),
                        at(i + 1.0, j, k),
                        at(i + 1.0, j + 1.0, k),
                        at(i, j + 1.0, k),
                        at(i, j, k + 1.0),
                        at(i + 1.0, j, k + 1.0),
                        at(i + 1.0, j + 1.0, k + 1.0),
                        at(i, j + 1.0, k + 1.0),
                    ];
                    // Straight-sided mid-side nodes (the mean of the ends).
                    let mid = |a: usize, b: usize| [0, 1, 2].map(|q| 0.5 * (c[a][q] + c[b][q]));
                    match kind {
                        ElementKind::Hex8 => out.push((kind, c.to_vec())),
                        ElementKind::Hex20 => {
                            let edges = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)];
                            let mut x = c.to_vec();
                            x.extend(edges.iter().map(|(a, b)| mid(*a, *b)));
                            out.push((kind, x));
                        }
                        ElementKind::Wedge6 => {
                            out.push((kind, vec![c[0], c[1], c[2], c[4], c[5], c[6]]));
                            out.push((kind, vec![c[0], c[2], c[3], c[4], c[6], c[7]]));
                        }
                        ElementKind::Tet4 | ElementKind::Tet10 => {
                            // Six tetrahedra around the diagonal 0–6, positively oriented.
                            for (a, b) in [(1, 2), (2, 3), (3, 7), (7, 4), (4, 5), (5, 1)] {
                                let corners = [c[0], c[a], c[b], c[6]];
                                let mut x = corners.to_vec();
                                if kind == ElementKind::Tet10 {
                                    for (p, q) in [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)] {
                                        x.push([0, 1, 2].map(|r| 0.5 * (corners[p][r] + corners[q][r])));
                                    }
                                }
                                out.push((kind, x));
                            }
                        }
                        _ => {}
                    }
                }
            }
        }
        out
    }

    fn linear(p: [f64; 3]) -> f64 {
        3.0 - 2.0 * p[0] + 0.7 * p[1] + 5.5 * p[2]
    }

    #[test]
    fn the_box_meshes_are_valid() {
        for kind in [ElementKind::Tet4, ElementKind::Tet10, ElementKind::Wedge6, ElementKind::Hex8, ElementKind::Hex20] {
            for (k, xyz) in box_mesh(kind, [3, 2, 2], [1.0, 0.8, 0.6], 0.03) {
                let v = crate::element::Solid::new(k, &xyz, crate::element::Formulation::Full).unwrap().volume().unwrap();
                assert!(v > 0.0, "{kind:?}: {v}");
            }
        }
    }

    /// Consistent interpolation is exact for uniform and linear fields between two different
    /// meshes of one box, of every solid kind, with distorted interiors.
    #[test]
    fn uniform_and_linear_fields_transfer_exactly_between_non_matching_meshes() {
        let target = box_mesh(ElementKind::Hex20, [5, 3, 4], [1.0, 0.8, 0.6], 0.02);
        let points: Vec<[f64; 3]> = target.iter().flat_map(|(_, x)| x.clone()).collect();
        for kind in [ElementKind::Tet4, ElementKind::Tet10, ElementKind::Wedge6, ElementKind::Hex8, ElementKind::Hex20] {
            let source = box_mesh(kind, [3, 2, 2], [1.0, 0.8, 0.6], 0.03);
            let locator = Locator::new(source.clone()).unwrap();
            for p in &points {
                let hit = locator.locate(*p, 1e-9).unwrap_or_else(|| panic!("{kind:?}: {p:?} not found"));
                assert_eq!(hit.distance, 0.0, "{kind:?}: {p:?}");
                let xyz = &source[hit.element].1;
                let uniform: f64 = hit.weights.iter().map(|w| w * 42.0).sum();
                let value: f64 = hit.weights.iter().zip(xyz).map(|(w, x)| w * linear(*x)).sum();
                assert!((uniform - 42.0).abs() < 1e-12, "{kind:?}: {uniform}");
                assert!((value - linear(*p)).abs() < 1e-11, "{kind:?} at {p:?}: {value} vs {}", linear(*p));
            }
        }
    }

    #[test]
    fn a_point_just_outside_takes_the_closest_element_within_the_tolerance() {
        let locator = Locator::new(box_mesh(ElementKind::Hex8, [2, 2, 2], [1.0, 1.0, 1.0], 0.0)).unwrap();
        assert!((locator.mean_size() - 0.5).abs() < 1e-12);
        let p = [0.3, 0.4, 1.0 + 1e-3];
        assert!(locator.locate(p, 1e-4).is_none());
        let hit = locator.locate(p, 1e-2).unwrap();
        assert!((hit.distance - 1e-3).abs() < 1e-12, "{}", hit.distance);
        // The weights are those of the nearest surface point: a linear field there.
        let source = box_mesh(ElementKind::Hex8, [2, 2, 2], [1.0, 1.0, 1.0], 0.0);
        let value: f64 = hit.weights.iter().zip(&source[hit.element].1).map(|(w, x)| w * linear(*x)).sum();
        assert!((value - linear([0.3, 0.4, 1.0])).abs() < 1e-12);
        assert!(locator.locate([5.0, 5.0, 5.0], 0.1).is_none());
        assert!(locator.locate([f64::NAN, 0.0, 0.0], 1.0).is_none());
        assert!(locator.locate([0.5, 0.5, 0.5], f64::INFINITY).is_some());
    }

    #[test]
    fn a_pyramid_reproduces_a_linear_field() {
        let ty = ELEMENT_TYPES.iter().find(|t| t.kind == ElementKind::Pyramid5).unwrap();
        let xyz = vec![[0.0, 0.0, 0.0], [2.0, 0.1, 0.0], [2.1, 2.0, 0.1], [0.0, 1.9, 0.0], [1.0, 1.0, 1.5]];
        for p in [[1.0, 1.0, 0.5], [0.3, 0.3, 0.05], [1.0, 1.0, 1.4]] {
            let (xi, d) = natural(ty, &xyz, p).unwrap();
            assert_eq!(d, 0.0);
            let v: f64 = (ty.shape)(xi).values().iter().zip(&xyz).map(|(w, x)| w * linear(*x)).sum();
            assert!((v - linear(p)).abs() < 1e-10, "{p:?}: {v}");
        }
    }

    #[test]
    fn bad_sources_are_refused() {
        assert!(Locator::new(vec![(ElementKind::Hex8, vec![[0.0; 3]; 4])]).is_err());
        assert!(Locator::new(vec![(ElementKind::Quad4, vec![[0.0; 3]; 4])]).is_err());
        assert!(Locator::new(vec![(ElementKind::Tet4, vec![[f64::NAN; 3]; 4])]).is_err());
        let empty = Locator::new(Vec::new()).unwrap();
        assert!(empty.is_empty() && empty.locate([0.0; 3], 1.0).is_none());
        // A collapsed element is skipped, not a panic.
        let flat = Locator::new(vec![(ElementKind::Tet4, vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]])]).unwrap();
        assert!(flat.locate([0.2, 0.2, 0.0], 1.0).is_none());
    }

    #[test]
    fn the_simplex_projection_is_the_closest_point() {
        assert_eq!(simplex(&[0.2, 0.3, 0.1]), [0.2, 0.3, 0.1]);
        assert_eq!(simplex(&[-0.2, 0.3, 0.1]), [0.0, 0.3, 0.1]);
        let p = simplex(&[1.0, 1.0, 1.0]);
        assert!(p.iter().all(|v| (v - 1.0 / 3.0).abs() < 1e-15));
        assert_eq!(simplex(&[2.0, -1.0]), [1.0, 0.0]);
    }

    /// `MAX_SHAPE_GRADIENT` bounds `Σ_a Σ_i |∂N_i/∂ξ_a|` across a fine grid covering every solid
    /// element's reference domain (corners, edges, faces, interior, and near the pyramid apex).
    #[test]
    fn max_shape_gradient_bounds_every_solid_element() {
        let mut worst = 0.0_f64;
        for (kind, bound) in [
            (ElementKind::Hex8, 3.0),
            (ElementKind::Wedge6, 5.0),
            (ElementKind::Tet4, 6.0),
            (ElementKind::Tet10, 28.0),
            (ElementKind::Hex20, 27.0),
            (ElementKind::Pyramid5, 4.0),
            (ElementKind::Pyramid13, 26.0),
        ] {
            let ty = element_type(kind).unwrap();
            let mut samples = crate::Basis::of(kind).nodes().to_vec();
            samples.push(centroid(ty.family));
            let steps = 8usize;
            for i in 0..=steps {
                for j in 0..=steps {
                    for k in 0..=steps {
                        let (a, b, c) = (i as f64 / steps as f64, j as f64 / steps as f64, k as f64 / steps as f64);
                        let xi = match ty.family {
                            Family::Hexahedron => [2.0 * a - 1.0, 2.0 * b - 1.0, 2.0 * c - 1.0],
                            Family::Tetrahedron => [a, (1.0 - a) * b, (1.0 - a) * (1.0 - b) * c],
                            Family::Wedge => [a, (1.0 - a) * b, 2.0 * c - 1.0],
                            Family::Pyramid => {
                                let z = if k == steps { 0.9999 } else { c * 0.999 };
                                let h = 1.0 - z;
                                [(2.0 * a - 1.0) * h, (2.0 * b - 1.0) * h, z]
                            }
                            Family::Triangle | Family::Quadrilateral => continue,
                        };
                        samples.push(xi);
                    }
                }
            }
            for xi in samples {
                let xi = if matches!(ty.family, Family::Pyramid) && xi[2] >= 1.0 { [0.0, 0.0, 0.9999] } else { xi };
                let s = (ty.shape)(xi);
                let l1: f64 = s.derivatives().iter().flatten().map(|d| d.abs()).sum();
                assert!(l1 <= bound + 1e-12 && l1 <= MAX_SHAPE_GRADIENT + 1e-12, "{kind:?} at {xi:?}: {l1} > {bound}");
                worst = worst.max(l1);
            }
        }
        assert!((worst - MAX_SHAPE_GRADIENT).abs() < 1e-12, "worst {worst} vs {MAX_SHAPE_GRADIENT}");
    }

    #[test]
    fn outside_query_on_skewed_hex_tet_wedge_and_curved_hex20_finds_closest_physical_point() {
        let fine_boundary_distance = |ty: &ElementType, xyz: &[[f64; 3]], p: [f64; 3]| -> f64 {
            let n = 40usize;
            let mut best = f64::INFINITY;
            let mut eval = |xi: [f64; 3]| {
                let s = (ty.shape)(xi);
                let mut x = [0.0; 3];
                for (w, c) in s.values().iter().zip(xyz) {
                    for q in 0..3 {
                        x[q] += w * c[q];
                    }
                }
                best = best.min((0..3).map(|q| (x[q] - p[q]).powi(2)).sum::<f64>().sqrt());
            };
            match ty.family {
                Family::Hexahedron => {
                    for u in 0..=n {
                        for v in 0..=n {
                            let (a, b) = (2.0 * u as f64 / n as f64 - 1.0, 2.0 * v as f64 / n as f64 - 1.0);
                            for s in [-1.0, 1.0] {
                                eval([s, a, b]);
                                eval([a, s, b]);
                                eval([a, b, s]);
                            }
                        }
                    }
                }
                Family::Tetrahedron => {
                    for u in 0..=n {
                        for v in 0..=(n - u) {
                            let (a, b) = (u as f64 / n as f64, v as f64 / n as f64);
                            eval([0.0, a, b]);
                            eval([a, 0.0, b]);
                            eval([a, b, 0.0]);
                            eval([a, b, 1.0 - a - b]);
                        }
                    }
                }
                Family::Wedge => {
                    for u in 0..=n {
                        let c = 2.0 * u as f64 / n as f64 - 1.0;
                        for v in 0..=n {
                            let t = v as f64 / n as f64;
                            eval([t, 0.0, c]);
                            eval([0.0, t, c]);
                            eval([t, 1.0 - t, c]);
                        }
                    }
                    for u in 0..=n {
                        for v in 0..=(n - u) {
                            let (a, b) = (u as f64 / n as f64, v as f64 / n as f64);
                            eval([a, b, -1.0]);
                            eval([a, b, 1.0]);
                        }
                    }
                }
                Family::Pyramid | Family::Triangle | Family::Quadrilateral => {}
            }
            best
        };

        // 1. Exact review example: affine hex x = a + b, y = b, z = c for a,b,c in [0, 1];
        // p = (1.1, 1.2, 0.5) has closest boundary point (1.1, 1.0, 0.5) at distance 0.2.
        let affine_hex = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [2.0, 1.0, 1.0],
            [1.0, 1.0, 1.0],
        ];
        let hit_affine = Locator::new(vec![(ElementKind::Hex8, affine_hex.clone())]).unwrap().locate([1.1, 1.2, 0.5], 0.21).unwrap();
        assert!((hit_affine.distance - 0.2).abs() < 1e-12, "affine distance {}", hit_affine.distance);
        let interp_x: f64 = hit_affine.weights.iter().zip(&affine_hex).map(|(w, c)| w * c[0]).sum();
        assert!((interp_x - 1.1).abs() < 1e-12, "interp x {interp_x}");

        // 2. Sheared hex8, skewed tet4, skewed wedge6, and curved-face hex20 vs fine boundary search.
        let skewed_hex = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 1.0],
            [2.0, 0.0, 1.0],
            [2.0, 1.0, 1.0],
            [1.0, 1.0, 1.0],
        ];
        let skewed_tet = vec![[0.0, 0.0, 0.0], [1.0, 0.3, 0.0], [0.2, 1.0, 0.0], [0.5, 0.4, 1.0]];
        let skewed_wedge = vec![[0.0, 0.0, 0.0], [1.0, 0.2, 0.0], [0.3, 1.0, 0.0], [0.6, 0.0, 1.0], [1.6, 0.2, 1.0], [0.9, 1.0, 1.0]];
        let c8 =
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]];
        let mut curved_hex20 = c8.to_vec();
        for (a, b) in [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)] {
            let mut m = [0, 1, 2].map(|q| 0.5 * (c8[a][q] + c8[b][q]));
            if a >= 4 && b >= 4 {
                m[2] += 0.15;
            }
            curved_hex20.push(m);
        }

        for (kind, xyz, p, exact_tol) in [
            (ElementKind::Hex8, skewed_hex, [0.5, 0.5, 0.7], Some((0.02_f64).sqrt())),
            (ElementKind::Tet4, skewed_tet, [0.7, 0.7, 0.6], None),
            (ElementKind::Wedge6, skewed_wedge, [0.9, 0.8, 0.5], None),
            (ElementKind::Hex20, curved_hex20, [0.45, 0.35, 1.35], None),
        ] {
            let ty = element_type(kind).unwrap();
            let hit = Locator::new(vec![(kind, xyz.clone())]).unwrap().locate(p, 1.0).unwrap();
            let grid_min = fine_boundary_distance(ty, &xyz, p);
            assert!(hit.distance <= grid_min + 1e-9, "{kind:?}: solver {} > grid {grid_min}", hit.distance);
            if let Some(exact) = exact_tol {
                assert!((hit.distance - exact).abs() < 1e-12, "{kind:?}: {} vs {exact}", hit.distance);
            }
        }

        // 3. Conservative curved-element bounds: the curved hex20 above has midside nodes at
        // z = 1.15 while its top-face centre bulges to (0.5, 0.5, 1.3). With a second distant
        // cube so the bucket grid puts z = 1.3 in a different cell than z <= 1.15, the curved
        // element must still be indexed and located on its boundary.
        let mut curved_hex20_for_grid = c8.to_vec();
        for (a, b) in [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)] {
            let mut m = [0, 1, 2].map(|q| 0.5 * (c8[a][q] + c8[b][q]));
            if a >= 4 && b >= 4 {
                m[2] += 0.15;
            }
            curved_hex20_for_grid.push(m);
        }
        let far_cube: Vec<[f64; 3]> = c8.iter().map(|p| [2.0 + 0.1 * p[0], 2.0 + 0.1 * p[1], 2.0 + 0.1 * p[2]]).collect();
        let grid_loc = Locator::new(vec![(ElementKind::Hex20, curved_hex20_for_grid), (ElementKind::Hex8, far_cube)]).unwrap();
        let top_hit = grid_loc.locate([0.5, 0.5, 1.3], 0.01).expect("curved hex20 top face must be found");
        assert_eq!(top_hit.element, 0);
        assert!(top_hit.distance <= 1e-9, "top face centre distance {}", top_hit.distance);

        // 4. Pyramid5 with non-orthogonal sloping faces: querying (2.25, 1.125, 0.5) starts on the
        // common edge where both sloping faces have dot(n, g) < 0, but releasing η + ζ = 1 drops
        // the distance from ~0.279508 to the true minimum 0.265165... at (2.0625, 0.9375, 0.5).
        let pyramid = vec![[-2.0, -1.0, 0.0], [4.0, -1.0, 0.0], [2.0, 1.0, 0.0], [-4.0, 1.0, 0.0], [2.0, 1.0, 1.0]];
        let pyr_hit = Locator::new(vec![(ElementKind::Pyramid5, pyramid.clone())]).unwrap().locate([2.25, 1.125, 0.5], 0.27).unwrap();
        let want_dist = ((2.25_f64 - 2.0625).powi(2) + (1.125_f64 - 0.9375).powi(2)).sqrt();
        assert!((pyr_hit.distance - want_dist).abs() < 1e-12, "pyramid5 closest distance {} vs {want_dist}", pyr_hit.distance);

        // 5. Conservative grid bounds must not inflate mean_size(): a straight unit pyramid13
        // has nodal box extent 1.0 even though its conservative rational-basis AABB is much wider.
        let p5 = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.5, 0.5, 1.0]];
        let mut pyr13 = p5.to_vec();
        for (a, b) in [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)] {
            pyr13.push([0, 1, 2].map(|q| 0.5 * (p5[a][q] + p5[b][q])));
        }
        let pyr13_loc = Locator::new(vec![(ElementKind::Pyramid13, pyr13)]).unwrap();
        assert!((pyr13_loc.mean_size() - 1.0).abs() < 1e-12, "pyramid13 mean_size inflated to {}", pyr13_loc.mean_size());
    }
}
