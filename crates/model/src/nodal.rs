//! Consistent nodal loads: turning a force, moment or traction on a set into the nodal values a
//! deck or the solver applies, the same way for every consumer.
//!
//! A load over a surface is spread by the element shape functions: node `i` of a face takes
//! `∫ N_i dA` of a unit traction, integrated by Gauss quadrature on the face's own (possibly
//! curved, quadratic) geometry. The weights of a face sum to its area, so a total force split by
//! them keeps its total on any mesh of the same surface. Quadratic faces give the textbook
//! values (corner 0 and mid-side A/3 on a flat six-node triangle; corner −A/12 and mid-side A/3 on
//! a flat eight-node quadrilateral).

use std::collections::BTreeMap;

use crate::{ElementEdge, ElementFace, Error, Extent, Model, Result};

/// Shape functions and their derivatives at one point of a reference face.
struct Shape {
    n: Vec<f64>,
    dxi: Vec<f64>,
    deta: Vec<f64>,
}

/// Triangle: barycentric L0 = 1 − ξ − η, L1 = ξ, L2 = η.
fn triangle(nodes: usize, xi: f64, eta: f64) -> Shape {
    let l = [1.0 - xi - eta, xi, eta];
    let dl = [(-1.0, -1.0), (1.0, 0.0), (0.0, 1.0)];
    let mut s = Shape { n: Vec::with_capacity(nodes), dxi: Vec::with_capacity(nodes), deta: Vec::with_capacity(nodes) };
    if nodes == 3 {
        for (li, (dx, de)) in l.iter().zip(dl) {
            s.n.push(*li);
            s.dxi.push(dx);
            s.deta.push(de);
        }
        return s;
    }
    for (li, (dx, de)) in l.iter().zip(dl) {
        s.n.push(li * (2.0 * li - 1.0));
        s.dxi.push((4.0 * li - 1.0) * dx);
        s.deta.push((4.0 * li - 1.0) * de);
    }
    for (la, lb, (dxa, dea), (dxb, deb)) in [(l[0], l[1], dl[0], dl[1]), (l[1], l[2], dl[1], dl[2]), (l[2], l[0], dl[2], dl[0])] {
        s.n.push(4.0 * la * lb);
        s.dxi.push(4.0 * (dxa * lb + la * dxb));
        s.deta.push(4.0 * (dea * lb + la * deb));
    }
    s
}

/// Quadrilateral on [−1, 1]², corners (−1,−1), (1,−1), (1,1), (−1,1).
fn quadrilateral(nodes: usize, xi: f64, eta: f64) -> Shape {
    const CORNERS: [(f64, f64); 4] = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    let mut s = Shape { n: Vec::with_capacity(nodes), dxi: Vec::with_capacity(nodes), deta: Vec::with_capacity(nodes) };
    for (xi_i, eta_i) in CORNERS {
        let (a, b) = (1.0 + xi * xi_i, 1.0 + eta * eta_i);
        if nodes == 4 {
            s.n.push(a * b / 4.0);
            s.dxi.push(xi_i * b / 4.0);
            s.deta.push(eta_i * a / 4.0);
        } else {
            let c = xi * xi_i + eta * eta_i - 1.0;
            s.n.push(a * b * c / 4.0);
            s.dxi.push(xi_i * b * (2.0 * xi * xi_i + eta * eta_i) / 4.0);
            s.deta.push(eta_i * a * (xi * xi_i + 2.0 * eta * eta_i) / 4.0);
        }
    }
    if nodes == 8 {
        // Mid-sides of edges 1-2 (η = −1), 2-3 (ξ = 1), 3-4 (η = 1), 4-1 (ξ = −1).
        for (xi_i, eta_i) in [(0.0, -1.0), (1.0, 0.0), (0.0, 1.0), (-1.0, 0.0)] {
            if xi_i == 0.0 {
                s.n.push((1.0 - xi * xi) * (1.0 + eta * eta_i) / 2.0);
                s.dxi.push(-xi * (1.0 + eta * eta_i));
                s.deta.push(eta_i * (1.0 - xi * xi) / 2.0);
            } else {
                s.n.push((1.0 + xi * xi_i) * (1.0 - eta * eta) / 2.0);
                s.dxi.push(xi_i * (1.0 - eta * eta) / 2.0);
                s.deta.push(-eta * (1.0 + xi * xi_i));
            }
        }
    }
    s
}

/// Gauss points `(ξ, η, weight)`: a degree-4 six-point rule on the triangle (Dunavant 1985) and
/// 3 × 3 Gauss–Legendre on the quadrilateral; both integrate the quadratic faces' weights exactly
/// when the face is flat.
fn rule(corners: usize) -> Vec<(f64, f64, f64)> {
    if corners == 3 {
        let (a1, w1) = (0.445_948_490_915_965, 0.223_381_589_678_011 / 2.0);
        let (a2, w2) = (0.091_576_213_509_771, 0.109_951_743_655_322 / 2.0);
        let (b1, b2) = (1.0 - 2.0 * a1, 1.0 - 2.0 * a2);
        vec![(a1, a1, w1), (a1, b1, w1), (b1, a1, w1), (a2, a2, w2), (a2, b2, w2), (b2, a2, w2)]
    } else {
        let g = (0.6f64).sqrt();
        let pts = [(-g, 5.0 / 9.0), (0.0, 8.0 / 9.0), (g, 5.0 / 9.0)];
        pts.iter().flat_map(|&(x, wx)| pts.iter().map(move |&(y, wy)| (x, y, wx * wy))).collect()
    }
}

/// Visit the quadrature points of a face (node coordinates in the face's node order): the shape
/// function values and the weighted normal (∂x/∂ξ × ∂x/∂η) w, whose length is the point's share of
/// the area and whose direction is the face's right-hand normal. Every surface load (pressure,
/// traction, heat flux, convection) integrates with it, so they share one rule.
pub fn integrate_face(xyz: &[[f64; 3]], visit: impl FnMut(&[f64], [f64; 3])) -> Result<()> {
    let corners = check_face(xyz)?;
    visit_face(xyz, corners, &rule(corners), visit);
    Ok(())
}

/// The corners of a face with finite node coordinates `xyz`.
fn check_face(xyz: &[[f64; 3]]) -> Result<usize> {
    if xyz.iter().flatten().any(|c| !c.is_finite()) {
        return Err(Error::Invalid("face coordinates must be finite".into()));
    }
    match xyz.len() {
        3 | 6 => Ok(3),
        4 | 8 => Ok(4),
        n => Err(Error::Invalid(format!("a face has 3, 4, 6 or 8 nodes, not {n}"))),
    }
}

/// The shape functions of a face of `nodes` nodes and `corners` corners at (ξ, η).
fn shape_of(corners: usize, nodes: usize, xi: f64, eta: f64) -> Shape {
    if corners == 3 { triangle(nodes, xi, eta) } else { quadrilateral(nodes, xi, eta) }
}

/// Visit the points `(ξ, η, weight)` of a face ([`integrate_face`]).
fn visit_face(xyz: &[[f64; 3]], corners: usize, points: &[(f64, f64, f64)], mut visit: impl FnMut(&[f64], [f64; 3])) {
    for &(xi, eta, w) in points {
        let s = shape_of(corners, xyz.len(), xi, eta);
        let mut tx = [0.0; 3];
        let mut te = [0.0; 3];
        for ((p, dx), de) in xyz.iter().zip(&s.dxi).zip(&s.deta) {
            for k in 0..3 {
                tx[k] += dx * p[k];
                te[k] += de * p[k];
            }
        }
        let c = [tx[1] * te[2] - tx[2] * te[1], tx[2] * te[0] - tx[0] * te[2], tx[0] * te[1] - tx[1] * te[0]];
        visit(&s.n, c.map(|v| v * w));
    }
}

/// How finely a face whose map is not affine is divided along each side before it is cut
/// ([`integrate_face_above`]); cells the cut may cross are refined from there. A choice: enough that a face curved
/// over 30° or a trapezium needs hardly any refining, few enough that the start costs little.
const CUT_DIVISIONS: usize = 8;

/// The accuracy asked of the cut: a cell it may cross is refined until the height differs from
/// its linear interpolant by no more than this fraction of the largest height on the face. The
/// load's intensity, zero on the cut, is then wrong by no more than that fraction of its largest
/// value, in a strip along the cut alone: a choice, and an error in the resultant well below 1 %, as the strip is
/// a part of the wet face (measured in the tests).
const CUT_ACCURACY: f64 = 1e-2;

/// Refining also stops where the height is linear to this fraction of its range over the face, however shallow
/// the wet part: a face that is dry but for a node or an edge exactly on the cut would be refined to the end for a load that is
/// not there. A strip this shallow carries, in either part of the load, at most the square root of its
/// share's cube of the load of the face under a depth of its own height: 3 · 10⁻⁸.
const CUT_FLOOR: f64 = 1e-5;

/// The most cells a face is refined into; past it the cut is taken as straight in the cells left. [`CUT_FLOOR`] stops
/// before that on every face of the tests; a distorted one that gets there has the accuracy of its last
/// cells, each a few hundredths of the face across, and is not refused.
const MAX_CUT_CELLS: usize = 16_384;

/// A height within this fraction of its range over the face counts as on the cut: what lies past
/// it is a strip whose load, growing with the square of its width, is below round-off.
const ON_THE_CUT: f64 = 1e-9; // unit-factors: relative to the range of the height

/// Two points of a face this fraction of its size apart are one: far above the round-off of coordinates, far below
/// what moves a cut.
const SAME_PLACE: f64 = 1e-9; // unit-factors: relative to the size of the face

/// [`integrate_face`] for a load that acts only where `height` (linear in the position) is
/// positive and grows from zero there, such as the pressure of a liquid below its surface. Such a
/// load has a kink across the face, which the face's rule, exact for polynomials, integrates
/// wrongly: a strip between the points and the edge carries nothing. A face that `height`
/// changes sign on is cut along the line where it is zero, and only its positive part is
/// integrated, in triangles with the degree-4 rule. On a face that is an affine image of the
/// reference (every flat triangle and every flat parallelogram with straight, evenly divided
/// sides) the line is straight in ξ and η, so a load linear in the position is integrated exactly
/// on linear and quadratic faces. Any other face is first divided into cells, those the line may
/// cross are refined until the height is linear in them to [`CUT_ACCURACY`], and the line is
/// taken as straight in each. How far the height may lie from its linear interpolant follows from
/// its second derivatives ([`cut_deviation`]). A face wholly on one side takes the ordinary rule.
pub fn integrate_face_above(xyz: &[[f64; 3]], height: impl Fn([f64; 3]) -> f64, visit: impl FnMut(&[f64], [f64; 3])) -> Result<()> {
    let corners = check_face(xyz)?;
    let at = |[xi, eta]: [f64; 2]| height(position(&shape_of(corners, xyz.len(), xi, eta).n, xyz));
    let heights: Vec<f64> = xyz.iter().map(|x| height(*x)).collect();
    // Of the whole face: how far the height may lie from the corners' interpolant, and its range
    // (a face without mid-side nodes stays between its corners).
    let whole = cut_deviation(&heights);
    let beyond = if xyz.len() == corners { 0.0 } else { whole };
    let vertices = || heights.iter().take(corners);
    let low = vertices().copied().fold(f64::INFINITY, f64::min) - beyond;
    let high = vertices().copied().fold(f64::NEG_INFINITY, f64::max) + beyond;
    let slack = ON_THE_CUT * (high - low);
    if low >= -slack || high <= slack {
        visit_face(xyz, corners, &rule(corners), visit);
        return Ok(());
    }
    let divisions = if is_affine(xyz, corners) { 1 } else { CUT_DIVISIONS };
    let mut deviation = whole / (divisions * divisions) as f64;
    let mut cells: Vec<_> = reference_triangles(corners, divisions).into_iter().map(|c| (c, c.map(at))).collect();
    let deepest = |cells: &[([[f64; 2]; 3], [f64; 3])], so_far: f64| cells.iter().flat_map(|(_, h)| h).fold(so_far, |m, v| m.max(*v));
    let mut depth = deepest(&cells, 0.0);
    let mut count = cells.len();
    let mut points = Vec::new();
    // Whether the refined cells reach either side at all: the bounds above may straddle the cut
    // where the face does not.
    let (mut above, mut below) = (false, false);
    while !cells.is_empty() {
        let fine = deviation <= (CUT_FLOOR * (high - low)).max(CUT_ACCURACY * depth);
        let mut finer = Vec::new();
        for (cell, h) in cells {
            let crossed = h.iter().any(|v| *v < deviation) && h.iter().any(|v| *v > -deviation);
            if crossed && !fine && count + 3 <= MAX_CUT_CELLS {
                count += 3;
                let mid = |i: usize, j: usize| [0, 1].map(|k| 0.5 * (cell[i][k] + cell[j][k]));
                let (ab, bc, ca) = (mid(0, 1), mid(1, 2), mid(2, 0));
                let (hab, hbc, hca) = (at(ab), at(bc), at(ca));
                finer.extend([
                    ([cell[0], ab, ca], [h[0], hab, hca]),
                    ([ab, cell[1], bc], [hab, h[1], hbc]),
                    ([ca, bc, cell[2]], [hca, hbc, h[2]]),
                    ([bc, ca, ab], [hbc, hca, hab]),
                ]);
            } else {
                above |= h.iter().any(|v| *v > 0.0);
                below |= h.iter().any(|v| *v < -slack);
                positive_part(&cell, &h, &mut points);
            }
        }
        depth = deepest(&finer, depth);
        // A quarter of it in triangles half the size.
        deviation /= 4.0;
        cells = finer;
    }
    if !(above && below) {
        points = rule(corners);
    }
    visit_face(xyz, corners, &points, visit);
    Ok(())
}

/// The shape functions of a face of `nodes` nodes (3, 4, 6 or 8) at (ξ, η): in [−1, 1]² on a
/// quadrilateral, the barycentric coordinates of the second and third corners on a triangle.
pub fn face_shape(nodes: usize, xi: f64, eta: f64) -> Result<Vec<f64>> {
    match nodes {
        3 | 6 => Ok(triangle(nodes, xi, eta).n),
        4 | 8 => Ok(quadrilateral(nodes, xi, eta).n),
        n => Err(Error::Invalid(format!("a face has 3, 4, 6 or 8 nodes, not {n}"))),
    }
}

/// How far a face's height, given at its nodes, may lie from its linear interpolant in the
/// triangles that halve the reference face (or the reference triangle itself): ½ R² max ‖∇²h‖,
/// with R the circumradius (S. Waldron, *The error in linear interpolation at the vertices of a
/// simplex*, SIAM J. Numer. Anal. 35(3):1191–1200, 1998), which is ¼ s² max ‖∇²h‖ for right
/// triangles with two sides s. The second derivatives are constant on a six-node face and linear
/// on the others, so the nodal values bound them.
fn cut_deviation(h: &[f64]) -> f64 {
    let hessian = |xx: f64, yy: f64, xy: f64| xx.abs().max(yy.abs()) + xy.abs();
    match *h {
        [a, b, c, ab, bc, ca] => hessian(4.0 * (a - 2.0 * ab + b), 4.0 * (a - 2.0 * ca + c), 4.0 * (a - ab - ca + bc)) / 4.0,
        // Sides of length 2: ¼ s² = 1.
        [a, b, c, d] => hessian(0.0, 0.0, (a - b + c - d) / 4.0),
        [a, b, c, d, ab, bc, cd, da] => {
            let (xx0, xx1) = (a - 2.0 * ab + b, d - 2.0 * cd + c);
            let (yy0, yy1) = (a - 2.0 * da + d, b - 2.0 * bc + c);
            let xy = (a - b + c - d).abs() / 4.0 + (xx1 - xx0).abs() / 2.0 + (yy1 - yy0).abs() / 2.0;
            hessian(xx0.abs().max(xx1.abs()), yy0.abs().max(yy1.abs()), xy)
        }
        _ => 0.0,
    }
}

/// Add the quadrature points `(ξ, η, weight)` of the part of a cell where the height, linear
/// between its values `h` at the corners, is positive: a triangle or a quadrilateral.
fn positive_part(cell: &[[f64; 2]; 3], h: &[f64; 3], points: &mut Vec<(f64, f64, f64)>) {
    let mut part: Vec<[f64; 2]> = Vec::with_capacity(4);
    for k in 0..3 {
        let (a, b, ha, hb) = (cell[k], cell[(k + 1) % 3], h[k], h[(k + 1) % 3]);
        if ha >= 0.0 {
            part.push(a);
        }
        if (ha > 0.0 && hb < 0.0) || (ha < 0.0 && hb > 0.0) {
            let s = ha / (ha - hb);
            part.push([a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1])]);
        }
    }
    for pair in part.windows(2).skip(1) {
        let (Some(&a), &[b, c]) = (part.first(), pair) else { continue };
        // Twice the triangle's area: the reference triangle's rule sums to one half.
        let double = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]);
        points.extend(rule(3).into_iter().map(|(r, s, w)| {
            let q = [0, 1].map(|k| a[k] + r * (b[k] - a[k]) + s * (c[k] - a[k]));
            (q[0], q[1], w * double)
        }));
    }
}

/// Σ Nᵢ xᵢ.
pub(crate) fn position(n: &[f64], xyz: &[[f64; 3]]) -> [f64; 3] {
    n.iter().zip(xyz).fold([0.0; 3], |s, (n, x)| [0, 1, 2].map(|k| s[k] + n * x[k]))
}

/// Whether the face is an affine image of the reference face, to round-off.
fn is_affine(xyz: &[[f64; 3]], corners: usize) -> bool {
    let Some(c) = xyz.get(..corners) else { return false };
    let size = c.iter().flat_map(|p| [0, 1, 2].map(|k| (p[k] - c[0][k]).abs())).fold(0.0, f64::max);
    let near = |a: [f64; 3], b: [f64; 3]| (0..3).all(|k| (a[k] - b[k]).abs() <= SAME_PLACE * size);
    let parallelogram = corners == 3 || near([0, 1, 2].map(|k| c[0][k] + c[2][k]), [0, 1, 2].map(|k| c[1][k] + c[3][k]));
    let mut middles = xyz.iter().skip(corners).enumerate();
    parallelogram && middles.all(|(i, m)| near(*m, [0, 1, 2].map(|k| 0.5 * (c[i][k] + c[(i + 1) % corners][k]))))
}

/// The reference face divided `n` times along each side, in counter-clockwise triangles.
fn reference_triangles(corners: usize, n: usize) -> Vec<[[f64; 2]; 3]> {
    let d = n as f64;
    let mut out = Vec::new();
    for j in 0..n {
        for i in 0..n {
            let at = |i: usize, j: usize| {
                let (x, y) = (i as f64 / d, j as f64 / d);
                if corners == 3 { [x, y] } else { [2.0 * x - 1.0, 2.0 * y - 1.0] }
            };
            let (a, b, c, e) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
            // The triangle's cells lie below its slanted side ξ + η = 1.
            if corners == 4 || i + j < n {
                out.push([a, b, e]);
            }
            if corners == 4 || i + j + 1 < n {
                out.push([b, c, e]);
            }
        }
    }
    out
}

/// A quadrature point of a reference face or edge: the shape function values, their
/// derivatives along the face's natural coordinates ξ and η (an edge has ξ only; its `deta` is
/// empty) and the weight.
#[derive(Debug, Clone, PartialEq)]
pub struct QuadraturePoint {
    pub n: Vec<f64>,
    pub dxi: Vec<f64>,
    pub deta: Vec<f64>,
    pub weight: f64,
}

/// The quadrature points of a face of `nodes` nodes (3, 4, 6 or 8), with the rule and shape
/// functions of [`integrate_face`]: what a load on the deformed face (follower pressure)
/// integrates with.
pub fn face_points(nodes: usize) -> Result<Vec<QuadraturePoint>> {
    let (corners, shape): (usize, fn(usize, f64, f64) -> Shape) = match nodes {
        3 | 6 => (3, triangle),
        4 | 8 => (4, quadrilateral),
        n => return Err(Error::Invalid(format!("a face has 3, 4, 6 or 8 nodes, not {n}"))),
    };
    Ok(rule(corners)
        .into_iter()
        .map(|(xi, eta, weight)| {
            let s = shape(nodes, xi, eta);
            QuadraturePoint { n: s.n, dxi: s.dxi, deta: s.deta, weight }
        })
        .collect())
}

/// The quadrature points of an element edge of `nodes` nodes (2 or 3), with the rule and shape
/// functions of [`edge_normal_weights`].
pub fn edge_points(nodes: usize) -> Result<Vec<QuadraturePoint>> {
    if !matches!(nodes, 2 | 3) {
        return Err(Error::Invalid(format!("an edge has 2 or 3 nodes, not {nodes}")));
    }
    let g = (0.6f64).sqrt();
    Ok([(-g, 5.0 / 9.0), (0.0, 8.0 / 9.0), (g, 5.0 / 9.0)]
        .into_iter()
        .map(|(s, weight)| {
            let (n, dn) = if nodes == 2 {
                (vec![(1.0 - s) / 2.0, (1.0 + s) / 2.0], vec![-0.5, 0.5])
            } else {
                (vec![s * (s - 1.0) / 2.0, s * (s + 1.0) / 2.0, 1.0 - s * s], vec![s - 0.5, s + 0.5, -2.0 * s])
            };
            QuadraturePoint { n, dxi: dn, deta: Vec::new(), weight }
        })
        .collect())
}

/// ∫ Nᵢ n dA for every node of a face: the consistent nodal forces of a unit pressure pulling
/// along the face's right-hand (outward, for solids) normal.
pub fn face_normal_weights(xyz: &[[f64; 3]]) -> Result<Vec<[f64; 3]>> {
    let mut out = vec![[0.0; 3]; xyz.len()];
    integrate_face(xyz, |n, nda| {
        for (o, ni) in out.iter_mut().zip(n) {
            for k in 0..3 {
                o[k] += ni * nda[k];
            }
        }
    })?;
    Ok(out)
}

/// Visit the 3-point Gauss–Legendre points of an element edge (its ends, then the mid-side node
/// of a quadratic edge): the shape function values, the position and the weighted tangent
/// (∂x/∂s) w, whose length is the point's share of the edge's length.
fn integrate_edge(xyz: &[[f64; 3]], mut visit: impl FnMut(&[f64], [f64; 3], [f64; 3])) -> Result<()> {
    if xyz.iter().flatten().any(|c| !c.is_finite()) {
        return Err(Error::Invalid("edge coordinates must be finite".into()));
    }
    if !matches!(xyz.len(), 2 | 3) {
        return Err(Error::Invalid(format!("an edge has 2 or 3 nodes, not {}", xyz.len())));
    }
    let g = (0.6f64).sqrt();
    for (s, w) in [(-g, 5.0 / 9.0), (0.0, 8.0 / 9.0), (g, 5.0 / 9.0)] {
        let (n, dn) = if xyz.len() == 2 {
            ([(1.0 - s) / 2.0, (1.0 + s) / 2.0, 0.0], [-0.5, 0.5, 0.0])
        } else {
            ([s * (s - 1.0) / 2.0, s * (s + 1.0) / 2.0, 1.0 - s * s], [s - 0.5, s + 0.5, -2.0 * s])
        };
        let (mut x, mut t) = ([0.0; 3], [0.0; 3]);
        for ((p, ni), di) in xyz.iter().zip(&n).zip(&dn) {
            for k in 0..3 {
                x[k] += ni * p[k];
                t[k] += di * p[k];
            }
        }
        visit(n.get(..xyz.len()).unwrap_or_default(), x, t.map(|v| v * w));
    }
    Ok(())
}

/// ∫ Nᵢ n e dL for every node of an element edge in the XY plane (node coordinates in the edge's
/// order), with n the normal to the right of the edge's direction (outward for an edge of a
/// counter-clockwise 2D element) and e the out-of-plane extent (thickness, or 2πr when
/// revolved): the consistent nodal forces of a unit pressure pulling outward.
pub fn edge_normal_weights(xyz: &[[f64; 3]], extent: Extent) -> Result<Vec<[f64; 3]>> {
    let mut out = vec![[0.0; 3]; xyz.len()];
    integrate_edge(xyz, |n, x, t| {
        let e = extent.at(x);
        for (o, ni) in out.iter_mut().zip(n) {
            o[0] += ni * t[1] * e;
            o[1] -= ni * t[0] * e;
        }
    })?;
    Ok(out)
}

/// Consistent nodal forces of a uniform pressure on an element edge in the XY plane (positive
/// pushes into a counter-clockwise element): `−p` times [`edge_normal_weights`].
pub fn edge_pressure(xyz: &[[f64; 3]], extent: Extent, magnitude: f64) -> Result<Vec<[f64; 3]>> {
    Ok(edge_normal_weights(xyz, extent)?.into_iter().map(|w| w.map(|c| -magnitude * c)).collect())
}

/// Consistent rigid fit of a surface (a set of element faces): area, centroid, consistent nodal
/// shares `∫ Nᵢ dA / A`, consistent nodal levers `∫ Nᵢ (x − c) dA`, inertia
/// `J = ∫ (|r|² I − r rᵀ) dA`, scatter `S = ∫ r rᵀ dA` (strictly positive semidefinite even on
/// quadratic faces whose corner shape-function integrals are negative), and which nodes of the set
/// the faces reach.
#[derive(Debug, Clone, PartialEq)]
pub struct SurfaceFit {
    pub area: f64,
    pub centroid: [f64; 3],
    pub share: Vec<f64>,
    pub lever: Vec<[f64; 3]>,
    pub inertia: [[f64; 3]; 3],
    pub scatter: [[f64; 3]; 3],
    pub reached: Vec<bool>,
}

/// Consistent two-pass surface fit over face patches `(node_indices_in_set, node_coordinates)` for
/// a set of `node_count` nodes: computes the centroid first so inertia and scatter are summed
/// about it without large-coordinate cancellation. Returns `Ok(None)` when total area is non-positive
/// or non-finite.
pub fn surface_fit(patches: &[(Vec<usize>, Vec<[f64; 3]>)], node_count: usize) -> Result<Option<SurfaceFit>> {
    let interpolate = |shape: &[f64], xs: &[[f64; 3]]| -> [f64; 3] {
        let mut x = [0.0; 3];
        for (nj, xj) in shape.iter().zip(xs) {
            for k in 0..3 {
                x[k] += nj * xj[k];
            }
        }
        x
    };
    // Pass 1: area, centroid, ∫ Nᵢ dA and ∫ Nᵢ x dA per set node.
    let mut area = 0.0;
    let mut first = [0.0; 3];
    let mut s = vec![0.0; node_count];
    let mut q = vec![[0.0; 3]; node_count];
    for (idx, xs) in patches {
        integrate_face(xs, |shape, nda| {
            let da = (nda[0] * nda[0] + nda[1] * nda[1] + nda[2] * nda[2]).sqrt();
            let xh = interpolate(shape, xs);
            area += da;
            for k in 0..3 {
                first[k] += xh[k] * da;
            }
            for (&i, &ni) in idx.iter().zip(shape.iter()) {
                if let Some(si) = s.get_mut(i) {
                    *si += ni * da;
                }
                if let Some(qi) = q.get_mut(i) {
                    for k in 0..3 {
                        qi[k] += ni * xh[k] * da;
                    }
                }
            }
        })?;
    }
    if !(area > 0.0 && area.is_finite()) {
        return Ok(None);
    }
    let centroid = first.map(|v| v / area);
    // Pass 2: inertia and scatter about the centroid, and which set nodes the faces reach.
    let mut inertia = [[0.0; 3]; 3];
    let mut scatter = [[0.0; 3]; 3];
    let mut reached = vec![false; node_count];
    for (idx, xs) in patches {
        integrate_face(xs, |shape, nda| {
            let da = (nda[0] * nda[0] + nda[1] * nda[1] + nda[2] * nda[2]).sqrt();
            let xh = interpolate(shape, xs);
            let r = [xh[0] - centroid[0], xh[1] - centroid[1], xh[2] - centroid[2]];
            let rr = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
            for a in 0..3 {
                for b in 0..3 {
                    inertia[a][b] += da * (if a == b { rr } else { 0.0 } - r[a] * r[b]);
                    scatter[a][b] += da * r[a] * r[b];
                }
            }
            for &i in idx {
                if let Some(seen) = reached.get_mut(i) {
                    *seen = true;
                }
            }
        })?;
    }
    let share = s.iter().map(|si| si / area).collect();
    let lever = q.iter().zip(&s).map(|(qi, si)| [0, 1, 2].map(|k| qi[k] - centroid[k] * si)).collect();
    Ok(Some(SurfaceFit { area, centroid, share, lever, inertia, scatter, reached }))
}

impl Model {
    /// The nodal weights `∫ N_i e dL` of a set of 2D element edges (e the out-of-plane extent of
    /// each element in `planar`), summed per node. Their sum is the area of the surface the
    /// edges stand for: length times thickness, or the surface of revolution.
    pub fn edge_weights(&self, edges: &[ElementEdge], planar: &BTreeMap<u32, Extent>) -> Result<BTreeMap<u32, f64>> {
        let mut out: BTreeMap<u32, f64> = BTreeMap::new();
        for &g in edges {
            let extent = planar.get(&g.element).copied().ok_or_else(|| Error::Invalid(format!("element {} is not a 2D element", g.element)))?;
            let labels = self.edge_nodes(g).ok_or_else(|| Error::NotFound(format!("element {} edge {}", g.element, g.edge)))?;
            let xyz: Vec<[f64; 3]> =
                labels.iter().map(|n| self.node(*n).map(|p| p.xyz).ok_or_else(|| Error::NotFound(format!("node {n}")))).collect::<Result<_>>()?;
            integrate_edge(&xyz, |n, x, t| {
                let dl = (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt() * extent.at(x);
                for (label, ni) in labels.iter().zip(n) {
                    *out.entry(*label).or_default() += ni * dl;
                }
            })
            .map_err(|e| match e {
                Error::Invalid(m) => Error::Invalid(format!("element {} edge {}: {m}", g.element, g.edge)),
                e => e,
            })?;
        }
        Ok(out)
    }

    /// The nodal weights `∫ N_i r e dL` of a set of 2D element edges of an axisymmetric model
    /// (r = x, e = 2πr), summed per node: the consistent nodal hoop forces of a hoop shear
    /// traction equal to the radius. Their sum weighted by the nodes' radii is the polar moment
    /// `∫ r² dA` of the surface the edges stand for.
    pub fn edge_torque_weights(&self, edges: &[ElementEdge], planar: &BTreeMap<u32, Extent>) -> Result<BTreeMap<u32, f64>> {
        let mut out: BTreeMap<u32, f64> = BTreeMap::new();
        for &g in edges {
            let extent = planar.get(&g.element).copied().ok_or_else(|| Error::Invalid(format!("element {} is not a 2D element", g.element)))?;
            let labels = self.edge_nodes(g).ok_or_else(|| Error::NotFound(format!("element {} edge {}", g.element, g.edge)))?;
            let xyz: Vec<[f64; 3]> =
                labels.iter().map(|n| self.node(*n).map(|p| p.xyz).ok_or_else(|| Error::NotFound(format!("node {n}")))).collect::<Result<_>>()?;
            integrate_edge(&xyz, |n, x, t| {
                let dl = (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt() * extent.at(x);
                for (label, ni) in labels.iter().zip(n) {
                    *out.entry(*label).or_default() += ni * x[0] * dl;
                }
            })
            .map_err(|e| match e {
                Error::Invalid(m) => Error::Invalid(format!("element {} edge {}: {m}", g.element, g.edge)),
                e => e,
            })?;
        }
        Ok(out)
    }

    /// The nodal weights `∫ N_i dA` of a set of element faces, summed per node. Their sum is the
    /// faces' area.
    pub fn surface_weights(&self, faces: &[ElementFace]) -> Result<BTreeMap<u32, f64>> {
        let mut out: BTreeMap<u32, f64> = BTreeMap::new();
        for &f in faces {
            let labels = self.face_nodes(f).ok_or_else(|| Error::NotFound(format!("element {} face {}", f.element, f.face)))?;
            let xyz: Vec<[f64; 3]> =
                labels.iter().map(|n| self.node(*n).map(|p| p.xyz).ok_or_else(|| Error::NotFound(format!("node {n}")))).collect::<Result<_>>()?;
            integrate_face(&xyz, |n, nda| {
                let da = (nda[0] * nda[0] + nda[1] * nda[1] + nda[2] * nda[2]).sqrt();
                for (label, ni) in labels.iter().zip(n) {
                    *out.entry(*label).or_default() += ni * da;
                }
            })
            .map_err(|e| match e {
                Error::Invalid(m) => Error::Invalid(format!("element {} face {}: {m}", f.element, f.face)),
                e => e,
            })?;
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ElementKind;
    use std::collections::BTreeMap;

    /// A flat 2 × 3 face of a hex8 or hex20 (face 1, z = 0), and its weights.
    fn face_weights(kind: ElementKind) -> Vec<f64> {
        let mut m = Model::default();
        let corners = [[0., 0., 0.], [2., 0., 0.], [2., 3., 0.], [0., 3., 0.], [0., 0., 1.], [2., 0., 1.], [2., 3., 1.], [0., 3., 1.]];
        let mut xyz = corners.to_vec();
        for e in kind.edges() {
            if let [a, b, _] = **e {
                xyz.push([0, 1, 2].map(|i| (corners[a][i] + corners[b][i]) / 2.0));
            }
        }
        for (i, p) in xyz.iter().enumerate() {
            m.set_node(i as u32 + 1, *p).unwrap();
        }
        m.set_element(1, kind, (1..=kind.node_count() as u32).collect()).unwrap();
        let w = m.surface_weights(&[ElementFace { element: 1, face: 1 }]).unwrap();
        m.face_nodes(ElementFace { element: 1, face: 1 }).unwrap().iter().map(|n| w[n]).collect()
    }

    #[test]
    fn weights_are_the_consistent_nodal_loads() {
        let close = |a: &[f64], b: &[f64]| a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-12);
        assert!(close(&face_weights(ElementKind::Hex8), &[1.5; 4]), "{:?}", face_weights(ElementKind::Hex8));
        let quad8 = face_weights(ElementKind::Hex20);
        assert!(close(&quad8, &[-0.5, -0.5, -0.5, -0.5, 2.0, 2.0, 2.0, 2.0]), "{quad8:?}");

        // Triangles: a tet4 and a tet10 face (face 1, the right triangle of legs 1 in z = 0).
        let mut m = Model::default();
        let p = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
        let mut xyz = p.to_vec();
        for e in ElementKind::Tet10.edges() {
            if let [a, b, _] = **e {
                xyz.push([0, 1, 2].map(|i| (p[a][i] + p[b][i]) / 2.0));
            }
        }
        for (i, q) in xyz.iter().enumerate() {
            m.set_node(i as u32 + 1, *q).unwrap();
        }
        m.set_element(1, ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
        m.set_element(2, ElementKind::Tet10, (1..=10).collect()).unwrap();
        let w = m.surface_weights(&[ElementFace { element: 1, face: 1 }]).unwrap();
        assert!(close(&w.values().copied().collect::<Vec<_>>(), &[1.0 / 6.0; 3]), "{w:?}");
        let w = m.surface_weights(&[ElementFace { element: 2, face: 1 }]).unwrap();
        let tri6: Vec<f64> = m.face_nodes(ElementFace { element: 2, face: 1 }).unwrap().iter().map(|n| w[n]).collect();
        assert!(close(&tri6, &[0.0, 0.0, 0.0, 1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0]), "{tri6:?}");
    }

    #[test]
    fn edge_weights_are_the_consistent_nodal_loads() {
        let close = |a: &[f64], b: &[f64]| a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-12);
        // A quad8 2 × 1 in the XY plane: edge 1 (y = 0, x from 0 to 2) of thickness 3 shares
        // its area 6 as 1/6, 1/6, 2/3; revolved about Y it shares the annulus π(2² − 0) = 4π
        // as ∫ N 2π x dx.
        let mut m = Model::default();
        let p = [[0., 0., 0.], [2., 0., 0.], [2., 1., 0.], [0., 1., 0.], [1., 0., 0.], [2., 0.5, 0.], [1., 1., 0.], [0., 0.5, 0.]];
        for (i, q) in p.iter().enumerate() {
            m.set_node(i as u32 + 1, *q).unwrap();
        }
        m.set_element(1, ElementKind::Quad8, (1..=8).collect()).unwrap();
        let edge = [ElementEdge { element: 1, edge: 1 }];
        let w = m.edge_weights(&edge, &BTreeMap::from([(1, Extent::Thickness(3.0))])).unwrap();
        assert!(close(&[w[&1], w[&2], w[&5]], &[1.0, 1.0, 4.0]), "{w:?}");
        let w = m.edge_weights(&edge, &BTreeMap::from([(1, Extent::Revolved)])).unwrap();
        // ∫₀² N 2π x dx with N on [0, 2]: corner at 0 → 0, corner at 2 → 2π·2/3·... summed: 4π.
        let pi = std::f64::consts::PI;
        assert!(close(&[w[&1], w[&2], w[&5]], &[0.0, 4.0 * pi / 3.0, 8.0 * pi / 3.0]), "{w:?}");
        assert!(m.edge_weights(&edge, &BTreeMap::new()).is_err(), "not a 2D element");
        // The outward normal of a counter-clockwise element's bottom edge is −Y.
        let n = edge_normal_weights(&[p[0], p[1], p[4]], Extent::Thickness(1.0)).unwrap();
        assert!(close(&n.iter().map(|v| v[1]).collect::<Vec<_>>(), &[-1.0 / 3.0, -1.0 / 3.0, -4.0 / 3.0]) && n.iter().all(|v| v[0] == 0.0), "{n:?}");
        assert!(edge_normal_weights(&[p[0]], Extent::Revolved).is_err());
    }

    /// ∫ max(0, height) (1, y, z) dA over a face in the plane x = 0 by [`integrate_face_above`], and the
    /// sum of its nodal shares, which must be the first of them.
    fn above(xyz: &[[f64; 3]], height: impl Fn([f64; 3]) -> f64 + Copy) -> [f64; 3] {
        let (mut out, mut nodal) = ([0.0; 3], 0.0);
        integrate_face_above(xyz, height, |n, nda| {
            let x = position(n, xyz);
            let load = height(x).max(0.0) * nda.iter().map(|c| c * c).sum::<f64>().sqrt();
            out = [out[0] + load, out[1] + load * x[1], out[2] + load * x[2]];
            nodal += n.iter().map(|n| n * load).sum::<f64>();
        })
        .unwrap();
        assert!((nodal - out[0]).abs() < 1e-12 * out[0].abs().max(1e-12));
        out
    }

    /// The face with its mid-side nodes at the middles of its sides.
    fn with_middles(corners: &[[f64; 3]]) -> Vec<[f64; 3]> {
        let n = corners.len();
        let middles = (0..n).map(|i| [0, 1, 2].map(|k| 0.5 * (corners[i][k] + corners[(i + 1) % n][k])));
        corners.iter().copied().chain(middles).collect()
    }

    /// A load that starts at a line across the face, on every kind of face, against its integrals
    /// by hand: exact on flat triangles and parallelograms, linear and quadratic, with the line
    /// anywhere; close on a trapezium cut askew and on a quarter cylinder.
    #[test]
    fn a_load_that_starts_across_a_face_is_integrated_over_its_part() {
        let square = [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 1.0, 1.0], [0.0, 0.0, 1.0]];
        let triangle = [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let near = |a: [f64; 3], b: [f64; 3], tol: f64| (0..3).all(|k| (a[k] - b[k]).abs() <= tol * b[0]);
        for h in [1e-3f64, 0.05, 0.2, 0.5, 0.77, 0.99] {
            let up = |x: [f64; 3]| h - x[2];
            let on_square = [h * h / 2.0, h * h / 4.0, h * h * h / 6.0];
            // The triangle's width at z is 1 − z: ∫ (h − z)(1 − z), its half square, and with z.
            let on_triangle =
                [h * h / 2.0 - h.powi(3) / 6.0, 0.5 * (h * h / 2.0 - h.powi(3) / 3.0 + h.powi(4) / 12.0), h.powi(3) / 6.0 - h.powi(4) / 12.0];
            for (xyz, want) in [
                (square.to_vec(), on_square),
                (with_middles(&square), on_square),
                (triangle.to_vec(), on_triangle),
                (with_middles(&triangle), on_triangle),
            ] {
                assert!(near(above(&xyz, up), want, 1e-12), "{} nodes, h {h}: {:?} vs {want:?}", xyz.len(), above(&xyz, up));
                // Started from any corner, and seen from the other side.
                let c = xyz.len() / if xyz.len() > 4 { 2 } else { 1 };
                let turned: Vec<_> = xyz[1..c].iter().chain(&xyz[..1]).copied().collect();
                let back: Vec<_> = xyz[..c].iter().rev().copied().collect();
                for corners in [turned, back] {
                    let face = if xyz.len() > 4 { with_middles(&corners) } else { corners };
                    assert!(near(above(&face, up), want, 1e-12), "{} nodes, h {h}", xyz.len());
                }
            }
        }
        // Corners (0, 0), (1, 0), (2, 1), (0, 1) in (y, z), cut by y + z < 0.6 (a corner triangle).
        let trapezium = [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 2.0, 1.0], [0.0, 0.0, 1.0]];
        let c = 0.6f64;
        let want = [c.powi(3) / 6.0, c.powi(4) / 24.0, c.powi(4) / 24.0];
        for xyz in [trapezium.to_vec(), with_middles(&trapezium)] {
            let got = above(&xyz, |x| c - x[1] - x[2]);
            assert!(near(got, want, 1e-3), "{got:?} vs {want:?}");
        }
        // One quad8 over 30° of a unit cylinder about Y, the angle from the horizontal, wet up to
        // z = sin 20°: ∫ (sin 20° − sin θ) dθ from 0 to 20°, to the accuracy of the quadratic arc.
        let at = |deg: f64, y: f64| [deg.to_radians().cos(), y, deg.to_radians().sin()];
        let arc = [at(0.0, 0.0), at(30.0, 0.0), at(30.0, 1.0), at(0.0, 1.0), at(15.0, 0.0), at(30.0, 0.5), at(15.0, 1.0), at(0.0, 0.5)];
        let a = 20f64.to_radians();
        let want = a * a.sin() - (1.0 - a.cos());
        let got = above(&arc, |x| a.sin() - x[2])[0];
        assert!((got - want).abs() < 1e-3 * want, "{got} vs {want}");
        // A parabolic trough z = x², −1 ≤ x ≤ 1, wet to a small depth h: ∫ (h − x²) dx = 4/3 h^1.5
        // upwards, however narrow the wet strip is against the face.
        let trough = [
            [-1.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [-1.0, 1.0, 1.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.5, 1.0],
            [0.0, 1.0, 0.0],
            [-1.0, 0.5, 1.0],
        ];
        for h in [1e-4f64, 1e-3, 0.01, 0.1, 0.5] {
            let mut up = 0.0;
            integrate_face_above(&trough, |x| h - x[2], |n, nda| up += (h - position(n, &trough)[2]).max(0.0) * nda[2]).unwrap();
            let want = 4.0 / 3.0 * h.powf(1.5);
            assert!((up - want).abs() < 1e-2 * want, "h {h}: {up} vs {want}");
        }
        // Shallower still, refining stops at the floor: what is missed is nothing beside the
        // load of the whole face under a depth of its own height, 4/3. A trough that only touches the cut is
        // not refined to the end.
        for h in [1e-5f64, 1e-6, 1e-7, 3e-9, 1e-12] {
            let (mut up, mut points) = (0.0, 0);
            let visit = |n: &[f64], nda: [f64; 3]| {
                up += (h - position(n, &trough)[2]).max(0.0) * nda[2];
                points += 1;
            };
            integrate_face_above(&trough, |x| h - x[2], visit).unwrap();
            assert!((up - 4.0 / 3.0 * h.powf(1.5)).abs() < CUT_FLOOR.powf(1.5) * 4.0 / 3.0, "h {h}: {up}");
            assert!(points < MAX_CUT_CELLS, "h {h}: {points} points");
        }
        // A trapezium wholly wet though its height is not linear in ξ and η: the plain rule.
        let points = |cut: bool| {
            let mut out = Vec::new();
            let visit = |n: &[f64], nda: [f64; 3]| out.push((n.to_vec(), nda));
            if cut {
                integrate_face_above(&trapezium, |x| 0.1 + x[1], visit).unwrap()
            } else {
                integrate_face(&trapezium, visit).unwrap()
            }
            out
        };
        assert_eq!(points(true), points(false));
        // Wholly wet, though the bounds from the nodes cannot tell: the plain rule.
        let (mut cut, mut plain) = (Vec::new(), Vec::new());
        integrate_face_above(&trough, |x| 1.1 - x[2], |n, nda| cut.push((n.to_vec(), nda))).unwrap();
        integrate_face(&trough, |n, nda| plain.push((n.to_vec(), nda))).unwrap();
        assert_eq!(cut, plain);
        // The bound on the height's distance from its linear interpolant holds on every cell size.
        let bumpy = |x: f64, y: f64| 0.3 + x - 2.0 * y + 0.7 * x * x - 0.4 * x * y + 1.1 * y * y;
        let quad = |x: f64, y: f64| bumpy(x, y) + 0.6 * x * x * y - 0.9 * x * y * y;
        let tri6 = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5]].map(|[x, y]| bumpy(x, y));
        let quad8 = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0], [0.0, -1.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0]].map(|[x, y]| quad(x, y));
        for (corners, h, f) in [(3, &tri6[..], &bumpy as &dyn Fn(f64, f64) -> f64), (4, &quad8[..], &quad)] {
            for n in [1usize, 2, 8] {
                let bound = cut_deviation(h) / (n * n) as f64;
                let mut largest = 0.0f64;
                for [a, b, c] in reference_triangles(corners, n) {
                    for (r, s) in (0..=10).flat_map(|i| (0..=10 - i).map(move |j| (i as f64 / 10.0, j as f64 / 10.0))) {
                        let q = [0, 1].map(|k| a[k] + r * (b[k] - a[k]) + s * (c[k] - a[k]));
                        let linear = f(a[0], a[1]) * (1.0 - r - s) + f(b[0], b[1]) * r + f(c[0], c[1]) * s;
                        largest = largest.max((f(q[0], q[1]) - linear).abs());
                    }
                }
                assert!(largest <= bound && largest > 0.2 * bound, "{corners} corners, {n}: {largest} against {bound}");
            }
        }
        // Wholly above, wholly below and touching take the plain rule, bit for bit.
        for level in [2.0, 1.0, 0.0, -1.0] {
            let plain = |cut: bool| {
                let mut points = Vec::new();
                let visit = |n: &[f64], nda: [f64; 3]| points.push((n.to_vec(), nda));
                if cut {
                    integrate_face_above(&square, |x| level - x[2], visit).unwrap()
                } else {
                    integrate_face(&square, visit).unwrap()
                }
                points
            };
            assert_eq!(plain(true), plain(false));
        }
        assert!(
            integrate_face_above(&[[f64::NAN; 3]; 3], |x| x[2], |_, _| {}).is_err()
                && integrate_face_above(&[[0.0; 3]; 5], |x| x[2], |_, _| {}).is_err()
        );
    }
}
