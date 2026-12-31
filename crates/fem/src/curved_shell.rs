//! Curved quadratic shells: the eight-node MITC8 quadrilateral and the six-node MITC6-a triangle,
//! with six degrees of freedom per node (three translations, three rotations), for small displacements and rotations.
//!
//! - **Geometry and kinematics.** A degenerated-continuum (Reissner–Mindlin) shell on the
//!   isoparametric surface through its nodes: x = Σ Nᵢ xᵢ + z Σ Nᵢ Dᵢ and u = Σ Nᵢ uᵢ +
//!   z Σ Nᵢ θᵢ × Dᵢ, with Dᵢ the element's own unit normal of that surface at node i (K.-J. Bathe,
//!   *Finite Element Procedures*, 2nd ed., 2014, §5.4.2). Elements that meet at a fold share the
//!   node's rotation, so they need no common director. The strains are linear in z: membrane
//!   ε_αβ = ½ (x,α · u,β + x,β · u,α), curvature κ_αβ = ½ (x,α · q,β + x,β · q,α + D,α · u,β +
//!   D,β · u,α) and transverse shear γ_α = x,α · q + D · u,α with q = Σ Nᵢ θᵢ × Dᵢ. The z² terms
//!   and the change of the surface's metric through the thickness are left out, which is right for
//!   shells thin against their radii of curvature. The assumed strains below are linear
//!   combinations of these at points, so a rigid motion strains nothing.
//! - **In-layer strains, quadrilateral** (K.-J. Bathe, E. N. Dvorkin, *A formulation of general shell elements—the
//!   use of mixed interpolation of tensorial components*, IJNME 22(3):697–722, 1986, eqs. 11–18;
//!   restated in E. N. Dvorkin, *Nonlinear analysis of shells using the MITC formulation*, Archives
//!   of Computational Methods in Engineering 2(2):1–50, 1995, eqs. 16). The in-layer strain tensor is
//!   interpolated from the points a (rᵢ, sᵢ), a = 1/√3 and (rᵢ, sᵢ) the nodes, by the element's own
//!   functions of (r/a, s/a). At the four corner points it is the displacements' tensor. At a
//!   mid-side point only the normal strain across the side's direction is: the other two components
//!   are those of the mean of the two corner tensors beside it, in base vectors made orthogonal
//!   there. That removes membrane locking and leaves no spurious motion.
//! - **Transverse shear, quadrilateral** (the same paper, eqs. 19–20). The covariant γ_r is sampled at (±a, ±1) and,
//!   for the centre, as the mean of (±a, 0); γ_s with r and s exchanged. Here the covariant
//!   components themselves are interpolated, as in the authors' MITC4 and MITC9 (M. L. Bucalem, K.-J.
//!   Bathe, *Higher-order MITC general shell elements*, IJNME 36(21):3729–3754, 1993, §2.1), where the
//!   1986 paper interpolates them together with their base vectors. The two agree on a
//!   parallelogram; by components, a constant transverse shear is exact on every straight-sided
//!   element with its mid-side nodes at the middle. The mean at the centre is what keeps a thin
//!   element from locking, and it costs accuracy in thick ones: a shear that varies as s² is
//!   averaged over r to its value at the sides, so the shear part of a deflection is overestimated
//!   by an error of second order in the element size.
//! - **Triangle** (P.-S. Lee, K.-J. Bathe, *Development of MITC isotropic triangular shell finite
//!   elements*, Computers & Structures 82(11–13):945–962, 2004, the element MITC6-a). With r₁, r₂ =
//!   ½ ∓ 1/(2√3), the two Gauss points of a side: the normal strain along each side is linear over the
//!   element, tied at that side's two points and at one inside ((r₁, 1/√3), (1/√3, r₁) and (r₁, r₁)),
//!   and ε_rs follows from the three. The transverse shear γ_r = a₁ + b₁ r + c₁ s + s (d r + e s),
//!   γ_s = a₂ + b₂ r + c₂ s − r (d r + e s) is tied along each side at its two points and in both
//!   components at the centroid. All three sides are treated alike, so the element does not depend on its
//!   node numbering.
//! - **Integration.** 3 × 3 Gauss points on the quadrilateral (the paper's §4.3), seven points on the
//!   triangle ([`Rule::Tri7`]), and in closed form through the homogeneous section, as the flat shells ([`crate::shell`]).
//! - **Drilling.** The flat shells' penalty, with their modulus ([`crate::shell::DRILLING`]):
//!   ∫ γ t (θ · n − ω)² dA with ω = ½ (u,₁ · e₂ − u,₂ · e₁) (T. J. R. Hughes, F. Brezzi, *On drilling
//!   degrees of freedom*, CMAME 72(1):105–121, 1989).
//! - **Mass.** Consistent, of the velocity u + z θ × D that the strains come from: ρ t on the
//!   translations, ρ t e between a translation and θ × D, and ρ (t³/12 + t e²) on θ × D and on the turning
//!   θ · D about the director. On a flat element these are the flat shells' terms. Lumped: the diagonal scaled to
//!   the element's mass (Hinton, Rock & Zienkiewicz 1976).
//! - **Stresses.** Strains at the 2 × 2 Gauss points of the quadrilateral or the three points of
//!   [`Rule::Tri3`], extrapolated linearly along each direction to the nodes, each
//!   point's turned with the surface into the axes at the node.

use fieldcraft_model::ElementKind;

use crate::basis::Basis;
use crate::dense::{Matrix, inverse3};
use crate::frame::{Axes, Vec3, add, cross, dot, norm, scale, sub, unit};
use crate::quadrature::{GAUSS2, Rule};
use crate::shell::{DRILLING, FOLDED, NODE_DOFS, ShellSection, ShellStress, shape};
use crate::{Error, Result};

/// Most nodes of an element.
const NODES: usize = 8;
/// Most degrees of freedom of an element; a triangle's rows leave the last ones zero.
const DOFS: usize = NODES * NODE_DOFS;
/// a = 1/√3, the quadrilateral's tying points' coordinate.
const TIE: f64 = GAUSS2[1].0;
/// √3.
const ROOT3: f64 = 3.0 * TIE;
/// r₁ and r₂ = ½ ∓ 1/(2√3), the triangle's tying points on a side.
const SIDE: [f64; 2] = [0.5 - 0.5 * TIE, 0.5 + 0.5 * TIE];

/// A strain as a linear form of the element's degrees of freedom.
type Row = [f64; DOFS];
/// A symmetric surface tensor's covariant components rr, ss, rs.
type Tensor = [Row; 3];

const NO_ROW: Row = [0.0; DOFS];

/// target += c row.
fn add_row(target: &mut Row, c: f64, row: &Row) {
    for (t, v) in target.iter_mut().zip(row) {
        *t += c * v;
    }
}

/// Σ cᵢ rowᵢ.
fn sum(terms: &[(f64, &Row)]) -> Row {
    let mut out = NO_ROW;
    for (c, row) in terms {
        add_row(&mut out, *c, row);
    }
    out
}

/// The surface at a point: its functions, tangents and director.
struct Point {
    n: [f64; NODES],
    /// ∂Nᵢ/∂r, ∂Nᵢ/∂s.
    dn: [[f64; 2]; NODES],
    /// x,r and x,s.
    tangents: [Vec3; 2],
    /// Σ Nᵢ Dᵢ.
    director: Vec3,
    normal: Vec3,
    /// The surface's area per unit of r and s.
    area: f64,
}

/// The vectors g^r, g^s in the plane of `a` and `b` with g^α · g_β = δ_αβ: (b × n) / n² and (n × a) / n²
/// of n = a × b, which keeps its digits where the metric's determinant a² b² − (a · b)² loses them.
fn dual(a: Vec3, b: Vec3) -> Option<[Vec3; 2]> {
    let n = cross(a, b);
    let det = dot(n, n);
    (det > 0.0 && det.is_finite()).then(|| [scale(cross(b, n), 1.0 / det), scale(cross(n, a), 1.0 / det)])
}

/// Most cells of an element looked at to tell whether it folds over.
const MAX_CELLS: usize = 1000;

/// The Bernstein coefficients on [0, 1] of a quadratic from its values at 0, 1/2 and 1.
const QUADRATIC: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [-0.5, 2.0, -0.5], [0.0, 0.0, 1.0]];
/// The Bernstein coefficients on [0, 1] of a cubic from its values at 0, 1/3, 2/3 and 1.
const CUBIC: [[f64; 4]; 4] = [[1.0, 0.0, 0.0, 0.0], [-5.0 / 6.0, 3.0, -1.5, 1.0 / 3.0], [1.0 / 3.0, -1.5, 3.0, -5.0 / 6.0], [0.0, 0.0, 0.0, 1.0]];

/// The Bernstein coefficients of a vector on a square, by `weights` along either direction, from its values on
/// a grid of it.
fn bernstein<const N: usize>(weights: &[[f64; N]; N], values: &[[Vec3; N]; N]) -> [[Vec3; N]; N] {
    let line = |f: [Vec3; N]| weights.map(|w| w.iter().zip(f).fold([0.0; 3], |sum, (w, v)| add(sum, scale(v, *w))));
    let along = values.map(line);
    let across: [[Vec3; N]; N] = std::array::from_fn(|j| line(along.map(|row| row[j])));
    std::array::from_fn(|i| std::array::from_fn(|j| across[j][i]))
}

/// Generalized strains (membrane strains, curvatures, transverse shear strains) in the axes `from`, carried
/// with their surface by the smallest turn of its normal onto that of `to`, in the axes `to`.
/// Refused where the two normals are opposite, to half the digits: no turn is the smallest there.
fn carried(v: &[f64; 8], from: &Axes, to: &Axes) -> Result<[f64; 8]> {
    let [e1, e2, n] = from;
    let facing = 1.0 + dot(*n, to[2]);
    if !(facing > f64::EPSILON.sqrt()) {
        return Err(degenerate());
    }
    let turn = |e: Vec3| sub(e, scale(add(*n, to[2]), dot(to[2], e) / facing));
    let (c, s) = (dot(to[0], turn(*e1)), dot(to[0], turn(*e2)));
    let tensor =
        |a: f64, b: f64, g: f64| [c * c * a + s * s * b + c * s * g, s * s * a + c * c * b - c * s * g, 2.0 * c * s * (b - a) + (c * c - s * s) * g];
    let [m, k] = [tensor(v[0], v[1], v[2]), tensor(v[3], v[4], v[5])];
    Ok([m[0], m[1], m[2], k[0], k[1], k[2], c * v[6] + s * v[7], c * v[7] - s * v[6]])
}

/// An in-layer tensor ε_αβ g^α g^β at a tying point, for the membrane strain and the curvature.
struct InLayer {
    dual: [Vec3; 2],
    strains: [Tensor; 2],
}

impl InLayer {
    /// What multiplies the components rr, ss, rs in a · ε · b.
    fn weights(&self, a: Vec3, b: Vec3) -> [f64; 3] {
        let [r, s] = &self.dual;
        let (ar, as_, br, bs) = (dot(a, *r), dot(a, *s), dot(b, *r), dot(b, *s));
        [ar * br, as_ * bs, ar * bs + as_ * br]
    }

    /// target += c (a · ε · b) for the membrane strain (`part` 0) or the curvature (1).
    fn project(&self, part: usize, a: Vec3, b: Vec3, c: f64, target: &mut Row) {
        for (w, row) in self.weights(a, b).iter().zip(&self.strains[part]) {
            add_row(target, c * w, row);
        }
    }
}

/// The tied strains, which the assumed strains combine.
enum Tying {
    Quad {
        /// In the order of the nodes, whose positions scaled by a = 1/√3 they are.
        in_layer: Vec<InLayer>,
        /// γ_r at (a, 1), (−a, 1), (−a, −1), (a, −1) and the mean of (±a, 0); γ_s with r and s
        /// exchanged.
        shear: Box<[[Row; 5]; 2]>,
    },
    Triangle {
        /// Of the membrane strain and the curvature: the normal strains along r, along s and along
        /// the third side, each by its value at the origin of (r, s) and its slopes: along r and s,
        /// and for the third side along r and 1 − r − s.
        in_layer: Box<[[[Row; 3]; 3]; 2]>,
        /// a₁, b₁, c₁, a₂, b₂, c₂, d and e of the module's notes.
        shear: Box<[Row; 8]>,
    },
}

/// The line through the values `at` of [`SIDE`]: its value at 0 and its slope.
fn line(at: [&Row; 2]) -> [Row; 2] {
    let slope = sum(&[(ROOT3, at[1]), (-ROOT3, at[0])]);
    [sum(&[(1.0, at[0]), (-SIDE[0], &slope)]), slope]
}

/// A curved quadratic shell element.
#[derive(Debug, Clone)]
pub struct CurvedShell {
    basis: Basis,
    xyz: Vec<Vec3>,
    /// The surface's unit normal at each node.
    directors: Vec<Vec3>,
    /// e₁, e₂ in the tangent plane at the element's centre (e₁ along r), e₃ the normal there.
    axes: Axes,
    section: ShellSection,
    area: f64,
}

impl CurvedShell {
    pub fn new(kind: ElementKind, xyz: &[[f64; 3]], section: ShellSection) -> Result<CurvedShell> {
        let basis = match kind {
            ElementKind::Quad8 => Basis::Quad8,
            ElementKind::Tri6 => Basis::Tri6,
            _ => return Err(Error::Invalid(format!("{} is not a curved shell element", kind.name()))),
        };
        if xyz.len() != basis.count() {
            return Err(Error::Invalid(format!("a {} element has {} nodes, got {}", kind.name(), basis.count(), xyz.len())));
        }
        fieldcraft_model::check_coordinates(xyz.as_flattened()).map_err(|e| Error::Invalid(e.to_string()))?;
        let mut shell = CurvedShell { basis, xyz: xyz.to_vec(), directors: Vec::new(), axes: [[0.0; 3]; 3], section, area: 0.0 };
        shell.directors = basis.nodes().iter().map(|node| Ok(shell.surface(node[0], node[1])?.normal)).collect::<Result<_>>()?;
        let centre = if kind == ElementKind::Tri6 { shell.point(1.0 / 3.0, 1.0 / 3.0)? } else { shell.point(0.0, 0.0)? };
        // A surface that turns by a right angle from the centre to a node, or folds over on the way, is no shell.
        if shell.directors.iter().any(|d| !(dot(*d, centre.normal) > 0.0)) || !shell.faces_one_way(centre.normal)? {
            return Err(degenerate());
        }
        let e1 = unit(centre.tangents[0]).ok_or_else(degenerate)?;
        shell.axes = [e1, cross(centre.normal, e1), centre.normal];
        for p in shell.rule().points() {
            shell.area += shell.point(p.xi[0], p.xi[1])?.area * p.weight;
        }
        Ok(shell)
    }

    /// The surface's unit normal at each node.
    pub fn directors(&self) -> &[Vec3] {
        &self.directors
    }

    pub fn section(&self) -> ShellSection {
        self.section
    }

    pub fn area(&self) -> f64 {
        self.area
    }

    fn dofs(&self) -> usize {
        NODE_DOFS * self.xyz.len()
    }

    fn rule(&self) -> Rule {
        if self.basis == Basis::Tri6 { Rule::Tri7 } else { Rule::Quad(3) }
    }

    /// Whether everywhere in the element the surface's area vector x,r × x,s points to the side of `normal` and
    /// of the interpolated director Σ Nᵢ Dᵢ: else the surface folds over, or the volume x + z Σ Nᵢ Dᵢ turns
    /// inside out. The area vector is bicubic in r and s and the director biquadratic (both quadratic on the
    /// triangle), so their product is at least the least product of a Bernstein coefficient of each, whose weights
    /// are positive and sum to 1. A cell of the element with positive ones is settled, one with a corner at or
    /// below zero is refused, and any other is split in four (A. Johnen, J.-F. Remacle, C. Geuzaine, *Geometrical
    /// validity of curvilinear finite elements*, J. Comput. Phys. 233:359–372, 2013). An element not settled after
    /// [`MAX_CELLS`] is refused.
    fn faces_one_way(&self, normal: Vec3) -> Result<bool> {
        let ahead = |area: Vec3, director: Vec3| dot(area, normal) > 0.0 && dot(area, director) > 0.0;
        if self.basis == Basis::Tri6 {
            let mut cells = vec![[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]]];
            for _ in 0..MAX_CELLS {
                let Some([a, b, c]) = cells.pop() else { break };
                let middle = |a: [f64; 2], b: [f64; 2]| [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
                let [ab, bc, ca] = [middle(a, b), middle(b, c), middle(c, a)];
                let (mut areas, mut directors) = ([[0.0; 3]; 6], [[0.0; 3]; 6]);
                for ((area, director), [r, s]) in areas.iter_mut().zip(&mut directors).zip([a, b, c, ab, bc, ca]) {
                    let p = self.surface(r, s)?;
                    (*area, *director) = (scale(p.normal, p.area), self.director(r, s));
                }
                if !areas.iter().zip(&directors).all(|(a, d)| ahead(*a, *d)) {
                    return Ok(false);
                }
                // The coefficient of a side, from the values at its middle and its ends.
                let side = |middle: Vec3, a: Vec3, b: Vec3| sub(scale(middle, 2.0), scale(add(a, b), 0.5));
                let coefficients = |v: [Vec3; 6]| [v[0], v[1], v[2], side(v[3], v[0], v[1]), side(v[4], v[1], v[2]), side(v[5], v[2], v[0])];
                let (areas, directors) = (coefficients(areas), coefficients(directors));
                if !areas.iter().all(|a| directors.iter().all(|d| ahead(*a, *d))) {
                    cells.extend([[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]);
                }
            }
            return Ok(cells.is_empty());
        }
        let mut cells = vec![(-1.0, -1.0, 2.0)];
        for _ in 0..MAX_CELLS {
            let Some((r, s, size)) = cells.pop() else { break };
            let mut areas = [[[0.0; 3]; 4]; 4];
            for (i, row) in areas.iter_mut().enumerate() {
                for (j, v) in row.iter_mut().enumerate() {
                    let p = self.surface(r + size * i as f64 / 3.0, s + size * j as f64 / 3.0)?;
                    *v = scale(p.normal, p.area);
                }
            }
            let directors: [[Vec3; 3]; 3] =
                std::array::from_fn(|i| std::array::from_fn(|j| self.director(r + 0.5 * size * i as f64, s + 0.5 * size * j as f64)));
            if ![0, 1].iter().all(|i| [0, 1].iter().all(|j| ahead(areas[3 * i][3 * j], directors[2 * i][2 * j]))) {
                return Ok(false);
            }
            let (areas, directors) = (bernstein(&CUBIC, &areas), bernstein(&QUADRATIC, &directors));
            if !areas.iter().flatten().all(|a| directors.iter().flatten().all(|d| ahead(*a, *d))) {
                let half = 0.5 * size;
                cells.extend([(r, s, half), (r + half, s, half), (r, s + half, half), (r + half, s + half, half)]);
            }
        }
        Ok(cells.is_empty())
    }

    /// Σ Nᵢ Dᵢ at (r, s).
    fn director(&self, r: f64, s: f64) -> Vec3 {
        let f = self.basis.eval([r, s, 0.0]);
        f.n.iter().zip(&self.directors).fold([0.0; 3], |sum, (n, d)| add(sum, scale(*d, *n)))
    }

    /// The surface through the nodes at (r, s), without its director.
    fn surface(&self, r: f64, s: f64) -> Result<Point> {
        let f = self.basis.eval([r, s, 0.0]);
        let mut p = Point { n: [0.0; NODES], dn: [[0.0; 2]; NODES], tangents: [[0.0; 3]; 2], director: [0.0; 3], normal: [0.0; 3], area: 0.0 };
        for (i, x) in self.xyz.iter().enumerate() {
            p.n[i] = f.n[i];
            p.dn[i] = [f.dn[i][0], f.dn[i][1]];
            for a in 0..2 {
                p.tangents[a] = add(p.tangents[a], scale(*x, p.dn[i][a]));
            }
        }
        let [gr, gs] = p.tangents;
        let normal = cross(gr, gs);
        p.area = norm(normal);
        // The tangents' angle: a corner folded flat has none ([`FOLDED`]).
        if !(p.area > FOLDED * norm(gr) * norm(gs)) {
            return Err(degenerate());
        }
        p.normal = unit(normal).ok_or_else(degenerate)?;
        Ok(p)
    }

    /// The surface at (r, s) with its director, which must point to the normal's side.
    fn point(&self, r: f64, s: f64) -> Result<Point> {
        let mut p = self.surface(r, s)?;
        p.director = self.director(r, s);
        if !(dot(p.director, p.normal) > 0.0) {
            return Err(degenerate());
        }
        Ok(p)
    }

    /// The membrane strain's and the curvature's covariant components of the displacements.
    fn in_layer(&self, p: &Point) -> [Tensor; 2] {
        let mut slopes = [[0.0; 3]; 2];
        for (d, dn) in self.directors.iter().zip(&p.dn) {
            for a in 0..2 {
                slopes[a] = add(slopes[a], scale(*d, dn[a]));
            }
        }
        let mut out = [[NO_ROW; 3]; 2];
        for (c, (a, b)) in [(0, 0), (1, 1), (0, 1)].into_iter().enumerate() {
            for (i, (dn, d)) in p.dn.iter().zip(&self.directors).enumerate() {
                // x,α · (θ × D) = θ · (D × x,α).
                let (ta, tb) = (cross(*d, p.tangents[a]), cross(*d, p.tangents[b]));
                for k in 0..3 {
                    let (u, th) = (6 * i + k, 6 * i + 3 + k);
                    out[0][c][u] = 0.5 * (p.tangents[a][k] * dn[b] + p.tangents[b][k] * dn[a]);
                    out[1][c][u] = 0.5 * (slopes[a][k] * dn[b] + slopes[b][k] * dn[a]);
                    out[1][c][th] = 0.5 * (ta[k] * dn[b] + tb[k] * dn[a]);
                }
            }
        }
        out
    }

    /// The covariant transverse shear strain γ_r (`along` 0) or γ_s (1) of the displacements.
    fn shear(&self, p: &Point, along: usize) -> Row {
        let mut row = NO_ROW;
        for (i, d) in self.directors.iter().enumerate() {
            let t = cross(*d, p.tangents[along]);
            for k in 0..3 {
                row[6 * i + k] = p.director[k] * p.dn[i][along];
                row[6 * i + 3 + k] = p.n[i] * t[k];
            }
        }
        row
    }

    fn tying(&self) -> Result<Tying> {
        if self.basis == Basis::Tri6 { self.tie_triangle() } else { self.tie_quad() }
    }

    /// The strains along the third side, r + s = 1, are ½ (ε_rr + ε_ss) − ε_rs.
    fn tie_triangle(&self) -> Result<Tying> {
        let [r1, r2] = SIDE;
        let third = |t: &Tensor| sum(&[(0.5, &t[0]), (0.5, &t[1]), (-1.0, &t[2])]);
        let mut in_layer = [[[NO_ROW; 3]; 3]; 2];
        let at = |r: f64, s: f64| -> Result<[Tensor; 2]> { Ok(self.in_layer(&self.point(r, s)?)) };
        let along_r = [at(r1, 0.0)?, at(r2, 0.0)?, at(r1, TIE)?];
        let along_s = [at(0.0, r1)?, at(0.0, r2)?, at(TIE, r1)?];
        let along_third = [at(r1, r2)?, at(r2, r1)?, at(r1, r1)?];
        for (part, sides) in in_layer.iter_mut().enumerate() {
            // Each side's first point and the one inside differ only across the side, by 1/√3.
            let inwards = |first: &Row, inside: &Row| sum(&[(ROOT3, inside), (-ROOT3, first)]);
            let [e, f, g] = [0, 1, 2].map(|i| &along_r[i][part][0]);
            let [a, b] = line([e, f]);
            sides[0] = [a, b, inwards(e, g)];
            let [e, f, g] = [0, 1, 2].map(|i| &along_s[i][part][1]);
            let [a, c] = line([e, f]);
            sides[1] = [a, inwards(e, g), c];
            let [e, f, g] = [0, 1, 2].map(|i| third(&along_third[i][part]));
            let [a, b] = line([&e, &f]);
            sides[2] = [a, b, inwards(&e, &g)];
        }
        let shear = |r: f64, s: f64| -> Result<[Row; 2]> {
            let p = self.point(r, s)?;
            Ok([self.shear(&p, 0), self.shear(&p, 1)])
        };
        // Along s = 0, γ_r = a₁ + b₁ r; along r = 0, γ_s = a₂ + c₂ s.
        let [a1, b1] = line([&shear(r1, 0.0)?[0], &shear(r2, 0.0)?[0]]);
        let [a2, c2] = line([&shear(0.0, r1)?[1], &shear(0.0, r2)?[1]]);
        // Along r + s = 1, γ_s − γ_r = (a₂ − a₁) + p r + q s with p = b₂ − b₁ − d, q = c₂ − c₁ − e.
        let across = |r: f64, s: f64| -> Result<Row> {
            let [x, y] = shear(r, s)?;
            Ok(sum(&[(1.0, &y), (-1.0, &x), (1.0, &a1), (-1.0, &a2)]))
        };
        let (f1, f2) = (across(r2, r1)?, across(r1, r2)?);
        let half = 0.5 * ROOT3;
        let p = sum(&[(0.5 + half, &f1), (0.5 - half, &f2)]);
        let q = sum(&[(0.5 - half, &f1), (0.5 + half, &f2)]);
        // At the centroid both components, with b₂ and c₁ by d and e: d − 2 e = 9 x, 2 d − e = 9 y.
        let third = 1.0 / 3.0;
        let [gr, gs] = shear(third, third)?;
        let x = sum(&[(1.0, &gr), (-1.0, &a1), (-third, &b1), (-third, &c2), (third, &q)]);
        let y = sum(&[(1.0, &gs), (-1.0, &a2), (-third, &p), (-third, &b1), (-third, &c2)]);
        let d = sum(&[(6.0, &y), (-3.0, &x)]);
        let e = sum(&[(3.0, &y), (-6.0, &x)]);
        let b2 = sum(&[(1.0, &p), (1.0, &b1), (1.0, &d)]);
        let c1 = sum(&[(1.0, &c2), (-1.0, &e), (-1.0, &q)]);
        Ok(Tying::Triangle { in_layer: Box::new(in_layer), shear: Box::new([a1, b1, c1, a2, b2, c2, d, e]) })
    }

    fn tie_quad(&self) -> Result<Tying> {
        let mut points = Vec::with_capacity(NODES);
        let mut in_layer = Vec::with_capacity(NODES);
        for node in self.basis.nodes() {
            let p = self.point(TIE * node[0], TIE * node[1])?;
            in_layer.push(InLayer { dual: dual(p.tangents[0], p.tangents[1]).ok_or_else(degenerate)?, strains: self.in_layer(&p) });
            points.push(p);
        }
        // Mid-side point m lies between corner points m − 4 and the next. On the sides along r the
        // displacements give ε_ss, on those along s ε_rr; the rest is the corners' mean.
        for m in 4..NODES {
            let (one, two) = (m - 4, (m - 3) % 4);
            let [mut gr, mut gs] = points[m].tangents;
            let own = if m % 2 == 0 {
                gr = sub(gr, scale(gs, dot(gr, gs) / dot(gs, gs)));
                1
            } else {
                gs = sub(gs, scale(gr, dot(gr, gs) / dot(gr, gr)));
                0
            };
            let mut strains = [[NO_ROW; 3]; 2];
            for (part, tensor) in strains.iter_mut().enumerate() {
                for (c, (a, b)) in [(gr, gr), (gs, gs), (gr, gs)].into_iter().enumerate() {
                    if c == own {
                        tensor[c] = in_layer[m].strains[part][c];
                    } else {
                        in_layer[one].project(part, a, b, 0.5, &mut tensor[c]);
                        in_layer[two].project(part, a, b, 0.5, &mut tensor[c]);
                    }
                }
            }
            in_layer[m] = InLayer { dual: dual(gr, gs).ok_or_else(degenerate)?, strains };
        }
        let mut shear = Box::new([[NO_ROW; 5]; 2]);
        for (along, rows) in shear.iter_mut().enumerate() {
            let at = |x: f64, y: f64| -> Result<Row> {
                let (r, s) = if along == 0 { (x, y) } else { (y, x) };
                Ok(self.shear(&self.point(r, s)?, along))
            };
            for (row, (x, y)) in rows.iter_mut().zip([(TIE, 1.0), (-TIE, 1.0), (-TIE, -1.0), (TIE, -1.0)]) {
                *row = at(x, y)?;
            }
            add_row(&mut rows[4], 0.5, &at(TIE, 0.0)?);
            add_row(&mut rows[4], 0.5, &at(-TIE, 0.0)?);
        }
        Ok(Tying::Quad { in_layer, shear })
    }

    /// The assumed in-layer strains at (r, s), the membrane strain and the curvature, as tensors whose sum
    /// they are.
    fn assumed_in_layer(tying: &Tying, r: f64, s: f64, p: &Point, mut add: impl FnMut(f64, &InLayer)) -> Result<()> {
        match tying {
            Tying::Quad { in_layer, .. } => {
                let weights = Basis::Quad8.eval([r / TIE, s / TIE, 0.0]).n;
                for (w, at) in weights.iter().zip(in_layer) {
                    add(*w, at);
                }
            }
            Tying::Triangle { in_layer, .. } => {
                let strains = std::array::from_fn(|part| {
                    let [along_r, along_s, third] = &in_layer[part];
                    let at = |[a, b, c]: &[Row; 3], x: f64, y: f64| sum(&[(1.0, a), (x, b), (y, c)]);
                    let (rr, ss, qq) = (at(along_r, r, s), at(along_s, r, s), at(third, r, 1.0 - r - s));
                    let rs = sum(&[(0.5, &rr), (0.5, &ss), (-1.0, &qq)]);
                    [rr, ss, rs]
                });
                add(1.0, &InLayer { dual: dual(p.tangents[0], p.tangents[1]).ok_or_else(degenerate)?, strains });
            }
        }
        Ok(())
    }

    /// The assumed covariant transverse shear strains γ_r and γ_s at (r, s).
    fn assumed_shear(tying: &Tying, r: f64, s: f64) -> [Row; 2] {
        match tying {
            Tying::Quad { shear, .. } => std::array::from_fn(|along| {
                let (x, y) = if along == 0 { (r / TIE, s) } else { (s / TIE, r) };
                let middle = (1.0 - x * x) * (1.0 - y * y);
                let corner = |a: f64, b: f64| 0.25 * ((1.0 + a * x) * (1.0 + b * y) - middle);
                let h = [corner(1.0, 1.0), corner(-1.0, 1.0), corner(-1.0, -1.0), corner(1.0, -1.0), middle];
                let mut row = NO_ROW;
                for (hi, tied) in h.iter().zip(&shear[along]) {
                    add_row(&mut row, *hi, tied);
                }
                row
            }),
            Tying::Triangle { shear, .. } => {
                let [a1, b1, c1, a2, b2, c2, d, e] = &**shear;
                [sum(&[(1.0, a1), (r, b1), (s, c1), (r * s, d), (s * s, e)]), sum(&[(1.0, a2), (r, b2), (s, c2), (-r * r, d), (-r * s, e)])]
            }
        }
    }

    /// Local axes on the surface with normal `n`: the element's e₁ laid onto the tangent plane.
    fn local_axes(&self, n: Vec3) -> Result<Axes> {
        let e1 = unit(sub(self.axes[0], scale(n, dot(self.axes[0], n)))).ok_or_else(degenerate)?;
        Ok([e1, cross(n, e1), n])
    }

    /// The generalized strains at (r, s) in the local axes there: membrane strains, curvatures,
    /// transverse shear strains and the drilling measure θ · n − ω, with the point.
    fn operator(&self, tying: &Tying, r: f64, s: f64) -> Result<([Row; 9], Point)> {
        let p = self.point(r, s)?;
        let [e1, e2, n] = self.local_axes(p.normal)?;
        let mut b = [NO_ROW; 9];
        Self::assumed_in_layer(tying, r, s, &p, |w, at| {
            for part in 0..2 {
                at.project(part, e1, e1, w, &mut b[3 * part]);
                at.project(part, e2, e2, w, &mut b[3 * part + 1]);
                at.project(part, e1, e2, 2.0 * w, &mut b[3 * part + 2]);
            }
        })?;
        // γ_a = 2 ε(e_a, n) with n = (D − D_t) / (D · n), D_t the director's part along the surface:
        // (Σ_α γ_α (e_a · g^α) − 2 ε(e_a, D_t)) / (D · n), g^α dual to x,r, x,s and D and ε the membrane
        // strain, which counts where the interpolated director leans off the normal.
        let [gr, gs] = p.tangents;
        let (duals, _) = inverse3(&[gr, gs, p.director]).ok_or_else(degenerate)?;
        let through = 1.0 / dot(p.director, n);
        let [m11, m22, m12] = [b[0], b[1], b[2]];
        let (d1, d2) = (dot(p.director, e1) * through, dot(p.director, e2) * through);
        for (row, c, normal, other) in [(6, d1, &m11, d2), (7, d2, &m22, d1)] {
            add_row(&mut b[row], -2.0 * c, normal);
            add_row(&mut b[row], -other, &m12);
        }
        for (along, assumed) in Self::assumed_shear(tying, r, s).iter().enumerate() {
            // The columns of the inverse are the dual vectors.
            let g = [duals[0][along], duals[1][along], duals[2][along]];
            for (row, e) in [(6, e1), (7, e2)] {
                add_row(&mut b[row], dot(e, g) * through, assumed);
            }
        }
        let [du, dv] = dual(gr, gs).ok_or_else(degenerate)?;
        for i in 0..self.xyz.len() {
            let slope = |e: Vec3| p.dn[i][0] * dot(e, du) + p.dn[i][1] * dot(e, dv);
            let (d1, d2) = (slope(e1), slope(e2));
            for k in 0..3 {
                b[8][6 * i + k] = 0.5 * (d2 * e1[k] - d1 * e2[k]);
                b[8][6 * i + 3 + k] = p.n[i] * n[k];
            }
        }
        Ok((b, p))
    }

    /// The stiffness matrix in global axes, degrees of freedom node by node.
    pub fn stiffness(&self) -> Result<Matrix> {
        let abd = self.section.abd();
        let ks = self.section.shear();
        let drill = DRILLING * self.section.shear_modulus() * self.section.thickness;
        let tying = self.tying()?;
        let dofs = self.dofs();
        let mut k = Matrix::zeros(dofs);
        for q in self.rule().points() {
            let (b, p) = self.operator(&tying, q.xi[0], q.xi[1])?;
            let w = p.area * q.weight;
            let mut cb = [NO_ROW; 6];
            for (row, c) in cb.iter_mut().zip(&abd) {
                for (cd, bd) in c.iter().zip(&b) {
                    add_row(row, *cd, bd);
                }
            }
            for i in 0..dofs {
                for j in i..dofs {
                    let mut v: f64 = (0..6).map(|a| b[a][i] * cb[a][j]).sum();
                    v += ks * (b[6][i] * b[6][j] + b[7][i] * b[7][j]);
                    v += drill * b[8][i] * b[8][j];
                    if v != 0.0 {
                        k.add(i, j, w * v);
                        if i != j {
                            k.add(j, i, w * v);
                        }
                    }
                }
            }
        }
        Ok(k)
    }

    /// The consistent mass matrix in global axes.
    pub fn mass(&self, density: f64) -> Result<Matrix> {
        let (t, e) = (self.section.thickness, self.section.eccentricity);
        let (m0, m1, m2) = (density * t, density * t * e, density * (t * t * t / 12.0 + t * e * e));
        let mut m = Matrix::zeros(self.dofs());
        for q in self.rule().points() {
            let p = self.point(q.xi[0], q.xi[1])?;
            let w = p.area * q.weight;
            for (i, di) in self.directors.iter().enumerate() {
                for (j, d) in self.directors.iter().enumerate() {
                    let nn = w * p.n[i] * p.n[j];
                    let aligned = dot(*di, *d);
                    for a in 0..3 {
                        m.add(6 * i + a, 6 * j + a, m0 * nn);
                        // (θᵢ × Dᵢ) · (θⱼ × Dⱼ) + (θᵢ · Dᵢ)(θⱼ · Dⱼ), which is θᵢ · θⱼ where Dᵢ = Dⱼ.
                        for b in 0..3 {
                            let same = if a == b { aligned } else { 0.0 };
                            m.add(6 * i + 3 + a, 6 * j + 3 + b, m2 * nn * (same + di[a] * d[b] - d[a] * di[b]));
                        }
                    }
                    if m1 != 0.0 {
                        // u · (θ × D): u_a θ_b ε_abc D_c, both ways.
                        for (a, b, c) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)] {
                            for (row, col, v) in [(a, b, d[c]), (b, a, -d[c])] {
                                m.add(6 * i + row, 6 * j + 3 + col, m1 * nn * v);
                                m.add(6 * j + 3 + col, 6 * i + row, m1 * nn * v);
                            }
                        }
                    }
                }
            }
        }
        Ok(m)
    }

    /// The lumped mass per degree of freedom.
    pub fn lumped_mass(&self, density: f64) -> Result<Vec<f64>> {
        let (t, e) = (self.section.thickness, self.section.eccentricity);
        let mut share = vec![0.0; self.xyz.len()];
        for q in self.rule().points() {
            let p = self.point(q.xi[0], q.xi[1])?;
            for (s, n) in share.iter_mut().zip(&p.n) {
                *s += p.area * q.weight * n * n;
            }
        }
        let sum: f64 = share.iter().sum();
        if !(sum > 0.0) {
            return Err(degenerate());
        }
        let (m0, m2) = (density * t, density * (t * t * t / 12.0 + t * e * e));
        Ok(share
            .iter()
            .flat_map(|s| {
                let a = s * self.area / sum;
                [m0 * a, m0 * a, m0 * a, m2 * a, m2 * a, m2 * a]
            })
            .collect())
    }

    /// Consistent nodal forces and moments of a uniform force per volume b: the consistent mass
    /// of unit density times the uniform nodal translation b.
    pub fn body_force(&self, b: [f64; 3]) -> Result<Vec<f64>> {
        Ok(self.mass(1.0)?.mul_vec(&crate::frame::translation(b, self.xyz.len())))
    }

    /// Section forces and surface stresses for the element's nodal displacements and rotations
    /// (global, 6 per node). The section forces at a node are in the axes there ([`ShellStress::node_axes`]).
    pub fn stresses(&self, u: &[f64]) -> Result<ShellStress> {
        if u.len() != self.dofs() {
            return Err(Error::Invalid(format!("{} values for a shell element with {} degrees of freedom", u.len(), self.dofs())));
        }
        let tying = self.tying()?;
        // The points, one near each corner in order, and where a node lies in the linear element
        // with its corners at them.
        let triangle = self.basis == Basis::Tri6;
        let points = if triangle {
            Rule::Tri3.points().iter().map(|p| p.xi).collect()
        } else {
            Basis::Quad4.nodes().iter().map(|c| c.map(|x| TIE * x)).collect::<Vec<_>>()
        };
        let mut at = [([0.0; 8], self.axes); 4];
        for ((g, axes), point) in at.iter_mut().zip(&points) {
            let (b, p) = self.operator(&tying, point[0], point[1])?;
            *axes = self.local_axes(p.normal)?;
            for (v, row) in g.iter_mut().zip(&b) {
                *v = row.iter().zip(u).map(|(x, y)| x * y).sum();
            }
        }
        let mut out =
            ShellStress { axes: self.axes, forces: Vec::new(), node_axes: Vec::new(), bottom: Vec::new(), middle: Vec::new(), top: Vec::new() };
        for (node, normal) in self.basis.nodes().iter().zip(&self.directors) {
            let (n, _) = if triangle {
                shape(ElementKind::Tri3, 2.0 * node[0] - 1.0 / 3.0, 2.0 * node[1] - 1.0 / 3.0)
            } else {
                shape(ElementKind::Quad4, node[0] / TIE, node[1] / TIE)
            };
            // Each point's strains turn with the surface into the node's axes before they are added up.
            let axes = self.local_axes(*normal)?;
            let mut strains = [0.0; 8];
            for (w, (v, from)) in n.iter().zip(&at) {
                for (total, value) in strains.iter_mut().zip(carried(v, from, &axes)?) {
                    *total += w * value;
                }
            }
            out.push(&self.section, &axes, &strains);
            out.node_axes.push(axes);
        }
        Ok(out)
    }
}

fn degenerate() -> Error {
    Error::Degenerate("a curved shell element is degenerate (zero area, folded over, or a mid-side node far from the middle of its side)".into())
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::Elastic;

    use super::*;

    const THICKNESS: f64 = 0.05;
    const YOUNG: f64 = 1000.0;
    const POISSON: f64 = 0.3;

    fn section(offset: f64) -> ShellSection {
        ShellSection::new(THICKNESS, offset, &Elastic::Isotropic { young: YOUNG, poisson: POISSON }).unwrap()
    }

    const KINDS: [ElementKind; 2] = [ElementKind::Quad8, ElementKind::Tri6];

    /// The nodes' positions by a map of the square [−1, 1]², or of its half below the diagonal.
    fn mapped(kind: ElementKind, map: impl Fn(f64, f64) -> [f64; 3]) -> Vec<[f64; 3]> {
        match kind {
            ElementKind::Tri6 => Basis::Tri6.nodes().iter().map(|p| map(2.0 * p[0] - 1.0, 2.0 * p[1] - 1.0)).collect(),
            _ => Basis::Quad8.nodes().iter().map(|p| map(p[0], p[1])).collect(),
        }
    }

    /// A straight-sided, distorted element in the plane z = 0.
    fn distorted(kind: ElementKind) -> Vec<[f64; 3]> {
        let c = [[-1.0, -1.0], [1.2, -0.8], [0.9, 1.3], [-0.7, 0.9]];
        let c = if kind == ElementKind::Tri6 { &c[..3] } else { &c[..] };
        let mid = |i: usize| [0, 1].map(|k| 0.5 * (c[i][k] + c[(i + 1) % c.len()][k]));
        c.iter().copied().chain((0..c.len()).map(mid)).map(|p| [p[0], p[1], 0.0]).collect()
    }

    /// Part of a cylinder of radius 2 about the y axis, skewed on it.
    fn cylinder(kind: ElementKind) -> Vec<[f64; 3]> {
        mapped(kind, |r, s| {
            let phi = 0.4 * r + 0.1 * s;
            [2.0 * phi.sin(), s, 2.0 * phi.cos()]
        })
    }

    /// A doubly curved, distorted element.
    fn saddle(kind: ElementKind) -> Vec<[f64; 3]> {
        mapped(kind, |r, s| [r + 0.1 * r * s, s - 0.15 * r, 0.2 * r * r - 0.15 * s * s + 0.1 * r * s])
    }

    /// The nodal values of rigid motion `m` (three translations, three rotations about the origin).
    fn rigid(xyz: &[[f64; 3]], m: usize) -> Vec<f64> {
        let mut axis = [0.0; 3];
        axis[m % 3] = 1.0;
        xyz.iter()
            .flat_map(|x| {
                let (u, th) = if m < 3 { (axis, [0.0; 3]) } else { (cross(axis, *x), axis) };
                [u[0], u[1], u[2], th[0], th[1], th[2]]
            })
            .collect()
    }

    /// How many motions the matrix `k` leaves free: its size less its rank, by Gaussian elimination
    /// with symmetric pivoting on the diagonal scaled to one.
    fn free_motions(k: &Matrix) -> usize {
        let size = k.n;
        let d: Vec<f64> = (0..size).map(|i| k.get(i, i).sqrt()).collect();
        let mut a: Vec<Vec<f64>> = (0..size).map(|i| (0..size).map(|j| k.get(i, j) / (d[i] * d[j])).collect()).collect();
        for step in 0..size {
            let pivot = (step..size).max_by(|i, j| a[*i][*i].total_cmp(&a[*j][*j])).unwrap();
            // A pivot that is not a number counts as nil too.
            if !(a[pivot][pivot] >= 1e-10) {
                return size - step;
            }
            a.swap(step, pivot);
            for row in &mut a {
                row.swap(step, pivot);
            }
            for i in step + 1..size {
                let f = a[i][step] / a[step][step];
                for j in step..size {
                    let v = f * a[step][j];
                    a[i][j] -= v;
                }
            }
        }
        0
    }

    #[test]
    fn only_the_six_rigid_motions_are_free() {
        for (kind, xyz) in KINDS.into_iter().flat_map(|k| [distorted(k), cylinder(k), saddle(k)].map(|x| (k, x))) {
            for offset in [0.0, 0.5] {
                let shell = CurvedShell::new(kind, &xyz, section(offset)).unwrap();
                let k = shell.stiffness().unwrap();
                let largest = (0..k.n).map(|i| k.get(i, i)).fold(0.0, f64::max);
                for m in 0..6 {
                    let f = k.mul_vec(&rigid(&xyz, m));
                    assert!(f.iter().all(|v| v.abs() < 1e-10 * largest), "rigid {m}: {f:?}");
                }
                assert_eq!(free_motions(&k), 6, "{kind:?}, offset {offset}");
            }
        }
    }

    /// Constant membrane strain, curvature, transverse shear and drilling on a distorted element,
    /// each alone at every integration point. The strains are turned back to x and y.
    #[test]
    fn constant_strains_are_exact_on_a_distorted_element() {
        type Field = fn(f64, f64) -> [f64; 6];
        let cases: [(&str, Field, [f64; 9]); 4] = [
            ("membrane", |x, y| [x + 0.5 * y, 2.0 * y + 0.5 * x, 0.0, 0.0, 0.0, 0.0], [1.0, 2.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
            (
                "bending",
                |x, y| [0.0, 0.0, 0.5 * (x * x + x * y + y * y), y + 0.5 * x, -x - 0.5 * y, 0.0],
                [0.0, 0.0, 0.0, -1.0, -1.0, -1.0, 0.0, 0.0, 0.0],
            ),
            ("shear", |x, y| [0.0, 0.0, x + 2.0 * y, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 0.0]),
            ("drilling", |_, _| [0.0, 0.0, 0.0, 0.0, 0.0, 1.0], [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0]),
        ];
        for kind in KINDS {
            let xyz = distorted(kind);
            let shell = CurvedShell::new(kind, &xyz, section(0.0)).unwrap();
            let tying = shell.tying().unwrap();
            for (name, field, want) in &cases {
                let u: Vec<f64> = xyz.iter().flat_map(|p| field(p[0], p[1])).collect();
                for q in shell.rule().points() {
                    let (b, p) = shell.operator(&tying, q.xi[0], q.xi[1]).unwrap();
                    let v: Vec<f64> = b.iter().map(|row| row.iter().zip(&u).map(|(x, y)| x * y).sum()).collect();
                    let [e1, e2, _] = shell.local_axes(p.normal).unwrap();
                    let mut got = [0.0; 9];
                    for j in [0, 3] {
                        let t = [[v[j], 0.5 * v[j + 2]], [0.5 * v[j + 2], v[j + 1]]];
                        let turned = |a: usize, c: usize| {
                            let (x, y) = ([e1[a], e2[a]], [e1[c], e2[c]]);
                            (0..2).map(|m| (0..2).map(|n| x[m] * t[m][n] * y[n]).sum::<f64>()).sum::<f64>()
                        };
                        got[j] = turned(0, 0);
                        got[j + 1] = turned(1, 1);
                        got[j + 2] = 2.0 * turned(0, 1);
                    }
                    got[6] = v[6] * e1[0] + v[7] * e2[0];
                    got[7] = v[6] * e1[1] + v[7] * e2[1];
                    got[8] = v[8];
                    assert!(got.iter().zip(want).all(|(g, w)| (g - w).abs() < 1e-12), "{kind:?} {name}: {got:?} against {want:?}");
                }
            }
        }
    }

    /// Masses add up to ρ t A in every direction, consistent and lumped, on a curved element with
    /// an offset; a uniform body force acts with the volume, and through the mid-surface.
    #[test]
    fn mass_and_body_force_carry_the_whole_element() {
        let rho = 3.0;
        for (kind, offset) in KINDS.into_iter().flat_map(|k| [(k, 0.0), (k, 0.5)]) {
            let xyz = cylinder(kind);
            let shell = CurvedShell::new(kind, &xyz, section(offset)).unwrap();
            // The skewed patch spans 0.8 of angle at every s: area R Δφ Δs = 2 × 0.8 × 2, or half.
            let area = if kind == ElementKind::Tri6 { 1.6 } else { 3.2 };
            assert!((shell.area() / area - 1.0).abs() < 1e-3, "{}", shell.area());
            let total = rho * THICKNESS * shell.area();
            let m = shell.mass(rho).unwrap();
            for i in 0..m.n {
                for j in 0..m.n {
                    assert!((m.get(i, j) - m.get(j, i)).abs() < 1e-14, "{i} {j}");
                }
            }
            for d in 0..3 {
                let moved = rigid(&xyz, d);
                let carried: f64 = m.mul_vec(&moved).iter().zip(&moved).map(|(a, b)| a * b).sum();
                assert!((carried - total).abs() < 1e-12 * total, "{carried} against {total}");
                let lumped: f64 = shell.lumped_mass(rho).unwrap().iter().skip(d).step_by(6).sum();
                assert!((lumped - total).abs() < 1e-12 * total, "{lumped} against {total}");
            }
            assert!(shell.lumped_mass(rho).unwrap().iter().all(|v| *v > 0.0));
            let f = shell.body_force([0.0, 0.0, -2.0]).unwrap();
            let fz: f64 = f.iter().skip(2).step_by(6).sum();
            assert!((fz + 2.0 * THICKNESS * shell.area()).abs() < 1e-12, "{fz}");
            // The resultant's work on a small turn is that of the force at the mid-surface.
            let turn = rigid(&xyz, 4);
            let work: f64 = f.iter().zip(&turn).map(|(a, b)| a * b).sum();
            let mut want = 0.0;
            for q in shell.rule().points() {
                let p = shell.point(q.xi[0], q.xi[1]).unwrap();
                let mut x = scale(p.director, shell.section().eccentricity);
                for (n, node) in p.n.iter().zip(&xyz) {
                    x = add(x, scale(*node, *n));
                }
                want += p.area * q.weight * -2.0 * THICKNESS * cross([0.0, 1.0, 0.0], x)[2];
            }
            assert!((work - want).abs() < 1e-12 * want.abs().max(1.0), "{work} against {want}");
        }
    }

    /// A parabolic strip that grows alike in all directions is not sheared. Its interpolated directors lean off the
    /// normal between the nodes, so the covariant shears alone, 0.001 D · x,α, are not nil there; with the membrane
    /// strain along the director's lean what is left falls with the cube of the element's size.
    #[test]
    fn a_uniform_growth_shears_a_curved_element_little() {
        let sheared = |h: f64| {
            let xyz = mapped(ElementKind::Quad8, |r, s| [h * r, h * s, 0.5 * h * h * r * r]);
            let shell = CurvedShell::new(ElementKind::Quad8, &xyz, section(0.0)).unwrap();
            let (b, _) = shell.operator(&shell.tying().unwrap(), 0.6f64.sqrt(), 0.0).unwrap();
            let u: Vec<f64> = xyz.iter().flat_map(|x| [0.001 * x[0], 0.001 * x[1], 0.001 * x[2], 0.0, 0.0, 0.0]).collect();
            [6, 7].map(|row: usize| b[row].iter().zip(&u).map(|(b, u)| b * u).sum::<f64>().abs())
        };
        let ([coarse, across], [fine, _]) = (sheared(1.0), sheared(0.5));
        assert!(coarse < 6e-5 && across < 1e-12, "{coarse} {across}");
        assert!(fine < coarse / 7.0, "{coarse} {fine}");
    }

    /// A cylinder's wall that grows by w: the hoop strain is w / R, so N_φ = E t w / (R (1 − ν²))
    /// and N_y = ν N_φ, the same at every node in the axes that follow the surface.
    #[test]
    fn section_forces_follow_the_curved_surface() {
        let (radius, w) = (2.0, 0.01);
        for kind in KINDS {
            let xyz = mapped(kind, |r, s| [radius * (0.2 * r).sin(), s, radius * (0.2 * r).cos()]);
            let shell = CurvedShell::new(kind, &xyz, section(0.0)).unwrap();
            let u: Vec<f64> = xyz.iter().flat_map(|x| [w * x[0] / radius, 0.0, w * x[2] / radius, 0.0, 0.0, 0.0]).collect();
            let r = shell.stresses(&u).unwrap();
            let hoop = YOUNG * THICKNESS * w / (radius * (1.0 - POISSON * POISSON));
            assert_eq!((r.forces.len(), r.top.len(), r.middle.len(), r.bottom.len()), (xyz.len(), xyz.len(), xyz.len(), xyz.len()));
            for (f, x) in r.forces.iter().zip(&xyz) {
                assert!((f[0] - hoop).abs() < 0.025 * hoop && (f[1] - POISSON * hoop).abs() < 0.025 * hoop, "{f:?} against {hoop}");
                assert!(f[2].abs() < 1e-3 * hoop && f[6].abs() < 0.025 * hoop, "{f:?}");
                assert!(x.iter().all(|c| c.is_finite()));
            }
            // The forces at a node are in the axes the result gives for it: turned into global ones, the hoop force is
            // along the surface there, and the mid-surface stress times the thickness.
            assert_eq!(r.node_axes.len(), xyz.len());
            for ((f, axes), (s, x)) in r.forces.iter().zip(&r.node_axes).zip(r.middle.iter().zip(&xyz)) {
                let normal = [x[0] / radius, 0.0, x[2] / radius];
                assert!((dot(axes[2], normal).abs() - 1.0).abs() < 1e-3, "{axes:?} at {x:?}");
                let global = |i: usize, j: usize| {
                    let [a, b, _] = axes;
                    f[0] * a[i] * a[j] + f[1] * b[i] * b[j] + f[2] * (a[i] * b[j] + b[i] * a[j])
                };
                for (v, (i, j)) in s.iter().zip([(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]) {
                    assert!((v * THICKNESS - global(i, j)).abs() < 0.025 * hoop, "{i}{j}: {s:?} against {f:?}");
                }
            }
            // The hoop stress turns with the surface: at node i it is along (cos φ, 0, −sin φ).
            for (s, x) in r.middle.iter().zip(&xyz) {
                let (c, d) = (x[2] / radius, -x[0] / radius);
                let along = s[0] * c * c + s[2] * d * d + 2.0 * s[4] * c * d;
                assert!((along * THICKNESS - hoop).abs() < 0.025 * hoop, "{s:?}");
            }
        }
    }

    /// No motion of a curved element with an offset has a kinetic energy of zero or less.
    #[test]
    fn every_motion_has_kinetic_energy() {
        for (kind, xyz) in KINDS.into_iter().flat_map(|k| [distorted(k), cylinder(k), saddle(k)].map(|x| (k, x))) {
            for offset in [0.0, 0.5] {
                let mass = CurvedShell::new(kind, &xyz, section(offset)).unwrap().mass(3.0).unwrap();
                assert_eq!(free_motions(&mass), 0, "offset {offset}");
            }
        }
    }

    /// The stresses at a node do not depend on where the element's numbering starts.
    #[test]
    fn stresses_do_not_depend_on_the_numbering() {
        for (kind, xyz) in KINDS.into_iter().flat_map(|k| [distorted(k), cylinder(k), saddle(k)].map(|x| (k, x))) {
            let turned: &[usize] = if kind == ElementKind::Tri6 { &[1, 2, 0, 4, 5, 3] } else { &[1, 2, 3, 0, 5, 6, 7, 4] };
            let values = |x: &[f64; 3]| [x[1] * x[2], x[0] * x[0], x[0] - x[1] * x[1], 0.3 * x[1], x[2] - x[0], x[0] * x[1]];
            let stresses = |xyz: &[[f64; 3]]| {
                let u: Vec<f64> = xyz.iter().flat_map(values).collect();
                CurvedShell::new(kind, xyz, section(0.02)).unwrap().stresses(&u).unwrap()
            };
            let again: Vec<[f64; 3]> = turned.iter().map(|&i| xyz[i]).collect();
            let (one, two) = (stresses(&xyz), stresses(&again));
            for (a, b) in [(&one.top, &two.top), (&one.middle, &two.middle), (&one.bottom, &two.bottom)] {
                let largest = a.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
                for (b, &i) in b.iter().zip(turned) {
                    assert!(a[i].iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-9 * largest), "node {i}: {:?} and {b:?}", a[i]);
                }
            }
        }
    }

    /// An element that folds over only between the points it is integrated at is refused.
    #[test]
    fn a_fold_between_the_points_is_refused() {
        let plane = [[-0.5, -1.1], [1.3, -0.8], [1.5, 1.1], [-1.5, 1.4], [-0.3, -0.3], [2.0, 0.5], [0.7, 0.6], [-1.3, -0.4]];
        let xyz: Vec<[f64; 3]> = plane.iter().map(|p| [p[0], p[1], 0.0]).collect();
        assert!(CurvedShell::new(ElementKind::Quad8, &xyz, section(0.0)).is_err());
    }

    /// A surface that is a graph over the plane, so it never folds, but whose interpolated director leans past
    /// its tangent plane between the points the element is integrated and tied at, is refused: the volume about
    /// it is inside out there.
    #[test]
    fn a_volume_inverted_between_the_points_is_refused() {
        let height = |r: f64, s: f64| -2.0 * r * r - s * s - 2.0 * r * s + 2.0 * r * r * s + r * s * s;
        let raised = |scale: f64| Basis::Quad8.nodes().iter().map(|n| [n[0], n[1], scale * height(n[0], n[1])]).collect::<Vec<[f64; 3]>>();
        assert!(CurvedShell::new(ElementKind::Quad8, &raised(1.0), section(0.0)).is_err());
        assert!(CurvedShell::new(ElementKind::Quad8, &raised(0.1), section(0.0)).is_ok());
    }

    /// The dual vectors of tangents almost in line: their metric's determinant rounds to zero.
    #[test]
    fn the_dual_basis_of_a_sliver_keeps_its_digits() {
        let (a, b) = ([1.0, 0.0, 0.0], [1.0, 1e-9, 0.0]);
        let [r, s] = dual(a, b).unwrap();
        for (got, want) in [(dot(r, a), 1.0), (dot(r, b), 0.0), (dot(s, a), 0.0), (dot(s, b), 1.0)] {
            assert!((got - want).abs() < 1e-6, "{got} for {want}");
        }
        assert!(dual(a, a).is_none());
    }

    /// An element whose area is small but above zero inside, x = r and y = s ((r − ½)² + 0.05), is no fold.
    #[test]
    fn a_narrow_waist_is_no_fold() {
        let xyz: Vec<[f64; 3]> = Basis::Quad8.nodes().iter().map(|n| [n[0], n[1] * ((n[0] - 0.5) * (n[0] - 0.5) + 0.05), 0.0]).collect();
        assert!(CurvedShell::new(ElementKind::Quad8, &xyz, section(0.0)).is_ok());
        // The same of a triangle: x = (r − ½)² − (s + 0.4)², y = 2 (r − ½)(s + 0.4).
        let xyz: Vec<[f64; 3]> =
            Basis::Tri6.nodes().iter().map(|n| (n[0] - 0.5, n[1] + 0.4)).map(|(r, s)| [r * r - s * s, 2.0 * r * s, 0.0]).collect();
        assert!(CurvedShell::new(ElementKind::Tri6, &xyz, section(0.0)).is_ok());
    }

    /// Normals that are opposite within an element give an error for its stresses, not a NaN.
    #[test]
    fn opposite_normals_are_refused() {
        let (up, down) = ([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]]);
        assert!(carried(&[1.0; 8], &up, &down).is_err());
        assert_eq!(carried(&[1.0; 8], &up, &up).unwrap(), [1.0; 8]);
    }

    #[test]
    fn hostile_elements_are_refused() {
        for kind in KINDS {
            let good = distorted(kind);
            let refused = |xyz: &[[f64; 3]]| CurvedShell::new(kind, xyz, section(0.0)).is_err();
            assert!(!refused(&good) && refused(&good[1..]) && refused(&vec![[0.0; 3]; good.len()]));
            let line: Vec<[f64; 3]> = (0..good.len() as u32).map(|i| [f64::from(i), 0.0, 0.0]).collect();
            assert!(refused(&line));
            // A mid-side node pushed through the opposite side folds the surface over.
            let mut folded = good.clone();
            folded[good.len() / 2] = [0.0, 3.0, 0.0];
            assert!(refused(&folded));
            let mut broken = good.clone();
            broken[2][1] = f64::NAN;
            assert!(refused(&broken));
            assert!(CurvedShell::new(ElementKind::Quad4, &good[..4], section(0.0)).is_err());
            let shell = CurvedShell::new(kind, &good, section(0.0)).unwrap();
            assert!(shell.stresses(&[0.0; 24]).is_err());
        }
    }
}
