//! Finite-rotation shells: the four-node MITC4 and three-node MITC3 elements in a total Lagrangian
//! formulation, the nonlinear counterpart of [`crate::shell`].
//!
//! - **Kinematics.** A degenerated-continuum (Reissner–Mindlin) shell with one director per node
//!   (E. N. Dvorkin, K.-J. Bathe, *A continuum mechanics based four-node shell element for general
//!   nonlinear analysis*, Engineering Computations 1(1):77–88, 1984; J. C. Simo, D. D. Fox, M. S.
//!   Rifai, *On a stress resultant geometrically exact shell model*, parts I–III, CMAME 72:267–304
//!   (1989), 73:53–92 (1989), 79:21–70 (1990)): x(r, s, z) = Σ Nᵢ xᵢ + z Σ Nᵢ dᵢ, with xᵢ = Xᵢ + uᵢ
//!   and dᵢ = Qᵢ Dᵢ, Qᵢ ∈ SO(3) the node's rotation. The reference surface is the isoparametric
//!   surface through the nodes, not its mean plane, and Dᵢ is the element's own unit normal of that
//!   surface at the node. Elements meeting at a fold therefore need no common director: they share
//!   the node's rotation, which keeps the angle between them.
//! - **Strains.** The Green–Lagrange strains linear in z, in Cartesian axes (e₁, e₂) tangent to
//!   the reference surface at each integration point: membrane ε_αβ = ½ (x,α · x,β − X,α · X,β),
//!   curvature κ_αβ = ½ (x,α · d,β + x,β · d,α) − (reference), transverse shear γ_α = x,α · d −
//!   X,α · D. The z² terms and the change of the surface's metric through the thickness are left
//!   out, which is right for shells thin against their radii of curvature.
//! - **Transverse shear.** The covariant components x,r · d and x,s · d are sampled at the tying
//!   points of MITC4 (Dvorkin & Bathe 1984) and MITC3 (P.-S. Lee, K.-J. Bathe, *Development of MITC
//!   isotropic triangular shell finite elements*, Computers & Structures 82:945–962, 2004), the
//!   same points as the linear element's.
//! - **Drilling.** The rotation about the normal is tied to the membrane's in-plane rotation (T. J.
//!   R. Hughes, F. Brezzi, *On drilling degrees of freedom*, CMAME 72(1):105–121, 1989) through
//!   ½ (x,₁ · t₂ − x,₂ · t₁), t_α = Σ Nᵢ Qᵢ e_α. A rigid rotation turns x,α and t_α together, so the
//!   measure is zero under one of any size; its linear part is ω − θ_z, the linear element's. The
//!   modulus is the linear element's too ([`crate::shell::DRILLING`]).
//! - **One structure for every strain.** With the element's vectors y = (xᵢ, Qᵢ E₁, Qᵢ E₂, Qᵢ E₃)
//!   (E_k the global axes), each strain is a quadratic form ½ Σ_ab g_ab (y_a · y_b) − (reference)
//!   whose coefficients g depend on the reference geometry alone. The tying points only combine
//!   such forms. Values, first and second derivatives come from the same g, so the tangent is the
//!   exact one.
//! - **Rotations and the tangent.** The unknowns are spatial spins: Q ← exp([δθ]×) Q (J. C. Simo, L.
//!   Vu-Quoc, CMAME 58(1):79–116, 1986). Spins are increments from the current state, so no total
//!   rotation is singular (A. Ibrahimbegović, *On the choice of finite rotation parameters*, CMAME
//!   149:49–71, 1997). Internal moments are the work-conjugate spatial moments. The matrix returned
//!   is the second derivative of the strain energy along exp([δθ]×) Q at δθ = 0, which is symmetric;
//!   the derivative of the moments differs from it by −½ [mᵢ]× on each node's rotations, mᵢ the
//!   node's internal moment (J. C. Simo, *The (symmetric) Hessian for geometrically nonlinear models
//!   in solid mechanics*, CMAME 96(2):189–200, 1992). Summed over a node's elements that skew part
//!   vanishes at equilibrium unless an external moment acts on the node, so Newton's iteration on the
//!   symmetric matrix keeps its quadratic rate; the solver adds it at the nodes that carry one.
//! - **Material.** St Venant–Kirchhoff in plane stress, integrated through the thickness in closed
//!   form (the linear element's A, B, D and shear stiffness): large rotations with small strains.
//! - **Stresses.** The second Piola–Kirchhoff resultants pushed forward with the deformed surface,
//!   σ = (1/j) Σ S_αβ x,α ⊗ x,β, j = |x,₁ × x,₂|, the thickness unchanged.

use fieldcraft_model::ElementKind;

use crate::dense::Matrix;
use crate::frame::{Axes, Vec3, cross, dot, norm, sub, unit};
use crate::rotation::{IDENTITY, Mat3, transpose};
use crate::shell::{DRILLING, NODE_DOFS, Shell, ShellSection, ShellStress, shape};
use crate::{Error, Result};

/// Most vectors of an element: the position and the three rotated global axes of each node.
const VECTORS: usize = 16;
/// Vectors per node.
const PER_NODE: usize = 4;
/// Most degrees of freedom of an element.
const DOFS: usize = 24;
/// Generalized strains: ε₁₁, ε₂₂, 2ε₁₂, κ₁₁, κ₂₂, 2κ₁₂, γ₁, γ₂ and the drilling measure.
const STRAINS: usize = 9;

/// A linear form Σ c_a y_a over the element's vectors.
type Form = [f64; VECTORS];
/// The symmetric coefficients g of a quadratic form ½ Σ g_ab (y_a · y_b).
type Quadratic = [[f64; VECTORS]; VECTORS];
/// The element's vectors.
type Vectors = [Vec3; VECTORS];

const NO_FORM: Form = [0.0; VECTORS];
const NO_QUADRATIC: Quadratic = [[0.0; VECTORS]; VECTORS];

/// target += c (a · b), as a quadratic form of the vectors behind `a` and `b`.
fn add_product(target: &mut Quadratic, c: f64, a: &Form, b: &Form) {
    for (i, row) in target.iter_mut().enumerate() {
        let (ai, bi) = (c * a[i], c * b[i]);
        if ai == 0.0 && bi == 0.0 {
            continue;
        }
        for (j, x) in row.iter_mut().enumerate() {
            *x += ai * b[j] + bi * a[j];
        }
    }
}

/// target += c g.
fn add_scaled(target: &mut Quadratic, c: f64, g: &Quadratic) {
    for (row, from) in target.iter_mut().zip(g) {
        for (x, v) in row.iter_mut().zip(from) {
            *x += c * v;
        }
    }
}

/// Σ_b g_ab y_b for every a.
fn gradient(g: &Quadratic, y: &Vectors) -> Vectors {
    let mut out = [[0.0; 3]; VECTORS];
    for (o, row) in out.iter_mut().zip(g) {
        for (c, v) in row.iter().zip(y) {
            if *c != 0.0 {
                for k in 0..3 {
                    o[k] += c * v[k];
                }
            }
        }
    }
    out
}

/// ½ Σ g_ab (y_a · y_b) from `gradient(g, y)`.
fn value(gy: &Vectors, y: &Vectors) -> f64 {
    0.5 * gy.iter().zip(y).map(|(a, b)| dot(*a, *b)).sum::<f64>()
}

/// The internal forces and moments of a finite-rotation shell or beam element (six per node: a force, a spatial moment) and
/// its symmetric tangent.
#[derive(Debug, Clone)]
pub struct FiniteResponse {
    pub force: Vec<f64>,
    pub tangent: Option<Matrix>,
}

/// The strains' coefficients at a point of the element.
struct PointForms {
    strain: [Quadratic; STRAINS],
    /// The derivatives of the position along e₁ and e₂, and the interpolated director.
    tangent: [Form; 2],
    director: Form,
    /// The reference surface's area per unit of the parameters.
    area: f64,
}

/// The deformed surface at a point: its tangents along e₁ and e₂, the director and the area ratio.
/// Refuses a surface that has collapsed or turned over against its director: the strains, quadratic
/// in the tangents, cannot tell a reflected element from an undeformed one.
fn deformed_surface(forms: &PointForms, y: &Vectors) -> Result<([Vec3; 2], Vec3, f64)> {
    let combine = |f: &Form| {
        let mut v = [0.0; 3];
        for (c, x) in f.iter().zip(y) {
            for k in 0..3 {
                v[k] += c * x[k];
            }
        }
        v
    };
    let t = [combine(&forms.tangent[0]), combine(&forms.tangent[1])];
    let d = combine(&forms.director);
    let normal = cross(t[0], t[1]);
    let j = norm(normal);
    if !(j > 0.0 && j.is_finite() && dot(normal, d) > 0.0) {
        return Err(Error::Degenerate("a shell element's deformed surface has collapsed or turned over".into()));
    }
    Ok((t, d, j))
}

/// A finite-rotation shell element.
#[derive(Debug, Clone)]
pub struct FiniteShell {
    kind: ElementKind,
    nodes: usize,
    /// The nodes from the first one: the strains are quadratic in the positions, so a distant origin would cancel in them.
    xyz: [Vec3; 4],
    /// The element's unit normal at each node.
    directors: [Vec3; 4],
    /// The direction whose projection on the surface is e₁.
    along: Vec3,
    section: ShellSection,
}

impl FiniteShell {
    pub fn new(kind: ElementKind, xyz: &[[f64; 3]], section: ShellSection) -> Result<FiniteShell> {
        // The linear element's checks: the kind, finite coordinates, convex, not strongly warped.
        let flat = Shell::new(kind, xyz, section)?;
        let nodes = xyz.len();
        let mut own = [[0.0; 3]; 4];
        for (o, x) in own.iter_mut().zip(xyz) {
            *o = sub(*x, xyz[0]);
        }
        let mut directors = [[0.0; 3]; 4];
        for i in 0..nodes {
            let normal = cross(sub(own[(i + 1) % nodes], own[i]), sub(own[(i + nodes - 1) % nodes], own[i]));
            directors[i] = unit(normal).ok_or_else(|| Error::Degenerate(format!("a {} shell element has a collapsed corner", kind.name())))?;
        }
        Ok(FiniteShell { kind, nodes, xyz: own, directors, along: flat.axes()[0], section })
    }

    /// The linear form Σ wᵢ xᵢ.
    fn positions(&self, w: [f64; 4]) -> Form {
        let mut f = NO_FORM;
        for i in 0..self.nodes {
            f[PER_NODE * i] = w[i];
        }
        f
    }

    /// The linear form Σ wᵢ Qᵢ vᵢ.
    fn rotated(&self, w: [f64; 4], v: [Vec3; 4]) -> Form {
        let mut f = NO_FORM;
        for i in 0..self.nodes {
            for k in 0..3 {
                f[PER_NODE * i + 1 + k] = w[i] * v[i][k];
            }
        }
        f
    }

    /// The covariant transverse shear x,r · d (`along` 0) or x,s · d (1) at (r, s).
    fn covariant(&self, r: f64, s: f64, along: usize) -> Quadratic {
        let (n, d) = shape(self.kind, r, s);
        let mut g = NO_QUADRATIC;
        add_product(&mut g, 1.0, &self.positions(d.map(|di| di[along])), &self.rotated(n, self.directors));
        g
    }

    /// The covariant shears at the tying points: quad4 r at (0, ±1) and s at (±1, 0); tri3 r at
    /// (½, 0), s at (0, ½) and the combination c of Lee & Bathe.
    fn tying(&self) -> [Quadratic; 4] {
        if self.kind == ElementKind::Tri3 {
            let (first, second) = (self.covariant(0.5, 0.0, 0), self.covariant(0.0, 0.5, 1));
            let mut c = self.covariant(0.5, 0.5, 0);
            add_scaled(&mut c, -1.0, &first);
            add_scaled(&mut c, -1.0, &self.covariant(0.5, 0.5, 1));
            add_scaled(&mut c, 1.0, &second);
            [first, second, c, NO_QUADRATIC]
        } else {
            [self.covariant(0.0, 1.0, 0), self.covariant(0.0, -1.0, 0), self.covariant(1.0, 0.0, 1), self.covariant(-1.0, 0.0, 1)]
        }
    }

    /// The strains' coefficients at (r, s).
    fn forms(&self, tying: &[Quadratic; 4], r: f64, s: f64) -> Result<PointForms> {
        let degenerate = || Error::Degenerate(format!("a {} shell element is inverted or degenerate", self.kind.name()));
        let (n, d) = shape(self.kind, r, s);
        let mut g = [[0.0; 3]; 2];
        for (x, di) in self.xyz.iter().zip(&d).take(self.nodes) {
            for a in 0..2 {
                for k in 0..3 {
                    g[a][k] += di[a] * x[k];
                }
            }
        }
        let normal = cross(g[0], g[1]);
        let area = norm(normal);
        let e3 = unit(normal).ok_or_else(degenerate)?;
        let along = dot(self.along, e3);
        let e1 = unit(sub(self.along, e3.map(|c| c * along))).ok_or_else(degenerate)?;
        let e2 = cross(e3, e1);
        let j = [[dot(g[0], e1), dot(g[0], e2)], [dot(g[1], e1), dot(g[1], e2)]];
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if !(det > 0.0 && det.is_finite()) {
            return Err(degenerate());
        }
        let inv = [[j[1][1] / det, -j[0][1] / det], [-j[1][0] / det, j[0][0] / det]];
        // ∂Nᵢ/∂e_α.
        let dx: [[f64; 4]; 2] = [0, 1].map(|a| d.map(|di| inv[a][0] * di[0] + inv[a][1] * di[1]));
        let a = dx.map(|w| self.positions(w));
        let b = dx.map(|w| self.rotated(w, self.directors));
        let t = [e1, e2].map(|e| self.rotated(n, [e; 4]));
        let mut strain = [NO_QUADRATIC; STRAINS];
        add_product(&mut strain[0], 0.5, &a[0], &a[0]);
        add_product(&mut strain[1], 0.5, &a[1], &a[1]);
        add_product(&mut strain[2], 1.0, &a[0], &a[1]);
        add_product(&mut strain[3], 1.0, &a[0], &b[0]);
        add_product(&mut strain[4], 1.0, &a[1], &b[1]);
        add_product(&mut strain[5], 1.0, &a[0], &b[1]);
        add_product(&mut strain[5], 1.0, &a[1], &b[0]);
        // The assumed covariant shears, each a combination of two tying points.
        let assumed = if self.kind == ElementKind::Tri3 {
            [[(0, 1.0), (2, s)], [(1, 1.0), (2, -r)]]
        } else {
            [[(0, 0.5 * (1.0 + s)), (1, 0.5 * (1.0 - s))], [(2, 0.5 * (1.0 + r)), (3, 0.5 * (1.0 - r))]]
        };
        for alpha in 0..2 {
            for (c, terms) in assumed.iter().enumerate() {
                for (point, w) in terms {
                    add_scaled(&mut strain[6 + alpha], inv[alpha][c] * w, &tying[*point]);
                }
            }
        }
        add_product(&mut strain[8], 0.5, &a[0], &t[1]);
        add_product(&mut strain[8], -0.5, &a[1], &t[0]);
        Ok(PointForms { strain, tangent: a, director: self.rotated(n, self.directors), area })
    }

    /// The element's vectors at nodal displacements `u` and rotations `q`, the positions from the first node's.
    fn vectors(&self, u: &[Vec3], q: &[Mat3]) -> Vectors {
        let mut y = [[0.0; 3]; VECTORS];
        let first = u.first().copied().unwrap_or_default();
        for i in 0..self.nodes {
            let (ui, qi) = (u.get(i).copied().unwrap_or_default(), q.get(i).copied().unwrap_or(IDENTITY));
            y[PER_NODE * i] = [0, 1, 2].map(|k| self.xyz[i][k] + (ui[k] - first[k]));
            for k in 0..3 {
                y[PER_NODE * i + 1 + k] = [qi[0][k], qi[1][k], qi[2][k]];
            }
        }
        y
    }

    /// Refuses a deformed element that has turned over against its director anywhere: it can do so with every integration
    /// point still the right way up. The triangle's normal is constant and its director linear, so its corners decide. The
    /// quad's product of the two is quadratic in each parameter, and [`positive`] bounds it between the points as well.
    fn upright(&self, y: &Vectors) -> Result<()> {
        let volume = |r: f64, s: f64| {
            let (n, dn) = shape(self.kind, r, s);
            let (mut t, mut d) = ([[0.0; 3]; 2], [0.0; 3]);
            for (j, (w, nj)) in dn.iter().zip(&n).enumerate().take(self.nodes) {
                for k in 0..3 {
                    t[0][k] += w[0] * y[PER_NODE * j][k];
                    t[1][k] += w[1] * y[PER_NODE * j][k];
                    for m in 0..3 {
                        d[k] += nj * self.directors[j][m] * y[PER_NODE * j + 1 + m][k];
                    }
                }
            }
            dot(cross(t[0], t[1]), d)
        };
        let upright = if self.kind == ElementKind::Tri3 {
            [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]].iter().all(|p| volume(p[0], p[1]) > 0.0)
        } else {
            // Its Bernstein coefficients, from its values at −1, 0 and 1.
            let coefficients = |[a, m, b]: [f64; 3]| [a, 2.0 * m - 0.5 * (a + b), b];
            let rows = [-1.0, 0.0, 1.0].map(|r| coefficients([-1.0, 0.0, 1.0].map(|s| volume(r, s))));
            positive(&transpose(&transpose(&rows).map(coefficients)), HALVINGS)
        };
        if upright { Ok(()) } else { Err(Error::Degenerate("a shell element's deformed surface has turned over".into())) }
    }

    /// Checks the number of nodal values and that they are finite.
    fn check(&self, u: &[Vec3], q: &[Mat3]) -> Result<()> {
        if u.len() != self.nodes || q.len() != self.nodes {
            return Err(Error::Invalid(format!("{} displacements and {} rotations for a shell element with {} nodes", u.len(), q.len(), self.nodes)));
        }
        if u.iter().flatten().chain(q.iter().flatten().flatten()).any(|v| !v.is_finite()) {
            return Err(Error::Degenerate("a shell element's displacements or rotations are not finite".into()));
        }
        Ok(())
    }

    /// The section's stiffness over the generalized strains.
    fn stiffness(&self) -> [[f64; STRAINS]; STRAINS] {
        let mut c = [[0.0; STRAINS]; STRAINS];
        for (row, from) in c.iter_mut().zip(&self.section.abd()) {
            row[..6].copy_from_slice(from);
        }
        c[6][6] = self.section.shear();
        c[7][7] = self.section.shear();
        c[8][8] = DRILLING * self.section.shear_modulus() * self.section.thickness;
        c
    }

    /// The internal forces and spatial moments at nodal displacements `u` and rotations `q`, and
    /// the symmetric tangent (6 per node, node by node, in global axes) when `tangent`.
    pub fn response(&self, u: &[Vec3], q: &[Mat3], tangent: bool) -> Result<FiniteResponse> {
        self.check(u, q)?;
        let y = self.vectors(u, q);
        self.upright(&y)?;
        let y0 = self.vectors(&[[0.0; 3]; 4], &[IDENTITY; 4]);
        let size = NODE_DOFS * self.nodes;
        let c = self.stiffness();
        let tying = self.tying();
        let mut material = [[0.0; DOFS]; DOFS];
        // Σ w S g, and Σ w S g y: the energy's derivatives along the vectors.
        let mut stressed = NO_QUADRATIC;
        let mut along = [[0.0; 3]; VECTORS];
        for p in flat_rule(self.kind).points() {
            let forms = self.forms(&tying, p.xi[0], p.xi[1])?;
            deformed_surface(&forms, &y)?;
            let w = forms.area * p.weight;
            let gradients: [Vectors; STRAINS] = std::array::from_fn(|a| gradient(&forms.strain[a], &y));
            let strain: [f64; STRAINS] = std::array::from_fn(|a| value(&gradients[a], &y) - value(&gradient(&forms.strain[a], &y0), &y0));
            let stress: [f64; STRAINS] = std::array::from_fn(|a| (0..STRAINS).map(|b| c[a][b] * strain[b]).sum());
            for (gy, s) in gradients.iter().zip(&stress) {
                for (o, v) in along.iter_mut().zip(gy) {
                    for k in 0..3 {
                        o[k] += w * s * v[k];
                    }
                }
            }
            if !tangent {
                continue;
            }
            for (g, s) in forms.strain.iter().zip(&stress) {
                add_scaled(&mut stressed, w * s, g);
            }
            let b: [[f64; DOFS]; STRAINS] = std::array::from_fn(|a| self.virtual_motion(&gradients[a], &y));
            let cb: [[f64; DOFS]; STRAINS] = std::array::from_fn(|a| std::array::from_fn(|j| (0..STRAINS).map(|m| c[a][m] * b[m][j]).sum()));
            for i in 0..size {
                for j in i..size {
                    material[i][j] += w * (0..STRAINS).map(|a| b[a][i] * cb[a][j]).sum::<f64>();
                }
            }
        }
        let force = self.virtual_motion(&along, &y);
        if force.iter().any(|v| !v.is_finite()) {
            return Err(Error::Degenerate("a shell element's internal forces are not finite".into()));
        }
        let tangent = tangent.then(|| {
            self.geometric(&stressed, &along, &y, &mut material);
            let mut k = Matrix::zeros(size);
            for i in 0..size {
                for j in i..size {
                    let v = material[i][j];
                    k.add(i, j, v);
                    if i != j {
                        k.add(j, i, v);
                    }
                }
            }
            k
        });
        if tangent.as_ref().is_some_and(|k| k.data.iter().any(|v| !v.is_finite())) {
            return Err(Error::Degenerate("a shell element's stiffness is not finite".into()));
        }
        Ok(FiniteResponse { force: force[..size].to_vec(), tangent })
    }

    /// Σ_a f_a · δy_a as a row over the nodal motions, with δx = δu and δ(Q E_k) = δθ × Q E_k.
    fn virtual_motion(&self, f: &Vectors, y: &Vectors) -> [f64; DOFS] {
        let mut row = [0.0; DOFS];
        for i in 0..self.nodes {
            for k in 0..3 {
                row[NODE_DOFS * i + k] = f[PER_NODE * i][k];
            }
            for axis in 1..PER_NODE {
                let m = cross(y[PER_NODE * i + axis], f[PER_NODE * i + axis]);
                for k in 0..3 {
                    row[NODE_DOFS * i + 3 + k] += m[k];
                }
            }
        }
        row
    }

    /// Adds the geometric stiffness to the upper triangle of `k`: the stressed quadratic form on
    /// pairs of virtual motions, and the second derivative of each rotated axis,
    /// δ²q = ½ (δθ × (δθ × q) + …), against the derivative `along` it.
    fn geometric(&self, stressed: &Quadratic, along: &Vectors, y: &Vectors, k: &mut [[f64; DOFS]; DOFS]) {
        for i in 0..self.nodes {
            for j in i..self.nodes {
                let (oi, oj) = (PER_NODE * i, PER_NODE * j);
                let mut block = [[0.0; NODE_DOFS]; NODE_DOFS];
                for c in 0..3 {
                    block[c][c] = stressed[oi][oj];
                }
                // δx_i · (δθ_j × v) with v = Σ s q_j, and (δθ_i × v) · δx_j.
                let (mut vj, mut vi) = ([0.0; 3], [0.0; 3]);
                for a in 1..PER_NODE {
                    for c in 0..3 {
                        vj[c] += stressed[oi][oj + a] * y[oj + a][c];
                        vi[c] += stressed[oi + a][oj] * y[oi + a][c];
                    }
                }
                let (sj, si) = (crate::rotation::skew(&vj), crate::rotation::skew(&vi));
                for r in 0..3 {
                    for c in 0..3 {
                        block[r][3 + c] = -sj[r][c];
                        block[3 + r][c] = si[r][c];
                    }
                }
                // (δθ_i × p) · (δθ_j × q) = δθ_i · [(p · q) I − q pᵀ] δθ_j.
                for a in 1..PER_NODE {
                    for b in 1..PER_NODE {
                        let s = stressed[oi + a][oj + b];
                        if s == 0.0 {
                            continue;
                        }
                        let (p, q) = (y[oi + a], y[oj + b]);
                        let pq = dot(p, q);
                        for r in 0..3 {
                            block[3 + r][3 + r] += s * pq;
                            for c in 0..3 {
                                block[3 + r][3 + c] -= s * q[r] * p[c];
                            }
                        }
                    }
                }
                if i == j {
                    for a in 1..PER_NODE {
                        let (f, q) = (along[oi + a], y[oi + a]);
                        let fq = dot(f, q);
                        for r in 0..3 {
                            block[3 + r][3 + r] -= fq;
                            for c in 0..3 {
                                block[3 + r][3 + c] += 0.5 * (f[r] * q[c] + q[r] * f[c]);
                            }
                        }
                    }
                }
                for r in 0..NODE_DOFS {
                    for c in 0..NODE_DOFS {
                        if i != j || c >= r {
                            k[NODE_DOFS * i + r][NODE_DOFS * j + c] += block[r][c];
                        }
                    }
                }
            }
        }
    }

    /// The section forces and surface stresses at the nodes, on the deformed element: its axes are
    /// those the linear element would take on the deformed nodes.
    pub fn stresses(&self, u: &[Vec3], q: &[Mat3]) -> Result<ShellStress> {
        self.check(u, q)?;
        let y = self.vectors(u, q);
        self.upright(&y)?;
        let y0 = self.vectors(&[[0.0; 3]; 4], &[IDENTITY; 4]);
        let axes = self.deformed_axes(&y)?;
        let tying = self.tying();
        // 8 section forces, then the bottom, middle and top stress tensors.
        let at = |r: f64, s: f64| -> Result<[f64; 26]> {
            let forms = self.forms(&tying, r, s)?;
            let g: [f64; 8] = std::array::from_fn(|a| value(&gradient(&forms.strain[a], &y), &y) - value(&gradient(&forms.strain[a], &y0), &y0));
            let (t, d, j) = deformed_surface(&forms, &y)?;
            Ok(self.pushed_forward(&g, t, d, j, &axes))
        };
        let nodal: Vec<[f64; 26]> = if self.kind == ElementKind::Tri3 {
            [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]].iter().map(|c| at(c[0], c[1])).collect::<Result<_>>()?
        } else {
            let g = 1.0 / 3f64.sqrt();
            let corners = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
            let gauss: Vec<[f64; 26]> = corners.iter().map(|c| at(c[0] * g, c[1] * g)).collect::<Result<_>>()?;
            corners
                .iter()
                .map(|c| {
                    let (n, _) = shape(self.kind, c[0] / g, c[1] / g);
                    std::array::from_fn(|k| n.iter().zip(&gauss).map(|(w, v)| w * v[k]).sum())
                })
                .collect()
        };
        if nodal.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Degenerate("a shell element's stresses are not finite".into()));
        }
        let mut out = ShellStress { axes, forces: Vec::new(), bottom: Vec::new(), middle: Vec::new(), top: Vec::new() };
        for v in &nodal {
            out.forces.push(std::array::from_fn(|k| v[k]));
            out.bottom.push(std::array::from_fn(|k| v[8 + k]));
            out.middle.push(std::array::from_fn(|k| v[14 + k]));
            out.top.push(std::array::from_fn(|k| v[20 + k]));
        }
        Ok(out)
    }

    /// The section forces in `axes` and the stresses at the section's bottom, middle and top, from
    /// the strains `g` and the deformed tangents `t`, director `d` and area ratio `j`.
    fn pushed_forward(&self, g: &[f64; 8], t: [Vec3; 2], d: Vec3, j: f64, axes: &Axes) -> [f64; 26] {
        let abd = self.section.abd();
        let mut n = [0.0; 6];
        for (o, row) in n.iter_mut().zip(&abd) {
            *o = row.iter().zip(g).map(|(a, b)| a * b).sum();
        }
        let shear = [self.section.shear() * g[6], self.section.shear() * g[7]];
        let mut out = [0.0; 26];
        // e_i · t_α.
        let along = [0, 1].map(|i| t.map(|v| dot(axes[i], v)));
        for (at, s) in [(0, [n[0], n[1], n[2]]), (3, [n[3], n[4], n[5]])] {
            for (slot, (a, b)) in [(0, 0), (1, 1), (0, 1)].into_iter().enumerate() {
                let (p, q) = (along[a], along[b]);
                out[at + slot] = (s[0] * p[0] * q[0] + s[1] * p[1] * q[1] + s[2] * (p[0] * q[1] + p[1] * q[0])) / j;
            }
        }
        for i in 0..2 {
            out[6 + i] = (shear[0] * along[i][0] + shear[1] * along[i][1]) / j;
        }
        let q = self.section.plane_stress();
        let (h, e) = (self.section.thickness, self.section.eccentricity);
        // The transverse shear stress is reported at mid-surface, 3/2 of its mean.
        for (at, z, peak) in [(8, e - h / 2.0, 0.0), (14, e, 1.5), (20, e + h / 2.0, 0.0)] {
            let strain = [g[0] + z * g[3], g[1] + z * g[4], g[2] + z * g[5]];
            let s: [f64; 3] = std::array::from_fn(|a| (0..3).map(|b| q[a][b] * strain[b]).sum());
            let txz = shear.map(|v| peak * v / h);
            for (slot, (a, b)) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)].into_iter().enumerate() {
                let mut v = s[0] * t[0][a] * t[0][b] + s[1] * t[1][a] * t[1][b] + s[2] * (t[0][a] * t[1][b] + t[1][a] * t[0][b]);
                for (tau, ta) in txz.iter().zip(&t) {
                    v += tau * (ta[a] * d[b] + d[a] * ta[b]);
                }
                out[at + slot] = v / j;
            }
        }
        out
    }

    /// The linear element's axes on the deformed nodes: the normal to the diagonals (or the
    /// triangle's), and the mean direction of the first and third edges.
    fn deformed_axes(&self, y: &Vectors) -> Result<Axes> {
        let p = |i: usize| y[PER_NODE * i];
        let (normal, along) = if self.nodes == 3 {
            (cross(sub(p(1), p(0)), sub(p(2), p(0))), sub(p(1), p(0)))
        } else {
            let along = sub([0, 1, 2].map(|k| p(1)[k] + p(2)[k]), [0, 1, 2].map(|k| p(0)[k] + p(3)[k]));
            (cross(sub(p(2), p(0)), sub(p(3), p(1))), along)
        };
        let collapsed = || Error::Degenerate("a shell element has collapsed".into());
        let e3 = unit(normal).ok_or_else(collapsed)?;
        let part = dot(along, e3);
        let e1 = unit(sub(along, e3.map(|c| c * part))).ok_or_else(collapsed)?;
        Ok([e1, cross(e3, e1), e3])
    }
}

/// The in-plane rule of the linear element.
fn flat_rule(kind: ElementKind) -> crate::quadrature::Rule {
    if kind == ElementKind::Tri3 { crate::quadrature::Rule::TriConical(2) } else { crate::quadrature::Rule::Quad(2) }
}

/// Most times [`positive`] halves its square: a polynomial still undecided then comes within about 4⁻⁸ of its size of zero.
const HALVINGS: usize = 8;

/// Whether a polynomial quadratic in each of two parameters is above zero on its whole square, from its Bernstein
/// coefficients `c` there. It lies between the least and the largest of them and takes the corner ones at the corners;
/// halving the square (de Casteljau) brings them to the polynomial's values (Farouki, "The Bernstein polynomial basis: a
/// centennial retrospective", Computer Aided Geometric Design 29, 2012). One that `halvings` do not decide is refused.
fn positive(c: &Mat3, halvings: usize) -> bool {
    let above = |v: f64| v > 0.0 && v.is_finite();
    if c.iter().flatten().all(|v| above(*v)) {
        return true;
    }
    if halvings == 0 || ![c[0][0], c[0][2], c[2][0], c[2][2]].into_iter().all(above) {
        return false;
    }
    let halves = |c: &Mat3| {
        let (mut low, mut high) = (*c, *c);
        for (k, [a, b, d]) in c.iter().copied().enumerate() {
            let middle = 0.25 * (a + 2.0 * b + d);
            low[k] = [a, 0.5 * (a + b), middle];
            high[k] = [middle, 0.5 * (b + d), d];
        }
        [low, high]
    };
    halves(c).iter().flat_map(|h| halves(&transpose(h))).all(|q| positive(&q, halvings - 1))
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::Elastic;

    use super::*;
    use crate::rotation::{apply, exp_so3, mul, skew};

    const STEEL: Elastic = Elastic::Isotropic { young: 210e3, poisson: 0.3 };
    const QUAD: [Vec3; 4] = [[0.0, 0.0, 0.0], [2.0, 0.2, 0.1], [2.3, 1.7, -0.1], [-0.2, 1.4, 0.15]];

    fn element(kind: ElementKind, xyz: &[Vec3]) -> FiniteShell {
        FiniteShell::new(kind, xyz, ShellSection::new(0.3, 0.2, &STEEL).unwrap()).unwrap()
    }

    fn cases() -> [(ElementKind, Vec<Vec3>); 2] {
        [(ElementKind::Quad4, QUAD.to_vec()), (ElementKind::Tri3, QUAD[..3].to_vec())]
    }

    fn largest(k: &Matrix) -> f64 {
        k.data.iter().fold(0.0, |m, v| m.max(v.abs()))
    }

    /// Several full turns about a skew axis, taken in increments: no force, no stress, and the
    /// tangent of the undeformed element turned with it.
    #[test]
    fn rigid_rotations_of_any_size_strain_nothing() {
        for (kind, xyz) in cases() {
            let e = element(kind, &xyz);
            let n = xyz.len();
            let rest = e.response(&vec![[0.0; 3]; n], &vec![IDENTITY; n], true).unwrap();
            assert!(rest.force.iter().all(|f| *f == 0.0), "{:?}", rest.force);
            let k0 = rest.tangent.unwrap();
            let scale = largest(&k0);
            let step = exp_so3([0.9, -0.5, 0.7]);
            let mut q = IDENTITY;
            for turn in 0..20 {
                q = mul(&step, &q);
                let u: Vec<Vec3> = xyz
                    .iter()
                    .map(|x| {
                        let r = apply(&q, x);
                        [0, 1, 2].map(|k| r[k] - x[k] + 3.0)
                    })
                    .collect();
                let r = e.response(&u, &vec![q; n], true).unwrap();
                assert!(r.force.iter().all(|f| f.abs() < 1e-12 * scale), "{kind:?} turn {turn}: {:?}", r.force);
                let k = r.tangent.unwrap();
                // K = T K₀ Tᵀ with T = diag(Q, Q, …).
                for a in 0..2 * n {
                    for b in 0..2 * n {
                        let block: Mat3 = std::array::from_fn(|i| std::array::from_fn(|j| k0.get(3 * a + i, 3 * b + j)));
                        let turned = mul(&mul(&q, &block), &transpose(&q));
                        for i in 0..3 {
                            for j in 0..3 {
                                assert!((k.get(3 * a + i, 3 * b + j) - turned[i][j]).abs() < 1e-12 * scale, "{kind:?} turn {turn}");
                            }
                        }
                    }
                }
                let s = e.stresses(&u, &vec![q; n]).unwrap();
                assert!(s.top.iter().chain(&s.bottom).flatten().all(|v| v.abs() < 1e-10 * 210e3));
            }
        }
    }

    /// An element far from the origin moved rigidly: the positions' size must not reach the strains.
    #[test]
    fn a_distant_origin_strains_nothing() {
        for (kind, xyz) in cases() {
            let n = xyz.len();
            let far: Vec<Vec3> = xyz.iter().map(|x| x.map(|c| c + 1e6)).collect();
            let e = element(kind, &far);
            let u = vec![[3.1, -2.7, 0.3]; n];
            assert!(e.response(&u, &vec![IDENTITY; n], false).unwrap().force.iter().all(|f| *f == 0.0), "{kind:?}");
            assert!(e.stresses(&u, &vec![IDENTITY; n]).unwrap().top.iter().flatten().all(|v| *v == 0.0), "{kind:?}");
        }
    }

    /// The matrix is the derivative of the forces along exp([δθ]×) Q but for the −½ [m]× of each
    /// node's own rotations.
    #[test]
    fn the_tangent_matches_central_differences() {
        let shift = [[0.05, -0.03, 0.08], [0.02, 0.07, -0.04], [-0.06, 0.01, 0.09], [0.03, 0.04, -0.02]];
        let turn = [[0.3, -0.2, 0.1], [0.25, -0.1, 0.35], [0.1, 0.2, 0.15], [0.4, -0.3, 0.2]];
        for (kind, xyz) in cases() {
            let e = element(kind, &xyz);
            let n = xyz.len();
            let (u, q): (Vec<Vec3>, Vec<Mat3>) = (shift[..n].to_vec(), turn[..n].iter().map(|t| exp_so3(*t)).collect());
            let r = e.response(&u, &q, true).unwrap();
            let k = r.tangent.unwrap();
            let scale = largest(&k);
            let h = 1e-6;
            for dof in 0..6 * n {
                let moved = |sign: f64| {
                    let (mut u, mut q) = (u.clone(), q.clone());
                    let (node, c) = (dof / 6, dof % 6);
                    if c < 3 {
                        u[node][c] += sign * h;
                    } else {
                        let mut t = [0.0; 3];
                        t[c - 3] = sign * h;
                        q[node] = mul(&exp_so3(t), &q[node]);
                    }
                    e.response(&u, &q, false).unwrap().force
                };
                let (plus, minus) = (moved(1.0), moved(-1.0));
                for row in 0..6 * n {
                    let mut want = (plus[row] - minus[row]) / (2.0 * h);
                    if row / 6 == dof / 6 && row % 6 >= 3 && dof % 6 >= 3 {
                        let i = 6 * (row / 6) + 3;
                        let m = skew(&[r.force[i], r.force[i + 1], r.force[i + 2]]);
                        want += 0.5 * m[row % 6 - 3][dof % 6 - 3];
                    }
                    assert!((k.get(row, dof) - want).abs() < 1e-7 * scale, "{kind:?} ({row}, {dof}): {} vs {want}", k.get(row, dof));
                    assert_eq!(k.get(row, dof), k.get(dof, row));
                }
            }
        }
    }

    /// On a flat element the tangent at rest is the linear element's stiffness, and small motions
    /// give its section forces and stresses.
    #[test]
    fn small_displacements_give_the_linear_element() {
        let tilt = |x: f64, y: f64| [x, 0.6 * y, 0.8 * y + 1.0];
        let quad = [tilt(0.0, 0.0), tilt(2.0, 0.2), tilt(2.3, 1.7), tilt(-0.2, 1.4)];
        for (kind, n) in [(ElementKind::Quad4, 4), (ElementKind::Tri3, 3)] {
            let section = ShellSection::new(0.3, 0.2, &STEEL).unwrap();
            let linear = Shell::new(kind, &quad[..n], section).unwrap();
            let e = element(kind, &quad[..n]);
            let k0 = linear.stiffness().unwrap();
            let k = e.response(&vec![[0.0; 3]; n], &vec![IDENTITY; n], true).unwrap().tangent.unwrap();
            let scale = largest(&k0);
            assert!(k.data.iter().zip(&k0.data).all(|(a, b)| (a - b).abs() < 1e-12 * scale), "{kind:?}");
            let motion: Vec<f64> = (0..6 * n).map(|i| 1e-7 * ((7 * i + 3) % 11) as f64).collect();
            let u: Vec<Vec3> = (0..n).map(|i| [0, 1, 2].map(|c| motion[6 * i + c])).collect();
            let q: Vec<Mat3> = (0..n).map(|i| exp_so3([3, 4, 5].map(|c| motion[6 * i + c]))).collect();
            let (a, b) = (e.stresses(&u, &q).unwrap(), linear.stresses(&motion).unwrap());
            for (x, y) in [(&a.top, &b.top), (&a.middle, &b.middle), (&a.bottom, &b.bottom)] {
                let size = y.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
                assert!(x.iter().flatten().zip(y.iter().flatten()).all(|(p, q)| (p - q).abs() < 1e-4 * size), "{kind:?}: {x:?} vs {y:?}");
            }
            let size = b.forces.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
            assert!(a.forces.iter().flatten().zip(b.forces.iter().flatten()).all(|(p, q)| (p - q).abs() < 1e-4 * size), "{kind:?}");
        }
    }

    #[test]
    fn bad_input_is_an_error() {
        let e = element(ElementKind::Quad4, &QUAD);
        assert!(e.response(&[[0.0; 3]; 3], &[IDENTITY; 4], true).is_err());
        assert!(e.response(&[[f64::NAN; 3]; 4], &[IDENTITY; 4], true).is_err());
        assert!(e.stresses(&QUAD.map(|x| x.map(|c| -c)), &[IDENTITY; 4]).is_err(), "collapsed to a point");
        // A reflection leaves every strain zero, but the surface has turned over.
        let flat = element(ElementKind::Tri3, &[[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]);
        let reflected = [[0.0; 3], [-2.0, 0.0, 0.0], [0.0; 3]];
        assert!(matches!(flat.response(&reflected, &[IDENTITY; 3], true), Err(Error::Degenerate(_))));
        assert!(flat.stresses(&reflected, &[IDENTITY; 3]).is_err());
        // A corner past the diagonal of its neighbours, the integration points still upright.
        let square = element(ElementKind::Quad4, &[[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]);
        let folded = [[0.0; 3], [0.0; 3], [-1.2, 0.0, 0.0], [0.0; 3]];
        assert!(matches!(square.response(&folded, &[IDENTITY; 4], true), Err(Error::Degenerate(_))));
        assert!(square.stresses(&folded, &[IDENTITY; 4]).is_err());
        // Upright at the corners (n · d = 1) and the integration points (1/9), turned over at the middle (−1/3): the surface
        // z = r s with directors −(2s, 2r, 1)/3, each a half turn about the bisector of e₃ and itself.
        let corners = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
        let square = element(ElementKind::Quad4, &corners.map(|[r, s]| [r, s, 0.0]));
        let saddle = corners.map(|[r, s]| [0.0, 0.0, r * s]);
        let turned = corners.map(|[r, s]| -> Mat3 {
            let a = unit([-2.0 * s / 3.0, -2.0 * r / 3.0, 1.0 - 1.0 / 3.0]).unwrap();
            std::array::from_fn(|i| std::array::from_fn(|j| 2.0 * a[i] * a[j] - f64::from(u8::from(i == j))))
        });
        assert!(matches!(square.response(&saddle, &turned, true), Err(Error::Degenerate(_))));
        assert!(square.stresses(&saddle, &turned).is_err());
        // The same surface with its directors turned about x, (0, 15, −8)/17 on the left and (0, −4, 3)/5 on the right:
        // n · d = (143 r² + 84 r + 11)/170 is above zero at the corners, middles and integration points, below it between.
        let about_x = |s: f64, c: f64| -> Mat3 { [[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]] };
        let turned = corners.map(|[r, _]| if r < 0.0 { about_x(-15.0 / 17.0, -8.0 / 17.0) } else { about_x(0.8, 0.6) });
        assert!(matches!(square.response(&saddle, &turned, true), Err(Error::Degenerate(_))));
        assert!(square.stresses(&saddle, &turned).is_err());
        // A stiffness past the largest number, the forces still zero.
        let stiff = ShellSection::new(0.3, 0.0, &Elastic::Isotropic { young: 1e308, poisson: 0.3 }).unwrap();
        let wide = FiniteShell::new(ElementKind::Quad4, &corners.map(|[r, s]| [1e3 * r, 1e3 * s, 0.0]), stiff).unwrap();
        assert!(wide.response(&[[0.0; 3]; 4], &[IDENTITY; 4], false).is_ok());
        assert!(matches!(wide.response(&[[0.0; 3]; 4], &[IDENTITY; 4], true), Err(Error::Degenerate(_))));
        // Thin enough for finite forces, stretched to a stress past the largest number.
        let foil = ShellSection::new(1e-300, 0.0, &Elastic::Isotropic { young: 1e308, poisson: 0.0 }).unwrap();
        let foil = FiniteShell::new(ElementKind::Tri3, &[[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], foil).unwrap();
        let pulled = [[0.0; 3], [2.0, 0.0, 0.0], [0.0; 3]];
        assert!(foil.response(&pulled, &[IDENTITY; 3], true).is_ok());
        assert!(matches!(foil.stresses(&pulled, &[IDENTITY; 3]), Err(Error::Degenerate(_))));
        assert!(FiniteShell::new(ElementKind::Quad8, &QUAD, ShellSection::new(0.3, 0.0, &STEEL).unwrap()).is_err());
    }
}
