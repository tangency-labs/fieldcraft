//! The axisymmetric shell with a two- or three-node meridian: a piece of a shell of revolution about
//! the Y axis, its meridian a straight line (a conical frustum) or a parabola in the XY half plane
//! x ≥ 0 (x the radius r, y the axial coordinate z), with the radial and axial displacements
//! u_r, u_z and the rotation θ about Z at each node. Three nodes are the two ends, then the middle.
//! Matrices are over six unknowns per node in `DofKind` order (Ux, Uy, Uz, Rx, Ry, Rz), nonzero on
//! Ux, Uy and Rz only, so a 2D model keeps that block like a planar beam's.
//!
//! The shear-deformable (Reissner–Mindlin) shell of revolution with u_r, u_z, θ and the meridian
//! interpolated by the same shape functions (O. C. Zienkiewicz, J. Bauer, K. Morgan, E. Oñate, *A
//! simple and efficient element for axisymmetric shells*, IJNME 11(10):1545–1558, 1977):
//!
//! - **Two nodes.** They integrate it at a single point. Here only the transverse shear takes one
//!   point and membrane and bending take two Gauss points: the selective form (Zienkiewicz,
//!   Taylor & Fox, *The Finite Element Method for Solid and Structural Mechanics*, 7th ed., 2014,
//!   ch. on axisymmetric shells). One-point shear makes the shear strain constant along the
//!   element, which frees the linear element from shear locking, as in the linear Timoshenko beam
//!   (T. J. R. Hughes, R. L. Taylor, W. Kanoknukulchai, *A simple and efficient finite element for
//!   plate bending*, IJNME 11(10):1529–1543, 1977).
//! - **Three nodes.** Every strain takes the two Gauss points, the reduced rule of the quadratic
//!   element (O. C. Zienkiewicz, R. L. Taylor, J. M. Too, *Reduced integration technique in general
//!   analysis of plates and shells*, IJNME 3(2):275–290, 1971). It removes shear locking, and with
//!   it the membrane locking of a curved meridian (H. Stolarski, T. Belytschko, *Membrane locking
//!   and reduced integration for curved elements*, J. Appl. Mech. 49(1):172–176, 1982). No
//!   motion but the axial translation is strain-free at both points: κ_s = 0 there makes θ
//!   constant and ε_θ = 0 makes u_r a multiple of ξ² − 1/3, which γ or ε_s then sees.
//!
//! - **Geometry.** Meridian tangent t = (c, s) = (dr/ds, dz/ds) along the node order, at each
//!   point, and normal n = (s, −c), the tangent turned 90° clockwise; the normal side is the
//!   section's top (ζ > 0). A point ζ along the normal moves by u + ζ θ t.
//! - **Strains** (thin shell of revolution, 1/(r + ζ n_r) ≈ 1/r): meridional and hoop membrane
//!   strains ε_s = c u_r′ + s u_z′, ε_θ = u_r/r; curvatures κ_s = θ′, κ_θ = c θ/r; transverse
//!   shear γ = s u_r′ − c u_z′ + θ; a fibre at ζ strains ε + ζ κ.
//! - **Section.** Homogeneous isotropic, integrated through the thickness in closed form:
//!   N = E t/(1 − ν²) [[1, ν], [ν, 1]] ε, M = E t³/(12 (1 − ν²)) [[1, ν], [ν, 1]] κ,
//!   Q = k G t γ with k = 5/6 ([`crate::shell::SHEAR_CORRECTION`]).
//! - **Integrals** over the surface of revolution, dA = 2π r ds: forces, moments and masses are
//!   totals over the circumference. The Gauss points lie inside the element, so an element with
//!   an end on the axis (a pole) has r > 0 at every point.
//! - **Mass.** Consistent: ρ t ∫ Nᵢ Nⱼ dA on u_r and u_z, ρ t³/12 ∫ Nᵢ Nⱼ dA on θ, with two Gauss
//!   points for two nodes and three for three (exact on a straight meridian, its middle node
//!   midway). Lumped: the consistent diagonal scaled to the element's mass and rotary inertia
//!   (E. Hinton, T. Rock, O. C. Zienkiewicz, Earthquake Eng. Struct. Dyn. 4(3):245–249, 1976).
//! - **Stresses.** Section forces at the two Gauss points extrapolated linearly to the nodes, a
//!   two-node element's shear force the one-point value; surface stresses σ = N/t ± 6 M/t² at the
//!   top and bottom, N/t and the peak transverse shear 3/2 Q/t at the middle, turned to global
//!   components with the tangent at each node.

use std::f64::consts::PI;

use fieldcraft_model::{check_line_axis, meridian_reaches_axis};

use crate::basis::Basis;
use crate::dense::Matrix;
use crate::element::lump;
use crate::frame::{Axes, tensor_to_global, translation};
use crate::quadrature::gauss_legendre;
use crate::shell::{ShellSection, ShellStress};
use crate::{Error, Result};

/// Unknowns per node in the element matrices: six, as shells and beams.
const NODE_DOFS: usize = 6;

/// Most nodes on a meridian, and the unknowns u_r, u_z and θ of that many.
const MAX_NODES: usize = 3;
const MAX_ACTIVE: usize = 3 * MAX_NODES;

/// Where u_r, u_z and θ sit among a node's six unknowns (Ux, Uy, Rz).
const ACTIVE: [usize; 3] = [0, 1, 5];

/// Gauss points of membrane and bending: two (at ±1/√3).
const POINTS: usize = 2;

/// The index among the element's unknowns of the `i`-th of (u_r, u_z, θ) of its nodes in turn.
fn unknown(i: usize) -> usize {
    NODE_DOFS * (i / 3) + ACTIVE[i % 3]
}

/// An axisymmetric shell element with two or three nodes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AxiShell {
    /// Radius and axial position of each node; the first `nodes` are the element's.
    rz: [[f64; 2]; MAX_NODES],
    nodes: usize,
    section: ShellSection,
}

/// The meridian at one point.
struct Station {
    n: [f64; MAX_NODES],
    /// ∂Nᵢ/∂s.
    ds: [f64; MAX_NODES],
    r: f64,
    /// dr/ds, dz/ds.
    c: f64,
    s: f64,
    /// ds/dξ.
    jacobian: f64,
}

/// A strain's row over (u_r, u_z, θ) of each node.
type Row = [f64; MAX_ACTIVE];

/// Strain operators at one point.
struct Point {
    /// Membrane (ε_s, ε_θ) and bending (κ_s, κ_θ) rows.
    membrane: [Row; 2],
    bending: [Row; 2],
    shear: Row,
    n: [f64; MAX_NODES],
    /// 2π r ds/dξ.
    da: f64,
}

impl AxiShell {
    /// An element on the nodes `xyz` (x = radius, y = axial; z must be 0), the ends and then the
    /// middle one if there is one, with a section whose mid-surface is at the nodes.
    pub fn new(xyz: &[[f64; 3]], section: ShellSection) -> Result<AxiShell> {
        if !matches!(xyz.len(), 2 | MAX_NODES) {
            return Err(Error::Invalid(format!("an axisymmetric shell element has 2 or 3 nodes, not {}", xyz.len())));
        }
        if xyz.iter().any(|p| p.iter().any(|v| !v.is_finite()) || p[2] != 0.0) {
            return Err(Error::Invalid("an axisymmetric shell element lies in the XY plane, at finite coordinates".into()));
        }
        if xyz.iter().any(|p| p[0] < 0.0) || xyz.iter().all(|p| p[0] == 0.0) {
            return Err(Error::Invalid("an axisymmetric shell element lies at x ≥ 0, not all of it on the axis".into()));
        }
        if section.eccentricity != 0.0 {
            return Err(Error::NotSupported("an offset reference surface for axisymmetric shells".into()));
        }
        // The direction out of the plane is normal to every tangent: only the line itself can be refused.
        if check_line_axis(xyz, [0.0, 0.0, 1.0]).is_err() {
            return Err(Error::Degenerate("an axisymmetric shell element has no length or its meridian folds back".into()));
        }
        if meridian_reaches_axis(xyz) {
            return Err(Error::Degenerate("an axisymmetric shell element's meridian reaches the axis between its nodes".into()));
        }
        let rz = std::array::from_fn(|i| xyz.get(i).map_or([0.0; 2], |p| [p[0], p[1]]));
        Ok(AxiShell { rz, nodes: xyz.len(), section })
    }

    /// The number of unknowns in the element's matrices.
    fn dofs(&self) -> usize {
        self.nodes * NODE_DOFS
    }

    /// The Gauss points of the transverse shear: one fewer than the nodes.
    fn shear_points(&self) -> usize {
        self.nodes - 1
    }

    /// The meridian at ξ ∈ [−1, 1].
    fn station(&self, xi: f64) -> Result<Station> {
        let basis = if self.nodes == MAX_NODES { Basis::Line3 } else { Basis::Line2 };
        let shape = basis.eval([xi, 0.0, 0.0]);
        let own = |i: usize, v: Option<f64>| v.filter(|_| i < self.nodes).unwrap_or(0.0);
        let n: [f64; MAX_NODES] = std::array::from_fn(|i| own(i, shape.n.get(i).copied()));
        let dn: [f64; MAX_NODES] = std::array::from_fn(|i| own(i, shape.dn.get(i).map(|d| d[0])));
        let along = |w: &[f64; MAX_NODES], k: usize| w.iter().zip(&self.rz).map(|(w, p)| w * p[k]).sum::<f64>();
        let (dr, dz) = (along(&dn, 0), along(&dn, 1));
        let jacobian = libm::hypot(dr, dz);
        if !(jacobian > 0.0) {
            return Err(Error::Degenerate("an axisymmetric shell element's meridian has no tangent".into()));
        }
        Ok(Station { n, ds: dn.map(|d| d / jacobian), r: along(&n, 0), c: dr / jacobian, s: dz / jacobian, jacobian })
    }

    /// The strain operators at ξ ∈ [−1, 1].
    fn point(&self, xi: f64) -> Result<Point> {
        let Station { n, ds, r, c, s, jacobian } = self.station(xi)?;
        if !(r > 0.0) {
            return Err(Error::Degenerate("an axisymmetric shell element reaches the axis at an integration point".into()));
        }
        let (mut membrane, mut bending, mut shear) = ([[0.0; MAX_ACTIVE]; 2], [[0.0; MAX_ACTIVE]; 2], [0.0; MAX_ACTIVE]);
        for i in 0..self.nodes {
            let k = 3 * i;
            membrane[0][k] = c * ds[i];
            membrane[0][k + 1] = s * ds[i];
            membrane[1][k] = n[i] / r;
            bending[0][k + 2] = ds[i];
            bending[1][k + 2] = c * n[i] / r;
            shear[k] = s * ds[i];
            shear[k + 1] = -c * ds[i];
            shear[k + 2] = n[i];
        }
        Ok(Point { membrane, bending, shear, n, da: 2.0 * PI * r * jacobian })
    }

    /// The plane stress modulus E/(1 − ν²), Poisson's ratio and the shear rigidity k G t.
    fn rigidities(&self) -> (f64, f64, f64) {
        let q = self.section.plane_stress();
        (q[0][0], self.section.poisson, self.section.shear())
    }

    /// The stiffness, six unknowns per node.
    pub fn stiffness(&self) -> Result<Matrix> {
        let (e, nu, q) = self.rigidities();
        let t = self.section.thickness;
        let active = 3 * self.nodes;
        let mut k = [[0.0; MAX_ACTIVE]; MAX_ACTIVE];
        for &(xi, w) in gauss_legendre(POINTS) {
            let p = self.point(xi)?;
            for (rows, rigidity) in [(&p.membrane, e * t), (&p.bending, e * t * t * t / 12.0)] {
                let scale = rigidity * w * p.da;
                for j in 0..active {
                    let stress = law(rows[0][j], rows[1][j], nu);
                    for i in 0..active {
                        k[i][j] += scale * (rows[0][i] * stress[0] + rows[1][i] * stress[1]);
                    }
                }
            }
        }
        for &(xi, w) in gauss_legendre(self.shear_points()) {
            let p = self.point(xi)?;
            for i in 0..active {
                for j in 0..active {
                    k[i][j] += q * w * p.da * (p.shear[i] * p.shear[j]);
                }
            }
        }
        // Exactly symmetric, from the upper triangle.
        for i in 0..active {
            for j in 0..i {
                k[i][j] = k[j][i];
            }
        }
        Ok(self.spread(&k))
    }

    /// The consistent mass, six unknowns per node: ρ t ∫ Nᵢ Nⱼ dA on u_r and u_z, ρ t³/12 ∫ Nᵢ Nⱼ dA
    /// on θ.
    pub fn mass(&self, density: f64) -> Result<Matrix> {
        let t = self.section.thickness;
        let mut nn = [[0.0; MAX_NODES]; MAX_NODES];
        for &(xi, w) in gauss_legendre(self.nodes) {
            let p = self.point(xi)?;
            for i in 0..self.nodes {
                for j in 0..self.nodes {
                    nn[i][j] += w * p.da * p.n[i] * p.n[j];
                }
            }
        }
        let mut m = [[0.0; MAX_ACTIVE]; MAX_ACTIVE];
        for i in 0..self.nodes {
            for j in 0..self.nodes {
                m[3 * i][3 * j] = density * t * nn[i][j];
                m[3 * i + 1][3 * j + 1] = density * t * nn[i][j];
                m[3 * i + 2][3 * j + 2] = density * t * t * t / 12.0 * nn[i][j];
            }
        }
        Ok(self.spread(&m))
    }

    /// What the thickness adds to the second moments of the mass along r and along z: ρ t³/12 ∫ n_r² dA and
    /// ρ t³/12 ∫ n_z² dA, the normal turning along a curved meridian.
    pub fn thickness_moments(&self, density: f64) -> Result<[f64; 2]> {
        let t = self.section.thickness;
        let mut out = [0.0; 2];
        for &(xi, w) in gauss_legendre(self.nodes) {
            let p = self.station(xi)?;
            let m = density * t * t * t / 12.0 * w * 2.0 * PI * p.r * p.jacobian;
            out[0] += m * p.s * p.s;
            out[1] += m * p.c * p.c;
        }
        Ok(out)
    }

    /// The lumped mass, the diagonal over the element's unknowns: the translational and rotary
    /// consistent diagonals each scaled to their totals.
    pub fn lumped_mass(&self, density: f64) -> Result<Vec<f64>> {
        let m = self.mass(density)?;
        let mut out = vec![0.0; self.dofs()];
        for kind in ACTIVE {
            let mut block = Matrix::zeros(self.nodes);
            for i in 0..self.nodes {
                for j in 0..self.nodes {
                    block.add(i, j, m.get(NODE_DOFS * i + kind, NODE_DOFS * j + kind));
                }
            }
            let diagonal = lump(&block).ok_or_else(|| Error::Degenerate("an axisymmetric shell element has no mass".into()))?;
            for (i, v) in diagonal.into_iter().enumerate() {
                if let Some(x) = out.get_mut(NODE_DOFS * i + kind) {
                    *x = v;
                }
            }
        }
        Ok(out)
    }

    /// Consistent nodal forces (totals over the circumference) of a uniform force per volume b
    /// in the XY plane, over the element's unknowns: the consistent mass of unit density times b.
    pub fn body_force(&self, b: [f64; 3]) -> Result<Vec<f64>> {
        if b[2] != 0.0 {
            return Err(Error::NotSupported("hoop (Z) body forces on axisymmetric shells".into()));
        }
        Ok(self.mass(1.0)?.mul_vec(&translation(b, self.nodes)))
    }

    /// Section forces (N_s, N_θ, 0, M_s, M_θ, 0, Q, 0 per unit length, along the meridian at the
    /// node, the hoop and the normal) and stresses at the nodes, from the element's unknowns. The
    /// axes given are those at the middle of the element.
    pub fn stresses(&self, u: &[f64]) -> Result<ShellStress> {
        if u.len() != self.dofs() {
            return Err(Error::Invalid(format!("{} displacements for an axisymmetric shell element's {}", u.len(), self.dofs())));
        }
        let a: Row = std::array::from_fn(|i| u.get(unknown(i)).copied().unwrap_or(0.0));
        let dot = |row: &Row| row.iter().zip(&a).map(|(b, x)| b * x).sum::<f64>();
        let (e, nu, q) = self.rigidities();
        let t = self.section.thickness;
        // N, M and Q at the two Gauss points ±1/√3, extrapolated linearly to the nodes.
        let g = 1.0 / 3f64.sqrt();
        let resultants = |xi: f64| -> Result<[f64; 5]> {
            let p = self.point(xi)?;
            let shear = if self.shear_points() == 1 { self.point(0.0)?.shear } else { p.shear };
            let [n, m] = [(&p.membrane, e * t), (&p.bending, e * t * t * t / 12.0)]
                .map(|(rows, rigidity)| law(dot(&rows[0]), dot(&rows[1]), nu).map(|v| rigidity * v));
            Ok([n[0], n[1], m[0], m[1], q * dot(&shear)])
        };
        let (lower, upper) = (resultants(-g)?, resultants(g)?);
        let mut out = ShellStress { axes: axes(&self.station(0.0)?), forces: Vec::new(), bottom: Vec::new(), middle: Vec::new(), top: Vec::new() };
        for xi in [-1.0, 1.0, 0.0].into_iter().take(self.nodes) {
            let [n_s, n_h, m_s, m_h, shear]: [f64; 5] = std::array::from_fn(|i| lower[i] + (upper[i] - lower[i]) * (xi + g) / (2.0 * g));
            out.forces.push([n_s, n_h, 0.0, m_s, m_h, 0.0, shear, 0.0]);
            let local = axes(&self.station(xi)?);
            let surface = |z: f64, tau: f64| {
                let bend = 12.0 * z / (t * t * t);
                tensor_to_global(&local, [[n_s / t + bend * m_s, 0.0, tau], [0.0, n_h / t + bend * m_h, 0.0], [tau, 0.0, 0.0]])
            };
            out.bottom.push(surface(-t / 2.0, 0.0));
            out.middle.push(surface(0.0, 1.5 * shear / t));
            out.top.push(surface(t / 2.0, 0.0));
        }
        Ok(out)
    }

    /// A matrix over (u_r, u_z, θ) of the nodes placed in the one over six unknowns per node.
    fn spread(&self, k: &[Row; MAX_ACTIVE]) -> Matrix {
        let mut out = Matrix::zeros(self.dofs());
        for (i, row) in k.iter().enumerate().take(3 * self.nodes) {
            for (j, v) in row.iter().enumerate().take(3 * self.nodes) {
                out.add(unknown(i), unknown(j), *v);
            }
        }
        out
    }
}

/// The meridian tangent, hoop direction and normal at a point (global components).
fn axes(p: &Station) -> Axes {
    [[p.c, p.s, 0.0], [0.0, 0.0, 1.0], [p.s, -p.c, 0.0]]
}

/// The plane stress law of the meridional and hoop components, per unit modulus: (x + ν y, ν x + y).
fn law(x: f64, y: f64, nu: f64) -> [f64; 2] {
    [x + nu * y, nu * x + y]
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_model::Elastic;

    const STEEL: Elastic = Elastic::Isotropic { young: 2.0e11, poisson: 0.3 };

    fn element(a: [f64; 2], b: [f64; 2], t: f64) -> AxiShell {
        AxiShell::new(&[[a[0], a[1], 0.0], [b[0], b[1], 0.0]], ShellSection::new(t, 0.0, &STEEL).unwrap()).unwrap()
    }

    fn element3(a: [f64; 2], b: [f64; 2], middle: [f64; 2], t: f64) -> AxiShell {
        AxiShell::new(&[a, b, middle].map(|p| [p[0], p[1], 0.0]), ShellSection::new(t, 0.0, &STEEL).unwrap()).unwrap()
    }

    /// The area of the element's surface of revolution.
    fn area(e: &AxiShell) -> f64 {
        gauss_legendre(3).iter().map(|&(xi, w)| w * e.point(xi).unwrap().da).sum()
    }

    /// Symmetric, free under an axial translation only, and every other motion strains it: the
    /// stiffness has rank 5 of the 6 active unknowns, or 8 of a three-node element's 9.
    #[test]
    fn stiffness_is_symmetric_with_one_rigid_motion() {
        for e in [
            element([1.0, 0.0], [1.0, 0.3], 0.05),
            element([0.5, 0.2], [1.3, 0.9], 0.05),
            element([0.0, 1.0], [0.4, 0.95], 0.05),
            element([2.0, 1.0], [1.0, 1.0], 0.05),
            element3([1.0, 0.0], [1.0, 0.3], [1.0, 0.15], 0.05),
            element3([0.5, 0.2], [1.3, 0.9], [0.95, 0.5], 0.05),
            element3([0.0, 1.0], [0.4, 0.95], [0.2, 0.99], 0.05),
            element3([2.0, 1.0], [1.0, 1.0], [1.5, 1.0], 0.05),
            // From pole to pole.
            element3([0.0, -1.0], [0.0, 1.0], [1.0, 0.0], 0.05),
        ] {
            let k = e.stiffness().unwrap();
            assert_eq!(k.n, e.dofs());
            let scale = (0..k.n).map(|i| k.get(i, i)).fold(0.0, f64::max);
            for i in 0..k.n {
                for j in 0..k.n {
                    assert_eq!(k.get(i, j), k.get(j, i));
                }
            }
            let axial = translation([0.0, 1.0, 0.0], e.nodes);
            assert!(k.mul_vec(&axial).iter().all(|f| f.abs() < 1e-12 * scale), "{e:?}");
            // The active block plus a spring on the axial translation is positive definite: every
            // other motion does work.
            let active = 3 * e.nodes;
            let mut m = Matrix::zeros(active);
            for i in 0..active {
                for j in 0..active {
                    m.add(i, j, k.get(unknown(i), unknown(j)));
                }
            }
            m.add(1, 1, scale);
            assert!(crate::dense::Cholesky::new(&m).is_ok(), "{e:?}");
        }
    }

    /// A uniform radial expansion δ of a cylinder strains the hoop direction only: N_θ = E t δ/r,
    /// N_s = ν N_θ, no bending and no shear.
    #[test]
    fn a_radial_expansion_strains_the_hoop() {
        let (r, t, delta) = (2.0, 0.01, 1e-4);
        let hoop = 2.0e11 * t / (1.0 - 0.09) * delta / r;
        for e in [element([r, 0.0], [r, 0.5], t), element3([r, 0.0], [r, 0.5], [r, 0.25], t)] {
            let st = e.stresses(&translation([delta, 0.0, 0.0], e.nodes)).unwrap();
            assert_eq!((st.forces.len(), st.top.len()), (e.nodes, e.nodes));
            for (f, top) in st.forces.iter().zip(&st.top) {
                assert!((f[1] - hoop).abs() < 1e-9 * hoop && (f[0] - 0.3 * hoop).abs() < 1e-9 * hoop, "{f:?}");
                assert!(f[3].abs() < 1e-6 * hoop * t && f[4].abs() < 1e-6 * hoop * t && f[6].abs() < 1e-6 * hoop, "{f:?}");
                // Hoop stress is the model's zz; the meridian is along Y here.
                assert!((top[2] - hoop / t).abs() < 1e-9 * hoop / t && (top[1] - 0.3 * hoop / t).abs() < 1e-9 * hoop / t);
            }
        }
        assert!(element([r, 0.0], [r, 0.5], t).stresses(&[0.0; 18]).is_err());
    }

    /// Strains linear along a straight meridian are exact in the three-node element: a flat ring
    /// under θ = α r, which bends it to κ_s = κ_θ = α, with u_z = α r²/2 so that γ = 0.
    #[test]
    fn a_three_node_ring_bends_without_shear() {
        let (a, b, t, alpha) = (1.0, 1.4, 0.02, 1e-3);
        let e = element3([a, 0.0], [b, 0.0], [(a + b) / 2.0, 0.0], t);
        let u: Vec<f64> = [a, b, (a + b) / 2.0].into_iter().flat_map(|r| [0.0, alpha * r * r / 2.0, 0.0, 0.0, 0.0, alpha * r]).collect();
        let m = 2.0e11 * t * t * t / 12.0 / (1.0 - 0.3) * alpha;
        for f in &e.stresses(&u).unwrap().forces {
            assert!((f[3] - m).abs() < 1e-9 * m && (f[4] - m).abs() < 1e-9 * m, "{f:?} {m}");
            assert!(f[0] == 0.0 && f[1] == 0.0 && f[6].abs() < 1e-9 * m / t, "{f:?} {m}");
        }
    }

    /// On a curved meridian each node's stress is turned by the tangent there: under a uniform
    /// hydrostatic membrane state the meridional stress is along the circle at its ends.
    #[test]
    fn a_curved_meridian_turns_its_stress_at_each_node() {
        // An arc about the origin, expanded radially by δ: ε_s and ε_θ near δ/R.
        let (radius, delta) = (1.0f64, 1e-4);
        let at = |phi: f64| [radius * phi.cos(), radius * phi.sin()];
        let phi = [0.4, 0.5, 0.45];
        let e = element3(at(phi[0]), at(phi[1]), at(phi[2]), 0.01);
        let u: Vec<f64> = phi.into_iter().flat_map(|p| [delta * p.cos(), delta * p.sin(), 0.0, 0.0, 0.0, 0.0]).collect();
        let sigma = 2.0e11 / (1.0 - 0.3) * delta / radius;
        for (p, s) in phi.into_iter().zip(&e.stresses(&u).unwrap().middle) {
            // σ (t ⊗ t) with t = (−sin φ, cos φ).
            let want = [p.sin() * p.sin(), p.cos() * p.cos(), 1.0, -p.sin() * p.cos()].map(|v| v * sigma);
            for (got, want) in s.iter().zip(want) {
                assert!((got - want).abs() < 2e-3 * sigma, "{s:?} {want}");
            }
        }
    }

    /// The mass totals the surface's ρ t A on each translation; the lumped one too; a body force
    /// totals b t A.
    #[test]
    fn mass_and_body_force_total_the_surface() {
        let frustum = element([0.5, 0.2], [1.3, 0.9], 0.05);
        assert!((area(&frustum) - PI * 1.8 * 0.8f64.hypot(0.7)).abs() < 1e-12);
        for e in [frustum, element3([0.5, 0.2], [1.3, 0.9], [0.95, 0.5], 0.05)] {
            let total = 7.0 * 0.05 * area(&e);
            let sum = |v: &[f64], kind: usize| v.iter().skip(kind).step_by(NODE_DOFS).sum::<f64>();
            let ones = translation([1.0, 0.0, 0.0], e.nodes);
            let consistent = sum(&e.mass(7.0).unwrap().mul_vec(&ones), 0);
            assert!((consistent - total).abs() < 1e-12 * total, "{consistent} {total}");
            let lumped = e.lumped_mass(7.0).unwrap();
            assert!((sum(&lumped, 0) - total).abs() < 1e-12 * total && lumped[1] == lumped[0] && lumped[2] == 0.0);
            assert!((0..e.nodes).all(|i| lumped[NODE_DOFS * i] > 0.0 && lumped[NODE_DOFS * i + 5] > 0.0), "{lumped:?}");
            let f = e.body_force([0.0, -3.0, 0.0]).unwrap();
            assert!((sum(&f, 1) + 3.0 * 0.05 * area(&e)).abs() < 1e-12 * total);
            assert!(e.body_force([0.0, 0.0, 1.0]).is_err());
        }
    }

    #[test]
    fn refuses_bad_geometry() {
        let section = ShellSection::new(0.1, 0.0, &STEEL).unwrap();
        for xyz in [
            vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            vec![[1.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
            vec![[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
            vec![[1.0, 0.0, 0.5], [1.0, 1.0, 0.0]],
            vec![[1.0, 0.0, 0.0]],
            vec![[f64::NAN, 0.0, 0.0], [1.0, 1.0, 0.0]],
            vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.5, 0.0]],
            // The middle node past the middle half: the meridian folds back.
            vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 0.9, 0.0]],
            vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, f64::NAN, 0.0]],
            // The parabola through these radii is negative between the first two.
            vec![[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.2, 0.5, 0.0]],
            vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 0.3, 0.0], [1.0, 0.6, 0.0]],
        ] {
            assert!(AxiShell::new(&xyz, section).is_err(), "{xyz:?}");
        }
        assert!(AxiShell::new(&[[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]], ShellSection::new(0.1, 0.25, &STEEL).unwrap()).is_err());
    }
}
