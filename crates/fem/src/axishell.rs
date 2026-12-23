//! The two-node axisymmetric shell: a conical frustum of a shell of revolution about the Y axis,
//! its meridian a straight line in the XY half plane x ≥ 0 (x the radius r, y the axial
//! coordinate z), with the radial and axial displacements u_r, u_z and the rotation θ about Z at
//! each node. Matrices are over six unknowns per node in `DofKind` order (Ux, Uy, Uz, Rx, Ry, Rz),
//! nonzero on Ux, Uy and Rz only, so a 2D model keeps that block like a planar beam's.
//!
//! The shear-deformable (Reissner–Mindlin) frustum with linear interpolation of u_r, u_z and θ
//! (O. C. Zienkiewicz, J. Bauer, K. Morgan, E. Oñate, *A simple and efficient element for
//! axisymmetric shells*, IJNME 11(10):1545–1558, 1977, who integrate it at a single point). Here
//! only the transverse shear takes one point and membrane and bending take two Gauss points: the
//! selective form (Zienkiewicz, Taylor & Fox, *The Finite Element Method for Solid and Structural
//! Mechanics*, 7th ed., 2014, ch. on axisymmetric shells). One-point shear makes the shear strain
//! constant along the element, which frees the linear element from shear locking, as in the linear
//! Timoshenko beam (T. J. R. Hughes, R. L. Taylor, W. Kanoknukulchai, *A simple and efficient
//! finite element for plate bending*, IJNME 11(10):1529–1543, 1977).
//!
//! - **Geometry.** Meridian tangent t = (c, s) = (dr/ds, dz/ds) from node 1 to node 2 and normal
//!   n = (s, −c), the tangent turned 90° clockwise; the normal side is the section's top (ζ > 0).
//!   A point ζ along the normal moves by u + ζ θ t.
//! - **Strains** (thin shell of revolution, 1/(r + ζ n_r) ≈ 1/r): meridional and hoop membrane
//!   strains ε_s = c u_r′ + s u_z′, ε_θ = u_r/r; curvatures κ_s = θ′, κ_θ = c θ/r; transverse
//!   shear γ = s u_r′ − c u_z′ + θ; a fibre at ζ strains ε + ζ κ.
//! - **Section.** Homogeneous isotropic, integrated through the thickness in closed form:
//!   N = E t/(1 − ν²) [[1, ν], [ν, 1]] ε, M = E t³/(12 (1 − ν²)) [[1, ν], [ν, 1]] κ,
//!   Q = k G t γ with k = 5/6 ([`crate::shell::SHEAR_CORRECTION`]).
//! - **Integrals** over the surface of revolution, dA = 2π r ds: forces, moments and masses are
//!   totals over the circumference. The Gauss points lie inside the element, so an element with
//!   one node on the axis (a pole) has r > 0 at every point.
//! - **Mass.** Consistent: ρ t ∫ Nᵢ Nⱼ dA on u_r and u_z, ρ t³/12 ∫ Nᵢ Nⱼ dA on θ (exact with two
//!   points). Lumped: the consistent diagonal scaled to the element's mass and rotary inertia
//!   (E. Hinton, T. Rock, O. C. Zienkiewicz, Earthquake Eng. Struct. Dyn. 4(3):245–249, 1976).
//! - **Stresses.** Section forces at the two Gauss points extrapolated linearly to the nodes, the
//!   shear force the one-point value; surface stresses σ = N/t ± 6 M/t² at the top and bottom,
//!   N/t and the peak transverse shear 3/2 Q/t at the middle.
//! - **Thermal loads.** A mid-surface temperature change ΔT_mid and a linear through-thickness
//!   temperature difference ΔT_diff = T(+t/2) − T(−t/2) induce meridional and hoop thermal
//!   membrane strains ε_th = (α_s, α_θ) ΔT_mid and thermal curvatures
//!   κ_th = (α_s, α_θ) ΔT_diff / t, with isotropic clamped resultants
//!   N_th = E t α ΔT_mid / (1 − ν) and M_th = E t² α ΔT_diff / (12 (1 − ν))
//!   (S. Timoshenko, S. Woinowsky-Krieger, *Theory of Plates and Shells*, 2nd ed., McGraw-Hill
//!   1959). Consistent nodal loads are integrated over the surface of revolution as
//!   f_th = ∫ (B_mᵀ N_th + B_bᵀ M_th) 2π r ds at the two Gauss points, and stress recovery
//!   subtracts ε_th and κ_th before applying the section constitutive matrices (R. D. Cook,
//!   D. S. Malkus, M. E. Plesha, R. J. Witt, *Concepts and Applications of Finite Element
//!   Analysis*, 4th ed., Wiley 2002).

use std::f64::consts::PI;

use crate::dense::Matrix;
use crate::element::lump;
use crate::frame::{Axes, tensor_to_global, translation};
use crate::quadrature::gauss_legendre;
use crate::shell::{ShellSection, ShellStress, ShellThermal};
use crate::{Error, Result};

/// Unknowns per node in the element matrices: six, as shells and beams.
const NODE_DOFS: usize = 6;

/// Where u_r, u_z and θ of each node sit among the element's 2 × 6 unknowns (Ux, Uy, Rz).
const ACTIVE: [usize; 6] = [0, 1, 5, 6, 7, 11];

/// Gauss points of membrane and bending: two (at ±1/√3), exact for the mass and for every term
/// but those in 1/r.
const POINTS: usize = 2;

/// A two-node axisymmetric shell element.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AxiShell {
    /// Radii and axial positions of the two nodes.
    r: [f64; 2],
    length: f64,
    /// dr/ds, dz/ds.
    c: f64,
    s: f64,
    section: ShellSection,
}

/// Strain operators at one point over (u_r, u_z, θ) of both nodes.
struct Point {
    /// Membrane (ε_s, ε_θ) and bending (κ_s, κ_θ) rows.
    membrane: [[f64; 6]; 2],
    bending: [[f64; 6]; 2],
    shear: [f64; 6],
    n: [f64; 2],
    /// 2π r ds/dξ.
    da: f64,
}

impl AxiShell {
    /// An element on the nodes `xyz` (x = radius, y = axial; z must be 0) with a section whose
    /// mid-surface is at the nodes.
    pub fn new(xyz: &[[f64; 3]], section: ShellSection) -> Result<AxiShell> {
        let [a, b] = xyz else { return Err(Error::Invalid(format!("an axisymmetric shell element has 2 nodes, not {}", xyz.len()))) };
        if a.iter().chain(b).any(|v| !v.is_finite()) || a[2] != 0.0 || b[2] != 0.0 {
            return Err(Error::Invalid("an axisymmetric shell element lies in the XY plane, at finite coordinates".into()));
        }
        if a[0] < 0.0 || b[0] < 0.0 || (a[0] == 0.0 && b[0] == 0.0) {
            return Err(Error::Invalid("an axisymmetric shell element lies at x ≥ 0 with at most one node on the axis".into()));
        }
        if section.eccentricity != 0.0 {
            return Err(Error::NotSupported("an offset reference surface for axisymmetric shells".into()));
        }
        let (dr, dz) = (b[0] - a[0], b[1] - a[1]);
        let length = libm::hypot(dr, dz);
        if !(length > 0.0) {
            return Err(Error::Degenerate("an axisymmetric shell element has no length".into()));
        }
        Ok(AxiShell { r: [a[0], b[0]], length, c: dr / length, s: dz / length, section })
    }

    /// The element's meridian tangent, hoop direction and normal (global components).
    pub fn axes(&self) -> Axes {
        [[self.c, self.s, 0.0], [0.0, 0.0, 1.0], [self.s, -self.c, 0.0]]
    }

    /// The area of the element's surface of revolution, 2π r̄ L.
    #[cfg(test)]
    fn area(&self) -> f64 {
        PI * (self.r[0] + self.r[1]) * self.length
    }

    /// The strain operators at ξ ∈ [−1, 1].
    fn point(&self, xi: f64) -> Result<Point> {
        let n = [(1.0 - xi) / 2.0, (1.0 + xi) / 2.0];
        let r = n[0] * self.r[0] + n[1] * self.r[1];
        if !(r > 0.0) {
            return Err(Error::Degenerate("an axisymmetric shell element reaches the axis at an integration point".into()));
        }
        let d = [-1.0 / self.length, 1.0 / self.length];
        let (c, s) = (self.c, self.s);
        let (mut membrane, mut bending, mut shear) = ([[0.0; 6]; 2], [[0.0; 6]; 2], [0.0; 6]);
        for i in 0..2 {
            let k = 3 * i;
            membrane[0][k] = c * d[i];
            membrane[0][k + 1] = s * d[i];
            membrane[1][k] = n[i] / r;
            bending[0][k + 2] = d[i];
            bending[1][k + 2] = c * n[i] / r;
            shear[k] = s * d[i];
            shear[k + 1] = -c * d[i];
            shear[k + 2] = n[i];
        }
        Ok(Point { membrane, bending, shear, n, da: 2.0 * PI * r * self.length / 2.0 })
    }

    /// The plane stress modulus E/(1 − ν²), Poisson's ratio and the shear rigidity k G t.
    fn rigidities(&self) -> (f64, f64, f64) {
        let q = self.section.plane_stress();
        (q[0][0], self.section.poisson, self.section.shear())
    }

    /// The 12 × 12 stiffness.
    pub fn stiffness(&self) -> Result<Matrix> {
        let (e, nu, q) = self.rigidities();
        let t = self.section.thickness;
        let mut k = [[0.0; 6]; 6];
        for &(xi, w) in gauss_legendre(POINTS) {
            let p = self.point(xi)?;
            for (rows, rigidity) in [(&p.membrane, e * t), (&p.bending, e * t * t * t / 12.0)] {
                let scale = rigidity * w * p.da;
                for (j, column) in transpose(rows).iter().enumerate() {
                    let stress = law(column[0], column[1], nu);
                    for i in 0..6 {
                        k[i][j] += scale * (rows[0][i] * stress[0] + rows[1][i] * stress[1]);
                    }
                }
            }
        }
        // One-point shear: the midpoint with the weight 2 of the whole interval.
        let p = self.point(0.0)?;
        for i in 0..6 {
            for j in 0..6 {
                k[i][j] += q * 2.0 * p.da * (p.shear[i] * p.shear[j]);
            }
        }
        symmetric(&mut k);
        Ok(spread(&k))
    }

    /// The 12 × 12 consistent mass: ρ t ∫ Nᵢ Nⱼ dA on u_r and u_z, ρ t³/12 ∫ Nᵢ Nⱼ dA on θ.
    pub fn mass(&self, density: f64) -> Result<Matrix> {
        let t = self.section.thickness;
        let mut nn = [[0.0; 2]; 2];
        for &(xi, w) in gauss_legendre(POINTS) {
            let p = self.point(xi)?;
            for i in 0..2 {
                for j in 0..2 {
                    nn[i][j] += w * p.da * p.n[i] * p.n[j];
                }
            }
        }
        let mut m = [[0.0; 6]; 6];
        for i in 0..2 {
            for j in 0..2 {
                m[3 * i][3 * j] = density * t * nn[i][j];
                m[3 * i + 1][3 * j + 1] = density * t * nn[i][j];
                m[3 * i + 2][3 * j + 2] = density * t * t * t / 12.0 * nn[i][j];
            }
        }
        Ok(spread(&m))
    }

    /// The lumped mass, the diagonal over the 12 unknowns: the translational and rotary consistent
    /// diagonals each scaled to their totals.
    pub fn lumped_mass(&self, density: f64) -> Result<Vec<f64>> {
        let m = self.mass(density)?;
        let mut out = vec![0.0; 2 * NODE_DOFS];
        for kind in [0, 1, 5] {
            let mut block = Matrix::zeros(2);
            for (i, a) in [kind, NODE_DOFS + kind].into_iter().enumerate() {
                for (j, b) in [kind, NODE_DOFS + kind].into_iter().enumerate() {
                    block.add(i, j, m.get(a, b));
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
    /// in the XY plane, over the 12 unknowns: the consistent mass of unit density times b.
    pub fn body_force(&self, b: [f64; 3]) -> Result<Vec<f64>> {
        if b[2] != 0.0 {
            return Err(Error::NotSupported("hoop (Z) body forces on axisymmetric shells".into()));
        }
        Ok(self.mass(1.0)?.mul_vec(&translation(b, 2)))
    }

    /// Global expansion coefficients projected onto the meridional and hoop axes `(alpha_s, alpha_theta)`.
    fn local_alpha(&self, alpha: [f64; 3]) -> [f64; 2] {
        [alpha[0] * self.c * self.c + alpha[1] * self.s * self.s, alpha[2]]
    }

    /// Consistent nodal forces and moments (12 unknowns, totals over the circumference) of a
    /// shell thermal load: `∫ (B_mᵀ N_th + B_bᵀ M_th) 2π r ds` (Timoshenko & Woinowsky-Krieger
    /// 1959; Cook, Malkus, Plesha & Witt 2002).
    pub fn thermal_load(&self, thermal: &ShellThermal) -> Result<Vec<f64>> {
        thermal.check(2)?;
        let (e_ps, nu, _) = self.rigidities();
        let t = self.section.thickness;
        let [as_, ath] = self.local_alpha(thermal.alpha);
        let [Some(&d0), Some(&d1)] = [thermal.delta.first(), thermal.delta.get(1)] else {
            return Err(Error::Invalid("an axisymmetric shell needs two nodal temperatures".into()));
        };
        let [Some(&df0), Some(&df1)] = [thermal.difference.first(), thermal.difference.get(1)] else {
            return Err(Error::Invalid("an axisymmetric shell needs two thickness differences".into()));
        };
        let mut f6 = [0.0; 6];
        for &(xi, w) in gauss_legendre(POINTS) {
            let p = self.point(xi)?;
            let dt_mid = p.n[0] * d0 + p.n[1] * d1;
            let dt_diff = p.n[0] * df0 + p.n[1] * df1;
            let n_th = law(as_ * dt_mid, ath * dt_mid, nu).map(|v| e_ps * t * v);
            let m_th = law(as_ * dt_diff / t, ath * dt_diff / t, nu).map(|v| e_ps * t * t * t / 12.0 * v);
            for i in 0..6 {
                f6[i] += w * p.da * (p.membrane[0][i] * n_th[0] + p.membrane[1][i] * n_th[1] + p.bending[0][i] * m_th[0] + p.bending[1][i] * m_th[1]);
            }
        }
        if !f6.iter().all(|v| v.is_finite()) {
            return Err(Error::Invalid("the loads of a thermal strain are not finite".into()));
        }
        let mut out = vec![0.0; 2 * NODE_DOFS];
        for (i, v) in f6.into_iter().enumerate() {
            if let Some(&g) = ACTIVE.get(i) {
                out[g] = v;
            }
        }
        Ok(out)
    }

    /// Section forces (N_s, N_θ, 0, M_s, M_θ, 0, Q, 0 per unit length, in the element's axes:
    /// meridian, hoop, normal) and stresses at the nodes, from the element's 12 unknowns.
    pub fn stresses(&self, u: &[f64]) -> Result<ShellStress> {
        self.stresses_with(u, None)
    }

    /// Section forces and surface stresses as [`Self::stresses`], subtracting an optional
    /// thermal strain and through-thickness thermal curvature (Timoshenko & Woinowsky-Krieger
    /// 1959; Cook, Malkus, Plesha & Witt 2002).
    pub fn stresses_with(&self, u: &[f64], thermal: Option<&ShellThermal>) -> Result<ShellStress> {
        if u.len() != 2 * NODE_DOFS {
            return Err(Error::Invalid(format!("{} displacements for an axisymmetric shell element's 12", u.len())));
        }
        if let Some(th) = thermal {
            th.check(2)?;
        }
        let a = ACTIVE.map(|i| u.get(i).copied().unwrap_or(0.0));
        let dot = |row: &[f64; 6]| row.iter().zip(&a).map(|(b, x)| b * x).sum::<f64>();
        let (e, nu, q) = self.rigidities();
        let t = self.section.thickness;
        let shear = q * dot(&self.point(0.0)?.shear);
        // N and M at the two Gauss points ±1/√3, extrapolated linearly to the nodes ξ = ∓1.
        let g = 1.0 / 3f64.sqrt();
        let (lower, upper) = (self.point(-g)?, self.point(g)?);
        let resultants = |p: &Point| {
            let (em, eb) = match thermal {
                Some(th) => {
                    let [as_, ath] = self.local_alpha(th.alpha);
                    let dt_mid = p.n[0] * th.delta.first().copied().unwrap_or(0.0) + p.n[1] * th.delta.get(1).copied().unwrap_or(0.0);
                    let dt_diff = p.n[0] * th.difference.first().copied().unwrap_or(0.0) + p.n[1] * th.difference.get(1).copied().unwrap_or(0.0);
                    ([as_ * dt_mid, ath * dt_mid], [as_ * dt_diff / t, ath * dt_diff / t])
                }
                None => ([0.0; 2], [0.0; 2]),
            };
            let n = law(dot(&p.membrane[0]) - em[0], dot(&p.membrane[1]) - em[1], nu).map(|v| e * t * v);
            let m = law(dot(&p.bending[0]) - eb[0], dot(&p.bending[1]) - eb[1], nu).map(|v| e * t * t * t / 12.0 * v);
            (n, m)
        };
        let ((n1, m1), (n2, m2)) = (resultants(&lower), resultants(&upper));
        let line = |v1: f64, v2: f64, xi: f64| v1 + (v2 - v1) * (xi + g) / (2.0 * g);
        let axes = self.axes();
        let mut out = ShellStress { axes, forces: Vec::new(), bottom: Vec::new(), middle: Vec::new(), top: Vec::new() };
        for xi in [-1.0, 1.0] {
            let n = [line(n1[0], n2[0], xi), line(n1[1], n2[1], xi)];
            let m = [line(m1[0], m2[0], xi), line(m1[1], m2[1], xi)];
            out.forces.push([n[0], n[1], 0.0, m[0], m[1], 0.0, shear, 0.0]);
            let surface = |z: f64, tau: f64| {
                let bend = 12.0 * z / (t * t * t);
                tensor_to_global(&axes, [[n[0] / t + bend * m[0], 0.0, tau], [0.0, n[1] / t + bend * m[1], 0.0], [tau, 0.0, 0.0]])
            };
            out.bottom.push(surface(-t / 2.0, 0.0));
            out.middle.push(surface(0.0, 1.5 * shear / t));
            out.top.push(surface(t / 2.0, 0.0));
        }
        Ok(out)
    }
}

/// The plane stress law of the meridional and hoop components, per unit modulus: (x + ν y, ν x + y).
fn law(x: f64, y: f64, nu: f64) -> [f64; 2] {
    [x + nu * y, nu * x + y]
}

/// The columns of a 2 × 6 operator.
fn transpose(rows: &[[f64; 6]; 2]) -> [[f64; 2]; 6] {
    std::array::from_fn(|j| [rows[0][j], rows[1][j]])
}

/// Make a matrix exactly symmetric from its upper triangle.
fn symmetric(k: &mut [[f64; 6]; 6]) {
    for i in 0..6 {
        for j in 0..i {
            k[i][j] = k[j][i];
        }
    }
}

/// A 6 × 6 matrix over (u_r, u_z, θ) of both nodes placed in the 12 × 12 one.
fn spread(k: &[[f64; 6]; 6]) -> Matrix {
    let mut out = Matrix::zeros(2 * NODE_DOFS);
    for (i, row) in k.iter().enumerate() {
        for (j, v) in row.iter().enumerate() {
            if let (Some(&gi), Some(&gj)) = (ACTIVE.get(i), ACTIVE.get(j)) {
                out.add(gi, gj, *v);
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_model::Elastic;

    const STEEL: Elastic = Elastic::Isotropic { young: 2.0e11, poisson: 0.3 };

    fn element(a: [f64; 2], b: [f64; 2], t: f64) -> AxiShell {
        AxiShell::new(&[[a[0], a[1], 0.0], [b[0], b[1], 0.0]], ShellSection::new(t, 0.0, &STEEL).unwrap()).unwrap()
    }

    /// Symmetric, free under an axial translation only, and every other motion strains it: the
    /// stiffness has rank 5 of the 6 active unknowns.
    #[test]
    fn stiffness_is_symmetric_with_one_rigid_motion() {
        for (a, b) in [([1.0, 0.0], [1.0, 0.3]), ([0.5, 0.2], [1.3, 0.9]), ([0.0, 1.0], [0.4, 0.95]), ([2.0, 1.0], [1.0, 1.0])] {
            let k = element(a, b, 0.05).stiffness().unwrap();
            let scale = (0..k.n).map(|i| k.get(i, i)).fold(0.0, f64::max);
            for i in 0..k.n {
                for j in 0..k.n {
                    assert_eq!(k.get(i, j), k.get(j, i));
                }
            }
            let mut axial = vec![0.0; 12];
            axial[1] = 1.0;
            axial[7] = 1.0;
            assert!(k.mul_vec(&axial).iter().all(|f| f.abs() < 1e-12 * scale), "{a:?} {b:?}");
            // Each other unit motion of the active unknowns does work.
            for &d in &ACTIVE {
                assert!(k.get(d, d) > 0.0, "{a:?} {b:?} {d}");
            }
            // The 6 × 6 active block plus a spring on the axial translation is positive definite.
            let mut m = Matrix::zeros(6);
            for (i, &gi) in ACTIVE.iter().enumerate() {
                for (j, &gj) in ACTIVE.iter().enumerate() {
                    m.add(i, j, k.get(gi, gj));
                }
            }
            m.add(1, 1, scale);
            assert!(crate::dense::Cholesky::new(&m).is_ok(), "{a:?} {b:?}");
        }
    }

    /// A uniform radial expansion δ of a cylinder strains the hoop direction only: N_θ = E t δ/r,
    /// N_s = ν N_θ, no bending and no shear.
    #[test]
    fn a_radial_expansion_strains_the_hoop() {
        let (r, t, delta) = (2.0, 0.01, 1e-4);
        let e = element([r, 0.0], [r, 0.5], t);
        let mut u = vec![0.0; 12];
        u[0] = delta;
        u[6] = delta;
        let st = e.stresses(&u).unwrap();
        let hoop = 2.0e11 * t / (1.0 - 0.09) * delta / r;
        for f in &st.forces {
            assert!((f[1] - hoop).abs() < 1e-9 * hoop && (f[0] - 0.3 * hoop).abs() < 1e-9 * hoop, "{f:?}");
            assert!(f[3].abs() < 1e-9 && f[4].abs() < 1e-9 && f[6].abs() < 1e-9, "{f:?}");
        }
        // Hoop stress is the model's zz; the meridian is along Y here.
        assert!((st.top[0][2] - hoop / t).abs() < 1e-9 * hoop / t && (st.top[0][1] - 0.3 * hoop / t).abs() < 1e-9 * hoop / t);
    }

    /// The mass totals ρ t 2π r̄ L on each translation; the lumped one too; a body force totals
    /// b t 2π r̄ L.
    #[test]
    fn mass_and_body_force_total_the_surface() {
        let e = element([0.5, 0.2], [1.3, 0.9], 0.05);
        let total = 7.0 * 0.05 * e.area();
        let m = e.mass(7.0).unwrap();
        let sum: f64 = [0, 6].iter().flat_map(|&i| [0, 6].map(|j| m.get(i, j))).sum();
        assert!((sum - total).abs() < 1e-12 * total, "{sum} {total}");
        let lumped = e.lumped_mass(7.0).unwrap();
        assert!((lumped[0] + lumped[6] - total).abs() < 1e-12 * total && lumped[1] == lumped[0] && lumped[2] == 0.0);
        let f = e.body_force([0.0, -3.0, 0.0]).unwrap();
        assert!((f[1] + f[7] + 3.0 * 0.05 * e.area()).abs() < 1e-12 * total);
        assert!(e.body_force([0.0, 0.0, 1.0]).is_err());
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
        ] {
            assert!(AxiShell::new(&xyz, section).is_err(), "{xyz:?}");
        }
        assert!(AxiShell::new(&[[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]], ShellSection::new(0.1, 0.25, &STEEL).unwrap()).is_err());
    }

    #[test]
    fn thermal_expansion_and_thickness_curvature_match_exact_fields() {
        let (t, alpha, dt_mid, dt_diff) = (0.02, 1.2e-5, 50.0, 40.0);
        // Free cylinder under uniform ΔT: u_r = α R ΔT, u_z = α z ΔT, zero stress.
        let (r, l) = (1.5, 0.8);
        let cyl = element([r, 0.0], [r, l], t);
        let th_cyl = ShellThermal { alpha: [alpha; 3], delta: vec![dt_mid; 2], difference: vec![0.0; 2] };
        let mut u_cyl = vec![0.0; 12];
        u_cyl[0] = alpha * dt_mid * r;
        u_cyl[6] = alpha * dt_mid * r;
        u_cyl[7] = alpha * dt_mid * l;
        let f_cyl = cyl.thermal_load(&th_cyl).unwrap();
        let ku_cyl = cyl.stiffness().unwrap().mul_vec(&u_cyl);
        let scale = f_cyl.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        for (a, b) in ku_cyl.iter().zip(&f_cyl) {
            assert!((a - b).abs() < 1e-9 * scale, "{a} vs {b}");
        }
        let st_cyl = cyl.stresses_with(&u_cyl, Some(&th_cyl)).unwrap();
        assert!(st_cyl.forces.iter().flatten().all(|v| v.abs() < 1e-8 * 2.0e11 * t * alpha * dt_mid), "{:?}", st_cyl.forces);

        // Flat circular plate along +X (meridian e1 = +X, normal e3 = -Y) under pure thickness_difference:
        // exact spherical curvature κ = α ΔT_diff / t with θ = κ r, u_y = ½ κ r² and zero stress.
        let (r1, r2) = (0.5, 1.2);
        let plate = element([r1, 0.0], [r2, 0.0], t);
        let th_plate = ShellThermal { alpha: [alpha; 3], delta: vec![0.0; 2], difference: vec![dt_diff; 2] };
        let kappa = alpha * dt_diff / t;
        let mut u_plate = vec![0.0; 12];
        u_plate[1] = 0.5 * kappa * r1 * r1;
        u_plate[5] = kappa * r1;
        u_plate[7] = 0.5 * kappa * r2 * r2;
        u_plate[11] = kappa * r2;
        let st_plate = plate.stresses_with(&u_plate, Some(&th_plate)).unwrap();
        assert!(st_plate.forces.iter().flatten().all(|v| v.abs() < 1e-8 * 2.0e11 * t * t * kappa), "{:?}", st_plate.forces);
        assert!(plate.thermal_load(&ShellThermal { alpha: [alpha; 3], delta: vec![0.0], difference: vec![dt_diff; 2] }).is_err());
    }
}
