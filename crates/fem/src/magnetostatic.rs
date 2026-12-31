//! 2D magnetostatic kernels: reluctivity, coil current, magnetization, \(\mathbf{B}=\nabla\times\mathbf A\).
//!
//! The Galerkin form of linear magnetostatics \(\nabla\times(\nu\nabla\times\mathbf{A})=\mathbf{J}_f+\nabla\times(\mathbf{M}/\mu_r)\)
//! with \(\mathbf{A}=A_z\,\hat{\mathbf{z}}\) in the XY plane (J.-M. Jin, *The Finite Element Method
//! in Electromagnetics*, 3rd ed., Wiley 2014, §8.2) gives, element by element, with one potential
//! per node ([`ElementDofs`] `MAGNETIC_POTENTIAL`):
//! - reluctivity \(K=\int\nu\,\nabla N^T\nabla N\,dA\), \(\nu=1/(\mu_0\mu_r)\), the same Poisson
//!   matrix as heat conduction with isotropic \(k=\nu\);
//! - current \(f=\int J_z N\,dA\);
//! - magnetization \(f=\int(m_x\partial N/\partial y-m_y\partial N/\partial x)\,dA\), the weak form
//!   of \(\mathbf{m}\cdot(\nabla\times v\,\hat{\mathbf{z}})\) with \(\mathbf{m}=\mathbf{M}/\mu_r\): from
//!   \(\mathbf{B}=\mu_0\mu_r\mathbf{H}+\mu_0\mathbf{M}\) the source is \(\nabla\times(\mathbf{M}/\mu_r)\);
//! - \(\mathbf{B}=(\partial A_z/\partial y,\;-\partial A_z/\partial x,\;0)\) at the integration points.
//!
//! In a meridional section the same weak form uses the azimuthal basis, its
//! curl (−∂z N, ∂r N + N/r), and the weight 2πr. See RFC 0004 §8.
//!
//! Force and torque are the vacuum Maxwell stress (Griffiths, *Introduction to Electrodynamics*,
//! 4th ed., Pearson 2013, §8.2.2) integrated over the layer of air elements around the body
//! ([`Magnetostatic::shell_force`]), the virtual-work form of Coulomb (J. L. Coulomb, *IEEE Trans.
//! Magn.* 19(6), 1983, 2514–2519; Coulomb and G. Meunier, *IEEE Trans. Magn.* 20(5), 1984,
//! 1894–1896), its eggshell equivalence with the stress on the body's surface (F. Henrotte,
//! G. Deliége, K. Hameyer, *COMPEL* 23(4), 2004, 996–1005), and the discrete energy (S. McFee,
//! J. P. Webb, D. A. Lowther, *IEEE Trans. Magn.* 24(1), 1988, 439–442; A. Bossavit, *J. Appl.
//! Phys.* 67(9), 1990, 5812–5814).

use fieldcraft_model::{ElementKind, MagnetostaticFormulation, VACUUM_PERMEABILITY};

use crate::basis::Basis;
use crate::dense::Matrix;
use crate::dof::{DofSet, ElementDofs};
use crate::element::ElementType;
use crate::plane::plane_type;
use crate::quadrature::Rule;
use crate::{Error, Result};

/// What a 2D magnetostatic element carries: one scalar vector-potential component per node.
pub const MAGNETOSTATIC_DOFS: ElementDofs = ElementDofs::new(DofSet::MAGNETIC_POTENTIAL);

/// \(\mathbf{B}\) at one integration point.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct PointB {
    pub xyz: [f64; 3],
    pub b: [f64; 3],
}

/// A plane element of a 2D magnetostatic mesh.
#[derive(Debug, Clone, Copy)]
pub struct Magnetostatic<'a> {
    pub ty: &'static ElementType,
    formulation: MagnetostaticFormulation,
    basis: Basis,
    xyz: &'a [[f64; 3]],
}

impl<'a> Magnetostatic<'a> {
    pub fn new(kind: ElementKind, xyz: &'a [[f64; 3]]) -> Result<Magnetostatic<'a>> {
        Self::with_formulation(kind, xyz, MagnetostaticFormulation::PlanarAz)
    }

    pub fn with_formulation(kind: ElementKind, xyz: &'a [[f64; 3]], formulation: MagnetostaticFormulation) -> Result<Self> {
        let ty = plane_type(kind)?;
        if xyz.len() != ty.nodes {
            return Err(Error::Invalid(format!("a {} element has {} nodes, got {}", kind.name(), ty.nodes, xyz.len())));
        }
        fieldcraft_model::check_coordinates(xyz.as_flattened()).map_err(|e| Error::Invalid(e.to_string()))?;
        if formulation == MagnetostaticFormulation::AxisymmetricAphi && xyz.iter().any(|p| p[0] < 0.0) {
            return Err(Error::Invalid("negative radius in an axisymmetric magnetic element".into()));
        }
        Ok(Magnetostatic { formulation, ty, basis: Basis::of(kind), xyz })
    }

    /// Cylindrical curl of each admissible azimuthal basis function and the
    /// revolved volume measure (Griffiths §1.4.1, Jin §8.2, RFC 0004 §8).
    /// Axis DOFs are eliminated. Their shape gradients still contribute to
    /// the *displacement* weight in the Maxwell stress integral.
    fn revolved(&self, rule: Rule, mut visit: impl FnMut(&[f64], &[[f64; 3]], &[[f64; 2]], [f64; 3], f64)) -> Result<()> {
        for p in rule.points() {
            let s = self.basis.eval(p.xi);
            let g = self.basis.gradients(&s, self.xyz)?;
            let mut xyz = [0.0; 3];
            for (ni, x) in s.values().iter().zip(self.xyz) {
                xyz[0] += ni * x[0];
                xyz[1] += ni * x[1];
            }
            let r = xyz[0];
            if !(r > 0.0 && r.is_finite()) {
                return Err(Error::Invalid("invalid quadrature radius in an axisymmetric magnetic element".into()));
            }
            let mut curl = [[0.0; 2]; crate::shape::MAX_NODES];
            for (((ci, ni), gi), x) in curl.iter_mut().zip(s.values()).zip(g.gradients()).zip(self.xyz) {
                if x[0] != 0.0 {
                    *ci = [-gi[1], gi[0] + ni / r];
                }
            }
            visit(s.values(), g.gradients(), &curl, xyz, std::f64::consts::TAU * r * g.det * p.weight);
        }
        Ok(())
    }

    /// At an axis node the regular limit of A_phi/r is its radial derivative.
    pub fn axis_bz(&self, a: &[f64], local: usize) -> Result<f64> {
        let xi = self.basis.nodes().get(local).ok_or_else(|| Error::Invalid("invalid magnetic node".into()))?;
        let g = self.basis.gradients(&self.basis.eval(*xi), self.xyz)?;
        Ok(2.0 * g.gradients().iter().zip(a).map(|(gi, ai)| gi[0] * ai).sum::<f64>())
    }

    /// Visit the points of `rule`: shape values, physical gradients and the weight w det J.
    fn each(&self, rule: Rule, mut visit: impl FnMut(&[f64], &[[f64; 3]], f64)) -> Result<()> {
        for p in rule.points() {
            let s = self.basis.eval(p.xi);
            let g = self.basis.gradients(&s, self.xyz)?;
            visit(s.values(), g.gradients(), g.det * p.weight);
        }
        Ok(())
    }

    /// Visit the two components of each basis function's curl on the assembly rule.
    /// Axisymmetric field output uses a different rule on triangles.
    fn each_curl(&self, mut visit: impl FnMut(&[[f64; 2]], f64)) -> Result<()> {
        if self.formulation == MagnetostaticFormulation::AxisymmetricAphi {
            return self.revolved(self.ty.mass, |n, _, c, _, w| visit(&c[..n.len()], w));
        }
        self.each(self.ty.full, |_, g, w| {
            let mut curl = [[0.0; 2]; crate::shape::MAX_NODES];
            for (ci, gi) in curl.iter_mut().zip(g) {
                *ci = [gi[1], -gi[0]];
            }
            visit(&curl[..g.len()], w);
        })
    }

    /// \(K=\int\nu\,\nabla N^T\nabla N\,dA\), n × n. Reluctivity is isotropic in the plane.
    pub fn reluctivity(&self, nu: f64) -> Result<Matrix> {
        let mut m = Matrix::zeros(self.ty.nodes);
        self.each_curl(|curl, w| {
            for (i, ci) in curl.iter().enumerate() {
                for (j, cj) in curl.iter().enumerate() {
                    m.add(i, j, w * nu * (ci[0] * cj[0] + ci[1] * cj[1]));
                }
            }
        })?;
        Ok(m)
    }

    /// Quadratic field energy (J/m planar, J revolved) and its element average (J/m³).
    /// Zahn, Electromagnetic Field Theory §6-5-4 (22–23). With remanence we retain
    /// the quadratic \(\nu B^2/2\) convention. Squaring the field at each point
    /// avoids cancellation between signed terms in the assembled quadratic form.
    pub fn energy(&self, nu: f64, a: &[f64]) -> Result<(f64, f64)> {
        if a.len() != self.ty.nodes {
            return Err(Error::Invalid("wrong number of magnetic potentials".into()));
        }
        // A constant planar potential is pure gauge. A constant Aφ has a nonzero curl.
        let offset = if self.formulation == MagnetostaticFormulation::PlanarAz { a.first().copied().unwrap_or_default() } else { 0.0 };
        let (mut energy, mut measure) = (0.0, 0.0);
        self.each_curl(|curl, w| {
            let mut b = [0.0; 2];
            for (ci, ai) in curl.iter().zip(a) {
                b[0] += ci[0] * (ai - offset);
                b[1] += ci[1] * (ai - offset);
            }
            energy += 0.5 * w * nu * (b[0] * b[0] + b[1] * b[1]);
            measure += w;
        })?;
        let density = energy / measure;
        if !(measure > 0.0 && measure.is_finite() && energy >= 0.0 && energy.is_finite() && density.is_finite()) {
            return Err(Error::Invalid("invalid magnetic energy or element measure".into()));
        }
        Ok((energy, density))
    }

    /// \(f=\int J_z N\,dA\) for a uniform current density.
    pub fn current(&self, jz: f64) -> Result<Vec<f64>> {
        let mut f = vec![0.0; self.ty.nodes];
        if self.formulation == MagnetostaticFormulation::AxisymmetricAphi {
            self.revolved(self.ty.mass, |n, _, _, _, w| {
                for ((fi, ni), x) in f.iter_mut().zip(n).zip(self.xyz) {
                    if x[0] != 0.0 {
                        *fi += w * jz * ni;
                    }
                }
            })?;
            return Ok(f);
        }
        self.each(self.ty.mass, |n, _, w| {
            for (fi, ni) in f.iter_mut().zip(n) {
                *fi += w * jz * ni;
            }
        })?;
        Ok(f)
    }

    /// \(f=\int(m_x\partial N/\partial y-m_y\partial N/\partial x)\,dA\) for \(\mathbf{m}=\mathbf{M}/\mu_r\).
    pub fn magnetization(&self, m: [f64; 2]) -> Result<Vec<f64>> {
        let mut f = vec![0.0; self.ty.nodes];
        if self.formulation == MagnetostaticFormulation::AxisymmetricAphi {
            self.revolved(self.ty.mass, |_, _, c, _, w| {
                for (fi, ci) in f.iter_mut().zip(c) {
                    *fi += w * (m[0] * ci[0] + m[1] * ci[1]);
                }
            })?;
            return Ok(f);
        }
        self.each(self.ty.full, |_, g, w| {
            for (fi, gi) in f.iter_mut().zip(g) {
                *fi += w * (m[0] * gi[1] - m[1] * gi[0]);
            }
        })?;
        Ok(f)
    }

    /// Total axial Maxwell traction through a revolved air layer (RFC 0004 §8).
    pub fn axial_force(&self, a: &[f64], moved: &[bool]) -> Result<f64> {
        if a.len() != self.ty.nodes || moved.len() != self.ty.nodes {
            return Err(Error::Invalid("wrong number of magnetic potentials or displacement flags".into()));
        }
        let mut force = 0.0;
        self.revolved(self.ty.mass, |_, g, c, _, w| {
            let [br, bz, _] = meridional_field(c, a);
            for (gi, _) in g.iter().zip(moved).filter(|(_, flag)| **flag) {
                force -= w * (br * bz * gi[0] + 0.5 * (bz * bz - br * br) * gi[1]) / VACUUM_PERMEABILITY;
            }
        })?;
        Ok(force)
    }

    /// Force and torque about the origin, per unit depth, that this air element passes to its nodes
    /// flagged in `moved`: \(-\int\mathbf{T}\nabla g\,dA\) and its moment, with \(g=\sum N_i\) over
    /// those nodes and \(\mathbf{T}\) the vacuum Maxwell stress. On the reluctivity's rule, so the sum
    /// over the elements around a body is the virtual-work force of the discrete energy (Coulomb 1983).
    pub fn shell_force(&self, a: &[f64], moved: &[bool]) -> Result<([f64; 2], f64)> {
        if a.len() != self.ty.nodes || moved.len() != self.ty.nodes {
            return Err(Error::Invalid(format!("{} potentials and {} flags for a {}-node element", a.len(), moved.len(), self.ty.nodes)));
        }
        let (mut force, mut torque) = ([0.0; 2], 0.0);
        self.each(self.ty.full, |n, g, w| {
            let (mut grad_a, mut grad_g, mut x) = ([0.0; 2], [0.0; 2], [0.0; 2]);
            for (i, gi) in g.iter().enumerate() {
                let (Some(ai), Some(ni), Some(xi), Some(mi)) = (a.get(i), n.get(i), self.xyz.get(i), moved.get(i)) else { continue };
                for c in 0..2 {
                    grad_a[c] += gi[c] * ai;
                    x[c] += ni * xi[c];
                    if *mi {
                        grad_g[c] += gi[c];
                    }
                }
            }
            let b = [grad_a[1], -grad_a[0]];
            let (bg, b2) = (b[0] * grad_g[0] + b[1] * grad_g[1], b[0] * b[0] + b[1] * b[1]);
            let t = [(b[0] * bg - 0.5 * b2 * grad_g[0]) / VACUUM_PERMEABILITY, (b[1] * bg - 0.5 * b2 * grad_g[1]) / VACUUM_PERMEABILITY];
            force[0] -= w * t[0];
            force[1] -= w * t[1];
            torque -= w * (x[0] * t[1] - x[1] * t[0]);
        })?;
        Ok((force, torque))
    }

    /// Flux density in model coordinates at the full rule's points.
    pub fn b(&self, a: &[f64]) -> Result<Vec<PointB>> {
        if a.len() != self.ty.nodes {
            return Err(Error::Invalid(format!("{} potentials for a {}-node element", a.len(), self.ty.nodes)));
        }
        let mut out = Vec::new();
        if self.formulation == MagnetostaticFormulation::AxisymmetricAphi {
            self.revolved(self.ty.full, |_, _, c, xyz, _| out.push(PointB { xyz, b: meridional_field(c, a) }))?;
            return Ok(out);
        }
        self.each(self.ty.full, |n, g, _| {
            let (mut grad, mut xyz) = ([0.0; 3], [0.0; 3]);
            for ((gi, ai), (ni, xi)) in g.iter().zip(a).zip(n.iter().zip(self.xyz)) {
                for c in 0..3 {
                    grad[c] += gi[c] * ai;
                    xyz[c] += ni * xi[c];
                }
            }
            out.push(PointB { xyz, b: [grad[1], -grad[0], 0.0] });
        })?;
        Ok(out)
    }
}

fn meridional_field(curl: &[[f64; 2]], a: &[f64]) -> [f64; 3] {
    curl.iter().zip(a).fold([0.0; 3], |b, (c, v)| [b[0] + v * c[0], b[1] + v * c[1], 0.0])
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_model::VACUUM_PERMEABILITY;

    fn unit_quad() -> Vec<[f64; 3]> {
        vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
    }

    #[test]
    fn quadratic_solenoid_energy_is_exact_on_each_revolved_triangle() {
        // Unit R, μ and J. Aφ = r/2 - r²/3 gives Bz = 1 - r. The two errors
        // from integrating with the field rule cancel over the square.
        let mut total = 0.0;
        for (flip, fraction, density) in [(false, 1.0 / 20.0, 3.0 / 20.0), (true, 1.0 / 30.0, 1.0 / 20.0)] {
            let xyz =
                [[0., 0.], [1., 0.], [0., 1.], [0.5, 0.], [0.5, 0.5], [0., 0.5]].map(|[r, z]| if flip { [1. - r, 1. - z, 0.] } else { [r, z, 0.] });
            let a = xyz.map(|[r, _, _]| r / 2.0 - r * r / 3.0);
            let e = Magnetostatic::with_formulation(ElementKind::Tri6, &xyz, MagnetostaticFormulation::AxisymmetricAphi).unwrap();
            let (w, mean) = e.energy(1.0, &a).unwrap();
            assert!((w - std::f64::consts::PI * fraction).abs() < 1e-14);
            assert!((mean - density).abs() < 1e-14);
            total += w;
        }
        assert!((total - std::f64::consts::PI / 12.0).abs() < 1e-14);
    }

    #[test]
    fn thin_annulus_retains_constant_aphi_energy() {
        // Aφ = 1 gives Bz = 1/r. Over a unit square far from the axis
        // the gradient terms in aᵀKa cancel to the scale of round-off.
        let r = 1e8;
        let xyz = unit_quad().into_iter().map(|[x, z, _]| [r + x, z, 0.0]).collect::<Vec<_>>();
        let e = Magnetostatic::with_formulation(ElementKind::Quad4, &xyz, MagnetostaticFormulation::AxisymmetricAphi).unwrap();
        let (w, _) = e.energy(1.0, &[1.0; 4]).unwrap();
        let exact = std::f64::consts::PI * (1.0 / r).ln_1p();
        assert!((w / exact - 1.0).abs() < 1e-6, "{w} vs {exact}");
    }

    #[test]
    fn planar_energy_is_gauge_invariant_and_rejects_overflow() {
        let xyz = unit_quad();
        let e = Magnetostatic::new(ElementKind::Quad4, &xyz).unwrap();
        let a = [0.0, 0.0, 2.0, 2.0];
        assert_eq!(e.energy(2.0, &a).unwrap(), e.energy(2.0, &a.map(|x| x + 1e12)).unwrap());
        assert_eq!(e.energy(2.0, &[5.0; 4]).unwrap(), (0.0, 0.0));
        assert!(e.energy(2.0, &a[..3]).is_err());
        assert!(e.energy(2.0, &[0.0, 0.0, f64::MAX, f64::MAX]).is_err());
    }

    #[test]
    fn revolved_patch_has_regular_field_and_revolved_sources() {
        let xyz = unit_quad();
        let e = Magnetostatic::with_formulation(ElementKind::Quad4, &xyz, MagnetostaticFormulation::AxisymmetricAphi).unwrap();
        let a = [0.0, 0.5, 0.5, 0.0];
        let k = e.reluctivity(1.0).unwrap();
        let m = e.magnetization([0.0, 1.0]).unwrap();
        // C(A) = (0, 1), so K A is the magnetization load for m = (0, 1).
        for (ka, mi) in k.mul_vec(&a).iter().zip(m) {
            assert!((ka - mi).abs() < 1e-13);
        }
        for p in e.b(&a).unwrap() {
            assert!(p.b[0].abs() < 1e-14 && (p.b[1] - 1.0).abs() < 1e-14);
        }
        assert_eq!(e.axis_bz(&a, 0).unwrap(), 1.0);
        // The free basis functions sum to r, so integral r dV = 2 pi / 3.
        assert!((e.current(1.0).unwrap().iter().sum::<f64>() - std::f64::consts::TAU / 3.0).abs() < 1e-13);
        // Aφ = rz gives Br = -r. The radial magnetization load contracted
        // with this potential is therefore -2π/3 for unit Mr.
        let radial = e.magnetization([1.0, 0.0]).unwrap();
        assert!((radial[2] + std::f64::consts::TAU / 3.0).abs() < 1e-13);
        let f = e.axial_force(&a, &[true, true, false, false]).unwrap();
        assert!((f * VACUUM_PERMEABILITY - std::f64::consts::FRAC_PI_2).abs() < 1e-13);
    }

    #[test]
    fn a_linear_az_gives_uniform_b() {
        // A_z = c y on the unit square: B = (c, 0, 0).
        let xyz = unit_quad();
        let e = Magnetostatic::new(ElementKind::Quad4, &xyz).unwrap();
        let c = 0.4;
        let a: Vec<f64> = xyz.iter().map(|x| c * x[1]).collect();
        let k = e.reluctivity(2.0).unwrap();
        let ones = vec![1.0; 4];
        assert!(k.mul_vec(&ones).iter().all(|v| v.abs() < 1e-12));
        let ka = k.mul_vec(&a);
        let energy: f64 = ka.iter().zip(&a).map(|(x, y)| x * y).sum();
        // ∫ ν |B|² dA = 2 c² · 1.
        assert!((energy - 2.0 * c * c).abs() < 1e-12);
        for p in e.b(&a).unwrap() {
            assert!((p.b[0] - c).abs() < 1e-13 && p.b[1].abs() < 1e-13 && p.b[2].abs() < 1e-15);
        }
    }

    #[test]
    fn current_integrates_the_area() {
        let xyz = unit_quad();
        let e = Magnetostatic::new(ElementKind::Quad4, &xyz).unwrap();
        let f = e.current(3.0).unwrap();
        assert!((f.iter().sum::<f64>() - 3.0).abs() < 1e-12);
        let m = e.magnetization([0.0, 1.0]).unwrap();
        // M = (0, 1): f_i = ∫ −∂N_i/∂x dA. On the unit square, Σ f_i = 0 (closed).
        assert!(m.iter().sum::<f64>().abs() < 1e-12);
    }

    #[test]
    fn shell_force_of_a_uniform_field_pulls_the_moved_nodes_along_b() {
        // A_z = c y gives B = (c, 0). With g = x on the unit quad (∇g = (1, 0)) the traction
        // T∇g = (c²/(2μ₀), 0) is uniform, so the force is −c²/(2μ₀) and the torque −∫(x t_y − y t_x) dA
        // = ∫ y t_x dA = c²/(4μ₀).
        let xyz = unit_quad();
        let e = Magnetostatic::new(ElementKind::Quad4, &xyz).unwrap();
        let c = 2.0;
        let a: Vec<f64> = xyz.iter().map(|x| c * x[1]).collect();
        let (force, torque) = e.shell_force(&a, &[false, true, true, false]).unwrap();
        let want = -c * c / (2.0 * VACUUM_PERMEABILITY);
        assert!((force[0] - want).abs() < 1e-12 * want.abs() && force[1].abs() < 1e-12 * want.abs(), "{force:?}");
        let want_torque = c * c / (4.0 * VACUUM_PERMEABILITY);
        assert!((torque - want_torque).abs() < 1e-12 * want_torque, "{torque}");
    }

    #[test]
    fn shell_force_of_no_moved_node_or_all_of_them_is_zero() {
        let xyz = unit_quad();
        let e = Magnetostatic::new(ElementKind::Quad4, &xyz).unwrap();
        let a: Vec<f64> = xyz.iter().map(|x| 3.0 * x[1]).collect();
        // The traction's scale is B²/μ₀ = 9/μ₀; the rounding of an exact zero is a relative 1e-12 of it.
        let scale = 9.0 / VACUUM_PERMEABILITY;
        for moved in [[false; 4], [true; 4]] {
            let (force, torque) = e.shell_force(&a, &moved).unwrap();
            assert!(force.iter().all(|f| f.abs() < 1e-12 * scale) && torque.abs() < 1e-12 * scale, "{moved:?}: {force:?} {torque}");
        }
    }

    #[test]
    fn a_magnetostatic_element_refuses_mismatched_lengths() {
        assert!(Magnetostatic::new(ElementKind::Quad4, &unit_quad()[..3]).is_err());
        let xyz = unit_quad();
        let e = Magnetostatic::new(ElementKind::Quad4, &xyz).unwrap();
        assert!(e.b(&[0.0; 3]).is_err());
        assert!(e.shell_force(&[0.0; 4], &[true; 3]).is_err());
        assert!(e.shell_force(&[0.0; 3], &[true; 4]).is_err());
    }
}
