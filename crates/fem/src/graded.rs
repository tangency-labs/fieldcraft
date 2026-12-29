//! Elements whose stiffness varies from one integration point to the next: material that cracks
//! ([`crate::phase_field`]) or whose density changes.
//!
//! The material is isotropic and the point's whole stiffness is multiplied by one number, its
//! *share*, so K = ∫ s Bᵀ D B dV. They are displacement elements with their full integration rule.
//!
//! The strain energy at share 1 is given in two parts, after C. Miehe, M. Hofacker, F. Welschinger
//! ("A phase field model for rate-independent crack propagation", *Comput. Methods Appl. Mech.
//! Engrg* 199:2765–2778, 2010), from the principal strains εᵢ: what opens the material and what
//! presses it together,
//!
//! ```text
//! ψ± = ½ λ ⟨tr ε⟩±² + μ Σ ⟨εᵢ⟩±²,    ψ⁺ + ψ⁻ = ½ ε : D : ε
//! ```

use fieldcraft_model::ElementKind;

use crate::dense::Matrix;
use crate::element::{Formulation, Solid, accumulate_symmetric, b_block};
use crate::material::{Elasticity, principal};
use crate::plane::{Elasticity2, Plane, Theory, accumulate};
use crate::{Error, Result};

/// How far an isotropic matrix's entries may be from λ and μ, relative to its largest.
const ISOTROPY: f64 = 1e-8;

#[derive(Debug, Clone, Copy)]
enum Body<'a> {
    Solid(Solid<'a>, Elasticity),
    Plane(Plane<'a>, Elasticity2),
}

/// An element whose stiffness has a share at each integration point.
#[derive(Debug, Clone, Copy)]
pub struct Graded<'a> {
    body: Body<'a>,
    lambda: f64,
    mu: f64,
    /// εzz per εxx + εyy in plane stress, else 0.
    thinning: f64,
}

/// An integration point: its volume, the shape functions, and their gradients (in 2D the hoop
/// strain's N/r stands third).
pub(crate) struct At {
    pub(crate) dv: f64,
    pub(crate) shape: Vec<f64>,
    pub(crate) columns: Vec<[f64; 3]>,
}

pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

impl<'a> Graded<'a> {
    /// A solid element, or a 2D one of `theory`, with the isotropic stiffness `d`.
    pub fn new(kind: ElementKind, xyz: &'a [[f64; 3]], theory: Option<Theory>, d: &Elasticity) -> Result<Graded<'a>> {
        let (lambda, mu) = (d[0][1], d[3][3]);
        let largest = d.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
        let isotropic = d.iter().enumerate().all(|(i, row)| {
            row.iter().enumerate().all(|(j, v)| {
                let want = match (i < 3 && j < 3, i == j) {
                    (true, true) => lambda + 2.0 * mu,
                    (true, false) => lambda,
                    (false, true) => mu,
                    (false, false) => 0.0,
                };
                (v - want).abs() <= ISOTROPY * largest
            })
        });
        if !isotropic {
            return Err(Error::NotSupported("cracks or a changing density in a material that is not isotropic".into()));
        }
        let mut thinning = 0.0;
        let body = match theory {
            None => Body::Solid(Solid::new(kind, xyz, Formulation::Full)?, *d),
            Some(theory) => {
                match theory {
                    Theory::PlaneStress { .. } => thinning = -lambda / (lambda + 2.0 * mu),
                    Theory::PlaneStrain { .. } | Theory::Axisymmetric => {}
                    Theory::GeneralizedPlaneStrain { .. } => {
                        return Err(Error::NotSupported("cracks or a changing density in generalized plane strain elements".into()));
                    }
                }
                Body::Plane(Plane::new(kind, xyz, Formulation::Full, theory)?, theory.elasticity(d)?)
            }
        };
        Ok(Graded { body, lambda, mu, thinning })
    }

    /// Displacement components per node.
    pub fn components(&self) -> usize {
        if matches!(self.body, Body::Solid(..)) { 3 } else { 2 }
    }

    /// How many integration points there are.
    pub fn points(&self) -> usize {
        match &self.body {
            Body::Solid(e, _) => e.ty.full.points().len(),
            Body::Plane(e, _) => e.ty.full.points().len(),
        }
    }

    /// Visit the integration points in order.
    pub(crate) fn each(&self, mut visit: impl FnMut(usize, &At)) -> Result<()> {
        match &self.body {
            Body::Solid(e, _) => {
                for (i, p) in e.ty.full.points().into_iter().enumerate() {
                    let g = e.gradients(p.xi)?;
                    let columns = g.dx.get(..e.ty.nodes).unwrap_or_default().to_vec();
                    visit(i, &At { dv: g.det * p.weight, shape: g.shape.values().to_vec(), columns });
                }
            }
            Body::Plane(e, _) => {
                for (i, p) in e.ty.full.points().into_iter().enumerate() {
                    let a = e.at(&p)?;
                    let columns = a.g.get(..e.ty.nodes).unwrap_or_default().to_vec();
                    visit(i, &At { dv: a.dv, shape: a.shape.values().to_vec(), columns });
                }
            }
        }
        Ok(())
    }

    /// ∇N of a nodal field: the hoop entry of a 2D column is no gradient.
    pub(crate) fn gradient(&self, column: &[f64; 3]) -> [f64; 3] {
        if matches!(self.body, Body::Solid(..)) { *column } else { [column[0], column[1], 0.0] }
    }

    /// The strain (xx, yy, zz, xy, xz, yz) at a point for the nodes' displacements.
    fn strain(&self, at: &At, u: &[f64]) -> [f64; 6] {
        let mut e = [0.0; 6];
        if matches!(self.body, Body::Solid(..)) {
            for (g, u) in at.columns.iter().zip(u.as_chunks::<3>().0) {
                for (e, row) in e.iter_mut().zip(b_block(g)) {
                    *e += dot(&row, u);
                }
            }
        } else {
            for (g, u) in at.columns.iter().zip(u.as_chunks::<2>().0) {
                e[0] += g[0] * u[0];
                e[1] += g[1] * u[1];
                e[2] += g[2] * u[0];
                e[3] += g[1] * u[0] + g[0] * u[1];
            }
            e[2] += self.thinning * (e[0] + e[1]);
        }
        e
    }

    pub fn nodes(&self) -> usize {
        match &self.body {
            Body::Solid(e, _) => e.ty.nodes,
            Body::Plane(e, _) => e.ty.nodes,
        }
    }

    /// A nodal field's value at each point.
    pub fn values(&self, nodal: &[f64]) -> Result<Vec<f64>> {
        let mut out = Vec::with_capacity(self.points());
        self.each(|_, at| out.push(dot(&at.shape, nodal)))?;
        Ok(out)
    }

    /// The stress (xx, yy, zz, xy, xz, yz) at each point for the nodes' displacements, at whole
    /// stiffness.
    pub fn stresses(&self, u: &[f64]) -> Result<Vec<[f64; 6]>> {
        let mut out = Vec::with_capacity(self.points());
        self.each(|_, at| {
            let e = self.strain(at, u);
            let swell = self.lambda * (e[0] + e[1] + e[2]);
            let normal = |e: f64| swell + 2.0 * self.mu * e;
            out.push([normal(e[0]), normal(e[1]), normal(e[2]), self.mu * e[3], self.mu * e[4], self.mu * e[5]]);
        })?;
        Ok(out)
    }

    /// The strain energy density of the `stress` at whole stiffness.
    pub fn energy_of(&self, stress: &[f64; 6]) -> f64 {
        let [xx, yy, zz, xy, xz, yz] = *stress;
        let trace = xx + yy + zz;
        let square = xx * xx + yy * yy + zz * zz + 2.0 * (xy * xy + xz * xz + yz * yz);
        (square - self.lambda / (3.0 * self.lambda + 2.0 * self.mu) * trace * trace) / (4.0 * self.mu)
    }

    /// ∫ v dV for the `values` v at the points.
    pub fn integral(&self, values: &[f64]) -> Result<f64> {
        let mut out = 0.0;
        self.each(|p, at| out += at.dv * values.get(p).copied().unwrap_or(0.0))?;
        Ok(out)
    }

    /// ∫ Nᵢ² v dV per node for the `values` v at the points: over the same of v = 1 it is a mean of
    /// v around the node, and N² keeps every weight positive on quadratic elements too.
    pub fn around<const M: usize>(&self, values: &[[f64; M]]) -> Result<Vec<[f64; M]>> {
        let mut out = vec![[0.0; M]; self.nodes()];
        self.each(|p, at| {
            let Some(v) = values.get(p) else { return };
            for (sum, n) in out.iter_mut().zip(&at.shape) {
                for (x, v) in sum.iter_mut().zip(v) {
                    *x += at.dv * n * n * v;
                }
            }
        })?;
        Ok(out)
    }

    /// The stiffness with the `share` of each point.
    pub fn stiffness(&self, share: &[f64]) -> Result<Matrix> {
        let mut k = Matrix::zeros(self.nodes() * self.components());
        self.each(|i, at| {
            let w = at.dv * share.get(i).copied().unwrap_or(0.0);
            match &self.body {
                Body::Solid(_, d) => accumulate_symmetric(&mut k.data, &at.columns, d, w),
                Body::Plane(_, d) => accumulate(&mut k.data, &at.columns, d, w),
            }
        })?;
        Ok(k)
    }

    /// [ψ⁺, ψ⁻] at each point for the nodes' displacements.
    pub fn energies(&self, u: &[f64]) -> Result<Vec<[f64; 2]>> {
        let mut out = Vec::with_capacity(self.points());
        self.each(|_, at| {
            let [xx, yy, zz, xy, xz, yz] = self.strain(at, u);
            let principal = principal(&[xx, yy, zz, 0.5 * xy, 0.5 * xz, 0.5 * yz]);
            let part = |sign: f64| {
                let square = |v: f64| (sign * v).max(0.0) * (sign * v).max(0.0);
                0.5 * self.lambda * square(xx + yy + zz) + self.mu * principal.iter().map(|e| square(*e)).sum::<f64>()
            };
            out.push([part(1.0), part(-1.0)]);
        })?;
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::{isotropic, orthotropic};

    const CUBE: [[f64; 3]; 8] =
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]];

    fn close(got: f64, want: f64) {
        assert!((got - want).abs() <= 1e-10 * want.abs().max(1.0), "{got} against {want}");
    }

    fn moved(xyz: &[[f64; 3]], components: usize, gradient: [[f64; 3]; 3]) -> Vec<f64> {
        xyz.iter().flat_map(|x| (0..components).map(|i| dot(&gradient[i], x)).collect::<Vec<_>>()).collect()
    }

    /// The parts of the energy add up to ½ ε:C:ε when all principal strains have the sign of their
    /// sum, and swap when the strain is reversed.
    #[test]
    fn the_energy_splits_by_sign() {
        let d = isotropic(10.0, 0.25).unwrap();
        let (lambda, mu) = (4.0, 4.0);
        let e = Graded::new(ElementKind::Hex8, &CUBE, None, &d).unwrap();
        assert_eq!((e.components(), e.points()), (3, 8));
        // Principal strains 0.3, −0.1 and 0.05 about turned axes: 0.1 ± 0.2 from the shear.
        let strain = [[0.1, 0.4, 0.0], [0.0, 0.1, 0.0], [0.0, 0.0, 0.05]];
        let up = 0.5 * lambda * 0.25 * 0.25 + mu * (0.09 + 0.0025);
        let down = mu * 0.01;
        for (sign, want) in [(1.0, [up, down]), (-1.0, [down, up])] {
            for got in e.energies(&moved(&CUBE, 3, strain.map(|r| r.map(|v| sign * v)))).unwrap() {
                close(got[0], want[0]);
                close(got[1], want[1]);
            }
        }
    }

    /// The stiffness gives twice the share of the energy, in every theory.
    #[test]
    fn the_stiffness_holds_its_share_of_the_energy() {
        let d = isotropic(10.0, 0.25).unwrap();
        let square = [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [1.0, 1.0, 0.0]];
        let pull = [[0.02, 0.0, 0.0], [0.0, 0.03, 0.0], [0.0, 0.0, 0.01]];
        for theory in [None, Some(Theory::PlaneStress { thickness: 1.0 }), Some(Theory::PlaneStrain { thickness: 1.0 }), Some(Theory::Axisymmetric)] {
            let (kind, xyz): (_, &[[f64; 3]]) = if theory.is_none() { (ElementKind::Hex8, &CUBE) } else { (ElementKind::Quad4, &square) };
            let e = Graded::new(kind, xyz, theory, &d).unwrap();
            assert_eq!(e.nodes(), xyz.len());
            let u = moved(xyz, e.components(), pull);
            // A share that follows x, by way of the nodes.
            let share = e.values(&xyz.iter().map(|x| x[0]).collect::<Vec<_>>()).unwrap();
            let psi = e.energies(&u).unwrap();
            for (s, psi) in e.stresses(&u).unwrap().iter().zip(&psi) {
                close(e.energy_of(s), psi[0] + psi[1]);
            }
            let mut held = 0.0;
            e.each(|p, at| held += at.dv * share[p] * (psi[p][0] + psi[p][1])).unwrap();
            let twice = dot(&e.stiffness(&share).unwrap().mul_vec(&u), &u);
            assert!((twice / (2.0 * held) - 1.0).abs() < 1e-9, "{theory:?}: {twice} against {}", 2.0 * held);
        }
    }

    /// Over the cube ∫ x dV = ½, and ∫ Nᵢ² dV = (⅓)³ at every corner.
    #[test]
    fn values_are_summed_and_gathered_at_the_nodes() {
        let e = Graded::new(ElementKind::Hex8, &CUBE, None, &isotropic(10.0, 0.25).unwrap()).unwrap();
        let x = e.values(&CUBE.iter().map(|x| x[0]).collect::<Vec<_>>()).unwrap();
        close(e.integral(&x).unwrap(), 0.5);
        for [v, twice] in e.around(&[[1.0, 2.0]; 8]).unwrap() {
            close(v, 1.0 / 27.0);
            close(twice, 2.0 / 27.0);
        }
    }

    #[test]
    fn what_has_no_share_is_refused() {
        let d = orthotropic([10.0, 5.0, 5.0], [0.2; 3], [3.0; 3]).unwrap();
        assert!(matches!(Graded::new(ElementKind::Hex8, &CUBE, None, &d), Err(Error::NotSupported(_))));
        let d = isotropic(10.0, 0.25).unwrap();
        let square = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
        let theory = Theory::GeneralizedPlaneStrain { thickness: 1.0, reference: [0.0; 2] };
        assert!(matches!(Graded::new(ElementKind::Quad4, &square, Some(theory), &d), Err(Error::NotSupported(_))));
    }
}
