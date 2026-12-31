//! The section of a duct that a conducting liquid flows along through a magnetic field
//! ([`fieldcraft_model`]'s 2D elements): the linear problem of fully developed magnetohydrodynamic flow.
//!
//! With w the velocity along the duct, h the current's stream function (j = (∂h/∂y, −∂h/∂x), the
//! induced field) and B across the duct (J. A. Shercliff, *Steady motion of conducting fluids in pipes
//! under transverse magnetic fields*, Proc. Camb. Phil. Soc. 49:136–144, 1953),
//!
//! μ∇²w + B·∇h + G = 0,   ∇²h/σ + B·∇w = 0.
//!
//! In ŵ = μw/G and ĥ = h √(μ/σ)/G, with β = B√(σ/μ), both have the same size,
//!
//! ∇²ŵ + β·∇ĥ = −1,   ∇²ĥ + β·∇ŵ = 0,
//!
//! and their Galerkin form is symmetric and quasi-definite,
//!
//! ```text
//! | K  Dᵀ | |ŵ|   |∫N|       K = ∫ ∇Nᵀ∇N dA
//! | D  −K | |ĥ| = | 0 |       D = ∫ Nᵀ β·∇N dA
//! ```
//!
//! the first row's β·∇ĥ by parts, which leaves nothing at a wall, where the velocity is held, nor at a
//! symmetry plane that β lies in or that holds ĥ. Every integral is on one rule, so the power the
//! pressure puts in, ∫ŵ, is the sum of the viscous and the current's losses, ŵᵀKŵ + ĥᵀKĥ, to round-off.

use fieldcraft_model::ElementKind;
use fieldcraft_model::nodal::edge_points;

use crate::basis::Basis;
use crate::dense::Matrix;
use crate::element::ElementType;
use crate::plane::plane_type;
use crate::{Error, Result};

/// An element's matrices and integrals.
#[derive(Debug, Clone, PartialEq)]
pub struct DuctMatrices {
    /// The matrix of the module docs, ŵ and ĥ of each node together.
    pub matrix: Matrix,
    /// ∫ N dA.
    pub source: Vec<f64>,
}

/// The gradients at an integration point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DuctPoint {
    /// ∇ŵ and ∇ĥ.
    pub velocity: [f64; 2],
    pub stream: [f64; 2],
    /// The weight of the point, an area.
    pub area: f64,
}

/// A plane element of a duct's section.
#[derive(Debug, Clone, Copy)]
pub struct Duct<'a> {
    ty: &'static ElementType,
    basis: Basis,
    xyz: &'a [[f64; 3]],
}

impl<'a> Duct<'a> {
    pub fn new(kind: ElementKind, xyz: &'a [[f64; 3]]) -> Result<Duct<'a>> {
        let ty = plane_type(kind)?;
        if xyz.len() != ty.nodes {
            return Err(Error::Invalid(format!("a {} element has {} nodes, got {}", kind.name(), ty.nodes, xyz.len())));
        }
        fieldcraft_model::check_coordinates(xyz.as_flattened()).map_err(|e| Error::Invalid(e.to_string()))?;
        Ok(Duct { ty, basis: Basis::of(kind), xyz })
    }

    /// Visit the points: shape values, gradients and weight.
    fn each(&self, mut visit: impl FnMut(&[f64], &[[f64; 3]], f64)) -> Result<()> {
        for p in self.ty.mass.points() {
            let s = self.basis.eval(p.xi);
            let g = self.basis.gradients(&s, self.xyz)?;
            visit(s.values(), g.gradients(), g.det * p.weight);
        }
        Ok(())
    }

    pub fn matrices(&self, beta: [f64; 2]) -> Result<DuctMatrices> {
        let mut matrix = Matrix::zeros(2 * self.ty.nodes);
        let mut source = vec![0.0; self.ty.nodes];
        self.each(|n, g, w| {
            for (f, n) in source.iter_mut().zip(n) {
                *f += w * n;
            }
            for (i, (ni, gi)) in n.iter().zip(g).enumerate() {
                for (j, gj) in g.iter().enumerate() {
                    let k = w * (gi[0] * gj[0] + gi[1] * gj[1]);
                    let d = w * ni * (beta[0] * gj[0] + beta[1] * gj[1]);
                    matrix.add(2 * i, 2 * j, k);
                    matrix.add(2 * i + 1, 2 * j + 1, -k);
                    matrix.add(2 * i + 1, 2 * j, d);
                    matrix.add(2 * j, 2 * i + 1, d);
                }
            }
        })?;
        Ok(DuctMatrices { matrix, source })
    }

    /// The gradients of the nodes' ŵ and ĥ at the points.
    pub fn gradients(&self, velocity: &[f64], stream: &[f64]) -> Result<Vec<DuctPoint>> {
        let mut out = Vec::new();
        self.each(|_, g, area| {
            let of = |v: &[f64]| g.iter().zip(v).fold([0.0; 2], |s, (g, v)| [s[0] + g[0] * v, s[1] + g[1] * v]);
            out.push(DuctPoint { velocity: of(velocity), stream: of(stream), area });
        })?;
        Ok(out)
    }
}

/// ∫ Nᵀ N ds along an edge of 2 or 3 nodes, the mid-side one last.
pub fn edge_mass(xyz: &[[f64; 3]]) -> Result<Matrix> {
    // The node count is checked before the matrix is allocated.
    let points = edge_points(xyz.len()).map_err(|e| Error::Invalid(e.to_string()))?;
    let mut out = Matrix::zeros(xyz.len());
    for p in points {
        let mut t = [0.0; 3];
        for (at, d) in xyz.iter().zip(&p.dxi) {
            t.iter_mut().zip(at).for_each(|(t, x)| *t += d * x);
        }
        let ds = p.weight * t.iter().map(|x| x * x).sum::<f64>().sqrt();
        for (i, ni) in p.n.iter().enumerate() {
            for (j, nj) in p.n.iter().enumerate() {
                out.add(i, j, ds * ni * nj);
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    const QUAD: [[f64; 3]; 4] = [[0.0, 0.0, 0.0], [2.0, 0.1, 0.0], [2.2, 1.0, 0.0], [0.1, 1.2, 0.0]];

    /// Symmetric; a uniform ŵ and ĥ do nothing; ∫N adds up to the area.
    #[test]
    fn the_matrix_is_symmetric_and_knows_constants() {
        let e = Duct::new(ElementKind::Quad4, &QUAD).unwrap();
        let m = e.matrices([3.0, -2.0]).unwrap();
        for i in 0..8 {
            for j in 0..8 {
                assert!((m.matrix.get(i, j) - m.matrix.get(j, i)).abs() < 1e-14);
            }
        }
        // Σ over ŵ's columns: K of a constant and D of a constant.
        for i in 0..8 {
            assert!((0..4).map(|j| m.matrix.get(i, 2 * j)).sum::<f64>().abs() < 1e-13, "row {i}");
        }
        let area = 0.5 * (0..4).map(|i| (QUAD[i], QUAD[(i + 1) % 4])).map(|(a, b)| a[0] * b[1] - b[0] * a[1]).sum::<f64>();
        assert!((m.source.iter().sum::<f64>() - area).abs() < 1e-13);
        assert!(Duct::new(ElementKind::Quad4, &QUAD[..3]).is_err() && Duct::new(ElementKind::Tet4, &QUAD).is_err());
    }

    #[test]
    fn linear_fields_have_their_gradients() {
        let e = Duct::new(ElementKind::Quad4, &QUAD).unwrap();
        let (w, h): (Vec<f64>, Vec<f64>) = QUAD.iter().map(|x| (1.0 + 2.0 * x[0] - x[1], 3.0 * x[1])).unzip();
        for p in e.gradients(&w, &h).unwrap() {
            for (got, want) in [(p.velocity, [2.0, -1.0]), (p.stream, [0.0, 3.0])] {
                assert!((got[0] - want[0]).abs() < 1e-13 && (got[1] - want[1]).abs() < 1e-13, "{got:?}");
            }
        }
    }

    #[test]
    fn an_edge_has_its_length() {
        for xyz in [&[[0.0, 0.0, 0.0], [3.0, 4.0, 0.0]][..], &[[0.0, 0.0, 0.0], [3.0, 4.0, 0.0], [1.5, 2.0, 0.0]][..]] {
            assert!((edge_mass(xyz).unwrap().data.iter().sum::<f64>() - 5.0).abs() < 1e-13);
        }
        assert!(edge_mass(&QUAD).is_err());
    }
}
