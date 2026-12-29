//! The electrostatic potential in a solid or a 2D section: ∇·(ε∇φ) = 0, E = −∇φ.
//!
//! The Galerkin form, one potential a node, is the Poisson matrix K = ∫ ε ∇Nᵀ∇N dV (J.-M. Jin, *The
//! Finite Element Method in Electromagnetics*, 3rd ed., Wiley 2014, §4.3 and §5.3). On a boundary
//! without a condition no field line crosses: D·n = 0.

use fieldcraft_model::{ElementKind, Extent};

use crate::basis::Basis;
use crate::dense::Matrix;
use crate::element::{ElementType, element_type};
use crate::plane::plane_type;
use crate::quadrature::Rule;
use crate::{Error, Result};

/// The field at an integration point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FieldPoint {
    /// −∇φ, V/m.
    pub field: [f64; 3],
    /// The weight of the point, a volume.
    pub volume: f64,
}

/// An element with a potential at each node.
#[derive(Debug, Clone, Copy)]
pub struct Electrostatic<'a> {
    pub ty: &'static ElementType,
    pub rule: Rule,
    basis: Basis,
    xyz: &'a [[f64; 3]],
    /// What a 2D element is a section of; `None` for a solid.
    extent: Option<Extent>,
}

impl<'a> Electrostatic<'a> {
    pub fn new(kind: ElementKind, xyz: &'a [[f64; 3]], extent: Option<Extent>) -> Result<Electrostatic<'a>> {
        // The radius of a revolved section raises the integrand's degree, which the fuller rule takes.
        let (ty, rule) = match extent {
            Some(_) => plane_type(kind).map(|t| (t, t.mass))?,
            None => element_type(kind).map(|t| (t, t.full))?,
        };
        if xyz.len() != ty.nodes {
            return Err(Error::Invalid(format!("a {} element has {} nodes, got {}", kind.name(), ty.nodes, xyz.len())));
        }
        fieldcraft_model::check_coordinates(xyz.as_flattened()).map_err(|e| Error::Invalid(e.to_string()))?;
        Ok(Electrostatic { ty, rule, basis: Basis::of(kind), xyz, extent })
    }

    /// Visit the points: the gradients and the volume.
    fn each(&self, mut visit: impl FnMut(&[[f64; 3]], f64)) -> Result<()> {
        for p in self.rule.points() {
            let s = self.basis.eval(p.xi);
            let g = self.basis.gradients(&s, self.xyz)?;
            let depth = self.extent.map_or(1.0, |e| {
                let at = s.values().iter().zip(self.xyz).fold([0.0; 3], |at, (n, x)| [0, 1, 2].map(|c| at[c] + n * x[c]));
                e.at(at)
            });
            visit(g.gradients(), g.det * p.weight * depth);
        }
        Ok(())
    }

    /// ∫ ε ∇Nᵀ∇N dV.
    pub fn matrix(&self, permittivity: f64) -> Result<Matrix> {
        let mut m = Matrix::zeros(self.ty.nodes);
        self.each(|g, w| {
            for (i, gi) in g.iter().enumerate() {
                for (j, gj) in g.iter().enumerate() {
                    m.add(i, j, w * permittivity * (gi[0] * gj[0] + gi[1] * gj[1] + gi[2] * gj[2]));
                }
            }
        })?;
        Ok(m)
    }

    /// The field of the nodes' potentials at the points.
    pub fn field(&self, potential: &[f64]) -> Result<Vec<FieldPoint>> {
        let mut out = Vec::new();
        self.each(|g, volume| {
            let field = g.iter().zip(potential).fold([0.0; 3], |e, (g, v)| [0, 1, 2].map(|c| e[c] - g[c] * v));
            out.push(FieldPoint { field, volume });
        })?;
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const QUAD: [[f64; 3]; 4] = [[1.0, 0.0, 0.0], [3.0, 0.1, 0.0], [3.2, 1.0, 0.0], [1.1, 1.2, 0.0]];
    const TET: [[f64; 3]; 4] = [[0.0; 3], [1.0, 0.0, 0.0], [0.1, 2.0, 0.0], [0.2, 0.3, 3.0]];

    /// A linear potential has its field, and φᵀKφ is ε E² times the volume.
    #[test]
    fn a_uniform_field_has_its_energy() {
        let cases = [
            (ElementKind::Quad4, &QUAD, Some(Extent::Thickness(0.5))),
            (ElementKind::Quad4, &QUAD, Some(Extent::Revolved)),
            (ElementKind::Tet4, &TET, None),
        ];
        for (kind, xyz, extent) in cases {
            let e = Electrostatic::new(kind, xyz, extent).unwrap();
            let v: Vec<f64> = xyz.iter().map(|x| 5.0 - 2.0 * x[0] + 3.0 * x[1]).collect();
            let points = e.field(&v).unwrap();
            for p in &points {
                assert!(p.field.iter().zip([2.0, -3.0, 0.0]).all(|(a, b)| (a - b).abs() < 1e-12), "{p:?}");
            }
            let volume: f64 = points.iter().map(|p| p.volume).sum();
            let m = e.matrix(4.0).unwrap();
            let energy: f64 = m.mul_vec(&v).iter().zip(&v).map(|(a, b)| a * b).sum();
            assert!((energy / (4.0 * 13.0 * volume) - 1.0).abs() < 1e-12, "{energy}");
        }
        // The tetrahedron's volume, and the section's area times its thickness.
        let volume = |k, x: &[[f64; 3]], e| Electrostatic::new(k, x, e).unwrap().field(&[0.0; 4]).unwrap().iter().map(|p| p.volume).sum::<f64>();
        assert!((volume(ElementKind::Tet4, &TET, None) - 1.0).abs() < 1e-13);
        let area = 0.5 * (0..4).map(|i| (QUAD[i], QUAD[(i + 1) % 4])).map(|(a, b)| a[0] * b[1] - b[0] * a[1]).sum::<f64>();
        assert!((volume(ElementKind::Quad4, &QUAD, Some(Extent::Thickness(0.5))) - 0.5 * area).abs() < 1e-13);
    }

    #[test]
    fn a_solid_is_no_section() {
        assert!(Electrostatic::new(ElementKind::Tet4, &TET, Some(Extent::Revolved)).is_err());
        assert!(Electrostatic::new(ElementKind::Quad4, &QUAD, None).is_err());
        assert!(Electrostatic::new(ElementKind::Tet4, &TET[..3], None).is_err());
    }
}
