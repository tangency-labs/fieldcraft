//! Matrices of a porous solid whose pores hold a fluid under pressure (M. A. Biot, "General theory
//! of three-dimensional consolidation", *J. Appl. Phys.* 12:155–164, 1941).
//!
//! The solid's displacement keeps the element's quadratic shape functions N; the pore pressure is
//! linear between the corner nodes, L_b. The pair is the Taylor–Hood one, which stays free of
//! pressure oscillations when no fluid can move yet (C. Taylor, P. Hood, *Comput. Fluids*
//! 1:73–100, 1973; O. C. Zienkiewicz et al., *Computational Geomechanics*, Wiley 1999).
//!
//! On these elements the corner functions are combinations of the quadratic ones, each its own
//! corner's plus half of those at the middles of the edges that meet there, which is how they and
//! their gradients are computed here, on straight and curved elements alike.

use fieldcraft_model::ElementKind;

use crate::dense::Matrix;
use crate::element::Solid;
use crate::plane::{Plane, Theory};
use crate::quadrature::Rule;
use crate::{Error, Result};

/// The integrals of one element, for a unit Biot coefficient, mobility and storage.
#[derive(Debug, Clone, PartialEq)]
pub struct Porous {
    /// Pressures: the element's first nodes, its corners.
    pub corners: usize,
    /// Displacement components per node: 3, or 2 for a 2D element.
    pub components: usize,
    /// ∫ (div N_i) L_b dV, a row per displacement (node by node) and a column per corner.
    pub coupling: Vec<f64>,
    /// ∫ ∇L_a · ∇L_b dV.
    pub flow: Matrix,
    /// ∫ L_a L_b dV.
    pub storage: Matrix,
}

/// The corners, when the kind has a linear pressure on quadratic displacements.
fn corners_of(kind: ElementKind) -> Result<usize> {
    match kind {
        ElementKind::Tri6 => Ok(3),
        ElementKind::Tet10 | ElementKind::Quad8 => Ok(4),
        ElementKind::Hex20 => Ok(8),
        other => Err(Error::NotSupported(format!(
            "pore pressure on {} elements: it needs tet10, hex20, tri6 or quad8, whose displacements are of a higher order than the pressure",
            other.name()
        ))),
    }
}

/// Sums the integrals over an element's points.
struct Sum {
    kind: ElementKind,
    out: Porous,
}

impl Sum {
    fn new(kind: ElementKind, nodes: usize, components: usize) -> Result<Sum> {
        let corners = corners_of(kind)?;
        let out = Porous {
            corners,
            components,
            coupling: vec![0.0; nodes * components * corners],
            flow: Matrix::zeros(corners),
            storage: Matrix::zeros(corners),
        };
        Ok(Sum { kind, out })
    }

    /// Add a point of volume `dv`: the shape values `n`, the gradients `dx`, and per node the
    /// divergence of its displacement components `div`.
    fn add(&mut self, n: &[f64], dx: &[[f64; 3]], div: &[[f64; 3]], dv: f64) {
        let corners = self.out.corners;
        // Value and gradient of each corner function.
        let mut linear: Vec<[f64; 4]> = n.iter().zip(dx).take(corners).map(|(v, g)| [*v, g[0], g[1], g[2]]).collect();
        for edge in self.kind.edges() {
            let &[a, b, middle] = *edge else { continue };
            let (Some(v), Some(g)) = (n.get(middle), dx.get(middle)) else { continue };
            for corner in [a, b] {
                if let Some(l) = linear.get_mut(corner) {
                    for (x, part) in l.iter_mut().zip([*v, g[0], g[1], g[2]]) {
                        *x += 0.5 * part;
                    }
                }
            }
        }
        for (rows, d) in self.out.coupling.chunks_exact_mut(self.out.components * corners).zip(div) {
            for (row, di) in rows.chunks_exact_mut(corners).zip(d) {
                for (x, l) in row.iter_mut().zip(&linear) {
                    *x += dv * di * l[0];
                }
            }
        }
        for (a, la) in linear.iter().enumerate() {
            for (b, lb) in linear.iter().enumerate() {
                self.out.storage.add(a, b, dv * la[0] * lb[0]);
                self.out.flow.add(a, b, dv * (la[1] * lb[1] + la[2] * lb[2] + la[3] * lb[3]));
            }
        }
    }
}

/// The integrals of a solid element.
pub fn solid(e: &Solid) -> Result<Porous> {
    let mut sum = Sum::new(e.ty.kind, e.ty.nodes, 3)?;
    for p in e.ty.full.points() {
        let g = e.gradients(p.xi)?;
        let dx = g.dx.get(..e.ty.nodes).unwrap_or_default();
        sum.add(g.shape.values(), dx, dx, g.det * p.weight);
    }
    Ok(sum.out)
}

/// The integrals of a plane strain or axisymmetric element.
pub fn plane(e: &Plane) -> Result<Porous> {
    if !matches!(e.theory, Theory::PlaneStrain { .. } | Theory::Axisymmetric) {
        return Err(Error::NotSupported("pore pressure in plane stress and generalized plane strain elements".into()));
    }
    let mut sum = Sum::new(e.ty.kind, e.ty.nodes, 2)?;
    // The axisymmetric storage integrand is degree 3 on a straight Tri6, which the 3-point rule of
    // the triangle is not exact for: the conical product of degree 4 is.
    let rule = if matches!(e.theory, Theory::Axisymmetric) && matches!(e.ty.kind, ElementKind::Tri6) { Rule::TriConical(3) } else { e.ty.full };
    for p in rule.points() {
        let a = e.at(&p)?;
        let columns = a.g.get(..e.ty.nodes).unwrap_or_default();
        // The third entry of a column is the hoop strain N/r of a radial displacement, no gradient.
        let dx: Vec<[f64; 3]> = columns.iter().map(|g| [g[0], g[1], 0.0]).collect();
        let div: Vec<[f64; 3]> = columns.iter().map(|g| [g[0] + g[2], g[1], 0.0]).collect();
        sum.add(a.shape.values(), &dx, &div, a.dv);
    }
    Ok(sum.out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::element::Formulation;

    /// The kind's nodes on given corners, mid-side nodes halfway.
    fn nodes(kind: ElementKind, corners: &[[f64; 3]]) -> Vec<[f64; 3]> {
        let mut out = corners.to_vec();
        for edge in kind.edges() {
            let (a, b) = (corners[edge[0]], corners[edge[1]]);
            out.push([0, 1, 2].map(|k| 0.5 * (a[k] + b[k])));
        }
        out
    }

    const TET: [[f64; 3]; 4] = [[0.0, 0.0, 0.0], [2.0, 0.1, 0.0], [0.2, 1.5, 0.1], [0.3, 0.2, 1.0]];
    const HEX: [[f64; 3]; 8] =
        [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.2, 1.0, 0.0], [0.0, 1.0, 0.1], [0.0, 0.0, 1.5], [2.0, 0.1, 1.5], [2.0, 1.0, 1.4], [0.1, 1.0, 1.5]];

    /// A displacement of divergence 3 against a linear pressure is three times the pressure's
    /// integral, a linear pressure's flow term is its gradient's square, and the storage sums to
    /// the volume.
    fn check(p: &Porous, xyz: &[[f64; 3]], dimension: usize, volume: f64) {
        let near = |a: f64, b: f64, what: &str| assert!((a - b).abs() < 1e-10 * (1.0 + b.abs()), "{what}: {a} against {b}");
        let pressure: Vec<f64> = xyz.iter().take(p.corners).map(|x| 1.0 + 2.0 * x[0] - x[1]).collect();
        // u = (3x + y, x) has divergence 3.
        let u: Vec<f64> = xyz.iter().flat_map(|x| [3.0 * x[0] + x[1], x[0], 0.0].into_iter().take(dimension)).collect();
        let got: f64 =
            u.iter().zip(p.coupling.chunks_exact(p.corners)).map(|(ui, row)| ui * row.iter().zip(&pressure).map(|(a, b)| a * b).sum::<f64>()).sum();
        let integral: f64 = p.storage.mul_vec(&pressure).iter().sum();
        near(got, 3.0 * integral, "coupling");
        near(p.storage.data.iter().sum(), volume, "volume");
        let flow: f64 = p.flow.mul_vec(&pressure).iter().zip(&pressure).map(|(a, b)| a * b).sum();
        near(flow, 5.0 * volume, "flow");
        for row in p.flow.data.chunks_exact(p.corners) {
            near(row.iter().sum(), 0.0, "a uniform pressure drives no flow");
        }
    }

    #[test]
    fn linear_fields_are_integrated_exactly() {
        for (kind, corners) in [(ElementKind::Tet10, TET.as_slice()), (ElementKind::Hex20, HEX.as_slice())] {
            let xyz = nodes(kind, corners);
            let e = Solid::new(kind, &xyz, Formulation::Full).unwrap();
            check(&solid(&e).unwrap(), &xyz, 3, e.volume().unwrap());
        }
        let theory = Theory::PlaneStrain { thickness: 0.5 };
        for (kind, corners) in [
            (ElementKind::Tri6, &[[0.0, 0.0, 0.0], [2.0, 0.1, 0.0], [0.2, 1.5, 0.0]][..]),
            (ElementKind::Quad8, &[[0.0, 0.0, 0.0], [2.0, 0.1, 0.0], [2.2, 1.5, 0.0], [0.1, 1.0, 0.0]][..]),
        ] {
            let xyz = nodes(kind, corners);
            let e = Plane::new(kind, &xyz, Formulation::Full, theory).unwrap();
            check(&plane(&e).unwrap(), &xyz, 2, e.volume().unwrap());
        }
    }

    /// A ring that expands evenly, u = r, has divergence 2: against a unit pressure, twice its
    /// volume.
    #[test]
    fn a_ring_counts_its_hoop_strain() {
        let xyz = nodes(ElementKind::Quad8, &[[1.0, 0.0, 0.0], [3.0, 0.0, 0.0], [3.0, 1.0, 0.0], [1.0, 1.0, 0.0]]);
        let e = Plane::new(ElementKind::Quad8, &xyz, Formulation::Full, Theory::Axisymmetric).unwrap();
        let p = plane(&e).unwrap();
        let got: f64 = xyz.iter().flat_map(|x| [x[0], 0.0]).zip(p.coupling.chunks_exact(p.corners)).map(|(u, row)| u * row.iter().sum::<f64>()).sum();
        let volume = std::f64::consts::PI * 8.0;
        assert!((got / (2.0 * volume) - 1.0).abs() < 1e-12, "{got}");
    }

    #[test]
    fn elements_without_the_pair_are_refused() {
        let e = Solid::new(ElementKind::Hex8, &HEX, Formulation::Full).unwrap();
        assert!(matches!(solid(&e), Err(Error::NotSupported(_))));
        let xyz = nodes(ElementKind::Quad8, &[[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]);
        let e = Plane::new(ElementKind::Quad8, &xyz, Formulation::Full, Theory::PlaneStress { thickness: 1.0 }).unwrap();
        assert!(matches!(plane(&e), Err(Error::NotSupported(_))));
    }
}
