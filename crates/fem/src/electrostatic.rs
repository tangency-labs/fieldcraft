//! The electrostatic potential in a solid or a 2D section: ∇·(ε∇φ) = 0, E = −∇φ.
//!
//! The Galerkin form, one potential a node, is the Poisson matrix K = ∫ ε ∇Nᵀ∇N dV (J.-M. Jin, *The
//! Finite Element Method in Electromagnetics*, 3rd ed., Wiley 2014, §4.3 and §5.3). On a boundary
//! without a condition no field line crosses: D·n = 0.

use fieldcraft_model::{ElementKind, Extent};

use crate::basis::Basis;
use crate::dense::{Matrix, inverse3};
use crate::element::{ElementType, element_type};
use crate::locate::{center, inside};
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

    /// The natural coordinates of a point of the element, if it is in it but for `tolerance`: by Newton's
    /// iteration from `seed`, or the element's middle. A 2D element's points have z = 0.
    pub fn locate(&self, point: [f64; 3], seed: Option<[f64; 3]>, tolerance: f64) -> Option<[f64; 3]> {
        let (low, high) = self.xyz.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(low, high), x| {
            ([0, 1, 2].map(|c| low[c].min(x[c])), [0, 1, 2].map(|c| high[c].max(x[c])))
        });
        let size = (0..3).map(|c| high[c] - low[c]).fold(0.0, f64::max);
        // A curved side may bulge past its nodes, by less than the element's size. A 2D element's points are
        // projected to its plane, so its z is not bounded.
        let planar = self.extent.is_some();
        if (0..3).any(|c| !(planar && c == 2) && !(point[c] >= low[c] - size && point[c] <= high[c] + size)) {
            return None;
        }
        // Newton's iteration works on coordinates relative to the first node, so a small element far from the
        // origin keeps its digits.
        let origin = self.xyz.first().copied().unwrap_or_default();
        let local = [0, 1, 2].map(|c| point[c] - origin[c]);
        let mut xi = seed.unwrap_or_else(|| center(self.ty.kind));
        for _ in 0..NEWTON {
            let s = self.basis.eval(xi);
            let (mut left, mut jacobian) = (local, [[0.0; 3]; 3]);
            for ((n, d), x) in s.values().iter().zip(s.derivatives()).zip(self.xyz) {
                for c in 0..3 {
                    left[c] -= n * (x[c] - origin[c]);
                    for a in 0..3 {
                        jacobian[a][c] += d[a] * (x[c] - origin[c]);
                    }
                }
            }
            if self.extent.is_some() {
                (left[2], jacobian[2]) = (0.0, [0.0, 0.0, 1.0]);
            }
            let (inverse, _) = inverse3(&jacobian)?;
            let step = [0, 1, 2].map(|a| (0..3).map(|c| left[c] * inverse[c][a]).sum::<f64>());
            xi = [0, 1, 2].map(|a| xi[a] + step[a]);
            let moved = step.iter().map(|s| s.abs()).fold(0.0, f64::max);
            // Far outside: a curved map means nothing there.
            if !(moved < FAR && xi.iter().all(|x| x.abs() < FAR)) {
                return None;
            }
            if moved < 0.01 * tolerance {
                return inside(self.ty.kind, xi, tolerance).then_some(xi);
            }
        }
        None
    }

    /// Where natural coordinates are.
    pub fn place(&self, xi: [f64; 3]) -> [f64; 3] {
        self.basis.eval(xi).values().iter().zip(self.xyz).fold([0.0; 3], |at, (n, x)| [0, 1, 2].map(|c| at[c] + n * x[c]))
    }

    /// The potential and the field −∇φ at natural coordinates.
    pub fn at(&self, xi: [f64; 3], potential: &[f64]) -> Result<(f64, [f64; 3])> {
        let s = self.basis.eval(xi);
        let g = self.basis.gradients(&s, self.xyz)?;
        let value = s.values().iter().zip(potential).map(|(n, v)| n * v).sum();
        Ok((value, g.gradients().iter().zip(potential).fold([0.0; 3], |e, (g, v)| [0, 1, 2].map(|c| e[c] - g[c] * v))))
    }

    /// The sides that natural coordinates are on, or closer to than `within`, by their numbers in the
    /// element's faces, or a 2D element's edges: the reference element's sides are flat.
    pub fn sides_at(&self, xi: [f64; 3], within: f64) -> Vec<usize> {
        let distance = |side: &[usize]| {
            let (a, normal) = self.reference_side(side);
            let size = normal.iter().map(|n| n * n).sum::<f64>().sqrt();
            xi.iter().zip(a).zip(normal).map(|((x, a), n)| (x - a) * n).sum::<f64>().abs() / size
        };
        let sides = if self.extent.is_some() { self.ty.kind.edges() } else { self.ty.kind.faces() };
        sides.iter().enumerate().filter(|(_, s)| distance(s) <= within).map(|(i, _)| i).collect()
    }

    /// A corner of a side of the reference element, and the side's normal there (not of unit length).
    fn reference_side(&self, side: &[usize]) -> ([f64; 3], [f64; 3]) {
        let node = |i: usize| side.get(i).and_then(|k| self.basis.nodes().get(*k)).copied().unwrap_or_default();
        let a = node(0);
        let from = |x: [f64; 3]| [x[0] - a[0], x[1] - a[1], x[2] - a[2]];
        let along = from(node(1));
        let normal = match self.extent {
            Some(_) => [along[1], -along[0], 0.0],
            None => cross(along, from(node(2))),
        };
        (a, normal)
    }

    /// The normal in space of side `side` at its middle, into the element (not of unit length): the gradient there of
    /// the distance from the reference element's side, so that it is right on a warped or curved side too.
    pub fn normal_of(&self, side: usize) -> Option<[f64; 3]> {
        let middle = self.middle_of(side, 0.0)?;
        let sides = if self.extent.is_some() { self.ty.kind.edges() } else { self.ty.kind.faces() };
        let (_, normal) = self.reference_side(sides.get(side)?);
        let deep = center(self.ty.kind);
        let inwards = (0..3).map(|a| normal[a] * (deep[a] - middle[a])).sum::<f64>().signum();
        // Relative to the first node, as in `locate`.
        let origin = self.xyz.first().copied().unwrap_or_default();
        let s = self.basis.eval(middle);
        let mut jacobian = [[0.0; 3]; 3];
        for (d, x) in s.derivatives().iter().zip(self.xyz) {
            for a in 0..3 {
                for c in 0..3 {
                    jacobian[a][c] += d[a] * (x[c] - origin[c]);
                }
            }
        }
        if self.extent.is_some() {
            jacobian[2] = [0.0, 0.0, 1.0];
        }
        let (inverse, _) = inverse3(&jacobian)?;
        Some([0, 1, 2].map(|c| inwards * (0..3).map(|a| inverse[c][a] * normal[a]).sum::<f64>()))
    }

    /// The natural coordinates of the middle of side `side`, moved into the element by a share `inwards`
    /// of the way to its own middle.
    pub fn middle_of(&self, side: usize, inwards: f64) -> Option<[f64; 3]> {
        let sides = if self.extent.is_some() { self.ty.kind.edges() } else { self.ty.kind.faces() };
        let corners: Vec<[f64; 3]> =
            sides.get(side)?.iter().filter(|k| **k < self.ty.corners).filter_map(|k| self.basis.nodes().get(*k).copied()).collect();
        let share = 1.0 / corners.len() as f64;
        let middle = corners.iter().fold([0.0; 3], |m, x| [0, 1, 2].map(|c| m[c] + share * x[c]));
        let deep = center(self.ty.kind);
        Some([0, 1, 2].map(|c| middle[c] + inwards * (deep[c] - middle[c])))
    }
}

/// Most of Newton's iterations for a point, and how far outside the reference element they may go.
const NEWTON: usize = 32;
const FAR: f64 = 20.0;

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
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

    /// A point comes back from its place, one outside does not, and a side's middle is on that side.
    #[test]
    fn points_are_found() {
        for (kind, xyz, extent, inner) in
            [(ElementKind::Quad4, &QUAD, Some(Extent::Revolved), [0.3, -0.9, 0.0]), (ElementKind::Tet4, &TET, None, [0.2, 0.1, 0.6])]
        {
            let e = Electrostatic::new(kind, xyz, extent).unwrap();
            let found = e.locate(e.place(inner), None, 1e-9).unwrap();
            assert!(found.iter().zip(inner).all(|(a, b)| (a - b).abs() < 1e-9), "{found:?}");
            assert_eq!(e.locate([-0.5, -0.5, 0.0], None, 1e-9), None);
            assert_eq!(e.locate([90.0, 0.0, 0.0], None, 1e-9), None);
            let v: Vec<f64> = xyz.iter().map(|x| 5.0 - 2.0 * x[0] + 3.0 * x[1]).collect();
            let ([x, y, _], (value, field)) = (e.place(inner), e.at(inner, &v).unwrap());
            assert!((value - (5.0 - 2.0 * x + 3.0 * y)).abs() < 1e-12 && (field[0] - 2.0).abs() < 1e-12 && (field[1] + 3.0).abs() < 1e-12);
            for side in 0..4 {
                let at = e.middle_of(side, 1e-6).unwrap();
                assert!(inside(kind, at, 0.0) && e.sides_at(at, 1e-5) == [side], "{kind:?} {side}: {at:?}");
            }
            assert_eq!(e.middle_of(9, 0.0), None);
        }
    }

    /// The side t = −1 of z = t + ¼rs and of z = t + ¼r²s is level at its middle, though the corners of the second alone
    /// would tilt it; a section's edge has its normal in the plane.
    #[test]
    fn a_warped_or_curved_side_has_its_normal() {
        let lifts: [(ElementKind, fn(f64, f64) -> f64); 2] =
            [(ElementKind::Hex8, |r, s| 0.25 * r * s), (ElementKind::Hex20, |r, s| 0.25 * r * r * s)];
        for (kind, lift) in lifts {
            let xyz: Vec<[f64; 3]> = Basis::of(kind).nodes().iter().map(|[r, s, t]| [*r, *s, t + lift(*r, *s)]).collect();
            let e = Electrostatic::new(kind, &xyz, None).unwrap();
            let side = (0..6).find(|i| e.middle_of(*i, 0.0).unwrap()[2] == -1.0).unwrap();
            let n = e.normal_of(side).unwrap();
            assert!(n[2] > 0.0 && n[0].abs() < 1e-12 * n[2] && n[1].abs() < 1e-12 * n[2], "{kind:?}: {n:?}");
            assert_eq!(e.normal_of(6), None);
        }
        let e = Electrostatic::new(ElementKind::Quad4, &QUAD, Some(Extent::Revolved)).unwrap();
        // The edge from (1, 0) to (3, 0.1) runs along (2, 0.1).
        let n = e.normal_of(0).unwrap();
        assert!(n[1] > 0.0 && n[2] == 0.0 && (2.0 * n[0] + 0.1 * n[1]).abs() < 1e-12, "{n:?}");
    }

    #[test]
    fn a_solid_is_no_section() {
        assert!(Electrostatic::new(ElementKind::Tet4, &TET, Some(Extent::Revolved)).is_err());
        assert!(Electrostatic::new(ElementKind::Quad4, &QUAD, None).is_err());
        assert!(Electrostatic::new(ElementKind::Tet4, &TET[..3], None).is_err());
    }
}
