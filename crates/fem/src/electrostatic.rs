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
use crate::quadrature::{Rule, gauss_legendre};
use crate::shape::Shape;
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
            let at = s.values().iter().zip(self.xyz).fold([0.0; 3], |at, (n, x)| [0, 1, 2].map(|c| at[c] + n * (x[c] - origin[c])));
            let mut left = [0, 1, 2].map(|c| local[c] - at[c]);
            if self.extent.is_some() {
                left[2] = 0.0;
            }
            let (inverse, _) = inverse3(&self.jacobian(&s))?;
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

    /// The shape functions at natural coordinates: the shares of a charge there that the nodes get.
    pub fn shares(&self, xi: [f64; 3]) -> Vec<f64> {
        self.basis.eval(xi).values().to_vec()
    }

    /// `rays` Gauss points a direction, 1 to 4, on side `side`; none for a side the element lacks.
    pub fn side_points(&self, side: usize, rays: u8) -> Vec<SidePoint> {
        let sides = if self.extent.is_some() { self.ty.kind.edges() } else { self.ty.kind.faces() };
        let corners: Vec<[f64; 3]> = sides
            .get(side)
            .into_iter()
            .flat_map(|s| s.iter())
            .filter(|k| **k < self.ty.corners)
            .filter_map(|k| self.basis.nodes().get(*k).copied())
            .collect();
        let from = |a: [f64; 3], b: [f64; 3]| [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        // The reference element's sides are straight, flat, and triangles or parallelograms.
        let (first, across, rule): ([f64; 3], [[f64; 3]; 2], Vec<([f64; 2], f64)>) = match (corners.as_slice(), self.extent) {
            ([a, b], Some(_)) => {
                (*a, [from(*a, *b), [0.0; 3]], gauss_legendre(usize::from(rays)).iter().map(|(x, w)| ([0.5 + 0.5 * x, 0.0], 0.5 * w)).collect())
            }
            ([a, b, c], None) => {
                let rule = if rays <= 1 { Rule::TriCentroid } else { Rule::TriConical(rays) };
                (*a, [from(*a, *b), from(*a, *c)], rule.points().iter().map(|p| ([p.xi[0], p.xi[1]], p.weight)).collect())
            }
            ([a, b, _, d], None) => {
                let points = Rule::Quad(rays).points();
                (*a, [from(*a, *b), from(*a, *d)], points.iter().map(|p| ([0.5 + 0.5 * p.xi[0], 0.5 + 0.5 * p.xi[1]], 0.25 * p.weight)).collect())
            }
            _ => ([0.0; 3], [[0.0; 3]; 2], Vec::new()),
        };
        let deep = self.place(center(self.ty.kind));
        let mean = |of: &[[f64; 3]]| of.iter().fold([0.0; 3], |m, x| [0, 1, 2].map(|c| m[c] + x[c] / of.len() as f64));
        let others: Vec<[f64; 3]> = self.basis.nodes().iter().take(self.ty.corners).filter(|x| !corners.contains(x)).copied().collect();
        let (middle, opposite) = (mean(&corners), mean(&others));
        rule.into_iter()
            .map(|([r, s], weight)| {
                let xi = [0, 1, 2].map(|c| first[c] + r * across[0][c] + s * across[1][c]);
                let jacobian = self.jacobian(&self.basis.eval(xi));
                let along = |d: [f64; 3]| [0, 1, 2].map(|c| (0..3).map(|a| d[a] * jacobian[a][c]).sum::<f64>());
                let on = self.place(xi);
                let normal = match self.extent {
                    Some(_) => cross(along(across[0]), [0.0, 0.0, 1.0]),
                    None => cross(along(across[0]), along(across[1])),
                };
                let size = normal.iter().map(|n| n * n).sum::<f64>().sqrt();
                let inwards = from(on, deep).iter().zip(normal).map(|(x, n)| x * n).sum::<f64>().signum() / size;
                // Straight across, or to the corner opposite where that is outside.
                let straight = [0, 1, 2].map(|c| opposite[c] + xi[c] - middle[c]);
                let far = if inside(self.ty.kind, straight, EDGE) { straight } else { opposite };
                SidePoint { xi, far, normal: normal.map(|n| n * inwards), area: size * weight * self.extent.map_or(1.0, |e| e.at(on)) }
            })
            .collect()
    }

    /// Natural coordinates moved a share `inwards` of the way to the element's middle.
    pub fn deeper(&self, xi: [f64; 3], inwards: f64) -> [f64; 3] {
        let deep = center(self.ty.kind);
        [0, 1, 2].map(|c| xi[c] + inwards * (deep[c] - xi[c]))
    }

    /// The rows are the position's derivatives by each natural coordinate; a 2D element's third is z's.
    fn jacobian(&self, s: &Shape) -> [[f64; 3]; 3] {
        // From the first node, so that a small element far from the origin keeps its digits.
        let origin = self.xyz.first().copied().unwrap_or_default();
        let mut jacobian = [[0.0; 3]; 3];
        for (d, x) in s.derivatives().iter().zip(self.xyz) {
            for c in 0..3 {
                for a in 0..3 {
                    jacobian[a][c] += d[a] * (x[c] - origin[c]);
                }
            }
        }
        if self.extent.is_some() {
            jacobian[2] = [0.0, 0.0, 1.0];
        }
        jacobian
    }
}

/// A point of an element's side.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SidePoint {
    pub xi: [f64; 3],
    /// The natural coordinates across the element from it.
    pub far: [f64; 3],
    /// Of unit length, into the element.
    pub normal: [f64; 3],
    /// The point's share of the side's area; of a section's edge, of what it sweeps.
    pub area: f64,
}

/// How far outside the reference element rounding may put a point of its side.
const EDGE: f64 = 1e-9; // unit-factors: a tolerance of natural coordinates, not a conversion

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
                for p in e.side_points(side, 2) {
                    let at = e.deeper(p.xi, 1e-6);
                    assert!(inside(kind, at, 0.0) && e.sides_at(at, 1e-5) == [side], "{kind:?} {side}: {at:?}");
                    let (on, in_) = (e.place(p.xi), e.place(at));
                    assert!((0..3).map(|c| (in_[c] - on[c]) * p.normal[c]).sum::<f64>() > 0.0);
                    assert!(inside(kind, p.far, 1e-9) && !e.sides_at(p.far, 1e-5).contains(&side), "{kind:?} {side}: {:?}", p.far);
                }
            }
            assert!(e.side_points(9, 1).is_empty());
        }
    }

    /// The normals of a closed surface add up to nothing over its area, and a cone's side has π(r + R)s.
    #[test]
    fn sides_have_their_area() {
        for rays in 1..=4 {
            let e = Electrostatic::new(ElementKind::Tet4, &TET, None).unwrap();
            let all: Vec<SidePoint> = (0..4).flat_map(|s| e.side_points(s, rays)).collect();
            for c in 0..3 {
                assert!(all.iter().map(|p| p.normal[c] * p.area).sum::<f64>().abs() < 1e-12, "{rays}");
            }
            // The face at z = 0.
            let flat: f64 = all.iter().filter(|p| p.normal[2] > 1.0 - 1e-12).map(|p| p.area).sum();
            assert!((flat - 1.0).abs() < 1e-12, "{flat}");
            let cone = Electrostatic::new(ElementKind::Quad4, &QUAD, Some(Extent::Revolved)).unwrap();
            let area: f64 = cone.side_points(0, rays).iter().map(|p| p.area).sum();
            assert!((area - std::f64::consts::PI * 4.0 * 2.0f64.hypot(0.1)).abs() < 1e-12, "{area}");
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
            let n = (0..6).flat_map(|i| e.side_points(i, 1)).find(|p| p.xi[2] == -1.0).unwrap().normal;
            assert!(n[2] > 0.0 && n[0].abs() < 1e-12 * n[2] && n[1].abs() < 1e-12 * n[2], "{kind:?}: {n:?}");
        }
        let e = Electrostatic::new(ElementKind::Quad4, &QUAD, Some(Extent::Revolved)).unwrap();
        // The edge from (1, 0) to (3, 0.1) runs along (2, 0.1).
        let n = e.side_points(0, 1)[0].normal;
        assert!(n[1] > 0.0 && n[2] == 0.0 && (2.0 * n[0] + 0.1 * n[1]).abs() < 1e-12, "{n:?}");
    }

    #[test]
    fn a_solid_is_no_section() {
        assert!(Electrostatic::new(ElementKind::Tet4, &TET, Some(Extent::Revolved)).is_err());
        assert!(Electrostatic::new(ElementKind::Quad4, &QUAD, None).is_err());
        assert!(Electrostatic::new(ElementKind::Tet4, &TET[..3], None).is_err());
    }
}
