//! Integrals of a slow viscous flow: velocities on the element's quadratic shape functions and a
//! pressure that is linear between its corners, the Taylor–Hood pair (C. Taylor, P. Hood, *A
//! numerical solution of the Navier–Stokes equations using the finite element technique*, Comput.
//! Fluids 1:73–100, 1973).
//!
//! With D = ½(∇u + ∇uᵀ), the shear rate γ̇ = √(2 D:D) and the viscosity μ(γ̇) of a generalised
//! Newtonian fluid (R. B. Bird, R. C. Armstrong, O. Hassager, *Dynamics of Polymeric Liquids*,
//! vol. 1, 2nd ed., Wiley 1987, ch. 4), the stress is 2μD − pI. D is kept as the six numbers
//! (D_xx, D_yy, D_zz, √2 D_xy, √2 D_yz, √2 D_zx), whose square is D:D. The derivative of 2μD is then
//!
//! 2μ (I + s D̂ D̂ᵀ),   D̂ = D/|D|,   s = d ln μ/d ln γ̇,
//!
//! symmetric, and positive definite when the stress grows with the rate, s > −1.

use fieldcraft_model::ElementKind;

use crate::basis::Basis;
use crate::dense::Matrix;
use crate::element::{Formulation, Solid};
use crate::plane::{Plane, Theory};
use crate::{Error, Result};

/// Most corners of an element.
const CORNERS: usize = 8;

/// What the integrals need at one integration point.
#[derive(Debug, Clone)]
struct Point {
    /// Its share of the volume.
    dv: f64,
    /// D per unit of each velocity component, node by node.
    modes: Vec<[f64; 6]>,
    /// The corners' linear functions.
    linear: [f64; CORNERS],
}

/// One element of the fluid.
#[derive(Debug, Clone)]
pub struct Flow {
    /// Velocity components per node: 3, or 2 in an axisymmetric section.
    pub components: usize,
    /// Pressures: the element's first nodes, its corners.
    pub corners: usize,
    points: Vec<Point>,
}

/// The matrices of a step from one velocity to the next.
#[derive(Debug, Clone, PartialEq)]
pub struct Tangent {
    /// The derivative of the viscous forces.
    pub stiffness: Matrix,
    /// ∫ (div N_i) L_b dV, a row per velocity and a column per corner.
    pub coupling: Vec<f64>,
    /// ∫ L_a L_b dV.
    pub storage: Matrix,
}

/// The forces and flows of a velocity and a pressure.
#[derive(Debug, Clone, PartialEq)]
pub struct Balance {
    /// ∫ 2μ D:D(N_i) − p div N_i dV per velocity.
    pub force: Vec<f64>,
    /// The viscous part with every point's share counted positive: the size `force` is judged by.
    pub size: Vec<f64>,
    /// ∫ L_a div u dV per corner.
    pub divergence: Vec<f64>,
    /// ∫ L_a γ̇ dV per corner: the size `divergence` is judged by.
    pub shear: Vec<f64>,
    /// ∫ 2μ D:D dV, the heat the flow makes.
    pub dissipation: f64,
    /// The largest shear rate at an integration point.
    pub largest_rate: f64,
    /// The least and largest viscosity at one.
    pub viscosity: [f64; 2],
}

/// The kind whose shape functions are the corners' linear ones.
fn linear_kind(kind: ElementKind) -> Result<ElementKind> {
    match kind {
        ElementKind::Tri6 => Ok(ElementKind::Tri3),
        ElementKind::Quad8 => Ok(ElementKind::Quad4),
        ElementKind::Tet10 => Ok(ElementKind::Tet4),
        ElementKind::Hex20 => Ok(ElementKind::Hex8),
        other => Err(Error::NotSupported(format!(
            "creeping flow in {} elements: it needs tet10 or hex20, or tri6 or quad8 for an axisymmetric section",
            other.name()
        ))),
    }
}

fn dot(a: &[f64; 6], b: &[f64; 6]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn trace(m: &[f64; 6]) -> f64 {
    m[0] + m[1] + m[2]
}

impl Flow {
    /// The element of `kind` on the nodes `xyz`: a solid, or the axisymmetric section (x the radius,
    /// y the axis) of a 2D one.
    pub fn new(kind: ElementKind, xyz: &[[f64; 3]]) -> Result<Flow> {
        let linear = Basis::of(linear_kind(kind)?);
        let half = std::f64::consts::FRAC_1_SQRT_2;
        let corners = |xi: [f64; 3]| {
            let mut out = [0.0; CORNERS];
            for (o, v) in out.iter_mut().zip(linear.eval(xi).values()) {
                *o = *v;
            }
            out
        };
        let mut points = Vec::new();
        let (components, count) = if kind.dimension() == 3 {
            let e = Solid::new(kind, xyz, Formulation::Full)?;
            for p in e.ty.full.points() {
                let g = e.gradients(p.xi)?;
                let modes = g.dx.iter().take(e.ty.nodes).flat_map(|&[x, y, z]| {
                    [[x, 0.0, 0.0, half * y, 0.0, half * z], [0.0, y, 0.0, half * x, half * z, 0.0], [0.0, 0.0, z, 0.0, half * y, half * x]]
                });
                points.push(Point { dv: g.det * p.weight, modes: modes.collect(), linear: corners(p.xi) });
            }
            (3, e.ty.corners)
        } else {
            let e = Plane::new(kind, xyz, Formulation::Full, Theory::Axisymmetric)?;
            // The radius in the ring's volume asks for more points than the full rule of a triangle.
            for p in e.ty.mass.points() {
                let a = e.at(&p)?;
                // A column's third entry is the hoop rate N/r of a radial velocity.
                let modes =
                    a.g.iter().take(e.ty.nodes).flat_map(|&[r, z, hoop]| [[r, 0.0, hoop, half * z, 0.0, 0.0], [0.0, z, 0.0, half * r, 0.0, 0.0]]);
                points.push(Point { dv: a.dv, modes: modes.collect(), linear: corners(p.xi) });
            }
            (2, e.ty.corners)
        };
        Ok(Flow { components, corners: count, points })
    }

    /// D of the velocities `u` at a point.
    fn rate(point: &Point, u: &[f64]) -> [f64; 6] {
        let mut d = [0.0; 6];
        for (m, v) in point.modes.iter().zip(u) {
            for (x, y) in d.iter_mut().zip(m) {
                *x += v * y;
            }
        }
        d
    }

    /// The volume, and ∫ γ̇² dV.
    pub fn squared_rate(&self, u: &[f64]) -> [f64; 2] {
        self.points.iter().fold([0.0; 2], |[volume, square], p| {
            let d = Flow::rate(p, u);
            [volume + p.dv, square + 2.0 * p.dv * dot(&d, &d)]
        })
    }

    /// The matrices at the velocities `u`, with `law` the viscosity and its slope s at a shear rate.
    pub fn tangent(&self, u: &[f64], law: impl Fn(f64) -> (f64, f64)) -> Tangent {
        let unknowns = self.points.first().map_or(0, |p| p.modes.len());
        let mut stiffness = Matrix::zeros(unknowns);
        let mut coupling = vec![0.0; unknowns * self.corners];
        let mut storage = Matrix::zeros(self.corners);
        for p in &self.points {
            let d = Flow::rate(p, u);
            let square = dot(&d, &d);
            let (viscosity, slope) = law((2.0 * square).sqrt());
            let w = 2.0 * viscosity * p.dv;
            let turn = if square > 0.0 { slope / square } else { 0.0 };
            let along: Vec<f64> = p.modes.iter().map(|m| dot(m, &d)).collect();
            for (i, (mi, ai)) in p.modes.iter().zip(&along).enumerate() {
                for (j, (mj, aj)) in p.modes.iter().zip(&along).enumerate().take(i + 1) {
                    let v = w * (dot(mi, mj) + turn * ai * aj);
                    stiffness.add(i, j, v);
                    if i != j {
                        stiffness.add(j, i, v);
                    }
                }
            }
            for (row, m) in coupling.chunks_exact_mut(self.corners).zip(&p.modes) {
                let divergence = p.dv * trace(m);
                for (x, l) in row.iter_mut().zip(&p.linear) {
                    *x += divergence * l;
                }
            }
            for (a, la) in p.linear.iter().take(self.corners).enumerate() {
                for (b, lb) in p.linear.iter().take(self.corners).enumerate() {
                    storage.add(a, b, p.dv * la * lb);
                }
            }
        }
        Tangent { stiffness, coupling, storage }
    }

    /// The forces and flows of the velocities `u` and the corners' pressures `pressure`.
    pub fn balance(&self, u: &[f64], pressure: &[f64], law: impl Fn(f64) -> (f64, f64)) -> Balance {
        let unknowns = self.points.first().map_or(0, |p| p.modes.len());
        let mut out = Balance {
            force: vec![0.0; unknowns],
            size: vec![0.0; unknowns],
            divergence: vec![0.0; self.corners],
            shear: vec![0.0; self.corners],
            dissipation: 0.0,
            largest_rate: 0.0,
            viscosity: [f64::INFINITY, 0.0],
        };
        for p in &self.points {
            let d = Flow::rate(p, u);
            let square = dot(&d, &d);
            let rate = (2.0 * square).sqrt();
            let (viscosity, _) = law(rate);
            let w = 2.0 * viscosity * p.dv;
            let push: f64 = p.linear.iter().zip(pressure).map(|(l, x)| l * x).sum();
            for ((f, s), m) in out.force.iter_mut().zip(&mut out.size).zip(&p.modes) {
                let viscous = w * dot(m, &d);
                *f += viscous - p.dv * push * trace(m);
                *s += viscous.abs();
            }
            for ((c, s), l) in out.divergence.iter_mut().zip(&mut out.shear).zip(&p.linear) {
                *c += p.dv * l * trace(&d);
                *s += p.dv * l * rate;
            }
            out.dissipation += w * square;
            out.largest_rate = out.largest_rate.max(rate);
            out.viscosity = [out.viscosity[0].min(viscosity), out.viscosity[1].max(viscosity)];
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
    const RING: [[f64; 3]; 4] = [[1.0, 0.0, 0.0], [2.0, 0.1, 0.0], [2.2, 1.0, 0.0], [1.1, 1.2, 0.0]];

    fn elements() -> Vec<(ElementKind, Vec<[f64; 3]>)> {
        vec![
            (ElementKind::Tet10, nodes(ElementKind::Tet10, &TET)),
            (ElementKind::Hex20, nodes(ElementKind::Hex20, &HEX)),
            (ElementKind::Quad8, nodes(ElementKind::Quad8, &RING)),
            (ElementKind::Tri6, nodes(ElementKind::Tri6, &RING[..3])),
        ]
    }

    /// A shear of rate g across y: γ̇ = g, the heat made is μ g² per volume and nothing is squeezed.
    #[test]
    fn a_uniform_shear_has_its_rate_and_heat() {
        let g = 3.0;
        for (kind, xyz) in elements().into_iter().take(2) {
            let e = Flow::new(kind, &xyz).unwrap();
            let u: Vec<f64> = xyz.iter().flat_map(|x| [g * x[1], 0.0, 0.0]).collect();
            let [volume, square] = e.squared_rate(&u);
            assert!((square / (g * g * volume) - 1.0).abs() < 1e-12);
            let b = e.balance(&u, &[0.0; 8], |rate| (2.0 * rate, 0.0));
            assert!((b.largest_rate / g - 1.0).abs() < 1e-12);
            assert!((b.dissipation / (2.0 * g * g * g * volume) - 1.0).abs() < 1e-12);
            assert!((b.shear.iter().sum::<f64>() / (g * volume) - 1.0).abs() < 1e-12);
            assert!(b.divergence.iter().all(|d| d.abs() < 1e-12 * g * volume), "{:?}", b.divergence);
        }
    }

    /// A ring growing at u = r has the hoop rate 1 too, so its divergence is 2, and a uniform
    /// pressure p works at −2pV on it.
    #[test]
    fn a_growing_ring_is_squeezed_by_its_pressure() {
        for (kind, xyz) in elements().into_iter().skip(2) {
            let e = Flow::new(kind, &xyz).unwrap();
            assert_eq!(e.components, 2);
            let u: Vec<f64> = xyz.iter().flat_map(|x| [x[0], 0.0]).collect();
            let [volume, square] = e.squared_rate(&u);
            assert!((square / (4.0 * volume) - 1.0).abs() < 1e-12);
            let b = e.balance(&u, &[5.0; 8], |_| (0.0, 0.0));
            assert!((b.divergence.iter().sum::<f64>() / (2.0 * volume) - 1.0).abs() < 1e-12);
            let work: f64 = b.force.iter().zip(&u).map(|(f, v)| f * v).sum();
            assert!((work / (-10.0 * volume) - 1.0).abs() < 1e-12);
        }
    }

    /// The tangent is the derivative of the forces, for a viscosity that falls as γ̇^−0.6.
    #[test]
    fn the_tangent_is_the_forces_derivative() {
        let law = |rate: f64| (rate.powf(-0.6), -0.6);
        for (kind, xyz) in elements() {
            let e = Flow::new(kind, &xyz).unwrap();
            let count = xyz.len() * e.components;
            let u: Vec<f64> = (0..count).map(|i| (1.0 + i as f64 * 0.7).sin()).collect();
            let du: Vec<f64> = (0..count).map(|i| (2.0 + i as f64 * 1.3).cos()).collect();
            let t = e.tangent(&u, law);
            let want = t.stiffness.mul_vec(&du);
            let h = 1e-5;
            let at = |s: f64| {
                let moved: Vec<f64> = u.iter().zip(&du).map(|(a, b)| a + s * h * b).collect();
                e.balance(&moved, &[0.0; 8], law).force
            };
            let (plus, minus) = (at(1.0), at(-1.0));
            let largest = want.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            for ((p, m), w) in plus.iter().zip(&minus).zip(&want) {
                assert!(((p - m) / (2.0 * h) - w).abs() < 1e-6 * largest, "{kind:?}: {} against {w}", (p - m) / (2.0 * h));
            }
            // The coupling is the divergence's, and the storage's sum the volume.
            let b = e.balance(&u, &[0.0; 8], law);
            for (c, d) in b.divergence.iter().enumerate() {
                let sum: f64 = u.iter().enumerate().map(|(i, v)| v * t.coupling[i * e.corners + c]).sum();
                assert!((sum - d).abs() < 1e-11 * b.shear.iter().sum::<f64>());
            }
            assert!((t.storage.data.iter().sum::<f64>() / e.squared_rate(&u)[0] - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn elements_without_the_pair_are_refused() {
        for kind in [ElementKind::Hex8, ElementKind::Tet4, ElementKind::Quad4, ElementKind::Wedge6] {
            assert!(Flow::new(kind, &[[0.0; 3]; 4]).is_err(), "{kind:?}");
        }
        assert!(Flow::new(ElementKind::Tet10, &[[0.0; 3]; 10]).is_err());
    }
}
