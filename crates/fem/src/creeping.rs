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
//!
//! **Heat.** The temperature is linear between the corners, as the pressure is, and carried,
//! conducted and made as ρc u·∇T = ∇·(k∇T) + μγ̇². Tested with the pressures' functions L it is
//! balanced as a whole: ∫ T div u dV = 0 for a T among them, so ∫ u·∇T dV is just what the flow
//! carries out through the surface, ∫ T u·n dS. Where the flow outruns conduction the test functions
//! lean upwind, L_a + τ u·∇L_a (A. N. Brooks, T. J. R. Hughes, *Streamline upwind/Petrov–Galerkin
//! formulations for convection dominated flows*, Comput. Methods Appl. Mech. Eng. 32:199–259, 1982),
//! with their τ = h/(2|u|) (coth Pe − 1/Pe), Pe = ρc|u|h/(2k), and the element's length along the
//! flow h = 2|u|/Σ_a |u·∇L_a| (T. E. Tezduyar, Y. J. Park, *Discontinuity-capturing finite element
//! formulations for nonlinear convection-diffusion-reaction equations*, Comput. Methods Appl. Mech.
//! Eng. 59:307–325, 1986).
//!
//! **A polymer** ([`crate::polymer`]) has the logarithm s of its conformation linear between the
//! corners too, and so its stress and the smoothed rate D̄ that steadies the forces (R. Guénette,
//! M. Fortin, *A new mixed finite element method for computing viscoelastic flows*, J. Non-Newtonian
//! Fluid Mech. 60:27–52, 1995). Its equation ds/dt + u·∇s = f(s, ∇u) leans upwind as the heat's does,
//! without conduction and with the relaxation: τ = 1/√((Σ_a |u·∇L_a|)² + 1/λ²).

use fieldcraft_model::{ElementKind, PolymerMode};

use crate::basis::Basis;
use crate::dense::Matrix;
use crate::element::{Formulation, Solid};
use crate::plane::{Plane, Theory};
use crate::polymer::{Symmetric, add_gradient, change};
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
    /// Their gradients.
    slopes: [[f64; 3]; CORNERS],
    /// The nodes' quadratic functions.
    values: Vec<f64>,
}

impl Point {
    /// The corners' values at the point; 0 for none.
    fn between(&self, corners: &[f64]) -> f64 {
        self.linear.iter().zip(corners).map(|(l, x)| l * x).sum()
    }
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

/// The heat of a velocity and a temperature.
#[derive(Debug, Clone, PartialEq)]
pub struct Heat {
    /// The derivative of `rest` by the corners' temperatures. Not symmetric.
    pub matrix: Matrix,
    /// What each corner's equation leaves over: the heat carried and conducted away from it less the
    /// heat made. Their sum is ∫ ρc u·∇T − μγ̇² dV.
    pub rest: Vec<f64>,
    /// The sum of the sizes of `rest`'s parts, the size it is judged by.
    pub size: Vec<f64>,
}

/// The change of a polymer mode.
#[derive(Debug, Clone, PartialEq)]
pub struct Carried {
    /// ∫ (L_a + τ u·∇L_a)(f(s, ∇u) − u·∇s) dV per corner; ∫ L_a f dV where the fluid comes in.
    pub rest: Vec<Symmetric>,
    /// A bound of the rate at which `rest` over a corner's volume answers to s, 1/s.
    pub fastest: f64,
}

/// coth x − 1/x for x ≥ 0.
fn upwinding(x: f64) -> f64 {
    // The series' next term is 2x⁵/945.
    if x < 0.01 { x / 3.0 - x * x * x / 45.0 } else { 1.0 / libm::tanh(x) - 1.0 / x }
}

/// The gradients of the corners' linear functions from those of the element's quadratic ones, among
/// whose sums they are: each is its corner's function and half those of the mid-side nodes next to it.
fn slopes(kind: ElementKind, gradients: &[[f64; 3]]) -> [[f64; 3]; CORNERS] {
    let mut out = [[0.0; 3]; CORNERS];
    for (o, g) in out.iter_mut().zip(gradients.iter().take(kind.corner_count())) {
        *o = *g;
    }
    for edge in kind.edges() {
        let &[a, b, middle] = *edge else { continue };
        let Some(g) = gradients.get(middle) else { continue };
        for corner in [a, b] {
            if let Some(o) = out.get_mut(corner) {
                o.iter_mut().zip(g).for_each(|(x, y)| *x += 0.5 * y);
            }
        }
    }
    out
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
                points.push(Point {
                    dv: g.det * p.weight,
                    modes: modes.collect(),
                    linear: corners(p.xi),
                    slopes: slopes(kind, &g.dx),
                    values: g.shape.n.iter().take(e.ty.nodes).copied().collect(),
                });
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
                let gradients: Vec<[f64; 3]> = a.g.iter().take(e.ty.nodes).map(|&[r, z, _]| [r, z, 0.0]).collect();
                points.push(Point {
                    dv: a.dv,
                    modes: modes.collect(),
                    linear: corners(p.xi),
                    slopes: slopes(kind, &gradients),
                    values: a.shape.n.iter().take(e.ty.nodes).copied().collect(),
                });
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

    /// The matrices at the velocities `u`, with `law` the viscosity and its slope s at a shear rate and
    /// the temperature there, of the corners' `temperature` (0 where that is empty).
    pub fn tangent(&self, u: &[f64], temperature: &[f64], law: impl Fn(f64, f64) -> (f64, f64)) -> Tangent {
        let unknowns = self.points.first().map_or(0, |p| p.modes.len());
        let mut stiffness = Matrix::zeros(unknowns);
        let mut coupling = vec![0.0; unknowns * self.corners];
        let mut storage = Matrix::zeros(self.corners);
        for p in &self.points {
            let d = Flow::rate(p, u);
            let square = dot(&d, &d);
            let (viscosity, slope) = law((2.0 * square).sqrt(), p.between(temperature));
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

    /// The forces and flows of the velocities `u` and the corners' pressures `pressure`, with
    /// `temperature` and `law` as for [`Flow::tangent`].
    pub fn balance(&self, u: &[f64], pressure: &[f64], temperature: &[f64], law: impl Fn(f64, f64) -> (f64, f64)) -> Balance {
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
            let (viscosity, _) = law(rate, p.between(temperature));
            let w = 2.0 * viscosity * p.dv;
            let push = p.between(pressure);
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

    /// The heat of the velocities `u` and the corners' temperatures `temperature`: `medium` gives ρc, k and
    /// dk/dT at a temperature, `law` the viscosity and its derivative by the temperature at a shear rate and
    /// a temperature. A viscosity that rises with the temperature is left out of the matrix, which it
    /// could make singular, and the derivatives of ρc and k are.
    pub fn heat(&self, u: &[f64], temperature: &[f64], medium: impl Fn(f64) -> [f64; 3], law: impl Fn(f64, f64) -> (f64, f64)) -> Heat {
        let mut out = Heat { matrix: Matrix::zeros(self.corners), rest: vec![0.0; self.corners], size: vec![0.0; self.corners] };
        for p in &self.points {
            let mut velocity = [0.0; 3];
            for (n, u) in p.values.iter().zip(u.chunks_exact(self.components)) {
                velocity.iter_mut().zip(u).for_each(|(x, y)| *x += n * y);
            }
            let along = |v: &[f64; 3], s: &[f64; 3]| v.iter().zip(s).map(|(a, b)| a * b).sum::<f64>();
            let corners = p.linear.iter().zip(&p.slopes).take(self.corners);
            let here = p.between(temperature);
            let (mut gradient, mut steep) = ([0.0; 3], [0.0; 3]);
            let (mut carried, mut busy, mut streams) = (0.0, 0.0, 0.0);
            for ((_, s), t) in corners.clone().zip(temperature) {
                for ((g, h), x) in gradient.iter_mut().zip(&mut steep).zip(s) {
                    *g += t * x;
                    *h += (t * x).abs();
                }
                let stream = along(&velocity, s);
                carried += t * stream;
                busy += (t * stream).abs();
                streams += stream.abs();
            }
            // The upwinding tests the whole equation. On an element ∇·(k∇T) is dk/dT |∇T|² of a linear temperature:
            // conduction that changes along the flow.
            let [capacity, conductivity, rise] = medium(here);
            let spread = rise * along(&gradient, &gradient);
            let d = Flow::rate(p, u);
            let square = 2.0 * dot(&d, &d);
            let (viscosity, slope) = law(square.sqrt(), here);
            let made = viscosity * square;
            let tau = if streams > 0.0 { upwinding(capacity * along(&velocity, &velocity) / (conductivity * streams)) / streams } else { 0.0 };
            for (a, (la, sa)) in corners.clone().enumerate() {
                let lean = tau * along(&velocity, sa);
                let test = la + lean;
                if let (Some(rest), Some(size)) = (out.rest.get_mut(a), out.size.get_mut(a)) {
                    *rest += p.dv * (test * (capacity * carried - made) - lean * spread + conductivity * along(sa, &gradient));
                    *size += p.dv
                        * (test.abs() * (capacity * busy + made)
                            + (lean * rise).abs() * along(&steep, &steep)
                            + conductivity * along(&sa.map(f64::abs), &steep));
                }
                for (b, (lb, sb)) in corners.clone().enumerate() {
                    let moved = capacity * along(&velocity, sb) - (slope * square).min(0.0) * lb;
                    out.matrix.add(a, b, p.dv * (test * moved - lean * rise * along(&gradient, sb) + conductivity * along(sa, sb)));
                }
            }
        }
        out
    }

    /// A symmetric tensor at a point from the corners' ones.
    fn tensor(point: &Point, corners: &[Symmetric]) -> Symmetric {
        let mut out = [0.0; 6];
        for (l, t) in point.linear.iter().zip(corners) {
            out.iter_mut().zip(t).for_each(|(x, y)| *x += l * y);
        }
        out
    }

    /// ∫ L_a dV of each corner.
    pub fn shares(&self) -> Vec<f64> {
        let mut out = vec![0.0; self.corners];
        for p in &self.points {
            out.iter_mut().zip(&p.linear).for_each(|(x, l)| *x += p.dv * l);
        }
        out
    }

    /// ∫ T:D(N_i) dV per velocity of a stress T linear between the corners' `stress`.
    pub fn pull(&self, stress: &[Symmetric]) -> Vec<f64> {
        let mut out = vec![0.0; self.points.first().map_or(0, |p| p.modes.len())];
        for p in &self.points {
            let t = Flow::tensor(p, stress);
            out.iter_mut().zip(&p.modes).for_each(|(f, m)| *f += p.dv * dot(m, &t));
        }
        out
    }

    /// ∫ T:D dV, the power that stress takes at the velocities `u`.
    pub fn power(&self, u: &[f64], stress: &[Symmetric]) -> f64 {
        self.points.iter().map(|p| p.dv * dot(&Flow::rate(p, u), &Flow::tensor(p, stress))).sum()
    }

    /// ∫ L_a (D − D̄) dV per corner, D̄ linear between the corners' `smooth`.
    pub fn roughness(&self, u: &[f64], smooth: &[Symmetric]) -> Vec<Symmetric> {
        let mut out = vec![[0.0; 6]; self.corners];
        for p in &self.points {
            let (d, s) = (Flow::rate(p, u), Flow::tensor(p, smooth));
            for (o, l) in out.iter_mut().zip(&p.linear) {
                for (x, (d, s)) in o.iter_mut().zip(d.iter().zip(&s)) {
                    *x += p.dv * l * (d - s);
                }
            }
        }
        out
    }

    /// The change of `mode` at the velocities `u` and the corners' logarithms `s`. At a corner that
    /// `enters` marks the fluid comes in, with the conformation it has there: as in a long channel that
    /// leads up to it, along which nothing changes.
    pub fn carried(&self, mode: &PolymerMode, u: &[f64], s: &[Symmetric], enters: &[bool]) -> Carried {
        let mut out = Carried { rest: vec![[0.0; 6]; self.corners], fastest: 0.0 };
        let slowest = 1.0 / mode.relaxation_time;
        for p in &self.points {
            let (mut velocity, mut gradient) = ([0.0; 3], [[0.0; 3]; 3]);
            for ((n, u), modes) in p.values.iter().zip(u.chunks_exact(self.components)).zip(p.modes.chunks_exact(self.components)) {
                velocity.iter_mut().zip(u).for_each(|(x, y)| *x += n * y);
                for (component, (m, u)) in modes.iter().zip(u).enumerate() {
                    add_gradient(&mut gradient, m, component, *u);
                }
            }
            let mut streams = [0.0; CORNERS];
            let mut carried = [0.0; 6];
            for ((stream, slope), s) in streams.iter_mut().zip(&p.slopes).zip(s) {
                *stream = velocity.iter().zip(slope).map(|(a, b)| a * b).sum();
                carried.iter_mut().zip(s).for_each(|(x, y)| *x += *stream * y);
            }
            let busy: f64 = streams.iter().map(|x| x.abs()).sum();
            let tau = 1.0 / (busy * busy + slowest * slowest).sqrt();
            let change = change(mode, &Flow::tensor(p, s), &gradient);
            for (a, (rest, (l, stream))) in out.rest.iter_mut().zip(p.linear.iter().zip(&streams)).enumerate() {
                let enters = enters.get(a).copied().unwrap_or(false);
                for (x, (f, c)) in rest.iter_mut().zip(change.rate.iter().zip(&carried)) {
                    *x += p.dv * if enters { l * f } else { (l + tau * stream) * (f - c) };
                }
            }
            let stretch = gradient.iter().flatten().map(|x| x * x).sum::<f64>().sqrt();
            out.fastest = out.fastest.max(busy + 2.0 * stretch + change.stiffness);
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
            let b = e.balance(&u, &[0.0; 8], &[], |rate, _| (2.0 * rate, 0.0));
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
            let b = e.balance(&u, &[5.0; 8], &[], |_, _| (0.0, 0.0));
            assert!((b.divergence.iter().sum::<f64>() / (2.0 * volume) - 1.0).abs() < 1e-12);
            let work: f64 = b.force.iter().zip(&u).map(|(f, v)| f * v).sum();
            assert!((work / (-10.0 * volume) - 1.0).abs() < 1e-12);
        }
    }

    /// The tangent is the derivative of the forces, for a viscosity that falls as γ̇^−0.6 and with the
    /// temperature.
    #[test]
    fn the_tangent_is_the_forces_derivative() {
        let law = |rate: f64, t: f64| (rate.powf(-0.6) * (-t).exp(), -0.6);
        let warm = [0.3, -0.2, 0.1, 0.5, 0.0, -0.4, 0.2, 0.6];
        for (kind, xyz) in elements() {
            let e = Flow::new(kind, &xyz).unwrap();
            let count = xyz.len() * e.components;
            let u: Vec<f64> = (0..count).map(|i| (1.0 + i as f64 * 0.7).sin()).collect();
            let du: Vec<f64> = (0..count).map(|i| (2.0 + i as f64 * 1.3).cos()).collect();
            let t = e.tangent(&u, &warm, law);
            let want = t.stiffness.mul_vec(&du);
            let h = 1e-5;
            let at = |s: f64| {
                let moved: Vec<f64> = u.iter().zip(&du).map(|(a, b)| a + s * h * b).collect();
                e.balance(&moved, &[0.0; 8], &warm, law).force
            };
            let (plus, minus) = (at(1.0), at(-1.0));
            let largest = want.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            for ((p, m), w) in plus.iter().zip(&minus).zip(&want) {
                assert!(((p - m) / (2.0 * h) - w).abs() < 1e-6 * largest, "{kind:?}: {} against {w}", (p - m) / (2.0 * h));
            }
            // The coupling is the divergence's, and the storage's sum the volume.
            let b = e.balance(&u, &[0.0; 8], &warm, law);
            for (c, d) in b.divergence.iter().enumerate() {
                let sum: f64 = u.iter().enumerate().map(|(i, v)| v * t.coupling[i * e.corners + c]).sum();
                assert!((sum - d).abs() < 1e-11 * b.shear.iter().sum::<f64>());
            }
            assert!((t.storage.data.iter().sum::<f64>() / e.squared_rate(&u)[0] - 1.0).abs() < 1e-12);
        }
    }

    /// A field linear in space has its gradient whatever the element's shape, so a uniform velocity
    /// carries ρc u·∇T and leaves nothing conducted over; a field at rest that makes no heat has none.
    #[test]
    fn a_linear_temperature_is_carried_exactly() {
        let gradient = [3.0, -2.0, 0.7];
        for (kind, xyz) in elements() {
            let e = Flow::new(kind, &xyz).unwrap();
            let slope = if e.components == 3 { gradient } else { [0.0, -2.0, 0.0] };
            let t: Vec<f64> = xyz.iter().take(e.corners).map(|x| 5.0 + x.iter().zip(&slope).map(|(a, b)| a * b).sum::<f64>()).collect();
            // Along the axis alone, a ring is not squeezed.
            let v = if e.components == 3 { vec![0.2, 0.5, -0.1] } else { vec![0.0, 0.5] };
            let u: Vec<f64> = xyz.iter().flat_map(|_| v.clone()).collect();
            let carried: f64 = v.iter().zip(&slope).map(|(a, b)| a * b).sum();
            let volume = e.squared_rate(&u)[0];
            let h = e.heat(&u, &t, |_| [4.0, 0.01, 0.0], |_, _| (0.0, 0.0));
            assert!((h.rest.iter().sum::<f64>() / (4.0 * carried * volume) - 1.0).abs() < 1e-11, "{kind:?} {:?}", h.rest);
            let still = e.heat(&vec![0.0; u.len()], &[7.0; 8], |_| [4.0, 0.01, 0.0], |_, _| (1.0, 0.0));
            assert!(still.rest.iter().zip(&still.size).all(|(r, s)| r.abs() < 1e-12 * s), "{kind:?} {still:?}");
        }
    }

    /// The matrix is the derivative of what the heat leaves over, viscous heating included, with the
    /// upwinding there or not.
    #[test]
    fn the_heats_matrix_is_its_derivative() {
        let law = |rate: f64, t: f64| (rate.powf(-0.3) * (-t).exp(), -rate.powf(-0.3) * (-t).exp());
        for (kind, xyz) in elements() {
            for conductivity in [1e-4, 10.0] {
                let e = Flow::new(kind, &xyz).unwrap();
                let u: Vec<f64> = (0..xyz.len() * e.components).map(|i| (1.0 + i as f64 * 0.7).sin()).collect();
                let t: Vec<f64> = (0..e.corners).map(|i| (0.4 + i as f64).cos()).collect();
                let dt: Vec<f64> = (0..e.corners).map(|i| (2.0 + i as f64 * 1.3).cos()).collect();
                let medium = |_: f64| [2.0, conductivity, 0.0];
                let heat = e.heat(&u, &t, medium, law);
                let want = heat.matrix.mul_vec(&dt);
                let h = 1e-5;
                let at = |s: f64| {
                    let moved: Vec<f64> = t.iter().zip(&dt).map(|(a, b)| a + s * h * b).collect();
                    e.heat(&u, &moved, medium, law).rest
                };
                let largest = want.iter().fold(0.0f64, |m, v| m.max(v.abs()));
                for ((p, m), w) in at(1.0).iter().zip(&at(-1.0)).zip(&want) {
                    assert!(((p - m) / (2.0 * h) - w).abs() < 1e-6 * largest, "{kind:?} {conductivity}: {} against {w}", (p - m) / (2.0 * h));
                }
            }
        }
    }

    /// Brooks and Hughes's τ makes the steady temperature of a uniform flow through equal bricks,
    /// e^{ρcux/k}, exact at the nodes: put there, it leaves nothing over between two of them.
    #[test]
    fn a_uniform_flow_through_bricks_is_exact_at_the_nodes() {
        let (h, speed) = (0.5, 3.0);
        for peclet in [0.01, 1.0, 5.0, 40.0] {
            // ρc|u|h/k, with ρc = 2.
            let conductivity = 2.0 * speed * h / peclet;
            let mut left = 0.0;
            let mut size = 0.0;
            for cell in 0..2 {
                let start = h * cell as f64;
                let end = start + h;
                let corners = [
                    [start, 0.0, 0.0],
                    [end, 0.0, 0.0],
                    [end, 1.0, 0.0],
                    [start, 1.0, 0.0],
                    [start, 0.0, 1.0],
                    [end, 0.0, 1.0],
                    [end, 1.0, 1.0],
                    [start, 1.0, 1.0],
                ];
                let xyz = nodes(ElementKind::Hex20, &corners);
                let e = Flow::new(ElementKind::Hex20, &xyz).unwrap();
                let u: Vec<f64> = xyz.iter().flat_map(|_| [speed, 0.0, 0.0]).collect();
                // Scaled to 1 at the far end.
                let t: Vec<f64> = corners.iter().map(|x| (peclet * (x[0] / h - 2.0)).exp()).collect();
                let heat = e.heat(&u, &t, |_| [2.0, conductivity, 0.0], |_, _| (0.0, 0.0));
                for ((x, r), s) in corners.iter().zip(&heat.rest).zip(&heat.size) {
                    if (x[0] - h).abs() < 1e-12 {
                        left += r;
                        size += s;
                    }
                }
            }
            assert!(left.abs() < 1e-10 * size, "{peclet}: {left} of {size}");
        }
    }

    /// Where the conductivity rises with the temperature, k = 0.1 + 0.01 (T − 300), T = 300 + 100 x satisfies
    /// ρc u T′ = (k T′)′ with ρc u = 1: put at the nodes, it leaves nothing over between two bricks, upwinding and all.
    #[test]
    fn a_conductivity_that_changes_along_the_flow_is_upwinded_whole() {
        let (mut left, mut size) = (0.0, 0.0);
        for start in [0.0, 0.5] {
            let corners = [
                [0.0, 0.0, 0.0],
                [0.5, 0.0, 0.0],
                [0.5, 1.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
                [0.5, 0.0, 1.0],
                [0.5, 1.0, 1.0],
                [0.0, 1.0, 1.0],
            ]
            .map(|[x, y, z]: [f64; 3]| [x + start, y, z]);
            let xyz = nodes(ElementKind::Hex20, &corners);
            let e = Flow::new(ElementKind::Hex20, &xyz).unwrap();
            let u: Vec<f64> = xyz.iter().flat_map(|_| [1.0, 0.0, 0.0]).collect();
            let t: Vec<f64> = corners.iter().map(|x| 300.0 + 100.0 * x[0]).collect();
            let heat = e.heat(&u, &t, |t| [1.0, 0.1 + 0.01 * (t - 300.0), 0.01], |_, _| (0.0, 0.0));
            for ((x, r), s) in corners.iter().zip(&heat.rest).zip(&heat.size) {
                if (x[0] - 0.5).abs() < 1e-12 {
                    left += r;
                    size += s;
                }
            }
        }
        assert!(left.abs() < 1e-10 * size, "{left} of {size}");
    }

    /// A stress 2μD pulls as the viscosity μ does, and a velocity linear in space has a rate that its
    /// corners smooth into itself.
    #[test]
    fn a_polymers_stress_pulls_as_a_viscous_one_does() {
        for (kind, xyz) in elements() {
            let e = Flow::new(kind, &xyz).unwrap();
            let turn = [[0.3, 1.2, -0.4], [0.7, -0.5, 0.2], [-0.9, 0.1, 0.4]];
            // In a ring only u = (ar, by) has a uniform D.
            let u: Vec<f64> = if e.components == 3 {
                xyz.iter().flat_map(|x| turn.map(|r| r.iter().zip(x).map(|(a, b)| a * b).sum::<f64>())).collect()
            } else {
                xyz.iter().flat_map(|x| [0.3 * x[0], -0.5 * x[1]]).collect()
            };
            let d = Flow::rate(&e.points[0], &u);
            let b = e.balance(&u, &[0.0; 8], &[], |_, _| (2.5, 0.0));
            let stress = vec![d.map(|x| 5.0 * x); e.corners];
            let largest = b.size.iter().copied().fold(0.0, f64::max);
            assert!(e.pull(&stress).iter().zip(&b.force).all(|(p, f)| (p - f).abs() < 1e-12 * largest), "{kind:?}");
            assert!((e.power(&u, &stress) / b.dissipation - 1.0).abs() < 1e-12);
            let volume = e.squared_rate(&u)[0];
            assert!((e.shares().iter().sum::<f64>() / volume - 1.0).abs() < 1e-12);
            assert!(e.roughness(&u, &vec![d; e.corners]).iter().flatten().all(|r| r.abs() < 1e-12 * volume), "{kind:?}");
        }
    }

    /// In a velocity linear in space, a uniform s changes at every corner as at a point, and one that
    /// varies linearly is carried exactly; where the fluid comes in it is not carried.
    #[test]
    fn a_uniform_polymer_changes_as_a_point_does() {
        let mode = PolymerMode { viscosity: 1.0, relaxation_time: 0.7, mobility: 0.2, elongation: 0.0, exponential: false };
        let s = [0.4, -0.1, 0.2, 0.3, -0.2, 0.1];
        for (kind, xyz) in elements().into_iter().take(2) {
            let e = Flow::new(kind, &xyz).unwrap();
            let l = [[0.3, 1.2, -0.4], [0.7, -0.5, 0.2], [-0.9, 0.1, 0.2]];
            let u: Vec<f64> = xyz.iter().flat_map(|x| l.map(|r| r.iter().zip(x).map(|(a, b)| a * b).sum::<f64>())).collect();
            let volume = e.squared_rate(&u)[0];
            let want = change(&mode, &s, &l);
            let inside = e.carried(&mode, &u, &vec![s; e.corners], &[]);
            // The corners' functions add up to one, and their gradients to none.
            for k in 0..6 {
                let sum: f64 = inside.rest.iter().map(|r| r[k]).sum();
                assert!((sum - want.rate[k] * volume).abs() < 1e-11 * volume, "{kind:?} {k}: {sum} vs {}", want.rate[k] * volume);
            }
            assert!(inside.fastest > want.stiffness);

            // A uniform velocity carries a slope of s; without a gradient, s changes by its relaxation.
            let ahead: Vec<f64> = xyz.iter().flat_map(|_| [0.2, 0.5, -0.1]).collect();
            let varied: Vec<Symmetric> = xyz.iter().take(e.corners).map(|x| [1e-6 * x[0], 0.0, 0.0, 0.0, 0.0, 0.0]).collect();
            let still = e.carried(&mode, &ahead, &varied, &vec![true; e.corners]);
            let moving = e.carried(&mode, &ahead, &varied, &[]);
            let sum = |c: &Carried| c.rest.iter().map(|r| r[0]).sum::<f64>();
            assert!((sum(&still) - sum(&moving) - 0.2e-6 * volume).abs() < 1e-12 * volume, "{kind:?}");
        }
    }

    #[test]
    fn the_upwinding_joins_its_series() {
        assert!((upwinding(0.01) / upwinding(0.01 * (1.0 - 1e-12)) - 1.0).abs() < 1e-9);
        assert_eq!(upwinding(0.0), 0.0);
        assert!((upwinding(1e3) - 0.999).abs() < 1e-12);
    }

    #[test]
    fn elements_without_the_pair_are_refused() {
        for kind in [ElementKind::Hex8, ElementKind::Tet4, ElementKind::Quad4, ElementKind::Wedge6] {
            assert!(Flow::new(kind, &[[0.0; 3]; 4]).is_err(), "{kind:?}");
        }
        assert!(Flow::new(ElementKind::Tet10, &[[0.0; 3]; 10]).is_err());
    }
}
