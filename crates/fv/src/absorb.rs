//! Absorbing layers next to open boundaries: sound that reaches one leaves instead of ringing between the boundaries.
//!
//! Inside a layer the density and the momentum relax to a far-field state at one rate σ(d), d the distance from the
//! boundary's plane (the Newtonian cooling and friction of M. Israeli & S. A. Orszag, "Approximation of radiation
//! boundary conditions", J. Comput. Phys. 41:115–135, 1981):
//!
//! ```text
//! ∂ρ/∂t + ∇·(ρu) = −σ (ρ − ρ_far),   ∂(ρu)/∂t + … = −σ (ρu − (ρu)_far)
//! ```
//!
//! **Reflection.** For sound moving along the normal, the sum and the difference of the two equations (c_s times the first)
//! are ∂r/∂t ± c_s ∂r/∂x = −σ r for r = c_s ρ' ± (ρu)': one equation per direction, uncoupled. The layer sends nothing back
//! itself, whatever its profile, and a wave that crosses it, reflects fully at the boundary and crosses it again has kept
//! exp(−2 ∫σ dd / c_s). So a layer that sends back the fraction R has ∫σ dd = c_s ln(1/R)/2. A mean flow of Mach number M
//! only lengthens the crossing (1/(1 + M) + 1/(1 − M) ≥ 2). Oblique sound does couple the two directions where σ varies, so a
//! layer has to be about a wavelength wide for it (A. Mani, J. Comput. Phys. 231:704–716, 2012); the smooth profile
//! σ ∝ (1 − d/W)², zero with its slope at the layer's edge, keeps that small.
//!
//! **On the mesh.** With S(d) = (1 − d/W)³ in the layer (1 behind the plane, 0 past the layer), σ is the divergence of
//! ½ c_s ln(1/R) S(d) n, so a cell's ∫σ dV is a sum over its faces. Each face takes S at its centre. What one cell gains
//! at a face its neighbour loses, so the cells hold the layer's whole ∫σ whatever their shape or size, a layer thinner
//! than a cell included. On cells with their faces along and across the plane each cell's own share is exact too.
//!
//! **In the step.** The relaxation is taken implicitly, with s = σΔt and the far state at tⁿ⁺¹, in the projection's momentum
//! and mass balances alike. A wave e^{iωt} then sees the same operator σ(1 + i tan(ωΔt/2)) in both, so the argument above
//! holds at any Δt: the amplitude is exp(−2 ∫σ dd / c_s) again. Relaxing the state after the step instead would let sound
//! cross a layer thinner than c_sΔt untouched. The momentum balance gives the factor g = 1/(1 + s) on the pressure force,
//! hence on the two-point coefficients of the Helmholtz matrix, and the mass balance 1 + s on its diagonal.

use crate::boundary::{Boundaries, start_factors};
use crate::geometry::NO_CELL;
use crate::mesh::{Mesh, Side};
use crate::step::Fluid;
use crate::vec3::{V3, add, dot, norm, scale, sub};
use crate::{Error, Result};

/// The profile's exponent: σ ∝ (1 − d/W)^POWER, the least whole power with no slope at the layer's edge.
const POWER: i32 = 2;

/// An absorbing layer behind one plane of the boundary: the cells within `width` of it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Layer {
    /// A point of the plane, and its normal out of the fluid (any length).
    pub point: [f64; 3],
    pub normal: [f64; 3],
    /// The layer's thickness (m).
    pub width: f64,
    /// The fraction R of the amplitude of sound along the normal it sends back (0 < R < 1).
    pub reflection: f64,
    /// The far field: velocity (m/s) and gauge pressure (Pa).
    pub velocity: [f64; 3],
    pub pressure: f64,
}

impl Layer {
    /// The mean of σ over every cell of `mesh`.
    fn rates(&self, mesh: &Mesh, sound_speed: f64) -> Vec<f64> {
        let n = scale(self.normal, 1.0 / norm(self.normal));
        let whole = 0.5 * sound_speed * -libm::log(self.reflection);
        let left = |d: f64| (1.0 - (d / self.width).clamp(0.0, 1.0)).powi(POWER + 1);
        let mut rates = vec![0.0; mesh.cells()];
        let mut gain = |cell: u32, v: f64| {
            if let Some(r) = rates.get_mut(cell as usize) {
                *r += v;
            }
        };
        for f in mesh.faces() {
            let (d, across) = (dot(sub(self.point, f.centre), n), whole * dot(f.area, n));
            gain(f.owner, left(d) * across);
            if let Side::Cell { cell, shift } = f.side {
                // Seen from the neighbour, a periodic face lies back by the pair's shift.
                gain(cell, -left(d + dot(shift, n)) * across);
            }
        }
        // A sliver whose face centres misjudge the profile could come out below zero.
        for ((r, v), x) in rates.iter_mut().zip(mesh.volumes()).zip(mesh.centres()) {
            *r = if dot(sub(self.point, *x), n) > 0.0 { (*r / v).max(0.0) } else { 0.0 };
        }
        rates
    }
}

/// The layers of a mesh's boundaries, their far-field velocity raised over the first `ramp` seconds as an inflow's
/// ([`crate::boundary::Start`]; 0: steady).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Layers {
    pub layers: Vec<Layer>,
    pub ramp: f64,
}

impl Layers {
    /// Refuses a layer whose numbers are not finite, whose width is not positive or whose reflection is not between 0 and 1.
    pub(crate) fn check(&self) -> Result<()> {
        if !(self.ramp.is_finite() && self.ramp >= 0.0) {
            return Err(Error::Invalid(format!("the absorbing layers' ramp time {} is negative or not finite", self.ramp)));
        }
        for l in &self.layers {
            let finite = l.point.iter().chain(&l.velocity).chain([&l.pressure]).all(|v| v.is_finite());
            let n = norm(l.normal);
            if !(finite && n.is_finite() && n > 0.0) {
                return Err(Error::Invalid("an absorbing layer's plane or far field is not finite, or it has no normal".into()));
            }
            if !(l.width.is_finite() && l.width > 0.0) {
                return Err(Error::Invalid(format!("an absorbing layer's width must be positive and finite, got {}", l.width)));
            }
            if !(l.reflection > 0.0 && l.reflection < 1.0) {
                return Err(Error::Invalid(format!("an absorbing layer's reflection must be above 0 and below 1, got {}", l.reflection)));
            }
        }
        Ok(())
    }
}

/// The relaxation of one mesh at one time step.
pub(crate) struct Damping {
    /// s = σΔt per cell.
    pub s: Vec<f64>,
    /// g = 1/(1 + s) per cell.
    pub gain: Vec<f64>,
    /// g per face: the mean of its cells', a boundary face's own cell's.
    pub face_gain: Vec<f64>,
    /// The far-field density and momentum per cell (the momentum before the ramp's factor).
    pub density: Vec<f64>,
    momentum: Vec<V3>,
    ramp: f64,
}

impl Damping {
    /// The relaxation of the layers of `boundaries`; None without a layer. Where layers overlap their rates add, and the far
    /// field is the mean weighted with them. `Error::Invalid` when a layer holds no cell, or with a receiver port.
    pub fn new(mesh: &Mesh, boundaries: &Boundaries, fluid: &Fluid, dt: f64) -> Result<Option<Damping>> {
        let Layers { layers, ramp } = boundaries.layers();
        if layers.is_empty() {
            return Ok(None);
        }
        if !boundaries.ports().is_empty() {
            return Err(Error::Invalid("a zone with a receiver port takes no absorbing layer".into()));
        }
        let cells = mesh.cells();
        let (mut rate, mut density, mut momentum) = (vec![0.0; cells], vec![0.0; cells], vec![[0.0; 3]; cells]);
        for (k, layer) in layers.iter().enumerate() {
            let far = fluid.density_of(layer.pressure);
            if !(far.is_finite() && far > 0.0) {
                return Err(Error::Invalid(format!("absorbing layer {}: its pressure leaves no density", k + 1)));
            }
            let mut held = false;
            for (c, r) in layer.rates(mesh, fluid.sound_speed).into_iter().enumerate() {
                if r > 0.0 {
                    held = true;
                    rate[c] += r;
                    density[c] += r * far;
                    momentum[c] = add(momentum[c], scale(layer.velocity, r * far));
                }
            }
            if !held {
                return Err(Error::Invalid(format!("absorbing layer {} holds no cell", k + 1)));
            }
        }
        for c in (0..cells).filter(|&c| rate[c] > 0.0) {
            density[c] /= rate[c];
            momentum[c] = scale(momentum[c], 1.0 / rate[c]);
        }
        let s: Vec<f64> = rate.iter().map(|r| r * dt).collect();
        let gain: Vec<f64> = s.iter().map(|s| 1.0 / (1.0 + s)).collect();
        let g = mesh.geometry();
        let face_gain = g
            .owner
            .iter()
            .zip(&g.neighbour)
            .map(|(&o, &n)| if n == NO_CELL { gain[o as usize] } else { 0.5 * (gain[o as usize] + gain[n as usize]) })
            .collect();
        Ok(Some(Damping { s, gain, face_gain, density, momentum, ramp: *ramp }))
    }

    /// What relaxation leaves of the pressure force's step Δt in cell `c`: g.
    pub fn pressure_step(&self, c: usize, dt: f64) -> f64 {
        self.gain[c] * dt
    }

    /// Cell `c`'s momentum `m` one step on with the acceleration `accel` and the far field at `t1`, before the pressure.
    pub fn ahead(&self, c: usize, m: V3, accel: V3, dt: f64, t1: f64) -> V3 {
        let far = scale(self.momentum[c], start_factors(self.ramp, t1).0);
        add(m, scale(sub(scale(accel, dt), scale(sub(m, far), self.s[c])), self.gain[c]))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::boundary::Condition;
    use crate::testing::box_mesh;
    use fieldcraft_model::ElementKind;

    fn fluid() -> Fluid {
        Fluid { density: 1.0, sound_speed: 2.0, viscosity: 0.0, bulk_viscosity: 0.0, body_force: [0.0; 3] }
    }

    fn layer(width: f64, reflection: f64) -> Layer {
        Layer { point: [1.0, 0.5, 0.5], normal: [3.0, 0.0, 0.0], width, reflection, velocity: [0.5, 0.0, 0.0], pressure: 0.4 }
    }

    fn walled(mesh: &Mesh, layers: Vec<Layer>) -> Result<Boundaries> {
        Boundaries::new(mesh, (0..6).map(|p| (p, Condition::wall([0.0; 3]))).collect())?.with_layers(Layers { layers, ramp: 0.0 })
    }

    /// Σ σ h over a row of cells is c ln(1/R)/2 whatever the mesh, a layer thinner than a cell included; the cells past the
    /// layer are left alone, and the far state is the layer's.
    #[test]
    fn a_layer_holds_its_rate_on_any_mesh() {
        for (n, width) in [(4, 0.1), (10, 0.35), (25, 0.5), (8, 1.0)] {
            let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [n, 1, 1], &[]);
            let d = Damping::new(&mesh, &walled(&mesh, vec![layer(width, 0.01)]).unwrap(), &fluid(), 0.3).unwrap().unwrap();
            let h = 1.0 / n as f64;
            let whole: f64 = d.s.iter().map(|s| s / 0.3 * h).sum();
            assert!((whole - libm::log(100.0)).abs() < 1e-12, "{n} {width}: {whole}");
            for (c, x) in mesh.centres().iter().enumerate() {
                assert_eq!(d.s[c] > 0.0, x[0] + 0.5 * h > 1.0 - width + 1e-12, "{n} {width} {x:?}");
                if d.s[c] > 0.0 {
                    let far = 1.0 + 0.4 / 4.0;
                    assert!((d.density[c] - far).abs() < 1e-14 && (d.momentum[c][0] - 0.5 * far).abs() < 1e-14);
                    assert_eq!(d.gain[c], 1.0 / (1.0 + d.s[c]));
                }
            }
        }
    }

    /// Wedges cut the box's cells in two along a diagonal: the layer holds the same ∫σ on them, one thinner than a cell
    /// included, where only the wedges on the plane reach it.
    #[test]
    fn a_layer_holds_its_rate_on_wedges() {
        for (n, width) in [(1, 0.05), (1, 1.0), (4, 0.1), (10, 0.35)] {
            let mesh = box_mesh(ElementKind::Wedge6, [1.0, 1.0, 1.0], [n, n, 1], &[]);
            let d = Damping::new(&mesh, &walled(&mesh, vec![layer(width, 0.01)]).unwrap(), &fluid(), 0.3).unwrap().unwrap();
            let whole: f64 = d.s.iter().zip(mesh.volumes()).map(|(s, v)| s / 0.3 * v).sum();
            assert!((whole - libm::log(100.0)).abs() < 1e-12, "{n} {width}: {whole}");
            assert!(d.s.iter().all(|s| s.is_finite() && *s >= 0.0), "{n} {width}");
        }
    }

    #[test]
    fn hostile_layers_are_refused() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [2, 2, 2], &[]);
        for bad in [
            layer(0.0, 0.1),
            layer(f64::NAN, 0.1),
            layer(0.5, 0.0),
            layer(0.5, 1.0),
            layer(0.5, f64::NAN),
            Layer { normal: [0.0; 3], ..layer(0.5, 0.1) },
            Layer { velocity: [f64::INFINITY, 0.0, 0.0], ..layer(0.5, 0.1) },
        ] {
            assert!(matches!(walled(&mesh, vec![bad]), Err(Error::Invalid(_))), "{bad:?}");
        }
        // A plane with the mesh in front of it holds no cell.
        let away = Layer { point: [-1.0, 0.0, 0.0], ..layer(0.5, 0.1) };
        assert!(Damping::new(&mesh, &walled(&mesh, vec![away]).unwrap(), &fluid(), 0.1).is_err());
        assert!(Damping::new(&mesh, &walled(&mesh, vec![]).unwrap(), &fluid(), 0.1).unwrap().is_none());
    }
}
