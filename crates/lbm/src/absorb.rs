//! Absorbing layers next to inlets and outlets: sound that reaches one leaves instead of ringing between the open faces.
//!
//! In a layer each cell's collision also moves its populations toward the far field's equilibrium (H. Xu, P. Sagaut,
//! *Analysis of the absorbing layers for the weakly-compressible lattice Boltzmann methods*, J. Comput. Phys.
//! 245:14–42, 2013):
//!
//! ```text
//! f_q ← f_q − β [f_q^eq(ρ, u) − f_q^eq(ρ_far, u_far)],   β = 1 − e^(−σ)
//! ```
//!
//! The density and the momentum so relax to the far field at the one rate σ per step (β is the exact step of that decay,
//! below 1 for any σ). At equal rates the waves c_s ρ' ± (ρu)' along the normal each decay on their own, so the layer
//! sends nothing back itself, whatever its profile, and sound that crosses it, reflects fully at the face and crosses it
//! again keeps e^(−2 Σσ/c_s) of its amplitude (M. Israeli, S. A. Orszag, J. Comput. Phys. 41:115–135, 1981).
//!
//! **The rate.** σ ∝ (1 − d/W)² with d the distance from the face and W the layer's width, averaged over each cell exactly:
//! zero with its slope at the layer's edge, which keeps the reflection of oblique sound small (A. Mani, J. Comput. Phys.
//! 231:704–716, 2012). Its size follows from the target reflection R through the sum above. Every cell counts twice, on
//! the way out and back, but one: the open cell holds the density or the velocity at its centre, where sound turns, so it
//! is crossed once in all. (A uniform pressure outlet copies its inner neighbour's velocity, and there the neighbour is
//! crossed once. The two cells' rates differ by about 2/W, which the design leaves out.)
//! So with w_k the cells' weights from the face inwards, σ_k = w_k c_s ln(1/R) / (2 Σw − w_0).
//!
//! **The far field** of a cell is what the open cell of its row across the face holds: at a velocity face that cell's
//! velocity and the outflow's density, at a pressure face its density and the layer's reference velocity. The inlets' ramp
//! raises the velocities. A row whose open cell is solid, or belongs to another open face, keeps its flow.

use fieldcraft_model::BoxFace;

use crate::flow::{OpenCell, Target};
use crate::lattice::{CS2, Q, equilibrium};
use crate::voxel::Grid;
use crate::{Result, Setup};

/// The profile's exponent: the least whole power with no slope at the layer's edge.
const POWER: i32 = 2;

/// A cell of a layer.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct LayerCell {
    pub cell: u32,
    /// The open cell (an index into the flow's) that holds its far field.
    open: u32,
    /// β.
    share: f64,
}

/// The absorbing layers of a flow; empty without any.
#[derive(Debug, Clone, Default)]
pub(crate) struct Absorber {
    /// Sorted by cell; where two layers overlap, a cell is there once for each.
    cells: Vec<LayerCell>,
    /// The reference velocity of each face's layer (lattice units).
    velocity: [[f64; 3]; 6],
    /// The far field's density at a velocity face: the outflow's, 1 without one.
    density: f64,
}

/// β of the cells of a layer `width` cells wide that sends back `reflection`, from the face inwards.
pub(crate) fn shares(width: usize, reflection: f64) -> Vec<f64> {
    let depth = |k: usize| (1.0 - k as f64 / width as f64).powi(POWER + 1);
    let weights: Vec<f64> = (0..width).map(|k| depth(k) - depth(k + 1)).collect();
    // The weights sum to 1.
    let crossings = 2.0 - weights.first().copied().unwrap_or(0.0);
    let size = CS2.sqrt() * -libm::log(reflection) / crossings;
    weights.iter().map(|w| -libm::expm1(-size * w)).collect()
}

impl Absorber {
    /// The layers of `setup`'s domain on `grid`, whose open cells are `open`; `collides` marks the cells that collide.
    pub fn new(setup: &Setup, grid: &Grid, open: &[OpenCell], collides: &[bool]) -> Result<Absorber> {
        let domain = &setup.domain;
        let width_of = |l: &fieldcraft_model::AbsorbingLayer| (l.width / domain.spacing).round() as usize;
        let [nx, ny, nz] = grid.cells;
        let total: usize = domain.layers.iter().map(|l| [ny * nz, nx * nz, nx * ny][l.face.axis().min(2)].saturating_mul(width_of(l))).sum();
        let mut cells = Vec::new();
        cells.try_reserve_exact(total).map_err(|_| crate::Error::Limit("not enough memory for the absorbing layers".into()))?;
        let mut velocity = [[0.0; 3]; 6];
        for l in &domain.layers {
            if let (Some(slot), Some(v)) = (velocity.get_mut(l.face.index()), l.reference_velocity) {
                *slot = setup.to_lattice(v);
            }
            let (axis, max) = (l.face.axis(), l.face.is_max());
            let shares = shares(width_of(l), l.reflection);
            for (k, oc) in open.iter().enumerate().filter(|(_, oc)| face_of(oc) == l.face) {
                let start = grid.coords(oc.cell as usize);
                for (depth, share) in shares.iter().enumerate() {
                    let mut p = start;
                    let Some(at) = (if max { p[axis].checked_sub(depth) } else { p[axis].checked_add(depth) }).filter(|i| *i < grid.cells[axis])
                    else {
                        break;
                    };
                    p[axis] = at;
                    let cell = grid.index(p);
                    if collides.get(cell).copied().unwrap_or(false) {
                        cells.push(LayerCell { cell: cell as u32, open: k as u32, share: *share });
                    }
                }
            }
        }
        // By cell, then open cell (no cell is in one open cell's layer twice): in place, with no scratch memory.
        cells.sort_unstable_by_key(|c| (c.cell, c.open));
        let density = BoxFace::ALL
            .iter()
            .find_map(|f| match domain.faces.get(*f) {
                fieldcraft_model::FaceCondition::Pressure { pressure, .. } => Some(setup.lattice_density(*pressure)),
                _ => None,
            })
            .unwrap_or(1.0);
        Ok(Absorber { cells, velocity, density })
    }

    /// What a checkpoint compares, so a flow resumes under the layers it was stepped with (nothing without a layer).
    pub fn fixed(&self) -> impl Iterator<Item = u64> + '_ {
        self.cells.iter().flat_map(|c| [u64::from(c.cell), u64::from(c.open), c.share.to_bits()])
    }

    pub fn is_empty(&self) -> bool {
        self.cells.is_empty()
    }

    pub fn len(&self) -> usize {
        self.cells.len()
    }

    pub fn heap_bytes(&self) -> u64 {
        (self.cells.capacity() * size_of::<LayerCell>()) as u64
    }

    /// The layers' cells from `start` up to `end`.
    pub fn between(&self, start: usize, end: usize) -> &[LayerCell] {
        let at = |x: usize| self.cells.partition_point(|c| (c.cell as usize) < x);
        self.cells.get(at(start)..at(end)).unwrap_or_default()
    }

    /// Cell `c`'s far field with the open cells `open` as this step's ramp left them; the reference velocity is
    /// `from + share (u − from)`.
    pub fn far(&self, c: &LayerCell, open: &[OpenCell], from: [f64; 3], share: f64) -> Option<(f64, [f64; 3])> {
        let oc = open.get(c.open as usize)?;
        Some(match oc.target {
            Target::Velocity(u) => (self.density, u),
            Target::Density(rho) | Target::Convective(rho) => {
                let u = self.velocity.get(face_of(oc).index()).copied().unwrap_or([0.0; 3]);
                (rho, if share >= 1.0 { u } else { std::array::from_fn(|a| from[a] + share * (u[a] - from[a])) })
            }
        })
    }
}

impl LayerCell {
    /// Moves the populations `f` toward the far field `(density, velocity)`.
    pub fn absorb(&self, f: &mut [f64; Q], far: (f64, [f64; 3])) {
        let (rho, j) = crate::flow::density_momentum(f);
        let u = j.map(|j| j / rho);
        for (q, x) in f.iter_mut().enumerate() {
            *x -= self.share * (equilibrium(q, rho, u) - equilibrium(q, far.0, far.1));
        }
    }
}

fn face_of(oc: &OpenCell) -> BoxFace {
    BoxFace::of(oc.axis, oc.inward < 0.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The decay over the crossings is the target reflection, for any width: Σ σ over every cell twice but the first.
    #[test]
    fn the_shares_hold_the_reflection() {
        for width in [1, 2, 7, 40] {
            for r in [0.5, 0.01, 1e-9] {
                let s = shares(width, r);
                let rates: Vec<f64> = s.iter().map(|b| -libm::log1p(-b)).collect();
                let crossed = 2.0 * rates.iter().sum::<f64>() - rates[0];
                assert!((libm::exp(-crossed / CS2.sqrt()) / r - 1.0).abs() < 1e-9, "{width} {r}: {rates:?}");
                assert!(s.iter().all(|b| *b > 0.0 && *b < 1.0) && s.windows(2).all(|w| w[0] > w[1]), "{s:?}");
            }
        }
    }

    /// Absorbing moves the density and the momentum β of the way to the far field, and leaves the far field alone.
    #[test]
    fn a_cell_moves_toward_the_far_field() {
        let cell = LayerCell { cell: 0, open: 0, share: 0.25 };
        let far = (1.01, [0.03, -0.01, 0.0]);
        let mut f: [f64; Q] = std::array::from_fn(|q| equilibrium(q, 0.97, [0.0, 0.05, 0.02]) + if q == 0 { 1e-3 } else { 0.0 });
        let (r0, j0) = crate::flow::density_momentum(&f);
        cell.absorb(&mut f, far);
        let (r1, j1) = crate::flow::density_momentum(&f);
        assert!((r1 - (r0 + 0.25 * (far.0 - r0))).abs() < 1e-14);
        for a in 0..3 {
            assert!((j1[a] - (j0[a] + 0.25 * (far.0 * far.1[a] - j0[a]))).abs() < 1e-14);
        }
        let mut g: [f64; Q] = std::array::from_fn(|q| equilibrium(q, far.0, far.1));
        cell.absorb(&mut g, far);
        assert!(g.iter().enumerate().all(|(q, x)| (x - equilibrium(q, far.0, far.1)).abs() < 1e-15));
    }
}
