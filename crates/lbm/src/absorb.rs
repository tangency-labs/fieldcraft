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
//! below 1 for any σ). At equal rates the waves c_s ρ' ± (ρu)' along the normal each decay on their own (M. Israeli,
//! S. A. Orszag, J. Comput. Phys. 41:115–135, 1981), so what comes back is what the face reflects, after two crossings.
//!
//! **The rate.** σ_k = s w_k, with w_k the share of cell k (0 at the face) of a rate ∝ (1 − d/W)², d the distance from
//! the face and W the layer's width, averaged over each cell exactly: zero with its slope at the layer's edge, which keeps
//! the reflection of oblique sound small (A. Mani, J. Comput. Phys. 231:704–716, 2012). The size s is the one at which the
//! layer and its face together send back the target R ([`design`]).
//!
//! **What the lattice sends back.** In the continuum a crossing leaves e^(−s/c_s), and the face's own cell is crossed once,
//! so s ≈ c_s ln(1/R) / (2 − w_0). The cells' finite shares and the face's closure shift that (17 % of R at 20 cells for
//! R = 0.01 on a uniform pressure outlet), so s is solved from the lattice's own equations. Along the normal D3Q19 is the
//! three-velocity lattice. Let ρ and j (toward the face) be a cell's streamed density and momentum, less the far field's,
//! and τ the relaxation time of the viscosity. In the long-wave limit nothing changes from step to step. The populations
//! at rest then balance only if the normal stress is P ρ, P = ⅓ + ⅔ τ β. The collision and the layer leave the stress S ρ,
//! S = P − β, and the momentum (1 − β) j. The populations that cross from cell k to k + 1 and back give
//!
//! ```text
//! S_k ρ_k − (1 − β_k) j_k = P_k+1 ρ_k+1 − j_k+1,   S_k+1 ρ_k+1 + (1 − β_k+1) j_k+1 = P_k ρ_k + j_k
//! ```
//!
//! two equations for the next cell's ρ and j. They start from the face ([`End`]). The free lattice past the layer has
//! β = 0, and there the wave sent back over the one coming in is r = (c_s ρ − j)/(c_s ρ + j).
//! The design holds for waves long against the cell, at low Mach number and along the normal. Under the MRT collision the
//! normal stress also relaxes at the bulk rate, which it leaves out, as it does an eddy viscosity.
//!
//! **The far field** of a cell is what the open cell of its row across the face holds: at a velocity face that cell's
//! velocity and the outflow's density, at a pressure face its density and the layer's reference velocity. The inlets' ramp
//! raises the velocities. A row whose open cell is solid, or belongs to another open face, keeps its flow.

use fieldcraft_model::{AbsorbingLayer, BoxFace, FaceCondition, FluidDomain, Outflow};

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

/// What an open face holds, as sound sees it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum End {
    /// A velocity: j = 0 in the open cell.
    Velocity,
    /// The uniform pressure outlet: ρ = 0 in the open cell, with the momentum and the non-equilibrium stress of its inner
    /// neighbour. The link between the two gives the neighbour's ρ = 3 β_0 j / (1 + 2 β_1).
    Uniform,
    /// A pressure with the cell's own velocity (the convective outlet, whose velocity moves slowly against sound): ρ = 0.
    Held,
}

impl End {
    /// None for a face that is not open.
    fn of(condition: &FaceCondition) -> Option<End> {
        match condition {
            FaceCondition::Velocity { .. } => Some(End::Velocity),
            FaceCondition::Pressure { outflow: Outflow::Convective, .. } => Some(End::Held),
            FaceCondition::Pressure { .. } => Some(End::Uniform),
            _ => None,
        }
    }
}

/// How finely [`design`] looks for the size: steps per continuum size, and how many of those sizes.
const SEARCH: (usize, usize) = (32, 4);
/// Sizes looked at past those, each larger than the last by one step's share.
const FURTHER: i32 = 256;
/// Halvings of the bracket: past the 53 bits of a double.
const HALVINGS: usize = 60;

/// A layer's rates.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Design {
    /// β of the cells from the face inwards.
    pub shares: Vec<f64>,
    /// The share of a long wave that comes back: the target, or the least found where no size reaches it.
    pub reflection: f64,
}

/// The layer `width` cells wide that sends back `reflection` of sound from a face that holds `end`, at the relaxation time
/// `tau`. Few cells at a large τ cannot bring a velocity face's reflection down to any target: their shares must be so
/// large that the layer's own edge reflects. The size with the least reflection is taken then.
pub(crate) fn design(width: usize, reflection: f64, tau: f64, end: End) -> Design {
    let depth = |k: usize| (1.0 - k as f64 / width as f64).powi(POWER + 1);
    // They sum to 1.
    let weights: Vec<f64> = (0..width).map(|k| depth(k) - depth(k + 1)).collect();
    let back = |size: f64| sent_back(&weights, size, tau, end);
    let continuum = CS2.sqrt() * -libm::log(reflection) / (2.0 - weights.first().copied().unwrap_or(0.0));
    let (mut below, mut least) = (0.0, (back(0.0), 0.0));
    let mut reached = None;
    let near = (1..=SEARCH.0 * SEARCH.1).map(|i| continuum * i as f64 / SEARCH.0 as f64);
    let far = (1..=FURTHER).map(|i| continuum * SEARCH.1 as f64 * (1.0 + 1.0 / SEARCH.0 as f64).powi(i));
    for size in near.chain(far) {
        // The first cell takes the whole wave, to rounding: a larger layer absorbs no more.
        if share(size, weights.first().copied().unwrap_or(0.0)) >= 1.0 {
            break;
        }
        let r = back(size);
        if r <= reflection {
            reached = Some(size);
            break;
        }
        if r < least.0 {
            least = (r, size);
        }
        below = size;
    }
    let (size, reflection) = match reached {
        None => (least.1, least.0),
        Some(mut above) => {
            for _ in 0..HALVINGS {
                let middle = 0.5 * (below + above);
                if back(middle) <= reflection {
                    above = middle;
                } else {
                    below = middle;
                }
            }
            // `below` still sends back more than the target, which is positive.
            (below, back(below))
        }
    };
    Design { shares: weights.iter().map(|w| share(size, *w)).collect(), reflection }
}

/// β of a cell of weight `w` in a layer of size `size`.
fn share(size: f64, w: f64) -> f64 {
    -libm::expm1(-size * w)
}

/// The share of a long wave's amplitude that a layer and its face send back (the module's recursion), 1 without a layer;
/// signed, so that it falls through 0 as the layer grows.
fn sent_back(weights: &[f64], size: f64, tau: f64, end: End) -> f64 {
    let beta = |k: usize| weights.get(k).map_or(0.0, |w| share(size, *w));
    let stress = |b: f64| (1.0 + 2.0 * tau * b) / 3.0;
    let (first, mut rho, mut j, sign) = match end {
        End::Velocity => (0, 1.0, 0.0, 1.0),
        End::Uniform => (1, 3.0 * beta(0) / (1.0 + 2.0 * beta(1)), 1.0, -1.0),
        End::Held => (0, 0.0, 1.0, -1.0),
    };
    for k in first..weights.len() {
        let (b, next) = (beta(k), beta(k + 1));
        let inward = (stress(b) - b) * rho - (1.0 - b) * j;
        let outward = stress(b) * rho + j;
        // Cramer's rule without its determinant: only the ratio of ρ and j counts, and it keeps them finite.
        (rho, j) = ((1.0 - next) * inward + outward, stress(next) * outward - (stress(next) - next) * inward);
        let scale = rho.abs().max(j.abs());
        if scale > 0.0 {
            (rho, j) = (rho / scale, j / scale);
        }
    }
    let cs = CS2.sqrt();
    sign * (cs * rho - j) / (cs * rho + j)
}

/// The cells across `layer` on a grid of `spacing`.
fn cells_across(layer: &AbsorbingLayer, spacing: f64) -> usize {
    (layer.width / spacing).round() as usize
}

/// A warning for each layer of `domain` that cannot reach its reflection at the relaxation time `tau`.
pub(crate) fn warnings(domain: &FluidDomain, tau: f64) -> Vec<String> {
    let mut out = Vec::new();
    for l in &domain.layers {
        let Some(end) = End::of(domain.faces.get(l.face)) else { continue };
        let cells = cells_across(l, domain.spacing);
        let got = design(cells, l.reflection, tau, end).reflection;
        // Bisection leaves the last digits; a layer that misses its target misses it by more.
        if got > l.reflection * (1.0 + f64::EPSILON.sqrt()) {
            out.push(format!(
                "the absorbing layer on `{}` cannot hold its reflection of {} in {cells} cells at the relaxation time τ = {tau:.3}: it sends back {got:.2e} of a long wave; a wider layer or a shorter time step lowers it",
                l.face.name(),
                l.reflection
            ));
        }
    }
    out
}

impl Absorber {
    /// The layers of `setup`'s domain on `grid`, whose open cells are `open`; `collides` marks the cells that collide.
    pub fn new(setup: &Setup, grid: &Grid, open: &[OpenCell], collides: &[bool]) -> Result<Absorber> {
        let domain = &setup.domain;
        let width_of = |l: &AbsorbingLayer| cells_across(l, domain.spacing);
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
            let Some(end) = End::of(domain.faces.get(l.face)) else { continue };
            let shares = design(width_of(l), l.reflection, setup.tau_plus, end).shares;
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
                FaceCondition::Pressure { pressure, .. } => Some(setup.lattice_density(*pressure)),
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

    /// The layer sends back its target for any width, face and target, and its size tends to the continuum's as it widens.
    #[test]
    fn the_design_holds_the_reflection() {
        for end in [End::Velocity, End::Uniform, End::Held] {
            for width in [1, 2, 7, 40] {
                for r in [0.5, 0.1, 0.01] {
                    let d = design(width, r, 0.51, end);
                    assert!((d.reflection / r - 1.0).abs() < 1e-9, "{end:?}, {width} cells, {r}: {}", d.reflection);
                    let s = &d.shares;
                    assert!(s.len() == width && s.iter().all(|b| *b > 0.0 && *b < 1.0) && s.windows(2).all(|w| w[0] > w[1]), "{s:?}");
                }
            }
            let size = |width| -design(width, 0.1, 0.51, end).shares.iter().map(|b| libm::log1p(-b)).sum::<f64>();
            let continuum = CS2.sqrt() * libm::log(10.0) / 2.0;
            let off = [40, 400].map(|w| (size(w) / continuum - 1.0).abs());
            assert!(off[1] < 0.2 * off[0], "{end:?}: {off:?}");
        }
    }

    /// Without a layer the whole wave comes back. Two cells at τ = 1 cannot quieten a velocity face to 1e-4: the design
    /// says what they do send back, and it is the least there is.
    #[test]
    fn an_unreachable_reflection_is_reported() {
        for end in [End::Velocity, End::Uniform, End::Held] {
            assert!((sent_back(&[0.5, 0.5], 0.0, 1.0, end) - 1.0).abs() < 1e-14, "{end:?}");
        }
        let d = design(2, 1e-4, 1.0, End::Velocity);
        assert!(d.reflection > 1e-3 && d.reflection < 1.0, "{}", d.reflection);
        assert!(d.shares.iter().all(|b| *b > 0.0 && *b < 1.0), "{:?}", d.shares);
        // One cell comes down to 2 − √3 only as it takes the whole wave: a target just above is reached far out.
        let d = design(1, 0.27, 1.0, End::Velocity);
        assert!((d.reflection / 0.27 - 1.0).abs() < 1e-9, "{}", d.reflection);
        let d = design(1, 0.2, 1.0, End::Velocity);
        assert!((d.reflection - (2.0 - 3f64.sqrt())).abs() < 1e-9 && d.shares[0] < 1.0, "{d:?}");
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
