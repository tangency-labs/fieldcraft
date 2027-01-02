//! The elasticity of a creeping polymer: its conformation carried and stretched by the flow, its
//! stress pulling back on it ([`fieldcraft_fem::creeping`], [`fieldcraft_fem::polymer`]).
//!
//! **One matrix.** With a solvent of viscosity η_s and modes of viscosities η_k, the forces are
//!
//! ∫ 2(η_s + θ) D:D(N) + (Σ τ_k − 2θD̄):D(N) − p div N dV,   θ = Σ η_k,
//!
//! D̄ the rate D smoothed to be linear between corners. The parts in θ cancel as the mesh is refined;
//! until then they hold what the linear stresses cannot of the quadratic velocities (R. Guénette,
//! M. Fortin, *A new mixed finite element method for computing viscoelastic flows*, J. Non-Newtonian
//! Fluid Mech. 60:27–52, 1995). Only the first part answers to the velocity at once, so the matrix is
//! that of a Newtonian fluid as viscous as the whole at rest, and one factor serves every iteration.
//!
//! **To the steady flow.** Every iteration solves the flow under the last stresses, then moves each
//! corner's s = log c a step along ds/dt = f(s, ∇u) − u·∇s, its share of the volume in place of the mass
//! matrix. The corners have steps of their own, each a part of what its stiffest rate would allow: the
//! way there is not the flow's history, but where nothing changes any more is its steady flow.
//!
//! **Where the fluid comes in** nothing is given. The channel goes on upstream, so nothing changes along
//! the flow there: the entering corners' s is that which stays under their own velocity gradient.
//!
//! **At an opening** the pressure is the fluid's own: the polymer's stress across it, which the channel
//! beyond carries on, is taken off the forces there.

use super::heat::{corner_values, side_points};
use super::*;
use fieldcraft_fem::creeping::Carried;
use fieldcraft_fem::polymer::{Symmetric, components, stress};
use fieldcraft_model::PolymerMode;

/// Most iterations of a flow with a polymer.
pub const MAX_ELASTIC_ITERATIONS: usize = 20_000;

/// How much a corner's s still changes in a relaxation time, as a share of the strain in one where that is
/// under 1, and the forces and the divergence left over as shares of the largest, at which a polymer's flow
/// is steady.
pub const ELASTIC_TOLERANCE: f64 = 1e-6; // unit-factors: a share, not a conversion

/// A step of a corner by its stiffest rate: under the 2 at which Euler's forward step of a decay stops
/// closing in (E. Hairer, G. Wanner, *Solving Ordinary Differential Equations II*, 2nd ed., Springer 1996,
/// §IV.2), and under 1, at which it stops coming from one side.
const STEP: f64 = 0.8;

/// The largest entry of s: e^s and its products stay finite far beyond any stress a flow bears.
const MAX_LOGARITHM: f64 = 100.0;

/// The share of a side's flow, were its speed all across it, at which fluid comes in by it: less is the
/// round-off of a wall that slides along itself.
const COMES_IN: f64 = 0.01;

/// The polymer of a creeping flow.
#[derive(Debug, Clone, PartialEq)]
pub struct CreepingPolymer {
    /// Its stress at each node, Pa (xx, yy, zz, xy, xz, yz; in an axisymmetric section zz is the hoop's):
    /// a mid-side node's is halfway between its edge's corners.
    pub stress: Vec<[f64; 6]>,
    /// The largest principal stress of it at each node, Pa.
    pub tension: Vec<f64>,
    /// The longest relaxation time times the root mean square shear rate.
    pub weissenberg: f64,
}

/// The polymer's conformation and what it does to the flow.
pub(super) struct Elastic<'a> {
    modes: &'a [PolymerMode],
    /// θ of the module docs.
    added: f64,
    /// s of each mode at each node; only the corners' count.
    logarithms: Vec<Vec<Symmetric>>,
    /// D̄ at each node.
    smooth: Vec<Symmetric>,
    /// ∫ L dV of each node.
    shares: Vec<f64>,
    /// Every side the fluid may cross, and the openings'.
    crossed: Vec<&'a Side>,
    openings: Vec<&'a Side>,
    solid: bool,
}

fn add(to: &mut [Symmetric], nodes: &[usize], parts: &[Symmetric]) {
    for (n, part) in nodes.iter().zip(parts) {
        if let Some(t) = to.get_mut(*n) {
            t.iter_mut().zip(part).for_each(|(x, y)| *x += y);
        }
    }
}

fn at(of: &[Symmetric], nodes: &[usize]) -> Vec<Symmetric> {
    nodes.iter().map(|n| of.get(*n).copied().unwrap_or([0.0; 6])).collect()
}

/// The viscosity the modes add at rest.
pub(super) fn added(modes: &[PolymerMode]) -> f64 {
    modes.iter().map(|m| m.viscosity).sum()
}

impl<'a> Elastic<'a> {
    pub(super) fn new(modes: &'a [PolymerMode], problem: &Problem<'_>, crossed: Vec<&'a Side>, openings: Vec<&'a Side>, solid: bool) -> Result<Self> {
        let count = problem.unknowns.held.len();
        let mut shares = vec![0.0; count];
        problem.each(
            |_, flow| flow.shares(),
            |cells, parts| {
                for (cell, part) in cells.iter().zip(parts) {
                    for (n, v) in cell.corners().iter().zip(part) {
                        if let Some(x) = shares.get_mut(*n) {
                            *x += v;
                        }
                    }
                }
                Ok(())
            },
        )?;
        let still = vec![[0.0; 6]; count];
        Ok(Elastic { modes, added: added(modes), logarithms: vec![still.clone(); modes.len()], smooth: still, shares, crossed, openings, solid })
    }

    /// The Weissenberg number at the root mean square shear rate `typical`.
    fn weissenberg(&self, typical: f64) -> f64 {
        self.modes.iter().map(|m| m.relaxation_time).fold(0.0, f64::max) * typical
    }

    /// The nodes the fluid comes in by.
    fn entering(&self, state: &State) -> Result<Vec<bool>> {
        let mut out = vec![false; self.shares.len()];
        for side in &self.crossed {
            let (mut flux, mut size) = (0.0, 0.0);
            for (n, normal) in side_points(side, self.solid)? {
                let mut u = [0.0; 3];
                for (n, v) in n.iter().zip(side.nodes.iter().filter_map(|node| state.velocity.get(*node))) {
                    u.iter_mut().zip(v).for_each(|(x, y)| *x += n * y);
                }
                flux += dot(&u, &normal);
                size += (dot(&u, &u) * dot(&normal, &normal)).sqrt();
            }
            if -flux > COMES_IN * size {
                side.nodes.iter().for_each(|n| {
                    if let Some(x) = out.get_mut(*n) {
                        *x = true;
                    }
                });
            }
        }
        Ok(out)
    }

    /// Move the conformation a step along the flow of `state`, and give that the forces of its stress.
    /// Returns the most that s changes at a corner, in its mode's relaxation time λ. Where the flow strains
    /// it by little in that time, s is about 2λD and its stress 2ηD: the change is a share of λ times the
    /// shear rate there, so that a short memory's stress is as well found as a long one's.
    pub(super) fn step(&mut self, problem: &Problem<'_>, state: &mut State, flow: &Residual) -> Result<f64> {
        let count = self.shares.len();
        let entering = self.entering(state)?;
        let mut rest = vec![vec![[0.0; 6]; count]; self.modes.len()];
        let mut fastest = vec![vec![0.0f64; count]; self.modes.len()];
        let mut rough = vec![[0.0; 6]; count];
        let here: &Elastic<'_> = self;
        problem.each(
            |cell, flow| {
                let u = problem.local(cell, state).0;
                let enters: Vec<bool> = cell.corners().iter().map(|n| entering.get(*n).copied().unwrap_or(false)).collect();
                let modes = here.modes.iter().zip(&here.logarithms);
                let carried: Vec<Carried> = modes.map(|(mode, s)| flow.carried(mode, &u, &at(s, cell.corners()), &enters)).collect();
                (carried, flow.roughness(&u, &at(&here.smooth, cell.corners())))
            },
            |cells, parts| {
                for (cell, (carried, own)) in cells.iter().zip(parts) {
                    add(&mut rough, cell.corners(), &own);
                    for ((c, rest), fastest) in carried.iter().zip(&mut rest).zip(&mut fastest) {
                        add(rest, cell.corners(), &c.rest);
                        for n in cell.corners() {
                            if let Some(x) = fastest.get_mut(*n) {
                                *x = x.max(c.fastest);
                            }
                        }
                    }
                }
                Ok(())
            },
        )?;
        let weissenberg = self.weissenberg(flow.typical);
        let mut most = 0.0f64;
        for (((mode, s), rest), fastest) in self.modes.iter().zip(&mut self.logarithms).zip(&rest).zip(&fastest) {
            let strain = mode.relaxation_time * flow.typical;
            // At rest there is no strain to compare with, but the rounding's.
            let size = if flow.still { 1.0 } else { strain.min(1.0) };
            for (((s, rest), fastest), share) in s.iter_mut().zip(rest).zip(fastest).zip(&self.shares) {
                if *share <= 0.0 {
                    continue;
                }
                for (s, rest) in s.iter_mut().zip(rest) {
                    let change = rest / share;
                    most = most.max(ratio(change.abs() * mode.relaxation_time, size));
                    *s += STEP / fastest * change;
                    // A NaN is not within it either.
                    if !(s.abs() <= MAX_LOGARITHM) {
                        return Err(Error::NotConverged(format!(
                            "the polymer's stress grows without end, at a Weissenberg number of about {weissenberg:.3}: an Oldroyd-B mode has no steady stress where the fluid is stretched faster than half its relaxation rate (give it a mobility or an elongation), or the mesh is too coarse where the stress is highest"
                        )));
                    }
                }
            }
        }
        for ((smooth, rough), share) in self.smooth.iter_mut().zip(&rough).zip(&self.shares) {
            if *share > 0.0 {
                smooth.iter_mut().zip(rough).for_each(|(x, y)| *x += y / share);
            }
        }
        state.pull = self.pull(problem)?;
        Ok(most)
    }

    /// The modes' stress at each node; only the corners' counts.
    fn stress(&self) -> Vec<Symmetric> {
        let mut out = vec![[0.0; 6]; self.shares.len()];
        for (mode, s) in self.modes.iter().zip(&self.logarithms) {
            for ((o, s), share) in out.iter_mut().zip(s).zip(&self.shares) {
                if *share > 0.0 {
                    o.iter_mut().zip(stress(mode, s)).for_each(|(x, y)| *x += y);
                }
            }
        }
        out
    }

    /// The forces of the module docs that do not answer to the velocity, at each node.
    fn pull(&self, problem: &Problem<'_>) -> Result<Vec<[f64; 3]>> {
        let polymer = self.stress();
        let mut held = polymer.clone();
        for (t, d) in held.iter_mut().zip(&self.smooth) {
            t.iter_mut().zip(d).for_each(|(x, y)| *x -= 2.0 * self.added * y);
        }
        let mut out = vec![[0.0; 3]; self.shares.len()];
        let c = problem.unknowns.components;
        problem.each(
            |cell, flow| flow.pull(&at(&held, cell.corners())),
            |cells, parts| {
                for (cell, part) in cells.iter().zip(parts) {
                    for (n, f) in cell.nodes.iter().zip(part.chunks_exact(c)) {
                        if let Some(x) = out.get_mut(*n) {
                            x.iter_mut().zip(f).for_each(|(x, y)| *x += y);
                        }
                    }
                }
                Ok(())
            },
        )?;
        for side in &self.openings {
            for (n, normal) in side_points(side, self.solid)? {
                let mut t = [0.0; 6];
                for (l, own) in corner_values(&n).iter().zip(at(&polymer, &side.nodes)) {
                    t.iter_mut().zip(own).for_each(|(x, y)| *x += l * y);
                }
                let [xx, yy, zz, xy, xz, yz] = components(&t);
                let across = [dot(&[xx, xy, xz], &normal), dot(&[xy, yy, yz], &normal), dot(&[xz, yz, zz], &normal)];
                for (n, node) in n.iter().zip(&side.nodes) {
                    if let Some(x) = out.get_mut(*node) {
                        x.iter_mut().zip(&across).for_each(|(x, y)| *x -= n * y);
                    }
                }
            }
        }
        Ok(out)
    }

    /// ∫ τ:D dV.
    pub(super) fn power(&self, problem: &Problem<'_>, state: &State) -> Result<f64> {
        let polymer = self.stress();
        let mut out = 0.0;
        problem.each(
            |cell, flow| flow.power(&problem.local(cell, state).0, &at(&polymer, cell.corners())),
            |_, parts| {
                out += parts.iter().sum::<f64>();
                Ok(())
            },
        )?;
        Ok(out)
    }

    /// What the reply gives of it, at the root mean square shear rate `typical`.
    pub(super) fn result(&self, problem: &Problem<'_>, typical: f64) -> CreepingPolymer {
        let mut stress: Vec<[f64; 6]> = self.stress().iter().map(components).collect();
        for k in 0..6 {
            let mut one: Vec<f64> = stress.iter().map(|t| t[k]).collect();
            halfway(&problem.cells, &mut one);
            stress.iter_mut().zip(one).for_each(|(t, v)| t[k] = v);
        }
        let tension = stress.iter().map(|t| fieldcraft_fem::material::principal(t).into_iter().fold(f64::NEG_INFINITY, f64::max)).collect();
        CreepingPolymer { stress, tension, weissenberg: self.weissenberg(typical) }
    }
}
