//! Prescribed motions (base excitation) of an implicit dynamic step.
//!
//! A boundary condition with a nonzero displacement that follows an amplitude moves its degrees
//! of freedom, and those couplings and ties make follow them, by g(t) P: g the amplitude, P the
//! motion of every degree of freedom at a factor of 1. The whole displacement is
//! u = T_f q + Σₖ gₖ(t) Pₖ, q the free equations' values, and the free equations of
//! M ü + C u̇ + K u = F take the motions to the right-hand side (A. K. Chopra, *Dynamics of
//! Structures*, 5th ed., Pearson 2017, §9.7; R. W. Clough, J. Penzien, *Dynamics of Structures*,
//! multiple support excitation):
//!
//! ```text
//! T_fᵀ M T_f q̈ + T_fᵀ C T_f q̇ + T_fᵀ K T_f q = T_fᵀ (F − Σₖ (g̈ₖ M Pₖ + ġₖ C Pₖ + gₖ K Pₖ))
//! ```
//!
//! each term at the time the integrator balances it, as the free ones are. The velocity and
//! acceleration of a motion are its central differences over the step's own increment,
//! ġₙ = (gₙ₊₁ − gₙ₋₁)/2h and g̈ₙ = (gₙ₊₁ − 2gₙ + gₙ₋₁)/h²: second-order accurate, as the
//! integrators are, and h Σ g̈ₙ is the change of the velocity across a corner of a tabular
//! amplitude, whose acceleration there is an impulse no value at one time can give. (Newmark's
//! own relations solved for g̈ₙ₊₁ would ring for ever after such a corner at β = ¼, γ = ½.) The
//! step starts at t = 0⁺ with the motion under way: ġ₀ = (−3g₀ + 4g₁ − g₂)/2h, and g̈₀ is g̈₁.
//!
//! The work of the forces that move the supports, with that of the loads on them, is
//! Σ ½(rₙ + rₙ₊₁)(gₙ₊₁ − gₙ), r = Pᵀ(M ü + C u̇ + K u). K, C and M are symmetric, so this and the
//! energies need only the products K P, C P, M P on the free equations and between the motions.

use std::collections::BTreeMap;

use fieldcraft_model::{Amplitude, Model, Resolved, Step};

use super::{Full, dot, product};
use crate::constraints::Reduction;
use crate::system::Mesh;
use crate::{Error, Limits, Result};

/// Displacement, velocity and acceleration of a motion, as factors of its shape: the index of
/// each is that of the matrix it multiplies in [`Motion::reduced`].
pub(super) type State = [f64; 3];

/// The motion of the boundary conditions that follow one amplitude.
struct Motion<'a> {
    amplitude: &'a Amplitude,
    /// P, over every degree of freedom.
    shape: Vec<f64>,
    /// The largest magnitude in P.
    peak: f64,
    /// The amplitude is read no later than this: the step's end for one that has not started by
    /// then ([`starts`]), so the differences at the last increment do not look ahead to its start;
    /// infinity otherwise.
    held_after: f64,
    /// T_fᵀ K P, T_fᵀ C P and T_fᵀ M P.
    reduced: [Vec<f64>; 3],
    /// Pⱼᵀ K P, Pⱼᵀ C P and Pⱼᵀ M P for each motion j.
    between: Vec<[f64; 3]>,
}

/// The step's prescribed motions, by amplitude name.
pub(super) struct Base<'a> {
    motions: Vec<Motion<'a>>,
    increment: f64,
}

impl<'a> Base<'a> {
    /// The step's motions, their products not made yet ([`Base::assemble`]); `red` then holds
    /// every prescribed degree of freedom at zero.
    pub(super) fn new(
        model: &'a Model,
        resolved: &Resolved,
        mesh: &Mesh,
        step: &Step,
        [increment, end]: [f64; 2],
        red: &mut Reduction,
        limits: &Limits,
    ) -> Result<Base<'a>> {
        // Each amplitude's prescribed values, and what moves each degree of freedom.
        let mut groups: BTreeMap<&str, Vec<(usize, f64)>> = BTreeMap::new();
        let mut movers: BTreeMap<usize, Option<&str>> = BTreeMap::new();
        for name in &step.boundary_conditions {
            let Some(bc) = model.boundary_condition(name) else { continue };
            let amplitude = model.boundary_condition_amplitude(name);
            for slot in resolved.target_nodes(bc.target()).iter().filter_map(|l| mesh.layout.slot(*l)) {
                for kind in mesh.layout.kinds(slot).iter() {
                    let Some(v) = kind.number().and_then(|dof| bc.value(dof)).filter(|v| *v != 0.0) else { continue };
                    let Some(d) = mesh.layout.dof(slot, kind).filter(|d| red.active.get(*d).copied().unwrap_or(false)) else { continue };
                    let known = movers.insert(d, amplitude);
                    if known.is_some_and(|other| other != amplitude) {
                        return Err(Error::Invalid(format!(
                            "{} is moved by boundary condition `{name}` and by another that does not follow the same amplitude",
                            mesh.describe_dof(d)
                        )));
                    }
                    // Another boundary condition may prescribe the same value again (a different one is refused before):
                    // it is kept once.
                    if known.is_none()
                        && let Some(a) = amplitude
                    {
                        groups.entry(a).or_default().push((d, v));
                    }
                }
            }
        }
        let mut base = Base { motions: Vec::new(), increment };
        if groups.is_empty() {
            return Ok(base);
        }
        // For each motion its shape and, while they are reduced, where it is not zero (a place and a value each) and its
        // three products over the mesh; three over the free
        // equations; and three for each pair.
        let count = groups.len() as u128;
        let per_motion = (6 * mesh.dofs() as u128).saturating_add(3 * red.neq() as u128).saturating_add(3u128.saturating_mul(count));
        let kept = count.saturating_mul(per_motion);
        if kept > limits.max_factor_entries as u128 {
            return Err(Error::Limit(format!(
                "the step's prescribed motions follow {} amplitudes, which keep {kept} values; the limit is {} (max_factor_entries): let fewer amplitudes drive the boundary conditions",
                groups.len(),
                limits.max_factor_entries
            )));
        }
        let still = vec![0.0; mesh.dofs()];
        red.set_values(&still)?;
        if red.largest_prescribed() != 0.0 {
            return Err(Error::NotSupported(
                "a support at a nonzero constant value in an implicit dynamic step is not supported yet: only prescribed displacements that follow an amplitude move".into(),
            ));
        }
        for (name, held) in groups {
            let amplitude = model.amplitude(name).ok_or_else(|| Error::Invalid(format!("amplitude `{name}` does not exist")))?;
            if jumps(amplitude, end) {
                return Err(Error::Invalid(format!(
                    "amplitude `{name}` jumps at its start time, and a boundary condition that follows it would move at an infinite velocity: make its terms sum to a0 there, or start it at 0"
                )));
            }
            let mut values = still.clone();
            for (d, v) in held {
                if let Some(x) = values.get_mut(d) {
                    *x = v;
                }
            }
            red.set_values(&values)?;
            let shape: Vec<f64> = (0..values.len()).map(|d| red.prescribed_motion(d)).collect();
            let peak = shape.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            let held_after = if starts(amplitude) >= end { end } else { f64::INFINITY };
            base.motions.push(Motion { amplitude, shape, peak, held_after, reduced: Default::default(), between: Vec::new() });
        }
        red.set_values(&still)?;
        Ok(base)
    }

    pub(super) fn is_empty(&self) -> bool {
        self.motions.is_empty()
    }

    /// Whether the motions themselves work against the damping, as a dashpot from a moving support
    /// to the ground does with no free equation damped. After [`Base::assemble`].
    pub(super) fn damped(&self) -> bool {
        self.motions.iter().flat_map(|m| &m.between).any(|b| b.get(1).is_some_and(|c| *c != 0.0))
    }

    /// Make each motion's products with the matrices.
    pub(super) fn assemble(&mut self, full: &Full, red: &Reduction) {
        let products: Vec<[Vec<f64>; 3]> = self
            .motions
            .iter()
            .map(|m| {
                let (k, mass) = (product(full.k, &m.shape), product(full.m, &m.shape));
                let mut c: Vec<f64> = k.iter().zip(&mass).map(|(k, m)| full.rayleigh.beta * k + full.rayleigh.alpha * m).collect();
                if let Some(cd) = full.cd {
                    for (x, y) in c.iter_mut().zip(product(cd, &m.shape)) {
                        *x += y;
                    }
                }
                [k, c, mass]
            })
            .collect();
        // Over what each motion moves only: many amplitudes that move a few degrees of freedom each
        // then cost about as much as one that moves them all.
        let moved: Vec<Vec<(usize, f64)>> =
            self.motions.iter().map(|m| m.shape.iter().copied().enumerate().filter(|(_, x)| *x != 0.0).collect()).collect();
        let over = |x: &[f64], shape: &[(usize, f64)]| shape.iter().map(|(d, s)| x.get(*d).copied().unwrap_or(0.0) * s).sum::<f64>();
        let between: Vec<Vec<[f64; 3]>> =
            products.iter().map(|p| moved.iter().map(|s| std::array::from_fn(|w| p.get(w).map_or(0.0, |x| over(x, s)))).collect()).collect();
        for ((m, p), b) in self.motions.iter_mut().zip(products).zip(between) {
            m.reduced = p.map(|x| red.restrict(&x));
            m.between = b;
        }
    }

    /// Each motion's state at increment `i` (the step's start at 0).
    pub(super) fn at(&self, i: u64) -> Vec<State> {
        let h = self.increment;
        let time = |j: u64| j as f64 * h;
        self.motions
            .iter()
            .map(|m| {
                let g = |j: u64| m.amplitude.value(time(j).min(m.held_after));
                let j = i.max(1);
                let (before, now, after) = (g(j - 1), g(j), g(j + 1));
                let acceleration = ((after - now) - (now - before)) / (h * h);
                if i == 0 {
                    [before, (4.0 * (now - before) - (after - before)) / (2.0 * h), acceleration]
                } else {
                    [now, (after - before) / (2.0 * h), acceleration]
                }
            })
            .collect()
    }

    /// Refuse a support motion that is not finite at `time`, before any result records it.
    pub(super) fn check(&self, states: &[State], time: f64) -> Result<()> {
        let mut bound = [0.0_f64; 3];
        for (m, s) in self.motions.iter().zip(states) {
            for (b, factor) in bound.iter_mut().zip(s) {
                *b += (factor * m.peak).abs();
            }
        }
        // The bound adds what may move different degrees of freedom: past it, each one's own motion decides.
        let finite = |d: usize| {
            (0..3).all(|w| {
                let parts = self.motions.iter().zip(states).map(|(m, s)| s.get(w).copied().unwrap_or(0.0) * m.shape.get(d).copied().unwrap_or(0.0));
                parts.sum::<f64>().is_finite()
            })
        };
        if bound.iter().any(|b| !b.is_finite()) && !(0..self.motions.first().map_or(0, |m| m.shape.len())).all(finite) {
            return Err(Error::Invalid(format!(
                "the prescribed motion is not finite at t = {time}: the amplitudes' factors and the prescribed displacements are too large"
            )));
        }
        Ok(())
    }

    /// Whether a motion moves degree of freedom `dof`.
    pub(super) fn moves(&self, dof: usize) -> bool {
        self.motions.iter().any(|m| m.shape.get(dof).is_some_and(|x| *x != 0.0))
    }

    /// Add the motions' displacement (`which` 0), velocity (1) or acceleration (2) to `full`,
    /// over every degree of freedom.
    pub(super) fn add_to(&self, full: &mut [f64], states: &[State], which: usize) {
        for (m, s) in self.motions.iter().zip(states) {
            let factor = s.get(which).copied().unwrap_or(0.0);
            for (x, p) in full.iter_mut().zip(&m.shape) {
                *x += factor * p;
            }
        }
    }

    /// Take the motions' forces on the free equations from `rhs`.
    pub(super) fn drive(&self, states: &[State], rhs: &mut [f64]) {
        for (m, s) in self.motions.iter().zip(states) {
            for (vector, factor) in m.reduced.iter().zip(s) {
                for (r, x) in rhs.iter_mut().zip(vector) {
                    *r -= factor * x;
                }
            }
        }
    }

    /// What the motions add to the quadratic form xᵀ A x of the whole motion x over that of its
    /// free part `q`: A is K with displacements (`which` 0), C with velocities (1).
    /// M goes with velocities too, so the factors' index `of` is given apart.
    pub(super) fn quadratic(&self, which: usize, of: usize, q: &[f64], states: &[State]) -> f64 {
        let factor = |s: &State| s.get(of).copied().unwrap_or(0.0);
        let mut sum = 0.0;
        for (m, s) in self.motions.iter().zip(states) {
            let cross = m.reduced.get(which).map_or(0.0, |x| dot(x, q));
            let own: f64 = m.between.iter().zip(states).map(|(b, t)| b.get(which).copied().unwrap_or(0.0) * factor(t)).sum();
            sum += factor(s) * (2.0 * cross + own);
        }
        sum
    }

    /// r = Pᵀ(M ü + C u̇ + K u) of each motion at the state `u`, `v`, `a` of the free equations.
    pub(super) fn forces(&self, [u, v, a]: [&[f64]; 3], states: &[State]) -> Vec<f64> {
        self.motions
            .iter()
            .map(|m| {
                let free: f64 = m.reduced.iter().zip([u, v, a]).map(|(x, q)| dot(x, q)).sum();
                let own: f64 = m.between.iter().zip(states).map(|(b, s)| b.iter().zip(s).map(|(x, y)| x * y).sum::<f64>()).sum();
                free + own
            })
            .collect()
    }
}

/// `(1 − w) now + w before` of each motion, `w` that of its displacement and velocity, and of
/// its acceleration.
pub(super) fn mix(now: &[State], before: &[State], alpha_f: f64, alpha_m: f64) -> Vec<State> {
    let weigh = |w: f64, x: f64, y: f64| (1.0 - w) * x + w * y;
    now.iter().zip(before).map(|([u, v, a], [x, y, z])| [weigh(alpha_f, *u, *x), weigh(alpha_f, *v, *y), weigh(alpha_m, *a, *z)]).collect()
}

/// The time up to which the amplitude keeps its first value.
fn starts(amplitude: &Amplitude) -> f64 {
    match amplitude {
        Amplitude::Tabular { points } => {
            let first = points.first().map_or(0.0, |p| p.value);
            let still = points.iter().take_while(|p| p.value == first);
            if still.clone().count() == points.len() { f64::INFINITY } else { still.last().map_or(0.0, |p| p.time) }
        }
        // A rate still zero there: the motion starts after its last point of the leading zeros.
        Amplitude::Velocity { points } | Amplitude::Acceleration { points } => {
            if points.iter().all(|p| p.value == 0.0) {
                f64::INFINITY
            } else {
                points.iter().take_while(|p| p.value == 0.0).last().or(points.first()).map_or(0.0, |p| p.time)
            }
        }
        Amplitude::SmoothStep { start_time, .. } | Amplitude::Periodic { start_time, .. } => *start_time,
    }
}

/// Whether the amplitude's value jumps within the step: a periodic one that starts after t = 0
/// with cosine terms that do not sum to zero there (beyond the sum's round-off).
fn jumps(amplitude: &Amplitude, end: f64) -> bool {
    let Amplitude::Periodic { start_time, terms, .. } = amplitude else { return false };
    let (sum, size) = terms.iter().fold((0.0_f64, 0.0_f64), |(s, m), t| (s + t.a, m + t.a.abs()));
    *start_time > 0.0 && *start_time <= end && sum.abs() > terms.len() as f64 * f64::EPSILON * size
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A motion that has not started by the end of the step stands still at its last increment; one under way does not.
    #[test]
    fn a_motion_starts_where_its_amplitude_leaves_its_first_value() {
        let table = |points: &[(f64, f64)]| Amplitude::Tabular {
            points: points.iter().map(|&(time, value)| fieldcraft_model::AmplitudePoint { time, value }).collect::<Vec<_>>().into(),
        };
        assert_eq!(starts(&table(&[(0.0, 0.0), (1.05, 0.0), (2.0, 1.0)])), 1.05);
        assert_eq!(starts(&table(&[(0.0, 0.0), (1.0, 1.0)])), 0.0);
        assert_eq!(starts(&table(&[(0.0, 2.0), (1.0, 2.0)])), f64::INFINITY);
        assert_eq!(starts(&Amplitude::SmoothStep { start_time: 0.5, start_value: 0.0, end_time: 1.0, end_value: 1.0 }), 0.5);
    }

    /// Motions near the largest number are refused where they add up past it on one degree of freedom, and not where
    /// each moves its own.
    #[test]
    fn motions_are_finite_by_degree_of_freedom() {
        let still = Amplitude::Tabular { points: Vec::new().into() };
        let motion = |shape: [f64; 2]| Motion {
            amplitude: &still,
            shape: shape.to_vec(),
            peak: 1.0,
            held_after: f64::INFINITY,
            reduced: Default::default(),
            between: Vec::new(),
        };
        let states = [[1e308, 0.0, 0.0], [1e308, 0.0, 0.0]];
        let base = |second| Base { motions: vec![motion([1.0, 0.0]), motion(second)], increment: 0.1 };
        assert!(base([0.0, 1.0]).check(&states, 0.0).is_ok());
        assert!(base([1.0, 0.0]).check(&states, 0.0).is_err());
        assert!(base([0.0, 1.0]).check(&[[f64::INFINITY, 0.0, 0.0], [0.0; 3]], 0.0).is_err());
    }
}
