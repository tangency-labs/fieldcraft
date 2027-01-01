//! Chaboche's combined hardening for metals under cyclic loading (J.-L. Chaboche, *Time-independent
//! constitutive theories for cyclic plasticity*, Int. J. Plasticity 2:149–188, 1986; *Constitutive equations
//! for cyclic plasticity and cyclic viscoplasticity*, Int. J. Plasticity 5:247–302, 1989).
//!
//! The von Mises surface √(3/2)‖s − Σα_k‖ ≤ σ_y(ε̄) moves by up to [`MAX_BACK_STRESSES`] back stresses, each of the
//! rule of Armstrong and Frederick (P. J. Armstrong, C. O. Frederick, CEGB report RD/B/N 731, 1966), which
//! forgets what it has taken up,
//!
//! α̇_k = √(2/3) C_k n ε̄̇ − γ_k α_k ε̄̇,
//!
//! so that it saturates at C_k/γ_k of uniaxial stress (without γ_k it is Prager's linear rule), and grows or
//! shrinks to a limit, σ_y = σ₀ + Q (1 − e^(−b ε̄)).
//!
//! **Return** (M. Kobayashi, N. Ohno, *Implementation of cyclic plasticity models based on a general form of
//! kinematic hardening*, Int. J. Numer. Methods Eng. 53:2217–2238, 2002): backward Euler. With
//! θ_k = 1/(1 + γ_k Δε̄) and ξ = s* − Σ θ_k α_k from the trial deviator s*, the flow is along n = ξ/‖ξ‖ and
//!
//! √(3/2)‖ξ‖ − (3G + Σ C_k θ_k) Δε̄ − σ_y(ε̄ + Δε̄) = 0
//!
//! is one equation for Δε̄, solved by Newton's method inside a bracket: at Δε̄ = 0 the left side is positive,
//! at √(3/2)(‖s*‖ + Σ‖α_k‖)/3G it is not. Then s = s* − √6 G Δε̄ n and α_k ← θ_k (α_k + √(2/3) C_k Δε̄ n). It is
//! first order in the increment: a leg of a cycle needs some tens of increments.
//!
//! **Tangent.** With m = Σ γ_k θ_k² α_k, c = √6 G Δε̄/‖ξ‖ and
//! D = 3G + Σ C_k θ_k² + σ_y′ − √(3/2) n:m, the consistent one is
//!
//! 2G(1 − c) ℙ + (2Gc − 6G²/D) n⊗n − (√6 G c/D)(m − n (n:m))⊗n.
//!
//! The last term is not symmetric, where the back stress is out of line with the flow. The solver's
//! factorization is, so it gets the symmetric part, as for a Drucker–Prager material of non-associated flow: the
//! solution is the same, and Newton's method closes in on it linearly there.

use fieldcraft_model::BackStress;
use fieldcraft_model::materials::MAX_BACK_STRESSES;

use crate::constitutive::{Tangent, identity4};
use crate::plasticity::norm2;
use crate::{Error, Result};

/// Most iterations of the return.
const MAX_ITERATIONS: usize = 200;
/// How closely, as a share, the stress returns to the yield surface.
const ON_SURFACE: f64 = 1e-13;

/// The back stresses of a point, as tensor components; the ones a material does not have are zero.
pub(crate) type Backs = [[f64; 6]; MAX_BACK_STRESSES];

/// The surface and its hardening.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Chaboche {
    /// σ₀, Q and b.
    size: [f64; 3],
    /// C_k and γ_k.
    backs: [[f64; 2]; MAX_BACK_STRESSES],
    count: usize,
}

/// What a return did.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ChabocheReturn {
    /// Deviatoric, tensor components.
    pub stress: [f64; 6],
    /// Of the deviator, engineering-shear columns; its symmetric part.
    pub tangent: Tangent,
    /// The increment of the equivalent plastic strain, its direction n and the new back stresses; none
    /// where the trial was elastic.
    pub flow: Option<(f64, [f64; 6], Backs)>,
}

/// a : b of two symmetric tensors.
fn contract(a: &[f64; 6], b: &[f64; 6]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + 2.0 * (a[3] * b[3] + a[4] * b[4] + a[5] * b[5])
}

/// One evaluation of the return's equation.
struct Trial {
    theta: [f64; MAX_BACK_STRESSES],
    /// ‖ξ‖ and ξ over it.
    norm: f64,
    normal: [f64; 6],
    /// The left side, σ_y in it, and D.
    over: f64,
    yields: f64,
    stiff: f64,
    /// m.
    recovered: [f64; 6],
}

impl Chaboche {
    /// The back stresses after the first [`MAX_BACK_STRESSES`] are left out (the model refuses them).
    pub fn new(yield_stress: f64, saturation: f64, rate: f64, back_stresses: &[BackStress]) -> Chaboche {
        let mut backs = [[0.0; 2]; MAX_BACK_STRESSES];
        for (slot, b) in backs.iter_mut().zip(back_stresses) {
            *slot = [b.modulus, b.recovery];
        }
        Chaboche { size: [yield_stress, saturation, rate], backs, count: back_stresses.len().min(MAX_BACK_STRESSES) }
    }

    /// How many back stresses it has.
    pub fn count(&self) -> usize {
        self.count
    }

    /// The radius of the surface at an equivalent plastic strain, and its slope.
    pub(crate) fn radius(&self, e: f64) -> (f64, f64) {
        let [start, more, rate] = self.size;
        let left = libm::exp(-rate * e);
        (start + more * (1.0 - left), more * rate * left)
    }

    fn at(&self, shear: f64, trial: &[f64; 6], backs: &Backs, before: f64, step: f64) -> Trial {
        let theta = self.backs.map(|[_, recovery]| 1.0 / (1.0 + recovery * step));
        let (mut xi, mut recovered) = (*trial, [0.0; 6]);
        let (mut secant, mut slope) = (3.0 * shear, 3.0 * shear);
        for ((t, [modulus, recovery]), back) in theta.iter().zip(&self.backs).zip(backs) {
            for k in 0..6 {
                xi[k] -= t * back[k];
                recovered[k] += recovery * t * t * back[k];
            }
            secant += modulus * t;
            slope += modulus * t * t;
        }
        let norm = norm2(&xi).sqrt();
        let normal = if norm > 0.0 { xi.map(|x| x / norm) } else { [0.0; 6] };
        let (yields, hardening) = self.radius(before + step);
        let root = (1.5f64).sqrt();
        Trial {
            theta,
            norm,
            normal,
            over: root * norm - secant * step - yields,
            yields,
            stiff: slope + hardening - root * contract(&normal, &recovered),
            recovered,
        }
    }

    /// The deviator from its elastic trial `trial` (tensor components), the back stresses and the equivalent
    /// plastic strain `before`.
    pub(crate) fn update(&self, shear: f64, trial: &[f64; 6], backs: &Backs, before: f64) -> Result<ChabocheReturn> {
        let lost = || Error::Degenerate("the plastic material point has no return: its strain or its history is out of range".into());
        let mut t = self.at(shear, trial, backs, before, 0.0);
        if !(t.over.is_finite() && t.stiff.is_finite()) {
            return Err(lost());
        }
        let identity = identity4();
        let projector = |a: usize, b: usize| identity[a][b] - if a < 3 && b < 3 { 1.0 / 3.0 } else { 0.0 };
        let g2 = 2.0 * shear;
        if t.over <= 0.0 {
            let tangent = std::array::from_fn(|a| std::array::from_fn(|b| g2 * projector(a, b)));
            return Ok(ChabocheReturn { stress: *trial, tangent, flow: None });
        }
        let reach = norm2(trial).sqrt() + backs.iter().map(|b| norm2(b).sqrt()).sum::<f64>();
        let (mut low, mut high) = (0.0, (1.5f64).sqrt() * reach / (3.0 * shear));
        let mut step = 0.0;
        for _ in 0..MAX_ITERATIONS {
            if t.over.abs() <= ON_SURFACE * t.yields || high - low <= f64::EPSILON * high {
                break;
            }
            if t.over > 0.0 {
                low = step;
            } else {
                high = step;
            }
            let next = step + t.over / t.stiff;
            step = if next > low && next < high { next } else { 0.5 * (low + high) };
            t = self.at(shear, trial, backs, before, step);
        }
        let n = t.normal;
        if !(t.norm > 0.0 && t.stiff > 0.0 && t.stiff.is_finite() && step.is_finite()) {
            return Err(Error::Degenerate(
                "the plastic material point has no tangent: its yield stress falls faster than −3G (a softening material localises)".into(),
            ));
        }
        let radial = (6.0f64).sqrt() * shear * step;
        let stress = std::array::from_fn(|k| trial[k] - radial * n[k]);
        let mut moved = *backs;
        for ((back, theta), [modulus, _]) in moved.iter_mut().zip(&t.theta).zip(&self.backs) {
            let shift = (2.0f64 / 3.0).sqrt() * modulus * step;
            for (b, n) in back.iter_mut().zip(&n) {
                *b = theta * (*b + shift * n);
            }
        }
        let c = radial / t.norm;
        let along = g2 * c - 6.0 * shear * shear / t.stiff;
        // Half of the last term's factor: with its transpose it is the symmetric part.
        let across = -0.5 * (6.0f64).sqrt() * shear * c / t.stiff;
        let in_line = contract(&n, &t.recovered);
        let off: [f64; 6] = std::array::from_fn(|k| t.recovered[k] - n[k] * in_line);
        let tangent = std::array::from_fn(|a| {
            std::array::from_fn(|b| g2 * (1.0 - c) * projector(a, b) + along * n[a] * n[b] + across * (off[a] * n[b] + n[a] * off[b]))
        });
        Ok(ChabocheReturn { stress, tangent, flow: Some((step, n, moved)) })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const G: f64 = 80_000.0;

    fn steel() -> Chaboche {
        Chaboche::new(200.0, 60.0, 8.0, &[BackStress { modulus: 60_000.0, recovery: 600.0 }, BackStress { modulus: 8000.0, recovery: 50.0 }])
    }

    /// The shear stress, equivalent plastic strain and back stresses (as uniaxial ones) at the turns of a
    /// strain cycle, by the closed form of each leg: α = νC/γ + (α₀ − νC/γ) e^(−γ Δε̄).
    fn cycle(turns: &[f64]) -> Vec<(f64, f64)> {
        let (mut total, mut plastic, mut back, mut last) = (0.0, 0.0, [0.0; 2], 0.0);
        let mut out = Vec::new();
        for &turn in turns {
            let way = if turn > last { 1.0 } else { -1.0 };
            last = turn;
            let root = 3f64.sqrt();
            let at = |d: f64| {
                let x: [f64; 2] = std::array::from_fn(|k| {
                    let (c, r) = ([60_000.0, 8000.0][k], [600.0, 50.0][k]);
                    way * c / r + (back[k] - way * c / r) * (-r * d).exp()
                });
                ((way * (200.0 + 60.0 * (1.0 - (-8.0 * (total + d)).exp())) + x[0] + x[1]) / root, x)
            };
            let (mut low, mut high) = (0.0, 0.1);
            for _ in 0..100 {
                let d = 0.5 * (low + high);
                if way * (G * (turn - plastic - way * root * d) - at(d).0) > 0.0 { low = d } else { high = d }
            }
            let (stress, x) = at(low);
            back = x;
            total += low;
            plastic += way * root * low;
            out.push((stress, total));
        }
        out
    }

    /// Sheared to and fro, it closes in on the closed form with the increment.
    #[test]
    fn a_shear_cycle_follows_its_closed_form() {
        let m = steel();
        let turns = [0.02, -0.02, 0.02];
        let want = cycle(&turns);
        for (legs, tolerance) in [(50, 3e-3), (400, 5e-4)] {
            let (mut plastic, mut backs, mut total, mut from) = (0.0, Backs::default(), 0.0, 0.0);
            for (turn, want) in turns.iter().zip(&want) {
                let mut stress = 0.0;
                for i in 1..=legs {
                    let strain = from + (turn - from) * f64::from(i) / f64::from(legs);
                    let r = m.update(G, &[0.0, 0.0, 0.0, G * (strain - plastic), 0.0, 0.0], &backs, total).unwrap();
                    stress = r.stress[3];
                    if let Some((step, n, moved)) = r.flow {
                        // Two tensor components of √(3/2) Δε̄ n.
                        plastic += 6f64.sqrt() * step * n[3];
                        total += step;
                        backs = moved;
                    }
                }
                from = *turn;
                assert!((stress / want.0 - 1.0).abs() < tolerance, "{legs}: {stress} vs {}", want.0);
                assert!((total / want.1 - 1.0).abs() < tolerance, "{legs}: {total} vs {}", want.1);
            }
        }
    }

    /// The stress ends on the surface, and the tangent is the symmetric part of the consistent one.
    #[test]
    fn it_returns_to_the_surface_with_its_tangent() {
        let m = steel();
        let backs: Backs = [[20.0, -15.0, -5.0, 8.0, 3.0, 0.0], [-10.0, 30.0, -20.0, 0.0, 5.0, 7.0], [0.0; 6]];
        let strain = [0.002, -0.001, 0.0005, 0.003, -0.001, 0.002];
        let at = |e: &[f64; 6]| {
            let mean = (e[0] + e[1] + e[2]) / 3.0;
            let trial = std::array::from_fn(|k| if k < 3 { 2.0 * G * (e[k] - mean) } else { G * e[k] });
            m.update(G, &trial, &backs, 0.01).unwrap()
        };
        let r = at(&strain);
        let (step, _, moved) = r.flow.unwrap();
        let xi: [f64; 6] = std::array::from_fn(|k| r.stress[k] - moved.iter().map(|b| b[k]).sum::<f64>());
        let radius = m.radius(0.01 + step).0;
        assert!(((1.5 * norm2(&xi)).sqrt() / radius - 1.0).abs() < 1e-9);
        let h = 1e-7;
        let slopes: Tangent = std::array::from_fn(|b| {
            let moved = |s: f64| {
                let mut e = strain;
                e[b] += s;
                at(&e).stress
            };
            let (up, down) = (moved(h), moved(-h));
            std::array::from_fn(|a| (up[a] - down[a]) / (2.0 * h))
        });
        for a in 0..6 {
            for b in 0..6 {
                let want = 0.5 * (slopes[a][b] + slopes[b][a]);
                assert!((r.tangent[a][b] - want).abs() < 1e-6 * G, "{a} {b}: {} vs {want}", r.tangent[a][b]);
            }
        }
    }

    #[test]
    fn hostile_states_do_not_panic() {
        let m = steel();
        for bad in [f64::NAN, f64::INFINITY, 1e200, 1e308] {
            let _ = m.update(G, &[bad, -bad, 0.0, bad, 0.0, 0.0], &Backs::default(), 0.0);
            let _ = m.update(G, &[1000.0, -1000.0, 0.0, 0.0, 0.0, 0.0], &[[bad; 6]; MAX_BACK_STRESSES], bad);
        }
    }
}
