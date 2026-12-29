//! Secondary (steady) creep at a material point of implicit analysis at small strain: the stress
//! after a time increment, the accumulated creep strain and the consistent tangent.
//!
//! **The law** is Norton's power law (F. H. Norton, *The Creep of Steel at High Temperatures*,
//! McGraw-Hill 1929) with the flow rule of von Mises (F. K. G. Odqvist, *Mathematical Theory of
//! Creep and Creep Rupture*, Oxford 1966): the equivalent creep strain rate is
//! ε̇ = ε̇₀ (q/σ₀)ⁿ, q the von Mises stress, and the creep strain rate tensor (3/2) ε̇ s/q, s the
//! deviatoric stress. In uniaxial stress that is ε̇ = A σⁿ with A = ε̇₀/σ₀ⁿ. Creep keeps the
//! volume, so the pressure stays elastic.
//!
//! **Integration** is backward Euler (J. C. Simo, T. J. R. Hughes, *Computational Inelasticity*,
//! Springer 1998, §2.7 and §3.6: the viscoplastic return map, here with no yield stress): the
//! strain splits as ε = εₑ + ε_c, the trial deviator is s* = 2G dev(ε − ε_c,ₙ) with von Mises
//! stress q*, the flow keeps its direction, and the increment of the equivalent creep strain Δ
//! solves q* − 3G Δ = q with Δ = Δt ε̇₀ (q/σ₀)ⁿ. In x = q/σ₀ this is x + k xⁿ = x* with
//! k = 3G Δt ε̇₀/σ₀: for n ≥ 1 the left side is increasing and convex, so Newton's method from
//! an upper bound of the root (the smaller of x* and (x*/k)^(1/n)) descends to it without a
//! safeguard. The method is first-order accurate and unconditionally stable.
//!
//! **The consistent tangent** is that of the radial return ([`J2::tangent`]) with the slope
//! dq/dΔ = q/(n Δ) of the inverted law in place of the hardening modulus.
//!
//! **The integration error** of an increment is estimated by the difference between the backward
//! and the trapezoidal rule, ½ Δt |ε̇ₙ₊₁ − ε̇ₙ|, the leading term of backward Euler's local
//! truncation error (E. Hairer, G. Wanner, *Solving Ordinary Differential Equations II*, 2nd
//! ed., Springer 1996, §IV.8): [`Creep::error`].
//!
//! **History** per integration point ([`HISTORY`] values): 0–5 the creep strain (engineering
//! shears), 6 the equivalent creep strain, 7 its rate at the end of the increment.

use fieldcraft_model::{Creep as Law, Elastic};

use crate::constitutive::Response;
use crate::elastoplastic::{trial_deviator, value};
use crate::plasticity::{J2, Return, norm2};
use crate::{Error, Result};

/// History values per integration point.
pub const HISTORY: usize = 8;

/// Where the equivalent creep strain is in a point's history.
pub const CREEP_STRAIN: usize = 6;

/// Where the equivalent creep strain rate is in a point's history.
pub const RATE: usize = 7;

/// Most Newton iterations of the scalar return.
pub const MAX_ITERATIONS: u32 = 100;

/// An elastic material that creeps by Norton's law.
#[derive(Debug, Clone, PartialEq)]
pub struct Creep {
    /// The isotropic elasticity (no yield).
    pub elastic: J2,
    reference_stress: f64,
    reference_rate: f64,
    exponent: f64,
}

impl Creep {
    pub fn from_model(elastic: &Elastic, law: &Law) -> Result<Creep> {
        let Law::Norton { reference_stress, reference_rate, exponent } = *law;
        law.validate().map_err(|e| Error::Invalid(e.to_string()))?;
        Ok(Creep { elastic: J2::from_model(elastic, None, None)?, reference_stress, reference_rate, exponent })
    }

    /// The equivalent creep strain rate at von Mises stress `q`.
    pub fn rate(&self, q: f64) -> f64 {
        if self.reference_rate > 0.0 && q > 0.0 { self.reference_rate * libm::pow(q / self.reference_stress, self.exponent) } else { 0.0 }
    }

    /// The equivalent creep strain increment over `dt` from the trial von Mises stress `trial`,
    /// and the von Mises stress it leaves; `None` when nothing creeps.
    fn increment(&self, trial: f64, dt: f64) -> Result<Option<(f64, f64)>> {
        let g3 = 3.0 * self.elastic.shear;
        let k = g3 * dt * self.reference_rate / self.reference_stress;
        let end = trial / self.reference_stress;
        if !(k.is_finite() && end.is_finite()) {
            return Err(Error::Degenerate("the creep of a material point over the increment is not finite".into()));
        }
        if !(k > 0.0 && end > 0.0) {
            return Ok(None);
        }
        let n = self.exponent;
        let mut x = end.min(libm::pow(end / k, 1.0 / n));
        for _ in 0..MAX_ITERATIONS {
            let flow = k * libm::pow(x, n);
            let f = x + flow - end;
            // The iterates come down to the root from above: at or below it is round-off.
            if f <= 0.0 {
                return Ok(Some(((end - x) * self.reference_stress / g3, x * self.reference_stress)));
            }
            let step = f / (1.0 + n * flow / x);
            x -= step;
            if step <= 4.0 * f64::EPSILON * x {
                return Ok(Some(((end - x) * self.reference_stress / g3, x * self.reference_stress)));
            }
        }
        Err(Error::Degenerate("the creep strain increment of a material point did not converge".into()))
    }

    /// The stress and the consistent tangent at total (mechanical) strain `strain` (engineering
    /// shears) after a time increment `dt`, from the history `committed` (written, updated, to
    /// `updated`); with `bulk` false only the deviatoric part (what a mixed element takes). With
    /// `dt` = 0 the response is elastic and the creep strain stays.
    pub fn small(&self, dt: f64, strain: &[f64; 6], committed: &[f64], updated: &mut [f64], bulk: bool) -> Result<Response> {
        let elastic: [f64; 6] = std::array::from_fn(|k| strain[k] - value(committed, k));
        let mut stress = trial_deviator(&self.elastic, &elastic);
        let norm = norm2(&stress).sqrt();
        let trial = (1.5f64).sqrt() * norm;
        let (mut q, mut ret) = (trial, None);
        if let Some((de, left)) = self.increment(trial, dt)?
            && de > 0.0
        {
            q = left;
            let normal = stress.map(|s| s / norm);
            let dg = (1.5f64).sqrt() * de;
            for (s, n) in stress.iter_mut().zip(&normal) {
                *s -= 2.0 * self.elastic.shear * dg * n;
            }
            for (k, slot) in updated.iter_mut().take(6).enumerate() {
                *slot = value(committed, k) + dg * normal[k] * if k < 3 { 1.0 } else { 2.0 };
            }
            if let Some(slot) = updated.get_mut(CREEP_STRAIN) {
                *slot = value(committed, CREEP_STRAIN) + de;
            }
            // A slope past the largest number is a point that hardly creeps: the elastic tangent.
            let slope = q / (self.exponent * de);
            ret = slope.is_finite().then_some(Return { plastic_strain: de, trial, normal, kinematic: 0.0, slope });
        }
        let rate = self.rate(q);
        if !rate.is_finite() {
            return Err(Error::Degenerate("the creep strain rate of a material point is not finite".into()));
        }
        if let Some(slot) = updated.get_mut(RATE) {
            *slot = rate;
        }
        if bulk {
            let p = self.elastic.bulk * (elastic[0] + elastic[1] + elastic[2]);
            for s in stress.iter_mut().take(3) {
                *s += p;
            }
        }
        let tangent =
            self.elastic.tangent(ret.as_ref(), bulk).ok_or_else(|| Error::Degenerate("the creeping material point has no tangent".into()))?;
        Ok(Response { stress, tangent })
    }

    /// The estimated integration error of the equivalent creep strain over an increment `dt` that
    /// took a point's history from `committed` to `updated`: ½ Δt |ε̇ₙ₊₁ − ε̇ₙ|.
    pub fn error(dt: f64, committed: &[f64], updated: &[f64]) -> f64 {
        0.5 * dt * (value(updated, RATE) - value(committed, RATE)).abs()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const E: f64 = 100_000.0;
    const NU: f64 = 0.3;

    fn creep(rate: f64, exponent: f64) -> Creep {
        let law = Law::Norton { reference_stress: 100.0, reference_rate: rate, exponent };
        Creep::from_model(&Elastic::Isotropic { young: E, poisson: NU }, &law).unwrap()
    }

    /// Pure shear held at γ: q = √3 G (γ − √3 ε_c), so with n = 1 the stress relaxes as
    /// exp(−3G ε̇₀ t/σ₀), and one backward Euler increment divides it by 1 + 3G ε̇₀ Δt/σ₀.
    #[test]
    fn held_shear_relaxes_by_backward_euler() {
        let m = creep(1e-5, 1.0);
        let g = E / (2.0 * (1.0 + NU));
        let strain = [0.0, 0.0, 0.0, 1e-3, 0.0, 0.0];
        let k = 3.0 * g * 1e-5 / 100.0;
        let mut errors = Vec::new();
        for steps in [10u32, 20, 40] {
            let dt = 100.0 / f64::from(steps);
            let mut history = vec![0.0; HISTORY];
            let mut stress = 0.0;
            for _ in 0..steps {
                let mut updated = history.clone();
                stress = m.small(dt, &strain, &history, &mut updated, true).unwrap().stress[3];
                history = updated;
            }
            let backward = g * 1e-3 / (1.0 + k * dt).powi(steps as i32);
            assert!((stress - backward).abs() < 1e-12 * g * 1e-3, "{stress} vs {backward}");
            errors.push((stress - g * 1e-3 * (-k * 100.0).exp()).abs());
        }
        // First order: halving the increment halves the error.
        for w in errors.windows(2) {
            assert!((1.8..2.2).contains(&(w[0] / w[1])), "{errors:?}");
        }
    }

    #[test]
    fn the_return_satisfies_the_law_and_its_tangent_is_consistent() {
        let strain = [3e-3, -1e-3, 5e-4, 2e-3, -1e-3, 7e-4];
        for (rate, n) in [(1e-5, 1.0), (1e-6, 3.0), (1e-6, 8.0), (1e-2, 5.0)] {
            let m = creep(rate, n);
            let mut prior = vec![0.0; HISTORY];
            m.small(5.0, &[1e-3, 0.0, 0.0, -1e-3, 0.0, 0.0], &[0.0; HISTORY], &mut prior, true).unwrap();
            for committed in [&[0.0; HISTORY][..], &prior[..]] {
                let dt = 10.0;
                let mut updated = committed.to_vec();
                let r = m.small(dt, &strain, committed, &mut updated, true).unwrap();
                let q = crate::material::von_mises(&r.stress);
                let de = updated[CREEP_STRAIN] - committed[CREEP_STRAIN];
                assert!((de - dt * m.rate(q)).abs() < 1e-9 * de, "n = {n}: {de} vs {}", dt * m.rate(q));
                assert!((updated[0] + updated[1] + updated[2]).abs() < 1e-15, "creep keeps the volume");
                let h = 1e-8;
                for b in 0..6 {
                    let at = |s: f64| {
                        let mut e = strain;
                        e[b] += s;
                        m.small(dt, &e, committed, &mut committed.to_vec(), true).unwrap().stress
                    };
                    let (p, minus) = (at(h), at(-h));
                    for a in 0..6 {
                        let numeric = (p[a] - minus[a]) / (2.0 * h);
                        assert!((numeric - r.tangent[a][b]).abs() < 1e-5 * E, "n = {n}, {a} {b}: {numeric} vs {}", r.tangent[a][b]);
                    }
                }
            }
        }
    }

    /// No time or no rate: the elastic response, the creep strain as it was.
    #[test]
    fn without_time_or_rate_the_point_is_elastic() {
        let strain = [1e-3, 0.0, 0.0, 5e-4, 0.0, 0.0];
        let mut committed = vec![0.0; HISTORY];
        creep(1e-5, 2.0).small(10.0, &strain, &[0.0; HISTORY], &mut committed, true).unwrap();
        for (m, dt) in [(creep(1e-5, 2.0), 0.0), (creep(0.0, 2.0), 10.0)] {
            let mut updated = committed.clone();
            let r = m.small(dt, &strain, &committed, &mut updated, true).unwrap();
            assert_eq!(updated[..RATE], committed[..RATE]);
            assert_eq!(Some(r.tangent), m.elastic.tangent(None, true));
        }
    }

    #[test]
    fn extreme_creep_is_an_error_or_finite() {
        let strain = [1e-3, 0.0, 0.0, 0.0, 0.0, 0.0];
        for (rate, n, dt) in [(1e300, 1.0, 1e300), (1.0, 100.0, 1e10), (1e-300, 100.0, 1e-300), (1e20, 3.0, 1e20)] {
            let mut u = vec![0.0; HISTORY];
            if let Ok(r) = creep(rate, n).small(dt, &strain, &[0.0; HISTORY], &mut u, true) {
                assert!(r.stress.iter().chain(r.tangent.iter().flatten()).chain(&u).all(|v| v.is_finite()), "{rate} {n} {dt}: {r:?} {u:?}");
            }
        }
    }
}
