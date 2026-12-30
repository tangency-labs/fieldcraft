//! Creep and viscoplasticity at a material point of implicit analysis at small strain: the stress
//! after a time increment, the accumulated creep strain and the consistent tangent.
//!
//! **The basic law** is Norton's power law (F. H. Norton, *The Creep of Steel at High Temperatures*,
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
//! **Laws that follow the temperature.** Both have the rate factor A′ = A e^(−Q/(R T)) at the
//! point's temperature T:
//!
//! - the hyperbolic sine law ε̇ = A′ sinh(q/σ₀)ⁿ of F. Garofalo (*An empirical relation defining
//!   the stress dependence of minimum creep rate in metals*, Trans. Metall. Soc. AIME 227 (1963)
//!   351–356), a power law at low stress and exponential at high stress;
//! - the viscoplasticity of L. Anand (*Constitutive equations for hot-working of metals*, Int. J.
//!   Plasticity 1 (1985) 213–231; S. B. Brown, K. H. Kim, L. Anand, *An internal variable
//!   constitutive model for hot working of metals*, Int. J. Plasticity 5 (1989) 95–130),
//!   ε̇ = A′ sinh(ξ q/s)^(1/m), whose deformation resistance s starts at s₀ and follows
//!   ds/dt = h₀ sign(B) |B|ᵃ ε̇, B = 1 − s/s*, towards the saturation value s* = ŝ (ε̇/A′)ⁿ of the
//!   present rate. The first law is the second with s = σ₀ fixed, ξ = 1 and m = 1/n.
//!
//! Backward Euler has two coupled equations, the law inverted for the stress and the resistance:
//!
//! ```text
//! q* − 3G Δ = (s/ξ) z,   Δ = Δt A′ sinh(z)^(1/m)
//! s = sₙ + Δ h₀ sign(B) |B|ᵃ,   s* = ŝ sinh(z)^(n/m)
//! ```
//!
//! For a given z the second has one root, between sₙ and s*, to which Newton's method from sₙ
//! runs monotonically (its left side less its right is increasing and, on that interval, concave
//! or convex towards sₙ). The first is solved for z by Newton's method kept between 0, where the
//! left side is larger, and the z at which 3G Δ = q*, where it is smaller. Differentiating the
//! second at fixed Δt gives s′ = ds/dΔ = (h₀ sign(B) |B|ᵃ + n H s/s*)/(1 + Δ H/s*) with
//! H = h₀ a |B|ᵃ⁻¹, and the slope of the tangent is dq/dΔ = s′ z/ξ + (s/ξ) m tanh(z)/Δ.
//!
//! **The integration error** of an increment is estimated by the difference between the backward
//! and the trapezoidal rule, ½ Δt |ε̇ₙ₊₁ − ε̇ₙ|, the leading term of backward Euler's local
//! truncation error (E. Hairer, G. Wanner, *Solving Ordinary Differential Equations II*, 2nd
//! ed., Springer 1996, §IV.8): [`Creep::error`].
//!
//! **History** per integration point ([`HISTORY`] values): 0–5 the creep strain (engineering
//! shears), 6 the equivalent creep strain, 7 its rate at the end of the increment, 8 the change of
//! Anand's deformation resistance, s − s₀ (0 in the other laws).

use fieldcraft_model::{Creep as Law, Elastic};

use crate::constitutive::Response;
use crate::elastoplastic::{trial_deviator, value};
use crate::plasticity::{J2, Return, norm2};
use crate::{Error, Result};

/// History values per integration point.
pub const HISTORY: usize = 9;

/// Where the equivalent creep strain is in a point's history.
pub const CREEP_STRAIN: usize = 6;

/// Where the equivalent creep strain rate is in a point's history.
pub const RATE: usize = 7;

/// Where the change of the deformation resistance is in a point's history.
pub const RESISTANCE: usize = 8;

/// Most Newton iterations of the scalar return.
pub const MAX_ITERATIONS: u32 = 100;

/// Most Newton iterations of the deformation resistance.
const MAX_RESISTANCE_ITERATIONS: u32 = 200;

/// An elastic material that creeps.
#[derive(Debug, Clone, PartialEq)]
pub struct Creep {
    /// The isotropic elasticity (no yield).
    pub elastic: J2,
    rule: Rule,
}

/// The equivalent creep strain rate against the von Mises stress.
#[derive(Debug, Clone, PartialEq)]
enum Rule {
    Norton(Norton),
    Activated(Activated),
}

/// ε̇₀ (q/σ₀)ⁿ.
#[derive(Debug, Clone, PartialEq)]
struct Norton {
    reference_stress: f64,
    reference_rate: f64,
    exponent: f64,
}

/// A e^(−Q/(R T)) sinh(ξ q/s)^(1/m).
#[derive(Debug, Clone, PartialEq)]
struct Activated {
    /// A.
    rate: f64,
    /// Q/R.
    activation: f64,
    /// ξ.
    multiplier: f64,
    /// m.
    sensitivity: f64,
    /// s at the start.
    resistance: f64,
    /// How s changes (`None`: it does not).
    hardening: Option<Hardening>,
    /// The temperature where the step gives none.
    temperature: f64,
}

/// ds = h₀ sign(1 − s/s*) |1 − s/s*|ᵃ dε, s* = ŝ (ε̇/A′)ⁿ.
#[derive(Debug, Clone, PartialEq)]
struct Hardening {
    /// h₀.
    modulus: f64,
    /// ŝ.
    saturation: f64,
    /// n.
    rate_exponent: f64,
    /// a.
    exponent: f64,
}

/// What a point did over an increment.
#[derive(Debug, Clone, Copy)]
struct Flow {
    /// Δ, the increment of the equivalent creep strain.
    strain: f64,
    /// The von Mises stress q it leaves.
    stress: f64,
    /// The slope dq/dΔ.
    slope: f64,
    /// The change of the deformation resistance over the increment.
    hardened: f64,
}

impl Norton {
    fn rate(&self, q: f64) -> f64 {
        if self.reference_rate > 0.0 && q > 0.0 { self.reference_rate * libm::pow(q / self.reference_stress, self.exponent) } else { 0.0 }
    }

    /// The flow over `dt` from the trial von Mises stress `trial` with 3G = `g3`; `None` when
    /// nothing creeps.
    fn increment(&self, g3: f64, trial: f64, dt: f64) -> Result<Option<Flow>> {
        let k = g3 * dt * self.reference_rate / self.reference_stress;
        let end = trial / self.reference_stress;
        if !(k.is_finite() && end.is_finite()) {
            return Err(not_finite());
        }
        if !(k > 0.0 && end > 0.0) {
            return Ok(None);
        }
        let n = self.exponent;
        let flow = |x: f64| {
            let strain = (end - x) * self.reference_stress / g3;
            let stress = x * self.reference_stress;
            Flow { strain, stress, slope: stress / (n * strain), hardened: 0.0 }
        };
        let mut x = end.min(libm::pow(end / k, 1.0 / n));
        for _ in 0..MAX_ITERATIONS {
            let creep = k * libm::pow(x, n);
            let f = x + creep - end;
            // The iterates come down to the root from above: at or below it is round-off.
            if f <= 0.0 {
                return Ok(Some(flow(x)));
            }
            let step = f / (1.0 + n * creep / x);
            x -= step;
            if step <= 4.0 * f64::EPSILON * x {
                return Ok(Some(flow(x)));
            }
        }
        Err(Error::Degenerate("the creep strain increment of a material point did not converge".into()))
    }
}

impl Activated {
    /// A′ = A e^(−Q/(R T)).
    fn factor(&self, temperature: Option<f64>) -> Result<f64> {
        let t = temperature.unwrap_or(self.temperature);
        if !(t > 0.0 && t.is_finite()) {
            return Err(Error::Invalid(format!("creep at the absolute temperature {t}, which is not positive")));
        }
        Ok(self.rate * libm::exp(-self.activation / t))
    }

    /// The rate at von Mises stress `q` and deformation resistance `s`.
    fn rate(&self, q: f64, s: f64, temperature: Option<f64>) -> Result<f64> {
        let factor = self.factor(temperature)?;
        if !(factor > 0.0 && q > 0.0) {
            return Ok(0.0);
        }
        Ok(factor * libm::pow(libm::sinh(self.multiplier * q / s), 1.0 / self.sensitivity))
    }

    /// The flow over `dt` from the trial von Mises stress `trial` and the deformation resistance
    /// `start`, with 3G = `g3`; `None` when nothing creeps.
    fn increment(&self, g3: f64, trial: f64, dt: f64, start: f64, temperature: Option<f64>) -> Result<Option<Flow>> {
        let scale = dt * self.factor(temperature)?;
        if !(scale.is_finite() && trial.is_finite() && start.is_finite() && start > 0.0) {
            return Err(not_finite());
        }
        if !(scale > 0.0 && trial > 0.0) {
            return Ok(None);
        }
        let (m, xi) = (self.sensitivity, self.multiplier);
        // Where the flow alone would take the whole trial stress.
        let whole = libm::pow(trial / (g3 * scale), m);
        if !whole.is_finite() {
            // The rate factor is so small that no representable creep strain comes of it.
            return Ok(None);
        }
        let (mut low, mut high) = (0.0, libm::asinh(whole));
        let mut z = high.min(xi * trial / start);
        for _ in 0..MAX_ITERATIONS {
            let x = libm::sinh(z);
            let strain = scale * libm::pow(x, 1.0 / m);
            let (s, change) = self.resistance_after(start, strain, x)?;
            let f = trial - g3 * strain - s * z / xi;
            // dΔ/dz, and minus df/dz.
            let rise = strain / (m * libm::tanh(z));
            let step = f / (g3 * rise + (change * rise * z + s) / xi);
            if !step.is_finite() {
                return Err(not_finite());
            }
            if f > 0.0 {
                low = z;
            } else {
                high = z;
            }
            let close = 16.0 * f64::EPSILON * z;
            if step.abs() <= close || high - low <= close {
                return Ok(Some(Flow { strain, stress: s * z / xi, slope: (change * z + s / rise) / xi, hardened: s - start }));
            }
            let next = z + step;
            z = if next > low && next < high { next } else { 0.5 * (low + high) };
        }
        Err(Error::Degenerate("the creep strain increment of a material point did not converge".into()))
    }

    /// The deformation resistance after the creep strain `strain` from `start` at the rate
    /// A′ x^(1/m), and its derivative by the strain when the rate follows the strain.
    fn resistance_after(&self, start: f64, strain: f64, x: f64) -> Result<(f64, f64)> {
        let Some(h) = &self.hardening else { return Ok((start, 0.0)) };
        let saturation = h.saturation * libm::pow(x, h.rate_exponent / self.sensitivity);
        // Below the smallest number: no strain to change the resistance.
        if !(strain > 0.0 && saturation > 0.0) {
            return Ok((start, 0.0));
        }
        let weight = strain * h.modulus;
        let mut s = start;
        for _ in 0..MAX_RESISTANCE_ITERATIONS {
            let b = 1.0 - s / saturation;
            let power = libm::pow(b.abs(), h.exponent - 1.0);
            let next = s - (s - start - weight * b * power) / (1.0 + weight * h.exponent * power / saturation);
            if !next.is_finite() {
                return Err(not_finite());
            }
            let moved = (next - s).abs();
            s = next;
            if moved <= 4.0 * f64::EPSILON * s {
                let b = 1.0 - s / saturation;
                let power = libm::pow(b.abs(), h.exponent - 1.0);
                let steep = h.modulus * h.exponent * power;
                let change = (h.modulus * b * power + h.rate_exponent * steep * s / saturation) / (1.0 + strain * steep / saturation);
                return Ok((s, change));
            }
        }
        Err(Error::Degenerate("the deformation resistance of a creeping material point did not converge".into()))
    }
}

fn not_finite() -> Error {
    Error::Degenerate("the creep of a material point over the increment is not finite".into())
}

impl Creep {
    pub fn from_model(elastic: &Elastic, law: &Law) -> Result<Creep> {
        law.validate().map_err(|e| Error::Invalid(e.to_string()))?;
        let rule = match *law {
            Law::Norton { reference_stress, reference_rate, exponent } => Rule::Norton(Norton { reference_stress, reference_rate, exponent }),
            Law::HyperbolicSine { reference_stress, rate, exponent, activation_temperature, temperature } => Rule::Activated(Activated {
                rate,
                activation: activation_temperature,
                multiplier: 1.0,
                sensitivity: 1.0 / exponent,
                resistance: reference_stress,
                hardening: None,
                temperature,
            }),
            Law::Anand {
                initial_resistance,
                rate,
                activation_temperature,
                stress_multiplier,
                rate_sensitivity,
                hardening_modulus,
                saturation_resistance,
                saturation_exponent,
                hardening_exponent,
                temperature,
            } => Rule::Activated(Activated {
                rate,
                activation: activation_temperature,
                multiplier: stress_multiplier,
                sensitivity: rate_sensitivity,
                resistance: initial_resistance,
                hardening: Some(Hardening {
                    modulus: hardening_modulus,
                    saturation: saturation_resistance,
                    rate_exponent: saturation_exponent,
                    exponent: hardening_exponent,
                }),
                temperature,
            }),
        };
        Ok(Creep { elastic: J2::from_model(elastic, None, None)?, rule })
    }

    /// The temperature the law takes where a step gives none, when its rate depends on it.
    pub fn temperature(&self) -> Option<f64> {
        match &self.rule {
            Rule::Activated(a) if a.activation > 0.0 => Some(a.temperature),
            _ => None,
        }
    }

    /// The equivalent creep strain rate at von Mises stress `q` and `temperature` (`None`: the
    /// law's own) of a point with the history `history`.
    pub fn rate(&self, q: f64, temperature: Option<f64>, history: &[f64]) -> Result<f64> {
        match &self.rule {
            Rule::Norton(n) => Ok(n.rate(q)),
            Rule::Activated(a) => a.rate(q, a.resistance + value(history, RESISTANCE), temperature),
        }
    }

    fn increment(&self, trial: f64, dt: f64, temperature: Option<f64>, committed: &[f64]) -> Result<Option<Flow>> {
        let g3 = 3.0 * self.elastic.shear;
        match &self.rule {
            Rule::Norton(n) => n.increment(g3, trial, dt),
            Rule::Activated(a) => a.increment(g3, trial, dt, a.resistance + value(committed, RESISTANCE), temperature),
        }
    }

    /// The stress and the consistent tangent at total (mechanical) strain `strain` (engineering
    /// shears) after a time increment `dt`, from the history `committed` (written, updated, to
    /// `updated`); with `bulk` false only the deviatoric part (what a mixed element takes). With
    /// `dt` = 0 the response is elastic and the creep strain stays. `temperature` is the point's
    /// (`None`: the law's own).
    pub fn small(
        &self,
        dt: f64,
        strain: &[f64; 6],
        temperature: Option<f64>,
        committed: &[f64],
        updated: &mut [f64],
        bulk: bool,
    ) -> Result<Response> {
        let elastic: [f64; 6] = std::array::from_fn(|k| strain[k] - value(committed, k));
        let mut stress = trial_deviator(&self.elastic, &elastic);
        let norm = norm2(&stress).sqrt();
        let trial = (1.5f64).sqrt() * norm;
        let (mut q, mut ret) = (trial, None);
        if let Some(Flow { strain: de, stress: left, slope, hardened }) = self.increment(trial, dt, temperature, committed)?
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
            if let Some(slot) = updated.get_mut(RESISTANCE) {
                *slot = value(committed, RESISTANCE) + hardened;
            }
            // A slope past the largest number is a point that hardly creeps: the elastic tangent.
            ret = slope.is_finite().then_some(Return { plastic_strain: de, trial, normal, kinematic: 0.0, slope });
        }
        let rate = self.rate(q, temperature, updated)?;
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
                stress = m.small(dt, &strain, None, &history, &mut updated, true).unwrap().stress[3];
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
            m.small(5.0, &[1e-3, 0.0, 0.0, -1e-3, 0.0, 0.0], None, &[0.0; HISTORY], &mut prior, true).unwrap();
            for committed in [&[0.0; HISTORY][..], &prior[..]] {
                let dt = 10.0;
                let mut updated = committed.to_vec();
                let r = m.small(dt, &strain, None, committed, &mut updated, true).unwrap();
                let q = crate::material::von_mises(&r.stress);
                let de = updated[CREEP_STRAIN] - committed[CREEP_STRAIN];
                let rate = m.rate(q, None, &updated).unwrap();
                assert!((de - dt * rate).abs() < 1e-9 * de, "n = {n}: {de} vs {}", dt * rate);
                assert!((updated[0] + updated[1] + updated[2]).abs() < 1e-15, "creep keeps the volume");
                let h = 1e-8;
                for b in 0..6 {
                    let at = |s: f64| {
                        let mut e = strain;
                        e[b] += s;
                        m.small(dt, &e, None, committed, &mut committed.to_vec(), true).unwrap().stress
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
        creep(1e-5, 2.0).small(10.0, &strain, None, &[0.0; HISTORY], &mut committed, true).unwrap();
        for (m, dt) in [(creep(1e-5, 2.0), 0.0), (creep(0.0, 2.0), 10.0)] {
            let mut updated = committed.clone();
            let r = m.small(dt, &strain, None, &committed, &mut updated, true).unwrap();
            assert_eq!(updated[..RATE], committed[..RATE]);
            assert_eq!(Some(r.tangent), m.elastic.tangent(None, true));
        }
    }

    #[test]
    fn extreme_creep_is_an_error_or_finite() {
        let strain = [1e-3, 0.0, 0.0, 0.0, 0.0, 0.0];
        for (rate, n, dt) in [(1e300, 1.0, 1e300), (1.0, 100.0, 1e10), (1e-300, 100.0, 1e-300), (1e20, 3.0, 1e20)] {
            let mut u = vec![0.0; HISTORY];
            if let Ok(r) = creep(rate, n).small(dt, &strain, None, &[0.0; HISTORY], &mut u, true) {
                assert!(r.stress.iter().chain(r.tangent.iter().flatten()).chain(&u).all(|v| v.is_finite()), "{rate} {n} {dt}: {r:?} {u:?}");
            }
        }
    }

    /// Constants of the size of a soft solder's (stresses in MPa).
    fn anand() -> Law {
        Law::Anand {
            initial_resistance: 12.0,
            rate: 4.0e6,
            activation_temperature: 9400.0,
            stress_multiplier: 1.5,
            rate_sensitivity: 0.3,
            hardening_modulus: 1400.0,
            saturation_resistance: 14.0,
            saturation_exponent: 0.07,
            hardening_exponent: 1.3,
            temperature: 298.0,
        }
    }

    fn sine() -> Law {
        Law::HyperbolicSine { reference_stress: 20.0, rate: 1.0e6, exponent: 4.0, activation_temperature: 9000.0, temperature: 298.0 }
    }

    fn solder(law: Law) -> Creep {
        Creep::from_model(&Elastic::Isotropic { young: 30_000.0, poisson: 0.35 }, &law).unwrap()
    }

    /// Shear at a constant rate to 50 %: the elastic strain stops growing, so the creep rate is
    /// the applied equivalent rate γ̇/√3 = r and the stress that of the saturated resistance,
    /// q = (ŝ/ξ) y^n asinh(y^m) with y = r e^(Q/(R T))/A. Backward Euler has no error in a
    /// steady state; the resistance is within 0.2 % of saturation (1.1 % at 233 K and 0.1 1/s).
    #[test]
    fn anand_saturates_at_its_closed_form() {
        let m = solder(anand());
        for (temperature, rate, tolerance) in
            [(298.0f64, 1e-5f64, 2e-3), (298.0, 1e-3, 2e-3), (398.0, 1e-5, 2e-3), (398.0, 1e-1, 2e-3), (233.0, 1e-1, 2e-2)]
        {
            let (steps, total) = (200u32, 0.5f64);
            let dt = total / rate / f64::from(steps);
            let mut history = vec![0.0; HISTORY];
            let mut q = 0.0;
            for k in 1..=steps {
                let gamma = 3f64.sqrt() * total * f64::from(k) / f64::from(steps);
                let mut updated = history.clone();
                let r = m.small(dt, &[0.0, 0.0, 0.0, gamma, 0.0, 0.0], Some(temperature), &history, &mut updated, true).unwrap();
                q = 3f64.sqrt() * r.stress[3];
                history = updated;
            }
            let y = rate * (9400.0 / temperature).exp() / 4.0e6;
            let exact = 14.0 / 1.5 * y.powf(0.07) * y.powf(0.3).asinh();
            assert!((q - exact).abs() < tolerance * exact, "{temperature} K, {rate} 1/s: {q} vs {exact}");
            assert!((history[RATE] - rate).abs() < 1e-2 * rate, "{}", history[RATE]);
            let saturated = 14.0 * y.powf(0.07) - 12.0;
            assert!((history[RESISTANCE] - saturated).abs() < tolerance * exact.max(14.0), "{} vs {saturated}", history[RESISTANCE]);
        }
    }

    /// Hardening, recovering (the resistance far above its saturation) and at several
    /// temperatures: the increment satisfies both discrete equations, and its tangent is the
    /// derivative of the stress.
    #[test]
    fn the_laws_with_a_temperature_satisfy_their_equations_and_tangents() {
        for (law, prior) in [(anand(), 0.0), (anand(), 28.0), (sine(), 0.0)] {
            let m = solder(law);
            let mut committed = vec![0.0; HISTORY];
            committed[RESISTANCE] = prior;
            for (temperature, dt, size) in [(None, 1.0, 1.0f64), (Some(350.0), 1.0, 1.0), (Some(400.0), 10.0, 1.0), (Some(350.0), 100.0, 0.01)] {
                let strain = [3e-3, -1e-3, 5e-4, 2e-3, -1e-3, 7e-4].map(|e: f64| e * size);
                let mut updated = committed.clone();
                let r = m.small(dt, &strain, temperature, &committed, &mut updated, true).unwrap();
                let (q, de) = (crate::material::von_mises(&r.stress), updated[CREEP_STRAIN]);
                let rate = m.rate(q, temperature, &updated).unwrap();
                assert!(de > 0.0 && (de - dt * rate).abs() < 1e-7 * de, "{law:?} at {temperature:?}: {de} vs {}", dt * rate);
                if let Law::Anand { .. } = law {
                    let y = de / dt * (9400.0 / temperature.unwrap_or(298.0)).exp() / 4.0e6;
                    let b: f64 = 1.0 - (12.0 + updated[RESISTANCE]) / (14.0 * y.powf(0.07));
                    let change = de * 1400.0 * b.signum() * b.abs().powf(1.3);
                    assert!((updated[RESISTANCE] - prior - change).abs() < 1e-8, "{} vs {change}", updated[RESISTANCE] - prior);
                    // Only the strained point without a prior resistance hardens.
                    assert_eq!(change > 0.0, prior == 0.0 && size == 1.0, "{temperature:?}: {change}");
                } else {
                    assert_eq!(updated[RESISTANCE], 0.0);
                }
                let h = 1e-8 * size;
                for b in 0..6 {
                    let at = |s: f64| {
                        let mut e = strain;
                        e[b] += s;
                        m.small(dt, &e, temperature, &committed, &mut committed.clone(), true).unwrap().stress
                    };
                    let (p, minus) = (at(h), at(-h));
                    for a in 0..6 {
                        let numeric = (p[a] - minus[a]) / (2.0 * h);
                        assert!((numeric - r.tangent[a][b]).abs() < 1e-4 * 30_000.0, "{law:?}, {a} {b}: {numeric} vs {}", r.tangent[a][b]);
                    }
                }
            }
        }
    }

    #[test]
    fn hostile_laws_with_a_temperature_are_an_error_or_finite() {
        let mut laws = Vec::new();
        for rate in [0.0, 1e-300, 1.0, 1e300] {
            for resistance in [1e-300, 1.0, 1e300] {
                for (activation_temperature, temperature) in [(0.0, 1.0), (1e6, 1.0), (1e4, 1e-300), (1e300, 1e300)] {
                    for (m, a) in [(0.01, 1.0), (1.0, 10.0), (0.3, 1.3)] {
                        laws.push(Law::Anand {
                            initial_resistance: resistance,
                            rate,
                            activation_temperature,
                            stress_multiplier: 1.0,
                            rate_sensitivity: m,
                            hardening_modulus: 1e6,
                            saturation_resistance: 10.0,
                            saturation_exponent: 0.05,
                            hardening_exponent: a,
                            temperature,
                        });
                        let exponent = 1.0 / m;
                        laws.push(Law::HyperbolicSine { reference_stress: resistance, rate, exponent, activation_temperature, temperature });
                    }
                }
            }
        }
        for law in laws {
            for (dt, temperature) in [(0.0, None), (1.0, None), (1e300, Some(300.0)), (1.0, Some(-1.0)), (1.0, Some(f64::NAN))] {
                let mut u = vec![0.0; HISTORY];
                if let Ok(r) = solder(law).small(dt, &[1e-3, 0.0, 0.0, 0.0, 0.0, 0.0], temperature, &[0.0; HISTORY], &mut u, true) {
                    assert!(r.stress.iter().chain(r.tangent.iter().flatten()).chain(&u).all(|v| v.is_finite()), "{law:?} {dt}: {r:?} {u:?}");
                }
            }
        }
    }
}
