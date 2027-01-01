//! Gurson's porous metal: ductile metal whose pores grow as it is pulled, until they take its strength.
//!
//! With q von Mises's stress and p the mean one (tension positive), σ_M the yield stress of the metal between the pores and
//! f the porosity, the metal yields where
//!
//! Φ = (q/σ_M)² + 2q₁f cosh(3q₂p/(2σ_M)) − 1 − q₃f² = 0
//!
//! (A. L. Gurson, *Continuum theory of ductile rupture by void nucleation and growth: Part I*, J. Eng. Mater. Technol.
//! 99:2–15, 1977, with q₁ = q₂ = q₃ = 1; the factors are V. Tvergaard's, *Influence of voids on shear band instabilities
//! under plane strain conditions*, Int. J. Fract. 17:389–407, 1981). The flow is associated. The metal itself keeps its volume, so
//! the pores take all of the plastic volume strain εᵥ:
//!
//! f = 1 − (1 − f₀) e^(−εᵥ),
//!
//! and the metal's plastic strain ε̄ does the work of the whole, (1 − f) σ_M dε̄ = q dε_q + p dεᵥ. There is no nucleation of
//! new pores and no coalescence. Without pores it is von Mises's.
//!
//! **Whose volume.** The yield stresses are of the porous metal's unloaded volume, 1/(1 − f) of the metal's. The finite-strain
//! material point returns stress by the volume before any strain, e^(εᵥ) = (1 − f₀)/(1 − f) times as much, so there the
//! surface is that much larger. Small strain makes no difference between the two.
//!
//! **Return** (backward Euler: N. Aravas, *On the numerical integration of a class of pressure-dependent plasticity models*,
//! IJNME 24:1395–1416, 1987). From the elastic trial (q*, p*), q = q* − 3GΔε_q and p = p* − KΔεᵥ, and
//!
//! 1. Φ = 0,
//! 2. Δε_q ∂Φ/∂p = Δεᵥ ∂Φ/∂q,
//! 3. (1 − f) σ_M Δε̄ = q Δε_q + p Δεᵥ
//!
//! give Δε_q, Δεᵥ and Δε̄, all at the end of the increment. Newton's iteration from nothing finds them nearly always. Where it
//! does not, halving does: of Δε̄ on the third equation, and for each of Δεᵥ on the second, with Δε_q from the first.
//!
//! **Closed pores.** Under a pressure so high that the cosh passes e²⁵/2 the pores that are left are too small for a
//! floating-point number to follow, and they close: f = 0, for good.
//!
//! **Tangent.** The derivative of the three equations. The increment's is not quite symmetric (the limit of small ones is), so
//! the symmetric part is taken, which changes the way to a solution and not the solution.

use crate::dense::inverse3;
use crate::plasticity::{ConeReturn, norm2, table};
use crate::rotation::Mat3;
use crate::{Error, Result};

/// Most iterations of Newton's method.
const MAX_ITERATIONS: usize = 60;
/// The last step, as a share of the solution, that ends them (the next would be about its square).
const CLOSE: f64 = 1e-10;
/// The same as a share of the trial's elastic strain: the rounding of a step that is itself no more than rounding, where the
/// trial is on the surface but for that.
const STILL: f64 = 1e-14;
/// The most that an equation may miss by at a return, as a share of the size of its terms: far above their rounding, and far
/// below what it misses by where a step is small and there is no solution.
const MISS: f64 = 1e-6; // unit-factors: a share
/// The change of the porosity that is still rounding, as a share of it.
const SAME_PORES: f64 = 1e-3; // unit-factors: a share
/// How many times the ranges of Δεᵥ and Δε̄ are halved.
const HALVINGS: [usize; 2] = [48, 40];
/// How far past the surface, as a share of the strength, a trial stress is still on it.
const ON_SURFACE: f64 = 1e-12; // unit-factors: a share of the strength
/// Rounding of a strain that must not be negative, and of a stress as a share of the strength.
const ROUNDING: [f64; 2] = [1e-14, 1e-10];
/// The cosh's argument at which pores close.
const DENSE: f64 = 25.0;
/// The largest argument of the cosh, whose value still fits a number: no porosity but one below 1e-303 is elastic past it.
const FAR: f64 = 700.0;
/// How much further than to no pores the plastic volume strain goes where they close, so that the rounding of a stored
/// history does not open them again: above that rounding, and far below any strain that matters.
const SHUT: f64 = 1e-12; // unit-factors: a strain

/// A metal with pores.
#[derive(Debug, Clone, PartialEq)]
pub struct Porous {
    /// f₀.
    initial: f64,
    q1: f64,
    q2: f64,
    q3: f64,
    /// σ_M against ε̄.
    points: Vec<(f64, f64)>,
}

/// An increment's trial.
struct Trial<'a> {
    metal: &'a Porous,
    shear: f64,
    bulk: f64,
    /// Whether stress is by the volume at hand (small strain) and not by the one before any strain.
    small: bool,
    /// q* and p*.
    q: f64,
    p: f64,
    /// ε̄ and f at the start.
    before: f64,
    porosity: f64,
}

/// The surface at an increment's Δεᵥ and Δε̄.
struct Surface {
    f: f64,
    /// Volume by which stress is, over the unloaded one.
    volume: f64,
    /// σ_M and its slope.
    yields: f64,
    slope: f64,
    /// `volume` σ_M.
    size: f64,
}

/// The three equations' residuals, their derivatives by (Δε_q, Δεᵥ, Δε̄), and by (q*, p*).
struct Equations {
    residual: [f64; 3],
    /// The size of their terms, of the second and third for a step of 1.
    terms: [f64; 3],
    by_step: Mat3,
    by_trial: [[f64; 2]; 3],
}

/// Δε_q, Δεᵥ and Δε̄, and the derivatives of the first two by q* and p*.
struct Solution {
    step: [f64; 3],
    /// Whether the pores close.
    closed: bool,
    by_trial: [[f64; 2]; 2],
}

fn lost() -> Error {
    Error::Degenerate("the pores of a porous metal have grown until it has no strength left, or its strain is out of range".into())
}

impl Porous {
    pub fn new(initial: f64, q1: f64, q2: f64, q3: f64, points: Vec<(f64, f64)>) -> Porous {
        Porous { initial, q1, q2, q3, points }
    }

    /// The metal's yield stress against its plastic strain.
    pub(crate) fn points(&self) -> &[(f64, f64)] {
        &self.points
    }

    /// The porosity after a plastic volume strain (logarithmic).
    pub fn porosity(&self, volume: f64) -> f64 {
        (self.initial - (1.0 - self.initial) * libm::expm1(-volume)).max(0.0)
    }

    /// The porosity that leaves no strength: Φ = 0 without stress.
    fn limit(&self) -> f64 {
        1.0 / (self.q1 + (self.q1 * self.q1 - self.q3).max(0.0).sqrt())
    }

    /// The return of a trial deviator `trial` (tensor components) and mean stress `pressure` from the metal's plastic strain
    /// `before` and the plastic volume strain `volume`: the metal's plastic strain increment and the return, or
    /// none where the trial is elastic.
    pub(crate) fn flow(
        &self,
        [shear, bulk]: [f64; 2],
        small: bool,
        before: f64,
        volume: f64,
        trial: &mut [f64; 6],
        pressure: &mut f64,
    ) -> Result<Option<(f64, ConeReturn)>> {
        let norm = norm2(trial).sqrt();
        let t = Trial { metal: self, shear, bulk, small, q: (1.5f64).sqrt() * norm, p: *pressure, before, porosity: self.porosity(volume) };
        if !(t.q.is_finite() && t.p.is_finite() && volume.is_finite() && t.porosity < self.limit()) {
            return Err(lost());
        }
        let Some(s) = t.solve()? else { return Ok(None) };
        let [shearing, mut swelling, metal] = [s.step[0].max(0.0), s.step[1], s.step[2].max(0.0)];
        if s.closed {
            swelling -= (volume + swelling - (libm::log1p(-self.initial) - SHUT)).max(0.0);
        }
        let normal = if norm > 0.0 { trial.map(|x| x / norm) } else { [0.0; 6] };
        let (g3, [[qq, qp], [vq, vp]]) = (3.0 * shear, s.by_trial);
        // q/q*, whose limit without shear is the derivative.
        let left = if t.q > 0.0 { ((t.q - g3 * shearing) / t.q).max(0.0) } else { 1.0 - g3 * qq };
        let tangent = [
            2.0 * shear * left,
            2.0 * shear * (1.0 - g3 * qq - left),
            bulk * (1.0 - bulk * vp),
            // Half of the two couplings' sum: the symmetric part.
            -0.5 * (6.0f64).sqrt() * shear * bulk * (qp + vq),
        ];
        if !tangent.iter().all(|v| v.is_finite()) {
            return Err(lost());
        }
        for s in trial.iter_mut() {
            *s *= left;
        }
        *pressure -= bulk * swelling;
        Ok(Some((metal, ConeReturn { plastic_strain: shearing, volume: swelling, trial: t.q, normal, apex: false, foam: Some(tangent) })))
    }
}

impl Trial<'_> {
    /// The way of the pressure, +1 in tension.
    fn way(&self) -> f64 {
        if self.p >= 0.0 { 1.0 } else { -1.0 }
    }

    /// The Δεᵥ that closes the pores.
    fn closing(&self) -> f64 {
        libm::log1p(-self.porosity)
    }

    fn surface(&self, swelling: f64, metal: f64, closed: bool) -> Surface {
        let f = if closed { 0.0 } else { self.porosity - (1.0 - self.porosity) * libm::expm1(-swelling) };
        let volume = if self.small { 1.0 } else { (1.0 - self.metal.initial) / (1.0 - f) };
        let (yields, slope) = table(&self.metal.points, self.before + metal);
        Surface { f, volume, yields, slope, size: volume * yields }
    }

    /// The square of q/`size` on the surface at Δεᵥ, below 0 where the pressure alone passes it.
    fn room(&self, s: &Surface, swelling: f64) -> f64 {
        let m = self.metal;
        let far = 1.5 * m.q2 * (self.p - self.bulk * swelling) / s.size;
        if s.f == 0.0 { 1.0 } else { 1.0 + m.q3 * s.f * s.f - 2.0 * m.q1 * s.f * libm::cosh(far.abs().min(FAR)) }
    }

    /// Whether the pores close, at the metal's plastic strain increment `metal`.
    fn closed(&self, metal: f64) -> bool {
        // No pores are open, whatever the pressure's sign.
        if self.porosity == 0.0 {
            return true;
        }
        if self.p >= 0.0 {
            return false;
        }
        let v = self.closing();
        -1.5 * self.metal.q2 * (self.p - self.bulk * v) > DENSE * self.surface(v, metal, true).size
    }

    /// The step, or none where the trial is elastic.
    fn solve(&self) -> Result<Option<Solution>> {
        let s = self.surface(0.0, 0.0, false);
        let room = self.room(&s, 0.0);
        if room >= 0.0 && self.q <= s.size * room.sqrt() * (1.0 + ON_SURFACE) {
            return Ok(None);
        }
        let closed = self.closed(0.0);
        // The matrix hardens during the step: a closed solution must still close at the metal it reached.
        if let Some(s) = self.newton([0.0; 3], closed).filter(|s| !closed || self.closed(s.step[2])) {
            return Ok(Some(s));
        }
        let (step, closed) = self.halve().ok_or_else(lost)?;
        self.newton(step, closed).map(Some).ok_or_else(lost)
    }

    /// Newton's iteration from `step`; none where it does not end at a return.
    fn newton(&self, mut step: [f64; 3], closed: bool) -> Option<Solution> {
        let elastic = self.q / self.shear + self.p.abs() / self.bulk;
        let far = 10.0 * (elastic + 1.0);
        let size = |v: &[f64; 3]| v.iter().map(|x| x.abs()).sum::<f64>();
        let mut near = false;
        for _ in 0..MAX_ITERATIONS {
            let e = self.equations(&step, closed)?;
            let (inverse, _) = inverse3(&e.by_step)?;
            let change: [f64; 3] = inverse.map(|row| -row.iter().zip(&e.residual).map(|(a, r)| a * r).sum::<f64>());
            for (s, c) in step.iter_mut().zip(&change) {
                *s += c;
            }
            let reached = size(&step);
            if reached.is_nan() || reached > far {
                return None;
            }
            if size(&change) <= CLOSE * reached + STILL * elastic {
                near = true;
                break;
            }
        }
        let [shearing, swelling, metal] = step;
        let s = self.surface(swelling, metal, closed);
        let [strain, stress] = [ROUNDING[0], ROUNDING[1] * s.size];
        // Tiny pores are lost by less than a strain's rounding.
        let back = if closed { strain } else { strain.min(SAME_PORES * self.porosity) };
        let right = near
            && shearing >= -strain
            && self.way() * swelling >= -back
            && metal >= -strain
            && self.q - 3.0 * self.shear * shearing >= -stress
            && self.way() * (self.p - self.bulk * swelling) >= -stress
            && (0.0..self.metal.limit()).contains(&s.f);
        if !right {
            return None;
        }
        let e = self.equations(&step, closed)?;
        // A small last change is not enough: where the equations are steep it can be far from a solution.
        let reached = size(&step) + STILL / MISS * elastic;
        let sizes = [e.terms[0], e.terms[1] * reached, e.terms[2] * reached];
        if !e.residual.iter().zip(&sizes).all(|(r, size)| r.abs() <= MISS * size) {
            return None;
        }
        let (inverse, _) = inverse3(&e.by_step)?;
        let by = |row: &[f64; 3], k: usize| -row.iter().zip(&e.by_trial).map(|(a, t)| a * t[k]).sum::<f64>();
        Some(Solution { step, closed, by_trial: [[by(&inverse[0], 0), by(&inverse[0], 1)], [by(&inverse[1], 0), by(&inverse[1], 1)]] })
    }

    /// The module docs' equations at a step; none where the cosh is out of range.
    fn equations(&self, step: &[f64; 3], closed: bool) -> Option<Equations> {
        let [x, v, m] = *step;
        let metal = self.metal;
        let (g3, k, a, b) = (3.0 * self.shear, self.bulk, 1.5 * metal.q2, 2.0 * metal.q1);
        let s = self.surface(v, m, closed);
        let (q, p) = (self.q - g3 * x, self.p - k * v);
        let (y, z) = (q / s.size, p / s.size);
        let (cosh, sinh) = if s.f == 0.0 && closed {
            (0.0, 0.0)
        } else if (a * z).abs() <= FAR {
            (libm::cosh(a * z), libm::sinh(a * z))
        } else {
            return None;
        };
        // By Δεᵥ: f grows by 1 − f, and with it the surface, unless stress is by the volume at hand.
        let df = 1.0 - s.f;
        let grows = if self.small { 0.0 } else { 1.0 };
        let hardens = s.volume * s.slope / s.size;
        let (y_x, y_v, y_m) = (-g3 / s.size, -y * grows, -y * hardens);
        let (z_v, z_m) = (-k / s.size - z * grows, -z * hardens);
        // ∂Φ/∂z and its derivatives by f and z.
        let (n, n_f, n_z) = (b * a * s.f * sinh, b * a * sinh, b * a * a * s.f * cosh);
        // The metal's share of the volume that the stress is by.
        let share = s.volume * (1.0 - s.f);
        let share_v = if self.small { -(1.0 - s.f) } else { 0.0 };
        let mut e = Equations {
            residual: [y * y + b * s.f * cosh - 1.0 - metal.q3 * s.f * s.f, x * n - 2.0 * v * y, m * share * s.yields - q * x - p * v],
            terms: [y * y + b * s.f * cosh + 1.0, n.abs() + 2.0 * y.abs() + 1.0, share * s.yields + q.abs() + p.abs()],
            by_step: [
                [2.0 * y * y_x, 2.0 * y * y_v + b * df * cosh + n * z_v - 2.0 * metal.q3 * s.f * df, 2.0 * y * y_m + n * z_m],
                [n - 2.0 * v * y_x, x * (n_f * df + n_z * z_v) - 2.0 * y - 2.0 * v * y_v, x * n_z * z_m - 2.0 * v * y_m],
                [g3 * x - q, m * share_v * s.yields - p + k * v, share * (s.yields + m * s.slope)],
            ],
            by_trial: [[2.0 * y / s.size, n / s.size], [-2.0 * v / s.size, x * n_z / s.size], [-x, -v]],
        };
        if closed {
            // The volume is what closes the pores, and the metal between them may stay elastic in shear.
            e.residual[1] = v - self.closing();
            e.by_step[1] = [0.0, 1.0, 0.0];
            e.by_trial[1] = [0.0; 2];
            e.by_step[0][1] = 2.0 * y * y_v;
            if self.q <= s.size * (1.0 + ON_SURFACE) {
                e.residual[0] = x;
                e.by_step[0] = [1.0, 0.0, 0.0];
                e.by_trial[0] = [0.0; 2];
            }
        }
        Some(e)
    }

    /// The step by halving, and whether the pores close.
    fn halve(&self) -> Option<([f64; 3], bool)> {
        let most = if self.p > 0.0 { self.surface(self.p / self.bulk, 0.0, false).f } else { self.porosity };
        if most >= self.metal.limit() {
            return None;
        }
        // The work is at most what halving the trial's elastic strain would do.
        let work = self.q * self.q / (12.0 * self.shear) + self.p * self.p / (4.0 * self.bulk);
        let weakest = self.metal.points.iter().fold(f64::INFINITY, |a, p| a.min(p.1));
        let (mut low, mut high) = (0.0, work / ((1.0 - most) * weakest));
        for _ in 0..HALVINGS[1] {
            let m = 0.5 * (low + high);
            let (x, v, closed) = self.halve_volume(m)?;
            let s = self.surface(v, m, closed);
            let work = (self.q - 3.0 * self.shear * x) * x + (self.p - self.bulk * v) * v;
            if m * s.volume * (1.0 - s.f) * s.yields > work { high = m } else { low = m }
        }
        let m = 0.5 * (low + high);
        self.halve_volume(m).map(|(x, v, closed)| ([x, v, m], closed))
    }

    /// Δε_q and Δεᵥ of the metal's plastic strain increment `metal` by halving, and whether the pores close.
    fn halve_volume(&self, metal: f64) -> Option<(f64, f64, bool)> {
        let g3 = 3.0 * self.shear;
        if self.closed(metal) {
            let v = self.closing();
            let q = self.q.min(self.surface(v, metal, true).size);
            return Some(((self.q - q) / g3, v, true));
        }
        let start = self.surface(0.0, metal, false);
        let room = self.room(&start, 0.0);
        if room >= 0.0 && self.q <= start.size * room.sqrt() {
            return Some((0.0, 0.0, false));
        }
        let way = self.way();
        // To where the pressure is gone, or the pores are.
        let mut high = self.p.abs() / self.bulk;
        if way < 0.0 {
            high = high.min(-self.closing());
        }
        let mut low = 0.0;
        let (a, b) = (1.5 * self.metal.q2, 2.0 * self.metal.q1);
        for _ in 0..HALVINGS[0] {
            let w = 0.5 * (low + high);
            let s = self.surface(way * w, metal, false);
            let room = self.room(&s, way * w);
            if room < 0.0 {
                low = w;
                continue;
            }
            let y = room.sqrt();
            let x = (self.q - s.size * y) / g3;
            let far = (a * (self.p.abs() - self.bulk * w) / s.size).min(FAR);
            if x * b * a * s.f * libm::sinh(far) > 2.0 * w * y { low = w } else { high = w }
        }
        let v = way * 0.5 * (low + high);
        let s = self.surface(v, metal, false);
        let q = (s.size * self.room(&s, v).max(0.0).sqrt()).min(self.q);
        Some(((self.q - q) / g3, v, false))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const E: f64 = 200_000.0;
    const G: f64 = E / 2.6;
    const K: f64 = E / 1.2;

    fn metal(initial: f64, points: &[(f64, f64)]) -> Porous {
        Porous::new(initial, 1.5, 1.0, 2.25, points.to_vec())
    }

    /// Pulled evenly by a volume strain e, a perfectly plastic metal's mean stress is where the surface meets the
    /// pressure axis: K(e − εᵥ) = e^(εᵥ) σ_M (2/(3q₂)) acosh((1 + q₃f²)/(2q₁f)), one equation for εᵥ whatever the increments.
    #[test]
    fn pulled_evenly_the_pores_take_the_strength() {
        let m = metal(0.05, &[(0.0, 250.0)]);
        let mut last = f64::INFINITY;
        for e in [0.03, 0.15, 0.3] {
            let (mut low, mut high) = (0.0, e);
            for _ in 0..100 {
                let v: f64 = 0.5 * (low + high);
                let f = 1.0 - 0.95 * (-v).exp();
                let axis = v.exp() * 250.0 / 1.5 * ((1.0 + 2.25 * f * f) / (3.0 * f)).acosh();
                if K * (e - v) > axis { low = v } else { high = v }
            }
            let (mut volume, mut plastic, mut stress) = (0.0, 0.0, 0.0);
            for i in 1..=20 {
                let mut p = K * (e * f64::from(i) / 20.0 - volume);
                if let Some((step, r)) = m.flow([G, K], false, plastic, volume, &mut [0.0; 6], &mut p).unwrap() {
                    volume += r.volume;
                    plastic += step;
                    assert!(r.plastic_strain.abs() < 1e-12, "{r:?}");
                }
                stress = p;
            }
            assert!((volume / low - 1.0).abs() < 1e-9 && (stress / (K * (e - low)) - 1.0).abs() < 1e-7, "{e}: {volume} vs {low}, {stress}");
            assert!((m.porosity(volume) - (1.0 - 0.95 * (-low).exp())).abs() < 1e-10);
            assert!(stress < last, "it softens: {stress} after {last}");
            last = stress;
        }
    }

    /// Over trials of shear and pressure of both signs: the return is on the surface, halving finds the one that
    /// Newton's iteration does, and the derivatives are those of differences.
    #[test]
    fn returns_solve_their_equations_and_know_their_derivatives() {
        let mut returned = 0;
        for initial in [0.001, 0.05] {
            let m = metal(initial, &[(0.0, 250.0), (0.5, 600.0)]);
            for small in [false, true] {
                for (before, volume) in [(0.0, 0.0), (0.1, 0.01)] {
                    let trial = |q: f64, p: f64| Trial { metal: &m, shear: G, bulk: K, small, q, p, before, porosity: m.porosity(volume) };
                    for q in [0.0, 100.0, 300.0, 2000.0] {
                        for p in [-3000.0, -600.0, -100.0, 0.0, 100.0, 600.0, 3000.0] {
                            let what = format!("f₀ = {initial}, small {small}, before {before}, q* = {q}, p* = {p}");
                            let t = trial(q, p);
                            let Some(s) = t.solve().unwrap_or_else(|e| panic!("{what}: {e}")) else { continue };
                            returned += 1;
                            let (halved, closed) = t.halve().unwrap();
                            for (a, b) in halved.iter().zip(&s.step) {
                                assert!((a - b).abs() < 1e-7, "{what}: {halved:?} vs {:?}", s.step);
                            }
                            let e = t.equations(&s.step, closed).unwrap();
                            assert!(
                                e.residual[0].abs() < 1e-10 && e.residual[1].abs() < 1e-10 && e.residual[2].abs() < 1e-7,
                                "{what}: {:?}",
                                e.residual
                            );
                            if q == 0.0 {
                                continue;
                            }
                            let h = 1e-3;
                            for (k, [up, down]) in [[trial(q + h, p), trial(q - h, p)], [trial(q, p + h), trial(q, p - h)]].iter().enumerate() {
                                let (up, down) = (up.solve().unwrap().unwrap().step, down.solve().unwrap().unwrap().step);
                                for (i, row) in s.by_trial.iter().enumerate() {
                                    let slope = (up[i] - down[i]) / (2.0 * h);
                                    assert!((slope - row[k]).abs() * 3.0 * G < 1e-5, "{what}, {i} by {k}: {slope} vs {}", row[k]);
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(returned > 100, "{returned}");
    }

    /// Under a very high pressure the pores close, and what is left is von Mises's metal, elastic under pressure.
    #[test]
    fn pores_close_under_pressure() {
        let m = metal(0.05, &[(0.0, 250.0)]);
        let mut trial = [2000.0, -1000.0, -1000.0, 0.0, 0.0, 0.0];
        let mut p = -20_000.0;
        let (_, r) = m.flow([G, K], true, 0.0, 0.0, &mut trial, &mut p).unwrap().unwrap();
        assert!((r.volume - 0.95f64.ln()).abs() < 2.0 * SHUT && m.porosity(r.volume) == 0.0, "{r:?}");
        assert!((p - (-20_000.0 - K * r.volume)).abs() < 1e-8, "{p}");
        assert!(((1.5 * norm2(&trial)).sqrt() / 250.0 - 1.0).abs() < 1e-12, "{trial:?}");
        assert!((r.foam.unwrap()[2] - K).abs() < 1e-6 * K);
        // Its porosity is all it can lose: pressed again it is elastic but for the shear.
        let mut again = p - 1000.0;
        let next = m.flow([G, K], true, 0.0, r.volume, &mut trial.clone(), &mut again).unwrap();
        assert!(next.is_none_or(|(_, n)| n.volume.abs() < 1e-14) && (again - (p - 1000.0)).abs() < 1e-8, "{again}");
    }

    /// Closed pores stay closed through the rounding of a history that keeps their plastic volume strain.
    #[test]
    fn closed_pores_stay_closed() {
        for initial in [1e-9, 0.01, 0.05] {
            let m = metal(initial, &[(0.0, 250.0)]);
            let trial = -2e4;
            let mut p = trial;
            let (_, r) = m.flow([G, K], false, 0.0, 0.0, &mut [0.0; 6], &mut p).unwrap().unwrap();
            assert!((p - (trial - K * r.volume)).abs() < 1e-9 * p.abs(), "{initial}: {p}");
            assert!((r.volume - (-initial).ln_1p()).abs() < 1e-11, "{initial}: {}", r.volume);
            for rounding in [-1e-13, 0.0, 1e-13] {
                assert_eq!(m.porosity(r.volume + rounding), 0.0, "{initial}");
            }
        }
    }

    /// A porosity so small that the cosh has to be very large still yields under a high enough pressure.
    #[test]
    fn hardly_any_pores_yield_at_a_far_pressure() {
        let m = Porous::new(1e-140, 1.5, 10.0, 2.25, vec![(0.0, 250.0)]);
        let flow = |mut p: f64| m.flow([G, K], true, 0.0, 0.0, &mut [0.0; 6], &mut p).map(|r| (p, r));
        assert!(flow(5000.0).unwrap().1.is_none(), "elastic");
        for trial in [5400.0, 6000.0] {
            let (p, r) = flow(trial).unwrap();
            let volume = r.expect("the pressure passes the surface").1.volume;
            assert!(volume > 0.0, "{trial}: pores grow in tension, {volume}");
            let f = m.porosity(volume);
            let miss = 3.0 * f * (15.0 * p / 250.0).cosh() - 1.0 - 2.25 * f * f;
            assert!(miss.abs() < 1e-6, "{trial}: {p}, {f}: {miss}");
        }
    }

    /// A trial that is past the surface by little more than rounding, as one is that is taken again from where it returned to,
    /// takes a step of that size and does not fail.
    #[test]
    fn a_trial_barely_past_the_surface_returns() {
        for initial in [0.01, 0.05, 0.1] {
            let m = metal(initial, &[(0.0, 250.0), (1.0, 950.0)]);
            for p in [-300.0, -100.0, 0.0, 80.0, 250.0, 300.0] {
                let far: f64 = 1.5 * p / 250.0;
                let q = 250.0 * (1.0 + 2.25 * initial * initial - 3.0 * initial * far.cosh()).sqrt();
                assert!(q > 0.0, "{initial}, {p}");
                for past in [0.0, 1e-13, 2e-12, 1e-11, 1e-10, 1e-8, 1e-6] {
                    let s = q * (1.0 + past) / 3f64.sqrt();
                    let mut pressure = p;
                    let r = m.flow([G, K], false, 0.0, 0.0, &mut [0.0, 0.0, 0.0, s, 0.0, 0.0], &mut pressure).unwrap();
                    if let Some((step, r)) = r {
                        assert!(
                            step >= 0.0 && step + r.plastic_strain + r.volume.abs() < 10.0 * past * q / G,
                            "{initial}, {p}, {past}: {step} {r:?}"
                        );
                    }
                    assert_eq!(r.is_some(), past > 1.5e-12, "{initial}, {p}, {past}");
                }
            }
        }
    }

    /// Strain out of all range, and pores that would take the whole section, are errors.
    #[test]
    fn hostile_trials_are_refused() {
        let m = metal(0.05, &[(0.0, 250.0)]);
        for (s, mut p, volume) in
            [(f64::NAN, 0.0, 0.0), (0.0, f64::INFINITY, 0.0), (0.0, 3.0 * K, 0.0), (1e300, 0.0, 0.0), (0.0, 1000.0, f64::NAN), (500.0, 1000.0, 5.0)]
        {
            assert!(m.flow([G, K], false, 0.0, volume, &mut [s, -s, 0.0, 0.0, 0.0, 0.0], &mut p).is_err(), "{s} {volume}");
        }
    }
}
