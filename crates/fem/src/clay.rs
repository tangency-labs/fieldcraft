//! Modified Cam-clay: soft soil that packs under pressure and shears at no change of volume in the end.
//!
//! With q von Mises's stress and p the mean pressure (here compression positive), the soil yields where
//!
//! Φ = q²/M² + (p + p_t)(p − p_c) = 0,
//!
//! an ellipse from −p_t to the preconsolidation pressure p_c (K. H. Roscoe, J. B. Burland, *On the generalized stress–strain
//! behaviour of "wet" clay*, in Engineering Plasticity, Cambridge 1968, 535–609, with p_t = 0; the shift, a small tensile
//! strength, is that of E. E. Alonso, A. Gens, A. Josa, *A constitutive model for partially saturated soils*, Géotechnique
//! 40:405–430, 1990). Flow is associated. The plastic loss of volume ε_c hardens it,
//!
//! p_c = p_c0 e^(θ ε_c),   θ = (1 + e₀)/(λ − κ),
//!
//! with λ and κ the slopes of the compression and swelling lines (void ratio against ln p) and e₀ the void ratio. On the middle
//! of the ellipse the volume stays: the critical state, q = M(p + p_t). At finite strain ε_c is logarithmic and the stresses are
//! Kirchhoff's (R. I. Borja, C. Tamagnini, *Cam-Clay plasticity Part III: Extension of the infinitesimal model to include
//! finite strains*, CMAME 155:73–95, 1998). The elastic part is the material's own constants, not a swelling line.
//!
//! **Return** (backward Euler: R. I. Borja, S. R. Lee, *Cam-Clay plasticity, Part I: Implicit integration of elasto-plastic
//! constitutive relations*, CMAME 78:49–72, 1990). From the elastic trial (q*, p*), q = q* − 3GΔε_q, p = p* − KΔε_c and
//!
//! 1. Φ = 0,
//! 2. Δε_q (2p − p_c + p_t) = 2qΔε_c/M².
//!
//! 2p − p_c + p_t, which way the volume goes, falls as Δε_c grows. The return is between the trial and its zero, so halving
//! finds Δε_c, with q from the first equation, and Newton's iteration of both ends it.
//!
//! **Tangent.** The derivative of the two equations. The increment's is not quite symmetric (the limit of small ones is), so
//! the symmetric part is taken, which changes the way to a solution and not the solution.

use crate::dense::inverse3;
use crate::plasticity::{ConeReturn, norm2};
use crate::{Error, Result};

/// How many times the range of Δε_c is halved.
const HALVINGS: usize = 52;
/// Newton's iterations after that.
const POLISH: usize = 4;
/// How far past the surface, as a share of its size squared, a trial stress is still on it.
const ON_SURFACE: f64 = 1e-13;

/// A Cam-clay soil.
#[derive(Debug, Clone, PartialEq)]
pub struct CamClay {
    /// M.
    slope: f64,
    /// p_c0.
    preconsolidation: f64,
    /// p_t.
    tensile: f64,
    /// θ.
    hardening: f64,
}

/// An increment's trial: q*, p* and p_c at the start.
struct Trial<'a> {
    clay: &'a CamClay,
    shear: f64,
    bulk: f64,
    q: f64,
    p: f64,
    preconsolidation: f64,
}

/// The two equations' residuals, their derivatives by (Δε_q, Δε_c), and by (q*, p*).
struct Equations {
    residual: [f64; 2],
    by_step: [[f64; 2]; 2],
    by_trial: [[f64; 2]; 2],
}

fn lost() -> Error {
    Error::Degenerate("the strain of a Cam-clay material point is out of range".into())
}

/// −a⁻¹ b.
fn solve(a: &[[f64; 2]; 2], b: [f64; 2]) -> Option<[f64; 2]> {
    let (inverse, _) = inverse3(&[[a[0][0], a[0][1], 0.0], [a[1][0], a[1][1], 0.0], [0.0, 0.0, 1.0]])?;
    Some([-inverse[0][0] * b[0] - inverse[0][1] * b[1], -inverse[1][0] * b[0] - inverse[1][1] * b[1]])
}

impl CamClay {
    pub fn new(slope: f64, preconsolidation: f64, tensile: f64, hardening: f64) -> CamClay {
        CamClay { slope, preconsolidation, tensile, hardening }
    }

    /// p_c after a plastic volume strain (logarithmic, swelling positive).
    pub fn preconsolidation(&self, volume: f64) -> f64 {
        self.preconsolidation * libm::exp(-self.hardening * volume)
    }

    /// The return of a trial deviator `trial` (tensor components) and mean stress `pressure` (tension positive) from the plastic
    /// volume strain `volume` (swelling positive): the return, or none where the trial is elastic.
    pub(crate) fn flow(&self, [shear, bulk]: [f64; 2], volume: f64, trial: &mut [f64; 6], pressure: &mut f64) -> Result<Option<ConeReturn>> {
        let norm = norm2(trial).sqrt();
        let t = Trial { clay: self, shear, bulk, q: (1.5f64).sqrt() * norm, p: -*pressure, preconsolidation: self.preconsolidation(volume) };
        if !(t.q.is_finite() && t.p.is_finite() && t.preconsolidation > 0.0 && t.preconsolidation.is_finite()) {
            return Err(lost());
        }
        let past = t.q * t.q / (self.slope * self.slope) + (t.p + self.tensile) * (t.p - t.preconsolidation);
        let size = t.size();
        if past <= ON_SURFACE * size * size {
            return Ok(None);
        }
        let step = t.solve().ok_or_else(lost)?;
        let e = t.equations(&step);
        let [qq, pq] = solve(&e.by_step, [e.by_trial[0][0], e.by_trial[1][0]]).ok_or_else(lost)?;
        let [qp, pp] = solve(&e.by_step, [e.by_trial[0][1], e.by_trial[1][1]]).ok_or_else(lost)?;
        let [shearing, packing] = step;
        let g3 = 3.0 * shear;
        // q/q*, whose limit without shear is the derivative.
        let left = if t.q > 0.0 { ((t.q - g3 * shearing) / t.q).clamp(0.0, 1.0) } else { 1.0 - g3 * qq };
        let tangent = [
            2.0 * shear * left,
            2.0 * shear * (1.0 - g3 * qq - left),
            bulk * (1.0 - bulk * pp),
            // Half of the two couplings' sum, the symmetric part; the pressure is against the mean stress.
            0.5 * (6.0f64).sqrt() * shear * bulk * (qp + pq),
        ];
        if !(shearing.is_finite() && packing.is_finite() && tangent.iter().all(|v| v.is_finite())) {
            return Err(lost());
        }
        let normal = if norm > 0.0 { trial.map(|x| x / norm) } else { [0.0; 6] };
        for s in trial.iter_mut() {
            *s *= left;
        }
        *pressure += bulk * packing;
        Ok(Some(ConeReturn { plastic_strain: shearing.max(0.0), volume: -packing, trial: t.q, normal, apex: false, foam: Some(tangent) }))
    }
}

impl Trial<'_> {
    /// The ellipse's length at the start.
    fn size(&self) -> f64 {
        self.preconsolidation + self.clay.tensile
    }

    /// p and p_c after a loss of volume.
    fn packed(&self, packing: f64) -> (f64, f64) {
        (self.p - self.bulk * packing, self.preconsolidation * libm::exp(self.clay.hardening * packing))
    }

    /// Δε_q and Δε_c.
    fn solve(&self) -> Option<[f64; 2]> {
        let square = self.clay.slope * self.clay.slope;
        // Half the way from the middle of the ellipse, twice; and q² on the surface, below 0 past its ends.
        let side = |v: f64| {
            let (p, pc) = self.packed(v);
            (2.0 * p - pc + self.clay.tensile, square * (p + self.clay.tensile) * (pc - p))
        };
        let start = side(0.0).0;
        let way = if start >= 0.0 { 1.0 } else { -1.0 };
        // Both parts of it fall as the soil packs, so the middle is nearer than by the pressure alone.
        let (mut low, mut high) = (0.0, start.abs() / (2.0 * self.bulk));
        for _ in 0..HALVINGS {
            let w = 0.5 * (low + high);
            let (off, room) = side(way * w);
            if way * off <= 0.0 {
                high = w;
            } else if room < 0.0 {
                low = w;
            } else {
                let q = room.sqrt();
                if (self.q - q) / (3.0 * self.shear) * way * off > 2.0 * w * q / square { low = w } else { high = w }
            }
        }
        let v = way * 0.5 * (low + high);
        let q = side(v).1.max(0.0).sqrt().min(self.q);
        let mut step = [(self.q - q) / (3.0 * self.shear), v];
        for _ in 0..POLISH {
            let e = self.equations(&step);
            let change = solve(&e.by_step, e.residual)?;
            step = [step[0] + change[0], step[1] + change[1]];
        }
        Some(step)
    }

    /// The module docs' equations at a step, by the size of the ellipse.
    fn equations(&self, [x, v]: &[f64; 2]) -> Equations {
        let (g3, k, size) = (3.0 * self.shear, self.bulk, self.size());
        let (tensile, square) = (self.clay.tensile, self.clay.slope * self.clay.slope);
        let q = self.q - g3 * x;
        let (p, pc) = self.packed(*v);
        let stiffens = self.clay.hardening * pc;
        let off = 2.0 * p - pc + tensile;
        let area = size * size;
        Equations {
            residual: [(q * q / square + (p + tensile) * (p - pc)) / area, (x * off - 2.0 * v * q / square) / size],
            by_step: [
                [-2.0 * g3 * q / square / area, (-k * off - (p + tensile) * stiffens) / area],
                [(off + 2.0 * g3 * v / square) / size, (-x * (2.0 * k + stiffens) - 2.0 * q / square) / size],
            ],
            by_trial: [[2.0 * q / square / area, off / area], [-2.0 * v / square / size, 2.0 * x / size]],
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const E: f64 = 2e7;
    const G: f64 = E / 2.6;
    const K: f64 = E / 1.2;
    /// (1 + e₀)/(λ − κ) of λ = 0.2, κ = 0.05, e₀ = 1.
    const THETA: f64 = 2.0 / 0.15;

    fn clay() -> CamClay {
        CamClay::new(1.2, 1e5, 5e3, THETA)
    }

    /// Pressed evenly past p_c0 the pressure is p_c: a loss of volume of p/K + ln(p/p_c0)/θ, whatever the increments.
    #[test]
    fn pressed_evenly_it_follows_the_compression_line() {
        let m = clay();
        let last = 4e5;
        let total = last / K + (last / 1e5f64).ln() / THETA;
        let mut volume = 0.0;
        for i in 1..=7 {
            let mut pressure = -K * (total * f64::from(i) / 7.0 + volume);
            if let Some(r) = m.flow([G, K], volume, &mut [0.0; 6], &mut pressure).unwrap() {
                assert!(r.plastic_strain < 1e-12 && r.volume < 0.0, "{r:?}");
                volume += r.volume;
                assert!((-pressure / m.preconsolidation(volume) - 1.0).abs() < 1e-10, "{pressure}");
            }
            if i == 7 {
                assert!((-pressure / last - 1.0).abs() < 1e-10, "{pressure}");
            }
        }
    }

    /// Sheared at no change of volume from a pressure p₀, soil ends at the critical state, where it flows on at one volume: q =
    /// M(p_c + p_t)/2 and p = (p_c − p_t)/2 = p₀ − Kε_c, one equation for ε_c. From high p₀ it packs, from low it loosens.
    #[test]
    fn sheared_at_one_volume_it_ends_at_the_critical_state() {
        let m = clay();
        for start in [9e4, 2e4, 0.0] {
            let (mut low, mut high) = (-0.2f64, 0.2f64);
            for _ in 0..100 {
                let v = 0.5 * (low + high);
                if 2.0 * (start - K * v) - 1e5 * (THETA * v).exp() + 5e3 > 0.0 { low = v } else { high = v }
            }
            let want = 1.2 * (1e5 * (THETA * low).exp() + 5e3) / 2.0;
            let (mut shear, mut volume, mut end) = (0.0, 0.0, [0.0; 2]);
            for i in 1..=200 {
                // Pure shear: q = √3 τ.
                let mut trial = [0.0, 0.0, 0.0, 3.0 * G * (f64::from(i) / 200.0 - shear) / 3f64.sqrt(), 0.0, 0.0];
                let mut pressure = -K * (start / K + volume);
                if let Some(r) = m.flow([G, K], volume, &mut trial, &mut pressure).unwrap() {
                    shear += r.plastic_strain;
                    volume += r.volume;
                }
                end = [3f64.sqrt() * trial[3], -pressure];
            }
            assert!((end[0] / want - 1.0).abs() < 1e-9 && (volume + low).abs() < 1e-11, "p₀ = {start}: {end:?} vs {want}, {volume} vs {low}");
            assert!((end[0] / (1.2 * (end[1] + 5e3)) - 1.0).abs() < 1e-9, "{end:?}");
        }
    }

    /// Over trials of shear, pressure and tension the return solves its equations, and its derivatives are those of differences.
    #[test]
    fn returns_solve_their_equations_and_know_their_derivatives() {
        let m = clay();
        let mut returned = 0;
        for volume in [0.0, -0.05] {
            let trial = |q: f64, p: f64| Trial { clay: &m, shear: G, bulk: K, q, p, preconsolidation: m.preconsolidation(volume) };
            for q in [0.0, 2e4, 1e5, 1e6] {
                for p in [-3e5, -2e4, 0.0, 2e4, 6e4, 1.5e5, 1e6] {
                    let t = trial(q, p);
                    if q * q / 1.44 + (p + 5e3) * (p - t.preconsolidation) <= 0.0 {
                        continue;
                    }
                    returned += 1;
                    let what = format!("volume {volume}, q* = {q}, p* = {p}");
                    let step = t.solve().unwrap();
                    let e = t.equations(&step);
                    assert!(e.residual.iter().all(|r| r.abs() < 1e-13), "{what}: {:?}", e.residual);
                    assert!(step[0] >= -1e-15 && q - 3.0 * G * step[0] >= -1e-6, "{what}: {step:?}");
                    if q == 0.0 {
                        continue;
                    }
                    for (k, [up, down]) in [[trial(q + 1.0, p), trial(q - 1.0, p)], [trial(q, p + 1.0), trial(q, p - 1.0)]].iter().enumerate() {
                        let (up, down) = (up.solve().unwrap(), down.solve().unwrap());
                        let by = solve(&e.by_step, [e.by_trial[0][k], e.by_trial[1][k]]).unwrap();
                        for i in 0..2 {
                            let slope = 0.5 * (up[i] - down[i]);
                            assert!((slope - by[i]).abs() * 3.0 * G < 1e-6, "{what}, {i} by {k}: {slope} vs {}", by[i]);
                        }
                    }
                }
            }
        }
        assert!(returned > 30, "{returned}");
    }

    #[test]
    fn hostile_trials_are_refused() {
        let m = clay();
        for (s, mut p, volume) in [(f64::NAN, 0.0, 0.0), (0.0, f64::INFINITY, 0.0), (1e300, 0.0, 0.0), (0.0, -2e5, f64::NAN), (0.0, -2e5, -1e3)] {
            assert!(m.flow([G, K], volume, &mut [s, -s, 0.0, 0.0, 0.0, 0.0], &mut p).is_err(), "{s} {volume}");
        }
    }
}
