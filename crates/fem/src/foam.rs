//! Crushable foam: the self-similar yield surface of V. S. Deshpande and N. A. Fleck, *Isotropic constitutive models for
//! metallic foams*, J. Mech. Phys. Solids 48:1253–1283, 2000 (§5).
//!
//! With q von Mises's stress and p the mean one the foam yields where
//! σ̂ = √((q² + α²p²)/C) reaches Y(ε̂), C = 1 + α²/9, an ellipse whose C makes σ̂ the stress of a bar pulled or
//! pressed. Flow is associated, so that the plastic strain ε̂, the work's partner of σ̂, is that bar's axial one, and its
//! sides' plastic strain is −νₚ times that, where α² = 9(½ − νₚ)/(1 + νₚ). With νₚ = ½ the surface is von Mises's.
//!
//! **The curve's stress.** Y(ε̂) is the force over the *current* area, as measured, against the logarithmic strain. A foam loses
//! volume as it is crushed, so its stress by the volume it had (Kirchhoff's, which the finite-strain material point returns) is
//! less, J times it, and in a pressed bar J = e^(−kε̂), k = 1 − 2νₚ. So the surface grows as Y(ε̂) e^(−kε̂) by the original
//! volume, and as that over J by the current one ([`Measure`]): both solvers give the test's curve back, up to the elastic
//! volume change that the conversion does not remove, and the flow stays associated.
//!
//! **Return.** An increment Δ from the elastic trial (q*, p*) leaves q = q* Y/(Y + aΔ) and p = p* Y/(Y + bΔ) with
//! a = 3G/C and b = Kα²/C, so that Δ solves
//!
//! h(Δ) = (q*/(Y + aΔ))² + α²(p*/(Y + bΔ))² − C = 0, Y the surface's at ε̂ + Δ.
//!
//! While Y falls no faster than a and b, h falls everywhere, so that it has one root; the model checks that
//! kY < min(a, b), which gives it. Newton's steps find it, by halves where they leave the bracket.
//!
//! **Tangent.** The derivative of the above, symmetric because the flow is associated.

use crate::plasticity::{ConeReturn, table};

/// Most steps to the root: halving alone gets there from any bracket of floating-point numbers of one sign.
const MOST_STEPS: usize = 200;
/// The change of the root, as a share of it, that ends them.
const CLOSE: f64 = 1e-14;
/// The error of h in floating-point numbers, as a share of its terms.
const ROUND_OFF: f64 = 4.0 * f64::EPSILON;

/// What volume a stress is by.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Measure {
    /// Small strain: there is one volume.
    Small,
    /// The original one, of Kirchhoff's stress.
    Original,
    /// The current one, this many times the original, of Cauchy's stress.
    Current(f64),
}

#[derive(Debug, Clone, PartialEq)]
pub struct Foam {
    /// α².
    shape: f64,
    /// By (plastic strain, yield stress) of a bar, constant after the last.
    points: Vec<(f64, f64)>,
    /// k, the logarithmic volume that a pressed bar loses with its plastic strain.
    loss: f64,
}

impl Foam {
    pub fn new(plastic_poisson: f64, points: Vec<(f64, f64)>) -> Foam {
        Foam { shape: 9.0 * (0.5 - plastic_poisson) / (1.0 + plastic_poisson), points, loss: 1.0 - 2.0 * plastic_poisson }
    }

    /// The surface's size and its slope at the plastic strain `strain`.
    fn size(&self, strain: f64, measure: Measure) -> (f64, f64) {
        let (y, slope) = table(&self.points, strain);
        let (loss, volume) = match measure {
            Measure::Small => return (y, slope),
            Measure::Original => (self.loss, 1.0),
            Measure::Current(volume) => (self.loss, volume),
        };
        let share = libm::exp(-loss * strain) / volume;
        (share * y, share * (slope - loss * y))
    }

    /// The yield stress of a bar at first yield, and the largest at which pressure on all sides alone still crushes the foam
    /// of bulk modulus `bulk` where stress is by the current volume: the pressure −K ln J meets the surface at Y √C / (α J),
    /// and −J ln J is at most 1/e.
    pub fn first_yield_and_most(&self, bulk: f64) -> (f64, f64) {
        let most = bulk * (self.shape / (1.0 + self.shape / 9.0)).sqrt() / std::f64::consts::E;
        (self.size(0.0, Measure::Small).0, most)
    }

    pub(crate) fn points(&self) -> &[(f64, f64)] {
        &self.points
    }

    /// Return a trial deviator (tensor components) and mean stress to the surface from the plastic strain `strain`, for
    /// the moduli G and K; that strain's increment, and what the flow and the tangent need. None where it stays elastic.
    pub(crate) fn crush(
        &self,
        [shear, bulk]: [f64; 2],
        strain: f64,
        measure: Measure,
        trial: &mut [f64; 6],
        pressure: &mut f64,
    ) -> Option<(f64, ConeReturn)> {
        let shape = self.shape;
        let c = 1.0 + shape / 9.0;
        let (a, b) = (3.0 * shear / c, bulk * shape / c);
        let norm = crate::plasticity::norm2(trial).sqrt();
        let (q, p) = ((1.5f64).sqrt() * norm, *pressure);
        let (start, _) = self.size(strain, measure);
        let excess = ((q * q + shape * p * p) / c).sqrt() - start;
        if excess.is_nan() || excess <= 0.0 {
            return None;
        }
        // Y and its slope, the two denominators, and h's fall.
        let at = |step: f64| {
            let (y, slope) = self.size(strain + step, measure);
            let (d, e) = (y + a * step, y + b * step);
            let (u, v) = (q / d, p / e);
            (y, slope, d, e, u * u + shape * v * v - c, 2.0 * u * u * (slope + a) / d + 2.0 * shape * v * v * (slope + b) / e)
        };
        let softest = [(a, q), (b, shape * p.abs())].into_iter().filter(|(_, s)| *s > 0.0).map(|(k, _)| k).fold(f64::INFINITY, f64::min);
        // Where the surface keeps its size the root is below this.
        let (mut low, mut high) = (0.0, excess / softest);
        for _ in 0..MOST_STEPS {
            if at(high).4 <= 0.0 {
                break;
            }
            low = high;
            high *= 2.0;
        }
        let mut step = low;
        for _ in 0..MOST_STEPS {
            let (_, _, _, _, h, fall) = at(step);
            if h.abs() <= ROUND_OFF * c {
                break;
            }
            if h > 0.0 {
                low = step;
            } else {
                high = step;
            }
            let newton = step + h / fall;
            let next = if newton >= low && newton <= high { newton } else { 0.5 * (low + high) };
            let change = (next - step).abs();
            step = next;
            if change <= CLOSE * step {
                break;
            }
        }
        let (y, slope, d, e, _, fall) = at(step);
        let (keep_q, keep_p) = (y / d, y / e);
        // Their derivatives along the increment.
        let (dq, dp) = (a * (slope * step - y) / (d * d), b * (slope * step - y) / (e * e));
        let (by_q, by_p) = (q / (d * d * fall), 2.0 * shape * bulk * p / (e * e * fall));
        let normal = if norm > 0.0 { trial.map(|x| x / norm) } else { [0.0; 6] };
        let returned = ConeReturn {
            plastic_strain: step * q * keep_q / (c * y),
            volume: step * shape * p * keep_p / (c * y),
            trial: q,
            normal,
            apex: false,
            foam: Some([2.0 * shear * keep_q, 4.0 * shear * q * dq * by_q, bulk * keep_p + p * dp * by_p, (2.0f64 / 3.0).sqrt() * q * dq * by_p]),
        };
        trial.iter_mut().for_each(|s| *s *= keep_q);
        *pressure *= keep_p;
        Some((step, returned))
    }
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::{Elastic, HardeningPoint, Plastic};

    use super::Measure;
    use crate::plasticity::{J2, PointState, table};

    /// Soft, then dense: from 5 to 300 MPa.
    const CURVE: [(f64, f64); 5] = [(0.0, 5.0), (0.3, 6.0), (0.6, 9.0), (0.8, 40.0), (1.0, 300.0)];

    fn foam(plastic_poisson: f64) -> J2 {
        let points = CURVE.iter().map(|(strain, stress)| HardeningPoint { strain: *strain, stress: *stress }).collect();
        J2::from_model(&Elastic::Isotropic { young: 1000.0, poisson: 0.1 }, Some(&Plastic::CrushableFoam { points, plastic_poisson }), None).unwrap()
    }

    /// The return's stress is on the surface, its flow does the work Y Δ, and it leaves the strain that the stress needs.
    #[test]
    fn it_returns_to_the_surface() {
        // A fixed sequence between −1 and 1.
        let mut seed = 0.37f64;
        let mut next = || {
            seed = (seed * 997.0 + 0.123).fract();
            2.0 * seed - 1.0
        };
        let mut crushed = 0;
        for i in 0..2000 {
            let plastic_poisson = [0.0, 0.2, 0.45, 0.4999][i % 4];
            let m = foam(plastic_poisson);
            let shape = 9.0 * (0.5 - plastic_poisson) / (1.0 + plastic_poisson);
            let c = 1.0 + shape / 9.0;
            let size = 10f64.powf(1.5 * next());
            let mut trial: [f64; 6] = std::array::from_fn(|_| 20.0 * size * next());
            let mean = (trial[0] + trial[1] + trial[2]) / 3.0;
            (0..3).for_each(|k| trial[k] -= mean);
            // Now and then a pressure alone.
            if i % 7 == 0 {
                trial = [0.0; 6];
            }
            let mut pressure = 40.0 * size * next();
            let from = pressure;
            let mut state = PointState::new(0.0);
            state.plastic_strain = 0.55 * (1.0 + next());
            let before = state.plastic_strain;
            let measure = [Measure::Small, Measure::Original, Measure::Current(0.7)][i % 3];
            let Some(r) = m.cone_return(&mut state, measure, &mut trial, &mut pressure) else { continue };
            crushed += 1;
            let lost = (-(1.0 - 2.0 * plastic_poisson) * state.plastic_strain).exp();
            let y = table(&CURVE, state.plastic_strain).0 * [1.0, lost, lost / 0.7][i % 3];
            let q = r.trial - 3.0 * m.shear * r.plastic_strain;
            assert!((((q * q + shape * pressure * pressure) / c).sqrt() / y - 1.0).abs() < 1e-10, "{i}");
            assert!((pressure + m.bulk * r.volume - from).abs() < 1e-10 * from.abs().max(1e-3));
            let step = state.plastic_strain - before;
            assert!(((q * r.plastic_strain + pressure * r.volume) / (y * step) - 1.0).abs() < 1e-9, "{i}: {step}");
        }
        assert!(crushed > 1000, "{crushed}");
    }
}
