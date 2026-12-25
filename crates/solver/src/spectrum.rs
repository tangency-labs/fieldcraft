//! Response spectrum analysis: the peak response of a structure to a base motion given by its
//! response spectrum, from the modes of a solved frequency step.
//!
//! The spectrum S_a(f) is the peak (pseudo-)acceleration of oscillators of every frequency f on the
//! moving base. A mode i of circular frequency ω_i, with the shape φ_i (mass-normalized) and the
//! participation factor Γ_i along the direction of the motion, then has at its peak the
//! displacement φ_i Γ_i S_a(f_i)/ω_i² relative to the base, the stresses of that displacement, and
//! the base force Γ_i² S_a(f_i) along the direction (A. K. Chopra, *Dynamics of Structures*, 5th
//! ed., Pearson, 2017, §13.7–13.8).
//!
//! The modes do not peak together, so their responses r_i, with their signs, are combined as
//! r = √(Σᵢⱼ ρ_ij r_i r_j):
//!
//! - **CQC**, the complete quadratic combination (E. L. Wilson, A. Der Kiureghian, E. P. Bayo, *A
//!   replacement for the SRSS method in seismic analysis*, Earthquake Engineering & Structural
//!   Dynamics 9(2):187–192, 1981; A. Der Kiureghian, *A response spectrum method for random
//!   vibration analysis of MDF systems*, the same journal 9(5):419–435, 1981): with q = ω_j/ω_i and the
//!   damping ratios ζ,
//!   ρ_ij = 8 √(ζ_i ζ_j) (ζ_i + q ζ_j) q^{3/2} / ((1 − q²)² + 4 ζ_i ζ_j q (1 + q²) + 4 (ζ_i² + ζ_j²) q²),
//!   the correlation of the two modes under white noise.
//! - **SRSS**, the square root of the sum of the squares: ρ_ij = 0 for i ≠ j. Right for modes whose
//!   frequencies are well apart, and wrong for close ones.
//!
//! CQC takes the peak of every response as the same multiple of its root mean square under random
//! motion. So does this module for the von Mises stress, whose mean square is the same quadratic
//! form of the modal stresses (Segalman et al. 2000, as [`crate::psd`]): with one mode it is that
//! mode's von Mises stress. It is no von Mises stress of the combined components, which have lost
//! their signs.

use fieldcraft_model::Model;

use crate::analysis::FrequencyResult;
use crate::psd::{BaseModes, ModalBasis, PsdDamping, PsdInterpolation, eval_psd, validate_table};
use crate::{Error, Limits, Result};

/// The part of the mass the modes are to move, below which the result warns: EN 1998-1:2004
/// (Eurocode 8), §4.3.3.3.1(3).
const ENOUGH_MASS: f64 = 0.9;

/// The peak acceleration (m/s²) of the weakest vibration half of all people can just feel: ISO 2631-1:1997,
/// Annex C.3.
const PERCEPTIBLE: f64 = 0.015;

/// How the peaks of the modes are combined.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Combination {
    /// The complete quadratic combination, with the correlation of close modes.
    #[default]
    Cqc,
    /// The square root of the sum of the squares.
    Srss,
}

/// Inputs to a response spectrum analysis (all in SI).
#[derive(Debug, Clone, PartialEq)]
pub struct SpectrumInput {
    /// The direction of the base motion (normalized here; finite and not zero).
    pub direction: [f64; 3],
    /// The modes' damping ratios ζ ∈ (0, 1), which the correlation of CQC depends on. The spectrum is one for
    /// that damping.
    pub damping: PsdDamping,
    /// The spectrum's `[frequency, acceleration]` pairs in Hz and m/s², ascending in frequency.
    pub table: Vec<[f64; 2]>,
    /// Interpolation between the pairs; the end values hold beyond them.
    pub interpolation: PsdInterpolation,
    pub combination: Combination,
    /// The most modes to combine, from the first (all by default).
    pub max_modes: Option<usize>,
}

/// One mode's part in a response spectrum analysis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpectrumMode {
    /// The mode's number in the frequency result, from 1.
    pub mode: usize,
    pub frequency: f64,
    /// S_a at its frequency.
    pub acceleration: f64,
    /// Its effective mass Γ² along the direction.
    pub effective_mass: f64,
    /// The base force Γ² S_a along the direction at its peak.
    pub base_force: f64,
}

/// The peak response to a response spectrum (all in SI, none with a sign).
#[derive(Debug, Clone, PartialEq)]
pub struct SpectrumResult {
    pub step: String,
    pub nodes: Vec<u32>,
    /// The direction of the base motion, of length 1.
    pub direction: [f64; 3],
    pub modes: Vec<SpectrumMode>,
    /// The part of the model's mass along the direction that the combined modes move.
    pub mass_fraction: f64,
    /// The base force along the direction.
    pub base_force: f64,
    /// Per node, the components of the displacement relative to the base.
    pub displacement: Vec<[f64; 3]>,
    /// Per node, √(u_x² + u_y² + u_z²) of those components.
    pub magnitude: Vec<f64>,
    /// Per node `[σ_xx, σ_yy, σ_zz, τ_xy, τ_yz, τ_xz]`, on a shell's surface with the larger von
    /// Mises stress; `None` for a model with beams, which has no nodal stresses.
    pub stress: Option<Vec<[f64; 6]>>,
    pub von_mises: Option<Vec<f64>>,
    pub warnings: Vec<String>,
}

/// A warning when a spectrum weaker than anyone can feel may have lost its unit: in millimetres a bare 0.4 meant
/// in G is read some 25 000 times smaller. A weak one may be meant, so it only asks.
fn faint(table: &[[f64; 2]]) -> Option<String> {
    let g = fieldcraft_model::units::STANDARD_GRAVITY;
    let largest = table.iter().fold(0.0_f64, |most, row| most.max(row[1]));
    (largest < PERCEPTIBLE).then(|| {
        format!(
            "the spectrum's largest acceleration is {:.3e} g, less than a person can feel (about {:.1e} g): if its values are in G, give them that unit, as in \"0.4 G\"; if it is meant to be this weak, all is well",
            largest / g,
            PERCEPTIBLE / g
        )
    })
}

/// The correlation ρ_ij of two modes under white noise (Wilson, Der Kiureghian & Bayo 1981) from
/// their frequencies and damping ratios, all above zero.
fn correlation(frequencies: [f64; 2], damping: [f64; 2]) -> f64 {
    let q = frequencies[1] / frequencies[0];
    let [a, b] = damping;
    let (qq, ab) = (q * q, a * b);
    let apart = (1.0 - qq) * (1.0 - qq);
    8.0 * ab.sqrt() * (a + q * b) * q * q.sqrt() / (apart + 4.0 * ab * q * (1.0 + qq) + 4.0 * (a * a + b * b) * qq)
}

/// The peak response of `model` to a base motion's response spectrum from its solved [`FrequencyResult`].
pub fn solve_spectrum(model: &Model, freq: &FrequencyResult, input: &SpectrumInput, limits: &Limits) -> Result<SpectrumResult> {
    fieldcraft_model::progress::check()?;
    let table = validate_table(&input.table)?;
    let base = BaseModes::new(freq, input.direction, &input.damping, input.max_modes, limits)?;
    let mut warnings = base.warnings;
    warnings.extend(faint(&table));
    let m = base.indices.len();
    let basis = ModalBasis::new(model, freq, m, limits)?;
    let beam = basis.beam();
    if let Some(label) = beam {
        warnings.push(format!("no stresses: a model with beam elements (element {label}) has displacements and the base force only"));
    }

    // Each mode's S_a, amplitude Γ S_a/ω² and base force.
    let (mut modes, mut amplitudes) = (Vec::with_capacity(m), Vec::with_capacity(m));
    for ((&index, &frequency), &gamma) in base.indices.iter().zip(&base.frequencies).zip(&base.gammas) {
        let omega = 2.0 * std::f64::consts::PI * frequency;
        let acceleration = eval_psd(&table, frequency, input.interpolation);
        let amplitude = gamma * acceleration / (omega * omega);
        let effective_mass = gamma * gamma;
        let base_force = effective_mass * acceleration;
        if !(amplitude.is_finite() && base_force.is_finite()) {
            return Err(Error::Invalid(format!("the response of mode {} is not finite", index + 1)));
        }
        amplitudes.push(amplitude);
        modes.push(SpectrumMode { mode: index + 1, frequency, acceleration, effective_mass, base_force });
    }
    if let (Some(first), Some(last)) = (table.first(), table.last()) {
        let beyond = modes.iter().filter(|mode| mode.frequency < first[0] || mode.frequency > last[0]).count();
        if beyond > 0 {
            warnings.push(format!("{beyond} of the {m} modes lie outside the spectrum's frequencies: its first or last value is used for them"));
        }
    }
    let total: f64 = base.direction.iter().zip(freq.total_mass_axis).map(|(d, mass)| d * d * mass).sum();
    let moved: f64 = modes.iter().map(|mode| mode.effective_mass).sum();
    let mass_fraction = if total > 0.0 { moved / total } else { 0.0 };
    if mass_fraction < ENOUGH_MASS {
        warnings.push(format!(
            "the {m} modes move {:.1} % of the mass along the direction: solve the frequency step for more modes to reach {:.0} %",
            100.0 * mass_fraction,
            100.0 * ENOUGH_MASS
        ));
    }

    // The combination is the root mean square under the covariance ρ_ij q_i q_j of the amplitudes.
    let mut covariance = vec![0.0; m * m];
    let mut force = 0.0;
    let at = |values: &[f64], i: usize| values.get(i).copied().unwrap_or(0.0);
    for i in 0..m {
        fieldcraft_model::progress::check()?;
        for j in i..m {
            let rho = match input.combination {
                _ if i == j => 1.0,
                Combination::Srss => continue,
                Combination::Cqc => correlation([at(&base.frequencies, i), at(&base.frequencies, j)], [at(&base.dampings, i), at(&base.dampings, j)]),
            };
            let product = rho * at(&amplitudes, i) * at(&amplitudes, j);
            for place in [i * m + j, j * m + i] {
                if let Some(c) = covariance.get_mut(place) {
                    *c = product;
                }
            }
            if let (Some(a), Some(b)) = (modes.get(i), modes.get(j)) {
                let twice = if i == j { 1.0 } else { 2.0 };
                force += twice * rho * a.base_force * b.base_force;
            }
        }
    }
    if !(force.is_finite() && covariance.iter().all(|c| c.is_finite())) {
        return Err(Error::Invalid("the combined response is not finite".into()));
    }
    let peak = basis.superpose(&base.indices, &covariance)?;
    let [displacement, _] = peak.displacement;
    let [magnitude, _] = peak.magnitude;
    let [stress, _] = peak.stress;
    let [von_mises, _] = peak.von_mises;
    let fields = displacement.iter().flatten().chain(&magnitude).chain(stress.iter().flatten()).chain(&von_mises);
    if !fields.copied().all(f64::is_finite) {
        return Err(Error::Invalid("the combined response is not finite".into()));
    }
    Ok(SpectrumResult {
        step: freq.step.clone(),
        nodes: freq.nodes.clone(),
        direction: base.direction,
        modes,
        mass_fraction,
        base_force: force.max(0.0).sqrt(),
        displacement,
        magnitude,
        stress: beam.is_none().then_some(stress),
        von_mises: beam.is_none().then_some(von_mises),
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The correlation is the white-noise covariance of two modes over the product of their
    /// deviations: with a = ζω, C_ij ∝ (a_i + a_j)/((ω_i² − ω_j²)² + 4 (a_i + a_j)(a_i ω_j² + a_j ω_i²)) (Crandall &
    /// Mark 1963, §5). It is 1 for equal modes, symmetric, and fades as the frequencies part.
    #[test]
    fn the_correlation_is_that_of_white_noise() {
        let covariance = |w: [f64; 2], z: [f64; 2]| {
            let a = [z[0] * w[0], z[1] * w[1]];
            let (sum, apart) = (a[0] + a[1], w[0] * w[0] - w[1] * w[1]);
            sum / (apart * apart + 4.0 * sum * (a[0] * w[1] * w[1] + a[1] * w[0] * w[0]))
        };
        for (w, z) in [([10.0, 13.0], [0.05, 0.08]), ([3.0, 3.1], [0.02, 0.02]), ([1.0, 40.0], [0.1, 0.01])] {
            let [i, j] = [0, 1].map(|k| covariance([w[k]; 2], [z[k]; 2]));
            let want = covariance(w, z) / (i * j).sqrt();
            let got = correlation(w, z);
            assert!((got - want).abs() < 1e-13, "{w:?}: {got} for {want}");
            assert!((got - correlation([w[1], w[0]], [z[1], z[0]])).abs() < 1e-14, "{w:?}");
        }
        assert!((correlation([7.0; 2], [0.03; 2]) - 1.0).abs() < 1e-14);
        assert!(correlation([1.0, 10.0], [0.05; 2]) < 0.002);
    }
}
