//! The spectrum of a node's acceleration under a base motion's power spectral density, by modal
//! superposition over a solved frequency step.
//!
//! In the frame of the base, mode i answers a base acceleration a(f) along the unit direction e with
//! q_i = −Γ_i a / D_i, D_i = ω_i² − ω² + 2 i ζ_i ω_i ω. The absolute acceleration of a node along axis d is
//! the base's and the relative one's, −ω² u_d, so its transfer function and spectrum are
//!
//!   H_d(f) = e_d + ω² Σ_i φ_id Γ_i / D_i,   S_d(f) = |H_d(f)|² S_a(f)
//!
//! (S. H. Crandall, W. D. Mark, *Random Vibration in Mechanical Systems*, Academic Press 1963, ch. 2;
//! R. W. Clough, J. Penzien, *Dynamics of Structures*, 2nd ed., McGraw-Hill 1993, §12 and §21). The
//! transfer function holds the rigid part of every mode, those left out included: where ω ≪ ω_i its term
//! vanishes, and the node moves with the base. The root mean square is the square root of the integral
//! of S_d over the input's frequencies, by the quadrature of [`crate::psd::solve_psd`].

use crate::psd::{BaseModes, GL8_W, GL8_X, PsdInput, build_frequency_grid, eval_psd, validate_table};
use crate::{Error, FrequencyResult, Limits, Result};

/// The acceleration spectrum of a node, in SI.
#[derive(Debug, Clone, PartialEq)]
pub struct PsdResponse {
    /// The direction of the base motion, of length 1.
    pub direction: [f64; 3],
    /// The modes superposed.
    pub modes_used: usize,
    /// Their natural frequencies, in hertz.
    pub resonances: Vec<f64>,
    /// In hertz, ascending: the input's points and more, close together about each mode.
    pub frequencies: Vec<f64>,
    /// The base's acceleration spectrum there.
    pub base: Vec<f64>,
    /// The node's absolute acceleration spectra along X, Y and Z.
    pub acceleration: Vec<[f64; 3]>,
    /// Their root mean squares over the input's frequencies.
    pub rms: [f64; 3],
    pub base_rms: f64,
    pub warnings: Vec<String>,
}

/// The spectrum of the absolute acceleration of `node` under the base motion `input`, from the modes `freq`.
pub fn psd_response(freq: &FrequencyResult, input: &PsdInput, node: u32, limits: &Limits) -> Result<PsdResponse> {
    fieldcraft_model::progress::check()?;
    let table = validate_table(&input.table)?;
    let modes = BaseModes::new(freq, input.direction, &input.damping, input.max_modes, limits)?;
    let at = freq.nodes.binary_search(&node).map_err(|_| Error::Invalid(format!("node {node} is not in step `{}`", freq.step)))?;
    let two_pi = 2.0 * std::f64::consts::PI;
    // Per mode ω_i, ζ_i and φ_i Γ_i at the node.
    let mut terms: Vec<(f64, f64, [f64; 3])> = Vec::with_capacity(modes.indices.len());
    for (((&index, &frequency), &zeta), &gamma) in modes.indices.iter().zip(&modes.frequencies).zip(&modes.dampings).zip(&modes.gammas) {
        let shape = freq.modes.get(index).and_then(|m| m.shape.get(at));
        let shape = shape.ok_or_else(|| Error::Invalid(format!("mode {} has no shape at node {node}", index + 1)))?;
        terms.push((two_pi * frequency, zeta, shape.map(|v| v * gamma)));
    }
    let direction = modes.direction;
    let gain = |f: f64| -> [f64; 3] {
        let omega = two_pi * f;
        let (mut re, mut im) = (direction, [0.0; 3]);
        for &(own, zeta, shape) in &terms {
            let (d_re, d_im) = (own * own - omega * omega, 2.0 * zeta * own * omega);
            // Damping so light that this vanishes at the mode's own frequency gives a gain that is not finite, refused below.
            let w = omega * omega / (d_re * d_re + d_im * d_im);
            for k in 0..3 {
                re[k] += w * d_re * shape[k];
                im[k] -= w * d_im * shape[k];
            }
        }
        std::array::from_fn(|k| re[k] * re[k] + im[k] * im[k])
    };

    let frequencies = build_frequency_grid(&table, &modes.frequencies, &modes.dampings)?;
    let (mut square, mut base_square) = ([0.0; 3], 0.0);
    for pair in frequencies.windows(2) {
        fieldcraft_model::progress::check()?;
        let [a, b] = pair else { continue };
        let (half, middle) = (0.5 * (b - a), 0.5 * (a + b));
        for (x, w) in GL8_X.iter().zip(&GL8_W) {
            let f = middle + half * x;
            let s = half * w * eval_psd(&table, f, input.interpolation);
            base_square += s;
            for (total, g) in square.iter_mut().zip(gain(f)) {
                *total += s * g;
            }
        }
    }
    let base: Vec<f64> = frequencies.iter().map(|&f| eval_psd(&table, f, input.interpolation)).collect();
    let mut acceleration: Vec<[f64; 3]> = Vec::with_capacity(frequencies.len());
    for (&f, s) in frequencies.iter().zip(&base) {
        fieldcraft_model::progress::check()?;
        acceleration.push(gain(f).map(|g| g * s));
    }
    if !(base_square.is_finite() && square.iter().chain(acceleration.iter().flatten()).all(|v| v.is_finite())) {
        return Err(Error::Invalid("the response is not finite".into()));
    }
    Ok(PsdResponse {
        direction,
        modes_used: terms.len(),
        resonances: modes.frequencies,
        frequencies,
        base,
        acceleration,
        rms: square.map(f64::sqrt),
        base_rms: base_square.sqrt(),
        warnings: modes.warnings,
    })
}
