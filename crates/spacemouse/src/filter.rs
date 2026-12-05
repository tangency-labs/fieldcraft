//! The 1 euro filter (Casiez, Roussel, Vogel, CHI 2012): a first-order low-pass filter whose
//! cutoff rises with the signal's speed, so slow, steady input is smoothed hard (no jitter)
//! while fast input passes with little lag.
//!
//! ```text
//! dx_hat = lowpass(dx = (x - x_prev) / dt, cutoff = d_cutoff)
//! cutoff = min_cutoff + beta * |dx_hat|
//! x_hat  = lowpass(x, cutoff)
//! ```
//!
//! One deliberate deviation: the paper's smoothing factor `1 / (1 + tau / dt)` (backward Euler)
//! depends on the frame time in a way that changes the effective time constant by about `dt / 2`.
//! Here the exact zero-order-hold factor `1 - exp(-2 pi fc dt)` is used: for an input held
//! constant between frames (sample and hold, which is what a frame sees of the device's newest
//! report) and a fixed cutoff, the response is the same at any frame rate. With a speed-dependent
//! cutoff the frame-rate dependence is small rather than zero (`tests/frame_rate.rs` bounds it).

use std::f64::consts::TAU;

/// Below this the filter's state is flushed to zero at rest. A tiny number of counts, not a unit factor: the
/// state's own scale.
const DENORMAL_FLUSH: f64 = 1e-12; // unit-factors: dimensionless filter state, not a unit conversion

/// Exponential smoothing factor for cutoff `fc` (Hz) and step `dt` (s), in `[0, 1)`.
pub(crate) fn alpha(fc: f64, dt: f64) -> f64 {
    1.0 - (-TAU * fc * dt).exp()
}

/// One-axis 1 euro filter. State starts at rest (0).
#[derive(Debug, Clone, PartialEq)]
pub struct OneEuroFilter {
    x_hat: f64,
    dx_hat: f64,
    x_prev: f64,
}

impl Default for OneEuroFilter {
    fn default() -> Self {
        Self::new()
    }
}

impl OneEuroFilter {
    pub const fn new() -> Self {
        OneEuroFilter { x_hat: 0.0, dx_hat: 0.0, x_prev: 0.0 }
    }

    /// Back to rest.
    pub fn reset(&mut self) {
        *self = Self::new();
    }

    /// Restart as if the input had been holding at `x` forever: filtered value and previous input
    /// `x`, speed estimate 0. The next [`step`](Self::step) with the same `x` returns exactly `x`.
    /// Non-finite `x` is treated as 0.
    pub fn seed(&mut self, x: f64) {
        let x = if x.is_finite() { x } else { 0.0 };
        *self = OneEuroFilter { x_hat: x, dx_hat: 0.0, x_prev: x };
    }

    /// Current filtered value.
    pub fn value(&self) -> f64 {
        self.x_hat
    }

    /// Filter one sample `x` taken `dt` seconds after the previous one. Non-finite `x` is
    /// treated as 0; `dt` must be finite and at least
    /// [`crate::MIN_DT`] (the caller guarantees it; non-finite state left by a violation is reset). The parameters
    /// must be finite and non-negative (sanitised settings guarantee it).
    pub fn step(&mut self, x: f64, dt: f64, min_cutoff: f64, beta: f64, d_cutoff: f64) -> f64 {
        // Self-heal: non-finite state (only reachable if a caller breaks the dt contract) would
        // otherwise stay NaN forever, so restart from rest instead.
        if !(self.x_hat.is_finite() && self.dx_hat.is_finite() && self.x_prev.is_finite()) {
            self.reset();
        }
        let x = if x.is_finite() { x } else { 0.0 };
        let dx = (x - self.x_prev) / dt;
        if !dx.is_finite() {
            // A jump too fast for the speed estimate to hold (a huge finite input over a tiny
            // dt): the cutoff would be unbounded, which passes the input through. Do that,
            // instead of letting the overflow throw the input away.
            *self = OneEuroFilter { x_hat: x, dx_hat: 0.0, x_prev: x };
            return x;
        }
        self.dx_hat += alpha(d_cutoff, dt) * (dx - self.dx_hat);
        let cutoff = min_cutoff + beta * self.dx_hat.abs();
        self.x_hat += alpha(cutoff, dt) * (x - self.x_hat);
        self.x_prev = x;
        if !(self.x_hat.is_finite() && self.dx_hat.is_finite()) {
            self.reset();
        }
        // Flush denormal tails so a long rest really is a fixed point.
        if x == 0.0 {
            if self.x_hat.abs() < DENORMAL_FLUSH {
                self.x_hat = 0.0;
            }
            if self.dx_hat.abs() < DENORMAL_FLUSH {
                self.dx_hat = 0.0;
            }
        }
        self.x_hat
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_overflowing_speed_passes_the_input_through() {
        let mut f = OneEuroFilter::new();
        // (1e308 - 0) / 1e-6 overflows to infinity; the finite input is kept, not reset to 0.
        assert_eq!(f.step(1e308, 1e-6, 2.0, 4.0, 1.0), 1e308);
        assert_eq!(f.value(), 1e308);
        // And the filter carries on from there.
        assert!(f.step(0.0, 1.0 / 60.0, 2.0, 4.0, 1.0).is_finite());
    }

    #[test]
    fn rest_is_a_fixed_point() {
        let mut f = OneEuroFilter::new();
        for _ in 0..1000 {
            assert_eq!(f.step(0.0, 1.0 / 60.0, 2.0, 4.0, 1.0), 0.0);
        }
    }

    #[test]
    fn step_response_is_monotone_and_converges() {
        let mut f = OneEuroFilter::new();
        let mut last = 0.0;
        for _ in 0..600 {
            let y = f.step(1.0, 1.0 / 60.0, 2.0, 4.0, 1.0);
            assert!((last..=1.0).contains(&y));
            last = y;
        }
        assert!((last - 1.0).abs() < 1e-6);
    }

    #[test]
    fn release_never_changes_sign_and_reaches_zero() {
        let mut f = OneEuroFilter::new();
        for _ in 0..60 {
            f.step(1.0, 1.0 / 60.0, 2.0, 4.0, 1.0);
        }
        for _ in 0..4000 {
            assert!(f.step(0.0, 1.0 / 60.0, 2.0, 4.0, 1.0) >= 0.0);
        }
        assert_eq!(f.value(), 0.0);
    }

    #[test]
    fn non_finite_state_self_heals() {
        let mut f = OneEuroFilter::new();
        f.x_hat = f64::NAN;
        f.dx_hat = f64::INFINITY;
        f.x_prev = f64::NAN;
        let y = f.step(1.0, 1.0 / 60.0, 2.0, 4.0, 1.0);
        assert!(y.is_finite() && y > 0.0, "{y}");
        for _ in 0..600 {
            assert!(f.step(1.0, 1.0 / 60.0, 2.0, 4.0, 1.0).is_finite());
        }
        assert!((f.value() - 1.0).abs() < 1e-6);
    }

    #[test]
    fn non_finite_input_is_rest() {
        let mut f = OneEuroFilter::new();
        assert!(f.step(f64::NAN, 0.01, 2.0, 4.0, 1.0).is_finite());
        assert!(f.step(f64::INFINITY, 0.01, 2.0, 4.0, 1.0).is_finite());
    }
}
