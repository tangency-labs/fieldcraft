//! Motion processing for a six-degree-of-freedom 3D mouse (SpaceMouse-class devices).
//!
//! This crate is pure and deterministic: no I/O, no clocks, no UI or camera types, no `unsafe`,
//! and it builds on wasm32. The caller feeds one [`RawAxes`] sample and the elapsed time since
//! the previous call to [`MotionProcessor::process`] and gets back a [`MotionCommand`]: pan,
//! zoom and rotation amounts already multiplied by the elapsed time, ready to be applied to any
//! camera.
//!
//! # Pipeline
//!
//! For every call, in this order:
//!
//! 1. **Sanitise**: non-finite axis values become 0, the rest is clamped to +-[`MAX_AXIS`].
//! 2. **Smooth** each axis with the 1 euro filter (see [`OneEuroFilter`]).
//! 3. **Dead zone**, radial per group: the translation (tx, ty, tz) and the rotation (rx, ry, rz)
//!    are each a vector `v` that is exactly zero while `|v| <= dz` and otherwise scaled by
//!    `(|v| - dz) / (1 - dz) / |v|` (see [`radial_dead_zone`]). Continuous at the edge (no jump),
//!    odd-symmetric and direction-preserving; a diagonal push counts by its length, not by its
//!    largest component.
//! 4. **Locks**: rotation-only or pan-only zero the other group before anything compares them.
//! 5. **Dominant axis** (off by default): soft attenuation of weak groups/axes, or strongest
//!    axis only.
//! 6. **Response curve**, a blend from linear to cubic.
//! 7. **Mapping** from device axes to camera-agnostic channels (twist turns the model, or tilt
//!    left/right turns it: [`AxisMapping`]), then per-channel enable, invert, gain, master speed
//!    and `dt`.
//!
//! The smoothing runs *before* the dead zone on purpose: the dead zone then makes the output
//! exactly zero at rest (a filtered value below the dead zone is exactly 0 after rescaling), so
//! an idle or noisy-but-untouched cap can never creep the camera, and the tail after release
//! decays continuously to exactly zero without ever changing sign.
//!
//! Switching smoothing off leaves the filters unstepped; switching it back on re-seeds them with
//! the next sample (see [`MotionProcessor::set_settings`]), so stale state never replays.
//!
//! # Frame-rate independence
//!
//! Every time-dependent step uses the exact exponential smoothing factor
//! `1 - exp(-2 pi fc dt)` (not the first-order approximation `1 / (1 + tau / dt)` printed in
//! the paper), and the output is a per-second rate multiplied by the clamped `dt`. The integrated
//! motion of the same input trace therefore agrees between 30, 60 and 144 Hz and with jittered
//! frame times (see `tests/frame_rate.rs` for the measured figures). `dt` is clamped to
//! [`MAX_DT`] so a stalled frame cannot fling the camera; `dt` below [`MIN_DT`] (zero, negative,
//! denormal or NaN) yields no motion and leaves the filter state untouched.
//!
//! # Units
//!
//! Axis values are normalised so that 1.0 is a firm push or tilt (see
//! [`DEFAULT_FULL_SCALE_COUNTS`]). A [`MotionCommand`] field of 1.0 is "full deflection held for
//! one second at sensitivity 1"; the integrating code decides what that is in pixels, radians or
//! a zoom exponent.
//!
//! # References
//!
//! * G. Casiez, N. Roussel, D. Vogel. "1 euro filter: a simple speed-based low-pass filter for
//!   noisy input in interactive systems." Proc. ACM CHI 2012, pp. 2527-2530.
//!   <https://doi.org/10.1145/2207676.2208639>
//! * Defaults (dead zone 0.05, dominance threshold 0.5) are design choices; the full scale of
//!   350 counts and the cross-axis leaks the tests use are measured in the reference traces
//!   (`tests/fixtures/spacemouse-traces`, a SpaceMouse Wireless on a Universal Receiver). No
//!   value is taken from any other product or SDK.

mod buttons;
mod filter;
mod lenient;
mod prefs;
mod processor;
mod settings;
mod shape;

pub use buttons::{ButtonAction, ButtonDefaults, ButtonError, ButtonMap, MAX_BUTTON, presses};
pub use filter::OneEuroFilter;
pub use prefs::{DevicePrefs, MAX_FULL_SCALE_COUNTS, MIN_FULL_SCALE_COUNTS};
pub use processor::MotionProcessor;
pub use settings::{AxisMapping, Channels, DominantAxis, MotionLock, Settings, SettingsError, SmoothingSettings};
pub use shape::{MAX_DEAD_ZONE, dead_zone, radial_dead_zone, response_curve};

/// Largest magnitude accepted from a device axis (and produced per axis by the curve). A firm
/// push peaks around 0.8 to 1.2 of full scale on the measured device; the headroom keeps a hard
/// shove meaningful without allowing a runaway value.
pub const MAX_AXIS: f64 = 1.5;

/// Longest elapsed time honoured per call, in seconds. Longer gaps (a stalled frame, a debugger
/// pause) are treated as this long.
pub const MAX_DT: f64 = 0.1;

/// Shortest elapsed time honoured per call, in seconds. A shorter `dt` (zero, negative, denormal,
/// NaN) is no motion with the state untouched: dividing a sample step by a denormal `dt` overflows
/// the derivative estimate to infinity and would poison the filter. One microsecond is far below
/// any real frame time (even 10 kHz polling is 100 us).
pub const MIN_DT: f64 = 1e-6; // unit-factors: 1 µs in seconds, the frame time's unit (SI)

/// Full deflection in counts, measured on the device: a SpaceMouse Wireless (via the Universal
/// Receiver, 256f:c652) reaches 350 counts on every axis in the reference traces
/// (`tests/fixtures/spacemouse-traces`), pushed to its stop. Other devices
/// may differ, so the full scale stays a per-device setting; this is the default.
pub const DEFAULT_FULL_SCALE_COUNTS: f64 = 350.0;

/// One sample of the six device axes in the *device frame*, normalised so 1.0 is a firm
/// deflection. Translation: `tx` right, `ty` toward the user, `tz` down. Rotation: right-handed
/// about those axes. Values need not be pre-clamped; non-finite values count as 0.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct RawAxes {
    pub tx: f64,
    pub ty: f64,
    pub tz: f64,
    pub rx: f64,
    pub ry: f64,
    pub rz: f64,
}

impl RawAxes {
    /// All axes at rest.
    pub const ZERO: RawAxes = RawAxes { tx: 0.0, ty: 0.0, tz: 0.0, rx: 0.0, ry: 0.0, rz: 0.0 };

    /// Build from `[tx, ty, tz, rx, ry, rz]`.
    pub const fn from_array(a: [f64; 6]) -> Self {
        RawAxes { tx: a[0], ty: a[1], tz: a[2], rx: a[3], ry: a[4], rz: a[5] }
    }

    /// The axes as `[tx, ty, tz, rx, ry, rz]`.
    pub const fn to_array(self) -> [f64; 6] {
        [self.tx, self.ty, self.tz, self.rx, self.ry, self.rz]
    }

    /// Normalise raw integer counts by a per-device full scale. A non-finite or non-positive
    /// `full_scale` falls back to [`DEFAULT_FULL_SCALE_COUNTS`].
    pub fn from_counts(counts: [i16; 6], full_scale: f64) -> Self {
        let fs = if full_scale.is_finite() && full_scale > 0.0 { full_scale } else { DEFAULT_FULL_SCALE_COUNTS };
        let mut a = [0.0; 6];
        for (o, c) in a.iter_mut().zip(counts) {
            *o = f64::from(c) / fs;
        }
        RawAxes::from_array(a)
    }
}

/// Camera-agnostic motion for one frame (per-second rates already multiplied by `dt`).
///
/// Screen frame: x right, y up, z toward the viewer. Rotations are right-handed and describe how
/// the *model* turns ("the object turns the way the cap turns", object mode).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct MotionCommand {
    /// Model moves right (+) / left (-).
    pub pan_x: f64,
    /// Model moves up (+) / down (-).
    pub pan_y: f64,
    /// Model gets larger (+, cap pulled back) / smaller (-, cap pushed forward). An exponent-like
    /// quantity: apply as `factor = exp(zoom * k)` so the speed is proportional to the distance.
    pub zoom: f64,
    /// Rotation about the screen x axis (pitch). Negative = top of the model tips away (cap
    /// tilted forward).
    pub rot_x: f64,
    /// Rotation about the screen y axis (turntable yaw when the camera has a vertical axis).
    /// Negative = clockwise seen from above (cap twisted clockwise).
    pub rot_y: f64,
    /// Rotation about the view axis (roll). A camera without roll may ignore it.
    pub rot_z: f64,
}

impl MotionCommand {
    /// No motion.
    pub const ZERO: MotionCommand = MotionCommand { pan_x: 0.0, pan_y: 0.0, zoom: 0.0, rot_x: 0.0, rot_y: 0.0, rot_z: 0.0 };

    /// True if every component is exactly zero.
    pub fn is_zero(&self) -> bool {
        *self == Self::ZERO
    }

    /// The command as `[pan_x, pan_y, zoom, rot_x, rot_y, rot_z]`.
    pub const fn to_array(self) -> [f64; 6] {
        [self.pan_x, self.pan_y, self.zoom, self.rot_x, self.rot_y, self.rot_z]
    }

    /// Component-wise accumulate (for integrating a trace).
    pub fn add(&mut self, o: &MotionCommand) {
        self.pan_x += o.pan_x;
        self.pan_y += o.pan_y;
        self.zoom += o.zoom;
        self.rot_x += o.rot_x;
        self.rot_y += o.rot_y;
        self.rot_z += o.rot_z;
    }
}
