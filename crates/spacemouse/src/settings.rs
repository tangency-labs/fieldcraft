//! Serialisable settings with their defaults and hostile-value validation.
//!
//! Two entry points: [`Settings::validate`] rejects anything unusable (NaN, infinity, negative or
//! out-of-range numbers) and names the field; [`Settings::sanitised`] repairs it (non-finite
//! becomes the default, finite values are clamped). The processor always works on sanitised
//! settings, so a hostile preferences file can never produce a non-finite camera motion.
//!
//! Every default carries its origin: a design choice (stated as such), or a measurement on the
//! reference traces in `tests/fixtures/spacemouse-traces`. None is copied from another product.

use crate::lenient::{FromSeen, Lenient, LenientMap, from_seen_by_name};
use serde::{Deserialize, Deserializer, Serialize};
use std::fmt;

/// One value per output channel of a [`MotionCommand`](crate::MotionCommand).
///
/// Deserialisation (for `Channels<f64>` and `Channels<bool>`) is tolerant field by field like
/// [`Settings`]: a missing, wrongly typed or `null` channel takes the default (1.0 / `false`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Channels<T> {
    pub pan_x: T,
    pub pan_y: T,
    pub zoom: T,
    pub rot_x: T,
    pub rot_y: T,
    pub rot_z: T,
}

impl<T: Copy> Channels<T> {
    pub const fn splat(v: T) -> Self {
        Channels { pan_x: v, pan_y: v, zoom: v, rot_x: v, rot_y: v, rot_z: v }
    }

    /// `[pan_x, pan_y, zoom, rot_x, rot_y, rot_z]`.
    pub const fn to_array(self) -> [T; 6] {
        [self.pan_x, self.pan_y, self.zoom, self.rot_x, self.rot_y, self.rot_z]
    }

    pub const fn from_array(a: [T; 6]) -> Self {
        Channels { pan_x: a[0], pan_y: a[1], zoom: a[2], rot_x: a[3], rot_y: a[4], rot_z: a[5] }
    }
}

impl Default for Channels<bool> {
    /// All `false` (nothing inverted, nothing muted).
    fn default() -> Self {
        Channels::splat(false)
    }
}

impl Default for Channels<f64> {
    /// All 1.0 (unit gain).
    fn default() -> Self {
        Channels::splat(1.0)
    }
}

#[derive(Deserialize)]
#[serde(default, bound(deserialize = "T: FromSeen"))]
struct ChannelsRepr<T> {
    pan_x: Lenient<T>,
    pan_y: Lenient<T>,
    zoom: Lenient<T>,
    rot_x: Lenient<T>,
    rot_y: Lenient<T>,
    rot_z: Lenient<T>,
}

impl<T> Default for ChannelsRepr<T> {
    fn default() -> Self {
        ChannelsRepr {
            pan_x: Lenient::default(),
            pan_y: Lenient::default(),
            zoom: Lenient::default(),
            rot_x: Lenient::default(),
            rot_y: Lenient::default(),
            rot_z: Lenient::default(),
        }
    }
}

macro_rules! tolerant_channels {
    ($($t:ty),*) => {$(
        impl<'de> Deserialize<'de> for Channels<$t> {
            fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
                let r = ChannelsRepr::<$t>::deserialize(d)?;
                let def = Channels::<$t>::default();
                Ok(Channels {
                    pan_x: r.pan_x.0.unwrap_or(def.pan_x),
                    pan_y: r.pan_y.0.unwrap_or(def.pan_y),
                    zoom: r.zoom.0.unwrap_or(def.zoom),
                    rot_x: r.rot_x.0.unwrap_or(def.rot_x),
                    rot_y: r.rot_y.0.unwrap_or(def.rot_y),
                    rot_z: r.rot_z.0.unwrap_or(def.rot_z),
                })
            }
        }
    )*};
}
tolerant_channels!(f64, bool);

/// How the device axes map to the output channels.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AxisMapping {
    /// Twist turns the model (the default, "object" navigation): the model turns the way the cap
    /// turns. Twist = yaw about the vertical screen axis, tilt forward/back = pitch about the
    /// screen x axis, tilt left/right = roll about the view axis. Signs confirmed on a SpaceMouse
    /// Wireless (the reference traces and hands-on use).
    #[default]
    Physical,
    /// Tilt turns the model: the rotation axes used as screen axes with no remap (tilt
    /// left/right = turn about the vertical screen axis, tilt forward/back = pitch, twist = roll
    /// about the view axis). Translation is the same as `Physical`.
    TiltTurns,
}

impl AxisMapping {
    /// Which device axis drives each output channel, and with which sign: entry `c` (in
    /// [`Channels::to_array`] order) is `(axis, sign)` with `axis` an index into
    /// `[tx, ty, tz, rx, ry, rz]`, so channel `c` = `sign` × that axis.
    pub const fn sources(self) -> [(usize, f64); 6] {
        match self {
            AxisMapping::Physical => [(0, 1.0), (2, -1.0), (1, 1.0), (3, 1.0), (5, -1.0), (4, 1.0)],
            AxisMapping::TiltTurns => [(0, 1.0), (2, -1.0), (1, 1.0), (3, 1.0), (4, 1.0), (5, 1.0)],
        }
    }

    /// The channels `[pan_x, pan_y, zoom, rot_x, rot_y, rot_z]` for one device sample
    /// `[tx, ty, tz, rx, ry, rz]`.
    pub fn map(self, axes: [f64; 6]) -> [f64; 6] {
        self.sources().map(|(axis, sign)| sign * axes[axis])
    }
}

/// Dominant-axis mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DominantAxis {
    /// Every axis counts (default; recommended for general use).
    #[default]
    Off,
    /// Weak groups and axes are smoothly attenuated.
    Soft,
    /// Only the strongest axis moves.
    Strongest,
}

/// Motion locks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MotionLock {
    #[default]
    None,
    /// Only the three rotations act; pan and zoom are ignored.
    RotationOnly,
    /// Only pan and zoom act; rotations are ignored.
    PanOnly,
}

from_seen_by_name!(AxisMapping, DominantAxis, MotionLock);

/// Parameters of the 1 euro filter (Casiez et al., CHI 2012), see [`crate::OneEuroFilter`].
/// Deserialisation is tolerant field by field like [`Settings`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct SmoothingSettings {
    /// Off passes the dead-zoned value straight through (no lag, no noise rejection).
    pub enabled: bool,
    /// Cutoff at standstill, Hz. Lower = steadier and laggier. Default 2.0: a 80 ms time constant
    /// when the cap is nearly still, enough to hide the device noise floor.
    pub min_cutoff_hz: f64,
    /// Speed coefficient. Higher = less lag on fast moves. Default 4.0: a full-deflection ramp in
    /// 0.3 s (speed about 3 per second) lifts the cutoff to about 14 Hz, under 12 ms of lag.
    pub beta: f64,
    /// Cutoff of the speed estimate, Hz. Default 1.0, the value suggested in the paper.
    pub derivative_cutoff_hz: f64,
}

impl Default for SmoothingSettings {
    fn default() -> Self {
        SmoothingSettings { enabled: true, min_cutoff_hz: 2.0, beta: 4.0, derivative_cutoff_hz: 1.0 }
    }
}

#[derive(Default, Deserialize)]
#[serde(default)]
struct SmoothingRepr {
    enabled: Lenient<bool>,
    min_cutoff_hz: Lenient<f64>,
    beta: Lenient<f64>,
    derivative_cutoff_hz: Lenient<f64>,
}

impl<'de> Deserialize<'de> for SmoothingSettings {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let r = SmoothingRepr::deserialize(d)?;
        let def = SmoothingSettings::default();
        Ok(SmoothingSettings {
            enabled: r.enabled.0.unwrap_or(def.enabled),
            min_cutoff_hz: r.min_cutoff_hz.0.unwrap_or(def.min_cutoff_hz),
            beta: r.beta.0.unwrap_or(def.beta),
            derivative_cutoff_hz: r.derivative_cutoff_hz.0.unwrap_or(def.derivative_cutoff_hz),
        })
    }
}

/// Why a value was rejected by [`Settings::validate`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SettingsError {
    /// NaN or infinity.
    NotFinite(&'static str),
    /// Finite but outside `[min, max]` (this includes negative values).
    OutOfRange { field: &'static str, min: &'static str, max: &'static str },
}

impl fmt::Display for SettingsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SettingsError::NotFinite(n) => write!(f, "spacemouse setting `{n}` is not a finite number"),
            SettingsError::OutOfRange { field, min, max } => {
                write!(f, "spacemouse setting `{field}` must be between {min} and {max}")
            }
        }
    }
}

impl std::error::Error for SettingsError {}

/// All motion-processing settings.
///
/// Loading is tolerant **field by field**: a missing field,
/// a wrongly typed value, `null`, an unknown enum name (say, a mode written by a newer version)
/// or a list where a nested struct belongs falls back to that field's default and keeps every
/// other field; unknown fields are ignored. Preferences therefore survive version changes and
/// hand edits. Non-finite numbers are written by `serde_json` as `null`, which reads back as the
/// default, so any `Settings` survives its own JSON round trip. Out-of-range but well-typed
/// numbers load as they are; [`Settings::sanitised`] (applied by the processor) clamps them.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Settings {
    /// Overall speed multiplier, 0 to 10. Default 1.
    pub speed: f64,
    /// Dead zone as a fraction of full scale, 0 to 0.5. Default 0.05: a design choice, well above
    /// the noise floor measured at rest in the reference traces.
    pub dead_zone: f64,
    /// Response curve, 0 (linear) to 1 (cubic). Default 0.4: fine control near the centre while
    /// full deflection still reaches full speed. A design choice.
    pub curve: f64,
    /// Per-channel sensitivity, 0 to 10 each. Default 1.
    pub gain: Channels<f64>,
    /// Per-channel direction flip.
    pub invert: Channels<bool>,
    /// Per-channel disable (a muted channel is always 0).
    pub muted: Channels<bool>,
    /// Rotation-only / pan-only lock.
    pub lock: MotionLock,
    /// Dominant-axis mode. Default off.
    pub dominant: DominantAxis,
    /// Soft-dominance threshold ratio, 0.05 to 0.9. Default 0.5: a design choice (attenuation
    /// starts when a group is under half the strongest).
    pub dominance_threshold: f64,
    /// Device-axis to channel mapping. Default [`AxisMapping::Physical`] (twist turns the model).
    pub mapping: AxisMapping,
    /// Smoothing filter.
    pub smoothing: SmoothingSettings,
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            speed: 1.0,
            dead_zone: 0.05,
            curve: 0.4,
            gain: Channels::splat(1.0),
            invert: Channels::splat(false),
            muted: Channels::splat(false),
            lock: MotionLock::None,
            dominant: DominantAxis::Off,
            dominance_threshold: 0.5,
            mapping: AxisMapping::Physical,
            smoothing: SmoothingSettings::default(),
        }
    }
}

#[derive(Default, Deserialize)]
#[serde(default)]
struct SettingsRepr {
    speed: Lenient<f64>,
    dead_zone: Lenient<f64>,
    curve: Lenient<f64>,
    gain: LenientMap<Channels<f64>>,
    invert: LenientMap<Channels<bool>>,
    muted: LenientMap<Channels<bool>>,
    lock: Lenient<MotionLock>,
    dominant: Lenient<DominantAxis>,
    dominance_threshold: Lenient<f64>,
    mapping: Lenient<AxisMapping>,
    smoothing: LenientMap<SmoothingSettings>,
}

impl<'de> Deserialize<'de> for Settings {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let r = SettingsRepr::deserialize(d)?;
        let def = Settings::default();
        Ok(Settings {
            speed: r.speed.0.unwrap_or(def.speed),
            dead_zone: r.dead_zone.0.unwrap_or(def.dead_zone),
            curve: r.curve.0.unwrap_or(def.curve),
            gain: r.gain.0.unwrap_or(def.gain),
            invert: r.invert.0.unwrap_or(def.invert),
            muted: r.muted.0.unwrap_or(def.muted),
            lock: r.lock.0.unwrap_or(def.lock),
            dominant: r.dominant.0.unwrap_or(def.dominant),
            dominance_threshold: r.dominance_threshold.0.unwrap_or(def.dominance_threshold),
            mapping: r.mapping.0.unwrap_or(def.mapping),
            smoothing: r.smoothing.0.unwrap_or(def.smoothing),
        })
    }
}

/// A numeric field with its default and legal range.
struct Field<'a> {
    name: &'static str,
    value: &'a mut f64,
    default: f64,
    min: f64,
    max: f64,
    min_text: &'static str,
    max_text: &'static str,
}

impl Settings {
    fn fields(&mut self) -> Vec<Field<'_>> {
        let d = Settings::default();
        let mut v = Vec::with_capacity(16);
        macro_rules! f {
            ($name:expr, $val:expr, $def:expr, $min:expr, $max:expr, $mint:expr, $maxt:expr) => {
                v.push(Field { name: $name, value: $val, default: $def, min: $min, max: $max, min_text: $mint, max_text: $maxt })
            };
        }
        f!("speed", &mut self.speed, d.speed, 0.0, 10.0, "0", "10");
        f!("dead_zone", &mut self.dead_zone, d.dead_zone, 0.0, 0.5, "0", "0.5");
        f!("curve", &mut self.curve, d.curve, 0.0, 1.0, "0", "1");
        f!("dominance_threshold", &mut self.dominance_threshold, d.dominance_threshold, 0.05, 0.9, "0.05", "0.9");
        f!("gain.pan_x", &mut self.gain.pan_x, 1.0, 0.0, 10.0, "0", "10");
        f!("gain.pan_y", &mut self.gain.pan_y, 1.0, 0.0, 10.0, "0", "10");
        f!("gain.zoom", &mut self.gain.zoom, 1.0, 0.0, 10.0, "0", "10");
        f!("gain.rot_x", &mut self.gain.rot_x, 1.0, 0.0, 10.0, "0", "10");
        f!("gain.rot_y", &mut self.gain.rot_y, 1.0, 0.0, 10.0, "0", "10");
        f!("gain.rot_z", &mut self.gain.rot_z, 1.0, 0.0, 10.0, "0", "10");
        let s = SmoothingSettings::default();
        f!("smoothing.min_cutoff_hz", &mut self.smoothing.min_cutoff_hz, s.min_cutoff_hz, 0.05, 50.0, "0.05", "50");
        f!("smoothing.beta", &mut self.smoothing.beta, s.beta, 0.0, 100.0, "0", "100");
        f!("smoothing.derivative_cutoff_hz", &mut self.smoothing.derivative_cutoff_hz, s.derivative_cutoff_hz, 0.05, 50.0, "0.05", "50");
        v
    }

    /// Reject unusable values: NaN, infinity, negative or out-of-range numbers. Returns the first
    /// offending field.
    pub fn validate(&self) -> Result<(), SettingsError> {
        let mut copy = *self;
        for f in copy.fields() {
            let x = *f.value;
            if !x.is_finite() {
                return Err(SettingsError::NotFinite(f.name));
            }
            if x < f.min || x > f.max {
                return Err(SettingsError::OutOfRange { field: f.name, min: f.min_text, max: f.max_text });
            }
        }
        Ok(())
    }

    /// Repair hostile values: non-finite numbers take their default, finite ones are clamped into
    /// range. The result always passes [`validate`](Self::validate).
    #[must_use]
    pub fn sanitised(mut self) -> Settings {
        for f in self.fields() {
            let x = *f.value;
            *f.value = if x.is_finite() { x.clamp(f.min, f.max) } else { f.default };
        }
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_are_valid_and_round_trip() {
        let s = Settings::default();
        assert_eq!(s.validate(), Ok(()));
        let json = serde_json::to_string(&s).unwrap();
        assert_eq!(serde_json::from_str::<Settings>(&json).unwrap(), s);
    }

    #[test]
    fn missing_and_unknown_fields_are_tolerated() {
        let s: Settings = serde_json::from_str(r#"{"speed": 2.0, "future_option": 7}"#).unwrap();
        assert_eq!(s.speed, 2.0);
        assert_eq!(s.dead_zone, Settings::default().dead_zone);
        let s: Settings = serde_json::from_str(r#"{"invert": {"zoom": true}}"#).unwrap();
        assert!(s.invert.zoom && !s.invert.pan_x);
        let s: Settings = serde_json::from_str(r#"{"gain": {"zoom": 3.0}}"#).unwrap();
        assert_eq!((s.gain.zoom, s.gain.pan_x), (3.0, 1.0));
    }

    #[test]
    fn hostile_values_fall_back_field_by_field() {
        let expected = Settings { curve: 0.9, ..Settings::default() };
        for text in [
            r#"{"speed": "fast", "curve": 0.9}"#,
            r#"{"dead_zone": null, "curve": 0.9}"#,
            r#"{"speed": [1, [2]], "curve": 0.9}"#,
            r#"{"speed": {"a": {"b": 1}}, "curve": 0.9}"#,
            r#"{"gain": 3, "curve": 0.9}"#,
            r#"{"gain": null, "curve": 0.9}"#,
            r#"{"muted": {"zoom": "yes"}, "curve": 0.9}"#,
            r#"{"smoothing": [], "curve": 0.9}"#,
            r#"{"smoothing": {"enabled": 1}, "curve": 0.9}"#,
            r#"{"lock": "zoom_only", "dominant": 7, "mapping": null, "curve": 0.9}"#,
            r#"{"invert": {"pan_x": null}, "curve": 0.9}"#,
        ] {
            let s: Settings = serde_json::from_str(text).unwrap_or_else(|e| panic!("{text}: {e}"));
            assert_eq!(s, expected, "{text}");
        }
        // Good values next to bad ones are kept, also inside nested structs.
        let s: Settings = serde_json::from_str(r#"{"gain": {"zoom": "x", "pan_x": 2}, "smoothing": {"beta": "x", "min_cutoff_hz": 3}}"#).unwrap();
        assert_eq!((s.gain.zoom, s.gain.pan_x), (1.0, 2.0));
        assert_eq!((s.smoothing.beta, s.smoothing.min_cutoff_hz), (4.0, 3.0));
        // A broken document still fails.
        assert!(serde_json::from_str::<Settings>(r#"{"speed": 1,"#).is_err());
    }

    #[test]
    fn non_finite_values_round_trip_as_defaults() {
        let mut s = Settings { speed: f64::NAN, curve: 0.9, ..Settings::default() };
        s.gain.zoom = f64::INFINITY;
        s.smoothing.beta = f64::NEG_INFINITY;
        let text = serde_json::to_string(&s).unwrap();
        let back: Settings = serde_json::from_str(&text).unwrap();
        assert_eq!(back, Settings { curve: 0.9, ..Settings::default() });
    }

    #[test]
    fn enums_use_snake_case() {
        let s: Settings = serde_json::from_str(r#"{"mapping":"tilt_turns","lock":"rotation_only","dominant":"strongest"}"#).unwrap();
        assert_eq!(s.mapping, AxisMapping::TiltTurns);
        assert_eq!(s.lock, MotionLock::RotationOnly);
        assert_eq!(s.dominant, DominantAxis::Strongest);
    }

    #[test]
    fn hostile_values_are_rejected_and_repaired() {
        let hostile = [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.0, 1e300, -1e300];
        for bad in hostile {
            let mut cases: Vec<Settings> = Vec::new();
            for i in 0..13 {
                let mut s = Settings::default();
                match i {
                    0 => s.speed = bad,
                    1 => s.dead_zone = bad,
                    2 => s.curve = bad,
                    3 => s.dominance_threshold = bad,
                    4 => s.gain.pan_x = bad,
                    5 => s.gain.pan_y = bad,
                    6 => s.gain.zoom = bad,
                    7 => s.gain.rot_x = bad,
                    8 => s.gain.rot_y = bad,
                    9 => s.gain.rot_z = bad,
                    10 => s.smoothing.min_cutoff_hz = bad,
                    11 => s.smoothing.beta = bad,
                    _ => s.smoothing.derivative_cutoff_hz = bad,
                }
                cases.push(s);
            }
            for s in cases {
                assert!(s.validate().is_err(), "{s:?}");
                let fixed = s.sanitised();
                assert_eq!(fixed.validate(), Ok(()), "{fixed:?}");
            }
        }
    }

    #[test]
    fn sanitise_clamps_finite_and_defaults_non_finite() {
        let s = Settings { speed: 1e9, dead_zone: f64::NAN, curve: -3.0, ..Settings::default() };
        let f = s.sanitised();
        assert_eq!(f.speed, 10.0);
        assert_eq!(f.dead_zone, Settings::default().dead_zone);
        assert_eq!(f.curve, 0.0);
    }

    #[test]
    fn error_names_the_field() {
        let mut s = Settings::default();
        s.smoothing.beta = f64::NAN;
        assert_eq!(s.validate(), Err(SettingsError::NotFinite("smoothing.beta")));
        assert!(s.validate().unwrap_err().to_string().contains("smoothing.beta"));
        s.smoothing.beta = -1.0;
        assert!(matches!(s.validate(), Err(SettingsError::OutOfRange { field: "smoothing.beta", .. })));
    }

    #[test]
    fn sanitise_is_idempotent_and_keeps_valid_settings() {
        let s = Settings { speed: 2.5, ..Settings::default() };
        assert_eq!(s.sanitised(), s);
    }
}
