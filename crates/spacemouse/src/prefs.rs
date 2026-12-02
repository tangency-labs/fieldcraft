//! The user's 3D-mouse preferences: the motion [`Settings`] plus the two values that belong to the
//! device rather than to the motion (whether to read a device at all, and its full scale).
//!
//! The JSON form is flat: `enabled`, `full_scale` and every [`Settings`] field side by side
//! (`{"enabled": true, "full_scale": 350, "buttons": {"1": "fit"}, "speed": 1, "gain": {...}, ...}`), which is the shape
//! the preferences file keeps and the `view.spacemouse.*` commands read and write. Loading is
//! tolerant field by field exactly like [`Settings`]: a wrong, missing or unknown value falls back
//! to that field's default and keeps every other one.

use crate::DEFAULT_FULL_SCALE_COUNTS;
use crate::buttons::ButtonMap;
use crate::lenient::Lenient;
use crate::settings::{Settings, SettingsError};
use serde::{Deserialize, Deserializer, Serialize};

/// Smallest full scale accepted, in raw counts. Below it a light touch would already read as a
/// full shove (the noise floor of the measured receiver is a few counts).
pub const MIN_FULL_SCALE_COUNTS: f64 = 50.0;

/// Largest full scale accepted, in raw counts: well over five times the 350 counts measured on a
/// SpaceMouse Wireless, so it is headroom for other devices, not a limit one is expected to reach.
/// A design choice.
pub const MAX_FULL_SCALE_COUNTS: f64 = 2000.0;

/// Everything the app remembers about the 3D mouse.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct DevicePrefs {
    /// Read a device at all. Off means the app opens no device (no reader thread).
    pub enabled: bool,
    /// Raw counts that read as full deflection, [`MIN_FULL_SCALE_COUNTS`] to
    /// [`MAX_FULL_SCALE_COUNTS`]. Default [`DEFAULT_FULL_SCALE_COUNTS`] (measured).
    pub full_scale: f64,
    /// The user's button choices over the device's defaults ([`ButtonMap`]); empty by default.
    pub buttons: ButtonMap,
    /// The motion processing.
    #[serde(flatten)]
    pub motion: Settings,
}

impl Default for DevicePrefs {
    fn default() -> Self {
        DevicePrefs { enabled: true, full_scale: DEFAULT_FULL_SCALE_COUNTS, buttons: ButtonMap::EMPTY, motion: Settings::default() }
    }
}

#[derive(Deserialize)]
struct DevicePrefsRepr {
    #[serde(default)]
    enabled: Lenient<bool>,
    #[serde(default)]
    full_scale: Lenient<f64>,
    #[serde(default)]
    buttons: ButtonMap,
    #[serde(flatten)]
    motion: Settings,
}

impl<'de> Deserialize<'de> for DevicePrefs {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let r = DevicePrefsRepr::deserialize(d)?;
        let def = DevicePrefs::default();
        Ok(DevicePrefs {
            enabled: r.enabled.0.unwrap_or(def.enabled),
            full_scale: r.full_scale.0.unwrap_or(def.full_scale),
            buttons: r.buttons,
            motion: r.motion,
        })
    }
}

impl DevicePrefs {
    /// Reject unusable values (see [`Settings::validate`]); `full_scale` must be a finite number
    /// of counts in range.
    pub fn validate(&self) -> Result<(), SettingsError> {
        if !self.full_scale.is_finite() {
            return Err(SettingsError::NotFinite("full_scale"));
        }
        if !(MIN_FULL_SCALE_COUNTS..=MAX_FULL_SCALE_COUNTS).contains(&self.full_scale) {
            return Err(SettingsError::OutOfRange { field: "full_scale", min: "50", max: "2000" });
        }
        self.motion.validate()
    }

    /// Repair hostile values: non-finite numbers take their default, finite ones are clamped. The
    /// result always passes [`validate`](Self::validate).
    #[must_use]
    pub fn sanitised(self) -> DevicePrefs {
        let full_scale =
            if self.full_scale.is_finite() { self.full_scale.clamp(MIN_FULL_SCALE_COUNTS, MAX_FULL_SCALE_COUNTS) } else { DEFAULT_FULL_SCALE_COUNTS };
        DevicePrefs { enabled: self.enabled, full_scale, buttons: self.buttons, motion: self.motion.sanitised() }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{AxisMapping, DominantAxis};

    #[test]
    fn defaults_round_trip_flat() {
        let p = DevicePrefs::default();
        assert_eq!(p.validate(), Ok(()));
        let v = serde_json::to_value(p).unwrap();
        assert_eq!(v["enabled"], true);
        assert_eq!(v["full_scale"], 350.0);
        assert_eq!(v["speed"], 1.0, "motion settings sit beside enabled: {v}");
        assert!(v.get("motion").is_none());
        assert_eq!(v["buttons"], serde_json::json!({}));
        assert_eq!(serde_json::from_value::<DevicePrefs>(v).unwrap(), p);
    }

    #[test]
    fn bad_fields_fall_back_one_by_one() {
        let p: DevicePrefs = serde_json::from_str(
            r#"{"enabled": "nope", "full_scale": 500, "speed": "x", "curve": 0.9, "mapping": "tilt_turns", "dominant": "loudest", "future": 1}"#,
        )
        .unwrap();
        assert!(p.enabled, "a wrong enabled is the default");
        assert_eq!(p.full_scale, 500.0);
        assert_eq!(p.motion.speed, 1.0);
        assert_eq!(p.motion.curve, 0.9);
        assert_eq!(p.motion.mapping, AxisMapping::TiltTurns);
        assert_eq!(p.motion.dominant, DominantAxis::Off);
        let p: DevicePrefs = serde_json::from_str(r#"{"enabled": false, "full_scale": null, "gain": [1]}"#).unwrap();
        assert_eq!((p.enabled, p.full_scale, p.motion.gain.zoom), (false, 350.0, 1.0));
        assert_eq!(serde_json::from_str::<DevicePrefs>("{}").unwrap(), DevicePrefs::default());
        // Buttons: a bad entry is dropped, the good ones and every other field kept.
        let p: DevicePrefs = serde_json::from_str(r#"{"speed": 2, "buttons": {"1": "view_top", "2": "warp", "40": "fit"}}"#).unwrap();
        assert_eq!(p.buttons.iter().collect::<Vec<_>>(), [(1, crate::ButtonAction::ViewTop)]);
        assert_eq!(p.motion.speed, 2.0);
        let p: DevicePrefs = serde_json::from_str(r#"{"speed": 2, "buttons": "all"}"#).unwrap();
        assert_eq!((p.buttons, p.motion.speed), (ButtonMap::EMPTY, 2.0));
    }

    #[test]
    fn full_scale_is_validated_and_repaired() {
        for bad in [f64::NAN, f64::INFINITY, -1.0, 0.0, 49.0, 2001.0, 1e300] {
            let p = DevicePrefs { full_scale: bad, ..DevicePrefs::default() };
            let e = p.validate().unwrap_err();
            assert!(e.to_string().contains("full_scale"), "{e}");
            assert_eq!(p.sanitised().validate(), Ok(()));
        }
        assert_eq!(DevicePrefs { full_scale: f64::NAN, ..DevicePrefs::default() }.sanitised().full_scale, 350.0);
        assert_eq!(DevicePrefs { full_scale: 1e9, ..DevicePrefs::default() }.sanitised().full_scale, 2000.0);
        let mut p = DevicePrefs::default();
        p.motion.speed = -1.0;
        assert!(p.validate().unwrap_err().to_string().contains("speed"));
    }
}
