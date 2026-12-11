//! The stateful motion processor: sample + settings + elapsed time in, motion command out.

use crate::filter::OneEuroFilter;
use crate::shape::{apply_dominance, radial_dead_zone, response_curve};
use crate::{Channels, MAX_AXIS, MAX_DT, MIN_DT, MotionCommand, MotionLock, RawAxes, Settings};

/// Turns raw 3D-mouse samples into [`MotionCommand`]s. Holds only the smoothing state; all
/// behaviour is a deterministic function of the sample history, the settings and `dt`.
#[derive(Debug, Clone)]
pub struct MotionProcessor {
    settings: Settings,
    filters: [OneEuroFilter; 6],
    /// Set when smoothing is switched back on: the next processed sample seeds the filters with
    /// itself, so stale state from before the switch can never replay.
    reseed: bool,
    /// Channels the view cannot show (a turntable camera has no roll): always 0, and their device
    /// axes take no part in the dominant-axis choice. Not a setting: the view says it.
    unsupported: Channels<bool>,
}

impl Default for MotionProcessor {
    fn default() -> Self {
        Self::new(Settings::default())
    }
}

impl MotionProcessor {
    /// A processor at rest. Hostile settings are repaired with [`Settings::sanitised`].
    pub fn new(settings: Settings) -> Self {
        MotionProcessor {
            settings: settings.sanitised(),
            filters: [const { OneEuroFilter::new() }; 6],
            reseed: false,
            unsupported: Channels::splat(false),
        }
    }

    /// The settings in effect (always sanitised).
    pub fn settings(&self) -> &Settings {
        &self.settings
    }

    /// Replace the settings (sanitised). The smoothing state is kept so changes apply live
    /// without a jump.
    ///
    /// While smoothing is off the filters are not stepped, so their state goes stale. Switching
    /// smoothing back on therefore re-seeds every filter with the next sample (value = that
    /// sample, speed estimate = 0): the output continues from the unsmoothed value it had, with no
    /// phantom motion at rest and no jump or reversal while the cap is moving.
    pub fn set_settings(&mut self, settings: Settings) {
        let settings = settings.sanitised();
        if settings.smoothing.enabled && !self.settings.smoothing.enabled {
            self.reseed = true;
        }
        self.settings = settings;
    }

    /// The channels the view cannot show: they always come out 0, and the device axes that feed
    /// them neither move the view nor win the dominant-axis choice over an axis that does. A
    /// channel the view can show again starts from rest: its filter still holds what the cap did
    /// while it was dropped, which would otherwise come out as motion nobody made now. The other
    /// channels keep their smoothing.
    pub fn set_unsupported_channels(&mut self, unsupported: Channels<bool>) {
        let (was, now) = (self.unsupported.to_array(), unsupported.to_array());
        // The filters smooth the device axes: reset the axis that feeds each channel switched on.
        for (c, (axis, _)) in self.settings.mapping.sources().into_iter().enumerate() {
            if was.get(c).copied().unwrap_or(false)
                && !now.get(c).copied().unwrap_or(true)
                && let Some(f) = self.filters.get_mut(axis)
            {
                f.reset();
            }
        }
        self.unsupported = unsupported;
    }

    /// Back to rest (e.g. when the device disconnects or the viewport loses focus). A re-seed
    /// still pending (smoothing switched back on, no sample since) is kept, so the next sample
    /// still seeds the filters with itself.
    pub fn reset(&mut self) {
        for f in &mut self.filters {
            f.reset();
        }
    }

    /// Process one sample taken `dt` seconds after the previous call.
    ///
    /// `dt` is clamped to [`MAX_DT`]; `dt` below [`MIN_DT`] (zero, negative, denormal), NaN or infinite yields
    /// [`MotionCommand::ZERO`] and leaves the state untouched. Call it every frame, including
    /// with all-zero axes while the cap is at rest, so the smoothing tail decays in real time.
    pub fn process(&mut self, raw: RawAxes, dt: f64) -> MotionCommand {
        if !dt.is_finite() || dt < MIN_DT {
            return MotionCommand::ZERO;
        }
        let dt = dt.min(MAX_DT);
        let s = &self.settings;

        // 1-2. Sanitise and smooth.
        let reseed = std::mem::take(&mut self.reseed) && s.smoothing.enabled;
        let mut v = raw.to_array();
        for (x, f) in v.iter_mut().zip(self.filters.iter_mut()) {
            let clean = if x.is_finite() { x.clamp(-MAX_AXIS, MAX_AXIS) } else { 0.0 };
            *x = if s.smoothing.enabled {
                if reseed {
                    f.seed(clean);
                }
                f.step(clean, dt, s.smoothing.min_cutoff_hz, s.smoothing.beta, s.smoothing.derivative_cutoff_hz)
            } else {
                clean
            };
        }

        // 3. Radial dead zone per group (translation, rotation) with rescale.
        let t = radial_dead_zone([v[0], v[1], v[2]], s.dead_zone);
        let r = radial_dead_zone([v[3], v[4], v[5]], s.dead_zone);
        // Not clipped yet: the dominant-axis choice (step 5) compares the shaped values, and
        // clipping first could make two axes tie at the clip.
        v = [t[0], t[1], t[2], r[0], r[1], r[2]];

        // 4. Locks.
        match s.lock {
            MotionLock::None => {}
            MotionLock::RotationOnly => v[0..3].fill(0.0),
            MotionLock::PanOnly => v[3..6].fill(0.0),
        }

        // 4b. A device axis that only feeds a channel the view cannot show (or one that is
        // muted) is dropped here, so it cannot win the dominant-axis choice and suppress an axis
        // that moves the view. It still counts in the radial dead zone (step 3): the dead zone
        // measures how far the cap is deflected, and muting one channel leaves every other
        // channel exactly as it was.
        let (muted, unsupported) = (s.muted.to_array(), self.unsupported.to_array());
        for (c, (axis, _)) in s.mapping.sources().into_iter().enumerate() {
            if (muted.get(c).copied().unwrap_or(false) || unsupported.get(c).copied().unwrap_or(false))
                && let Some(x) = v.get_mut(axis)
            {
                *x = 0.0;
            }
        }

        // 5. Dominant axis.
        apply_dominance(&mut v, s.dominant, s.dominance_threshold);

        // 6. Clip, then the response curve.
        for x in &mut v {
            *x = response_curve(x.clamp(-MAX_AXIS, MAX_AXIS), s.curve);
        }

        // 7. Map device axes to channels [pan_x, pan_y, zoom, rot_x, rot_y, rot_z].
        let mut ch = s.mapping.map(v);
        let (invert, gain) = (s.invert.to_array(), s.gain.to_array());
        for (i, c) in ch.iter_mut().enumerate() {
            *c = if muted[i] || unsupported[i] {
                0.0
            } else {
                let sign = if invert[i] { -1.0 } else { 1.0 };
                *c * sign * gain[i] * s.speed * dt
            };
        }
        let [pan_x, pan_y, zoom, rot_x, rot_y, rot_z] = ch;
        MotionCommand { pan_x, pan_y, zoom, rot_x, rot_y, rot_z }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{AxisMapping, Channels, DEFAULT_FULL_SCALE_COUNTS, DominantAxis, SmoothingSettings};

    const DT: f64 = 1.0 / 60.0;

    fn run(p: &mut MotionProcessor, raw: RawAxes, frames: usize) -> MotionCommand {
        let mut total = MotionCommand::ZERO;
        for _ in 0..frames {
            total.add(&p.process(raw, DT));
        }
        total
    }

    fn no_smoothing() -> Settings {
        Settings { smoothing: SmoothingSettings { enabled: false, ..SmoothingSettings::default() }, ..Settings::default() }
    }

    fn axis(i: usize, v: f64) -> RawAxes {
        let mut a = [0.0; 6];
        a[i] = v;
        RawAxes::from_array(a)
    }

    #[test]
    fn rest_is_exactly_zero_for_a_minute() {
        let mut p = MotionProcessor::default();
        let t = run(&mut p, RawAxes::ZERO, 60 * 60);
        assert!(t.is_zero());
    }

    #[test]
    fn noise_inside_the_dead_zone_is_exactly_zero() {
        let mut p = MotionProcessor::default();
        let mut seed = 12345_u64;
        for frame in 0..60 * 60 {
            let mut a = [0.0; 6];
            for x in &mut a {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                // |x| <= 0.025, so each group's magnitude is at most 0.025 * sqrt 3 < 0.0434,
                // inside the radial dead zone of 0.05.
                *x = ((seed >> 33) as f64 / f64::from(1u32 << 31) - 0.5) * 0.05;
            }
            let c = p.process(RawAxes::from_array(a), DT);
            assert!(c.is_zero(), "frame {frame}: {c:?}");
        }
    }

    #[test]
    fn release_decays_to_exact_zero_without_reversing() {
        let mut p = MotionProcessor::default();
        run(&mut p, axis(0, 1.0), 90);
        let mut last = f64::INFINITY;
        let mut frames_to_rest = 0;
        for i in 0..600 {
            let c = p.process(RawAxes::ZERO, DT);
            assert!(c.pan_x >= 0.0, "reversed at frame {i}");
            assert!(c.pan_x <= last + 1e-15, "not decaying at frame {i}");
            last = c.pan_x;
            if c.is_zero() && frames_to_rest == 0 {
                frames_to_rest = i;
            }
        }
        assert!(frames_to_rest > 0 && frames_to_rest < 120, "rest after {frames_to_rest} frames");
        assert!(p.process(RawAxes::ZERO, DT).is_zero());
    }

    #[test]
    fn invalid_dt_is_no_motion_and_does_not_disturb_state() {
        let mut p = MotionProcessor::default();
        run(&mut p, axis(0, 0.8), 30);
        let before = p.clone();
        for dt in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(p.process(axis(0, 1.0), dt).is_zero());
        }
        assert_eq!(p.process(axis(0, 0.8), DT), before.clone().process(axis(0, 0.8), DT));
    }

    #[test]
    fn denormal_and_tiny_dt_do_not_poison_the_filter() {
        for dt in [1e-310, f64::MIN_POSITIVE, 5e-324, 1e-9, MIN_DT / 2.0] {
            let mut p = MotionProcessor::default();
            run(&mut p, axis(0, 1.0), 10);
            let before = p.clone();
            assert!(p.process(axis(0, 1.0), dt).is_zero(), "dt {dt:e}");
            assert!(p.process(axis(0, 0.0), dt).is_zero(), "dt {dt:e}");
            assert_eq!(p.filters, before.filters, "state touched by dt {dt:e}");
            // 600 normal frames at full deflection must still move the camera.
            let t = run(&mut p, axis(0, 1.0), 600);
            assert!(t.pan_x.is_finite() && t.pan_x > 0.0, "dt {dt:e}: {t:?}");
            assert!(t.to_array().iter().all(|v| v.is_finite()));
        }
        // Straight from a fresh processor too.
        let mut p = MotionProcessor::default();
        assert!(p.process(axis(0, 1.0), 1e-310).is_zero());
        let t = run(&mut p, axis(0, 1.0), 600);
        assert!(t.pan_x.is_finite() && t.pan_x > 0.0, "{t:?}");
    }

    #[test]
    fn huge_dt_is_clamped() {
        let mut a = MotionProcessor::new(no_smoothing());
        let mut b = MotionProcessor::new(no_smoothing());
        assert_eq!(a.process(axis(0, 1.0), 1e9), b.process(axis(0, 1.0), MAX_DT));
    }

    #[test]
    fn hostile_samples_never_produce_non_finite_output() {
        let bad = [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1e300, -1e300, 32767.0, -32768.0];
        let mut p = MotionProcessor::default();
        for &x in &bad {
            for i in 0..6 {
                let c = p.process(axis(i, x), DT);
                assert!(c.to_array().iter().all(|v| v.is_finite()), "{x} on {i}: {c:?}");
            }
            let all = RawAxes::from_array([x; 6]);
            assert!(p.process(all, DT).to_array().iter().all(|v| v.is_finite()));
        }
        // And it still comes back to rest.
        let t = run(&mut p, RawAxes::ZERO, 2000);
        assert!(t.to_array().iter().all(|v| v.is_finite()));
        assert!(p.process(RawAxes::ZERO, DT).is_zero());
    }

    #[test]
    fn hostile_settings_are_repaired() {
        let s = Settings { speed: f64::NAN, dead_zone: -5.0, curve: f64::INFINITY, gain: Channels::splat(f64::NEG_INFINITY), ..Settings::default() };
        let mut p = MotionProcessor::new(s);
        assert_eq!(p.settings().validate(), Ok(()));
        for _ in 0..100 {
            assert!(p.process(axis(1, 1.0), DT).to_array().iter().all(|v| v.is_finite()));
        }
    }

    #[test]
    fn dead_zone_edge_has_no_jump() {
        let mut p = MotionProcessor::new(no_smoothing());
        let just_in = p.process(axis(0, 0.05), DT);
        let just_out = p.process(axis(0, 0.05 + 1e-6), DT);
        assert!(just_in.is_zero());
        assert!(just_out.pan_x > 0.0 && just_out.pan_x < 1e-6);
    }

    #[test]
    fn full_deflection_is_unit_rate_with_unit_settings() {
        let mut p = MotionProcessor::new(no_smoothing());
        let c = p.process(axis(0, 1.0), 0.01);
        assert!((c.pan_x - 0.01).abs() < 1e-15);
    }

    #[test]
    fn physical_mapping_signs() {
        // The documented signs: right = +pan_x, lift (tz < 0) = +pan_y, pull back (ty > 0) =
        // enlarge, tilt forward (rx < 0) = -rot_x, clockwise twist (rz > 0) = -rot_y.
        let mut p = MotionProcessor::new(no_smoothing());
        assert!(p.process(axis(0, 0.5), DT).pan_x > 0.0);
        assert!(p.process(axis(2, -0.5), DT).pan_y > 0.0);
        assert!(p.process(axis(1, 0.5), DT).zoom > 0.0);
        assert!(p.process(axis(1, -0.5), DT).zoom < 0.0);
        assert!(p.process(axis(3, -0.5), DT).rot_x < 0.0);
        assert!(p.process(axis(5, 0.5), DT).rot_y < 0.0);
        assert!(p.process(axis(4, 0.5), DT).rot_z > 0.0);
        // Each axis drives exactly one channel.
        for i in 0..6 {
            let c = p.process(axis(i, 0.5), DT).to_array();
            assert_eq!(c.iter().filter(|v| **v != 0.0).count(), 1, "axis {i}");
        }
    }

    #[test]
    fn tilt_turns_mapping_uses_rotation_axes_as_screen_axes() {
        let mut p = MotionProcessor::new(Settings { mapping: AxisMapping::TiltTurns, ..no_smoothing() });
        assert!(p.process(axis(4, 0.5), DT).rot_y > 0.0);
        assert!(p.process(axis(5, 0.5), DT).rot_z > 0.0);
        assert!(p.process(axis(3, 0.5), DT).rot_x > 0.0);
        assert!(p.process(axis(0, 0.5), DT).pan_x > 0.0);
        assert!(p.process(axis(1, 0.5), DT).zoom > 0.0);
    }

    #[test]
    fn invert_gain_mute_and_speed() {
        let base = no_smoothing();
        let reference = MotionProcessor::new(base).process(axis(0, 0.7), DT).pan_x;
        let mut s = base;
        s.invert.pan_x = true;
        assert_eq!(MotionProcessor::new(s).process(axis(0, 0.7), DT).pan_x, -reference);
        let mut s = base;
        s.gain.pan_x = 3.0;
        s.speed = 2.0;
        let c = MotionProcessor::new(s).process(axis(0, 0.7), DT).pan_x;
        assert!((c - 6.0 * reference).abs() < 1e-12);
        let mut s = base;
        s.muted.pan_x = true;
        assert!(MotionProcessor::new(s).process(axis(0, 0.7), DT).is_zero());
        let mut s = base;
        s.speed = 0.0;
        assert!(MotionProcessor::new(s).process(axis(0, 0.7), DT).is_zero());
    }

    #[test]
    fn locks() {
        let all = RawAxes::from_array([0.6; 6]);
        let mut s = no_smoothing();
        s.lock = MotionLock::RotationOnly;
        let c = MotionProcessor::new(s).process(all, DT);
        assert!(c.pan_x == 0.0 && c.pan_y == 0.0 && c.zoom == 0.0);
        assert!(c.rot_x != 0.0 && c.rot_y != 0.0 && c.rot_z != 0.0);
        s.lock = MotionLock::PanOnly;
        let c = MotionProcessor::new(s).process(all, DT);
        assert!(c.rot_x == 0.0 && c.rot_y == 0.0 && c.rot_z == 0.0);
        assert!(c.pan_x != 0.0 && c.pan_y != 0.0 && c.zoom != 0.0);
    }

    #[test]
    fn lock_ignores_the_locked_group_for_dominance() {
        // A strong rotation must not suppress the pan when rotation is locked out.
        let mut s = no_smoothing();
        s.lock = MotionLock::PanOnly;
        s.dominant = DominantAxis::Strongest;
        let raw = RawAxes::from_array([0.3, 0.0, 0.0, 0.9, 0.0, 0.0]);
        assert!(MotionProcessor::new(s).process(raw, DT).pan_x > 0.0);
    }

    #[test]
    fn an_unsupported_or_muted_channel_never_wins_dominance() {
        // With the physical mapping the roll channel is fed by device axis ry (index 4). A strong
        // tilt must not suppress the pan when the view cannot roll, or when roll is muted.
        let raw = RawAxes::from_array([0.3, 0.0, 0.0, 0.0, 0.9, 0.0]);
        let mut s = no_smoothing();
        s.dominant = DominantAxis::Strongest;
        assert_eq!(AxisMapping::Physical.sources()[5].0, 4);
        let c = MotionProcessor::new(s).process(raw, DT);
        assert!(c.pan_x == 0.0 && c.rot_z != 0.0, "without the exclusion the tilt wins");
        let mut p = MotionProcessor::new(s);
        p.set_unsupported_channels(Channels { rot_z: true, ..Channels::splat(false) });
        let c = p.process(raw, DT);
        assert!(c.pan_x > 0.0 && c.rot_z == 0.0);
        s.muted.rot_z = true;
        let c = MotionProcessor::new(s).process(raw, DT);
        assert!(c.pan_x > 0.0 && c.rot_z == 0.0);
        // A pure tilt on a view without roll is no motion at all.
        let c = p.process(RawAxes::from_array([0.0, 0.0, 0.0, 0.0, 0.9, 0.0]), DT);
        assert!(c.is_zero());
    }

    /// A channel the view can show again starts from rest: what the cap did while it was dropped
    /// does not come out later as motion, and the other channels keep their smoothing.
    #[test]
    fn a_channel_switched_back_on_starts_from_rest() {
        let mut s = Settings::default();
        s.smoothing.min_cutoff_hz = 0.05;
        s.smoothing.beta = 0.0;
        let mut p = MotionProcessor::new(s);
        p.set_unsupported_channels(Channels { rot_z: true, ..Channels::splat(false) });
        // Roll (and pan) held, then released: the roll filter is stepped but its output dropped.
        for _ in 0..60 {
            p.process(RawAxes::from_array([0.9, 0.0, 0.0, 0.0, 0.9, 0.0]), DT);
        }
        for _ in 0..20 {
            p.process(RawAxes::ZERO, DT);
        }
        let pan_before = p.filters[0].clone();
        p.set_unsupported_channels(Channels::splat(false));
        assert_eq!(p.filters[0], pan_before, "the pan keeps its smoothing");
        let c = p.process(RawAxes::ZERO, DT);
        assert_eq!(c.rot_z, 0.0, "no roll from the time it was dropped: {c:?}");
    }

    #[test]
    fn the_strongest_axis_is_chosen_before_clipping() {
        // With a wide dead zone the rescale lifts both axes past the clip; the stronger one
        // must still win rather than the first of two clipped equals.
        let mut s = no_smoothing();
        s.dead_zone = 0.5;
        s.dominant = DominantAxis::Strongest;
        s.curve = 0.0;
        let c = MotionProcessor::new(s).process(RawAxes::from_array([1.4, 0.0, 0.0, 0.0, 0.0, 1.5]), DT);
        assert!(c.pan_x == 0.0, "the weaker axis is suppressed: {c:?}");
        assert!(c.rot_z != 0.0 || c.rot_y != 0.0, "the stronger one moves: {c:?}");
    }

    #[test]
    fn dominant_modes() {
        let raw = RawAxes::from_array([0.9, 0.0, 0.0, 0.0, 0.0, 0.2]);
        let mut s = no_smoothing();
        s.dominant = DominantAxis::Strongest;
        let c = MotionProcessor::new(s).process(raw, DT);
        assert!(c.pan_x > 0.0 && c.rot_y == 0.0);
        s.dominant = DominantAxis::Soft;
        let c = MotionProcessor::new(s).process(raw, DT);
        assert!(c.pan_x > 0.0 && c.rot_y == 0.0);
        s.dominant = DominantAxis::Off;
        let c = MotionProcessor::new(s).process(raw, DT);
        assert!(c.pan_x > 0.0 && c.rot_y != 0.0);
    }

    #[test]
    fn ramp_has_no_velocity_sign_reversal_or_overshoot() {
        let mut p = MotionProcessor::default();
        let mut last = 0.0;
        for i in 0..120 {
            let x = (f64::from(i) / 60.0).min(1.0); // ramp 0 -> 1 over 1 s, then hold
            let c = p.process(axis(0, x), DT).pan_x / DT;
            assert!(c >= last - 1e-12, "velocity fell at frame {i}");
            assert!(c <= 1.0 + 1e-12);
            last = c;
        }
    }

    #[test]
    fn settings_change_applies_live() {
        let mut p = MotionProcessor::default();
        run(&mut p, axis(0, 1.0), 30);
        let mut s = *p.settings();
        s.speed = 2.0;
        p.set_settings(s);
        assert_eq!(p.settings().speed, 2.0);
        p.set_settings(Settings { speed: f64::NAN, ..s });
        assert_eq!(p.settings().speed, 1.0);
    }

    #[test]
    fn re_enabling_smoothing_reseeds_the_filters() {
        let off = no_smoothing();
        // At rest: hold, switch off, release, switch on: no phantom motion.
        let mut p = MotionProcessor::default();
        run(&mut p, axis(0, 1.0), 60);
        p.set_settings(off);
        run(&mut p, RawAxes::ZERO, 60);
        p.set_settings(Settings::default());
        assert!(run(&mut p, RawAxes::ZERO, 600).is_zero());
        // Moving: the output continues from the unsmoothed value, no jump or reversal.
        let mut p = MotionProcessor::default();
        run(&mut p, axis(0, -1.0), 120);
        p.set_settings(off);
        let before = p.process(axis(0, 0.7), DT);
        p.set_settings(Settings::default());
        assert_eq!(p.process(axis(0, 0.7), DT), before);
        // A reset between switching smoothing on and the next sample keeps the re-seed: the
        // output starts at the unsmoothed value, not from rest.
        let mut p = MotionProcessor::new(off);
        let before = p.process(axis(0, 0.7), DT);
        p.set_settings(Settings::default());
        p.reset();
        assert_eq!(p.process(axis(0, 0.7), DT), before);
        // Settings changes that keep smoothing on do not reseed (the filters stay live).
        let mut a = MotionProcessor::default();
        let mut b = MotionProcessor::default();
        run(&mut a, axis(0, 1.0), 10);
        run(&mut b, axis(0, 1.0), 10);
        b.set_settings(Settings::default());
        assert_eq!(a.process(RawAxes::ZERO, DT), b.process(RawAxes::ZERO, DT));
    }

    #[test]
    fn dead_zone_is_radial_per_group() {
        let mut p = MotionProcessor::new(Settings { curve: 0.0, ..no_smoothing() });
        // Each component inside 0.05, the group magnitude outside: moves, direction kept.
        let c = p.process(RawAxes::from_array([0.04, 0.04, 0.0, 0.0, 0.0, 0.0]), DT);
        assert!(c.pan_x > 0.0 && c.zoom > 0.0 && (c.pan_x - c.zoom).abs() < 1e-15);
        // The groups are independent: a strong pan does not open the rotation dead zone.
        let c = p.process(RawAxes::from_array([0.9, 0.0, 0.0, 0.03, 0.0, 0.0]), DT);
        assert!(c.pan_x > 0.0 && c.rot_x == 0.0);
        assert!(p.process(RawAxes::from_array([0.025, -0.025, 0.025, 0.02, 0.02, -0.02]), DT).is_zero());
    }

    #[test]
    fn reset_returns_to_rest() {
        let mut p = MotionProcessor::default();
        run(&mut p, axis(0, 1.0), 30);
        p.reset();
        assert!(p.process(RawAxes::ZERO, DT).is_zero());
    }

    #[test]
    fn from_counts_scales_and_guards() {
        let r = RawAxes::from_counts([250, -250, 0, 125, i16::MAX, i16::MIN], 250.0);
        assert_eq!(r.to_array()[0..4], [1.0, -1.0, 0.0, 0.5]);
        // An unusable full scale falls back to the measured default (350 counts).
        let d = RawAxes::from_counts([350; 6], f64::NAN);
        assert_eq!(d.tx, 1.0);
        assert_eq!(RawAxes::from_counts([350; 6], -3.0).tx, 1.0);
        assert_eq!(RawAxes::from_counts([350; 6], 0.0).tx, 1.0);
        assert_eq!(DEFAULT_FULL_SCALE_COUNTS, 350.0);
    }
}
